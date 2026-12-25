// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Markers table parser: mmap + algorithmic optimizations.
//!
//! Key optimizations:
//! - mmap for zero-copy I/O
//! - memchr-based line and field iteration
//! - Specialized parser paths for presence-only, depth-only, and full marker rows
//! - Bitset presence tracking via popcount
//! - Optional parallel chunk processing behind the `parallel` feature

use crate::marker::Marker;
use crate::popmap::Popmap;

use memmap2::Mmap;
use std::path::Path;

#[cfg(feature = "parallel")]
use rayon::prelude::*;

/// Heuristic: only use parallel dispatch for tables large enough to amortize overhead.
#[cfg(feature = "parallel")]
#[inline]
fn should_use_parallel(len: usize) -> bool {
    len > 4 * 1024 * 1024
}

/// Configuration for the markers table parser (controls what is materialized
/// from the on-disk / Arrow source during streaming).
///
/// Used by all commands to trade off speed vs. functionality (e.g. fasta output
/// or per-marker sequences for mapping requires storing the sequence).
pub struct ParserConfig {
    /// Keep the sequence text on each marker.
    pub store_sequence: bool,
    /// Keep the per-individual depth vector on each marker.
    pub store_depths: bool,
    /// Look up a popmap group for each individual column.
    pub compute_groups: bool,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
}

impl Default for ParserConfig {
    fn default() -> Self {
        ParserConfig {
            store_sequence: true,
            store_depths: true,
            compute_groups: true,
            min_depth: 1,
        }
    }
}

/// Streaming / bounded-memory view over a marker depth table (mmap or Arrow).
///
/// This is the central abstraction: commands consume rows without ever
/// materializing the full n_markers × n_ind matrix in RAM. See the paper and
/// `docs/orgmode/reference/architecture.org` for the design.
pub struct MarkersTableStream {
    /// Parsed comment and column names.
    pub header: crate::io::table_io::TableHeader,
    /// Two group names to compare, or none to use the only two groups in the popmap.
    pub groups: Vec<String>,
    config: ParserConfig,
    mmap: Mmap,
    data_start: usize,
    n_individuals: u16,
    /// Markers that were tested before the rows of this table were chosen.
    tested_before: Option<u64>,
}

/// Number of markers that were tested before `signif` or `subset` chose the rows of a table,
/// which both state in the comment line of their table.
fn tested_before(comment: &[u8]) -> Option<u64> {
    let comment = std::str::from_utf8(comment).ok()?;
    let mut fields = comment.trim_end().split(';');
    if !matches!(fields.next()?, "#source:rsx-signif" | "#source:rsx-subset") {
        return None;
    }
    fields
        .find_map(|field| field.strip_prefix("n_markers:"))?
        .parse()
        .ok()
}

impl MarkersTableStream {
    /// Open a marker depth table.
    pub fn open(
        path: &Path,
        popmap: Option<&Popmap>,
        config: ParserConfig,
    ) -> std::io::Result<Self> {
        let header = crate::io::table_io::TableHeader::from_file(path)?;

        let groups: Vec<String> = if config.compute_groups {
            if let Some(pm) = popmap {
                let mut g = vec![String::new(), String::new()];
                for col in header.columns.iter().skip(2) {
                    g.push(pm.get_group(col).unwrap_or("").to_string());
                }
                g
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };

        let file = std::fs::File::open(path)?;
        let mmap = unsafe { Mmap::map(&file)? };
        #[cfg(unix)]
        let _ = mmap.advise(memmap2::Advice::Sequential);

        let mut data_start = 0;
        let mut tested = None;
        // Skip arbitrary leading `#` comment lines.
        while data_start < mmap.len() && mmap[data_start] == b'#' {
            let end = memchr::memchr(b'\n', &mmap[data_start..])
                .map(|p| data_start + p + 1)
                .unwrap_or(mmap.len());
            tested = tested.or_else(|| tested_before(&mmap[data_start..end]));
            data_start = end;
        }
        // Skip the single `id\tsequence\t...` header row (never skip a data row
        // whose marker id happens to be `"id"`).
        if data_start < mmap.len() && mmap[data_start..].starts_with(b"id\t") {
            data_start = memchr::memchr(b'\n', &mmap[data_start..])
                .map(|p| data_start + p + 1)
                .unwrap_or(mmap.len());
        }

        let n_individuals = header.n_individuals;

        Ok(MarkersTableStream {
            header,
            groups,
            config,
            mmap,
            data_start,
            n_individuals,
            tested_before: tested,
        })
    }

    /// Number of tests that a correction has to allow for when `n_rows` markers of this table are
    /// tested for a difference between two groups.
    ///
    /// The rows of a table from `signif` or `subset` were chosen for their p-values or counts, so
    /// all markers that were tested before count. For any other table this is `n_rows`.
    pub fn n_tests(&self, n_rows: u64) -> u64 {
        let Some(tested) = self.tested_before else {
            return n_rows;
        };
        if tested < n_rows {
            log::warn!(
                "The comment line of the table states {tested} tested markers, but the table has \
                 {n_rows}. `subset` without a correction wrote 1 there up to version 0.5.0. The \
                 correction counts the rows, so make the table again."
            );
        }
        tested.max(n_rows)
    }

    /// Count markers with n_individuals > 0 (for Bonferroni correction).
    ///
    /// Presence uses the same integer depth rule as the full parser, but does
    /// not materialize ids, sequences, or depth vectors. Large tables are
    /// counted in line-aligned parallel chunks.
    pub fn count_markers(&self) -> std::io::Result<u64> {
        let data = &self.mmap[self.data_start..];
        if data.is_empty() {
            return Ok(0);
        }
        #[cfg(feature = "parallel")]
        if should_use_parallel(data.len()) {
            let chunks = self.make_line_aligned_chunks(data, 1 << 20);
            let n: u64 = chunks
                .par_iter()
                .map(|chunk| self.count_present_slice(chunk))
                .sum();
            return Ok(n);
        }
        Ok(self.count_present_slice(data))
    }

    /// Markers whose parsed depth meets `min_depth` in at least one individual.
    ///
    /// Stops scanning a row as soon as the first present individual is found.
    fn count_present_slice(&self, data: &[u8]) -> u64 {
        let min_depth = self.config.min_depth;
        let n_individuals = self.n_individuals as usize;
        if n_individuals == 0 {
            return 0;
        }
        let mut n = 0_u64;
        for_each_line(data, |line| {
            let Some((_, tab2)) = find_first_two_tabs(line) else {
                return;
            };
            if any_depth_field_present(line, tab2, n_individuals, min_depth) {
                n += 1;
            }
        });
        n
    }

    /// Process all markers. Uses fast path when sequence isn't needed.
    pub fn for_each<F>(&self, f: F) -> std::io::Result<()>
    where
        F: FnMut(&Marker),
    {
        let data = &self.mmap[self.data_start..];
        if data.is_empty() {
            return Ok(());
        }
        self.dispatch_on_slice(data, f)
    }

    /// Process all markers with a callback that is compatible with parallel execution.
    ///
    /// With the `parallel` feature enabled, callback order is not specified.
    #[cfg(feature = "parallel")]
    pub fn for_each_parallel<F>(&self, f: F) -> std::io::Result<()>
    where
        F: Fn(&Marker) + Send + Sync,
    {
        self.par_for_each(f)
    }

    /// Process all markers with the same callback shape as the parallel method.
    ///
    /// Without the `parallel` feature this walks the table in order.
    #[cfg(not(feature = "parallel"))]
    pub fn for_each_parallel<F>(&self, f: F) -> std::io::Result<()>
    where
        F: Fn(&Marker) + Send + Sync,
    {
        self.for_each(|m| f(m))
    }

    /// Fast path: `min_depth == 1` and depths are not stored.
    ///
    /// Presence is exactly `fast_parse_u16(field) >= 1`. `"0"`, `"00"`, and an
    /// empty field are absent; a non-digit field is absent too. `min_depth == 0`
    /// cannot use this path, because a literal zero is present at that threshold.
    #[inline]
    fn for_each_fast_d1<F>(&self, data: &[u8], f: &mut F)
    where
        F: FnMut(&Marker),
    {
        let n_ind = self.n_individuals as usize;
        let mut marker = Marker::new_presence_only(self.n_individuals);

        for_each_line(data, |line| {
            let (_, tab2) = match find_first_two_tabs(line) {
                Some(t) => t,
                None => return,
            };

            marker.n_individuals = scan_presence_d1(&line[tab2 + 1..], n_ind, &mut marker.presence);
            f(&marker);
            marker.presence.clear();
            marker.n_individuals = 0;
        });
    }

    /// Medium path: skip id+seq, parse depths for min_depth > 1 (or when storing depths).
    #[inline]
    fn for_each_skip_seq<F>(&self, data: &[u8], f: &mut F)
    where
        F: FnMut(&Marker),
    {
        let min_depth = self.config.min_depth;
        let n_ind = self.n_individuals as usize;
        let store_depths = self.config.store_depths;
        let mut marker = if store_depths {
            Marker::new(self.n_individuals)
        } else {
            Marker::new_presence_only(self.n_individuals)
        };

        for_each_line(data, |line| {
            let (_, tab2) = match find_first_two_tabs(line) {
                Some(t) => t,
                None => return,
            };

            marker.n_individuals = if store_depths {
                scan_depths_and_presence(
                    &line[tab2 + 1..],
                    n_ind,
                    min_depth,
                    &mut marker.individual_depths,
                    &mut marker.presence,
                )
            } else {
                scan_presence_min_depth(&line[tab2 + 1..], n_ind, min_depth, &mut marker.presence)
            };

            f(&marker);
            marker.presence.clear();
            marker.n_individuals = 0;
        });
    }

    /// Full path: parse everything including id and sequence.
    #[inline]
    fn for_each_full<F>(&self, data: &[u8], f: &mut F)
    where
        F: FnMut(&Marker),
    {
        let min_depth = self.config.min_depth;
        let n_ind = self.n_individuals as usize;
        let store_depths = self.config.store_depths;
        let mut marker = if store_depths {
            Marker::new(self.n_individuals)
        } else {
            Marker::new_presence_only(self.n_individuals)
        };

        for_each_line(data, |line| {
            let (tab1, tab2) = match find_first_two_tabs(line) {
                Some(t) => t,
                None => return,
            };

            marker.id.clear();
            marker
                .id
                .push_str(std::str::from_utf8(&line[0..tab1]).unwrap_or(""));

            marker.sequence.clear();
            marker
                .sequence
                .push_str(std::str::from_utf8(&line[tab1 + 1..tab2]).unwrap_or(""));

            marker.n_individuals = if store_depths {
                scan_depths_and_presence(
                    &line[tab2 + 1..],
                    n_ind,
                    min_depth,
                    &mut marker.individual_depths,
                    &mut marker.presence,
                )
            } else {
                scan_presence_min_depth(&line[tab2 + 1..], n_ind, min_depth, &mut marker.presence)
            };

            f(&marker);
            marker.presence.clear();
            marker.n_individuals = 0;
        });
    }

    /// Lazy-filtered parallel collect: parses ONLY presence bits per row, evaluates
    /// `pred(&presence, n_individuals)`, and materializes `id`, `sequence`, and
    /// `individual_depths` ONLY for rows where `pred` returns `Some(key)`.
    ///
    /// Preserves exact table order across chunks while avoiding UTF-8 validation,
    /// `String` copies, and depth-vector writes on rejected rows (typically >99%).
    #[cfg(feature = "parallel")]
    pub fn par_filter_map_presence<K, T, P, M>(
        &self,
        pred: P,
        materialize: M,
    ) -> std::io::Result<Vec<T>>
    where
        T: Send,
        P: Fn(&crate::bitset::BitsetRow, u32) -> Option<K> + Send + Sync,
        M: Fn(K, &Marker) -> T + Send + Sync,
    {
        let data = &self.mmap[self.data_start..];
        if data.is_empty() {
            return Ok(Vec::new());
        }

        if !should_use_parallel(data.len()) {
            let mut out = Vec::new();
            self.filter_map_presence_slice(data, &pred, &materialize, &mut out);
            return Ok(out);
        }

        let chunks = self.make_line_aligned_chunks(data, 1 << 20);
        let chunked: Vec<Vec<T>> = chunks
            .into_par_iter()
            .map(|chunk| {
                let mut local = Vec::new();
                self.filter_map_presence_slice(chunk, &pred, &materialize, &mut local);
                local
            })
            .collect();

        let total: usize = chunked.iter().map(Vec::len).sum();
        let mut out = Vec::with_capacity(total);
        for mut part in chunked {
            out.append(&mut part);
        }
        Ok(out)
    }

    #[cfg(feature = "parallel")]
    fn filter_map_presence_slice<K, T, P, M>(
        &self,
        slice: &[u8],
        pred: &P,
        materialize: &M,
        out: &mut Vec<T>,
    ) where
        P: Fn(&crate::bitset::BitsetRow, u32) -> Option<K>,
        M: Fn(K, &Marker) -> T,
    {
        let min_depth = self.config.min_depth;
        let n_ind = self.n_individuals as usize;
        let store_seq = self.config.store_sequence;
        let store_depths = self.config.store_depths;
        let mut marker = if store_depths {
            Marker::new(self.n_individuals)
        } else {
            Marker::new_presence_only(self.n_individuals)
        };

        for_each_line(slice, |line| {
            let (tab1, tab2) = match find_first_two_tabs(line) {
                Some(t) => t,
                None => return,
            };

            let depth_bytes = &line[tab2 + 1..];
            marker.n_individuals = if min_depth == 1 {
                scan_presence_d1(depth_bytes, n_ind, &mut marker.presence)
            } else {
                scan_presence_min_depth(depth_bytes, n_ind, min_depth, &mut marker.presence)
            };

            if let Some(key) = pred(&marker.presence, marker.n_individuals) {
                if store_seq {
                    marker.id.clear();
                    marker
                        .id
                        .push_str(std::str::from_utf8(&line[0..tab1]).unwrap_or(""));
                    marker.sequence.clear();
                    marker
                        .sequence
                        .push_str(std::str::from_utf8(&line[tab1 + 1..tab2]).unwrap_or(""));
                }
                if store_depths {
                    scan_depths_only(depth_bytes, n_ind, &mut marker.individual_depths);
                }
                out.push(materialize(key, &marker));
            }

            marker.presence.clear();
            marker.n_individuals = 0;
        });
    }

    /// Read every marker into a vector.
    pub fn collect(&self) -> std::io::Result<Vec<Marker>> {
        let mut markers = Vec::new();
        self.for_each(|m| markers.push(m.clone()))?;
        Ok(markers)
    }

    /// Materialize all markers for iterator use. Prefer [`Self::for_each`] for
    /// streaming; this path is fallible and does **not** swallow I/O errors.
    pub fn try_iter(&self) -> std::io::Result<std::vec::IntoIter<Marker>> {
        Ok(self.collect()?.into_iter())
    }

    /// Returns line-aligned chunks of the data for parallel processing.
    /// Target chunk size ~1 MiB for good granularity on large tables.
    #[cfg(feature = "parallel")]
    fn make_line_aligned_chunks<'a>(&self, data: &'a [u8], target: usize) -> Vec<&'a [u8]> {
        let mut chunks = Vec::new();
        let mut start = 0usize;
        while start < data.len() {
            let mut end = (start + target).min(data.len());
            if end < data.len() {
                if let Some(rel) = memchr::memchr(b'\n', &data[end..]) {
                    end = end + rel + 1;
                } else {
                    end = data.len();
                }
            }
            if end > start {
                chunks.push(&data[start..end]);
            }
            start = end;
        }
        chunks
    }

    /// Parallel for_each when the "parallel" feature is enabled.
    /// Splits the mmap into ~1 MiB line-aligned chunks and processes them
    /// concurrently with rayon. The closure must be `Send + Sync`.
    ///
    /// Use this for strong scaling on large marker tables (100k+ rows) on
    /// multi-core machines for commands like distrib, signif (non-FDR), freq, depth.
    ///
    /// For FDR in signif, the caller must use a thread-safe collector (e.g. DashMap
    /// or crossbeam channel + final sort by original order).
    #[cfg(feature = "parallel")]
    pub fn par_for_each<F>(&self, f: F) -> std::io::Result<()>
    where
        F: Fn(&Marker) + Send + Sync,
    {
        let data = &self.mmap[self.data_start..];
        if data.is_empty() {
            return Ok(());
        }

        if !should_use_parallel(data.len()) {
            return self.dispatch_on_slice(data, |m| f(m));
        }

        let target_chunk = 1 << 20;
        let chunks = self.make_line_aligned_chunks(data, target_chunk);

        chunks
            .into_par_iter()
            .try_for_each(|chunk| self.process_slice_serial(chunk, &f))
    }

    /// Collect mapped marker values in table order, using parallel parsing for large inputs.
    ///
    /// The filter/mapping closure runs independently per marker. Results are buffered per
    /// line-aligned chunk, then concatenated in chunk order before returning.
    #[cfg(feature = "parallel")]
    pub fn par_filter_map_collect<T, F>(&self, filter_map: F) -> std::io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&Marker) -> Option<T> + Send + Sync,
    {
        let data = &self.mmap[self.data_start..];
        if data.is_empty() {
            return Ok(Vec::new());
        }

        if !should_use_parallel(data.len()) {
            let mut collected = Vec::new();
            self.dispatch_on_slice(data, |marker| {
                if let Some(item) = filter_map(marker) {
                    collected.push(item);
                }
            })?;
            return Ok(collected);
        }

        let target_chunk = 1 << 20;
        let chunks = self.make_line_aligned_chunks(data, target_chunk);
        let chunked: Vec<std::io::Result<Vec<T>>> = chunks
            .into_par_iter()
            .map(|chunk| {
                let mut local = Vec::new();
                self.dispatch_on_slice(chunk, |marker| {
                    if let Some(item) = filter_map(marker) {
                        local.push(item);
                    }
                })
                .map(|()| local)
            })
            .collect();

        let mut collected = Vec::new();
        for chunk in chunked {
            let mut chunk = chunk?;
            collected.append(&mut chunk);
        }
        Ok(collected)
    }

    /// Internal dispatcher: run the appropriate specialized parser on a data slice,
    /// feeding every marker to the given visitor.
    fn dispatch_on_slice<F>(&self, slice: &[u8], mut visit: F) -> std::io::Result<()>
    where
        F: FnMut(&Marker),
    {
        if !self.config.store_sequence && !self.config.store_depths && self.config.min_depth == 1 {
            self.for_each_fast_d1(slice, &mut visit);
        } else if !self.config.store_sequence {
            self.for_each_skip_seq(slice, &mut visit);
        } else {
            self.for_each_full(slice, &mut visit);
        }
        Ok(())
    }

    #[cfg(feature = "parallel")]
    fn process_slice_serial<F>(&self, slice: &[u8], f: &F) -> std::io::Result<()>
    where
        F: Fn(&Marker),
    {
        self.dispatch_on_slice(slice, |m| f(m))
    }

    /// Parallel fold + reduce for accumulation without per-marker locking.
    ///
    /// This is the ergonomic high-level API for strong scaling.
    ///
    /// Each rayon thread processes one or more chunks, maintaining a local `Acc`
    /// and calling `fold(&mut local, &marker)` for every marker. At the end the
    /// per-chunk accumulators are combined with `reduce`.
    ///
    /// This enables lock-free parallel accumulation for:
    /// - distrib 2D tables
    /// - per-individual depth/freq stats
    /// - FDR p-value collection (fold into Vec of (p, metadata))
    #[cfg(feature = "parallel")]
    pub fn par_fold_reduce<Acc, Fold, Reduce>(
        &self,
        init: Acc,
        fold: Fold,
        reduce: Reduce,
    ) -> std::io::Result<Acc>
    where
        Acc: Send + Sync + Clone,
        Fold: Fn(&mut Acc, &Marker) + Send + Sync + Clone,
        Reduce: Fn(Acc, Acc) -> Acc + Send + Sync,
    {
        let data = &self.mmap[self.data_start..];
        if data.is_empty() {
            return Ok(init);
        }

        if !should_use_parallel(data.len()) {
            let mut local = init;
            self.dispatch_on_slice(data, |marker| {
                fold(&mut local, marker);
            })?;
            return Ok(local);
        }

        let target_chunk = 1 << 20;
        let chunks = self.make_line_aligned_chunks(data, target_chunk);

        let result = chunks
            .into_par_iter()
            .fold(
                || init.clone(),
                |mut local, chunk| {
                    let _ = self.dispatch_on_slice(chunk, |marker| {
                        fold(&mut local, marker);
                    });
                    local
                },
            )
            .reduce(|| init.clone(), reduce);

        Ok(result)
    }
}

/// Single-pass direct byte scanner for `min_depth == 1` presence bits.
///
/// Fast-paths `"0\t"` (the 75-95% common case in RAD-seq tables) without
/// per-field `memchr` setup overhead, while matching `fast_parse_u16(field) >= 1`
/// identically on every valid, multi-digit, empty, and non-digit field.
#[inline]
fn scan_presence_d1(bytes: &[u8], n_ind: usize, presence: &mut crate::bitset::BitsetRow) -> u32 {
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;
    let mut count = 0u32;

    while pos < len && col < n_ind {
        let b = bytes[pos];
        if b == b'0' {
            let next = pos + 1;
            if next == len {
                break;
            }
            if bytes[next] == b'\t' {
                pos = next + 1;
                col += 1;
                continue;
            }
        }
        // General field: scan to next '\t' or end of line.
        let mut nonzero = false;
        let mut valid = true;
        let start = pos;
        while pos < len {
            let ch = bytes[pos];
            if ch == b'\t' {
                pos += 1;
                break;
            }
            if ch.is_ascii_digit() {
                if ch != b'0' {
                    nonzero = true;
                }
            } else {
                valid = false;
            }
            pos += 1;
        }
        if valid && nonzero && pos > start {
            presence.set(col);
            count += 1;
        }
        col += 1;
    }
    count
}

/// Single-pass direct byte scanner for presence bits at arbitrary `min_depth`.
#[inline]
fn scan_presence_min_depth(
    bytes: &[u8],
    n_ind: usize,
    min_depth: u16,
    presence: &mut crate::bitset::BitsetRow,
) -> u32 {
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;
    let mut count = 0u32;

    while pos < len && col < n_ind {
        // Fast path for literal "0\t" when min_depth > 0.
        if min_depth > 0 && bytes[pos] == b'0' {
            let next = pos + 1;
            if next == len {
                break;
            }
            if bytes[next] == b'\t' {
                pos = next + 1;
                col += 1;
                continue;
            }
        }
        let depth = parse_depth_inline(bytes, &mut pos);
        if depth >= min_depth {
            presence.set(col);
            count += 1;
        }
        col += 1;
    }
    count
}

/// Single-pass direct byte scanner storing `u16` depths and presence bits.
/// Only zeroes tail slots `[col..n_ind]` if a row is shorter than `n_ind`.
#[inline]
fn scan_depths_and_presence(
    bytes: &[u8],
    n_ind: usize,
    min_depth: u16,
    depths: &mut [u16],
    presence: &mut crate::bitset::BitsetRow,
) -> u32 {
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;
    let mut count = 0u32;

    while pos < len && col < n_ind {
        if bytes[pos] == b'0' {
            let next = pos + 1;
            if next == len {
                depths[col] = 0;
                if min_depth == 0 {
                    presence.set(col);
                    count += 1;
                }
                col += 1;
                break;
            }
            if bytes[next] == b'\t' {
                depths[col] = 0;
                if min_depth == 0 {
                    presence.set(col);
                    count += 1;
                }
                pos = next + 1;
                col += 1;
                continue;
            }
        }
        let depth = parse_depth_inline(bytes, &mut pos);
        depths[col] = depth;
        if depth >= min_depth {
            presence.set(col);
            count += 1;
        }
        col += 1;
    }
    if col < n_ind {
        depths[col..n_ind].fill(0);
    }
    count
}

/// Single-pass direct byte scanner storing only `u16` depths (for lazy materialization).
#[cfg(feature = "parallel")]
#[inline]
fn scan_depths_only(bytes: &[u8], n_ind: usize, depths: &mut [u16]) {
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;
    while pos < len && col < n_ind {
        if bytes[pos] == b'0' {
            let next = pos + 1;
            if next == len {
                depths[col] = 0;
                col += 1;
                break;
            }
            if bytes[next] == b'\t' {
                depths[col] = 0;
                pos = next + 1;
                col += 1;
                continue;
            }
        }
        depths[col] = parse_depth_inline(bytes, &mut pos);
        col += 1;
    }
    if col < n_ind {
        depths[col..n_ind].fill(0);
    }
}

/// Parse one tab-delimited `u16` depth field starting at `*pos`, advancing `*pos`
/// past the trailing `\t` (or to `bytes.len()`). Matches `fast_parse_u16`
/// identically (non-digits -> 0, overflow saturates at `u16::MAX`).
#[inline(always)]
fn parse_depth_inline(bytes: &[u8], pos: &mut usize) -> u16 {
    let len = bytes.len();
    let mut p = *pos;
    let mut value = 0u32;
    let mut valid = true;
    while p < len {
        let ch = bytes[p];
        if ch == b'\t' {
            *pos = p + 1;
            return if valid {
                value.min(u32::from(u16::MAX)) as u16
            } else {
                0
            };
        }
        let d = ch.wrapping_sub(b'0');
        if d <= 9 {
            if value < u32::from(u16::MAX) {
                value = value * 10 + u32::from(d);
            }
        } else {
            valid = false;
        }
        p += 1;
    }
    *pos = len;
    if valid {
        value.min(u32::from(u16::MAX)) as u16
    } else {
        0
    }
}

/// Return true as soon as any individual column in `[0, n_individuals)` meets `min_depth`.
#[inline]
fn any_depth_field_present(line: &[u8], tab2: usize, n_individuals: usize, min_depth: u16) -> bool {
    let depth_start = tab2 + 1;
    if depth_start >= line.len() {
        return false;
    }

    let bytes = &line[depth_start..];
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;

    if min_depth == 1 {
        while pos < len && col < n_individuals {
            if bytes[pos] == b'0' {
                let next = pos + 1;
                if next == len {
                    return false;
                }
                if bytes[next] == b'\t' {
                    pos = next + 1;
                    col += 1;
                    continue;
                }
            }
            let start = pos;
            let mut nonzero = false;
            let mut valid = true;
            while pos < len {
                let ch = bytes[pos];
                if ch == b'\t' {
                    pos += 1;
                    break;
                }
                if ch.is_ascii_digit() {
                    if ch != b'0' {
                        nonzero = true;
                    }
                } else {
                    valid = false;
                }
                pos += 1;
            }
            if valid && nonzero && pos > start {
                return true;
            }
            col += 1;
        }
        return false;
    }

    while pos < len && col < n_individuals {
        if min_depth > 0 && bytes[pos] == b'0' {
            let next = pos + 1;
            if next == len {
                return false;
            }
            if bytes[next] == b'\t' {
                pos = next + 1;
                col += 1;
                continue;
            }
        }
        if parse_depth_inline(bytes, &mut pos) >= min_depth {
            return true;
        }
        col += 1;
    }
    false
}

/// Iterate over lines using `memchr_iter(b'\n')`.
/// Always strips trailing \r if present.
#[inline]
fn for_each_line<F>(data: &[u8], mut f: F)
where
    F: FnMut(&[u8]),
{
    let mut pos = 0;

    for end in memchr::memchr_iter(b'\n', data) {
        let raw = &data[pos..end];
        let line = raw.strip_suffix(b"\r").unwrap_or(raw);
        if !line.is_empty() {
            f(line);
        }
        pos = end + 1;
    }

    // Final line without trailing \n
    if pos < data.len() {
        let raw = &data[pos..];
        let line = raw.strip_suffix(b"\r").unwrap_or(raw);
        if !line.is_empty() {
            f(line);
        }
    }
}

/// Returns the byte offsets of the first and second tab in the line.
/// Returns `None` if there are fewer than two tabs.
#[inline]
fn find_first_two_tabs(line: &[u8]) -> Option<(usize, usize)> {
    let mut it = memchr::memchr_iter(b'\t', line);
    let t1 = it.next()?;
    let t2 = it.next()?;
    Some((t1, t2))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tested_before_reads_the_comment_of_signif_and_subset_only() {
        for (comment, expected) in [
            ("", None),
            ("#Number of markers : 7\n", None),
            ("#source:rsx-triage;min_depth:5;n_markers:7\n", None),
            (
                "#source:rsx-signif;min_depth:5;signif_threshold:0.05;correction:bonferroni;test:chisq;n_markers:421169\n",
                Some(421_169),
            ),
            (
                "#source:rsx-subset;min_depth:5;filters:M=[1,9],F=[0,4],individuals=[1,9];signif_threshold:0.05;bonferroni:true;n_markers:300\r\n",
                Some(300),
            ),
            ("#source:rsx-signif;min_depth:5;n_markers:none\n", None),
        ] {
            assert_eq!(tested_before(comment.as_bytes()), expected, "{comment}");
        }
    }

    #[test]
    fn n_tests_is_never_smaller_than_the_number_of_rows() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("markers.tsv");
        for (comment, expected) in [
            ("", 3),
            ("#Number of markers : 7\n", 3),
            ("#source:rsx-signif;n_markers:900\n", 900),
            ("#source:rsx-subset;n_markers:1\n", 3),
            ("#a note\n#source:rsx-subset;n_markers:12\n", 12),
        ] {
            let table = format!("{comment}id\tsequence\tm1\tf1\n0\tACGT\t5\t0\n");
            std::fs::write(&path, table).unwrap();
            let stream = MarkersTableStream::open(&path, None, ParserConfig::default()).unwrap();
            assert_eq!(stream.n_tests(3), expected, "{comment}");
            assert_eq!(stream.count_markers().unwrap(), 1, "{comment}");
        }
    }
}
