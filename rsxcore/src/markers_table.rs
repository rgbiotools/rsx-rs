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
        // Skip arbitrary leading `#` comment lines.
        while data_start < mmap.len() && mmap[data_start] == b'#' {
            data_start = memchr::memchr(b'\n', &mmap[data_start..])
                .map(|p| data_start + p + 1)
                .unwrap_or(mmap.len());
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
        })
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
            let chunks = line_aligned_chunks(data, 1 << 20);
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

        let chunks = line_aligned_chunks(data, 1 << 20);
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

    /// Parallel for_each when the "parallel" feature is enabled.
    /// Splits the mmap into ~1 MiB line-aligned chunks and processes them
    /// concurrently with rayon. The closure must be `Send + Sync`.
    ///
    /// The order of the calls is not specified and the closure has no state of its
    /// own. To add up counts take [`Self::par_fold_reduce`]. To keep rows in table
    /// order take [`Self::par_filter_map_presence`] or [`Self::par_filter_map_collect`].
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
        let chunks = line_aligned_chunks(data, target_chunk);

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
        let chunks = line_aligned_chunks(data, target_chunk);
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
        let chunks = line_aligned_chunks(data, target_chunk);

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

/// Cut `data` after newlines into pieces of about `target` bytes.
///
/// The pieces follow each other without a gap, and a row is never split. A row
/// that crosses the target ends its piece, so a piece can be longer than
/// `target`. Pieces of 1 MiB share the work well on large tables.
#[cfg(feature = "parallel")]
fn line_aligned_chunks(data: &[u8], target: usize) -> Vec<&[u8]> {
    let mut chunks = Vec::with_capacity(data.len() / target.max(1) + 1);
    let mut start = 0usize;
    while start < data.len() {
        let mut end = start.saturating_add(target).min(data.len());
        if end < data.len() {
            end = memchr::memchr(b'\n', &data[end..]).map_or(data.len(), |rel| end + rel + 1);
        }
        chunks.push(&data[start..end]);
        start = end;
    }
    chunks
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

/// Mark every column that the row has. At a threshold of 0 each field counts,
/// whatever it holds, and only columns missing at the end of a short row do not.
#[cold]
fn mark_all_columns(bytes: &[u8], n_ind: usize, presence: &mut crate::bitset::BitsetRow) -> u32 {
    let fields = memchr::memchr_iter(b'\t', bytes).count() + 1;
    let columns = fields.min(n_ind);
    for col in 0..columns {
        presence.set(col);
    }
    columns as u32
}

/// Single-pass direct byte scanner for presence bits at arbitrary `min_depth`.
#[inline]
fn scan_presence_min_depth(
    bytes: &[u8],
    n_ind: usize,
    min_depth: u16,
    presence: &mut crate::bitset::BitsetRow,
) -> u32 {
    if min_depth == 0 {
        return mark_all_columns(bytes, n_ind, presence);
    }
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;
    let mut count = 0u32;

    while pos < len && col < n_ind {
        // Fast path for literal "0\t".
        if bytes[pos] == b'0' {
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
    if min_depth == 0 {
        scan_depths_only(bytes, n_ind, depths);
        return mark_all_columns(bytes, n_ind, presence);
    }
    let len = bytes.len();
    let mut pos = 0usize;
    let mut col = 0usize;
    let mut count = 0u32;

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
    if min_depth == 0 {
        return n_individuals > 0;
    }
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
    use crate::bitset::BitsetRow;
    use crate::io::table_io::fast_parse_u16;
    use proptest::prelude::*;

    /// The plain reading of the depth columns: split at tabs, parse each field,
    /// compare. A column that the row does not have is absent with depth 0.
    fn plain_columns(bytes: &[u8], n_ind: usize, min_depth: u16) -> (Vec<u16>, Vec<bool>) {
        let mut depths = vec![0_u16; n_ind];
        let mut present = vec![false; n_ind];
        let fields = bytes.split(|&byte| byte == b'\t').take(n_ind);
        for (col, field) in fields.enumerate() {
            depths[col] = fast_parse_u16(field);
            present[col] = depths[col] >= min_depth;
        }
        (depths, present)
    }

    fn bits(row: &BitsetRow, n_ind: usize) -> Vec<bool> {
        (0..n_ind).map(|col| row.is_set(col)).collect()
    }

    /// Compare every scanner with the plain reading of the same bytes.
    fn check_scanners(bytes: &[u8], n_ind: usize, min_depth: u16) -> Result<(), TestCaseError> {
        let (depths, present) = plain_columns(bytes, n_ind, min_depth);
        let count = present.iter().filter(|&&p| p).count() as u32;

        let mut row = BitsetRow::new(n_ind as u16);
        if min_depth == 1 {
            let n = scan_presence_d1(bytes, n_ind, &mut row);
            prop_assert_eq!(n, count, "scan_presence_d1 count");
            prop_assert_eq!(bits(&row, n_ind), present.clone(), "scan_presence_d1 bits");
            prop_assert_eq!(row.count_total(), count, "scan_presence_d1 extra bits");
            row.clear();
        }

        let n = scan_presence_min_depth(bytes, n_ind, min_depth, &mut row);
        prop_assert_eq!(n, count, "scan_presence_min_depth count");
        prop_assert_eq!(
            bits(&row, n_ind),
            present.clone(),
            "scan_presence_min_depth bits"
        );
        prop_assert_eq!(
            row.count_total(),
            count,
            "scan_presence_min_depth extra bits"
        );
        row.clear();

        // Values of an earlier row must not survive in the reused buffer.
        let mut found = vec![4_242_u16; n_ind];
        let n = scan_depths_and_presence(bytes, n_ind, min_depth, &mut found, &mut row);
        prop_assert_eq!(n, count, "scan_depths_and_presence count");
        prop_assert_eq!(&found, &depths, "scan_depths_and_presence depths");
        prop_assert_eq!(bits(&row, n_ind), present, "scan_depths_and_presence bits");
        prop_assert_eq!(
            row.count_total(),
            count,
            "scan_depths_and_presence extra bits"
        );

        let mut found = vec![4_242_u16; n_ind];
        scan_depths_only(bytes, n_ind, &mut found);
        prop_assert_eq!(&found, &depths, "scan_depths_only depths");

        let mut line = b"7\tACGT\t".to_vec();
        let tab2 = line.len() - 1;
        line.extend_from_slice(bytes);
        prop_assert_eq!(
            any_depth_field_present(&line, tab2, n_ind, min_depth),
            count > 0,
            "any_depth_field_present"
        );
        Ok(())
    }

    /// One depth field. `zeros` sets how often it is a single `0`.
    fn field(zeros: u32) -> impl Strategy<Value = String> {
        prop_oneof![
            zeros => Just("0".to_string()),
            2 => Just(String::new()),
            2 => "0{2,6}",
            2 => "0{1,3}[1-9][0-9]{0,3}",
            6 => "[1-9][0-9]{0,2}",
            2 => "[0-9]{4,12}",
            1 => prop::sample::select(vec!["65534", "65535", "65536", "655349", "4294967296"])
                .prop_map(str::to_string),
            2 => "[0-9]{0,3}[/:a.+ -][0-9]{0,3}",
            1 => "[^\t\r\n]{1,4}",
        ]
    }

    fn min_depths() -> impl Strategy<Value = u16> {
        prop::sample::select(vec![0_u16, 1, 2, 5, 10, 11, 100, 1_000, u16::MAX])
    }

    proptest! {
        #![proptest_config(ProptestConfig::with_cases(1_024))]

        /// Rows with every kind of field, shorter and longer than the header.
        #[test]
        fn scanners_match_the_plain_parser_on_mixed_rows(
            fields in prop::collection::vec(field(12), 0..=80),
            n_ind in 0_usize..=80,
            min_depth in min_depths(),
        ) {
            check_scanners(fields.join("\t").as_bytes(), n_ind, min_depth)?;
        }

        /// Rows as a RAD table has them, with long runs of zeros.
        #[test]
        fn scanners_match_the_plain_parser_on_sparse_rows(
            fields in prop::collection::vec(field(400), 0..=200),
            n_ind in 0_usize..=200,
            min_depth in min_depths(),
        ) {
            check_scanners(fields.join("\t").as_bytes(), n_ind, min_depth)?;
        }

        /// Digits, tabs and neighbours of the digits in any order.
        #[test]
        fn scanners_match_the_plain_parser_on_raw_bytes(
            bytes in "[0019\t\t/:]{0,90}",
            n_ind in 0_usize..=70,
            min_depth in min_depths(),
        ) {
            check_scanners(bytes.as_bytes(), n_ind, min_depth)?;
        }

        /// The pieces join to the input, end after a newline and are not larger than needed.
        #[cfg(feature = "parallel")]
        #[test]
        fn chunks_cover_the_table_and_never_split_a_row(
            rows in prop::collection::vec("[0-9\t]{0,20}\r?\n", 0..=40),
            last in "[0-9\t]{0,20}",
            target in 0_usize..=120,
        ) {
            let table = rows.concat() + &last;
            let chunks = line_aligned_chunks(table.as_bytes(), target);
            prop_assert_eq!(chunks.concat(), table.as_bytes());
            for (index, chunk) in chunks.iter().enumerate() {
                prop_assert!(!chunk.is_empty());
                if index + 1 < chunks.len() {
                    prop_assert_eq!(chunk.last(), Some(&b'\n'));
                }
                let before_last_row = chunk[..chunk.len() - 1]
                    .iter()
                    .rposition(|&byte| byte == b'\n')
                    .map_or(0, |at| at + 1);
                prop_assert!(before_last_row <= target);
            }
        }
    }

    /// A row that ends with each short field, at every number of zeros before it.
    #[test]
    fn scanners_match_the_plain_parser_at_every_offset() {
        for zeros in 0..=70 {
            for last in ["", "0", "00", "1", "9", "10", "0\t", "3\t", "x", "0x"] {
                let bytes = format!("{}{last}", "0\t".repeat(zeros));
                for n_ind in [zeros, zeros + 1, zeros + 2] {
                    for min_depth in [0, 1, 2, 10] {
                        check_scanners(bytes.as_bytes(), n_ind, min_depth).unwrap_or_else(|e| {
                            panic!("{bytes:?}, {n_ind} columns, depth {min_depth}: {e}")
                        });
                    }
                }
            }
        }
    }
}
