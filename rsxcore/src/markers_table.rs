// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Bounded, line-aligned streaming over marker depth tables.
//!
//! Key optimizations:
//! - Reuse a byte buffer for complete rows, including long marker sequences
//! - memchr-based line and field iteration
//! - Specialized parser paths for presence-only, depth-only, and full marker rows
//! - Bitset presence tracking via popcount
//! - Optional parallel chunk processing behind the `parallel` feature

use crate::bitset::BitsetRow;
use crate::marker::Marker;
use crate::popmap::Popmap;

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom};
use std::ops::ControlFlow;
use std::path::Path;
use std::sync::Mutex;
use std::time::SystemTime;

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

/// Streaming view over a marker depth table in TSV format.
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
    file: Mutex<File>,
    data_start: u64,
    len: u64,
    modified: Option<SystemTime>,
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
        use crate::io::table_io::TableHeader;

        let mut file = TableHeader::open_file(path)?;
        let metadata = file.metadata()?;
        let mut tested = None;
        let mut reader = BufReader::new(&mut file);
        let header = TableHeader::read_from(path, &mut reader, |line| {
            tested = tested.or_else(|| tested_before(line.as_bytes()));
        })?;
        let data_start = reader.stream_position()?;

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

        let n_individuals = header.n_individuals;

        Ok(MarkersTableStream {
            header,
            groups,
            config,
            file: Mutex::new(file),
            len: metadata.len(),
            modified: metadata.modified().ok(),
            data_start,
            n_individuals,
            tested_before: tested,
        })
    }

    /// Keep the same descriptor through every pass. A caller can replace the
    /// path or truncate the input while a callback runs. The callback borrows
    /// owned bytes, and a change in length or modification time fails the pass.
    fn batches(&self, visit: impl FnMut(&[u8]) -> io::Result<()>) -> io::Result<()> {
        let target = if cfg!(feature = "parallel") {
            32 << 20
        } else {
            4 << 20
        };
        self.read_batches(target, visit)
    }

    fn read_batches(
        &self,
        target: u64,
        mut visit: impl FnMut(&[u8]) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut offset = self.data_start;
        let mut data = Vec::new();
        loop {
            {
                // Only the cursor is shared. Release it before invoking the
                // visitor, which may itself need an independent pass.
                let mut file = self
                    .file
                    .lock()
                    .map_err(|_| io::Error::other("marker table lock poisoned"))?;
                let metadata = file.metadata()?;
                if metadata.len() != self.len
                    || metadata.modified().ok() != self.modified
                    || offset > self.len
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "marker table changed during analysis",
                    ));
                }
                if offset == self.len {
                    return Ok(());
                }
                file.seek(SeekFrom::Start(offset))?;
                let remaining = self.len - offset;
                let mut reader = BufReader::new((&mut *file).take(remaining));
                data.resize(remaining.min(target) as usize, 0);
                reader.read_exact(&mut data)?;
                if data.last() != Some(&b'\n') {
                    reader.read_until(b'\n', &mut data)?;
                }
                offset += data.len() as u64;
            }
            visit(&data)?;
        }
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
        let mut total = 0;
        self.batches(|data| {
            #[cfg(feature = "parallel")]
            if should_use_parallel(data.len()) {
                total += line_aligned_chunks(data, 1 << 20)
                    .par_iter()
                    .map(|chunk| self.count_present_slice(chunk))
                    .sum::<u64>();
                return Ok(());
            }
            total += self.count_present_slice(data);
            Ok(())
        })?;
        Ok(total)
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
            if any_carrier(&line[tab2 + 1..], n_individuals, min_depth) {
                n += 1;
            }
        });
        n
    }

    /// Process all markers. Uses fast path when sequence isn't needed.
    pub fn for_each<F>(&self, mut f: F) -> std::io::Result<()>
    where
        F: FnMut(&Marker),
    {
        self.batches(|data| self.dispatch_on_slice(data, &mut f))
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

    /// Path without id and sequence.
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
                scan_presence(&line[tab2 + 1..], n_ind, min_depth, &mut marker.presence)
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
                scan_presence(&line[tab2 + 1..], n_ind, min_depth, &mut marker.presence)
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
        P: Fn(&BitsetRow, u32) -> Option<K> + Send + Sync,
        M: Fn(K, &Marker) -> T + Send + Sync,
    {
        self.collect_batches(|chunk, local| {
            self.filter_map_presence_slice(chunk, &pred, &materialize, local);
            Ok(())
        })
    }

    #[cfg(feature = "parallel")]
    fn collect_batches<T: Send>(
        &self,
        collect: impl Fn(&[u8], &mut Vec<T>) -> io::Result<()> + Sync,
    ) -> io::Result<Vec<T>> {
        let mut out = Vec::new();
        self.batches(|data| {
            if !should_use_parallel(data.len()) {
                return collect(data, &mut out);
            }
            let parts: Vec<io::Result<Vec<T>>> = line_aligned_chunks(data, 1 << 20)
                .into_par_iter()
                .map(|chunk| {
                    let mut local = Vec::new();
                    collect(chunk, &mut local)?;
                    Ok(local)
                })
                .collect();
            for part in parts {
                out.append(&mut part?);
            }
            Ok(())
        })?;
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
        P: Fn(&BitsetRow, u32) -> Option<K>,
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
            marker.n_individuals =
                scan_presence(depth_bytes, n_ind, min_depth, &mut marker.presence);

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
    /// Splits each batch into ~1 MiB line-aligned chunks and processes them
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
        self.batches(|data| {
            if !should_use_parallel(data.len()) {
                return self.dispatch_on_slice(data, &f);
            }
            line_aligned_chunks(data, 1 << 20)
                .into_par_iter()
                .try_for_each(|chunk| self.process_slice_serial(chunk, &f))
        })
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
        self.collect_batches(|chunk, local| {
            self.dispatch_on_slice(chunk, |marker| {
                if let Some(item) = filter_map(marker) {
                    local.push(item);
                }
            })
        })
    }

    /// Internal dispatcher: run the appropriate specialized parser on a data slice,
    /// feeding every marker to the given visitor.
    fn dispatch_on_slice<F>(&self, slice: &[u8], mut visit: F) -> std::io::Result<()>
    where
        F: FnMut(&Marker),
    {
        if !self.config.store_sequence {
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
        let mut result = None;
        self.batches(|data| {
            let batch = if should_use_parallel(data.len()) {
                line_aligned_chunks(data, 1 << 20)
                    .into_par_iter()
                    .try_fold(
                        || init.clone(),
                        |mut local, chunk| {
                            self.dispatch_on_slice(chunk, |marker| fold(&mut local, marker))?;
                            Ok::<_, io::Error>(local)
                        },
                    )
                    .try_reduce(|| init.clone(), |left, right| Ok(reduce(left, right)))?
            } else {
                let mut local = init.clone();
                self.dispatch_on_slice(data, |marker| fold(&mut local, marker))?;
                local
            };
            result = Some(match result.take() {
                Some(total) => reduce(total, batch),
                None => batch,
            });
            Ok(())
        })?;
        Ok(result.unwrap_or(init))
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

/// Four absent individuals as they stand in the file.
const ABSENT: u64 = u64::from_le_bytes(*b"0\t0\t0\t0\t");

/// Move `pos` over columns that hold a single `0`, and return how many there are.
///
/// `pos` is at the start of a field. Eight bytes are compared at once. As long as they
/// are equal the step is fixed, so the processor can read ahead of the comparison. The
/// first byte that differs shows how many whole columns are left. The last few bytes of
/// a row are left to the caller.
#[inline(always)]
fn skip_absent(bytes: &[u8], pos: &mut usize) -> usize {
    let start = *pos;
    while let Some(word) = bytes[*pos..].first_chunk::<8>() {
        let differs = u64::from_le_bytes(*word) ^ ABSENT;
        if differs != 0 {
            *pos += 2 * (differs.trailing_zeros() / 16) as usize;
            break;
        }
        *pos += 8;
    }
    (*pos - start) / 2
}

/// Call `visit` with column and depth of each individual above depth 0, from left
/// to right, until it breaks.
///
/// Most columns of a RAD table are `0`, so runs of them are skipped eight bytes at a
/// time. The depth of every other field is what `fast_parse_u16` gives. Columns after
/// `n_ind` are not read.
#[inline(always)]
fn visit_carriers<F>(bytes: &[u8], n_ind: usize, mut visit: F)
where
    F: FnMut(usize, u16) -> ControlFlow<()>,
{
    let mut pos = 0usize;
    let mut col = 0usize;
    while pos < bytes.len() {
        if bytes[pos] == b'0' {
            col += skip_absent(bytes, &mut pos);
            if pos >= bytes.len() {
                return;
            }
        }
        if col >= n_ind {
            return;
        }
        let depth = parse_depth_inline(bytes, &mut pos);
        if depth > 0 && visit(col, depth).is_break() {
            return;
        }
        col += 1;
    }
}

/// Mark every column that the row has. At a threshold of 0 each field counts,
/// whatever it holds, and only columns missing at the end of a short row do not.
#[cold]
fn mark_all_columns(bytes: &[u8], n_ind: usize, presence: &mut BitsetRow) -> u32 {
    let fields = memchr::memchr_iter(b'\t', bytes).count() + 1;
    let columns = fields.min(n_ind);
    for col in 0..columns {
        presence.set(col);
    }
    columns as u32
}

/// Set the bit of each individual at or above `min_depth` and return their number.
#[inline(always)]
fn scan_presence(bytes: &[u8], n_ind: usize, min_depth: u16, presence: &mut BitsetRow) -> u32 {
    if min_depth == 0 {
        return mark_all_columns(bytes, n_ind, presence);
    }
    let mut count = 0u32;
    visit_carriers(bytes, n_ind, |col, depth| {
        if depth >= min_depth {
            presence.set(col);
            count += 1;
        }
        ControlFlow::Continue(())
    });
    count
}

/// [`scan_presence`] that also stores the depths. Columns that the row lacks get 0.
#[inline(always)]
fn scan_depths_and_presence(
    bytes: &[u8],
    n_ind: usize,
    min_depth: u16,
    depths: &mut [u16],
    presence: &mut BitsetRow,
) -> u32 {
    if min_depth == 0 {
        scan_depths_only(bytes, n_ind, depths);
        return mark_all_columns(bytes, n_ind, presence);
    }
    depths[..n_ind].fill(0);
    let mut count = 0u32;
    visit_carriers(bytes, n_ind, |col, depth| {
        depths[col] = depth;
        if depth >= min_depth {
            presence.set(col);
            count += 1;
        }
        ControlFlow::Continue(())
    });
    count
}

/// Store the depths of a row whose presence is known already.
#[inline(always)]
fn scan_depths_only(bytes: &[u8], n_ind: usize, depths: &mut [u16]) {
    depths[..n_ind].fill(0);
    visit_carriers(bytes, n_ind, |col, depth| {
        depths[col] = depth;
        ControlFlow::Continue(())
    });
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

/// Whether an individual reaches `min_depth`. Stops at the first one that does.
#[inline(always)]
fn any_carrier(bytes: &[u8], n_ind: usize, min_depth: u16) -> bool {
    if min_depth == 0 {
        return n_ind > 0;
    }
    let mut found = false;
    visit_carriers(bytes, n_ind, |_, depth| {
        if depth >= min_depth {
            found = true;
            return ControlFlow::Break(());
        }
        ControlFlow::Continue(())
    });
    found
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
    use crate::io::table_io::fast_parse_u16;
    use proptest::prelude::*;

    #[test]
    fn truncating_the_input_during_a_visit_returns_an_error() {
        let folder = tempfile::tempdir().unwrap();
        let path = folder.path().join("markers.tsv");
        std::fs::write(&path, "id\tsequence\ta\n1\tAC\t3\n2\tGT\t4\n").unwrap();
        let stream = MarkersTableStream::open(&path, None, ParserConfig::default()).unwrap();
        let mut visited = 0;
        let result = stream.for_each(|_| {
            visited += 1;
            if visited == 1 {
                assert_eq!(stream.count_markers().unwrap(), 2);
                File::create(&path).unwrap();
            }
        });
        assert_eq!(result.unwrap_err().kind(), io::ErrorKind::InvalidData);
        assert!(stream.count_markers().is_err());
    }

    #[test]
    fn visitors_share_the_same_header_and_keep_the_last_unterminated_row() {
        let folder = tempfile::tempdir().unwrap();
        let path = folder.path().join("markers.tsv");
        std::fs::write(
            &path,
            "#note\r\n#source:rsx-subset;n_markers:63\r\nid\tsequence\ta\r\nid\tAC\t2\r\n1\tGT\t4",
        )
        .unwrap();
        let stream = MarkersTableStream::open(&path, None, ParserConfig::default()).unwrap();
        assert_eq!(stream.n_tests(2), 63);
        assert_eq!(stream.count_markers().unwrap(), 2);
        let rows = b"id\tAC\t2\r\n1\tGT\t4";
        for target in 1..=rows.len() {
            let mut output = Vec::new();
            stream
                .read_batches(target as u64, |batch| {
                    assert!(!batch.is_empty());
                    output.extend_from_slice(batch);
                    if output.len() < rows.len() {
                        assert_eq!(batch.last(), Some(&b'\n'));
                    }
                    Ok(())
                })
                .unwrap();
            assert_eq!(output, rows);
        }
        let mut ids = Vec::new();
        stream.for_each(|m| ids.push(m.id.clone())).unwrap();
        assert_eq!(ids, ["id", "1"]);
    }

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
        let n = scan_presence(bytes, n_ind, min_depth, &mut row);
        prop_assert_eq!(n, count, "scan_presence count");
        prop_assert_eq!(bits(&row, n_ind), present.clone(), "scan_presence bits");
        prop_assert_eq!(row.count_total(), count, "scan_presence extra bits");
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

        prop_assert_eq!(
            any_carrier(bytes, n_ind, min_depth),
            count > 0,
            "any_carrier"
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
