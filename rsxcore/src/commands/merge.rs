// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! External sort-merge for marker depth tables.
//!
//! Bounded-memory merge of multiple marker tables using chunked external sort:
//! 1. Read all input files, buffer entries in memory (configurable limit)
//! 2. When buffer full: sort by packed sequence, write lz4-compressed temp file
//! 3. K-way merge from sorted temp files, coalesce equal sequences
//! 4. Write merged TSV output
//!
//! Memory usage: ~500MB regardless of dataset size (75M+ sequences supported).

use crate::io::seq_reader::{PackedDnaKey, pack_2bit_key, unpack_2bit_into};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap, HashSet};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Arguments for `merge`.
pub struct MergeParams {
    /// Marker depth tables. A sample keeps the column of its first occurrence.
    pub input_files: Vec<String>,
    /// Path of the file to write.
    pub output_file_path: String,
    /// Rows held in memory before a sorted chunk is written.
    pub buffer_size: Option<usize>,
    /// When true, write Parquet instead of a TSV depth table.
    pub output_parquet: bool,
}

/// A single merge entry: one input line's contribution.
#[derive(Clone)]
struct MergeEntry {
    packed_seq: PackedDnaKey,
    sample_offset: u32,
    depths: Vec<u16>,
}

/// Wrapper for BinaryHeap (min-heap via Reverse ordering).
struct HeapEntry {
    entry: MergeEntry,
    chunk_idx: usize,
}

impl PartialEq for HeapEntry {
    fn eq(&self, other: &Self) -> bool {
        self.entry.packed_seq.as_slice() == other.entry.packed_seq.as_slice()
    }
}

impl Eq for HeapEntry {}

impl PartialOrd for HeapEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for HeapEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reversed for min-heap
        other
            .entry
            .packed_seq
            .as_slice()
            .cmp(self.entry.packed_seq.as_slice())
    }
}

/// Run the command from the paths in `params`.
pub fn run(params: &MergeParams) -> Result<(), Box<dyn std::error::Error>> {
    let n_inputs = params.input_files.len();
    if n_inputs == 0 {
        return Err("merge: at least one input table is required".into());
    }
    let buffer_limit = params
        .buffer_size
        .unwrap_or(crate::defaults::merge::BUFFER_SIZE);
    eprintln!(
        "Merging {} marker tables (buffer: {} entries)...",
        n_inputs, buffer_limit
    );

    // Phase 1: read headers
    let mut all_samples: Vec<String> = Vec::new();
    let mut file_widths = Vec::new();
    let mut by_name = HashMap::new();
    let mut sample_columns = Vec::new();
    let mut sample_offsets: Vec<u32> = Vec::new();

    for (i, path) in params.input_files.iter().enumerate() {
        let file = std::fs::File::open(path).map_err(|error| {
            format!("merge: cannot open input {path}: {error}. Expected a marker depth table")
        })?;
        let reader = BufReader::new(file);
        let mut lines = reader.lines();

        let first_line = lines.next().ok_or_else(|| {
            format!(
                "merge: {path} is empty. Expected a marker depth table starting with '#Number of markers : N' and a header 'id\\tsequence\\t<individual>...'"
            )
        })??;
        // The count comment is optional. `TableHeader` already treats a file
        // that starts at `id\tsequence` as a valid table; consuming that line
        // as the comment turned the first marker into the sample header.
        let (n_markers, header_line) = if first_line.starts_with('#') {
            let n_markers: u64 = first_line
                .split(':')
                .nth(1)
                .map(|s| s.trim().parse().unwrap_or(0))
                .unwrap_or(0);
            let header_line = lines.next().ok_or_else(|| {
                format!(
                    "merge: {path} has no header row after the comment line. Expected 'id\\tsequence\\t<individual>...'"
                )
            })??;
            (n_markers, header_line)
        } else {
            (0, first_line)
        };
        let parts: Vec<&str> = header_line.split('\t').collect();
        if parts.len() < 2 {
            return Err(
                format!("marker table {path} is missing the id and sequence columns").into(),
            );
        }
        let samples = &parts[2..];
        if samples.is_empty() {
            return Err(format!("merge: no sample columns in {path}").into());
        }

        eprintln!(
            "  Input {}: {} ({} samples, {} markers)",
            i + 1,
            Path::new(path)
                .file_name()
                .unwrap_or_default()
                .to_string_lossy(),
            samples.len(),
            n_markers
        );

        let offset = u32::try_from(sample_columns.len())
            .map_err(|_| format!("merge sample offset exceeds u32::MAX while reading {path}"))?;
        sample_offsets.push(offset);
        file_widths.push(samples.len());
        let mut seen = HashSet::with_capacity(samples.len());
        for &name in samples {
            if name.trim().is_empty() || !seen.insert(name) {
                return Err(format!("merge: empty or duplicate sample '{name}' in {path}").into());
            }
            // A name can occur at different positions in several libraries.
            let column = *by_name.entry(name.to_owned()).or_insert_with(|| {
                all_samples.push(name.to_owned());
                all_samples.len() - 1
            });
            sample_columns.push(column);
        }
    }

    let total_samples = all_samples.len();
    eprintln!("  Total samples: {}", total_samples);

    // Phase 2: read all files, buffer entries, sort + flush to temp files
    let mut buffer: Vec<MergeEntry> = Vec::with_capacity(buffer_limit);
    let temp_dir = MergeTempDir::new()?;
    let mut chunk_paths: Vec<std::path::PathBuf> = Vec::new();
    let mut total_lines = 0u64;

    let mut line_buf: Vec<u8> = Vec::with_capacity(4096);

    for (i, path) in params.input_files.iter().enumerate() {
        let n_samples_this = file_widths[i];
        let offset = sample_offsets[i];
        eprintln!("  Reading input {}...", i + 1);

        let file = std::fs::File::open(path)?;
        let mut reader = BufReader::with_capacity(1 << 20, file);

        loop {
            line_buf.clear();
            let n_read = reader.read_until(b'\n', &mut line_buf)?;
            if n_read == 0 {
                break;
            }
            let mut line = line_buf.as_slice();
            while let Some(&b) = line.last() {
                if b == b'\n' || b == b'\r' {
                    line = &line[..line.len() - 1];
                } else {
                    break;
                }
            }
            if line.is_empty() || line[0] == b'#' || line.starts_with(b"id\tsequence\t") {
                continue;
            }

            let Some(tab1) = memchr::memchr(b'\t', line) else {
                return Err(format!("merge: missing sequence and depths in {path}").into());
            };
            let rest = &line[tab1 + 1..];
            let (seq_bytes, depths_bytes) = match memchr::memchr(b'\t', rest) {
                Some(tab2) => (&rest[..tab2], &rest[tab2 + 1..]),
                None => (rest, &[][..]),
            };

            let mut depths = Vec::with_capacity(n_samples_this);
            let mut pos = 0usize;
            let dlen = depths_bytes.len();
            while pos < dlen && depths.len() < n_samples_this {
                // Fast-path "0\t" / trailing "0"
                let b0 = depths_bytes[pos];
                if b0 == b'0' && (pos + 1 == dlen || depths_bytes[pos + 1] == b'\t') {
                    depths.push(0);
                    pos += 2;
                    continue;
                }
                let start = pos;
                let end = match memchr::memchr(b'\t', &depths_bytes[start..]) {
                    Some(rel) => start + rel,
                    None => dlen,
                };
                depths.push(crate::io::table_io::fast_parse_u16(
                    &depths_bytes[start..end],
                ));
                pos = end + 1;
            }

            if seq_bytes.is_empty() || depths.len() != n_samples_this || pos != dlen + 1 {
                return Err(format!(
                    "merge: expected a sequence and {n_samples_this} depths in {path}"
                )
                .into());
            }

            buffer.push(MergeEntry {
                packed_seq: pack_2bit_key(seq_bytes),
                sample_offset: offset,
                depths,
            });

            total_lines += 1;

            if buffer.len() >= buffer_limit {
                let chunk_path = flush_chunk(&mut buffer, &temp_dir, chunk_paths.len())?;
                chunk_paths.push(chunk_path);
                eprintln!(
                    "    Flushed chunk {} ({} total lines so far)",
                    chunk_paths.len(),
                    total_lines
                );
            }
        }
    }

    // Flush remaining buffer
    if !buffer.is_empty() {
        let n = buffer.len();
        let chunk_path = flush_chunk(&mut buffer, &temp_dir, chunk_paths.len())?;
        chunk_paths.push(chunk_path);
        eprintln!(
            "    Flushed final chunk {} ({} entries)",
            chunk_paths.len(),
            n
        );
    }
    drop(buffer);

    eprintln!(
        "  Sort phase done: {} total lines, {} chunks",
        total_lines,
        chunk_paths.len()
    );

    // Phase 3: k-way merge
    let mut chunk_readers: Vec<ChunkReader> = chunk_paths
        .iter()
        .map(|p| ChunkReader::open(p))
        .collect::<Result<Vec<_>, _>>()?;

    let mut heap = BinaryHeap::new();
    for (idx, reader) in chunk_readers.iter_mut().enumerate() {
        if let Some(entry) = reader.next_entry()? {
            heap.push(HeapEntry {
                entry,
                chunk_idx: idx,
            });
        }
    }

    // Phase 3 output: choose TSV or Parquet
    if params.output_parquet {
        eprintln!("  Writing Parquet {}...", params.output_file_path);
        let mut row_iter = KWayMergeIter::new(heap, chunk_readers, total_samples, sample_columns);
        crate::commands::merge_parquet::write_parquet(
            &params.output_file_path,
            &all_samples,
            &mut row_iter,
        )?;
        if let Some(error) = row_iter.read_error {
            return Err(error.into());
        }
        eprintln!("  Done (Parquet output)");
        return Ok(());
    }

    eprintln!("  Writing {}...", params.output_file_path);
    let out_file = std::fs::File::create(&params.output_file_path)?;
    let mut writer = BufWriter::with_capacity(1 << 20, out_file);

    writeln!(writer, "#Number of markers : {:<20}", 0)?;
    write!(writer, "id\tsequence")?;
    for s in &all_samples {
        write!(writer, "\t{}", s)?;
    }
    writeln!(writer)?;

    let mut current_seq: Option<PackedDnaKey> = None;
    let mut current_depths = vec![0u16; total_samples];
    let mut seq_scratch = Vec::with_capacity(256);
    let mut line_scratch = Vec::with_capacity(256 + total_samples * 4);
    let mut n_merged = 0u64;

    while let Some(top) = heap.pop() {
        let entry = top.entry;
        let chunk_idx = top.chunk_idx;

        let is_new = match &current_seq {
            Some(seq) => seq.as_slice() != entry.packed_seq.as_slice(),
            None => true,
        };

        if is_new {
            if let Some(ref seq) = current_seq {
                write_merged_row(
                    &mut writer,
                    n_merged,
                    seq.as_slice(),
                    &current_depths,
                    &mut seq_scratch,
                    &mut line_scratch,
                )?;
                n_merged += 1;
                current_depths.fill(0);

                if n_merged.is_multiple_of(5_000_000) {
                    eprintln!("    Written {} merged markers", n_merged);
                }
            }
            current_seq = Some(entry.packed_seq);
        }

        add_depths(
            &mut current_depths,
            &sample_columns,
            entry.sample_offset,
            &entry.depths,
        )?;

        if let Some(next) = chunk_readers[chunk_idx].next_entry()? {
            heap.push(HeapEntry {
                entry: next,
                chunk_idx,
            });
        }
    }

    if let Some(ref seq) = current_seq {
        write_merged_row(
            &mut writer,
            n_merged,
            seq.as_slice(),
            &current_depths,
            &mut seq_scratch,
            &mut line_scratch,
        )?;
        n_merged += 1;
    }

    writer.flush()?;
    drop(writer);

    fix_header_count(&params.output_file_path, n_merged)?;

    eprintln!(
        "  Done: {} merged markers x {} samples -> {}",
        n_merged, total_samples, params.output_file_path
    );
    Ok(())
}

fn push_u16(buf: &mut Vec<u8>, mut value: u16) {
    if value < 10 {
        buf.push(b'0' + value as u8);
        return;
    }
    let mut tmp = [0_u8; 5];
    let mut index = 5;
    loop {
        index -= 1;
        tmp[index] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    buf.extend_from_slice(&tmp[index..]);
}

fn push_u64(buf: &mut Vec<u8>, mut value: u64) {
    let mut tmp = [0_u8; 20];
    let mut index = 20;
    loop {
        index -= 1;
        tmp[index] = b'0' + (value % 10) as u8;
        value /= 10;
        if value == 0 {
            break;
        }
    }
    buf.extend_from_slice(&tmp[index..]);
}

fn write_merged_row(
    writer: &mut impl Write,
    id: u64,
    packed_seq: &[u8],
    depths: &[u16],
    seq_scratch: &mut Vec<u8>,
    line_scratch: &mut Vec<u8>,
) -> std::io::Result<()> {
    unpack_2bit_into(packed_seq, seq_scratch);
    line_scratch.clear();
    push_u64(line_scratch, id);
    line_scratch.push(b'\t');
    line_scratch.extend_from_slice(seq_scratch);
    for &d in depths {
        line_scratch.push(b'\t');
        push_u16(line_scratch, d);
    }
    line_scratch.push(b'\n');
    writer.write_all(line_scratch)
}

/// The offset addresses the concatenated input headers, including repeated names.
fn add_depths(
    output: &mut [u16],
    columns: &[usize],
    offset: u32,
    depths: &[u16],
) -> std::io::Result<()> {
    let mapping = columns
        .get(offset as usize..)
        .and_then(|rest| rest.get(..depths.len()))
        .ok_or_else(|| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                "invalid sample offset in merge chunk",
            )
        })?;
    for (&column, &depth) in mapping.iter().zip(depths) {
        output[column] = output[column].saturating_add(depth);
    }
    Ok(())
}

/// Iterator adapter for the k-way merge that yields (id, packed_seq, depths).
struct KWayMergeIter {
    heap: BinaryHeap<HeapEntry>,
    chunk_readers: Vec<ChunkReader>,
    sample_columns: Vec<usize>,
    read_error: Option<std::io::Error>,
    current_seq: Option<PackedDnaKey>,
    current_depths: Vec<u16>,
    n_emitted: u64,
}

impl KWayMergeIter {
    fn new(
        heap: BinaryHeap<HeapEntry>,
        chunk_readers: Vec<ChunkReader>,
        total_samples: usize,
        sample_columns: Vec<usize>,
    ) -> Self {
        KWayMergeIter {
            heap,
            chunk_readers,
            sample_columns,
            read_error: None,
            current_seq: None,
            current_depths: vec![0u16; total_samples],
            n_emitted: 0,
        }
    }
}

impl Iterator for KWayMergeIter {
    type Item = (u64, Vec<u8>, Vec<u16>);

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            let top = self.heap.pop();

            match top {
                Some(top) => {
                    let entry = top.entry;
                    let chunk_idx = top.chunk_idx;

                    let is_new = match &self.current_seq {
                        Some(seq) => seq.as_slice() != entry.packed_seq.as_slice(),
                        None => true,
                    };

                    let emit = if is_new {
                        if let Some(seq) = self.current_seq.take() {
                            let depths = self.current_depths.clone();
                            let id = self.n_emitted;
                            self.n_emitted += 1;
                            self.current_depths.fill(0);
                            Some((id, seq.as_slice().to_vec(), depths))
                        } else {
                            None
                        }
                    } else {
                        None
                    };

                    if is_new {
                        self.current_seq = Some(entry.packed_seq);
                    }

                    if let Err(error) = add_depths(
                        &mut self.current_depths,
                        &self.sample_columns,
                        entry.sample_offset,
                        &entry.depths,
                    ) {
                        self.read_error = Some(error);
                        return None;
                    }
                    match self.chunk_readers[chunk_idx].next_entry() {
                        Ok(Some(entry)) => self.heap.push(HeapEntry { entry, chunk_idx }),
                        Ok(None) => {}
                        Err(error) => {
                            self.read_error = Some(error);
                            return None;
                        }
                    }

                    if emit.is_some() {
                        return emit;
                    }
                }
                None => {
                    // Heap exhausted -- emit last sequence if any
                    if let Some(seq) = self.current_seq.take() {
                        let depths = self.current_depths.clone();
                        let id = self.n_emitted;
                        self.n_emitted += 1;
                        return Some((id, seq.as_slice().to_vec(), depths));
                    }
                    return None;
                }
            }
        }
    }
}

fn fix_header_count(path: &str, count: u64) -> std::io::Result<()> {
    use std::io::{Seek, SeekFrom};
    let mut file = std::fs::OpenOptions::new().write(true).open(path)?;
    file.seek(SeekFrom::Start(0))?;
    write!(file, "#Number of markers : {:<20}", count)?;
    Ok(())
}

// === Chunk I/O: sort buffer -> lz4 compressed temp file ===

/// Lightweight RAII temporary directory so `merge` does not require `tempfile`
/// (which pulls `rustix`/`linux-raw-sys`/`windows-sys` into CRAN/minimal builds).
struct MergeTempDir {
    path: std::path::PathBuf,
}

impl MergeTempDir {
    fn new() -> std::io::Result<Self> {
        use std::sync::atomic::{AtomicU64, Ordering};
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let base = std::env::temp_dir();
        let pid = std::process::id();
        for _ in 0..1024 {
            let seq = COUNTER.fetch_add(1, Ordering::Relaxed);
            let candidate = base.join(format!("rsx-merge-{pid}-{seq}"));
            match std::fs::create_dir(&candidate) {
                Ok(()) => return Ok(Self { path: candidate }),
                Err(err) if err.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(err) => return Err(err),
            }
        }
        Err(std::io::Error::new(
            std::io::ErrorKind::AlreadyExists,
            "failed to create unique temporary directory for rsx merge",
        ))
    }

    fn path(&self) -> &std::path::Path {
        &self.path
    }
}

impl Drop for MergeTempDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.path);
    }
}

fn flush_chunk(
    buffer: &mut Vec<MergeEntry>,
    temp_dir: &MergeTempDir,
    chunk_idx: usize,
) -> Result<std::path::PathBuf, Box<dyn std::error::Error>> {
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        buffer.par_sort_unstable_by(|a, b| a.packed_seq.as_slice().cmp(b.packed_seq.as_slice()));
    }
    #[cfg(not(feature = "parallel"))]
    buffer.sort_unstable_by(|a, b| a.packed_seq.as_slice().cmp(b.packed_seq.as_slice()));

    let chunk_path = temp_dir.path().join(format!("chunk_{:04}.lz4", chunk_idx));
    let file = std::fs::File::create(&chunk_path)?;
    let mut encoder = lz4_flex::frame::FrameEncoder::new(BufWriter::with_capacity(1 << 18, file));
    let mut raw_buf = Vec::with_capacity(512);

    for entry in buffer.iter() {
        write_entry(&mut encoder, entry, &mut raw_buf)?;
    }

    encoder.finish()?;
    buffer.clear();
    Ok(chunk_path)
}

/// Binary format: [seq_len:u32][packed_seq][offset:u32][n_depths:u32][depths:u16*n]
///
/// Lengths are u32 because a u16 count wraps at 65536 samples: the writer
/// still emits every depth, and the reader then walks off the next record.
fn write_entry(
    w: &mut impl Write,
    entry: &MergeEntry,
    raw_buf: &mut Vec<u8>,
) -> std::io::Result<()> {
    let seq = entry.packed_seq.as_slice();
    let seq_len = u32::try_from(seq.len()).map_err(|_| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "packed sequence longer than u32::MAX",
        )
    })?;
    let n_depths = u32::try_from(entry.depths.len()).map_err(|_| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "depth vector longer than u32::MAX",
        )
    })?;
    raw_buf.clear();
    raw_buf.reserve(12 + seq.len() + entry.depths.len() * 2);
    raw_buf.extend_from_slice(&seq_len.to_le_bytes());
    raw_buf.extend_from_slice(seq);
    raw_buf.extend_from_slice(&entry.sample_offset.to_le_bytes());
    raw_buf.extend_from_slice(&n_depths.to_le_bytes());
    for &d in &entry.depths {
        raw_buf.extend_from_slice(&d.to_le_bytes());
    }
    w.write_all(raw_buf)
}

fn read_u32(r: &mut impl Read) -> std::io::Result<Option<u32>> {
    let mut buf = [0u8; 4];
    match r.read_exact(&mut buf) {
        Ok(()) => Ok(Some(u32::from_le_bytes(buf))),
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => Ok(None),
        Err(e) => Err(e),
    }
}

fn read_entry(r: &mut impl Read, scratch: &mut Vec<u8>) -> std::io::Result<Option<MergeEntry>> {
    let Some(seq_len) = read_u32(r)? else {
        return Ok(None);
    };
    let seq_len = seq_len as usize;

    scratch.resize(seq_len, 0);
    r.read_exact(scratch)?;
    let packed_seq = PackedDnaKey::from_bytes(scratch);

    let mut hdr = [0u8; 8];
    r.read_exact(&mut hdr).map_err(|e| {
        if e.kind() == std::io::ErrorKind::UnexpectedEof {
            std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                "truncated merge chunk while reading offset/depth count",
            )
        } else {
            e
        }
    })?;
    let sample_offset = u32::from_le_bytes([hdr[0], hdr[1], hdr[2], hdr[3]]);
    let n_depths = u32::from_le_bytes([hdr[4], hdr[5], hdr[6], hdr[7]]) as usize;

    let n_bytes = n_depths * 2;
    scratch.resize(n_bytes, 0);
    r.read_exact(scratch)?;
    let mut depths = Vec::with_capacity(n_depths);
    for &chunk in scratch.as_chunks::<2>().0 {
        depths.push(u16::from_le_bytes(chunk));
    }

    Ok(Some(MergeEntry {
        packed_seq,
        sample_offset,
        depths,
    }))
}

struct ChunkReader {
    reader: lz4_flex::frame::FrameDecoder<BufReader<std::fs::File>>,
    scratch: Vec<u8>,
}

impl ChunkReader {
    fn open(path: &std::path::Path) -> std::io::Result<Self> {
        let file = std::fs::File::open(path)?;
        let reader = lz4_flex::frame::FrameDecoder::new(BufReader::with_capacity(1 << 18, file));
        Ok(ChunkReader {
            reader,
            scratch: Vec::with_capacity(512),
        })
    }

    fn next_entry(&mut self) -> std::io::Result<Option<MergeEntry>> {
        read_entry(&mut self.reader, &mut self.scratch)
    }
}
