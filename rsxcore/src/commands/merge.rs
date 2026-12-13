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

use crate::io::seq_reader::{pack_2bit, unpack_2bit};
use crate::io::table_io::fast_parse_u16;
use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Default: buffer 2M entries before flushing to disk (~400MB)
const DEFAULT_BUFFER_SIZE: usize = 2_000_000;

/// Arguments for `merge`.
pub struct MergeParams {
    /// Marker depth tables, in the order their individuals are concatenated.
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
    packed_seq: Vec<u8>,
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
        self.entry.packed_seq == other.entry.packed_seq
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
        other.entry.packed_seq.cmp(&self.entry.packed_seq)
    }
}

/// Run the command from the paths in `params`.
pub fn run(params: &MergeParams) -> Result<(), Box<dyn std::error::Error>> {
    let n_inputs = params.input_files.len();
    let buffer_limit = params.buffer_size.unwrap_or(DEFAULT_BUFFER_SIZE);
    eprintln!(
        "Merging {} marker tables (buffer: {} entries)...",
        n_inputs, buffer_limit
    );

    // Phase 1: read headers
    let mut all_samples: Vec<String> = Vec::new();
    let mut file_samples: Vec<Vec<String>> = Vec::new();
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
        let samples: Vec<String> = parts[2..].iter().map(|s| s.to_string()).collect();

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

        let offset = u32::try_from(all_samples.len())
            .map_err(|_| format!("merge sample offset exceeds u32::MAX while reading {path}"))?;
        sample_offsets.push(offset);
        all_samples.extend(samples.clone());
        file_samples.push(samples);
    }

    let total_samples = all_samples.len();
    eprintln!("  Total samples: {}", total_samples);

    // Phase 2: read all files, buffer entries, sort + flush to temp files
    let mut buffer: Vec<MergeEntry> = Vec::with_capacity(buffer_limit);
    let temp_dir = MergeTempDir::new()?;
    let mut chunk_paths: Vec<std::path::PathBuf> = Vec::new();
    let mut total_lines = 0u64;

    for (i, path) in params.input_files.iter().enumerate() {
        let n_samples_this = file_samples[i].len();
        let offset = sample_offsets[i];
        eprintln!("  Reading input {}...", i + 1);

        let file = std::fs::File::open(path)?;
        let reader = BufReader::with_capacity(1 << 20, file);

        for line in reader.lines() {
            let line = line?;
            if line.starts_with('#') || line.starts_with("id\t") {
                continue;
            }

            let mut parts = line.splitn(3, '\t');
            let _id = parts.next();
            let seq_str = match parts.next() {
                Some(s) => s,
                None => continue,
            };
            let depths_str = parts.next().unwrap_or("");

            let depths: Vec<u16> = depths_str
                .split('\t')
                .take(n_samples_this)
                .map(|s| fast_parse_u16(s.as_bytes()))
                .collect();

            buffer.push(MergeEntry {
                packed_seq: pack_2bit(seq_str.as_bytes()),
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
        let row_iter = KWayMergeIter::new(heap, chunk_readers, total_samples);
        crate::commands::merge_parquet::write_parquet(
            &params.output_file_path,
            &all_samples,
            row_iter,
        )?;
        let _n_merged = 0u64; // count tracked internally by parquet writer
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

    let mut current_seq: Option<Vec<u8>> = None;
    let mut current_depths = vec![0u16; total_samples];
    let mut n_merged = 0u64;

    while let Some(top) = heap.pop() {
        let entry = top.entry;
        let chunk_idx = top.chunk_idx;

        let is_new = match &current_seq {
            Some(seq) => *seq != entry.packed_seq,
            None => true,
        };

        if is_new {
            if let Some(ref seq) = current_seq {
                write_merged_row(&mut writer, n_merged, seq, &current_depths)?;
                n_merged += 1;
                current_depths.fill(0);

                if n_merged.is_multiple_of(5_000_000) {
                    eprintln!("    Written {} merged markers", n_merged);
                }
            }
            current_seq = Some(entry.packed_seq.clone());
        }

        let offset = entry.sample_offset as usize;
        for (j, &d) in entry.depths.iter().enumerate() {
            let col = offset + j;
            if col < total_samples {
                if current_depths[col] == 0 {
                    current_depths[col] = d;
                } else {
                    current_depths[col] = current_depths[col].saturating_add(d);
                }
            }
        }

        if let Some(next) = chunk_readers[chunk_idx].next_entry()? {
            heap.push(HeapEntry {
                entry: next,
                chunk_idx,
            });
        }
    }

    if let Some(ref seq) = current_seq {
        write_merged_row(&mut writer, n_merged, seq, &current_depths)?;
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

fn write_merged_row(
    writer: &mut impl Write,
    id: u64,
    packed_seq: &[u8],
    depths: &[u16],
) -> std::io::Result<()> {
    let unpacked = unpack_2bit(packed_seq);
    let seq_str = std::str::from_utf8(&unpacked).unwrap_or("?");
    write!(writer, "{}\t{}", id, seq_str)?;
    for &d in depths {
        write!(writer, "\t{d}")?;
    }
    writeln!(writer)
}

/// Iterator adapter for the k-way merge that yields (id, packed_seq, depths).
struct KWayMergeIter {
    heap: BinaryHeap<HeapEntry>,
    chunk_readers: Vec<ChunkReader>,
    total_samples: usize,
    current_seq: Option<Vec<u8>>,
    current_depths: Vec<u16>,
    n_emitted: u64,
}

impl KWayMergeIter {
    fn new(
        heap: BinaryHeap<HeapEntry>,
        chunk_readers: Vec<ChunkReader>,
        total_samples: usize,
    ) -> Self {
        KWayMergeIter {
            heap,
            chunk_readers,
            total_samples,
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
                        Some(seq) => *seq != entry.packed_seq,
                        None => true,
                    };

                    let emit = if is_new {
                        if let Some(seq) = self.current_seq.take() {
                            let depths = self.current_depths.clone();
                            let id = self.n_emitted;
                            self.n_emitted += 1;
                            self.current_depths.fill(0);
                            Some((id, seq, depths))
                        } else {
                            None
                        }
                    } else {
                        None
                    };

                    if is_new {
                        self.current_seq = Some(entry.packed_seq.clone());
                    }

                    let offset = entry.sample_offset as usize;
                    for (j, &d) in entry.depths.iter().enumerate() {
                        let col = offset + j;
                        if col < self.total_samples {
                            if self.current_depths[col] == 0 {
                                self.current_depths[col] = d;
                            } else {
                                self.current_depths[col] =
                                    self.current_depths[col].saturating_add(d);
                            }
                        }
                    }

                    if let Ok(Some(next)) = self.chunk_readers[chunk_idx].next_entry() {
                        self.heap.push(HeapEntry {
                            entry: next,
                            chunk_idx,
                        });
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
                        return Some((id, seq, depths));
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
    buffer.sort_unstable_by(|a, b| a.packed_seq.cmp(&b.packed_seq));

    let chunk_path = temp_dir.path().join(format!("chunk_{:04}.lz4", chunk_idx));
    let file = std::fs::File::create(&chunk_path)?;
    let mut encoder = lz4_flex::frame::FrameEncoder::new(BufWriter::new(file));

    for entry in buffer.iter() {
        write_entry(&mut encoder, entry)?;
    }

    encoder.finish()?;
    buffer.clear();
    Ok(chunk_path)
}

/// Binary format: [seq_len:u32][packed_seq][offset:u32][n_depths:u32][depths:u16*n]
///
/// Lengths are u32 because a u16 count wraps at 65536 samples: the writer
/// still emits every depth, and the reader then walks off the next record.
fn write_entry(w: &mut impl Write, entry: &MergeEntry) -> std::io::Result<()> {
    let seq_len = u32::try_from(entry.packed_seq.len()).map_err(|_| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "packed sequence longer than u32::MAX",
        )
    })?;
    w.write_all(&seq_len.to_le_bytes())?;
    w.write_all(&entry.packed_seq)?;
    w.write_all(&entry.sample_offset.to_le_bytes())?;
    let n_depths = u32::try_from(entry.depths.len()).map_err(|_| {
        std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "depth vector longer than u32::MAX",
        )
    })?;
    w.write_all(&n_depths.to_le_bytes())?;
    for &d in &entry.depths {
        w.write_all(&d.to_le_bytes())?;
    }
    Ok(())
}

fn read_u32(r: &mut impl Read) -> std::io::Result<Option<u32>> {
    let mut buf = [0u8; 4];
    match r.read_exact(&mut buf) {
        Ok(()) => Ok(Some(u32::from_le_bytes(buf))),
        Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => Ok(None),
        Err(e) => Err(e),
    }
}

fn read_entry(r: &mut impl Read) -> std::io::Result<Option<MergeEntry>> {
    let Some(seq_len) = read_u32(r)? else {
        return Ok(None);
    };
    let seq_len = seq_len as usize;

    let mut packed_seq = vec![0u8; seq_len];
    r.read_exact(&mut packed_seq)?;

    let sample_offset = read_u32(r)?.ok_or_else(|| {
        std::io::Error::new(
            std::io::ErrorKind::UnexpectedEof,
            "truncated merge chunk while reading the sample offset",
        )
    })?;

    let n_depths = read_u32(r)?.ok_or_else(|| {
        std::io::Error::new(
            std::io::ErrorKind::UnexpectedEof,
            "truncated merge chunk while reading the depth count",
        )
    })? as usize;

    let mut depths = vec![0u16; n_depths];
    let mut buf2 = [0u8; 2];
    for d in &mut depths {
        r.read_exact(&mut buf2)?;
        *d = u16::from_le_bytes(buf2);
    }

    Ok(Some(MergeEntry {
        packed_seq,
        sample_offset,
        depths,
    }))
}

struct ChunkReader {
    reader: lz4_flex::frame::FrameDecoder<BufReader<std::fs::File>>,
}

impl ChunkReader {
    fn open(path: &std::path::Path) -> std::io::Result<Self> {
        let file = std::fs::File::open(path)?;
        let reader = lz4_flex::frame::FrameDecoder::new(BufReader::new(file));
        Ok(ChunkReader { reader })
    }

    fn next_entry(&mut self) -> std::io::Result<Option<MergeEntry>> {
        read_entry(&mut self.reader)
    }
}
