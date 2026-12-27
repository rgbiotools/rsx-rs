// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `process` command: create marker depth table from demultiplexed reads.
//!
//! Each file is counted on its own, then the per-individual maps are merged by
//! hash shard (no per-key lock). Sequences are stored as 2-bit packed DNA.

use crate::io::seq_reader::{
    PackedDnaKey, count_sequences_packed, get_input_files, unpack_2bit_into,
};
use std::io::Write;
use std::path::Path;

/// Parameters for the `process` command.
pub struct ProcessParams {
    /// Directory of demultiplexed FASTA or FASTQ files.
    pub input_dir_path: String,
    /// Path of the file to write.
    pub output_file_path: String,
    /// Worker threads. See the resource limit in `process`.
    pub n_threads: u32,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// If set, group markers by min-hash of canonical k-mers of this size.
    /// Heuristic (not exact) collapse of sequencing error variants.
    /// Optional (default: disabled). See kmer.rs docs for limitations.
    pub kmer_dedup: Option<usize>,
}

#[cfg(feature = "parallel")]
const PARALLEL_MERGE_MIN_CAPACITY: usize = 1_024;
#[cfg(feature = "parallel")]
const PARALLEL_MERGE_MAX_CAPACITY: usize = 4_000_000;
// Tuned for typical RAD tag length plus the packed key and table-entry overhead.
#[cfg(feature = "parallel")]
const ESTIMATED_BYTES_PER_MARKER: u64 = 64;

#[cfg(feature = "parallel")]
fn parallel_merge_capacity_from_bytes(input_bytes: u64) -> usize {
    let estimated = input_bytes / ESTIMATED_BYTES_PER_MARKER;
    estimated.clamp(
        PARALLEL_MERGE_MIN_CAPACITY as u64,
        PARALLEL_MERGE_MAX_CAPACITY as u64,
    ) as usize
}

#[cfg(feature = "parallel")]
fn estimate_parallel_merge_capacity(input_files: &[crate::io::seq_reader::InputFile]) -> usize {
    let input_bytes = input_files
        .iter()
        .filter_map(|f| std::fs::metadata(&f.path).ok())
        .fold(0_u64, |acc, meta| acc.saturating_add(meta.len()));
    parallel_merge_capacity_from_bytes(input_bytes)
}

/// Allow small jobs on restricted hosts and modest oversubscription for I/O.
/// Both thread stacks and the number of merge buckets grow with this request.
pub(super) fn thread_limit() -> u32 {
    let cpus = std::thread::available_parallelism().map_or(1, |n| n.get());
    cpus.saturating_mul(4).clamp(64, 1024) as u32
}

pub(super) fn validate_threads(threads: u32, limit: u32) -> Result<(), Box<dyn std::error::Error>> {
    if threads == 0 {
        return Err("process: n_threads must be at least 1 (CLI: --threads / -T)".into());
    }
    if threads > limit {
        return Err(format!("process: --threads / -T requested {threads} workers, maximum {limit} on this allocation").into());
    }
    Ok(())
}

/// Run the `process` command.
pub fn run(params: &ProcessParams) -> Result<(), Box<dyn std::error::Error>> {
    validate_threads(params.n_threads, thread_limit())?;
    if params.kmer_dedup == Some(0) {
        return Err(
            "process: kmer_dedup must be at least 1 when set (CLI: --kmer-dedup). Omit it to disable deduplication."
                .into(),
        );
    }
    #[cfg(feature = "parallel")]
    let done = on_threads(params.n_threads, || build_table(params))?;
    #[cfg(not(feature = "parallel"))]
    let done = build_table(params);
    done.map_err(|error| -> Box<dyn std::error::Error> { error })
}

/// Run `work` on a pool of its own with this number of threads.
///
/// The shared pool of a program keeps the size that the first command gave it, and
/// `process` would run at that size.
#[cfg(feature = "parallel")]
fn on_threads<R: Send>(
    threads: u32,
    work: impl FnOnce() -> R + Send,
) -> Result<R, rayon::ThreadPoolBuildError> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads as usize)
        .build()?;
    Ok(pool.install(work))
}

/// Count the reads of all files and write the table.
fn build_table(params: &ProcessParams) -> Result<(), Box<dyn std::error::Error + Send + Sync>> {
    log::info!("RADSex process started");
    let start = std::time::Instant::now();

    let input_dir = Path::new(&params.input_dir_path);
    let input_files = get_input_files(input_dir)?;
    let mut seen_names: std::collections::HashMap<&str, &Path> = std::collections::HashMap::new();
    for file in &input_files {
        if let Some(previous) =
            seen_names.insert(file.individual_name.as_str(), file.path.as_path())
        {
            return Err(format!(
                "duplicate individual name '{}' from {} and {}",
                file.individual_name,
                previous.display(),
                file.path.display()
            )
            .into());
        }
    }
    let n_individuals = input_files.len();

    #[cfg(feature = "parallel")]
    let mut retained: Vec<(PackedDnaKey, Vec<u16>)> = {
        use rayon::prelude::*;

        let per_file: Vec<ahash::AHashMap<PackedDnaKey, u16>> = input_files
            .par_iter()
            .map(|f| {
                let counts = count_sequences_packed(&f.path).map_err(|e| {
                    format!(
                        "cannot read {} for individual {}: {e}. Expected FASTA or FASTQ, optionally gzipped",
                        f.path.display(),
                        f.individual_name
                    )
                })?;
                log::debug!("Finished processing individual {}", f.individual_name);
                Ok(counts)
            })
            .collect::<Result<Vec<_>, String>>()?;

        if n_individuals >= 8 && params.kmer_dedup.is_none() {
            // Fast path: parallel ahash power-of-2 sharding + direct per-shard
            // min_depth filtering without rebuilding a giant global hash table.
            merge_counts_sharded_filtered(per_file, n_individuals, params.min_depth)
        } else {
            let mut global = if n_individuals >= 8 {
                let capacity = estimate_parallel_merge_capacity(&input_files);
                merge_counts_sharded(per_file, n_individuals, capacity)
            } else {
                merge_counts_serial(per_file, n_individuals)
            };
            if let Some(k) = params.kmer_dedup {
                apply_kmer_dedup(&mut global, k);
            }
            global
                .into_iter()
                .filter(|(_, depths)| {
                    params.min_depth <= 1 || depths.iter().any(|&d| d >= params.min_depth)
                })
                .collect()
        }
    };

    #[cfg(not(feature = "parallel"))]
    let mut retained: Vec<(PackedDnaKey, Vec<u16>)> = {
        let mut per_file = Vec::with_capacity(n_individuals);
        for f in &input_files {
            match count_sequences_packed(&f.path) {
                Ok(counts) => {
                    log::info!("Finished processing individual {}", f.individual_name);
                    per_file.push(counts);
                }
                Err(e) => {
                    return Err(format!(
                        "cannot read {} for individual {}: {e}. Expected FASTA or FASTQ, optionally gzipped",
                        f.path.display(),
                        f.individual_name
                    )
                    .into());
                }
            }
        }
        let mut global = merge_counts_serial(per_file, n_individuals);
        if let Some(k) = params.kmer_dedup {
            apply_kmer_dedup(&mut global, k);
        }
        global
            .into_iter()
            .filter(|(_, depths)| {
                params.min_depth <= 1 || depths.iter().any(|&d| d >= params.min_depth)
            })
            .collect()
    };
    // Deterministic row order by packed sequence key. Keys are unique, so the
    // parallel sort agrees with a stable sort.
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        retained.par_sort_unstable_by(|(a, _), (b, _)| a.as_slice().cmp(b.as_slice()));
    }
    #[cfg(not(feature = "parallel"))]
    retained.sort_unstable_by(|(a, _), (b, _)| a.as_slice().cmp(b.as_slice()));

    // Write output (unpack 2-bit keys back to ASCII for TSV)
    let file = std::fs::File::create(&params.output_file_path)?;
    let mut output = std::io::BufWriter::with_capacity(1 << 20, file);
    writeln!(output, "#Number of markers : {}", retained.len())?;

    write!(output, "id\tsequence")?;
    for f in &input_files {
        write!(output, "\t{}", f.individual_name)?;
    }
    writeln!(output)?;

    log::info!(
        "Writing {} retained marker depths to output file",
        retained.len()
    );

    write_rows(&mut output, &retained, n_individuals)?;
    // Dropping the writer would hide an error of the last write.
    output.flush()?;

    let elapsed = start.elapsed();
    let secs = elapsed.as_secs();
    log::info!(
        "RADSex process ended (total runtime: {}h {}m {}s)",
        secs / 3600,
        (secs % 3600) / 60,
        secs % 60
    );

    Ok(())
}

/// Append one line of the marker table to `buf`. `sequence` is space to unpack the tag.
fn push_row(
    buf: &mut Vec<u8>,
    sequence: &mut Vec<u8>,
    id: u64,
    (tag, depths): &(PackedDnaKey, Vec<u16>),
) {
    unpack_2bit_into(tag.as_slice(), sequence);
    push_u64(buf, id);
    buf.push(b'\t');
    buf.extend_from_slice(sequence);
    for &depth in depths {
        buf.push(b'\t');
        push_u16(buf, depth);
    }
    buf.push(b'\n');
}

/// Write the rows, numbered from 0.
#[cfg(not(feature = "parallel"))]
fn write_rows<W: Write>(
    output: &mut W,
    rows: &[(PackedDnaKey, Vec<u16>)],
    n_individuals: usize,
) -> std::io::Result<()> {
    let mut sequence = Vec::with_capacity(256);
    let mut line = Vec::with_capacity(256 + n_individuals * 3);
    for (id, row) in (0_u64..).zip(rows) {
        line.clear();
        push_row(&mut line, &mut sequence, id, row);
        output.write_all(&line)?;
    }
    Ok(())
}

/// Write the rows, numbered from 0. The threads format one window of the table while
/// the window before it is written, so the text of two windows is in memory at most.
#[cfg(feature = "parallel")]
fn write_rows<W: Write + Send>(
    output: &mut W,
    rows: &[(PackedDnaKey, Vec<u16>)],
    n_individuals: usize,
) -> std::io::Result<()> {
    use rayon::prelude::*;
    const ROWS_PER_TASK: usize = 4_096;

    let window = ROWS_PER_TASK * 4 * rayon::current_num_threads();
    let format = |number: usize, rows: &[(PackedDnaKey, Vec<u16>)]| -> Vec<Vec<u8>> {
        rows.par_chunks(ROWS_PER_TASK)
            .enumerate()
            .map(|(task, rows)| {
                let first = (number * window + task * ROWS_PER_TASK) as u64;
                let mut sequence = Vec::with_capacity(256);
                let mut text = Vec::with_capacity(rows.len() * (64 + n_individuals * 3));
                for (id, row) in (first..).zip(rows) {
                    push_row(&mut text, &mut sequence, id, row);
                }
                text
            })
            .collect()
    };

    let mut windows = rows.chunks(window).enumerate();
    let mut ready: Vec<Vec<u8>> = Vec::new();
    loop {
        let next = windows.next();
        let (written, formatted) = rayon::join(
            || ready.iter().try_for_each(|text| output.write_all(text)),
            || next.map(|(number, rows)| format(number, rows)),
        );
        written?;
        match formatted {
            Some(texts) => ready = texts,
            None => return Ok(()),
        }
    }
}

/// Keep one tag of each group of tags with the same k-mer signature: the one with
/// the most reads, and of several such tags the first in the order of the keys.
fn apply_kmer_dedup(global: &mut ahash::AHashMap<PackedDnaKey, Vec<u16>>, k: usize) {
    log::info!(
        "K-mer deduplication (k={}): grouping {} markers",
        k,
        global.len()
    );
    // The map has another order in each run.
    let mut keys: Vec<PackedDnaKey> = global.keys().cloned().collect();
    keys.sort_unstable_by(|a, b| a.as_slice().cmp(b.as_slice()));
    let sequences: Vec<Vec<u8>> = keys
        .iter()
        .map(|key| crate::io::seq_reader::unpack_2bit(key.as_slice()))
        .collect();
    let groups = crate::kmer::group_by_kmer(&sequences, k);
    let n_before = global.len();
    let n_groups = groups.len();
    log::info!(
        "K-mer dedup: {} markers -> {} groups ({:.1}% reduction)",
        n_before,
        n_groups,
        (1.0 - n_groups as f64 / n_before as f64) * 100.0
    );
    let mut keep: ahash::AHashSet<usize> = ahash::AHashSet::new();
    for (_hash, indices) in &groups {
        let best = indices.iter().copied().min_by_key(|&i| {
            let reads = global
                .get(&keys[i])
                .map(|d| d.iter().map(|&v| v as u64).sum::<u64>())
                .unwrap_or(0);
            (std::cmp::Reverse(reads), i)
        });
        if let Some(b) = best {
            keep.insert(b);
        }
    }
    let kept_keys: ahash::AHashSet<PackedDnaKey> = keep.iter().map(|&i| keys[i].clone()).collect();
    global.retain(|key, _| kept_keys.contains(key));
    log::info!("K-mer dedup: retained {} markers", global.len());
}

fn merge_counts_serial(
    maps: Vec<ahash::AHashMap<PackedDnaKey, u16>>,
    n_individuals: usize,
) -> ahash::AHashMap<PackedDnaKey, Vec<u16>> {
    let mut global: ahash::AHashMap<PackedDnaKey, Vec<u16>> = ahash::AHashMap::new();
    for (index, counts) in maps.into_iter().enumerate() {
        for (packed_seq, count) in counts {
            let entry = global
                .entry(packed_seq)
                .or_insert_with(|| vec![0_u16; n_individuals]);
            entry[index] = count;
        }
    }
    global
}

/// Partition per-file count maps into `shards` power-of-2 buckets in parallel
/// using hardware-accelerated `ahash` (zero SipHash, zero integer division),
/// then merge each shard independently in parallel.
#[cfg(feature = "parallel")]
fn build_sharded_maps(
    maps: Vec<ahash::AHashMap<PackedDnaKey, u16>>,
    n_individuals: usize,
) -> Vec<ahash::AHashMap<PackedDnaKey, Vec<u16>>> {
    use rayon::prelude::*;

    let shards = rayon::current_num_threads().max(1).next_power_of_two();
    let shard_mask = shards - 1;
    let shard_hasher = ahash::RandomState::with_seeds(
        0x517cc1b727220a95,
        0x9e3779b97f4a7c15,
        0xbf58476d1ce4e5b9,
        0x94d049bb133111eb,
    );

    // Parallel per-file sharding: each thread hashes its own file's keys.
    let mut per_file_shards: Vec<Vec<Vec<(PackedDnaKey, u16, u32)>>> = maps
        .into_par_iter()
        .enumerate()
        .map(|(index, counts)| {
            let est = counts.len() / shards + 16;
            let mut local_buckets: Vec<Vec<(PackedDnaKey, u16, u32)>> =
                (0..shards).map(|_| Vec::with_capacity(est)).collect();
            let idx = index as u32;
            for (key, count) in counts {
                let h = shard_hasher.hash_one(&key) as usize;
                local_buckets[h & shard_mask].push((key, count, idx));
            }
            local_buckets
        })
        .collect();

    // Transpose file-major -> shard-major (moves Vec headers only, zero copies).
    let mut shard_inputs: Vec<Vec<Vec<(PackedDnaKey, u16, u32)>>> = (0..shards)
        .map(|_| Vec::with_capacity(per_file_shards.len()))
        .collect();
    for file_buckets in &mut per_file_shards {
        for (s, bucket) in file_buckets.drain(..).enumerate() {
            if !bucket.is_empty() {
                shard_inputs[s].push(bucket);
            }
        }
    }

    // Parallel shard merges: each shard owns disjoint keys (zero locking).
    shard_inputs
        .into_par_iter()
        .map(|buckets| {
            let total_entries: usize = buckets.iter().map(Vec::len).sum();
            let mut local: ahash::AHashMap<PackedDnaKey, Vec<u16>> =
                ahash::AHashMap::with_capacity(total_entries / 2 + 16);
            for bucket in buckets {
                for (key, count, index) in bucket {
                    let entry = local
                        .entry(key)
                        .or_insert_with(|| vec![0_u16; n_individuals]);
                    entry[index as usize] = count;
                }
            }
            local
        })
        .collect()
}

#[cfg(feature = "parallel")]
fn merge_counts_sharded(
    maps: Vec<ahash::AHashMap<PackedDnaKey, u16>>,
    n_individuals: usize,
    capacity: usize,
) -> ahash::AHashMap<PackedDnaKey, Vec<u16>> {
    let parts = build_sharded_maps(maps, n_individuals);
    let mut global: ahash::AHashMap<PackedDnaKey, Vec<u16>> =
        ahash::AHashMap::with_capacity(capacity);
    for part in parts {
        global.extend(part);
    }
    global
}

/// Fast path when `kmer_dedup` is disabled: filter `min_depth` inside each
/// shard in parallel and flatten directly into `retained`, avoiding the giant
/// global `AHashMap` rebuild.
#[cfg(feature = "parallel")]
fn merge_counts_sharded_filtered(
    maps: Vec<ahash::AHashMap<PackedDnaKey, u16>>,
    n_individuals: usize,
    min_depth: u16,
) -> Vec<(PackedDnaKey, Vec<u16>)> {
    use rayon::prelude::*;

    let parts = build_sharded_maps(maps, n_individuals);
    let filtered_parts: Vec<Vec<(PackedDnaKey, Vec<u16>)>> = parts
        .into_par_iter()
        .map(|part| {
            part.into_iter()
                .filter(|(_, depths)| min_depth <= 1 || depths.iter().any(|&d| d >= min_depth))
                .collect()
        })
        .collect();
    let total: usize = filtered_parts.iter().map(Vec::len).sum();
    let mut retained = Vec::with_capacity(total);
    for mut part in filtered_parts {
        retained.append(&mut part);
    }
    retained
}

fn push_u16(buf: &mut Vec<u8>, mut value: u16) {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(feature = "parallel")]
    #[test]
    fn process_gets_its_number_of_threads_after_the_shared_pool_has_started() {
        let shared = rayon::current_num_threads();
        let asked = shared as u32 + 3;
        let given = on_threads(asked, rayon::current_num_threads).unwrap();
        assert_eq!(given, shared + 3);
        assert_eq!(rayon::current_num_threads(), shared);
    }

    #[cfg(feature = "parallel")]
    #[test]
    fn parallel_merge_capacity_scales_with_input_size() {
        assert_eq!(parallel_merge_capacity_from_bytes(0), 1_024);
        assert_eq!(parallel_merge_capacity_from_bytes(8 * 512), 1_024);
        assert_eq!(
            parallel_merge_capacity_from_bytes(5_000 * ESTIMATED_BYTES_PER_MARKER),
            5_000
        );
        assert_eq!(
            parallel_merge_capacity_from_bytes(10_000_000 * 128),
            4_000_000
        );
    }

    #[cfg(feature = "parallel")]
    #[test]
    fn parallel_merge_capacity_uses_input_metadata() {
        let dir = tempfile::tempdir().unwrap();
        let mut input_files = Vec::new();
        for i in 0..8 {
            let path = dir.path().join(format!("ind{i}.fq"));
            let file = std::fs::File::create(&path).unwrap();
            file.set_len(256 * 1_024).unwrap();
            input_files.push(crate::io::seq_reader::InputFile {
                path,
                individual_name: format!("ind{i}"),
            });
        }

        assert_eq!(estimate_parallel_merge_capacity(&input_files), 32_768);
    }

    /// Header `#Number of markers` must equal retained data rows when min_depth filters.
    #[test]
    fn process_header_matches_retained_rows_with_min_depth() {
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        // Two individuals; shared high-depth tag + per-ind low-depth unique tags.
        let mut f0 = std::fs::File::create(dir.path().join("ind0.fa")).unwrap();
        writeln!(f0, ">r1").unwrap();
        writeln!(f0, "AAAAAAAA").unwrap(); // high — will appear depth 2 in ind0 after two reads
        writeln!(f0, ">r2").unwrap();
        writeln!(f0, "AAAAAAAA").unwrap();
        writeln!(f0, ">r3").unwrap();
        writeln!(f0, "CCCCCCCC").unwrap(); // depth 1 only — filtered by min_depth=2
        drop(f0);

        let mut f1 = std::fs::File::create(dir.path().join("ind1.fa")).unwrap();
        writeln!(f1, ">r1").unwrap();
        writeln!(f1, "AAAAAAAA").unwrap();
        writeln!(f1, ">r2").unwrap();
        writeln!(f1, "AAAAAAAA").unwrap();
        writeln!(f1, ">r3").unwrap();
        writeln!(f1, "GGGGGGGG").unwrap(); // depth 1 only — filtered
        drop(f1);

        let out = dir.path().join("markers.tsv");
        run(&ProcessParams {
            input_dir_path: dir.path().to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            n_threads: 1,
            min_depth: 2,
            kmer_dedup: None,
        })
        .expect("process must succeed");

        let body = std::fs::read_to_string(&out).unwrap();
        let mut lines = body.lines();
        let header_line = lines.next().expect("header comment");
        assert!(
            header_line.starts_with("#Number of markers :"),
            "unexpected header: {header_line}"
        );
        let claimed: u64 = header_line
            .split(':')
            .nth(1)
            .unwrap()
            .trim()
            .parse()
            .expect("parse marker count");
        let _col_header = lines.next().expect("column header");
        let data_rows = lines.filter(|l| !l.is_empty()).count() as u64;
        assert_eq!(
            claimed, data_rows,
            "header count must match data rows; body:\n{body}"
        );
        // Only AAAAAAAA is retained (depth >= 2 in at least one individual).
        assert_eq!(claimed, 1, "expected one retained marker; body:\n{body}");
    }

    #[test]
    fn process_errors_when_an_input_file_is_unreadable() {
        use std::io::Write;

        let dir = tempfile::tempdir().unwrap();
        let mut f0 = std::fs::File::create(dir.path().join("ind0.fa")).unwrap();
        writeln!(f0, ">r1").unwrap();
        writeln!(f0, "AAAAAAAA").unwrap();
        drop(f0);
        // Corrupt gzip forces needletail / flate2 to fail for this individual.
        let mut bad = std::fs::File::create(dir.path().join("ind1.fq.gz")).unwrap();
        bad.write_all(b"this is not valid gzip content").unwrap();
        drop(bad);

        let out = dir.path().join("markers.tsv");
        let err = run(&ProcessParams {
            input_dir_path: dir.path().to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            n_threads: 1,
            min_depth: 1,
            kmer_dedup: None,
        });
        assert!(
            err.is_err(),
            "must fail when an individual cannot be read, got Ok"
        );
    }

    /// A tag and its reverse complement have one signature. When both have the same
    /// number of reads, the first in the order of the bases stays, in every run.
    #[test]
    fn kmer_dedup_keeps_the_first_of_equal_tags() {
        const LENGTH: usize = 24;
        let revcomp = |tag: &str| -> String {
            let pairs = |base| match base {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                _ => 'A',
            };
            tag.chars().rev().map(pairs).collect()
        };
        let mut state = 1_u64;
        let mut pairs: Vec<(String, String)> = (0..60)
            .map(|_| {
                let tag: String = (0..LENGTH)
                    .map(|_| {
                        state = state
                            .wrapping_mul(6_364_136_223_846_793_005)
                            .wrapping_add(1);
                        ['A', 'C', 'G', 'T'][(state >> 62) as usize]
                    })
                    .collect();
                let other = revcomp(&tag);
                (tag, other)
            })
            .collect();
        let expected: std::collections::BTreeSet<String> = pairs
            .iter()
            .map(|(tag, other)| tag.min(other).clone())
            .collect();
        assert_eq!(expected.len(), 60);
        // With more reads the later one stays.
        let first = pairs[0].0.clone().max(pairs[0].1.clone());
        pairs.push((first.clone(), first.clone()));

        // Fewer than eight files are merged one after the other, more in shards.
        for n_files in [2, 9] {
            let dir = tempfile::tempdir().unwrap();
            let reads = dir.path().join("reads");
            std::fs::create_dir(&reads).unwrap();
            for file in 0..n_files {
                let body: String = pairs
                    .iter()
                    .map(|(tag, other)| format!(">a\n{tag}\n>b\n{other}\n"))
                    .collect();
                std::fs::write(reads.join(format!("ind{file}.fa")), body).unwrap();
            }
            let out = dir.path().join("markers.tsv");
            run(&ProcessParams {
                input_dir_path: reads.to_str().unwrap().to_string(),
                output_file_path: out.to_str().unwrap().to_string(),
                n_threads: 2,
                min_depth: 1,
                kmer_dedup: Some(LENGTH),
            })
            .unwrap();
            let table = std::fs::read_to_string(&out).unwrap();
            let kept: std::collections::BTreeSet<String> = table
                .lines()
                .skip(2)
                .map(|line| line.split('\t').nth(1).unwrap().to_string())
                .collect();
            let mut expected = expected.clone();
            expected.remove(&revcomp(&first));
            expected.insert(first.clone());
            assert_eq!(kept, expected, "{n_files} files");
        }
    }
}
