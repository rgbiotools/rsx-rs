// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! MPI-distributed `process` command.
//!
//! Each MPI rank processes a subset of FASTQ files in parallel (rayon),
//! then results are reduced to rank 0 which writes the output.
//!
//! Usage: `mpirun -np 4 rsx process -i reads/ -o markers.tsv -T 4`
//! Build: `cargo build --release --features mpi`

#[cfg(feature = "mpi")]
use mpi::traits::*;

use crate::commands::process::ProcessParams;

#[cfg(feature = "mpi")]
use crate::io::seq_reader::{InputFile, PackedDnaKey, count_sequences_packed, get_input_files};
#[cfg(feature = "mpi")]
use std::io::Write;

/// Run process with MPI distribution.
/// Falls back to single-node rayon if MPI is not initialized or size=1.
#[cfg(feature = "mpi")]
pub fn run_mpi(params: &ProcessParams) -> Result<(), Box<dyn std::error::Error>> {
    let universe = mpi::initialize().ok_or(
        "process: MPI is already initialized, or the launcher did not start this process under mpiexec/mpirun. Initialize MPI only once per process",
    )?;
    let world = universe.world();
    let rank = world.rank() as usize;
    let size = world.size() as usize;

    if size <= 1 {
        // Single rank: fall back to normal process
        return crate::commands::process::run(params);
    }

    // All ranks must reject the request together, even with different CPU masks.
    let local = crate::commands::process::thread_limit();
    let mut limit = 0u32;
    world.all_reduce_into(&local, &mut limit, mpi::collective::SystemOperation::min());
    crate::commands::process::validate_threads(params.n_threads, limit)?;

    log::info!("MPI rank {rank}/{size}: rsx process started");
    let start = std::time::Instant::now();

    // Rank 0 discovers files
    let input_dir = std::path::Path::new(&params.input_dir_path);
    let all_files = if rank == 0 {
        get_input_files(input_dir)?
    } else {
        Vec::new()
    };

    // Broadcast file count
    let mut n_files = if rank == 0 { all_files.len() as u64 } else { 0 };
    world.process_at_rank(0).broadcast_into(&mut n_files);

    // Scatter file paths (serialize as newline-delimited strings)
    let my_files: Vec<InputFile> = if rank == 0 {
        // Distribute files round-robin
        all_files
            .into_iter()
            .enumerate()
            .filter(|(i, _)| i % size == rank)
            .map(|(_, f)| f)
            .collect()
    } else {
        // Other ranks need the full file list to pick their subset
        // Since we can't easily scatter variable-length data, each rank
        // re-discovers files and picks its subset
        let files = get_input_files(input_dir)?;
        files
            .into_iter()
            .enumerate()
            .filter(|(i, _)| i % size == rank)
            .map(|(_, f)| f)
            .collect()
    };

    log::info!("MPI rank {rank}: processing {} files", my_files.len());

    // Process local files with rayon
    #[cfg(feature = "parallel")]
    let local_results: Vec<(String, ahash::AHashMap<PackedDnaKey, u16>)> = {
        use rayon::prelude::*;
        rayon::ThreadPoolBuilder::new()
            .num_threads(params.n_threads as usize)
            .build_global()
            .ok();

        my_files
            .par_iter()
            .filter_map(|f| match count_sequences_packed(&f.path) {
                Ok(counts) => {
                    log::info!("MPI rank {}: finished {}", rank, f.individual_name);
                    Some((f.individual_name.clone(), counts))
                }
                Err(e) => {
                    log::error!("MPI rank {}: error {}: {e}", rank, f.path.display());
                    None
                }
            })
            .collect()
    };

    #[cfg(not(feature = "parallel"))]
    let local_results: Vec<(String, ahash::AHashMap<PackedDnaKey, u16>)> = my_files
        .iter()
        .filter_map(|f| match count_sequences_packed(&f.path) {
            Ok(counts) => Some((f.individual_name.clone(), counts)),
            Err(e) => {
                log::error!("MPI rank {}: error {}: {e}", rank, f.path.display());
                None
            }
        })
        .collect();

    // Merge local results into a local global map
    let mut local_global: ahash::AHashMap<PackedDnaKey, Vec<(String, u16)>> =
        ahash::AHashMap::new();
    for (name, counts) in &local_results {
        for (seq, &count) in counts {
            local_global
                .entry(seq.clone())
                .or_default()
                .push((name.clone(), count));
        }
    }

    // Serialize local results for MPI gather
    // Format: sequence_len(u32) + sequence + n_entries(u32) + [name_len(u32) + name + count(u16)]
    let local_bytes = serialize_counts(&local_global);
    let local_len = local_bytes.len() as i32;

    // Gather sizes to rank 0
    let all_sizes = if rank == 0 {
        let mut sizes = vec![0i32; size];
        world
            .process_at_rank(0)
            .gather_into_root(&local_len, &mut sizes);
        sizes
    } else {
        world.process_at_rank(0).gather_into(&local_len);
        vec![]
    };

    // Gatherv data to rank 0
    if rank == 0 {
        let total: usize = all_sizes.iter().map(|&s| s as usize).sum();
        let mut all_bytes = vec![0u8; total];
        let displs: Vec<i32> = all_sizes
            .iter()
            .scan(0i32, |acc, &s| {
                let d = *acc;
                *acc += s;
                Some(d)
            })
            .collect();

        let mut partition =
            mpi::datatype::PartitionMut::new(&mut all_bytes, all_sizes.clone(), displs);
        world
            .process_at_rank(0)
            .gather_varcount_into_root(&local_bytes, &mut partition);

        // Deserialize and merge all results
        let all_files_sorted = get_input_files(input_dir)?;
        let n_individuals = all_files_sorted.len();
        let individual_indices: ahash::AHashMap<String, usize> = all_files_sorted
            .iter()
            .enumerate()
            .map(|(i, f)| (f.individual_name.clone(), i))
            .collect();

        let mut global: ahash::AHashMap<Vec<u8>, Vec<u16>> = ahash::AHashMap::new();

        // Deserialize each rank's contribution
        let mut offset = 0;
        for &sz in &all_sizes {
            let chunk = &all_bytes[offset..offset + sz as usize];
            let counts = deserialize_counts(chunk);
            for (seq, entries) in counts {
                let depths = global
                    .entry(seq)
                    .or_insert_with(|| vec![0u16; n_individuals]);
                for (name, count) in entries {
                    if let Some(&idx) = individual_indices.get(&name) {
                        depths[idx] = count;
                    }
                }
            }
            offset += sz as usize;
        }

        // Count retained markers before emitting the header so `#Number of markers`
        // matches the exact number of data rows written when `min_depth > 1`.
        let retained_count: usize = if params.min_depth > 1 {
            global
                .values()
                .filter(|depths| depths.iter().any(|&d| d >= params.min_depth))
                .count()
        } else {
            global.len()
        };

        // Write output
        let mut output = std::io::BufWriter::new(std::fs::File::create(&params.output_file_path)?);
        writeln!(output, "#Number of markers : {}", retained_count)?;
        write!(output, "id\tsequence")?;
        for f in &all_files_sorted {
            write!(output, "\t{}", f.individual_name)?;
        }
        writeln!(output)?;

        let mut id: u64 = 0;
        let mut unpacked = Vec::new();
        for (seq, depths) in &global {
            if params.min_depth > 1 && !depths.iter().any(|&d| d >= params.min_depth) {
                continue;
            }
            crate::io::seq_reader::unpack_2bit_into(seq, &mut unpacked);
            let seq_str = std::str::from_utf8(&unpacked).unwrap_or("?");
            write!(output, "{}\t{}", id, seq_str)?;
            for &d in depths {
                write!(output, "\t{d}")?;
            }
            writeln!(output)?;
            id += 1;
        }

        let elapsed = start.elapsed();
        log::info!(
            "MPI process done: {} markers, {}h {}m {}s",
            id,
            elapsed.as_secs() / 3600,
            (elapsed.as_secs() % 3600) / 60,
            elapsed.as_secs() % 60
        );
    } else {
        world.process_at_rank(0).gather_varcount_into(&local_bytes);
    }

    Ok(())
}

#[cfg(feature = "mpi")]
fn serialize_counts(counts: &ahash::AHashMap<PackedDnaKey, Vec<(String, u16)>>) -> Vec<u8> {
    let mut buf = Vec::new();
    for (seq, entries) in counts {
        let seq_bytes: Vec<u8> = seq.as_slice().to_vec();
        buf.extend_from_slice(&(seq_bytes.len() as u32).to_le_bytes());
        buf.extend_from_slice(&seq_bytes);
        buf.extend_from_slice(&(entries.len() as u32).to_le_bytes());
        for (name, count) in entries {
            buf.extend_from_slice(&(name.len() as u32).to_le_bytes());
            buf.extend_from_slice(name.as_bytes());
            buf.extend_from_slice(&count.to_le_bytes());
        }
    }
    buf
}

#[cfg(feature = "mpi")]
type DeserializedCounts = Vec<(Vec<u8>, Vec<(String, u16)>)>;

/// Take the next `N` bytes off the front of `data`. Shorter data stays as it is.
#[cfg(feature = "mpi")]
fn take<const N: usize>(data: &mut &[u8]) -> Option<[u8; N]> {
    let (head, tail) = data.split_first_chunk()?;
    *data = tail;
    Some(*head)
}

/// Take a length and as many bytes as it says off the front of `data`.
#[cfg(feature = "mpi")]
fn take_prefixed<'a>(data: &mut &'a [u8]) -> Option<&'a [u8]> {
    let length = u32::from_le_bytes(take(data)?) as usize;
    let (head, tail) = data.split_at_checked(length)?;
    *data = tail;
    Some(head)
}

#[cfg(feature = "mpi")]
fn deserialize_counts(mut data: &[u8]) -> DeserializedCounts {
    let mut result = Vec::new();
    while let Some(seq) = take_prefixed(&mut data) {
        let Some(n_entries) = take(&mut data).map(u32::from_le_bytes) else {
            break;
        };
        let mut entries = Vec::with_capacity(n_entries as usize);
        for _ in 0..n_entries {
            let Some(name) = take_prefixed(&mut data) else {
                break;
            };
            let Some(count) = take(&mut data).map(u16::from_le_bytes) else {
                break;
            };
            entries.push((String::from_utf8_lossy(name).into_owned(), count));
        }
        result.push((seq.to_vec(), entries));
    }
    result
}

/// Stub for non-MPI builds.
#[cfg(not(feature = "mpi"))]
pub fn run_mpi(params: &ProcessParams) -> Result<(), Box<dyn std::error::Error>> {
    log::warn!("MPI not enabled. Build with --features mpi. Falling back to single-node.");
    crate::commands::process::run(params)
}
