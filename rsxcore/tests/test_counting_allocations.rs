// GPL-3.0-or-later
// Counting the reads of a file takes memory for each distinct tag, not for each
// read. An allocator that counts its calls shows it.

use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::io::Write;
use std::path::{Path, PathBuf};

use rsx_core::io::seq_reader::{count_sequences, pack_2bit};

/// The system allocator with a counter for each thread, so that tests which run
/// at the same time do not count each other.
struct Counting;

thread_local! {
    static CALLS: Cell<u64> = const { Cell::new(0) };
}

fn note_call() {
    // The counter is gone when a thread ends, and calls after that do not matter.
    let _ = CALLS.try_with(|calls| calls.set(calls.get() + 1));
}

// SAFETY: every call goes to the system allocator with the arguments it came with.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        note_call();
        unsafe { System.alloc(layout) }
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        note_call();
        unsafe { System.alloc_zeroed(layout) }
    }

    unsafe fn realloc(&self, block: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        note_call();
        unsafe { System.realloc(block, layout, new_size) }
    }

    unsafe fn dealloc(&self, block: *mut u8, layout: Layout) {
        unsafe { System.dealloc(block, layout) }
    }
}

#[global_allocator]
static ALLOCATOR: Counting = Counting;

/// Allocator calls of this thread while `work` runs.
fn calls_of<T>(work: impl FnOnce() -> T) -> (T, u64) {
    let before = CALLS.with(Cell::get);
    let result = work();
    (result, CALLS.with(Cell::get) - before)
}

const TAGS: usize = 300;

/// Tag `index` of `length` bases. The first bases spell the index.
fn tag(index: usize, length: usize) -> Vec<u8> {
    (0..length)
        .map(|at| {
            let digit = if at < 6 {
                index >> (2 * at)
            } else {
                at * at / 3
            };
            b"ACGT"[digit % 4]
        })
        .collect()
}

/// A file of `reads` reads that hold `TAGS` distinct tags in turn.
fn write_reads(dir: &Path, name: &str, reads: usize, length: usize) -> PathBuf {
    let tags: Vec<Vec<u8>> = (0..TAGS).map(|index| tag(index, length)).collect();
    let quality = vec![b'I'; length];
    let mut body = Vec::new();
    for read in 0..reads {
        let tag = &tags[read % TAGS];
        if name.contains(".fa") {
            writeln!(body, ">r{read}").unwrap();
            body.extend_from_slice(tag);
        } else {
            writeln!(body, "@r{read}").unwrap();
            body.extend_from_slice(tag);
            body.extend_from_slice(b"\n+\n");
            body.extend_from_slice(&quality);
        }
        body.push(b'\n');
    }
    let path = dir.join(name);
    if name.ends_with(".gz") {
        let file = std::fs::File::create(&path).unwrap();
        let mut encoder = flate2::write::GzEncoder::new(file, flate2::Compression::fast());
        encoder.write_all(&body).unwrap();
        encoder.finish().unwrap();
    } else {
        std::fs::write(&path, body).unwrap();
    }
    path
}

/// Calls for a file with `reads` reads, after a check of the counts themselves.
fn calls_for(dir: &Path, name: &str, reads: usize, length: usize) -> u64 {
    let path = write_reads(dir, name, reads, length);
    let (counts, calls) = calls_of(|| count_sequences(&path).unwrap());
    assert_eq!(counts.len(), TAGS);
    let expected = (reads / TAGS) as u16;
    assert_eq!(counts[&pack_2bit(&tag(TAGS - 1, length))], expected);
    calls
}

#[test]
fn the_counter_sees_allocations() {
    let (blocks, calls) = calls_of(|| {
        (0..100)
            .map(|size| vec![1_u8; size + 1])
            .collect::<Vec<_>>()
    });
    assert_eq!(blocks.len(), 100);
    assert!(calls >= 100, "{calls} calls for 100 blocks");
}

/// `count_sequences` runs the counting loop of `process` and then copies the key
/// of each distinct tag. The tags are the same in both files, so every call that
/// the longer file adds comes from the reads.
#[test]
fn allocations_do_not_grow_with_the_number_of_reads() {
    let dir = tempfile::tempdir().unwrap();
    let (few, many) = (10 * TAGS, 200 * TAGS);
    for name in ["reads.fq", "reads.fq.gz", "reads.fa"] {
        // 188 bases are the longest read whose key fits on the stack.
        for length in [94, 188] {
            let short = calls_for(dir.path(), name, few, length);
            let long = calls_for(dir.path(), name, many, length);
            eprintln!("{name}, {length} bases: {short} calls for {few} reads, {long} for {many}");
            // A line on the edge of a buffer is put together in a second buffer,
            // which grows in a few steps to the length of a line.
            assert!(
                long <= short + 8,
                "{name}, {length} bases: {short} calls for {few} reads, {long} for {many}"
            );
        }
    }
}
