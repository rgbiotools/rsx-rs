// GPL-3.0-or-later
//! Speed of the marker table parser, for each path that the commands take.
//!
//! Every path runs twice, once with the rows and once with the bytes as the unit,
//! so that criterion prints lines per second and bytes per second. The parallel
//! walks run in a pool of one thread: the numbers are the work of the parser, not
//! the number of cores.
//!
//! `RSX_BENCH_TABLE` names another table than `benchmarks/data/large/markers.tsv`.

use criterion::{BenchmarkId, Criterion, Throughput, black_box, criterion_group, criterion_main};
use rsx_core::markers_table::{MarkersTableStream, ParserConfig};
use std::path::{Path, PathBuf};

fn table_path() -> PathBuf {
    std::env::var_os("RSX_BENCH_TABLE").map_or_else(
        || Path::new(env!("CARGO_MANIFEST_DIR")).join("../benchmarks/data/large/markers.tsv"),
        PathBuf::from,
    )
}

fn open(path: &Path, sequence: bool, depths: bool, min_depth: u16) -> MarkersTableStream {
    let config = ParserConfig {
        store_sequence: sequence,
        store_depths: depths,
        compute_groups: false,
        min_depth,
    };
    MarkersTableStream::open(path, None, config).expect("cannot open the table")
}

/// A walk that keeps the presence bits, so that nothing of the parser is left out.
fn serial_walk(stream: &MarkersTableStream) -> u64 {
    let mut total = 0;
    stream
        .for_each(|marker| total += u64::from(black_box(marker).n_individuals))
        .expect("cannot read the table");
    total
}

type Walk = fn(&MarkersTableStream) -> u64;

/// Name, whether to keep sequence and depths, depth threshold, and the walk.
const SERIAL: [(&str, bool, bool, u16, Walk); 6] = [
    ("presence at depth 1", false, false, 1, serial_walk),
    ("presence at depth 10", false, false, 10, serial_walk),
    ("depths", false, true, 1, serial_walk),
    ("full rows", true, true, 10, serial_walk),
    ("count_markers at depth 1", false, false, 1, |stream| {
        stream.count_markers().expect("cannot read the table")
    }),
    ("count_markers at depth 10", false, false, 10, |stream| {
        stream.count_markers().expect("cannot read the table")
    }),
];

/// The fold that `freq`, `distrib` and `depth` use, and the filter of `signif`,
/// which reads id, sequence and depths of the few rows that pass.
#[cfg(feature = "parallel")]
const PARALLEL: [(&str, bool, bool, u16, Walk); 3] = [
    ("par_fold_reduce at depth 1", false, false, 1, fold),
    ("par_fold_reduce at depth 10", false, false, 10, fold),
    (
        "par_filter_map_presence at depth 10",
        true,
        true,
        10,
        |stream| {
            let half = u32::from(stream.header.n_individuals) / 2;
            stream
                .par_filter_map_presence(
                    |_, n| (n == half).then_some(n),
                    |n, marker| (n, marker.clone()),
                )
                .expect("cannot read the table")
                .len() as u64
        },
    ),
];

#[cfg(feature = "parallel")]
fn fold(stream: &MarkersTableStream) -> u64 {
    stream
        .par_fold_reduce(
            0_u64,
            |total, marker| *total += u64::from(black_box(marker).n_individuals),
            |a, b| a + b,
        )
        .expect("cannot read the table")
}

fn bench_parser(c: &mut Criterion) {
    let path = table_path();
    let bytes = std::fs::metadata(&path)
        .unwrap_or_else(|e| panic!("{}: {e}", path.display()))
        .len();
    let mut lines = 0;
    open(&path, false, false, 1)
        .for_each(|_| lines += 1)
        .expect("cannot read the table");
    println!("{}: {lines} rows, {bytes} bytes", path.display());

    #[cfg(feature = "parallel")]
    rayon::ThreadPoolBuilder::new()
        .num_threads(1)
        .build_global()
        .expect("the pool of one thread exists already");

    #[allow(unused_mut)]
    let mut walks = SERIAL.to_vec();
    #[cfg(feature = "parallel")]
    walks.extend(PARALLEL);

    for (unit, throughput) in [
        ("lines", Throughput::Elements(lines)),
        ("bytes", Throughput::Bytes(bytes)),
    ] {
        let mut group = c.benchmark_group(format!("parser {unit}"));
        group.sample_size(20);
        group.throughput(throughput);
        for (name, sequence, depths, min_depth, walk) in &walks {
            let stream = open(&path, *sequence, *depths, *min_depth);
            group.bench_function(BenchmarkId::from_parameter(name), |b| {
                b.iter(|| walk(black_box(&stream)))
            });
        }
        group.finish();
    }
}

criterion_group!(benches, bench_parser);
criterion_main!(benches);
