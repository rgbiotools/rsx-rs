//! Source-trait parity tests: the same fixture, iterated through
//! `MarkersTableStream` (file), `ArrowMarkerSource` (in-memory) and
//! `ParquetMarkerSource` (spill) must produce identical Marker views and
//! identical command outputs.

use std::io::Write;

use arrow::array::{Int32Array, StringArray};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;

use crate::commands;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::Popmap;
use crate::source::{ArrowMarkerSource, MarkerStream, ParquetMarkerSource};

fn fixture_tsv(dir: &std::path::Path) -> std::path::PathBuf {
    let table = dir.join("markers.tsv");
    let mut f = std::fs::File::create(&table).unwrap();
    writeln!(f, "#Number of markers : 5").unwrap();
    writeln!(f, "id\tsequence\tm1\tm2\tm3\tf1\tf2\tf3").unwrap();
    writeln!(f, "0\tALL\t10\t10\t10\t10\t10\t10").unwrap();
    writeln!(f, "1\tMONLY\t10\t10\t10\t0\t0\t0").unwrap();
    writeln!(f, "2\tFONLY\t0\t0\t0\t10\t10\t10").unwrap();
    writeln!(f, "3\tMIX\t10\t0\t10\t0\t10\t0").unwrap();
    writeln!(f, "4\tLOW\t1\t2\t1\t2\t1\t2").unwrap();
    table
}

fn fixture_popmap(dir: &std::path::Path) -> std::path::PathBuf {
    let pop = dir.join("popmap.tsv");
    let mut f = std::fs::File::create(&pop).unwrap();
    for ind in ["m1", "m2", "m3"] {
        writeln!(f, "{ind}\tM").unwrap();
    }
    for ind in ["f1", "f2", "f3"] {
        writeln!(f, "{ind}\tF").unwrap();
    }
    pop
}

fn fixture_batch() -> RecordBatch {
    let schema = Schema::new(vec![
        Field::new("id", DataType::Utf8, false),
        Field::new("sequence", DataType::Utf8, false),
        Field::new("m1", DataType::Int32, false),
        Field::new("m2", DataType::Int32, false),
        Field::new("m3", DataType::Int32, false),
        Field::new("f1", DataType::Int32, false),
        Field::new("f2", DataType::Int32, false),
        Field::new("f3", DataType::Int32, false),
    ]);
    let ids = StringArray::from(vec!["0", "1", "2", "3", "4"]);
    let seqs = StringArray::from(vec!["ALL", "MONLY", "FONLY", "MIX", "LOW"]);
    let m1 = Int32Array::from(vec![10, 10, 0, 10, 1]);
    let m2 = Int32Array::from(vec![10, 10, 0, 0, 2]);
    let m3 = Int32Array::from(vec![10, 10, 0, 10, 1]);
    let f1 = Int32Array::from(vec![10, 0, 10, 0, 2]);
    let f2 = Int32Array::from(vec![10, 0, 10, 10, 1]);
    let f3 = Int32Array::from(vec![10, 0, 10, 0, 2]);
    RecordBatch::try_new(
        std::sync::Arc::new(schema),
        vec![
            std::sync::Arc::new(ids),
            std::sync::Arc::new(seqs),
            std::sync::Arc::new(m1),
            std::sync::Arc::new(m2),
            std::sync::Arc::new(m3),
            std::sync::Arc::new(f1),
            std::sync::Arc::new(f2),
            std::sync::Arc::new(f3),
        ],
    )
    .unwrap()
}

/// Count qualifying markers (presence > 0) for `min_depth=1`.
fn count_qualifying<S: MarkerStream>(source: &S) -> u64 {
    source.count_markers().unwrap()
}

#[test]
fn file_arrow_parquet_marker_counts_agree() {
    let dir = tempfile::tempdir().unwrap();
    let table = fixture_tsv(dir.path());
    let popmap_path = fixture_popmap(dir.path());
    let popmap = Popmap::from_file(&popmap_path).unwrap();

    let config = ParserConfig {
        store_sequence: true,
        store_depths: true,
        compute_groups: true,
        min_depth: 1,
    };
    let file_stream = MarkersTableStream::open(&table, Some(&popmap), config).unwrap();
    let arrow = ArrowMarkerSource::from_batches(vec![fixture_batch()], Some(&popmap), 1).unwrap();
    let spilled = ParquetMarkerSource::spill_from_arrow(&arrow).unwrap();

    let n_file = count_qualifying(&file_stream);
    let n_arrow = count_qualifying(&arrow);
    let n_spilled = count_qualifying(&spilled);

    assert_eq!(n_file, n_arrow, "file vs arrow marker count");
    assert_eq!(n_file, n_spilled, "file vs spilled-parquet marker count");
}

#[test]
fn freq_outputs_match_across_sources() {
    let dir = tempfile::tempdir().unwrap();
    let table = fixture_tsv(dir.path());
    let popmap_path = fixture_popmap(dir.path());
    let popmap = Popmap::from_file(&popmap_path).unwrap();

    let arrow = ArrowMarkerSource::from_batches(vec![fixture_batch()], Some(&popmap), 1).unwrap();
    let spilled = ParquetMarkerSource::spill_from_arrow(&arrow).unwrap();

    let dir = tempfile::tempdir().unwrap().keep();
    std::fs::create_dir_all(&dir).unwrap();

    let file_out = dir.join("freq_file.tsv");
    let arrow_out = dir.join("freq_arrow.tsv");
    let spill_out = dir.join("freq_spill.tsv");

    commands::freq::run(&commands::freq::FreqParams {
        markers_table_path: table.to_str().unwrap().to_string(),
        output_file_path: file_out.to_str().unwrap().to_string(),
        min_depth: 1,
    })
    .unwrap();
    commands::freq::run_with_source(
        &arrow,
        &commands::freq::FreqParams {
            markers_table_path: String::new(),
            output_file_path: arrow_out.to_str().unwrap().to_string(),
            min_depth: 1,
        },
    )
    .unwrap();
    commands::freq::run_with_source(
        &spilled,
        &commands::freq::FreqParams {
            markers_table_path: String::new(),
            output_file_path: spill_out.to_str().unwrap().to_string(),
            min_depth: 1,
        },
    )
    .unwrap();

    let file_body = std::fs::read_to_string(&file_out).unwrap();
    let arrow_body = std::fs::read_to_string(&arrow_out).unwrap();
    let spill_body = std::fs::read_to_string(&spill_out).unwrap();

    assert_eq!(file_body, arrow_body, "arrow vs file freq output");
    assert_eq!(file_body, spill_body, "spill vs file freq output");
}

#[test]
fn arrow_columnar_freq_matches_marker_stream_and_is_faster() {
    use arrow::array::UInt16Array;
    use arrow::datatypes::{DataType, Field, Schema};
    use arrow::record_batch::RecordBatch;
    use std::sync::Arc;

    // Large synthetic tile set: 40 individuals × 25_000 rows × 4 batches
    let n_ind = 40usize;
    let n_rows = 25_000usize;
    let n_batches = 4usize;
    let mut fields = vec![
        Field::new("id", DataType::Utf8, false),
        Field::new("sequence", DataType::Utf8, false),
    ];
    for i in 0..n_ind {
        fields.push(Field::new(format!("ind{i}"), DataType::UInt16, false));
    }
    let schema = Arc::new(Schema::new(fields));

    let mut batches = Vec::with_capacity(n_batches);
    for b in 0..n_batches {
        let ids: Vec<String> = (0..n_rows).map(|r| format!("{b}_{r}")).collect();
        let seqs: Vec<&str> = vec!["ACGT"; n_rows];
        let mut cols: Vec<Arc<dyn arrow::array::Array>> = vec![
            Arc::new(StringArray::from(ids)),
            Arc::new(StringArray::from(seqs)),
        ];
        for i in 0..n_ind {
            let data: Vec<u16> = (0..n_rows)
                .map(|r| {
                    // ~25% non-zero depths
                    if (r + i + b) % 4 == 0 {
                        ((r + i) % 20 + 1) as u16
                    } else {
                        0
                    }
                })
                .collect();
            cols.push(Arc::new(UInt16Array::from(data)));
        }
        batches.push(RecordBatch::try_new(schema.clone(), cols).unwrap());
    }

    let arrow = ArrowMarkerSource::from_batches(batches, None, 1).unwrap();
    let min_depth = 1u16;

    // Correctness: columnar == generic stream histogram
    let col = arrow
        .freq_histogram_columnar(min_depth)
        .expect("columnar path")
        .unwrap();
    // Force Marker materialisation path (not columnar) for comparison
    let mut stream_hist = vec![0u32; n_ind + 1];
    arrow
        .for_each(|m| {
            stream_hist[m.n_individuals as usize] += 1;
        })
        .unwrap();
    assert_eq!(
        col, stream_hist,
        "columnar tile reduce must match Marker stream"
    );

    // Demonstrable gain: time columnar vs forced Marker materialisation
    let t0 = std::time::Instant::now();
    for _ in 0..8 {
        let _ = arrow.freq_histogram_columnar(min_depth).unwrap().unwrap();
    }
    let col_ns = t0.elapsed().as_nanos();

    let t1 = std::time::Instant::now();
    for _ in 0..8 {
        let mut h = vec![0u32; n_ind + 1];
        arrow
            .for_each(|m| {
                h[m.n_individuals as usize] += 1;
            })
            .unwrap();
        std::hint::black_box(h);
    }
    let stream_ns = t1.elapsed().as_nanos();

    eprintln!(
        "arrow_columnar_ns={col_ns} marker_stream_ns={stream_ns} speedup≈{:.2}x",
        stream_ns as f64 / col_ns as f64
    );
    assert!(
        col_ns < stream_ns,
        "columnar Arrow tile path should beat Marker materialisation: col={col_ns} stream={stream_ns}"
    );
}

/// Rows of `rows` markers in `n_batches` batches, with depths from 0 to 12.
#[cfg(feature = "parallel")]
fn long_table(rows: usize, n_batches: usize) -> Vec<RecordBatch> {
    use arrow::array::{ArrayRef, UInt16Array};
    use std::sync::Arc;

    let per_batch = rows / n_batches;
    (0..n_batches)
        .map(|batch| {
            let numbers = batch * per_batch..(batch + 1) * per_batch;
            let ids = StringArray::from_iter_values(numbers.clone().map(|row| row.to_string()));
            let tags = numbers.clone().map(|row| format!("ACGT{row}"));
            let sequences = StringArray::from_iter_values(tags);
            let mut columns: Vec<(String, ArrayRef)> = vec![
                ("id".to_string(), Arc::new(ids)),
                ("sequence".to_string(), Arc::new(sequences)),
            ];
            for ind in 0..9_usize {
                let depth = |row: usize| ((row * (ind + 3) + row / 7) % 13) as u16;
                let depths = UInt16Array::from_iter_values(numbers.clone().map(depth));
                columns.push((format!("ind{ind}"), Arc::new(depths)));
            }
            RecordBatch::try_from_iter(columns).unwrap()
        })
        .collect()
}

/// The parallel walks of a table in one batch, and in several, give the rows of the
/// serial walk in its order.
#[cfg(feature = "parallel")]
#[test]
fn parallel_walks_of_arrow_and_parquet_match_the_serial_walk() {
    use crate::marker::Marker;

    type Seen = (String, String, Vec<u16>, u32);
    fn seen(marker: &Marker) -> Seen {
        (
            marker.id.clone(),
            marker.sequence.clone(),
            marker.individual_depths.clone(),
            marker.n_individuals,
        )
    }
    fn check<S: MarkerStream>(source: &S, rows: usize) {
        let mut serial = Vec::new();
        source.for_each(|marker| serial.push(seen(marker))).unwrap();
        assert_eq!(serial.len(), rows);
        let ids: Vec<String> = (0..rows).map(|row| row.to_string()).collect();
        assert!(serial.iter().map(|row| &row.0).eq(&ids));

        let all = source.par_filter_map_collect(|m| Some(seen(m))).unwrap();
        assert!(all == serial);

        let kept: Vec<Seen> = serial.iter().filter(|row| row.3 == 4).cloned().collect();
        assert!(!kept.is_empty() && kept.len() < rows);
        let collected = source
            .par_filter_map_collect(|m| (m.n_individuals == 4).then(|| seen(m)))
            .unwrap();
        assert!(collected == kept);
        let filtered = source
            .par_filter_map_presence(
                |presence, n| (presence.count_total() == 4).then_some(n),
                |n, marker| {
                    assert_eq!(n, 4);
                    seen(marker)
                },
            )
            .unwrap();
        assert!(filtered == kept);

        let total: u64 = serial.iter().map(|row| u64::from(row.3)).sum();
        let folded = source
            .par_fold_reduce(
                0_u64,
                |sum, marker| *sum += u64::from(marker.n_individuals),
                |a, b| a + b,
            )
            .unwrap();
        assert_eq!(folded, total);
    }

    for n_batches in [1, 3] {
        let rows = 30_000;
        let batches = long_table(rows, n_batches);
        let arrow = ArrowMarkerSource::from_batches(batches, None, 6).unwrap();
        check(&arrow, rows);
        let spilled = ParquetMarkerSource::spill_from_arrow(&arrow).unwrap();
        check(&spilled, rows);
    }
}

/// Text and depth of a cell of each type: nulls, negative, broken and too large values, and
/// types that hold neither.
#[test]
fn cells_of_every_type_are_read_as_text_and_depth() {
    use arrow::array::*;
    use std::sync::Arc;

    let check = |column: ArrayRef, expected: &[(&str, u16)]| {
        let kind = column.data_type().clone();
        let sequence: ArrayRef = Arc::new(StringArray::from(vec!["ACGT"; column.len()]));
        let batch = RecordBatch::try_from_iter_with_nullable([
            ("id", Arc::clone(&column), true),
            ("sequence", sequence, false),
            ("ind", column, true),
        ])
        .unwrap();
        let source = ArrowMarkerSource::from_batches(vec![batch], None, 1).unwrap();
        let mut cells = Vec::new();
        source
            .for_each(|marker| cells.push((marker.id.clone(), marker.individual_depths[0])))
            .unwrap();
        let expected: Vec<(String, u16)> = expected
            .iter()
            .map(|&(text, depth)| (text.to_owned(), depth))
            .collect();
        assert_eq!(cells, expected, "{kind}");

        let present = expected.iter().filter(|cell| cell.1 >= 1).count() as u32;
        let frequency = source.freq_histogram_columnar(1).unwrap().unwrap();
        assert_eq!(
            frequency,
            [expected.len() as u32 - present, present],
            "{kind}"
        );
    };

    check(
        Arc::new(Int8Array::from(vec![None, Some(-3), Some(7), Some(127)])),
        &[("", 0), ("-3", 0), ("7", 7), ("127", 127)],
    );
    check(
        Arc::new(Int16Array::from(vec![None, Some(-3), Some(i16::MAX)])),
        &[("", 0), ("-3", 0), ("32767", 32767)],
    );
    check(
        Arc::new(Int32Array::from(vec![None, Some(i32::MIN), Some(70_000)])),
        &[("", 0), ("-2147483648", 0), ("70000", u16::MAX)],
    );
    check(
        Arc::new(Int64Array::from(vec![None, Some(-3), Some(i64::MAX)])),
        &[("", 0), ("-3", 0), ("9223372036854775807", u16::MAX)],
    );
    check(
        Arc::new(UInt8Array::from(vec![None, Some(0), Some(255)])),
        &[("", 0), ("0", 0), ("255", 255)],
    );
    check(
        Arc::new(UInt16Array::from(vec![None, Some(0), Some(u16::MAX)])),
        &[("", 0), ("0", 0), ("65535", u16::MAX)],
    );
    check(
        Arc::new(UInt32Array::from(vec![None, Some(9), Some(70_000)])),
        &[("", 0), ("9", 9), ("70000", u16::MAX)],
    );
    check(
        Arc::new(UInt64Array::from(vec![None, Some(9), Some(u64::MAX)])),
        &[("", 0), ("9", 9), ("18446744073709551615", u16::MAX)],
    );
    let floats = [
        ("", 0),
        ("-3", 0),
        ("0", 0),
        ("7", 7),
        ("65535", u16::MAX),
        ("1000000000", u16::MAX),
        ("", 0),
        ("", 0),
    ];
    check(
        Arc::new(Float32Array::from(vec![
            None,
            Some(-3.0),
            Some(0.4),
            Some(6.5),
            Some(65_534.7),
            Some(1e9),
            Some(f32::NAN),
            Some(f32::INFINITY),
        ])),
        &floats,
    );
    check(
        Arc::new(Float64Array::from(vec![
            None,
            Some(-3.0),
            Some(0.4),
            Some(6.5),
            Some(65_534.7),
            Some(1e9),
            Some(f64::NAN),
            Some(f64::INFINITY),
        ])),
        &floats,
    );
    let texts = vec![None, Some("7"), Some(" 12 "), Some("x"), Some("70000")];
    let read = [("", 0), ("7", 7), (" 12 ", 12), ("x", 0), ("70000", 65535)];
    check(Arc::new(StringArray::from(texts.clone())), &read);
    check(Arc::new(LargeStringArray::from(texts)), &read);
    check(
        Arc::new(BooleanArray::from(vec![None, Some(true)])),
        &[("", 0), ("", 0)],
    );
}
