//! Source-trait parity tests: the same fixture, iterated through
//! `MarkersTableStream` (file), `ArrowMarkerSource` (in-memory) and
//! `ParquetMarkerSource` (spill) must produce identical Marker views and
//! identical command outputs.

use std::io::Write;
use std::sync::Arc;

use arrow::array::{
    Array, ArrayRef, BinaryArray, BooleanArray, Date32Array, DictionaryArray, Float64Array,
    Int8Array, Int16Array, Int32Array, Int64Array, NullArray, StringArray, UInt16Array,
    UInt32Array, UInt64Array,
};
use arrow::compute::cast;
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;

use crate::commands;
use crate::marker::Marker;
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

/// Text and depth of a cell of each type: nulls, missing and too large values, and what is no
/// depth.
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
        Arc::new(Int8Array::from(vec![None, Some(7), Some(127)])),
        &[("", 0), ("7", 7), ("127", 127)],
    );
    check(
        Arc::new(Int16Array::from(vec![None, Some(i16::MAX)])),
        &[("", 0), ("32767", 32767)],
    );
    check(
        Arc::new(Int32Array::from(vec![None, Some(70_000)])),
        &[("", 0), ("70000", u16::MAX)],
    );
    check(
        Arc::new(Int64Array::from(vec![None, Some(i64::MAX)])),
        &[("", 0), ("9223372036854775807", u16::MAX)],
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
        ("0", 0),
        ("7", 7),
        ("65535", u16::MAX),
        ("1000000000", u16::MAX),
        ("", 0),
    ];
    check(
        Arc::new(Float32Array::from(vec![
            None,
            Some(-0.0),
            Some(7.0),
            Some(65_535.0),
            Some(1e9),
            Some(f32::NAN),
        ])),
        &floats,
    );
    check(
        Arc::new(Float64Array::from(vec![
            None,
            Some(-0.0),
            Some(7.0),
            Some(65_535.0),
            Some(1e9),
            Some(f64::NAN),
        ])),
        &floats,
    );
    let texts = vec![None, Some("7"), Some(" 12 "), Some("70000")];
    let read = [("", 0), ("7", 7), (" 12 ", 12), ("70000", 65535)];
    check(Arc::new(StringArray::from(texts.clone())), &read);
    check(Arc::new(LargeStringArray::from(texts)), &read);

    let refused: [(ArrayRef, &str); 11] = [
        (Arc::new(Int8Array::from(vec![7, -3])), "-3"),
        (Arc::new(Int16Array::from(vec![7, -3])), "-3"),
        (Arc::new(Int32Array::from(vec![7, i32::MIN])), "-2147483648"),
        (Arc::new(Int64Array::from(vec![7, -3])), "-3"),
        (Arc::new(Float32Array::from(vec![7.0, -3.0])), "-3"),
        (Arc::new(Float32Array::from(vec![7.0, 6.5])), "6.5"),
        (Arc::new(Float64Array::from(vec![7.0, 0.4])), "0.4"),
        (Arc::new(Float64Array::from(vec![7.0, 65_534.7])), "65534.7"),
        (
            Arc::new(Float64Array::from(vec![7.0, f64::INFINITY])),
            "inf",
        ),
        (Arc::new(StringArray::from(vec!["7", "x"])), "x"),
        (Arc::new(LargeStringArray::from(vec!["7", "x"])), "x"),
    ];
    for (column, value) in refused {
        let error = read_depths(&column).unwrap_err();
        assert!(error.contains("column \"ind\", row 1 "), "{error}");
        assert!(error.contains(value), "{error}");
    }
    let flags: ArrayRef = Arc::new(BooleanArray::from(vec![None, Some(true)]));
    let error = read_depths(&flags).unwrap_err();
    assert!(
        error.contains("column \"ind\" has the type Boolean"),
        "{error}"
    );
}

/// Id, sequence and depth of each marker of a table with one individual, `ind`. The table in
/// memory and its Parquet copy give the same.
fn cells(
    id: &ArrayRef,
    sequence: &ArrayRef,
    depth: &ArrayRef,
) -> Result<Vec<(String, String, u16)>, String> {
    let batch = RecordBatch::try_from_iter_with_nullable([
        ("id", Arc::clone(id), true),
        ("sequence", Arc::clone(sequence), true),
        ("ind", Arc::clone(depth), true),
    ])
    .unwrap();
    // The second batch shows that rows are counted over the whole table
    let rest = batch.num_rows() - 2;
    let source =
        ArrowMarkerSource::from_batches(vec![batch.slice(0, 2), batch.slice(2, rest)], None, 1)
            .map_err(|error| error.to_string())?;
    let mut in_memory = Vec::new();
    source
        .for_each(|marker| in_memory.push(cell(marker)))
        .map_err(|error| error.to_string())?;
    let mut spilled = Vec::new();
    ParquetMarkerSource::spill_from_arrow(&source)
        .unwrap()
        .for_each(|marker| spilled.push(cell(marker)))
        .unwrap();
    assert_eq!(in_memory, spilled, "Parquet copy of {}", depth.data_type());

    let mut frequency = vec![0; 2];
    for cell in &in_memory {
        frequency[usize::from(cell.2 >= 1)] += 1;
    }
    let columnar = source.freq_histogram_columnar(1).unwrap().unwrap();
    assert_eq!(columnar, frequency, "frequency of {}", depth.data_type());
    Ok(in_memory)
}

fn cell(marker: &Marker) -> (String, String, u16) {
    let depth = marker.individual_depths[0];
    (marker.id.clone(), marker.sequence.clone(), depth)
}

fn texts() -> ArrayRef {
    Arc::new(StringArray::from(vec![
        Some("AC"),
        None,
        Some("GT"),
        Some("AC"),
    ]))
}

fn depths() -> ArrayRef {
    Arc::new(UInt16Array::from(vec![3, 0, 5, 7]))
}

const INTEGERS: [DataType; 8] = [
    DataType::Int8,
    DataType::Int16,
    DataType::Int32,
    DataType::Int64,
    DataType::UInt8,
    DataType::UInt16,
    DataType::UInt32,
    DataType::UInt64,
];

/// Strings, large strings, string views, and dictionaries of them with each type of key.
#[test]
fn text_columns_of_every_encoding_are_read() {
    let expected: Vec<_> = [("AC", 3), ("", 0), ("GT", 5), ("AC", 7)]
        .map(|(text, depth)| (text.to_owned(), text.to_owned(), depth))
        .into();
    for text in [DataType::Utf8, DataType::LargeUtf8, DataType::Utf8View] {
        let plain = cast(&texts(), &text).unwrap();
        assert_eq!(
            cells(&plain, &plain, &depths()),
            Ok(expected.clone()),
            "{text}"
        );
        for key in INTEGERS {
            let dictionary = DataType::Dictionary(Box::new(key), Box::new(text.clone()));
            let encoded = cast(&texts(), &dictionary).unwrap();
            assert_eq!(encoded.data_type(), &dictionary);
            let read = cells(&encoded, &encoded, &depths());
            assert_eq!(read, Ok(expected.clone()), "{dictionary}");
        }
    }
}

/// A category without a name, and a column in which no row has a category.
#[test]
fn missing_categories_are_empty_text() {
    let values: ArrayRef = Arc::new(StringArray::from(vec![None, Some("AC")]));
    let keys = Int8Array::from(vec![Some(0), Some(1), None, Some(1)]);
    let unnamed: ArrayRef = Arc::new(DictionaryArray::new(keys, values));
    let none: ArrayRef = Arc::new(DictionaryArray::new(
        Int8Array::new_null(4),
        Arc::new(StringArray::new_null(0)),
    ));
    let read = cells(&unnamed, &none, &depths()).unwrap();
    let expected = [("", "", 3), ("AC", "", 0), ("", "", 5), ("AC", "", 7)];
    assert_eq!(
        read,
        expected.map(|(id, sequence, depth)| (id.into(), sequence.into(), depth))
    );
}

/// A depth above 65535 counts as 65535, as in a merged table.
#[test]
fn integer_depths_are_read_and_negative_ones_are_refused() {
    for kind in INTEGERS {
        let column = cast(&depths(), &kind).unwrap();
        assert_eq!(read_depths(&column), Ok(vec![3, 0, 5, 7]), "{kind}");
    }
    let large: [ArrayRef; 4] = [
        Arc::new(Int32Array::from(vec![65_535, 65_536, 70_000, i32::MAX])),
        Arc::new(Int64Array::from(vec![65_535, 65_536, 1 << 40, i64::MAX])),
        Arc::new(UInt32Array::from(vec![65_535, 65_536, 70_000, u32::MAX])),
        Arc::new(UInt64Array::from(vec![65_535, 65_536, 1 << 40, u64::MAX])),
    ];
    for column in large {
        assert_eq!(
            read_depths(&column),
            Ok(vec![u16::MAX; 4]),
            "{}",
            column.data_type()
        );
    }
    let refused: [(ArrayRef, &str); 4] = [
        (Arc::new(Int8Array::from(vec![0, 1, 2, -1])), "-1"),
        (Arc::new(Int16Array::from(vec![0, 1, 2, -300])), "-300"),
        (Arc::new(Int32Array::from(vec![0, 1, 2, -70_000])), "-70000"),
        (
            Arc::new(Int64Array::from(vec![0, 1, 2, i64::MIN])),
            "-9223372036854775808",
        ),
    ];
    for (column, value) in refused {
        let error = read_depths(&column).unwrap_err();
        assert!(error.contains("column \"ind\", row 3"), "{error}");
        assert!(error.contains(value), "{error}");
    }
}

fn read_depths(column: &ArrayRef) -> Result<Vec<u16>, String> {
    let sequence: ArrayRef = Arc::new(StringArray::from(vec!["ACGT"; column.len()]));
    let cells = cells(&sequence, &sequence, column)?;
    Ok(cells.iter().map(|cell| cell.2).collect())
}

/// Floating-point columns come from tables with missing depths, which are NaN there.
#[test]
fn whole_floating_point_depths_are_read_and_others_are_refused() {
    for kind in [DataType::Float16, DataType::Float32, DataType::Float64] {
        let whole: ArrayRef = Arc::new(Float64Array::from(vec![
            Some(3.0),
            Some(f64::NAN),
            None,
            Some(2048.0),
        ]));
        let column = cast(&whole, &kind).unwrap();
        let read = cells(&texts(), &texts(), &column).unwrap();
        assert_eq!(
            read.iter().map(|cell| cell.2).collect::<Vec<_>>(),
            [3, 0, 0, 2048],
            "{kind}"
        );
        for value in [0.5, -1.0, f64::INFINITY] {
            let broken: ArrayRef = Arc::new(Float64Array::from(vec![0.0, 1.0, value, 2.0]));
            let column = cast(&broken, &kind).unwrap();
            let error = cells(&texts(), &texts(), &column).unwrap_err();
            assert!(error.contains("column \"ind\", row 2"), "{error}");
            assert!(error.contains(&value.to_string()), "{error}");
        }
    }
    let large: ArrayRef = Arc::new(Float64Array::from(vec![0.0, 65_535.0, 65_536.0, 1e300]));
    assert_eq!(
        read_depths(&large),
        Ok(vec![0, u16::MAX, u16::MAX, u16::MAX])
    );
}

/// A text cell is read as the number that it spells, whatever the encoding.
#[test]
fn depths_written_as_text_follow_the_rule_of_numbers() {
    let read = [
        (None, 0),
        (Some(""), 0),
        (Some("  "), 0),
        (Some("NaN"), 0),
        (Some("12"), 12),
        (Some(" 12 "), 12),
        (Some("12.0"), 12),
        (Some("1e3"), 1000),
        (Some("007"), 7),
        (Some("65535"), u16::MAX),
        (Some("70000"), u16::MAX),
        (Some("99999999999999999999999"), u16::MAX),
        (Some("1e9"), u16::MAX),
    ];
    let refused = [
        "-1", "2.5", "-0.5", "inf", "-inf", "NA", "x", "10a", "1,000", "0x10", "1 2",
    ];
    for kind in [DataType::Utf8, DataType::LargeUtf8, DataType::Utf8View] {
        let text: ArrayRef = Arc::new(StringArray::from_iter(read.map(|cell| cell.0)));
        let depths = read.map(|cell| cell.1).to_vec();
        assert_eq!(
            read_depths(&cast(&text, &kind).unwrap()),
            Ok(depths),
            "{kind}"
        );
        for value in refused {
            let text: ArrayRef = Arc::new(StringArray::from(vec!["1", "", value, "2"]));
            let error = read_depths(&cast(&text, &kind).unwrap()).unwrap_err();
            assert!(error.contains("column \"ind\", row 2 "), "{error}");
            assert!(error.contains(value), "{error}");
        }
    }
}

/// A column without any value has the type null, and so have the values of its categories.
#[test]
fn columns_without_any_value_are_empty_text_and_no_depth() {
    let nothing: ArrayRef = Arc::new(NullArray::new(4));
    assert_eq!(read_depths(&nothing), Ok(vec![0; 4]));
    let categories: ArrayRef = Arc::new(DictionaryArray::new(
        Int8Array::new_null(4),
        Arc::new(NullArray::new(0)),
    ));
    for column in [nothing, categories] {
        let read = cells(&column, &column, &depths()).unwrap();
        let expected = [3, 0, 5, 7].map(|depth| (String::new(), String::new(), depth));
        assert_eq!(read, expected, "{}", column.data_type());
    }
}

/// The message of a batch is one block of memory. No column of a source keeps it when depths are
/// converted.
#[test]
fn a_source_does_not_keep_the_message_of_converted_depths() {
    let rows = 1000;
    let dictionary = DataType::Dictionary(Box::new(DataType::Int32), Box::new(DataType::Utf8));
    // Strings of at most 12 bytes are stored inside a string view
    let cell = |row: usize, width: usize| (row != 1).then(|| format!("{row:0>width$}"));
    for kind in [
        DataType::Utf8,
        DataType::LargeUtf8,
        DataType::Utf8View,
        dictionary,
    ] {
        let strings = |width: usize| {
            let text: StringArray = (0..rows).map(|row| cell(row, width)).collect();
            cast(&text, &kind).unwrap()
        };
        let mut columns = vec![
            ("id".to_owned(), strings(4)),
            ("sequence".to_owned(), strings(20)),
            ("ind".to_owned(), Arc::new(UInt16Array::from(vec![4; rows]))),
        ];
        for individual in 0..50 {
            let depths: ArrayRef = Arc::new(Float64Array::from(vec![4.0; rows]));
            columns.push((format!("ind{individual}"), depths));
        }
        let batch = RecordBatch::try_from_iter_with_nullable(
            columns
                .into_iter()
                .map(|(name, column)| (name, column, true)),
        )
        .unwrap();
        let mut bytes = Vec::new();
        let mut writer =
            arrow::ipc::writer::StreamWriter::try_new(&mut bytes, &batch.schema()).unwrap();
        writer.write(&batch).unwrap();
        writer.finish().unwrap();

        let source = ArrowMarkerSource::from_ipc_bytes(&bytes, None, 1).unwrap();
        let mut row = 0;
        source
            .for_each(|marker| {
                assert_eq!(marker.id, cell(row, 4).unwrap_or_default());
                assert_eq!(marker.sequence, cell(row, 20).unwrap_or_default());
                assert_eq!(marker.individual_depths, [4; 51]);
                row += 1;
            })
            .unwrap();
        assert_eq!(row, rows);
        for (index, column) in source.batches()[0].columns().iter().enumerate() {
            let size = column.get_buffer_memory_size();
            assert!(size < 100_000, "column {index} from {kind}: {size} bytes");
        }
    }
}

/// Depths without nulls are kept as they are, and depths with nulls are converted. Both kinds of
/// batch have the same types afterwards.
#[test]
fn kept_and_converted_batches_have_one_schema() {
    let mixed: ArrayRef = Arc::new(UInt16Array::from(vec![Some(3), Some(0), None, Some(7)]));
    for kind in [DataType::Utf8, DataType::LargeUtf8, DataType::Utf8View] {
        let text = cast(&texts(), &kind).unwrap();
        let read = cells(&text, &text, &mixed).unwrap();
        let depths: Vec<u16> = read.iter().map(|cell| cell.2).collect();
        assert_eq!(depths, [3, 0, 0, 7], "{kind}");
    }
}

#[test]
fn numbers_in_text_columns_are_read_as_their_digits() {
    for kind in INTEGERS {
        let column = cast(&depths(), &kind).unwrap();
        let read = cells(&column, &texts(), &depths()).unwrap();
        assert_eq!(
            read.iter().map(|cell| cell.0.as_str()).collect::<Vec<_>>(),
            ["3", "0", "5", "7"],
            "{kind}"
        );
        let categories = DataType::Dictionary(Box::new(DataType::Int8), Box::new(kind));
        let column = cast(&column, &categories).unwrap();
        let read = cells(&column, &texts(), &depths()).unwrap();
        assert_eq!(read[3].0, "7", "{categories}");
    }
    let extremes: ArrayRef = Arc::new(Int64Array::from(vec![-3, i64::MIN, i64::MAX, 0]));
    let read = cells(&extremes, &texts(), &depths()).unwrap();
    assert_eq!(
        read.iter().map(|cell| cell.0.as_str()).collect::<Vec<_>>(),
        ["-3", "-9223372036854775808", "9223372036854775807", "0"]
    );
    let whole: ArrayRef = Arc::new(Float64Array::from(vec![
        Some(-3.0),
        None,
        Some(1e9),
        Some(f64::NAN),
    ]));
    let read = cells(&whole, &texts(), &depths()).unwrap();
    assert_eq!(
        read.iter().map(|cell| cell.0.as_str()).collect::<Vec<_>>(),
        ["-3", "", "1000000000", ""]
    );
    let fraction: ArrayRef = Arc::new(Float64Array::from(vec![1.0, 2.0, 6.5, 3.0]));
    let error = cells(&fraction, &texts(), &depths()).unwrap_err();
    assert!(
        error.contains("column \"id\", row 2") && error.contains("6.5"),
        "{error}"
    );
    let infinite: ArrayRef = Arc::new(Float64Array::from(vec![1.0, 2.0, 3.0, f64::INFINITY]));
    let error = cells(&texts(), &infinite, &depths()).unwrap_err();
    assert!(
        error.contains("column \"sequence\", row 3") && error.contains("inf"),
        "{error}"
    );
}

/// A type that holds neither text nor depths is named together with its column.
#[test]
fn columns_of_other_types_are_refused() {
    let flags: ArrayRef = Arc::new(BooleanArray::from(vec![true, false, true, true]));
    let bytes: ArrayRef = Arc::new(BinaryArray::from_vec(vec![b"AC"; 4]));
    let days: ArrayRef = Arc::new(Date32Array::from(vec![1, 2, 3, 4]));
    for (column, kind) in [(flags, "Boolean"), (bytes, "Binary"), (days, "Date32")] {
        for (name, read) in [
            ("id", cells(&column, &texts(), &depths())),
            ("sequence", cells(&texts(), &column, &depths())),
            ("ind", cells(&texts(), &texts(), &column)),
        ] {
            let error = read.unwrap_err();
            assert!(
                error.contains(&format!("column \"{name}\"")) && error.contains(kind),
                "{error}"
            );
        }
    }
    let categories = DataType::Dictionary(Box::new(DataType::Int8), Box::new(DataType::Int64));
    let error = cells(&texts(), &texts(), &cast(&depths(), &categories).unwrap()).unwrap_err();
    assert!(
        error.contains("column \"ind\"") && error.contains("Dictionary"),
        "{error}"
    );
}

/// Columns are converted at the same time, and the error is still that of the first one.
#[test]
fn the_first_column_that_cannot_be_read_is_named() {
    let text: ArrayRef = Arc::new(StringArray::from(vec!["AC", "GT"]));
    let mut columns = vec![
        ("id".to_owned(), text.clone()),
        ("sequence".to_owned(), text),
    ];
    for individual in 0..40 {
        let depth = if individual >= 7 { -1 } else { 3 };
        let depths: ArrayRef = Arc::new(Int64Array::from(vec![5, depth]));
        columns.push((format!("ind{individual}"), depths));
    }
    let batch = RecordBatch::try_from_iter(columns).unwrap();
    for _ in 0..20 {
        let source = ArrowMarkerSource::from_batches(vec![batch.clone()], None, 1);
        let error = source.err().unwrap().to_string();
        assert!(error.contains("column \"ind7\", row 1 "), "{error}");
    }
}
