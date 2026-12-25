//! Source-trait parity tests: the same fixture, iterated through
//! `MarkersTableStream` (file), `ArrowMarkerSource` (in-memory) and
//! `ParquetMarkerSource` (spill) must produce identical Marker views and
//! identical command outputs.

use std::io::Write;
use std::sync::Arc;

use arrow::array::{
    Array, ArrayRef, BinaryArray, BooleanArray, Date32Array, DictionaryArray, Float64Array,
    Int8Array, Int16Array, Int32Array, Int64Array, StringArray, UInt16Array, UInt32Array,
    UInt64Array,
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

/// Text and depth of the cells of each type: nulls, negative, broken and too large values. An
/// expected error is the first row with a value that cannot be kept.
#[test]
fn cells_of_every_type_are_read_as_text_and_depth() {
    use arrow::array::{Float32Array, LargeStringArray, UInt8Array};

    let check = |column: ArrayRef, texts: Result<&[&str], usize>, depths: Result<&[u16], usize>| {
        let kind = column.data_type();
        let sequence: ArrayRef = Arc::new(StringArray::from(vec!["ACGT"; column.len()]));
        match (cells(&column, &sequence, &sequence), texts) {
            (Ok(read), Ok(texts)) => {
                let read: Vec<&str> = read.iter().map(|cell| cell.0.as_str()).collect();
                assert_eq!(read, texts, "{kind}");
            }
            (Err(error), Err(row)) => {
                assert!(
                    error.contains(&format!("column \"id\", row {row} ")),
                    "{error}"
                );
            }
            (read, _) => panic!("{kind} as text: {read:?}"),
        }
        match (cells(&sequence, &sequence, &column), depths) {
            (Ok(read), Ok(depths)) => {
                let read: Vec<u16> = read.iter().map(|cell| cell.2).collect();
                assert_eq!(read, depths, "{kind}");
            }
            (Err(error), Err(row)) => {
                assert!(
                    error.contains(&format!("column \"ind\", row {row} ")),
                    "{error}"
                );
            }
            (read, _) => panic!("{kind} as depth: {read:?}"),
        }
    };

    check(
        Arc::new(Int8Array::from(vec![None, Some(-3), Some(7), Some(127)])),
        Ok(&["", "-3", "7", "127"]),
        Err(1),
    );
    check(
        Arc::new(Int16Array::from(vec![None, Some(i16::MAX), Some(-3)])),
        Ok(&["", "32767", "-3"]),
        Err(2),
    );
    check(
        Arc::new(Int32Array::from(vec![None, Some(i32::MIN), Some(70_000)])),
        Ok(&["", "-2147483648", "70000"]),
        Err(1),
    );
    check(
        Arc::new(Int64Array::from(vec![None, Some(65_535), Some(i64::MAX)])),
        Ok(&["", "65535", "9223372036854775807"]),
        Err(2),
    );
    check(
        Arc::new(UInt8Array::from(vec![None, Some(0), Some(255)])),
        Ok(&["", "0", "255"]),
        Ok(&[0, 0, 255]),
    );
    check(
        Arc::new(UInt16Array::from(vec![None, Some(0), Some(u16::MAX)])),
        Ok(&["", "0", "65535"]),
        Ok(&[0, 0, u16::MAX]),
    );
    check(
        Arc::new(UInt32Array::from(vec![None, Some(9), Some(70_000)])),
        Ok(&["", "9", "70000"]),
        Err(2),
    );
    check(
        Arc::new(UInt64Array::from(vec![None, Some(9), Some(u64::MAX)])),
        Ok(&["", "9", "18446744073709551615"]),
        Err(2),
    );
    check(
        Arc::new(Float32Array::from(vec![
            None,
            Some(-0.0),
            Some(f32::NAN),
            Some(65_535.0),
            Some(-3.0),
            Some(1e9),
            Some(0.4),
        ])),
        Err(6),
        Err(4),
    );
    check(
        Arc::new(Float64Array::from(vec![
            None,
            Some(-0.0),
            Some(f64::NAN),
            Some(65_534.7),
            Some(6.5),
            Some(f64::INFINITY),
        ])),
        Err(3),
        Err(3),
    );
    check(
        Arc::new(Float64Array::from(vec![
            None,
            Some(-0.0),
            Some(f64::NAN),
            Some(65_535.0),
        ])),
        Ok(&["", "0", "", "65535"]),
        Ok(&[0, 0, 0, u16::MAX]),
    );
    let texts = vec![None, Some("7"), Some(" 12 "), Some("x"), Some("70000")];
    let (text, depth) = (
        Ok(&["", "7", " 12 ", "x", "70000"][..]),
        Ok(&[0, 7, 12, 0, 65535][..]),
    );
    check(Arc::new(StringArray::from(texts.clone())), text, depth);
    check(Arc::new(LargeStringArray::from(texts)), text, depth);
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

#[test]
fn integer_depths_that_fit_are_read_and_others_are_refused() {
    for kind in INTEGERS {
        let column = cast(&depths(), &kind).unwrap();
        let read = cells(&texts(), &texts(), &column).unwrap();
        assert_eq!(
            read.iter().map(|cell| cell.2).collect::<Vec<_>>(),
            [3, 0, 5, 7],
            "{kind}"
        );
    }
    let refused: [(ArrayRef, &str); 7] = [
        (Arc::new(Int8Array::from(vec![0, 1, 2, -1])), "-1"),
        (Arc::new(Int16Array::from(vec![0, 1, 2, -300])), "-300"),
        (Arc::new(Int32Array::from(vec![0, 1, 2, 65_536])), "65536"),
        (
            Arc::new(Int64Array::from(vec![0, 1, 2, i64::MIN])),
            "-9223372036854775808",
        ),
        (
            Arc::new(Int64Array::from(vec![0, 1, 2, i64::MAX])),
            "9223372036854775807",
        ),
        (Arc::new(UInt32Array::from(vec![0, 1, 2, 70_000])), "70000"),
        (
            Arc::new(UInt64Array::from(vec![0, 1, 2, u64::MAX])),
            "18446744073709551615",
        ),
    ];
    for (column, value) in refused {
        let error = cells(&texts(), &texts(), &column).unwrap_err();
        assert!(error.contains("column \"ind\", row 3"), "{error}");
        assert!(error.contains(value), "{error}");
    }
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
    let large: ArrayRef = Arc::new(Float64Array::from(vec![0.0, 65_535.0, 65_536.0, 0.0]));
    let error = cells(&texts(), &texts(), &large).unwrap_err();
    assert!(
        error.contains("row 2") && error.contains("65536"),
        "{error}"
    );
}

/// Text that holds a number is read as the table reader does it, whatever the encoding.
#[test]
fn depths_written_as_text_are_read_from_every_string_type() {
    let digits: ArrayRef = Arc::new(StringArray::from(vec![
        Some("3"),
        None,
        Some(" 12 "),
        Some("7"),
    ]));
    for kind in [DataType::Utf8, DataType::LargeUtf8, DataType::Utf8View] {
        let read = cells(&texts(), &texts(), &cast(&digits, &kind).unwrap()).unwrap();
        assert_eq!(
            read.iter().map(|cell| cell.2).collect::<Vec<_>>(),
            [3, 0, 12, 7],
            "{kind}"
        );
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
