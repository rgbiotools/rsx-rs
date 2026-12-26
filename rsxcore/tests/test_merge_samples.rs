// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Repeated library names and repeated sequences have independent orders.

use rsx_core::commands::merge::{MergeParams, run};
use std::fs;

fn example(dir: &std::path::Path, size: usize, parquet: bool) -> MergeParams {
    let a = dir.join("a.tsv");
    let b = dir.join("b.tsv");
    fs::write(
        &a,
        "id\tsequence\ts2\ts1\n0\tACGT\t7\t65534\n1\tGGGG\t0\t5\n",
    )
    .unwrap();
    fs::write(
        &b,
        "id\tsequence\ts1\ts3\ts2\n4\tACGT\t9\t5\t6\n5\tACGT\t3\t1\t8\n",
    )
    .unwrap();
    MergeParams {
        input_files: vec![a.to_str().unwrap().into(), b.to_str().unwrap().into()],
        output_file_path: dir.join("output").to_str().unwrap().into(),
        buffer_size: Some(size),
        output_parquet: parquet,
    }
}

#[test]
fn both_apis_reject_empty_merges_before_opening_the_output() {
    use rsx_core::c_api::commands::rsx_merge;
    use rsx_core::status::rsx_status_t;
    use std::ffi::CString;

    let dir = tempfile::tempdir().unwrap();
    let mut params = example(dir.path(), 1, false);
    params.input_files.clear();
    assert!(run(&params).is_err());
    let path = CString::new(params.output_file_path.as_str()).unwrap();
    let names = [c"unused".as_ptr()];
    // Both pointers remain valid for the duration of the call.
    let result = unsafe { rsx_merge(names.as_ptr(), 0, path.as_ptr(), 0, false) };
    assert_eq!(result, rsx_status_t::RSX_INVALID_PARAMETER);
    assert!(!std::path::Path::new(&params.output_file_path).exists());
}

#[test]
fn sample_order_follows_first_appearance_and_depths_saturate() {
    let dir = tempfile::tempdir().unwrap();
    for size in [1, 20] {
        let params = example(dir.path(), size, false);
        run(&params).unwrap();
        let body = fs::read_to_string(&params.output_file_path).unwrap();
        let mut lines = body.lines();
        assert_eq!(lines.next().unwrap().trim(), "#Number of markers : 2");
        assert_eq!(lines.next(), Some("id\tsequence\ts2\ts1\ts3"));
        let mut rows: Vec<_> = lines.map(|s| s.split_once('\t').unwrap().1).collect();
        rows.sort();
        assert_eq!(rows, ["ACGT\t21\t65535\t6", "GGGG\t0\t5\t0"]);
    }
}

#[test]
fn a_malformed_input_cannot_assign_depths_to_other_samples() {
    let dir = tempfile::tempdir().unwrap();
    let params = example(dir.path(), 1, false);
    for table in [
        "id\tsequence\ta\ta\n0\tACGT\t1\t2\n",
        "id\tsequence\ta\tb\n0\tACGT\t1\n",
        "id\tsequence\ta\n0\tACGT\t1\t2\n",
    ] {
        fs::write(&params.input_files[0], table).unwrap();
        assert!(run(&params).is_err());
    }
}

#[cfg(feature = "parquet-io")]
#[test]
fn parquet_and_tsv_share_the_sample_map() {
    use arrow::array::{StringArray, UInt16Array};
    use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;

    let dir = tempfile::tempdir().unwrap();
    let params = example(dir.path(), 1, true);
    run(&params).unwrap();
    let file = fs::File::open(&params.output_file_path).unwrap();
    let mut reader = ParquetRecordBatchReaderBuilder::try_new(file)
        .unwrap()
        .build()
        .unwrap();
    let batch = reader.next().unwrap().unwrap();
    assert_eq!(batch.num_columns(), 5);
    assert_eq!(batch.num_rows(), 2);
    let sequences = batch
        .column(1)
        .as_any()
        .downcast_ref::<StringArray>()
        .unwrap();
    let i = (0..2).find(|&i| sequences.value(i) == "ACGT").unwrap();
    for (column, (name, depth)) in [("s2", 21), ("s1", 65535), ("s3", 6)]
        .into_iter()
        .enumerate()
    {
        assert_eq!(batch.schema().field(column + 2).name(), name);
        let data = batch
            .column(column + 2)
            .as_any()
            .downcast_ref::<UInt16Array>()
            .unwrap();
        assert_eq!(data.value(i), depth);
    }
}
