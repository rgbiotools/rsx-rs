// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `ArrowMarkerSource`: drives the analysis commands directly from
//! in-memory Arrow record batches with no TSV round-trip.
//!
//! Built from Arrow IPC bytes, the source synthesises the same
//! `TableHeader` / `groups` / `Marker` shapes the path-based reader
//! produces so the existing command logic does not have to care which
//! source it received.

use std::borrow::Cow;
use std::io;
use std::sync::Arc;

use arrow::array::{
    Array, ArrowPrimitiveType, AsArray, Float32Array, Float64Array, GenericStringArray, Int8Array,
    Int16Array, Int32Array, Int64Array, LargeStringArray, OffsetSizeTrait, PrimitiveArray,
    StringArray, UInt8Array, UInt16Array, UInt32Array, UInt64Array,
};
use arrow::datatypes::SchemaRef;
use arrow::record_batch::RecordBatch;

use crate::bitset::BitsetRow;
use crate::io::table_io::TableHeader;
use crate::marker::Marker;
use crate::popmap::Popmap;

use super::MarkerStream;

/// Rows that one task of a parallel walk reads.
#[cfg(feature = "parallel")]
const ROWS_PER_PIECE: usize = 8_192;

/// In-memory Arrow source. Holds Arc'd RecordBatches so cloning is cheap
/// (parallel iteration shares the underlying buffers).
pub struct ArrowMarkerSource {
    header: TableHeader,
    groups: Vec<String>,
    min_depth: u16,
    batches: Arc<[RecordBatch]>,
}

impl ArrowMarkerSource {
    /// Build a source from already-decoded RecordBatches.
    /// All batches must share the same schema (id, sequence, ind1, …, indN).
    pub fn from_batches(
        batches: Vec<RecordBatch>,
        popmap: Option<&Popmap>,
        min_depth: u16,
    ) -> Result<Self, ArrowSourceError> {
        let schema: SchemaRef = if let Some(b) = batches.first() {
            b.schema()
        } else {
            return Err(ArrowSourceError::EmptyInput);
        };
        for b in &batches {
            if b.schema() != schema {
                return Err(ArrowSourceError::HeterogeneousSchemas);
            }
        }

        if schema.fields().len() < 3 {
            return Err(ArrowSourceError::ShortSchema(schema.fields().len()));
        }

        let columns: Vec<String> = schema.fields().iter().map(|f| f.name().clone()).collect();
        let n_individuals = u16::try_from(columns.len() - 2)
            .map_err(|_| ArrowSourceError::TooManyIndividuals(columns.len() - 2))?;
        let n_markers: u64 = batches.iter().map(|b| b.num_rows() as u64).sum();

        let header = TableHeader {
            n_markers,
            n_individuals,
            columns,
        };

        let groups: Vec<String> = if let Some(pm) = popmap {
            let mut g = vec![String::new(), String::new()];
            for col in header.columns.iter().skip(2) {
                g.push(pm.get_group(col).unwrap_or("").to_string());
            }
            g
        } else {
            Vec::new()
        };

        Ok(Self {
            header,
            groups,
            min_depth,
            batches: batches.into(),
        })
    }

    /// Decode Arrow IPC stream bytes into an in-memory source.
    pub fn from_ipc_bytes(
        bytes: &[u8],
        popmap: Option<&Popmap>,
        min_depth: u16,
    ) -> Result<Self, ArrowSourceError> {
        let cursor = io::Cursor::new(bytes);
        let reader = arrow::ipc::reader::StreamReader::try_new(cursor, None)
            .map_err(|e| ArrowSourceError::IpcRead(e.to_string()))?;
        let mut batches = Vec::new();
        for b in reader {
            batches.push(b.map_err(|e| ArrowSourceError::IpcRead(e.to_string()))?);
        }
        Self::from_batches(batches, popmap, min_depth)
    }

    /// Number of markers across all batches (cached on the header).
    pub fn n_markers(&self) -> u64 {
        self.header.n_markers
    }

    /// Number of individual depth columns.
    pub fn n_individuals(&self) -> u16 {
        self.header.n_individuals
    }

    /// Borrow the underlying batches (e.g. for re-spilling to Parquet).
    pub fn batches(&self) -> &[RecordBatch] {
        &self.batches
    }

    /// Minimum depth threshold for filtering presence bits during iteration.
    pub fn min_depth(&self) -> u16 {
        self.min_depth
    }

    /// Materialise one `Marker` per row of the supplied batches.
    /// Shared between serial and parallel paths.
    fn for_each_in_batches<F>(batches: &[RecordBatch], n_individuals: u16, min_depth: u16, mut f: F)
    where
        F: FnMut(&Marker),
    {
        for batch in batches {
            Self::filter_batch(
                batch,
                n_individuals,
                min_depth,
                |_, _| Some(()),
                |(), marker| f(marker),
            );
        }
    }

    /// Read the depths of each row, ask `pred`, and read id and sequence only for the
    /// rows that pass.
    fn filter_batch<K, P, F>(
        batch: &RecordBatch,
        n_individuals: u16,
        min_depth: u16,
        pred: P,
        mut found: F,
    ) where
        P: Fn(&BitsetRow, u32) -> Option<K>,
        F: FnMut(K, &Marker),
    {
        let mut marker = Marker::new(n_individuals);
        let cols: Vec<Column> = batch
            .columns()
            .iter()
            .map(|c| Column::new(c.as_ref()))
            .collect();
        for row in 0..batch.num_rows() {
            marker.reset(false);
            for ind_idx in 0..n_individuals as usize {
                let depth = cols[ind_idx + 2].depth(row);
                marker.individual_depths[ind_idx] = depth;
                if depth >= min_depth {
                    marker.presence.set(ind_idx);
                    marker.n_individuals += 1;
                }
            }
            if let Some(key) = pred(&marker.presence, marker.n_individuals) {
                marker.id.push_str(&cols[0].text(row));
                marker.sequence.push_str(&cols[1].text(row));
                found(key, &marker);
            }
        }
    }

    /// The batches in table order, cut to at most [`ROWS_PER_PIECE`] rows. A data frame
    /// often comes as one batch, which would leave nothing to share. The pieces refer to
    /// the buffers of the batch and copy nothing.
    #[cfg(feature = "parallel")]
    fn pieces(&self) -> Vec<RecordBatch> {
        let mut pieces = Vec::new();
        for batch in self.batches.iter() {
            for start in (0..batch.num_rows()).step_by(ROWS_PER_PIECE) {
                let rows = ROWS_PER_PIECE.min(batch.num_rows() - start);
                pieces.push(batch.slice(start, rows));
            }
        }
        pieces
    }
}

impl MarkerStream for ArrowMarkerSource {
    fn header(&self) -> &TableHeader {
        &self.header
    }

    fn groups(&self) -> &[String] {
        &self.groups
    }

    fn count_markers(&self) -> io::Result<u64> {
        let mut n = 0u64;
        Self::for_each_in_batches(
            &self.batches,
            self.header.n_individuals,
            self.min_depth,
            |m| {
                if m.n_individuals > 0 {
                    n += 1;
                }
            },
        );
        Ok(n)
    }

    fn for_each<F>(&self, f: F) -> io::Result<()>
    where
        F: FnMut(&Marker),
    {
        Self::for_each_in_batches(&self.batches, self.header.n_individuals, self.min_depth, f);
        Ok(())
    }

    /// Columnar `freq` histogram: for each row count how many depth columns
    /// are ≥ `min_depth`, without allocating a `Marker` (tile = RecordBatch).
    fn freq_histogram_columnar(&self, min_depth: u16) -> Option<std::io::Result<Vec<u32>>> {
        let n_ind = self.header.n_individuals as usize;
        let mut frequency = vec![0u32; n_ind + 1];
        for batch in self.batches.iter() {
            let n_rows = batch.num_rows();
            if n_rows == 0 {
                continue;
            }

            let typed_depth_cols: Option<Vec<&UInt16Array>> = (0..n_ind)
                .map(|i| {
                    batch
                        .column(i + 2)
                        .as_any()
                        .downcast_ref::<UInt16Array>()
                        .filter(|column| column.null_count() == 0)
                })
                .collect();

            if let Some(depth_cols) = typed_depth_cols {
                // Canonical marker tables store u16 depths without nulls. Walk
                // each Arrow value buffer contiguously and accumulate one
                // presence count per row, avoiding a type dispatch per cell.
                let mut row_counts = vec![0u16; n_rows];
                for column in depth_cols {
                    for (count, depth) in row_counts.iter_mut().zip(column.values().iter()) {
                        *count += u16::from(*depth >= min_depth);
                    }
                }
                for present in row_counts {
                    frequency[present as usize] += 1;
                }
            } else {
                // Mixed, nullable, and non-u16 inputs retain the saturating
                // conversion contract shared with Marker materialisation.
                let depth_cols: Vec<Column> = (0..n_ind)
                    .map(|i| Column::new(batch.column(i + 2).as_ref()))
                    .collect();
                for row in 0..n_rows {
                    let present = depth_cols
                        .iter()
                        .filter(|column| column.depth(row) >= min_depth)
                        .count();
                    frequency[present] += 1;
                }
            }
        }
        Some(Ok(frequency))
    }

    #[cfg(feature = "parallel")]
    fn par_for_each<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(&Marker) + Send + Sync,
    {
        use rayon::prelude::*;
        let n_ind = self.header.n_individuals;
        let min_depth = self.min_depth;
        self.pieces().par_iter().for_each(|piece| {
            let single = std::slice::from_ref(piece);
            Self::for_each_in_batches(single, n_ind, min_depth, |m| f(m));
        });
        Ok(())
    }

    #[cfg(feature = "parallel")]
    fn par_fold_reduce<Acc, Fold, Reduce>(
        &self,
        init: Acc,
        fold: Fold,
        reduce: Reduce,
    ) -> io::Result<Acc>
    where
        Acc: Send + Sync + Clone,
        Fold: Fn(&mut Acc, &Marker) + Send + Sync + Clone,
        Reduce: Fn(Acc, Acc) -> Acc + Send + Sync,
    {
        use rayon::prelude::*;
        let n_ind = self.header.n_individuals;
        let min_depth = self.min_depth;

        if self.batches.is_empty() {
            return Ok(init);
        }

        let init_for_reduce = init.clone();
        let res = self
            .pieces()
            .par_iter()
            .fold(
                || init.clone(),
                |mut local, piece| {
                    let single = std::slice::from_ref(piece);
                    Self::for_each_in_batches(single, n_ind, min_depth, |m| fold(&mut local, m));
                    local
                },
            )
            .reduce(|| init_for_reduce.clone(), reduce);
        Ok(res)
    }

    #[cfg(feature = "parallel")]
    fn par_filter_map_collect<T, F>(&self, filter_map: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&Marker) -> Option<T> + Send + Sync,
    {
        // The filter may ask for id and sequence, so every row is read in full.
        let found =
            self.par_filter_map_presence(|_, _| Some(()), |(), marker| filter_map(marker))?;
        Ok(found.into_iter().flatten().collect())
    }

    #[cfg(feature = "parallel")]
    fn par_filter_map_presence<K, T, P, M>(&self, pred: P, materialize: M) -> io::Result<Vec<T>>
    where
        T: Send,
        P: Fn(&BitsetRow, u32) -> Option<K> + Send + Sync,
        M: Fn(K, &Marker) -> T + Send + Sync,
    {
        use rayon::prelude::*;
        let n_ind = self.header.n_individuals;
        let min_depth = self.min_depth;
        let parts: Vec<Vec<T>> = self
            .pieces()
            .par_iter()
            .map(|piece| {
                let mut part = Vec::new();
                Self::filter_batch(piece, n_ind, min_depth, &pred, |key, marker| {
                    part.push(materialize(key, marker));
                });
                part
            })
            .collect();
        Ok(parts.into_iter().flatten().collect())
    }
}

/// Failure while reading an in-memory Arrow marker source.
#[derive(Debug)]
pub enum ArrowSourceError {
    /// The source contained no batches.
    EmptyInput,
    /// The record batches do not share one schema.
    HeterogeneousSchemas,
    /// The schema has fewer than the `id`, `sequence`, and one individual column.
    ShortSchema(usize),
    /// The schema exceeds the 65535-individual limit.
    TooManyIndividuals(usize),
    /// The Arrow IPC stream could not be decoded.
    IpcRead(String),
}

impl std::fmt::Display for ArrowSourceError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::EmptyInput => write!(f, "empty Arrow IPC payload"),
            Self::HeterogeneousSchemas => {
                write!(f, "RecordBatches in the payload have non-matching schemas")
            }
            Self::ShortSchema(n) => write!(
                f,
                "markers table needs id, sequence, and >=1 individual; got {n} columns"
            ),
            Self::TooManyIndividuals(n) => write!(
                f,
                "markers table has {n} individuals; the limit is {}",
                u16::MAX
            ),
            Self::IpcRead(s) => write!(f, "Arrow IPC read failed: {s}"),
        }
    }
}

impl std::error::Error for ArrowSourceError {}

/// A column with its type resolved, so that reading a cell needs no test of the type.
enum Column<'a> {
    Int8(&'a Int8Array),
    Int16(&'a Int16Array),
    Int32(&'a Int32Array),
    Int64(&'a Int64Array),
    UInt8(&'a UInt8Array),
    UInt16(&'a UInt16Array),
    UInt32(&'a UInt32Array),
    UInt64(&'a UInt64Array),
    Float32(&'a Float32Array),
    Float64(&'a Float64Array),
    Utf8(&'a StringArray),
    LargeUtf8(&'a LargeStringArray),
    /// Any other type, whose cells read as nulls.
    Other,
}

impl<'a> Column<'a> {
    fn new(array: &'a dyn Array) -> Self {
        (array.as_primitive_opt().map(Self::Int8))
            .or_else(|| array.as_primitive_opt().map(Self::Int16))
            .or_else(|| array.as_primitive_opt().map(Self::Int32))
            .or_else(|| array.as_primitive_opt().map(Self::Int64))
            .or_else(|| array.as_primitive_opt().map(Self::UInt8))
            .or_else(|| array.as_primitive_opt().map(Self::UInt16))
            .or_else(|| array.as_primitive_opt().map(Self::UInt32))
            .or_else(|| array.as_primitive_opt().map(Self::UInt64))
            .or_else(|| array.as_primitive_opt().map(Self::Float32))
            .or_else(|| array.as_primitive_opt().map(Self::Float64))
            .or_else(|| array.as_string_opt().map(Self::Utf8))
            .or_else(|| array.as_string_opt().map(Self::LargeUtf8))
            .unwrap_or(Self::Other)
    }

    /// A cell as a depth.
    ///
    /// - Integers saturate at the bounds of `u16` (matches the TSV parser).
    /// - Floats round and saturate; NaN and infinity count as 0.
    /// - Strings parse as decimal; junk counts as 0.
    /// - Nulls and cells of any other type count as 0.
    fn depth(&self, row: usize) -> u16 {
        let depth = match *self {
            Self::Int8(values) => number(values, row).map(|v| saturated(v.into())),
            Self::Int16(values) => number(values, row).map(|v| saturated(v.into())),
            Self::Int32(values) => number(values, row).map(|v| saturated(v.into())),
            Self::Int64(values) => number(values, row).map(saturated),
            Self::UInt8(values) => number(values, row).map(u16::from),
            Self::UInt16(values) => number(values, row),
            Self::UInt32(values) => number(values, row).map(|v| saturated(v.into())),
            Self::UInt64(values) => {
                number(values, row).map(|v| u16::try_from(v).unwrap_or(u16::MAX))
            }
            Self::Float32(values) => number(values, row).map(|v| rounded(v.into())),
            Self::Float64(values) => number(values, row).map(rounded),
            Self::Utf8(values) => string(values, row).map(parsed),
            Self::LargeUtf8(values) => string(values, row).map(parsed),
            Self::Other => None,
        };
        depth.unwrap_or(0)
    }

    /// A cell as a TSV-safe string: floats without their fraction, and nothing for a null, for
    /// a float that is not finite and for a cell of any other type.
    fn text(&self, row: usize) -> Cow<'a, str> {
        let text = match *self {
            Self::Int8(values) => number(values, row).map(|v| v.to_string()),
            Self::Int16(values) => number(values, row).map(|v| v.to_string()),
            Self::Int32(values) => number(values, row).map(|v| v.to_string()),
            Self::Int64(values) => number(values, row).map(|v| v.to_string()),
            Self::UInt8(values) => number(values, row).map(|v| v.to_string()),
            Self::UInt16(values) => number(values, row).map(|v| v.to_string()),
            Self::UInt32(values) => number(values, row).map(|v| v.to_string()),
            Self::UInt64(values) => number(values, row).map(|v| v.to_string()),
            Self::Float32(values) => number(values, row).and_then(|v| whole(v.into())),
            Self::Float64(values) => number(values, row).and_then(whole),
            Self::Utf8(values) => return string(values, row).unwrap_or("").into(),
            Self::LargeUtf8(values) => return string(values, row).unwrap_or("").into(),
            Self::Other => None,
        };
        text.unwrap_or_default().into()
    }
}

/// Number in a cell, or none if the cell is null.
fn number<T: ArrowPrimitiveType>(values: &PrimitiveArray<T>, row: usize) -> Option<T::Native> {
    values.is_valid(row).then(|| values.value(row))
}

/// String in a cell, or none if the cell is null.
fn string<O: OffsetSizeTrait>(values: &GenericStringArray<O>, row: usize) -> Option<&str> {
    values.is_valid(row).then(|| values.value(row))
}

fn saturated(depth: i64) -> u16 {
    u16::try_from(depth.max(0)).unwrap_or(u16::MAX)
}

/// The conversion of the rounded number saturates at the bounds of `u16`.
fn rounded(depth: f64) -> u16 {
    if depth.is_finite() {
        depth.round() as u16
    } else {
        0
    }
}

fn parsed(depth: &str) -> u16 {
    crate::io::table_io::fast_parse_u16(depth.trim().as_bytes())
}

fn whole(value: f64) -> Option<String> {
    value
        .is_finite()
        .then(|| (value.round() as i64).to_string())
}
