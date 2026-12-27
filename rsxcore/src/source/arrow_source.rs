// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `ArrowMarkerSource`: drives the analysis commands directly from
//! in-memory Arrow record batches with no TSV round-trip.
//!
//! Built from Arrow IPC bytes, the source synthesises the same
//! `TableHeader` / `groups` / `Marker` shapes the path-based reader
//! produces so the existing command logic does not have to care which
//! source it received.

use std::io;
use std::sync::Arc;

use arrow::array::{Array, ArrayRef, AsArray};
use arrow::datatypes::{DataType, Field, Schema, SchemaRef, UInt16Type};
use arrow::record_batch::RecordBatch;

use crate::bitset::BitsetRow;
use crate::io::table_io::TableHeader;
use crate::marker::Marker;
use crate::popmap::Popmap;

use super::MarkerStream;
use super::columns::{Text, copy_text, depth_column, is_depths, text_column};

/// Rows that one task of a parallel walk reads.
#[cfg(feature = "parallel")]
const ROWS_PER_PIECE: usize = 8_192;

/// In-memory Arrow source. Holds Arc'd RecordBatches so cloning is cheap
/// (parallel iteration shares the underlying buffers).
pub struct ArrowMarkerSource {
    header: TableHeader,
    groups: Vec<String>,
    min_depth: u16,
    /// Id and sequence as strings, and each depth column as `UInt16` without nulls
    batches: Arc<[RecordBatch]>,
}

impl ArrowMarkerSource {
    /// Build a source from already-decoded RecordBatches.
    /// All batches must share the same schema (id, sequence, ind1, …, indN).
    ///
    /// Ids and sequences are strings, numbers or dictionaries of them. Depths are whole numbers
    /// of an integer or floating-point type, or text that spells one, and more than 65535 counts
    /// as 65535. A null is empty text or a depth of 0. An error names the column of any other
    /// type, and the column and row of a value that is not a depth.
    pub fn from_batches(
        batches: Vec<RecordBatch>,
        popmap: Option<&Popmap>,
        min_depth: u16,
    ) -> Result<Self, ArrowSourceError> {
        Self::from_stream(batches.into_iter().map(Ok), popmap, min_depth)
    }

    /// Convert each batch before the next one is taken, so that only one is in memory as it was
    /// stored.
    fn from_stream(
        stream: impl Iterator<Item = Result<RecordBatch, ArrowSourceError>>,
        popmap: Option<&Popmap>,
        min_depth: u16,
    ) -> Result<Self, ArrowSourceError> {
        let mut first: Option<(SchemaRef, u16)> = None;
        let mut batches = Vec::new();
        let mut n_rows = 0;
        for batch in stream {
            let batch = batch?;
            match &first {
                Some((schema, _)) if *schema != batch.schema() => {
                    return Err(ArrowSourceError::HeterogeneousSchemas);
                }
                Some(_) => {}
                None => {
                    let individuals = match batch.num_columns() {
                        columns @ ..3 => return Err(ArrowSourceError::ShortSchema(columns)),
                        columns => columns - 2,
                    };
                    let n_individuals = u16::try_from(individuals)
                        .map_err(|_| ArrowSourceError::TooManyIndividuals(individuals))?;
                    first = Some((batch.schema(), n_individuals));
                }
            }
            batches.push(convert(&batch, n_rows)?);
            n_rows += batch.num_rows();
        }
        let (schema, n_individuals) = first.ok_or(ArrowSourceError::EmptyInput)?;

        let columns: Vec<String> = schema.fields().iter().map(|f| f.name().clone()).collect();
        let header = TableHeader {
            n_markers: n_rows as u64,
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
        let batches =
            reader.map(|batch| batch.map_err(|e| ArrowSourceError::IpcRead(e.to_string())));
        Self::from_stream(batches, popmap, min_depth)
    }

    /// Number of markers across all batches (cached on the header).
    pub fn n_markers(&self) -> u64 {
        self.header.n_markers
    }

    /// Number of individual depth columns.
    pub fn n_individuals(&self) -> u16 {
        self.header.n_individuals
    }

    /// Borrow the converted batches (e.g. for spilling to Parquet): id and sequence of one of
    /// the string types, and depths as `UInt16` without nulls.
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
        let ids = Text::new(batch.column(0));
        let sequences = Text::new(batch.column(1));
        let depths = depth_values(batch);
        for row in 0..batch.num_rows() {
            marker.reset(false);
            for (ind_idx, column) in depths.iter().enumerate() {
                let depth = column[row];
                marker.individual_depths[ind_idx] = depth;
                if depth >= min_depth {
                    marker.presence.set(ind_idx);
                    marker.n_individuals += 1;
                }
            }
            if let Some(key) = pred(&marker.presence, marker.n_individuals) {
                marker.id.push_str(ids.cell(row));
                marker.sequence.push_str(sequences.cell(row));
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
            // Walk each column contiguously and accumulate one presence count per row.
            let mut row_counts = vec![0u16; batch.num_rows()];
            for column in depth_values(batch) {
                for (count, depth) in row_counts.iter_mut().zip(column) {
                    *count += u16::from(*depth >= min_depth);
                }
            }
            for present in row_counts {
                frequency[present as usize] += 1;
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

/// A batch with the types that the source reads. `first_row` is the number of rows before it.
///
/// The columns of a batch from a stream are parts of one block of memory, which stays until the
/// last of them is dropped. When the depths are stored as they are read, they are most of that
/// block, and the batch keeps it. Otherwise no column of the result has a part of it.
fn convert(batch: &RecordBatch, first_row: usize) -> Result<RecordBatch, ArrowSourceError> {
    let schema = batch.schema();
    let keep = batch.columns().iter().skip(2).all(is_depths);
    let convert_column = |index: usize| -> Result<ArrayRef, ArrowSourceError> {
        let (name, column) = (schema.field(index).name(), batch.column(index));
        Ok(match column.data_type() {
            _ if index >= 2 && keep => Arc::clone(column),
            _ if index >= 2 => Arc::new(depth_column(name, column, first_row)?),
            DataType::Utf8 | DataType::LargeUtf8 | DataType::Utf8View if keep => Arc::clone(column),
            DataType::Utf8 | DataType::LargeUtf8 | DataType::Utf8View => copy_text(column)?,
            _ => Arc::new(text_column(name, column, first_row)?),
        })
    };

    let indices = 0..batch.num_columns();
    #[cfg(feature = "parallel")]
    let columns: Vec<_> = {
        use rayon::prelude::*;
        indices.into_par_iter().map(convert_column).collect()
    };
    #[cfg(not(feature = "parallel"))]
    let columns: Vec<_> = indices.map(convert_column).collect();
    // The error is that of the first column with one, whichever was converted first
    let columns = columns.into_iter().collect::<Result<Vec<_>, _>>()?;

    let fields = schema.fields().iter().zip(&columns).enumerate();
    let fields: Vec<Field> = fields
        .map(|(index, (field, column))| {
            Field::new(field.name(), column.data_type().clone(), index < 2)
        })
        .collect();
    RecordBatch::try_new(Arc::new(Schema::new(fields)), columns)
        .map_err(|error| ArrowSourceError::Convert(error.to_string()))
}

/// Depths of each individual in a converted batch.
fn depth_values(batch: &RecordBatch) -> Vec<&[u16]> {
    let columns = batch.columns().iter().skip(2);
    columns
        .map(|column| &column.as_primitive::<UInt16Type>().values()[..])
        .collect()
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
    /// A column cannot be converted to the type that the source reads.
    Convert(String),
    /// A text column has a type that holds neither text nor numbers.
    TextType {
        /// Name of the column
        column: String,
        /// Its type
        data_type: DataType,
    },
    /// A number in a text column has a fraction or is infinite.
    TextValue {
        /// Name of the column
        column: String,
        /// Row in the table, from 0
        row: usize,
        /// The number
        value: String,
    },
    /// A depth column has a type that does not hold depths.
    DepthType {
        /// Name of the column
        column: String,
        /// Its type
        data_type: DataType,
    },
    /// A number in a depth column is negative or not whole, or text in it is not a number.
    DepthValue {
        /// Name of the column
        column: String,
        /// Row in the table, from 0
        row: usize,
        /// The number
        value: String,
    },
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
            Self::Convert(s) => write!(f, "Arrow column conversion failed: {s}"),
            Self::TextType { column, data_type } => write!(
                f,
                "column \"{column}\" has the type {data_type}; text must be strings, whole numbers or categories of them"
            ),
            Self::TextValue { column, row, value } => write!(
                f,
                "column \"{column}\", row {row} (the first is 0): {value} is not a whole number; store it as a string to keep it as text"
            ),
            Self::DepthType { column, data_type } => write!(
                f,
                "column \"{column}\" has the type {data_type}; depths must be numbers or text that spells numbers"
            ),
            Self::DepthValue { column, row, value } => write!(
                f,
                "column \"{column}\", row {row} (the first is 0): {value} is not a depth; depths must be whole numbers, 0 or more"
            ),
        }
    }
}

impl std::error::Error for ArrowSourceError {}
