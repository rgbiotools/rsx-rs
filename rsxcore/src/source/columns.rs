// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Columns of an Arrow table as text and as depths.
//!
//! A column is converted once, when a source is built. After that a text column has one of the
//! three string types and a depth column is a [`UInt16Array`], so the type is resolved once for
//! each column and not for each cell. A column of a type that holds neither text nor depths,
//! and a cell whose value cannot be kept, give an error that names them.

use std::fmt::Display;
use std::sync::Arc;

use arrow::array::{
    Array, ArrayAccessor, ArrayRef, AsArray, GenericStringArray, GenericStringBuilder,
    LargeStringArray, OffsetSizeTrait, StringArray, StringViewArray, UInt16Array,
};
use arrow::compute::cast;
use arrow::datatypes::{
    ArrowPrimitiveType, DataType, Float16Type, Float32Type, Float64Type, Int8Type, Int16Type,
    Int32Type, Int64Type, UInt8Type, UInt16Type, UInt32Type, UInt64Type,
};

use super::arrow_source::ArrowSourceError;
use crate::io::table_io::fast_parse_u16;

/// A column as text. Nulls stay nulls.
///
/// - Strings, large strings and string views are taken as they are.
/// - Integers and whole floating-point numbers give their digits, and NaN gives a null.
/// - Dictionaries, such as the categories of pandas and polars, give the text or the number of
///   the category of each cell.
///
/// `column` is the name for errors, and `first_row` the number of rows before this array.
pub fn text_column(
    column: &str,
    array: &dyn Array,
    first_row: usize,
) -> Result<StringViewArray, ArrowSourceError> {
    let converted = |array: &dyn Array, to: &DataType| {
        cast(array, to).map_err(|error| ArrowSourceError::Convert(error.to_string()))
    };
    match array.data_type() {
        DataType::Float16 => whole_numbers::<Float16Type>(column, array, first_row),
        DataType::Float32 => whole_numbers::<Float32Type>(column, array, first_row),
        DataType::Float64 => whole_numbers::<Float64Type>(column, array, first_row),
        DataType::Dictionary(_, values) if !values.is_string() => {
            text_column(column, &converted(array, values)?, first_row)
        }
        kind if kind.is_string()
            || kind.is_integer()
            || matches!(kind, DataType::Null | DataType::Dictionary(_, _)) =>
        {
            let text = converted(array, &DataType::Utf8View)?;
            Ok(copy_nulls(text.as_string_view()))
        }
        kind => Err(ArrowSourceError::TextType {
            column: column.to_owned(),
            data_type: kind.clone(),
        }),
    }
}

/// The text with a null buffer of its own. The text of a dictionary has that of its keys.
fn copy_nulls(text: &StringViewArray) -> StringViewArray {
    match text.clone().into_parts() {
        (views, buffers, Some(nulls)) => {
            StringViewArray::new(views, buffers, Some(nulls.iter().collect()))
        }
        _ => text.clone(),
    }
}

/// A copy of a column of one of the string types, with buffers of its own.
pub(super) fn copy_text(array: &ArrayRef) -> Result<ArrayRef, ArrowSourceError> {
    match array.data_type() {
        DataType::Utf8 => copy_strings(array.as_string::<i32>()),
        DataType::LargeUtf8 => copy_strings(array.as_string::<i64>()),
        _ => Ok(Arc::new(
            array.as_string_view().iter().collect::<StringViewArray>(),
        )),
    }
}

fn copy_strings<O: OffsetSizeTrait>(
    strings: &GenericStringArray<O>,
) -> Result<ArrayRef, ArrowSourceError> {
    let offsets = strings.value_offsets();
    let size = (offsets[strings.len()] - offsets[0]).as_usize();
    let mut copy = GenericStringBuilder::<O>::with_capacity(strings.len(), size);
    copy.append_array(strings)
        .map_err(|error| ArrowSourceError::Convert(error.to_string()))?;
    Ok(Arc::new(copy.finish()))
}

/// A column of one of the string types.
pub(super) enum Text<'a> {
    Utf8(&'a StringArray),
    LargeUtf8(&'a LargeStringArray),
    Utf8View(&'a StringViewArray),
}

impl<'a> Text<'a> {
    /// The strings of a converted column.
    pub(super) fn new(array: &'a dyn Array) -> Self {
        match array.data_type() {
            DataType::Utf8 => Self::Utf8(array.as_string()),
            DataType::LargeUtf8 => Self::LargeUtf8(array.as_string()),
            _ => Self::Utf8View(array.as_string_view()),
        }
    }

    /// Text of a cell, which is empty for a null.
    pub(super) fn cell(&self, row: usize) -> &'a str {
        match *self {
            Self::Utf8(values) => string(values, row),
            Self::LargeUtf8(values) => string(values, row),
            Self::Utf8View(values) => string(values, row),
        }
    }
}

fn string<'a>(values: impl ArrayAccessor<Item = &'a str>, row: usize) -> &'a str {
    if values.is_null(row) {
        ""
    } else {
        values.value(row)
    }
}

/// The digits of each number of a floating-point column.
fn whole_numbers<T: ArrowPrimitiveType>(
    column: &str,
    array: &dyn Array,
    first_row: usize,
) -> Result<StringViewArray, ArrowSourceError>
where
    T::Native: Into<f64> + Display,
{
    let digits = |(row, value): (usize, Option<T::Native>)| {
        let Some(value) = value else { return Ok(None) };
        let number: f64 = value.into();
        if number.is_nan() {
            Ok(None)
        } else if number.fract() == 0.0 {
            // The sum turns -0 into 0
            Ok(Some((number + 0.0).to_string()))
        } else {
            Err(ArrowSourceError::TextValue {
                column: column.to_owned(),
                row: first_row + row,
                value: value.to_string(),
            })
        }
    };
    array
        .as_primitive::<T>()
        .iter()
        .enumerate()
        .map(digits)
        .collect()
}

/// Whether a column has the type of depths and no nulls.
pub(super) fn is_depths(array: &ArrayRef) -> bool {
    *array.data_type() == DataType::UInt16 && array.null_count() == 0
}

/// A column as depths, without nulls and in a buffer of its own.
///
/// - Integers and whole floating-point numbers are kept. More than 65535 counts as 65535, as in
///   a merged table and in a marker table file.
/// - Text is read as the number that it spells, such as `12`, `12.0` or `1e3`.
/// - Nulls, NaN and blank text are missing depths and count as 0.
/// - A negative, fractional or infinite number and text that is no number are errors.
pub(super) fn depth_column(
    column: &str,
    array: &dyn Array,
    first_row: usize,
) -> Result<UInt16Array, ArrowSourceError> {
    let place = Place { column, first_row };
    match array.data_type() {
        DataType::UInt16 => place.integers::<UInt16Type>(array),
        DataType::UInt8 => place.integers::<UInt8Type>(array),
        DataType::UInt32 => place.integers::<UInt32Type>(array),
        DataType::UInt64 => place.integers::<UInt64Type>(array),
        DataType::Int8 => place.integers::<Int8Type>(array),
        DataType::Int16 => place.integers::<Int16Type>(array),
        DataType::Int32 => place.integers::<Int32Type>(array),
        DataType::Int64 => place.integers::<Int64Type>(array),
        DataType::Float16 => place.floats::<Float16Type>(array),
        DataType::Float32 => place.floats::<Float32Type>(array),
        DataType::Float64 => place.floats::<Float64Type>(array),
        DataType::Utf8 => place.depths(array.as_string::<i32>(), spelled),
        DataType::LargeUtf8 => place.depths(array.as_string::<i64>(), spelled),
        DataType::Utf8View => place.depths(array.as_string_view(), spelled),
        DataType::Null => Ok(vec![0; array.len()].into()),
        kind => Err(ArrowSourceError::DepthType {
            column: column.to_owned(),
            data_type: kind.clone(),
        }),
    }
}

/// Where the cells of an array are in the table.
struct Place<'a> {
    column: &'a str,
    first_row: usize,
}

impl Place<'_> {
    fn integers<T: ArrowPrimitiveType>(
        &self,
        array: &dyn Array,
    ) -> Result<UInt16Array, ArrowSourceError>
    where
        T::Native: TryInto<u16> + Display,
    {
        self.depths(array.as_primitive::<T>(), |value| {
            let large = || (value > T::Native::default()).then_some(u16::MAX);
            value.try_into().ok().or_else(large)
        })
    }

    fn floats<T: ArrowPrimitiveType>(
        &self,
        array: &dyn Array,
    ) -> Result<UInt16Array, ArrowSourceError>
    where
        T::Native: Into<f64> + Display,
    {
        self.depths(array.as_primitive::<T>(), |value| whole_depth(value.into()))
    }

    /// `depth` of each cell, or an error for the first cell without one.
    fn depths<A: ArrayAccessor>(
        &self,
        values: A,
        depth: impl Fn(A::Item) -> Option<u16>,
    ) -> Result<UInt16Array, ArrowSourceError>
    where
        A::Item: Copy + Display,
    {
        let mut depths = Vec::with_capacity(values.len());
        for row in 0..values.len() {
            if values.is_null(row) {
                depths.push(0);
                continue;
            }
            let value = values.value(row);
            let depth = depth(value).ok_or_else(|| ArrowSourceError::DepthValue {
                column: self.column.to_owned(),
                row: self.first_row + row,
                value: value.to_string(),
            })?;
            depths.push(depth);
        }
        Ok(depths.into())
    }
}

/// The conversion of a large number gives the largest `u16`. The fraction of infinity is NaN.
fn whole_depth(depth: f64) -> Option<u16> {
    if depth.is_nan() {
        Some(0)
    } else {
        (depth >= 0.0 && depth.fract() == 0.0).then_some(depth as u16)
    }
}

/// The depth that a text spells. Blank text is a missing depth.
fn spelled(text: &str) -> Option<u16> {
    let text = text.trim();
    if text.bytes().all(|byte| byte.is_ascii_digit()) {
        Some(fast_parse_u16(text.as_bytes()))
    } else {
        whole_depth(text.parse().ok()?)
    }
}
