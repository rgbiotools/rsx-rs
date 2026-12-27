// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! TSV table I/O for markers depth tables.

use std::io::{self, BufRead};
use std::path::Path;

/// Header information parsed from a markers depth table.
#[derive(Debug, Clone)]
pub struct TableHeader {
    /// Total number of markers (from the comment line).
    pub n_markers: u64,
    /// Number of individuals (columns - 2: id and sequence).
    pub n_individuals: u16,
    /// All column names from the header line.
    pub columns: Vec<String>,
}

impl TableHeader {
    /// Parse the header from a markers depth table file.
    /// The file starts with an optional comment line `#Number of markers : N`
    /// followed by a tab-separated header line `id\tsequence\tind1\t...\tindN`.
    pub fn from_file(path: &Path) -> io::Result<Self> {
        let file = Self::open_file(path)?;
        Self::read_from(path, &mut io::BufReader::new(file), |_| {})
    }

    pub(crate) fn open_file(path: &Path) -> io::Result<std::fs::File> {
        std::fs::File::open(path).map_err(|error| {
            io::Error::new(
                error.kind(),
                format!(
                    "cannot open markers table {}: {error}. Expected a TSV with an optional '#Number of markers : N' line and a header row 'id\\tsequence\\t<individual>...'",
                    path.display()
                ),
            )
        })
    }

    /// Leave the reader at the first data row and expose each leading comment.
    pub(crate) fn read_from(
        path: &Path,
        reader: &mut impl BufRead,
        mut comment: impl FnMut(&str),
    ) -> io::Result<Self> {
        let mut line = String::new();

        // Read first line
        let first_len = reader.read_line(&mut line)?;
        if first_len == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "markers table {} is empty. Expected an optional '#Number of markers : N' line and a header row 'id\\tsequence\\t<individual>...'",
                    path.display()
                ),
            ));
        }
        let mut n_markers = 0u64;

        while line.starts_with('#') {
            comment(&line);
            // Parse marker count from comment: "#Number of markers : 12345"
            if let Some(count_str) = line.split(" : ").nth(1)
                && let Ok(parsed) = count_str.trim().parse::<u64>()
            {
                n_markers = parsed;
            }
            line.clear();
            let header_len = reader.read_line(&mut line)?;
            if header_len == 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "markers table {} has a comment line but no header. Expected 'id\\tsequence\\t<individual>...'",
                        path.display()
                    ),
                ));
            }
        }

        let line = line.trim_end_matches('\n').trim_end_matches('\r');
        let columns: Vec<String> = line.split('\t').map(|s| s.to_string()).collect();
        if columns.len() < 3 || columns[0] != "id" || columns[1] != "sequence" {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "markers table {} header is {:?}. Expected columns id, sequence, then one column per individual",
                    path.display(),
                    columns
                ),
            ));
        }
        let n_individuals_usize = columns.len() - 2;
        let n_individuals = u16::try_from(n_individuals_usize).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "markers table has {n_individuals_usize} individuals; the limit is {}",
                    u16::MAX
                ),
            )
        })?;

        Ok(TableHeader {
            n_markers,
            n_individuals,
            columns,
        })
    }
}

/// Fast integer parsing for non-negative integers (matching C++ `fast_stoi`
/// on digit strings). Saturates at u16::MAX instead of wrapping, so a depth
/// above 65535 cannot silently alias to a small count.
///
/// A field that contains any non-digit is not a depth: it parses as 0 rather
/// than as a wrapped code-point difference. That keeps `"null"`, `"10a"`, and
/// `"-1"` from panicking in the 3–4 byte unrolled path and from being counted
/// as present.
///
/// Depth fields in RAD tables are almost always 1–3 ASCII digits; a short
/// unrolled path avoids the saturating mul loop for that common case.
#[inline(always)]
pub fn fast_parse_u16(bytes: &[u8]) -> u16 {
    match bytes.len() {
        0 => 0,
        1 => digit_u16(bytes[0]).unwrap_or(0),
        2 => match (digit_u16(bytes[0]), digit_u16(bytes[1])) {
            (Some(tens), Some(ones)) => tens * 10 + ones,
            _ => 0,
        },
        3 => match (
            digit_u16(bytes[0]),
            digit_u16(bytes[1]),
            digit_u16(bytes[2]),
        ) {
            (Some(hundreds), Some(tens), Some(ones)) => hundreds * 100 + tens * 10 + ones,
            _ => 0,
        },
        _ => parse_u16_saturating(bytes),
    }
}

#[inline(always)]
fn digit_u16(byte: u8) -> Option<u16> {
    if byte.is_ascii_digit() {
        Some(u16::from(byte - b'0'))
    } else {
        None
    }
}

/// Digit strings of 4 or more characters. Non-digits reject the whole field.
#[inline]
fn parse_u16_saturating(bytes: &[u8]) -> u16 {
    let mut value = 0u32;
    let max_u16 = u32::from(u16::MAX);
    for &byte in bytes {
        let Some(digit) = digit_u16(byte) else {
            return 0;
        };
        if value < max_u16 {
            value = value
                .saturating_mul(10)
                .saturating_add(u32::from(digit))
                .min(max_u16);
        }
    }
    value as u16
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn test_fast_parse_u16() {
        assert_eq!(fast_parse_u16(b"0"), 0);
        assert_eq!(fast_parse_u16(b"42"), 42);
        assert_eq!(fast_parse_u16(b"65535"), 65535);
        // Saturates instead of wrapping (prevents silent depth corruption)
        assert_eq!(fast_parse_u16(b"65536"), u16::MAX);
        assert_eq!(fast_parse_u16(b"999999"), u16::MAX);
    }

    #[test]
    fn test_table_header() {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        writeln!(f, "#Number of markers : 100").unwrap();
        writeln!(f, "id\tsequence\tind1\tind2\tind3").unwrap();
        let header = TableHeader::from_file(f.path()).unwrap();
        assert_eq!(header.n_markers, 100);
        assert_eq!(header.n_individuals, 3);
        assert_eq!(header.columns.len(), 5);
    }

    #[test]
    fn test_table_header_rejects_a_missing_sequence_column() {
        let mut f = tempfile::NamedTempFile::new().unwrap();
        writeln!(f, "sequence\tind1").unwrap();
        let error = TableHeader::from_file(f.path()).unwrap_err();
        let message = error.to_string();
        assert!(
            message.contains("Expected columns id, sequence"),
            "{message}"
        );
        assert!(
            message.contains(&f.path().display().to_string()),
            "{message}"
        );
    }
}
