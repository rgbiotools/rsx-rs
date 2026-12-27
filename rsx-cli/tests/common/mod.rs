// GPL-3.0-or-later
//! Depth table with three kinds of sex-linked markers, for the tests of
//! `classify`.

use std::fmt::Write as _;
use std::path::{Path, PathBuf};

const MALES: usize = 16;
const ALL: usize = 32;

/// Number of copies of a tag in an individual.
type Copies = fn(usize) -> usize;

/// Write a depth table and its population map, and return both paths.
///
/// Everybody carries the 60 tags `common0` to `common59`. Only the Y has the tag
/// `only`. The Y has the tag `version` where the X has `version_x`. The tag
/// `shared` is on every Y and on one X of every eighth individual, and all other
/// X have `shared_x`.
pub fn write_kinds_panel(folder: &Path) -> (PathBuf, PathBuf) {
    fn on_y(i: usize) -> usize {
        usize::from(i < MALES)
    }
    fn on_x(i: usize) -> usize {
        2 - on_y(i)
    }
    fn on_some_x(i: usize) -> usize {
        usize::from(i.is_multiple_of(8))
    }

    let common: Vec<(String, String)> = (0..60)
        .map(|number| (format!("common{number}"), sequence(number)))
        .collect();
    let [only, version, shared] = [60, 61, 62].map(sequence);
    let (version_x, shared_x) = (with_other_base(&version, 20), with_other_base(&shared, 40));
    let mut rows: Vec<(&str, &str, Copies)> = (common.iter())
        .map(|(id, tag)| (id.as_str(), tag.as_str(), (|_| 2) as Copies))
        .collect();
    rows.extend([
        ("only", only.as_str(), on_y as Copies),
        ("version", &version, on_y),
        ("version_x", &version_x, on_x),
        ("shared", &shared, |i| on_y(i) + on_some_x(i)),
        ("shared_x", &shared_x, |i| on_x(i) - on_some_x(i)),
    ]);

    let mut table = format!("#Number of markers : {}\nid\tsequence", rows.len());
    let mut popmap = String::new();
    for i in 0..ALL {
        let sex = if i < MALES { 'M' } else { 'F' };
        write!(table, "\t{sex}{i}").unwrap();
        writeln!(popmap, "{sex}{i}\t{sex}").unwrap();
    }
    for (row, (id, tag, copies)) in rows.iter().enumerate() {
        write!(table, "\n{id}\t{tag}").unwrap();
        for i in 0..ALL {
            // 8 to 18 reads for each copy, a fifth more or less from tag to tag.
            let reads = copies(i) * (8 + i * 7 % 11);
            let share = 8 + mixed(row * ALL + i) as usize % 5;
            write!(table, "\t{}", (reads * share).div_ceil(10)).unwrap();
        }
    }
    table.push('\n');

    let paths = (folder.join("markers.tsv"), folder.join("popmap.tsv"));
    std::fs::write(&paths.0, table).unwrap();
    std::fs::write(&paths.1, popmap).unwrap();
    paths
}

/// Write what `sexcheck` could say about the individuals of the panel, and return
/// the path. The last female has no result.
pub fn write_checked_sexes(folder: &Path) -> PathBuf {
    let mut table = "Sample\tStatus\tPosterior_M\n".to_string();
    for i in 0..ALL - 1 {
        let (sex, posterior) = if i < MALES { ('M', 1) } else { ('F', 0) };
        writeln!(table, "{sex}{i}\tconcordant\t{posterior}").unwrap();
    }
    let path = folder.join("sexcheck.tsv");
    std::fs::write(&path, table).unwrap();
    path
}

/// The sequence with this number, 80 bases long.
pub fn sequence(number: usize) -> String {
    let base = |at: usize| "ACGT".as_bytes()[mixed(80 * number + at) as usize % 4] as char;
    (0..80).map(base).collect()
}

/// The same sequence with another base at one position.
pub fn with_other_base(sequence: &str, at: usize) -> String {
    let other = if sequence.as_bytes()[at] == b'A' {
        "C"
    } else {
        "A"
    };
    [&sequence[..at], other, &sequence[at + 1..]].concat()
}

/// A number whose bits look random, the same on every machine.
pub fn mixed(number: usize) -> u32 {
    let mut bits = (number as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    bits = (bits ^ (bits >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    bits = (bits ^ (bits >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    (bits >> 40) as u32
}
