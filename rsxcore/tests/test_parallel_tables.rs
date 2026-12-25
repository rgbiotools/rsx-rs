// GPL-3.0-or-later
// Tables above the size at which the parser works in parallel. Every parallel
// walk must give what the serial walk gives, and the serial walk must give what
// was written to the file.
#![cfg(feature = "parallel")]

use std::path::PathBuf;
use std::sync::Mutex;

use rsx_core::marker::Marker;
use rsx_core::markers_table::{MarkersTableStream, ParserConfig};

/// Tables with more bytes of rows than this are parsed in chunks.
const PARALLEL_ABOVE: usize = 4 * 1024 * 1024;
/// Bytes after which the parser looks for the end of a chunk.
const CHUNK: usize = 1 << 20;

/// What one row shows: id, sequence, depths, and who is present.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Row {
    id: String,
    sequence: String,
    depths: Vec<u16>,
    present: Vec<bool>,
}

impl Row {
    fn of(marker: &Marker, n_ind: usize) -> Self {
        assert_eq!(marker.n_individuals, marker.presence.count_total());
        Row {
            id: marker.id.clone(),
            sequence: marker.sequence.clone(),
            depths: marker.individual_depths.clone(),
            present: (0..n_ind).map(|i| marker.presence.is_set(i)).collect(),
        }
    }
}

struct Table {
    _dir: tempfile::TempDir,
    path: PathBuf,
    n_ind: usize,
    /// The rows of the file after the header.
    body: Vec<u8>,
    rows: Vec<(String, String, Vec<u16>)>,
}

/// How the lines of a table end.
#[derive(Clone, Copy)]
struct Ends {
    line: &'static str,
    last: &'static str,
}

const LF: Ends = Ends {
    line: "\n",
    last: "\n",
};

impl Table {
    fn write(rows: Vec<(String, String, Vec<u16>)>, ends: Ends) -> Self {
        let n_ind = rows[0].2.len();
        let mut body = Vec::new();
        for (index, (id, sequence, depths)) in rows.iter().enumerate() {
            body.extend_from_slice(id.as_bytes());
            body.push(b'\t');
            body.extend_from_slice(sequence.as_bytes());
            for depth in depths {
                body.extend_from_slice(format!("\t{depth}").as_bytes());
            }
            let end = if index + 1 < rows.len() {
                ends.line
            } else {
                ends.last
            };
            body.extend_from_slice(end.as_bytes());
        }
        assert!(
            body.len() > PARALLEL_ABOVE,
            "{} bytes of rows stay on the serial path",
            body.len()
        );

        let mut file = format!("#Number of markers : {}{}", rows.len(), ends.line);
        file.push_str("id\tsequence");
        for ind in 0..n_ind {
            file.push_str(&format!("\tind{ind}"));
        }
        file.push_str(ends.line);
        let mut file = file.into_bytes();
        file.extend_from_slice(&body);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("markers.tsv");
        std::fs::write(&path, file).unwrap();
        Table {
            _dir: dir,
            path,
            n_ind,
            body,
            rows,
        }
    }

    fn open(&self, store_sequence: bool, store_depths: bool, min_depth: u16) -> MarkersTableStream {
        let config = ParserConfig {
            store_sequence,
            store_depths,
            compute_groups: false,
            min_depth,
        };
        MarkersTableStream::open(&self.path, None, config).unwrap()
    }

    /// Whether the first byte after a chunk's target is inside a row.
    fn edges_inside_rows(&self) -> Vec<bool> {
        let mut inside = Vec::new();
        let mut start = 0;
        while start + CHUNK < self.body.len() {
            let edge = start + CHUNK;
            inside.push(self.body[edge - 1] != b'\n');
            let rest = self.body[edge..].iter().position(|&byte| byte == b'\n');
            start = rest.map_or(self.body.len(), |at| edge + at + 1);
        }
        inside
    }
}

/// Depths of a RAD table: mostly absent, some low, some of several digits.
fn sparse_rows(n_rows: usize, n_ind: usize) -> Vec<(String, String, Vec<u16>)> {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state >> 16
    };
    (0..n_rows)
        .map(|row| {
            // Every eleventh marker is in nobody, every seventh in most.
            let present_of_100 = match row {
                _ if row % 11 == 0 => 0,
                _ if row % 7 == 0 => 80,
                _ => 8,
            };
            let depths = (0..n_ind)
                .map(|_| {
                    let draw = next();
                    if draw % 100 >= present_of_100 {
                        return 0;
                    }
                    match draw / 100 % 8 {
                        0..=3 => 1 + (draw / 800 % 9) as u16,
                        4..=6 => 10 + (draw / 800 % 90) as u16,
                        _ => 100 + (draw / 800 % 65_436) as u16,
                    }
                })
                .collect();
            let sequence = (0..20 + next() % 60)
                .map(|_| ['A', 'C', 'G', 'T'][(next() % 4) as usize])
                .collect();
            (row.to_string(), sequence, depths)
        })
        .collect()
}

/// Rows in the order of the serial walk, checked against what was written.
fn serial_rows(table: &Table, sequence: bool, depths: bool, min_depth: u16) -> Vec<Row> {
    let mut found = Vec::new();
    table
        .open(sequence, depths, min_depth)
        .for_each(|marker| found.push(Row::of(marker, table.n_ind)))
        .unwrap();
    assert_eq!(found.len(), table.rows.len());
    for (row, (id, seq, written)) in found.iter().zip(&table.rows) {
        if sequence {
            assert_eq!((&row.id, &row.sequence), (id, seq));
        }
        if depths {
            assert_eq!(&row.depths, written);
        }
        let present: Vec<bool> = written.iter().map(|&depth| depth >= min_depth).collect();
        assert_eq!(row.present, present);
    }
    found
}

/// Markers by number of carriers, carriers and reads of each individual.
#[derive(Debug, Clone, PartialEq, Eq)]
struct Sums {
    frequency: Vec<u64>,
    markers: Vec<u64>,
    reads: Vec<u64>,
}

impl Sums {
    fn new(n_ind: usize) -> Self {
        Sums {
            frequency: vec![0; n_ind + 1],
            markers: vec![0; n_ind],
            reads: vec![0; n_ind],
        }
    }

    fn add(&mut self, marker: &Marker) {
        self.frequency[marker.n_individuals as usize] += 1;
        for (ind, markers) in self.markers.iter_mut().enumerate() {
            *markers += u64::from(marker.presence.is_set(ind));
        }
        for (reads, &depth) in self.reads.iter_mut().zip(&marker.individual_depths) {
            *reads += u64::from(depth);
        }
    }

    fn join(mut self, other: Self) -> Self {
        let pairs = [
            (&mut self.frequency, &other.frequency),
            (&mut self.markers, &other.markers),
            (&mut self.reads, &other.reads),
        ];
        for (mine, theirs) in pairs {
            for (a, b) in mine.iter_mut().zip(theirs) {
                *a += b;
            }
        }
        self
    }
}

/// Compare every parallel walk of `table` with the serial one.
fn check_parallel_walks(table: &Table, sequence: bool, depths: bool, min_depth: u16) {
    let stream = table.open(sequence, depths, min_depth);
    let serial = serial_rows(table, sequence, depths, min_depth);
    let mut sums = Sums::new(table.n_ind);
    stream.for_each(|marker| sums.add(marker)).unwrap();

    let folded = stream
        .par_fold_reduce(Sums::new(table.n_ind), Sums::add, Sums::join)
        .unwrap();
    assert_eq!(folded, sums, "par_fold_reduce");

    let visited = Mutex::new(Sums::new(table.n_ind));
    stream
        .par_for_each(|marker| visited.lock().unwrap().add(marker))
        .unwrap();
    assert_eq!(visited.into_inner().unwrap(), sums, "par_for_each");

    let in_somebody = serial.iter().filter(|row| row.present.contains(&true));
    assert_eq!(
        stream.count_markers().unwrap(),
        in_somebody.count() as u64,
        "count_markers"
    );

    let all = stream
        .par_filter_map_collect(|marker| Some(Row::of(marker, table.n_ind)))
        .unwrap();
    assert!(all == serial, "par_filter_map_collect differs");

    // The filter sees the carriers, and only rows that pass are read in full.
    let wanted = |present: &[bool]| present.iter().filter(|&&p| p).count() % 3 == 1;
    let kept = stream
        .par_filter_map_presence(
            |presence, n| {
                assert_eq!(presence.count_total(), n);
                (n % 3 == 1).then_some(n)
            },
            |n, marker| {
                assert_eq!(marker.n_individuals, n);
                Row::of(marker, table.n_ind)
            },
        )
        .unwrap();
    let expected: Vec<Row> = serial
        .iter()
        .filter(|row| wanted(&row.present))
        .cloned()
        .collect();
    assert!(!expected.is_empty() && expected.len() < serial.len());
    assert!(kept == expected, "par_filter_map_presence differs");
}

/// Every way in which the commands configure the parser.
fn check_configurations(table: &Table) {
    for min_depth in [1, 10] {
        for (sequence, depths) in [(true, true), (true, false), (false, true), (false, false)] {
            check_parallel_walks(table, sequence, depths, min_depth);
        }
    }
}

#[test]
fn parallel_walks_match_the_serial_walk_when_rows_cross_the_chunk_edges() {
    let table = Table::write(sparse_rows(36_000, 40), LF);
    let inside = table.edges_inside_rows();
    assert!(inside.len() >= 4 && inside.contains(&true), "{inside:?}");
    check_configurations(&table);
}

#[test]
fn parallel_walks_match_the_serial_walk_at_every_number_of_threads() {
    let table = Table::write(sparse_rows(36_000, 40), LF);
    for threads in [1, 2, 3, 8, 16] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        pool.install(|| check_parallel_walks(&table, true, true, 10));
    }
}

#[test]
fn parallel_walks_match_the_serial_walk_with_crlf_and_no_last_newline() {
    for ends in [
        Ends {
            line: "\r\n",
            last: "\r\n",
        },
        Ends {
            line: "\r\n",
            last: "",
        },
        Ends {
            line: "\n",
            last: "",
        },
    ] {
        // The last row has to matter: it is in everybody.
        let mut rows = sparse_rows(36_000, 40);
        rows.last_mut().unwrap().2.fill(12);
        let table = Table::write(rows, ends);
        assert!(table.edges_inside_rows().contains(&true));
        check_configurations(&table);
    }
}

#[test]
fn parallel_walks_match_the_serial_walk_when_rows_end_at_the_chunk_edges() {
    // Rows of 64 bytes, so that 1 MiB is a whole number of them.
    let rows = (0..70_000)
        .map(|row: usize| {
            let depths: Vec<u16> = (0..12)
                .map(|ind| u16::from((row + ind * 5).is_multiple_of(7)) * 9)
                .collect();
            let id = format!("{row:06}");
            (id, "ACGTTGCAACGTTGCAACGTTGCAACGTTGCA".to_string(), depths)
        })
        .collect();
    let table = Table::write(rows, LF);
    assert!(table.body.chunks(64).all(|row| row[63] == b'\n'));
    let inside = table.edges_inside_rows();
    assert!(inside.len() >= 4 && !inside.contains(&true), "{inside:?}");
    for min_depth in [1, 10] {
        let stream = table.open(true, true, min_depth);
        let all = stream
            .par_filter_map_collect(|marker| Some(Row::of(marker, table.n_ind)))
            .unwrap();
        assert!(all == serial_rows(&table, true, true, min_depth));
    }
    check_parallel_walks(&table, true, true, 1);
}

#[test]
fn a_row_longer_than_a_chunk_stays_whole() {
    let mut rows = sparse_rows(24_000, 40);
    let long = "ACGT".repeat(CHUNK * 5 / 8);
    rows.insert(12_000, ("long".to_string(), long, vec![7; 40]));
    let table = Table::write(rows, LF);
    check_parallel_walks(&table, true, true, 1);
    let found = table
        .open(true, false, 1)
        .par_filter_map_collect(|marker| (marker.id == "long").then_some(marker.sequence.len()))
        .unwrap();
    assert_eq!(found, [CHUNK * 5 / 2]);
}
