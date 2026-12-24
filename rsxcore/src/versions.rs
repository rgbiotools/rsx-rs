// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Search for the other versions of a tag.
//!
//! A depth table lists every version of a sequence as a marker of its own. Two
//! tags count as versions of one sequence here when they have the same length
//! and differ by a few bases, or by one gap and even fewer bases.
//! [`VersionIndex`] holds the tags of interest. [`VersionIndex::find`] takes one
//! row of the table at a time and returns the tags of which it is a version.
//!
//! The search misses nothing within its limits. Every tag is cut into so many
//! blocks that at least one of them is intact in any version: a substitution
//! spoils one block, a gap spoils the blocks that it touches or pushes over the
//! end. Rows are scanned for the first bases of all blocks, and every hit is
//! checked base by base.

use ahash::AHashMap;

/// Bases at the start of two tags that have to agree, up to one of them, before
/// a gap is considered. Tags that begin at neighbouring cut sites overlap with a
/// shift and share the bases of the cut site, but they are different places.
const ANCHOR: usize = 12;
/// Longest word that is looked up, in bases.
const MAX_WORD: usize = 31;
/// Shortest word that is looked up when gaps are allowed, in bases.
const MIN_WORD: usize = 4;

/// Limits within which two tags count as versions of one sequence.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VersionLimits {
    /// Most substitutions between two versions without a gap.
    pub max_differences: u32,
    /// Longest gap between two versions, in bases. Zero allows no gap.
    pub max_gap: u32,
    /// Most substitutions between two versions with a gap.
    pub max_differences_with_gap: u32,
}

impl VersionLimits {
    /// Five substitutions, or a gap of up to 15 bases and three substitutions.
    pub const fn versions_v1() -> Self {
        VersionLimits {
            max_differences: 5,
            max_gap: 15,
            max_differences_with_gap: 3,
        }
    }
}

/// How a version differs from the tag that it belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VersionDifference {
    /// Number of substitutions.
    pub substitutions: u32,
    /// Length of the gap: positive when the version has more bases than the
    /// tag, negative when it has fewer, zero without a gap.
    pub gap: i32,
}

impl VersionDifference {
    /// Number of changes: every substitution, and one for a gap of any length.
    pub const fn changes(self) -> u32 {
        self.substitutions + (self.gap != 0) as u32
    }

    /// Order from close to distant versions.
    pub(crate) const fn rank(self) -> (u32, u32, bool) {
        (self.changes(), self.gap.unsigned_abs(), self.gap < 0)
    }
}

/// Index of tags whose versions are searched.
pub struct VersionIndex {
    limits: VersionLimits,
    tags: Vec<Vec<u8>>,
    by_length: AHashMap<usize, LengthIndex>,
}

/// Words of all tags of one length.
struct LengthIndex {
    word: usize,
    mask: u64,
    max_gap: usize,
    /// Positions at which a row can hold a word of some tag.
    wanted: Vec<bool>,
    /// One bit for the hash of each word. It passes over most positions of a
    /// row without a look into `seeds`.
    filter: Vec<u64>,
    filter_shift: u32,
    /// Number of the tag and first base of every word.
    seeds: AHashMap<u64, Vec<(u32, u32)>>,
}

impl VersionIndex {
    /// Index `tags`. A tag with letters other than A, C, G and T has no versions.
    pub fn new<S: AsRef<[u8]>>(tags: &[S], limits: VersionLimits) -> Self {
        let tags: Vec<Vec<u8>> = tags
            .iter()
            .map(|tag| tag.as_ref().to_ascii_uppercase())
            .collect();
        let mut of_length: AHashMap<usize, Vec<u32>> = AHashMap::new();
        for (number, tag) in tags.iter().enumerate() {
            if tag.iter().all(|&base| code(base).is_some()) {
                of_length.entry(tag.len()).or_default().push(number as u32);
            }
        }
        let by_length = of_length
            .into_iter()
            .filter(|&(length, _)| length > limits.max_differences as usize)
            .map(|(length, numbers)| (length, LengthIndex::new(length, &numbers, &tags, limits)))
            .collect();
        VersionIndex {
            limits,
            tags,
            by_length,
        }
    }

    /// Tags of which `row` is another version, with the differences.
    ///
    /// The tags come in the order in which they were given. A tag is not a
    /// version of itself. Rows with letters other than A, C, G and T, and rows
    /// whose length no tag has, are versions of nothing.
    pub fn find(&self, row: &[u8]) -> Vec<(usize, VersionDifference)> {
        let Some(index) = self.by_length.get(&row.len()) else {
            return Vec::new();
        };
        let Some(mut hits) = index.hits(row) else {
            return Vec::new();
        };
        if hits.is_empty() {
            return Vec::new();
        }
        hits.sort_unstable();
        hits.dedup();
        let row = row.to_ascii_uppercase();
        hits.chunk_by(|a, b| a.0 == b.0)
            .filter_map(|hits| {
                let number = hits[0].0 as usize;
                compare(&self.tags[number], &row, hits, index.max_gap, self.limits)
                    .map(|difference| (number, difference))
            })
            .collect()
    }
}

impl LengthIndex {
    fn new(length: usize, numbers: &[u32], tags: &[Vec<u8>], limits: VersionLimits) -> Self {
        let (blocks, max_gap) = blocks_for(length, limits);
        let block = length / blocks;
        let word = block.min(MAX_WORD);
        let mask = (1u64 << (2 * word)) - 1;

        let mut wanted = vec![false; length - word + 1];
        for start in (0..blocks).map(|number| number * block) {
            let last = (start + max_gap).min(length - word);
            wanted[start.saturating_sub(max_gap)..=last].fill(true);
        }
        let bits = (16 * blocks * numbers.len())
            .next_power_of_two()
            .clamp(1 << 10, 1 << 30);
        let filter_shift = 64 - bits.trailing_zeros();
        let mut filter = vec![0u64; bits / 64];
        let mut seeds: AHashMap<u64, Vec<(u32, u32)>> = AHashMap::new();
        for &number in numbers {
            for start in (0..blocks).map(|number| number * block) {
                let key = tags[number as usize][start..start + word]
                    .iter()
                    .filter_map(|&base| code(base))
                    .fold(0, |key, code| (key << 2) | code);
                let bit = filter_bit(key, filter_shift);
                filter[bit / 64] |= 1 << (bit % 64);
                seeds.entry(key).or_default().push((number, start as u32));
            }
        }
        LengthIndex {
            word,
            mask,
            max_gap,
            wanted,
            filter,
            filter_shift,
            seeds,
        }
    }

    /// Tags with an intact block in `row`, each with the shift of that block.
    /// `None` when the row has other letters than A, C, G and T.
    fn hits(&self, row: &[u8]) -> Option<Vec<(u32, i32)>> {
        let mut hits = Vec::new();
        let mut key = 0u64;
        for (at, &base) in row.iter().enumerate() {
            key = ((key << 2) | code(base)?) & self.mask;
            let Some(position) = (at + 1).checked_sub(self.word) else {
                continue;
            };
            let bit = filter_bit(key, self.filter_shift);
            if !self.wanted[position] || self.filter[bit / 64] >> (bit % 64) & 1 == 0 {
                continue;
            }
            for &(number, start) in self.seeds.get(&key).into_iter().flatten() {
                let shift = position as i32 - start as i32;
                if shift.unsigned_abs() as usize <= self.max_gap {
                    hits.push((number, shift));
                }
            }
        }
        Some(hits)
    }
}

/// Number of blocks for tags of `length` bases, and the longest gap for which
/// one of them stays intact.
fn blocks_for(length: usize, limits: VersionLimits) -> (usize, usize) {
    let fewest = limits.max_differences as usize + 1;
    for gap in (1..=(limits.max_gap as usize).min(length / 2)).rev() {
        for blocks in fewest..=length / MIN_WORD {
            // A gap spoils the block in which it lies and as many more as its
            // bases fill, there or at the end of the row.
            let spoiled =
                limits.max_differences_with_gap as usize + 1 + gap.div_ceil(length / blocks);
            if spoiled < blocks {
                return (blocks, gap);
            }
        }
    }
    (fewest, 0)
}

/// Compare `row` with a tag of the same length. `hits` are the shifts at which a
/// block of the tag occurs in the row.
fn compare(
    tag: &[u8],
    row: &[u8],
    hits: &[(u32, i32)],
    max_gap: usize,
    limits: VersionLimits,
) -> Option<VersionDifference> {
    let mut before = Vec::with_capacity(tag.len() + 1);
    let mut substitutions = 0;
    before.push(0);
    for (a, b) in tag.iter().zip(row) {
        substitutions += u32::from(a != b);
        before.push(substitutions);
    }
    if substitutions == 0 {
        return None;
    }
    if substitutions <= limits.max_differences {
        return Some(VersionDifference {
            substitutions,
            gap: 0,
        });
    }
    if max_gap == 0 || before[ANCHOR.min(tag.len())] > 1 {
        return None;
    }
    let with_gap = |gap: i32| {
        substitutions_with_gap(tag, row, &before, gap, limits.max_differences_with_gap)
            .map(|substitutions| VersionDifference { substitutions, gap })
    };
    // A block without a shift may lie before the gap, which can then have any
    // length. Otherwise the blocks behind the gap show its length.
    if hits.iter().any(|&(_, shift)| shift == 0) {
        (1..=max_gap as i32)
            .flat_map(|size| [size, -size])
            .filter_map(with_gap)
            .min_by_key(|difference| difference.rank())
    } else {
        hits.iter()
            .filter_map(|&(_, shift)| with_gap(shift))
            .min_by_key(|difference| difference.rank())
    }
}

/// Fewest substitutions between a tag and a row with one gap of the given
/// length, wherever it lies. `before[i]` counts those in the first `i` bases.
fn substitutions_with_gap(
    tag: &[u8],
    row: &[u8],
    before: &[u32],
    gap: i32,
    limit: u32,
) -> Option<u32> {
    let size = gap.unsigned_abs() as usize;
    let (in_tag, in_row) = if gap > 0 { (0, size) } else { (size, 0) };
    let compared = tag.len() - size;
    let mut fewest = before[compared];
    let mut behind = 0;
    for at in (0..compared).rev() {
        behind += u32::from(tag[at + in_tag] != row[at + in_row]);
        if behind > limit {
            break;
        }
        fewest = fewest.min(before[at] + behind);
    }
    (fewest <= limit).then_some(fewest)
}

/// Two bits for a base.
#[inline(always)]
fn code(base: u8) -> Option<u64> {
    match base {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// Bit of a word in a filter of `2^(64 - shift)` bits.
#[inline(always)]
fn filter_bit(key: u64, shift: u32) -> usize {
    (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> shift) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Small generator with a fixed start (SplitMix64).
    struct Random(u64);

    impl Random {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
            z ^ (z >> 31)
        }

        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }

        fn tag(&mut self, length: usize, letters: &[u8]) -> Vec<u8> {
            (0..length)
                .map(|_| letters[self.below(letters.len())])
                .collect()
        }

        /// Replace `n` different bases.
        fn substitute(&mut self, tag: &mut [u8], n: usize) {
            let mut places: Vec<usize> = (0..tag.len()).collect();
            for k in 0..n {
                let other = k + self.below(places.len() - k);
                places.swap(k, other);
                let at = places[k];
                let old = tag[at];
                while tag[at] == old {
                    tag[at] = b"ACGT"[self.below(4)];
                }
            }
        }

        /// Insert (`gap > 0`) or remove bases at `at`, and keep the length.
        fn shift(&mut self, tag: &[u8], at: usize, gap: i32) -> Vec<u8> {
            let size = gap.unsigned_abs() as usize;
            let mut new = tag[..at].to_vec();
            if gap > 0 {
                new.extend(self.tag(size, b"ACGT"));
                new.extend_from_slice(&tag[at..]);
            } else {
                new.extend_from_slice(&tag[at + size..]);
                new.extend(self.tag(size, b"ACGT"));
            }
            new.truncate(tag.len());
            new
        }
    }

    const LIMITS: VersionLimits = VersionLimits::versions_v1();

    /// The definition of a version, written down without blocks or shortcuts.
    fn by_definition(tag: &[u8], row: &[u8], limits: VersionLimits) -> Option<VersionDifference> {
        let differ = |a: &[u8], b: &[u8]| a.iter().zip(b).filter(|(a, b)| a != b).count() as u32;
        let substitutions = differ(tag, row);
        if substitutions == 0 {
            return None;
        }
        if substitutions <= limits.max_differences {
            return Some(VersionDifference {
                substitutions,
                gap: 0,
            });
        }
        if differ(&tag[..ANCHOR], &row[..ANCHOR]) > 1 {
            return None;
        }
        let mut best: Option<VersionDifference> = None;
        for size in 1..=limits.max_gap as usize {
            for gap in [size as i32, -(size as i32)] {
                for at in 0..=tag.len() - size {
                    let (a, b) = if gap > 0 {
                        (&tag[at..tag.len() - size], &row[at + size..])
                    } else {
                        (&tag[at + size..], &row[at..row.len() - size])
                    };
                    let substitutions = differ(&tag[..at], &row[..at]) + differ(a, b);
                    let here = VersionDifference { substitutions, gap };
                    if substitutions <= limits.max_differences_with_gap
                        && best.is_none_or(|best| here.rank() < best.rank())
                    {
                        best = Some(here);
                    }
                }
            }
        }
        best
    }

    #[test]
    fn a_block_stays_intact_in_every_version() {
        for length in [40, 60, 91, 115, 150, 250] {
            let (blocks, gap) = blocks_for(length, LIMITS);
            assert_eq!(gap, 15, "length {length}");
            assert!(blocks > 5, "length {length}: {blocks} blocks");
            assert!(length / blocks >= MIN_WORD, "length {length}");
        }
        // Six words of 19 bases.
        assert_eq!(blocks_for(115, LIMITS), (6, 15));
        // Tags of 20 bases are too short for a gap.
        assert_eq!(blocks_for(20, LIMITS), (6, 0));
    }

    #[test]
    fn finds_what_the_definition_says_and_nothing_else() {
        let mut random = Random(20_261_224);
        for (length, letters) in [
            (115, &b"ACGT"[..]),
            (115, &b"AC"[..]),
            (60, &b"ACGT"[..]),
            (40, &b"AT"[..]),
        ] {
            let tags: Vec<Vec<u8>> = (0..6).map(|_| random.tag(length, letters)).collect();
            let mut rows = tags.clone();
            for tag in &tags {
                for n in 0..10 {
                    let mut row = tag.clone();
                    random.substitute(&mut row, n);
                    rows.push(row);
                }
                for _ in 0..30 {
                    let size = 1 + random.below(17) as i32;
                    let gap = if random.below(2) == 0 { size } else { -size };
                    let at = random.below(length - size as usize + 1);
                    let mut row = random.shift(tag, at, gap);
                    let n = random.below(5);
                    random.substitute(&mut row, n);
                    rows.push(row);
                }
            }
            let index = VersionIndex::new(&tags, LIMITS);
            let mut n_found = 0;
            for row in &rows {
                let expected: Vec<(usize, VersionDifference)> = tags
                    .iter()
                    .enumerate()
                    .filter_map(|(number, tag)| {
                        by_definition(tag, row, LIMITS).map(|difference| (number, difference))
                    })
                    .collect();
                n_found += expected.len();
                assert_eq!(
                    index.find(row),
                    expected,
                    "row {} of {length} bases",
                    String::from_utf8_lossy(row)
                );
            }
            assert!(n_found > 80, "{n_found} versions of {length} bases");
        }
    }

    #[test]
    fn tells_the_length_of_a_gap_and_its_direction() {
        let mut random = Random(7);
        let tag = random.tag(115, b"ACGT");
        let index = VersionIndex::new(&[&tag], LIMITS);
        for gap in [-15, -4, -1, 1, 4, 15] {
            let row = random.shift(&tag, 50, gap);
            assert_eq!(
                index.find(&row),
                [(
                    0,
                    VersionDifference {
                        substitutions: 0,
                        gap
                    }
                )]
            );
        }
    }

    #[test]
    fn tags_of_neighbouring_cut_sites_are_no_versions() {
        // Both tags begin with the bases of the cut site, CAGC. The second one
        // starts nine bases further along the same chromosome.
        let place = b"CAGCTTGACCAGCAAGTCTGATTACGGATCGATCTTAGCCATGCAATGCCGATTAGGCATTCGAACGTT";
        let (first, second) = (&place[..60], &place[9..69]);
        assert!(second.starts_with(b"CAGC"));
        let index = VersionIndex::new(&[first], LIMITS);
        assert_eq!(index.find(second), []);
    }

    #[test]
    fn passes_over_other_letters_and_lengths_and_accepts_small_ones() {
        let mut random = Random(99);
        let tag = random.tag(80, b"ACGT");
        let mut version = tag.clone();
        random.substitute(&mut version, 2);
        let with_n = b"ACGTN".repeat(16);
        let index = VersionIndex::new(&[tag.as_slice(), with_n.as_slice()], LIMITS);
        let difference = VersionDifference {
            substitutions: 2,
            gap: 0,
        };
        assert_eq!(index.find(&version.to_ascii_lowercase()), [(0, difference)]);
        assert_eq!(index.find(&version[..79]), []);
        assert_eq!(index.find(&with_n), []);
        assert_eq!(index.find(&tag), [], "a tag is no version of itself");
    }
}
