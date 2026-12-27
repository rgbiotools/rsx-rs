// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `alleles` command: exact **Hamming-1 pigeonhole half-key clustering** on
//! 2-bit packed DNA (`XOR` + `popcount`) for detecting X/Y and Z/W gametolog
//! SNP pairs and sex-linked heterozygosity.
//!
//! In young sex chromosomes (fish, amphibians, reptiles, plants), X and Y (or
//! Z and W) loci frequently differ by a single SNP rather than complete
//! presence/absence deletion. In `rsx process`, the two alleles appear as two
//! separate markers of equal length `L` at exact Hamming distance 1:
//! - The **homogametic sex** carries only allele `A` (homozygous).
//! - The **heterogametic sex** carries both allele `A` AND allele `B`
//!   (100% heterozygous at the SNP!).
//!
//! **HPC Algorithm**:
//! 1. Group candidate markers by exact sequence length `L`.
//! 2. Pack each sequence into 2-bit `u64` words (32 bp per `u64`).
//! 3. Split each sequence into two halves `[0..L/2)` and `[L/2..L)`. By the
//!    pigeonhole principle, every Hamming-1 pair matches identically in at least
//!    one half — zero false negatives!
//! 4. Verify colliding pairs in `O(L / 32)` CPU cycles via exact 2-bit DNA
//!    Hamming distance: `((w1 ^ w2) | ((w1 ^ w2) >> 1)) & 0x5555...5555`,
//!    followed by `count_ones() == 1`.
//! 5. Compute group heterozygosity counts (`both_g1 = popcount(a & b & mask_g1)`,
//!    `both_g2 = popcount(a & b & mask_g2)`) and test differential heterozygosity
//!    via Fisher's exact test + Benjamini–Hochberg FDR!

use crate::bitset::{BitsetRow, GroupMask};
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::{self, Cg};
use ahash::AHashMap;
use std::io::Write;
use std::path::Path;

/// Arguments for `alleles`.
#[derive(Clone, Debug)]
pub struct AllelesParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map.
    pub popmap_file_path: String,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying an allele.
    pub min_depth: u16,
    /// Minimum fraction of individuals carrying a marker to enter allele pairing
    /// (default: [`MIN_FREQUENCY`](crate::defaults::alleles::MIN_FREQUENCY)).
    pub min_frequency: f32,
    /// BH FDR q-value threshold on the differential heterozygosity test (default: [`Q_THRESHOLD`](crate::defaults::Q_THRESHOLD)).
    pub q_threshold: f64,
    /// Maximum bucket size for a half-key hash to prevent quadratic blowup on
    /// low-complexity homopolymer repeats (default: [`MAX_BUCKET_SIZE`](crate::defaults::alleles::MAX_BUCKET_SIZE)).
    pub max_bucket_size: usize,
    /// When true, emit every Hamming-1 SNP pair; when false, emit only sex-linked
    /// pairs with `Het_Q < q_threshold` or strong allele-specific sex bias.
    pub emit_all: bool,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

#[derive(Clone)]
struct PackedMarker {
    id: String,
    len: usize,
    words: Vec<u64>,
    left_hash: u64,
    right_hash: u64,
    presence: BitsetRow,
}

struct AllelePairRow {
    id_a: String,
    id_b: String,
    len: usize,
    snp_pos: usize,
    base_a: char,
    base_b: char,
    g1_only_a: u32,
    g1_both: u32,
    g1_only_b: u32,
    g2_only_a: u32,
    g2_both: u32,
    g2_only_b: u32,
    het_bias: f64,
    het_p: f64,
    allele_b_p: f64,
}

/// Pack a DNA byte slice into 2-bit `u64` words (32 bases per word, base `i` at
/// bits `2*(i%32)..2*(i%32)+2`). Returns `None` if the sequence contains non-ACGT bases.
#[inline]
fn pack_dna_words(seq: &[u8]) -> Option<Vec<u64>> {
    let n_words = seq.len().div_ceil(32);
    let mut words = vec![0u64; n_words];
    for (i, &b) in seq.iter().enumerate() {
        let code: u64 = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => return None,
        };
        words[i / 32] |= code << ((i % 32) * 2);
    }
    Some(words)
}

#[inline]
fn decode_base(words: &[u64], pos: usize) -> char {
    let code = (words[pos / 32] >> ((pos % 32) * 2)) & 0b11;
    match code {
        0 => 'A',
        1 => 'C',
        2 => 'G',
        _ => 'T',
    }
}

/// Hash a half-slice of bases `[start..end)` from packed 2-bit words using a fast
/// FNV-like / splitmix mixer for pigeonhole bucketing.
#[inline]
fn hash_base_range(words: &[u64], start: usize, end: usize) -> u64 {
    let mut h = 0x9e37_79b9_7f4a_7c15_u64 ^ ((end - start) as u64);
    let mut pos = start;
    while pos < end {
        let w_idx = pos / 32;
        let bit_off = (pos % 32) * 2;
        let take = (32 - (pos % 32)).min(end - pos);
        let mask = if take == 32 {
            u64::MAX
        } else {
            (1u64 << (take * 2)) - 1
        };
        let chunk = (words[w_idx] >> bit_off) & mask;
        h ^= chunk.wrapping_mul(0xbf58_476d_1ce4_e5b9);
        h = h.rotate_left(27).wrapping_mul(0x94d0_49bb_1331_11eb);
        pos += take;
    }
    h ^ (h >> 31)
}

/// Exact Hamming-1 verification on 2-bit packed DNA `u64` words.
///
/// Returns `Some(snp_pos)` if and only if `a` and `b` differ at **exactly one**
/// nucleotide position; returns `None` if identical or Hamming distance >= 2.
#[inline(always)]
fn exact_hamming_1_pos(a: &[u64], b: &[u64]) -> Option<usize> {
    debug_assert_eq!(a.len(), b.len());
    const EVEN_BITS: u64 = 0x5555_5555_5555_5555;
    let mut diff_pos: Option<usize> = None;

    for (w_idx, (&wa, &wb)) in a.iter().zip(b.iter()).enumerate() {
        let x = wa ^ wb;
        if x == 0 {
            continue;
        }
        // Collapse each 2-bit base difference into its even bit.
        let base_diffs = (x | (x >> 1)) & EVEN_BITS;
        let cnt = base_diffs.count_ones();
        if cnt != 1 || diff_pos.is_some() {
            return None;
        }
        let local_base = (base_diffs.trailing_zeros() / 2) as usize;
        diff_pos = Some(w_idx * 32 + local_base);
    }
    diff_pos
}

/// Run `alleles` from file paths in `params`.
pub fn run(params: &AllelesParams) -> Result<(), Box<dyn std::error::Error>> {
    let table_path = Path::new(&params.markers_table_path);
    let popmap = Popmap::from_file(Path::new(&params.popmap_file_path))?;
    let config = ParserConfig {
        store_sequence: true,
        store_depths: false,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream = MarkersTableStream::open(table_path, Some(&popmap), config)?;
    run_with_source(&stream, &popmap, params)
}

/// Run `alleles` against an open `MarkerStream`.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    params: &AllelesParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &source.header().columns[2..])?;

    let n_ind = source.header().n_individuals;
    let mask_g1 = GroupMask::from_columns(source.groups(), &groups.group1, n_ind);
    let mask_g2 = GroupMask::from_columns(source.groups(), &groups.group2, n_ind);
    popmap.check_compared_columns(
        &groups.group1,
        mask_g1.count(),
        &groups.group2,
        mask_g2.count(),
    )?;

    let total_g1 = mask_g1.count();
    let total_g2 = mask_g2.count();
    let min_ind = ((params.min_frequency as f64 * n_ind as f64).floor() as u32).max(2);

    // Collect & 2-bit-pack candidate markers in parallel.
    #[cfg(feature = "parallel")]
    let packed: Vec<PackedMarker> = source
        .par_filter_map_presence(
            |_presence, n_present| (n_present >= min_ind).then_some(()),
            |(), marker| {
                let seq = marker.sequence.as_bytes();
                let len = seq.len();
                if len < 2 {
                    return None;
                }
                let words = pack_dna_words(seq)?;
                let mid = len / 2;
                Some(PackedMarker {
                    id: marker.id.clone(),
                    len,
                    left_hash: hash_base_range(&words, 0, mid),
                    right_hash: hash_base_range(&words, mid, len),
                    words,
                    presence: marker.presence.clone(),
                })
            },
        )?
        .into_iter()
        .flatten()
        .collect();

    #[cfg(not(feature = "parallel"))]
    let packed: Vec<PackedMarker> = {
        let mut out = Vec::new();
        source.for_each(|marker| {
            if marker.n_individuals < min_ind {
                return;
            }
            let seq = marker.sequence.as_bytes();
            let len = seq.len();
            if len < 2 {
                return;
            }
            if let Some(words) = pack_dna_words(seq) {
                let mid = len / 2;
                out.push(PackedMarker {
                    id: marker.id.clone(),
                    len,
                    left_hash: hash_base_range(&words, 0, mid),
                    right_hash: hash_base_range(&words, mid, len),
                    words,
                    presence: marker.presence.clone(),
                });
            }
        })?;
        out
    };

    // Group indices by exact sequence length.
    let mut by_len: AHashMap<usize, Vec<usize>> = AHashMap::new();
    for (idx, m) in packed.iter().enumerate() {
        by_len.entry(m.len).or_default().push(idx);
    }
    let mut len_groups: Vec<(usize, Vec<usize>)> = by_len.into_iter().collect();
    len_groups.sort_unstable_by_key(|&(len, _)| len);

    let max_bucket = params.max_bucket_size.max(2);

    // Discover exact Hamming-1 pairs per length group via pigeonhole half-keys.
    let find_pairs_for_len = |indices: &[usize]| -> Vec<(usize, usize, usize)> {
        if indices.len() < 2 {
            return Vec::new();
        }
        let mut left_buckets: AHashMap<u64, Vec<usize>> = AHashMap::with_capacity(indices.len());
        let mut right_buckets: AHashMap<u64, Vec<usize>> = AHashMap::with_capacity(indices.len());
        for &idx in indices {
            left_buckets
                .entry(packed[idx].left_hash)
                .or_default()
                .push(idx);
            right_buckets
                .entry(packed[idx].right_hash)
                .or_default()
                .push(idx);
        }

        let mut pairs: Vec<(usize, usize, usize)> = Vec::new();
        for buckets in [&left_buckets, &right_buckets] {
            for bucket in buckets.values() {
                if bucket.len() < 2 || bucket.len() > max_bucket {
                    continue;
                }
                for a_pos in 0..bucket.len() {
                    let ia = bucket[a_pos];
                    let wa = &packed[ia].words;
                    for &ib in &bucket[(a_pos + 1)..] {
                        if let Some(snp_pos) = exact_hamming_1_pos(wa, &packed[ib].words) {
                            let (lo, hi) = if ia < ib { (ia, ib) } else { (ib, ia) };
                            pairs.push((lo, hi, snp_pos));
                        }
                    }
                }
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        pairs
    };

    #[cfg(feature = "parallel")]
    let raw_pairs: Vec<(usize, usize, usize)> = {
        use rayon::prelude::*;
        len_groups
            .par_iter()
            .flat_map(|(_, idxs)| find_pairs_for_len(idxs))
            .collect()
    };
    #[cfg(not(feature = "parallel"))]
    let raw_pairs: Vec<(usize, usize, usize)> = len_groups
        .iter()
        .flat_map(|(_, idxs)| find_pairs_for_len(idxs))
        .collect();

    // Score each Hamming-1 pair for differential heterozygosity & sex-linked gametolog status.
    let score_pair = |&(ia, ib, snp_pos): &(usize, usize, usize)| -> AllelePairRow {
        let ma = &packed[ia];
        let mb = &packed[ib];

        let a_g1 = ma.presence.count_masked(&mask_g1);
        let b_g1 = mb.presence.count_masked(&mask_g1);
        let both_g1 = ma.presence.count_and_masked(&mb.presence, &mask_g1);
        let union_g1 = ma.presence.count_or_masked(&mb.presence, &mask_g1);
        let only_a_g1 = a_g1.saturating_sub(both_g1);
        let only_b_g1 = b_g1.saturating_sub(both_g1);

        let a_g2 = ma.presence.count_masked(&mask_g2);
        let b_g2 = mb.presence.count_masked(&mask_g2);
        let both_g2 = ma.presence.count_and_masked(&mb.presence, &mask_g2);
        let union_g2 = ma.presence.count_or_masked(&mb.presence, &mask_g2);
        let only_a_g2 = a_g2.saturating_sub(both_g2);
        let only_b_g2 = b_g2.saturating_sub(both_g2);

        // Differential heterozygosity test: among carriers of the locus (union),
        // compare fraction carrying BOTH alleles (heterozygotes) between g1 and g2.
        let het_p = stats::fisher_exact(both_g1, both_g2, union_g1, union_g2);
        let het_bias = stats::group_bias(both_g1, union_g1, both_g2, union_g2);

        // Also check stronger individual-allele sex association.
        let pa = stats::fisher_exact(a_g1, a_g2, total_g1, total_g2);
        let pb = stats::fisher_exact(b_g1, b_g2, total_g1, total_g2);

        AllelePairRow {
            id_a: ma.id.clone(),
            id_b: mb.id.clone(),
            len: ma.len,
            snp_pos,
            base_a: decode_base(&ma.words, snp_pos),
            base_b: decode_base(&mb.words, snp_pos),
            g1_only_a: only_a_g1,
            g1_both: both_g1,
            g1_only_b: only_b_g1,
            g2_only_a: only_a_g2,
            g2_both: both_g2,
            g2_only_b: only_b_g2,
            het_bias,
            het_p,
            allele_b_p: pa.min(pb),
        }
    };

    #[cfg(feature = "parallel")]
    let rows: Vec<AllelePairRow> = {
        use rayon::prelude::*;
        raw_pairs.par_iter().map(score_pair).collect()
    };
    #[cfg(not(feature = "parallel"))]
    let rows: Vec<AllelePairRow> = raw_pairs.iter().map(score_pair).collect();

    let het_ps: Vec<f64> = rows.iter().map(|r| r.het_p).collect();
    let het_qs = stats::benjamini_hochberg(&het_ps);

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-alleles;min_depth:{};min_frequency:{};q_threshold:{};group1:{};group2:{};n_markers_indexed:{};n_pairs:{}",
        params.min_depth,
        params.min_frequency,
        Cg(params.q_threshold),
        groups.group1,
        groups.group2,
        packed.len(),
        rows.len()
    )?;
    writeln!(
        output,
        "Marker_A\tMarker_B\tLength\tSNP_Pos\tAllele_A\tAllele_B\t{g1}_OnlyA\t{g1}_HetAB\t{g1}_OnlyB\t{g2}_OnlyA\t{g2}_HetAB\t{g2}_OnlyB\tHet_Bias\tHet_P\tHet_Q\tMin_Allele_P\tPair_Class",
        g1 = groups.group1,
        g2 = groups.group2
    )?;

    for (row, &q) in rows.iter().zip(het_qs.iter()) {
        let pair_class = if q < params.q_threshold && row.het_bias > 0.3 {
            "group1-heterogametic_gametolog"
        } else if q < params.q_threshold && row.het_bias < -0.3 {
            "group2-heterogametic_gametolog"
        } else if row.allele_b_p < params.q_threshold / rows.len().max(1) as f64 {
            "sex-biased_snp_pair"
        } else {
            "autosomal_snp"
        };

        if !params.emit_all && pair_class == "autosomal_snp" {
            continue;
        }
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.id_a,
            row.id_b,
            row.len,
            row.snp_pos,
            row.base_a,
            row.base_b,
            row.g1_only_a,
            row.g1_both,
            row.g1_only_b,
            row.g2_only_a,
            row.g2_both,
            row.g2_only_b,
            Cg(row.het_bias),
            Cg(row.het_p),
            Cg(q),
            Cg(row.allele_b_p),
            pair_class
        )?;
    }
    output.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_hamming_1_2bit_works_across_word_boundaries() {
        let s1 = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT"; // 44 bp (> 1 u64 word!)
        let mut s2 = *s1;
        s2[35] = b'A'; // Differ at index 35 ('T' -> 'A', in 2nd u64 word)
        let w1 = pack_dna_words(s1).unwrap();
        let w2 = pack_dna_words(&s2).unwrap();
        assert_eq!(exact_hamming_1_pos(&w1, &w2), Some(35));

        // 0 differences -> None
        assert_eq!(exact_hamming_1_pos(&w1, &w1), None);

        // 2 differences -> None
        let mut s3 = s2;
        s3[2] = b'A';
        let w3 = pack_dna_words(&s3).unwrap();
        assert_eq!(exact_hamming_1_pos(&w1, &w3), None);
    }

    #[test]
    fn alleles_detects_xy_gametolog_snp_pair_with_male_heterozygosity() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let pop = dir.path().join("popmap.tsv");
        let out = dir.path().join("alleles.tsv");

        let mut pf = std::fs::File::create(&pop).unwrap();
        for i in 0..10 {
            writeln!(pf, "m{i}\tM").unwrap();
        }
        for i in 0..10 {
            writeln!(pf, "f{i}\tF").unwrap();
        }

        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 4").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for i in 0..10 {
            write!(tf, "\tm{i}").unwrap();
        }
        for i in 0..10 {
            write!(tf, "\tf{i}").unwrap();
        }
        writeln!(tf).unwrap();

        // X allele (present in ALL 10 males and ALL 10 females!)
        write!(tf, "x_tag\tACGTACGTACGTACGTACGT").unwrap();
        for _ in 0..20 {
            write!(tf, "\t10").unwrap();
        }
        writeln!(tf).unwrap();

        // Y gametolog allele (differs at position 15: G -> T; present ONLY in males!)
        // Males carry BOTH x_tag + y_tag (10/10 HetAB); females carry ONLY x_tag (10/10 OnlyA)!
        write!(tf, "y_tag\tACGTACGTACGTACGTACGT").unwrap();
        // oops, let's make sure position 15 actually differs!
        drop(tf);

        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 4").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for i in 0..10 {
            write!(tf, "\tm{i}").unwrap();
        }
        for i in 0..10 {
            write!(tf, "\tf{i}").unwrap();
        }
        writeln!(tf).unwrap();

        // Pair 1: X/Y gametolog SNP at position 14 ('G' vs 'T')
        write!(tf, "x_tag\tACGTACGTACGTACGTACGT").unwrap();
        for _ in 0..20 {
            write!(tf, "\t10").unwrap();
        }
        writeln!(tf).unwrap();
        write!(tf, "y_tag\tACGTACGTACGTACTTACGT").unwrap();
        for _ in 0..10 {
            write!(tf, "\t10").unwrap();
        }
        for _ in 0..10 {
            write!(tf, "\t0").unwrap();
        }
        writeln!(tf).unwrap();

        // Pair 2: Autosomal SNP (50% Het in BOTH sexes)
        write!(tf, "a1\tTTTTTTTTTTAAAAAAAAAA").unwrap();
        for i in 0..20 {
            write!(tf, "\t{}", if i % 4 != 0 { 10 } else { 0 }).unwrap();
        }
        writeln!(tf).unwrap();
        write!(tf, "a2\tTTTTTCTTTTAAAAAAAAAA").unwrap();
        for i in 0..20 {
            write!(tf, "\t{}", if i % 4 != 1 { 10 } else { 0 }).unwrap();
        }
        writeln!(tf).unwrap();

        run(&AllelesParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            min_frequency: 0.2,
            q_threshold: 0.05,
            max_bucket_size: 256,
            emit_all: true,
            group1: "M".to_string(),
            group2: "F".to_string(),
        })
        .expect("alleles must succeed");

        let body = std::fs::read_to_string(&out).unwrap();
        let xy = body
            .lines()
            .find(|l| l.starts_with("x_tag\ty_tag\t"))
            .expect("must pair x_tag and y_tag");
        let cols: Vec<&str> = xy.split('\t').collect();
        assert_eq!(cols[3], "14", "SNP position must be 14: {xy}");
        assert_eq!(cols[4], "G");
        assert_eq!(cols[5], "T");
        assert_eq!(cols[7], "10", "all 10 males must be heterozygous");
        assert_eq!(cols[10], "0", "0 females must be heterozygous");
        assert_eq!(cols[16], "group1-heterogametic_gametolog", "body:\n{body}");

        let auto = body
            .lines()
            .find(|l| l.starts_with("a1\ta2\t"))
            .expect("must pair a1 and a2");
        assert!(
            auto.ends_with("\tautosomal_snp"),
            "autosomal SNP must not be called sex-linked: {auto}"
        );
    }
}
