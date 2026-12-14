// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! K-mer based marker deduplication.
//!
//! Groups markers by shared canonical k-mer signatures to collapse
//! sequencing error variants. Reduces the number of markers tested,
//! increasing statistical power for sex detection.

/// Branchless base-to-2-bit lookup table (A/a/ambiguous -> 0, C/c -> 1, G/g -> 2, T/t -> 3).
static BASE_TO_2BIT: [u8; 256] = {
    let mut table = [0u8; 256];
    table[b'C' as usize] = 1;
    table[b'c' as usize] = 1;
    table[b'G' as usize] = 2;
    table[b'g' as usize] = 2;
    table[b'T' as usize] = 3;
    table[b't' as usize] = 3;
    table
};

/// Compute canonical k-mer hash for a DNA sequence (min-hash over windows).
/// Canonical = lexicographically smallest of {kmer, revcomp(kmer)}.
/// The representative for a sequence is the *minimum* hash among its k-mers.
/// This is an LSH heuristic for grouping similar sequences (e.g. sequencing errors);
/// it is *not* guaranteed that two sequences differing by one base will share a group
/// (see test_group_single_base_error). Use for approximate collapse only.
pub fn canonical_kmer_hash(seq: &[u8], k: usize) -> u64 {
    // `windows(0)` panics, and k = 0 has no k-mer to encode. Hash the whole
    // sequence so callers can reject or ignore the grouping without aborting;
    // the CLI rejects `--kmer-dedup 0` before calling this.
    if k == 0 || seq.len() < k {
        return hash_bytes(seq);
    }
    // A u64 holds 32 bases. Longer windows must not drop the leading bases:
    // that alias makes distinct 33-mers, and a sequence and its reverse
    // complement, share a truncated code.
    if k > 32 {
        return canonical_kmer_hash_wide(seq, k);
    }

    // O(L) rolling 2-bit shift registers for both forward and reverse-complement
    // k-mers. Produces bit-identical results to per-window encoding while doing
    // O(1) work per base instead of O(k).
    let mask = if k == 32 {
        u64::MAX
    } else {
        (1u64 << (2 * k)) - 1
    };
    let rev_shift = 2 * (k - 1);

    let mut fwd = 0u64;
    let mut rev = 0u64;
    for &base in &seq[..k] {
        let b = BASE_TO_2BIT[base as usize] as u64;
        fwd = (fwd << 2) | b;
        rev = (rev >> 2) | ((3 - b) << rev_shift);
    }

    let mut best_hash = fwd.min(rev);
    for &base in &seq[k..] {
        let b = BASE_TO_2BIT[base as usize] as u64;
        fwd = ((fwd << 2) | b) & mask;
        rev = (rev >> 2) | ((3 - b) << rev_shift);
        let canonical = fwd.min(rev);
        if canonical < best_hash {
            best_hash = canonical;
        }
    }
    best_hash
}

/// Min-hash of canonical k-mers that do not fit in a 2-bit u64.
///
/// Each window is normalized with the same N→A rule as [`kmer_to_u64`], then
/// replaced by the FNV hash of the forward or reverse-complement string,
/// whichever hash is smaller. The pair is symmetric, so a sequence and its
/// reverse complement still share a representative.
fn canonical_kmer_hash_wide(seq: &[u8], k: usize) -> u64 {
    let mut best_hash = u64::MAX;
    for window in seq.windows(k) {
        let forward = hash_bytes(&normalized_kmer(window));
        let reverse = hash_bytes(&revcomp_normalized(window));
        best_hash = best_hash.min(forward.min(reverse));
    }
    best_hash
}

fn normalized_kmer(window: &[u8]) -> Vec<u8> {
    window.iter().copied().map(normalize_base).collect()
}

fn revcomp_normalized(window: &[u8]) -> Vec<u8> {
    window
        .iter()
        .rev()
        .map(|&base| match normalize_base(base) {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            other => other,
        })
        .collect()
}

fn normalize_base(base: u8) -> u8 {
    match base {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'A',
    }
}

/// Group markers by canonical k-mer signature.
/// Returns a map from group_hash -> list of marker indices.
pub fn group_by_kmer(sequences: &[Vec<u8>], k: usize) -> ahash::AHashMap<u64, Vec<usize>> {
    #[cfg(feature = "parallel")]
    if sequences.len() >= 1024 {
        use rayon::prelude::*;
        let hashes: Vec<u64> = sequences
            .par_iter()
            .map(|seq| canonical_kmer_hash(seq, k))
            .collect();
        let mut groups: ahash::AHashMap<u64, Vec<usize>> =
            ahash::AHashMap::with_capacity(sequences.len());
        for (i, hash) in hashes.into_iter().enumerate() {
            groups.entry(hash).or_default().push(i);
        }
        return groups;
    }

    let mut groups: ahash::AHashMap<u64, Vec<usize>> =
        ahash::AHashMap::with_capacity(sequences.len());
    for (i, seq) in sequences.iter().enumerate() {
        let hash = canonical_kmer_hash(seq, k);
        groups.entry(hash).or_default().push(i);
    }
    groups
}

/// Encode a k-mer (up to 32bp) as a u64 using 2-bit encoding.
#[cfg(test)]
fn kmer_to_u64(kmer: &[u8]) -> u64 {
    let mut val = 0u64;
    for &base in kmer {
        val <<= 2;
        val |= BASE_TO_2BIT[base as usize] as u64;
    }
    val
}

/// Reverse complement of a 2-bit encoded k-mer.
#[cfg(test)]
fn revcomp_u64(kmer: u64, k: usize) -> u64 {
    let mut rc = 0u64;
    let mut kmer = kmer;
    for _ in 0..k {
        rc <<= 2;
        rc |= 3 - (kmer & 3); // complement: A<->T, C<->G
        kmer >>= 2;
    }
    rc
}

/// Simple hash for short sequences (< k bases).
fn hash_bytes(seq: &[u8]) -> u64 {
    let mut h = 0xcbf29ce484222325u64; // FNV offset
    for &b in seq {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3); // FNV prime
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kmer_encoding_roundtrip() {
        // Verify 2-bit encoding for all 4 bases
        assert_eq!(kmer_to_u64(b"A"), 0b00);
        assert_eq!(kmer_to_u64(b"C"), 0b01);
        assert_eq!(kmer_to_u64(b"G"), 0b10);
        assert_eq!(kmer_to_u64(b"T"), 0b11);
        assert_eq!(kmer_to_u64(b"ACGT"), 0b00_01_10_11);
    }

    #[test]
    fn test_revcomp_correctness() {
        // A<->T, C<->G
        // revcomp(ATCG) = CGAT
        let fwd = kmer_to_u64(b"ATCG");
        let rev = revcomp_u64(fwd, 4);
        assert_eq!(rev, kmer_to_u64(b"CGAT"));

        // revcomp(AAAA) = TTTT
        assert_eq!(revcomp_u64(kmer_to_u64(b"AAAA"), 4), kmer_to_u64(b"TTTT"));

        // revcomp(revcomp(x)) = x
        let seq = kmer_to_u64(b"ACGTACGT");
        assert_eq!(revcomp_u64(revcomp_u64(seq, 8), 8), seq);
    }

    #[test]
    fn test_canonical_is_symmetric() {
        // canonical(seq) == canonical(revcomp(seq))
        // ATCGATCG and its revcomp CGATCGAT should give the same canonical hash
        let h1 = canonical_kmer_hash(b"ATCGATCG", 4);
        let h2 = canonical_kmer_hash(b"CGATCGAT", 4);
        assert_eq!(
            h1, h2,
            "sequence and its revcomp should have same canonical hash"
        );
    }

    #[test]
    fn test_canonical_deterministic() {
        let h1 = canonical_kmer_hash(b"ATCGATCGATCG", 8);
        let h2 = canonical_kmer_hash(b"ATCGATCGATCG", 8);
        assert_eq!(h1, h2, "same input should always give same hash");
    }

    #[test]
    fn test_canonical_different_seqs_differ() {
        let h1 = canonical_kmer_hash(b"AAAAAAAA", 8);
        let h2 = canonical_kmer_hash(b"CCCCCCCC", 8);
        assert_ne!(h1, h2, "unrelated sequences should have different hashes");
    }

    #[test]
    fn test_group_identical_together() {
        let seqs = vec![
            b"ATCGATCGATCG".to_vec(),
            b"ATCGATCGATCG".to_vec(), // identical to 0
            b"GGGGAAAACCCC".to_vec(), // different
            b"GGGGAAAACCCC".to_vec(), // identical to 2
        ];
        let groups = group_by_kmer(&seqs, 8);
        // Find which group each sequence is in
        let mut seq_to_group: Vec<u64> = vec![0; 4];
        for (&hash, indices) in &groups {
            for &idx in indices {
                seq_to_group[idx] = hash;
            }
        }
        // Identical sequences must be in the same group
        assert_eq!(
            seq_to_group[0], seq_to_group[1],
            "identical seqs 0,1 should group together"
        );
        assert_eq!(
            seq_to_group[2], seq_to_group[3],
            "identical seqs 2,3 should group together"
        );
        // Different sequences should be in different groups
        assert_ne!(
            seq_to_group[0], seq_to_group[2],
            "different seqs should be in different groups"
        );
    }

    #[test]
    fn test_group_single_base_error_not_guaranteed() {
        // Min-hash co-grouping of 1-SNP neighbours is *not* guaranteed: the
        // last window changes the min when it is the smallest canonical value.
        let seq1 = b"ATCGATCGATCGATCG".to_vec(); // 16bp
        let seq2 = b"ATCGATCGATCGATCC".to_vec(); // differs at last base
        let seqs = vec![seq1.clone(), seq2.clone()];
        let groups_k8 = group_by_kmer(&seqs, 8);
        let total: usize = groups_k8.values().map(|v| v.len()).sum();
        assert_eq!(total, 2, "both sequences must be assigned to some group");
        // For this pair the min-hashes differ (SNP in a window that owns the min).
        assert_ne!(
            canonical_kmer_hash(&seq1, 8),
            canonical_kmer_hash(&seq2, 8),
            "this SNP fixture is a documented non-co-group case for k=8"
        );
    }

    #[test]
    fn test_min_hash_groups_identical_windows() {
        // Shared min window → co-group (identical prefix of length k with a
        // unique high-value tail that cannot become the min).
        let seq1 = b"AAAAAAAAXXXXTTTT".to_vec();
        let seq2 = b"AAAAAAAAYYYYGGGG".to_vec();
        let h1 = canonical_kmer_hash(&seq1, 8);
        let h2 = canonical_kmer_hash(&seq2, 8);
        assert_eq!(h1, h2, "shared poly-A window of length k must be the min");
        let groups = group_by_kmer(&[seq1, seq2], 8);
        assert_eq!(groups.len(), 1);
    }

    #[test]
    fn test_min_hash_not_majority_label() {
        // Distinct unrelated sequences must not co-group solely by accident of
        // a majority-vote rule (we use min-hash of canonical k-mers).
        let seqs = vec![b"AAAAAAAAAAAAAAAA".to_vec(), b"CCCCCCCCCCCCCCCC".to_vec()];
        let groups = group_by_kmer(&seqs, 8);
        assert_eq!(groups.len(), 2, "unrelated poly-A/C must not co-group");
    }

    #[test]
    fn test_group_empty_and_short() {
        let seqs = vec![
            b"AT".to_vec(),       // shorter than k
            b"ATCGATCG".to_vec(), // normal
        ];
        let groups = group_by_kmer(&seqs, 8);
        // Should not panic, both sequences get assigned
        let total: usize = groups.values().map(|v| v.len()).sum();
        assert_eq!(total, 2, "all sequences should be assigned to a group");
    }
}
