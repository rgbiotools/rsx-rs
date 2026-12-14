// GPL-3.0-or-later
// End-to-end HPC micro/macro benchmark harness for rsxcore hot paths.

use flate2::Compression;
use flate2::write::GzEncoder;
use rsx_core::commands::{
    alleles, assoc, cmh, depth, discover, distrib, dosage, freq, merge, pca, process, sexcheck,
    signif, triage, windows,
};
use rsx_core::compute_backend::PValueBackend;
use rsx_core::io::seq_reader::{pack_2bit, unpack_2bit_into};
use rsx_core::kmer;
use rsx_core::stats::DirectionalModel;
use rsx_core::test_method::{CorrectionMethod, TestMethod};
use std::io::{BufWriter, Write};
use std::time::Instant;

fn make_synthetic_panel(
    dir: &std::path::Path,
    n_markers: usize,
    n_ind: usize,
) -> (std::path::PathBuf, std::path::PathBuf) {
    let table = dir.join("markers.tsv");
    let popmap = dir.join("popmap.tsv");
    let mut f = BufWriter::with_capacity(1 << 20, std::fs::File::create(&table).unwrap());
    writeln!(f, "#Number of markers : {n_markers}").unwrap();
    write!(f, "id\tsequence").unwrap();
    for i in 0..n_ind {
        write!(f, "\tind{i:03}").unwrap();
    }
    writeln!(f).unwrap();

    let bases = [b'A', b'C', b'G', b'T'];
    let mut seq = [0u8; 96];
    let mut rng = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next_u64 = || -> u64 {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };

    for m in 0..n_markers {
        for slot in &mut seq {
            *slot = bases[(next_u64() & 3) as usize];
        }
        let seq_str = std::str::from_utf8(&seq).unwrap();
        write!(f, "{m}\t{seq_str}").unwrap();
        let sex_linked = m % 200 == 0;
        for i in 0..n_ind {
            let d = if sex_linked {
                if i < n_ind / 2 {
                    10 + (next_u64() % 15)
                } else {
                    0
                }
            } else if (next_u64() % 5) == 0 {
                1 + (next_u64() % 30)
            } else {
                0
            };
            write!(f, "\t{d}").unwrap();
        }
        writeln!(f).unwrap();
    }
    f.flush().unwrap();

    let mut p = BufWriter::new(std::fs::File::create(&popmap).unwrap());
    for i in 0..n_ind {
        let g = if i < n_ind / 2 { "M" } else { "F" };
        writeln!(p, "ind{i:03}\t{g}").unwrap();
    }
    p.flush().unwrap();
    (table, popmap)
}

fn make_synthetic_reads(dir: &std::path::Path, n_ind: usize, reads_per_ind: usize) {
    let bases = [b'A', b'C', b'G', b'T'];
    let qual = "I".repeat(96);
    for i in 0..n_ind {
        let path = dir.join(format!("ind{i:02}.fq.gz"));
        let file = std::fs::File::create(&path).unwrap();
        let mut enc = GzEncoder::new(BufWriter::with_capacity(1 << 18, file), Compression::fast());
        let mut rng = 0x1234_5678_9abc_def0_u64 ^ ((i as u64 + 1) * 0x9e37_79b9);
        let mut seq = [0u8; 96];
        for r in 0..reads_per_ind {
            // 2000 distinct tags per individual with realistic repetition
            let tag_id = r % 2000;
            let mut h = (tag_id as u64).wrapping_mul(0x517c_c1b7_2722_0a95) ^ (i as u64 & 1);
            for slot in &mut seq {
                h ^= h << 13;
                h ^= h >> 7;
                h ^= h << 17;
                *slot = bases[(h & 3) as usize];
            }
            rng ^= rng << 7;
            let s = std::str::from_utf8(&seq).unwrap();
            writeln!(enc, "@r{r}_{rng}\n{s}\n+\n{qual}").unwrap();
        }
        enc.finish().unwrap();
    }
}

fn main() {
    let dir = tempfile::tempdir().unwrap();
    let n_markers = 60_000;
    let n_ind = 64;
    let (table, popmap) = make_synthetic_panel(dir.path(), n_markers, n_ind);
    let table_s = table.to_str().unwrap().to_string();
    let pop_s = popmap.to_str().unwrap().to_string();

    // 1. freq
    let t0 = Instant::now();
    freq::run(&freq::FreqParams {
        markers_table_path: table_s.clone(),
        output_file_path: dir.path().join("freq.tsv").to_str().unwrap().to_string(),
        min_depth: 5,
    })
    .unwrap();
    println!(
        "freq      (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 2. distrib
    let t0 = Instant::now();
    distrib::run(&distrib::DistribParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("distrib.tsv").to_str().unwrap().to_string(),
        min_depth: 5,
        signif_threshold: 0.05,
        correction: CorrectionMethod::Bonferroni,
        test_method: TestMethod::ChiSquared,
        output_bayes: true,
        bayes_model: DirectionalModel::directional_screening_v1(),
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "distrib   (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 3. signif (Bonferroni)
    let t0 = Instant::now();
    signif::run(&signif::SignifParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("signif.tsv").to_str().unwrap().to_string(),
        min_depth: 5,
        signif_threshold: 0.05,
        correction: CorrectionMethod::Bonferroni,
        test_method: TestMethod::ChiSquared,
        output_fasta: false,
        output_bayes: true,
        bayes_model: DirectionalModel::directional_screening_v1(),
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "signif    (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 4. triage
    let t0 = Instant::now();
    triage::run(&triage::TriageParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("triage.tsv").to_str().unwrap().to_string(),
        min_depth: 5,
        signif_threshold: 0.05,
        posterior_threshold: 0.9,
        bayes_factor_threshold: 10.0,
        bayes_model: DirectionalModel::directional_screening_v1(),
        group1: "M".into(),
        group2: "F".into(),
        backend: PValueBackend::Cpu,
    })
    .unwrap();
    println!(
        "triage    (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 5. depth
    let t0 = Instant::now();
    depth::run(&depth::DepthParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("depth.tsv").to_str().unwrap().to_string(),
        min_frequency: 0.05,
        streaming: false,
    })
    .unwrap();
    println!(
        "depth     (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 6. pca
    let t0 = Instant::now();
    pca::run(&pca::PcaParams {
        markers_table_path: table_s.clone(),
        output_dir: dir.path().join("pca").to_str().unwrap().to_string(),
        min_depth: 1,
        n_components: Some(10),
        backend: PValueBackend::Cpu,
    })
    .unwrap();
    println!(
        "pca       (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 7. merge (two 20k-marker tables)
    let sub_a = dir.path().join("sub_a");
    let sub_b = dir.path().join("sub_b");
    std::fs::create_dir_all(&sub_a).unwrap();
    std::fs::create_dir_all(&sub_b).unwrap();
    let (ta, _) = make_synthetic_panel(&sub_a, 20_000, 16);
    let (tb, _) = make_synthetic_panel(&sub_b, 20_000, 16);
    let t0 = Instant::now();
    merge::run(&merge::MergeParams {
        input_files: vec![
            ta.to_str().unwrap().to_string(),
            tb.to_str().unwrap().to_string(),
        ],
        output_file_path: dir.path().join("merged.tsv").to_str().unwrap().to_string(),
        buffer_size: Some(25_000),
        output_parquet: false,
    })
    .unwrap();
    println!(
        "merge (2x 20k x 16) : {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 8. process (16 gzipped FASTQ files, 20k reads each)
    let reads_dir = dir.path().join("reads");
    std::fs::create_dir_all(&reads_dir).unwrap();
    make_synthetic_reads(&reads_dir, 16, 20_000);
    let t0 = Instant::now();
    process::run(&process::ProcessParams {
        input_dir_path: reads_dir.to_str().unwrap().to_string(),
        output_file_path: dir.path().join("proc.tsv").to_str().unwrap().to_string(),
        n_threads: 8,
        min_depth: 2,
        kmer_dedup: None,
    })
    .unwrap();
    println!(
        "process (16x20k gz) : {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 9. kmer minimizer (100k x 100bp, k=25)
    let seqs: Vec<Vec<u8>> = (0..100_000usize)
        .map(|i| {
            let mut s = vec![b'A'; 100];
            let bases = [b'A', b'C', b'G', b'T'];
            let mut h = (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15);
            for slot in &mut s {
                h ^= h << 13;
                h ^= h >> 7;
                h ^= h << 17;
                *slot = bases[(h & 3) as usize];
            }
            s
        })
        .collect();
    let t0 = Instant::now();
    let mut xor_acc = 0u64;
    for s in &seqs {
        xor_acc ^= kmer::canonical_kmer_hash(s, 25);
    }
    println!(
        "kmer_hash (100k,k25): {:8.2} ms (chk={xor_acc:x})",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 10. unpack_2bit_into (500k x 100bp)
    let packed: Vec<Vec<u8>> = seqs[..1000].iter().map(|s| pack_2bit(s)).collect();
    let mut scratch = Vec::with_capacity(128);
    let t0 = Instant::now();
    let mut byte_sum = 0u64;
    for _ in 0..500 {
        for p in &packed {
            unpack_2bit_into(p, &mut scratch);
            byte_sum = byte_sum.wrapping_add(scratch[0] as u64);
        }
    }
    println!(
        "unpack_2bit (500k)  : {:8.2} ms (chk={byte_sum})",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // === Novel algorithms on the same 60k x 64 panel ===
    // 11. dosage
    let t0 = Instant::now();
    dosage::run(&dosage::DosageParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("dosage.tsv").to_str().unwrap().to_string(),
        min_depth: 1,
        min_frequency: 0.2,
        q_threshold: 0.05,
        min_abs_log2fc: 0.65,
        emit_all: false,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "dosage    (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 12. cmh (4 synthetic strata)
    let pop_strata = dir.path().join("popmap_strata.tsv");
    {
        let mut ps = BufWriter::new(std::fs::File::create(&pop_strata).unwrap());
        for i in 0..n_ind {
            let g = if i < n_ind / 2 { "M" } else { "F" };
            let st = format!("Pop{}", i % 4);
            writeln!(ps, "ind{i:03}\t{g}\t{st}").unwrap();
        }
    }
    let t0 = Instant::now();
    cmh::run(&cmh::CmhParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_strata.to_str().unwrap().to_string(),
        strata_file_path: None,
        output_file_path: dir.path().join("cmh.tsv").to_str().unwrap().to_string(),
        min_depth: 5,
        q_threshold: 0.05,
        heterogeneity_threshold: 0.01,
        continuity_correction: true,
        emit_all: false,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "cmh (4str,60k x 64) : {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 13. assoc (3-PC Rao score test)
    let t0 = Instant::now();
    assoc::run(&assoc::AssocParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("assoc.tsv").to_str().unwrap().to_string(),
        covariates_file_path: None,
        n_pcs: 3,
        min_depth: 5,
        use_depth: false,
        q_threshold: 0.05,
        emit_all: false,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "assoc(3PC,60k x 64) : {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 14. sexcheck (Directional EM + per-individual LLR)
    let t0 = Instant::now();
    let sc = sexcheck::run(&sexcheck::SexCheckParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir
            .path()
            .join("sexcheck.tsv")
            .to_str()
            .unwrap()
            .to_string(),
        min_depth: 5,
        posterior_threshold: 0.9,
        linked_prevalence: 0.9,
        min_informative_markers: 3,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "sexcheck  (60k x 64): {:8.2} ms (system={}, n_g1={})",
        t0.elapsed().as_secs_f64() * 1e3,
        sc.system,
        sc.n_g1_markers
    );

    // 15. windows (60k mapped markers across 12 contigs)
    let mapped = dir.path().join("mapped.tsv");
    {
        let mut mf = BufWriter::with_capacity(1 << 20, std::fs::File::create(&mapped).unwrap());
        writeln!(
            mf,
            "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif\tBayes_Factor"
        )
        .unwrap();
        for m in 0..n_markers {
            let chr = m % 12;
            let pos = (m / 12) as u64 * 5_000;
            let in_sdr = chr == 0 && (10_000_000..=12_000_000).contains(&pos);
            let (b, p, bf) = if in_sdr {
                (0.85, 1e-6, 500.0)
            } else {
                (0.02, 0.5, 0.5)
            };
            writeln!(
                mf,
                "chr{chr}\t{pos}\t26000000\tm{m}\t{b}\t{p}\t0.1\tFalse\t{bf}"
            )
            .unwrap();
        }
    }
    let t0 = Instant::now();
    let peaks = windows::run(&windows::WindowsParams {
        mapped_table_path: mapped.to_str().unwrap().to_string(),
        output_file_path: dir.path().join("windows.tsv").to_str().unwrap().to_string(),
        window_size: 500_000,
        step_size: 100_000,
        min_markers: 3,
        kadane_baseline: 2.0,
        q_threshold: 0.05,
    })
    .unwrap();
    println!(
        "windows   (60k map) : {:8.2} ms (peaks={})",
        t0.elapsed().as_secs_f64() * 1e3,
        peaks.len()
    );

    // 16. alleles (Hamming-1 pigeonhole on 60k x 64)
    let t0 = Instant::now();
    alleles::run(&alleles::AllelesParams {
        markers_table_path: table_s.clone(),
        popmap_file_path: pop_s.clone(),
        output_file_path: dir.path().join("alleles.tsv").to_str().unwrap().to_string(),
        min_depth: 5,
        min_frequency: 0.1,
        q_threshold: 0.05,
        max_bucket_size: 256,
        emit_all: false,
        group1: "M".into(),
        group2: "F".into(),
    })
    .unwrap();
    println!(
        "alleles   (60k x 64): {:8.2} ms",
        t0.elapsed().as_secs_f64() * 1e3
    );

    // 17. discover (unsupervised popmap-free bitset LD on 60k x 64)
    let t0 = Instant::now();
    let ds = discover::run(&discover::DiscoverParams {
        markers_table_path: table_s,
        output_file_path: dir
            .path()
            .join("discover.tsv")
            .to_str()
            .unwrap()
            .to_string(),
        markers_output_path: None,
        min_depth: 5,
        min_frequency: 0.25,
        max_frequency: 0.75,
        min_phi: 0.70,
        min_cluster_size: 3,
        max_candidates: 5_000,
    })
    .unwrap();
    println!(
        "discover  (60k x 64): {:8.2} ms (cluster={}, GroupA={}, GroupB={})",
        t0.elapsed().as_secs_f64() * 1e3,
        ds.cluster_size,
        ds.n_group_a,
        ds.n_group_b
    );
}
