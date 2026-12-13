// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! Method-specific scholarly citation registry for `rsx`.
//!
//! Inspired by scientific computing suites such as LAMMPS, GROMACS, ORCA, and
//! GPAW, every analysis invocation resolves the exact set of peer-reviewed
//! papers behind the methods actually executed (workflow, association test,
//! multiple-testing correction, Bayesian evidence, genome aligner, or PCA).

use crate::run_profile::CommandProfile;
use crate::test_method::{CorrectionMethod, TestMethod};

/// One peer-reviewed reference associated with a computational method in `rsx`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CitationEntry {
    /// BibTeX citation key (unique within this registry).
    pub key: &'static str,
    /// Short description of the method that triggered this citation.
    pub method: &'static str,
    /// Compact single-line citation suitable for terminal notices.
    pub short: &'static str,
    /// Bare Digital Object Identifier (without the `https://doi.org/` prefix).
    pub doi: &'static str,
    /// Ready-to-use BibTeX entry.
    pub bibtex: &'static str,
}

/// Resolved, deduplicated citations for a concrete `rsx` invocation.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CitationSet {
    /// Human-readable description of the invoked command and method flags.
    pub run_label: String,
    /// Citations ordered from core toolkit to method-specific references.
    pub entries: Vec<&'static CitationEntry>,
}

/// Primary `rsx` toolkit publication (*BMC Bioinformatics*, 2026).
pub const RSX_PAPER: CitationEntry = CitationEntry {
    key: "goswamiRsxHighperformanceStreaming2026",
    method: "rsx toolkit",
    short: "Goswami R & Goswami R (2026), BMC Bioinformatics",
    doi: "10.1186/s12859-026-06628-4",
    bibtex: "\
@article{goswamiRsxHighperformanceStreaming2026,
  title         = {rsx: a high-performance streaming toolkit for {RAD-seq} sex determination},
  author        = {Goswami, Rohit and Goswami, Ruhila},
  year          = {2026},
  month         = sep,
  journal       = {BMC Bioinformatics},
  publisher     = {BioMed Central},
  doi           = {10.1186/s12859-026-06628-4},
  url           = {https://doi.org/10.1186/s12859-026-06628-4},
  eprint        = {2606.06434},
  archivePrefix = {arXiv},
  primaryClass  = {q-bio.GN}
}",
};

/// Original RADSex workflow publication (*Molecular Ecology Resources*, 2021).
pub const RADSEX_PAPER: CitationEntry = CitationEntry {
    key: "Feron2021radsex",
    method: "RADSex workflow",
    short: "Feron R et al. (2021), Mol. Ecol. Resour.",
    doi: "10.1111/1755-0998.13360",
    bibtex: "\
@article{Feron2021radsex,
  title   = {{RADSex}: a computational workflow to study sex determination using restriction site-associated {DNA} sequencing data},
  author  = {Feron, Romain and Pan, Qiaowei and Wen, Ming and Imarazene, Boudjema and Jouanno, Elodie and Anderson, Jennifer and Herpin, Amaury and Journot, Laurent and Parrinello, Hugues and Klopp, Christophe and Kottler, Verena A. and Roco, Alvaro S. and Du, Kang and Kneitz, Susanne and Adolfi, Mateus and Wilson, Catherine A. and McCluskey, Braedan and Amores, Angel and Desvignes, Thomas and Goetz, Frederick W. and Takanashi, Asako and Kawaguchi, Mari and Detrich, H. William and Oliveira, Marcos A. and N{\\'o}brega, Rafael H. and Sakamoto, Takashi and Nakamoto, Masatoshi and Wargelius, Anna and Karlsen, {\\O}rjan and Wang, Zhongwei and St{\\\"o}ck, Matthias and Waterhouse, Robert M. and Braasch, Ingo and Postlethwait, John H. and Schartl, Manfred and Guiguen, Yann},
  journal = {Molecular Ecology Resources},
  year    = {2021},
  doi     = {10.1111/1755-0998.13360},
  url     = {https://doi.org/10.1111/1755-0998.13360}
}",
};

/// Yates continuity-corrected 2x2 chi-squared test (Yates, 1934).
pub const YATES_CHISQ_PAPER: CitationEntry = CitationEntry {
    key: "Yates1934chisq",
    method: "Yates-corrected chi-squared test",
    short: "Yates F (1934), Suppl. J. R. Stat. Soc. 1(2):217-235",
    doi: "10.2307/2983604",
    bibtex: "\
@article{Yates1934chisq,
  title   = {Contingency tables involving small numbers and the $\\chi^2$ test},
  author  = {Yates, Frank},
  journal = {Supplement to the Journal of the Royal Statistical Society},
  volume  = {1},
  number  = {2},
  pages   = {217--235},
  year    = {1934},
  doi     = {10.2307/2983604},
  url     = {https://doi.org/10.2307/2983604}
}",
};

/// Fisher's exact test for 2x2 contingency tables (Fisher, 1922).
pub const FISHER_EXACT_PAPER: CitationEntry = CitationEntry {
    key: "Fisher1922exact",
    method: "Fisher's exact test",
    short: "Fisher RA (1922), J. R. Stat. Soc. 85(1):87-94",
    doi: "10.2307/2340521",
    bibtex: "\
@article{Fisher1922exact,
  title   = {On the interpretation of $\\chi^2$ from contingency tables, and the calculation of {P}},
  author  = {Fisher, Ronald A.},
  journal = {Journal of the Royal Statistical Society},
  volume  = {85},
  number  = {1},
  pages   = {87--94},
  year    = {1922},
  doi     = {10.2307/2340521},
  url     = {https://doi.org/10.2307/2340521}
}",
};

/// Log-likelihood ratio G-test for contingency tables (Woolf, 1957).
pub const WOOLF_GTEST_PAPER: CitationEntry = CitationEntry {
    key: "Woolf1957gtest",
    method: "Log-likelihood ratio G-test",
    short: "Woolf B (1957), Ann. Hum. Genet. 21(4):397-409",
    doi: "10.1111/j.1469-1809.1972.tb00293.x",
    bibtex: "\
@article{Woolf1957gtest,
  title   = {The log likelihood ratio test (the {G}-test)},
  author  = {Woolf, Barnet},
  journal = {Annals of Human Genetics},
  volume  = {21},
  number  = {4},
  pages   = {397--409},
  year    = {1957},
  doi     = {10.1111/j.1469-1809.1972.tb00293.x},
  url     = {https://doi.org/10.1111/j.1469-1809.1972.tb00293.x}
}",
};

/// Bonferroni multiple-testing correction (Dunn, 1961).
pub const DUNN_BONFERRONI_PAPER: CitationEntry = CitationEntry {
    key: "Dunn1961bonferroni",
    method: "Bonferroni correction",
    short: "Dunn OJ (1961), J. Am. Stat. Assoc. 56(293):52-64",
    doi: "10.1080/01621459.1961.10482090",
    bibtex: "\
@article{Dunn1961bonferroni,
  title   = {Multiple comparisons among means},
  author  = {Dunn, Olive Jean},
  journal = {Journal of the American Statistical Association},
  volume  = {56},
  number  = {293},
  pages   = {52--64},
  year    = {1961},
  doi     = {10.1080/01621459.1961.10482090},
  url     = {https://doi.org/10.1080/01621459.1961.10482090}
}",
};

/// Benjamini-Hochberg false-discovery rate procedure (Benjamini & Hochberg, 1995).
pub const BENJAMINI_HOCHBERG_PAPER: CitationEntry = CitationEntry {
    key: "Benjamini1995fdr",
    method: "Benjamini-Hochberg FDR",
    short: "Benjamini Y & Hochberg Y (1995), J. R. Stat. Soc. B 57(1):289-300",
    doi: "10.1111/j.2517-6161.1995.tb02031.x",
    bibtex: "\
@article{Benjamini1995fdr,
  title   = {Controlling the false discovery rate: a practical and powerful approach to multiple testing},
  author  = {Benjamini, Yoav and Hochberg, Yosef},
  journal = {Journal of the Royal Statistical Society: Series B (Methodological)},
  volume  = {57},
  number  = {1},
  pages   = {289--300},
  year    = {1995},
  doi     = {10.1111/j.2517-6161.1995.tb02031.x},
  url     = {https://doi.org/10.1111/j.2517-6161.1995.tb02031.x}
}",
};

/// Bayes factors for hypothesis comparison (Kass & Raftery, 1995).
pub const KASS_RAFTERY_BAYES_PAPER: CitationEntry = CitationEntry {
    key: "Kass1995bayes",
    method: "Bayesian marker evidence (Bayes factors)",
    short: "Kass RE & Raftery AE (1995), J. Am. Stat. Assoc. 90(430):773-795",
    doi: "10.1080/01621459.1995.10476572",
    bibtex: "\
@article{Kass1995bayes,
  title   = {Bayes factors},
  author  = {Kass, Robert E. and Raftery, Adrian E.},
  journal = {Journal of the American Statistical Association},
  volume  = {90},
  number  = {430},
  pages   = {773--795},
  year    = {1995},
  doi     = {10.1080/01621459.1995.10476572},
  url     = {https://doi.org/10.1080/01621459.1995.10476572}
}",
};

/// minimap2 pairwise nucleotide sequence aligner (Li, 2018).
pub const LI_MINIMAP2_PAPER: CitationEntry = CitationEntry {
    key: "Li2018minimap2",
    method: "minimap2 genome alignment",
    short: "Li H (2018), Bioinformatics 34(18):3094-3100",
    doi: "10.1093/bioinformatics/bty191",
    bibtex: "\
@article{Li2018minimap2,
  title   = {Minimap2: pairwise alignment for nucleotide sequences},
  author  = {Li, Heng},
  journal = {Bioinformatics},
  volume  = {34},
  number  = {18},
  pages   = {3094--3100},
  year    = {2018},
  doi     = {10.1093/bioinformatics/bty191},
  url     = {https://doi.org/10.1093/bioinformatics/bty191}
}",
};

/// Principal component analysis (Hotelling, 1933).
pub const HOTELLING_PCA_PAPER: CitationEntry = CitationEntry {
    key: "Hotelling1933pca",
    method: "Principal component analysis",
    short: "Hotelling H (1933), J. Educ. Psychol. 24(6):417-441",
    doi: "10.1037/h0071325",
    bibtex: "\
@article{Hotelling1933pca,
  title   = {Analysis of a complex of statistical variables into principal components},
  author  = {Hotelling, Harold},
  journal = {Journal of Educational Psychology},
  volume  = {24},
  number  = {6},
  pages   = {417--441},
  year    = {1933},
  doi     = {10.1037/h0071325},
  url     = {https://doi.org/10.1037/h0071325}
}",
};

/// All peer-reviewed references known to the `rsx` citation registry.
pub const ALL_CITATIONS: &[&CitationEntry] = &[
    &RSX_PAPER,
    &RADSEX_PAPER,
    &YATES_CHISQ_PAPER,
    &FISHER_EXACT_PAPER,
    &WOOLF_GTEST_PAPER,
    &DUNN_BONFERRONI_PAPER,
    &BENJAMINI_HOCHBERG_PAPER,
    &KASS_RAFTERY_BAYES_PAPER,
    &LI_MINIMAP2_PAPER,
    &HOTELLING_PCA_PAPER,
];

fn push_unique(entries: &mut Vec<&'static CitationEntry>, entry: &'static CitationEntry) {
    if !entries.iter().any(|existing| existing.key == entry.key) {
        entries.push(entry);
    }
}

fn push_test_citation(entries: &mut Vec<&'static CitationEntry>, method: TestMethod) {
    match method {
        TestMethod::ChiSquared => push_unique(entries, &YATES_CHISQ_PAPER),
        TestMethod::Fisher => push_unique(entries, &FISHER_EXACT_PAPER),
        TestMethod::GTest => push_unique(entries, &WOOLF_GTEST_PAPER),
    }
}

fn push_correction_citation(entries: &mut Vec<&'static CitationEntry>, method: CorrectionMethod) {
    match method {
        CorrectionMethod::Bonferroni => push_unique(entries, &DUNN_BONFERRONI_PAPER),
        CorrectionMethod::Fdr => push_unique(entries, &BENJAMINI_HOCHBERG_PAPER),
        CorrectionMethod::None => {}
    }
}

fn test_flag_name(method: TestMethod) -> &'static str {
    match method {
        TestMethod::ChiSquared => "chisq",
        TestMethod::Fisher => "fisher",
        TestMethod::GTest => "gtest",
    }
}

fn correction_flag_name(method: CorrectionMethod) -> &'static str {
    match method {
        CorrectionMethod::Bonferroni => "bonferroni",
        CorrectionMethod::Fdr => "fdr",
        CorrectionMethod::None => "none",
    }
}

/// Resolve the exact method citations for a [`CommandProfile`].
pub fn for_command_profile(profile: &CommandProfile) -> CitationSet {
    match profile {
        CommandProfile::Process(_) => for_methods("process", None, None, false),
        CommandProfile::Freq(_) => for_methods("freq", None, None, false),
        CommandProfile::Depth(_) => for_methods("depth", None, None, false),
        CommandProfile::Merge(_) => for_methods("merge", None, None, false),
        CommandProfile::Pca(_) => for_methods("pca", None, None, false),
        CommandProfile::Distrib(p) => {
            let test = TestMethod::parse_str(&p.test_method).unwrap_or_default();
            let corr = if p.disable_correction {
                CorrectionMethod::None
            } else {
                CorrectionMethod::parse_str(&p.correction).unwrap_or_default()
            };
            for_methods("distrib", Some(test), Some(corr), p.output_bayes)
        }
        CommandProfile::Signif(p) => {
            let test = TestMethod::parse_str(&p.test_method).unwrap_or_default();
            let corr = CorrectionMethod::parse_str(&p.correction).unwrap_or_default();
            for_methods("signif", Some(test), Some(corr), p.output_bayes)
        }
        CommandProfile::Triage(_) => for_methods(
            "triage",
            Some(TestMethod::ChiSquared),
            Some(CorrectionMethod::Bonferroni),
            true,
        ),
        CommandProfile::Map(p) => {
            let corr = if p.disable_correction {
                CorrectionMethod::None
            } else {
                CorrectionMethod::Bonferroni
            };
            for_methods("map", Some(TestMethod::ChiSquared), Some(corr), false)
        }
        CommandProfile::Subset(p) => {
            let corr = if p.disable_correction {
                CorrectionMethod::None
            } else {
                CorrectionMethod::Bonferroni
            };
            for_methods("subset", Some(TestMethod::ChiSquared), Some(corr), false)
        }
    }
}

/// Resolve citations from a command name and optional statistical method flags.
pub fn for_methods(
    command: &str,
    test_method: Option<TestMethod>,
    correction: Option<CorrectionMethod>,
    bayes: bool,
) -> CitationSet {
    let mut entries = Vec::new();
    push_unique(&mut entries, &RSX_PAPER);

    let cmd = command.to_ascii_lowercase();
    let is_radsex_workflow = matches!(
        cmd.as_str(),
        "process" | "distrib" | "signif" | "triage" | "freq" | "depth" | "map" | "subset"
    );
    if is_radsex_workflow {
        push_unique(&mut entries, &RADSEX_PAPER);
    }

    if let Some(test) = test_method {
        push_test_citation(&mut entries, test);
    }
    if let Some(corr) = correction {
        push_correction_citation(&mut entries, corr);
    }
    if bayes || cmd == "triage" {
        push_unique(&mut entries, &KASS_RAFTERY_BAYES_PAPER);
    }
    if cmd == "map" {
        push_unique(&mut entries, &LI_MINIMAP2_PAPER);
    }
    if cmd == "pca" {
        push_unique(&mut entries, &HOTELLING_PCA_PAPER);
    }

    let mut label = cmd;
    if let Some(test) = test_method {
        label.push_str(" --test ");
        label.push_str(test_flag_name(test));
    }
    if let Some(corr) = correction {
        label.push_str(" --correction ");
        label.push_str(correction_flag_name(corr));
    }
    if bayes {
        label.push_str(" --bayes");
    }

    CitationSet {
        run_label: label,
        entries,
    }
}

/// Return a [`CitationSet`] containing every reference in the registry.
pub fn all_citations_set() -> CitationSet {
    CitationSet {
        run_label: "all rsx methods".to_owned(),
        entries: ALL_CITATIONS.to_vec(),
    }
}

impl CitationSet {
    /// Format a compact terminal notice (LAMMPS / GROMACS / ORCA / GPAW style)
    /// suitable for `stderr`.
    pub fn format_notice(&self) -> String {
        let mut out = String::new();
        out.push_str("------------------------------------------------------------------------\n");
        out.push_str(&format!(
            "rsx citation notice (methods used: {})\n",
            self.run_label
        ));
        out.push_str("If these results are used in a publication, please cite:\n");
        for (idx, entry) in self.entries.iter().enumerate() {
            out.push_str(&format!(
                "  [{}] {}: {}, https://doi.org/{}\n",
                idx + 1,
                entry.method,
                entry.short,
                entry.doi
            ));
        }
        out.push_str(
            "BibTeX: run `rsx cite --format bibtex` or pass `--write-citations run.bib`.\n",
        );
        out.push_str("Suppress this notice with `--no-cite` or `RSX_NO_CITE=1`.\n");
        out.push_str("------------------------------------------------------------------------\n");
        out
    }

    /// Format a standalone `.bib` document for the resolved methods.
    pub fn format_bibtex(&self) -> String {
        let mut out = format!(
            "% Citations for rsx {} ({})\n% Generated automatically from the methods invoked in this run.\n\n",
            env!("CARGO_PKG_VERSION"),
            self.run_label
        );
        for (idx, entry) in self.entries.iter().enumerate() {
            if idx > 0 {
                out.push('\n');
            }
            out.push_str(&format!("% Method: {}\n", entry.method));
            out.push_str(entry.bibtex);
            out.push('\n');
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bayes_profile::{BayesFactorProfile, ModelProfile};
    use crate::run_profile::{
        DistribProfile, MapProfile, MergeProfile, PcaProfile, SignifProfile, TriageProfile,
    };

    fn sample_model() -> ModelProfile {
        ModelProfile {
            linkage_prior: 0.01,
            linked_prevalence: 0.9,
            null_prevalence: 0.5,
            group1_linked_weight: 0.5,
            posterior: None,
            bayes_factor: BayesFactorProfile::uniform_v1(),
        }
    }

    #[test]
    fn signif_fisher_fdr_bayes_collects_exact_methods() {
        let profile = CommandProfile::Signif(SignifProfile {
            markers_table: "m.tsv".into(),
            popmap: "p.tsv".into(),
            output_file: "o.tsv".into(),
            min_depth: 1,
            groups: None,
            signif_threshold: 0.05,
            correction: "fdr".into(),
            test_method: "fisher".into(),
            backend: "cpu".into(),
            output_fasta: false,
            output_bayes: true,
            bayes_model: sample_model(),
        });
        let set = for_command_profile(&profile);
        let keys: Vec<&str> = set.entries.iter().map(|e| e.key).collect();
        assert_eq!(
            keys,
            vec![
                RSX_PAPER.key,
                RADSEX_PAPER.key,
                FISHER_EXACT_PAPER.key,
                BENJAMINI_HOCHBERG_PAPER.key,
                KASS_RAFTERY_BAYES_PAPER.key,
            ]
        );
        let notice = set.format_notice();
        assert!(notice.contains("Fisher's exact test"));
        assert!(notice.contains("Benjamini-Hochberg FDR"));
        assert!(notice.contains("Bayes factors"));
        assert!(!notice.contains("minimap2"));
    }

    #[test]
    fn distrib_gtest_no_correction_omits_bonferroni() {
        let profile = CommandProfile::Distrib(DistribProfile {
            markers_table: "m.tsv".into(),
            popmap: "p.tsv".into(),
            output_file: "o.tsv".into(),
            min_depth: 1,
            groups: None,
            signif_threshold: 0.05,
            disable_correction: true,
            correction: "bonferroni".into(),
            test_method: "gtest".into(),
            output_bayes: false,
            bayes_model: sample_model(),
        });
        let set = for_command_profile(&profile);
        let keys: Vec<&str> = set.entries.iter().map(|e| e.key).collect();
        assert_eq!(
            keys,
            vec![RSX_PAPER.key, RADSEX_PAPER.key, WOOLF_GTEST_PAPER.key]
        );
    }

    #[test]
    fn map_cites_minimap2_and_yates_and_bonferroni() {
        let profile = CommandProfile::Map(MapProfile {
            markers_file: "m.tsv".into(),
            output_file: "o.tsv".into(),
            popmap: "p.tsv".into(),
            genome_file: "g.fa".into(),
            min_depth: 1,
            groups: None,
            min_quality: 20,
            min_frequency: 0.1,
            signif_threshold: 0.05,
            disable_correction: false,
        });
        let set = for_command_profile(&profile);
        let keys: Vec<&str> = set.entries.iter().map(|e| e.key).collect();
        assert!(keys.contains(&LI_MINIMAP2_PAPER.key));
        assert!(keys.contains(&YATES_CHISQ_PAPER.key));
        assert!(keys.contains(&DUNN_BONFERRONI_PAPER.key));
    }

    #[test]
    fn triage_always_cites_bayes_factors() {
        let profile = CommandProfile::Triage(TriageProfile {
            markers_table: "m.tsv".into(),
            popmap: "p.tsv".into(),
            output_file: "o.tsv".into(),
            min_depth: 1,
            groups: None,
            signif_threshold: 0.05,
            posterior_threshold: 0.9,
            bayes_factor_threshold: 10.0,
            bayes_model: sample_model(),
        });
        let set = for_command_profile(&profile);
        let keys: Vec<&str> = set.entries.iter().map(|e| e.key).collect();
        assert!(keys.contains(&KASS_RAFTERY_BAYES_PAPER.key));
        assert!(keys.contains(&YATES_CHISQ_PAPER.key));
        assert!(keys.contains(&DUNN_BONFERRONI_PAPER.key));
    }

    #[test]
    fn pca_and_merge_do_not_cite_unrelated_tests() {
        let pca = for_command_profile(&CommandProfile::Pca(PcaProfile {
            markers_table: "m.tsv".into(),
            output_dir: "out".into(),
            min_depth: 1,
            components: None,
        }));
        let pca_keys: Vec<&str> = pca.entries.iter().map(|e| e.key).collect();
        assert_eq!(pca_keys, vec![RSX_PAPER.key, HOTELLING_PCA_PAPER.key]);

        let merge = for_command_profile(&CommandProfile::Merge(MergeProfile {
            input_files: vec!["a.tsv".into()],
            output_file: "o.tsv".into(),
            buffer_size: 1000,
            output_parquet: false,
        }));
        let merge_keys: Vec<&str> = merge.entries.iter().map(|e| e.key).collect();
        assert_eq!(merge_keys, vec![RSX_PAPER.key]);
    }

    #[test]
    fn bibtex_output_contains_all_keys() {
        let all = all_citations_set();
        let bib = all.format_bibtex();
        for entry in ALL_CITATIONS {
            assert!(bib.contains(entry.key), "missing key {}", entry.key);
            assert!(bib.contains(entry.doi), "missing doi {}", entry.doi);
        }
    }
}
