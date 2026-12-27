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
    short: "Yates F (1934), J. R. Stat. Soc. Ser. B 1(2):217-235",
    doi: "10.2307/2983604",
    bibtex: "\
@article{Yates1934chisq,
  title   = {Contingency tables involving small numbers and the $\\chi^2$ test},
  author  = {Yates, Frank},
  journal = {Journal of the Royal Statistical Society Series B: Statistical Methodology},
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
    short: "Benjamini Y & Hochberg Y (1995), J. R. Stat. Soc. Ser. B 57(1):289-300",
    doi: "10.1111/j.2517-6161.1995.tb02031.x",
    bibtex: "\
@article{Benjamini1995fdr,
  title   = {Controlling the false discovery rate: a practical and powerful approach to multiple testing},
  author  = {Benjamini, Yoav and Hochberg, Yosef},
  journal = {Journal of the Royal Statistical Society Series B: Statistical Methodology},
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

/// Broken-stick PCA dimensionality diagnostics (Jackson, 1993).
pub const JACKSON_BROKEN_STICK_PAPER: CitationEntry = CitationEntry {
    key: "Jackson1993brokenstick",
    method: "Broken-stick PCA dimensionality diagnostics",
    short: "Jackson DA (1993), Ecology 74(8):2204-2214",
    doi: "10.2307/1939574",
    bibtex: "\
@article{Jackson1993brokenstick,
  title   = {Stopping Rules in Principal Components Analysis: A Comparison of Heuristical and Statistical Approaches},
  author  = {Jackson, Donald A.},
  journal = {Ecology},
  volume  = {74},
  number  = {8},
  pages   = {2204--2214},
  year    = {1993},
  doi     = {10.2307/1939574},
  url     = {https://doi.org/10.2307/1939574}
}",
};

/// Welch unequal-variance two-sample t-test (Welch, 1947).
pub const WELCH_TTEST_PAPER: CitationEntry = CitationEntry {
    key: "Welch1947ttest",
    method: "Welch two-sample t-test",
    short: "Welch BL (1947), Biometrika 34(1-2):28-35",
    doi: "10.1093/biomet/34.1-2.28",
    bibtex: "\
@article{Welch1947ttest,
  title   = {The Generalization of 'Student's' Problem When Several Different Population Variances Are Involved},
  author  = {Welch, B. L.},
  journal = {Biometrika},
  volume  = {34},
  number  = {1-2},
  pages   = {28--35},
  year    = {1947},
  doi     = {10.1093/biomet/34.1-2.28},
  url     = {https://doi.org/10.1093/biomet/34.1-2.28}
}",
};

/// Mann-Whitney U rank-sum test (Mann & Whitney, 1947).
pub const MANN_WHITNEY_PAPER: CitationEntry = CitationEntry {
    key: "Mann1947whitney",
    method: "Mann-Whitney U test",
    short: "Mann HB & Whitney DR (1947), Ann. Math. Stat. 18(1):50-60",
    doi: "10.1214/aoms/1177730491",
    bibtex: "\
@article{Mann1947whitney,
  title   = {On a Test of Whether one of Two Random Variables is Stochastically Larger than the Other},
  author  = {Mann, H. B. and Whitney, D. R.},
  journal = {The Annals of Mathematical Statistics},
  volume  = {18},
  number  = {1},
  pages   = {50--60},
  year    = {1947},
  doi     = {10.1214/aoms/1177730491},
  url     = {https://doi.org/10.1214/aoms/1177730491}
}",
};

/// Cochran stratified contingency test (Cochran, 1954).
pub const COCHRAN_1954_PAPER: CitationEntry = CitationEntry {
    key: "Cochran1954cmh",
    method: "Cochran stratified contingency test",
    short: "Cochran WG (1954), Biometrics 10(4):417-451",
    doi: "10.2307/3001616",
    bibtex: "\
@article{Cochran1954cmh,
  title   = {Some Methods for Strengthening the Common $\\chi^2$ Tests},
  author  = {Cochran, William G.},
  journal = {Biometrics},
  volume  = {10},
  number  = {4},
  pages   = {417--451},
  year    = {1954},
  doi     = {10.2307/3001616},
  url     = {https://doi.org/10.2307/3001616}
}",
};

/// Mantel-Haenszel stratified test and common odds ratio (Mantel & Haenszel, 1959).
pub const MANTEL_HAENSZEL_PAPER: CitationEntry = CitationEntry {
    key: "Mantel1959haenszel",
    method: "Mantel-Haenszel stratified test & common odds ratio",
    short: "Mantel N & Haenszel W (1959), JNCI 22(4):719-748",
    doi: "10.1093/jnci/22.4.719",
    bibtex: "\
@article{Mantel1959haenszel,
  title   = {Statistical Aspects of the Analysis of Data From Retrospective Studies of Disease},
  author  = {Mantel, Nathan and Haenszel, William},
  journal = {JNCI: Journal of the National Cancer Institute},
  volume  = {22},
  number  = {4},
  pages   = {719--748},
  year    = {1959},
  doi     = {10.1093/jnci/22.4.719},
  url     = {https://doi.org/10.1093/jnci/22.4.719}
}",
};

/// Breslow-Day / Tarone odds-ratio homogeneity test (Tarone, 1985).
pub const TARONE_HETEROGENEITY_PAPER: CitationEntry = CitationEntry {
    key: "Tarone1985heterogeneity",
    method: "Breslow-Day / Tarone odds-ratio homogeneity test",
    short: "Tarone RE (1985), Biometrika 72(1):91-95",
    doi: "10.1093/biomet/72.1.91",
    bibtex: "\
@article{Tarone1985heterogeneity,
  title   = {On heterogeneity tests based on efficient scores},
  author  = {Tarone, Robert E.},
  journal = {Biometrika},
  volume  = {72},
  number  = {1},
  pages   = {91--95},
  year    = {1985},
  doi     = {10.1093/biomet/72.1.91},
  url     = {https://doi.org/10.1093/biomet/72.1.91}
}",
};

/// Rao efficient score test (Rao, 1948).
pub const RAO_SCORE_PAPER: CitationEntry = CitationEntry {
    key: "Rao1948score",
    method: "Rao efficient score test",
    short: "Rao CR (1948), Math. Proc. Camb. Philos. Soc. 44(1):50-57",
    doi: "10.1017/S0305004100023987",
    bibtex: "\
@article{Rao1948score,
  title   = {Large sample tests of statistical hypotheses concerning several parameters with applications to problems of estimation},
  author  = {Radhakrishna Rao, C.},
  journal = {Mathematical Proceedings of the Cambridge Philosophical Society},
  volume  = {44},
  number  = {1},
  pages   = {50--57},
  year    = {1948},
  doi     = {10.1017/S0305004100023987},
  url     = {https://doi.org/10.1017/S0305004100023987}
}",
};

/// PCA stratification correction for association studies (Price et al., 2006).
pub const PRICE_PCA_GWAS_PAPER: CitationEntry = CitationEntry {
    key: "Price2006eigenstrat",
    method: "PCA stratification adjustment for association testing",
    short: "Price AL et al. (2006), Nat. Genet. 38(8):904-909",
    doi: "10.1038/ng1847",
    bibtex: "\
@article{Price2006eigenstrat,
  title   = {Principal components analysis corrects for stratification in genome-wide association studies},
  author  = {Price, Alkes L. and Patterson, Nick J. and Plenge, Robert M. and Weinblatt, Michael E. and Shadick, Nancy A. and Reich, David},
  journal = {Nature Genetics},
  volume  = {38},
  number  = {8},
  pages   = {904--909},
  year    = {2006},
  doi     = {10.1038/ng1847},
  url     = {https://doi.org/10.1038/ng1847}
}",
};

/// Expectation-Maximization algorithm (Dempster, Laird & Rubin, 1977).
pub const DEMPSTER_EM_PAPER: CitationEntry = CitationEntry {
    key: "Dempster1977em",
    method: "Expectation-Maximization (EM) algorithm",
    short: "Dempster AP, Laird NM & Rubin DB (1977), J. R. Stat. Soc. Ser. B 39(1):1-22",
    doi: "10.1111/j.2517-6161.1977.tb01600.x",
    bibtex: "\
@article{Dempster1977em,
  title   = {Maximum Likelihood from Incomplete Data Via the {EM} Algorithm},
  author  = {Dempster, A. P. and Laird, N. M. and Rubin, D. B.},
  journal = {Journal of the Royal Statistical Society Series B: Statistical Methodology},
  volume  = {39},
  number  = {1},
  pages   = {1--22},
  year    = {1977},
  doi     = {10.1111/j.2517-6161.1977.tb01600.x},
  url     = {https://doi.org/10.1111/j.2517-6161.1977.tb01600.x}
}",
};

/// Aggregated Cauchy Association Test / ACAT (Liu & Xie, 2020).
pub const LIU_XIE_ACAT_PAPER: CitationEntry = CitationEntry {
    key: "Liu2020acat",
    method: "Cauchy Combination Test (ACAT)",
    short: "Liu Y & Xie J (2020), J. Am. Stat. Assoc. 115(529):393-402",
    doi: "10.1080/01621459.2018.1554485",
    bibtex: "\
@article{Liu2020acat,
  title   = {Cauchy Combination Test: A Powerful Test With Analytic p-Value Calculation Under Arbitrary Dependency Structures},
  author  = {Liu, Yaowu and Xie, Jun},
  journal = {Journal of the American Statistical Association},
  volume  = {115},
  number  = {529},
  pages   = {393--402},
  year    = {2020},
  doi     = {10.1080/01621459.2018.1554485},
  url     = {https://doi.org/10.1080/01621459.2018.1554485}
}",
};

/// Likelihood-ratio association test that sums over an unobserved copy number (Barnes et al., 2008).
pub const BARNES_CNV_PAPER: CitationEntry = CitationEntry {
    key: "Barnes2008cnv",
    method: "Association test over an unobserved copy number",
    short: "Barnes C et al. (2008), Nat. Genet. 40(10):1245-1252",
    doi: "10.1038/ng.206",
    bibtex: "\
@article{Barnes2008cnv,
  title   = {A robust statistical method for case-control association testing with copy number variation},
  author  = {Barnes, Chris and Plagnol, Vincent and Fitzgerald, Tomas and Redon, Richard and Marchini, Jonathan and Clayton, David and Hurles, Matthew E.},
  journal = {Nature Genetics},
  volume  = {40},
  number  = {10},
  pages   = {1245--1252},
  year    = {2008},
  doi     = {10.1038/ng.206},
  url     = {https://doi.org/10.1038/ng.206}
}",
};

/// Negative binomial model of read depth with learned library factors (Babadi et al., 2023).
pub const BABADI_GCNV_PAPER: CitationEntry = CitationEntry {
    key: "Babadi2023gcnv",
    method: "Negative binomial read depth with learned library factors",
    short: "Babadi M et al. (2023), Nat. Genet. 55(9):1589-1597",
    doi: "10.1038/s41588-023-01449-0",
    bibtex: "\
@article{Babadi2023gcnv,
  title   = {{GATK-gCNV} enables the discovery of rare copy number variants from exome sequencing data},
  author  = {Babadi, Mehrtash and Fu, Jack M. and Lee, Samuel K. and Smirnov, Andrey N. and Gauthier, Laura D. and Walker, Mark and Benjamin, David I. and Zhao, Xuefang and Karczewski, Konrad J. and Wong, Isaac and Collins, Ryan L. and Sanchis-Juan, Alba and Brand, Harrison and Banks, Eric and Talkowski, Michael E.},
  journal = {Nature Genetics},
  volume  = {55},
  number  = {9},
  pages   = {1589--1597},
  year    = {2023},
  doi     = {10.1038/s41588-023-01449-0},
  url     = {https://doi.org/10.1038/s41588-023-01449-0}
}",
};

/// Library factors learned from control features (Risso et al., 2014).
pub const RISSO_RUV_PAPER: CitationEntry = CitationEntry {
    key: "Risso2014ruv",
    method: "Library factors from control markers (RUV)",
    short: "Risso D et al. (2014), Nat. Biotechnol. 32(9):896-902",
    doi: "10.1038/nbt.2931",
    bibtex: "\
@article{Risso2014ruv,
  title   = {Normalization of {RNA-seq} data using factor analysis of control genes or samples},
  author  = {Risso, Davide and Ngai, John and Speed, Terence P. and Dudoit, Sandrine},
  journal = {Nature Biotechnology},
  volume  = {32},
  number  = {9},
  pages   = {896--902},
  year    = {2014},
  doi     = {10.1038/nbt.2931},
  url     = {https://doi.org/10.1038/nbt.2931}
}",
};

/// Sex-linked and autosomal segregation compared by posterior probability
/// (Käfer et al., 2021).
pub const KAFER_SDPOP_PAPER: CitationEntry = CitationEntry {
    key: "Kafer2021sdpop",
    method: "Posterior probability of sex-linked segregation types",
    short: "Käfer J et al. (2021), Genetics 218(2):iyab053",
    doi: "10.1093/genetics/iyab053",
    bibtex: "\
@article{Kafer2021sdpop,
  title   = {Detecting sex-linked genes using genotyped individuals sampled in natural populations},
  author  = {K{\\\"a}fer, Jos and Lartillot, Nicolas and Marais, Gabriel A. B. and Picard, Franck},
  journal = {Genetics},
  volume  = {218},
  number  = {2},
  pages   = {iyab053},
  year    = {2021},
  doi     = {10.1093/genetics/iyab053},
  url     = {https://doi.org/10.1093/genetics/iyab053}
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
    &JACKSON_BROKEN_STICK_PAPER,
    &WELCH_TTEST_PAPER,
    &MANN_WHITNEY_PAPER,
    &COCHRAN_1954_PAPER,
    &MANTEL_HAENSZEL_PAPER,
    &TARONE_HETEROGENEITY_PAPER,
    &RAO_SCORE_PAPER,
    &PRICE_PCA_GWAS_PAPER,
    &DEMPSTER_EM_PAPER,
    &LIU_XIE_ACAT_PAPER,
    &BARNES_CNV_PAPER,
    &BABADI_GCNV_PAPER,
    &RISSO_RUV_PAPER,
    &KAFER_SDPOP_PAPER,
];

/// Return `true` when universal Meerkat / `rsx` opt-out environment variables
/// suppress runtime citation notices (`RSX_NO_CITE`, `NO_CITE`, `RG_NO_CITE`).
pub fn citations_suppressed_by_env() -> bool {
    for var in ["RSX_NO_CITE", "NO_CITE", "RG_NO_CITE"] {
        if let Ok(val) = std::env::var(var)
            && matches!(
                val.trim().to_ascii_lowercase().as_str(),
                "1" | "true" | "yes" | "on"
            )
        {
            return true;
        }
    }
    false
}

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
        "process"
            | "distrib"
            | "signif"
            | "triage"
            | "freq"
            | "depth"
            | "map"
            | "subset"
            | "classify"
            | "discover"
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
    if bayes || matches!(cmd.as_str(), "triage" | "dosage" | "sexcheck" | "windows") {
        push_unique(&mut entries, &KASS_RAFTERY_BAYES_PAPER);
    }
    match cmd.as_str() {
        "map" => push_unique(&mut entries, &LI_MINIMAP2_PAPER),
        "pca" => {
            push_unique(&mut entries, &HOTELLING_PCA_PAPER);
            push_unique(&mut entries, &JACKSON_BROKEN_STICK_PAPER);
        }
        "dosage" => {
            push_unique(&mut entries, &WELCH_TTEST_PAPER);
            push_unique(&mut entries, &MANN_WHITNEY_PAPER);
            push_unique(&mut entries, &BENJAMINI_HOCHBERG_PAPER);
        }
        "carriage" => {
            push_unique(&mut entries, &BARNES_CNV_PAPER);
            push_unique(&mut entries, &BABADI_GCNV_PAPER);
            push_unique(&mut entries, &RISSO_RUV_PAPER);
            push_unique(&mut entries, &DEMPSTER_EM_PAPER);
            push_unique(&mut entries, &BENJAMINI_HOCHBERG_PAPER);
        }
        "cmh" => {
            push_unique(&mut entries, &COCHRAN_1954_PAPER);
            push_unique(&mut entries, &MANTEL_HAENSZEL_PAPER);
            push_unique(&mut entries, &TARONE_HETEROGENEITY_PAPER);
            push_unique(&mut entries, &BENJAMINI_HOCHBERG_PAPER);
        }
        "assoc" => {
            push_unique(&mut entries, &RAO_SCORE_PAPER);
            push_unique(&mut entries, &HOTELLING_PCA_PAPER);
            push_unique(&mut entries, &PRICE_PCA_GWAS_PAPER);
            push_unique(&mut entries, &BENJAMINI_HOCHBERG_PAPER);
        }
        "sexcheck" => {
            push_unique(&mut entries, &DEMPSTER_EM_PAPER);
        }
        "windows" => {
            push_unique(&mut entries, &LIU_XIE_ACAT_PAPER);
        }
        "alleles" => {
            push_unique(&mut entries, &FISHER_EXACT_PAPER);
            push_unique(&mut entries, &BENJAMINI_HOCHBERG_PAPER);
        }
        "classify" => push_unique(&mut entries, &KAFER_SDPOP_PAPER),
        _ => {}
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
        out.push_str("Suppress this notice with `--no-cite` or `RSX_NO_CITE=1` (`NO_CITE=1`).\n");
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
            output_differences: false,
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
        assert_eq!(
            pca_keys,
            vec![
                RSX_PAPER.key,
                HOTELLING_PCA_PAPER.key,
                JACKSON_BROKEN_STICK_PAPER.key,
            ]
        );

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

    #[test]
    fn novel_commands_resolve_exact_method_citations() {
        let dosage = for_methods("dosage", None, None, false);
        let dosage_keys: Vec<&str> = dosage.entries.iter().map(|e| e.key).collect();
        assert!(dosage_keys.contains(&WELCH_TTEST_PAPER.key));
        assert!(dosage_keys.contains(&MANN_WHITNEY_PAPER.key));
        assert!(dosage_keys.contains(&KASS_RAFTERY_BAYES_PAPER.key));
        assert!(dosage_keys.contains(&BENJAMINI_HOCHBERG_PAPER.key));

        let cmh = for_methods("cmh", None, None, false);
        let cmh_keys: Vec<&str> = cmh.entries.iter().map(|e| e.key).collect();
        assert!(cmh_keys.contains(&COCHRAN_1954_PAPER.key));
        assert!(cmh_keys.contains(&MANTEL_HAENSZEL_PAPER.key));
        assert!(cmh_keys.contains(&TARONE_HETEROGENEITY_PAPER.key));

        let carriage = for_methods("carriage", None, None, false);
        let carriage_keys: Vec<&str> = carriage.entries.iter().map(|e| e.key).collect();
        assert!(carriage_keys.contains(&BARNES_CNV_PAPER.key));
        assert!(carriage_keys.contains(&BABADI_GCNV_PAPER.key));
        assert!(carriage_keys.contains(&RISSO_RUV_PAPER.key));
        assert!(carriage_keys.contains(&DEMPSTER_EM_PAPER.key));
        assert!(carriage_keys.contains(&BENJAMINI_HOCHBERG_PAPER.key));

        let assoc = for_methods("assoc", None, None, false);
        let assoc_keys: Vec<&str> = assoc.entries.iter().map(|e| e.key).collect();
        assert!(assoc_keys.contains(&RAO_SCORE_PAPER.key));
        assert!(assoc_keys.contains(&PRICE_PCA_GWAS_PAPER.key));
        assert!(assoc_keys.contains(&HOTELLING_PCA_PAPER.key));

        let sexcheck = for_methods("sexcheck", None, None, false);
        let sx_keys: Vec<&str> = sexcheck.entries.iter().map(|e| e.key).collect();
        assert!(sx_keys.contains(&DEMPSTER_EM_PAPER.key));
        assert!(sx_keys.contains(&KASS_RAFTERY_BAYES_PAPER.key));

        let windows = for_methods("windows", None, None, false);
        let w_keys: Vec<&str> = windows.entries.iter().map(|e| e.key).collect();
        assert!(w_keys.contains(&LIU_XIE_ACAT_PAPER.key));
        assert!(w_keys.contains(&KASS_RAFTERY_BAYES_PAPER.key));

        let alleles = for_methods("alleles", None, None, false);
        let a_keys: Vec<&str> = alleles.entries.iter().map(|e| e.key).collect();
        assert!(a_keys.contains(&FISHER_EXACT_PAPER.key));
        assert!(a_keys.contains(&BENJAMINI_HOCHBERG_PAPER.key));

        let classify = for_methods(
            "classify",
            Some(TestMethod::GTest),
            Some(CorrectionMethod::None),
            false,
        );
        let c_keys: Vec<&str> = classify.entries.iter().map(|e| e.key).collect();
        assert_eq!(
            c_keys,
            [
                RSX_PAPER.key,
                RADSEX_PAPER.key,
                WOOLF_GTEST_PAPER.key,
                KAFER_SDPOP_PAPER.key
            ]
        );
    }
}
