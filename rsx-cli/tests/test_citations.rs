// GPL-3.0-or-later

use std::fs;
use std::io::Read;
use std::process::Command;

fn rsx() -> Command {
    Command::new(env!("CARGO_BIN_EXE_rsx"))
}

fn write_panel(dir: &std::path::Path) -> (std::path::PathBuf, std::path::PathBuf) {
    let markers = dir.join("markers.tsv");
    let popmap = dir.join("popmap.tsv");
    fs::write(
        &markers,
        "#Number of markers : 3\n\
id\tsequence\tm1\tm2\tm3\tf1\tf2\tf3\n\
0\tACGTACGT\t10\t12\t11\t0\t0\t0\n\
1\tTGCATGCA\t5\t6\t4\t5\t6\t5\n\
2\tGGCCAATT\t0\t0\t0\t9\t8\t10\n",
    )
    .unwrap();
    fs::write(&popmap, "m1\tM\nm2\tM\nm3\tM\nf1\tF\nf2\tF\nf3\tF\n").unwrap();
    (markers, popmap)
}

#[test]
fn signif_emits_method_specific_citation_notice_on_stderr_and_writes_bib() {
    let dir = tempfile::tempdir().unwrap();
    let (markers, popmap) = write_panel(dir.path());
    let out = dir.path().join("signif.tsv");
    let bib = dir.path().join("run.bib");

    let output = rsx()
        .env_remove("RSX_NO_CITE")
        .args([
            "signif",
            "-t",
            markers.to_str().unwrap(),
            "-p",
            popmap.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
            "-G",
            "M,F",
            "--test",
            "fisher",
            "--correction",
            "fdr",
            "--bayes",
            "--write-citations",
            bib.to_str().unwrap(),
        ])
        .output()
        .unwrap();

    assert!(output.status.success(), "{:?}", output);
    assert!(
        output.stdout.is_empty(),
        "analysis stdout must remain clean: {}",
        String::from_utf8_lossy(&output.stdout)
    );

    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("rsx citation notice"), "{stderr}");
    assert!(stderr.contains("10.1186/s12859-026-06628-4"), "{stderr}");
    assert!(stderr.contains("10.1111/1755-0998.13360"), "{stderr}");
    assert!(stderr.contains("Fisher's exact test"), "{stderr}");
    assert!(stderr.contains("Benjamini-Hochberg FDR"), "{stderr}");
    assert!(stderr.contains("Bayes factors"), "{stderr}");
    assert!(!stderr.contains("minimap2"), "{stderr}");
    assert!(!stderr.contains("Yates"), "{stderr}");

    let bib_text = fs::read_to_string(&bib).unwrap();
    assert!(bib_text.contains("@article{goswamiRsxHighperformanceStreaming2026"));
    assert!(bib_text.contains("@article{Fisher1922exact"));
    assert!(bib_text.contains("@article{Benjamini1995fdr"));
    assert!(bib_text.contains("@article{Kass1995bayes"));
    assert!(!bib_text.contains("@article{Li2018minimap2"));
}

#[test]
fn no_cite_flag_and_env_var_suppress_notice() {
    let dir = tempfile::tempdir().unwrap();
    let (markers, _) = write_panel(dir.path());
    let out1 = dir.path().join("freq1.tsv");
    let out2 = dir.path().join("freq2.tsv");

    let with_flag = rsx()
        .env_remove("RSX_NO_CITE")
        .args([
            "--no-cite",
            "freq",
            "-t",
            markers.to_str().unwrap(),
            "-o",
            out1.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(with_flag.status.success());
    let stderr1 = String::from_utf8_lossy(&with_flag.stderr);
    assert!(!stderr1.contains("rsx citation notice"), "{stderr1}");

    let with_env = rsx()
        .env("RSX_NO_CITE", "1")
        .args([
            "freq",
            "-t",
            markers.to_str().unwrap(),
            "-o",
            out2.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(with_env.status.success());
    let stderr2 = String::from_utf8_lossy(&with_env.stderr);
    assert!(!stderr2.contains("rsx citation notice"), "{stderr2}");

    let out3 = dir.path().join("freq3.tsv");
    let with_universal_no_cite = rsx()
        .env_remove("RSX_NO_CITE")
        .env("NO_CITE", "1")
        .args([
            "freq",
            "-t",
            markers.to_str().unwrap(),
            "-o",
            out3.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(with_universal_no_cite.status.success());
    let stderr3 = String::from_utf8_lossy(&with_universal_no_cite.stderr);
    assert!(!stderr3.contains("rsx citation notice"), "{stderr3}");
}

#[test]
fn novel_subcommands_emit_method_specific_citations_and_bib() {
    let dir = tempfile::tempdir().unwrap();
    let (markers, popmap) = write_panel(dir.path());
    let out = dir.path().join("dosage.tsv");
    let bib = dir.path().join("dosage.bib");

    let output = rsx()
        .env_remove("RSX_NO_CITE")
        .env_remove("NO_CITE")
        .env_remove("RG_NO_CITE")
        .args([
            "dosage",
            "-t",
            markers.to_str().unwrap(),
            "-p",
            popmap.to_str().unwrap(),
            "-o",
            out.to_str().unwrap(),
            "-G",
            "M,F",
            "--all",
            "--write-citations",
            bib.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(output.status.success(), "{:?}", output);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("Welch two-sample t-test"), "{stderr}");
    assert!(stderr.contains("10.1093/biomet/34.1-2.28"), "{stderr}");

    let bib_text = fs::read_to_string(&bib).unwrap();
    assert!(bib_text.contains("@article{Welch1947ttest"));
    assert!(bib_text.contains("@article{Mann1947whitney"));
    assert!(bib_text.contains("@article{Benjamini1995fdr"));

    let windows_cite = rsx()
        .args(["cite", "--command", "windows", "--format", "bibtex"])
        .output()
        .unwrap();
    assert!(windows_cite.status.success());
    let w_stdout = String::from_utf8_lossy(&windows_cite.stdout);
    assert!(w_stdout.contains("@article{Liu2020acat"), "{w_stdout}");

    let classify_cite = rsx()
        .args(["cite", "--command", "classify", "--format", "bibtex"])
        .output()
        .unwrap();
    assert!(classify_cite.status.success());
    let c_stdout = String::from_utf8_lossy(&classify_cite.stdout);
    assert!(c_stdout.contains("@article{Kafer2021sdpop"), "{c_stdout}");
    assert!(c_stdout.contains("@article{Yates1934chisq"), "{c_stdout}");
}

#[test]
fn pca_cites_hotelling_and_repro_archive_embeds_citations_bib() {
    let dir = tempfile::tempdir().unwrap();
    let (markers, _) = write_panel(dir.path());
    let pca_dir = dir.path().join("pca_out");
    let archive = dir.path().join("repro.zip");

    let output = rsx()
        .env_remove("RSX_NO_CITE")
        .args([
            "--reproducibility-archive",
            archive.to_str().unwrap(),
            "pca",
            "-t",
            markers.to_str().unwrap(),
            "-o",
            pca_dir.to_str().unwrap(),
        ])
        .output()
        .unwrap();

    assert!(output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("Principal component analysis"), "{stderr}");
    assert!(stderr.contains("10.1037/h0071325"), "{stderr}");
    assert!(!stderr.contains("Fisher"), "{stderr}");

    let mut zip = zip::ZipArchive::new(fs::File::open(&archive).unwrap()).unwrap();
    let mut bib = String::new();
    zip.by_name("citations.bib")
        .expect("reproducibility archive contains citations.bib")
        .read_to_string(&mut bib)
        .unwrap();
    assert!(bib.contains("@article{goswamiRsxHighperformanceStreaming2026"));
    assert!(bib.contains("@article{Hotelling1933pca"));
    assert!(!bib.contains("@article{Feron2021radsex"));
}

#[test]
fn cite_subcommand_outputs_bibtex_and_text() {
    let bib_out = rsx()
        .args([
            "cite",
            "--command",
            "signif",
            "--test",
            "gtest",
            "--correction",
            "fdr",
            "--format",
            "bibtex",
        ])
        .output()
        .unwrap();
    assert!(bib_out.status.success());
    let stdout = String::from_utf8_lossy(&bib_out.stdout);
    assert!(stdout.contains("@article{Woolf1957gtest"), "{stdout}");
    assert!(stdout.contains("@article{Benjamini1995fdr"), "{stdout}");
    assert!(!stdout.contains("@article{Yates1934chisq"), "{stdout}");

    let all_out = rsx()
        .args(["cite", "--all", "--format", "bibtex"])
        .output()
        .unwrap();
    assert!(all_out.status.success());
    let all_stdout = String::from_utf8_lossy(&all_out.stdout);
    assert!(
        all_stdout.contains("@article{Li2018minimap2"),
        "{all_stdout}"
    );
    assert!(
        all_stdout.contains("@article{Hotelling1933pca"),
        "{all_stdout}"
    );
    assert!(
        all_stdout.contains("@article{Kass1995bayes"),
        "{all_stdout}"
    );
}

#[test]
fn failed_command_does_not_print_citation_notice() {
    let dir = tempfile::tempdir().unwrap();
    let output = rsx()
        .env_remove("RSX_NO_CITE")
        .args([
            "freq",
            "-t",
            dir.path().join("missing.tsv").to_str().unwrap(),
            "-o",
            dir.path().join("out.tsv").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("error:"), "{stderr}");
    assert!(!stderr.contains("rsx citation notice"), "{stderr}");
}
