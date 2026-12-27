// GPL-3.0-or-later
// Copyright 2024--present rsx-rs developers

//! `cmh` command: population-stratified Cochran–Mantel–Haenszel (CMH) and
//! Breslow–Day homogeneity test across multiple populations / lineages.
//!
//! Eliminates Simpson's-paradox false positives when sex ratios differ across
//! subpopulations, while detecting stratum-specific sex linkage (sex-chromosome
//! turnover between populations) via the Breslow–Day homogeneity test.
//!
//! Runs in `O(n_strata)` memory using `K` pairs of `GroupMask` bitsets (one
//! pair per stratum) and evaluates all markers in parallel via
//! `par_filter_map_presence` (zero depth/sequence parsing on filtered rows).

use crate::bitset::GroupMask;
use crate::markers_table::{MarkersTableStream, ParserConfig};
use crate::popmap::{GroupConfig, Popmap};
use crate::source::MarkerStream;
use crate::stats::{self, Cg};
use indexmap::IndexMap;
use std::collections::HashMap;
use std::io::{BufRead, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

/// Arguments for `cmh`.
#[derive(Clone, Debug)]
pub struct CmhParams {
    /// Path of the marker depth table.
    pub markers_table_path: String,
    /// Path of the population map (either 2-column `ind\tgroup` with
    /// `strata_file_path`, or 3-column `ind\tgroup\tstratum`).
    pub popmap_file_path: String,
    /// Optional separate 2-column TSV (`ind\tstratum`). It counts even when the
    /// popmap has a third column. When `None`, the 3rd column of
    /// `popmap_file_path` provides the stratum label.
    pub strata_file_path: Option<String>,
    /// Path of the TSV output file to write.
    pub output_file_path: String,
    /// Depth at or above which an individual counts as carrying a marker.
    pub min_depth: u16,
    /// BH FDR q-value threshold for calling significant CMH markers.
    pub q_threshold: f64,
    /// Breslow–Day p-value threshold for flagging heterogeneous effects across strata
    /// (default: [`HETEROGENEITY_THRESHOLD`](crate::defaults::cmh::HETEROGENEITY_THRESHOLD)).
    pub heterogeneity_threshold: f64,
    /// Apply Yates-style 0.5 continuity correction to the CMH numerator.
    pub continuity_correction: bool,
    /// When true, emit every tested marker; when false, emit only markers
    /// passing `q < q_threshold` or heterogeneous across strata.
    pub emit_all: bool,
    /// First group name. Empty means auto-resolve from popmap.
    pub group1: String,
    /// Second group name. Empty means auto-resolve from popmap.
    pub group2: String,
}

/// Load a popmap + stratum mapping from either a 3-column popmap or a popmap
/// paired with a separate `individual<TAB>stratum` file. The separate file
/// replaces the third column of the popmap, if there is one.
pub fn load_popmap_and_strata(
    popmap_path: &Path,
    strata_path: Option<&Path>,
) -> Result<(Popmap, HashMap<String, String>), Box<dyn std::error::Error>> {
    let separate = strata_path.map(load_strata_tsv).transpose()?;
    let (n_columns, expected) = match separate {
        Some(_) => (2, "2 columns 'individual<TAB>group'"),
        None => (
            3,
            "3 columns 'individual<TAB>group<TAB>stratum' or pass --strata <FILE>",
        ),
    };

    let file = std::fs::File::open(popmap_path)
        .map_err(|error| format!("cannot open popmap {}: {error}", popmap_path.display()))?;
    let reader = std::io::BufReader::new(file);
    let mut popmap = Popmap::default();
    let mut strata: HashMap<String, String> = HashMap::new();

    for (line_num, line) in reader.lines().enumerate() {
        let line = line?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < n_columns {
            return Err(format!(
                "popmap {} line {} has {} column(s); expected {expected}",
                popmap_path.display(),
                line_num + 1,
                fields.len()
            )
            .into());
        }
        let ind = fields[0].to_string();
        let grp = fields[1].to_string();
        if popmap.individual_groups.contains_key(&ind) {
            return Err(format!(
                "duplicate individual \"{ind}\" in popmap (line {})",
                line_num + 1
            )
            .into());
        }
        *popmap.group_counts.entry(grp.clone()).or_insert(0) += 1;
        popmap.individual_groups.insert(ind.clone(), grp);
        if separate.is_none() {
            if fields[2].trim().is_empty() {
                return Err(
                    format!("missing stratum for {ind} in {}", popmap_path.display()).into(),
                );
            }
            strata.insert(ind, fields[2].to_string());
        }
        popmap.n_individuals = popmap
            .n_individuals
            .checked_add(1)
            .ok_or("popmap exceeds 65535 individuals")?;
    }
    if popmap.n_individuals == 0 {
        return Err(format!("no individuals found in {}", popmap_path.display()).into());
    }
    Ok((popmap, separate.unwrap_or(strata)))
}

fn load_strata_tsv(path: &Path) -> Result<HashMap<String, String>, Box<dyn std::error::Error>> {
    let file = std::fs::File::open(path)
        .map_err(|error| format!("cannot open strata file {}: {error}", path.display()))?;
    let reader = std::io::BufReader::new(file);
    let mut strata = HashMap::new();
    for (line_num, line) in reader.lines().enumerate() {
        let line = line?;
        let line = line.trim_end_matches('\r');
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() < 2 {
            return Err(format!(
                "strata file {} line {}: expected 'individual<TAB>stratum'",
                path.display(),
                line_num + 1
            )
            .into());
        }
        if fields[1].trim().is_empty() {
            return Err(format!("missing stratum for {} in {}", fields[0], path.display()).into());
        }
        if strata
            .insert(fields[0].to_string(), fields[1].to_string())
            .is_some()
        {
            return Err(
                format!("duplicate stratum for {} in {}", fields[0], path.display()).into(),
            );
        }
    }
    Ok(strata)
}

#[derive(Clone)]
struct StratumMasks {
    mask_g1: GroupMask,
    mask_g2: GroupMask,
    total_g1: u32,
    total_g2: u32,
}

struct CmhRow {
    id: String,
    sequence: String,
    g1_present: u32,
    g2_present: u32,
    res: stats::CmhResult,
}

/// Run `cmh` from file paths in `params`.
pub fn run(params: &CmhParams) -> Result<(), Box<dyn std::error::Error>> {
    let (popmap, strata) = load_popmap_and_strata(
        Path::new(&params.popmap_file_path),
        params.strata_file_path.as_deref().map(Path::new),
    )?;
    let config = ParserConfig {
        store_sequence: true,
        store_depths: false,
        compute_groups: true,
        min_depth: params.min_depth,
    };
    let stream =
        MarkersTableStream::open(Path::new(&params.markers_table_path), Some(&popmap), config)?;
    run_with_source(&stream, &popmap, &strata, params)
}

/// Run `cmh` against an open marker stream.
pub fn run_with_source<S: MarkerStream>(
    source: &S,
    popmap: &Popmap,
    strata_map: &HashMap<String, String>,
    params: &CmhParams,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut groups = GroupConfig {
        group1: params.group1.clone(),
        group2: params.group2.clone(),
    };
    popmap.resolve_groups(&mut groups)?;
    popmap.check_compared_samples(&groups, &source.header().columns[2..])?;

    let n_ind = source.header().n_individuals;
    let cols = &source.header().columns;

    // Group individual indices by stratum label (preserving deterministic insertion order).
    let mut stratum_labels: IndexMap<String, (Vec<usize>, Vec<usize>)> = IndexMap::new();
    for i in 0..(n_ind as usize) {
        let ind_name = match cols.get(i + 2) {
            Some(name) => name.as_str(),
            None => continue,
        };
        let Some(grp) = popmap.get_group(ind_name) else {
            continue;
        };
        if grp != groups.group1 && grp != groups.group2 {
            continue;
        }
        let stratum = strata_map
            .get(ind_name)
            .filter(|s| !s.trim().is_empty())
            .ok_or_else(|| format!("cmh: missing stratum for {ind_name}"))?;
        let entry = stratum_labels
            .entry(stratum.clone())
            .or_insert_with(|| (Vec::new(), Vec::new()));
        if grp == groups.group1 {
            entry.0.push(i);
        } else if grp == groups.group2 {
            entry.1.push(i);
        }
    }

    let stratum_masks: Vec<StratumMasks> = stratum_labels
        .values()
        .filter(|(g1_cols, g2_cols)| !g1_cols.is_empty() && !g2_cols.is_empty())
        .map(|(g1_cols, g2_cols)| {
            let mask_g1 = GroupMask::from_indices(g1_cols, n_ind);
            let mask_g2 = GroupMask::from_indices(g2_cols, n_ind);
            StratumMasks {
                total_g1: mask_g1.count(),
                total_g2: mask_g2.count(),
                mask_g1,
                mask_g2,
            }
        })
        .collect();

    if stratum_masks.is_empty() {
        return Err("cmh: no stratum contains individuals from both compared groups".into());
    }

    let mask_g1_all = GroupMask::from_columns(source.groups(), &groups.group1, n_ind);
    let mask_g2_all = GroupMask::from_columns(source.groups(), &groups.group2, n_ind);
    let continuity = params.continuity_correction;
    let visible = AtomicU64::new(0);

    #[cfg(feature = "parallel")]
    let rows: Vec<CmhRow> = source.par_filter_map_presence(
        |presence, n_present| {
            if n_present == 0 {
                return None;
            }
            visible.fetch_add(1, Ordering::Relaxed);
            let mut counts: Vec<(u32, u32, u32, u32)> = Vec::with_capacity(stratum_masks.len());
            for sm in &stratum_masks {
                let a = presence.count_masked(&sm.mask_g1);
                let c = presence.count_masked(&sm.mask_g2);
                counts.push((a, c, sm.total_g1, sm.total_g2));
            }
            let res = stats::cochran_mantel_haenszel(&counts, continuity);
            if res.n_informative_strata == 0 {
                return None;
            }
            let g1 = presence.count_masked(&mask_g1_all);
            let g2 = presence.count_masked(&mask_g2_all);
            Some((g1, g2, res))
        },
        |(g1_present, g2_present, res), marker| CmhRow {
            id: marker.id.clone(),
            sequence: marker.sequence.clone(),
            g1_present,
            g2_present,
            res,
        },
    )?;

    #[cfg(not(feature = "parallel"))]
    let rows: Vec<CmhRow> = {
        let mut out = Vec::new();
        let mut counts = Vec::with_capacity(stratum_masks.len());
        source.for_each(|marker| {
            if marker.n_individuals == 0 {
                return;
            }
            visible.fetch_add(1, Ordering::Relaxed);
            counts.clear();
            for sm in &stratum_masks {
                let a = marker.presence.count_masked(&sm.mask_g1);
                let c = marker.presence.count_masked(&sm.mask_g2);
                counts.push((a, c, sm.total_g1, sm.total_g2));
            }
            let res = stats::cochran_mantel_haenszel(&counts, continuity);
            if res.n_informative_strata == 0 {
                return;
            }
            out.push(CmhRow {
                id: marker.id.clone(),
                sequence: marker.sequence.clone(),
                g1_present: marker.presence.count_masked(&mask_g1_all),
                g2_present: marker.presence.count_masked(&mask_g2_all),
                res,
            });
        })?;
        out
    };

    // A fixed marker has no within-stratum contrast. Include it and any
    // rows lost to an upstream filter in the correction at p = 1.
    let visible = visible.into_inner();
    let tested = source.n_tests(visible);
    let p_vals: Vec<f64> = rows.iter().map(|r| r.res.p_value).collect();
    let q_vals = stats::benjamini_hochberg_among(&p_vals, tested);

    let mut output = std::io::BufWriter::with_capacity(
        1 << 20,
        std::fs::File::create(&params.output_file_path)?,
    );
    writeln!(
        output,
        "#source:rsx-cmh;min_depth:{};n_strata:{};q_threshold:{};heterogeneity_threshold:{};continuity_correction:{};group1:{};group2:{};n_tested:{tested};n_visible:{visible};n_informative:{}",
        params.min_depth,
        stratum_masks.len(),
        Cg(params.q_threshold),
        Cg(params.heterogeneity_threshold),
        params.continuity_correction,
        groups.group1,
        groups.group2,
        rows.len()
    )?;
    writeln!(
        output,
        "id\tsequence\t{}_Present\t{}_Present\tInformative_Strata\tCMH_Chi2\tCMH_P\tCMH_Q\tCommon_OR\tBreslowDay_Stat\tBreslowDay_DF\tBreslowDay_P\tHeterogeneous",
        groups.group1, groups.group2
    )?;

    for (row, &q) in rows.iter().zip(q_vals.iter()) {
        let heterogeneous =
            row.res.breslow_day_df > 0 && row.res.breslow_day_p < params.heterogeneity_threshold;
        if !params.emit_all && q >= params.q_threshold && !heterogeneous {
            continue;
        }
        let or_str = if row.res.common_odds_ratio.is_infinite() {
            "Inf".to_string()
        } else {
            format!("{}", Cg(row.res.common_odds_ratio))
        };
        writeln!(
            output,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.id,
            row.sequence,
            row.g1_present,
            row.g2_present,
            row.res.n_informative_strata,
            Cg(row.res.chi2),
            Cg(row.res.p_value),
            Cg(q),
            or_str,
            Cg(row.res.breslow_day_stat),
            row.res.breslow_day_df,
            Cg(row.res.breslow_day_p),
            if heterogeneous { "True" } else { "False" }
        )?;
    }
    output.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_rows_and_filtered_rows_stay_in_the_correction() {
        let folder = tempfile::tempdir().unwrap();
        let path = |name: &str| folder.path().join(name).to_str().unwrap().to_owned();
        let mut table = String::from("id\tsequence");
        let mut popmap = String::new();
        for i in 0..11 {
            let sex = if i < 5 || i == 10 { "M" } else { "F" };
            let lake = if i == 10 { "south" } else { "north" };
            table.push_str(&format!("\tfish{i}"));
            popmap.push_str(&format!("fish{i}\t{sex}\t{lake}\n"));
        }
        table.push_str("\n1\tACGT\t9\t9\t9\t9\t9\t0\t0\t0\t0\t0\t0\n");
        table.push_str("2\tCTGA\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\n");
        for id in 3..7 {
            table.push_str(&format!("{id}\tTCAA\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t9\n"));
        }
        std::fs::write(path("popmap"), popmap).unwrap();
        let mut params = CmhParams {
            markers_table_path: path("markers"),
            popmap_file_path: path("popmap"),
            strata_file_path: None,
            output_file_path: path("out"),
            min_depth: 1,
            q_threshold: 0.05,
            heterogeneity_threshold: 0.01,
            continuity_correction: true,
            emit_all: true,
            group1: "M".into(),
            group2: "F".into(),
        };
        for (comment, n) in [("", 5), ("#source:rsx-subset;n_markers:8\n", 8)] {
            std::fs::write(path("markers"), format!("{comment}{table}")).unwrap();
            run(&params).unwrap();
            let result = std::fs::read_to_string(path("out")).unwrap();
            assert!(result.contains(&format!("n_tested:{n};n_visible:5;n_informative:1")));
            assert_eq!(result.lines().count(), 3);
            let fields: Vec<_> = result.lines().nth(2).unwrap().split('\t').collect();
            let expected = stats::chi2_sf(5.76, 1);
            assert_eq!(fields[6], Cg(expected).to_string());
            assert_eq!(fields[7], Cg(expected * f64::from(n)).to_string());
        }
        params.emit_all = false;
        run(&params).unwrap();
        assert_eq!(
            std::fs::read_to_string(path("out"))
                .unwrap()
                .lines()
                .count(),
            2
        );
        params.strata_file_path = Some(path("strata"));
        for (data, reason) in [
            ("fish0\tnorth\n", "missing stratum"),
            ("fish0\tnorth\nfish0\tsouth\n", "duplicate stratum"),
        ] {
            std::fs::write(path("strata"), data).unwrap();
            assert!(run(&params).unwrap_err().to_string().contains(reason));
        }
    }

    #[test]
    fn a_separate_file_replaces_the_third_column() {
        let folder = tempfile::tempdir().unwrap();
        let save = |name: &str, text: &str| {
            let path = folder.path().join(name);
            std::fs::write(&path, text).unwrap();
            path
        };
        let three = save("three.tsv", "#fish\tsex\tlake\na\tM\tnorth\nb\tF\tsouth\n");
        let two = save("two.tsv", "a\tM\nb\tF\n");
        let file = save("strata.tsv", "a\teast\nb\teast\n");
        let strata = |popmap: &Path, strata: Option<&Path>| {
            let (popmap, strata) = load_popmap_and_strata(popmap, strata).unwrap();
            assert_eq!((popmap.get_count("M"), popmap.get_count("F")), (1, 1));
            [strata["a"].clone(), strata["b"].clone()]
        };
        assert_eq!(strata(&three, None), ["north", "south"]);
        assert_eq!(strata(&three, Some(&file)), ["east", "east"]);
        assert_eq!(strata(&two, Some(&file)), ["east", "east"]);

        let error = |popmap: &Path, strata: Option<&Path>| {
            let error = load_popmap_and_strata(popmap, strata).unwrap_err();
            error.to_string()
        };
        assert!(error(&two, None).contains("line 1 has 2 column(s); expected 3 columns"));
        let one = save("one.tsv", "a\tM\nb\n");
        assert!(error(&one, Some(&file)).contains("line 2 has 1 column(s); expected 2 columns"));
        let nowhere = folder.path().join("nowhere.tsv");
        assert!(error(&two, Some(&nowhere)).contains("cannot open strata file"));
        assert!(error(&nowhere, Some(&file)).contains("cannot open popmap"));
    }

    #[test]
    fn cmh_rejects_confounded_marker_and_detects_shared_and_heterogeneous_markers() {
        let dir = tempfile::tempdir().unwrap();
        let table = dir.path().join("markers.tsv");
        let pop = dir.path().join("popmap_strata.tsv");
        let out = dir.path().join("cmh.tsv");

        // 40 samples across 2 populations:
        // PopA: 16 M + 4 F (sex-skewed!)
        // PopB: 4 M + 16 F (oppositely sex-skewed!)
        let mut pf = std::fs::File::create(&pop).unwrap();
        let mut samples = Vec::new();
        for i in 0..16 {
            let name = format!("a_m{i}");
            writeln!(pf, "{name}\tM\tPopA").unwrap();
            samples.push((name, true, "PopA"));
        }
        for i in 0..4 {
            let name = format!("a_f{i}");
            writeln!(pf, "{name}\tF\tPopA").unwrap();
            samples.push((name, false, "PopA"));
        }
        for i in 0..4 {
            let name = format!("b_m{i}");
            writeln!(pf, "{name}\tM\tPopB").unwrap();
            samples.push((name, true, "PopB"));
        }
        for i in 0..16 {
            let name = format!("b_f{i}");
            writeln!(pf, "{name}\tF\tPopB").unwrap();
            samples.push((name, false, "PopB"));
        }

        let mut tf = std::fs::File::create(&table).unwrap();
        writeln!(tf, "#Number of markers : 3").unwrap();
        write!(tf, "id\tsequence").unwrap();
        for (s, _, _) in &samples {
            write!(tf, "\t{s}").unwrap();
        }
        writeln!(tf).unwrap();

        // Marker 0: Pure population-structure marker (present in ALL PopA, absent in ALL PopB).
        write!(tf, "0\tAAAAAAAA").unwrap();
        for (_, _, p) in &samples {
            write!(tf, "\t{}", if *p == "PopA" { 10 } else { 0 }).unwrap();
        }
        writeln!(tf).unwrap();

        // Marker 1: True shared Y-linked marker (present in ALL males in both PopA and PopB).
        write!(tf, "1\tCCCCCCCC").unwrap();
        for (_, is_m, _) in &samples {
            write!(tf, "\t{}", if *is_m { 10 } else { 0 }).unwrap();
        }
        writeln!(tf).unwrap();

        // Marker 2: Sex-chromosome turnover (male-specific in PopA, female-specific in PopB!).
        write!(tf, "2\tGGGGGGGG").unwrap();
        for (_, is_m, p) in &samples {
            let present = (*p == "PopA" && *is_m) || (*p == "PopB" && !*is_m);
            write!(tf, "\t{}", if present { 10 } else { 0 }).unwrap();
        }
        writeln!(tf).unwrap();

        run(&CmhParams {
            markers_table_path: table.to_str().unwrap().to_string(),
            popmap_file_path: pop.to_str().unwrap().to_string(),
            strata_file_path: None,
            output_file_path: out.to_str().unwrap().to_string(),
            min_depth: 1,
            q_threshold: 0.05,
            heterogeneity_threshold: 0.01,
            continuity_correction: true,
            emit_all: true,
            group1: "M".to_string(),
            group2: "F".to_string(),
        })
        .expect("cmh must succeed");

        let body = std::fs::read_to_string(&out).unwrap();
        let rows: Vec<Vec<&str>> = body
            .lines()
            .filter(|l| !l.starts_with('#'))
            .skip(1)
            .map(|l| l.split('\t').collect())
            .collect();
        // Marker 0 has 0 variance inside PopA (all present) and PopB (all absent) -> 0 informative strata -> skipped!
        assert!(
            !rows.iter().any(|r| r[0] == "0"),
            "pure pop-fixed marker has zero within-stratum variance and must not be called:\n{body}"
        );
        let m1 = rows.iter().find(|r| r[0] == "1").expect("marker 1 present");
        let p1: f64 = m1[6].parse().unwrap();
        assert!(
            p1 < 1e-5,
            "true shared Y marker must be highly significant: p={p1}"
        );

        let m2 = rows.iter().find(|r| r[0] == "2").expect("marker 2 present");
        assert_eq!(
            m2[12], "True",
            "population-specific sex-linkage reversal must be flagged Heterogeneous=True:\n{body}"
        );
    }
}
