mod common;
mod help;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use common::{mixed, sequence, with_other_base};
use serde_json::{Map, Value, json};

fn rsx_bin() -> &'static str {
    env!("CARGO_BIN_EXE_rsx")
}

fn send_mcp_requests(requests: &[Value]) -> Vec<Value> {
    let mut child = Command::new(rsx_bin())
        .arg("mcp")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn rsx mcp");

    {
        let stdin = child.stdin.as_mut().expect("stdin");
        for req in requests {
            let line = serde_json::to_string(req).expect("serialize request");
            writeln!(stdin, "{line}").expect("write request");
        }
    }

    let output = child.wait_with_output().expect("wait rsx mcp");
    assert!(
        output.status.success(),
        "rsx mcp exited with {:?}, stderr: {}",
        output.status,
        String::from_utf8_lossy(&output.stderr)
    );

    let stdout = String::from_utf8(output.stdout).expect("utf8 stdout");
    stdout
        .lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| serde_json::from_str::<Value>(l).expect("valid json-rpc line"))
        .collect()
}

fn small_fixture_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .parent()
        .unwrap()
        .join("benchmarks/data/small")
}

#[test]
fn mcp_handshake_lists_tools_resources_and_prompts() {
    let responses = send_mcp_requests(&[
        json!({
            "jsonrpc": "2.0",
            "id": 1,
            "method": "initialize",
            "params": {
                "protocolVersion": "2025-11-25",
                "capabilities": {},
                "clientInfo": { "name": "rsx-test", "version": "0.1" }
            }
        }),
        // Notification (no id) must not produce a response.
        json!({
            "jsonrpc": "2.0",
            "method": "notifications/initialized"
        }),
        json!({ "jsonrpc": "2.0", "id": 2, "method": "ping" }),
        json!({ "jsonrpc": "2.0", "id": 3, "method": "tools/list" }),
        json!({ "jsonrpc": "2.0", "id": 4, "method": "resources/list" }),
        json!({ "jsonrpc": "2.0", "id": 5, "method": "prompts/list" }),
    ]);

    assert_eq!(responses.len(), 5);
    assert_eq!(responses[0]["id"], 1);
    assert_eq!(responses[0]["result"]["protocolVersion"], "2025-11-25");
    assert_eq!(responses[0]["result"]["serverInfo"]["name"], "rsx");

    assert_eq!(responses[1]["id"], 2);
    assert_eq!(responses[1]["result"], json!({}));

    let tools = responses[2]["result"]["tools"].as_array().unwrap();
    assert!(tools.len() >= 18);
    assert!(tools.iter().any(|t| t["name"] == "rsx_version"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_triage"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_pca"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_dosage"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_cmh"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_carriage"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_assoc"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_sexcheck"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_windows"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_alleles"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_classify"));
    assert!(tools.iter().any(|t| t["name"] == "rsx_run_discover"));

    let resources = responses[3]["result"]["resources"].as_array().unwrap();
    assert!(resources.iter().any(|r| r["uri"] == "rsx://docs/eessi-hpc"));

    let prompts = responses[4]["result"]["prompts"].as_array().unwrap();
    assert!(
        prompts
            .iter()
            .any(|p| p["name"] == "radsex-sex-determination-workflow")
    );
}

#[test]
fn mcp_reads_resources_prompts_and_runs_small_panel_analysis() {
    let tmp = std::env::temp_dir().join(format!("rsx-mcp-test-{}", std::process::id()));
    let _ = fs::remove_dir_all(&tmp);
    fs::create_dir_all(&tmp).unwrap();

    let fixture = small_fixture_dir();
    let reads_dir = fixture.join("reads");
    let popmap = fixture.join("popmap.tsv");
    let markers = tmp.join("markers.tsv");
    let freq_out = tmp.join("freq.tsv");
    let depth_out = tmp.join("depth.tsv");
    let triage_out = tmp.join("triage.tsv");
    let pca_dir = tmp.join("pca");

    // Generate markers.tsv once using the CLI binary.
    let status = Command::new(rsx_bin())
        .args([
            "process",
            "-i",
            reads_dir.to_str().unwrap(),
            "-o",
            markers.to_str().unwrap(),
            "-T",
            "2",
            "-d",
            "5",
        ])
        .status()
        .expect("run rsx process");
    assert!(status.success());

    let responses = send_mcp_requests(&[
        json!({
            "jsonrpc": "2.0",
            "id": 10,
            "method": "tools/call",
            "params": { "name": "rsx_version", "arguments": {} }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 11,
            "method": "tools/call",
            "params": {
                "name": "rsx_inspect_popmap",
                "arguments": { "popmap": popmap.to_str().unwrap() }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 12,
            "method": "tools/call",
            "params": {
                "name": "rsx_inspect_markers_header",
                "arguments": { "markers_table": markers.to_str().unwrap() }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 13,
            "method": "tools/call",
            "params": {
                "name": "rsx_run_freq",
                "arguments": {
                    "markers_table": markers.to_str().unwrap(),
                    "output_file": freq_out.to_str().unwrap(),
                    "min_depth": 5
                }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 14,
            "method": "tools/call",
            "params": {
                "name": "rsx_run_depth",
                "arguments": {
                    "markers_table": markers.to_str().unwrap(),
                    "popmap": popmap.to_str().unwrap(),
                    "output_file": depth_out.to_str().unwrap()
                }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 15,
            "method": "tools/call",
            "params": {
                "name": "rsx_run_triage",
                "arguments": {
                    "markers_table": markers.to_str().unwrap(),
                    "popmap": popmap.to_str().unwrap(),
                    "output_file": triage_out.to_str().unwrap(),
                    "min_depth": 5,
                    "groups": ["M", "F"]
                }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 16,
            "method": "tools/call",
            "params": {
                "name": "rsx_run_pca",
                "arguments": {
                    "markers_table": markers.to_str().unwrap(),
                    "output_dir": pca_dir.to_str().unwrap(),
                    "min_depth": 5,
                    "components": 2
                }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 17,
            "method": "resources/read",
            "params": { "uri": "rsx://docs/eessi-hpc" }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 18,
            "method": "prompts/get",
            "params": {
                "name": "radsex-sex-determination-workflow",
                "arguments": { "groups": "M,F" }
            }
        }),
        json!({
            "jsonrpc": "2.0",
            "id": 19,
            "method": "tools/call",
            "params": {
                "name": "rsx_inspect_popmap",
                "arguments": { "popmap": "/nonexistent/popmap.tsv" }
            }
        }),
    ]);

    assert_eq!(responses.len(), 10);

    // rsx_version
    assert_eq!(responses[0]["result"]["isError"], false);
    assert!(
        responses[0]["result"]["content"][0]["text"]
            .as_str()
            .unwrap()
            .contains("10.1186/s12859-026-06628-4")
    );

    // rsx_inspect_popmap
    let pop_text = responses[1]["result"]["content"][0]["text"]
        .as_str()
        .unwrap();
    let pop_json: Value = serde_json::from_str(pop_text).unwrap();
    assert_eq!(pop_json["n_individuals"], 10);
    assert_eq!(pop_json["group_counts"]["M"], 5);
    assert_eq!(pop_json["group_counts"]["F"], 5);

    // rsx_inspect_markers_header
    let hdr_text = responses[2]["result"]["content"][0]["text"]
        .as_str()
        .unwrap();
    let hdr_json: Value = serde_json::from_str(hdr_text).unwrap();
    assert_eq!(hdr_json["n_individuals"], 10);
    assert_eq!(hdr_json["header_marker_count"], 469);

    // freq, depth, triage, pca all succeeded
    assert_eq!(responses[3]["result"]["isError"], false);
    assert_eq!(responses[4]["result"]["isError"], false);
    assert_eq!(responses[5]["result"]["isError"], false);
    assert!(
        responses[5]["result"]["content"][0]["text"]
            .as_str()
            .unwrap()
            .contains("bayes_factor_only")
    );
    assert_eq!(responses[6]["result"]["isError"], false);
    assert!(
        responses[6]["result"]["content"][0]["text"]
            .as_str()
            .unwrap()
            .contains("PC1:")
    );

    // resource read & prompt get
    assert!(
        responses[7]["result"]["contents"][0]["text"]
            .as_str()
            .unwrap()
            .contains("EESSI 2026.06")
    );
    assert!(
        responses[8]["result"]["messages"][0]["content"]["text"]
            .as_str()
            .unwrap()
            .contains("rsx_run_triage")
    );

    // missing file returns MCP tool-level isError: true
    assert_eq!(responses[9]["result"]["isError"], true);

    let _ = fs::remove_dir_all(&tmp);
}

#[test]
fn mcp_classify_has_the_defaults_of_the_command_line() {
    let folder = tempfile::tempdir().unwrap();
    let (markers, popmap) = common::write_kinds_panel(folder.path());
    let checked = common::write_checked_sexes(folder.path());
    let output = |name: &str| folder.path().join(name);
    let run = |name: &str, more: &[&str]| {
        let status = Command::new(rsx_bin())
            .args(["classify", "-t", markers.to_str().unwrap()])
            .args(["-p", popmap.to_str().unwrap()])
            .args(["-o", output(name).to_str().unwrap()])
            .args(more)
            .status()
            .expect("run rsx classify");
        assert!(status.success());
    };
    run("reported.cli", &[]);
    run("checked.cli", &["--sexcheck", checked.to_str().unwrap()]);

    let call = |id: u32, name: &str, more: Value| {
        let mut arguments = json!({
            "markers_table": markers.to_str().unwrap(),
            "popmap": popmap.to_str().unwrap(),
            "output_file": output(name).to_str().unwrap()
        });
        let more = more.as_object().unwrap().clone();
        arguments.as_object_mut().unwrap().extend(more);
        json!({
            "jsonrpc": "2.0",
            "id": id,
            "method": "tools/call",
            "params": { "name": "rsx_run_classify", "arguments": arguments }
        })
    };
    let responses = send_mcp_requests(&[
        call(20, "reported.mcp", json!({})),
        call(21, "refused", json!({ "correction": "fdr" })),
        call(22, "refused", json!({ "max_gap": 4_294_967_296_u64 })),
        call(
            23,
            "checked.mcp",
            json!({ "sexcheck": checked.to_str().unwrap() }),
        ),
    ]);
    let text = |at: usize| {
        let content = &responses[at]["result"]["content"][0];
        content["text"].as_str().unwrap().to_string()
    };
    assert_eq!(responses[0]["result"]["isError"], false, "{}", text(0));
    assert!(
        text(0).contains("1 YW-only, 1 YW-version, 0 YW-repeat, 1 XZ-shared"),
        "{}",
        text(0)
    );
    assert_eq!(responses[3]["result"]["isError"], false, "{}", text(3));
    let read = |name: &str| fs::read_to_string(output(name)).unwrap();
    assert_eq!(read("reported.mcp"), read("reported.cli"));
    assert_eq!(read("checked.mcp"), read("checked.cli"));
    assert_ne!(read("checked.cli"), read("reported.cli"));
    assert_eq!(responses[1]["result"]["isError"], true);
    assert!(text(1).contains("fdr is not supported"), "{}", text(1));
    assert_eq!(responses[2]["result"]["isError"], true);
    assert!(text(2).contains("'max_gap' is too large"), "{}", text(2));
}

/// The command and the input schema of each tool that runs a command.
fn run_tools() -> Vec<(String, Value)> {
    let request = json!({ "jsonrpc": "2.0", "id": 1, "method": "tools/list" });
    let responses = send_mcp_requests(&[request]);
    let tools = responses[0]["result"]["tools"].as_array().unwrap();
    let runs: Vec<(String, Value)> = (tools.iter())
        .filter_map(|tool| {
            let command = tool["name"].as_str()?.strip_prefix("rsx_run_")?;
            Some((command.to_string(), tool["inputSchema"].clone()))
        })
        .collect();
    assert!(runs.len() >= 15, "{} tools", runs.len());
    runs
}

/// The option of the command line for a parameter of a tool.
fn option_name(parameter: &str) -> String {
    match parameter {
        "n_pcs" => "pcs".to_string(),
        "emit_all" => "all".to_string(),
        "carriers_file" => "carriers".to_string(),
        "exposure_file" => "exposure".to_string(),
        _ => parameter.replace('_', "-"),
    }
}

/// Options that the tools do not have: the files about a run, the choice of the device and of the
/// memory, a second way to write `--correction none`, and the priors of the Bayesian columns.
fn only_on_the_command_line(command: &str, option: &str) -> bool {
    match option {
        "help"
        | "profile"
        | "write-hydrated-profile"
        | "reproducibility-archive"
        | "write-citations"
        | "no-cite" => true,
        "backend" => matches!(command, "signif" | "triage" | "pca"),
        "streaming-mode" | "streaming-threshold-bytes" => command == "depth",
        "disable-correction" => command == "distrib",
        "prior-probability" | "linked-probability" | "null-prevalence" | "group1-linked-weight" => {
            matches!(command, "distrib" | "signif" | "triage")
        }
        _ => ["bf-", "posterior-linked-", "posterior-null-"]
            .iter()
            .any(|priors| option.starts_with(priors)),
    }
}

#[test]
fn mcp_announces_the_defaults_of_the_command_line() {
    for (command, schema) in run_tools() {
        let announced: BTreeMap<String, Value> = (schema["properties"].as_object().unwrap().iter())
            .map(|(parameter, property)| {
                let default = &property["default"];
                let default = default
                    .as_f64()
                    .map_or_else(|| default.clone(), Value::from);
                (option_name(parameter), default)
            })
            .collect();
        let mut options = help::defaults_of(&command);
        options.retain(|option, _| {
            announced.contains_key(option) || !only_on_the_command_line(&command, option)
        });
        assert_eq!(announced, options, "rsx_run_{command} and rsx {command}");
    }
}

/// Input for one run of every command.
struct Panel {
    markers: PathBuf,
    popmap: PathBuf,
    popmap_with_strata: PathBuf,
    mapped: PathBuf,
}

/// Write tables of 32 males and 32 females whose results depend on the defaults.
///
/// Three tags are on the Y, as many as `sexcheck` and `discover` ask for at least. More tags than
/// `discover` takes are in 20 individuals of each sex. The first 100 of these begin like the tag
/// `y2`, so `alleles` finds `x2`, the version of the X, only in a bucket of 102 tags.
fn write_panel(folder: &Path) -> Panel {
    const MALES: usize = 32;
    const ALL: usize = 64;
    let on_y = |i: usize| usize::from(i < MALES);

    let mut table = "id\tsequence".to_string();
    let mut popmap = String::new();
    let mut popmap_with_strata = String::new();
    for i in 0..ALL {
        let sex = if i < MALES { 'M' } else { 'F' };
        write!(table, "\t{sex}{i}").unwrap();
        writeln!(popmap, "{sex}{i}\t{sex}").unwrap();
        writeln!(popmap_with_strata, "{sex}{i}\t{sex}\tlake{}", i % 2).unwrap();
    }
    let mut add = |id: &str, tag: &str, copies: &dyn Fn(usize) -> usize| {
        write!(table, "\n{id}\t{tag}").unwrap();
        for i in 0..ALL {
            // 8 to 18 reads for each copy.
            write!(table, "\t{}", copies(i) * (8 + i * 7 % 11)).unwrap();
        }
    };
    for number in 0..60 {
        add(&format!("common{number}"), &sequence(number), &|_| 2);
    }
    let on_the_y = [60, 61, 62].map(sequence);
    for (number, (tag, at)) in on_the_y.iter().zip([10, 20, 60]).enumerate() {
        add(&format!("y{number}"), tag, &on_y);
        let other = with_other_base(tag, at);
        add(&format!("x{number}"), &other, &|i| 2 - on_y(i));
    }
    for number in 0..5_100 {
        let mut tag = sequence(63 + number);
        if number < 100 {
            tag.replace_range(..40, &on_the_y[2][..40]);
        }
        let mut order: Vec<usize> = (0..MALES).collect();
        let mut carriers = [false; ALL];
        for first in [0, MALES] {
            order.sort_by_key(|i| (mixed((1 << 32) + ALL * number + first + i), *i));
            for i in &order[..20] {
                carriers[first + i] = true;
            }
        }
        add(&format!("other{number}"), &tag, &|i| {
            2 * usize::from(carriers[i])
        });
    }
    table.push('\n');

    let mut mapped = "Contig\tPosition\tLength\tMarker_id\tBias\tP\tCorrectedP\tSignif\t\
                      Bayes_Factor\tPosterior_SexLinked\n"
        .to_string();
    for i in 0..40 {
        let numbers = if (12..20).contains(&i) {
            "0.9\t1e-5\t0.01\tTrue\t300\t0.9"
        } else {
            "0.01\t0.5\t1\tFalse\t0.5\t0.01"
        };
        let position = 10_000 + 50_000 * i;
        writeln!(mapped, "chrS\t{position}\t2100000\tm{i}\t{numbers}").unwrap();
    }

    let write = |name: &str, text: String| {
        let path = folder.join(name);
        fs::write(&path, text).unwrap();
        path
    };
    Panel {
        markers: write("markers.tsv", table),
        popmap: write("popmap.tsv", popmap),
        popmap_with_strata: write("popmap_with_strata.tsv", popmap_with_strata),
        mapped: write("mapped.tsv", mapped),
    }
}

/// The text of a file, or of every file in a folder.
fn written(path: &Path) -> BTreeMap<String, String> {
    if !path.is_dir() {
        return BTreeMap::from([(String::new(), fs::read_to_string(path).unwrap())]);
    }
    (fs::read_dir(path).unwrap())
        .map(|entry| {
            let entry = entry.unwrap();
            let name = entry.file_name().into_string().unwrap();
            (name, fs::read_to_string(entry.path()).unwrap())
        })
        .collect()
}

#[test]
fn mcp_and_command_line_write_the_same_files_without_options() {
    let folder = tempfile::tempdir().unwrap();
    let panel = write_panel(folder.path());
    let output = |command: &str, by: &str| folder.path().join(format!("{command}.{by}"));

    let mut tools = run_tools();
    // Among so many tags `classify` takes half a minute without optimisation. The test
    // `mcp_classify_has_the_defaults_of_the_command_line` compares it on a small table.
    tools.retain(|(command, _)| command != "classify");
    let mut calls = Vec::new();
    for (id, (command, schema)) in tools.iter().enumerate() {
        let mut arguments = Map::new();
        let mut options = vec![command.clone()];
        for parameter in schema["required"].as_array().unwrap() {
            let parameter = parameter.as_str().unwrap();
            let [by_mcp, by_command] = match parameter {
                "markers_table" => [panel.markers.clone(), panel.markers.clone()],
                "mapped_table" => [panel.mapped.clone(), panel.mapped.clone()],
                "popmap" if command == "cmh" => {
                    let popmap = &panel.popmap_with_strata;
                    [popmap.clone(), popmap.clone()]
                }
                "popmap" => [panel.popmap.clone(), panel.popmap.clone()],
                "output_file" | "output_dir" => [output(command, "mcp"), output(command, "cli")],
                _ => panic!("no value for {parameter} of rsx_run_{command}"),
            };
            arguments.insert(parameter.to_string(), json!(by_mcp));
            options.push(format!("--{}", option_name(parameter)));
            options.push(by_command.to_str().unwrap().to_string());
        }
        let run = Command::new(rsx_bin()).args(&options).output().unwrap();
        let message = String::from_utf8_lossy(&run.stderr);
        assert!(run.status.success(), "rsx {command}: {message}");
        calls.push(json!({
            "jsonrpc": "2.0",
            "id": id,
            "method": "tools/call",
            "params": { "name": format!("rsx_run_{command}"), "arguments": arguments }
        }));
    }

    let responses = send_mcp_requests(&calls);
    assert_eq!(responses.len(), tools.len());
    for ((command, _), response) in tools.iter().zip(&responses) {
        assert_eq!(response["result"]["isError"], false, "{response}");
        let [by_mcp, by_command] = ["mcp", "cli"].map(|by| written(&output(command, by)));
        assert!(by_mcp == by_command, "rsx_run_{command} and rsx {command}");
    }

    // The three commands that do not write down every setting show it in these results.
    for (command, expected) in [
        ("discover", "n_candidates:5000;cluster_size:3;"),
        ("alleles", "\ny2\tx2\t"),
        ("sexcheck", ";n_g1_markers:3;"),
        ("sexcheck", "\tconcordant\t"),
    ] {
        let text = fs::read_to_string(output(command, "cli")).unwrap();
        assert!(text.contains(expected), "{command}: {expected}");
    }
}

#[test]
fn mcp_handles_unknown_method_and_parse_errors() {
    let mut child = Command::new(rsx_bin())
        .arg("mcp")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn rsx mcp");

    {
        let stdin = child.stdin.as_mut().unwrap();
        writeln!(stdin, "not valid json").unwrap();
        writeln!(
            stdin,
            "{}",
            json!({"jsonrpc": "2.0", "id": 99, "method": "no/such/method"})
        )
        .unwrap();
    }

    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    let stdout = String::from_utf8(output.stdout).unwrap();
    let lines: Vec<Value> = stdout
        .lines()
        .map(|l| serde_json::from_str(l).unwrap())
        .collect();
    assert_eq!(lines.len(), 2);
    assert_eq!(lines[0]["error"]["code"], -32700);
    assert_eq!(lines[1]["error"]["code"], -32601);
}

#[test]
fn sexcheck_describes_the_range_of_each_cutoff() {
    let (_, schema) = run_tools()
        .into_iter()
        .find(|(name, _)| name == "sexcheck")
        .unwrap();
    let p = &schema["properties"];
    assert_eq!(p["min_depth"]["minimum"], 1);
    assert_eq!(p["min_depth"]["maximum"], 65535);
    assert_eq!(p["min_informative"]["minimum"], 1);
    assert_eq!(p["posterior_threshold"]["exclusiveMinimum"], 0.5);
    assert_eq!(p["posterior_threshold"]["maximum"], 1.0);
    assert_eq!(p["linked_probability"]["exclusiveMinimum"], 0.5);
    assert_eq!(p["linked_probability"]["exclusiveMaximum"], 1.0);
}
