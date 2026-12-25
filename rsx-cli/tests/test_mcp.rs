mod common;

use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};

use serde_json::{Value, json};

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
