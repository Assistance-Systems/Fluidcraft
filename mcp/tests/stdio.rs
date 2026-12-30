//! Talks MCP to the server binary over stdio, as a client would: initialize, list the tools,
//! import a part, run it and read the drag coefficient and a picture.

use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

struct Client {
    child: std::process::Child,
    out: BufReader<std::process::ChildStdout>,
    id: u64,
}

impl Client {
    fn start(args: &[&str], control_dir: Option<&std::path::Path>) -> Client {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_fluidcraft-mcp"));
        cmd.args(args).stdin(Stdio::piped()).stdout(Stdio::piped());
        if let Some(d) = control_dir {
            cmd.env("FLUIDCRAFT_CONTROL_DIR", d);
        }
        let mut child = cmd.spawn().unwrap();
        let out = BufReader::new(child.stdout.take().unwrap());
        Client { child, out, id: 0 }
    }

    fn send(&mut self, v: Value) {
        let stdin = self.child.stdin.as_mut().unwrap();
        writeln!(stdin, "{v}").unwrap();
        stdin.flush().unwrap();
    }

    /// One request, answered as the server sent it: a `result` or an `error`.
    fn call(&mut self, method: &str, params: Value) -> Value {
        self.id += 1;
        self.send(json!({"jsonrpc": "2.0", "id": self.id, "method": method, "params": params}));
        loop {
            let mut line = String::new();
            assert!(self.out.read_line(&mut line).unwrap() > 0, "server closed stdout");
            let v: Value = serde_json::from_str(&line).unwrap();
            if v["id"] == self.id {
                return v;
            }
        }
    }

    fn request(&mut self, method: &str, params: Value) -> Value {
        let v = self.call(method, params);
        assert!(v.get("error").is_none(), "{method}: {v}");
        v["result"].clone()
    }

    fn tool(&mut self, name: &str, args: Value) -> (bool, Value, Vec<Value>) {
        let r = self.request("tools/call", json!({"name": name, "arguments": args}));
        let content = r["content"].as_array().unwrap().clone();
        let text: Value = serde_json::from_str(content[0]["text"].as_str().unwrap()).unwrap();
        (r["isError"] == true, text, content[1..].to_vec())
    }
}

impl Drop for Client {
    fn drop(&mut self) {
        let _ = self.child.kill();
    }
}

#[test]
fn agent_runs_a_case_over_mcp() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mcp-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft_api_stl(&stl);

    let mut c = Client::start(&["--headless"], None);
    let init = c.request("initialize", json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "0"}}));
    assert_eq!(init["serverInfo"]["name"], "fluidcraft");
    assert!(init["instructions"].as_str().unwrap().contains("run_start"));
    c.send(json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));

    let tools = c.request("tools/list", json!({}));
    let names: Vec<_> = tools["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    for n in ["geometry_import", "case_set", "run_start", "run_status", "report_get", "scene_render", "report_add", "stopping_add", "object_rename", "solver_set", "advice_list", "advice_accept", "advice_revoke"] {
        assert!(names.iter().any(|x| x == n), "{n} missing from {names:?}");
    }
    assert!(names.iter().all(|n| n.chars().all(|ch| ch.is_ascii_alphanumeric() || ch == '_')));

    let (err, r, _) = c.tool("case_set", json!({"cells": 1}));
    assert!(err, "{r}");
    assert_eq!(r["error"]["code"], "bad_params");

    let (err, r, _) = c.tool("geometry_import", json!({"path": stl, "unit": "m"}));
    assert!(!err, "{r}");
    let (err, r, _) = c.tool("case_set", json!({"cells": 8, "flow_throughs": 0.1, "device": "cpu"}));
    assert!(!err, "{r}");
    let (err, r, _) = c.tool("run_start", json!({}));
    assert!(!err, "{r}");
    let (_, st, _) = c.tool("run_status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let (_, rep, _) = c.tool("report_get", json!({}));
    assert!(rep["reports"]["Drag coefficient"]["mean_last_quarter"].as_f64().unwrap().is_finite(), "{rep}");
    let (err, r, _) = c.tool("report_add", json!({"report": {"name": "Lift coefficient", "type": "force_coefficient", "direction": [0, 0, 1]}}));
    assert!(!err, "{r}");
    assert_eq!(r["touched"]["name"], "Lift coefficient");
    let (err, r, imgs) = c.tool("scene_render", json!({"plane": "xy"}));
    assert!(!err, "{r}");
    assert_eq!(imgs[0]["type"], "image");
    assert_eq!(imgs[0]["mimeType"], "image/png");
    std::fs::remove_dir_all(&dir).ok();
}

/// A server whose client goes away while a run is under way ends when the run has: it stops after the step it is in, gives its
/// memory back and says in its folder how it ended. Up to 0.13.0 the program ended at once with the run still at work, and where
/// the run was on a graphics card whose driver had just been taken away it crashed.
#[test]
fn a_server_whose_client_leaves_ends_after_its_run() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mcp-leaves-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft_api_stl(&stl);
    let (mut c, _) = headless_client();
    for (tool, args) in [
        ("geometry_import", json!({"path": stl, "unit": "m"})),
        ("case_set", json!({"cells": 8, "flow_throughs": 1000, "device": "cpu", "out": dir.join("out")})),
        ("run_start", json!({})),
    ] {
        let (err, r, _) = c.tool(tool, args);
        assert!(!err, "{tool}: {r}");
    }
    let state = |c: &mut Client| c.tool("run_status", json!({"wait_s": 5})).1;
    let mut st = state(&mut c);
    for _ in 0..60 {
        if st["step"].as_u64().is_some_and(|n| n > 0) {
            break;
        }
        st = state(&mut c);
    }
    assert_eq!(st["state"], "running", "{st}");
    // the client leaves
    drop(c.child.stdin.take());
    let ended = c.child.wait().unwrap();
    assert!(ended.success(), "{ended}");
    let run: Value = serde_json::from_str(&std::fs::read_to_string(dir.join("out/runs/001/run.json")).unwrap()).unwrap();
    assert_eq!(run["state"], "stopped", "{run}");
    assert!(run["finished_ms"].is_u64(), "{run}");
    std::fs::remove_dir_all(&dir).ok();
}

/// A client that has said hello to a server started with `args` (with its control files in
/// `control_dir`, when given); the first value is what the server said back.
fn client_in(args: &[&str], control_dir: Option<&std::path::Path>) -> (Client, Value) {
    let mut c = Client::start(args, control_dir);
    let init = c.request("initialize", json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "0"}}));
    c.send(json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));
    (c, init)
}

fn client_with(args: &[&str]) -> (Client, Value) {
    client_in(args, None)
}

/// A client that has said hello to a headless server.
fn headless_client() -> (Client, Value) {
    client_with(&["--headless"])
}

/// Whether `key` is a key of an object anywhere in `v`.
fn has_key(v: &Value, key: &str) -> bool {
    match v {
        Value::Object(m) => m.contains_key(key) || m.values().any(|x| has_key(x, key)),
        Value::Array(a) => a.iter().any(|x| has_key(x, key)),
        _ => false,
    }
}

/// The characters of a JSON value written without spaces, as a client receives it.
fn json_chars(v: &Value) -> usize {
    v.to_string().chars().count()
}

/// The names a tool's input schema gives: its properties and the values of its enums and consts.
fn schema_names(schema: &Value, out: &mut std::collections::HashSet<String>) {
    match schema {
        Value::Object(m) => {
            for (key, v) in m {
                match (key.as_str(), v) {
                    ("properties", Value::Object(p)) => out.extend(p.keys().cloned()),
                    ("enum", Value::Array(a)) => out.extend(a.iter().filter_map(|x| x.as_str().map(String::from))),
                    ("const", Value::String(s)) => {
                        out.insert(s.clone());
                    }
                    _ => {}
                }
                schema_names(v, out);
            }
        }
        Value::Array(a) => a.iter().for_each(|v| schema_names(v, out)),
        _ => {}
    }
}

/// The words of a text that look like a tool or a parameter (lower case with an underscore).
fn underscored_words(text: &str) -> Vec<&str> {
    text.split(|c: char| !(c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')).filter(|w| w.contains('_') && w.starts_with(|c: char| c.is_ascii_lowercase())).collect()
}

#[test]
fn instructions_lead_through_the_advisor() {
    let (_c, init) = headless_client();
    let text = init["instructions"].as_str().unwrap();
    for word in ["advice_list", "advice_accept", "advice_revoke", "VALIDATION.md", "validity ladder", "wind_tunnel", "check_case", "explain_results"] {
        assert!(text.contains(word), "the instructions do not mention {word}");
    }
    // some clients cut the instructions after 2 KB: the advisor and the prompts are in the first part
    let head: String = text.chars().take(2000).collect();
    for word in ["advice_list", "advice_accept", "VALIDATION.md", "wind_tunnel", "tool_schema"] {
        assert!(head.contains(word), "{word} is not in the first 2000 characters of the instructions");
    }
    // the advisor comes before the first run in the typical workflow, and again after it
    let workflow = &text[text.find("Typical workflow").unwrap()..];
    let first_advice = workflow.find("advice_list").unwrap();
    assert!(first_advice < workflow.find("run_start, then run_status").unwrap(), "advice_list must come before the run");
    assert!(workflow[first_advice + 1..].contains("After the run, advice_list again"), "advice_list must come again after the run");
}

#[test]
fn instructions_say_when_the_schemas_are_full() {
    let (_c, compact) = headless_client();
    assert!(!compact["instructions"].as_str().unwrap().contains("full input schemas (--full-schemas)"));
    let (_f, full) = client_with(&["--headless", "--full-schemas"]);
    assert!(full["instructions"].as_str().unwrap().contains("full input schemas (--full-schemas)"), "{full}");
}

#[test]
fn prompts_guide_the_agent() {
    let (mut c, init) = headless_client();
    assert!(init["capabilities"].get("prompts").is_some(), "{init}");
    // the names a prompt may use are read from the full schemas: the compact ones of the default
    // tool list leave out what is inside an object
    let (mut full, _) = client_with(&["--headless", "--full-schemas"]);
    let tools = full.request("tools/list", json!({}));
    let mut known: std::collections::HashSet<String> = std::collections::HashSet::new();
    for t in tools["tools"].as_array().unwrap() {
        known.insert(t["name"].as_str().unwrap().to_string());
        schema_names(&t["inputSchema"], &mut known);
    }
    // fields of the answers of the advisor and the case check, which the prompts tell the agent to read
    known.extend(["run_checked", "can_run", "next_step"].map(String::from));

    // prompts/list: three prompts, the arguments of the wind tunnel
    let list = c.request("prompts/list", json!({}));
    let prompts = list["prompts"].as_array().unwrap();
    let mut names: Vec<&str> = prompts.iter().map(|p| p["name"].as_str().unwrap()).collect();
    names.sort_unstable();
    assert_eq!(names, ["check_case", "explain_results", "wind_tunnel"], "{list}");
    for p in prompts {
        assert!(p["description"].as_str().is_some_and(|d| d.len() > 20), "{p}");
    }
    let wind = prompts.iter().find(|p| p["name"] == "wind_tunnel").unwrap();
    let args = wind["arguments"].as_array().unwrap();
    assert_eq!(args.iter().map(|a| a["name"].as_str().unwrap()).collect::<Vec<_>>(), ["part", "speed", "fluid"], "{wind}");
    assert_eq!(args[0]["required"], true);
    assert_ne!(args[1]["required"], true);
    assert_ne!(args[2]["required"], true);
    for other in prompts.iter().filter(|p| p["name"] != "wind_tunnel") {
        assert!(other["arguments"].as_array().is_none_or(|a| a.is_empty()), "{other}");
    }

    // prompts/get: the wind tunnel names the part, speed and fluid it was given
    let got = c.request("prompts/get", json!({"name": "wind_tunnel", "arguments": {"part": "/tmp/part.stl", "speed": "30 m/s", "fluid": "water"}}));
    let message = &got["messages"][0];
    assert_eq!(message["role"], "user", "{got}");
    assert_eq!(message["content"]["type"], "text", "{got}");
    let wind_text = message["content"]["text"].as_str().unwrap().to_string();
    for word in ["/tmp/part.stl", "30 m/s", "water", "geometry_import", "advice_list", "advice_accept", "run_start", "report_compute", "VALIDATION.md"] {
        assert!(wind_text.contains(word), "wind_tunnel does not mention {word}: {wind_text}");
    }
    // without a speed or fluid it tells the agent to ask, and a number is taken as given
    let bare = c.request("prompts/get", json!({"name": "wind_tunnel", "arguments": {"part": "/tmp/part.stl", "speed": 30}}));
    let bare_text = bare["messages"][0]["content"]["text"].as_str().unwrap();
    assert!(bare_text.contains("Speed: 30 "), "{bare_text}");
    assert!(bare_text.contains("Fluid: not given"), "{bare_text}");
    let none = c.request("prompts/get", json!({"name": "wind_tunnel", "arguments": {"part": "/tmp/part.stl"}}));
    assert!(none["messages"][0]["content"]["text"].as_str().unwrap().contains("Speed: not given: ask the person"));

    // the other two need no arguments and take the agent through the advisor
    let check = c.request("prompts/get", json!({"name": "check_case"}));
    let check_text = check["messages"][0]["content"]["text"].as_str().unwrap().to_string();
    for word in ["case_check", "advice_list", "advice_accept", "stopping_add", "agree"] {
        assert!(check_text.contains(word), "check_case does not mention {word}");
    }
    let explain = c.request("prompts/get", json!({"name": "explain_results", "arguments": {}}));
    let explain_text = explain["messages"][0]["content"]["text"].as_str().unwrap().to_string();
    for word in ["report_get", "plot_render", "advice_list", "wall y+", "VALIDATION.md"] {
        assert!(explain_text.contains(word), "explain_results does not mention {word}");
    }

    // a prompt names only tools and parameters that exist
    for (name, text) in [("wind_tunnel", &wind_text), ("check_case", &check_text), ("explain_results", &explain_text)] {
        let unknown: Vec<&str> = underscored_words(text).into_iter().filter(|w| !known.contains(*w)).collect();
        assert!(unknown.is_empty(), "{name} names what is no tool or parameter: {unknown:?}");
    }

    // a missing or empty required argument, and an unknown prompt, are invalid params
    for params in [json!({"name": "wind_tunnel"}), json!({"name": "wind_tunnel", "arguments": {"speed": "30 m/s"}}), json!({"name": "wind_tunnel", "arguments": {"part": "  "}})] {
        let r = c.call("prompts/get", params.clone());
        assert_eq!(r["error"]["code"], -32602, "{params}: {r}");
        assert!(r["error"]["message"].as_str().unwrap().contains("part"), "{r}");
        assert!(r.get("result").is_none(), "{r}");
    }
    let r = c.call("prompts/get", json!({"name": "no_such_prompt"}));
    assert_eq!(r["error"]["code"], -32602, "{r}");
}

#[test]
fn tools_flag_prints_the_full_schemas() {
    let out = Command::new(env!("CARGO_BIN_EXE_fluidcraft-mcp")).arg("--tools").output().unwrap();
    assert!(out.status.success(), "{:?}", out.status);
    let tools: Value = serde_json::from_slice(&out.stdout).unwrap();
    let physics = tools.as_array().unwrap().iter().find(|t| t["name"] == "physics_add").unwrap();
    assert!(has_key(&physics["inputSchema"], "$defs"), "--tools prints compact schemas");
}

fn run_server(args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_fluidcraft-mcp")).args(args).stdin(Stdio::null()).output().unwrap()
}

#[test]
fn version_prints_the_version() {
    let out = run_server(&["--version"]);
    assert!(out.status.success());
    assert_eq!(String::from_utf8_lossy(&out.stdout).trim(), format!("fluidcraft-mcp {}", env!("CARGO_PKG_VERSION")));
}

#[test]
fn an_unknown_option_is_named_before_the_usage() {
    let out = run_server(&["--bogus"]);
    assert_eq!(out.status.code(), Some(2));
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.starts_with("error: unknown option --bogus"), "{err}");
    assert!(err.contains("USAGE"), "{err}");
}

#[test]
fn a_wrong_port_says_that_no_studio_listens_there() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mcp-noport-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_fluidcraft-mcp")).args(["--connect", "9"]).env("FLUIDCRAFT_CONTROL_DIR", &dir).stdin(Stdio::null()).output().unwrap();
    assert_eq!(out.status.code(), Some(1));
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("No FluidCraft Studio is listening on port 9"), "{err}");
    assert!(!err.contains("token"), "{err}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn the_core_toolset_is_short_and_reaches_every_command() {
    let (mut c, init) = client_with(&["--headless", "--toolset", "core"]);
    let instructions = init["instructions"].as_str().unwrap();
    assert!(instructions.contains("command_call") && instructions.contains("command_search"), "{instructions}");
    let list = c.request("tools/list", json!({}));
    let names: Vec<String> = list["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    assert!(names.len() < 45, "{} tools", names.len());
    assert!(names.iter().any(|n| n == "command_call"));
    assert!(!names.iter().any(|n| n == "physics_add"));
    // every core name exists in the full set
    let full = run_server(&["--tools"]);
    let full: Value = serde_json::from_slice(&full.stdout).unwrap();
    let full_names: Vec<&str> = full.as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap()).collect();
    for n in &names {
        if n != "command_call" && n != "command_search" {
            assert!(full_names.contains(&n.as_str()), "{n} is not in the full set");
        }
    }
    // a command outside the core list is reached through command_call
    let (err, r, _) = c.tool("command_call", json!({"command": "advice_rules", "params": {}}));
    assert!(!err, "{r}");
    let (err, r, _) = c.tool("command_search", json!({"query": "physics"}));
    assert!(!err && r["matches"].as_u64().unwrap() > 0, "{r}");
    let r = c.call("tools/call", json!({"name": "command_call", "arguments": {"command": "no_such_command"}}));
    assert_eq!(r["error"]["code"], -32602, "{r}");
}

/// The tool `name` of a tools/list answer.
fn listed<'a>(tools: &'a Value, name: &str) -> &'a Value {
    tools["tools"].as_array().unwrap().iter().find(|t| t["name"] == name).unwrap_or_else(|| panic!("{name} is not in the tool list"))
}

#[test]
fn tool_list_has_compact_schemas() {
    let (mut c, _) = headless_client();
    let compact = c.request("tools/list", json!({}));
    let (mut f, _) = client_with(&["--headless", "--full-schemas"]);
    let full = f.request("tools/list", json!({}));

    // a client that sends every tool definition to the model needs a list that fits: the full one
    // is over a million characters
    let (before, after) = (json_chars(&full), json_chars(&compact));
    eprintln!("tools/list: {before} characters with full schemas, {after} compact");
    assert!(after < 350_000, "tools/list is {after} characters");
    assert!(after * 2 < before, "the compact list ({after}) is not much smaller than the full one ({before})");

    let (compact_tools, full_tools) = (compact["tools"].as_array().unwrap(), full["tools"].as_array().unwrap());
    assert_eq!(compact_tools.len(), full_tools.len());
    let mut sizes: Vec<(usize, &str)> = vec![];
    for (t, f) in compact_tools.iter().zip(full_tools) {
        let name = t["name"].as_str().unwrap();
        assert_eq!(f["name"], t["name"]);
        assert_eq!(f["description"], t["description"], "{name}: description");
        assert_eq!(f["annotations"], t["annotations"], "{name}: annotations");
        let schema = &t["inputSchema"];
        sizes.push((json_chars(schema), name));
        assert_eq!(schema["type"], "object", "{name}: {schema}");
        for key in ["$defs", "definitions", "$ref", "$schema"] {
            assert!(!has_key(schema, key), "{name}: the compact schema has {key}");
        }
        // every parameter stays, with its type and description, and so do the required ones
        let props = schema["properties"].as_object().unwrap_or_else(|| panic!("{name}: no properties in {schema}"));
        let full_props = f["inputSchema"]["properties"].as_object().cloned().unwrap_or_default();
        let names = |m: &serde_json::Map<String, Value>| m.keys().cloned().collect::<std::collections::BTreeSet<_>>();
        assert_eq!(names(props), names(&full_props), "{name}: parameters");
        for (p, prop) in props {
            let was = &full_props[p];
            assert!(prop.is_object(), "{name}.{p}: {prop}");
            if let Some(t) = was.get("type") {
                assert_eq!(&prop["type"], t, "{name}.{p}: type");
            }
            if let Some(d) = was["description"].as_str() {
                assert!(prop["description"].as_str().is_some_and(|x| x.starts_with(d.trim_end())), "{name}.{p}: description {prop}");
            }
        }
        assert_eq!(schema.get("required").cloned().unwrap_or(json!([])), f["inputSchema"].get("required").cloned().unwrap_or(json!([])), "{name}: required");
    }
    sizes.sort_unstable();
    sizes.reverse();
    eprintln!("largest compact input schemas: {:?}", &sizes[..10]);
    // no tool, nested objects and all, takes much of the list alone
    assert!(sizes[0].0 < 10_000, "{:?}", &sizes[..3]);

    // what is left out points to tool_schema, in the property's description
    let physics = &listed(&compact, "physics_add")["inputSchema"]["properties"]["physics"];
    assert_eq!(physics["type"], "object", "{physics}");
    assert!(physics.get("properties").is_none(), "{physics}");
    assert!(physics["description"].as_str().unwrap().ends_with("Full schema: tool_schema {tool: \"physics_add\"}"), "{physics}");
    // a string enum small enough keeps its values, and then nothing is left to look up: no pointer
    let device = &listed(&compact, "case_set")["inputSchema"]["properties"]["device"];
    assert!(device["enum"].as_array().is_some_and(|e| e.iter().any(|v| v == "cpu") && e.iter().any(|v| v == "gpu")), "{device}");
    for param in ["device", "fluid", "collision"] {
        let p = &listed(&compact, "case_set")["inputSchema"]["properties"][param];
        assert!(p["enum"].is_array() && !p["description"].as_str().unwrap_or_default().contains("tool_schema"), "case_set.{param}: {p}");
    }
    for t in compact_tools {
        for (p, prop) in t["inputSchema"]["properties"].as_object().unwrap() {
            let shown_in_full = prop["enum"].is_array() && prop.get("properties").is_none() && prop.get("oneOf").is_none();
            assert!(!shown_in_full || !prop["description"].as_str().unwrap_or_default().contains("Full schema: tool_schema"), "{}.{p}: {prop}", t["name"]);
        }
    }

    // tool_schema is in the list, read only, and takes the tool
    let own = listed(&compact, "tool_schema");
    assert_eq!(own["annotations"]["readOnlyHint"], true, "{own}");
    assert_eq!(own["inputSchema"]["required"], json!(["tool"]), "{own}");
    assert_eq!(listed(&full, "tool_schema")["inputSchema"], own["inputSchema"]);
    // the full list keeps its $defs
    assert!(has_key(&listed(&full, "physics_add")["inputSchema"], "$defs"));
}

#[test]
fn tool_schema_gives_the_full_schema() {
    let (mut c, _) = headless_client();
    // the flag stands before or after the others
    let (mut f, _) = client_with(&["--full-schemas", "--headless"]);
    let full = f.request("tools/list", json!({}));

    // the schema as the command defines it, with its $defs: what --full-schemas lists
    let (err, schema, _) = c.tool("tool_schema", json!({"tool": "physics_add"}));
    assert!(!err, "{schema}");
    assert_eq!(schema["type"], "object");
    assert!(schema["$defs"].as_object().is_some_and(|d| d.len() > 5), "{schema}");
    assert_eq!(schema, listed(&full, "physics_add")["inputSchema"]);
    // the command's id, with its dot, names the tool too
    let (err, by_id, _) = c.tool("tool_schema", json!({"tool": "physics.add"}));
    assert!(!err && by_id == schema, "{by_id}");
    // and tool_schema describes itself
    let (err, own, _) = c.tool("tool_schema", json!({"tool": "tool_schema"}));
    assert!(!err && own["required"] == json!(["tool"]), "{own}");

    // an unknown tool and a missing tool are invalid params, the first naming the tool
    let r = c.call("tools/call", json!({"name": "tool_schema", "arguments": {"tool": "no_such_tool"}}));
    assert_eq!(r["error"]["code"], -32602, "{r}");
    assert!(r["error"]["message"].as_str().unwrap().contains("no_such_tool"), "{r}");
    for params in [json!({"name": "tool_schema", "arguments": {}}), json!({"name": "tool_schema"}), json!({"name": "tool_schema", "arguments": {"tool": 5}})] {
        let r = c.call("tools/call", params.clone());
        assert_eq!(r["error"]["code"], -32602, "{params}: {r}");
        assert!(r["error"]["message"].as_str().unwrap().contains("`tool`"), "{params}: {r}");
    }
}

/// The command layer deserialises the parameters, and an agent corrects a bad nested one from the
/// message: it names the command, a missing field, a field the command does not have and the one
/// it may have meant, the variants a wrong one could have been, and the value that was wrong. (A
/// wrong value does not say which field it was in.) The server ends the message with where the
/// full schema is, and names the tag and values of a tagged enum when it can.
#[test]
fn bad_nested_parameter_is_reported_for_the_agent_to_correct() {
    let (mut c, _) = headless_client();
    let cases: [(&str, Value, &[&str]); 11] = [
        ("report_add", json!({"report": {"name": "Lift", "type": "force_coefficient", "direction": "up"}}), &["report.add:", "\"up\""]),
        ("report_add", json!({"report": {"name": "Lift", "type": "bogus"}}), &["report.add:", "unknown variant `bogus`", "`force_coefficient`"]),
        ("report_add", json!({"report": {"type": "force_coefficient", "direction": [0, 0, 1]}}), &["report.add:", "missing field `name`"]),
        ("physics_add", json!({"physics": {"name": "P"}}), &["physics.add:", "missing field"]),
        ("physics_add", json!({"physics": {"name": 5}}), &["physics.add:", "`5`"]),
        ("physics_add", json!({"physics": {"name": "P", "turbulence": "bogus"}}), &["physics.add:", "unknown variant `bogus`"]),
        ("physics_add", json!({"phsyics": {"name": "P"}}), &["physics.add:", "unknown field `phsyics` (did you mean `physics`?)"]),
        (
            "report_add",
            json!({"report": {"name": "Lift", "type": "force_coefficient", "directon": [0, 0, 1]}}),
            &["report.add:", "unknown field `directon` in `report` (did you mean `direction`?)"],
        ),
        (
            "solver_set",
            json!({"method": "fv_density"}),
            &["solver.set:", "internally tagged enum SolverMethod", "SolverMethod is an object whose `method` is one of `lbm`, `fv_rans`, `fv_density`"],
        ),
        ("case_set", json!({"init": "freestream"}), &["case.set:", "expected struct StartSet", "StartSet is an object with the fields `disturbance`, `mode`, `precursor`"]),
        ("report_add", json!({"report": {"name": "Lift", "direction": [0, 0, 1]}}), &["report.add:", "missing field `type`", "`report` is an object whose `type` is one of `force`, `force_coefficient`"]),
    ];
    for (tool, args, words) in cases {
        let (err, r, _) = c.tool(tool, args.clone());
        assert!(err, "{tool} {args}: {r}");
        assert_eq!(r["error"]["code"], "bad_params", "{tool} {args}: {r}");
        let message = r["error"]["message"].as_str().unwrap();
        for word in words {
            assert!(message.contains(word), "{tool} {args}: the message lacks {word}: {message}");
        }
        // it ends with where the full schema is, once
        assert!(message.ends_with(&format!("see tool_schema {{tool: \"{tool}\"}} for the full schema")), "{tool} {args}: {message}");
        assert_eq!(message.matches("tool_schema").count(), 1, "{tool} {args}: {message}");
    }
    // a step of a batch fails in the same words, and the pointer is to the command of the step
    let (err, r, _) = c.tool("case_batch", json!({"commands": [{"command": "case.set", "params": {"init": "freestream"}}]}));
    assert!(err, "{r}");
    let message = r["error"]["message"].as_str().unwrap();
    assert!(message.starts_with("step 1 of 1 (case.set) failed, so nothing changed: case.set: invalid type"), "{message}");
    assert!(message.contains("StartSet is an object with the fields `disturbance`, `mode`, `precursor`"), "{message}");
    assert!(message.ends_with("see tool_schema {tool: \"case_set\"} for the full schema"), "{message}");
    // an error that is not about the shape of the parameters does not point to the schema
    let (err, r, _) = c.tool("case_set", json!({"cells": 1}));
    assert!(err && !r["error"]["message"].as_str().unwrap().contains("tool_schema"), "{r}");
}

/// The advisor's fixes name a command by its id, with a dot (`case.level`), and the instructions
/// say the tool has an underscore: an agent that sends the dot gets the same tool, and the working
/// folder is in `session_info`.
#[test]
fn a_tool_name_with_dots_calls_the_tool() {
    let (mut c, _) = headless_client();
    let (err, info, _) = c.tool("session.info", json!({}));
    assert!(!err, "{info}");
    assert!(info["fluidcraft_version"].is_string(), "{info}");
    let (err, same, _) = c.tool("session_info", json!({}));
    assert!(!err && same["fluidcraft_version"] == info["fluidcraft_version"], "{same}");
    // relative paths start in the working folder, which the server reports
    let folder = info["working_folder"].as_str().unwrap_or_else(|| panic!("session_info lacks working_folder: {info}"));
    assert!(std::path::Path::new(folder).is_absolute() && std::path::Path::new(folder).is_dir(), "{folder}");
    assert_eq!(same["working_folder"], info["working_folder"]);
    // a command that takes parameters, and one that refuses them, by the dotted name
    let (err, r, _) = c.tool("case.new", json!({}));
    assert!(!err, "{r}");
    let (err, r, _) = c.tool("case.set", json!({"cells": "many"}));
    assert!(err, "{r}");
    let message = r["error"]["message"].as_str().unwrap();
    assert!(message.starts_with("case.set: ") && message.ends_with("see tool_schema {tool: \"case_set\"} for the full schema"), "{message}");
}

/// A name that is no tool is an invalid-params error that names the tools it is close to.
#[test]
fn an_unknown_tool_name_gets_the_names_it_may_have_meant() {
    let (mut c, _) = headless_client();
    for (name, near) in [("case_levl", "case_level"), ("case.levl", "case_level"), ("stopping_ad", "stopping_add"), ("run_statuss", "run_status"), ("stopping_remove", "stopping_enable")] {
        let r = c.call("tools/call", json!({"name": name, "arguments": {}}));
        assert_eq!(r["error"]["code"], -32602, "{name}: {r}");
        let message = r["error"]["message"].as_str().unwrap();
        assert!(message.contains(&format!("no tool `{name}`")) && message.contains("did you mean") && message.contains(&format!("`{near}`")), "{name}: {message}");
        // tool_schema gives the same help
        let r = c.call("tools/call", json!({"name": "tool_schema", "arguments": {"tool": name}}));
        assert_eq!(r["error"]["code"], -32602, "{name}: {r}");
        let message = r["error"]["message"].as_str().unwrap();
        assert!(message.contains(&format!("`{near}`")) && message.contains("tool_schema takes the name of a tool"), "{name}: {message}");
    }
    // nothing like it: no guess
    let r = c.call("tools/call", json!({"name": "qqqqqqqq", "arguments": {}}));
    assert_eq!(r["error"]["code"], -32602, "{r}");
    assert!(!r["error"]["message"].as_str().unwrap().contains("did you mean"), "{r}");
}

/// Agents send a nested object or array as a string of JSON, and the command takes it as the
/// object; a string where a string is valid is a string.
#[test]
fn a_nested_object_sent_as_a_string_is_taken_as_the_object() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mcp-strings-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft_api_stl(&stl);
    let (mut c, _) = headless_client();
    let (err, r, _) = c.tool("geometry_import", json!({"path": stl, "unit": "m"}));
    assert!(!err, "{r}");

    // the whole object as a string
    let (err, r, _) = c.tool("report_add", json!({"report": "{\"name\": \"Lift coefficient\", \"type\": \"force_coefficient\", \"direction\": [0, 0, 1]}"}));
    assert!(!err, "{r}");
    assert_eq!(r["touched"]["name"], "Lift coefficient");
    // an array inside an object as a string
    let (err, r, _) = c.tool("report_add", json!({"report": {"name": "Side coefficient", "type": "force_coefficient", "direction": "[0, 1, 0]"}}));
    assert!(!err, "{r}");
    assert_eq!(r["touched"]["name"], "Side coefficient");
    // the tagged enum of the dogfood run
    let (err, r, _) = c.tool("solver_set", json!({"method": "{\"method\": \"fv_density\", \"flux\": \"hllc\"}"}));
    assert!(!err, "{r}");
    let (_, case, _) = c.tool("case_get", json!({}));
    assert!(case.to_string().contains("fv_density"), "the solver was not set: {case}");

    // a string that does not parse is the command's to refuse, with the way to the schema
    let (err, r, _) = c.tool("solver_set", json!({"method": "{not json"}));
    assert!(err && r["error"]["code"] == "bad_params", "{r}");
    assert!(r["error"]["message"].as_str().unwrap().ends_with("see tool_schema {tool: \"solver_set\"} for the full schema"), "{r}");
    // a string where a string is valid stays one, even when it looks like JSON
    let (err, r, _) = c.tool("geometry_import", json!({"path": "{x}.stl"}));
    assert!(err && r["error"]["code"] == "io" && r["error"]["message"].as_str().unwrap().contains("{x}.stl"), "{r}");
    std::fs::remove_dir_all(&dir).ok();
}

/// What an agent is told about waiting for a run, and where the validated range is.
#[test]
fn the_texts_wait_for_the_end_of_the_run_in_one_call() {
    let (mut c, init) = headless_client();
    let instructions = init["instructions"].as_str().unwrap().to_string();
    let prompt = |c: &mut Client, name: &str| c.request("prompts/get", json!({"name": name, "arguments": {"part": "/tmp/part.stl"}}))["messages"][0]["content"]["text"].as_str().unwrap().to_string();
    let (wind, check, explain) = (prompt(&mut c, "wind_tunnel"), prompt(&mut c, "check_case"), prompt(&mut c, "explain_results"));
    for (name, text) in [("instructions", &instructions), ("wind_tunnel", &wind), ("check_case", &check), ("explain_results", &explain)] {
        // a short wait returns at the first news, and every answer is long: every wait is the long one
        for after in text.split("wait_s: ").skip(1) {
            assert!(after.starts_with("50, until_end: true"), "{name} waits with a short wait_s: wait_s: {}", after.chars().take(40).collect::<String>());
        }
    }
    for (name, text) in [("instructions", &instructions), ("wind_tunnel", &wind), ("explain_results", &explain)] {
        assert!(text.contains("run_status {wait_s: 50, until_end: true}"), "{name} does not wait with until_end");
    }
    // the prompts point to the validated range in the instructions, and keep VALIDATION.md for people
    for (name, text) in [("wind_tunnel", &wind), ("explain_results", &explain)] {
        let flat = text.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(flat.contains("Validated range") && flat.contains("VALIDATION.md") && flat.contains("for people"), "{name}: {flat}");
    }
}

#[test]
fn instructions_say_where_paths_start_and_how_far_to_trust() {
    let (_c, init) = headless_client();
    let text = init["instructions"].as_str().unwrap();
    let flat = text.split_whitespace().collect::<Vec<_>>().join(" ");
    for word in [
        // paths
        "a relative path starts in the working folder",
        "in that file's folder",
        "Give absolute paths to geometry_import, case_open, case_save and case_set {out}",
        // what has been validated, and where it is weak
        "Validated range",
        "a sphere at Re 1000 on 16 cells per diameter gives C_D about 0.75 against 0.44",
        "VALIDATION.md in the FluidCraft repository has every case",
        // the density-based solver
        "Mach number or Schlieren",
        "scale: {range: {type: fixed, min, max}}",
        "{log: true}",
        // what `derived` describes
        "derived.cells, memory_gb, les and time_step_s",
        "mesh_plan gives the planned cells against the cell limit",
    ] {
        assert!(flat.contains(word), "the instructions do not say: {word}");
    }
    // the validated range is short: a few lines, not VALIDATION.md again
    let range = &text[text.find("Validated range (").unwrap()..text.find("\nThis server runs headless").unwrap()];
    assert!(range.lines().count() <= 10, "{range}");
    // the headless server says where it works
    let folder = flat.split("Its working folder is ").nth(1).unwrap_or_else(|| panic!("no working folder in the instructions"));
    assert!(std::path::Path::new(folder.split(": relative paths start there").next().unwrap()).is_absolute(), "{folder}");
}

/// A client may start the server in a folder it cannot write to (Claude Desktop on macOS: `/`):
/// the server then works in `FluidCraft` in the home folder, says so on stderr, and relative paths
/// and the results folder land there.
#[cfg(unix)]
#[test]
fn a_server_started_in_a_read_only_folder_works_in_the_home_folder() {
    use std::io::Read;
    use std::os::unix::fs::PermissionsExt;
    let base = std::env::temp_dir().join(format!("fluidcraft-mcp-readonly-{}", std::process::id()));
    let (read_only, home) = (base.join("read_only"), base.join("home"));
    std::fs::create_dir_all(&read_only).unwrap();
    std::fs::create_dir_all(&home).unwrap();
    let stl = base.join("ball.stl");
    fluidcraft_api_stl(&stl);
    std::fs::set_permissions(&read_only, std::fs::Permissions::from_mode(0o555)).unwrap();
    let restore = || std::fs::set_permissions(&read_only, std::fs::Permissions::from_mode(0o755)).unwrap();
    // the superuser writes anywhere: there is nothing to see then
    if std::fs::File::create(read_only.join("probe")).is_ok() {
        restore();
        std::fs::remove_dir_all(&base).ok();
        return;
    }
    let mut child = Command::new(env!("CARGO_BIN_EXE_fluidcraft-mcp")).arg("--headless").current_dir(&read_only).env("HOME", &home).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap();
    let out = BufReader::new(child.stdout.take().unwrap());
    let mut c = Client { child, out, id: 0 };
    let init = c.request("initialize", json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "0"}}));
    c.send(json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));
    let folder = std::fs::canonicalize(home.join("FluidCraft")).unwrap();
    assert!(init["instructions"].as_str().unwrap().contains(&format!("Its working folder is {}", folder.display())), "{init}");
    let (_, info, _) = c.tool("session_info", json!({}));
    assert_eq!(info["working_folder"], json!(folder), "{info}");
    // a relative path goes to the folder it moved to
    let (err, r, _) = c.tool("geometry_import", json!({"path": stl, "unit": "m"}));
    assert!(!err, "{r}");
    let (err, r, _) = c.tool("case_save", json!({"path": "relative.fluidcraft.toml"}));
    assert!(!err, "{r}");
    assert!(folder.join("relative.fluidcraft.toml").is_file(), "no case file in {}", folder.display());
    // and it said so on stderr
    let _ = c.child.kill();
    let _ = c.child.wait();
    let mut log = String::new();
    c.child.stderr.take().unwrap().read_to_string(&mut log).unwrap();
    assert!(log.contains("cannot be written to") && log.contains("FluidCraft"), "{log}");
    drop(c);
    restore();
    std::fs::remove_dir_all(&base).ok();
}

fn fluidcraft_api_stl(p: &std::path::Path) {
    fluidcraft::stl::write_stl(p, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
}

#[test]
fn agent_drives_a_studio_session() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-mcp-bridge-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let stl = dir.join("ball.stl");
    fluidcraft_api_stl(&stl);
    // stands in for Studio: owns the session and runs the jobs that arrive
    std::env::set_var("FLUIDCRAFT_CONTROL_DIR", &dir);
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let control = fluidcraft_api::control::Control::start(Some(0), std::sync::Arc::new(|| {})).unwrap();
        let mut s = fluidcraft_api::Session::default();
        tx.send(control.port).unwrap();
        loop {
            control.poll(&mut s);
            if s.part.is_some() {
                tx.send(0).ok();
            }
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
    });
    let port = rx.recv().unwrap();

    // no arguments: the server finds the "Studio" through the port file
    let mut c = Client::start(&[], Some(&dir));
    let init = c.request("initialize", json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "test", "version": "0"}}));
    assert!(init["instructions"].as_str().unwrap().contains("drives the FluidCraft Studio window"), "{init}");
    c.send(json!({"jsonrpc": "2.0", "method": "notifications/initialized"}));
    // tool_schema needs no case: it answers the same with a Studio behind the server
    let (err, schema, _) = c.tool("tool_schema", json!({"tool": "physics_add"}));
    assert!(!err, "{schema}");
    assert!(has_key(&schema, "$defs"), "{schema}");
    let list = c.request("tools/list", json!({}));
    assert!(!has_key(&listed(&list, "physics_add")["inputSchema"], "$defs"));
    let (err, r, _) = c.tool("geometry_import", json!({"path": stl, "unit": "m"}));
    assert!(!err, "{r}");
    // the import happened in the host's session
    assert_eq!(rx.recv_timeout(std::time::Duration::from_secs(5)).unwrap(), 0);
    let (err, r, _) = c.tool("case_set", json!({"cells": 8, "flow_throughs": 0.1, "device": "cpu"}));
    assert!(!err, "{r}");
    c.tool("run_start", json!({}));
    let (_, st, _) = c.tool("run_status", json!({"wait_s": 120, "until_end": true}));
    assert_eq!(st["state"], "finished", "{st}");
    let (err, _, imgs) = c.tool("scene_render", json!({"plane": "xz"}));
    assert!(!err);
    assert_eq!(imgs[0]["mimeType"], "image/png");
    // --connect PORT, with the full schemas in the list and tool_schema as before
    let (mut c, _) = client_in(&["--connect", &port.to_string(), "--full-schemas"], Some(&dir));
    let list = c.request("tools/list", json!({}));
    assert!(has_key(&listed(&list, "physics_add")["inputSchema"], "$defs"));
    let (err, again, _) = c.tool("tool_schema", json!({"tool": "physics_add"}));
    assert!(!err && again == schema, "{again}");
    std::fs::remove_dir_all(&dir).ok();
}
