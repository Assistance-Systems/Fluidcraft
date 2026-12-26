//! The control channel: lets another program (the MCP server, a script) drive a running
//! FluidCraft Studio through the same commands it uses itself.
//!
//! Studio listens on `127.0.0.1` only. Each launch makes a random 256-bit token and writes it
//! to a file only the user can read; the first request on a connection must carry it, so
//! nothing else on the machine can send commands. Beside the token, `current.port` names the
//! port of the most recently started Studio, so clients find it without configuration. When that
//! one is closed, [`Client::connect`] finds another that is open by its token.
//!
//! Protocol: JSON lines. A request is `{"id": …, "method": "…", "params": {…}, "token": "…"}`
//! (`token` on the first request only); the reply is `{"id": …, "ok": true, "result": …}` or
//! `{"id": …, "ok": false, "error": {"code", "message"}}`. Methods:
//!
//! * `engine.execute {command, params}`: run a command (see [`crate::registry`]). The result
//!   is `{json, images: [base64 PNG…]}`. A `run.status` or `mesh.make` with `wait_s` waits on
//!   the server's connection thread, so the window keeps drawing (and its Cancel can be pressed).
//! * `engine.commands`: every command with its summary and parameter schema.
//! * `control.hello`: the app's name, version and protocol version.
//!
//! The host (Studio) owns the [`Session`]; the channel hands it each command as a [`Job`] to
//! run between frames ([`Control::poll`]).

use crate::commands::{registry, ApiError, Output};
use crate::run::RunWatch;
use crate::Session;
use base64::Engine;
use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};
use std::net::{Ipv4Addr, SocketAddr, TcpListener, TcpStream};
use std::path::PathBuf;
use std::sync::mpsc::{channel, Receiver, Sender};
use std::sync::Arc;
use std::time::Duration;

/// Default port; the next free one up to `DEFAULT_PORT + 15` is used when it is taken.
pub const DEFAULT_PORT: u16 = 27979;
pub const PROTOCOL: u32 = 1;
/// How long a client waits for a Studio to take its connection, and to answer the first request.
/// An open one does both at once, however busy its window is; the port of a closed one may belong
/// to a program now that does not.
const OPENS_WITHIN: Duration = Duration::from_secs(1);
const HELLO_WITHIN: Duration = Duration::from_secs(5);

/// Folder of the token and port files: `$XDG_DATA_HOME/fluidcraft/control` on Linux,
/// `~/Library/Application Support/FluidCraft/control` on macOS,
/// `%LOCALAPPDATA%\FluidCraft\control` on Windows. `FLUIDCRAFT_CONTROL_DIR` overrides it.
pub fn control_dir() -> PathBuf {
    if let Some(d) = std::env::var_os("FLUIDCRAFT_CONTROL_DIR") {
        return PathBuf::from(d);
    }
    let home = || std::env::var_os("HOME").map(PathBuf::from).unwrap_or_else(std::env::temp_dir);
    if cfg!(windows) {
        std::env::var_os("LOCALAPPDATA").map(PathBuf::from).unwrap_or_else(home).join("FluidCraft").join("control")
    } else if cfg!(target_os = "macos") {
        home().join("Library/Application Support/FluidCraft/control")
    } else {
        std::env::var_os("XDG_DATA_HOME").map(PathBuf::from).unwrap_or_else(|| home().join(".local/share")).join("fluidcraft").join("control")
    }
}

pub fn token_file(port: u16) -> PathBuf {
    control_dir().join(format!("{port}.token"))
}

pub fn port_file() -> PathBuf {
    control_dir().join("current.port")
}

/// The ports with a token file, the newest first: those of the Studios that are open, and of any
/// that ended without taking theirs away.
fn ports_with_a_token() -> Vec<u16> {
    let port = |p: &std::path::Path| p.file_name()?.to_str()?.strip_suffix(".token")?.parse::<u16>().ok();
    let mut found: Vec<(std::time::SystemTime, u16)> =
        std::fs::read_dir(control_dir()).into_iter().flatten().flatten().filter_map(|f| Some((f.metadata().ok()?.modified().ok()?, port(&f.path())?))).collect();
    found.sort_by(|a, b| b.cmp(a));
    found.into_iter().map(|(_, p)| p).collect()
}

fn new_token() -> String {
    let mut b = [0u8; 32];
    getrandom::fill(&mut b).expect("system random source");
    b.iter().map(|x| format!("{x:02x}")).collect()
}

fn write_private(path: &PathBuf, text: &str) -> std::io::Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        let mut f = std::fs::OpenOptions::new().write(true).create(true).truncate(true).mode(0o600).open(path)?;
        f.write_all(text.as_bytes())
    }
    #[cfg(not(unix))]
    std::fs::write(path, text)
}

/// A command for the host to run on its session.
pub struct Job {
    pub kind: JobKind,
    pub reply: Sender<JobResult>,
}

pub enum JobKind {
    Execute { command: String, params: Value },
    /// A handle on the current run, for waiting off the host's thread.
    Watch,
}

pub enum JobResult {
    Done(Result<Output, ApiError>),
    Watch(Option<RunWatch>),
}

/// A command a client ran, for the host's log.
pub struct Done {
    pub command: String,
    pub error: Option<String>,
    /// The object an edit made or changed (its `touched`), so the host can show it.
    pub touched: Option<fluidcraft::case::Touched>,
    /// The tree node the result names (its `node`), such as the part `parts.add` made.
    pub node: Option<String>,
}

impl Job {
    /// Run the job on the host's session.
    pub fn run(self, s: &mut Session) -> Option<Done> {
        let (r, done) = match self.kind {
            JobKind::Execute { command, params } => {
                // commands over the control port come from an agent, not the person at the window
                let by = std::mem::replace(&mut s.history.by, "agent".into());
                let r = crate::execute(s, &command, params);
                s.history.by = by;
                let touched = r.as_ref().ok().and_then(|o| serde_json::from_value(o.json.get("touched")?.clone()).ok());
                let node = r.as_ref().ok().and_then(|o| o.json.get("node")?.as_str().map(str::to_string));
                let done = Done { command, error: r.as_ref().err().map(|e| e.message.clone()), touched, node };
                (JobResult::Done(r), Some(done))
            }
            JobKind::Watch => (JobResult::Watch(s.run.as_ref().map(|r| r.watch())), None),
        };
        let _ = self.reply.send(r);
        done
    }
}

/// The listening control channel of a host.
pub struct Control {
    pub port: u16,
    pub token_path: PathBuf,
    jobs: Receiver<Job>,
}

impl Control {
    /// Listen on `port`, or with `None` on the first free port from [`DEFAULT_PORT`].
    /// `wake` is called when a job arrives (Studio asks for a repaint, so it polls soon).
    pub fn start(port: Option<u16>, wake: Arc<dyn Fn() + Send + Sync>) -> std::io::Result<Control> {
        let ports: Vec<u16> = match port {
            Some(p) => vec![p],
            None => (DEFAULT_PORT..=DEFAULT_PORT + 15).collect(),
        };
        let mut last = None;
        let listener = ports.into_iter().find_map(|p| match TcpListener::bind(SocketAddr::from((Ipv4Addr::LOCALHOST, p))) {
            Ok(l) => Some(l),
            Err(e) => {
                last = Some(e);
                None
            }
        });
        let listener = listener.ok_or_else(|| last.unwrap_or_else(|| std::io::Error::other("no port")))?;
        let port = listener.local_addr()?.port();
        let dir = control_dir();
        std::fs::create_dir_all(&dir)?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            let _ = std::fs::set_permissions(&dir, std::fs::Permissions::from_mode(0o700));
        }
        let token = std::env::var("FLUIDCRAFT_CONTROL_TOKEN").ok().filter(|t| t.len() >= 32).unwrap_or_else(new_token);
        let token_path = token_file(port);
        write_private(&token_path, &token)?;
        write_private(&port_file(), &port.to_string())?;
        let (tx, jobs) = channel();
        let token = Arc::new(token);
        std::thread::Builder::new()
            .name("control".into())
            .spawn(move || {
                for stream in listener.incoming().flatten() {
                    let (tx, token, wake) = (tx.clone(), token.clone(), wake.clone());
                    std::thread::spawn(move || {
                        let _ = serve(stream, &token, &tx, &*wake);
                    });
                }
            })
            .expect("spawn control thread");
        Ok(Control { port, token_path, jobs })
    }

    /// Run the jobs that have arrived and return the commands run. Call it from the host's
    /// thread, e.g. once per frame.
    pub fn poll(&self, s: &mut Session) -> Vec<Done> {
        let mut done = vec![];
        while let Ok(j) = self.jobs.try_recv() {
            done.extend(j.run(s));
        }
        done
    }
}

impl Drop for Control {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.token_path);
        if std::fs::read_to_string(port_file()).ok().as_deref() == Some(&self.port.to_string()) {
            let _ = std::fs::remove_file(port_file());
        }
    }
}

fn ct_eq(a: &str, b: &str) -> bool {
    a.len() == b.len() && a.bytes().zip(b.bytes()).fold(0u8, |acc, (x, y)| acc | (x ^ y)) == 0
}

fn ask(tx: &Sender<Job>, wake: &dyn Fn(), kind: JobKind) -> Result<JobResult, String> {
    let (reply, rx) = channel();
    tx.send(Job { kind, reply }).map_err(|_| "the app is closing".to_string())?;
    wake();
    rx.recv_timeout(Duration::from_secs(600)).map_err(|_| "the app did not answer".to_string())
}

fn output_json(o: Output) -> Value {
    let images: Vec<String> = o.images.iter().map(|p| base64::engine::general_purpose::STANDARD.encode(&p.bytes)).collect();
    json!({"json": o.json, "images": images})
}

fn handle(method: &str, params: Value, tx: &Sender<Job>, wake: &dyn Fn()) -> Result<Value, Value> {
    let err = |code: &str, m: String| json!({"code": code, "message": m});
    match method {
        "control.hello" => Ok(json!({"app": "fluidcraft-studio", "version": env!("CARGO_PKG_VERSION"), "protocol": PROTOCOL})),
        "engine.commands" => Ok(json!(registry().iter().map(|c| json!({"id": c.id, "summary": c.summary, "read_only": c.read_only, "input": c.input_schema()})).collect::<Vec<_>>())),
        "engine.execute" => {
            let command = params.get("command").and_then(Value::as_str).ok_or_else(|| err("bad_params", "engine.execute needs `command`".into()))?.to_string();
            let mut p = params.get("params").cloned().unwrap_or(json!({}));
            if command == "run.status" {
                if let Some(w) = p.get("wait_s").and_then(Value::as_f64) {
                    let until_end = p.get("until_end").and_then(Value::as_bool).unwrap_or(false);
                    if let Ok(JobResult::Watch(Some(watch))) = ask(tx, wake, JobKind::Watch) {
                        crate::commands::wait(&watch, w, until_end);
                    }
                    if let Some(o) = p.as_object_mut() {
                        o.remove("wait_s");
                        o.remove("until_end");
                    }
                }
            }
            let mut run = |params: Value| match ask(tx, wake, JobKind::Execute { command: command.clone(), params }) {
                Ok(JobResult::Done(r)) => r,
                Ok(JobResult::Watch(_)) => unreachable!(),
                Err(e) => Err(ApiError { code: "state", message: e }),
            };
            let r = if command == "mesh.make" { crate::meshjob::make_off_host(&p, &mut run) } else { run(p) };
            r.map(output_json).map_err(|e| json!(e))
        }
        m => Err(err("unknown_method", format!("no method `{m}`"))),
    }
}

fn serve(stream: TcpStream, token: &str, tx: &Sender<Job>, wake: &dyn Fn()) -> std::io::Result<()> {
    stream.set_read_timeout(Some(Duration::from_secs(5)))?;
    let mut out = stream.try_clone()?;
    let mut lines = BufReader::new(stream.try_clone()?);
    let mut authed = false;
    let mut line = String::new();
    loop {
        line.clear();
        if lines.read_line(&mut line)? == 0 {
            return Ok(());
        }
        if line.trim().is_empty() {
            continue;
        }
        let req: Value = match serde_json::from_str(&line) {
            Ok(v) => v,
            Err(e) => {
                writeln!(out, "{}", json!({"id": null, "ok": false, "error": {"code": "bad_request", "message": e.to_string()}}))?;
                continue;
            }
        };
        let id = req.get("id").cloned().unwrap_or(Value::Null);
        if !authed {
            if !req.get("token").and_then(Value::as_str).is_some_and(|t| ct_eq(t, token)) {
                writeln!(out, "{}", json!({"id": id, "ok": false, "error": {"code": "unauthorized", "message": format!("wrong or missing token: read it from {}", control_dir().display())}}))?;
                return Ok(());
            }
            authed = true;
            // once authenticated a connection may stay idle
            stream.set_read_timeout(None)?;
        }
        let method = req.get("method").and_then(Value::as_str).unwrap_or_default();
        let params = req.get("params").cloned().unwrap_or(json!({}));
        let reply = match handle(method, params, tx, wake) {
            Ok(r) => json!({"id": id, "ok": true, "result": r}),
            Err(e) => json!({"id": id, "ok": false, "error": e}),
        };
        writeln!(out, "{reply}")?;
    }
}

/// A client of a host's control channel (the MCP server's bridged mode).
pub struct Client {
    out: TcpStream,
    lines: BufReader<TcpStream>,
    token: Option<String>,
    id: u64,
    pub port: u16,
}

impl Client {
    /// Connect to `port`, or with `None` to the Studio started last that is still open: the one
    /// [`port_file`] names, or when that one is closed the newest of the others.
    pub fn connect(port: Option<u16>) -> Result<Client, String> {
        if let Some(p) = port {
            return Client::on(p);
        }
        let last: Option<u16> = std::fs::read_to_string(port_file()).ok().and_then(|p| p.trim().parse().ok());
        let mut why = format!("no running FluidCraft Studio found ({} is missing)", port_file().display());
        for p in last.into_iter().chain(ports_with_a_token().into_iter().filter(|p| Some(*p) != last)) {
            match Client::on(p) {
                Ok(c) => return Ok(c),
                Err(e) if Some(p) == last => why = e,
                Err(_) => {}
            }
        }
        Err(why)
    }

    /// Connect to `port`. The token is read from the port's token file unless
    /// `FLUIDCRAFT_CONTROL_TOKEN` gives it.
    fn on(port: u16) -> Result<Client, String> {
        let token = match std::env::var("FLUIDCRAFT_CONTROL_TOKEN") {
            Ok(t) => t,
            Err(_) => std::fs::read_to_string(token_file(port)).map_err(|e| format!("{}: {e}", token_file(port).display()))?.trim().to_string(),
        };
        let s = TcpStream::connect_timeout(&SocketAddr::from((Ipv4Addr::LOCALHOST, port)), OPENS_WITHIN).map_err(|e| format!("FluidCraft Studio on port {port}: {e}"))?;
        s.set_read_timeout(Some(HELLO_WITHIN)).map_err(|e| e.to_string())?;
        let lines = BufReader::new(s.try_clone().map_err(|e| e.to_string())?);
        let mut c = Client { out: s, lines, token: Some(token), id: 0, port };
        c.call("control.hello", json!({})).map_err(|e| format!("FluidCraft Studio on port {port}: {}", e["message"].as_str().unwrap_or("refused")))?;
        c.out.set_read_timeout(None).map_err(|e| e.to_string())?;
        Ok(c)
    }

    /// One request; `Ok` is the result, `Err` the error object.
    pub fn call(&mut self, method: &str, params: Value) -> Result<Value, Value> {
        self.id += 1;
        let mut req = json!({"id": self.id, "method": method, "params": params});
        if let Some(t) = self.token.take() {
            req["token"] = json!(t);
        }
        let io = |e: std::io::Error| json!({"code": "io", "message": format!("connection to FluidCraft Studio: {e}")});
        writeln!(self.out, "{req}").map_err(io)?;
        let mut line = String::new();
        if self.lines.read_line(&mut line).map_err(io)? == 0 {
            return Err(json!({"code": "io", "message": "FluidCraft Studio closed the connection"}));
        }
        let v: Value = serde_json::from_str(&line).map_err(|e| json!({"code": "io", "message": e.to_string()}))?;
        if v["ok"] == true {
            Ok(v["result"].clone())
        } else {
            Err(v["error"].clone())
        }
    }
}
