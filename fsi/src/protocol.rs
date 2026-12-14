// SPDX-License-Identifier: AGPL-3.0-or-later
//! The FluidCraft FSI exchange protocol, version 1: how FluidCraft and an external structural
//! solver (FieldCraft, CalculiX through an adapter, an in-house FE code) couple. The full
//! description for implementers is in docs/models/fsi.md; in short:
//!
//! - **Transport**: one JSON object per line (UTF-8, `\n`-terminated) over a TCP connection
//!   (FluidCraft listens or connects) or over the standard input and output of a process
//!   FluidCraft starts. Every message has a `"type"`.
//! - **Units**: SI, global axes of the case. Positions and displacements in m, forces in N.
//! - **Handshake**: FluidCraft sends `hello` (`protocol` = "fluidcraft-fsi", `version` = 1);
//!   the structural solver answers `hello` with the same protocol and version, then
//!   `interface` with its wet-surface nodes (positions as built).
//! - **Each time step**: FluidCraft sends `begin_step` (`step`, `time` at the end of the step,
//!   `dt`, or null for a static solve). Then, once per coupling iteration, `loads` (one force per
//!   node), which the structural solver answers with `displacements` (one per node, from the
//!   position as built, at the end of the step). Every `loads` of a step is solved from the
//!   state at the start of that step. Finally `end_step`: the structural solver accepts its last
//!   solution and answers `step_done`.
//! - **End**: `stop` (with a reason); no answer. Either side may send `error` (with a
//!   `message`) instead of the message expected; the other stops with it.
//!
//! FluidCraft maps the fluid's face forces to the nodes (radial basis functions, conserving
//! force and moment) and the node displacements back to the fluid's surface and mesh, so the
//! structural solver only ever sees its own nodes. [`serve`] is a reference implementation of
//! the structural side; the tests run it with the beam model.

use crate::structure::{StructuralSolver, V3};
use crate::transfer::{weights, Mapping, Transfer};
use fluidcraft_case::checkpoint::{CheckpointError, Reader, Writer};
use fluidcraft_case::fsi::{ExternalSpec, Transport};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::io::{BufRead, BufReader, Write};
use std::sync::mpsc::{Receiver, RecvTimeoutError};
use std::time::Duration;

pub const PROTOCOL: &str = "fluidcraft-fsi";
pub const VERSION: u32 = 1;

/// One message of the protocol.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Message {
    Hello {
        protocol: String,
        version: u32,
        /// Name and version of the program, e.g. "FluidCraft 0.10.0".
        solver: String,
        /// The coupling's name in the FluidCraft case (FluidCraft's hello only).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        coupling: Option<String>,
    },
    /// The structural solver's wet-surface nodes, m, as built.
    Interface {
        nodes: Vec<V3>,
    },
    BeginStep {
        step: u64,
        /// Time at the end of the step, s.
        time: f64,
        /// Step, s; null: a static solve (steady flow).
        dt: Option<f64>,
    },
    /// Force on each node, N.
    Loads {
        step: u64,
        iteration: u32,
        forces: Vec<V3>,
    },
    /// Displacement of each node from where it was built, m.
    Displacements {
        step: u64,
        iteration: u32,
        displacements: Vec<V3>,
        /// Values the structural solver wants recorded (stress, strain energy, ...).
        #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
        monitors: BTreeMap<String, f64>,
    },
    EndStep {
        step: u64,
        converged: bool,
    },
    StepDone {
        step: u64,
    },
    Stop {
        reason: String,
    },
    Error {
        message: String,
    },
}

/// A line-based message channel over any transport. Lines are read on a thread of their own,
/// so every receive can time out.
pub struct Channel {
    lines: Receiver<std::io::Result<String>>,
    writer: Box<dyn Write + Send>,
    child: Option<std::process::Child>,
    pub timeout: Duration,
    /// Messages seen, for the log.
    pub received: usize,
}

impl Channel {
    /// A channel over a reader and a writer.
    pub fn new(reader: impl std::io::Read + Send + 'static, writer: impl Write + Send + 'static, timeout: Duration) -> Channel {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let mut r = BufReader::new(reader);
            loop {
                let mut line = String::new();
                match r.read_line(&mut line) {
                    Ok(0) => break,
                    Ok(_) => {
                        if !line.trim().is_empty() && tx.send(Ok(line)).is_err() {
                            break;
                        }
                    }
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        break;
                    }
                }
            }
        });
        Channel { lines: rx, writer: Box::new(writer), child: None, timeout, received: 0 }
    }

    /// Over a TCP connection.
    pub fn tcp(stream: std::net::TcpStream, timeout: Duration) -> Result<Channel, String> {
        let _ = stream.set_nodelay(true);
        let r = stream.try_clone().map_err(|e| e.to_string())?;
        Ok(Channel::new(r, stream, timeout))
    }

    /// Listen at `address` and take the first connection, waiting at most `timeout`.
    pub fn listen(address: &str, timeout: Duration) -> Result<Channel, String> {
        let l = std::net::TcpListener::bind(address).map_err(|e| format!("cannot listen at {address} for the structural solver: {e}"))?;
        Channel::accept(&l, timeout)
    }

    /// Take the first connection on `l`, waiting at most `timeout`.
    pub fn accept(l: &std::net::TcpListener, timeout: Duration) -> Result<Channel, String> {
        l.set_nonblocking(true).map_err(|e| e.to_string())?;
        let end = std::time::Instant::now() + timeout;
        loop {
            match l.accept() {
                Ok((s, _)) => {
                    s.set_nonblocking(false).map_err(|e| e.to_string())?;
                    return Channel::tcp(s, timeout);
                }
                Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                    if std::time::Instant::now() > end {
                        return Err(format!(
                            "the structural solver did not connect to {} within {:.0} s",
                            l.local_addr().map(|a| a.to_string()).unwrap_or_default(),
                            timeout.as_secs_f64()
                        ));
                    }
                    std::thread::sleep(Duration::from_millis(20));
                }
                Err(e) => return Err(e.to_string()),
            }
        }
    }

    /// Connect to a structural solver listening at `address`, retrying until `timeout`.
    pub fn connect(address: &str, timeout: Duration) -> Result<Channel, String> {
        let end = std::time::Instant::now() + timeout;
        loop {
            match std::net::TcpStream::connect(address) {
                Ok(s) => return Channel::tcp(s, timeout),
                Err(e) if std::time::Instant::now() > end => return Err(format!("cannot connect to the structural solver at {address}: {e}")),
                Err(_) => std::thread::sleep(Duration::from_millis(100)),
            }
        }
    }

    /// Start `command` and talk over its standard input and output.
    pub fn spawn(command: &str, args: &[String], timeout: Duration) -> Result<Channel, String> {
        let mut child = std::process::Command::new(command)
            .args(args)
            .stdin(std::process::Stdio::piped())
            .stdout(std::process::Stdio::piped())
            .spawn()
            .map_err(|e| format!("cannot start the structural solver \"{command}\": {e}"))?;
        let stdin = child.stdin.take().ok_or("no standard input")?;
        let stdout = child.stdout.take().ok_or("no standard output")?;
        let mut ch = Channel::new(stdout, stdin, timeout);
        ch.child = Some(child);
        Ok(ch)
    }

    pub fn send(&mut self, m: &Message) -> Result<(), String> {
        let line = serde_json::to_string(m).map_err(|e| e.to_string())?;
        writeln!(self.writer, "{line}").and_then(|_| self.writer.flush()).map_err(|e| format!("the structural solver closed the connection: {e}"))
    }

    /// The next message; an `error` from the other side comes back as `Err`.
    pub fn recv(&mut self) -> Result<Message, String> {
        let line = match self.lines.recv_timeout(self.timeout) {
            Ok(Ok(l)) => l,
            Ok(Err(e)) => return Err(format!("reading from the structural solver failed: {e}")),
            Err(RecvTimeoutError::Timeout) => return Err(format!("the structural solver did not answer within {:.0} s", self.timeout.as_secs_f64())),
            Err(RecvTimeoutError::Disconnected) => return Err("the structural solver closed the connection".into()),
        };
        self.received += 1;
        match serde_json::from_str::<Message>(&line) {
            Ok(Message::Error { message }) => Err(format!("the structural solver reports: {message}")),
            Ok(m) => Ok(m),
            Err(e) => Err(format!("the structural solver sent a message FluidCraft does not understand ({e}): {}", line.trim())),
        }
    }
}

impl Drop for Channel {
    fn drop(&mut self) {
        if let Some(c) = self.child.as_mut() {
            // give it a moment to finish after `stop`, then make sure it is gone
            for _ in 0..50 {
                if matches!(c.try_wait(), Ok(Some(_))) {
                    return;
                }
                std::thread::sleep(Duration::from_millis(20));
            }
            let _ = c.kill();
            let _ = c.wait();
        }
    }
}

fn unexpected(want: &str, got: &Message) -> String {
    format!("the structural solver sent {got:?} where FluidCraft expected {want}")
}

/// An external structural solver behind the protocol, as a [`StructuralSolver`] whose unknowns
/// are its nodes' displacements (3 per node).
pub struct ExternalStructure {
    ch: Channel,
    pub peer: String,
    pub nodes: Vec<V3>,
    step: u64,
    iteration: u32,
    time: f64,
    accepted: Vec<f64>,
    trial: Vec<f64>,
    pub monitors: BTreeMap<String, f64>,
}

fn flat(v: &[V3]) -> Vec<f64> {
    v.iter().flat_map(|x| x.iter().copied()).collect()
}

fn unflat(v: &[f64]) -> Vec<V3> {
    v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect()
}

impl ExternalStructure {
    /// Open the connection the case describes and do the handshake.
    pub fn open(spec: &ExternalSpec, coupling: &str) -> Result<ExternalStructure, String> {
        let t = Duration::from_secs_f64(spec.timeout.max(0.001));
        let ch = match &spec.transport {
            Transport::Listen { address } => Channel::listen(address, t)?,
            Transport::Connect { address } => Channel::connect(address, t)?,
            Transport::Process { command, args } => Channel::spawn(command, args, t)?,
        };
        ExternalStructure::handshake(ch, coupling)
    }

    /// The handshake over an open channel.
    pub fn handshake(mut ch: Channel, coupling: &str) -> Result<ExternalStructure, String> {
        ch.send(&Message::Hello { protocol: PROTOCOL.into(), version: VERSION, solver: format!("FluidCraft {}", env!("CARGO_PKG_VERSION")), coupling: Some(coupling.into()) })?;
        let peer = match ch.recv()? {
            Message::Hello { protocol, version, solver, .. } => {
                if protocol != PROTOCOL || version != VERSION {
                    let m = format!("the structural solver speaks {protocol} version {version}; FluidCraft speaks {PROTOCOL} version {VERSION}");
                    let _ = ch.send(&Message::Error { message: m.clone() });
                    return Err(m);
                }
                solver
            }
            m => return Err(unexpected("hello", &m)),
        };
        let nodes = match ch.recv()? {
            Message::Interface { nodes } if !nodes.is_empty() => nodes,
            Message::Interface { .. } => return Err("the structural solver sent no interface nodes".into()),
            m => return Err(unexpected("interface", &m)),
        };
        let n = 3 * nodes.len();
        Ok(ExternalStructure { ch, peer, nodes, step: 0, iteration: 0, time: 0.0, accepted: vec![0.0; n], trial: vec![0.0; n], monitors: BTreeMap::new() })
    }
}

impl StructuralSolver for ExternalStructure {
    fn name(&self) -> String {
        format!("{} over the FSI protocol, {} nodes", self.peer, self.nodes.len())
    }
    fn dofs(&self) -> usize {
        3 * self.nodes.len()
    }
    fn transfer(&self, points: &[V3], mapping: Mapping) -> Result<Transfer, String> {
        Ok(Transfer::from_weights(self.nodes.len(), &weights(&self.nodes, points, mapping)?))
    }
    fn begin_step(&mut self, dt: Option<f64>) -> Result<(), String> {
        self.step += 1;
        self.iteration = 0;
        self.time += dt.unwrap_or(0.0);
        self.trial = self.accepted.clone();
        self.ch.send(&Message::BeginStep { step: self.step, time: self.time, dt })
    }
    fn solve(&mut self, forces: &[f64]) -> Result<Vec<f64>, String> {
        self.iteration += 1;
        self.ch.send(&Message::Loads { step: self.step, iteration: self.iteration, forces: unflat(forces) })?;
        match self.ch.recv()? {
            Message::Displacements { step, displacements, monitors, .. } if step == self.step => {
                if displacements.len() != self.nodes.len() {
                    return Err(format!("the structural solver sent {} displacements for {} nodes", displacements.len(), self.nodes.len()));
                }
                self.trial = flat(&displacements);
                if self.trial.iter().any(|x| !x.is_finite()) {
                    return Err("the structural solver sent a displacement that is not a number".into());
                }
                self.monitors = monitors;
                Ok(self.trial.clone())
            }
            m => Err(unexpected(&format!("displacements of step {}", self.step), &m)),
        }
    }
    fn end_step(&mut self) -> Result<(), String> {
        self.ch.send(&Message::EndStep { step: self.step, converged: true })?;
        match self.ch.recv()? {
            Message::StepDone { step } if step == self.step => {
                self.accepted = self.trial.clone();
                Ok(())
            }
            m => Err(unexpected(&format!("step_done of step {}", self.step), &m)),
        }
    }
    fn displacement(&self) -> Vec<f64> {
        self.accepted.clone()
    }
    fn save(&self, w: &mut Writer) {
        w.u64("step", self.step);
        w.f64("time", self.time);
        w.f64s("d", &self.accepted);
    }
    fn load(&mut self, r: &mut Reader) -> Result<(), CheckpointError> {
        self.step = r.u64("step")?;
        self.time = r.f64("time")?;
        r.f64s_into("d", &mut self.accepted)?;
        self.trial = self.accepted.clone();
        Ok(())
    }
    fn finish(&mut self, reason: &str) {
        let _ = self.ch.send(&Message::Stop { reason: reason.into() });
    }
}

/// A structural model seen through nodes: its unknowns are the nodes' displacements, as an
/// external FE solver's are. The reference client serves the built-in models this way.
pub struct NodeView<S: StructuralSolver> {
    pub inner: S,
    pub nodes: Vec<V3>,
    map: Transfer,
}

impl<S: StructuralSolver> NodeView<S> {
    pub fn new(inner: S, nodes: Vec<V3>) -> Result<NodeView<S>, String> {
        let map = inner.transfer(&nodes, Mapping::Rbf)?;
        Ok(NodeView { inner, nodes, map })
    }

    /// Solve for node forces; node displacements.
    pub fn solve_nodes(&mut self, forces: &[V3]) -> Result<Vec<V3>, String> {
        let q = self.inner.solve(&self.map.forces(forces))?;
        Ok(self.map.displacements(&q))
    }
}

/// The structural side of the protocol: serve `model` at its `nodes` over `ch` until FluidCraft
/// sends `stop` or closes the connection. A reference for implementers, used by the tests.
pub fn serve<S: StructuralSolver>(model: &mut NodeView<S>, ch: &mut Channel, name: &str) -> Result<(), String> {
    match ch.recv()? {
        Message::Hello { protocol, version, .. } if protocol == PROTOCOL && version == VERSION => {}
        Message::Hello { protocol, version, .. } => {
            let m = format!("{name} speaks {PROTOCOL} version {VERSION}, not {protocol} version {version}");
            ch.send(&Message::Error { message: m.clone() })?;
            return Err(m);
        }
        m => return Err(unexpected("hello", &m)),
    }
    ch.send(&Message::Hello { protocol: PROTOCOL.into(), version: VERSION, solver: name.into(), coupling: None })?;
    ch.send(&Message::Interface { nodes: model.nodes.clone() })?;
    let mut step = 0;
    loop {
        let m = match ch.recv() {
            Ok(m) => m,
            Err(e) if e.contains("closed") => return Ok(()),
            Err(e) => return Err(e),
        };
        match m {
            Message::BeginStep { step: s, dt, .. } => {
                step = s;
                model.inner.begin_step(dt)?;
            }
            Message::Loads { step: s, iteration, forces } if s == step => match model.solve_nodes(&forces) {
                Ok(d) => ch.send(&Message::Displacements { step, iteration, displacements: d, monitors: BTreeMap::new() })?,
                Err(e) => {
                    ch.send(&Message::Error { message: e.clone() })?;
                    return Err(e);
                }
            },
            Message::EndStep { step: s, .. } if s == step => {
                model.inner.end_step()?;
                ch.send(&Message::StepDone { step })?;
            }
            Message::Stop { .. } => return Ok(()),
            other => {
                let e = format!("{name} did not expect {other:?}");
                ch.send(&Message::Error { message: e.clone() })?;
                return Err(e);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::beam::Beam;
    use fluidcraft_case::fsi::{BeamSpec, BeamSupport};

    pub fn flag() -> BeamSpec {
        BeamSpec {
            root: [0.0; 3],
            tip: [0.4, 0.0, 0.0],
            normal: [0.0, 1.0, 0.0],
            support: BeamSupport::Cantilever,
            elements: 8,
            youngs_modulus: 2.0e6,
            poisson_ratio: 0.4,
            density: 1000.0,
            area: 0.02 * 0.05,
            second_moment: [0.05 * 0.02f64.powi(3) / 12.0, 0.02 * 0.05f64.powi(3) / 12.0],
            torsion_constant: None,
            damping_ratio: 0.0,
        }
    }

    /// Nodes on both faces of the flag.
    pub fn flag_nodes() -> Vec<V3> {
        (0..=8).flat_map(|i| [[0.05 * i as f64, 0.01, 0.0], [0.05 * i as f64, -0.01, 0.0]]).collect()
    }

    #[test]
    fn messages_read_back() {
        let m = Message::Displacements { step: 3, iteration: 2, displacements: vec![[0.1, 0.2, 0.3]], monitors: BTreeMap::new() };
        let s = serde_json::to_string(&m).unwrap();
        assert_eq!(s, r#"{"type":"displacements","step":3,"iteration":2,"displacements":[[0.1,0.2,0.3]]}"#);
        assert_eq!(serde_json::from_str::<Message>(&s).unwrap(), m);
        let b: Message = serde_json::from_str(r#"{"type":"begin_step","step":1,"time":0.01,"dt":null}"#).unwrap();
        assert_eq!(b, Message::BeginStep { step: 1, time: 0.01, dt: None });
    }

    #[test]
    fn reference_client_over_tcp_matches_the_model_in_process() {
        let l = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = l.local_addr().unwrap().to_string();
        let server = std::thread::spawn(move || {
            let mut ch = Channel::connect(&addr, Duration::from_secs(10)).unwrap();
            let mut model = NodeView::new(Beam::new(&flag()).unwrap(), flag_nodes()).unwrap();
            serve(&mut model, &mut ch, "reference beam").unwrap();
        });
        let ch = Channel::accept(&l, Duration::from_secs(10)).unwrap();
        let mut ext = ExternalStructure::handshake(ch, "Flag").unwrap();
        assert_eq!(ext.nodes, flag_nodes());
        assert!(ext.name().contains("reference beam"));
        let mut local = NodeView::new(Beam::new(&flag()).unwrap(), flag_nodes()).unwrap();
        // a few steps with two "coupling iterations" each and a load that follows the motion
        let mut d_ext = vec![0.0; ext.dofs()];
        for step in 0..4 {
            ext.begin_step(Some(0.01)).unwrap();
            local.inner.begin_step(Some(0.01)).unwrap();
            for it in 0..2 {
                let f: Vec<V3> = flag_nodes().iter().enumerate().map(|(i, p)| [0.0, 0.5 * p[0] - 2.0 * d_ext[3 * i + 1], 0.1 * (step + it) as f64]).collect();
                d_ext = ext.solve(&flat(&f)).unwrap();
                let d_loc = flat(&local.solve_nodes(&f).unwrap());
                // JSON numbers are printed shortest-round-trip; reading them back may differ in
                // the last bit
                for (a, b) in d_ext.iter().zip(&d_loc) {
                    assert!((a - b).abs() <= 1e-12 * b.abs().max(1e-9), "the protocol carries the numbers: {a} vs {b}");
                }
            }
            ext.end_step().unwrap();
            local.inner.end_step().unwrap();
        }
        assert!(d_ext.iter().any(|x| x.abs() > 1e-6), "the flag moved");
        ext.finish("done");
        server.join().unwrap();
    }

    #[test]
    fn a_wrong_version_is_refused_with_a_clear_message() {
        let l = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = l.local_addr().unwrap().to_string();
        let peer = std::thread::spawn(move || {
            let mut ch = Channel::connect(&addr, Duration::from_secs(10)).unwrap();
            let _ = ch.recv();
            ch.send(&Message::Hello { protocol: PROTOCOL.into(), version: 7, solver: "future".into(), coupling: None }).unwrap();
            let _ = ch.recv();
        });
        let ch = Channel::accept(&l, Duration::from_secs(10)).unwrap();
        let e = ExternalStructure::handshake(ch, "Flag").err().unwrap();
        assert!(e.contains("version 7"), "{e}");
        peer.join().unwrap();
    }
}
