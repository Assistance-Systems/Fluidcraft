//! The control channel: a host (as Studio) owns the session and runs jobs between frames; a
//! client drives it with the token from the token file.

use fluidcraft_api::control::{port_file, token_file, Client, Control};
use fluidcraft_api::Session;
use serde_json::json;
use std::io::{BufRead, BufReader, Write};
use std::sync::Arc;

#[test]
fn client_drives_a_host_session() {
    let dir = std::env::temp_dir().join(format!("fluidcraft-control-{}", std::process::id()));
    std::env::set_var("FLUIDCRAFT_CONTROL_DIR", &dir);
    let stl = dir.join("ball.stl");
    std::fs::create_dir_all(&dir).unwrap();
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();

    // the host: one thread that owns the session and polls, as Studio does each frame
    let (port_tx, port_rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let control = Control::start(Some(0), Arc::new(|| {})).unwrap();
        port_tx.send(control.port).unwrap();
        let mut s = Session::default();
        loop {
            control.poll(&mut s);
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
    });
    let port = port_rx.recv().unwrap();
    assert_eq!(std::fs::read_to_string(port_file()).unwrap(), port.to_string());
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(std::fs::metadata(token_file(port)).unwrap().permissions().mode() & 0o777, 0o600);
    }

    // a connection without the token is refused and closed
    let mut raw = std::net::TcpStream::connect(("127.0.0.1", port)).unwrap();
    writeln!(raw, "{}", json!({"id": 1, "method": "control.hello"})).unwrap();
    let mut line = String::new();
    BufReader::new(raw.try_clone().unwrap()).read_line(&mut line).unwrap();
    assert!(line.contains("unauthorized"), "{line}");

    let mut c = Client::connect(None).unwrap();
    assert_eq!(c.port, port);
    let ex = |c: &mut Client, cmd: &str, p: serde_json::Value| c.call("engine.execute", json!({"command": cmd, "params": p}));
    ex(&mut c, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    ex(&mut c, "case.set", json!({"cells": 8, "flow_throughs": 0.1, "device": "cpu"})).unwrap();
    let e = ex(&mut c, "case.set", json!({"cells": 1})).unwrap_err();
    assert_eq!(e["code"], "bad_params");
    ex(&mut c, "run.start", json!({})).unwrap();
    // the wait happens on the connection's thread; a second client keeps working meanwhile
    let st = std::thread::spawn(move || ex(&mut c, "run.status", json!({"wait_s": 120, "until_end": true})).unwrap());
    let mut c2 = Client::connect(Some(port)).unwrap();
    assert!(c2.call("engine.execute", json!({"command": "case.get"})).is_ok());
    let st = st.join().unwrap();
    assert_eq!(st["json"]["state"], "finished", "{st}");
    let pic = c2.call("engine.execute", json!({"command": "scene.render", "params": {"plane": "xy"}})).unwrap();
    assert_eq!(pic["images"].as_array().unwrap().len(), 1);
    assert!(c2.call("engine.commands", json!({})).unwrap().as_array().unwrap().len() > 20);

    // a mesh made with wait_s: the wait happens on the connection's thread too, so the window
    // keeps drawing (and its Cancel can be pressed); the mesh is kept when it is made
    let auto = json!({"name": "Auto", "type": "polyhedral", "source": "automated", "base_size": 0.5});
    c2.call("engine.execute", json!({"command": "mesh.add", "params": {"mesh": auto}})).unwrap();
    let mut c3 = Client::connect(Some(port)).unwrap();
    let made = std::thread::spawn(move || c3.call("engine.execute", json!({"command": "mesh.make", "params": {"mesh": "Auto", "wait_s": 300}})).unwrap());
    assert!(c2.call("engine.execute", json!({"command": "case.get"})).is_ok());
    let made = made.join().unwrap();
    assert_eq!(made["json"]["up_to_date"], true, "{made}");
    let st = c2.call("engine.execute", json!({"command": "mesh.status", "params": {"mesh": "Auto"}})).unwrap();
    assert_eq!((&st["json"]["generated"], st["json"].get("meshing")), (&json!(true), None), "{st}");

    // a second window is the one a client finds, until it is closed: then the first again, also
    // when the second ended without taking its files away
    let second = Control::start(Some(0), Arc::new(|| {})).unwrap();
    assert_ne!(second.port, port);
    assert_eq!(Client::connect(None).unwrap().port, second.port);
    drop(second);
    assert!(!port_file().exists());
    assert_eq!(Client::connect(None).unwrap().port, port);
    let gone = std::net::TcpListener::bind(("127.0.0.1", 0)).unwrap().local_addr().unwrap().port();
    std::fs::write(port_file(), gone.to_string()).unwrap();
    std::fs::write(token_file(gone), "of a window that crashed").unwrap();
    assert_eq!(Client::connect(None).unwrap().port, port);
    // and with none open, the message is about the one that was
    std::fs::remove_file(token_file(port)).unwrap();
    let why = Client::connect(None).err().unwrap();
    assert!(why.contains(&format!("port {gone}")), "{why}");
    std::fs::remove_dir_all(&dir).ok();
}
