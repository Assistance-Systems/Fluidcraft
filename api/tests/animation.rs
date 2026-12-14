// SPDX-License-Identifier: AGPL-3.0-or-later
//! Solution-history playback: `scene.show_state` steps a scene through the saved states of a
//! run, and `scene.animate` writes them as PNG frames (and an MP4 when ffmpeg is there).

use fluidcraft_api::{execute, Session};
use serde_json::json;
use std::path::PathBuf;

fn tmp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("fluidcraft-animation-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn run_with_history(dir: &std::path::Path) -> Session {
    let stl = dir.join("ball.stl");
    fluidcraft::stl::write_stl(&stl, &fluidcraft::stl::icosphere([0.0; 3], 0.5, 2)).unwrap();
    let mut s = Session::default();
    execute(&mut s, "geometry.import", json!({"path": stl, "unit": "m"})).unwrap();
    execute(&mut s, "case.set", json!({"cells": 8, "flow_throughs": 0.3, "device": "cpu", "out": dir.join("out")})).unwrap();
    let scene = json!({"name": "Flow", "type": "field", "view": {"type": "iso"}, "displayers": [
        {"name": "Mid plane", "shape": {"type": "section", "origin": [0.0, 0.0, 0.0], "normal": [0.0, 0.0, 1.0]},
         "color": {"type": "field", "field": {"name": "Velocity"}}}
    ]});
    execute(&mut s, "scene.add", json!({"scene": scene})).unwrap();
    execute(&mut s, "run.start", json!({"history_every_s": 0.05})).unwrap();
    let st = execute(&mut s, "run.status", json!({"wait_s": 300, "until_end": true})).unwrap().json;
    assert_eq!(st["state"], "finished", "{st}");
    s
}

#[test]
fn the_time_bar_steps_through_the_saved_states_and_the_scene_follows() {
    let dir = tmp("show");
    let mut s = run_with_history(&dir);
    let n = {
        let l = execute(&mut s, "results.states", json!({})).unwrap().json;
        l["states"].as_array().unwrap().iter().filter(|x| x["kind"] == "fields").count()
    };
    assert!(n >= 2, "the run saved several moments");

    let before = (s.dirty(), s.history.can_undo().map(str::to_string));
    let first = execute(&mut s, "scene.show_state", json!({"scene": "Flow", "state": "first"})).unwrap().json;
    assert_eq!(first["state"], 1);
    assert!(first["of"].as_u64().unwrap() >= 2, "{first}");
    assert_eq!(s.fields().unwrap().step, first["step"].as_u64().unwrap(), "scenes and probes follow");
    let r = execute(&mut s, "scene.render", json!({"scene": "Flow", "width": 320, "height": 200})).unwrap();
    assert_eq!(r.json["step"], first["step"], "the drawing's step follows the state shown");

    let next = execute(&mut s, "scene.show_state", json!({"state": "next"})).unwrap().json;
    assert_eq!(next["state"], 2);
    assert!(next["time_s"].as_f64().unwrap() > first["time_s"].as_f64().unwrap());
    let prev = execute(&mut s, "scene.show_state", json!({"state": "previous"})).unwrap().json;
    assert_eq!(prev["state"], 1);
    let by_number = execute(&mut s, "scene.show_state", json!({"state": 2})).unwrap().json;
    assert_eq!(by_number["step"], next["step"]);
    let by_step = execute(&mut s, "scene.show_state", json!({"step": first["step"]})).unwrap().json;
    assert_eq!(by_step["state"], 1);
    let last = execute(&mut s, "scene.show_state", json!({"state": "last"})).unwrap().json;
    assert_eq!(last["state"], last["of"]);
    // it never goes past the ends
    let again = execute(&mut s, "scene.show_state", json!({"state": "next"})).unwrap().json;
    assert_eq!(again["state"], last["of"]);

    // plain refusals
    let e = execute(&mut s, "scene.show_state", json!({"state": 99})).unwrap_err();
    assert!(e.message.contains("there is no state 99"), "{e}");
    let e = execute(&mut s, "scene.show_state", json!({"state": "sideways"})).unwrap_err();
    assert!(e.message.contains("first, last, next"), "{e}");
    let e = execute(&mut s, "scene.show_state", json!({"scene": "Geometry"})).unwrap_err();
    assert!(e.message.contains("not a field scene"), "{e}");
    let e = execute(&mut s, "scene.show_state", json!({"step": 123456789})).unwrap_err();
    assert!(e.message.contains("the saved steps are"), "{e}");
    // it is view state: the case is unchanged and there is nothing to undo
    assert_eq!((s.dirty(), s.history.can_undo().map(str::to_string)), before, "showing a state does not change the case or add an undo step");
    execute(&mut s, "results.close", json!({})).unwrap();
    assert!(s.opened.is_none());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn an_animation_is_png_frames_and_an_mp4_when_ffmpeg_is_there() {
    let dir = tmp("animate");
    let mut s = run_with_history(&dir);
    let out = dir.join("movie");

    // PNG frames only
    let r = execute(&mut s, "scene.animate", json!({"scene": "Flow", "width": 321, "height": 201, "path": out, "mp4": false})).unwrap().json;
    let n = r["frame_count"].as_u64().unwrap();
    assert!(n >= 2, "{r}");
    assert_eq!((r["width"].as_u64().unwrap(), r["height"].as_u64().unwrap()), (320, 200), "sizes are made even for the video");
    assert!(r["mp4"].is_null(), "{r}");
    for (i, f) in r["frames"].as_array().unwrap().iter().enumerate() {
        let p = PathBuf::from(f["file"].as_str().unwrap());
        assert_eq!(p.file_name().unwrap().to_str().unwrap(), format!("frame_{:04}.png", i + 1));
        let bytes = std::fs::read(&p).unwrap();
        assert_eq!(&bytes[1..4], b"PNG");
    }
    let steps: Vec<u64> = r["frames"].as_array().unwrap().iter().map(|f| f["step"].as_u64().unwrap()).collect();
    assert!(steps.windows(2).all(|w| w[0] < w[1]), "oldest first: {steps:?}");

    // every second state, and a step range
    let out2 = dir.join("every");
    let r2 = execute(&mut s, "scene.animate", json!({"scene": "Flow", "width": 160, "height": 100, "path": out2, "mp4": false, "every": 2})).unwrap().json;
    assert!(r2["frame_count"].as_u64().unwrap() < n || n <= 2, "{r2}");
    let r3 = execute(&mut s, "scene.animate", json!({"scene": "Flow", "width": 160, "height": 100, "path": dir.join("one"), "mp4": false, "from": steps[0], "to": steps[0]})).unwrap().json;
    assert_eq!(r3["frame_count"], 1);

    // ffmpeg missing: the pictures are written and the command says so
    // (a fake ffmpeg stands in for the real one; the real one is used when no fake is set)
    if fluidcraft_api::animation::find_ffmpeg().is_none() {
        let r4 = execute(&mut s, "scene.animate", json!({"scene": "Flow", "width": 160, "height": 100, "path": dir.join("noff")})).unwrap().json;
        assert!(r4["mp4"].is_null());
        let note = r4["notes"][0].as_str().unwrap();
        assert!(note.contains("ffmpeg was not found") && note.contains("frame_%04d.png"), "{note}");
        assert!(dir.join("noff").join("frame_0001.png").is_file());
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let fake = dir.join("fake-ffmpeg");
        // writes its last argument, as ffmpeg writes the output file
        std::fs::write(&fake, "#!/bin/sh\nfor a; do last=$a; done\necho video > \"$last\"\n").unwrap();
        std::fs::set_permissions(&fake, std::fs::Permissions::from_mode(0o755)).unwrap();
        // SAFETY of the environment: this is the only test that sets it
        unsafe { std::env::set_var("FLUIDCRAFT_FFMPEG", &fake) };
        let r5 = execute(&mut s, "scene.animate", json!({"scene": "Flow", "width": 160, "height": 100, "path": dir.join("withff"), "fps": 24})).unwrap().json;
        unsafe { std::env::remove_var("FLUIDCRAFT_FFMPEG") };
        let mp4 = PathBuf::from(r5["mp4"].as_str().unwrap_or_else(|| panic!("{r5}")));
        assert!(mp4.ends_with("animation.mp4") && mp4.is_file(), "{r5}");
    }

    // refusals
    let e = execute(&mut s, "scene.animate", json!({"scene": "Nope", "path": dir.join("x")})).unwrap_err();
    assert!(e.message.contains("there is no scene"), "{e}");
    let e = execute(&mut s, "scene.animate", json!({"scene": "Flow", "path": dir.join("x"), "from": 500, "to": 5})).unwrap_err();
    assert!(e.message.contains("is after"), "{e}");
    let e = execute(&mut s, "scene.animate", json!({"scene": "Flow", "path": dir.join("x"), "from": 99999999})).unwrap_err();
    assert!(e.message.contains("no saved state lies between"), "{e}");
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn nothing_to_play_before_a_run_is_said_plainly() {
    let mut s = Session::default();
    // an empty output folder of its own: the default "out" may hold runs of other tests
    let out = std::env::temp_dir().join(format!("fluidcraft-anim-empty-{}", std::process::id()));
    std::fs::remove_dir_all(&out).ok();
    execute(&mut s, "case.set", json!({"out": out})).unwrap();
    let e = execute(&mut s, "scene.show_state", json!({"state": "first"})).unwrap_err();
    assert!(e.message.contains("no saved states"), "{e}");
    execute(&mut s, "scene.add", json!({"scene": {"name": "F", "type": "field", "view": {"type": "iso"}, "displayers": []}})).unwrap();
    let e = execute(&mut s, "scene.animate", json!({"scene": "F", "path": std::env::temp_dir().join("fluidcraft-anim-none")})).unwrap_err();
    assert!(e.message.contains("no saved states") || e.message.contains("no states") || e.message.contains("output"), "{e}");
}
