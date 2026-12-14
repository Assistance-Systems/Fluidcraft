// SPDX-License-Identifier: AGPL-3.0-or-later
//! Run the launch calculator on a generic free-fall lifeboat and print the hand-off state.
//! `cargo run -p fluidcraft-motion --example launch [trajectory.csv]`

use fluidcraft_motion::launch::{LaunchParams, LaunchPhase};

fn main() {
    let p = LaunchParams::default();
    let r = match LaunchPhase::solve(&p) {
        Ok(r) => r,
        Err(issues) => {
            for i in issues {
                eprintln!("{:?}: {}", i.severity, i.message);
            }
            std::process::exit(1);
        }
    };
    for e in &r.events {
        println!("t = {:6.3} s  {}", e.t, e.what);
    }
    println!(
        "hand-off: speed {:.2} m/s, path angle {:.1}°, pitch {:.1}°, pitch rate {:.1}°/s, CG at x = {:.2} m, z = {:.2} m",
        r.speed, r.path_angle_deg, r.pitch_deg, r.pitch_rate_deg_s, r.state.pos[0], r.state.pos[2]
    );
    if let Some(path) = std::env::args().nth(1) {
        let mut s = String::from("t,phase,x,z,pitch_deg,vx,vz,pitch_rate_deg_s,contact_force\n");
        for q in &r.trajectory {
            s += &format!("{},{:?},{},{},{},{},{},{},{}\n", q.t, q.phase, q.x, q.z, q.pitch_deg, q.vx, q.vz, q.pitch_rate_deg_s, q.contact_force);
        }
        std::fs::write(&path, s).unwrap();
        println!("trajectory written to {path}");
    }
}
