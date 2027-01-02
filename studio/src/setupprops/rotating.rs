// SPDX-License-Identifier: AGPL-3.0-or-later
//! Rotating machinery in the setup panels: a rotating zone's axis, which way it turns, its rotor
//! motion (frozen rotor or sliding mesh, with what a sliding mesh needs and the degrees it turns
//! per time step), the walls that turn with it and a torque report; and a no-slip wall's motion
//! (at rest, turning with a rotating zone, or turning on its own about an axis). In a
//! free-surface physics the panel says how the treatment takes the surface and whether the
//! still water level runs through the zone. Every change is a command: `zone.set`,
//! `boundary.motion`, `report.add`.

use super::{text, Panel};
use crate::setuptree::SetupNode;
use crate::tree::Command;
use eframe::egui::{self, RichText};
use fluidcraft_case::rotation::{degrees_per_step, rotating_zones, sliding_time_step, RotatingMode, WallMotion, SLIDING_DEGREES_PER_STEP_RANGE, SLIDING_SETTLING_REVOLUTIONS};
use fluidcraft_case::setup::{Boundary, BoundaryKind, Region, Setup, Time, ZoneShape};
use fluidcraft_case::units::{written, Dim};
use fluidcraft_case::zones::{PhysicsZone, Rotating, ZoneModel};
use serde_json::{json, Value};

/// The choices of a zone model's word setting, as (value, label, why it cannot be picked):
/// a rotating zone's `mode`. None for settings that are not a choice.
pub fn setting_choices(key: &str) -> Option<Vec<(String, String, Option<String>)>> {
    match key {
        "mode" => Some(RotatingMode::ALL.iter().map(|m| (m.id().to_string(), m.label().to_string(), None)).collect()),
        _ => None,
    }
}

/// "(x, y, z)" with short numbers.
fn point(v: [f64; 3]) -> String {
    let n = |x: f64| {
        let s = format!("{:.4}", if x.abs() < 1e-12 { 0.0 } else { x });
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    };
    format!("({}, {}, {})", n(v[0]), n(v[1]), n(v[2]))
}

/// Which way a rate in rpm turns, in plain words.
fn turning(rpm: f64) -> String {
    let way = if rpm >= 0.0 { "counter-clockwise" } else { "clockwise" };
    format!(
        "{way} seen from the tip of the axis looking back at its origin (right-hand rule: thumb along the axis, fingers curl the way it turns), ω = {:.4} rad/s",
        rpm.abs() * std::f64::consts::TAU / 60.0
    )
}

/// `x` to four significant digits, without trailing zeros.
fn short(x: f64) -> String {
    if x == 0.0 || !x.is_finite() {
        return format!("{x}");
    }
    let digits = (3 - x.abs().log10().floor() as i32).max(0) as usize;
    let t = format!("{x:.digits$}");
    if t.contains('.') {
        t.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        t
    }
}

/// How a row of the rotor motion reads.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Tone {
    /// A value.
    Plain,
    /// Advice in small print.
    Weak,
    /// Outside what is recommended.
    Warn,
    /// What stops the run.
    Problem,
}

/// The rows a rotating zone's panel shows about its rotor motion, as (label, text, tone): for a
/// frozen rotor, what a sliding mesh would do; for a sliding mesh, the time step that turns it 1°,
/// the degrees it turns per time step of its region's physics, and what it still needs. In a
/// free-surface physics, first how the treatment takes the surface ([`surface_rows`]).
fn motion_rows(s: &Setup, reg: &Region, shape: &ZoneShape, r: &Rotating) -> Vec<(&'static str, String, Tone)> {
    let mut v = surface_rows(s, reg, shape, r);
    if r.mode != RotatingMode::SlidingMesh {
        v.push(("", "A frozen rotor holds the blades in one position: a steady run. A sliding mesh turns the rotor's mesh past the stator through time; it needs a transient run and the rotor meshed apart, joined to the stator by a mesh interface.".to_string(), Tone::Weak));
        return v;
    }
    let phys = s.physics.by_name(&reg.physics);
    if r.rpm.is_finite() && r.rpm != 0.0 {
        v.push(("Time step for 1°", format!("{} s (Δt = 1/(6 × rpm), 360 steps per revolution)", short(sliding_time_step(r.rpm))), Tone::Plain));
    }
    match phys {
        Some(p) if p.time != Time::Transient => {
            v.push(("", format!("A sliding mesh runs through time: set physics \"{}\" to transient.", p.name), Tone::Problem));
        }
        Some(p) if p.time_step.value > 0.0 && r.rpm != 0.0 => {
            let deg = degrees_per_step(r.rpm, p.time_step.value);
            let (low, high) = SLIDING_DEGREES_PER_STEP_RANGE;
            let how = if p.time_step.locked { "set by hand" } else { "automatic" };
            let tone = if deg > high || deg < low { Tone::Warn } else { Tone::Plain };
            v.push((
                "Turns per time step",
                format!("{}° ({} steps per revolution, time step {} s {how}; {low}° to {high}° recommended)", short(deg), short(360.0 / deg), short(p.time_step.value)),
                tone,
            ));
        }
        Some(_) => v.push(("Turns per time step", "at most 1° (the time step follows the Courant number)".to_string(), Tone::Plain)),
        None => {}
    }
    if reg.interfaces.is_empty() {
        v.push(("", "No mesh interface in this region: mesh the rotor apart, inside a surface of revolution about the axis (a cylinder in the gap, closed by discs), and join it to the stator with a mesh interface (Periodic pairs and interfaces).".to_string(), Tone::Problem));
    } else {
        v.push((
            "",
            format!("Start from a converged frozen-rotor run (run it frozen and steady, then continue from its restart file), and let the rotor turn at least {SLIDING_SETTLING_REVOLUTIONS} revolutions before averaging."),
            Tone::Weak,
        ));
    }
    v
}

/// The rows of a rotating zone (shape `shape`) in a free-surface physics: which treatment applies
/// and how it takes the surface, and a warning when the still water level runs through the zone
/// (the advisor's `bp.physics.frozen_rotor_free_surface` and `bp.physics.sliding_free_surface`).
fn surface_rows(s: &Setup, reg: &Region, shape: &ZoneShape, r: &Rotating) -> Vec<(&'static str, String, Tone)> {
    let Some(p) = s.physics.by_name(&reg.physics).filter(|p| p.free_surface()) else { return vec![] };
    let place = fluidcraft_advisor::RotorSurface::of(shape, p, reg);
    let crossing = place.crossing().map(|l| {
        format!(
            "The still water level ({}) runs through this zone (from {} to {} against gravity): ",
            written(l, "m", short),
            written(place.bottom, "m", short),
            written(place.top, "m", short)
        )
    });
    match r.mode {
        RotatingMode::FrozenRotor => {
            let mut v = vec![(
                "With the free surface",
                "Frozen rotor: the zone's flow is solved in the rotor's frame, with the Coriolis and centrifugal forces of the mixture's density balanced against the pressure, and the liquid moves with the flow relative to the rotor. It holds the surface steady in the rotor's frame: suited to a zone the surface does not reach, or to a surface round about the axis (a closed tank turning as a whole, the vortex of an unbaffled tank).".to_string(),
                Tone::Plain,
            )];
            if let Some(c) = crossing {
                v.push((
                    "",
                    format!("{c}a surface the blades disturb as they pass is frozen to the rotor. Keep the zone clear of the surface, or slide the rotor (sliding mesh)."),
                    Tone::Warn,
                ));
            }
            v
        }
        RotatingMode::SlidingMesh => {
            let mut v = vec![(
                "With the free surface",
                "Sliding mesh: the rotor's cells turn every time step and are glued to the tank's again; the liquid crosses the interface's new pieces conservatively, its fraction bounded, and the mesh's own motion is taken out of the flux that carries it. The time step keeps the free surface's Courant number and turns the rotor at most 1°.".to_string(),
                Tone::Plain,
            )];
            if let Some(c) = crossing {
                v.push((
                    "",
                    format!("{c}the surface will run through the sliding interface and be smeared there. Keep the rotor's zone, and its interface, clear of the surface."),
                    Tone::Warn,
                ));
            }
            v
        }
    }
}

/// The case surfaces of the walls that turn with zone `zone` of region `region` (a boundary
/// bound by its own name gives that name), for a report on them.
fn rotor_surfaces(walls: &[&Boundary]) -> Vec<String> {
    walls.iter().flat_map(|b| if b.surfaces.is_empty() { vec![b.name.clone()] } else { b.surfaces.clone() }).collect()
}

impl Panel<'_> {
    /// The rows of a rotating zone after its settings: the axis in use, which way it turns, the
    /// walls that turn with it and a button that adds a torque report on them.
    pub(super) fn rotating_zone(&mut self, ui: &mut egui::Ui, region: &str, z: &PhysicsZone) {
        let ZoneModel::Rotating(r) = &z.model else { return };
        let Some(reg) = self.s.regions.by_name(region) else { return };
        let own = r.origin.is_some() && r.axis.is_some();
        match r.axis_of(&z.shape) {
            Some((o, a)) => {
                let from = if own { "set here" } else { "from the zone's cylinder" };
                text(ui, "Axis in use", format!("through {} along {}, {from}", point(o), point(a)));
            }
            None => text(ui, "Axis in use", RichText::new("none: give the zone an axis of its own, or make it a cylinder").color(crate::preflight::ERR)),
        }
        crate::app::field(ui, "");
        crate::app::in_row(ui, |ui| {
            if !own && r.axis_of(&z.shape).is_some() && ui.button("Set the axis here").on_hover_text("Give the zone an axis of its own, starting from the one in use").clicked() {
                self.change("rotor.axis_here", json!(true));
            }
            if (r.origin.is_some() || r.axis.is_some()) && matches!(z.shape, ZoneShape::Cylinder { .. }) && ui.button("Use the cylinder's axis").clicked() {
                self.change("rotor.axis_auto", json!(true));
            }
        });
        ui.end_row();
        text(ui, "Turns", turning(r.rpm));
        for (label, t, tone) in motion_rows(self.s, reg, &z.shape, r) {
            let t = RichText::new(t);
            text(
                ui,
                label,
                match tone {
                    Tone::Plain => t,
                    Tone::Weak => t.weak(),
                    Tone::Warn => t.color(crate::preflight::WARN),
                    Tone::Problem => t.color(crate::preflight::ERR),
                },
            );
        }
        let walls: Vec<&Boundary> = reg.boundaries.iter().filter(|b| matches!(&b.motion, Some(WallMotion::WithZone { zone }) if *zone == z.name)).collect();
        self.links(ui, "Walls that turn with it", walls.iter().map(|b| (b.name.clone(), SetupNode::Boundary(region.into(), b.name.clone()))).collect());
        if walls.is_empty() {
            text(ui, "", RichText::new("No wall turns with this zone yet: give the rotor's walls (blades, hub) the wall motion \"Rotates with a rotating zone\" (Wall moves).").weak());
        }
        if let (Some(spin), false) = (r.spin(&z.shape), walls.is_empty()) {
            crate::app::field(ui, "");
            let tip = "A report of the torque of the fluid on these walls about the zone's axis, N·m, through the run (positive by the right-hand rule; the shaft power is minus the torque times ω)";
            if ui.button("Add torque report").on_hover_text(tip).clicked() {
                let report = json!({"name": format!("Torque on {}", z.name), "surfaces": rotor_surfaces(&walls), "type": "moment", "axis": spin.axis, "about": spin.origin});
                self.out.commands.push(Command::Exec("report.add".into(), json!({ "report": report })));
            }
            ui.end_row();
        }
    }

    /// A wall's motion ("Wall moves"): fixed, sliding at a velocity (a belt, a lid, a moving
    /// ground), turning with a rotating zone of its region, or turning on its own about an axis
    /// (a shaft, a rotating cylinder or disk). The −Z face of the domain also gets the shortcut
    /// "Moving ground at the free-stream speed".
    pub(super) fn wall_motion(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        if !matches!(b.kind, BoundaryKind::Wall { .. }) && b.motion.is_none() {
            return;
        }
        let Some(reg) = self.s.regions.by_name(region) else { return };
        if matches!(b.kind, BoundaryKind::Wall { slip: true }) && b.motion.is_none() {
            // a slip wall has no friction to move with; the shortcut turns it into a moving ground
            self.moving_ground_button(ui, region, b);
            return;
        }
        let zones = rotating_zones(reg);
        let no_zone = match (super::lattice_region(self.c, region), zones.is_empty()) {
            (true, _) => Some("the lattice Boltzmann solver has no rotating zones: choose the finite-volume solver for a rotor with blades"),
            (false, true) => Some("the region has no rotating zone: add a rotating frame around the rotor first"),
            _ => None,
        }
        .map(String::from);
        let options = [
            ("none", "Fixed", None),
            ("slides", "Slides (belt, lid, moving ground)", None),
            ("rotating", "Rotates about an axis", None),
            ("with_zone", "Rotates with a rotating zone", no_zone),
        ]
        .map(|(v, l, w)| (v.to_string(), l.to_string(), w));
        let current = match &b.motion {
            None => "none",
            Some(WallMotion::Slides { .. }) => "slides",
            Some(WallMotion::WithZone { .. }) => "with_zone",
            Some(WallMotion::Rotating { .. }) => "rotating",
        };
        self.pick(ui, "motion", "Wall moves", current, &options);
        match &b.motion {
            Some(WallMotion::Slides { velocity }) => {
                self.vec3(ui, "motion.velocity", "Wall velocity", *velocity, "m/s", Dim::VELOCITY);
                text(ui, "", RichText::new("Only the part along the wall counts: the part through it is dropped on every face.").weak());
            }
            Some(WallMotion::WithZone { zone }) => {
                let choices: Vec<(String, String, Option<String>)> = zones.iter().map(|z| (z.to_string(), z.to_string(), None)).collect();
                self.pick(ui, "motion.zone", "Turns with zone", zone, &choices);
            }
            Some(WallMotion::Rotating { rpm, origin, axis }) => {
                // kept in rpm: shown and typed in rpm, or in any unit of an angular speed
                self.num_in_unit(ui, "motion.rpm", "Rotation rate", *rpm, "rpm", Dim::ANGULAR_VELOCITY);
                self.vec3(ui, "motion.origin", "Axis origin", *origin, "m", Dim::LENGTH);
                self.vec3(ui, "motion.axis", "Axis direction", *axis, "", Dim::NONE);
                text(ui, "Turns", turning(*rpm));
                text(ui, "", RichText::new("The wall must be a surface of revolution about the axis (a shaft, a cylinder, a disk); for blades, put a rotating zone around the rotor and let them turn with it.").weak());
            }
            None => {}
        }
        self.moving_ground_button(ui, region, b);
    }

    /// "Moving ground at the free-stream speed" on the boundary that is the −Z face alone.
    fn moving_ground_button(&mut self, ui: &mut egui::Ui, region: &str, b: &Boundary) {
        let Some(reg) = self.s.regions.by_name(region) else { return };
        if !matches!(b.surfaces.as_slice(), [s] if s == "domain/z-") {
            return;
        }
        let tip = "Makes this −Z face a no-slip wall that slides at the free-stream velocity (the inlet's speed along its direction): the road under a car in a wind tunnel";
        crate::app::field(ui, "");
        match fluidcraft_case::rotation::free_stream_velocity(reg) {
            Some(v) => {
                if ui.add(egui::Button::new("Moving ground at the free-stream speed").wrap()).on_hover_text(tip).clicked() {
                    for (id, payload) in moving_ground_commands(region, b, v) {
                        self.out.commands.push(Command::Exec(id.into(), payload));
                    }
                }
            }
            None => {
                ui.add_enabled(false, egui::Button::new("Moving ground at the free-stream speed").wrap())
                    .on_disabled_hover_text("the region has no inlet with a direction to take the speed from");
            }
        }
        ui.end_row();
    }
}

/// The commands that make boundary `b` of `region` (the −Z face) a no-slip wall that slides at
/// `velocity`: `boundary.set` to a no-slip wall when it is not one, and `boundary.motion`.
pub(super) fn moving_ground_commands(region: &str, b: &Boundary, velocity: [f64; 3]) -> Vec<(&'static str, Value)> {
    let mut v = vec![];
    if !matches!(b.kind, BoundaryKind::Wall { slip: false }) {
        v.push(("boundary.set", json!({"region": region, "name": b.name, "kind": {"type": "wall", "slip": false}})));
    }
    v.push(("boundary.motion", json!({"region": region, "name": b.name, "motion": {"type": "slides", "velocity": velocity}})));
    v
}

/// The `zone.set` command for a rotating zone's own keys: `rotor.axis_here` (give the zone the
/// axis in use as its own) and `rotor.axis_auto` (back to its cylinder's axis). None for other
/// keys.
pub(super) fn rotor_edit(s: &Setup, region: &str, name: &str, key: &str) -> Option<(&'static str, Value)> {
    let k = key.strip_prefix("rotor.")?;
    let z = s.regions.by_name(region)?.zones.by_name(name)?;
    let ZoneModel::Rotating(r) = &z.model else { return None };
    let mut j = serde_json::to_value(z).ok()?;
    j.as_object_mut()?.remove("provenance");
    match k {
        "axis_here" => {
            let (o, a) = r.axis_of(&z.shape)?;
            j["model"]["origin"] = json!(o);
            j["model"]["axis"] = json!(a);
        }
        "axis_auto" => {
            let m = j["model"].as_object_mut()?;
            m.remove("origin");
            m.remove("axis");
        }
        _ => return None,
    }
    Some(("zone.set", json!({ "region": region, "zone": j })))
}

/// The `boundary.motion` command that sets `key` of boundary `name`'s wall motion: `motion`
/// ("none", "slides", "with_zone" or "rotating") or `motion.<setting>` (`zone`, `rpm`, `origin`, `axis`).
/// Turning with a zone starts with the region's first rotating zone; turning on its own starts
/// from the first rotating zone's rotation, or 0 rpm about z through the origin.
pub(super) fn motion_edit(s: &Setup, region: &str, name: &str, key: &str, new: Value) -> Option<(&'static str, Value)> {
    let reg = s.regions.by_name(region)?;
    let b = reg.boundaries.by_name(name)?;
    let motion = match key {
        "motion" => match new.as_str()? {
            "none" => Value::Null,
            "with_zone" => json!({"type": "with_zone", "zone": rotating_zones(reg).first()?}),
            "slides" => json!({"type": "slides", "velocity": [0.0, 0.0, 0.0]}),
            "rotating" => {
                let first = reg.zones.iter().find_map(|z| match &z.model {
                    ZoneModel::Rotating(r) => r.spin(&z.shape).map(|s| (s.rpm(), s.origin, s.axis)),
                    _ => None,
                });
                let (rpm, origin, axis) = first.unwrap_or((0.0, [0.0; 3], [0.0, 0.0, 1.0]));
                json!({"type": "rotating", "rpm": rpm, "origin": origin, "axis": axis})
            }
            _ => return None,
        },
        k => {
            let field = k.strip_prefix("motion.")?;
            let mut m = serde_json::to_value(b.motion.as_ref()?).ok()?;
            m.get(field)?;
            m[field] = new;
            m
        }
    };
    Some(("boundary.motion", json!({ "region": region, "name": name, "motion": motion })))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::SetupEdit;

    fn tunnel_with_rotor() -> (Setup, String) {
        let air = fluidcraft_case::setup::material("Air").unwrap();
        let mut s = fluidcraft_case::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let r = s.regions.0[0].name.clone();
        s.regions.0[0].zones.add(
            serde_json::from_value(json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": [1.0, 0.0, 0.0], "axis": [1.0, 0.0, 0.0], "radius": 0.5, "length": 0.2},
                                          "model": {"type": "rotating", "rpm": 300.0}}))
            .unwrap(),
        );
        (s, r)
    }

    /// Run the command `edit` makes of the setup as it is.
    fn run(s: &mut Setup, edit: impl FnOnce(&Setup) -> Option<(&'static str, Value)>) {
        let (id, mut p) = edit(s).unwrap();
        p["command"] = json!(id);
        let e: SetupEdit = serde_json::from_value(p).unwrap();
        s.apply(e).unwrap();
    }

    #[test]
    fn a_wall_turns_with_the_zone_or_on_its_own_through_boundary_motion() {
        let (mut s, r) = tunnel_with_rotor();
        let wall = "Part surface";
        run(&mut s, |s| motion_edit(s, &r, wall, "motion", json!("with_zone")));
        assert_eq!(s.regions.by_name(&r).unwrap().boundaries.by_name(wall).unwrap().motion, Some(WallMotion::WithZone { zone: "Rotor".into() }));
        // on its own: from the zone's rotation, then its rate changed
        run(&mut s, |s| motion_edit(s, &r, wall, "motion", json!("rotating")));
        run(&mut s, |s| motion_edit(s, &r, wall, "motion.rpm", json!(-120.0)));
        let m = s.regions.by_name(&r).unwrap().boundaries.by_name(wall).unwrap().motion.clone();
        assert_eq!(m, Some(WallMotion::Rotating { rpm: -120.0, origin: [1.0, 0.0, 0.0], axis: [1.0, 0.0, 0.0] }));
        run(&mut s, |s| motion_edit(s, &r, wall, "motion", json!("none")));
        assert!(s.regions.by_name(&r).unwrap().boundaries.by_name(wall).unwrap().motion.is_none());
        // a slip wall does not turn: the command is refused by the case
        let (id, mut p) = motion_edit(&s, &r, "Tunnel sides", "motion", json!("with_zone")).unwrap();
        p["command"] = json!(id);
        assert!(s.apply(serde_json::from_value::<SetupEdit>(p).unwrap()).is_err());
        assert!(motion_edit(&s, &r, wall, "motion", json!("sideways")).is_none());
    }

    #[test]
    fn a_rotating_zone_takes_its_axis_here_and_gives_it_back() {
        let (mut s, r) = tunnel_with_rotor();
        run(&mut s, |s| rotor_edit(s, &r, "Rotor", "rotor.axis_here"));
        let rot = |s: &Setup| match &s.regions.by_name(&r).unwrap().zones.by_name("Rotor").unwrap().model {
            ZoneModel::Rotating(x) => x.clone(),
            _ => unreachable!(),
        };
        assert_eq!((rot(&s).origin, rot(&s).axis), (Some([1.0, 0.0, 0.0]), Some([1.0, 0.0, 0.0])));
        run(&mut s, |s| rotor_edit(s, &r, "Rotor", "rotor.axis_auto"));
        assert_eq!((rot(&s).origin, rot(&s).axis), (None, None));
        assert!(rotor_edit(&s, &r, "Rotor", "model.rpm").is_none());
        // the rotor motion is a choice of both modes
        let modes = setting_choices("mode").unwrap();
        assert_eq!(modes.iter().map(|m| m.0.as_str()).collect::<Vec<_>>(), ["frozen_rotor", "sliding_mesh"]);
        assert!(turning(60.0).starts_with("counter-clockwise") && turning(-1.0).starts_with("clockwise"));
        assert_eq!(point([1.0, 0.25, -1e-15]), "(1, 0.25, 0)");
    }

    #[test]
    fn a_sliding_mesh_shows_its_time_step_per_degree_and_what_it_needs() {
        let (mut s, r) = tunnel_with_rotor();
        let zone = |s: &Setup| s.regions.by_name(&r).unwrap().zones.by_name("Rotor").unwrap().clone();
        let rows = |s: &Setup| {
            let z = zone(s);
            let ZoneModel::Rotating(m) = &z.model else { unreachable!() };
            motion_rows(s, s.regions.by_name(&r).unwrap(), &z.shape, m)
        };
        // a frozen rotor: what a sliding mesh would do
        let v = rows(&s);
        assert_eq!(v.len(), 1);
        assert!(v[0].1.contains("sliding mesh") && v[0].2 == Tone::Weak, "{v:?}");
        // a sliding mesh in the tunnel's LES without an interface: the time step for 1°, the
        // Courant step, and the missing interface
        let mut j = serde_json::to_value(zone(&s)).unwrap();
        j["model"]["mode"] = json!("sliding_mesh");
        s.apply(serde_json::from_value(json!({"command": "zone.set", "region": r, "zone": j})).unwrap()).unwrap();
        let v = rows(&s);
        assert_eq!((v[0].0, v[0].1.as_str()), ("Time step for 1°", "0.0005556 s (Δt = 1/(6 × rpm), 360 steps per revolution)"));
        assert_eq!(v[1].1, "at most 1° (the time step follows the Courant number)");
        assert!(v.iter().filter(|x| x.2 == Tone::Problem).count() == 1, "{v:?}");
        // steady RANS: two problems
        let p = s.regions.by_name(&r).unwrap().physics.clone();
        fn phys<'a>(s: &'a mut Setup, p: &str) -> &'a mut fluidcraft_case::setup::Continuum {
            s.physics.0.iter_mut().find(|c| c.name == p).unwrap()
        }
        phys(&mut s, &p).time = Time::Steady;
        phys(&mut s, &p).pick_turbulence(fluidcraft_case::setup::Turbulence::KOmegaSst);
        let v = rows(&s);
        assert!(v.iter().filter(|x| x.2 == Tone::Problem).count() == 2 && v.iter().any(|x| x.1.contains("transient")), "{v:?}");
        // transient, with an interface: 1° per automatic step, then 3.6° set by hand
        phys(&mut s, &p).time = Time::Transient;
        s.regions.0[0].interfaces.0.push(fluidcraft_case::periodic::MeshInterface::new("Slide", &["Rotor/outside"], &["Tunnel/inside"]));
        s.refresh_auto();
        let v = rows(&s);
        let per_step = v.iter().find(|x| x.0 == "Turns per time step").unwrap();
        assert!(per_step.1.starts_with("1° (360 steps per revolution") && per_step.1.contains("automatic") && per_step.2 == Tone::Plain, "{per_step:?}");
        assert!(v.iter().all(|x| x.2 != Tone::Problem), "{v:?}");
        phys(&mut s, &p).time_step.set(0.002);
        let v = rows(&s);
        let per_step = v.iter().find(|x| x.0 == "Turns per time step").unwrap();
        assert!(per_step.1.starts_with("3.6° (100 steps per revolution") && per_step.1.contains("set by hand") && per_step.2 == Tone::Warn, "{per_step:?}");
        assert_eq!((short(0.00138889), short(360.0), short(2.5)), ("0.001389".to_string(), "360".to_string(), "2.5".to_string()));
    }

    #[test]
    fn in_a_free_surface_the_panel_says_which_treatment_applies_and_where_the_water_stands() {
        let (mut s, r) = tunnel_with_rotor();
        let rows = |s: &Setup| {
            let z = s.regions.by_name(&r).unwrap().zones.by_name("Rotor").unwrap().clone();
            let ZoneModel::Rotating(m) = &z.model else { unreachable!() };
            motion_rows(s, s.regions.by_name(&r).unwrap(), &z.shape, m)
        };
        // one fluid: nothing about a surface
        assert!(rows(&s).iter().all(|x| x.0 != "With the free surface"));
        // water and air, the calm water through the zone (from -0.5 m to 0.5 m against gravity)
        let p = s.regions.by_name(&r).unwrap().physics.clone();
        let c = s.physics.0.iter_mut().find(|c| c.name == p).unwrap();
        *c = serde_json::from_value(json!({"name": p, "phases": {"type": "free_surface", "liquid": "Water", "gas": "Air"}, "time": "transient",
                                           "turbulence": "laminar", "gravity": [0.0, 0.0, -9.81], "initial": {"type": "calm_water", "level": 0.2}}))
        .unwrap();
        let v = rows(&s);
        assert!(v[0].0 == "With the free surface" && v[0].1.starts_with("Frozen rotor: the zone's flow is solved in the rotor's frame"), "{v:?}");
        assert!(v[1].1.starts_with("The still water level (0.2 m) runs through this zone (from -0.5 m to 0.5 m against gravity)") && v[1].2 == Tone::Warn, "{v:?}");
        // a sliding mesh: its own words, and the surface through its interface
        let mut j = serde_json::to_value(s.regions.by_name(&r).unwrap().zones.by_name("Rotor").unwrap()).unwrap();
        j["model"]["mode"] = json!("sliding_mesh");
        s.apply(serde_json::from_value(json!({"command": "zone.set", "region": r, "zone": j})).unwrap()).unwrap();
        let v = rows(&s);
        assert!(v[0].1.starts_with("Sliding mesh: the rotor's cells turn every time step") && v[1].1.contains("sliding interface") && v[1].2 == Tone::Warn, "{v:?}");
        // deep water over the zone: no warning
        if let fluidcraft_case::setup::Initial::CalmWater { level } = &mut s.physics.0.iter_mut().find(|c| c.name == p).unwrap().initial {
            *level = 2.0;
        }
        assert!(rows(&s).iter().all(|x| x.2 != Tone::Warn || x.0 == "Turns per time step"), "{:?}", rows(&s));
    }

    #[test]
    fn a_wall_slides_through_boundary_motion_and_the_ground_shortcut_makes_it_a_moving_ground() {
        let (mut s, r) = tunnel_with_rotor();
        s.apply(SetupEdit::SplitBoundary { region: r.clone(), name: "Tunnel sides".into() }).unwrap();
        let floor = "Tunnel sides \u{2212}Z";
        // a slip floor shows only the shortcut; the shortcut takes the inlet's velocity
        let reg = s.regions.by_name(&r).unwrap();
        let v = fluidcraft_case::rotation::free_stream_velocity(reg).unwrap();
        assert_eq!(v, [10.0, 0.0, 0.0]);
        let b = fluidcraft_case::rotation::ground_boundary(reg).unwrap().clone();
        assert_eq!(b.name, floor);
        for (id, mut p) in moving_ground_commands(&r, &b, v) {
            p["command"] = json!(id);
            s.apply(serde_json::from_value(p).unwrap()).unwrap();
        }
        let b = s.regions.by_name(&r).unwrap().boundaries.by_name(floor).unwrap();
        assert_eq!((&b.kind, &b.motion), (&BoundaryKind::Wall { slip: false }, &Some(WallMotion::Slides { velocity: [10.0, 0.0, 0.0] })));
        // the panel's rows: Slides starts at rest, a velocity typed in X, Y and Z follows
        run(&mut s, |s| motion_edit(s, &r, floor, "motion", json!("none")));
        run(&mut s, |s| motion_edit(s, &r, floor, "motion", json!("slides")));
        run(&mut s, |s| motion_edit(s, &r, floor, "motion.velocity", json!([3.0, 0.0, 1.0])));
        assert_eq!(s.regions.by_name(&r).unwrap().boundaries.by_name(floor).unwrap().motion, Some(WallMotion::Slides { velocity: [3.0, 0.0, 1.0] }));
        // a boundary that covers more than the floor gets no shortcut
        let sides = s.regions.by_name(&r).unwrap().boundaries.by_name("Tunnel sides \u{2212}Y").unwrap().clone();
        assert!(fluidcraft_case::rotation::ground_boundary(s.regions.by_name(&r).unwrap()).is_some_and(|g| g.name != sides.name));
    }
}
