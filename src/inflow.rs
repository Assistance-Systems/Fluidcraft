// SPDX-License-Identifier: AGPL-3.0-or-later
//! The way the flow comes in. Round a wing section on a 2D mesh it is the angle of attack ([`Case::angle_of_attack`]):
//! the section lies along X and the flow turns about it, so one mesh serves every angle, and the standard force reports
//! turn with the flow. The sides of a wind tunnel are walls, which a flow at an angle cannot pass, so there the part is
//! turned instead. [`Case::inflow_issues`] says so where the flow was turned in the way that gives another answer.

use crate::case::{Case, CaseIssue, MeshKind, MeshSurface, NodePath, PolySource, ReportKind};
use crate::model::{listed, main_inlet, Memo};
use crate::site::tidy;
use fluidcraft_case::setup::{Boundary, BoundaryKind, DOMAIN_SURFACES};
use serde_json::json;
use std::borrow::Cow;

/// How far off a direction a flow has to be before it counts as turned, as a sine: half a degree.
const TURNED: f64 = 0.0087;

/// `angle`, degrees, in words: "8°", "7.5°".
fn in_degrees(angle: f64) -> String {
    format!("{}°", (angle * 100.0).round() / 100.0 + 0.0)
}

/// The angle of `d` from +X towards +Y, degrees.
fn towards_y(d: [f64; 3]) -> f64 {
    tidy(d[1].atan2(d[0]).to_degrees())
}

/// Whether boundary `b` keeps the flow in: a wall, a mirror plane, or no boundary at all, which is a wall.
fn holds(b: Option<&Boundary>) -> bool {
    b.is_none_or(|b| matches!(b.kind, BoundaryKind::Wall { .. } | BoundaryKind::Symmetry))
}

impl Case {
    /// The boundaries on the mesh in use where the flow comes in along a direction it is given, each with that direction.
    pub(crate) fn flows_in(&self) -> impl Iterator<Item = (&Boundary, [f64; 3])> {
        let boundaries = self.setup.regions.get(0).into_iter().flat_map(|r| r.boundaries.iter());
        boundaries.filter(|b| b.kind.lets_flow_in() && self.on_mesh(b)).filter_map(|b| Some((b, b.given_direction()?)))
    }

    /// The angle of attack of the wing section in a 2D case ([`Case::two_d`]), degrees: how far the flow that comes in is
    /// turned from +X towards +Y. A positive one lifts the section along +Y. None in 3D, where the part is turned, and
    /// where the flow cannot be turned ([`Case::angle_stays`]).
    pub fn angle_of_attack(&self) -> Option<f64> {
        self.flow_round_a_section().ok().map(towards_y)
    }

    /// Why the case has no angle of attack to set, in words.
    pub fn angle_stays(&self) -> Option<String> {
        self.flow_round_a_section().err()
    }

    /// The direction of the flow that comes in round the section of a 2D case, or why it cannot be turned there.
    fn flow_round_a_section(&self) -> Result<[f64; 3], String> {
        let Some(flat) = self.two_d() else {
            return Err("it is the angle of the flow round a wing section on a 2D mesh (mesh.airfoil). In 3D turn the part instead: about Y its nose goes up".into());
        };
        if flat.chord.is_none() {
            return Err("the mesh has no section in its flow: every wall is longer than half of it".into());
        }
        let (inlet, flow) = self.flows_in().next().ok_or("the flow comes in along no direction of its own: give the inlet a speed and a direction (boundary.set)")?;
        if inlet.direction_frame.is_some() || inlet.profile.is_some() {
            let from = if inlet.profile.is_some() { "the profile it is read from" } else { "a coordinate frame" };
            return Err(format!("\"{}\" has its direction from {from}", inlet.name));
        }
        match self.side_of_the_section() {
            Some(side) => Err(format!("\"{side}\" goes along the flow, which cannot pass it at an angle")),
            None => Ok(flow),
        }
    }

    /// What keeps the flow round a section in, where there is something: a wall besides the section's own (one that is
    /// longer than half the mesh, as a channel's are) or a mirror plane.
    fn side_of_the_section(&self) -> Option<String> {
        let MeshKind::Polyhedral { source: PolySource::File { surfaces, .. } } = &self.active_mesh()?.kind else { return None };
        let r = self.setup.regions.get(0)?;
        let sides = || surfaces.iter().filter(|s| s.kind != "empty");
        let whole = sides().filter_map(|s| s.x_extent).reduce(|a, b| [a[0].min(b[0]), a[1].max(b[1])])?;
        let long = |s: &MeshSurface| s.x_extent.is_some_and(|e| e[1] - e[0] >= 0.5 * (whole[1] - whole[0]));
        let mirror = |s: &MeshSurface| r.boundary_for(&s.name).map_or(s.kind.starts_with("symmetry"), |b| matches!(b.kind, BoundaryKind::Symmetry));
        let side = sides().find(|s| !r.joins(&s.name) && (mirror(s) || (long(s) && self.is_wall(s))))?;
        Some(r.boundary_for(&side.name).map_or_else(|| side.name.clone(), |b| b.name.clone()))
    }

    /// Turn the flow round the section of a 2D case to `degrees` from +X towards +Y: at every boundary it comes in
    /// through along the direction it has now (an inlet; the free stream of a gas, all round). The standard force
    /// reports turn with it. An error leaves the case as it was.
    pub fn set_angle_of_attack(&mut self, degrees: f64) -> Result<(), String> {
        let was = self.flow_round_a_section()?;
        self.reports_follow_the_flow();
        let (y, x) = degrees.to_radians().sin_cos();
        let along: Vec<String> = self.flows_in().filter(|(_, d)| *d == was).map(|(b, _)| b.name.clone()).collect();
        for b in self.setup.regions.0[0].boundaries.0.iter_mut().filter(|b| along.contains(&b.name)) {
            b.turn_inflow([x, y, 0.0]);
        }
        self.reports_follow_the_flow();
        Ok(())
    }

    /// The flow of a 2D case was turned since the setup was last brought in step, at its inlet or by its angle of
    /// attack: the standard force reports that had the directions of the one before get those of this one
    /// ([`Case::standard_directions`]). One with a direction of its own stays.
    pub(crate) fn reports_follow_the_flow(&mut self) {
        let now = self.standard_directions();
        let was = std::mem::replace(&mut self.directions_synced, Memo(Some(now))).0;
        if let Some(was) = was.filter(|was| *was != now) {
            self.turn_reports(was, now);
        }
    }

    /// The standard force reports along the directions `was` are along `now`.
    pub(crate) fn turn_reports(&mut self, was: [[f64; 3]; 3], now: [[f64; 3]; 3]) {
        for r in &mut self.reports.0 {
            let Some(role) = standard_role(&r.name) else { continue };
            if let ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } = &mut r.kind {
                if *direction == was[role] {
                    *direction = now[role];
                }
            }
        }
    }

    /// This case as a run of it is read, `run` being the case as it was then: its reports as they are now, with the
    /// standard ones that are along its flow along the flow of that run. So the drag of a run made before the flow was
    /// turned is still the force along the flow that run had.
    pub fn as_run(&self, run: &Case) -> Cow<'_, Case> {
        let (now, then) = (self.standard_directions(), run.standard_directions());
        let mut read = Cow::Borrowed(self);
        if now != then {
            read.to_mut().turn_reports(now, then);
        }
        read
    }

    /// Where a flow at an angle gives another answer than it was meant to: against the walls of a wind tunnel, out of
    /// the plane of a 2D mesh, and with a drag and a lift that are not along the flow and square to it.
    pub(crate) fn inflow_issues(&self) -> Vec<CaseIssue> {
        let Some(r) = self.setup.regions.get(0).filter(|r| !r.domain.is_inside()) else { return vec![] };
        let node = |b: &Boundary| NodePath::new(&["regions", &r.name, &b.name]);
        if self.two_d().is_none() {
            return self.flow_at_the_tunnels_walls().into_iter().chain(self.reports_off_the_flow()).collect();
        }
        let mut v = vec![];
        if let Some((b, d)) = self.flows_in().find(|(b, d)| d[2].abs() > TURNED && b.direction_frame.is_none()) {
            let meant = if d[1] == 0.0 { tidy(d[2].atan2(d[0]).to_degrees()) } else { towards_y(d) };
            let out = in_degrees(d[2].asin().to_degrees().abs());
            let i = CaseIssue::warning(node(b), format!("the flow at \"{}\" comes in {out} out of the plane of the 2D mesh, which the section does not feel", b.name))
                .rule("boundary.inflow_off_plane")
                .hint("The angle of attack of a section is about Z, from +X towards +Y.");
            v.push(match self.angle_stays() {
                None => i.fix(format!("Set the angle of attack to {}", in_degrees(meant)), "case.set", json!({ "angle_of_attack": meant })),
                Some(_) => i,
            });
        } else if let Some((b, d, side)) = self.flows_in().find(|(_, d)| d[1].abs() > TURNED).and_then(|(b, d)| Some((b, d, self.side_of_the_section()?))) {
            let i = format!("the flow at \"{}\" comes in {} off +X, and \"{side}\" turns it back: the section meets little of that angle", b.name, in_degrees(towards_y(d).abs()));
            v.push(
                CaseIssue::warning(node(b), i)
                    .rule("boundary.inflow_at_walls")
                    .hint("Use a mesh whose outer edge lets the flow in and out all round (mesh.airfoil makes one), or one with the section drawn at its angle."),
            );
        }
        v.extend(self.reports_off_the_flow());
        v
    }

    /// A wind tunnel whose inlet blows at an angle to its sides, with walls there.
    fn flow_at_the_tunnels_walls(&self) -> Option<CaseIssue> {
        let r = self.setup.regions.get(0).filter(|_| self.is_tunnel_region() && self.mesh_file_surfaces().is_none())?;
        let b = main_inlet(r).filter(|b| b.direction_frame.is_none())?;
        let d = b.given_direction().filter(|d| d[0] > TURNED)?;
        // the sides the flow comes from and goes to: the first that holds it (a periodic pair lets it through)
        let side = |axis: usize| DOMAIN_SURFACES[2 * axis..2 * axis + 2].iter().filter(|s| !r.joins(s)).map(|s| r.boundary_for(s)).find(|b| holds(*b));
        let wall = (1..3).filter(|a| d[*a].abs() > TURNED).find_map(side)?;
        let (up, sideways) = fluidcraft_case::setup::angles_of(d).map(|(up, sideways)| (tidy(up.to_degrees()), tidy(sideways.to_degrees())))?;
        let off = in_degrees(d[0].clamp(-1.0, 1.0).acos().to_degrees());
        let wall = wall.map_or_else(|| "a wall of the tunnel".to_string(), |w| format!("\"{}\"", w.name));
        let i = CaseIssue::warning(
            NodePath::new(&["regions", &r.name, &b.name]),
            format!("the flow at \"{}\" comes in {off} off +X, and {wall} turns it back: the part meets little of that angle", b.name),
        )
        .rule("boundary.inflow_at_walls");
        let BoundaryKind::Inlet { speed, given, .. } = b.kind else { return Some(i) };
        let straight = json!({"region": r.name, "name": b.name, "kind": BoundaryKind::Inlet { speed, direction: [1.0, 0.0, 0.0], given }});
        // the wind runs along the ground a part stands on, so there it is turned about Z alone
        let grounded = r.domain.z_min == 0.0;
        let up = if grounded { 0.0 } else { up };
        if up == 0.0 && sideways == 0.0 {
            let i = i.hint("The sides of the tunnel are walls, and the wind runs along the ground that the part stands on.");
            return Some(i.fix("Let the flow come in along +X", "boundary.set", straight));
        }
        // one part, which can be turned as much the other way
        let part = match self.tunnel.parts.as_slice() {
            [] if !self.tunnel.stl.as_os_str().is_empty() => self.plain_part().map(|(name, _)| (name, crate::parts::Placement::centred())),
            [p] if p.placement.frame.is_none() => Some((p.name.clone(), p.placement.clone())),
            _ => None,
        };
        Some(match part {
            Some((name, was)) => {
                let to = was.turned(1, up).turned(2, -sideways);
                let turn = if grounded { in_degrees(sideways.abs()) } else { off };
                i.hint("The sides of the tunnel are walls. Turn the part instead, as on the stand of a real one: about Y its nose goes up, about Z it turns to the side.").fix(
                    format!("Turn \"{name}\" {turn} instead"),
                    "case.batch",
                    json!({"label": format!("turn \"{name}\" {turn} in the flow"), "commands": [
                        {"command": "boundary.set", "params": straight},
                        {"command": "part.set", "params": {"name": name, "placement": to}},
                    ]}),
                )
            }
            None => {
                i.hint("The sides of the tunnel are walls. Let the flow come in along +X and turn the parts instead: about Y their noses go up, about Z they turn to the side.")
            }
        })
    }

    /// The drag and the lift that are not along the flow and square to it, where the flow comes in at an angle.
    fn reports_off_the_flow(&self) -> Option<CaseIssue> {
        let (_, flow) = self.flows_in().next()?;
        let flat = self.two_d().is_some();
        let directions = match flat {
            true => self.standard_directions(),
            // (up, square to the flow)
            false => [flow, fluidcraft_case::setup::unit([-flow[2] * flow[0], -flow[2] * flow[1], 1.0 - flow[2] * flow[2]])?, [0.0; 3]],
        };
        let turned = flow[0] < 0.0 || flow[1].abs() > TURNED || flow[2].abs() > TURNED;
        // (in space the standard reports are along X and Z: nothing to say of a flow along X, nor of one that has
        // nothing to do with them, as down a pipe)
        if !flat && (!turned || flow[0] < 0.7 || self.flow_at_the_tunnels_walls().is_some()) {
            return None;
        }
        let off = |a: [f64; 3], b: [f64; 3]| (0..3).any(|i| (a[i] - b[i]).abs() > 1e-6);
        let others: Vec<(String, [f64; 3])> = self
            .reports
            .iter()
            .filter_map(|r| match r.kind {
                ReportKind::Force { direction } | ReportKind::ForceCoefficient { direction, .. } => {
                    let role = standard_role(&r.name).filter(|role| *role < 2)?;
                    off(direction, directions[role]).then(|| (r.name.clone(), directions[role]))
                }
                _ => None,
            })
            .collect();
        let (first, _) = others.first()?;
        let names: Vec<String> = others.iter().map(|(n, _)| format!("\"{n}\"")).collect();
        let commands: Vec<_> =
            others.iter().map(|(name, d)| json!({"command": "object.patch", "params": {"kind": "report", "name": name, "path": "/direction", "value": d}})).collect();
        let node = crate::case::node_path(crate::case::Kind::Report, first);
        let comes = if turned { format!("{} off", in_degrees(flow[0].clamp(-1.0, 1.0).acos().to_degrees())) } else { "along".into() };
        let plane = if turned { "" } else { " in the plane of the 2D mesh" };
        let says = format!("the flow comes in {comes} +X, and {} {} not along it or square to it{plane}", listed(&names), if names.len() == 1 { "is" } else { "are" });
        let i = if flat { CaseIssue::warning(node, says) } else { CaseIssue::info(node, says) };
        Some(
            i.rule("report.off_the_flow")
                .hint("The drag is the force along the flow and the lift the force square to it. To keep a force along the part's own axes, give its report another name.")
                .fix(
                    if names.len() == 1 { "Turn it with the flow" } else { "Turn them with the flow" },
                    "case.batch",
                    json!({"label": "turn the drag and the lift with the flow", "commands": commands}),
                ),
        )
    }
}

/// Which of the [`Case::standard_directions`] the standard force report `name` is along: 0 the drag's, 1 the lift's, 2 the
/// side force's.
fn standard_role(name: &str) -> Option<usize> {
    Some(match name {
        "Drag force" | "Drag coefficient" => 0,
        "Lift force" | "Lift coefficient" => 1,
        "Side force" | "Side force coefficient" => 2,
        _ => return None,
    })
}
