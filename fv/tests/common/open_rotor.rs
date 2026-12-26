// SPDX-License-Identifier: AGPL-3.0-or-later
//! A rotor in an axial stream, for the tests of a propeller and a wind turbine: one blade's sector in a frame that turns with it,
//! between a hub that runs through the whole domain and a wide cylinder. The stream comes from above (−z), the rotor turns
//! right-handed about +z. k-ω SST with the first cells near y+ 1.

use super::blade::{geometric, sector, Blade, Face, Fineness, Ring};
use super::turned::two_sided;
use fluidcraft_case::setup::{InletTurbulence, Setup};
use fluidcraft_case::solver::{step_coupled, ReportQuantity, ReportSpec, Solver};
use fluidcraft_fv::solver::FvSolver;
use fluidcraft_mesh::{PatchKind, PolyMesh};
use serde_json::json;

pub struct Rotor<'a> {
    pub blade: Blade<'a>,
    pub block: Fineness,
    /// Cells along the blade and from its tip to the outer cylinder, and rows above and below the block.
    pub span: usize,
    pub beyond: usize,
    pub above: usize,
    pub below: usize,
    /// All over the tip's radius: the hub, half the height of the block round the blade, the outer cylinder, and the domain's height
    /// above and below the rotor.
    pub hub: f64,
    pub height: f64,
    pub domain: [f64; 3],
    /// The outer cylinder stands for a wind tunnel's walls (they slide with the stream, so no layer grows on them); else it is stream.
    pub tunnel: bool,
    pub density: f64,
    /// Kinematic, m²/s.
    pub viscosity: f64,
    /// Revolutions a second, and the stream's speed, turbulence and turbulent viscosity over the fluid's.
    pub rps: f64,
    pub speed: f64,
    pub intensity: f64,
    pub viscosity_ratio: f64,
    /// The turbulence model feels that the flow turns: the curvature correction (SST-CC) is on.
    pub corrected: bool,
}

pub struct Loads {
    pub cells: usize,
    pub iterations: usize,
    /// Of all blades: the force along +z (a propeller's thrust) and the moment about it (a turbine's torque is positive).
    pub thrust: f64,
    pub torque: f64,
}

impl Rotor<'_> {
    /// The tip's radius (m).
    pub fn radius(&self) -> f64 {
        self.blade.stations[self.blade.stations.len() - 1][0]
    }

    pub fn mesh(&self) -> PolyMesh {
        let r = self.radius();
        let [wide, high, deep] = self.domain;
        let tip = 0.0025;
        let mut radii: Vec<f64> = two_sided(self.span, 0.035, tip / (1.0 - self.hub)).iter().map(|t| self.hub + (1.0 - self.hub) * t).collect();
        radii.extend(geometric(self.beyond, tip / (wide - 1.0)).iter().skip(1).map(|t| 1.0 + (wide - 1.0) * t));
        let rise = geometric(self.above, 0.06 / (high - self.height));
        let fall = geometric(self.below, 0.03 / (deep - self.height));
        let rings: Vec<Ring> = radii
            .iter()
            .map(|x| {
                // the block grows with the cells round it
                let h = (self.height * (1.0 + 1.6 * (x - 1.2)).max(1.0)).min(0.8 * high);
                Ring { r: x * r, above: rise.iter().map(|t| r * (h + (high - h) * t)).collect(), below: fall.iter().map(|t| -r * (h + (deep - h) * t)).collect() }
            })
            .collect();
        let names = ["blade", "hub", "outer", "top", "bottom"];
        let kinds = [PatchKind::Wall, PatchKind::Wall, if self.tunnel { PatchKind::Wall } else { PatchKind::Patch }, PatchKind::Patch, PatchKind::Patch];
        let named: Vec<(&str, PatchKind)> = names.into_iter().zip(kinds).collect();
        sector(
            &self.blade,
            &self.block,
            &rings,
            |_, _| false,
            |r, _| r,
            &named,
            |face| match face {
                Face::Blade => 0,
                Face::Ring { r: x, .. } => 1 + (x > r) as usize,
                Face::Level { z, .. } => 3 + (z < 0.0) as usize,
            },
        )
    }

    /// Runs until thrust and torque stand still within `rest` for 100 iterations, `most` at the longest.
    pub fn run(&self, most: usize, rest: f64) -> Loads {
        let mesh = self.mesh();
        let cells = mesh.n_cells();
        assert!(mesh.cell_volumes().iter().all(|v| *v > 0.0), "folded cells");
        let axis = [0.0, 0.0, 1.0];
        let down = [0.0, 0.0, -self.speed];
        let mut turbulence = InletTurbulence::auto(self.speed, self.viscosity);
        (turbulence.intensity.value, turbulence.intensity.locked) = (self.intensity, true);
        (turbulence.viscosity_ratio.value, turbulence.viscosity_ratio.locked) = (self.viscosity_ratio, true);
        turbulence.refresh(self.speed, self.viscosity);
        let turns = json!({"type": "with_zone", "zone": "Rotor"});
        let stream = |name: &str| json!({"name": name, "surfaces": [name], "type": "inlet", "speed": self.speed, "direction": [0.0, 0.0, -1.0], "turbulence": turbulence});
        let outer = if self.tunnel { json!({"name": "outer", "surfaces": ["outer"], "type": "wall", "motion": {"type": "slides", "velocity": down}}) } else { stream("outer") };
        let far = 4.0 * self.radius() * self.domain.iter().fold(0.0_f64, |a, b| a.max(*b));
        let setup: Setup = serde_json::from_value(json!({
            "materials": [{"name": "Fluid", "density": self.density, "viscosity": self.density * self.viscosity}],
            "physics": [{"name": "Flow", "phases": {"type": "single", "material": "Fluid"}, "time": "steady", "gravity": null, "turbulence": "k_omega_sst",
                "curvature_correction": self.corrected.then(|| json!({})),
                "initial": {"type": "uniform", "velocity": down}}],
            "regions": [{"name": "Stream", "physics": "Flow",
                "domain": {"upstream": 1.0, "downstream": 1.0, "sides": 1.0, "above": 1.0, "below": 1.0},
                "boundaries": [
                    {"name": "blade", "surfaces": ["blade"], "type": "wall", "motion": turns},
                    {"name": "hub", "surfaces": ["hub"], "type": "wall", "motion": turns},
                    outer,
                    stream("top"),
                    {"name": "bottom", "surfaces": ["bottom"], "type": "outlet", "pressure": 0.0}],
                "periodic": [{"name": "Pitch", "side_a": ["side_a"], "side_b": ["side_b"], "transform": {"type": "rotation", "axis": axis, "angle": 360.0 / self.blade.count as f64}}],
                "zones": [{"name": "Rotor", "model": {"type": "rotating", "rpm": 60.0 * self.rps},
                    "shape": {"type": "cylinder", "centre": [0.0, 0.0, 0.0], "axis": axis, "radius": far, "length": 2.0 * far}}]}]
        }))
        .expect("the case");
        let mut solver = FvSolver::new(&setup, "Stream", mesh).unwrap_or_else(|e| panic!("{}", e.message));
        let blade = Some("blade".to_string());
        let reports = [
            ReportSpec { id: "thrust".into(), quantity: ReportQuantity::Force { body: blade.clone(), direction: axis } },
            ReportSpec { id: "torque".into(), quantity: ReportQuantity::Moment { body: blade, axis, origin: [0.0; 3] } },
        ];
        let every = 25;
        let (mut past, mut sum): (Vec<[f64; 2]>, _) = (vec![], [0.0; 2]);
        for it in 1..=most {
            step_coupled(&mut solver, &mut [], 1.0, 1, 0.0).unwrap_or_else(|e| panic!("iteration {it}: {}", e.message));
            let v = solver.sample(&reports);
            sum = [0, 1].map(|i| sum[i] + v[i].value * self.blade.count as f64 / every as f64);
            if it % every == 0 {
                past.push(sum);
                if it % (4 * every) == 0 {
                    println!("{it:5} iterations: thrust {:.5} N, torque {:.6} N m", sum[0], sum[1]);
                }
                sum = [0.0; 2];
                let n = past.len();
                if n > 4 && (1..=4).all(|k| (0..2).all(|i| (past[n - 1][i] / past[n - 1 - k][i] - 1.0).abs() < rest)) {
                    break;
                }
            }
        }
        let [thrust, torque] = past[past.len() - 1];
        Loads { cells, iterations: every * past.len(), thrust, torque }
    }
}
