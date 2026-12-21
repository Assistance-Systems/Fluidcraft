// SPDX-License-Identifier: AGPL-3.0-or-later
//! Optional attribution of local flow extrema on a fixed, uncoupled mesh.
//! The absolute net volume flux times dt / V is a local budget defect,
//! distinct from the solver's global continuity residual.
use fluidcraft_fv::{grad::conditioning, simple::Simple};
use fluidcraft_mesh::{layers::LayerReport, optimise::transition::handoff::profile, PolyMesh};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

pub struct Hotspots {
    out: BufWriter<File>,
    // Smallest incident spacing ratio. Some core cells touch several caps.
    ratio: Vec<Option<f64>>,
    condition: Vec<f64>,
}

fn peaks(m: &PolyMesh, flux: &[f64], dt: f64) -> [(usize, f64); 2] {
    let mut top = [(0, 0.0); 2];
    for (c, &volume) in m.cell_volumes().iter().enumerate() {
        let (mut throughput, mut net) = (0., 0.);
        for &f in m.cell_faces(c) {
            throughput += flux[f].abs();
            net += if m.owner()[f] == c { flux[f] } else { -flux[f] };
        }
        for (peak, value) in top
            .iter_mut()
            .zip([0.5 * throughput * dt / volume, net.abs() * dt / volume])
        {
            assert!(value.is_finite());
            if value > peak.1 {
                *peak = (c, value);
            }
        }
    }
    top
}

impl Hotspots {
    pub fn new(f: &Simple, layers: &LayerReport, mut out: BufWriter<File>) -> Self {
        let m = &f.m.mesh;
        let mut ratio = vec![None::<f64>; m.n_cells()];
        if let Ok(profiles) = profile::examine(m, &[super::WALL.into()], layers) {
            for a in profiles {
                for c in a.cells.into_iter().chain([a.core]) {
                    ratio[c] = Some(ratio[c].map_or(a.ratio, |x| x.min(a.ratio)));
                }
            }
        }
        writeln!(out,"step,converged,quantity,value,cell,x,y,z,min_last_to_core,pressure_gradient_reciprocal").unwrap();
        Self {
            out,
            ratio,
            condition: conditioning::reciprocal(&f.m, &f.p),
        }
    }
    pub fn record(&mut self, step: usize, converged: bool, f: &Simple, dt: f64) {
        let m = &f.m.mesh;
        let values = peaks(m, &f.flux, dt);
        for (name, (c, x)) in ["courant", "net_flux_dt_over_volume"]
            .into_iter()
            .zip(values)
        {
            let [a, b, d] = m.cell_centres()[c];
            let ratio = self.ratio[c].map(|r| r.to_string()).unwrap_or_default();
            writeln!(
                self.out,
                "{step},{converged},{name},{x},{c},{a},{b},{d},{ratio},{}",
                self.condition[c]
            )
            .unwrap();
        }
        self.out.flush().unwrap();
    }
}

#[test]
fn shared_face_contributes_equal_opposite_flux() {
    use fluidcraft_mesh::block::BlockMesh;
    let m = BlockMesh::new([2, 1, 1], [0.; 3], [2., 1., 1.])
        .build()
        .unwrap();
    let mut flux = vec![0.; m.n_faces()];
    for (x, s) in flux.iter_mut().zip(m.face_areas()) {
        *x = 2. * s[0];
    }
    let [(_, co), (_, net)] = peaks(&m, &flux, 0.5);
    assert!((co - 1.).abs() < 1e-12 && net < 1e-12);
    flux[0] += 1.;
    let [(_, co), (_, net)] = peaks(&m, &flux, 0.5);
    assert!((co - 1.25).abs() < 1e-12 && (net - 0.5).abs() < 1e-12);
}
