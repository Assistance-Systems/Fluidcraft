// SPDX-License-Identifier: AGPL-3.0-or-later
//! Runs without the mixture model are unchanged, bit for bit, by it: a fingerprint of a
//! variable-density run (helium under air in a closed box with gravity, transient BDF2 and
//! steady) taken with the code before the mixture model went in. The constant-density path has
//! its own fingerprint in `species.rs`.

mod golden;

use fluidcraft_case::species::{ideal_gas_density, library_gas};
use fluidcraft_fv::density::{Gas, Law, Temperature, VariableDensity, ViscosityLaw};
use fluidcraft_fv::scalar::ScalarSpec;
use fluidcraft_fv::simple::{FlowBc, Settings, Simple};
use fluidcraft_fv::FvMesh;
use fluidcraft_mesh::block::BlockMesh;
use fluidcraft_mesh::PatchKind;

/// FNV-1a over the bits of every cell value, face flux and boundary value of the flow, the
/// scalars and the density.
fn fingerprint(s: &Simple) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut eat = |v: &[f64]| {
        for x in v {
            for b in x.to_bits().to_le_bytes() {
                h ^= b as u64;
                h = h.wrapping_mul(0x0000_0100_0000_01b3);
            }
        }
    };
    for c in &s.u {
        eat(&c.cells);
        eat(&c.boundary);
    }
    eat(&s.p.cells);
    eat(&s.p.boundary);
    eat(&s.flux);
    for t in &s.scalars {
        eat(&t.field.cells);
        eat(&t.field.boundary);
    }
    if let Some(d) = &s.density {
        eat(&d.cells);
        eat(&d.mass_flux);
    }
    h
}

/// Helium below air in a closed box with gravity: it rises and mixes.
fn helium_box() -> Simple {
    let mesh = BlockMesh::new_2d(8, 8, [0.0, 0.0], [0.2, 0.2], 0.01)
        .side(0, "left", PatchKind::Wall)
        .side(1, "right", PatchKind::Wall)
        .side(2, "bottom", PatchKind::Wall)
        .side(3, "top", PatchKind::Wall)
        .build()
        .unwrap();
    let bcs = ["left", "right", "bottom", "top"].map(|n| (n, FlowBc::Wall([0.0; 3])));
    let mut s = Simple::new(FvMesh::new(mesh), &bcs, Settings { nu: 1.5e-5, alpha_u: 0.7, ..Default::default() }).unwrap();
    let he = s.add_scalar(ScalarSpec::passive("He", 7e-5, 0.0)).unwrap();
    s.set_scalar(he, |x| if x[1] < 0.06 && x[0] < 0.1 { 1.0 } else { 0.0 });
    let props = |id: &str| library_gas(id).unwrap().properties;
    let law = Law::IdealGas {
        pressure: 101_325.0,
        temperature: Temperature::Constant(293.15),
        gases: vec![Gas { scalar: Some(he), props: props("he") }, Gas { scalar: None, props: props("air") }],
    };
    let rho_air = ideal_gas_density(101_325.0, props("air").molar_mass, 293.15);
    let d = VariableDensity::new(&s.m, law, ViscosityLaw::Wilke, rho_air, Some([0.0, -9.81, 0.0]));
    s.enable_variable_density(d).unwrap();
    s
}

fn variable_density_fingerprints() -> [u64; 2] {
    let mut a = helium_box();
    a.start_transient(0.01, fluidcraft_fv::ops::TimeScheme::Bdf2);
    for _ in 0..3 {
        a.step(5, 1e-9);
    }
    let mut b = helium_box();
    b.density.as_mut().unwrap().relax = 0.5;
    for _ in 0..10 {
        b.iterate();
    }
    [fingerprint(&a), fingerprint(&b)]
}

/// Computed with the code before the mixture model went in (41b6370), on the reference machine's
/// floating point (see `golden/mod.rs`). Taken again on 2026-12-24, when the temperature and the gas
/// shares were kept between what is round them (`ops::transport_bounded`): they were
/// 4595196787273066347 and 8602327662450619703.
/// Both were taken again on 2026-12-25 (they were 7979054096916277161 and 6240316179297740401). The
/// first, in time, when the face fluxes took in what the iterations of a step hold back, and kept
/// what they have over the interpolated velocity for a time that goes by the flow and not by the
/// step: its speeds moved by up to 9 %. In the other every field is the same within 10⁻¹¹ of itself.
/// Both were taken again on 2027-01-01 (they were 8956957044236060318 and 15363531778663900474),
/// when a gas that weighs came to be held by the pressure through the faces of its cells and a
/// closed box came to keep its mass: what had no room in the box any more had gone out through the
/// one cell where the pressure is pinned, in a jet. The first, in time, is at 0.2 m/s where it was
/// at 1.6. The other, steady, ran away: it was at 5.1 m/s after these ten steps and lost before six
/// hundred; now it is at 0.1 m/s, and at rest then.
const BEFORE: [u64; 2] = [3577661565585264109, 11450782293928549749];

#[test]
fn variable_density_path_is_unchanged_bit_for_bit() {
    let now = variable_density_fingerprints();
    println!("fingerprints: {:#018x} {:#018x} ({} {})", now[0], now[1], now[0], now[1]);
    golden::check("the variable-density results", now, BEFORE, variable_density_fingerprints);
}
