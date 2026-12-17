// SPDX-License-Identifier: AGPL-3.0-or-later
//! What scale-resolving and damped turbulence with a free surface shows a scene before the run
//! (the names the free-surface solver gives its fields, `fluidcraft_fv::vof::scale`).

use fluidcraft_case::free_surface_turbulence as fst;
use fluidcraft_case::scale_resolving::{DesBase, DesVariant, SubgridModel};
use fluidcraft_case::setup::{Continuum, Time, Turbulence as T};
use fluidcraft_post::FieldKind;

/// The fields physics `p` adds to a free-surface run besides its water fraction, velocity and
/// pressure: the turbulent viscosity (and k) of a model that runs, the model's own fields, the
/// time statistics and the interface damping's source; none for laminar runs.
pub fn planned_fields(p: &Continuum) -> Vec<(&'static str, &'static str, FieldKind)> {
    let s = FieldKind::Scalar;
    let sr = p.scale_resolving.clone().unwrap_or_default();
    let mut v = vec![];
    if p.free_surface() && fst::model_runs(p) && fst::takes(p.turbulence) {
        v.push(("Turbulent viscosity", "m²/s", s));
        if !matches!(p.turbulence, T::SpalartAllmaras | T::Les) && !(p.turbulence == T::Des && sr.des_base == DesBase::SpalartAllmaras) {
            v.push(("Turbulent kinetic energy", "m²/s²", s));
        }
        match p.turbulence {
            T::Les => {
                v.push(("Subgrid filter width", "m", s));
                if sr.subgrid == SubgridModel::DynamicSmagorinsky {
                    v.push(("Dynamic Smagorinsky coefficient", "", s));
                }
            }
            T::Des => {
                if sr.des != DesVariant::Des {
                    v.push(("DES shielding function", "", s));
                }
                v.extend([("DES LES region", "", s), ("Hybrid convection blending", "", s)]);
            }
            _ => {}
        }
        if fst::damping_applies(p) && p.free_surface_turbulence.as_ref().is_some_and(|b| b.interface_damping.is_some()) {
            v.push(("Interface damping source", "1/s²", s));
        }
    }
    if p.free_surface() && p.time == Time::Transient && sr.statistics_on(p.turbulence.is_scale_resolving()) {
        v.extend([
            ("Mean velocity", "m/s", FieldKind::Vector),
            ("Mean pressure", "Pa", s),
            ("Velocity RMS", "m/s", FieldKind::Vector),
            ("Reynolds shear stresses (u'v', u'w', v'w')", "m²/s²", FieldKind::Vector),
            ("Resolved turbulent kinetic energy", "m²/s²", s),
            ("Pressure RMS", "Pa", s),
            ("Mean water fraction", "", s),
            ("Water fraction RMS", "", s),
        ]);
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::glossary::lookup;
    use fluidcraft_case::setup::{material, templates::wind_tunnel, Phases};

    fn physics(t: T) -> Continuum {
        let mut s = wind_tunnel("p.stl".into(), 1.0, 2.0, material("Air").unwrap());
        let c = s.physics.get_mut(0).unwrap();
        c.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        c.time = Time::Transient;
        c.turbulence = t;
        c.clone()
    }

    fn names_of(v: Vec<(&'static str, &'static str, FieldKind)>) -> Vec<&'static str> {
        v.into_iter().map(|f| f.0).collect()
    }

    #[test]
    fn scenes_can_pick_the_fields_before_a_run() {
        assert!(planned_fields(&physics(T::Laminar)).is_empty(), "laminar flow has no turbulence fields");
        assert!(names_of(planned_fields(&physics(T::KOmegaSst))).contains(&"Turbulent kinetic energy"), "a RANS choice runs");
        fn names(v: Vec<(&'static str, &'static str, FieldKind)>) -> Vec<&'static str> {
            v.into_iter().map(|f| f.0).collect()
        }
        let des = names(planned_fields(&physics(T::Des)));
        for f in ["Turbulent viscosity", "DES LES region", "Mean velocity", "Mean water fraction", "Water fraction RMS"] {
            assert!(des.contains(&f), "{f} in {des:?}");
        }
        let mut p = physics(T::KOmegaSst);
        p.free_surface_turbulence = Some(fst::FreeSurfaceTurbulence { interface_damping: Some(Default::default()) });
        let n = names(planned_fields(&p));
        assert!(n.contains(&"Interface damping source") && n.contains(&"Turbulent kinetic energy") && !n.contains(&"Mean velocity"), "{n:?}");
        for l in [
            "Mean water fraction",
            "Water fraction RMS",
            "Interface damping source",
            "Interface damping",
            "free_surface_turbulence.set",
            "turbulence damping",
            "Turbulence with a free surface",
        ] {
            assert!(lookup(l).is_some(), "no glossary entry for {l}");
        }
        assert_eq!(lookup("interface_damping").unwrap().term, "Interface damping");
        assert_eq!(lookup("damping").unwrap().term, "Wave damping", "the word wave damping had stays");
    }
}
