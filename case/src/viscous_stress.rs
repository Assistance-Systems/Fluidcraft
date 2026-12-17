// SPDX-License-Identifier: AGPL-3.0-or-later
//! The full viscous stress at the free surface: the setting and the case check.
//!
//! The momentum equation of a free-surface (VOF) run takes the viscous force of the mixture as
//! the Laplacian ∇·(μ ∇u). The stress of a Newtonian fluid is μ (∇u + (∇u)ᵀ) (Batchelor 1967,
//! §3.3; Landau & Lifshitz, *Fluid Mechanics*, §15), and the transposed part ∇·(μ (∇u)ᵀ) =
//! (∇u)ᵀ·∇μ is zero where the viscosity is uniform, so inside each fluid the Laplacian is the
//! whole force. At the interface the viscosity jumps (a factor 55 from water to air, 10⁵ and
//! more for oils) and the part is then half of the interface's normal viscous stress and the
//! rest of its tangential stress: a wave on a viscous liquid, whose damping is carried by that
//! stress (Lamb, *Hydrodynamics*, 6th ed., 1932, arts. 348–349), decays at about half its rate
//! without it. `full_viscous_stress` on adds the part, explicitly, from the faces of the cells
//! where the viscosity differs (`fluidcraft_fv::vof::inter`, `Settings::full_viscous_stress`).
//!
//! Off by default: for water and air at the Reynolds numbers of ships and waves the part is
//! small next to inertia and the run is as it was. Worth switching on for viscous liquids (oils,
//! glycerol, melts), small waves and slow flows, where viscous damping of the interface matters
//! (the advisor says when: `bp.vof_viscous_damping.wave`). It is not available on the GPU: a run
//! with it on goes to the CPU. The case check says when the setting would not be used.

use crate::issue::{Issue, NodePath};
use crate::setup::Continuum;
use serde_json::json;

/// The case checks of physics `c` (`node`: its tree node): the full viscous stress is on, but
/// the physics has no free surface to use it at.
pub fn issues(c: &Continuum, node: &NodePath) -> Vec<Issue> {
    let mut v = vec![];
    if c.full_viscous_stress && !c.free_surface() {
        v.push(
            Issue::warning(node.clone(), "the full viscous stress at the interface is on, but this physics has no free surface: the run goes without it")
                .rule("physics.full_viscous_stress_unused")
                .fix("Switch it off", "full_viscous_stress.set", json!({"physics": c.name, "on": false})),
        );
    }
    v
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::setup::{Phases, Setup, SetupEdit, Time};

    fn sea() -> Setup {
        let air = crate::setup::material("Air").unwrap();
        let mut s = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        let c = &mut s.physics.0[0];
        c.phases = Phases::FreeSurface { liquid: "Water".into(), gas: "Air".into(), compressible_gas: false };
        c.time = Time::Transient;
        c.gravity = Some(crate::setup::STANDARD_GRAVITY);
        s
    }

    fn edit(s: &mut Setup, on: bool) -> Result<(), String> {
        let e: SetupEdit = serde_json::from_value(json!({"command": "full_viscous_stress.set", "physics": "Fluid", "on": on})).unwrap();
        assert_eq!(e.id(), "full_viscous_stress.set");
        s.apply(e).map(|_| ())
    }

    fn unused(s: &Setup) -> Vec<String> {
        s.issues().into_iter().filter(|i| i.rule == "physics.full_viscous_stress_unused").map(|i| i.rule).collect()
    }

    #[test]
    fn it_is_off_by_default_and_old_files_load_and_save_as_they_were() {
        let s = sea();
        let c = &s.physics.0[0];
        assert!(!c.full_viscous_stress);
        // off is not written: a file saved before there was the setting reads the same, and a case saved with it off is byte for byte what it was
        let j = serde_json::to_value(c).unwrap();
        assert!(j.get("full_viscous_stress").is_none(), "{j}");
        let back: Continuum = serde_json::from_value(j).unwrap();
        assert_eq!(&back, c);
        // on is written, and read back
        let mut s = sea();
        edit(&mut s, true).unwrap();
        let j = serde_json::to_value(&s.physics.0[0]).unwrap();
        assert_eq!(j["full_viscous_stress"], json!(true));
        let back: Continuum = serde_json::from_value(j).unwrap();
        assert!(back.full_viscous_stress);
    }

    #[test]
    fn the_command_switches_it_and_a_physics_without_a_free_surface_is_told_it_is_unused() {
        let mut s = sea();
        edit(&mut s, true).unwrap();
        assert!(s.physics.0[0].full_viscous_stress);
        assert!(unused(&s).is_empty(), "{:?}", unused(&s));
        edit(&mut s, false).unwrap();
        assert!(!s.physics.0[0].full_viscous_stress);
        // a physics of one fluid: nothing to use it at, with the fix that switches it off
        let air = crate::setup::material("Air").unwrap();
        let mut single = crate::setup::templates::wind_tunnel("part.stl".into(), 1.0, 10.0, air);
        single.physics.0[0].full_viscous_stress = true;
        assert_eq!(unused(&single), vec!["physics.full_viscous_stress_unused"]);
        let fix = single.issues().into_iter().find(|i| i.rule == "physics.full_viscous_stress_unused").unwrap().fix.unwrap();
        let mut p = fix.params.clone();
        p["command"] = json!(fix.command);
        single.apply(serde_json::from_value::<SetupEdit>(p).unwrap()).unwrap();
        assert!(!single.physics.0[0].full_viscous_stress && unused(&single).is_empty());
        // a physics that is not there
        let e: SetupEdit = serde_json::from_value(json!({"command": "full_viscous_stress.set", "physics": "Nope", "on": true})).unwrap();
        assert!(sea().apply(e).is_err());
    }
}
