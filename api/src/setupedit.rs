// SPDX-License-Identifier: AGPL-3.0-or-later
//! Two setup edits the per-object commands do not cover: renaming any setup object with every
//! reference to it (`setup.rename`), and changing a material's values (`material.set`), which
//! also copies a built-in material into the case so its density or viscosity can be changed.

use fluidcraft::case::Case;
use fluidcraft_case::objects::{Named, ObjectList};
use fluidcraft_case::provenance::Provenance;
use fluidcraft_case::setup::{Material, Phases, Provenanced, Setup, SetupKind, SolidShape};
use fluidcraft_case::NodePath;

/// True when a case with this setup is set up in the setup tree: anything but the wind tunnel
/// as its template makes it (one tunnel region, one single-phase physics, nothing that moves,
/// a part of the setup for each of its parts), which keeps its own tree with its parts in
/// `[[tunnel.parts]]`. The tunnel's materials, physics, region and boundaries are its own
/// business: changed, added or picked from the library, they are shown and edited in the wind
/// tunnel's tree, which has the setup's Materials, Physics and Regions folders.
pub fn is_setup_case(s: &Setup) -> bool {
    use fluidcraft_case::setup::templates::WIND_TUNNEL;
    let tunnel = |p: &Provenance| matches!(p, Provenance::Template { template } | Provenance::UserModified { template } if template == WIND_TUNNEL);
    let plain = s.bodies.is_empty()
        && s.panels.is_empty()
        && s.frames.is_empty()
        && s.solids.is_empty()
        && s.fsi.is_empty()
        && s.regions.len() == 1
        && s.physics.len() == 1
        && s.regions.iter().all(|r| r.sea_mesh.is_none() && tunnel(&r.provenance))
        && s.regions.iter().all(|r| r.periodic.is_empty() && r.interfaces.is_empty())
        && s.physics.iter().all(|c| tunnel(&c.provenance) && matches!(c.phases, Phases::Single { .. }) && c.gravity.is_none())
        && s.parts.iter().all(|p| tunnel(&p.provenance));
    !plain
}

/// Rename object `name` of `kind` (a boundary needs its `region`) to `new`. Objects that refer
/// to it by name follow: physics to its materials, boundaries, bodies, panels, solids and FSI
/// couplings to a part (and its surfaces), regions to their physics, panels and frames
/// to their body. Returns the object's new tree node.
pub fn rename(s: &mut Setup, kind: SetupKind, name: &str, region: Option<&str>, new: &str) -> Result<NodePath, String> {
    let new = new.trim();
    if new.contains('/') {
        return Err("a name cannot contain \"/\": it separates the parts of a tree path".into());
    }
    let node = match kind {
        SetupKind::Material => {
            if s.materials.find(name).is_none() && fluidcraft_case::setup::material(name).is_some() {
                return Err(format!("\"{name}\" is a built-in material and keeps its name; copy it into the case first (material.set) to make your own"));
            }
            go(&mut s.materials, name, new, "material")?;
            for c in s.physics.0.iter_mut() {
                let mut hit = false;
                match &mut c.phases {
                    Phases::Single { material, .. } => hit |= follow(material, name, new),
                    Phases::FreeSurface { liquid, gas, .. } => {
                        hit |= follow(liquid, name, new);
                        hit |= follow(gas, name, new);
                    }
                }
                // more fluids: the fluids in between and where they start
                if let Some(mp) = c.multiphase.as_mut() {
                    for f in mp.fluids.iter_mut().chain(mp.start.iter_mut().map(|st| &mut st.material)) {
                        hit |= follow(f, name, new);
                    }
                }
                if hit {
                    c.provenance.touch();
                }
            }
            NodePath::new(&["materials", new])
        }
        SetupKind::Part => {
            go(&mut s.parts, name, new, "part")?;
            let (old, fresh) = (format!("{name}/"), format!("{new}/"));
            let moved = |list: &mut Vec<String>| {
                let mut hit = false;
                for x in list.iter_mut().filter(|x| x.starts_with(&old)) {
                    *x = format!("{fresh}{}", &x[old.len()..]);
                    hit = true;
                }
                hit
            };
            for r in s.regions.0.iter_mut() {
                for b in r.boundaries.0.iter_mut() {
                    if moved(&mut b.surfaces) {
                        b.provenance.touch();
                    }
                }
                for p in r.periodic.0.iter_mut() {
                    if moved(&mut p.side_a) | moved(&mut p.side_b) {
                        p.provenance.touch();
                    }
                }
                for i in r.interfaces.0.iter_mut() {
                    if moved(&mut i.side_a) | moved(&mut i.side_b) {
                        i.provenance.touch();
                    }
                }
            }
            for b in s.bodies.0.iter_mut() {
                if moved(&mut b.surfaces) {
                    b.provenance.touch();
                }
            }
            for p in s.panels.0.iter_mut() {
                if moved(&mut p.surfaces) {
                    p.provenance.touch();
                }
            }
            for x in s.solids.0.iter_mut() {
                let mut hit = false;
                match &mut x.shape {
                    SolidShape::Part { part } => hit |= follow(part, name, new),
                    SolidShape::ThinWall { surfaces, .. } => hit |= moved(surfaces),
                }
                for b in x.boundaries.iter_mut() {
                    hit |= moved(&mut b.surfaces);
                }
                if hit {
                    x.provenance.touch();
                }
            }
            fluidcraft_case::fsi::rename_surfaces(s, &old, &fresh);
            // far-field noise from the part's walls, particles released from its surfaces
            if let Some(a) = s.acoustics.as_mut() {
                for src in a.sources.iter_mut() {
                    if let fluidcraft_case::acoustics::SourceShape::Walls { surfaces } = &mut src.shape {
                        moved(surfaces);
                    }
                }
            }
            for x in s.injectors.0.iter_mut() {
                if let fluidcraft_case::particles::InjectorShape::Surface { boundary, .. } = &mut x.shape {
                    if let Some(rest) = boundary.strip_prefix(&old) {
                        *boundary = format!("{fresh}{rest}");
                        x.provenance.touch();
                    }
                }
            }
            NodePath::new(&["geometry", new])
        }
        SetupKind::Physics => {
            go(&mut s.physics, name, new, "physics")?;
            for r in s.regions.0.iter_mut() {
                if follow(&mut r.physics, name, new) {
                    r.provenance.touch();
                }
            }
            NodePath::new(&["physics", new])
        }
        SetupKind::Region => {
            go(&mut s.regions, name, new, "region")?;
            NodePath::new(&["regions", new])
        }
        SetupKind::Boundary => {
            let rn = region.ok_or("give the boundary's region")?;
            let i = s.regions.find(rn).ok_or_else(|| format!("no region named \"{rn}\""))?;
            go(&mut s.regions.0[i].boundaries, name, new, "boundary")?;
            // what names the boundary: burners of fires, particles released from it, its own
            // erosion settings (of the region's physics)
            let physics = s.regions.0[i].physics.clone();
            if let Some(c) = s.physics.0.iter_mut().find(|c| c.name == physics) {
                let mut hit = false;
                for f in c.fires.iter_mut() {
                    if let fluidcraft_case::fire::FireShape::Burner { boundary, .. } = &mut f.shape {
                        hit |= follow(boundary, name, new);
                    }
                }
                if let Some(e) = c.particles.as_mut().and_then(|p| p.erosion.as_mut()) {
                    for w in e.walls.iter_mut() {
                        hit |= follow(&mut w.boundary, name, new);
                    }
                }
                if hit {
                    c.provenance.touch();
                }
            }
            for x in s.injectors.0.iter_mut() {
                if let fluidcraft_case::particles::InjectorShape::Surface { boundary, .. } = &mut x.shape {
                    if follow(boundary, name, new) {
                        x.provenance.touch();
                    }
                }
            }
            NodePath::new(&["regions", rn, new])
        }
        SetupKind::Body => {
            go(&mut s.bodies, name, new, "body")?;
            for x in s.panels.0.iter_mut() {
                if follow(&mut x.body, name, new) {
                    x.provenance.touch();
                }
            }
            for x in s.frames.0.iter_mut() {
                if x.body.as_mut().is_some_and(|b| follow(b, name, new)) {
                    x.provenance.touch();
                }
            }
            NodePath::new(&["bodies", new])
        }
        SetupKind::Panels => {
            go(&mut s.panels, name, new, "panels")?;
            NodePath::new(&["panels", new])
        }
        SetupKind::Frame => {
            go(&mut s.frames, name, new, "frame")?;
            // an inlet's direction written in the frame
            for r in s.regions.0.iter_mut() {
                for b in r.boundaries.0.iter_mut() {
                    if b.direction_frame.as_mut().is_some_and(|f| follow(f, name, new)) {
                        b.provenance.touch();
                    }
                }
            }
            NodePath::new(&["frames", new])
        }
        SetupKind::Zone => {
            let rn = region.ok_or("give the zone's region")?;
            let i = s.regions.find(rn).ok_or_else(|| format!("no region named \"{rn}\""))?;
            go(&mut s.regions.0[i].zones, name, new, "zone")?;
            // walls that turn with the zone follow it
            for b in s.regions.0[i].boundaries.0.iter_mut() {
                if let Some(fluidcraft_case::rotation::WallMotion::WithZone { zone }) = b.motion.as_mut() {
                    if follow(zone, name, new) {
                        b.provenance.touch();
                    }
                }
            }
            NodePath::new(&["regions", rn, "zones", new])
        }
        SetupKind::Periodic => {
            let rn = region.ok_or("give the periodic pair's region")?;
            let i = s.regions.find(rn).ok_or_else(|| format!("no region named \"{rn}\""))?;
            go(&mut s.regions.0[i].periodic, name, new, "periodic pair")?;
            NodePath::new(&["regions", rn, "periodic", new])
        }
        SetupKind::Interface => {
            let rn = region.ok_or("give the interface's region")?;
            let i = s.regions.find(rn).ok_or_else(|| format!("no region named \"{rn}\""))?;
            go(&mut s.regions.0[i].interfaces, name, new, "interface")?;
            NodePath::new(&["regions", rn, "interfaces", new])
        }
        SetupKind::Solid => {
            go(&mut s.solids, name, new, "solid")?;
            fluidcraft_case::solid::contacts_follow(s, name, Some(new));
            NodePath::new(&["solids", new])
        }
        SetupKind::Fsi => {
            go(&mut s.fsi, name, new, "FSI coupling")?;
            NodePath::new(&["fsi", new])
        }
        SetupKind::Injector => {
            go(&mut s.injectors, name, new, "injector")?;
            NodePath::new(&["injectors", new])
        }
    };
    Ok(node)
}

/// Rename setup object `name` of `kind` (a boundary needs its `region`) to `new` in case `c`, with
/// every reference to it: the setup's own ([`rename`]) and the case's outside the setup
/// ([`Case::follow_setup_rename`]: reports and scenes on its surfaces, the parameter study, mesh
/// controls, bound numbers, accepted deviations). A wind tunnel's part (`[[tunnel.parts]]`) is
/// renamed with its setup part. Every rename command goes through here: `setup.rename` and
/// `parts.rename`. Returns the object's new tree node.
pub fn rename_in_case(c: &mut Case, kind: SetupKind, name: &str, region: Option<&str>, new: &str) -> Result<NodePath, String> {
    let new = new.trim();
    let tunnel_part = kind == SetupKind::Part && c.tunnel.parts.iter().any(|p| p.name == name);
    if tunnel_part {
        fluidcraft::parts::check_name(new)?;
        if new != name && c.tunnel.parts.iter().any(|p| p.name == new) {
            return Err(format!("there is already a part \"{new}\""));
        }
    }
    // a wind tunnel's part has a setup part of its name once the setup is in step with it
    let node = if tunnel_part && c.setup.parts.find(name).is_none() {
        c.rename_part_surfaces(name, new);
        NodePath::new(&["geometry", new])
    } else {
        rename(&mut c.setup, kind, name, region, new)?
    };
    let new = node.0.rsplit('/').next().unwrap_or(new).to_string();
    if tunnel_part {
        if let Some(p) = c.tunnel.parts.iter_mut().find(|p| p.name == name) {
            p.name = new.clone();
        }
    }
    c.follow_setup_rename(kind, region, name, &new);
    // other objects' numbers that follow parameters stay bound (a part's, a boundary's and a
    // region's are followed above)
    if !matches!(kind, SetupKind::Part | SetupKind::Boundary | SetupKind::Region) {
        if let Some(old) = node.parent().map(|n| n.child(name)) {
            c.follow_binding_nodes(&old.0, &node.0);
        }
    }
    Ok(node)
}

/// Rename item `name` of `list`, marking it changed by the user.
fn go<T: Named + Clone + Provenanced>(list: &mut ObjectList<T>, name: &str, new: &str, what: &str) -> Result<(), String> {
    let i = list.find(name).ok_or_else(|| format!("no {what} named \"{name}\""))?;
    let n = list.check_name(i, new)?;
    if n != name {
        let o = list.get_mut(i).expect("found above");
        o.set_name(n);
        o.provenance_mut().touch();
    }
    Ok(())
}

/// Point a reference at the new name. True when it pointed at the old one.
fn follow(r: &mut String, old: &str, new: &str) -> bool {
    if r == old && old != new {
        *r = new.to_string();
        true
    } else {
        false
    }
}

/// Change a material's density and viscosity (matched by name). A built-in material (air,
/// water, sea water) is copied into the case with the new values, so the case uses its own.
pub fn set_material(s: &mut Setup, mut m: Material) -> Result<NodePath, String> {
    if !(m.density > 0.0 && m.density.is_finite()) || !(m.viscosity > 0.0 && m.viscosity.is_finite()) {
        return Err("a material needs a density and a viscosity above zero".into());
    }
    if let Some(p) = m.sutherland.and_then(|s| s.problem()) {
        return Err(p);
    }
    if let Some(p) = m.non_newtonian.and_then(|n| n.problem()) {
        return Err(p);
    }
    if let Some(p) = m.laws.problem() {
        return Err(p);
    }
    if let Some(p) = m.phase_change.and_then(|c| c.problem()) {
        return Err(p);
    }
    let name = m.name.clone();
    match s.materials.find(&name) {
        Some(i) => {
            let o = s.materials.get_mut(i).expect("found above");
            let mut p = o.provenance.clone();
            p.touch();
            m.provenance = p;
            *o = m;
        }
        None if fluidcraft_case::setup::material(&name).is_some() => {
            m.provenance = Provenance::User;
            s.materials.add(m);
        }
        None => return Err(format!("no material named \"{name}\"; add it with material.add")),
    }
    Ok(NodePath::new(&["materials", &name]))
}

// ------------------------------------------------------------------- duplicate and move

/// Run `$body` on the list of setup objects of `$kind` (a boundary, zone, periodic pair or
/// interface needs its `$region`), as `$l`.
macro_rules! on_list {
    ($s:expr, $kind:expr, $region:expr, $l:ident => $body:expr) => {{
        fn region_of<'a>(s: &'a mut Setup, r: Option<&str>) -> Result<&'a mut fluidcraft_case::setup::Region, String> {
            let r = r.ok_or("give the region of this object")?;
            let i = s.regions.find(r).ok_or_else(|| format!("no region named \"{r}\""))?;
            Ok(s.regions.get_mut(i).expect("found above"))
        }
        match $kind {
            SetupKind::Material => {
                let $l = &mut $s.materials;
                $body
            }
            SetupKind::Part => {
                let $l = &mut $s.parts;
                $body
            }
            SetupKind::Physics => {
                let $l = &mut $s.physics;
                $body
            }
            SetupKind::Region => {
                let $l = &mut $s.regions;
                $body
            }
            SetupKind::Boundary => {
                let $l = &mut region_of(&mut *$s, $region)?.boundaries;
                $body
            }
            SetupKind::Zone => {
                let $l = &mut region_of(&mut *$s, $region)?.zones;
                $body
            }
            SetupKind::Periodic => {
                let $l = &mut region_of(&mut *$s, $region)?.periodic;
                $body
            }
            SetupKind::Interface => {
                let $l = &mut region_of(&mut *$s, $region)?.interfaces;
                $body
            }
            SetupKind::Body => {
                let $l = &mut $s.bodies;
                $body
            }
            SetupKind::Panels => {
                let $l = &mut $s.panels;
                $body
            }
            SetupKind::Frame => {
                let $l = &mut $s.frames;
                $body
            }
            SetupKind::Solid => {
                let $l = &mut $s.solids;
                $body
            }
            SetupKind::Fsi => {
                let $l = &mut $s.fsi;
                $body
            }
            SetupKind::Injector => {
                let $l = &mut $s.injectors;
                $body
            }
        }
    }};
}

/// Move object `name` of `kind` by `by` places in its list (`-1` one earlier, `1` one later).
/// Returns its tree node.
pub fn move_object(s: &mut Setup, kind: SetupKind, name: &str, region: Option<&str>, by: isize) -> Result<NodePath, String> {
    if by == 0 {
        return Err("`by` is 0: give how many places to move it, negative for earlier".into());
    }
    on_list!(s, kind, region, l => {
        let i = l.find(name).ok_or_else(|| format!("no {} named \"{name}\" to move (a built-in material is not in the case's list)", word(kind)))?;
        let n = l.len();
        l.shift(i, by).ok_or_else(|| {
            if by < 0 && i == 0 {
                format!("\"{name}\" is the first in its list")
            } else if by > 0 && i + 1 == n {
                format!("\"{name}\" is the last in its list")
            } else {
                format!("\"{name}\" cannot move {} places: its list has {n} objects and it is number {}", by.abs(), i + 1)
            }
        })?;
    });
    Ok(node_of(kind, name, region))
}

pub fn word(kind: SetupKind) -> &'static str {
    match kind {
        SetupKind::Material => "material",
        SetupKind::Part => "part",
        SetupKind::Physics => "physics",
        SetupKind::Region => "region",
        SetupKind::Boundary => "boundary",
        SetupKind::Zone => "zone",
        SetupKind::Periodic => "periodic pair",
        SetupKind::Interface => "interface",
        SetupKind::Body => "body",
        SetupKind::Panels => "panel grid",
        SetupKind::Frame => "frame",
        SetupKind::Solid => "solid",
        SetupKind::Fsi => "FSI coupling",
        SetupKind::Injector => "injector",
    }
}

/// The tree node of a setup object.
pub fn node_of(kind: SetupKind, name: &str, region: Option<&str>) -> NodePath {
    let r = region.unwrap_or_default();
    match kind {
        SetupKind::Material => NodePath::new(&["materials", name]),
        SetupKind::Part => NodePath::new(&["geometry", name]),
        SetupKind::Physics => NodePath::new(&["physics", name]),
        SetupKind::Region => NodePath::new(&["regions", name]),
        SetupKind::Boundary => NodePath::new(&["regions", r, name]),
        SetupKind::Zone => NodePath::new(&["regions", r, "zones", name]),
        SetupKind::Periodic => NodePath::new(&["regions", r, "periodic", name]),
        SetupKind::Interface => NodePath::new(&["regions", r, "interfaces", name]),
        SetupKind::Body => NodePath::new(&["bodies", name]),
        SetupKind::Panels => NodePath::new(&["panels", name]),
        SetupKind::Frame => NodePath::new(&["frames", name]),
        SetupKind::Solid => NodePath::new(&["solids", name]),
        SetupKind::Fsi => NodePath::new(&["fsi", name]),
        SetupKind::Injector => NodePath::new(&["injectors", name]),
    }
}

/// Put a copy of a region right after it, named "<name> copy": its boundaries, zones, periodic
/// pairs and interfaces with it, the surfaces of boundaries and sides of pairs left out (a
/// surface belongs to one boundary).
pub fn duplicate_region(s: &mut Setup, name: &str) -> Result<String, String> {
    let i = s.regions.find(name).ok_or_else(|| format!("no region named \"{name}\""))?;
    let at = s.regions.duplicate(i).ok_or("no such region")?;
    let copy = s.regions.get_mut(at).expect("just inserted");
    for b in copy.boundaries.0.iter_mut() {
        b.surfaces.clear();
    }
    for p in copy.periodic.0.iter_mut() {
        p.side_a.clear();
        p.side_b.clear();
    }
    for p in copy.interfaces.0.iter_mut() {
        p.side_a.clear();
        p.side_b.clear();
    }
    copy.provenance_mut().touch();
    Ok(copy.name.clone())
}

/// Put a copy of a part right after it, named "<name> copy", with the same file and placement;
/// its surfaces are named after the copy.
pub fn duplicate_part(s: &mut Setup, name: &str) -> Result<String, String> {
    let i = s.parts.find(name).ok_or_else(|| format!("no part named \"{name}\""))?;
    let at = s.parts.duplicate(i).ok_or("no such part")?;
    let copy = s.parts.get_mut(at).expect("just inserted");
    copy.provenance_mut().touch();
    Ok(copy.name.clone())
}

/// Move the last object of the list of `kind` to just after `after` (a copy a `.add` command put
/// at the end).
pub fn place_after(s: &mut Setup, kind: SetupKind, region: Option<&str>, last: &str, after: &str) -> Result<(), String> {
    on_list!(s, kind, region, l => {
        let (Some(from), Some(i)) = (l.find(last), l.find(after)) else { return Ok(()) };
        let to = if from > i { i + 1 } else { i };
        l.shift(from, to as isize - from as isize);
    });
    Ok(())
}

/// The names of the list of `kind`, for finding what a command added.
pub fn names(s: &mut Setup, kind: SetupKind, region: Option<&str>) -> Result<Vec<String>, String> {
    Ok(on_list!(s, kind, region, l => l.iter().map(|x| x.name().to_string()).collect::<Vec<_>>()))
}

/// The objects of the list of `kind` as plain data.
pub(crate) fn values(s: &mut Setup, kind: SetupKind, region: Option<&str>) -> Result<Vec<serde_json::Value>, String> {
    Ok(on_list!(s, kind, region, l => l.iter().map(|x| serde_json::to_value(x).unwrap_or_default()).collect::<Vec<_>>()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use fluidcraft_case::setup::templates::{free_fall_lifeboat, Lifeboat};

    fn boat() -> Setup {
        free_fall_lifeboat(&Lifeboat {
            hull: "hull.stl".into(),
            scale: 1.0,
            mass: 14000.0,
            cg: [4.0, 0.0, 1.2],
            inertia: [2e4, 1e5, 1e5],
            drop_height: 32.0,
            ramp_angle: 35f64.to_radians(),
            slide_length: 6.0,
            water: "Sea water".into(),
            hull_length: Some(8.0),
        })
    }

    fn errors(s: &Setup) -> Vec<String> {
        s.issues().into_iter().filter(|i| i.is_error()).map(|i| i.message).collect()
    }

    #[test]
    fn references_follow_a_rename() {
        let mut s = boat();
        assert_eq!(rename(&mut s, SetupKind::Body, "Lifeboat", None, "Boat").unwrap().0, "bodies/Boat");
        assert_eq!(s.panels.get(0).unwrap().body, "Boat");
        assert_eq!(s.frames.by_name("Lifeboat").unwrap().body.as_deref(), Some("Boat"), "the frame keeps its own name");
        assert!(matches!(s.bodies.get(0).unwrap().provenance, Provenance::UserModified { .. }));
        assert!(matches!(s.panels.get(0).unwrap().provenance, Provenance::UserModified { .. }), "objects whose reference changed are changed too");

        rename(&mut s, SetupKind::Part, "Hull", None, "Boat hull").unwrap();
        assert_eq!(s.bodies.get(0).unwrap().surfaces, ["Boat hull/surface"]);
        assert_eq!(s.regions.get(0).unwrap().boundaries.by_name("Hull").unwrap().surfaces, ["Boat hull/surface"]);
        assert_eq!(s.panels.get(0).unwrap().surfaces, ["Boat hull/surface"]);

        rename(&mut s, SetupKind::Physics, "Water and air", None, "Sea and air").unwrap();
        assert_eq!(s.regions.get(0).unwrap().physics, "Sea and air");
        assert_eq!(rename(&mut s, SetupKind::Boundary, "Top", Some("Sea"), "Sky").unwrap().0, "regions/Sea/Sky");
        assert_eq!(rename(&mut s, SetupKind::Region, "Sea", None, "Ocean").unwrap().0, "regions/Ocean");
        assert!(errors(&s).is_empty(), "{:?}", errors(&s));

        // what is refused
        assert!(rename(&mut s, SetupKind::Boundary, "Sky", None, "Top").unwrap_err().contains("region"));
        assert!(rename(&mut s, SetupKind::Frame, "Earth", None, "Lifeboat").unwrap_err().contains("already used"));
        assert!(rename(&mut s, SetupKind::Frame, "Earth", None, " ").unwrap_err().contains("empty"));
        assert!(rename(&mut s, SetupKind::Frame, "Earth", None, "a/b").unwrap_err().contains('/'));
        assert!(rename(&mut s, SetupKind::Material, "Air", None, "Gas").unwrap_err().contains("built-in"));
    }

    #[test]
    fn a_solid_follows_its_part_and_can_be_renamed() {
        use fluidcraft_case::solid::{Solid, SolidBc};
        let mut s = boat();
        s.apply(fluidcraft_case::setup::SetupEdit::AddSolid { solid: Solid::part("Ballast", "Hull", "Steel") }).unwrap();
        s.apply(fluidcraft_case::setup::SetupEdit::SetSolidBoundary {
            name: "Ballast".into(),
            surfaces: vec!["Hull/surface".into()],
            condition: Some(SolidBc::Adiabatic),
        })
        .unwrap();
        rename(&mut s, SetupKind::Part, "Hull", None, "Boat hull").unwrap();
        let b = s.solids.by_name("Ballast").unwrap();
        assert_eq!(b.part_name(), Some("Boat hull"));
        assert_eq!(b.boundaries[0].surfaces, ["Boat hull/surface"]);
        assert_eq!(rename(&mut s, SetupKind::Solid, "Ballast", None, "Keel").unwrap().0, "solids/Keel");
        assert!(s.solids.by_name("Keel").is_some());
    }

    #[test]
    fn a_built_in_material_is_copied_into_the_case_to_change_it() {
        let mut s = boat();
        let mut sea = fluidcraft_case::setup::material("Sea water").unwrap();
        sea.density = 1027.0;
        assert_eq!(set_material(&mut s, sea.clone()).unwrap().0, "materials/Sea water");
        assert_eq!(s.material("Sea water").unwrap().density, 1027.0, "the case's own comes before the library");
        sea.viscosity = 1.3e-3;
        set_material(&mut s, sea).unwrap();
        assert_eq!(s.materials.len(), 1, "changed in place the second time");
        // now it is the case's own, it can be renamed and the physics follows
        rename(&mut s, SetupKind::Material, "Sea water", None, "Cold sea water").unwrap();
        assert!(matches!(&s.physics.get(0).unwrap().phases, Phases::FreeSurface { liquid, .. } if liquid == "Cold sea water"));
        assert!(errors(&s).is_empty(), "{:?}", errors(&s));
        let bad = Material { name: "Air".into(), density: 0.0, viscosity: 1e-5, thermal: None, sutherland: None, vapour_pressure: None, non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User };
        assert!(set_material(&mut s, bad).is_err());
        let unknown = Material { name: "Oil".into(), density: 900.0, viscosity: 0.1, thermal: None, sutherland: None, vapour_pressure: None, non_newtonian: None, phase_change: None, laws: Default::default(), provenance: Provenance::User };
        assert!(set_material(&mut s, unknown).unwrap_err().contains("material.add"));
    }

    #[test]
    fn burners_injectors_and_erosion_follow_a_boundary_rename() {
        use fluidcraft_case::particles::{Injector, InjectorShape};
        let mut s = boat();
        let fire: fluidcraft_case::fire::Fire =
            serde_json::from_str(r#"{"name": "Pan", "shape": {"type": "burner", "boundary": "Top"}, "hrr": {"type": "constant", "hrr": 1e5}, "fuel": {"preset": "methane"}}"#).unwrap();
        s.physics.0[0].fires.push(fire);
        let erosion = fluidcraft_case::erosion::Erosion { walls: vec![fluidcraft_case::erosion::WallErosion { boundary: "Top".into(), off: true, ..Default::default() }], ..Default::default() };
        let model = fluidcraft_case::particles::ParticleModel { erosion: Some(erosion), ..Default::default() };
        s.physics.0[0].particles = Some(model);
        s.injectors.add(Injector { shape: InjectorShape::Surface { boundary: "Top".into(), speed: None }, ..Injector::point("Spray", [0.0; 3], 1e-4, 1000.0) });
        s.injectors.add(Injector { shape: InjectorShape::Surface { boundary: "Hull/surface".into(), speed: None }, ..Injector::point("Hull spray", [0.0; 3], 1e-4, 1000.0) });
        rename(&mut s, SetupKind::Boundary, "Top", Some("Sea"), "Sky").unwrap();
        let c = s.physics.get(0).unwrap();
        assert!(matches!(&c.fires[0].shape, fluidcraft_case::fire::FireShape::Burner { boundary, .. } if boundary == "Sky"));
        assert_eq!(c.particles.as_ref().unwrap().erosion.as_ref().unwrap().walls[0].boundary, "Sky");
        assert!(matches!(&s.injectors.get(0).unwrap().shape, InjectorShape::Surface { boundary, .. } if boundary == "Sky"));
        // a part's surfaces in the same places
        rename(&mut s, SetupKind::Part, "Hull", None, "Boat").unwrap();
        assert!(matches!(&s.injectors.get(1).unwrap().shape, InjectorShape::Surface { boundary, .. } if boundary == "Boat/surface"));
    }

    #[test]
    fn walls_that_turn_with_a_zone_follow_its_rename() {
        use fluidcraft_case::rotation::WallMotion;
        let mut s = boat();
        let rn = s.regions.get(0).unwrap().name.clone();
        let r = &mut s.regions.0[0];
        r.zones.add(serde_json::from_value(serde_json::json!({"name": "Rotor", "shape": {"type": "cylinder", "centre": [0, 0, 0], "axis": [0, 0, 1], "radius": 1, "length": 1},
                                                            "model": {"type": "rotating", "rpm": 100}})).unwrap());
        r.boundaries.0[0].motion = Some(WallMotion::WithZone { zone: "Rotor".into() });
        rename(&mut s, SetupKind::Zone, "Rotor", Some(&rn), "Impeller").unwrap();
        let b = &s.regions.get(0).unwrap().boundaries.0[0];
        assert_eq!(b.motion, Some(WallMotion::WithZone { zone: "Impeller".into() }));
        assert!(matches!(b.provenance, Provenance::UserModified { .. } | Provenance::User));
    }
}
