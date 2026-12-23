// SPDX-License-Identifier: AGPL-3.0-or-later
//! Coordinates in the properties panel, always as X, Y and Z of the case's coordinate system
//! (never "up", "downstream" or "sideways"): points, directions with axis buttons, planes given
//! by an axis and a position on it, rows of planes along their normal, and even sample grids.
//!
//! Every number is the panel's one number field ([`crate::quantity::Num`]): typed in the unit
//! shown, with a unit of its own ("25 mm", "2 in") or as an expression, handed over on Enter, Tab
//! or a click elsewhere. Dragging the axis letter before a number of an X, Y, Z row, or the unit
//! after a number on its own, fine-tunes it; a click on the number never changes it. With a
//! [`Bind`], the numbers are fields of a node of the case and may follow parameters (ƒx).

use crate::app::field;
use crate::expr_input::Fx;
use crate::quantity::{in_unit, si_of, with_fx, Num, Range, Typed};
use crate::tree::Command;
use eframe::egui;
use fluidcraft_case::scene::Repeat;
use fluidcraft_case::units::Dim;

pub const AXES: [&str; 3] = ["X", "Y", "Z"];

/// The numbers of a node of the case that may follow parameters (ƒx): its bindings, and where
/// the commands that bind and unbind them go.
pub struct Bind<'a> {
    pub fx: &'a Fx,
    pub out: &'a mut Vec<Command>,
}

/// The ƒx and the command list of `bind`, apart.
fn parts<'b>(bind: Option<&'b mut Bind<'_>>) -> (Option<&'b Fx>, Option<&'b mut Vec<Command>>) {
    match bind {
        Some(b) => (Some(b.fx), Some(&mut *b.out)),
        None => (None, None),
    }
}

/// An id for a field of this place in the panel, the same from frame to frame as long as the
/// panel draws the same widgets before it (as an egui widget's own id is), which no other
/// widget gets.
fn own_id(ui: &mut egui::Ui) -> egui::Id {
    let id = ui.next_auto_id();
    ui.skip_ahead_auto_ids(1);
    id
}

/// A point: X, Y and Z in metres.
pub fn point(ui: &mut egui::Ui, p: &mut [f64; 3], step: f64) -> bool {
    three(ui, p, "m", Dim::LENGTH, step, None, "")
}

/// A point whose numbers are fields `field.0`, `field.1` and `field.2` of the node of `bind`.
pub fn point_bound(ui: &mut egui::Ui, p: &mut [f64; 3], step: f64, bind: Option<&mut Bind>, field: &str) -> bool {
    three(ui, p, "m", Dim::LENGTH, step, bind, field)
}

/// A vector: X, Y and Z, in the unit `suffix` names (none: a direction).
pub fn vector(ui: &mut egui::Ui, n: &mut [f64; 3], step: f64, suffix: &str) -> bool {
    three(ui, n, suffix.trim(), Dim::NONE, step, None, "")
}

/// A vector whose numbers are fields `field.0`, `field.1` and `field.2` of the node of `bind`.
pub fn vector_bound(ui: &mut egui::Ui, n: &mut [f64; 3], step: f64, suffix: &str, bind: Option<&mut Bind>, field: &str) -> bool {
    three(ui, n, suffix.trim(), Dim::NONE, step, bind, field)
}

/// Three numbers X, Y, Z in `unit` (of kind `dim`), each typed, or dragged by its letter by `step`
/// a point. With `bind`, number `k` is field `field.k` of its node and may follow an expression:
/// "${x0}" typed in it binds it, and the row shows a line for each number when one follows one.
fn three(ui: &mut egui::Ui, v: &mut [f64; 3], unit: &str, dim: Dim, step: f64, bind: Option<&mut Bind>, field: &str) -> bool {
    let base = own_id(ui);
    let fields = [0, 1, 2].map(|k| format!("{field}.{k}"));
    let (fx, mut out) = parts(bind);
    let can = |k: usize| fx.is_some_and(|f| f.can_bind(&fields[k]));
    let mut changed = false;
    if fx.is_some_and(|f| fields.iter().any(|x| f.active(ui, x))) {
        ui.vertical(|ui| {
            for k in 0..3 {
                crate::app::in_row(ui, |ui| {
                    let mut none = vec![];
                    let sink = out.as_deref_mut().unwrap_or(&mut none);
                    let o = with_fx(ui, fx, &fields[k], unit, sink, |values| Num::new(base.with(k), Some(v[k]), unit, dim).prefix(AXES[k]).drag(step).follows(values).width(56.0).fit());
                    if let Some(Typed::Value(x)) = o.and_then(|o| o.typed) {
                        v[k] = x;
                        changed = true;
                    }
                });
            }
        });
        return changed;
    }
    crate::app::in_row(ui, |ui| {
        for k in 0..3 {
            let values = fx.filter(|_| can(k)).map(Fx::values);
            let o = Num::new(base.with(k), Some(v[k]), unit, dim).prefix(AXES[k]).no_unit().drag(step).follows(values).width(48.0).fit().show(ui);
            match o.typed {
                Some(Typed::Value(x)) => {
                    v[k] = x;
                    changed = true;
                }
                Some(Typed::Bind(e)) => {
                    if let (Some(f), Some(out)) = (fx, out.as_deref_mut()) {
                        out.push(f.bind(&fields[k], &e));
                    }
                }
                _ => {}
            }
        }
        if !unit.is_empty() {
            ui.weak(unit);
        }
        // its X first; then each number has its own
        if let Some(f) = fx.filter(|_| (0..3).all(can)) {
            f.button(ui, &fields[0]);
        }
    });
    changed
}

/// One number in `unit` (of kind `dim`), after `prefix`, with its unit after it, which a drag
/// fine-tunes by `step` a point; only values in `range` are taken. With `bind`, it is field
/// `field` of its node and may follow an expression.
#[allow(clippy::too_many_arguments)]
pub fn number(ui: &mut egui::Ui, v: &mut f64, unit: &str, dim: Dim, step: f64, range: Range, prefix: Option<&str>, bind: Option<&mut Bind>, field: &str) -> bool {
    let id = own_id(ui);
    let (fx, out) = parts(bind);
    let mut none = vec![];
    let o = with_fx(ui, fx, field, unit, out.unwrap_or(&mut none), |values| {
        let n = Num::new(id, Some(*v), unit, dim).drag(step).range(range).follows(values).width(64.0).fit();
        match prefix {
            Some(p) => n.prefix(p),
            None => n,
        }
    });
    match o.and_then(|o| o.typed) {
        Some(Typed::Value(x)) => {
            *v = x;
            true
        }
        _ => false,
    }
}

/// A number kept in `unit` itself rather than in SI units (a field's value, which is in the unit
/// the field is written in), as [`number`] shows one.
pub fn number_in_unit(ui: &mut egui::Ui, v: &mut f64, unit: &str, step: f64, prefix: Option<&str>) -> bool {
    let mut si = si_of(*v, unit);
    let changed = number(ui, &mut si, unit, Dim::NONE, step, Range::ANY, prefix, None, "");
    if changed {
        *v = in_unit(si, unit);
    }
    changed
}

/// A whole number from `lo` to `hi` (a count), typed; one outside is refused with the range in
/// words.
pub fn count(ui: &mut egui::Ui, n: &mut u32, lo: u32, hi: u32, prefix: Option<&str>) -> bool {
    let id = own_id(ui);
    let num = Num::new(id, Some(f64::from(*n)), "", Dim::NONE).whole().range(Range::between(f64::from(lo), f64::from(hi))).width(48.0).fit();
    let num = match prefix {
        Some(p) => num.prefix(p).drag(0.0),
        None => num,
    };
    match num.show(ui).typed {
        Some(Typed::Value(x)) => {
            *n = x.round() as u32;
            true
        }
        _ => false,
    }
}

/// The axis `n` runs along (either way), if it runs along one.
pub fn axis_of(n: &[f64; 3]) -> Option<usize> {
    let nonzero: Vec<usize> = (0..3).filter(|k| n[*k] != 0.0).collect();
    match nonzero.as_slice() {
        [k] => Some(*k),
        _ => None,
    }
}

/// The length of `v`.
pub fn len(v: &[f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

/// The unit vector along axis `k`.
pub fn unit(k: usize) -> [f64; 3] {
    let mut u = [0.0; 3];
    u[k] = 1.0;
    u
}

/// A direction: buttons +X, −X, +Y, −Y, +Z, −Z, and its three numbers for any other.
pub fn direction(ui: &mut egui::Ui, n: &mut [f64; 3]) -> bool {
    let mut changed = false;
    ui.vertical(|ui| {
        crate::app::in_row(ui, |ui| {
            for (k, a) in AXES.iter().enumerate() {
                for (sign, s) in [(1.0, "+"), (-1.0, "−")] {
                    let mut u = [0.0; 3];
                    u[k] = sign;
                    if ui.selectable_label(*n == u, format!("{s}{a}")).on_hover_text(format!("along the {s}{a} axis")).clicked() {
                        *n = u;
                        changed = true;
                    }
                }
            }
        });
        changed |= vector(ui, n, 0.01, "");
    });
    changed
}

/// A plane's normal and where it lies. Along an axis it reads "Normal: Z", "At Z = 1.2 m" (the
/// other two numbers of the origin do not move the plane and are not shown); otherwise the
/// normal's numbers and the point it goes through.
pub fn plane(ui: &mut egui::Ui, origin: &mut [f64; 3], normal: &mut [f64; 3], step: f64) {
    plane_bound(ui, origin, normal, step, None, "origin", "normal");
}

/// [`plane`], its origin and normal fields `at` and `across` of the node of `bind`.
pub fn plane_bound(ui: &mut egui::Ui, origin: &mut [f64; 3], normal: &mut [f64; 3], step: f64, mut bind: Option<&mut Bind>, at: &str, across: &str) {
    let axis = axis_of(normal);
    field(ui, "Normal");
    ui.vertical(|ui| {
        crate::app::in_row(ui, |ui| {
            for (k, a) in AXES.iter().enumerate() {
                if ui.selectable_label(axis == Some(k), format!("{a} axis")).on_hover_text(format!("a plane across the {a} axis (normal along {a})")).clicked() {
                    *normal = unit(k);
                }
            }
            if ui.selectable_label(axis.is_none(), "Other").on_hover_text("any direction: give the normal's X, Y and Z").clicked() && axis.is_some() {
                *normal = [1.0, 0.0, 1.0];
            }
        });
        if axis.is_none() {
            three(ui, normal, "", Dim::NONE, 0.01, bind.as_deref_mut(), across);
        }
    });
    ui.end_row();
    match axis {
        Some(k) => {
            field(ui, &format!("At {}", AXES[k]));
            crate::app::in_row(ui, |ui| number(ui, &mut origin[k], "m", Dim::LENGTH, step, Range::ANY, Some(&format!("{} =", AXES[k])), bind, &format!("{at}.{k}")));
        }
        None => {
            field(ui, "Through");
            three(ui, origin, "m", Dim::LENGTH, step, bind, at);
        }
    }
    ui.end_row();
}

/// The words of a [`Repeat`] editor: for planes (offsets in metres along the normal) or for
/// isosurfaces (values added to the value).
struct Words {
    id: &'static str,
    row: &'static str,
    hover: &'static str,
    one: &'static str,
    range: &'static str,
    delta: &'static str,
    list: &'static str,
    count: &'static str,
    offsets: &'static str,
    list_hover: &'static str,
}

const PLANES: Words = Words {
    id: "plane_repeat",
    row: "Planes",
    hover: "One plane, or a row of planes parallel to it, moved along its normal (STAR-CCM+: Section mode single/multiple; Fluent: one plane surface each)",
    one: "One plane",
    range: "Planes from … to …",
    delta: "Planes at a fixed spacing",
    list: "Planes at listed offsets",
    count: "Number of planes",
    offsets: "Offsets",
    list_hover: "metres along the normal from the plane's position, separated by commas or spaces",
};

const ISOS: Words = Words {
    id: "iso_repeat",
    row: "Isosurfaces",
    hover: "One isosurface, or several at values around it (STAR-CCM+: isosurface mode single/multiple)",
    one: "One value",
    range: "Values from … to …",
    delta: "Values at a fixed step",
    list: "Listed values",
    count: "Number of values",
    offsets: "Values",
    list_hover: "values added to the value above, separated by commas or spaces",
};

/// The rows that edit `r`, its offsets kept in `unit` (metres along a plane's normal, or the
/// unit of an isosurface's field); returns the offsets, or None for a single one.
fn repeat_rows(ui: &mut egui::Ui, r: &mut Repeat, step: f64, unit: &str, w: &Words) -> Option<Vec<f64>> {
    field(ui, w.row).on_hover_text(w.hover);
    let label = |r: &Repeat| match r {
        Repeat::Single => w.one,
        Repeat::Range { .. } => w.range,
        Repeat::Delta { .. } => w.delta,
        Repeat::List { .. } => w.list,
    };
    let options = [
        Repeat::Single,
        Repeat::Range { count: 5, first: 0.0, last: 100.0 * step },
        Repeat::Delta { count: 5, start: 0.0, step: 20.0 * step },
        Repeat::List { offsets: vec![0.0, 20.0 * step, 50.0 * step] },
    ];
    egui::ComboBox::from_id_salt(w.id).selected_text(label(r)).show_ui(ui, |ui| {
        for o in options {
            let same = std::mem::discriminant(r) == std::mem::discriminant(&o);
            if ui.selectable_label(same, label(&o)).clicked() && !same {
                *r = o;
            }
        }
    });
    ui.end_row();
    let max = Repeat::MAX as u32;
    match r {
        Repeat::Single => return None,
        Repeat::Range { count: n, first, last } => {
            field(ui, w.count);
            count(ui, n, 1, max, None);
            ui.end_row();
            field(ui, w.offsets);
            crate::app::in_row(ui, |ui| {
                number_in_unit(ui, first, unit, step, Some("from"));
                number_in_unit(ui, last, unit, step, Some("to"));
            });
            ui.end_row();
        }
        Repeat::Delta { count: n, start, step: d } => {
            field(ui, w.count);
            count(ui, n, 1, max, None);
            ui.end_row();
            field(ui, "First");
            crate::app::in_row(ui, |ui| number_in_unit(ui, start, unit, step, None));
            ui.end_row();
            field(ui, "Step");
            crate::app::in_row(ui, |ui| number_in_unit(ui, d, unit, step, None));
            ui.end_row();
        }
        Repeat::List { offsets } => {
            field(ui, w.offsets).on_hover_text(w.list_hover);
            let id = ui.make_persistent_id((w.id, "text"));
            let mut text = ui.data_mut(|d| d.get_temp::<String>(id)).unwrap_or_else(|| offsets.iter().map(|x| fmt(*x)).collect::<Vec<_>>().join(", "));
            let resp = ui.add(egui::TextEdit::singleline(&mut text).desired_width(220.0).hint_text("0, 0.5, 1.2"));
            if resp.changed() {
                let parsed: Vec<f64> = text.split(|c: char| c == ',' || c == ';' || c.is_whitespace()).filter(|s| !s.is_empty()).filter_map(|s| s.parse().ok()).collect();
                *offsets = parsed;
                ui.data_mut(|d| d.insert_temp(id, text));
            } else if !resp.has_focus() {
                ui.data_mut(|d| d.remove::<String>(id));
            }
            ui.end_row();
        }
    }
    Some(r.offsets())
}

/// Copies of a plane along its normal (STAR-CCM+ "Section mode"), as grid rows, with where the
/// planes end up ("Z = 0.1, 0.3, … m" for a plane across an axis).
pub fn repeat(ui: &mut egui::Ui, r: &mut Repeat, origin: &[f64; 3], normal: &[f64; 3], step: f64) {
    let Some(offs) = repeat_rows(ui, r, step, "m", &PLANES) else { return };
    field(ui, "Planes at");
    let text = match axis_of(normal) {
        Some(k) if len(normal) > 0.0 => {
            let sign = normal[k].signum();
            let at: Vec<String> = offs.iter().map(|d| fmt(origin[k] + sign * d)).collect();
            format!("{} = {} m", AXES[k], shorten(&at))
        }
        _ => format!("offsets {} m along the normal", shorten(&offs.iter().map(|d| fmt(*d)).collect::<Vec<_>>())),
    };
    ui.weak(format!("{text}  ({} plane{})", offs.len(), if offs.len() == 1 { "" } else { "s" }));
    ui.end_row();
}

/// Several isosurfaces: values added to `value`, with the values they end up at.
pub fn values(ui: &mut egui::Ui, r: &mut Repeat, value: f64, unit: &str, step: f64) {
    let Some(offs) = repeat_rows(ui, r, step, unit, &ISOS) else { return };
    field(ui, "Isosurfaces at");
    let at: Vec<String> = offs.iter().map(|d| fmt(value + d)).collect();
    ui.weak(format!("{} {unit}  ({} isosurface{})", shorten(&at), offs.len(), if offs.len() == 1 { "" } else { "s" }));
    ui.end_row();
}

/// A number short enough for a summary.
pub fn fmt(x: f64) -> String {
    let s = format!("{x:.4}");
    let s = s.trim_end_matches('0').trim_end_matches('.');
    if s == "-0" {
        "0".into()
    } else {
        s.into()
    }
}

/// The first few and the last of a list.
fn shorten(v: &[String]) -> String {
    if v.len() <= 6 {
        v.join(", ")
    } else {
        format!("{}, … , {}", v[..4].join(", "), v[v.len() - 1])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axes_and_numbers() {
        assert_eq!(axis_of(&[0.0, 0.0, -2.0]), Some(2));
        assert_eq!(axis_of(&[1.0, 0.0, 1.0]), None);
        assert_eq!(axis_of(&[0.0; 3]), None);
        assert_eq!(fmt(0.25), "0.25");
        assert_eq!(fmt(2.0), "2");
        assert_eq!(fmt(-0.00001), "0");
        assert_eq!(shorten(&(0..10).map(|i| i.to_string()).collect::<Vec<_>>()), "0, 1, 2, 3, … , 9");
    }
}
