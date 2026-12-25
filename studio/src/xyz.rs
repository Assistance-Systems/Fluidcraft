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
use crate::quantity::{drag_parser, in_unit, kind_of, shown_unit, si_of, with_fx, Num, Range, Typed};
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
        crate::app::unit_after(ui, shown_unit(unit, dim));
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

/// A number kept in `unit`, shown and typed in the unit you prefer, that a picture follows while it
/// is dragged by `step` a point ([`number`] hands its number over when the mouse is let go).
pub fn dragged<'a>(v: &'a mut f64, unit: &str, step: f64) -> egui::DragValue<'a> {
    let (unit, shown) = (unit.to_string(), shown_unit(unit, Dim::NONE).to_string());
    let speed = step * (convert(1.0, &unit, &shown) - convert(0.0, &unit, &shown));
    let (suffix, parser) = (if shown.is_empty() { String::new() } else { format!(" {shown}") }, drag_parser(&shown, Dim::NONE));
    let value = egui::DragValue::from_get_set(move |new| {
        if let Some(x) = new {
            *v = convert(x, &shown, &unit);
        }
        convert(*v, &unit, &shown)
    });
    value.speed(speed).suffix(suffix).custom_parser(parser)
}

/// `v` in `from` as a number in `to`.
fn convert(v: f64, from: &str, to: &str) -> f64 {
    if from == to {
        return v;
    }
    in_unit(si_of(v, from), to)
}

/// A length in metres in words, in the unit you prefer: "80 mm".
pub fn length(v: f64) -> String {
    let unit = shown_unit("m", Dim::LENGTH);
    format!("{} {unit}", fmt(convert(v, "m", unit)))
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
    list_hover: "distances along the normal from the plane's position, separated by commas or spaces",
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
    // (so many kelvin apart, whatever unit you prefer: in °C a temperature has another zero)
    let kelvin = kind_of(unit, Dim::NONE) == Dim::TEMPERATURE;
    let shown = if kelvin { unit } else { shown_unit(unit, Dim::NONE) };
    let offset = |ui: &mut egui::Ui, v: &mut f64, prefix: Option<&str>| {
        if kelvin {
            let d = egui::DragValue::new(v).speed(step).suffix(format!(" {unit}")).custom_parser(drag_parser(unit, Dim::NONE));
            ui.add(d.prefix(prefix.map_or_else(String::new, |p| format!("{p} "))));
        } else {
            number_in_unit(ui, v, unit, step, prefix);
        }
    };
    match r {
        Repeat::Single => return None,
        Repeat::Range { count: n, first, last } => {
            field(ui, w.count);
            count(ui, n, 1, max, None);
            ui.end_row();
            field(ui, w.offsets);
            crate::app::in_row(ui, |ui| {
                offset(ui, first, Some("from"));
                offset(ui, last, Some("to"));
            });
            ui.end_row();
        }
        Repeat::Delta { count: n, start, step: d } => {
            field(ui, w.count);
            count(ui, n, 1, max, None);
            ui.end_row();
            field(ui, "First");
            crate::app::in_row(ui, |ui| offset(ui, start, None));
            ui.end_row();
            field(ui, "Step");
            crate::app::in_row(ui, |ui| offset(ui, d, None));
            ui.end_row();
        }
        Repeat::List { offsets } => {
            field(ui, w.offsets).on_hover_text(w.list_hover);
            let id = ui.make_persistent_id((w.id, "text"));
            let mut text = ui.data_mut(|d| d.get_temp::<String>(id)).unwrap_or_else(|| offsets.iter().map(|x| fmt(convert(*x, unit, shown))).collect::<Vec<_>>().join(", "));
            crate::app::in_row(ui, |ui| {
                let resp = ui.add(egui::TextEdit::singleline(&mut text).desired_width(180.0).hint_text("0, 0.5, 1.2"));
                crate::app::unit_after(ui, shown);
                if resp.changed() {
                    *offsets = listed(&text).into_iter().map(|x| convert(x, shown, unit)).collect();
                    ui.data_mut(|d| d.insert_temp(id, text));
                } else if !resp.has_focus() {
                    ui.data_mut(|d| d.remove::<String>(id));
                }
            });
            ui.end_row();
        }
    }
    Some(r.offsets())
}

/// The numbers of a list as typed ("0, 0.5, 1.2", "0,5 1,5"), without what is no number.
fn listed(text: &str) -> Vec<f64> {
    crate::study::split(text).iter().filter_map(|t| t.replace(',', ".").parse().ok()).collect()
}

/// Copies of a plane along its normal (STAR-CCM+ "Section mode"), as grid rows, with where the
/// planes end up ("Z = 0.1, 0.3, … m" for a plane across an axis).
pub fn repeat(ui: &mut egui::Ui, r: &mut Repeat, origin: &[f64; 3], normal: &[f64; 3], step: f64) {
    let Some(offs) = repeat_rows(ui, r, step, "m", &PLANES) else { return };
    field(ui, "Planes at");
    let unit = shown_unit("m", Dim::LENGTH);
    let list = |at: &dyn Fn(f64) -> f64| shorten(&offs.iter().map(|d| fmt(convert(at(*d), "m", unit))).collect::<Vec<_>>());
    let text = match axis_of(normal) {
        Some(k) if len(normal) > 0.0 => {
            let sign = normal[k].signum();
            format!("{} = {} {unit}", AXES[k], list(&|d| origin[k] + sign * d))
        }
        _ => format!("offsets {} {unit} along the normal", list(&|d| d)),
    };
    ui.weak(format!("{text}  ({} plane{})", offs.len(), if offs.len() == 1 { "" } else { "s" }));
    ui.end_row();
}

/// Several isosurfaces: values added to `value`, with the values they end up at.
pub fn values(ui: &mut egui::Ui, r: &mut Repeat, value: f64, unit: &str, step: f64) {
    let Some(offs) = repeat_rows(ui, r, step, unit, &ISOS) else { return };
    field(ui, "Isosurfaces at");
    let shown = shown_unit(unit, Dim::NONE);
    let at: Vec<String> = offs.iter().map(|d| fmt(convert(value + d, unit, shown))).collect();
    ui.weak(format!("{} {shown}  ({} isosurface{})", shorten(&at), offs.len(), if offs.len() == 1 { "" } else { "s" }));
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

    /// 4 cm in a row whose numbers are in millimetres is "40 mm". (It was "40 m": the row wrote the
    /// unit the number is kept in.)
    #[test]
    fn a_row_writes_the_unit_its_numbers_are_shown_in() {
        use fluidcraft_case::units::{preferring, Preferred};
        let row = || {
            let t = crate::app::texts_on(300.0, |ui| {
                point(ui, &mut [0.04, 0.0, 0.001], 0.01);
                vector(ui, &mut [10.0, 0.0, 0.0], 0.1, "m/s");
            });
            t.into_iter().map(|t| t.0).filter(|t| !["X", "Y", "Z", "0"].contains(&t.as_str())).collect::<Vec<_>>()
        };
        assert_eq!(row(), ["0.04", "0.001", "m", "10", "m/s"]);
        assert_eq!(preferring(Preferred::preset("SI (mm, km/h, °C, kN)").unwrap(), row), ["40", "1", "mm", "36", "km/h"]);
    }

    /// What the rows of `repeat` write, without the names of the rows.
    fn rows_of(repeat: &Repeat, edit: impl Fn(&mut egui::Ui, &mut Repeat)) -> Vec<String> {
        let mut r = repeat.clone();
        let t = crate::app::texts_on(400.0, |ui| crate::app::grid(ui, &mut |ui| edit(ui, &mut r)));
        assert_eq!(&r, repeat, "drawing changes nothing");
        t.into_iter().map(|t| t.0).collect()
    }

    #[test]
    fn rows_of_planes_and_isosurfaces_are_in_the_unit_you_prefer() {
        use fluidcraft_case::units::{preferring, Preferred};
        let metric = || Preferred::preset("SI (mm, km/h, °C, kN)").unwrap();
        let has = |t: &[String], all: &[&str]| all.iter().for_each(|x| assert!(t.iter().any(|t| t == x), "{x} is not in {t:?}"));
        let planes = |r: &Repeat| rows_of(r, |ui, r| repeat(ui, r, &[0.0, 0.0, 0.08], &[0.0, 0.0, 1.0], 0.01));
        let (row, list) = (Repeat::Delta { count: 2, start: 0.0, step: 0.02 }, Repeat::List { offsets: vec![0.0, 0.5] });
        has(&planes(&row), &["0.02", "m", "Z = 0.08, 0.1 m  (2 planes)"]);
        has(&preferring(metric(), || planes(&row)), &["20", "mm", "Z = 80, 100 mm  (2 planes)"]);
        has(&preferring(metric(), || planes(&list)), &["0, 500", "mm", "Z = 80, 580 mm  (2 planes)"]);
        // the steps between two temperatures are as many kelvin, whatever they are shown in
        let warm = |r: &Repeat| rows_of(r, |ui, r| values(ui, r, 300.0, "K", 0.1));
        let row = Repeat::Range { count: 2, first: 0.0, last: 10.0 };
        let from_to = |t: &[String]| assert!(t.concat().contains("from 0.0 Kto 10.0 K"), "{t:?}");
        let (si, metric_too) = (warm(&row), preferring(metric(), || warm(&row)));
        has(&si, &["300, 310 K  (2 isosurfaces)"]);
        has(&metric_too, &["26.85, 36.85 °C  (2 isosurfaces)"]);
        from_to(&si);
        from_to(&metric_too);
        has(&preferring(metric(), || warm(&list)), &["0, 0.5", "K"]);
        assert_eq!(
            (listed("0, 0.5, 1.2"), listed("0,5 1,5"), listed("5,10,20"), listed("1, two, 3")),
            (vec![0.0, 0.5, 1.2], vec![0.5, 1.5], vec![5.0, 10.0, 20.0], vec![1.0, 3.0])
        );
    }

    /// A length that a picture follows while it is dragged is dragged and kept as before, only shown
    /// in another unit.
    #[test]
    fn a_dragged_length_is_in_the_unit_you_prefer() {
        use fluidcraft_case::units::{preferring, Preferred};
        let shown = |v: f64, unit: &str| -> String {
            let mut v = v;
            crate::app::texts_on(200.0, |ui| drop(ui.add(dragged(&mut v, unit, 0.01)))).into_iter().map(|t| t.0).collect()
        };
        let words = || [shown(0.08, "m"), shown(300.0, "K"), shown(0.5, ""), length(0.08)];
        assert_eq!(words(), ["0.08 m", "300.00 K", "0.50", "0.08 m"]);
        assert_eq!(preferring(Preferred::preset("SI (mm, km/h, °C, kN)").unwrap(), words), ["80 mm", "26.85 °C", "0.50", "80 mm"]);
        assert!((convert(26.85, "°C", "K") - 300.0).abs() < 1e-9 && (convert(80.0, "mm", "m") - 0.08).abs() < 1e-12);
    }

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
