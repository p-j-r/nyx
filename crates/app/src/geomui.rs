// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The Geometry tab's model editor: named parameters, the ordered feature list with one generated form per feature kind, the names the
//! model gives its regions and boundaries, and the same model as builder code. It edits `geom::model::FeatureList` and nothing else, so
//! what the forms can make the Rust builder can make and the reverse. The list is evaluated when it changes (about a millisecond for a
//! typical model); meshing stays behind the Build button.

use eframe::egui::{self, ComboBox, RichText, TextEdit, Ui};
use nyx_engine::facade::ViewMesh;
use nyx_engine::facade::geom::eval::Evaluated;
use nyx_engine::facade::geom::expr::{Env, Expr};
use nyx_engine::facade::geom::labels::LabelMap;
use std::sync::Arc;
use nyx_engine::facade::geom::model::*;
use nyx_engine::facade::geom::select::Selector;


/// What the editor remembers between frames: the last list it evaluated and the outcome.
#[derive(Default)]
pub struct State {
    checked: Option<FeatureList>,
    error: Option<String>,
    notice: Option<String>,
    warnings: Vec<String>,
    values: Vec<(String, Result<f64, String>)>,
    domains: Vec<(String, i32, RegionKind)>,
    boundaries: Vec<(String, i32)>,
    code: String,
    json: Option<String>,
    ev: Option<Evaluated>,
    /// the exact regions and edges as a display mesh (2D models), for the viewport before any meshing
    pub preview: Option<Arc<ViewMesh>>,
    /// newly added feature id so its CollapsingHeader starts expanded
    pub last_added: Option<FeatureId>,
}

impl State {
    /// Evaluates the list if it differs from the one last checked.
    fn refresh(&mut self, list: &FeatureList) {
        if self.checked.as_ref() == Some(list) {
            return;
        }
        self.checked = Some(list.clone());
        self.code = list.to_rust();
        let mut env = Env::default();
        self.values = list
            .params
            .iter()
            .map(|p| {
                let v = env.eval(&p.value, &p.name).map_err(|e| e.to_string());
                if let Ok(x) = v {
                    env.vars.push((p.name.clone(), x));
                }
                (p.name.clone(), v)
            })
            .collect();
        self.domains.clear();
        self.boundaries.clear();
        self.warnings.clear();
        self.error = None;
        self.ev = None;
        self.preview = None;
        if let Err(e) = list.validate() {
            self.error = Some(e.to_string());
            return;
        }
        match nyx_engine::facade::geomdrive::evaluate(list).and_then(|ev| ev.label_map().map(|lm| (ev, lm)).map_err(|e| e.to_string())) {
            Ok((ev, lm)) => {
                self.warnings = ev.warnings.clone();
                self.preview = preview(&ev, &lm).map(Arc::new);
                self.ev = Some(ev);
                self.domains = lm.domains.iter().map(|d| (d.name.clone(), d.id, d.kind)).collect();
                self.boundaries = lm.boundaries.iter().map(|b| (b.name.clone(), b.id)).collect();
            }
            Err(e) => self.error = Some(e),
        }
    }

    /// Domain labels of absorbing-layer regions (`RegionKind::Pml`) in the current geometry preview.
    pub fn pml_domain_ids(&self) -> Vec<i32> {
        self.domains
            .iter()
            .filter(|(_, _, k)| *k == RegionKind::Pml)
            .map(|(_, id, _)| *id)
            .collect()
    }

    /// The current geometry validation or evaluation error, if any.
    pub fn error(&self) -> Option<&str> {
        self.error.as_deref()
    }
}

/// The exact regions and edges of a 2D model as a display mesh, numbered like the compiled labels (region = domain, edge = boundary), so the
/// viewport draws it as it draws a mesh. Outward 2D absorbing shells (`PmlGrowMode::Outward`) are synthesized onto the preview mesh so
/// zero-padding absorbing layers are visible before meshing.
fn preview(ev: &Evaluated, lm: &LabelMap) -> Option<ViewMesh> {
    if ev.list.dim != 2 {
        return None;
    }
    let dm = ev.tessellate(ev.bounds().diagonal() / 400.0);
    let mut points: Vec<[f32; 3]> = dm.points.iter().map(|p| [p[0] as f32, p[2] as f32, 0.0]).collect();
    let domain = |r: u32| lm.domains.get(r as usize).filter(|d| matches!(d.kind, RegionKind::Material | RegionKind::Pml)).map(|d| d.id);
    let (mut tris, mut tri_label) = (vec![], vec![]);
    for (t, &r) in dm.tris.iter().zip(&dm.tri_face) {
        if let Some(d) = domain(r) {
            tris.push(*t);
            tri_label.push(d);
        }
    }
    let (mut segs, mut seg_label) = (vec![], vec![]);
    for (s, &e) in dm.segs.iter().zip(&dm.seg_edge) {
        if let Some(l) = lm.label_of_edge(e) {
            segs.push(*s);
            seg_label.push(l);
        }
    }
    let diag = ev.bounds().diagonal().max(1e-6);
    let half_plane_x = ev.bounds().lo[0] >= -1e-9 * diag;
    for p in ev.pml_regions() {
        if p.mode != PmlGrowMode::Outward {
            continue;
        }
        let Some(dom_id) = domain(p.region) else { continue };
        let d_vis = if p.thickness > 0.0 && p.thickness.is_finite() {
            p.thickness
        } else {
            0.15 * diag
        };
        match p.coord {
            PmlCoordKind::Auto | PmlCoordKind::Cartesian => {
                let (wx0, wx1) = (p.window.lo[0], p.window.hi[0]);
                let (wz0, wz1) = (p.window.lo[2], p.window.hi[2]);
                let (x0, x1) = match p.sides[0] {
                    s if s < 0 => (wx0 - d_vis, wx0),
                    s if s > 0 => (wx1, wx1 + d_vis),
                    _ => (wx0, wx1),
                };
                let (z0, z1) = match p.sides[2] {
                    s if s < 0 => (wz0 - d_vis, wz0),
                    s if s > 0 => (wz1, wz1 + d_vis),
                    _ => (wz0, wz1),
                };
                if x1 > x0 && z1 > z0 {
                    let b = points.len() as u32;
                    points.extend_from_slice(&[
                        [x0 as f32, z0 as f32, 0.0],
                        [x1 as f32, z0 as f32, 0.0],
                        [x1 as f32, z1 as f32, 0.0],
                        [x0 as f32, z1 as f32, 0.0],
                    ]);
                    tris.push([b, b + 1, b + 2]);
                    tri_label.push(dom_id);
                    tris.push([b, b + 2, b + 3]);
                    tri_label.push(dom_id);
                    for (u, v) in [(b, b + 1), (b + 1, b + 2), (b + 2, b + 3), (b + 3, b)] {
                        segs.push([u, v]);
                        seg_label.push(0);
                    }
                }
            }
            PmlCoordKind::Cylindrical | PmlCoordKind::Spherical if p.r_in > 0.0 => {
                let (cx, cz) = (p.center[0], p.center[2]);
                let (r0, r1) = (p.r_in, p.r_in + d_vis);
                let (th0, th1) = if half_plane_x && cx.abs() <= 1e-9 * diag {
                    (-std::f64::consts::FRAC_PI_2, std::f64::consts::FRAC_PI_2)
                } else {
                    (0.0, std::f64::consts::TAU)
                };
                let n_sec = 32usize;
                for k in 0..n_sec {
                    let a0 = th0 + (th1 - th0) * (k as f64) / (n_sec as f64);
                    let a1 = th0 + (th1 - th0) * ((k + 1) as f64) / (n_sec as f64);
                    let (s0, c0) = a0.sin_cos();
                    let (s1, c1) = a1.sin_cos();
                    let b = points.len() as u32;
                    points.extend_from_slice(&[
                        [(cx + r0 * c0) as f32, (cz + r0 * s0) as f32, 0.0],
                        [(cx + r1 * c0) as f32, (cz + r1 * s0) as f32, 0.0],
                        [(cx + r1 * c1) as f32, (cz + r1 * s1) as f32, 0.0],
                        [(cx + r0 * c1) as f32, (cz + r0 * s1) as f32, 0.0],
                    ]);
                    tris.push([b, b + 1, b + 2]);
                    tri_label.push(dom_id);
                    tris.push([b, b + 2, b + 3]);
                    tri_label.push(dom_id);
                    segs.push([b + 1, b + 2]);
                    seg_label.push(0);
                }
            }
            _ => {}
        }
    }
    let mut domain_labels = tri_label.clone();
    domain_labels.sort_unstable();
    domain_labels.dedup();
    let mut boundary_labels = seg_label.clone();
    boundary_labels.sort_unstable();
    boundary_labels.dedup();
    let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
    for p in &points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    if points.is_empty() {
        return None;
    }
    let n_cells = tris.len();
    Some(ViewMesh { dim: 2, points, tris, tri_label, segs, seg_label, domain_labels, boundary_labels, n_cells, bbox: (lo, hi), types: vec!["geometry".into()], view_only: None })
}

/// Edits a number-or-expression field in place. While the field has the keyboard the typed text is kept as it is, so half-typed input like `1e-` survives.
fn expr_edit(ui: &mut Ui, salt: impl std::hash::Hash + std::fmt::Debug, e: &mut Expr) -> bool {
    let id = ui.make_persistent_id(salt);
    let focused = ui.memory(|m| m.has_focus(id));
    let cached = if focused { ui.data_mut(|d| d.get_temp::<String>(id)) } else { None };
    let mut text = cached.clone().unwrap_or_else(|| e.source());
    if focused && cached.is_none() {
        crate::tabs::select_all_text(ui.ctx(), id, &text);
    }
    let r = ui.add(
        TextEdit::singleline(&mut text)
            .id(id)
            .min_size(egui::vec2(104.0, 28.0))
            .desired_width(118.0)
            .clip_text(false)
            .font(egui::TextStyle::Monospace),
    );
    crate::tabs::select_all_on_focus_gain(ui.ctx(), &r, &text);
    let mut changed = false;
    if r.changed() {
        *e = match crate::tabs::parse_si_f64(&text) {
            Some(v) => Expr::Num(v),
            None => Expr::Text(text.clone()),
        };
        changed = true;
    }
    if r.has_focus() {
        ui.data_mut(|d| d.insert_temp(id, text));
    } else if r.lost_focus() {
        ui.data_mut(|d| d.remove::<String>(id));
    }
    changed
}

/// A selector as text: edits that parse replace the selector, others are shown in red and leave it as it was.
fn selector_edit(ui: &mut Ui, salt: impl std::hash::Hash + std::fmt::Debug, s: &mut Selector, ev: Option<&Evaluated>) -> bool {
    let id = ui.make_persistent_id(salt);
    let focused = ui.memory(|m| m.has_focus(id));
    let mut text = if focused { ui.data_mut(|d| d.get_temp::<String>(id)).unwrap_or_else(|| s.to_string()) } else { s.to_string() };
    let r = ui.add(
        TextEdit::singleline(&mut text)
            .id(id)
            .min_size(egui::vec2(140.0, 28.0))
            .desired_width(240.0)
            .clip_text(false)
            .font(egui::TextStyle::Monospace),
    );
    let mut changed = false;
    if r.changed() {
        if let Ok(p) = Selector::parse(&text) {
            *s = p;
            changed = true;
        }
    }
    if r.has_focus() {
        if let Err(e) = Selector::parse(&text) {
            ui.colored_label(crate::theme::danger(ui.ctx()), e.to_string());
        }
        ui.data_mut(|d| d.insert_temp(id, text));
    } else if r.lost_focus() {
        ui.data_mut(|d| d.remove::<String>(id));
    }
    if let Some(ev) = ev {
        match ev.resolve(s) {
            Ok(r) if r.set.ids.is_empty() => ui.colored_label(crate::theme::danger(ui.ctx()), "selects nothing"),
            Ok(r) => ui.label(RichText::new(format!("{} {:?}", r.set.ids.len(), r.set.kind).to_lowercase()).weak()),
            Err(e) => ui.colored_label(crate::theme::danger(ui.ctx()), e.to_string()),
        };
    }
    changed
}

fn row(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> bool) -> bool {
    ui.horizontal(|ui| {
        ui.label(RichText::new(label).weak());
        add(ui)
    })
    .inner
}

fn row_wrapped(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> bool) -> bool {
    ui.horizontal_wrapped(|ui| {
        ui.label(RichText::new(label).weak());
        add(ui)
    })
    .inner
}

fn exprs<const N: usize>(ui: &mut Ui, label: &str, v: &mut [Expr; N]) -> bool {
    row(ui, label, |ui| {
        let mut c = false;
        for (i, e) in v.iter_mut().enumerate() {
            c |= expr_edit(ui, (label, i), e);
        }
        c
    })
}

fn one(ui: &mut Ui, label: &str, e: &mut Expr) -> bool {
    row(ui, label, |ui| expr_edit(ui, label, e))
}

fn feature_combo(ui: &mut Ui, label: &str, id: &mut FeatureId, prior: &[(FeatureId, String)]) -> bool {
    row(ui, label, |ui| {
        let shown = prior.iter().find(|(i, _)| i == id).map(|(_, n)| n.as_str()).unwrap_or("(none)");
        let mut c = false;
        ComboBox::from_id_salt(label).selected_text(shown).show_ui(ui, |ui| {
            for (i, n) in prior {
                c |= ui.selectable_value(id, *i, n).changed();
            }
        });
        c
    })
}

fn axis_combo(ui: &mut Ui, label: &str, a: &mut Axis) -> bool {
    row(ui, label, |ui| {
        let mut c = false;
        for x in [Axis::X, Axis::Y, Axis::Z] {
            c |= ui.selectable_value(a, x, x.name()).changed();
        }
        c
    })
}

fn optional(ui: &mut Ui, label: &str, e: &mut Option<Expr>) -> bool {
    row(ui, label, |ui| {
        let mut on = e.is_some();
        let mut c = ui.checkbox(&mut on, "").changed();
        if c {
            *e = if on { Some(Expr::Num(0.0)) } else { None };
        }
        if let Some(x) = e {
            c |= expr_edit(ui, (label, "opt"), x);
        }
        c
    })
}

fn id_list(ui: &mut Ui, label: &str, ids: &mut Vec<FeatureId>, prior: &[(FeatureId, String)]) -> bool {
    let mut c = false;
    ui.label(RichText::new(label).weak());
    let mut rm = None;
    for (k, id) in ids.iter_mut().enumerate() {
        ui.horizontal(|ui| {
            ui.push_id(k, |ui| c |= feature_combo(ui, "", id, prior));
            if ui.small_button("✕").clicked() {
                rm = Some(k);
            }
        });
    }
    if let Some(k) = rm {
        ids.remove(k);
        c = true;
    }
    if ui.small_button("+").clicked() {
        if let Some((i, _)) = prior.iter().find(|(i, _)| !ids.contains(i)).or_else(|| prior.last()) {
            ids.push(*i);
            c = true;
        }
    }
    c
}

fn kind_name(k: RegionKind) -> &'static str {
    match k {
        RegionKind::Material => "material",
        RegionKind::Hole => "hole",
        RegionKind::Pml => "pml",
        RegionKind::Void => "void",
    }
}

fn step_form(ui: &mut Ui, s: &mut TStep) -> bool {
    let mut c = false;
    match s {
        TStep::Translate(v) => c |= exprs(ui, "translate", v),
        TStep::Rotate { axis, deg, about } => {
            c |= axis_combo(ui, "rotate about", axis);
            c |= one(ui, "degrees", deg);
            c |= exprs(ui, "through", about);
        }
        TStep::Mirror { axis, at } => {
            c |= axis_combo(ui, "mirror across", axis);
            c |= one(ui, "at", at);
        }
        TStep::Scale { factor, about } => {
            c |= one(ui, "scale by", factor);
            c |= exprs(ui, "about", about);
        }
    }
    c
}

fn zero3() -> [Expr; 3] {
    [Expr::Num(0.0), Expr::Num(0.0), Expr::Num(0.0)]
}

/// The form of one feature: a field per number, feature reference or selector it has. Returns whether anything changed.
fn op_form(ui: &mut Ui, op: &mut Op, prior: &[(FeatureId, String)], ev: Option<&Evaluated>) -> bool {
    let mut c = false;
    match op {
        Op::Rect { min, max } => {
            c |= exprs(ui, "min (x, z)", min);
            c |= exprs(ui, "max (x, z)", max);
        }
        Op::RoundedRect { min, max, r } => {
            c |= exprs(ui, "min (x, z)", min);
            c |= exprs(ui, "max (x, z)", max);
            c |= one(ui, "corner radius", r);
        }
        Op::Circle { center, r } => {
            c |= exprs(ui, "center (x, z)", center);
            c |= one(ui, "radius", r);
        }
        Op::Ellipse { center, radii, angle_deg } => {
            c |= exprs(ui, "center (x, z)", center);
            c |= exprs(ui, "radii", radii);
            c |= one(ui, "angle (deg)", angle_deg);
        }
        Op::Polygon { pts, names } => {
            let mut rm = None;
            for (k, p) in pts.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("point {k}")).weak());
                    c |= expr_edit(ui, ("pt", k, 0), &mut p[0]);
                    c |= expr_edit(ui, ("pt", k, 1), &mut p[1]);
                    if ui.small_button("✕").clicked() {
                        rm = Some(k);
                    }
                });
            }
            if let Some(k) = rm {
                if pts.len() > 3 {
                    pts.remove(k);
                    names.clear();
                    c = true;
                }
            }
            if ui.small_button("+ point").clicked() {
                let last = pts.last().cloned().unwrap_or([Expr::Num(0.0), Expr::Num(0.0)]);
                pts.push(last);
                names.clear();
                c = true;
            }
        }
        Op::Polygons { polygons, holes, simplify_tol, min_hole_area, arc_tol } => {
            ui.label(RichText::new(format!("{} outer ring(s), {} hole ring(s)", polygons.len(), holes.len())).weak());
            c |= one(ui, "simplify tolerance", simplify_tol);
            c |= one(ui, "min hole area", min_hole_area);
            c |= one(ui, "arc tolerance", arc_tol);
        }
        Op::Box { min, max } => {
            c |= exprs(ui, "min (x, y, z)", min);
            c |= exprs(ui, "max (x, y, z)", max);
        }
        Op::Cylinder { base, axis, r, h } => {
            c |= exprs(ui, "base", base);
            c |= axis_combo(ui, "axis", axis);
            c |= one(ui, "radius", r);
            c |= one(ui, "height", h);
        }
        Op::Sphere { center, r } => {
            c |= exprs(ui, "center", center);
            c |= one(ui, "radius", r);
        }
        Op::Cone { base, axis, r0, r1, h } => {
            c |= exprs(ui, "base", base);
            c |= axis_combo(ui, "axis", axis);
            c |= one(ui, "radius at base", r0);
            c |= one(ui, "radius at top", r1);
            c |= one(ui, "height", h);
        }
        Op::Revolve { profile, axis, center } => {
            c |= feature_combo(ui, "profile", profile, prior);
            c |= axis_combo(ui, "axis", axis);
            c |= exprs(ui, "center", center);
        }
        Op::Torus { center, major, minor } => {
            c |= exprs(ui, "center", center);
            c |= one(ui, "major radius", major);
            c |= one(ui, "minor radius", minor);
        }
        Op::Extrude { profile, axis, from, to, taper_deg } => {
            c |= feature_combo(ui, "profile", profile, prior);
            c |= axis_combo(ui, "along", axis);
            c |= one(ui, "from", from);
            c |= one(ui, "to", to);
            c |= optional(ui, "taper (deg)", taper_deg);
        }
        Op::Sheet { input, z, thickness, etch_depth } => {
            c |= feature_combo(ui, "2D profile", input, prior);
            c |= one(ui, "z", z);
            c |= one(ui, "thickness", thickness);
            c |= one(ui, "etch depth", etch_depth);
        }
        Op::Transform { input, steps } => {
            c |= feature_combo(ui, "of", input, prior);
            let mut rm = None;
            for (k, s) in steps.iter_mut().enumerate() {
                ui.push_id(k, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(format!("step {}", k + 1)).strong());
                        if ui.small_button("✕").clicked() {
                            rm = Some(k);
                        }
                    });
                    c |= step_form(ui, s);
                });
            }
            if let Some(k) = rm {
                steps.remove(k);
                c = true;
            }
            ui.horizontal(|ui| {
                if ui.small_button("+ translate").clicked() {
                    steps.push(TStep::Translate(zero3()));
                    c = true;
                }
                if ui.small_button("+ rotate").clicked() {
                    steps.push(TStep::Rotate { axis: Axis::Z, deg: Expr::Num(90.0), about: zero3() });
                    c = true;
                }
                if ui.small_button("+ mirror").clicked() {
                    steps.push(TStep::Mirror { axis: Axis::X, at: Expr::Num(0.0) });
                    c = true;
                }
                if ui.small_button("+ scale").clicked() {
                    steps.push(TStep::Scale { factor: Expr::Num(2.0), about: zero3() });
                    c = true;
                }
            });
        }
        Op::Pattern { input, kind, n } => {
            c |= feature_combo(ui, "of", input, prior);
            c |= one(ui, "copies", n);
            let linear = matches!(kind, PatternKind::Linear { .. });
            ui.horizontal(|ui| {
                if ui.selectable_label(linear, "linear").clicked() && !linear {
                    *kind = PatternKind::Linear { step: [Expr::Num(1.0), Expr::Num(0.0), Expr::Num(0.0)] };
                    c = true;
                }
                if ui.selectable_label(!linear, "polar").clicked() && linear {
                    *kind = PatternKind::Polar { axis: Axis::Z, center: zero3(), total_deg: Expr::Num(360.0) };
                    c = true;
                }
            });
            match kind {
                PatternKind::Linear { step } => c |= exprs(ui, "step", step),
                PatternKind::Polar { axis, center, total_deg } => {
                    c |= axis_combo(ui, "about", axis);
                    c |= exprs(ui, "center", center);
                    c |= one(ui, "total angle (deg)", total_deg);
                }
            }
        }
        Op::Union { ids } | Op::Intersect { ids } => c |= id_list(ui, "of", ids, prior),
        Op::Difference { a, b } => {
            c |= feature_combo(ui, "start from", a, prior);
            c |= id_list(ui, "minus", b, prior);
        }
        Op::Overlay { regions, pins, naming } => {
            ui.label(RichText::new("Regions in painting order: where several contain a point, the last one wins.").weak());
            let mut rm = None;
            let mut swap = None;
            let n = regions.len();
            for (k, r) in regions.iter_mut().enumerate() {
                ui.push_id(k, |ui| {
                    ui.horizontal(|ui| {
                        let rid = ui.make_persistent_id("region_name");
                        let resp = ui.add(TextEdit::singleline(&mut r.name).id(rid).min_size(egui::vec2(88.0, 28.0)).desired_width(100.0));
                        crate::tabs::select_all_on_focus_gain(ui.ctx(), &resp, &r.name);
                        c |= resp.changed();
                        let shown = prior.iter().find(|(i, _)| *i == r.input).map(|(_, n)| n.as_str()).unwrap_or("(none)");
                        ComboBox::from_id_salt("input").selected_text(shown).show_ui(ui, |ui| {
                            for (i, nm) in prior {
                                c |= ui.selectable_value(&mut r.input, *i, nm).changed();
                            }
                        });
                        ComboBox::from_id_salt("kind").selected_text(kind_name(r.kind)).show_ui(ui, |ui| {
                            for kd in [RegionKind::Material, RegionKind::Hole, RegionKind::Pml, RegionKind::Void] {
                                c |= ui.selectable_value(&mut r.kind, kd, kind_name(kd)).changed();
                            }
                        });
                        if k > 0 && ui.small_button("↑").clicked() {
                            swap = Some(k);
                        }
                        if k + 1 < n && ui.small_button("↓").clicked() {
                            swap = Some(k + 1);
                        }
                        if ui.small_button("✕").clicked() {
                            rm = Some(k);
                        }
                    });
                });
            }
            if let Some(k) = swap {
                regions.swap(k - 1, k);
                c = true;
            }
            if let Some(k) = rm {
                regions.remove(k);
                c = true;
            }
            if ui.small_button("+ region").clicked() {
                if let Some((i, nm)) = prior.last() {
                    regions.push(RegionDef { name: format!("{nm}_region"), input: *i, kind: RegionKind::Material, pinned_id: None });
                    c = true;
                }
            }
            row(ui, "boundary names after", |ui| {
                let mut ch = false;
                for (v, label) in [(NameScheme::Feature, "the shape"), (NameScheme::Region, "the region"), (NameScheme::Numbered, "region and number")] {
                    ch |= ui.selectable_value(naming, v, label).changed();
                }
                c |= ch;
                ch
            });
            if !pins.is_empty() {
                ui.weak(format!("{} boundary label pin(s) kept from an older project", pins.len()));
            }
        }
        Op::Pml {
            window,
            sides,
            thickness,
            layers,
            grading,
            regions,
            mode,
            coord,
            center,
            axis,
            layer_grading,
        } => {
            row_wrapped(ui, "growth mode", |ui| {
                let mut ch = false;
                if ui.selectable_value(mode, PmlGrowMode::Outward, "outward (exterior)").changed() {
                    *window = None;
                    ch = true;
                }
                if ui.selectable_value(mode, PmlGrowMode::Inward, "inward (window)").changed() {
                    if window.is_none() {
                        *window = prior.last().map(|(i, _)| *i);
                    }
                    ch = true;
                }
                c |= ch;
                ch
            });
            row_wrapped(ui, "coordinates", |ui| {
                let mut ch = false;
                for (val, label) in [
                    (PmlCoordKind::Auto, "auto"),
                    (PmlCoordKind::Cartesian, "cartesian"),
                    (PmlCoordKind::Cylindrical, "cylindrical"),
                    (PmlCoordKind::Spherical, "spherical"),
                ] {
                    ch |= ui.selectable_value(coord, val, label).changed();
                }
                c |= ch;
                ch
            });
            if *mode == PmlGrowMode::Inward {
                let mut wid = window.unwrap_or_else(|| prior.last().map(|(i, _)| *i).unwrap_or(0));
                if feature_combo(ui, "window", &mut wid, prior) || window.is_none() {
                    *window = Some(wid);
                    c = true;
                }
            }
            if matches!(*coord, PmlCoordKind::Auto | PmlCoordKind::Cartesian) || *mode == PmlGrowMode::Inward {
                row_wrapped(ui, "sides (none: all)", |ui| {
                    let mut ch = false;
                    for s in [Side::XMin, Side::XMax, Side::YMin, Side::YMax, Side::ZMin, Side::ZMax] {
                        let mut on = sides.contains(&s);
                        if ui.checkbox(&mut on, s.name()).changed() {
                            if on {
                                sides.push(s);
                            } else {
                                sides.retain(|x| *x != s);
                            }
                            ch = true;
                        }
                    }
                    c |= ch;
                    ch
                });
            }
            c |= one(ui, "thickness", thickness);
            c |= one(ui, "layers", layers);
            c |= optional(ui, "layer grading", layer_grading);
            c |= one(ui, "grading order", grading);
            if matches!(*coord, PmlCoordKind::Cylindrical | PmlCoordKind::Spherical) {
                row_wrapped(ui, "center (x, y, z)", |ui| {
                    let mut on = center.is_some();
                    let mut ch = ui.checkbox(&mut on, "").changed();
                    if ch {
                        *center = if on { Some(zero3()) } else { None };
                    }
                    if let Some(ctr) = center {
                        for (i, e) in ctr.iter_mut().enumerate() {
                            ch |= expr_edit(ui, ("pml_center", i), e);
                        }
                    }
                    c |= ch;
                    ch
                });
                if *coord == PmlCoordKind::Cylindrical {
                    row_wrapped(ui, "cylinder axis", |ui| {
                        let mut on = axis.is_some();
                        let mut ch = ui.checkbox(&mut on, "").changed();
                        if ch {
                            *axis = if on { Some(Axis::Z) } else { None };
                        }
                        if let Some(ax) = axis {
                            for x in [Axis::X, Axis::Y, Axis::Z] {
                                ch |= ui.selectable_value(ax, x, x.name()).changed();
                            }
                        }
                        c |= ch;
                        ch
                    });
                }
            }
            row_wrapped(ui, "regions (none: all)", |ui| {
                let mut text = regions.join(", ");
                let ch = ui.add(TextEdit::singleline(&mut text).desired_width(200.0)).changed();
                if ch {
                    *regions = text.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect();
                }
                c |= ch;
                ch
            });
        }
        Op::Cut { normal, offset, keep } => {
            c |= exprs(ui, "plane normal", normal);
            c |= one(ui, "offset", offset);
            row(ui, "keep", |ui| {
                let a = ui.selectable_value(keep, Keep::Above, "side the normal points to").changed();
                let b = ui.selectable_value(keep, Keep::Below, "the other side").changed();
                c |= a | b;
                a | b
            });
        }
        Op::Periodic { sel_a, sel_b, translation } => {
            c |= row(ui, "face A", |ui| selector_edit(ui, "face_a", sel_a, ev));
            c |= row(ui, "face B", |ui| selector_edit(ui, "face_b", sel_b, ev));
            c |= exprs(ui, "translation A to B", translation);
        }
        Op::Size { sel, h, max_deviation, min_layers } => {
            c |= row(ui, "applies to", |ui| selector_edit(ui, "size_sel", sel, ev));
            c |= optional(ui, "element size", h);
            c |= optional(ui, "largest chord deviation", max_deviation);
            c |= optional(ui, "layers across thin parts", min_layers);
        }
        Op::Tag { sel, name } => {
            c |= row(ui, "applies to", |ui| selector_edit(ui, "tag_sel", sel, ev));
            c |= row(ui, "tag", |ui| ui.add(TextEdit::singleline(name).id(ui.make_persistent_id("tag_name")).min_size(egui::vec2(104.0, 28.0)).desired_width(120.0)).changed());
        }
    }
    c
}

/// The kinds the Add menu offers, grouped.
const GROUPS: [(&str, &[&str]); 5] = [
    ("Profiles", &["Rect", "RoundedRect", "Circle", "Ellipse", "Polygon", "Polygons"]),
    ("Solids", &["Box", "Cylinder", "Cone", "Sphere", "Torus", "Extrude", "Revolve", "Sheet"]),
    ("Combine", &["Union", "Difference", "Intersect", "Transform", "Pattern"]),
    ("Regions", &["Overlay"]),
    ("Simulation", &["Pml", "Size", "Tag", "Cut", "Periodic"]),
];

fn e2(a: f64, b: f64) -> [Expr; 2] {
    [Expr::Num(a), Expr::Num(b)]
}

fn is_post_op(op: &Op) -> bool {
    matches!(op, Op::Overlay { .. } | Op::Pml { .. } | Op::Size { .. } | Op::Tag { .. } | Op::Cut { .. } | Op::Periodic { .. })
}

/// A new feature of the given kind with plausible values, referring to the latest earlier shape features where it needs inputs.
fn default_op(kind: &str, list: &FeatureList) -> Option<Op> {
    let pos = list.features.iter().position(|f| is_post_op(&f.op)).unwrap_or(list.features.len());
    let shapes: Vec<FeatureId> = list.features[..pos].iter().filter(|f| !is_post_op(&f.op)).map(|f| f.id).collect();
    let last = shapes.last().copied();
    let before = shapes.iter().rev().nth(1).copied();
    let three = |v: f64| [Expr::Num(v), Expr::Num(v), Expr::Num(v)];
    Some(match kind {
        "Rect" => Op::Rect { min: e2(0.0, 0.0), max: e2(1.0, 1.0) },
        "RoundedRect" => Op::RoundedRect { min: e2(0.0, 0.0), max: e2(1.0, 1.0), r: Expr::Num(0.1) },
        "Circle" => Op::Circle { center: e2(0.5, 0.5), r: Expr::Num(0.25) },
        "Ellipse" => Op::Ellipse { center: e2(0.5, 0.5), radii: e2(0.4, 0.2), angle_deg: Expr::Num(0.0) },
        "Polygon" => Op::Polygon { pts: vec![e2(0.0, 0.0), e2(1.0, 0.0), e2(0.5, 1.0)], names: vec![] },
        "Polygons" => Op::Polygons { polygons: vec![vec![e2(0.0, 0.0), e2(1.0, 0.0), e2(0.5, 1.0)]], holes: vec![], simplify_tol: Expr::Num(50e-9), min_hole_area: Expr::Num(0.0), arc_tol: Expr::Num(0.0) },
        "Box" => Op::Box { min: three(0.0), max: three(1.0) },
        "Cylinder" => Op::Cylinder { base: [Expr::Num(0.5), Expr::Num(0.5), Expr::Num(0.0)], axis: Axis::Z, r: Expr::Num(0.25), h: Expr::Num(1.0) },
        "Cone" => Op::Cone { base: [Expr::Num(0.5), Expr::Num(0.5), Expr::Num(0.0)], axis: Axis::Z, r0: Expr::Num(0.3), r1: Expr::Num(0.1), h: Expr::Num(1.0) },
        "Sphere" => Op::Sphere { center: three(0.5), r: Expr::Num(0.25) },
        "Torus" => Op::Torus { center: three(0.5), major: Expr::Num(0.3), minor: Expr::Num(0.1) },
        "Extrude" => Op::Extrude { profile: last?, axis: Axis::Y, from: Expr::Num(0.0), to: Expr::Num(1.0), taper_deg: None },
        "Revolve" => Op::Revolve { profile: last?, axis: Axis::Z, center: zero3() },
        "Sheet" => Op::Sheet { input: last?, z: Expr::Num(0.0), thickness: Expr::Num(0.0), etch_depth: Expr::Num(0.0) },
        "Union" => Op::Union { ids: vec![before?, last?] },
        "Intersect" => Op::Intersect { ids: vec![before?, last?] },
        "Difference" => Op::Difference { a: before?, b: vec![last?] },
        "Transform" => Op::Transform { input: last?, steps: vec![TStep::Translate(zero3())] },
        "Pattern" => Op::Pattern { input: last?, kind: PatternKind::Linear { step: [Expr::Num(1.0), Expr::Num(0.0), Expr::Num(0.0)] }, n: Expr::Num(3.0) },
        "Overlay" => {
            let regions = list
                .features[..pos]
                .iter()
                .filter(|f| !is_post_op(&f.op))
                .map(|f| RegionDef { name: f.name.clone(), input: f.id, kind: RegionKind::Material, pinned_id: None })
                .collect();
            Op::Overlay { regions, pins: vec![], naming: NameScheme::Feature }
        }
        "Pml" => Op::Pml {
            window: None,
            sides: vec![],
            thickness: Expr::Text("auto".into()),
            layers: Expr::Num(6.0),
            grading: Expr::Num(2.0),
            regions: vec![],
            mode: PmlGrowMode::Outward,
            coord: PmlCoordKind::Auto,
            center: None,
            axis: None,
            layer_grading: Some(Expr::Num(2.0)),
        },
        "Size" => Op::Size { sel: Selector::parse("outer").ok()?, h: Some(Expr::Num(0.1)), max_deviation: None, min_layers: None },
        "Tag" => Op::Tag { sel: Selector::parse("outer").ok()?, name: "tag".into() },
        "Cut" => Op::Cut { normal: [Expr::Num(1.0), Expr::Num(0.0), Expr::Num(0.0)], offset: Expr::Num(0.0), keep: Keep::Above },
        "Periodic" => Op::Periodic { sel_a: Selector::parse("plane(x = 0)").ok()?, sel_b: Selector::parse("plane(x = 1)").ok()?, translation: [Expr::Num(1.0), Expr::Num(0.0), Expr::Num(0.0)] },
        _ => return None,
    })
}

fn is_3d_kind(kind: &str) -> bool {
    matches!(kind, "Box" | "Cylinder" | "Cone" | "Sphere" | "Torus" | "Extrude" | "Revolve" | "Sheet")
}

fn summary(op: &Op) -> String {
    let v = |e: &Expr| e.source();
    match op {
        Op::Rect { min, max } => format!("({}, {}) to ({}, {})", v(&min[0]), v(&min[1]), v(&max[0]), v(&max[1])),
        Op::Circle { center, r } => format!("r {}  at ({}, {})", v(r), v(&center[0]), v(&center[1])),
        Op::Polygon { pts, .. } => format!("{} points", pts.len()),
        Op::Polygons { polygons, holes, .. } => format!("{} ring(s), {} hole(s)", polygons.len(), holes.len()),
        Op::Sheet { z, .. } => format!("z {}", v(z)),
        Op::Union { ids } | Op::Intersect { ids } => crate::fmt::plural(ids.len(), "feature"),
        Op::Overlay { regions, .. } => crate::fmt::plural(regions.len(), "region"),
        Op::Size { h: Some(h), .. } => format!("h {}", v(h)),
        _ => String::new(),
    }
}

/// The model editor. `list` is edited in place; the return value says whether it changed.
pub fn show(ui: &mut Ui, st: &mut State, list: &mut FeatureList) -> bool {
    let before = list.clone();
    st.refresh(list);

    if let Some(e) = &st.error {
        ui.colored_label(crate::theme::danger(ui.ctx()), e);
    }
    if let Some(n) = st.notice.clone() {
        ui.horizontal_wrapped(|ui| {
            ui.colored_label(crate::theme::danger(ui.ctx()), n);
            if ui.small_button("dismiss").clicked() {
                st.notice = None;
            }
        });
    }
    for w in &st.warnings {
        ui.colored_label(crate::theme::activity_text(ui.ctx()), w);
    }

    // ---- parameters
    ui.label(RichText::new("Parameters").strong());
    let mut rm = None;
    ui.push_id("geom_params", |ui| {
        egui::Grid::new("geom_params").num_columns(5).min_col_width(0.0).spacing([6.0, 4.0]).show(ui, |ui| {
            for (k, p) in list.params.iter_mut().enumerate() {
                let nid = ui.make_persistent_id(("param_name", k));
                let nr = ui.add(
                    TextEdit::singleline(&mut p.name)
                        .id(nid)
                        .min_size(egui::vec2(72.0, 28.0))
                        .desired_width(82.0)
                        .clip_text(false),
                );
                crate::tabs::select_all_on_focus_gain(ui.ctx(), &nr, &p.name);
                ui.label("=");
                expr_edit(ui, ("param_val", k), &mut p.value);
                // the value column is 56 pt wide whatever it holds, so the delete button stays in the panel: a plain number is already what the
                // box says; an expression gets its value (four digits, the full one on hover) and an error is cut with the whole text on hover
                ui.scope(|ui| {
                    ui.set_width(56.0);
                    match st.values.get(k).map(|(_, v)| v) {
                        Some(Ok(_)) if matches!(p.value, Expr::Num(_)) => {}
                        Some(Ok(x)) => {
                            ui.add(egui::Label::new(RichText::new(format!("{x:.4e}")).weak().monospace()).truncate()).on_hover_text(format!("{x:.9e}"));
                        }
                        Some(Err(e)) => {
                            let red = crate::theme::danger(ui.ctx());
                            ui.add(egui::Label::new(RichText::new(e.to_string()).color(red)).truncate()).on_hover_text(e.to_string());
                        }
                        None => {}
                    }
                });
                if ui.small_button("✕").clicked() {
                    rm = Some(k);
                }
                ui.end_row();
            }
        });
    });
    if let Some(k) = rm {
        list.params.remove(k);
    }
    if ui.small_button("+ parameter").clicked() {
        let n = list.params.len() + 1;
        list.params.push(Param { name: format!("p{n}"), value: Expr::Num(1.0) });
    }

    // ---- features
    ui.add_space(6.0);
    ui.label(RichText::new("Features").strong());
    let heads: Vec<(FeatureId, String, bool)> = list.features.iter().map(|f| (f.id, f.name.clone(), is_post_op(&f.op))).collect();
    let used: Vec<FeatureId> = list.features.iter().flat_map(|f| f.op.inputs()).collect();
    let mut remove = None;
    let mut move_by: Option<(usize, isize)> = None;
    let n_features = list.features.len();
    for (k, f) in list.features.iter_mut().enumerate() {
        let prior: Vec<(FeatureId, String)> = heads[..k]
            .iter()
            .filter(|(_, _, post)| !post)
            .map(|(id, name, _)| (*id, name.clone()))
            .collect();
        let title = format!("{}  ·  {} {}", f.name, f.op.kind(), summary(&f.op));
        let default_open = n_features <= 4 || st.last_added == Some(f.id);
        egui::CollapsingHeader::new(RichText::new(title).color(if f.suppressed { ui.visuals().weak_text_color() } else { ui.visuals().text_color() }))
            .id_salt(("feature", f.id))
            .default_open(default_open)
            .show(ui, |ui| {
                ui.push_id(("feat_body", f.id), |ui| {
                    ui.horizontal(|ui| {
                        let fid = ui.make_persistent_id("feat_name");
                        let fr = ui.add(
                            TextEdit::singleline(&mut f.name)
                                .id(fid)
                                .min_size(egui::vec2(96.0, 28.0))
                                .desired_width(120.0),
                        );
                        crate::tabs::select_all_on_focus_gain(ui.ctx(), &fr, &f.name);
                        let mut on = !f.suppressed;
                        if ui.checkbox(&mut on, "active").changed() {
                            f.suppressed = !on;
                        }
                        if ui.small_button("↑").clicked() {
                            move_by = Some((k, -1));
                        }
                        if ui.small_button("↓").clicked() {
                            move_by = Some((k, 1));
                        }
                        if ui.small_button("remove").clicked() {
                            remove = Some(k);
                        }
                        if f.origin == Origin::Code {
                            ui.weak("made by code");
                        }
                    });
                    op_form(ui, &mut f.op, &prior, st.ev.as_ref());
                });
            });
        if st.last_added == Some(f.id) {
            st.last_added = None;
        }
    }
    let mut notice_set = false;
    if let Some(k) = remove {
        let id = list.features[k].id;
        if used.contains(&id) {
            st.notice = Some(format!("'{}' is used by another feature; remove or change that one first", list.features[k].name));
            notice_set = true;
        } else {
            list.features.remove(k);
        }
    }
    if let Some((k, d)) = move_by {
        let j = k as isize + d;
        if j >= 0 && (j as usize) < list.features.len() {
            list.features.swap(k, j as usize);
            if list.validate().is_err() {
                list.features.swap(k, j as usize);
                st.notice = Some("a feature cannot come before the features it refers to".into());
                notice_set = true;
            }
        }
    }
    let mut add: Option<&str> = None;
    ui.horizontal(|ui| {
        ComboBox::from_id_salt("add_feature").height(360.0).selected_text("+ add feature").show_ui(ui, |ui| {
            for (group, kinds) in GROUPS {
                ui.label(RichText::new(group).weak());
                for kind in kinds.iter().filter(|k| list.dim == 3 || !is_3d_kind(k)) {
                    if *kind == "Overlay" && list.features.iter().any(|f| matches!(f.op, Op::Overlay { .. })) {
                        continue;
                    }
                    if ui.selectable_label(false, *kind).clicked() {
                        add = Some(kind);
                    }
                }
            }
        });
    });
    if let Some(kind) = add {
        match default_op(kind, list) {
            Some(op) => {
                let id = list.features.iter().map(|f| f.id).max().map_or(1, |m| m + 1);
                let mut n = list.features.len() + 1;
                let lower = kind.to_lowercase();
                while list.features.iter().any(|f| f.name == format!("{lower}_{n}")) {
                    n += 1;
                }
                let pos = if is_post_op(&op) {
                    list.features.len()
                } else {
                    list.features
                        .iter()
                        .position(|f| is_post_op(&f.op))
                        .unwrap_or(list.features.len())
                };
                list.features.insert(pos, Feature { id, name: format!("{lower}_{n}"), op, suppressed: false, origin: Origin::Gui, tags: vec![] });
                st.last_added = Some(id);
            }
            None => {
                st.notice = Some(if matches!(kind, "Union" | "Intersect" | "Difference") {
                    format!("a {kind} needs at least two earlier shapes — add another shape first")
                } else {
                    format!("a {kind} needs an earlier feature to refer to")
                });
                notice_set = true;
            }
        }
    }

    // ---- names
    ui.add_space(6.0);
    ui.collapsing("Names and numbers", |ui| {
        ui.weak("Problems refer to regions and boundaries by these names or by a rule; the integers are what the solvers store. Read-only.");
        egui::Grid::new("model_domains").num_columns(3).spacing([8.0, 4.0]).max_col_width(180.0).show(ui, |ui| {
            ui.label(RichText::new("region").strong());
            ui.label(RichText::new("kind").strong());
            ui.label(RichText::new("number").strong());
            ui.end_row();
            for (n, id, kd) in &st.domains {
                ui.add(egui::Label::new(n).truncate());
                ui.label(kind_name(*kd));
                ui.label(id.to_string());
                ui.end_row();
            }
        });
        ui.add_space(4.0);
        egui::Grid::new("model_boundaries").num_columns(2).spacing([8.0, 4.0]).max_col_width(240.0).show(ui, |ui| {
            ui.label(RichText::new("boundary").strong());
            ui.label(RichText::new("number").strong());
            ui.end_row();
            for (n, id) in &st.boundaries {
                ui.add(egui::Label::new(n).truncate());
                ui.label(id.to_string());
                ui.end_row();
            }
        });
    });

    // ---- code
    ui.collapsing("Show geometry as Rust builder code", |ui| {
        ui.weak("The same model as Rust builder code; running it gives this feature list back. Runnable .nys scripts live in Script (.nys) (Ctrl+Shift+R).");
        if ui.small_button("copy").clicked() {
            ui.ctx().copy_text(st.code.clone());
        }
        let mut code = st.code.clone();
        ui.add(TextEdit::multiline(&mut code).code_editor().desired_rows(8).desired_width(f32::INFINITY).interactive(false));
    });
    ui.collapsing("Feature list (JSON)", |ui| {
        let text = st.json.get_or_insert_with(|| serde_json::to_string_pretty(&*list).unwrap_or_default());
        ui.add(TextEdit::multiline(text).code_editor().desired_rows(10).desired_width(f32::INFINITY));
        let parsed = serde_json::from_str::<FeatureList>(text);
        ui.horizontal(|ui| {
            if ui.add_enabled(parsed.is_ok(), egui::Button::new("Apply")).clicked() {
                if let Ok(l) = &parsed {
                    *list = l.clone();
                }
                st.json = None;
            } else if ui.button("Reset").clicked() {
                st.json = None;
            } else if let Err(e) = &parsed {
                ui.colored_label(crate::theme::danger(ui.ctx()), e.to_string());
            }
        });
    });
    // keep the JSON text in step with the form once it is closed again
    if *list != before {
        st.json = None;
        if !notice_set {
            st.notice = None;
        }
    }
    *list != before
}


#[cfg(test)]
mod tests {
    use super::*;

    fn draw(list: &mut FeatureList, st: &mut State) {
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            show(ui, st, list);
        });
        out.textures_delta.clear();
    }

    /// Every kind in the Add menu gets a form that draws and a default that the list accepts.
    #[test]
    fn every_kind_can_be_added_and_drawn() {
        for dim in [2u8, 3] {
            let mut list = FeatureList::new(dim);
            let mut st = State::default();
            let mut seed = Model::new_2d();
            let r = seed.rect("base", (0.0, 0.0), (1.0, 1.0));
            let c = seed.circle("hole", (0.5, 0.5), 0.2);
            list.features = seed.list.features;
            let _ = (r, c);
            for (_, kinds) in GROUPS {
                for kind in kinds.iter().filter(|k| dim == 3 || !is_3d_kind(k)) {
                    let op = default_op(kind, &list).unwrap_or_else(|| panic!("no default for {kind}"));
                    let id = list.features.iter().map(|f| f.id).max().unwrap() + 1;
                    list.features.push(Feature { id, name: format!("{}_{id}", kind.to_lowercase()), op, suppressed: false, origin: Origin::Gui, tags: vec![] });
                }
            }
            list.validate().unwrap_or_else(|e| panic!("{dim}D: {e}"));
            draw(&mut list, &mut st);
            assert!(st.code.contains("let mut m"), "{}", st.code);
        }
    }

    /// The model of the SOI wire built with the form defaults and edits equals the one the builder makes.
    #[test]
    fn a_model_made_from_the_defaults_equals_the_builder_model() {
        let mut m = Model::new_2d();
        let a = m.rect("clad", (-1.0, -1.0), (1.0, 1.0));
        let b = m.rect("core", (-0.25, 0.0), (0.25, 0.3));
        m.overlay(&[("clad", a), ("Si", b)]);
        let mut list = FeatureList::new(2);
        for (name, min, max) in [("clad", (-1.0, -1.0), (1.0, 1.0)), ("core", (-0.25, 0.0), (0.25, 0.3))] {
            let mut op = default_op("Rect", &list).unwrap();
            if let Op::Rect { min: lo, max: hi } = &mut op {
                *lo = e2(min.0, min.1);
                *hi = e2(max.0, max.1);
            }
            let id = list.features.len() as u32 + 1;
            list.features.push(Feature { id, name: name.into(), op, suppressed: false, origin: Origin::Gui, tags: vec![] });
        }
        let mut op = default_op("Overlay", &list).unwrap();
        if let Op::Overlay { regions, .. } = &mut op {
            regions[1].name = "Si".into();
        }
        list.features.push(Feature { id: 3, name: "overlay".into(), op, suppressed: false, origin: Origin::Gui, tags: vec![] });
        list.features.iter_mut().for_each(|f| f.origin = Origin::Gui);
        let mut want = m.list.clone();
        want.features.iter_mut().for_each(|f| f.origin = Origin::Gui);
        assert_eq!(list, want);
        let mut st = State::default();
        st.refresh(&list);
        assert!(st.error.is_none(), "{:?}", st.error);
        assert_eq!(st.domains.iter().map(|d| d.0.as_str()).collect::<Vec<_>>(), ["clad", "Si"]);
    }

    /// The preview of a model carries the same numbers the mesh will: one domain per material region, one boundary label per edge.
    #[test]
    fn the_preview_is_numbered_like_the_mesh_and_selectors_report_their_hits() {
        let path = crate::examples::list().into_iter().find(|x| x.path.to_string_lossy().contains("15_soi")).expect("the SOI wire example").path;
        let mut e = nyx_engine::Engine::new();
        e.call("project_open", &serde_json::json!({ "path": path.to_str().unwrap() })).unwrap();
        e.call("mesh_build", &serde_json::json!({})).unwrap();
        let mesh = e.model().unwrap().solver_mesh();
        let mut st = State::default();
        st.refresh(&e.project().geometry);
        let v = st.preview.clone().expect("a 2D model has a preview");
        assert_eq!(v.domain_labels, mesh.domain_labels());
        // the preview also draws the interfaces between regions, which the mesh has no boundary facets on
        assert!(mesh.boundary_labels().iter().all(|l| v.boundary_labels.contains(l)));
        assert!(v.tris.len() > 5 && v.segs.len() > 5);
        let ev = st.ev.as_ref().unwrap();
        assert!(!ev.resolve(&Selector::parse("outer").unwrap()).unwrap().set.ids.is_empty());
        assert!(ev.resolve(&Selector::parse("plane(z = 123)").unwrap()).unwrap().set.ids.is_empty());
    }

    #[test]
    fn expressions_are_numbers_when_they_parse() {
        let mut m = Model::new_2d();
        m.param("w", 0.5);
        let mut list = m.list;
        list.params.push(Param { name: "half".into(), value: Expr::Text("w/2".into()) });
        let mut st = State::default();
        st.refresh(&list);
        assert_eq!(st.values[1].1, Ok(0.25));
        list.params.push(Param { name: "bad".into(), value: Expr::Text("zz+1".into()) });
        st.refresh(&list);
        assert!(st.values[2].1.is_err());
    }

    #[test]
    fn refresh_clears_preview_and_ev_when_validate_fails() {
        let mut m = Model::new_2d();
        let r = m.rect("plate_box", (0.0, 0.0), (1.0, 0.5));
        m.overlay(&[("plate", r)]);
        let mut list = m.list;
        let mut st = State::default();
        st.refresh(&list);
        assert!(st.error().is_none());
        assert!(st.preview.is_some());
        assert!(st.ev.is_some());

        // Break validation (duplicate feature name)
        let r2 = Feature { id: 3, name: "plate_box".into(), op: Op::Rect { min: e2(0.0, 0.0), max: e2(0.5, 0.5) }, suppressed: false, origin: Origin::Gui, tags: vec![] };
        list.features.insert(1, r2);
        st.refresh(&list);
        assert!(st.error().is_some());
        assert!(st.preview.is_none());
        assert!(st.ev.is_none());
    }

    #[test]
    fn adding_features_on_plate_never_references_overlay_id_2() {
        let plate_list = || {
            let mut m = Model::new_2d();
            let r = m.rect("plate_box", (0.0, 0.0), (1.0, 0.5));
            m.overlay(&[("plate", r)]);
            m.list
        };

        // 1-input ops and Pml succeed and never reference Overlay id 2
        for kind in ["Transform", "Pattern", "Pml"] {
            let mut list = plate_list();
            assert_eq!(list.features[0].id, 1);
            assert_eq!(list.features[1].id, 2);
            let op = default_op(kind, &list).unwrap_or_else(|| panic!("expected default for {kind}"));
            assert!(!op.inputs().contains(&2), "{kind} referenced Overlay id 2: {:?}", op.inputs());
            let pos = if is_post_op(&op) {
                list.features.len()
            } else {
                list.features.iter().position(|f| is_post_op(&f.op)).unwrap_or(list.features.len())
            };
            list.features.insert(pos, Feature { id: 3, name: format!("{}_3", kind.to_lowercase()), op, suppressed: false, origin: Origin::Gui, tags: vec![] });
            list.validate().unwrap_or_else(|e| panic!("{kind}: {e}"));
        }

        // 2-input ops refuse when only 1 shape + 1 Overlay exist (never fall back to Overlay id 2)
        for kind in ["Union", "Intersect", "Difference"] {
            let list = plate_list();
            assert!(default_op(kind, &list).is_none(), "{kind} should return None with < 2 shapes");
        }

        // With 2 shapes + 1 Overlay, 2-input ops reference only shape IDs and validate cleanly
        for kind in ["Union", "Intersect", "Difference"] {
            let mut list = plate_list();
            let pos0 = list.features.iter().position(|f| is_post_op(&f.op)).unwrap();
            list.features.insert(
                pos0,
                Feature {
                    id: 3,
                    name: "circle_3".into(),
                    op: default_op("Circle", &list).unwrap(),
                    suppressed: false,
                    origin: Origin::Gui,
                    tags: vec![],
                },
            );
            let op = default_op(kind, &list).unwrap_or_else(|| panic!("expected default for {kind} with 2 shapes"));
            assert!(!op.inputs().contains(&2), "{kind} referenced Overlay id 2: {:?}", op.inputs());
            assert_eq!(op.inputs().len(), 2);
            let pos = list.features.iter().position(|f| is_post_op(&f.op)).unwrap_or(list.features.len());
            list.features.insert(pos, Feature { id: 4, name: format!("{}_4", kind.to_lowercase()), op, suppressed: false, origin: Origin::Gui, tags: vec![] });
            list.validate().unwrap_or_else(|e| panic!("{kind}: {e}"));
        }
    }
}
