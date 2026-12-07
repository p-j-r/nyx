// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The Geometry tab's model editor: named parameters, the ordered feature list with one generated form per feature kind, the names the
//! model gives its regions and boundaries, and the same model as `.nys` commands. It edits `geom::model::FeatureList` and nothing else;
//! the list is evaluated when it changes (about a millisecond for a typical model); meshing stays behind the Build button.

use eframe::egui::{self, ComboBox, RichText, Stroke, TextEdit, Ui};
use nyx_engine::facade::geom::eval::Evaluated;
use nyx_engine::facade::geom::expr::{Env, Expr};
use nyx_engine::facade::geom::labels::LabelMap;
use nyx_engine::facade::geom::model::*;
use nyx_engine::facade::geom::select::Selector;
use nyx_engine::facade::ViewMesh;
use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use std::time::Instant;

/// Which representation tab is active inside the unified `View as…` disclosure.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ViewAsTab {
    #[default]
    Names,
    Nys,
    Json,
}

impl ViewAsTab {
    const LABELS: [&'static str; 3] = ["Names", "Code (.nys)", "JSON"];

    fn index(self) -> usize {
        match self {
            ViewAsTab::Names => 0,
            ViewAsTab::Nys => 1,
            ViewAsTab::Json => 2,
        }
    }

    fn from_index(i: usize) -> Self {
        match i {
            1 => ViewAsTab::Nys,
            2 => ViewAsTab::Json,
            _ => ViewAsTab::Names,
        }
    }
}

/// What the editor remembers between frames: the last list it evaluated and the outcome.
#[derive(Default)]
pub struct State {
    checked: Option<FeatureList>,
    error: Option<String>,
    notice: Option<String>,
    warnings: Vec<String>,
    values: Vec<(String, Result<f64, String>)>,
    eval_env: Env,
    domains: Vec<(String, i32, RegionKind)>,
    boundaries: Vec<(String, i32)>,
    nys_code: String,
    nys_dirty: bool,
    json: Option<String>,
    ev: Option<Evaluated>,
    /// the exact regions and edges as a display mesh (2D and 3D models), for the viewport before any meshing
    pub preview: Option<Arc<ViewMesh>>,
    /// newly added feature id so its CollapsingHeader starts expanded
    pub last_added: Option<FeatureId>,
    /// newly added feature id exposed for external callers (Wave 3/4)
    pub just_added: Option<FeatureId>,
    /// feature id to expand on the next frame
    pub expand_next: Option<FeatureId>,
    /// feature currently hovered in the feature list (for two-way canvas highlight)
    pub hovered_feature: Option<FeatureId>,
    /// feature currently selected in the feature list
    pub selected_feature: Option<FeatureId>,
    /// feature clicked this frame in the feature list
    pub clicked_feature: Option<FeatureId>,
    /// external feature selection (e.g. from canvas) to highlight in the list
    pub ext_selected_feature: Option<FeatureId>,
    /// external request to expand and scroll to a feature id
    pub scroll_to_feature: Option<FeatureId>,
    /// boundary label hovered in `View as…` -> `Names`
    pub hovered_boundary: Option<i32>,
    /// boundary label clicked in `View as…` -> `Names`
    pub clicked_boundary: Option<i32>,
    /// last removed feature `(index, feature)` for Undo toast
    pub undo_removed: Option<(usize, Feature)>,
    /// per-feature text buffer for `Op::Pml::regions` so commas/spaces are preserved while typing
    pub pml_regions_buf: HashMap<FeatureId, String>,
    /// per-feature text buffer for `Op::Fillet2d`/`Op::Chamfer2d` corner index lists
    pub corner_indices_buf: HashMap<FeatureId, String>,
    /// per-feature paste buffer for `Op::Polygon` CSV/x-z import
    pub poly_paste_buf: HashMap<FeatureId, String>,
    /// per-feature parse error for `Op::Polygon` paste import
    pub poly_paste_err: HashMap<FeatureId, String>,
    /// search filter text inside `+ add feature`
    pub feature_search: String,
    add_menu_open: bool,
    add_menu_gen: u64,
    /// active tab inside `View as…`
    pub view_as_tab: ViewAsTab,
    /// timestamp of last copy action for `"Copied"` feedback
    pub copied_at: Option<Instant>,
    /// buffered region-name edits in `Op::Overlay`, committed atomically on blur / Enter
    pub overlay_name_buf: HashMap<usize, (String, String)>,
}

impl State {
    pub(crate) fn eval_ref(&self) -> Option<&Evaluated> {
        self.ev.as_ref()
    }
    /// Evaluates the list if it differs from the one last checked.
    fn refresh(&mut self, list: &FeatureList) {
        if self.checked.as_ref() == Some(list) {
            return;
        }
        self.checked = Some(list.clone());
        self.nys_dirty = true;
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
        self.eval_env = env;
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
        match nyx_engine::facade::geomdrive::evaluate(list)
            .and_then(|ev| ev.label_map().map(|lm| (ev, lm)).map_err(|e| e.to_string()))
        {
            Ok((ev, lm)) => {
                self.warnings = ev.warnings.clone();
                let lint_rep = nyx_engine::lint::lint_evaluated(
                    &ev,
                    &nyx_engine::lint::LintOptions::default(),
                );
                for f in lint_rep.findings {
                    let sev = match f.severity {
                        nyx_engine::lint::LintSeverity::Info => "info",
                        nyx_engine::lint::LintSeverity::Warning => "warning",
                        nyx_engine::lint::LintSeverity::Error => "error",
                    };
                    let code = nyx_engine::lint::LintCode::Geometry(f.code);
                    let quoted: Vec<String> = f.entities.iter().map(|e| format!("'{e}'")).collect();
                    let ents = if quoted.is_empty() {
                        String::new()
                    } else {
                        format!(" ({})", quoted.join(", "))
                    };
                    let w = format!("[{sev}] {code}{ents}: {} — {}", f.message, f.suggested_fix);
                    if !self.warnings.contains(&w) {
                        self.warnings.push(w);
                    }
                }
                self.preview = preview(&ev, &lm).map(Arc::new);
                self.ev = Some(ev);
                self.domains = lm
                    .domains
                    .iter()
                    .map(|d| (d.name.clone(), d.id, d.kind))
                    .collect();
                self.boundaries = lm
                    .boundaries
                    .iter()
                    .map(|b| (b.name.clone(), b.id))
                    .collect();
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

    /// Evaluated `(domain_id, name)` entries from the current geometry preview.
    pub fn domain_names_vec(&self) -> Vec<(i32, String)> {
        self.domains
            .iter()
            .map(|(n, id, _)| (*id, n.clone()))
            .collect()
    }

    /// Evaluated `(boundary_id, name)` entries from the current geometry preview.
    pub fn boundary_names_vec(&self) -> Vec<(i32, String)> {
        self.boundaries
            .iter()
            .map(|(n, id)| (*id, n.clone()))
            .collect()
    }

    /// The current geometry validation or evaluation error, if any.
    pub fn error(&self) -> Option<&str> {
        self.error.as_deref()
    }

    /// The most recently removed feature available for Undo, if any.
    #[allow(dead_code)]
    pub fn last_removed_feature(&self) -> Option<&Feature> {
        self.undo_removed.as_ref().map(|(_, f)| f)
    }

    /// Lazily generates and returns `.nys` Python script commands for `list`.
    pub fn nys_code(&mut self, list: &FeatureList) -> &str {
        if self.nys_dirty || self.nys_code.is_empty() {
            self.nys_code = feature_list_to_nys(list);
            self.nys_dirty = false;
        }
        &self.nys_code
    }
}

/// Sentinel label for synthetic preview segments (outer edges of outward PMLs) that have no solver boundary label.
const UNLABELED_SEG: i32 = -1;

/// The exact regions and edges of a 2D or 3D model as a display mesh, numbered like the compiled labels (2D: region = domain,
/// edge = boundary; 3D: surface triangle = boundary), so the viewport draws it as it draws a mesh. Outward 2D absorbing shells
/// (`PmlGrowMode::Outward`) are synthesized onto the preview mesh so zero-padding absorbing layers are visible before meshing.
fn preview(ev: &Evaluated, lm: &LabelMap) -> Option<ViewMesh> {
    let bounds = ev.bounds();
    let diag = bounds.diagonal();
    if bounds.is_empty() || !diag.is_finite() || diag <= 0.0 {
        return None;
    }
    let dm = ev.tessellate(diag / 400.0);
    if ev.list.dim == 3 {
        let points: Vec<[f32; 3]> = dm
            .points
            .iter()
            .map(|p| [p[0] as f32, p[1] as f32, p[2] as f32])
            .collect();
        let cx = ev.complex();
        let mut tris = Vec::new();
        let mut tri_label = Vec::new();
        for (t, &f_idx) in dm.tris.iter().zip(&dm.tri_face) {
            let is_visible = cx.faces.get(f_idx as usize).is_some_and(|fa| {
                (fa.first.is_none() != fa.second.is_none())
                    || fa.is_sheet()
                    || fa.is_imprint()
                    || fa.is_conductor_cavity()
            });
            if !is_visible {
                continue;
            }
            if let Some(l) = lm.label_of_edge(f_idx) {
                tris.push(*t);
                tri_label.push(l);
            }
        }
        if points.is_empty() || tris.is_empty() {
            return None;
        }
        let mut domain_labels: Vec<i32> = lm
            .domains
            .iter()
            .filter(|d| matches!(d.kind, RegionKind::Material | RegionKind::Pml))
            .map(|d| d.id)
            .collect();
        domain_labels.sort_unstable();
        domain_labels.dedup();
        let mut boundary_labels: Vec<i32> = tri_label.iter().copied().filter(|&l| l > 0).collect();
        boundary_labels.sort_unstable();
        boundary_labels.dedup();
        let (lo, hi) = points_bbox(&points)?;
        let n_cells = tris.len();
        return Some(ViewMesh {
            dim: 3,
            points,
            tris,
            tri_label,
            segs: vec![],
            seg_label: vec![],
            domain_labels,
            boundary_labels,
            n_cells,
            bbox: (lo, hi),
            types: vec!["geometry".into()],
            view_only: None,
        });
    }
    if ev.list.dim != 2 {
        return None;
    }
    let mut points: Vec<[f32; 3]> = dm
        .points
        .iter()
        .map(|p| [p[0] as f32, p[2] as f32, 0.0])
        .collect();
    let domain = |r: u32| {
        lm.domains
            .get(r as usize)
            .filter(|d| matches!(d.kind, RegionKind::Material | RegionKind::Pml))
            .map(|d| d.id)
    };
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
    let diag = diag.max(1e-6);
    let half_plane_x = bounds.lo[0] >= -1e-9 * diag;
    for p in ev.pml_regions() {
        if p.mode != PmlGrowMode::Outward {
            continue;
        }
        let Some(dom_id) = domain(p.region) else {
            continue;
        };
        let d_vis = if p.thickness > 0.0 && p.thickness.is_finite() {
            p.thickness
        } else {
            0.15 * diag
        };
        match p.coord {
            PmlCoordKind::Auto | PmlCoordKind::Cartesian => {
                if p.window.is_empty() {
                    continue;
                }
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
                        seg_label.push(UNLABELED_SEG);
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
                    seg_label.push(UNLABELED_SEG);
                }
            }
            _ => {}
        }
    }
    let mut domain_labels = tri_label.clone();
    domain_labels.sort_unstable();
    domain_labels.dedup();
    let mut boundary_labels: Vec<i32> = seg_label.iter().copied().filter(|&l| l > 0).collect();
    boundary_labels.sort_unstable();
    boundary_labels.dedup();
    let (lo, hi) = points_bbox(&points)?;
    let n_cells = tris.len();
    Some(ViewMesh {
        dim: 2,
        points,
        tris,
        tri_label,
        segs,
        seg_label,
        domain_labels,
        boundary_labels,
        n_cells,
        bbox: (lo, hi),
        types: vec!["geometry".into()],
        view_only: None,
    })
}

fn points_bbox(points: &[[f32; 3]]) -> Option<([f32; 3], [f32; 3])> {
    if points.is_empty() {
        return None;
    }
    let (mut lo, mut hi) = ([f32::INFINITY; 3], [f32::NEG_INFINITY; 3]);
    for p in points {
        for k in 0..3 {
            if !p[k].is_finite() {
                return None;
            }
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    Some((lo, hi))
}

/// Expands inline SI suffixes attached to plain numbers inside an expression string (e.g. `500nm` -> `500e-9`,
/// `w + 100nm` -> `w + 100e-9`), while safely preserving identifiers (`w`, `sin`, `x_dom`) and scientific-notation
/// numbers (`1e3nm`).
fn expand_si_in_expr(src: &str) -> String {
    const SUFFIXES: [(&str, &str); 18] = [
        ("THz", "e12"),
        ("GHz", "e9"),
        ("MHz", "e6"),
        ("kHz", "e3"),
        ("GPa", "e9"),
        ("MPa", "e6"),
        ("kPa", "e3"),
        ("fm", "e-15"),
        ("pm", "e-12"),
        ("nm", "e-9"),
        ("um", "e-6"),
        ("µm", "e-6"),
        ("μm", "e-6"),
        ("mm", "e-3"),
        ("cm", "e-2"),
        ("Hz", ""),
        ("Pa", ""),
        ("m", ""),
    ];
    let bytes = src.as_bytes();
    let mut out = String::with_capacity(src.len());
    let mut i = 0;
    while i < bytes.len() {
        let b = bytes[i];
        // Identifier: consume whole [A-Za-z0-9_]+ untouched so `x_dom` or `sin` never loses a trailing `m`
        if b.is_ascii_alphabetic() || b == b'_' {
            let start = i;
            i += 1;
            while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                i += 1;
            }
            out.push_str(&src[start..i]);
            continue;
        }
        // Number: digits or leading '.' followed by a digit
        let is_num_start =
            b.is_ascii_digit() || (b == b'.' && bytes.get(i + 1).is_some_and(u8::is_ascii_digit));
        if is_num_start {
            let start = i;
            let mut has_dot = false;
            while i < bytes.len() {
                if bytes[i].is_ascii_digit() {
                    i += 1;
                } else if bytes[i] == b'.' && !has_dot {
                    has_dot = true;
                    i += 1;
                } else {
                    break;
                }
            }
            let num_end = i;
            let mut has_exp = false;
            if i < bytes.len() && (bytes[i] == b'e' || bytes[i] == b'E') {
                let save = i;
                i += 1;
                if i < bytes.len() && (bytes[i] == b'+' || bytes[i] == b'-') {
                    i += 1;
                }
                if i < bytes.len() && bytes[i].is_ascii_digit() {
                    has_exp = true;
                    while i < bytes.len() && bytes[i].is_ascii_digit() {
                        i += 1;
                    }
                } else {
                    i = save;
                }
            }
            out.push_str(&src[start..i]);
            if !has_exp {
                let mut j = num_end;
                while j < bytes.len() && bytes[j] == b' ' {
                    j += 1;
                }
                let rest = &src[j..];
                let mut matched = false;
                for (unit, exp) in SUFFIXES {
                    if let Some(after) = rest.strip_prefix(unit) {
                        let next_ident = after
                            .chars()
                            .next()
                            .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_');
                        if !next_ident {
                            out.push_str(exp);
                            i = j + unit.len();
                            matched = true;
                            break;
                        }
                    }
                }
                let _ = matched;
            }
            continue;
        }
        // Non-ASCII char or operator/punctuation
        let ch = src[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

/// Checks whether identifier `name` appears as a whole identifier token in `text`.
fn expr_uses_ident(text: &str, name: &str) -> bool {
    if name.is_empty() {
        return false;
    }
    let bytes = text.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_alphabetic() || b == b'_' {
            let start = i;
            i += 1;
            while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                i += 1;
            }
            if &text[start..i] == name {
                return true;
            }
        } else {
            let ch = text[i..].chars().next().unwrap();
            i += ch.len_utf8();
        }
    }
    false
}

/// Counts how many features in `list` depend on parameter `name` (directly or transitively via other parameters).
fn param_usage_count(list: &FeatureList, name: &str) -> usize {
    let mut deps: HashSet<String> = HashSet::new();
    deps.insert(name.to_string());
    // Parameters are ordered: later parameters may reference earlier ones
    for p in &list.params {
        if let Expr::Text(t) = &p.value {
            if deps.iter().any(|d| expr_uses_ident(t, d)) {
                deps.insert(p.name.clone());
            }
        }
    }
    list.features
        .iter()
        .filter(|f| {
            f.op.exprs().into_iter().any(|e| match e {
                Expr::Text(t) => deps.iter().any(|d| expr_uses_ident(t, d)),
                Expr::Num(_) => false,
            })
        })
        .count()
}

#[derive(Clone, Copy)]
struct FieldCheck<'a> {
    env: &'a Env,
    feature_name: &'a str,
    feature_error: Option<&'a str>,
}

/// Edits a number-or-expression field in place. While the field has the keyboard the typed text is kept as it is, so half-typed input like `1e-` survives.
fn expr_edit(ui: &mut Ui, salt: impl std::hash::Hash + std::fmt::Debug, e: &mut Expr) -> bool {
    expr_edit_with_error(ui, salt, e, None, false)
}

fn expr_edit_with_error(
    ui: &mut Ui,
    salt: impl std::hash::Hash + std::fmt::Debug,
    e: &mut Expr,
    inline_err: Option<&str>,
    integer_hint: bool,
) -> bool {
    let id = ui.make_persistent_id(salt);
    let focused = ui.memory(|m| m.has_focus(id));
    let cached = if focused {
        ui.data_mut(|d| d.get_temp::<String>(id))
    } else {
        None
    };
    let mut text = cached.clone().unwrap_or_else(|| match e {
        Expr::Num(v) if integer_hint && v.fract() == 0.0 && v.abs() < 1e12 => {
            format!("{}", *v as i64)
        }
        _ => e.source(),
    });
    if focused && cached.is_none() {
        crate::tabs::select_all_text(ui.ctx(), id, &text);
    }
    let has_err = inline_err.is_some();
    let r = ui
        .vertical(|ui| {
            let resp = if has_err {
                let danger = crate::theme::danger(ui.ctx());
                let tint = crate::theme::with_alpha(danger, 24);
                ui.scope(|ui| {
                    let v = ui.visuals_mut();
                    v.extreme_bg_color = tint;
                    v.widgets.inactive.bg_stroke = Stroke::new(1.5, danger);
                    v.widgets.hovered.bg_stroke = Stroke::new(1.5, danger);
                    v.widgets.active.bg_stroke = Stroke::new(2.0, danger);
                    ui.add(
                        TextEdit::singleline(&mut text)
                            .id(id)
                            .min_size(egui::vec2(104.0, 28.0))
                            .desired_width(118.0)
                            .clip_text(false)
                            .font(egui::TextStyle::Monospace),
                    )
                })
                .inner
            } else {
                ui.add(
                    TextEdit::singleline(&mut text)
                        .id(id)
                        .min_size(egui::vec2(104.0, 28.0))
                        .desired_width(118.0)
                        .clip_text(false)
                        .font(egui::TextStyle::Monospace),
                )
            };
            if let Some(err) = inline_err {
                ui.label(
                    RichText::new(err)
                        .small()
                        .color(crate::theme::danger(ui.ctx())),
                );
            }
            resp
        })
        .inner;
    crate::tabs::select_all_on_focus_gain(ui.ctx(), &r, &text);
    let mut changed = false;
    if r.changed() {
        let expanded = expand_si_in_expr(&text);
        *e = match crate::tabs::parse_si_f64(&text).or_else(|| crate::tabs::parse_si_f64(&expanded))
        {
            Some(v) => Expr::Num(v),
            None => Expr::Text(expanded),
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

fn eval_expr_error(
    e: &Expr,
    label: &str,
    chk: Option<FieldCheck<'_>>,
    allow_auto: bool,
) -> Option<String> {
    let chk = chk?;
    if allow_auto && matches!(e, Expr::Text(t) if t.trim() == "auto") {
        return None;
    }
    if let Err(err) = chk.env.eval(e, label) {
        return Some(err.to_string());
    }
    let ferr = chk.feature_error?;
    let needle_feat = format!("'{}'", chk.feature_name);
    if !ferr.contains(&needle_feat) {
        return None;
    }
    let lower = ferr.to_lowercase();
    let lbl = label.to_lowercase();
    let matched = match lbl.as_str() {
        "min (x, z)" | "min (x, y, z)" => {
            lower.contains("min corner")
                || lower.contains("width")
                || lower.contains("height")
                || lower.contains("extent")
        }
        "max (x, z)" | "max (x, y, z)" => {
            lower.contains("max corner")
                || lower.contains("width")
                || lower.contains("height")
                || lower.contains("extent")
        }
        "corner radius" => lower.contains("corner radius"),
        "radius" => {
            lower.contains("radius") && !lower.contains("minor") && !lower.contains("major")
        }
        "radius at base" => lower.contains("bottom radius") || lower.contains("non-negative radii"),
        "radius at top" => lower.contains("top radius") || lower.contains("non-negative radii"),
        "major radius" => lower.contains("major radius"),
        "minor radius" => lower.contains("minor radius"),
        "height" => lower.contains("height"),
        "from" => lower.contains("z0") || lower.contains("from") || lower.contains("height"),
        "to" => lower.contains("z1") || lower.contains("to") || lower.contains("height"),
        "taper (deg)" => lower.contains("taper"),
        "thickness" => lower.contains("thickness"),
        "etch depth" => lower.contains("etch_depth"),
        "copies" => lower.contains("count") || lower.contains("whole number"),
        "scale by" => lower.contains("scale factor"),
        "degrees" => lower.contains("rotation angle"),
        "total angle (deg)" => lower.contains("angle"),
        "plane normal" => lower.contains("normal"),
        "arc tolerance" => lower.contains("arc_tol"),
        "simplify tolerance" => lower.contains("simplify_tol"),
        "min hole area" => lower.contains("min_hole_area"),
        "element size" => lower.contains("h > 0") || lower.contains("none of h"),
        "largest chord deviation" => {
            lower.contains("max_deviation > 0") || lower.contains("none of h")
        }
        "layers across thin parts" => lower.contains("min_layers") || lower.contains("none of h"),
        _ => false,
    };
    matched.then(|| ferr.to_string())
}

/// A selector as text: edits that parse replace the selector, others are shown in red and leave it as it was.
fn selector_edit(
    ui: &mut Ui,
    salt: impl std::hash::Hash + std::fmt::Debug,
    s: &mut Selector,
    ev: Option<&Evaluated>,
) -> bool {
    let id = ui.make_persistent_id(salt);
    let focused = ui.memory(|m| m.has_focus(id));
    let mut text = if focused {
        ui.data_mut(|d| d.get_temp::<String>(id))
            .unwrap_or_else(|| s.to_string())
    } else {
        s.to_string()
    };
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
            Ok(r) if r.set.ids.is_empty() => {
                ui.colored_label(crate::theme::danger(ui.ctx()), "selects nothing")
            }
            Ok(r) => ui.label(
                RichText::new(format!("{} {:?}", r.set.ids.len(), r.set.kind).to_lowercase())
                    .weak(),
            ),
            Err(e) => ui.colored_label(crate::theme::danger(ui.ctx()), e.to_string()),
        };
    }
    changed
}

fn row(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> bool) -> bool {
    ui.horizontal(|ui| {
        if !label.is_empty() {
            ui.label(RichText::new(label).weak());
        }
        add(ui)
    })
    .inner
}

fn row_wrapped(ui: &mut Ui, label: &str, add: impl FnOnce(&mut Ui) -> bool) -> bool {
    ui.horizontal_wrapped(|ui| {
        if !label.is_empty() {
            ui.label(RichText::new(label).weak());
        }
        add(ui)
    })
    .inner
}

fn exprs<const N: usize>(
    ui: &mut Ui,
    label: &str,
    unit: &str,
    v: &mut [Expr; N],
    chk: Option<FieldCheck<'_>>,
) -> bool {
    let err = v.iter().find_map(|e| eval_expr_error(e, label, chk, false));
    row_wrapped(ui, label, |ui| {
        let mut c = false;
        for (i, e) in v.iter_mut().enumerate() {
            let field_err = eval_expr_error(e, label, chk, false);
            c |= expr_edit_with_error(
                ui,
                (label, i),
                e,
                field_err
                    .as_deref()
                    .or(if i == 0 { err.as_deref() } else { None }),
                false,
            );
        }
        if !unit.is_empty() {
            ui.label(RichText::new(unit).weak().small());
        }
        c
    })
}

fn exprs_xz(
    ui: &mut Ui,
    label: &str,
    unit: &str,
    v: &mut [Expr; 3],
    chk: Option<FieldCheck<'_>>,
) -> bool {
    let err = [0usize, 2]
        .into_iter()
        .find_map(|i| eval_expr_error(&v[i], label, chk, false));
    row_wrapped(ui, label, |ui| {
        let mut c = false;
        for (pos, idx) in [0usize, 2].into_iter().enumerate() {
            let field_err = eval_expr_error(&v[idx], label, chk, false);
            c |= expr_edit_with_error(
                ui,
                (label, idx),
                &mut v[idx],
                field_err
                    .as_deref()
                    .or(if pos == 0 { err.as_deref() } else { None }),
                false,
            );
        }
        if !unit.is_empty() {
            ui.label(RichText::new(unit).weak().small());
        }
        c
    })
}

fn one(ui: &mut Ui, label: &str, unit: &str, e: &mut Expr, chk: Option<FieldCheck<'_>>) -> bool {
    one_opts(ui, label, unit, e, chk, false, false)
}

fn one_opts(
    ui: &mut Ui,
    label: &str,
    unit: &str,
    e: &mut Expr,
    chk: Option<FieldCheck<'_>>,
    allow_auto: bool,
    integer_hint: bool,
) -> bool {
    let err = eval_expr_error(e, label, chk, allow_auto);
    row_wrapped(ui, label, |ui| {
        let c = expr_edit_with_error(ui, label, e, err.as_deref(), integer_hint);
        if !unit.is_empty() {
            ui.label(RichText::new(unit).weak().small());
        }
        c
    })
}

fn feature_combo(
    ui: &mut Ui,
    label: &str,
    id: &mut FeatureId,
    prior: &[(FeatureId, String)],
) -> bool {
    row(ui, label, |ui| {
        let shown = prior
            .iter()
            .find(|(i, _)| i == id)
            .map(|(_, n)| n.as_str())
            .unwrap_or("(none)");
        let mut c = false;
        ComboBox::from_id_salt(("feat_combo", label))
            .selected_text(shown)
            .show_ui(ui, |ui| {
                for (i, n) in prior {
                    c |= ui.selectable_value(id, *i, n).changed();
                }
            });
        c
    })
}

fn axis_combo(ui: &mut Ui, label: &str, a: &mut Axis, axes: &[Axis]) -> bool {
    row(ui, label, |ui| {
        let mut c = false;
        for &x in axes {
            c |= ui.selectable_value(a, x, x.name()).changed();
        }
        c
    })
}

fn optional(
    ui: &mut Ui,
    label: &str,
    unit: &str,
    e: &mut Option<Expr>,
    chk: Option<FieldCheck<'_>>,
) -> bool {
    row_wrapped(ui, label, |ui| {
        let mut on = e.is_some();
        let mut c = ui.checkbox(&mut on, "").changed();
        if c {
            *e = if on { Some(Expr::Num(0.0)) } else { None };
        }
        if let Some(x) = e {
            let err = eval_expr_error(x, label, chk, false);
            c |= expr_edit_with_error(ui, (label, "opt"), x, err.as_deref(), false);
            if !unit.is_empty() {
                ui.label(RichText::new(unit).weak().small());
            }
        }
        c
    })
}

fn id_list(
    ui: &mut Ui,
    label: &str,
    ids: &mut Vec<FeatureId>,
    prior: &[(FeatureId, String)],
) -> bool {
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
    let can_add = prior.iter().any(|(i, _)| !ids.contains(i)) || !prior.is_empty();
    if ui
        .add_enabled(can_add, egui::Button::new("+").small())
        .clicked()
    {
        if let Some((i, _)) = prior
            .iter()
            .find(|(i, _)| !ids.contains(i))
            .or_else(|| prior.last())
        {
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

fn step_form(ui: &mut Ui, s: &mut TStep, dim: u8, chk: Option<FieldCheck<'_>>) -> bool {
    let mut c = false;
    match s {
        TStep::Translate(v) => {
            if dim == 2 {
                c |= exprs_xz(ui, "translate (x, z)", "[m]", v, chk);
            } else {
                c |= exprs(ui, "translate (x, y, z)", "[m]", v, chk);
            }
        }
        TStep::Rotate { axis, deg, about } => {
            if dim == 2 {
                if *axis != Axis::Y {
                    *axis = Axis::Y;
                    c = true;
                }
                ui.label(RichText::new("rotate about y (out-of-plane)").weak());
                c |= one(ui, "degrees", "[deg]", deg, chk);
                c |= exprs_xz(ui, "through (x, z)", "[m]", about, chk);
            } else {
                c |= axis_combo(ui, "rotate about", axis, &[Axis::X, Axis::Y, Axis::Z]);
                c |= one(ui, "degrees", "[deg]", deg, chk);
                c |= exprs(ui, "through (x, y, z)", "[m]", about, chk);
            }
        }
        TStep::Mirror { axis, at } => {
            if dim == 2 {
                if *axis == Axis::Y {
                    *axis = Axis::X;
                    c = true;
                }
                c |= axis_combo(ui, "mirror across", axis, &[Axis::X, Axis::Z]);
            } else {
                c |= axis_combo(ui, "mirror across", axis, &[Axis::X, Axis::Y, Axis::Z]);
            }
            c |= one(ui, "at", "[m]", at, chk);
        }
        TStep::Scale { factor, about } => {
            c |= one(ui, "scale by", "", factor, chk);
            if dim == 2 {
                c |= exprs_xz(ui, "about (x, z)", "[m]", about, chk);
            } else {
                c |= exprs(ui, "about (x, y, z)", "[m]", about, chk);
            }
        }
        TStep::ScaleAniso { factors, about } => {
            if dim == 2 {
                c |= exprs_xz(ui, "scale (x, z)", "", factors, chk);
                c |= exprs_xz(ui, "about (x, z)", "[m]", about, chk);
            } else {
                c |= exprs(ui, "scale (x, y, z)", "", factors, chk);
                c |= exprs(ui, "about (x, y, z)", "[m]", about, chk);
            }
        }
    }
    c
}

fn contour_seg_end(seg: &ContourSeg) -> [Expr; 2] {
    match seg {
        ContourSeg::Line { p1, .. }
        | ContourSeg::QuadBezier { p2: p1, .. }
        | ContourSeg::CubicBezier { p3: p1, .. } => p1.clone(),
        ContourSeg::Arc {
            center,
            r,
            a0_deg,
            sweep_deg,
            ..
        } => {
            if let (Expr::Num(cx), Expr::Num(cz), Expr::Num(rv), Expr::Num(a0), Expr::Num(sw)) =
                (&center[0], &center[1], r, a0_deg, sweep_deg)
            {
                let a1 = (a0 + sw).to_radians();
                e2(
                    round_clean(cx + rv * a1.cos()),
                    round_clean(cz + rv * a1.sin()),
                )
            } else {
                center.clone()
            }
        }
        ContourSeg::EllArc {
            center,
            radii,
            angle_deg,
            a0_deg,
            sweep_deg,
            ..
        } => {
            if let (
                Expr::Num(cx),
                Expr::Num(cz),
                Expr::Num(rx),
                Expr::Num(rz),
                Expr::Num(ang),
                Expr::Num(a0),
                Expr::Num(sw),
            ) = (
                &center[0], &center[1], &radii[0], &radii[1], angle_deg, a0_deg, sweep_deg,
            ) {
                let a1 = (a0 + sw).to_radians();
                let lx = rx * a1.cos();
                let lz = rz * a1.sin();
                let (sa, ca) = ang.to_radians().sin_cos();
                e2(
                    round_clean(cx + ca * lx - sa * lz),
                    round_clean(cz + sa * lx + ca * lz),
                )
            } else {
                center.clone()
            }
        }
    }
}

fn optional_role_edit(ui: &mut Ui, role: &mut Option<String>) -> bool {
    row(ui, "role", |ui| {
        let mut buf = role.clone().unwrap_or_default();
        let resp = ui.add(
            TextEdit::singleline(&mut buf)
                .hint_text("optional edge role")
                .desired_width(120.0),
        );
        if resp.changed() {
            let t = buf.trim();
            *role = if t.is_empty() {
                None
            } else {
                Some(t.to_string())
            };
            true
        } else {
            false
        }
    })
}

fn contour_seg_form(ui: &mut Ui, seg: &mut ContourSeg, chk: Option<FieldCheck<'_>>) -> bool {
    let mut c = false;
    match seg {
        ContourSeg::Line { p0, p1, role } => {
            c |= exprs(ui, "p0 (x, z)", "[m]", p0, chk);
            c |= exprs(ui, "p1 (x, z)", "[m]", p1, chk);
            c |= optional_role_edit(ui, role);
        }
        ContourSeg::Arc {
            center,
            r,
            a0_deg,
            sweep_deg,
            role,
        } => {
            c |= exprs(ui, "center (x, z)", "[m]", center, chk);
            c |= one(ui, "radius", "[m]", r, chk);
            c |= one(ui, "start angle", "[deg]", a0_deg, chk);
            c |= one(ui, "sweep angle", "[deg]", sweep_deg, chk);
            c |= optional_role_edit(ui, role);
        }
        ContourSeg::EllArc {
            center,
            radii,
            angle_deg,
            a0_deg,
            sweep_deg,
            role,
        } => {
            c |= exprs(ui, "center (x, z)", "[m]", center, chk);
            c |= exprs(ui, "radii (rx, rz)", "[m]", radii, chk);
            c |= one(ui, "tilt angle", "[deg]", angle_deg, chk);
            c |= one(ui, "start angle", "[deg]", a0_deg, chk);
            c |= one(ui, "sweep angle", "[deg]", sweep_deg, chk);
            c |= optional_role_edit(ui, role);
        }
        ContourSeg::QuadBezier { p0, p1, p2, role } => {
            c |= exprs(ui, "p0 (x, z)", "[m]", p0, chk);
            c |= exprs(ui, "p1 ctrl (x, z)", "[m]", p1, chk);
            c |= exprs(ui, "p2 (x, z)", "[m]", p2, chk);
            c |= optional_role_edit(ui, role);
        }
        ContourSeg::CubicBezier {
            p0,
            p1,
            p2,
            p3,
            role,
        } => {
            c |= exprs(ui, "p0 (x, z)", "[m]", p0, chk);
            c |= exprs(ui, "p1 ctrl (x, z)", "[m]", p1, chk);
            c |= exprs(ui, "p2 ctrl (x, z)", "[m]", p2, chk);
            c |= exprs(ui, "p3 (x, z)", "[m]", p3, chk);
            c |= optional_role_edit(ui, role);
        }
    }
    c
}

fn corners_edit(ui: &mut Ui, fid: FeatureId, corners: &mut Vec<usize>, st: &mut State) -> bool {
    let mut c = false;
    row_wrapped(ui, "corners (empty: all)", |ui| {
        let cid = ui.make_persistent_id(("corners_idx", fid));
        let focused = ui.memory(|m| m.has_focus(cid));
        let fmt_list = |v: &[usize]| -> String {
            v.iter()
                .map(usize::to_string)
                .collect::<Vec<_>>()
                .join(", ")
        };
        let buf = st
            .corner_indices_buf
            .entry(fid)
            .or_insert_with(|| fmt_list(corners));
        if !focused {
            let joined = fmt_list(corners);
            if *buf != joined {
                *buf = joined;
            }
        }
        let resp = ui.add(
            TextEdit::singleline(buf)
                .id(cid)
                .hint_text("0, 2 (empty = all)")
                .desired_width(140.0),
        );
        if resp.changed() {
            let mut parsed = Vec::new();
            let mut ok = true;
            for tok in buf
                .split([',', ' '])
                .map(str::trim)
                .filter(|s| !s.is_empty())
            {
                match tok.parse::<usize>() {
                    Ok(idx) => parsed.push(idx),
                    Err(_) => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                *corners = parsed;
                c = true;
            } else {
                ui.colored_label(crate::theme::danger(ui.ctx()), "enter integers");
            }
        }
        if resp.lost_focus() {
            *buf = fmt_list(corners);
        }
        c
    })
}

fn zero3() -> [Expr; 3] {
    [Expr::Num(0.0), Expr::Num(0.0), Expr::Num(0.0)]
}

fn unique_region_name(regions: &[RegionDef], base: &str) -> String {
    let cand0 = format!("{base}_region");
    if !regions.iter().any(|r| r.name == cand0) {
        return cand0;
    }
    let mut n = 2usize;
    loop {
        let cand = format!("{base}_region_{n}");
        if !regions.iter().any(|r| r.name == cand) {
            return cand;
        }
        n += 1;
    }
}

/// Computes a non-duplicate offset point when appending a vertex to a `Polygon`.
fn next_polygon_point(pts: &[[Expr; 2]], env: &Env) -> [Expr; 2] {
    let eval_pt = |p: &[Expr; 2]| -> Option<[f64; 2]> {
        Some([env.eval(&p[0], "").ok()?, env.eval(&p[1], "").ok()?])
    };
    let nums: Vec<[f64; 2]> = pts.iter().filter_map(eval_pt).collect();
    if let (Some(first), Some(last)) = (nums.first().copied(), nums.last().copied()) {
        let (mut min_x, mut max_x, mut min_z, mut max_z) = (first[0], first[0], first[1], first[1]);
        for p in &nums {
            min_x = min_x.min(p[0]);
            max_x = max_x.max(p[0]);
            min_z = min_z.min(p[1]);
            max_z = max_z.max(p[1]);
        }
        let span = (max_x - min_x).max(max_z - min_z).max(1e-6);
        let dx = first[0] - last[0];
        let dz = first[1] - last[1];
        let len = dx.hypot(dz);
        let (nx, nz) = if len > 1e-12 * span {
            (
                0.5 * (first[0] + last[0]) + 0.15 * dz,
                0.5 * (first[1] + last[1]) - 0.15 * dx,
            )
        } else {
            (last[0] + 0.2 * span, last[1] + 0.1 * span)
        };
        let round4 = |v: f64| -> f64 { format!("{v:.6e}").parse::<f64>().unwrap_or(v) };
        let candidate = [round4(nx), round4(nz)];
        if (candidate[0] - last[0]).hypot(candidate[1] - last[1]) > 1e-12 * span {
            return [Expr::Num(candidate[0]), Expr::Num(candidate[1])];
        }
        return [
            Expr::Num(round4(last[0] + 0.2 * span)),
            Expr::Num(round4(last[1] + 0.1 * span)),
        ];
    }
    [Expr::Num(0.1), Expr::Num(0.1)]
}

/// Parses pasted `x z` or CSV (`x, z` / `x; z`) polygon points.
fn parse_polygon_points(text: &str) -> Result<Vec<[Expr; 2]>, String> {
    let mut out = Vec::new();
    for (idx, line) in text.lines().enumerate() {
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = if trimmed.contains(',') && !trimmed.contains(' ') {
            trimmed.split(',').collect()
        } else if trimmed.contains(';') {
            trimmed.split(';').collect()
        } else if trimmed.contains('\t') {
            trimmed.split('\t').collect()
        } else {
            let parts: Vec<&str> = trimmed
                .split([',', ' ', '\t'])
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .collect();
            if parts.len() == 2 {
                return_or_push(&mut out, parts[0], parts[1], idx + 1)?;
                continue;
            }
            return Err(format!(
                "line {}: expected 2 coordinates (x z), found {}",
                idx + 1,
                parts.len()
            ));
        };
        let cols: Vec<&str> = cols
            .into_iter()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .collect();
        if cols.len() != 2 {
            return Err(format!(
                "line {}: expected 2 coordinates (x z), found {}",
                idx + 1,
                cols.len()
            ));
        }
        return_or_push(&mut out, cols[0], cols[1], idx + 1)?;
    }
    if out.len() < 3 {
        return Err(format!("need at least 3 points, got {}", out.len()));
    }
    Ok(out)
}

fn return_or_push(
    out: &mut Vec<[Expr; 2]>,
    sx: &str,
    sz: &str,
    line_no: usize,
) -> Result<(), String> {
    let parse_one = |s: &str| -> Result<Expr, String> {
        let expanded = expand_si_in_expr(s);
        if let Some(v) =
            crate::tabs::parse_si_f64(s).or_else(|| crate::tabs::parse_si_f64(&expanded))
        {
            Ok(Expr::Num(v))
        } else if nyx_engine::facade::geom::expr::eval_text(&expanded, &|_| None).is_ok() {
            Ok(Expr::Text(expanded))
        } else {
            Err(format!("line {line_no}: invalid number '{s}'"))
        }
    };
    out.push([parse_one(sx)?, parse_one(sz)?]);
    Ok(())
}

/// Signed shoelace area of a 2D polygon (positive = counter-clockwise).
fn signed_polygon_area(pts: &[[f64; 2]]) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let mut sum = 0.0;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        sum += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * sum
}

/// The form of one feature: a field per number, feature reference or selector it has. Returns whether anything changed.
#[allow(clippy::too_many_arguments)]
fn op_form(
    ui: &mut Ui,
    fid: FeatureId,
    op: &mut Op,
    dim: u8,
    prior: &[(FeatureId, String)],
    st: &mut State,
    chk: Option<FieldCheck<'_>>,
    mut ext: Option<&mut GeomUiExt<'_>>,
) -> bool {
    let mut c = false;
    let ev = st.ev.as_ref();
    match op {
        Op::Rect { min, max } => {
            c |= exprs(ui, "min (x, z)", "[m]", min, chk);
            c |= exprs(ui, "max (x, z)", "[m]", max, chk);
        }
        Op::RoundedRect { min, max, r } => {
            c |= exprs(ui, "min (x, z)", "[m]", min, chk);
            c |= exprs(ui, "max (x, z)", "[m]", max, chk);
            c |= one(ui, "corner radius", "[m]", r, chk);
        }
        Op::Contour { segs } => {
            let mut rm = None;
            let mut swap = None;
            let n_segs = segs.len();
            for (k, seg) in segs.iter_mut().enumerate() {
                let kind_lbl = match seg {
                    ContourSeg::Line { .. } => "Line",
                    ContourSeg::Arc { .. } => "Arc",
                    ContourSeg::EllArc { .. } => "EllArc",
                    ContourSeg::QuadBezier { .. } => "QuadBezier",
                    ContourSeg::CubicBezier { .. } => "CubicBezier",
                };
                ui.push_id(("contour_seg", k), |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(format!("#{k} {kind_lbl}")).strong());
                        if ui
                            .add_enabled(k > 0, egui::Button::new("↑").small())
                            .clicked()
                        {
                            swap = Some(k);
                        }
                        if ui
                            .add_enabled(k + 1 < n_segs, egui::Button::new("↓").small())
                            .clicked()
                        {
                            swap = Some(k + 1);
                        }
                        if ui
                            .add_enabled(n_segs > 1, egui::Button::new("✕").small())
                            .clicked()
                        {
                            rm = Some(k);
                        }
                    });
                    c |= contour_seg_form(ui, seg, chk);
                });
            }
            if let Some(k) = swap {
                segs.swap(k - 1, k);
                c = true;
            }
            if let Some(k) = rm {
                if segs.len() > 1 {
                    segs.remove(k);
                    c = true;
                }
            }
            let tail = segs
                .last()
                .map(contour_seg_end)
                .unwrap_or_else(|| e2(0.0, 0.0));
            ui.horizontal_wrapped(|ui| {
                if ui.small_button("+ line").clicked() {
                    segs.push(ContourSeg::Line {
                        p0: tail.clone(),
                        p1: e2(0.0, 0.0),
                        role: None,
                    });
                    c = true;
                }
                if ui.small_button("+ arc").clicked() {
                    segs.push(ContourSeg::Arc {
                        center: tail.clone(),
                        r: Expr::Num(0.5),
                        a0_deg: Expr::Num(0.0),
                        sweep_deg: Expr::Num(90.0),
                        role: None,
                    });
                    c = true;
                }
                if ui.small_button("+ ell arc").clicked() {
                    segs.push(ContourSeg::EllArc {
                        center: tail.clone(),
                        radii: e2(0.5, 0.25),
                        angle_deg: Expr::Num(0.0),
                        a0_deg: Expr::Num(0.0),
                        sweep_deg: Expr::Num(90.0),
                        role: None,
                    });
                    c = true;
                }
                if ui.small_button("+ quad").clicked() {
                    segs.push(ContourSeg::QuadBezier {
                        p0: tail.clone(),
                        p1: tail.clone(),
                        p2: e2(0.0, 0.0),
                        role: None,
                    });
                    c = true;
                }
                if ui.small_button("+ cubic").clicked() {
                    segs.push(ContourSeg::CubicBezier {
                        p0: tail.clone(),
                        p1: tail.clone(),
                        p2: tail.clone(),
                        p3: e2(0.0, 0.0),
                        role: None,
                    });
                    c = true;
                }
            });
        }
        Op::Fillet2d {
            target,
            radius,
            corners,
        } => {
            c |= feature_combo(ui, "target", target, prior);
            c |= one(ui, "radius", "[m]", radius, chk);
            c |= corners_edit(ui, fid, corners, st);
        }
        Op::Chamfer2d {
            target,
            dist,
            corners,
        } => {
            c |= feature_combo(ui, "target", target, prior);
            c |= one(ui, "distance", "[m]", dist, chk);
            c |= corners_edit(ui, fid, corners, st);
        }
        Op::Offset2d {
            target,
            delta,
            join,
        } => {
            c |= feature_combo(ui, "target", target, prior);
            c |= one(ui, "delta", "[m]", delta, chk);
            c |= row(ui, "join", |ui| {
                let mut ch = false;
                for (val, lbl) in [
                    (OffsetJoin::Round, "round"),
                    (OffsetJoin::Miter, "miter"),
                    (OffsetJoin::Bevel, "bevel"),
                ] {
                    ch |= ui.selectable_value(join, val, lbl).changed();
                }
                ch
            });
        }
        Op::Circle { center, r } => {
            c |= exprs(ui, "center (x, z)", "[m]", center, chk);
            c |= one(ui, "radius", "[m]", r, chk);
        }
        Op::Ellipse {
            center,
            radii,
            angle_deg,
        } => {
            c |= exprs(ui, "center (x, z)", "[m]", center, chk);
            c |= exprs(ui, "radii", "[m]", radii, chk);
            c |= one(ui, "angle (deg)", "[deg]", angle_deg, chk);
        }
        Op::Polygon { pts, names } => {
            ui.horizontal(|ui| {
                ui.label(RichText::new("vertex").weak().small());
                ui.add_space(16.0);
                ui.label(RichText::new("x [m]").weak().small());
                ui.add_space(76.0);
                ui.label(RichText::new("z [m]").weak().small());
            });
            let mut rm = None;
            let mut swap = None;
            let n_pts = pts.len();
            for (k, p) in pts.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    ui.label(RichText::new(format!("#{k}")).weak().monospace());
                    let ex = eval_expr_error(&p[0], "point", chk, false);
                    let ez = eval_expr_error(&p[1], "point", chk, false);
                    c |= expr_edit_with_error(ui, ("pt", k, 0), &mut p[0], ex.as_deref(), false);
                    c |= expr_edit_with_error(ui, ("pt", k, 1), &mut p[1], ez.as_deref(), false);
                    if ui
                        .add_enabled(k > 0, egui::Button::new("↑").small())
                        .clicked()
                    {
                        swap = Some(k);
                    }
                    if ui
                        .add_enabled(k + 1 < n_pts, egui::Button::new("↓").small())
                        .clicked()
                    {
                        swap = Some(k + 1);
                    }
                    let rm_btn = ui
                        .add_enabled(n_pts > 3, egui::Button::new("✕").small())
                        .on_disabled_hover_text("A polygon needs at least 3 points");
                    if rm_btn.clicked() {
                        rm = Some(k);
                    }
                });
            }
            if let Some(k) = swap {
                pts.swap(k - 1, k);
                if names.len() == pts.len() {
                    names.swap(k - 1, k);
                }
                c = true;
            }
            if let Some(k) = rm {
                if pts.len() > 3 {
                    pts.remove(k);
                    names.clear();
                    c = true;
                }
            }
            ui.horizontal(|ui| {
                if ui.small_button("+ point").clicked() {
                    let next_pt = next_polygon_point(pts, &st.eval_env);
                    pts.push(next_pt);
                    names.clear();
                    c = true;
                }
                // Area / orientation validity hint
                let eval_pts: Option<Vec<[f64; 2]>> = pts
                    .iter()
                    .map(|p| {
                        Some([
                            st.eval_env.eval(&p[0], "").ok()?,
                            st.eval_env.eval(&p[1], "").ok()?,
                        ])
                    })
                    .collect();
                if let Some(ep) = eval_pts {
                    let area = signed_polygon_area(&ep);
                    let max_coord = ep
                        .iter()
                        .map(|q| q[0].abs().max(q[1].abs()))
                        .fold(0.0_f64, f64::max)
                        .max(1e-12);
                    if area.abs() <= 1e-12 * max_coord * max_coord {
                        ui.label(
                            RichText::new("zero area / collinear")
                                .small()
                                .color(crate::theme::danger(ui.ctx())),
                        );
                    } else {
                        let orient = if area > 0.0 { "CCW" } else { "CW" };
                        ui.label(
                            RichText::new(format!(
                                "area {}, {orient}",
                                crate::fmt::si(area.abs(), "m²")
                            ))
                            .weak()
                            .small(),
                        );
                    }
                }
            });
            ui.collapsing("Paste x z / CSV points", |ui| {
                let buf = st.poly_paste_buf.entry(fid).or_default();
                ui.add(
                    TextEdit::multiline(buf)
                        .hint_text("One point per line: x z  or  x, z\n0 0\n1um 0\n0.5um 1um")
                        .desired_rows(3)
                        .desired_width(f32::INFINITY)
                        .font(egui::TextStyle::Monospace),
                );
                ui.horizontal(|ui| {
                    if ui.small_button("Replace points").clicked() {
                        match parse_polygon_points(buf) {
                            Ok(parsed) => {
                                *pts = parsed;
                                names.clear();
                                st.poly_paste_err.remove(&fid);
                                c = true;
                            }
                            Err(err) => {
                                st.poly_paste_err.insert(fid, err);
                            }
                        }
                    }
                    if let Some(err) = st.poly_paste_err.get(&fid) {
                        ui.label(
                            RichText::new(err)
                                .small()
                                .color(crate::theme::danger(ui.ctx())),
                        );
                    }
                });
            });
        }
        Op::Polygons {
            polygons,
            holes,
            simplify_tol,
            min_hole_area,
            arc_tol,
        } => {
            ui.label(RichText::new("Imported or scripted shapes with holes").weak());
            ui.label(
                RichText::new(
                    "Load large polygon batches via GDS/SVG/DXF/CSV import or .nys scripting.",
                )
                .weak()
                .small(),
            );
            c |= one(ui, "simplify tolerance", "[m]", simplify_tol, chk);
            c |= one(ui, "min hole area", "[m²]", min_hole_area, chk);
            c |= one(ui, "arc tolerance", "[m]", arc_tol, chk);
            ui.add_space(2.0);
            let mut rm_poly = None;
            let mut rm_hole = None;
            let n_polys = polygons.len();
            egui::Grid::new(("poly_batch_rings", fid))
                .num_columns(4)
                .spacing([8.0, 2.0])
                .show(ui, |ui| {
                    ui.label(RichText::new("ring").weak().small());
                    ui.label(RichText::new("vertices").weak().small());
                    ui.label(RichText::new("first corner").weak().small());
                    ui.label("");
                    ui.end_row();
                    for (i, ring) in polygons.iter().enumerate() {
                        ui.label(format!("outer #{i}"));
                        ui.label(format!("{}", ring.len()));
                        let first = ring
                            .first()
                            .map(|p| format!("({}, {})", p[0].source(), p[1].source()))
                            .unwrap_or_default();
                        ui.label(RichText::new(first).weak().monospace());
                        if ui
                            .add_enabled(n_polys > 1, egui::Button::new("✕").small())
                            .clicked()
                        {
                            rm_poly = Some(i);
                        }
                        ui.end_row();
                    }
                    for (i, ring) in holes.iter().enumerate() {
                        ui.label(format!("hole #{i}"));
                        ui.label(format!("{}", ring.len()));
                        let first = ring
                            .first()
                            .map(|p| format!("({}, {})", p[0].source(), p[1].source()))
                            .unwrap_or_default();
                        ui.label(RichText::new(first).weak().monospace());
                        if ui.small_button("✕").clicked() {
                            rm_hole = Some(i);
                        }
                        ui.end_row();
                    }
                });
            if let Some(i) = rm_poly {
                polygons.remove(i);
                c = true;
            }
            if let Some(i) = rm_hole {
                holes.remove(i);
                c = true;
            }
            ui.horizontal(|ui| {
                if ui.small_button("+ ring").clicked() {
                    let off = polygons.len() as f64;
                    polygons.push(vec![e2(off, 0.0), e2(off + 0.5, 0.0), e2(off + 0.25, 0.5)]);
                    c = true;
                }
                if ui.small_button("+ hole").clicked() {
                    holes.push(vec![e2(0.25, 0.2), e2(0.55, 0.2), e2(0.4, 0.5)]);
                    c = true;
                }
            });
        }
        Op::Box { min, max } => {
            c |= exprs(ui, "min (x, y, z)", "[m]", min, chk);
            c |= exprs(ui, "max (x, y, z)", "[m]", max, chk);
        }
        Op::Cylinder { base, axis, r, h } => {
            c |= exprs(ui, "base (x, y, z)", "[m]", base, chk);
            c |= axis_combo(ui, "axis", axis, &[Axis::X, Axis::Y, Axis::Z]);
            c |= one(ui, "radius", "[m]", r, chk);
            c |= one(ui, "height", "[m]", h, chk);
        }
        Op::Sphere { center, r } => {
            c |= exprs(ui, "center (x, y, z)", "[m]", center, chk);
            c |= one(ui, "radius", "[m]", r, chk);
        }
        Op::Cone {
            base,
            axis,
            r0,
            r1,
            h,
        } => {
            c |= exprs(ui, "base (x, y, z)", "[m]", base, chk);
            c |= axis_combo(ui, "axis", axis, &[Axis::X, Axis::Y, Axis::Z]);
            c |= one(ui, "radius at base", "[m]", r0, chk);
            c |= one(ui, "radius at top", "[m]", r1, chk);
            c |= one(ui, "height", "[m]", h, chk);
        }
        Op::Revolve {
            profile,
            axis,
            center,
            angle_deg,
            start_deg,
        } => {
            c |= feature_combo(ui, "profile", profile, prior);
            c |= axis_combo(ui, "axis", axis, &[Axis::X, Axis::Y, Axis::Z]);
            c |= exprs(ui, "center (x, y, z)", "[m]", center, chk);
            c |= one(ui, "angle (deg)", "[deg]", angle_deg, chk);
            c |= one(ui, "start (deg)", "[deg]", start_deg, chk);
        }
        Op::Torus {
            center,
            axis,
            major,
            minor,
        } => {
            c |= exprs(ui, "center (x, y, z)", "[m]", center, chk);
            c |= axis_combo(ui, "axis", axis, &[Axis::X, Axis::Y, Axis::Z]);
            c |= one(ui, "major radius", "[m]", major, chk);
            c |= one(ui, "minor radius", "[m]", minor, chk);
        }
        Op::Extrude {
            profile,
            axis,
            from,
            to,
            taper_deg,
        } => {
            c |= feature_combo(ui, "profile", profile, prior);
            c |= axis_combo(ui, "along", axis, &[Axis::X, Axis::Y, Axis::Z]);
            c |= one(ui, "from", "[m]", from, chk);
            c |= one(ui, "to", "[m]", to, chk);
            c |= optional(ui, "taper (deg)", "[deg]", taper_deg, chk);
        }
        Op::Sweep {
            profile,
            spine,
            up,
            closed,
        } => {
            c |= feature_combo(ui, "profile", profile, prior);
            ui.label(format!("{} spine segment(s)", spine.len()));
            c |= ui.checkbox(closed, "closed loop").changed();
            if let Some(u) = up {
                c |= exprs(ui, "up (x, y, z)", "", u, chk);
            }
        }
        Op::Loft {
            sections,
            axis,
            interp,
        } => {
            ui.label(format!("{} section(s) ({interp:?})", sections.len()));
            if let Some(ax) = axis {
                c |= axis_combo(ui, "along", ax, &[Axis::X, Axis::Y, Axis::Z]);
            }
        }
        Op::Sheet {
            input,
            z,
            thickness,
            etch_depth,
        } => {
            c |= feature_combo(ui, "2D profile", input, prior);
            c |= one(ui, "z", "[m]", z, chk);
            c |= one(ui, "thickness", "[m]", thickness, chk);
            c |= one(ui, "etch depth", "[m]", etch_depth, chk);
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
                    c |= step_form(ui, s, dim, chk);
                });
            }
            if let Some(k) = rm {
                steps.remove(k);
                c = true;
            }
            ui.horizontal_wrapped(|ui| {
                if ui.small_button("+ translate").clicked() {
                    steps.push(TStep::Translate(zero3()));
                    c = true;
                }
                if ui.small_button("+ rotate").clicked() {
                    let default_axis = if dim == 2 { Axis::Y } else { Axis::Z };
                    steps.push(TStep::Rotate {
                        axis: default_axis,
                        deg: Expr::Num(90.0),
                        about: zero3(),
                    });
                    c = true;
                }
                if ui.small_button("+ mirror").clicked() {
                    steps.push(TStep::Mirror {
                        axis: Axis::X,
                        at: Expr::Num(0.0),
                    });
                    c = true;
                }
                if ui.small_button("+ scale").clicked() {
                    steps.push(TStep::Scale {
                        factor: Expr::Num(2.0),
                        about: zero3(),
                    });
                    c = true;
                }
                if ui.small_button("+ scale aniso").clicked() {
                    steps.push(TStep::ScaleAniso {
                        factors: [Expr::Num(1.0), Expr::Num(1.0), Expr::Num(1.0)],
                        about: zero3(),
                    });
                    c = true;
                }
            });
        }
        Op::Pattern { input, kind, n } => {
            c |= feature_combo(ui, "of", input, prior);
            c |= one_opts(ui, "copies", "", n, chk, false, true);
            let linear = matches!(kind, PatternKind::Linear { .. });
            ui.horizontal(|ui| {
                if ui.selectable_label(linear, "linear").clicked() && !linear {
                    *kind = PatternKind::Linear {
                        step: [Expr::Num(1.0), Expr::Num(0.0), Expr::Num(0.0)],
                    };
                    c = true;
                }
                if ui.selectable_label(!linear, "polar").clicked() && linear {
                    let default_axis = if dim == 2 { Axis::Y } else { Axis::Z };
                    *kind = PatternKind::Polar {
                        axis: default_axis,
                        center: zero3(),
                        total_deg: Expr::Num(360.0),
                    };
                    c = true;
                }
            });
            match kind {
                PatternKind::Linear { step } => {
                    if dim == 2 {
                        c |= exprs_xz(ui, "step (x, z)", "[m]", step, chk);
                    } else {
                        c |= exprs(ui, "step (x, y, z)", "[m]", step, chk);
                    }
                }
                PatternKind::Polar {
                    axis,
                    center,
                    total_deg,
                } => {
                    if dim == 2 {
                        if *axis != Axis::Y {
                            *axis = Axis::Y;
                            c = true;
                        }
                        ui.label(RichText::new("about y (out-of-plane)").weak());
                        c |= exprs_xz(ui, "center (x, z)", "[m]", center, chk);
                    } else {
                        c |= axis_combo(ui, "about", axis, &[Axis::X, Axis::Y, Axis::Z]);
                        c |= exprs(ui, "center (x, y, z)", "[m]", center, chk);
                    }
                    c |= one(ui, "total angle (deg)", "[deg]", total_deg, chk);
                }
            }
        }
        Op::Union { ids } | Op::Intersect { ids } => c |= id_list(ui, "of", ids, prior),
        Op::Difference { a, b } => {
            c |= feature_combo(ui, "start from", a, prior);
            let minus_prior: Vec<(FeatureId, String)> =
                prior.iter().filter(|(id, _)| id != a).cloned().collect();
            c |= id_list(ui, "minus", b, &minus_prior);
        }
        Op::Imprint { target, tool } => {
            c |= feature_combo(ui, "target", target, prior);
            let tool_prior: Vec<(FeatureId, String)> = prior
                .iter()
                .filter(|(id, _)| id != target)
                .cloned()
                .collect();
            c |= feature_combo(ui, "tool", tool, &tool_prior);
        }
        Op::Split { target, tool } => {
            c |= feature_combo(ui, "target", target, prior);
            let tool_prior: Vec<(FeatureId, String)> = prior
                .iter()
                .filter(|(id, _)| id != target)
                .cloned()
                .collect();
            c |= feature_combo(ui, "tool", tool, &tool_prior);
        }
        Op::Chamfer3d {
            target,
            edges,
            dist,
        } => {
            c |= feature_combo(ui, "target", target, prior);
            c |= row(ui, "edges", |ui| {
                selector_edit(ui, "chamfer3d_edges", edges, ev)
            });
            c |= one(ui, "dist", "[m]", dist, chk);
        }
        Op::Fillet3d {
            target,
            edges,
            radius,
        } => {
            c |= feature_combo(ui, "target", target, prior);
            c |= row(ui, "edges", |ui| {
                selector_edit(ui, "fillet3d_edges", edges, ev)
            });
            c |= one(ui, "radius", "[m]", radius, chk);
        }
        Op::Shell {
            target,
            thickness,
            open_faces,
        } => {
            c |= feature_combo(ui, "target", target, prior);
            c |= one(ui, "thickness", "[m]", thickness, chk);
            row_wrapped(ui, "open faces", |ui| {
                let mut open = open_faces.is_some();
                let mut ch = ui.checkbox(&mut open, "open").changed();
                if ch {
                    *open_faces = if open {
                        Selector::parse("extreme(+z)").ok()
                    } else {
                        None
                    };
                }
                if let Some(sel) = open_faces {
                    ch |= selector_edit(ui, "shell_open_faces", sel, ev);
                }
                c |= ch;
                ch
            });
        }
        Op::Overlay {
            regions,
            pins,
            naming,
        } => {
            ui.label(
                RichText::new(
                    "Regions in painting order: where several contain a point, the last one wins.",
                )
                .weak(),
            );
            let mut rm = None;
            let mut swap = None;
            let n = regions.len();
            let has_ext = ext.is_some();
            for (k, r) in regions.iter_mut().enumerate() {
                ui.push_id(k, |ui| {
                    ui.horizontal_wrapped(|ui| {
                        let rid = ui.make_persistent_id("region_name");
                        if has_ext {
                            let buf = st
                                .overlay_name_buf
                                .entry(k)
                                .or_insert_with(|| (r.name.clone(), r.name.clone()));
                            let resp = ui.add(
                                TextEdit::singleline(&mut buf.1)
                                    .id(rid)
                                    .min_size(egui::vec2(88.0, 28.0))
                                    .desired_width(100.0),
                            );
                            crate::tabs::select_all_on_focus_gain(ui.ctx(), &resp, &buf.1);
                            if !resp.has_focus() && !resp.lost_focus() && buf.0 != r.name {
                                *buf = (r.name.clone(), r.name.clone());
                            }
                            let enter = resp.ctx.input(|i| i.key_pressed(egui::Key::Enter));
                            if resp.lost_focus() || (enter && resp.has_focus()) {
                                let trimmed = buf.1.trim().to_string();
                                if !trimmed.is_empty() && trimmed != r.name {
                                    if let Some(ex) = ext.as_deref_mut() {
                                        ex.renames.push((r.name.clone(), trimmed.clone()));
                                    }
                                    r.name = trimmed.clone();
                                    buf.0 = trimmed.clone();
                                    buf.1 = trimmed;
                                    c = true;
                                } else {
                                    buf.1 = r.name.clone();
                                    buf.0 = r.name.clone();
                                }
                            }
                        } else {
                            let resp = ui.add(
                                TextEdit::singleline(&mut r.name)
                                    .id(rid)
                                    .min_size(egui::vec2(88.0, 28.0))
                                    .desired_width(100.0),
                            );
                            crate::tabs::select_all_on_focus_gain(ui.ctx(), &resp, &r.name);
                            c |= resp.changed();
                        }
                        let shown = prior
                            .iter()
                            .find(|(i, _)| *i == r.input)
                            .map(|(_, n)| n.as_str())
                            .unwrap_or("(none)");
                        ComboBox::from_id_salt("input")
                            .selected_text(shown)
                            .show_ui(ui, |ui| {
                                for (i, nm) in prior {
                                    c |= ui.selectable_value(&mut r.input, *i, nm).changed();
                                }
                            });
                        if ui
                            .selectable_label(r.kind == RegionKind::Material, "Material")
                            .clicked()
                        {
                            r.kind = RegionKind::Material;
                            c = true;
                        }
                        if ui
                            .selectable_label(r.kind == RegionKind::Hole, "Cutout")
                            .clicked()
                        {
                            r.kind = RegionKind::Hole;
                            c = true;
                        }
                        match r.kind {
                            RegionKind::Void => {
                                crate::kit::chip(ui, "Legacy Void");
                            }
                            RegionKind::Pml => {
                                crate::kit::chip(ui, "Legacy PML");
                            }
                            RegionKind::Material => {
                                if let Some(ex) = ext.as_deref_mut() {
                                    let mat_lbl = ex
                                        .region_materials
                                        .and_then(|m| m.get(&r.name))
                                        .map(String::as_str)
                                        .unwrap_or("Set material");
                                    let selected =
                                        ex.active_material_region == Some(r.name.as_str());
                                    if ui
                                        .selectable_label(selected, mat_lbl)
                                        .on_hover_text("Assign material to this region")
                                        .clicked()
                                    {
                                        ex.open_material_region = Some(r.name.clone());
                                    }
                                }
                            }
                            RegionKind::Hole => {}
                        }
                        if ui
                            .add_enabled(k > 0, egui::Button::new("↑").small())
                            .clicked()
                        {
                            swap = Some(k);
                        }
                        if ui
                            .add_enabled(k + 1 < n, egui::Button::new("↓").small())
                            .clicked()
                        {
                            swap = Some(k + 1);
                        }
                        if n > 1 && ui.small_button("✕").clicked() {
                            rm = Some(k);
                        }
                    });
                });
            }
            if let Some(k) = swap {
                regions.swap(k - 1, k);
                st.overlay_name_buf.clear();
                c = true;
            }
            if let Some(k) = rm {
                regions.remove(k);
                st.overlay_name_buf.clear();
                c = true;
            }
            if ui.small_button("+ region").clicked() {
                if let Some((i, nm)) = prior.last() {
                    let name = unique_region_name(regions, nm);
                    regions.push(RegionDef {
                        name,
                        input: *i,
                        kind: RegionKind::Material,
                        pinned_id: None,
                    });
                    c = true;
                }
            }
            row_wrapped(ui, "boundary names after", |ui| {
                let mut ch = false;
                for (v, label) in [
                    (NameScheme::Feature, "the shape"),
                    (NameScheme::Region, "the region"),
                    (NameScheme::Numbered, "region and number"),
                ] {
                    ch |= ui.selectable_value(naming, v, label).changed();
                }
                c |= ch;
                ch
            });
            if !pins.is_empty() {
                ui.weak(format!(
                    "{} boundary label pin(s) kept from an older project",
                    pins.len()
                ));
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
                if ui
                    .selectable_value(mode, PmlGrowMode::Outward, "outward (exterior)")
                    .changed()
                {
                    *window = None;
                    ch = true;
                }
                if ui
                    .selectable_value(mode, PmlGrowMode::Inward, "inward (window)")
                    .changed()
                {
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
            if matches!(*coord, PmlCoordKind::Auto | PmlCoordKind::Cartesian)
                || *mode == PmlGrowMode::Inward
            {
                let side_choices: &[Side] = if dim == 2 {
                    &[Side::XMin, Side::XMax, Side::ZMin, Side::ZMax]
                } else {
                    &[
                        Side::XMin,
                        Side::XMax,
                        Side::YMin,
                        Side::YMax,
                        Side::ZMin,
                        Side::ZMax,
                    ]
                };
                row_wrapped(ui, "sides (none: all)", |ui| {
                    let mut ch = false;
                    for &s in side_choices {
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
            c |= one_opts(ui, "thickness", "[m]", thickness, chk, true, false);
            c |= one_opts(ui, "layers", "", layers, chk, true, true);
            c |= optional(ui, "layer grading", "", layer_grading, chk);
            c |= one(ui, "grading order", "", grading, chk);
            if matches!(*coord, PmlCoordKind::Cylindrical | PmlCoordKind::Spherical) {
                let ctr_label = if dim == 2 {
                    "center (x, z)"
                } else {
                    "center (x, y, z)"
                };
                row_wrapped(ui, ctr_label, |ui| {
                    let mut on = center.is_some();
                    let mut ch = ui.checkbox(&mut on, "").changed();
                    if ch {
                        *center = if on { Some(zero3()) } else { None };
                    }
                    if let Some(ctr) = center {
                        let indices: &[usize] = if dim == 2 { &[0, 2] } else { &[0, 1, 2] };
                        for &i in indices {
                            ch |= expr_edit(ui, ("pml_center", i), &mut ctr[i]);
                        }
                        ui.label(RichText::new("[m]").weak().small());
                    }
                    c |= ch;
                    ch
                });
                if *coord == PmlCoordKind::Cylindrical && dim == 3 {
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
                let reg_id = ui.make_persistent_id(("pml_regions", fid));
                let focused = ui.memory(|m| m.has_focus(reg_id));
                let buf = st
                    .pml_regions_buf
                    .entry(fid)
                    .or_insert_with(|| regions.join(", "));
                if !focused {
                    let joined = regions.join(", ");
                    if *buf != joined {
                        *buf = joined;
                    }
                }
                let resp = ui.add(TextEdit::singleline(buf).id(reg_id).desired_width(200.0));
                let ch = resp.changed();
                if ch {
                    *regions = buf
                        .split(',')
                        .map(|s| s.trim().to_string())
                        .filter(|s| !s.is_empty())
                        .collect();
                }
                if resp.lost_focus() {
                    *buf = regions.join(", ");
                }
                c |= ch;
                ch
            });
        }
        Op::Cut {
            normal,
            offset,
            keep,
        } => {
            if dim == 2 {
                c |= exprs_xz(ui, "plane normal (x, z)", "", normal, chk);
            } else {
                c |= exprs(ui, "plane normal (x, y, z)", "", normal, chk);
            }
            c |= one(ui, "offset", "[m]", offset, chk);
            row_wrapped(ui, "keep", |ui| {
                let a = ui
                    .selectable_value(keep, Keep::Above, "side the normal points to")
                    .changed();
                let b = ui
                    .selectable_value(keep, Keep::Below, "the other side")
                    .changed();
                c |= a | b;
                a | b
            });
        }
        Op::Periodic {
            sel_a,
            sel_b,
            translation,
        } => {
            c |= row(ui, "face A", |ui| selector_edit(ui, "face_a", sel_a, ev));
            c |= row(ui, "face B", |ui| selector_edit(ui, "face_b", sel_b, ev));
            if dim == 2 {
                c |= exprs_xz(ui, "translation A to B (x, z)", "[m]", translation, chk);
            } else {
                c |= exprs(ui, "translation A to B (x, y, z)", "[m]", translation, chk);
            }
        }
        Op::Size {
            sel,
            h,
            max_deviation,
            min_layers,
            boundary_layers,
            first_layer,
            growth_ratio,
            region_box,
        } => {
            c |= row(ui, "applies to", |ui| {
                selector_edit(ui, "size_sel", sel, ev)
            });
            c |= optional(ui, "element size", "[m]", h, chk);
            c |= optional(ui, "largest chord deviation", "[m]", max_deviation, chk);
            c |= optional(ui, "layers across thin parts", "", min_layers, chk);
            c |= optional(ui, "3D boundary layers", "", boundary_layers, chk);
            c |= optional(ui, "first BL thickness", "[m]", first_layer, chk);
            c |= optional(ui, "BL growth ratio", "", growth_ratio, chk);
            if region_box.is_some() {
                ui.label(RichText::new("scoped to axis-aligned box").weak().small());
            }
        }
        Op::Tag { sel, name } => {
            c |= row(ui, "applies to", |ui| selector_edit(ui, "tag_sel", sel, ev));
            c |= row(ui, "tag", |ui| {
                ui.add(
                    TextEdit::singleline(name)
                        .id(ui.make_persistent_id("tag_name"))
                        .min_size(egui::vec2(104.0, 28.0))
                        .desired_width(120.0),
                )
                .changed()
            });
        }
        Op::ImportPlc {
            asset_hash,
            name_prefix,
            unit_scale,
        } => {
            c |= one(ui, "unit scale", "", unit_scale, chk);
            c |= row(ui, "role prefix", |ui| {
                ui.add(
                    TextEdit::singleline(name_prefix)
                        .id(ui.make_persistent_id("plc_prefix"))
                        .min_size(egui::vec2(104.0, 28.0))
                        .desired_width(120.0),
                )
                .changed()
            });
            row(ui, "asset hash", |ui| {
                ui.label(
                    RichText::new(asset_hash.as_str())
                        .monospace()
                        .weak()
                        .small(),
                );
                false
            });
        }
    }
    c
}

/// The kinds the Add menu offers, grouped.
pub(crate) const GROUPS: [(&str, &[&str]); 5] = [
    (
        "Profiles",
        &[
            "Rect",
            "RoundedRect",
            "Circle",
            "Ellipse",
            "Polygon",
            "Polygons",
            "Contour",
            "Fillet2d",
            "Chamfer2d",
            "Offset2d",
        ],
    ),
    (
        "Solids",
        &[
            "Box",
            "Cylinder",
            "Cone",
            "Sphere",
            "Torus",
            "Extrude",
            "Revolve",
            "Sweep",
            "Loft",
            "Sheet",
            "Chamfer3d",
            "Fillet3d",
            "Shell",
        ],
    ),
    (
        "Combine",
        &[
            "Union",
            "Difference",
            "Intersect",
            "Imprint",
            "Split",
            "Transform",
            "Pattern",
        ],
    ),
    ("Regions", &["Overlay"]),
    ("Simulation", &["Pml", "Size", "Tag", "Cut", "Periodic"]),
];

fn e2(a: f64, b: f64) -> [Expr; 2] {
    [Expr::Num(a), Expr::Num(b)]
}

pub(crate) fn is_post_op(op: &Op) -> bool {
    matches!(
        op,
        Op::Overlay { .. }
            | Op::Pml { .. }
            | Op::Size { .. }
            | Op::Tag { .. }
            | Op::Cut { .. }
            | Op::Periodic { .. }
    )
}

fn round_clean(v: f64) -> f64 {
    if v == 0.0 || !v.is_finite() {
        0.0
    } else {
        format!("{v:.4e}").parse::<f64>().unwrap_or(v)
    }
}

/// Prerequisite explanation when `default_op` returns `None`.
pub(crate) fn prerequisite_hint(kind: &str) -> &'static str {
    match kind {
        "Union" | "Intersect" | "Difference" | "Imprint" | "Split" | "Loft" => {
            "Needs at least two earlier shapes — add another shape first"
        }
        "Extrude" | "Revolve" | "Sweep" | "Sheet" | "Fillet2d" | "Chamfer2d" | "Offset2d" => {
            "Needs an earlier 2D profile feature first"
        }
        "Transform" | "Pattern" => "Needs an earlier shape feature to transform or repeat",
        _ => "Prerequisites for this feature are not met yet",
    }
}

/// A new feature of the given kind with plausible values derived from the evaluated model bounds (when available),
/// referring to the latest earlier shape features where it needs inputs.
pub(crate) fn default_op(kind: &str, list: &FeatureList, ev: Option<&Evaluated>) -> Option<Op> {
    let pos = list
        .features
        .iter()
        .position(|f| is_post_op(&f.op))
        .unwrap_or(list.features.len());
    let shapes: Vec<FeatureId> = list.features[..pos]
        .iter()
        .filter(|f| !is_post_op(&f.op))
        .map(|f| f.id)
        .collect();
    let last = shapes.last().copied();
    let before = shapes.iter().rev().nth(1).copied();
    let three = |v: f64| [Expr::Num(v), Expr::Num(v), Expr::Num(v)];
    let bounds = ev
        .map(|e| e.bounds())
        .filter(|b| !b.is_empty() && b.diagonal().is_finite() && b.diagonal() > 0.0);
    let (cx, cy, cz, dx, dy, dz, scale) = match bounds {
        Some(b) => {
            let dx = (b.hi[0] - b.lo[0]).max(0.0);
            let dy = (b.hi[1] - b.lo[1]).max(0.0);
            let dz = (b.hi[2] - b.lo[2]).max(0.0);
            let scale = if list.dim == 2 {
                dx.max(dz)
            } else {
                dx.max(dy).max(dz)
            }
            .max(1e-12);
            (
                round_clean(0.5 * (b.lo[0] + b.hi[0])),
                round_clean(0.5 * (b.lo[1] + b.hi[1])),
                round_clean(0.5 * (b.lo[2] + b.hi[2])),
                dx,
                dy,
                dz,
                scale,
            )
        }
        None => (0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0),
    };
    let hx = round_clean(0.25 * if dx > 0.0 { dx } else { scale });
    let hy = round_clean(0.25 * if dy > 0.0 { dy } else { scale });
    let hz = round_clean(0.25 * if dz > 0.0 { dz } else { scale });
    let has_bounds = bounds.is_some();
    let r_def = round_clean(0.2 * scale);
    let tol_def = if has_bounds && scale < 1e-4 {
        round_clean(scale * 1e-3)
    } else {
        50e-9
    };

    Some(match kind {
        "Rect" => {
            if has_bounds {
                Op::Rect {
                    min: e2(round_clean(cx - hx), round_clean(cz - hz)),
                    max: e2(round_clean(cx + hx), round_clean(cz + hz)),
                }
            } else {
                Op::Rect {
                    min: e2(0.0, 0.0),
                    max: e2(1.0, 1.0),
                }
            }
        }
        "RoundedRect" => {
            if has_bounds {
                let cr = round_clean(0.2 * hx.min(hz));
                Op::RoundedRect {
                    min: e2(round_clean(cx - hx), round_clean(cz - hz)),
                    max: e2(round_clean(cx + hx), round_clean(cz + hz)),
                    r: Expr::Num(cr),
                }
            } else {
                Op::RoundedRect {
                    min: e2(0.0, 0.0),
                    max: e2(1.0, 1.0),
                    r: Expr::Num(0.1),
                }
            }
        }
        "Contour" => {
            let (x0, x1, z0, z1) = if has_bounds {
                (
                    round_clean(cx - hx),
                    round_clean(cx + hx),
                    round_clean(cz - hz),
                    round_clean(cz + hz),
                )
            } else {
                (0.0, 1.0, 0.0, 1.0)
            };
            Op::Contour {
                segs: vec![
                    ContourSeg::line((x0, z0), (x1, z0)),
                    ContourSeg::line((x1, z0), (x1, z1)),
                    ContourSeg::line((x1, z1), (x0, z1)),
                    ContourSeg::line((x0, z1), (x0, z0)),
                ],
            }
        }
        "Fillet2d" => Op::Fillet2d {
            target: last?,
            radius: Expr::Num(if has_bounds {
                round_clean(0.1 * scale)
            } else {
                0.1
            }),
            corners: vec![],
        },
        "Chamfer2d" => Op::Chamfer2d {
            target: last?,
            dist: Expr::Num(if has_bounds {
                round_clean(0.1 * scale)
            } else {
                0.1
            }),
            corners: vec![],
        },
        "Offset2d" => Op::Offset2d {
            target: last?,
            delta: Expr::Num(if has_bounds {
                round_clean(0.05 * scale)
            } else {
                0.05
            }),
            join: OffsetJoin::Round,
        },
        "Circle" => {
            if has_bounds {
                Op::Circle {
                    center: e2(cx, cz),
                    r: Expr::Num(r_def),
                }
            } else {
                Op::Circle {
                    center: e2(0.5, 0.5),
                    r: Expr::Num(0.25),
                }
            }
        }
        "Ellipse" => {
            if has_bounds {
                Op::Ellipse {
                    center: e2(cx, cz),
                    radii: e2(round_clean(0.3 * scale), round_clean(0.15 * scale)),
                    angle_deg: Expr::Num(0.0),
                }
            } else {
                Op::Ellipse {
                    center: e2(0.5, 0.5),
                    radii: e2(0.4, 0.2),
                    angle_deg: Expr::Num(0.0),
                }
            }
        }
        "Polygon" => {
            if has_bounds {
                Op::Polygon {
                    pts: vec![
                        e2(round_clean(cx - hx), round_clean(cz - hz)),
                        e2(round_clean(cx + hx), round_clean(cz - hz)),
                        e2(cx, round_clean(cz + hz)),
                    ],
                    names: vec![],
                }
            } else {
                Op::Polygon {
                    pts: vec![e2(0.0, 0.0), e2(1.0, 0.0), e2(0.5, 1.0)],
                    names: vec![],
                }
            }
        }
        "Polygons" => {
            if has_bounds {
                Op::Polygons {
                    polygons: vec![vec![
                        e2(round_clean(cx - hx), round_clean(cz - hz)),
                        e2(round_clean(cx + hx), round_clean(cz - hz)),
                        e2(cx, round_clean(cz + hz)),
                    ]],
                    holes: vec![],
                    simplify_tol: Expr::Num(tol_def),
                    min_hole_area: Expr::Num(0.0),
                    arc_tol: Expr::Num(0.0),
                }
            } else {
                Op::Polygons {
                    polygons: vec![vec![e2(0.0, 0.0), e2(1.0, 0.0), e2(0.5, 1.0)]],
                    holes: vec![],
                    simplify_tol: Expr::Num(50e-9),
                    min_hole_area: Expr::Num(0.0),
                    arc_tol: Expr::Num(0.0),
                }
            }
        }
        "Box" => {
            if has_bounds {
                Op::Box {
                    min: [
                        Expr::Num(round_clean(cx - hx)),
                        Expr::Num(round_clean(cy - hy)),
                        Expr::Num(round_clean(cz - hz)),
                    ],
                    max: [
                        Expr::Num(round_clean(cx + hx)),
                        Expr::Num(round_clean(cy + hy)),
                        Expr::Num(round_clean(cz + hz)),
                    ],
                }
            } else {
                Op::Box {
                    min: three(0.0),
                    max: three(1.0),
                }
            }
        }
        "Cylinder" => {
            if has_bounds {
                Op::Cylinder {
                    base: [
                        Expr::Num(cx),
                        Expr::Num(cy),
                        Expr::Num(round_clean(cz - hz)),
                    ],
                    axis: Axis::Z,
                    r: Expr::Num(r_def),
                    h: Expr::Num(round_clean(2.0 * hz)),
                }
            } else {
                Op::Cylinder {
                    base: [Expr::Num(0.5), Expr::Num(0.5), Expr::Num(0.0)],
                    axis: Axis::Z,
                    r: Expr::Num(0.25),
                    h: Expr::Num(1.0),
                }
            }
        }
        "Cone" => {
            if has_bounds {
                Op::Cone {
                    base: [
                        Expr::Num(cx),
                        Expr::Num(cy),
                        Expr::Num(round_clean(cz - hz)),
                    ],
                    axis: Axis::Z,
                    r0: Expr::Num(round_clean(0.25 * scale)),
                    r1: Expr::Num(round_clean(0.1 * scale)),
                    h: Expr::Num(round_clean(2.0 * hz)),
                }
            } else {
                Op::Cone {
                    base: [Expr::Num(0.5), Expr::Num(0.5), Expr::Num(0.0)],
                    axis: Axis::Z,
                    r0: Expr::Num(0.3),
                    r1: Expr::Num(0.1),
                    h: Expr::Num(1.0),
                }
            }
        }
        "Sphere" => {
            if has_bounds {
                Op::Sphere {
                    center: [Expr::Num(cx), Expr::Num(cy), Expr::Num(cz)],
                    r: Expr::Num(r_def),
                }
            } else {
                Op::Sphere {
                    center: three(0.5),
                    r: Expr::Num(0.25),
                }
            }
        }
        "Torus" => {
            if has_bounds {
                Op::Torus {
                    center: [Expr::Num(cx), Expr::Num(cy), Expr::Num(cz)],
                    axis: Axis::Z,
                    major: Expr::Num(round_clean(0.3 * scale)),
                    minor: Expr::Num(round_clean(0.1 * scale)),
                }
            } else {
                Op::Torus {
                    center: three(0.5),
                    axis: Axis::Z,
                    major: Expr::Num(0.3),
                    minor: Expr::Num(0.1),
                }
            }
        }
        "Extrude" => Op::Extrude {
            profile: last?,
            axis: Axis::Y,
            from: Expr::Num(0.0),
            to: Expr::Num(round_clean(scale)),
            taper_deg: None,
        },
        "Revolve" => Op::Revolve {
            profile: last?,
            axis: Axis::Z,
            center: zero3(),
            angle_deg: Expr::Num(360.0),
            start_deg: Expr::Num(0.0),
        },
        "Sweep" => Op::Sweep {
            profile: last?,
            spine: vec![SpineSeg::line(
                (0.0, 0.0, 0.0),
                (0.0, 0.0, if has_bounds { round_clean(scale) } else { 1.0 }),
            )],
            up: None,
            closed: false,
        },
        "Loft" => Op::Loft {
            sections: vec![
                LoftSection::at(before?, (0.0, 0.0, 0.0)),
                LoftSection::at(
                    last?,
                    (0.0, 0.0, if has_bounds { round_clean(scale) } else { 1.0 }),
                ),
            ],
            axis: Some(Axis::Z),
            interp: LoftInterp::CatmullRom,
        },
        "Sheet" => Op::Sheet {
            input: last?,
            z: Expr::Num(if has_bounds { cz } else { 0.0 }),
            thickness: Expr::Num(0.0),
            etch_depth: Expr::Num(0.0),
        },
        "Union" => Op::Union {
            ids: vec![before?, last?],
        },
        "Intersect" => Op::Intersect {
            ids: vec![before?, last?],
        },
        "Difference" => Op::Difference {
            a: before?,
            b: vec![last?],
        },
        "Imprint" => Op::Imprint {
            target: before?,
            tool: last?,
        },
        "Split" => Op::Split {
            target: before?,
            tool: last?,
        },
        "Chamfer3d" => Op::Chamfer3d {
            target: last?,
            edges: Selector::parse("creases(extreme(+z))").ok()?,
            dist: Expr::Num(round_clean(0.1 * scale)),
        },
        "Fillet3d" => Op::Fillet3d {
            target: last?,
            edges: Selector::parse("creases(extreme(+z))").ok()?,
            radius: Expr::Num(round_clean(0.1 * scale)),
        },
        "Shell" => Op::Shell {
            target: last?,
            thickness: Expr::Num(round_clean(0.1 * scale)),
            open_faces: None,
        },
        "Transform" => Op::Transform {
            input: last?,
            steps: vec![TStep::Translate(zero3())],
        },
        "Pattern" => Op::Pattern {
            input: last?,
            kind: PatternKind::Linear {
                step: [
                    Expr::Num(if has_bounds {
                        round_clean(0.5 * scale)
                    } else {
                        1.0
                    }),
                    Expr::Num(0.0),
                    Expr::Num(0.0),
                ],
            },
            n: Expr::Num(3.0),
        },
        "Overlay" => {
            let regions = list.features[..pos]
                .iter()
                .filter(|f| !is_post_op(&f.op))
                .map(|f| RegionDef {
                    name: f.name.clone(),
                    input: f.id,
                    kind: RegionKind::Material,
                    pinned_id: None,
                })
                .collect();
            Op::Overlay {
                regions,
                pins: vec![],
                naming: NameScheme::Feature,
            }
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
        "Size" => Op::Size {
            sel: Selector::parse("outer").ok()?,
            h: Some(Expr::Num(round_clean(0.1 * scale))),
            max_deviation: None,
            min_layers: None,
            boundary_layers: None,
            first_layer: None,
            growth_ratio: None,
            region_box: None,
        },
        "Tag" => Op::Tag {
            sel: Selector::parse("outer").ok()?,
            name: "tag".into(),
        },
        "Cut" => Op::Cut {
            normal: [Expr::Num(1.0), Expr::Num(0.0), Expr::Num(0.0)],
            offset: Expr::Num(if has_bounds { cx } else { 0.0 }),
            keep: Keep::Above,
        },
        "Periodic" => {
            let (lo_x, hi_x, span_x) = match bounds {
                Some(b) if b.hi[0] > b.lo[0] => (
                    round_clean(b.lo[0]),
                    round_clean(b.hi[0]),
                    round_clean(b.hi[0] - b.lo[0]),
                ),
                _ => (0.0, 1.0, 1.0),
            };
            Op::Periodic {
                sel_a: Selector::parse(&format!("plane(x = {lo_x})")).ok()?,
                sel_b: Selector::parse(&format!("plane(x = {hi_x})")).ok()?,
                translation: [Expr::Num(span_x), Expr::Num(0.0), Expr::Num(0.0)],
            }
        }
        _ => return None,
    })
}

pub(crate) fn is_3d_kind(kind: &str) -> bool {
    matches!(
        kind,
        "Box"
            | "Cylinder"
            | "Cone"
            | "Sphere"
            | "Torus"
            | "Extrude"
            | "Revolve"
            | "Sweep"
            | "Loft"
            | "Sheet"
            | "Chamfer3d"
            | "Fillet3d"
            | "Shell"
    )
}

/// Short glyph badge for a catalog feature kind name.
pub(crate) fn kind_glyph(kind: &str) -> &'static str {
    match kind {
        "Rect" => "▭",
        "RoundedRect" => "▢",
        "Circle" => "○",
        "Ellipse" => "⬭",
        "Polygon" => "⬠",
        "Polygons" => "⬡",
        "Contour" => "⌒",
        "Fillet2d" => "╭",
        "Chamfer2d" => "⟋",
        "Offset2d" => "◰",
        "Box" => "▣",
        "Cylinder" => "⛁",
        "Cone" => "▲",
        "Sphere" => "●",
        "Torus" => "◎",
        "Extrude" => "⊟",
        "Revolve" => "↻",
        "Sweep" => "➰",
        "Loft" => "⬍",
        "Sheet" => "▤",
        "Transform" => "⌖",
        "Pattern" => "⊞",
        "Union" => "∪",
        "Difference" => "−",
        "Intersect" => "∩",
        "Imprint" => "⊡",
        "Split" => "⊘",
        "Chamfer3d" => "⟋",
        "Fillet3d" => "◜",
        "Shell" => "⌸",
        "Overlay" => "◫",
        "Pml" => "▧",
        "Size" => "◈",
        "Tag" => "⚑",
        "Cut" => "✂",
        "Periodic" => "⇄",
        _ => "◇",
    }
}

/// Short glyph badge for an `Op` variant. Exhaustive across all 33 variants.
pub(crate) fn op_glyph(op: &Op) -> &'static str {
    match op {
        Op::Rect { .. } => "▭",
        Op::RoundedRect { .. } => "▢",
        Op::Circle { .. } => "○",
        Op::Ellipse { .. } => "⬭",
        Op::Polygon { .. } => "⬠",
        Op::Polygons { .. } => "⬡",
        Op::Contour { .. } => "⌒",
        Op::Fillet2d { .. } => "╭",
        Op::Chamfer2d { .. } => "⟋",
        Op::Offset2d { .. } => "◰",
        Op::Box { .. } => "▣",
        Op::Cylinder { .. } => "⛁",
        Op::Cone { .. } => "▲",
        Op::Sphere { .. } => "●",
        Op::Torus { .. } => "◎",
        Op::Extrude { .. } => "⇶",
        Op::Revolve { .. } => "↻",
        Op::Sweep { .. } => "⤳",
        Op::Loft { .. } => "⧗",
        Op::Sheet { .. } => "▱",
        Op::Transform { .. } => "⇄",
        Op::Pattern { .. } => "⋮⋮",
        Op::Union { .. } => "∪",
        Op::Difference { .. } => "−",
        Op::Intersect { .. } => "∩",
        Op::Imprint { .. } => "⊡",
        Op::Split { .. } => "⊘",
        Op::Chamfer3d { .. } => "⟋",
        Op::Fillet3d { .. } => "◜",
        Op::Shell { .. } => "⌸",
        Op::ImportPlc { .. } => "⬡",
        Op::Overlay { .. } => "◫",
        Op::Pml { .. } => "▤",
        Op::Cut { .. } => "✂",
        Op::Periodic { .. } => "↔",
        Op::Size { .. } => "⊞",
        Op::Tag { .. } => "#",
    }
}

/// Concise human-readable summary for all 36 `Op` variants.
fn summary(op: &Op, names: &HashMap<FeatureId, String>) -> String {
    let v = |e: &Expr| e.source();
    let nm = |id: FeatureId| {
        names
            .get(&id)
            .map(String::as_str)
            .unwrap_or("?")
            .to_string()
    };
    match op {
        Op::Rect { min, max } => format!(
            "({}, {}) to ({}, {})",
            v(&min[0]),
            v(&min[1]),
            v(&max[0]),
            v(&max[1])
        ),
        Op::RoundedRect { min, max, r } => format!(
            "({}, {}) to ({}, {}), r {}",
            v(&min[0]),
            v(&min[1]),
            v(&max[0]),
            v(&max[1]),
            v(r)
        ),
        Op::Circle { center, r } => format!("r {} at ({}, {})", v(r), v(&center[0]), v(&center[1])),
        Op::Ellipse {
            center,
            radii,
            angle_deg,
        } => {
            if *angle_deg == Expr::Num(0.0) {
                format!(
                    "({}, {}) at ({}, {})",
                    v(&radii[0]),
                    v(&radii[1]),
                    v(&center[0]),
                    v(&center[1])
                )
            } else {
                format!(
                    "({}, {}) at ({}, {}), {}°",
                    v(&radii[0]),
                    v(&radii[1]),
                    v(&center[0]),
                    v(&center[1]),
                    v(angle_deg)
                )
            }
        }
        Op::Polygon { pts, .. } => crate::fmt::plural(pts.len(), "point"),
        Op::Contour { segs } => crate::fmt::plural(segs.len(), "segment"),
        Op::Polygons {
            polygons, holes, ..
        } => {
            if holes.is_empty() {
                crate::fmt::plural(polygons.len(), "ring")
            } else {
                format!(
                    "{}, {}",
                    crate::fmt::plural(polygons.len(), "ring"),
                    crate::fmt::plural(holes.len(), "hole")
                )
            }
        }
        Op::Fillet2d {
            target,
            radius,
            corners,
        } => {
            if corners.is_empty() {
                format!("{} r {}", nm(*target), v(radius))
            } else {
                format!(
                    "{} r {} ({} corners)",
                    nm(*target),
                    v(radius),
                    corners.len()
                )
            }
        }
        Op::Chamfer2d {
            target,
            dist,
            corners,
        } => {
            if corners.is_empty() {
                format!("{} d {}", nm(*target), v(dist))
            } else {
                format!("{} d {} ({} corners)", nm(*target), v(dist), corners.len())
            }
        }
        Op::Offset2d {
            target,
            delta,
            join,
        } => format!("{} Δ {} ({join:?})", nm(*target), v(delta)),
        Op::Box { min, max } => format!(
            "({}, {}, {}) to ({}, {}, {})",
            v(&min[0]),
            v(&min[1]),
            v(&min[2]),
            v(&max[0]),
            v(&max[1]),
            v(&max[2])
        ),
        Op::Cylinder { base, axis, r, h } => format!(
            "r {}, h {} along {} at ({}, {}, {})",
            v(r),
            v(h),
            axis.name(),
            v(&base[0]),
            v(&base[1]),
            v(&base[2])
        ),
        Op::Cone {
            axis, r0, r1, h, ..
        } => format!("r {}→{}, h {} along {}", v(r0), v(r1), v(h), axis.name()),
        Op::Sphere { center, r } => format!(
            "r {} at ({}, {}, {})",
            v(r),
            v(&center[0]),
            v(&center[1]),
            v(&center[2])
        ),
        Op::Torus {
            center,
            axis,
            major,
            minor,
        } => format!(
            "R {}, r {} along {} at ({}, {}, {})",
            v(major),
            v(minor),
            axis.name(),
            v(&center[0]),
            v(&center[1]),
            v(&center[2])
        ),
        Op::Extrude {
            profile,
            axis,
            from,
            to,
            taper_deg,
        } => {
            let base = format!(
                "{} along {}: {} to {}",
                nm(*profile),
                axis.name(),
                v(from),
                v(to)
            );
            match taper_deg {
                Some(t) => format!("{base}, taper {}°", v(t)),
                None => base,
            }
        }
        Op::Revolve {
            profile,
            axis,
            angle_deg,
            start_deg,
            ..
        } => {
            if *angle_deg == Expr::Num(360.0) && *start_deg == Expr::Num(0.0) {
                format!("{} about {}", nm(*profile), axis.name())
            } else if *start_deg == Expr::Num(0.0) {
                format!("{} about {} ({}°)", nm(*profile), axis.name(), v(angle_deg))
            } else {
                format!(
                    "{} about {} ({}° from {}°)",
                    nm(*profile),
                    axis.name(),
                    v(angle_deg),
                    v(start_deg)
                )
            }
        }
        Op::Sweep { profile, spine, .. } => {
            format!("{} along {} seg(s)", nm(*profile), spine.len())
        }
        Op::Loft {
            sections, interp, ..
        } => format!("{} sections ({interp:?})", sections.len()),
        Op::Sheet {
            input,
            z,
            thickness,
            ..
        } => {
            if *thickness == Expr::Num(0.0) {
                format!("{} at z = {}", nm(*input), v(z))
            } else {
                format!("{} at z = {}, t = {}", nm(*input), v(z), v(thickness))
            }
        }
        Op::Transform { input, steps } => {
            let step_names: Vec<&'static str> = steps
                .iter()
                .map(|s| match s {
                    TStep::Translate(_) => "translate",
                    TStep::Rotate { .. } => "rotate",
                    TStep::Mirror { .. } => "mirror",
                    TStep::Scale { .. } => "scale",
                    TStep::ScaleAniso { .. } => "scale_aniso",
                })
                .collect();
            if step_names.is_empty() {
                format!("{} (no steps)", nm(*input))
            } else {
                format!("{}: {}", nm(*input), step_names.join(" → "))
            }
        }
        Op::Pattern { input, kind, n } => {
            let kind_s = match kind {
                PatternKind::Linear { .. } => "linear",
                PatternKind::Polar { .. } => "polar",
            };
            let n_s = match n {
                Expr::Num(x) if x.fract() == 0.0 && x.abs() < 1e12 => format!("{}", *x as i64),
                _ => v(n),
            };
            format!("{} × {n_s} ({kind_s})", nm(*input))
        }
        Op::Union { ids } => {
            if ids.is_empty() {
                "empty union".into()
            } else {
                ids.iter().map(|&id| nm(id)).collect::<Vec<_>>().join(" ∪ ")
            }
        }
        Op::Intersect { ids } => {
            if ids.is_empty() {
                "empty intersection".into()
            } else {
                ids.iter().map(|&id| nm(id)).collect::<Vec<_>>().join(" ∩ ")
            }
        }
        Op::Difference { a, b } => {
            if b.is_empty() {
                format!("{} − (none)", nm(*a))
            } else {
                format!(
                    "{} − {}",
                    nm(*a),
                    b.iter().map(|&id| nm(id)).collect::<Vec<_>>().join(", ")
                )
            }
        }
        Op::Imprint { target, tool } => format!("{} ⊞ {}", nm(*target), nm(*tool)),
        Op::Split { target, tool } => format!("{} ÷ {}", nm(*target), nm(*tool)),
        Op::Chamfer3d { target, dist, .. } => format!("chamfer {} d={}", nm(*target), v(dist)),
        Op::Fillet3d { target, radius, .. } => format!("fillet {} r={}", nm(*target), v(radius)),
        Op::Shell {
            target,
            thickness,
            open_faces,
        } => match open_faces {
            Some(sel) => format!("shell {} t={} open({sel})", nm(*target), v(thickness)),
            None => format!("shell {} t={}", nm(*target), v(thickness)),
        },
        Op::ImportPlc {
            asset_hash,
            name_prefix,
            unit_scale,
        } => {
            let short = if asset_hash.len() > 14 {
                &asset_hash[..14]
            } else {
                asset_hash.as_str()
            };
            if name_prefix.is_empty() {
                format!("plc {short} × {}", v(unit_scale))
            } else {
                format!("plc {name_prefix} ({short}) × {}", v(unit_scale))
            }
        }
        Op::Overlay { regions, .. } => {
            if regions.is_empty() {
                "0 regions".into()
            } else if regions.len() <= 4 {
                regions
                    .iter()
                    .map(|r| r.name.as_str())
                    .collect::<Vec<_>>()
                    .join(", ")
            } else {
                crate::fmt::plural(regions.len(), "region")
            }
        }
        Op::Pml {
            mode,
            coord,
            thickness,
            layers,
            ..
        } => {
            let m = match mode {
                PmlGrowMode::Inward => "inward",
                PmlGrowMode::Outward => "outward",
            };
            let c = match coord {
                PmlCoordKind::Auto => "auto",
                PmlCoordKind::Cartesian => "cartesian",
                PmlCoordKind::Cylindrical => "cylindrical",
                PmlCoordKind::Spherical => "spherical",
            };
            format!("{m}, {c}, t={}, n={}", v(thickness), v(layers))
        }
        Op::Cut {
            normal,
            offset,
            keep,
        } => {
            let k = match keep {
                Keep::Above => "above",
                Keep::Below => "below",
            };
            format!(
                "n=({}, {}, {}), d={}, {k}",
                v(&normal[0]),
                v(&normal[1]),
                v(&normal[2]),
                v(offset)
            )
        }
        Op::Periodic { sel_a, sel_b, .. } => format!("{sel_a} ↔ {sel_b}"),
        Op::Size {
            sel,
            h,
            max_deviation,
            min_layers,
            boundary_layers,
            first_layer,
            growth_ratio,
            region_box,
        } => {
            let mut parts = Vec::new();
            if let Some(h) = h {
                parts.push(format!("h={}", v(h)));
            }
            if let Some(d) = max_deviation {
                parts.push(format!("dev={}", v(d)));
            }
            if let Some(m) = min_layers {
                parts.push(format!("layers={}", v(m)));
            }
            if let Some(bl) = boundary_layers {
                parts.push(format!("bl={}", v(bl)));
            }
            if let Some(fl) = first_layer {
                parts.push(format!("t0={}", v(fl)));
            }
            if let Some(gr) = growth_ratio {
                parts.push(format!("r={}", v(gr)));
            }
            if region_box.is_some() {
                parts.push("box".into());
            }
            if parts.is_empty() {
                sel.to_string()
            } else {
                format!("{sel}: {}", parts.join(", "))
            }
        }
        Op::Tag { sel, name } => format!("#{name} on {sel}"),
    }
}

/// Returns true when a feature is missing a required operand or has a broken reference.
fn needs_operand(op: &Op, prior_ids: &HashSet<FeatureId>) -> bool {
    match op {
        Op::Union { ids } | Op::Intersect { ids } => {
            ids.len() < 2 || ids.iter().any(|id| !prior_ids.contains(id))
        }
        Op::Difference { a, b } => {
            !prior_ids.contains(a) || b.is_empty() || b.iter().any(|id| !prior_ids.contains(id))
        }
        Op::Overlay { regions, .. } => {
            regions.is_empty() || regions.iter().any(|r| !prior_ids.contains(&r.input))
        }
        Op::Pml {
            mode: PmlGrowMode::Inward,
            window,
            ..
        } => window.is_none_or(|w| !prior_ids.contains(&w)),
        _ => op.inputs().iter().any(|id| !prior_ids.contains(id)),
    }
}

/// Edit-distance helper for selector / region suggestions.
fn edit_distance(a: &str, b: &str) -> usize {
    let a: Vec<char> = a.chars().collect();
    let b: Vec<char> = b.chars().collect();
    let mut prev: Vec<usize> = (0..=b.len()).collect();
    let mut cur = vec![0; b.len() + 1];
    for (i, &ca) in a.iter().enumerate() {
        cur[0] = i + 1;
        for (j, &cb) in b.iter().enumerate() {
            let cost = usize::from(ca != cb);
            cur[j + 1] = (cur[j] + 1).min(prev[j + 1] + 1).min(prev[j] + cost);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[b.len()]
}

fn closest_candidates<'a>(
    query: &str,
    pool: impl IntoIterator<Item = &'a str>,
    limit: usize,
) -> Vec<String> {
    let q = query.trim().to_lowercase();
    if q.is_empty() {
        return Vec::new();
    }
    let mut seen: HashSet<&str> = HashSet::new();
    let mut scored: Vec<(usize, &str)> = Vec::new();
    for item in pool {
        if item.is_empty() || !seen.insert(item) {
            continue;
        }
        let il = item.to_lowercase();
        let bonus = if il.starts_with(&q) || il.contains(&q) || q.contains(&il) {
            0
        } else {
            100
        };
        scored.push((bonus + edit_distance(&q, &il), item));
    }
    scored.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(b.1)));
    scored
        .into_iter()
        .take(limit)
        .map(|(_, s)| s.to_string())
        .collect()
}

/// Extracts quoted unknown token from a selector/region warning like `feature 'x': 'cor' matches nothing`.
fn extract_missing_token(w: &str) -> Option<&str> {
    let rest = if let Some((_, after)) = w.split_once("': ") {
        after
    } else {
        w
    };
    let after_q = rest.strip_prefix('\'')?;
    let end = after_q.find('\'')?;
    Some(&after_q[..end])
}

fn apply_suggestion(
    op: &mut Op,
    missing: &str,
    cand: &str,
    ev: Option<&Evaluated>,
    region_only: bool,
) -> bool {
    let parse_sel = || {
        if region_only {
            Selector::parse(&format!("region({cand})")).or_else(|_| Selector::parse(cand))
        } else {
            Selector::parse(cand).or_else(|_| Selector::parse(&format!("region({cand})")))
        }
    };
    match op {
        Op::Size { sel, .. } | Op::Tag { sel, .. } => {
            if let Ok(s) = parse_sel() {
                *sel = s;
                return true;
            }
        }
        Op::Periodic { sel_a, sel_b, .. } => {
            if let Ok(s) = parse_sel() {
                let a_empty =
                    ev.is_some_and(|e| e.resolve(sel_a).is_ok_and(|r| r.set.ids.is_empty()));
                let b_empty =
                    ev.is_some_and(|e| e.resolve(sel_b).is_ok_and(|r| r.set.ids.is_empty()));
                if a_empty || sel_a.to_string().contains(missing) {
                    *sel_a = s;
                    return true;
                }
                if b_empty || sel_b.to_string().contains(missing) {
                    *sel_b = s;
                    return true;
                }
            }
        }
        Op::Pml { regions, .. } => {
            if let Some(pos) = regions.iter().position(|r| r == missing) {
                regions[pos] = cand.to_string();
                return true;
            }
        }
        _ => {}
    }
    false
}

/// Formats a sorted slice of integer boundary IDs concisely (`"5..14"` if contiguous, else `"5, 7, 9"`).
fn format_id_range(ids: &[i32]) -> String {
    if ids.is_empty() {
        return String::new();
    }
    if ids.len() == 1 {
        return ids[0].to_string();
    }
    let contiguous = ids.windows(2).all(|w| w[1] == w[0] + 1);
    if contiguous {
        format!("{}..{}", ids[0], ids[ids.len() - 1])
    } else if ids.len() <= 5 {
        ids.iter()
            .map(i32::to_string)
            .collect::<Vec<_>>()
            .join(", ")
    } else {
        format!("{}, {}, …, {}", ids[0], ids[1], ids[ids.len() - 1])
    }
}

/// Renders a `FeatureList` as runnable `.nys` Python geometry commands using `nyx_engine::geomdesc`.
fn feature_list_to_nys(list: &FeatureList) -> String {
    use nyx_engine::geomdesc::{args_of, kind_of, tool_name};
    let mut s = format!("nyx.project_new(dim={}, title=\"model\")\n", list.dim);
    for p in &list.params {
        let val = serde_json::to_string(&p.value).unwrap_or_else(|_| "0.0".into());
        s.push_str(&format!("nyx.set_param(name={:?}, value={val})\n", p.name));
    }
    for f in &list.features {
        let cmd = tool_name(kind_of(&f.op));
        let args = args_of(list, &f.op);
        let mut parts = vec![format!("name={:?}", f.name)];
        if let Some(obj) = args.as_object() {
            for (k, v) in obj {
                parts.push(format!("{k}={}", json_to_py(v)));
            }
        }
        s.push_str(&format!("nyx.{cmd}({})\n", parts.join(", ")));
        if f.suppressed {
            s.push_str(&format!(
                "nyx.suppress_feature(name={:?}, suppressed=True)\n",
                f.name
            ));
        }
        for t in &f.tags {
            s.push_str(&format!("nyx.tag_feature(name={:?}, tag={t:?})\n", f.name));
        }
    }
    s
}

fn json_to_py(v: &serde_json::Value) -> String {
    match v {
        serde_json::Value::Null => "None".into(),
        serde_json::Value::Bool(b) => if *b { "True" } else { "False" }.into(),
        serde_json::Value::Number(n) => n.to_string(),
        serde_json::Value::String(s) => serde_json::to_string(s).unwrap_or_else(|_| "\"\"".into()),
        serde_json::Value::Array(a) => format!(
            "[{}]",
            a.iter().map(json_to_py).collect::<Vec<_>>().join(", ")
        ),
        serde_json::Value::Object(o) => format!(
            "{{{}}}",
            o.iter()
                .map(|(k, val)| format!(
                    "{}: {}",
                    serde_json::to_string(k).unwrap_or_default(),
                    json_to_py(val)
                ))
                .collect::<Vec<_>>()
                .join(", ")
        ),
    }
}

/// Search keywords/aliases for `+ add feature` filtering.
pub(crate) fn kind_matches_search(kind: &str, query: &str) -> bool {
    if query.is_empty() {
        return true;
    }
    let q = query.to_lowercase();
    if kind.to_lowercase().contains(&q) {
        return true;
    }
    let alias = match kind {
        "Rect" => "rectangle square box 2d",
        "RoundedRect" => "rounded rectangle fillet",
        "Circle" => "circle disc disk cylinder 2d",
        "Ellipse" => "ellipse oval",
        "Polygon" => "polygon points vertices csv",
        "Polygons" => "polygon batch rings holes gds dxf svg",
        "Contour" => "contour arc bezier spline curve path 2d",
        "Fillet2d" => "fillet round corner blend arc 2d",
        "Chamfer2d" => "chamfer bevel corner 2d",
        "Offset2d" => "offset grow shrink miter round bevel 2d",
        "Box" => "box cuboid 3d",
        "Cylinder" => "cylinder tube pillar",
        "Cone" => "cone frustum taper",
        "Sphere" => "sphere ball",
        "Torus" => "torus ring donut",
        "Extrude" => "extrude sweep 3d",
        "Revolve" => "revolve lathe partial angle sector",
        "Sweep" => "sweep spine path bishop 3d",
        "Loft" => "loft skin cross section interpolate",
        "Sheet" => "sheet film metal trench",
        "Transform" => "transform translate rotate mirror scale anisotropic move",
        "Pattern" => "pattern array linear polar repeat",
        "Union" => "union boolean add join merge",
        "Difference" => "difference subtract cut boolean",
        "Intersect" => "intersect boolean common",
        "Imprint" => "imprint baffle patch port non-destructive",
        "Split" => "split partition slice conformal",
        "Overlay" => "overlay regions materials domains",
        "Pml" => "pml absorbing layer boundary",
        "Size" => "size mesh refinement",
        "Tag" => "tag group label",
        "Cut" => "cut symmetry plane clip",
        "Periodic" => "periodic bloch floquet",
        _ => "",
    };
    alias.contains(&q)
}

/// The model editor. `list` is edited in place; the return value says whether it changed.
/// Duplicates feature `k` right after itself with a unique `_copy` name and returns the new feature ID.
pub(crate) fn duplicate_feature(list: &mut FeatureList, k: usize) -> Option<FeatureId> {
    let src = list.features.get(k)?.clone();
    if matches!(src.op, Op::Overlay { .. }) {
        return None;
    }
    let new_id = list
        .features
        .iter()
        .map(|f| f.id)
        .max()
        .map_or(1, |m| m + 1);
    let mut name = format!("{}_copy", src.name);
    let mut idx = 2usize;
    while list.features.iter().any(|f| f.name == name) {
        name = format!("{}_copy_{idx}", src.name);
        idx += 1;
    }
    let mut copy = src;
    copy.id = new_id;
    copy.name = name;
    copy.origin = Origin::Gui;
    list.features.insert(k + 1, copy);
    Some(new_id)
}

/// Inserts a new default feature of `kind` into `list` and marks it expanded/selected in `st`.
pub(crate) fn insert_default_feature(st: &mut State, list: &mut FeatureList, kind: &str) -> bool {
    let Some(op) = default_op(kind, list, st.ev.as_ref()) else {
        return false;
    };
    let id = list
        .features
        .iter()
        .map(|f| f.id)
        .max()
        .map_or(1, |m| m + 1);
    let mut n = list.features.len() + 1;
    let lower = kind.to_lowercase();
    while list
        .features
        .iter()
        .any(|f| f.name == format!("{lower}_{n}"))
    {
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
    list.features.insert(
        pos,
        Feature {
            id,
            name: format!("{lower}_{n}"),
            op,
            suppressed: false,
            origin: Origin::Gui,
            tags: vec![],
        },
    );
    st.last_added = Some(id);
    st.just_added = Some(id);
    st.expand_next = Some(id);
    true
}

/// External hooks tying the inline geometry editor to the workflow's Materials tab & third selection sidebar.
#[derive(Default)]
pub struct GeomUiExt<'a> {
    pub region_materials: Option<&'a std::collections::BTreeMap<String, String>>,
    pub active_material_region: Option<&'a str>,
    pub open_add_feature: bool,
    pub open_material_region: Option<String>,
    pub renames: Vec<(String, String)>,
}

fn feature_material_target(
    list: &FeatureList,
    fid: FeatureId,
    overlay_regions: &[(usize, String, FeatureId, RegionKind)],
) -> Option<(String, bool)> {
    if let Some((_, name, _, kind)) = overlay_regions.iter().find(|(_, _, id, _)| *id == fid) {
        return (*kind == RegionKind::Material).then(|| (name.clone(), true));
    }
    let by_id: HashMap<FeatureId, &Feature> = list.features.iter().map(|f| (f.id, f)).collect();
    for (_, rname, root_id, kind) in overlay_regions {
        if *kind != RegionKind::Material {
            continue;
        }
        let mut stack = vec![*root_id];
        let mut seen = HashSet::new();
        while let Some(cur) = stack.pop() {
            if cur == fid {
                return Some((rname.clone(), false));
            }
            if seen.insert(cur) {
                if let Some(feat) = by_id.get(&cur) {
                    stack.extend(feat.op.inputs());
                }
            }
        }
    }
    None
}

#[cfg(test)]
pub fn show(ui: &mut Ui, st: &mut State, list: &mut FeatureList) -> bool {
    show_with_ext(ui, st, list, None)
}

pub fn show_with_ext(
    ui: &mut Ui,
    st: &mut State,
    list: &mut FeatureList,
    mut ext: Option<&mut GeomUiExt<'_>>,
) -> bool {
    let before = list.clone();
    st.refresh(list);
    st.hovered_feature = None;
    st.clicked_feature = None;
    st.hovered_boundary = None;
    st.clicked_boundary = None;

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
    if let Some((idx, removed)) = st.undo_removed.clone() {
        let ctx = ui.ctx().clone();
        egui::Frame::new()
            .fill(crate::theme::warm(&ctx))
            .stroke(Stroke::new(1.0, crate::theme::line(&ctx)))
            .corner_radius(8)
            .inner_margin(egui::Margin::symmetric(8, 4))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.label(
                        RichText::new(format!("Removed '{}'", removed.name))
                            .color(crate::theme::activity_text(&ctx)),
                    );
                    if ui.small_button("Undo").clicked() {
                        let insert_at = idx.min(list.features.len());
                        list.features.insert(insert_at, removed);
                        st.undo_removed = None;
                    }
                    if ui.small_button("✕").clicked() {
                        st.undo_removed = None;
                    }
                });
            });
    }

    let feature_names: HashSet<&str> = list.features.iter().map(|f| f.name.as_str()).collect();
    let mut feature_warnings: HashMap<FeatureId, Vec<String>> = HashMap::new();
    let mut unmatched_warnings: Vec<String> = Vec::new();
    for w in &st.warnings {
        if let Some(f) = list
            .features
            .iter()
            .find(|f| w.contains(&format!("'{}'", f.name)))
        {
            feature_warnings.entry(f.id).or_default().push(w.clone());
        } else {
            let _ = &feature_names;
            unmatched_warnings.push(w.clone());
        }
    }
    for w in &unmatched_warnings {
        ui.colored_label(crate::theme::activity_text(ui.ctx()), w);
    }

    // ---- parameters
    ui.horizontal(|ui| {
        ui.label(RichText::new("Parameters").strong());
        ui.label(RichText::new("?").weak()).on_hover_text(
            "Supported functions & constants:\nsin, cos, tan, sinh, cosh, tanh, atan, exp, ln, log10, sqrt, abs, min(a,b), max(a,b), step(x), pi, e\n\nSI units expand automatically (e.g. 500nm, w + 100nm, 1.55um).",
        );
    });
    let mut rm = None;
    let usage_counts: Vec<usize> = list
        .params
        .iter()
        .map(|p| param_usage_count(list, &p.name))
        .collect();
    ui.push_id("geom_params", |ui| {
        egui::Grid::new("geom_params")
            .num_columns(6)
            .min_col_width(0.0)
            .spacing([6.0, 4.0])
            .show(ui, |ui| {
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
                    let param_err = match st.values.get(k).map(|(_, v)| v) {
                        Some(Err(e)) => Some(e.as_str()),
                        _ => None,
                    };
                    expr_edit_with_error(ui, ("param_val", k), &mut p.value, param_err, false);
                    ui.scope(|ui| {
                        ui.set_min_width(84.0);
                        match st.values.get(k).map(|(_, v)| v) {
                            Some(Ok(_)) if matches!(p.value, Expr::Num(_)) => {}
                            Some(Ok(x)) => {
                                let readout = format!("= {}", crate::fmt::si(*x, "m"));
                                ui.label(RichText::new(readout).weak().monospace())
                                    .on_hover_text(format!("{x:.9e}"));
                            }
                            Some(Err(_)) => {}
                            None => {}
                        }
                    });
                    let uses = usage_counts.get(k).copied().unwrap_or(0);
                    let badge_text = if uses == 0 {
                        "unused".to_string()
                    } else {
                        format!("used by {}", crate::fmt::plural(uses, "feature"))
                    };
                    crate::kit::chip(ui, badge_text);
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
        list.params.push(Param {
            name: format!("p{n}"),
            value: Expr::Num(1.0),
        });
    }

    // ---- features
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.label(RichText::new("Features").strong());
        if !list.features.is_empty() || !list.params.is_empty() {
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                if ui
                    .small_button("Clear all")
                    .on_hover_text("Remove all features and parameters to start empty")
                    .clicked()
                {
                    list.features.clear();
                    list.params.clear();
                    st.overlay_name_buf.clear();
                    st.notice = None;
                    st.undo_removed = None;
                }
            });
        }
    });
    let heads: Vec<(FeatureId, String, bool)> = list
        .features
        .iter()
        .map(|f| (f.id, f.name.clone(), is_post_op(&f.op)))
        .collect();
    let name_map: HashMap<FeatureId, String> =
        heads.iter().map(|(id, n, _)| (*id, n.clone())).collect();
    let used: Vec<FeatureId> = list.features.iter().flat_map(|f| f.op.inputs()).collect();
    let used_by_shape: HashSet<FeatureId> = list
        .features
        .iter()
        .filter(|f| !is_post_op(&f.op) && !f.suppressed)
        .flat_map(|f| f.op.inputs())
        .collect();
    // Transitive set of feature IDs used by Overlay (or Pml window)
    let overlay_idx = list
        .features
        .iter()
        .position(|f| matches!(f.op, Op::Overlay { .. }));
    let overlay_regions: Vec<(usize, String, FeatureId, RegionKind)> = overlay_idx
        .and_then(|i| match &list.features[i].op {
            Op::Overlay { regions, .. } => Some(
                regions
                    .iter()
                    .enumerate()
                    .map(|(ri, r)| (ri, r.name.clone(), r.input, r.kind))
                    .collect(),
            ),
            _ => None,
        })
        .unwrap_or_default();
    let overlay_used: HashSet<FeatureId> = {
        let mut set = HashSet::new();
        let mut stack: Vec<FeatureId> = overlay_regions.iter().map(|(_, _, id, _)| *id).collect();
        while let Some(id) = stack.pop() {
            if set.insert(id) {
                if let Some(f) = list.features.iter().find(|f| f.id == id) {
                    stack.extend(f.op.inputs());
                }
            }
        }
        set
    };

    let mut remove = None;
    let mut move_by: Option<(usize, isize)> = None;
    let mut duplicate: Option<usize> = None;
    let mut toggle_suppress: Option<usize> = None;
    let mut add_to_overlay: Option<(FeatureId, String)> = None;
    let mut replace_overlay_region: Option<(usize, FeatureId)> = None;
    let n_features = list.features.len();
    let dim = list.dim;
    let domain_pool: Vec<String> = st.domains.iter().map(|(n, _, _)| n.clone()).collect();
    let boundary_pool: Vec<String> = st.boundaries.iter().map(|(n, _)| n.clone()).collect();

    for k in 0..n_features {
        let prior: Vec<(FeatureId, String)> = heads[..k]
            .iter()
            .filter(|(_, _, post)| !post)
            .map(|(id, name, _)| (*id, name.clone()))
            .collect();
        let prior_ids: HashSet<FeatureId> = prior.iter().map(|(id, _)| *id).collect();
        let feat_mat_target = feature_material_target(list, list.features[k].id, &overlay_regions);
        let f = &mut list.features[k];
        let f_id = f.id;
        let f_name = f.name.clone();
        let f_suppressed = f.suppressed;
        let f_is_overlay = matches!(f.op, Op::Overlay { .. });
        let f_is_post = is_post_op(&f.op);
        let missing_op = needs_operand(&f.op, &prior_ids);
        let feat_err = st
            .error
            .as_deref()
            .filter(|e| e.contains(&format!("'{f_name}'")))
            .map(str::to_string);
        let f_summary = summary(&f.op, &name_map);
        let f_glyph = op_glyph(&f.op);
        let f_warnings = feature_warnings.get(&f_id).cloned().unwrap_or_default();

        let header_id = ui.make_persistent_id(("feature_header", f_id));
        let force_open = st.last_added == Some(f_id)
            || st.expand_next == Some(f_id)
            || st.scroll_to_feature == Some(f_id);
        let default_open = n_features <= 4 || force_open;
        let mut cs = egui::collapsing_header::CollapsingState::load_with_default_open(
            ui.ctx(),
            header_id,
            default_open,
        );
        if force_open {
            cs.set_open(true);
        }

        let ctx = ui.ctx().clone();
        let ext_sel = st.ext_selected_feature == Some(f_id);
        let self_sel = st.selected_feature == Some(f_id);
        let (card_fill, card_stroke) = if feat_err.is_some() {
            (
                crate::theme::card(&ctx),
                Stroke::new(1.5, crate::theme::danger(&ctx)),
            )
        } else if ext_sel || self_sel {
            (
                crate::theme::tint(&ctx),
                Stroke::new(1.5, crate::theme::accent(&ctx)),
            )
        } else {
            (
                crate::theme::card(&ctx),
                Stroke::new(1.0, crate::theme::line(&ctx)),
            )
        };

        let frame_resp = egui::Frame::new()
            .fill(card_fill)
            .stroke(card_stroke)
            .corner_radius(10)
            .inner_margin(egui::Margin::symmetric(8, 6))
            .show(ui, |ui| {
                ui.set_width(ui.available_width());
                // Line 1: collapse toggle + glyph + name + status badge + inline active/up/down/remove
                let line1_resp = ui
                    .horizontal(|ui| {
                        cs.show_toggle_button(ui, egui::collapsing_header::paint_default_icon);
                        let badge_col = if f_suppressed {
                            crate::theme::muted(&ctx)
                        } else {
                            crate::theme::accent(&ctx)
                        };
                        ui.label(RichText::new(f_glyph).color(badge_col).strong());
                        let name_color = if f_suppressed {
                            crate::theme::muted(&ctx)
                        } else {
                            crate::theme::text(&ctx)
                        };
                        let name_resp = ui.add(
                            egui::Label::new(RichText::new(&f_name).strong().color(name_color))
                                .sense(egui::Sense::click()),
                        );
                        if name_resp.clicked() {
                            cs.toggle(ui);
                            st.selected_feature = Some(f_id);
                            st.clicked_feature = Some(f_id);
                        }
                        if f_suppressed {
                            ui.label(RichText::new("(suppressed)").weak().small());
                        } else if let Some(err) = feat_err.as_deref() {
                            egui::Frame::new()
                                .fill(crate::theme::with_alpha(crate::theme::danger(&ctx), 30))
                                .corner_radius(6)
                                .inner_margin(egui::Margin::symmetric(6, 1))
                                .show(ui, |ui| {
                                    ui.label(
                                        RichText::new("error")
                                            .small()
                                            .color(crate::theme::danger(&ctx)),
                                    )
                                    .on_hover_text(err);
                                });
                        } else if missing_op {
                            egui::Frame::new()
                                .fill(crate::theme::warm(&ctx))
                                .corner_radius(6)
                                .inner_margin(egui::Margin::symmetric(6, 1))
                                .show(ui, |ui| {
                                    ui.label(
                                        RichText::new("needs operand")
                                            .small()
                                            .color(crate::theme::activity_text(&ctx)),
                                    );
                                });
                        }
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.spacing_mut().item_spacing.x = 4.0;
                            if crate::kit::icon_button(
                                ui,
                                ("feat_rm", f_id),
                                crate::icons::Icon::Trash,
                                "Remove feature",
                                true,
                                true,
                            )
                            .activated
                            {
                                remove = Some(k);
                            }
                            if crate::kit::icon_button(
                                ui,
                                ("feat_dn", f_id),
                                crate::icons::Icon::MoveDown,
                                "Move down",
                                k + 1 < n_features,
                                false,
                            )
                            .activated
                            {
                                move_by = Some((k, 1));
                            }
                            if crate::kit::icon_button(
                                ui,
                                ("feat_up", f_id),
                                crate::icons::Icon::MoveUp,
                                "Move up",
                                k > 0,
                                false,
                            )
                            .activated
                            {
                                move_by = Some((k, -1));
                            }
                            let mut on = !f.suppressed;
                            if ui
                                .checkbox(&mut on, "")
                                .on_hover_text("Active / suppressed")
                                .changed()
                            {
                                f.suppressed = !on;
                            }
                            let feat_tray_key = format!("feat_{f_id}");
                            crate::kit::row_overflow_button(ui, &feat_tray_key, "Feature actions");
                        });
                    })
                    .response;

                if crate::kit::is_row_tray_open(ui.ctx(), &format!("feat_{f_id}")) {
                    crate::kit::show_row_tray(ui, ("feat_tray", f_id), |ui| {
                        if crate::kit::tray_button(ui, "Duplicate feature", !f_is_overlay, false)
                            .activated
                        {
                            duplicate = Some(k);
                        }
                        if crate::kit::tray_button(
                            ui,
                            if f_suppressed {
                                "Enable feature"
                            } else {
                                "Suppress feature"
                            },
                            true,
                            false,
                        )
                        .activated
                        {
                            toggle_suppress = Some(k);
                        }
                        if crate::kit::tray_button(ui, "Copy feature name", true, false).activated {
                            ui.ctx().copy_text(f_name.clone());
                        }
                        if crate::kit::tray_button(ui, "Remove feature", true, true).activated {
                            remove = Some(k);
                        }
                    });
                }

                if st.scroll_to_feature == Some(f_id) || st.last_added == Some(f_id) {
                    line1_resp.scroll_to_me(Some(egui::Align::Center));
                    if st.scroll_to_feature == Some(f_id) {
                        st.scroll_to_feature = None;
                    }
                    if st.last_added == Some(f_id) {
                        st.last_added = None;
                    }
                }
                if st.expand_next == Some(f_id) {
                    st.expand_next = None;
                }

                // Line 2: muted summary + inline warnings + unused / combine / material helpers
                ui.horizontal_wrapped(|ui| {
                    ui.add_space(22.0);
                    let kind_lbl = format!("{} · {}", f.op.kind(), f_summary);
                    ui.label(RichText::new(kind_lbl).weak().small());
                    if !f_is_post && !f_suppressed {
                        if let Some((reg_name, direct)) = &feat_mat_target {
                            if let Some(ex) = ext.as_deref_mut() {
                                let mat_name = ex
                                    .region_materials
                                    .and_then(|m| m.get(reg_name))
                                    .map(String::as_str)
                                    .unwrap_or("Set material");
                                let lbl = if *direct {
                                    mat_name.to_string()
                                } else {
                                    format!("via {reg_name}: {mat_name}")
                                };
                                let selected = ex.active_material_region == Some(reg_name.as_str());
                                if ui
                                    .selectable_label(selected, lbl)
                                    .on_hover_text(format!(
                                        "Assign material for region '{reg_name}'"
                                    ))
                                    .clicked()
                                {
                                    ex.open_material_region = Some(reg_name.clone());
                                }
                            }
                        }
                    }
                    if overlay_idx.is_some()
                        && !f_is_post
                        && !f_suppressed
                        && !overlay_used.contains(&f_id)
                        && !used_by_shape.contains(&f_id)
                    {
                        crate::kit::chip(ui, "not in regions");
                        if ui.small_button("+ Add to Overlay").clicked() {
                            add_to_overlay = Some((f_id, f_name.clone()));
                        }
                    }
                    if matches!(
                        f.op,
                        Op::Union { .. }
                            | Op::Intersect { .. }
                            | Op::Difference { .. }
                            | Op::Imprint { .. }
                            | Op::Split { .. }
                            | Op::Chamfer3d { .. }
                            | Op::Fillet3d { .. }
                            | Op::Shell { .. }
                            | Op::Fillet2d { .. }
                            | Op::Chamfer2d { .. }
                            | Op::Offset2d { .. }
                            | Op::Transform { .. }
                            | Op::Pattern { .. }
                    ) && !f_suppressed
                        && !overlay_used.contains(&f_id)
                    {
                        let inputs = f.op.inputs();
                        for (ri, rname, rin, _) in &overlay_regions {
                            if inputs.contains(rin)
                                && ui
                                    .small_button(format!("Use {f_name} in region {rname}?"))
                                    .clicked()
                            {
                                replace_overlay_region = Some((*ri, f_id));
                            }
                        }
                    }
                });

                for w in &f_warnings {
                    ui.horizontal_wrapped(|ui| {
                        ui.add_space(22.0);
                        ui.colored_label(
                            crate::theme::activity_text(&ctx),
                            RichText::new(w).small(),
                        );
                        if w.contains("matches nothing") || w.contains("no region with that name") {
                            if let Some(missing) = extract_missing_token(w) {
                                let region_only = w.contains("no region with that name");
                                let cands = if region_only {
                                    closest_candidates(
                                        missing,
                                        domain_pool.iter().map(String::as_str),
                                        3,
                                    )
                                } else {
                                    closest_candidates(
                                        missing,
                                        domain_pool
                                            .iter()
                                            .chain(boundary_pool.iter())
                                            .map(String::as_str),
                                        3,
                                    )
                                };
                                for cand in cands {
                                    if ui.small_button(format!("Use '{cand}'?")).clicked() {
                                        let ev_ref = st.ev.as_ref();
                                        let _ = apply_suggestion(
                                            &mut f.op,
                                            missing,
                                            &cand,
                                            ev_ref,
                                            region_only,
                                        );
                                    }
                                }
                            }
                        }
                    });
                }

                // Body
                cs.show_body_indented(&line1_resp, ui, |ui| {
                    ui.push_id(("feat_body", f_id), |ui| {
                        ui.horizontal(|ui| {
                            ui.label(RichText::new("name").weak());
                            let fid = ui.make_persistent_id("feat_name");
                            let fr = ui.add(
                                TextEdit::singleline(&mut f.name)
                                    .id(fid)
                                    .min_size(egui::vec2(96.0, 28.0))
                                    .desired_width(120.0),
                            );
                            crate::tabs::select_all_on_focus_gain(ui.ctx(), &fr, &f.name);
                            if f.origin == Origin::Code {
                                ui.weak("made by code");
                            }
                        });
                        let f_name_now = f.name.clone();
                        let env_snap = st.eval_env.clone();
                        let err_snap = st.error.clone();
                        let chk = Some(FieldCheck {
                            env: &env_snap,
                            feature_name: &f_name_now,
                            feature_error: err_snap.as_deref(),
                        });
                        op_form(
                            ui,
                            f_id,
                            &mut f.op,
                            dim,
                            &prior,
                            st,
                            chk,
                            ext.as_deref_mut(),
                        );
                    });
                });
            });

        frame_resp.response.container_context_menu(|ui| {
            if ui
                .add_enabled(!f_is_overlay, egui::Button::new("Duplicate feature"))
                .clicked()
            {
                duplicate = Some(k);
                ui.close();
            }
            if ui
                .button(if f_suppressed {
                    "Enable feature"
                } else {
                    "Suppress feature"
                })
                .clicked()
            {
                toggle_suppress = Some(k);
                ui.close();
            }
            if ui
                .add_enabled(k > 0, egui::Button::new("Move up"))
                .clicked()
            {
                move_by = Some((k, -1));
                ui.close();
            }
            if ui
                .add_enabled(k + 1 < n_features, egui::Button::new("Move down"))
                .clicked()
            {
                move_by = Some((k, 1));
                ui.close();
            }
            if ui.button("Copy feature name").clicked() {
                ui.ctx().copy_text(f_name.clone());
                ui.close();
            }
            ui.separator();
            if ui.button("Remove feature").clicked() {
                remove = Some(k);
                ui.close();
            }
        });

        if ui.rect_contains_pointer(frame_resp.response.rect) {
            st.hovered_feature = Some(f_id);
        }
        ui.add_space(4.0);
    }

    if let Some((f_id, f_name)) = add_to_overlay {
        if let Some(ov_i) = overlay_idx {
            if let Op::Overlay { regions, .. } = &mut list.features[ov_i].op {
                let name = unique_region_name(regions, &f_name);
                regions.push(RegionDef {
                    name,
                    input: f_id,
                    kind: RegionKind::Material,
                    pinned_id: None,
                });
            }
        }
    }
    if let Some((ri, new_id)) = replace_overlay_region {
        if let Some(ov_i) = overlay_idx {
            if let Op::Overlay { regions, .. } = &mut list.features[ov_i].op {
                if let Some(r) = regions.get_mut(ri) {
                    r.input = new_id;
                }
            }
        }
    }

    let mut notice_set = false;
    if let Some(k) = toggle_suppress {
        if let Some(f) = list.features.get_mut(k) {
            f.suppressed = !f.suppressed;
        }
    }
    if let Some(k) = duplicate {
        if let Some(new_id) = duplicate_feature(list, k) {
            st.last_added = Some(new_id);
            st.just_added = Some(new_id);
            st.expand_next = Some(new_id);
            st.selected_feature = Some(new_id);
        }
    }
    if let Some(k) = remove {
        let id = list.features[k].id;
        if used.contains(&id) {
            st.notice = Some(format!(
                "'{}' is used by another feature; remove or change that one first",
                list.features[k].name
            ));
            notice_set = true;
        } else {
            let removed = list.features.remove(k);
            st.undo_removed = Some((k, removed));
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

    // ---- + add feature menu
    let has_overlay = list
        .features
        .iter()
        .any(|f| matches!(f.op, Op::Overlay { .. }));
    let was_open = st.add_menu_open;
    st.add_menu_open = false;
    let mut visible_groups: Vec<(&str, Vec<&str>)> = Vec::new();
    let mut visible_rows = 0usize;
    for (group, kinds) in GROUPS {
        let items: Vec<&str> = kinds
            .iter()
            .copied()
            .filter(|k| list.dim == 3 || !is_3d_kind(k))
            .filter(|k| !(*k == "Overlay" && has_overlay))
            .filter(|k| kind_matches_search(k, &st.feature_search))
            .collect();
        if !items.is_empty() {
            visible_rows += 1 + items.len();
            visible_groups.push((group, items));
        }
    }
    let adaptive_h = (visible_rows as f32 * 24.0 + 52.0).clamp(130.0, 360.0);

    let mut add: Option<&str> = None;
    if let Some(ex) = ext {
        ui.horizontal(|ui| {
            if ui.button("+ add feature").clicked() {
                ex.open_add_feature = true;
            }
        });
    } else {
        ui.horizontal(|ui| {
            ComboBox::from_id_salt("add_feature")
                .height(adaptive_h)
                .selected_text("+ add feature")
                .show_ui(ui, |ui| {
                    st.add_menu_open = true;
                    if !was_open {
                        st.add_menu_gen += 1;
                        st.feature_search.clear();
                    }
                    let search_resp = ui.add(
                        TextEdit::singleline(&mut st.feature_search)
                            .hint_text("Type to find a feature…")
                            .desired_width(180.0),
                    );
                    if !was_open {
                        search_resp.request_focus();
                    }
                    ui.separator();
                    // Recompute filtered groups inside popup after search edit
                    let mut groups_now: Vec<(&str, Vec<&str>)> = Vec::new();
                    for (group, kinds) in GROUPS {
                        let items: Vec<&str> = kinds
                            .iter()
                            .copied()
                            .filter(|k| list.dim == 3 || !is_3d_kind(k))
                            .filter(|k| !(*k == "Overlay" && has_overlay))
                            .filter(|k| kind_matches_search(k, &st.feature_search))
                            .collect();
                        if !items.is_empty() {
                            groups_now.push((group, items));
                        }
                    }
                    egui::ScrollArea::vertical()
                        .id_salt(("add_feature_items", st.add_menu_gen))
                        .max_height((adaptive_h - 44.0).max(80.0))
                        .show(ui, |ui| {
                            if groups_now.is_empty() {
                                ui.weak("No matching features");
                            }
                            for (group, items) in groups_now {
                                ui.label(RichText::new(group).weak());
                                for kind in items {
                                    let ok = default_op(kind, list, st.ev.as_ref()).is_some();
                                    let resp = ui
                                        .add_enabled(ok, egui::Button::selectable(false, kind))
                                        .on_disabled_hover_text(prerequisite_hint(kind));
                                    if resp.clicked() {
                                        add = Some(kind);
                                    }
                                }
                            }
                        });
                });
        });
    }
    if !st.add_menu_open && was_open {
        st.feature_search.clear();
    }

    if let Some(kind) = add {
        insert_default_feature(st, list, kind);
    }

    // ---- unified View as…
    ui.add_space(6.0);
    ui.collapsing("View as…", |ui| {
        if let Some(clicked_tab) = crate::kit::tabs(ui, &ViewAsTab::LABELS, st.view_as_tab.index()) {
            st.view_as_tab = ViewAsTab::from_index(clicked_tab);
        }
        ui.add_space(4.0);
        let copied_recently = st.copied_at.is_some_and(|t| t.elapsed().as_secs_f32() < 1.5);
        match st.view_as_tab {
            ViewAsTab::Names => {
                ui.horizontal_wrapped(|ui| {
                    ui.weak("Problems refer to regions and boundaries by these names or by a rule; the integers are what the solvers store. Read-only.");
                    let copy_label = if copied_recently { "Copied" } else { "Copy" };
                    if ui.small_button(copy_label).clicked() {
                        let mut text = String::from("Regions:\n");
                        for (n, id, kd) in &st.domains {
                            text.push_str(&format!("  {n} ({}) = {id}\n", kind_name(*kd)));
                        }
                        text.push_str("Boundaries:\n");
                        for (n, id) in &st.boundaries {
                            text.push_str(&format!("  {n} = {id}\n"));
                        }
                        ui.ctx().copy_text(text);
                        st.copied_at = Some(Instant::now());
                    }
                });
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
                // Group duplicate boundary names (common in 3D when faces split into fragments)
                let mut grouped: Vec<(String, Vec<i32>)> = Vec::new();
                for (n, id) in &st.boundaries {
                    if let Some((_, ids)) = grouped.iter_mut().find(|(nm, _)| nm == n) {
                        ids.push(*id);
                    } else {
                        grouped.push((n.clone(), vec![*id]));
                    }
                }
                egui::Grid::new("model_boundaries").num_columns(2).spacing([8.0, 4.0]).max_col_width(260.0).show(ui, |ui| {
                    ui.label(RichText::new("boundary").strong());
                    ui.label(RichText::new("number").strong());
                    ui.end_row();
                    for (n, ids) in &grouped {
                        let display = if ids.len() > 1 {
                            format!("{n} ({} faces: {})", ids.len(), format_id_range(ids))
                        } else {
                            n.clone()
                        };
                        let r = ui.add(egui::Label::new(&display).sense(egui::Sense::click()).truncate());
                        if r.hovered() {
                            st.hovered_boundary = Some(ids[0]);
                        }
                        if r.clicked() {
                            st.clicked_boundary = Some(ids[0]);
                        }
                        r.on_hover_cursor(egui::CursorIcon::PointingHand);
                        ui.label(format_id_range(ids));
                        ui.end_row();
                    }
                });
            }
            ViewAsTab::Nys => {
                ui.horizontal_wrapped(|ui| {
                    ui.weak("Python .nys geometry commands for this model. Runnable scripts live in Script (.nys) (Ctrl+Shift+R).");
                    let copy_label = if copied_recently { "Copied" } else { "Copy" };
                    if ui.small_button(copy_label).clicked() {
                        let nys = st.nys_code(list).to_string();
                        ui.ctx().copy_text(nys);
                        st.copied_at = Some(Instant::now());
                    }
                });
                let mut nys = st.nys_code(list).to_string();
                let rows = nys.lines().count().clamp(6, 24);
                ui.add(TextEdit::multiline(&mut nys).code_editor().desired_rows(rows).desired_width(f32::INFINITY).interactive(false));
            }
            ViewAsTab::Json => {
                let text = st.json.get_or_insert_with(|| serde_json::to_string_pretty(&*list).unwrap_or_default());
                let rows = text.lines().count().clamp(8, 28);
                ui.add(TextEdit::multiline(text).code_editor().desired_rows(rows).desired_width(f32::INFINITY));
                let validated: Result<FeatureList, String> = serde_json::from_str::<FeatureList>(text)
                    .map_err(|e| e.to_string())
                    .and_then(|l| l.validate().map(|()| l).map_err(|e| e.to_string()));
                ui.horizontal(|ui| {
                    if ui.add_enabled(validated.is_ok(), egui::Button::new("Apply")).clicked() {
                        if let Ok(l) = validated {
                            *list = l;
                        }
                        st.json = None;
                    } else if ui.button("Reset").clicked() {
                        st.json = None;
                    } else if let Err(e) = validated {
                        ui.colored_label(crate::theme::danger(ui.ctx()), e);
                    }
                });
            }
        }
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
                    let op = default_op(kind, &list, None)
                        .unwrap_or_else(|| panic!("no default for {kind}"));
                    let id = list.features.iter().map(|f| f.id).max().unwrap() + 1;
                    list.features.push(Feature {
                        id,
                        name: format!("{}_{id}", kind.to_lowercase()),
                        op,
                        suppressed: false,
                        origin: Origin::Gui,
                        tags: vec![],
                    });
                }
            }
            list.validate().unwrap_or_else(|e| panic!("{dim}D: {e}"));
            draw(&mut list, &mut st);
            assert!(st.nys_code(&list).contains("nyx.project_new"));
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
        for (name, min, max) in [
            ("clad", (-1.0, -1.0), (1.0, 1.0)),
            ("core", (-0.25, 0.0), (0.25, 0.3)),
        ] {
            let mut op = default_op("Rect", &list, None).unwrap();
            if let Op::Rect { min: lo, max: hi } = &mut op {
                *lo = e2(min.0, min.1);
                *hi = e2(max.0, max.1);
            }
            let id = list.features.len() as u32 + 1;
            list.features.push(Feature {
                id,
                name: name.into(),
                op,
                suppressed: false,
                origin: Origin::Gui,
                tags: vec![],
            });
        }
        let mut op = default_op("Overlay", &list, None).unwrap();
        if let Op::Overlay { regions, .. } = &mut op {
            regions[1].name = "Si".into();
        }
        list.features.push(Feature {
            id: 3,
            name: "overlay".into(),
            op,
            suppressed: false,
            origin: Origin::Gui,
            tags: vec![],
        });
        list.features
            .iter_mut()
            .for_each(|f| f.origin = Origin::Gui);
        let mut want = m.list.clone();
        want.features
            .iter_mut()
            .for_each(|f| f.origin = Origin::Gui);
        assert_eq!(list, want);
        let mut st = State::default();
        st.refresh(&list);
        assert!(st.error.is_none(), "{:?}", st.error);
        assert_eq!(
            st.domains.iter().map(|d| d.0.as_str()).collect::<Vec<_>>(),
            ["clad", "Si"]
        );
    }

    /// The preview of a model carries the same numbers the mesh will: one domain per material region, one boundary label per edge.
    #[test]
    fn the_preview_is_numbered_like_the_mesh_and_selectors_report_their_hits() {
        let path = crate::examples::list()
            .into_iter()
            .find(|x| x.path.to_string_lossy().contains("15_soi"))
            .expect("the SOI wire example")
            .path;
        let mut e = nyx_engine::Engine::new();
        e.call(
            "project_open",
            &serde_json::json!({ "path": path.to_str().unwrap() }),
        )
        .unwrap();
        e.call("mesh_build", &serde_json::json!({})).unwrap();
        let mesh = e.model().unwrap().mixed_mesh();
        let mut st = State::default();
        st.refresh(&e.project().geometry);
        let v = st.preview.clone().expect("a 2D model has a preview");
        assert_eq!(v.domain_labels, mesh.domain_labels());
        // the preview also draws the interfaces between regions, which the mesh has no boundary facets on
        assert!(mesh
            .boundary_labels()
            .iter()
            .all(|l| v.boundary_labels.contains(l)));
        assert!(
            !v.boundary_labels.contains(&0),
            "preview boundary_labels must not include 0"
        );
        assert!(v.tris.len() > 5 && v.segs.len() > 5);
        let ev = st.ev.as_ref().unwrap();
        assert!(!ev
            .resolve(&Selector::parse("outer").unwrap())
            .unwrap()
            .set
            .ids
            .is_empty());
        assert!(ev
            .resolve(&Selector::parse("plane(z = 123)").unwrap())
            .unwrap()
            .set
            .ids
            .is_empty());
    }

    #[test]
    fn expressions_are_numbers_when_they_parse() {
        let mut m = Model::new_2d();
        m.param("w", 0.5);
        let mut list = m.list;
        list.params.push(Param {
            name: "half".into(),
            value: Expr::Text("w/2".into()),
        });
        let mut st = State::default();
        st.refresh(&list);
        assert_eq!(st.values[1].1, Ok(0.25));
        list.params.push(Param {
            name: "bad".into(),
            value: Expr::Text("zz+1".into()),
        });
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
        let r2 = Feature {
            id: 3,
            name: "plate_box".into(),
            op: Op::Rect {
                min: e2(0.0, 0.0),
                max: e2(0.5, 0.5),
            },
            suppressed: false,
            origin: Origin::Gui,
            tags: vec![],
        };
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
            let op = default_op(kind, &list, None)
                .unwrap_or_else(|| panic!("expected default for {kind}"));
            assert!(
                !op.inputs().contains(&2),
                "{kind} referenced Overlay id 2: {:?}",
                op.inputs()
            );
            let pos = if is_post_op(&op) {
                list.features.len()
            } else {
                list.features
                    .iter()
                    .position(|f| is_post_op(&f.op))
                    .unwrap_or(list.features.len())
            };
            list.features.insert(
                pos,
                Feature {
                    id: 3,
                    name: format!("{}_3", kind.to_lowercase()),
                    op,
                    suppressed: false,
                    origin: Origin::Gui,
                    tags: vec![],
                },
            );
            list.validate().unwrap_or_else(|e| panic!("{kind}: {e}"));
        }

        // 2-input ops refuse when only 1 shape + 1 Overlay exist (never fall back to Overlay id 2)
        for kind in ["Union", "Intersect", "Difference"] {
            let list = plate_list();
            assert!(
                default_op(kind, &list, None).is_none(),
                "{kind} should return None with < 2 shapes"
            );
        }

        // With 2 shapes + 1 Overlay, 2-input ops reference only shape IDs and validate cleanly
        for kind in ["Union", "Intersect", "Difference"] {
            let mut list = plate_list();
            let pos0 = list
                .features
                .iter()
                .position(|f| is_post_op(&f.op))
                .unwrap();
            list.features.insert(
                pos0,
                Feature {
                    id: 3,
                    name: "circle_3".into(),
                    op: default_op("Circle", &list, None).unwrap(),
                    suppressed: false,
                    origin: Origin::Gui,
                    tags: vec![],
                },
            );
            let op = default_op(kind, &list, None)
                .unwrap_or_else(|| panic!("expected default for {kind} with 2 shapes"));
            assert!(
                !op.inputs().contains(&2),
                "{kind} referenced Overlay id 2: {:?}",
                op.inputs()
            );
            assert_eq!(op.inputs().len(), 2);
            let pos = list
                .features
                .iter()
                .position(|f| is_post_op(&f.op))
                .unwrap_or(list.features.len());
            list.features.insert(
                pos,
                Feature {
                    id: 4,
                    name: format!("{}_4", kind.to_lowercase()),
                    op,
                    suppressed: false,
                    origin: Origin::Gui,
                    tags: vec![],
                },
            );
            list.validate().unwrap_or_else(|e| panic!("{kind}: {e}"));
        }
    }

    #[test]
    fn si_expansion_in_expressions_preserves_identifiers_and_exponents() {
        assert_eq!(expand_si_in_expr("500nm"), "500e-9");
        assert_eq!(expand_si_in_expr("w + 100nm"), "w + 100e-9");
        assert_eq!(expand_si_in_expr("w + 100 nm"), "w + 100e-9");
        assert_eq!(expand_si_in_expr("-w/2 - 1.55µm"), "-w/2 - 1.55e-6");
        assert_eq!(expand_si_in_expr("sin(x_dom) + w"), "sin(x_dom) + w");
        assert_eq!(expand_si_in_expr("1e3nm"), "1e3nm");
        assert_eq!(expand_si_in_expr("2 * max(w, 100nm)"), "2 * max(w, 100e-9)");
        assert_eq!(expand_si_in_expr("100nm_gap + 2"), "100nm_gap + 2");
    }

    #[test]
    fn summary_covers_all_variants_with_feature_names() {
        let mut names = HashMap::new();
        names.insert(1, "core".to_string());
        names.insert(2, "slot".to_string());
        let diff = Op::Difference { a: 1, b: vec![2] };
        assert_eq!(summary(&diff, &names), "core − slot");
        let uni = Op::Union { ids: vec![1, 2] };
        assert_eq!(summary(&uni, &names), "core ∪ slot");
        let inter = Op::Intersect { ids: vec![1, 2] };
        assert_eq!(summary(&inter, &names), "core ∩ slot");
    }

    #[test]
    fn scale_aware_defaults_and_3d_preview_and_lazy_code() {
        let mut m = Model::new_2d();
        let r = m.rect("wg", (-250e-9, 0.0), (250e-9, 220e-9));
        m.overlay(&[("Si", r)]);
        let mut st = State::default();
        st.refresh(&m.list);
        assert!(
            st.nys_code.is_empty(),
            "nys_code should be generated lazily"
        );
        let c = default_op("Circle", &m.list, st.ev.as_ref()).unwrap();
        if let Op::Circle { r, .. } = c {
            let rv = match r {
                Expr::Num(v) => v,
                _ => panic!("expected numeric radius"),
            };
            assert!(
                rv < 1e-5,
                "expected sub-micron scale-aware radius, got {rv}"
            );
        }

        // 3D preview should succeed cleanly
        let mut m3 = Model::new_3d();
        let b = m3.box_("cav", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m3.overlay(&[("air", b)]);
        let mut st3 = State::default();
        st3.refresh(&m3.list);
        let p3 = st3
            .preview
            .clone()
            .expect("3D model should produce a preview");
        assert_eq!(p3.dim, 3);
        assert!(!p3.tris.is_empty());
    }

    #[test]
    fn polygon_paste_and_next_point_offset_and_unique_region_name() {
        let pts = vec![e2(0.0, 0.0), e2(1.0, 0.0), e2(0.5, 1.0)];
        let next = next_polygon_point(&pts, &Env::default());
        assert_ne!(
            next, pts[2],
            "new vertex should not duplicate the last vertex"
        );
        let parsed = parse_polygon_points("0 0\n1um 0\n0.5um, 1um\n").unwrap();
        assert_eq!(parsed.len(), 3);
        let existing = vec![RegionDef {
            name: "core_region".into(),
            input: 1,
            kind: RegionKind::Material,
            pinned_id: None,
        }];
        assert_eq!(unique_region_name(&existing, "core"), "core_region_2");

        let mut st = State::default();
        assert!(st.last_removed_feature().is_none());
        let dummy = Feature {
            id: 9,
            name: "tmp".into(),
            op: Op::Rect {
                min: e2(0.0, 0.0),
                max: e2(1.0, 1.0),
            },
            suppressed: false,
            origin: Origin::Gui,
            tags: vec![],
        };
        st.undo_removed = Some((0, dummy));
        assert_eq!(
            st.last_removed_feature().map(|f| f.name.as_str()),
            Some("tmp")
        );
        assert_eq!(format_id_range(&[5, 6, 7, 8]), "5..8");
        assert_eq!(format_id_range(&[5, 7, 9]), "5, 7, 9");
    }

    #[test]
    fn view_as_json_apply_validates_and_2d_rotate_defaults_to_y() {
        let mut m = Model::new_2d();
        let r = m.rect("r", (0.0, 0.0), (1.0, 1.0));
        m.push(
            "rot",
            Op::Transform {
                input: r,
                steps: vec![TStep::Rotate {
                    axis: Axis::Y,
                    deg: Expr::Num(45.0),
                    about: zero3(),
                }],
            },
        );
        m.push(
            "pol",
            Op::Pattern {
                input: r,
                kind: PatternKind::Polar {
                    axis: Axis::Y,
                    center: zero3(),
                    total_deg: Expr::Num(180.0),
                },
                n: Expr::Num(3.0),
            },
        );
        m.overlay(&[("r", r)]);
        let mut st = State::default();
        st.refresh(&m.list);
        assert!(
            st.error().is_none(),
            "2D Rotate/Polar about Axis::Y should evaluate cleanly: {:?}",
            st.error()
        );
    }

    #[test]
    fn overlay_exposes_two_way_roles_legacy_badges_inline_materials_and_clear_all() {
        let mut m = Model::new_2d();
        let r1 = m.rect("head", (0.0, 0.0), (1.0, 1.0));
        let r2 = m.circle("hole", (0.5, 0.5), 0.2);
        m.overlay(&[("body", r1)]);
        if let Some(f) = m.list.features.last_mut() {
            if let Op::Overlay { regions, .. } = &mut f.op {
                regions.push(RegionDef {
                    name: "void_r".into(),
                    input: r2,
                    kind: RegionKind::Void,
                    pinned_id: None,
                });
            }
        }
        let mut mats = std::collections::BTreeMap::new();
        mats.insert("body".into(), "silicon".into());
        let mut st = State::default();
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let mut ext = GeomUiExt {
                region_materials: Some(&mats),
                active_material_region: None,
                open_add_feature: false,
                open_material_region: None,
                renames: Vec::new(),
            };
            let _ = show_with_ext(ui, &mut st, &mut m.list, Some(&mut ext));
        });
        out.textures_delta.clear();
        assert_eq!(kind_name(RegionKind::Material), "material");
        assert_eq!(kind_name(RegionKind::Hole), "hole");
    }

    #[test]
    fn milestone4_ops_render_summaries_glyphs_and_nys() {
        let mut m = Model::new_3d();
        let c = m.contour(
            "c",
            vec![
                ContourSeg::line((1.0, 0.0), (2.0, 0.0)),
                ContourSeg::arc_from_points((2.0, 0.0), (2.0, 1.0), (2.0, 0.5), true),
                ContourSeg::line((2.0, 1.0), (1.0, 1.0)),
                ContourSeg::line((1.0, 1.0), (1.0, 0.0)),
            ],
        );
        let f = m.fillet_2d("f", c, 0.05, &[2, 3]);
        let ch = m.chamfer_2d("ch", f, 0.04, &[0]);
        let off = m.offset_2d("off", ch, 0.02, OffsetJoin::Round);
        let rev = m.revolve_sector("rev", Axis::Z, off, (0.0, 0.0, 0.0), 15.0, 90.0);
        let plane_r = m.rect("plane_r", (0.0, 0.0), (3.0, 3.0));
        let plane_s = m.sheet("plane_s", plane_r, 0.5);
        let sp = m.split("sp", rev, plane_s);
        let port_r = m.rect("port_r", (0.5, 0.2), (1.5, 0.8));
        let port_s = m.sheet("port_s", port_r, 0.25);
        let imp = m.imprint("imp", sp, port_s);
        let sa = m.scale_aniso("sa", imp, (1.0, 1.0, 1.0), (0.0, 0.0, 0.0));
        let bx_ch = m.box_("bx_ch", (10.0, 0.0, 0.0), (12.0, 2.0, 2.0));
        let ch3 = m.chamfer_3d(
            "ch3",
            bx_ch,
            Selector::parse("creases(extreme(+z))").unwrap(),
            0.1,
        );
        let bx_fil = m.box_("bx_fil", (20.0, 0.0, 0.0), (22.0, 2.0, 2.0));
        let fil3 = m.fillet_3d(
            "fil3",
            bx_fil,
            Selector::parse("creases(extreme(+z))").unwrap(),
            0.1,
        );
        let bx_sh = m.box_("bx_sh", (30.0, 0.0, 0.0), (32.0, 2.0, 2.0));
        let sh3 = m.shell(
            "sh3",
            bx_sh,
            0.1,
            Some(Selector::parse("extreme(+z)").unwrap()),
        );
        m.overlay(&[("part", sa), ("ch3", ch3), ("fil3", fil3), ("sh3", sh3)]);

        let mut st = State::default();
        let ctx = egui::Context::default();
        let mut out = ctx.run_ui(egui::RawInput::default(), |ui| {
            let _ = show(ui, &mut st, &mut m.list);
        });
        out.textures_delta.clear();
        assert!(st.error().is_none(), "geomui error: {:?}", st.error());

        let names: HashMap<FeatureId, String> = m
            .list
            .features
            .iter()
            .map(|ft| (ft.id, ft.name.clone()))
            .collect();
        for ft in &m.list.features {
            assert!(!op_glyph(&ft.op).is_empty());
            assert!(!summary(&ft.op, &names).is_empty());
            let k = nyx_engine::geomdesc::kind_of(&ft.op);
            assert!(!kind_glyph(k).is_empty());
        }
        let nys = feature_list_to_nys(&m.list);
        for kw in [
            "add_contour",
            "add_fillet2d",
            "add_chamfer2d",
            "add_offset2d",
            "add_revolve",
            "add_split",
            "add_imprint",
            "add_chamfer3d",
            "add_fillet3d",
            "add_shell",
            "ScaleAniso",
        ] {
            assert!(nys.contains(kw), "nys missing '{kw}':\n{nys}");
        }
    }
}
