// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The `figure` command (ADR 99): renders pre-solve CAD/B-rep geometry (`source = "geometry"`), pre-solve meshes (`source = "mesh"`),
//! or solved modes and 3D fields (`source = "result"`), written as SVG/PNG or returned via the `InlineImage` side-channel with a compact
//! spatial manifest. The drawing lives in `nyx_analysis::figure`, which names no physics.

use crate::engine::{Engine, InlineImage};
use crate::meshing::MeshedModel;
use crate::project::Project;
use geom::eval::{Evaluated, Evaluator, Tier};
use geom::labels::LabelMap;
use geom::model::RegionKind;
use geom::select::{EntityKind, Selector};
use nyx_analysis::canvas::Canvas;
use nyx_analysis::figure::{
    geometry_figure, mesh_figure_on_mixed, mode_figure_on_mixed, Camera3d, ClipBox, Cmap, EdgeMode, FigureFocus,
    FigureOptions, Kind, OverlayKind, OverlayTag, PlaneSpec,
};
use nyx_physics::{BcSpec, Error, LabelResolver, Scalar, SolveResult};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

const MAX_INLINE_PIXELS: usize = 1_048_576;
const MAX_INLINE_BYTES: usize = 128 * 1024;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FigureSource {
    Result,
    Mesh,
    Geometry,
}

impl FigureSource {
    fn as_str(self) -> &'static str {
        match self {
            FigureSource::Result => "result",
            FigureSource::Mesh => "mesh",
            FigureSource::Geometry => "geometry",
        }
    }
}

fn numbers(a: &Value, k: &str) -> Result<Option<Vec<f64>>, Error> {
    match a.get(k) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Array(v)) => v
            .iter()
            .map(|x| {
                x.as_f64()
                    .filter(|n| n.is_finite())
                    .ok_or_else(|| Error::invalid(format!("`{k}` must be a list of finite numbers")))
            })
            .collect::<Result<Vec<_>, _>>()
            .map(Some),
        Some(_) => Err(Error::invalid(format!("`{k}` must be a list of numbers"))),
    }
}

fn whole(a: &Value, k: &str) -> Result<Option<usize>, Error> {
    match a.get(k) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => v
            .as_u64()
            .map(|x| Some(x as usize))
            .ok_or_else(|| Error::invalid(format!("`{k}` must be a non-negative integer (>= 0)"))),
    }
}

fn real(a: &Value, k: &str) -> Result<Option<f64>, Error> {
    match a.get(k) {
        None | Some(Value::Null) => Ok(None),
        Some(v) => v
            .as_f64()
            .filter(|n| n.is_finite())
            .map(Some)
            .ok_or_else(|| Error::invalid(format!("`{k}` must be a finite number"))),
    }
}

fn opt_real_val(v: Option<&Value>, what: &str) -> Result<Option<f64>, Error> {
    match v {
        None | Some(Value::Null) => Ok(None),
        Some(x) => x
            .as_f64()
            .filter(|n| n.is_finite())
            .map(Some)
            .ok_or_else(|| Error::invalid(format!("`{what}` must be a finite number or null"))),
    }
}

fn vec3(v: &Value, what: &str) -> Result<[f64; 3], Error> {
    let arr = v.as_array().ok_or_else(|| Error::invalid(format!("`{what}` must be [x, y, z]")))?;
    if arr.len() != 3 {
        return Err(Error::invalid(format!("`{what}` must have 3 numbers [x, y, z]")));
    }
    let mut out = [0.0; 3];
    for i in 0..3 {
        out[i] = arr[i]
            .as_f64()
            .filter(|n| n.is_finite())
            .ok_or_else(|| Error::invalid(format!("`{what}` entries must be finite numbers")))?;
    }
    Ok(out)
}

fn parse_axis_char(s: &str) -> Result<(char, usize), Error> {
    match s.trim().to_ascii_lowercase().as_str() {
        "x" => Ok(('x', 0)),
        "y" => Ok(('y', 1)),
        "z" => Ok(('z', 2)),
        other => Err(Error::invalid(format!("plane `axis` must be 'x', 'y' or 'z', not '{other}'"))),
    }
}

fn parse_plane(args: &Value, at_fallback: Option<f64>, lo: [f64; 3], hi: [f64; 3]) -> Result<Option<PlaneSpec>, Error> {
    match args.get("plane") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) => {
            let (axis, idx) = parse_axis_char(s)?;
            let at = at_fallback.unwrap_or(0.5 * (lo[idx] + hi[idx]));
            Ok(Some(PlaneSpec::Axis { axis, at }))
        }
        Some(Value::Object(m)) => {
            if let Some(ax_val) = m.get("axis") {
                let s = ax_val.as_str().ok_or_else(|| Error::invalid("`plane.axis` must be 'x', 'y' or 'z'"))?;
                let (axis, idx) = parse_axis_char(s)?;
                let at = opt_real_val(m.get("at"), "plane.at")?
                    .unwrap_or_else(|| at_fallback.unwrap_or(0.5 * (lo[idx] + hi[idx])));
                return Ok(Some(PlaneSpec::Axis { axis, at }));
            }
            let orig_val = m
                .get("origin")
                .or_else(|| m.get("point"))
                .ok_or_else(|| Error::invalid("`plane` object requires either `axis` or `origin` and `normal`"))?;
            let norm_val = m
                .get("normal")
                .ok_or_else(|| Error::invalid("general `plane` object requires `normal: [nx, ny, nz]`"))?;
            let origin = vec3(orig_val, "plane.origin")?;
            let normal = vec3(norm_val, "plane.normal")?;
            if normal[0].powi(2) + normal[1].powi(2) + normal[2].powi(2) <= 1e-30 {
                return Err(Error::invalid("`plane.normal` must be non-zero"));
            }
            Ok(Some(PlaneSpec::General { origin, normal }))
        }
        Some(_) => Err(Error::invalid("`plane` must be `{axis, at}` or `{origin, normal}`")),
    }
}

fn parse_clip(args: &Value) -> Result<Option<ClipBox>, Error> {
    match args.get("clip") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::Array(arr)) => {
            if arr.len() != 6 {
                return Err(Error::invalid("`clip` array must be [xmin, xmax, ymin, ymax, zmin, zmax]"));
            }
            let cb = ClipBox {
                xmin: opt_real_val(arr.first(), "clip[0]")?,
                xmax: opt_real_val(arr.get(1), "clip[1]")?,
                ymin: opt_real_val(arr.get(2), "clip[2]")?,
                ymax: opt_real_val(arr.get(3), "clip[3]")?,
                zmin: opt_real_val(arr.get(4), "clip[4]")?,
                zmax: opt_real_val(arr.get(5), "clip[5]")?,
            };
            check_clip_bounds(&cb)?;
            Ok(Some(cb))
        }
        Some(Value::Object(m)) => {
            let mut cb = ClipBox {
                xmin: opt_real_val(m.get("xmin").or_else(|| m.get("x_min")), "clip.xmin")?,
                xmax: opt_real_val(m.get("xmax").or_else(|| m.get("x_max")), "clip.xmax")?,
                ymin: opt_real_val(m.get("ymin").or_else(|| m.get("y_min")), "clip.ymin")?,
                ymax: opt_real_val(m.get("ymax").or_else(|| m.get("y_max")), "clip.ymax")?,
                zmin: opt_real_val(m.get("zmin").or_else(|| m.get("z_min")), "clip.zmin")?,
                zmax: opt_real_val(m.get("zmax").or_else(|| m.get("z_max")), "clip.zmax")?,
            };
            for (k, lo_ref, hi_ref) in [
                ("x", &mut cb.xmin, &mut cb.xmax),
                ("y", &mut cb.ymin, &mut cb.ymax),
                ("z", &mut cb.zmin, &mut cb.zmax),
            ] {
                if let Some(v) = m.get(k) {
                    let pair = v.as_array().ok_or_else(|| Error::invalid(format!("`clip.{k}` must be [min, max]")))?;
                    if pair.len() != 2 {
                        return Err(Error::invalid(format!("`clip.{k}` must have 2 elements [min, max]")));
                    }
                    if let Some(a) = opt_real_val(pair.first(), k)? {
                        *lo_ref = Some(a);
                    }
                    if let Some(b) = opt_real_val(pair.get(1), k)? {
                        *hi_ref = Some(b);
                    }
                }
            }
            check_clip_bounds(&cb)?;
            Ok(Some(cb))
        }
        Some(_) => Err(Error::invalid("`clip` must be an object `{xmin, xmax, ymin, ymax, zmin, zmax}`")),
    }
}

fn check_clip_bounds(cb: &ClipBox) -> Result<(), Error> {
    for (name, lo, hi) in [("x", cb.xmin, cb.xmax), ("y", cb.ymin, cb.ymax), ("z", cb.zmin, cb.zmax)] {
        if let (Some(a), Some(b)) = (lo, hi) {
            if a >= b {
                return Err(Error::invalid(format!("`clip`: {name}min ({a}) must be smaller than {name}max ({b})")));
            }
        }
    }
    Ok(())
}

fn parse_camera(args: &Value) -> Result<Camera3d, Error> {
    let mut cam = Camera3d::default();
    match args.get("camera") {
        None | Some(Value::Null) => Ok(cam),
        Some(Value::Array(arr)) => {
            if arr.len() != 2 {
                return Err(Error::invalid("`camera` array must be [azimuth_deg, elevation_deg]"));
            }
            cam.azimuth_deg = arr[0]
                .as_f64()
                .filter(|n| n.is_finite())
                .ok_or_else(|| Error::invalid("`camera[0]` must be a finite number"))?;
            cam.elevation_deg = arr[1]
                .as_f64()
                .filter(|n| n.is_finite())
                .ok_or_else(|| Error::invalid("`camera[1]` must be a finite number"))?;
            Ok(cam)
        }
        Some(Value::Object(m)) => {
            if let Some(az) = opt_real_val(m.get("azimuth_deg").or_else(|| m.get("azimuth")), "camera.azimuth_deg")? {
                cam.azimuth_deg = az;
            }
            if let Some(el) =
                opt_real_val(m.get("elevation_deg").or_else(|| m.get("elevation")), "camera.elevation_deg")?
            {
                cam.elevation_deg = el;
            }
            Ok(cam)
        }
        Some(_) => Err(Error::invalid("`camera` must be `{azimuth_deg, elevation_deg}`")),
    }
}

#[allow(clippy::too_many_arguments)]
fn resolve_periodic_shift_and_phase(
    engine: &Engine,
    physics: &str,
    model: &MeshedModel,
    mixed_mesh: &femcore::mesh::MixedDiscretisation,
    result: &SolveResult,
    first_mode_1based: usize,
    explicit_shift: Option<[f64; 3]>,
    explicit_phase: Option<f64>,
) -> ([f64; 3], f64) {
    let shift = explicit_shift.unwrap_or_else(|| {
        let pairs = model.evaluated().periodic_pairs();
        let chosen = pairs
            .iter()
            .find(|p| {
                let n = (p.translation[0].powi(2) + p.translation[1].powi(2) + p.translation[2].powi(2)).sqrt();
                n > 0.0 && p.translation[1].abs() > 0.9 * n
            })
            .or_else(|| {
                pairs
                    .iter()
                    .find(|p| p.translation[0].powi(2) + p.translation[1].powi(2) + p.translation[2].powi(2) > 0.0)
            });
        if let Some(pair) = chosen {
            let t = pair.translation;
            // Orient along + of dominant axis so y-periodic tiling advances in +y
            let dom = if t[1].abs() >= t[0].abs() && t[1].abs() >= t[2].abs() {
                t[1]
            } else if t[0].abs() >= t[2].abs() {
                t[0]
            } else {
                t[2]
            };
            if dom < 0.0 {
                [-t[0], -t[1], -t[2]]
            } else {
                t
            }
        } else {
            let (lo, hi) = mixed_mesh.bbox();
            [0.0, (hi[1] - lo[1]).max(0.0), 0.0]
        }
    });

    if let Some(ph) = explicit_phase {
        return (shift, ph);
    }

    let lambda = (shift[0].powi(2) + shift[1].powi(2) + shift[2].powi(2)).sqrt();
    let exact_scalar = |name: &str| -> Option<f64> {
        result
            .scalars
            .iter()
            .find(|(n, _)| n == name)
            .and_then(|(_, v)| if let Scalar::Num(x) = v { Some(*x) } else { None })
    };

    // 1. SolveResult scalar `phase N (rad)`
    if let Some(ph) = exact_scalar(&format!("phase {first_mode_1based} (rad)")) {
        return (shift, ph);
    }
    // 2. SolveResult scalar `k_y re N (rad/m) * Lambda`
    if let Some(ky) = exact_scalar(&format!("k_y re {first_mode_1based} (rad/m)")) {
        return (shift, ky * lambda);
    }
    // 3. Periodic BC `phase` on the physics problem
    if let Some(spec) = engine.project.spec(physics) {
        let facet_centroid = |labels: &[i32]| -> Option<[f64; 3]> {
            let mut sum = [0.0; 3];
            let mut cnt = 0usize;
            for f in 0..mixed_mesh.n_facets() {
                if labels.contains(&mixed_mesh.facet_labels[f]) {
                    for &v in mixed_mesh.facet(f) {
                        let p = mixed_mesh.point(v as usize);
                        for k in 0..mixed_mesh.dim.min(3) {
                            sum[k] += p[k];
                        }
                        cnt += 1;
                    }
                }
            }
            (cnt > 0).then(|| [sum[0] / cnt as f64, sum[1] / cnt as f64, sum[2] / cnt as f64])
        };

        let mut best_bc_phase: Option<(f64, f64)> = None;
        for bc in spec.bcs.iter().filter(|b| b.kind == "periodic") {
            let raw_phase = bc.params.get("phase").and_then(Value::as_f64).unwrap_or(0.0);
            let dest_sel = bc.params.get("dest").and_then(Value::as_str);
            if let (Ok(src_l), Some(Ok(dst_l))) = (model.boundaries(&bc.on), dest_sel.map(|d| model.boundaries(d))) {
                if let (Some(cs), Some(cd)) = (facet_centroid(&src_l), facet_centroid(&dst_l)) {
                    let d = [cd[0] - cs[0], cd[1] - cs[1], cd[2] - cs[2]];
                    let dot = d[0] * shift[0] + d[1] * shift[1] + d[2] * shift[2];
                    let align = dot.abs();
                    let signed_ph = if dot < 0.0 { -raw_phase } else { raw_phase };
                    if best_bc_phase.is_none_or(|(best_align, _)| align > best_align) {
                        best_bc_phase = Some((align, signed_ph));
                    }
                    continue;
                }
            }
            if best_bc_phase.is_none() {
                best_bc_phase = Some((0.0, raw_phase));
            }
        }
        if let Some((_, ph)) = best_bc_phase {
            return (shift, ph);
        }
    }

    (shift, 0.0)
}

fn parse_focus(args: &Value) -> Result<Option<FigureFocus>, Error> {
    match args.get("focus") {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) => {
            let t = s.trim();
            if t.is_empty() {
                return Err(Error::invalid("`focus` cannot be empty"));
            }
            if t.eq_ignore_ascii_case("all") {
                Ok(None)
            } else {
                Ok(Some(FigureFocus { target: Some(t.to_string()), bounds: None, markers: Vec::new() }))
            }
        }
        Some(Value::Object(m)) => {
            let target = match m.get("target") {
                None | Some(Value::Null) => None,
                Some(Value::String(s)) => {
                    let t = s.trim();
                    if t.is_empty() {
                        return Err(Error::invalid("`focus.target` cannot be empty"));
                    }
                    if t.eq_ignore_ascii_case("all") {
                        None
                    } else {
                        Some(t.to_string())
                    }
                }
                Some(_) => return Err(Error::invalid("`focus.target` must be text")),
            };
            let bounds = match m.get("bounds") {
                None | Some(Value::Null) => None,
                Some(Value::Array(arr)) => {
                    if arr.len() != 6 {
                        return Err(Error::invalid("`focus.bounds` must be [xmin, xmax, ymin, ymax, zmin, zmax]"));
                    }
                    let mut b = [0.0_f64; 6];
                    for (i, item) in arr.iter().enumerate() {
                        b[i] = item
                            .as_f64()
                            .filter(|n| n.is_finite())
                            .ok_or_else(|| Error::invalid("`focus.bounds` entries must be finite numbers"))?;
                    }
                    if b[0] > b[1] || b[2] > b[3] || b[4] > b[5] || (b[1] <= b[0] && b[3] <= b[2] && b[5] <= b[4]) {
                        return Err(Error::invalid(
                            "`focus.bounds` must have min <= max on every axis and non-zero extent",
                        ));
                    }
                    Some(b)
                }
                Some(_) => return Err(Error::invalid("`focus.bounds` must be [xmin, xmax, ymin, ymax, zmin, zmax]")),
            };
            if target.is_none() && bounds.is_none() {
                Ok(None)
            } else {
                Ok(Some(FigureFocus { target, bounds, markers: Vec::new() }))
            }
        }
        Some(_) => Err(Error::invalid("`focus` must be a string or `{ target?, bounds? }`")),
    }
}

fn feature_bounds_in_eval(ev: &Evaluated, target: &str, swept_y: Option<(f64, f64)>) -> Option<[f64; 6]> {
    let t_low = target.to_ascii_lowercase();
    let exact: BTreeSet<u32> = ev
        .list
        .features
        .iter()
        .filter(|f| !f.suppressed && f.name.eq_ignore_ascii_case(target))
        .map(|f| f.id)
        .collect();
    let matched: BTreeSet<u32> = if !exact.is_empty() {
        exact
    } else {
        ev.list
            .features
            .iter()
            .filter(|f| !f.suppressed && f.name.to_ascii_lowercase().contains(&t_low))
            .map(|f| f.id)
            .collect()
    };
    if matched.is_empty() {
        return None;
    }

    let mut box_acc = geom::math::Aabb::EMPTY;
    if let Some(ps) = &ev.plc3_scene {
        for p in &ps.prims3 {
            if !p.aux && matched.contains(&p.feature) && !p.bbox.is_empty() {
                box_acc = box_acc.union(&p.bbox);
            }
        }
    } else if let Some(sc) = &ev.scene {
        let pm = geom::scene::axis_perm(sc.axis);
        for p in &sc.prims {
            if !p.aux && matched.contains(&p.feature) {
                let b = p.bbox3();
                if !b.is_empty() {
                    let mut lo = [0.0; 3];
                    let mut hi = [0.0; 3];
                    for i in 0..3 {
                        lo[pm[i]] = b.lo[i];
                        hi[pm[i]] = b.hi[i];
                    }
                    box_acc = box_acc.union(&geom::math::Aabb { lo, hi });
                }
            }
        }
    }
    if box_acc.is_empty() {
        return None;
    }
    if let Some((y0, y1)) = swept_y {
        box_acc.lo[1] = y0.min(y1);
        box_acc.hi[1] = y0.max(y1);
    }
    let is_2d = ev.list.dim == 2 && swept_y.is_none();
    if is_2d {
        let span = (box_acc.hi[0] - box_acc.lo[0]).max(box_acc.hi[2] - box_acc.lo[2]).max(1e-12);
        let pad = 0.2 * span;
        Some([box_acc.lo[0] - pad, box_acc.hi[0] + pad, 0.0, 0.0, box_acc.lo[2] - pad, box_acc.hi[2] + pad])
    } else {
        let span = box_acc.diagonal().max(1e-12);
        let pad = 0.2 * span;
        Some([
            box_acc.lo[0] - pad,
            box_acc.hi[0] + pad,
            box_acc.lo[1] - pad,
            box_acc.hi[1] + pad,
            box_acc.lo[2] - pad,
            box_acc.hi[2] + pad,
        ])
    }
}

fn target_matches_semantic_entity(
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    overlay_tags: &[OverlayTag],
    target: &str,
) -> bool {
    let t_low = target.to_ascii_lowercase();
    if ev
        .complex()
        .regions
        .iter()
        .any(|r| r.name.eq_ignore_ascii_case(target) || r.name.to_ascii_lowercase().contains(&t_low))
    {
        return true;
    }
    if let Some(lm) = labels {
        if lm
            .domains
            .iter()
            .any(|d| d.name.eq_ignore_ascii_case(target) || d.name.to_ascii_lowercase().contains(&t_low))
        {
            return true;
        }
        if !lm.boundary(target).is_empty() {
            return true;
        }
    }
    if overlay_tags.iter().any(|t| t.name.eq_ignore_ascii_case(target) || t.name.to_ascii_lowercase().contains(&t_low))
    {
        return true;
    }
    let cx = ev.complex();
    if cx.dim == 3 {
        cx.faces.iter().any(|f| f.name.eq_ignore_ascii_case(target) || f.name.to_ascii_lowercase().contains(&t_low))
    } else {
        cx.edges.iter().any(|e| e.name.eq_ignore_ascii_case(target) || e.name.to_ascii_lowercase().contains(&t_low))
    }
}

fn resolve_focus_for_eval(
    mut focus: Option<FigureFocus>,
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    overlay_tags: &[OverlayTag],
    swept_y: Option<(f64, f64)>,
) -> Option<FigureFocus> {
    if let Some(ref mut f) = focus {
        if f.bounds.is_none() {
            if let Some(ref target) = f.target {
                if !target_matches_semantic_entity(ev, labels, overlay_tags, target) {
                    f.bounds = feature_bounds_in_eval(ev, target, swept_y);
                }
            }
        }
    }
    focus
}

fn build_lint_focus(
    engine: &Engine,
    ev: &Evaluated,
    base: FigureFocus,
    swept_y: Option<(f64, f64)>,
) -> (Option<FigureFocus>, Option<crate::lint::UnifiedLintReport>, Option<String>) {
    let lib = engine.library().ok();
    let opts = crate::lint::lint_options_for_project(&engine.project, ev);
    let report = crate::lint::lint_project(&engine.project, ev, &engine.registry, lib.as_deref(), &opts);
    if report.findings.is_empty() {
        return (None, None, Some("no lint findings to focus on; framing full geometry".to_string()));
    }
    let mut markers = Vec::with_capacity(report.findings.len());
    let mut box_acc = geom::math::Aabb::EMPTY;
    for f in &report.findings {
        let mut p = f.xyz;
        if let Some((y0, y1)) = swept_y {
            p[1] = 0.5 * (y0 + y1);
        }
        markers.push((p, f.code_label().to_string()));
        if p.iter().all(|v| v.is_finite()) {
            box_acc = box_acc.union(&geom::math::Aabb { lo: p, hi: p });
        }
    }
    let bounds = base.bounds.or_else(|| {
        if box_acc.is_empty() {
            return None;
        }
        let dom_diag = ev.bounds().diagonal().max(1e-9);
        let is_2d = ev.list.dim == 2 && swept_y.is_none();
        if is_2d {
            let span = (box_acc.hi[0] - box_acc.lo[0]).max(box_acc.hi[2] - box_acc.lo[2]);
            let pad = (0.3 * span).max(0.08 * dom_diag);
            Some([box_acc.lo[0] - pad, box_acc.hi[0] + pad, 0.0, 0.0, box_acc.lo[2] - pad, box_acc.hi[2] + pad])
        } else {
            let span = box_acc.diagonal();
            let pad = (0.3 * span).max(0.08 * dom_diag);
            let (ylo, yhi) = if let Some((y0, y1)) = swept_y {
                (y0.min(y1), y0.max(y1))
            } else {
                (box_acc.lo[1] - pad, box_acc.hi[1] + pad)
            };
            Some([box_acc.lo[0] - pad, box_acc.hi[0] + pad, ylo, yhi, box_acc.lo[2] - pad, box_acc.hi[2] + pad])
        }
    });
    (Some(FigureFocus { target: Some("lint".to_string()), bounds, markers }), Some(report), None)
}

fn build_worst_cells_focus(
    mixed_mesh: &femcore::mesh::mixed::MixedDiscretisation,
    labels: &LabelMap,
    base: FigureFocus,
) -> Result<(Option<FigureFocus>, Option<Value>), Error> {
    use femcore::mesh::quality::{
        cell_angles_2d_deg, cell_dihedral_range_deg, cell_scaled_jacobian_min, ANGLE_POOR_MAX_DEG_2D,
        ANGLE_POOR_MIN_DEG_2D, DIHEDRAL_SLIVER_MAX_DEG, DIHEDRAL_SLIVER_MIN_DEG,
    };

    let nc = mixed_mesh.n_cells();
    if nc == 0 {
        return Ok((None, None));
    }

    struct CellRank {
        c: usize,
        q: f64,
        ang_min: f64,
        ang_max: f64,
        xyz: [f64; 3],
        lo: [f64; 3],
        hi: [f64; 3],
    }

    let (mlo, mhi) = mixed_mesh.bbox();
    let mesh_diag =
        ((mhi[0] - mlo[0]).powi(2) + (mhi[1] - mlo[1]).powi(2) + (mhi[2] - mlo[2]).powi(2)).sqrt().max(1e-30);

    let mut ranked = Vec::with_capacity(nc);
    let mut poor_count = 0usize;
    let mut global_ang_min = f64::INFINITY;
    let mut global_ang_max = f64::NEG_INFINITY;

    if mixed_mesh.dim == 2 {
        let cm = mixed_mesh.to_cell_mesh::<2>().map_err(Error::invalid)?;
        for c in 0..nc {
            let q = cell_scaled_jacobian_min(&cm, c);
            let (amin, amax) = cell_angles_2d_deg(&cm, c);
            if amin.is_finite() {
                global_ang_min = global_ang_min.min(amin);
            }
            if amax.is_finite() {
                global_ang_max = global_ang_max.max(amax);
            }
            if !q.is_finite() || q <= 0.0 || amin < ANGLE_POOR_MIN_DEG_2D || amax > ANGLE_POOR_MAX_DEG_2D {
                poor_count += 1;
            }
            let vs = cm.cell(c);
            let mut sum = [0.0; 2];
            let mut lo = [f64::INFINITY, 0.0, f64::INFINITY];
            let mut hi = [f64::NEG_INFINITY, 0.0, f64::NEG_INFINITY];
            for &v in vs {
                let p = cm.points[v as usize];
                sum[0] += p[0];
                sum[1] += p[1];
                lo[0] = lo[0].min(p[0]);
                hi[0] = hi[0].max(p[0]);
                lo[2] = lo[2].min(p[1]);
                hi[2] = hi[2].max(p[1]);
            }
            let n = vs.len().max(1) as f64;
            ranked.push(CellRank { c, q, ang_min: amin, ang_max: amax, xyz: [sum[0] / n, 0.0, sum[1] / n], lo, hi });
        }
    } else {
        let cm = mixed_mesh.to_cell_mesh::<3>().map_err(Error::invalid)?;
        for c in 0..nc {
            let q = cell_scaled_jacobian_min(&cm, c);
            let (dmin, dmax) = cell_dihedral_range_deg(&cm, c);
            if dmin.is_finite() {
                global_ang_min = global_ang_min.min(dmin);
            }
            if dmax.is_finite() {
                global_ang_max = global_ang_max.max(dmax);
            }
            if !q.is_finite() || q <= 0.0 || dmin < DIHEDRAL_SLIVER_MIN_DEG || dmax > DIHEDRAL_SLIVER_MAX_DEG {
                poor_count += 1;
            }
            let vs = cm.cell(c);
            let mut sum = [0.0; 3];
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for &v in vs {
                let p = cm.points[v as usize];
                for k in 0..3 {
                    sum[k] += p[k];
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                }
            }
            let n = vs.len().max(1) as f64;
            ranked.push(CellRank {
                c,
                q,
                ang_min: dmin,
                ang_max: dmax,
                xyz: [sum[0] / n, sum[1] / n, sum[2] / n],
                lo,
                hi,
            });
        }
    }

    ranked.sort_by(|a, b| a.q.total_cmp(&b.q).then(a.c.cmp(&b.c)));
    let top_k = ranked.len().min(5);
    let anchor = &ranked[0];
    let mut box_lo = anchor.lo;
    let mut box_hi = anchor.hi;
    let cluster_r2 = (0.15 * mesh_diag).powi(2);
    for cr in &ranked[1..top_k] {
        let d2 = (0..3).map(|k| (cr.xyz[k] - anchor.xyz[k]).powi(2)).sum::<f64>();
        if d2 <= cluster_r2 {
            for k in 0..3 {
                box_lo[k] = box_lo[k].min(cr.lo[k]);
                box_hi[k] = box_hi[k].max(cr.hi[k]);
            }
        }
    }

    let bounds = base.bounds.unwrap_or_else(|| {
        let cluster_diag =
            ((box_hi[0] - box_lo[0]).powi(2) + (box_hi[1] - box_lo[1]).powi(2) + (box_hi[2] - box_lo[2]).powi(2))
                .sqrt();
        let pad = (0.5 * cluster_diag).max(0.04 * mesh_diag);
        let edge_tol = 0.02 * mesh_diag;
        let clamp_k = |k: usize| {
            let lo = (box_lo[k] - pad).max(mlo[k] - edge_tol);
            let hi = (box_hi[k] + pad).min(mhi[k] + edge_tol);
            (lo, hi)
        };
        if mixed_mesh.dim == 2 {
            let (x0, x1) = clamp_k(0);
            let (z0, z1) = clamp_k(2);
            [x0, x1, 0.0, 0.0, z0, z1]
        } else {
            let (x0, x1) = clamp_k(0);
            let (y0, y1) = clamp_k(1);
            let (z0, z1) = clamp_k(2);
            [x0, x1, y0, y1, z0, z1]
        }
    });

    let mut markers = Vec::with_capacity(top_k);
    for (rank, cr) in ranked[..top_k].iter().enumerate() {
        let in_win = cr.xyz[0] >= bounds[0]
            && cr.xyz[0] <= bounds[1]
            && cr.xyz[2] >= bounds[4]
            && cr.xyz[2] <= bounds[5]
            && (mixed_mesh.dim == 2 || (cr.xyz[1] >= bounds[2] && cr.xyz[1] <= bounds[3]));
        if in_win || rank == 0 {
            markers.push((cr.xyz, format!("#{} J={:.2}", rank + 1, cr.q)));
        }
    }

    let ang_min_key = if mixed_mesh.dim == 2 { "min_angle_deg" } else { "min_dihedral_deg" };
    let ang_max_key = if mixed_mesh.dim == 2 { "max_angle_deg" } else { "max_dihedral_deg" };
    let cells_json: Vec<Value> = ranked[..top_k]
        .iter()
        .map(|cr| {
            let dom_id = mixed_mesh.cell_labels[cr.c];
            let dom_name = labels
                .domains
                .iter()
                .find(|d| d.id == dom_id)
                .map_or_else(|| format!("domain {dom_id}"), |d| d.name.clone());
            json!({
                "cell": cr.c,
                "domain": dom_name,
                "scaled_jacobian": cr.q,
                ang_min_key: cr.ang_min,
                ang_max_key: cr.ang_max,
                "xyz": cr.xyz,
            })
        })
        .collect();

    let stats = json!({
        "min_scaled_jacobian": anchor.q,
        ang_min_key: global_ang_min,
        ang_max_key: global_ang_max,
        "poor_count": poor_count,
        "focus_bounds": bounds,
        "cells": cells_json,
    });
    Ok((Some(FigureFocus { target: Some("worst_cells".to_string()), bounds: Some(bounds), markers }), Some(stats)))
}

fn resolve_bc_overlay_tag(
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    model: Option<&MeshedModel>,
    bc: &BcSpec,
) -> Option<OverlayTag> {
    let kind_low = bc.kind.to_ascii_lowercase();
    let on_trim = bc.on.trim();
    if on_trim.is_empty() {
        return None;
    }

    let is_known_domain_kind = matches!(
        kind_low.as_str(),
        "pml"
            | "infinite_element"
            | "plane_wave"
            | "gaussian_beam"
            | "astigmatic_gaussian_beam"
            | "thin_lens_beam"
            | "dipole"
    );
    let looks_domain =
        is_known_domain_kind || on_trim.ends_with('*') || labels.is_some_and(|lm| lm.domain(on_trim).is_some());

    if looks_domain {
        let mut dom_labels = if let Some(m) = model {
            m.domains(on_trim).ok().unwrap_or_default()
        } else if let Some(lm) = labels {
            crate::meshing::resolve_domains(lm, on_trim).ok().unwrap_or_default()
        } else {
            Vec::new()
        };
        if dom_labels.is_empty() {
            if let Ok(sel) = Selector::parse(on_trim) {
                if ev.resolve(&sel).is_ok_and(|r| r.set.kind == EntityKind::Regions) {
                    if let Ok(v) = ev.select_labels(&sel) {
                        dom_labels = v;
                    }
                }
            }
        }
        if !dom_labels.is_empty() {
            return Some(OverlayTag {
                labels: dom_labels,
                is_domain: true,
                kind: bc.kind.clone(),
                name: bc.on.clone(),
            });
        }
    }

    let resolve_target = |raw: &str| -> Option<(Vec<i32>, bool)> {
        let s = raw.trim();
        if s.is_empty() {
            return None;
        }
        if let Some(m) = model {
            if let Ok(sel) = Selector::parse(s) {
                if ev.resolve(&sel).is_ok_and(|r| r.set.kind == EntityKind::Regions) {
                    if let Ok(v) = ev.select_labels(&sel) {
                        return (!v.is_empty()).then_some((v, true));
                    }
                }
            }
            if let Ok(v) = m.boundaries(s) {
                return (!v.is_empty()).then_some((v, false));
            }
            return None;
        }
        if let Some(lm) = labels {
            let mut named = lm.boundary(s);
            if named.is_empty() {
                if let Some((lhs, rhs)) = s.split_once('|') {
                    if !lhs.contains('(') && !rhs.contains('(') && !lhs.contains('|') && !rhs.contains('|') {
                        let swapped = format!("{}|{}", rhs.trim(), lhs.trim());
                        named = lm.boundary(&swapped);
                    }
                }
            }
            if !named.is_empty() {
                return Some((named, false));
            }
        }
        if let Ok(sel) = Selector::parse(s) {
            if let Ok(r) = ev.resolve(&sel) {
                let is_dom = r.set.kind == EntityKind::Regions;
                let ok_kind = is_dom
                    || (ev.complex().dim == 3 && r.set.kind == EntityKind::Faces)
                    || (ev.complex().dim != 3 && r.set.kind == EntityKind::Edges);
                if ok_kind {
                    if let Ok(v) = ev.select_labels(&sel) {
                        return (!v.is_empty()).then_some((v, is_dom));
                    }
                }
            }
        }
        None
    };

    let (mut out_labels, is_domain) = resolve_target(on_trim)?;
    if kind_low == "periodic" {
        if let Some(dest) = bc.params.get("dest").and_then(Value::as_str) {
            if let Some((dest_labels, dest_dom)) = resolve_target(dest) {
                if dest_dom == is_domain {
                    out_labels.extend(dest_labels);
                }
            }
        }
    }
    out_labels.sort_unstable();
    out_labels.dedup();
    (!out_labels.is_empty()).then(|| OverlayTag {
        labels: out_labels,
        is_domain,
        kind: bc.kind.clone(),
        name: bc.on.clone(),
    })
}

fn collect_overlay_tags(
    project: &Project,
    physics: Option<&str>,
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    model: Option<&MeshedModel>,
) -> Vec<OverlayTag> {
    let mut tags: Vec<OverlayTag> = Vec::new();
    if let Some(lm) = labels {
        for d in &lm.domains {
            if d.kind == RegionKind::Pml {
                tags.push(OverlayTag {
                    labels: vec![d.id],
                    is_domain: true,
                    kind: "pml".to_string(),
                    name: d.name.clone(),
                });
            }
        }
    } else {
        for (ri, r) in ev.complex().regions.iter().enumerate() {
            if r.kind == RegionKind::Pml {
                let did = r.pinned_id.unwrap_or(ri as i32 + 1);
                tags.push(OverlayTag {
                    labels: vec![did],
                    is_domain: true,
                    kind: "pml".to_string(),
                    name: r.name.clone(),
                });
            }
        }
    }

    let specs: Vec<&nyx_physics::ProblemSpec> = match physics {
        Some(p) => project.spec(p).into_iter().collect(),
        None => project.physics.iter().collect(),
    };
    for spec in specs {
        for bc in &spec.bcs {
            if let Some(tag) = resolve_bc_overlay_tag(ev, labels, model, bc) {
                if !tags.contains(&tag) {
                    tags.push(tag);
                }
            }
        }
    }
    tags
}

struct EncodedInline {
    chosen: Option<(Vec<u8>, u32, u32)>,
    last_bytes: usize,
    last_width: u32,
    last_height: u32,
}

fn encode_compact_inline(canvas: &Canvas, requested_scale: f64) -> Result<EncodedInline, Error> {
    let pixel_dims = |s: f64| -> (u32, u32, usize) {
        let w = (canvas.width * s).ceil().max(1.0) as u32;
        let h = (canvas.height * s).ceil().max(1.0) as u32;
        (w, h, (w as usize).saturating_mul(h as usize))
    };

    let mut eff_scale = requested_scale;
    if pixel_dims(eff_scale).2 > MAX_INLINE_PIXELS {
        let area = (canvas.width * canvas.height).max(1.0);
        eff_scale = (MAX_INLINE_PIXELS as f64 / area).sqrt().min(eff_scale);
        while pixel_dims(eff_scale).2 > MAX_INLINE_PIXELS && eff_scale > 1e-3 {
            eff_scale *= 0.98;
        }
    }

    let mut last = (0usize, 0u32, 0u32);
    for factor in [1.0_f64, 0.75, 0.5] {
        let s = eff_scale * factor;
        if !(s > 0.0 && s.is_finite()) {
            continue;
        }
        let (pw, ph, _) = pixel_dims(s);
        let png = canvas.to_png_compact(s).map_err(Error::invalid)?;
        last = (png.len(), pw, ph);
        if png.len() <= MAX_INLINE_BYTES {
            return Ok(EncodedInline {
                chosen: Some((png, pw, ph)),
                last_bytes: last.0,
                last_width: last.1,
                last_height: last.2,
            });
        }
    }
    Ok(EncodedInline { chosen: None, last_bytes: last.0, last_width: last.1, last_height: last.2 })
}

impl Engine {
    fn resolve_domain_wavelengths(&self, physics: Option<&str>, labels: &LabelMap) -> BTreeMap<i32, f64> {
        let lib = self.library().ok();
        let sizings: Vec<nyx_physics::Sizing> = if let Some(p) = physics {
            self.registry
                .get(p)
                .and_then(|ph| self.project.spec(p).map(|sp| ph.sizing(sp, lib.as_ref())))
                .into_iter()
                .collect()
        } else {
            self.project
                .physics
                .iter()
                .filter_map(|spec| self.registry.get(&spec.physics).map(|ph| ph.sizing(spec, lib.as_ref())))
                .collect()
        };
        let names: Vec<&str> = labels.domains.iter().map(|d| d.name.as_str()).collect();
        let mut out = BTreeMap::new();
        for sz in sizings {
            if sz.wavelengths.is_empty() {
                continue;
            }
            let exp = sz.expand_wildcards(&names);
            for d in &labels.domains {
                if let Some(&lam) = exp.wavelengths.get(&d.name) {
                    if lam.is_finite() && lam > 0.0 {
                        out.entry(d.id).and_modify(|cur: &mut f64| *cur = cur.min(lam)).or_insert(lam);
                    }
                }
            }
        }
        out
    }

    pub(crate) fn figure_mesh_model(&self, physics: Option<&str>) -> Result<Arc<MeshedModel>, Error> {
        self.project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        if let Some(p) = physics {
            if self.project.has_own_mesh(p) {
                let settings = self.project.mesh_for(p).clone();
                let lib = self.library().ok();
                let sizing = if settings.physics_sizing {
                    self.registry
                        .get(p)
                        .and_then(|ph| self.project.spec(p).map(|sp| ph.sizing(sp, lib.as_ref())))
                        .filter(|s| !s.wavelengths.is_empty())
                } else {
                    None
                };
                let mut m = crate::meshing::mesh_project(&*self.mesher, &self.project, &settings, sizing.as_ref())?;
                if let Some(active) = &settings.active_domains {
                    m = m.restrict_to_active(active)?;
                }
                return Ok(Arc::new(m));
            }
        }
        if let Some(m) = self.model() {
            return Ok(m.clone());
        }
        let key = self.mesh_key();
        if let Some(m) = self.stages.mesh(&key) {
            return Ok(m);
        }
        let sizing = self.sizing();
        let mut m = crate::meshing::mesh_project(&*self.mesher, &self.project, &self.project.mesh, sizing.as_ref())?;
        if let Some(active) = &self.project.mesh.active_domains {
            m = m.restrict_to_active(active)?;
        }
        let arc = Arc::new(m);
        self.stages.put_mesh(&key, &arc);
        Ok(arc)
    }

    /// Draws pre-solve geometry (`source = "geometry"`), pre-solve mesh (`source = "mesh"`), or solved modes/3D fields (`source = "result"`),
    /// writing to `path` (`.svg` or `.png`) and/or attaching a compact inline PNG to the side-channel.
    pub fn figure(&self, args: &Value) -> Result<Value, Error> {
        let source = match args.get("source") {
            None | Some(Value::Null) => FigureSource::Result,
            Some(Value::String(s)) => match s.trim().to_ascii_lowercase().as_str() {
                "result" => FigureSource::Result,
                "mesh" => FigureSource::Mesh,
                "geometry" => FigureSource::Geometry,
                other => {
                    return Err(Error::invalid(format!(
                        "there is no figure `source` '{other}' (expected 'result', 'mesh', or 'geometry')"
                    )))
                }
            },
            Some(_) => return Err(Error::invalid("`source` must be 'result', 'mesh', or 'geometry'")),
        };

        let physics: Option<&str> = match args.get("physics") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => {
                let t = s.trim();
                if t.is_empty() {
                    return Err(Error::invalid("`physics` cannot be empty"));
                }
                Some(t)
            }
            Some(_) => return Err(Error::invalid("`physics` must be text")),
        };
        if source == FigureSource::Result && physics.is_none() {
            return Err(Error::invalid("`physics` is required when `source` is 'result'"));
        }
        if let Some(p) = physics {
            if source != FigureSource::Result && self.project.spec(p).is_none() {
                return Err(Error::invalid(format!("the project has no physics '{p}'")));
            }
        }

        let target_info = match args.get("path") {
            None | Some(Value::Null) => None,
            Some(Value::String(raw_path)) => {
                let target = crate::path_guard::check_path(&self.path_roots, "figure", "path", raw_path)?;
                let path = target.to_string_lossy().into_owned();
                let ext = target.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).unwrap_or_default();
                if ext != "svg" && ext != "png" {
                    return Err(Error::invalid(format!("the file of a figure ends in .svg or .png, not '{path}'")));
                }
                Some((target, ext, path))
            }
            Some(_) => return Err(Error::invalid("`path` must be text or null")),
        };

        let default_kind = if source == FigureSource::Result { "gallery" } else { "quad" };
        let kind_name = match args.get("kind") {
            None | Some(Value::Null) => default_kind,
            Some(Value::String(s)) => s.as_str(),
            Some(_) => return Err(Error::invalid("`kind` must be text")),
        };
        let kind = Kind::parse(kind_name).ok_or_else(|| {
            Error::invalid(format!(
                "there is no figure kind '{kind_name}' (gallery, components, slice3d, cutaway3d, isosurface3d, mesh3d, quad)"
            ))
        })?;
        if source != FigureSource::Result
            && matches!(kind, Kind::Gallery | Kind::Components | Kind::Slice3d | Kind::Isosurface3d)
        {
            return Err(Error::invalid(format!(
                "`kind: \"{kind_name}\"` requires `source: \"result\"` (for `source: \"{}\"` use 'quad', 'mesh3d', or 'cutaway3d')",
                source.as_str()
            )));
        }

        let mut o = FigureOptions { kind, ..Default::default() };
        if let Some(m) = numbers(args, "modes")? {
            // the modes are numbered from 1, as the study numbers them
            if m.iter().any(|x| *x < 1.0 || x.fract() != 0.0) {
                return Err(Error::invalid("`modes` are whole numbers from 1"));
            }
            o.modes = Some(m.iter().map(|x| *x as usize - 1).collect());
        }
        if let Some(n) = whole(args, "max_modes")? {
            o.max_modes = n;
        }
        if let Some(n) = whole(args, "columns")? {
            o.columns = n;
        }
        if let Some(c) = args.get("cmap").and_then(Value::as_str) {
            o.cmap = Cmap::parse(c).ok_or_else(|| {
                Error::invalid(format!("there is no colour map '{c}' (viridis, cividis, inferno, coolwarm)"))
            })?;
        }
        o.warp = real(args, "warp")?;
        if let Some(b) = args.get("arrows").and_then(Value::as_bool) {
            o.arrows = b;
        }
        if let Some(w) = numbers(args, "window")? {
            if w.len() != 4 {
                return Err(Error::invalid("`window` is [x0, x1, z0, z1] in metres"));
            }
            o.window = Some([w[0], w[1], w[2], w[3]]);
        }
        o.at = real(args, "at")?;
        if let Some(c) = numbers(args, "core")? {
            o.core = Some(c.iter().map(|x| *x as i32).collect());
        }
        o.family = args.get("family").and_then(Value::as_str).map(str::to_string);
        if let Some(w) = real(args, "panel_width")? {
            o.panel_width = w.clamp(60.0, 2000.0);
        }
        match args.get("expr") {
            None | Some(Value::Null) => {}
            Some(Value::String(s)) => o.expr = Some(s.clone()),
            Some(_) => return Err(Error::invalid("`expr` must be a formula string, e.g. \"re(Ex)\"")),
        }
        if let Some(iso) = numbers(args, "isosurfaces")? {
            if iso.is_empty() {
                return Err(Error::invalid("`isosurfaces` must not be empty"));
            }
            o.isosurfaces = Some(iso);
        }
        if let Some(rep) = whole(args, "repeat_periodic")? {
            if rep == 0 {
                return Err(Error::invalid("`repeat_periodic` must be at least 1"));
            }
            o.repeat_periodic = rep;
        }
        o.show_edges = match args.get("show_edges") {
            None | Some(Value::Null) => {
                if kind == Kind::Mesh3d {
                    EdgeMode::Mesh
                } else {
                    EdgeMode::Regions
                }
            }
            Some(Value::String(s)) => EdgeMode::parse(s)
                .ok_or_else(|| Error::invalid(format!("there is no `show_edges` mode '{s}' (none, regions, mesh)")))?,
            Some(Value::Bool(b)) => {
                if *b {
                    EdgeMode::Mesh
                } else {
                    EdgeMode::None
                }
            }
            Some(_) => return Err(Error::invalid("`show_edges` must be 'none', 'regions' or 'mesh'")),
        };
        o.camera = parse_camera(args)?;
        o.clip = parse_clip(args)?;
        o.overlay = match args.get("overlay") {
            None | Some(Value::Null) => OverlayKind::Regions,
            Some(Value::String(s)) => OverlayKind::parse(s).ok_or_else(|| {
                Error::invalid(format!(
                    "there is no `overlay` mode '{s}' (regions, bcs, ports, pml, quality, lambda_per_h, curved_jacobian)"
                ))
            })?,
            Some(_) => {
                return Err(Error::invalid(
                    "`overlay` must be 'regions', 'bcs', 'ports', 'pml', 'quality', 'lambda_per_h', or 'curved_jacobian'",
                ))
            }
        };
        if source != FigureSource::Mesh && o.overlay.is_heatmap() {
            return Err(Error::invalid(format!("`overlay = \"{}\"` requires `source: \"mesh\"`", o.overlay.as_str())));
        }
        o.z_scale = real(args, "z_scale")?;
        if let Some(zs) = o.z_scale {
            if !(zs.is_finite() && zs > 0.0) {
                return Err(Error::invalid(format!("`z_scale` must be positive and finite, got {zs}")));
            }
        }
        let parsed_focus = parse_focus(args)?;
        let inline = match args.get("inline") {
            None | Some(Value::Null) => target_info.is_none(),
            Some(Value::Bool(b)) => *b,
            Some(_) => return Err(Error::invalid("`inline` must be true or false")),
        };
        let explicit_shift = match args.get("periodic_shift") {
            None | Some(Value::Null) => None,
            Some(v) => Some(vec3(v, "periodic_shift")?),
        };
        let explicit_phase = real(args, "periodic_phase")?;
        let scale = real(args, "scale")?.unwrap_or(2.0);
        if !(scale > 0.0 && scale <= 8.0) {
            return Err(Error::invalid(format!(
                "the scale of a PNG must be between 0 and 8 pixels per unit, not {scale}"
            )));
        }

        let mut lint_report_out: Option<crate::lint::UnifiedLintReport> = None;
        let mut lint_note: Option<String> = None;
        let mut worst_cells_out: Option<Value> = None;
        let is_lint_focus =
            parsed_focus.as_ref().and_then(|f| f.target.as_deref()).is_some_and(|t| t.eq_ignore_ascii_case("lint"));
        let is_worst_cells_focus = parsed_focus
            .as_ref()
            .and_then(|f| f.target.as_deref())
            .is_some_and(|t| t.eq_ignore_ascii_case("worst_cells"));
        if is_worst_cells_focus && source != FigureSource::Mesh {
            return Err(Error::invalid("`focus: \"worst_cells\"` is only supported with `source: \"mesh\"`"));
        }

        let fig = match source {
            FigureSource::Geometry => {
                self.project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                let ev = Evaluator::new()
                    .eval_with_assets(&self.project.geometry, Tier::Complex, &self.project.plc_assets)
                    .map_err(|e| Error::invalid(format!("the geometry does not evaluate: {e}")))?;
                let labels = ev.label_map().ok();
                let overlay_tags = collect_overlay_tags(&self.project, physics, &ev, labels.as_ref(), None);
                o.focus = if is_lint_focus {
                    let base = parsed_focus.expect("is_lint_focus implies Some");
                    let (f, rep, note) = build_lint_focus(self, &ev, base, None);
                    lint_report_out = rep;
                    lint_note = note;
                    f
                } else {
                    resolve_focus_for_eval(parsed_focus, &ev, labels.as_ref(), &overlay_tags, None)
                };
                o.periodic_shift = explicit_shift;
                if let Some(ph) = explicit_phase {
                    o.periodic_phase = ph;
                }
                let title = physics.map(|p| format!("{p}: {}D geometry", ev.complex().dim));
                geometry_figure(&ev, labels.as_ref(), &o, title.as_deref(), &overlay_tags)?
            }
            FigureSource::Mesh => {
                let model = self.figure_mesh_model(physics)?;
                let mixed_mesh = model.mixed_mesh();
                let ev = model.evaluated();
                let labels = model.labels();
                let overlay_tags = collect_overlay_tags(&self.project, physics, ev, Some(labels), Some(&model));
                if o.overlay == OverlayKind::LambdaPerH {
                    o.domain_wavelengths = self.resolve_domain_wavelengths(physics, labels);
                }
                let swept_y = if ev.list.dim == 2 && mixed_mesh.dim == 3 {
                    let (lo, hi) = mixed_mesh.bbox();
                    Some((lo[1], hi[1]))
                } else {
                    None
                };
                o.focus = if is_lint_focus {
                    let base = parsed_focus.expect("is_lint_focus implies Some");
                    let (f, rep, note) = build_lint_focus(self, ev, base, swept_y);
                    lint_report_out = rep;
                    lint_note = note;
                    f
                } else if is_worst_cells_focus {
                    let base = parsed_focus.expect("is_worst_cells_focus implies Some");
                    let (f, wc_stats) = build_worst_cells_focus(&mixed_mesh, labels, base)?;
                    worst_cells_out = wc_stats;
                    f
                } else {
                    resolve_focus_for_eval(parsed_focus, ev, Some(labels), &overlay_tags, swept_y)
                };
                o.periodic_shift = explicit_shift.or_else(|| {
                    (o.repeat_periodic > 1).then(|| ev.periodic_pairs().first().map(|p| p.translation)).flatten()
                });
                if let Some(ph) = explicit_phase {
                    o.periodic_phase = ph;
                }
                let title = match physics {
                    Some(p) => format!("{p}: {}D mesh", mixed_mesh.dim),
                    None => format!("{}D mesh", mixed_mesh.dim),
                };
                mesh_figure_on_mixed(&mixed_mesh, Some(labels), &o, Some(&title), &overlay_tags)?
            }
            FigureSource::Result => {
                let phys = physics.expect("checked above");
                let (model, result) = self.analysis_inputs(phys)?;
                let mixed_mesh = model.result_mixed_mesh(&result);
                let (lo, hi) = mixed_mesh.bbox();
                o.plane = parse_plane(args, o.at, lo, hi)?;

                if o.repeat_periodic > 1 {
                    let first_mode_1based = o.modes.as_ref().and_then(|m| m.first().copied()).unwrap_or(0) + 1;
                    let (shift, phase) = resolve_periodic_shift_and_phase(
                        self,
                        phys,
                        &model,
                        &mixed_mesh,
                        &result,
                        first_mode_1based,
                        explicit_shift,
                        explicit_phase,
                    );
                    o.periodic_shift = Some(shift);
                    o.periodic_phase = phase;
                } else {
                    o.periodic_shift = explicit_shift;
                    if let Some(ph) = explicit_phase {
                        o.periodic_phase = ph;
                    }
                }

                if matches!(o.kind, Kind::Mesh3d | Kind::Quad) {
                    if let Some(m) = &o.modes {
                        if let Some(&bad) = m.iter().find(|&&k| k >= result.solutions.len()) {
                            return Err(Error::invalid(format!(
                                "mode {} is not in the result, which has {}",
                                bad + 1,
                                result.solutions.len()
                            )));
                        }
                    }
                    let ev = model.evaluated();
                    let labels = model.labels();
                    let overlay_tags = collect_overlay_tags(&self.project, Some(phys), ev, Some(labels), Some(&model));
                    let swept_y = if ev.list.dim == 2 && mixed_mesh.dim == 3 { Some((lo[1], hi[1])) } else { None };
                    o.focus = if is_lint_focus {
                        let base = parsed_focus.expect("is_lint_focus implies Some");
                        let (f, rep, note) = build_lint_focus(self, ev, base, swept_y);
                        lint_report_out = rep;
                        lint_note = note;
                        f
                    } else {
                        resolve_focus_for_eval(parsed_focus, ev, Some(labels), &overlay_tags, swept_y)
                    };
                    let title = format!("{phys}: {}D mesh", mixed_mesh.dim);
                    mesh_figure_on_mixed(&mixed_mesh, Some(labels), &o, Some(&title), &overlay_tags)?
                } else {
                    if matches!(o.kind, Kind::Gallery | Kind::Components) && o.window.is_none() {
                        if let Some(foc) = parsed_focus {
                            let overlay_tags = collect_overlay_tags(
                                &self.project,
                                Some(phys),
                                model.evaluated(),
                                Some(model.labels()),
                                Some(&model),
                            );
                            let rf = if is_lint_focus {
                                let (f, rep, note) = build_lint_focus(self, model.evaluated(), foc, None);
                                lint_report_out = rep;
                                lint_note = note;
                                f
                            } else {
                                resolve_focus_for_eval(
                                    Some(foc),
                                    model.evaluated(),
                                    Some(model.labels()),
                                    &overlay_tags,
                                    None,
                                )
                            };
                            if let Some(b) = rf.as_ref().and_then(|f| f.bounds) {
                                let (x0, x1) = (b[0].min(b[1]), b[0].max(b[1]));
                                let (z0, z1) = (b[4].min(b[5]), b[4].max(b[5]));
                                if x1 > x0 && z1 > z0 {
                                    o.window = Some([x0, x1, z0, z1]);
                                }
                            }
                            o.focus = rf;
                        }
                    } else if is_lint_focus {
                        let base = parsed_focus.expect("is_lint_focus implies Some");
                        let (f, rep, note) = build_lint_focus(self, model.evaluated(), base, None);
                        lint_report_out = rep;
                        lint_note = note;
                        o.focus = f;
                    }
                    mode_figure_on_mixed(&mixed_mesh, &result, &o)?
                }
            }
        };

        let inline_label = match (physics, o.overlay) {
            (Some(p), OverlayKind::Regions) => format!("{}:{p}:{kind_name}", source.as_str()),
            (Some(p), ov) => format!("{}:{p}:{kind_name}:{}", source.as_str(), ov.as_str()),
            (None, OverlayKind::Regions) => format!("{}:{kind_name}", source.as_str()),
            (None, ov) => format!("{}:{kind_name}:{}", source.as_str(), ov.as_str()),
        };

        let format_str: &str;
        let out_bytes_len: usize;
        let out_w: f64;
        let out_h: f64;
        let mut inline_attached = false;
        let mut inline_omitted: Option<String> = None;

        if let Some((ref target, ref ext, ref path_str)) = target_info {
            format_str = if ext == "svg" { "svg" } else { "png" };
            let disk_bytes: Vec<u8> = if ext == "svg" {
                out_w = fig.canvas.width;
                out_h = fig.canvas.height;
                fig.canvas.to_svg().map_err(Error::invalid)?.into_bytes()
            } else {
                out_w = (fig.canvas.width * scale).ceil();
                out_h = (fig.canvas.height * scale).ceil();
                fig.canvas.to_png(scale).map_err(Error::invalid)?
            };
            // written under a randomized exclusive temp file and renamed, so a half-written figure is never under its own name
            crate::path_guard::write_atomic_exclusive(target, &disk_bytes)
                .map_err(|e| Error::invalid(format!("{path_str}: {e}")))?;
            out_bytes_len = disk_bytes.len();

            if inline {
                if ext == "png" {
                    let enc = encode_compact_inline(&fig.canvas, scale)?;
                    match enc.chosen {
                        Some((png, width, height)) => {
                            match self.push_inline_image(InlineImage { png, width, height, label: inline_label }) {
                                Ok(()) => inline_attached = true,
                                Err(msg) => inline_omitted = Some(msg.to_string()),
                            }
                        }
                        None => {
                            inline_omitted = Some("compressed PNG exceeded 128 KiB cap".to_string());
                        }
                    }
                } else {
                    inline_omitted = Some("inline attachment requires PNG format or omitted path".to_string());
                }
            }
        } else {
            format_str = "png";
            if inline {
                let enc = encode_compact_inline(&fig.canvas, scale)?;
                match enc.chosen {
                    Some((png, width, height)) => {
                        out_bytes_len = png.len();
                        out_w = f64::from(width);
                        out_h = f64::from(height);
                        match self.push_inline_image(InlineImage { png, width, height, label: inline_label }) {
                            Ok(()) => inline_attached = true,
                            Err(msg) => inline_omitted = Some(msg.to_string()),
                        }
                    }
                    None => {
                        out_bytes_len = enc.last_bytes;
                        out_w = f64::from(enc.last_width);
                        out_h = f64::from(enc.last_height);
                        inline_omitted = Some("compressed PNG exceeded 128 KiB cap".to_string());
                    }
                }
            } else {
                out_bytes_len = 0;
                out_w = (fig.canvas.width * scale).ceil();
                out_h = (fig.canvas.height * scale).ceil();
            }
        }

        let mut out = Map::new();
        if let Some((_, _, path_str)) = target_info {
            out.insert("path".into(), Value::String(path_str));
        }
        out.insert("source".into(), Value::String(source.as_str().to_string()));
        out.insert("format".into(), Value::String(format_str.to_string()));
        out.insert("bytes".into(), json!(out_bytes_len));
        out.insert("width".into(), json!(out_w));
        out.insert("height".into(), json!(out_h));
        out.insert("kind".into(), json!(kind_name));
        out.insert("overlay".into(), json!(o.overlay.as_str()));
        out.insert("window".into(), json!(fig.window));
        out.insert("section_y".into(), json!(fig.at));
        if let Some([lo, hi]) = fig.bbox {
            out.insert("bbox".into(), json!({ "min": lo, "max": hi }));
        }
        out.insert("regions".into(), json!(fig.regions_shown));
        out.insert("inline_attached".into(), json!(inline_attached));
        if let Some(zs) = o.z_scale {
            out.insert("z_scale".into(), json!(zs));
        }
        if let Some(msg) = inline_omitted {
            out.insert("inline_omitted".into(), json!(msg));
        }
        if source == FigureSource::Result {
            let phys = physics.expect("checked above");
            let modes: Vec<Value> = fig
                .modes
                .iter()
                .map(|m| {
                    json!({
                        "mode": m.mode,
                        "field": m.field,
                        "phase_deg": m.phase_deg,
                        "flipped": m.flipped,
                        "peak": m.peak,
                        "quadrature": m.quadrature,
                        "complex": m.complex
                    })
                })
                .collect();
            out.insert("physics".into(), json!(phys));
            out.insert("modes".into(), json!(modes));
            out.insert("stale".into(), json!(self.is_stale(phys)));
            out.insert("age_s".into(), json!(self.result_age(phys)));
        } else if let Some(p) = physics {
            out.insert("physics".into(), json!(p));
        }
        if let Some(ref rep) = lint_report_out {
            crate::lint::attach_lint_json(&mut out, rep);
        }
        if let Some(note) = lint_note {
            out.insert("note".into(), json!(note));
        }
        if let Some(wc) = worst_cells_out {
            out.insert("worst_cells".into(), wc);
        }
        if !fig.warnings.is_empty() {
            out.insert("warnings".into(), json!(fig.warnings));
        }
        Ok(Value::Object(out))
    }
}
