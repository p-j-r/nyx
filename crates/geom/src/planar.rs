// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! General planar-faced solids: convex polyhedra (boxes in any orientation, tapered extrusions, half-space cuts at any angle)
//! combined by Booleans. Used when a model is not a stack of z-prisms (a rotation about x or y, a tapered extrusion, a slanted `Cut`).
//!
//! The arrangement reuses the 2D one plane by plane. For every plane that carries a face, each solid contributes its cross-section with
//! that plane (the face itself if it lies on the plane, otherwise the convex hull of the crossings); the 2D arrangement of those sections,
//! with the composite class (region above, region below), gives the cells of the plane, and the cells whose two sides differ are
//! the faces. Edges are the cell boundaries merged by 3D line (so T-junctions between planes are resolved), vertices their end points.
//! Region volumes follow from the divergence theorem; the closure and edge incidence checks apply as for stacks.

use crate::arrange::arrange_with;
use crate::bvh::{AabbBvh3, Bbox3};
use crate::complex::*;
use crate::error::{GeomError, GeomResult};
use crate::expr::Env;
use crate::math::*;
use crate::model::*;
use crate::prim::*;
use crate::scene::{Cache, Node, RegionX, Scene};
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

fn is_full_turn_deg(deg: f64) -> bool {
    deg.is_finite() && {
        let rem = deg.rem_euclid(360.0);
        rem <= 1e-12 || (360.0 - rem) <= 1e-12
    }
}

fn eval_step_aff3(s: &TStep, env: &Env) -> Option<Aff3> {
    let ev = |e: &crate::expr::Expr| env.eval(e, "").ok().filter(|v| v.is_finite());
    let ev3 = |e: &[crate::expr::Expr; 3]| Some([ev(&e[0])?, ev(&e[1])?, ev(&e[2])?]);
    let axis_vec = |a: Axis| match a {
        Axis::X => [1.0, 0.0, 0.0],
        Axis::Y => [0.0, 1.0, 0.0],
        Axis::Z => [0.0, 0.0, 1.0],
    };
    Some(match s {
        TStep::Translate(v) => Aff3::translate(ev3(v)?),
        TStep::Rotate { axis, deg, about } => Aff3::rotation(axis_vec(*axis), ev(deg)?.to_radians(), ev3(about)?),
        TStep::Mirror { axis, at } => Aff3::mirror(axis.index(), ev(at)?),
        TStep::Scale { factor, about } => {
            let k = ev(factor)?;
            if k <= 0.0 {
                return None;
            }
            Aff3::scaling(k, ev3(about)?)
        }
        TStep::ScaleAniso { factors, about } => {
            let fv = ev3(factors)?;
            if fv.iter().any(|&v| !v.is_finite() || v <= 0.0) {
                return None;
            }
            let c = ev3(about)?;
            Aff3 {
                m: [[fv[0], 0.0, 0.0], [0.0, fv[1], 0.0], [0.0, 0.0, fv[2]]],
                t: [c[0] * (1.0 - fv[0]), c[1] * (1.0 - fv[1]), c[2] * (1.0 - fv[2])],
            }
        }
    })
}

fn transform_needs_planar(steps: &[TStep], sweep: usize, env: &Env) -> bool {
    let mut has_remaining_non_sweep_rot = false;
    let mut z_mirrors = 0usize;
    for s in steps {
        match s {
            TStep::Rotate { axis, deg, about } if axis.index() != sweep => {
                let is_noop = env.eval(deg, "").ok().is_some_and(is_full_turn_deg)
                    && about.iter().all(|a| env.eval(a, "").ok().is_some_and(f64::is_finite));
                if !is_noop {
                    has_remaining_non_sweep_rot = true;
                }
            }
            TStep::Mirror { axis, .. } if axis.index() == sweep => {
                z_mirrors += 1;
            }
            _ => {}
        }
    }
    if !has_remaining_non_sweep_rot {
        return false;
    }
    let mut aff = Aff3::ID;
    for s in steps {
        let Some(st) = eval_step_aff3(s, env) else {
            return false;
        };
        aff = st.after(&aff);
    }
    let mut e_sweep = [0.0; 3];
    e_sweep[sweep] = 1.0;
    let img = aff.apply_dir(e_sweep);
    let s = norm3(img);
    if s <= 0.0 {
        return false;
    }
    let proj = dot3(img, e_sweep);
    let perp = norm3(sub3(img, mul3(e_sweep, proj)));
    if perp > 1e-12 * s {
        return true;
    }
    let flipped_z = proj < 0.0;
    flipped_z != (z_mirrors % 2 == 1)
}

/// True when the model needs the polyhedral path (semantic classification over reachable active features and evaluated parameters).
pub fn needs_planar(list: &FeatureList) -> bool {
    if list.dim != 3 {
        return false;
    }
    let mut env = Env::default();
    for p in &list.params {
        let Ok(v) = env.eval(&p.value, "") else {
            return false;
        };
        env.vars.push((p.name.clone(), v));
    }
    let Some(ov_pos) = list.features.iter().position(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) else {
        return false;
    };
    let Op::Overlay { regions, .. } = &list.features[ov_pos].op else {
        unreachable!();
    };
    let sweep = crate::scene::stack_axis(list).unwrap_or(2);

    // Check active post-Overlay Cut features semantically using evaluated normal components.
    for f in list.features[ov_pos + 1..].iter().filter(|f| !f.suppressed) {
        if let Op::Cut { normal, .. } = &f.op {
            if let (Ok(nx), Ok(ny), Ok(nz)) =
                (env.eval(&normal[0], ""), env.eval(&normal[1], ""), env.eval(&normal[2], ""))
            {
                let n = [nx, ny, nz];
                let nl = norm3(n);
                if nl >= 1e-12 {
                    let active_axes = (0..3).filter(|&k| n[k].abs() > 1e-12 * nl).count();
                    if active_axes > 1 {
                        return true;
                    }
                }
            }
        }
    }

    // Collect active features reachable from Overlay regions, Sheets, and post-Overlay Pml windows.
    let by_id: BTreeMap<FeatureId, &Feature> = list.features.iter().map(|f| (f.id, f)).collect();
    let mut reachable: BTreeSet<FeatureId> = BTreeSet::new();
    let mut stack: Vec<(FeatureId, usize)> = Vec::new();
    for r in regions {
        stack.push((r.input, 0));
    }
    for f in list.features.iter().filter(|f| !f.suppressed) {
        if let Op::Sheet { input, .. } = &f.op {
            stack.push((*input, 0));
        }
    }
    for f in list.features[ov_pos + 1..].iter().filter(|f| !f.suppressed) {
        if let Op::Pml { window: Some(w), .. } = &f.op {
            if *w != 0 {
                stack.push((*w, 0));
            }
        }
    }
    while let Some((id, depth)) = stack.pop() {
        if depth > 256 || !reachable.insert(id) {
            continue;
        }
        let Some(&f) = by_id.get(&id) else {
            continue;
        };
        if f.suppressed {
            continue;
        }
        for child in f.op.inputs() {
            stack.push((child, depth + 1));
        }
    }

    list.features.iter().filter(|f| !f.suppressed && reachable.contains(&f.id)).any(|f| match &f.op {
        Op::Extrude { taper_deg, .. } => taper_deg.is_some(),
        Op::Transform { steps, .. } => transform_needs_planar(steps, sweep, &env),
        Op::Pattern { kind: PatternKind::Polar { axis, center, total_deg }, n, .. } => {
            if axis.index() == sweep {
                return false;
            }
            let center_ok = center.iter().all(|c| env.eval(c, "").ok().is_some_and(f64::is_finite));
            let (Ok(nn), Ok(tot)) = (env.eval(n, ""), env.eval(total_deg, "")) else {
                return false;
            };
            if !center_ok || nn.fract() != 0.0 || nn < 1.0 {
                return false;
            }
            !(nn == 1.0 || is_full_turn_deg(tot / nn))
        }
        _ => false,
    })
}

/// Rewrites semantic identity / sweep-preserving non-sweep rotations in a cloned `FeatureList` when needed so `scene::build_scene`
/// can evaluate prismatic 3D models without rejecting `0°` / `360°*k` or canceling non-sweep `TStep::Rotate` steps.
/// Returns `None` with zero allocation when no non-sweep rotation/polar op is present.
pub(crate) fn normalize_for_stack(list: &FeatureList) -> Option<FeatureList> {
    if list.dim != 3 {
        return None;
    }
    let sweep = crate::scene::stack_axis(list).ok()?;
    let has_non_sweep = list.features.iter().any(|f| {
        !f.suppressed
            && match &f.op {
                Op::Transform { steps, .. } => {
                    steps.iter().any(|s| matches!(s, TStep::Rotate { axis, .. } if axis.index() != sweep))
                }
                Op::Pattern { kind: PatternKind::Polar { axis, .. }, .. } => axis.index() != sweep,
                _ => false,
            }
    });
    if !has_non_sweep {
        return None;
    }

    let mut env = Env::default();
    for p in &list.params {
        let v = env.eval(&p.value, "").ok()?;
        env.vars.push((p.name.clone(), v));
    }
    let axes = [Axis::X, Axis::Y, Axis::Z];
    let sweep_axis = axes[sweep];
    let perm = crate::scene::axis_perm(sweep);

    let mut out = list.clone();
    for f in &mut out.features {
        if f.suppressed {
            continue;
        }
        match &mut f.op {
            Op::Transform { steps, .. } => {
                steps.retain(|s| match s {
                    TStep::Rotate { axis, deg, about } if axis.index() != sweep => {
                        !(env.eval(deg, "").ok().is_some_and(is_full_turn_deg)
                            && about.iter().all(|a| env.eval(a, "").ok().is_some_and(f64::is_finite)))
                    }
                    _ => true,
                });
                if steps.iter().any(|s| matches!(s, TStep::Rotate { axis, .. } if axis.index() != sweep)) {
                    let mut aff = Aff3::ID;
                    let mut ok = true;
                    for s in steps.iter() {
                        if let Some(st) = eval_step_aff3(s, &env) {
                            aff = st.after(&aff);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    let mut e_u0 = [0.0; 3];
                    let mut e_u1 = [0.0; 3];
                    let mut e_u2 = [0.0; 3];
                    e_u0[perm[0]] = 1.0;
                    e_u1[perm[1]] = 1.0;
                    e_u2[perm[2]] = 1.0;
                    let img2 = aff.apply_dir(e_u2);
                    let scale = norm3(img2);
                    let perp = norm3(sub3(img2, mul3(e_u2, dot3(img2, e_u2))));
                    let has_aniso = steps.iter().any(|s| {
                        if let TStep::ScaleAniso { factors, .. } = s {
                            if let (Ok(fx), Ok(fy), Ok(fz)) =
                                (env.eval(&factors[0], ""), env.eval(&factors[1], ""), env.eval(&factors[2], ""))
                            {
                                let m = fx.max(fy).max(fz).max(1e-30);
                                (fx - fy).abs() > 1e-12 * m || (fy - fz).abs() > 1e-12 * m
                            } else {
                                true
                            }
                        } else {
                            false
                        }
                    });
                    if ok && !has_aniso && scale > 0.0 && perp <= 1e-12 * scale {
                        let img0 = mul3(aff.apply_dir(e_u0), 1.0 / scale);
                        let img1 = mul3(aff.apply_dir(e_u1), 1.0 / scale);
                        let a0 = [dot3(img0, e_u0), dot3(img0, e_u1)];
                        let a1 = [dot3(img1, e_u0), dot3(img1, e_u1)];
                        let xy_mirror = a0[0] * a1[1] - a0[1] * a1[0] < 0.0;
                        let z_mirror = dot3(img2, e_u2) < 0.0;
                        let theta_deg = crate::scene::axis_handedness(sweep) * a0[1].atan2(a0[0]).to_degrees();
                        let zero3 =
                            || [crate::expr::Expr::Num(0.0), crate::expr::Expr::Num(0.0), crate::expr::Expr::Num(0.0)];
                        let mut decomposed = Vec::with_capacity(5);
                        if (scale - 1.0).abs() > 1e-15 {
                            decomposed.push(TStep::Scale { factor: crate::expr::Expr::Num(scale), about: zero3() });
                        }
                        if xy_mirror {
                            decomposed.push(TStep::Mirror { axis: axes[perm[1]], at: crate::expr::Expr::Num(0.0) });
                        }
                        if z_mirror {
                            decomposed.push(TStep::Mirror { axis: sweep_axis, at: crate::expr::Expr::Num(0.0) });
                        }
                        if !is_full_turn_deg(theta_deg) {
                            decomposed.push(TStep::Rotate {
                                axis: sweep_axis,
                                deg: crate::expr::Expr::Num(theta_deg),
                                about: zero3(),
                            });
                        }
                        if norm3(aff.t) > 0.0 {
                            decomposed.push(TStep::Translate([
                                crate::expr::Expr::Num(aff.t[0]),
                                crate::expr::Expr::Num(aff.t[1]),
                                crate::expr::Expr::Num(aff.t[2]),
                            ]));
                        }
                        *steps = decomposed;
                    }
                }
            }
            Op::Pattern { kind: PatternKind::Polar { axis, center, total_deg }, n, .. } if axis.index() != sweep => {
                let center_ok = center.iter().all(|c| env.eval(c, "").ok().is_some_and(f64::is_finite));
                if let (Ok(nn), Ok(tot)) = (env.eval(n, ""), env.eval(total_deg, "")) {
                    if center_ok && nn.fract() == 0.0 && nn >= 1.0 && (nn == 1.0 || is_full_turn_deg(tot / nn)) {
                        *axis = sweep_axis;
                        *total_deg = crate::expr::Expr::Num(0.0);
                    }
                }
            }
            _ => {}
        }
    }
    Some(out)
}

struct PB<'a> {
    list: &'a FeatureList,
    env: &'a Env,
    prims: Vec<Arc<Prim>>,
    memo: BTreeMap<(FeatureId, [u64; 12], String), usize>,
    index: BTreeMap<FeatureId, usize>,
    depth: usize,
}

fn rings_of_box(lo: V3, hi: V3) -> Vec<(Vec<V3>, String)> {
    let c = |x: f64, y: f64, z: f64| [x, y, z];
    let (x0, y0, z0, x1, y1, z1) = (lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]);
    vec![
        (vec![c(x0, y0, z0), c(x0, y1, z0), c(x0, y1, z1), c(x0, y0, z1)], "xmin".into()),
        (vec![c(x1, y0, z0), c(x1, y1, z0), c(x1, y1, z1), c(x1, y0, z1)], "xmax".into()),
        (vec![c(x0, y0, z0), c(x1, y0, z0), c(x1, y0, z1), c(x0, y0, z1)], "ymin".into()),
        (vec![c(x0, y1, z0), c(x1, y1, z0), c(x1, y1, z1), c(x0, y1, z1)], "ymax".into()),
        (vec![c(x0, y0, z0), c(x1, y0, z0), c(x1, y1, z0), c(x0, y1, z0)], "zmin".into()),
        (vec![c(x0, y0, z1), c(x1, y0, z1), c(x1, y1, z1), c(x0, y1, z1)], "zmax".into()),
    ]
}

/// Side walls, bottom and top of a convex counter-clockwise polygon swept from `z0` to `z1`, the top offset inwards by `off`.
fn prism_rings(
    pts: &[V2],
    roles: &[String],
    z0: f64,
    z1: f64,
    off: f64,
    who: &str,
) -> GeomResult<Vec<(Vec<V3>, String)>> {
    let n = pts.len();
    let top: Vec<V2> = if off == 0.0 {
        pts.to_vec()
    } else {
        // move every edge inwards by `off` and intersect neighbouring offset lines
        let lines: Vec<(V2, V2)> = (0..n)
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % n]);
                let d = sub2(b, a);
                let nrm = mul2(perp(d), 1.0 / norm2(d));
                (add2(a, mul2(nrm, off)), d)
            })
            .collect();
        let mut out = vec![];
        for i in 0..n {
            let (p, d) = lines[(i + n - 1) % n];
            let (q, e) = lines[i];
            let den = cross2(e, d);
            if den.abs() < 1e-12 * norm2(d) * norm2(e) {
                return Err(GeomError(format!(
                    "{who}: two neighbouring edges are parallel; a tapered extrusion needs corners"
                )));
            }
            out.push(add2(q, mul2(e, cross2(sub2(p, q), d) / den)));
        }
        let area = polygon_area(&out);
        let flipped = (0..n).any(|i| dot2(sub2(out[(i + 1) % n], out[i]), sub2(pts[(i + 1) % n], pts[i])) <= 0.0);
        if area <= 1e-9 * polygon_area(pts) || flipped {
            return Err(GeomError(format!(
                "{who}: the taper closes the profile before reaching the top; use a smaller angle or height"
            )));
        }
        out
    };
    let v3 = |p: V2, z: f64| [p[0], p[1], z];
    let mut rings = vec![
        (pts.iter().map(|p| v3(*p, z0)).collect(), "bottom".to_string()),
        (top.iter().map(|p| v3(*p, z1)).collect(), "top".to_string()),
    ];
    for i in 0..n {
        let j = (i + 1) % n;
        rings
            .push((vec![v3(pts[i], z0), v3(pts[j], z0), v3(top[j], z1), v3(top[i], z1)], format!("side:{}", roles[i])));
    }
    Ok(rings)
}

/// Rings built in the profile frame of a sweep along `axis`, in world coordinates, with the caps named after the axis.
fn world_rings(rings: Vec<(Vec<V3>, String)>, axis: Axis) -> Vec<(Vec<V3>, String)> {
    let perm = crate::scene::axis_perm(axis.index());
    rings
        .into_iter()
        .map(|(r, role)| {
            let role = match role.as_str() {
                "bottom" => crate::scene::cap_role(axis.index(), false),
                "top" => crate::scene::cap_role(axis.index(), true),
                _ => role,
            };
            let r = r
                .into_iter()
                .map(|p| {
                    let mut o = [0.0; 3];
                    for i in 0..3 {
                        o[perm[i]] = p[i];
                    }
                    o
                })
                .collect();
            (r, role)
        })
        .collect()
}

impl PB<'_> {
    fn ev(&self, e: &crate::expr::Expr, f: &Feature, what: &str) -> GeomResult<f64> {
        self.env.eval(e, &format!("{what} of feature '{}'", f.name))
    }
    fn ev3(&self, e: &[crate::expr::Expr; 3], f: &Feature, what: &str) -> GeomResult<V3> {
        Ok([self.ev(&e[0], f, what)?, self.ev(&e[1], f, what)?, self.ev(&e[2], f, what)?])
    }

    fn leaf(&mut self, f: &Feature, rings: Vec<(Vec<V3>, String)>, xf: &Aff3, suffix: &str, tag: &str) -> Node {
        let key = (f.id, xf.key(), format!("{suffix}{tag}"));
        if let Some(&i) = self.memo.get(&key) {
            return Node::Prim(i);
        }
        let rings = rings.into_iter().map(|(r, role)| (r.into_iter().map(|p| xf.apply(p)).collect(), role)).collect();
        self.prims.push(Arc::new(Prim::new_poly(f.id, format!("{}{suffix}", f.name), Poly3::new(rings), false)));
        self.memo.insert(key, self.prims.len() - 1);
        Node::Prim(self.prims.len() - 1)
    }

    fn step(&self, s: &TStep, f: &Feature) -> GeomResult<Aff3> {
        let axis = |a: Axis| match a {
            Axis::X => [1.0, 0.0, 0.0],
            Axis::Y => [0.0, 1.0, 0.0],
            Axis::Z => [0.0, 0.0, 1.0],
        };
        Ok(match s {
            TStep::Translate(v) => Aff3::translate(self.ev3(v, f, "translation")?),
            TStep::Rotate { axis: a, deg, about } => Aff3::rotation(
                axis(*a),
                self.ev(deg, f, "rotation angle")?.to_radians(),
                self.ev3(about, f, "rotation centre")?,
            ),
            TStep::Mirror { axis: a, at } => Aff3::mirror(a.index(), self.ev(at, f, "mirror position")?),
            TStep::Scale { factor, about } => {
                let k = self.ev(factor, f, "scale factor")?;
                if k <= 0.0 {
                    return Err(GeomError(format!("Transform '{}' has scale factor {k}; it must be positive", f.name)));
                }
                Aff3::scaling(k, self.ev3(about, f, "scale centre")?)
            }
            TStep::ScaleAniso { factors, about } => {
                let fv = self.ev3(factors, f, "scale factors")?;
                if fv.iter().any(|&v| !v.is_finite() || v <= 0.0) {
                    return Err(GeomError(format!(
                        "Transform '{}' ScaleAniso factors {fv:?} must be finite and positive",
                        f.name
                    )));
                }
                let c = self.ev3(about, f, "scale centre")?;
                Aff3 {
                    m: [[fv[0], 0.0, 0.0], [0.0, fv[1], 0.0], [0.0, 0.0, fv[2]]],
                    t: [c[0] * (1.0 - fv[0]), c[1] * (1.0 - fv[1]), c[2] * (1.0 - fv[2])],
                }
            }
        })
    }

    fn inst(&mut self, id: FeatureId, xf: &Aff3, suffix: &str) -> GeomResult<Node> {
        let Some(&fi) = self.index.get(&id) else { return Err(GeomError(format!("unknown feature id {id}"))) };
        let list = self.list;
        let f = &list.features[fi];
        if f.suppressed {
            return Ok(Node::Empty);
        }
        self.depth += 1;
        if self.depth > 256 {
            return Err(GeomError(format!("feature '{}' is nested more than 256 levels deep", f.name)));
        }
        let r = self.inst_op(f, xf, suffix);
        self.depth -= 1;
        r
    }

    /// The counter-clockwise polygon of a `Rect` or `Polygon` profile with its edge roles.
    fn profile(&self, id: FeatureId) -> GeomResult<(Vec<V2>, Vec<String>, String)> {
        let Some(&fi) = self.index.get(&id) else { return Err(GeomError(format!("unknown feature id {id}"))) };
        let f = &self.list.features[fi];
        let ev2 = |e: &[crate::expr::Expr; 2], w: &str| -> GeomResult<V2> {
            Ok([self.ev(&e[0], f, w)?, self.ev(&e[1], f, w)?])
        };
        match &f.op {
            Op::Rect { min, max } => {
                let (a, b) = (ev2(min, "min corner")?, ev2(max, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                if hi[0] <= lo[0] || hi[1] <= lo[1] {
                    return Err(GeomError(format!("Rect '{}' has zero or negative width or height", f.name)));
                }
                Ok((vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]], ["bottom", "right", "top", "left"].map(String::from).to_vec(), f.name.clone()))
            }
            Op::Polygon { pts, names } => {
                if pts.len() < 3 {
                    return Err(GeomError(format!("Polygon '{}' needs at least 3 points", f.name)));
                }
                let p: Vec<V2> = pts.iter().map(|q| ev2(q, "point")).collect::<GeomResult<_>>()?;
                let nm: Vec<String> = if names.is_empty() { (0..p.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
                let max_coord = p.iter().map(|q| q[0].abs().max(q[1].abs())).fold(0.0_f64, f64::max);
                if nm.len() != p.len() || polygon_area(&p).abs() <= (1e-12 * max_coord * max_coord).max(1e-300) {
                    return Err(GeomError(format!("Polygon '{}' has a wrong number of edge names or zero area", f.name)));
                }
                let (p, nm) = ccw_polygon(&p, &nm);
                Ok((p, nm, f.name.clone()))
            }
            op => Err(GeomError(format!(
                "{} '{}' cannot be extruded together with rotated, tapered or slanted geometry: only Rect and Polygon profiles are polyhedral",
                op.kind(),
                f.name
            ))),
        }
    }

    fn inst_op(&mut self, f: &Feature, xf: &Aff3, suffix: &str) -> GeomResult<Node> {
        match &f.op {
            Op::Box { min, max } => {
                let (a, b) = (self.ev3(min, f, "min corner")?, self.ev3(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])], [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])]);
                if (0..3).any(|k| hi[k] <= lo[k]) {
                    return Err(GeomError(format!("Box '{}' has zero or negative extent", f.name)));
                }
                Ok(self.leaf(f, rings_of_box(lo, hi), xf, suffix, ""))
            }
            Op::Extrude { profile, axis, from: z0, to: z1, taper_deg } => {
                let (a, b) = (self.ev(z0, f, "z0")?, self.ev(z1, f, "z1")?);
                if (b - a).abs() <= 0.0 {
                    return Err(GeomError(format!("Extrude '{}' has zero height", f.name)));
                }
                let (z0, z1) = (a.min(b), a.max(b));
                let (pts, roles, _) = self.profile(*profile)?;
                let taper = match taper_deg {
                    Some(t) => self.ev(t, f, "taper angle")?,
                    None => 0.0,
                };
                let n_pts = pts.len();
                let convex = (0..n_pts).all(|i| {
                    let e1 = sub2(pts[(i + 1) % n_pts], pts[i]);
                    let e2 = sub2(pts[(i + 2) % n_pts], pts[(i + 1) % n_pts]);
                    cross2(e1, e2) >= -1e-12 * norm2(e1) * norm2(e2)
                });
                if convex {
                    let off = (z1 - z0) * taper.to_radians().tan();
                    let rings = world_rings(prism_rings(&pts, &roles, z0, z1, off, &format!("Extrude '{}'", f.name))?, *axis);
                    return Ok(self.leaf(f, rings, xf, suffix, ""));
                }
                if taper != 0.0 {
                    return Err(GeomError(format!("Extrude '{}': a tapered extrusion needs a convex profile", f.name)));
                }
                // concave: a union of convex prisms over a triangulation; the diagonals are interior and vanish in the arrangement
                let p3: Vec<V3> = pts.iter().map(|p| [p[0], p[1], 0.0]).collect();
                let tris = crate::tess::triangulate(&p3, (0..pts.len() as u32).collect(), vec![]);
                let mut parts = vec![];
                for (k, t) in tris.iter().enumerate() {
                    let idx = [t[0] as usize, t[1] as usize, t[2] as usize];
                    let tp: Vec<V2> = idx.iter().map(|&i| pts[i]).collect();
                    let tr: Vec<String> = (0..3)
                        .map(|e| {
                            let (i, j) = (idx[e], idx[(e + 1) % 3]);
                            if (i + 1) % pts.len() == j {
                                roles[i].clone()
                            } else {
                                "diagonal".to_string()
                            }
                        })
                        .collect();
                    let rings = world_rings(prism_rings(&tp, &tr, z0, z1, 0.0, &format!("Extrude '{}'", f.name))?, *axis);
                    parts.push(self.leaf(f, rings, xf, suffix, &format!("#{k}")));
                }
                Ok(Node::Union(parts))
            }
            Op::Transform { input, steps } => {
                let mut t = Aff3::ID;
                for s in steps {
                    t = self.step(s, f)?.after(&t);
                }
                self.inst(*input, &xf.after(&t), suffix)
            }
            Op::Pattern { input, kind, n } => {
                let nn = self.ev(n, f, "count")?;
                if nn.fract() != 0.0 || !(1.0..=100_000.0).contains(&nn) {
                    return Err(GeomError(format!("Pattern '{}' count {nn} must be a whole number between 1 and 100000", f.name)));
                }
                let nn = nn as usize;
                let mut out = vec![];
                for i in 0..nn {
                    let t = match kind {
                        PatternKind::Linear { step } => Aff3::translate(mul3(self.ev3(step, f, "step")?, i as f64)),
                        PatternKind::Polar { axis, center, total_deg } => {
                            let k = match axis {
                                Axis::X => [1.0, 0.0, 0.0],
                                Axis::Y => [0.0, 1.0, 0.0],
                                Axis::Z => [0.0, 0.0, 1.0],
                            };
                            Aff3::rotation(k, (self.ev(total_deg, f, "angle")? * i as f64 / nn as f64).to_radians(), self.ev3(center, f, "centre")?)
                        }
                    };
                    out.push(self.inst(*input, &xf.after(&t), &format!("{suffix}[{i}]"))?);
                }
                Ok(Node::Union(out))
            }
            Op::Union { ids } => {
                let v = ids.iter().map(|i| self.inst(*i, xf, suffix)).collect::<GeomResult<Vec<_>>>()?;
                Ok(Node::Union(v.into_iter().filter(|n| *n != Node::Empty).collect()))
            }
            Op::Intersect { ids } => {
                let v: Vec<Node> = ids.iter().map(|i| self.inst(*i, xf, suffix)).collect::<GeomResult<Vec<_>>>()?.into_iter().filter(|n| *n != Node::Empty).collect();
                Ok(if v.is_empty() { Node::Empty } else { Node::Inter(v) })
            }
            Op::Difference { a, b } => {
                let a = self.inst(*a, xf, suffix)?;
                if a == Node::Empty {
                    return Ok(a);
                }
                let b = b.iter().map(|i| self.inst(*i, xf, suffix)).collect::<GeomResult<Vec<_>>>()?;
                Ok(Node::Diff(Box::new(a), b.into_iter().filter(|n| *n != Node::Empty).collect()))
            }
            Op::Imprint { target, .. } => self.inst(*target, xf, suffix),
            Op::Rect { .. } | Op::Polygon { .. } | Op::Contour { .. } | Op::Fillet2d { .. } | Op::Chamfer2d { .. } | Op::Offset2d { .. } => {
                Err(GeomError(format!("{} '{}' is a 2D profile: in a 3D model it must be the input of an Extrude", f.op.kind(), f.name)))
            }
            op => Err(GeomError(format!(
                "{} '{}' cannot be combined with rotated, tapered or slanted geometry in this build (curved surfaces need the prismatic or the body path)",
                op.kind(),
                f.name
            ))),
        }
    }
}

/// Scene of a polyhedral model.
pub fn build_scene(list: &FeatureList, cache: &mut Cache) -> GeomResult<Scene> {
    let _ = cache;
    list.validate()?;
    if let Some(f) = list.features.iter().find(|f| !f.suppressed && matches!(f.op, Op::Sheet { .. })) {
        return Err(GeomError(format!(
            "Sheet '{}' cannot be combined with rotated, tapered or slanted polyhedral geometry; use prismatic solids and stepped_airbridge for 3D models with 2D sheets",
            f.name
        )));
    }
    let mut env = Env::default();
    for p in &list.params {
        let v = env.eval(&p.value, &format!("parameter '{}'", p.name))?;
        env.vars.push((p.name.clone(), v));
    }
    let overlay = list
        .features
        .iter()
        .find(|f| matches!(f.op, Op::Overlay { .. }) && !f.suppressed)
        .ok_or_else(|| GeomError("the model has no Overlay feature; add one that lists the regions".into()))?;
    let Op::Overlay { regions, pins, naming } = &overlay.op else { unreachable!() };
    let index = list.features.iter().enumerate().map(|(i, f)| (f.id, i)).collect();
    let mut b = PB { list, env: &env, prims: vec![], memo: BTreeMap::new(), index, depth: 0 };
    let mut rx: Vec<RegionX> = vec![];
    for r in regions {
        let expr = b.inst(r.input, &Aff3::ID, "")?;
        rx.push(RegionX {
            name: r.name.clone(),
            kind: r.kind,
            feature: r.input,
            pinned_id: r.pinned_id,
            expr,
            parent: None,
            pml: None,
        });
    }
    let model_box = |prims: &[Arc<Prim>]| prims.iter().filter(|p| !p.aux).fold(Aabb::EMPTY, |a, p| a.union(&p.bbox3()));
    let mb = model_box(&b.prims);
    let diag = mb.diagonal();
    let after = list.features.iter().position(|f| f.id == overlay.id).unwrap_or(0);
    let mut auto_tags = vec![];
    let mut outward_pmls = vec![];
    for f in list.features[after..].iter().filter(|f| !f.suppressed) {
        match &f.op {
            Op::Cut { normal, offset, keep } => {
                let n = b.ev3(normal, f, "normal")?;
                let nl = norm3(n);
                if nl < 1e-12 {
                    return Err(GeomError(format!("Cut '{}' needs a nonzero normal", f.name)));
                }
                let (n, off) = (mul3(n, 1.0 / nl), b.ev(offset, f, "offset")? / nl);
                let sgn = if *keep == Keep::Above { 1.0 } else { -1.0 };
                let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let u = unit3(cross3(n, a));
                let v = cross3(n, u);
                let mc = if mb.is_empty() { [0.0; 3] } else { mb.center() };
                let dist_mc = (dot3(n, mc) - off).abs();
                let big = if mb.is_empty() { 10.0 * off.abs().max(1.0) } else { (10.0 * (diag + dist_mc)).max(1e-30) };
                let q = sub3(mc, mul3(n, dot3(n, mc) - off));
                let corner = |x: f64, y: f64, z: f64| {
                    add3(add3(q, add3(mul3(u, x * big), mul3(v, y * big))), mul3(n, sgn * z * big))
                };
                let c = |i: usize, j: usize, k: usize| corner([-1.0, 1.0][i], [-1.0, 1.0][j], k as f64);
                let rings = vec![
                    (vec![c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0)], "cut".to_string()),
                    (vec![c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], "far0".to_string()),
                    (vec![c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], "far1".to_string()),
                    (vec![c(0, 1, 0), c(1, 1, 0), c(1, 1, 1), c(0, 1, 1)], "far2".to_string()),
                    (vec![c(0, 0, 0), c(0, 1, 0), c(0, 1, 1), c(0, 0, 1)], "far3".to_string()),
                    (vec![c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], "far4".to_string()),
                ];
                b.prims.push(Arc::new(Prim::new_poly(f.id, f.name.clone(), Poly3::new(rings), true)));
                let h = Node::Prim(b.prims.len() - 1);
                for r in &mut rx {
                    if r.expr != Node::Empty {
                        r.expr = Node::Inter(vec![std::mem::replace(&mut r.expr, Node::Empty), h.clone()]);
                    }
                }
                auto_tags.push((f.id, "cut".to_string(), "symmetry".to_string()));
            }
            Op::Pml {
                window,
                sides,
                thickness,
                layers,
                grading,
                regions: only,
                mode,
                coord,
                center,
                axis: pml_axis,
                layer_grading,
            } => {
                let mark = b.prims.len();
                let win = match window.filter(|&w| w != 0) {
                    Some(win_id) => {
                        let wnode = b.inst(win_id, &Aff3::ID, "")?;
                        wnode.bbox(&b.prims)
                    }
                    None => {
                        if *mode == PmlGrowMode::Inward {
                            return Err(GeomError(format!(
                                "Pml '{}' in Inward mode requires a window feature (or set mode = Outward)",
                                f.name
                            )));
                        }
                        let mut bb = Aabb::EMPTY;
                        for r in rx.iter() {
                            let candidate = r.pml.is_none()
                                && r.parent.is_none()
                                && matches!(r.kind, RegionKind::Material)
                                && (only.is_empty() || only.contains(&r.name));
                            if candidate && r.expr != Node::Empty {
                                bb = bb.union(&r.expr.bbox(&b.prims));
                            }
                        }
                        bb
                    }
                };
                b.prims.truncate(mark);
                b.memo.retain(|_, v| *v < mark);
                if win.is_empty() {
                    return Err(GeomError(format!("Pml '{}' has an empty window", f.name)));
                }
                let resolved_coord = if *coord == PmlCoordKind::Auto { PmlCoordKind::Cartesian } else { *coord };
                let pml_center = match center {
                    Some(ce) => b.ev3(ce, f, "center")?,
                    None => win.center(),
                };
                let pml_axis_vec = match pml_axis {
                    Some(Axis::X) => [1.0, 0.0, 0.0],
                    Some(Axis::Y) => [0.0, 1.0, 0.0],
                    _ => [0.0, 0.0, 1.0],
                };
                let z_range = [win.lo[2], win.hi[2]];
                let is_auto_expr = |e: &crate::expr::Expr| -> bool {
                    match e {
                        crate::expr::Expr::Text(s) => {
                            s.trim().eq_ignore_ascii_case("auto") && b.env.get(s.trim()).is_none()
                        }
                        crate::expr::Expr::Num(v) => *mode == PmlGrowMode::Outward && *v <= 0.0,
                    }
                };
                let char_span = (win.hi[0] - win.lo[0]).max(win.hi[1] - win.lo[1]).max(win.hi[2] - win.lo[2]);
                let t = if is_auto_expr(thickness) {
                    (0.1 * char_span).max(1e-6)
                } else {
                    b.ev(thickness, f, "thickness")?
                };
                let nl = if is_auto_expr(layers) { 6.0 } else { b.ev(layers, f, "layers")? };
                let gr = if is_auto_expr(grading) { 2.0 } else { b.ev(grading, f, "grading")? };
                let lg = match layer_grading {
                    Some(e) => {
                        if is_auto_expr(e) {
                            2.0
                        } else {
                            b.ev(e, f, "layer_grading")?
                        }
                    }
                    None => {
                        if *mode == PmlGrowMode::Outward {
                            2.0
                        } else {
                            1.0
                        }
                    }
                };
                if t <= 0.0 || nl < 1.0 || gr <= 0.0 || lg <= 0.0 {
                    return Err(GeomError(format!(
                        "Pml '{}' needs thickness > 0, layers >= 1 and grading > 0",
                        f.name
                    )));
                }
                let all = [Side::XMin, Side::XMax, Side::YMin, Side::YMax, Side::ZMin, Side::ZMax];
                let sel: Vec<Side> = if sides.is_empty() { all.to_vec() } else { sides.clone() };
                if *mode == PmlGrowMode::Outward {
                    outward_pmls.push(crate::scene::OutwardPmlSpec {
                        feature: f.id,
                        name: f.name.clone(),
                        sides: sel,
                        window: win,
                        thickness: t,
                        layers: nl,
                        grading: gr,
                        layer_grading: lg,
                        coord: resolved_coord,
                        center: pml_center,
                        axis: pml_axis_vec,
                        r_in: 0.0,
                        z_range,
                        regions: only.clone(),
                        curved_outer: false,
                    });
                    continue;
                }
                let mut combos: Vec<[i8; 3]> = vec![];
                for code in 0..27 {
                    let (mut c, mut k) = ([0i8; 3], code);
                    for ci in c.iter_mut() {
                        *ci = (k % 3) as i8 - 1;
                        k /= 3;
                    }
                    if c != [0, 0, 0]
                        && (0..3)
                            .all(|a| c[a] == 0 || sel.contains(&if c[a] < 0 { all[2 * a] } else { all[2 * a + 1] }))
                    {
                        combos.push(c);
                    }
                }
                combos.sort_by_key(|c| {
                    let n = c.iter().filter(|&&x| x != 0).count();
                    let single = (0..3).find(|&a| c[a] != 0).map_or(0, |a| 2 * a + (c[a] > 0) as usize);
                    (n, if n == 1 { single } else { 0 }, (0..3).rev().map(|a| c[a] + 1).collect::<Vec<_>>())
                });
                let mut pieces: Vec<(Node, [i8; 3], String, PmlRole)> = vec![];
                for c in &combos {
                    let rng = |k: usize| match c[k] {
                        -1 => (win.lo[k] - t, win.lo[k]),
                        0 => (win.lo[k], win.hi[k]),
                        _ => (win.hi[k], win.hi[k] + t),
                    };
                    let piece = (0..3)
                        .filter(|&a| c[a] != 0)
                        .map(|a| format!("{}{}", ["x", "y", "z"][a], if c[a] < 0 { "min" } else { "max" }))
                        .collect::<Vec<_>>()
                        .join("_");
                    let (x, y, z) = (rng(0), rng(1), rng(2));
                    b.prims.push(Arc::new(Prim::new_poly(
                        f.id,
                        format!("{}[{piece}]", f.name),
                        Poly3::new(rings_of_box([x.0, y.0, z.0], [x.1, y.1, z.1])),
                        true,
                    )));
                    let role = match c.iter().filter(|&&x| x != 0).count() {
                        1 => PmlRole::Face,
                        2 => PmlRole::Edge,
                        _ => PmlRole::Corner,
                    };
                    pieces.push((Node::Prim(b.prims.len() - 1), *c, piece, role));
                }
                let pad_bb: Vec<Aabb> = pieces.iter().map(|(n, _, _, _)| n.bbox(&b.prims)).collect();
                let mut out: Vec<RegionX> = vec![];
                for r in rx.iter() {
                    let candidate = r.pml.is_none()
                        && r.parent.is_none()
                        && matches!(r.kind, RegionKind::Material)
                        && (only.is_empty() || only.contains(&r.name));
                    if !candidate || r.expr == Node::Empty {
                        out.push(r.clone());
                        continue;
                    }
                    let eb = r.expr.bbox(&b.prims);
                    let mut phys = r.clone();
                    phys.expr = Node::Diff(Box::new(r.expr.clone()), pieces.iter().map(|p| p.0.clone()).collect());
                    out.push(phys);
                    for ((node, c, piece, role), bb) in pieces.iter().zip(&pad_bb) {
                        if eb.overlaps(bb) {
                            out.push(RegionX {
                                name: format!("{}.pml_{piece}", r.name),
                                kind: RegionKind::Pml,
                                feature: r.feature,
                                pinned_id: None,
                                expr: Node::Inter(vec![r.expr.clone(), node.clone()]),
                                parent: Some(r.name.clone()),
                                pml: Some(crate::scene::PmlInfo {
                                    feature: f.id,
                                    sides: *c,
                                    window: win,
                                    thickness: t,
                                    layers: nl,
                                    grading: gr,
                                    coord: resolved_coord,
                                    mode: PmlGrowMode::Inward,
                                    center: pml_center,
                                    axis: pml_axis_vec,
                                    r_in: 0.0,
                                    z_range,
                                    layer_grading: lg,
                                    role: *role,
                                }),
                            });
                        }
                    }
                }
                rx = out;
            }
            _ => {}
        }
    }
    let mut prims = b.prims;
    for r in &mut rx {
        r.expr = std::mem::replace(&mut r.expr, Node::Empty).simplify(&prims);
    }
    let mut leaves = vec![];
    rx.iter().for_each(|r| r.expr.leaves(&mut leaves));
    let mut used = vec![false; prims.len()];
    for l in leaves {
        used[l] = true;
    }
    let mut map = vec![usize::MAX; prims.len()];
    let mut kept = vec![];
    for (i, p) in prims.drain(..).enumerate() {
        if used[i] {
            map[i] = kept.len();
            kept.push(p);
        }
    }
    rx.iter_mut().for_each(|r| r.expr.remap(&map));
    let bounds = model_box(&kept);
    Ok(Scene {
        dim: 3,
        env,
        prims: kept,
        regions: rx,
        sheets: vec![],
        imprints: vec![],
        generated_regions: std::collections::BTreeSet::new(),
        split_wires: vec![],
        pins: pins.clone(),
        bounds,
        warnings: vec![],
        naming: *naming,
        axis: 2,
        auto_tags,
        outward_pmls,
        bvh3: OnceLock::new(),
    })
}

fn map_node(n: &Node, map: &[Option<usize>]) -> Node {
    match n {
        Node::Prim(i) => map[*i].map_or(Node::Empty, Node::Prim),
        Node::Union(v) => Node::Union(v.iter().map(|x| map_node(x, map)).collect()),
        Node::Inter(v) => Node::Inter(v.iter().map(|x| map_node(x, map)).collect()),
        Node::Diff(a, b) => Node::Diff(Box::new(map_node(a, map)), b.iter().map(|x| map_node(x, map)).collect()),
        Node::Empty => Node::Empty,
    }
}

fn hull(mut p: Vec<V2>) -> Vec<V2> {
    p.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    p.dedup_by(|a, b| a == b);
    if p.len() < 3 {
        return p;
    }
    let mut h: Vec<V2> = vec![];
    for pass in 0..2 {
        let start = h.len();
        let it: Vec<V2> = if pass == 0 { p.clone() } else { p.iter().rev().copied().collect() };
        for q in it {
            while h.len() >= start + 2 && cross2(sub2(h[h.len() - 1], h[h.len() - 2]), sub2(q, h[h.len() - 2])) <= 0.0 {
                h.pop();
            }
            h.push(q);
        }
        h.pop();
    }
    h
}

struct Plane {
    n: V3,
    d: f64,
    o: V3,
    u: V3,
    v: V3,
}

/// Splits any 2D region in `cx2` that has multiple outer loops (`area > 0`) into one `Region` per
/// outer loop (together with its directly enclosed holes `outer == Some(outer_li)`), updating
/// `cx2.loops[..].region`, `cx2.edges[..].{left, right}`, and `cx2.bvh` so every connected planar
/// component becomes its own addressable cell with independent interior-point provenance.
fn split_disjoint_region_components(cx2: &mut Complex) {
    let needs_split =
        cx2.regions.iter().any(|r| r.loops.iter().filter(|&&li| cx2.loops[li as usize].area > 0.0).count() > 1);
    if !needs_split {
        return;
    }
    let old_regions = std::mem::take(&mut cx2.regions);
    let mut new_regions: Vec<Region> = Vec::with_capacity(old_regions.len() + 4);
    for reg in old_regions {
        let outers: Vec<u32> = reg.loops.iter().copied().filter(|&li| cx2.loops[li as usize].area > 0.0).collect();
        if outers.len() <= 1 {
            let new_rid = new_regions.len() as u32;
            for &li in &reg.loops {
                cx2.loops[li as usize].region = new_rid;
            }
            new_regions.push(reg);
            continue;
        }
        for (comp_idx, &o_li) in outers.iter().enumerate() {
            let mut comp_loops = vec![o_li];
            for &h_li in &reg.loops {
                if cx2.loops[h_li as usize].area <= 0.0
                    && (cx2.loops[h_li as usize].outer == Some(o_li)
                        || (comp_idx == 0 && cx2.loops[h_li as usize].outer.is_none()))
                {
                    comp_loops.push(h_li);
                }
            }
            let measure: f64 = comp_loops.iter().map(|&li| cx2.loops[li as usize].area).sum();
            let bbox = cx2.loops[o_li as usize]
                .edges
                .iter()
                .fold(Aabb::EMPTY, |b, &(e, _)| b.union(&cx2.edges[e as usize].bbox));
            let new_rid = new_regions.len() as u32;
            for &li in &comp_loops {
                cx2.loops[li as usize].region = new_rid;
            }
            new_regions.push(Region {
                name: format!("{}#{comp_idx}", reg.name),
                kind: reg.kind,
                feature: reg.feature,
                pinned_id: reg.pinned_id,
                scene_index: reg.scene_index,
                measure,
                bbox,
                loops: comp_loops,
                parent: reg.parent,
            });
        }
    }
    for lp in &cx2.loops {
        let r = Some(lp.region);
        for &(e, fwd) in &lp.edges {
            if fwd {
                cx2.edges[e as usize].left = r;
            } else {
                cx2.edges[e as usize].right = r;
            }
        }
    }
    cx2.regions = new_regions;
    cx2.rebuild_bvh();
}

/// Guaranteed-interior 2D sample point inside `cell` of `cx2` (never falling back to `[0.0, 0.0]`).
fn planar_cell_interior_point(cx2: &Complex, cell: u32) -> V2 {
    if let Some(pt) = crate::stack::interior_point(cx2, cell) {
        return pt;
    }
    let reg = &cx2.regions[cell as usize];
    let mut pts3: Vec<V3> = Vec::new();
    let build_ring = |lp: &Loop, pts3: &mut Vec<V3>| -> Vec<u32> {
        let mut ring = Vec::with_capacity(lp.edges.len());
        for &(e, fwd) in &lp.edges {
            let ed = &cx2.edges[e as usize];
            let q = cx2.curves[ed.curve as usize].eval(if fwd { ed.t0 } else { ed.t1 });
            let id = pts3.len() as u32;
            pts3.push([q[0], q[1], 0.0]);
            ring.push(id);
        }
        ring
    };
    for &l in &reg.loops {
        let lp = &cx2.loops[l as usize];
        if lp.area <= 0.0 {
            continue;
        }
        let outer = build_ring(lp, &mut pts3);
        let holes: Vec<Vec<u32>> = reg
            .loops
            .iter()
            .filter(|&&h| cx2.loops[h as usize].outer == Some(l))
            .map(|&h| build_ring(&cx2.loops[h as usize], &mut pts3))
            .collect();
        let tris = crate::tess::triangulate(&pts3, outer, holes);
        if let Some(best_t) = tris.into_iter().max_by(|t1, t2| {
            let a1 = cross2(
                sub2(
                    [pts3[t1[1] as usize][0], pts3[t1[1] as usize][1]],
                    [pts3[t1[0] as usize][0], pts3[t1[0] as usize][1]],
                ),
                sub2(
                    [pts3[t1[2] as usize][0], pts3[t1[2] as usize][1]],
                    [pts3[t1[0] as usize][0], pts3[t1[0] as usize][1]],
                ),
            )
            .abs();
            let a2 = cross2(
                sub2(
                    [pts3[t2[1] as usize][0], pts3[t2[1] as usize][1]],
                    [pts3[t2[0] as usize][0], pts3[t2[0] as usize][1]],
                ),
                sub2(
                    [pts3[t2[2] as usize][0], pts3[t2[2] as usize][1]],
                    [pts3[t2[0] as usize][0], pts3[t2[0] as usize][1]],
                ),
            )
            .abs();
            a1.total_cmp(&a2)
        }) {
            let (a, b, c) = (pts3[best_t[0] as usize], pts3[best_t[1] as usize], pts3[best_t[2] as usize]);
            return [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0];
        }
    }
    let c = reg.bbox.center();
    [c[0], c[1]]
}

/// The region complex of a polyhedral scene.
pub fn build(scene: &Scene, cache: &mut Cache) -> GeomResult<Complex> {
    let diag = scene.bounds.diagonal();
    if diag.is_nan() || diag <= 0.0 || !diag.is_finite() {
        return Err(GeomError("the model has no extent: no region has any volume".into()));
    }
    let tol = 1e-9 * diag;
    let band = crate::arrange::GRAZE_K * tol;
    let c0 = scene.bounds.center();
    let prims = &scene.prims;
    // planes of all faces (O(F_raw log P_planes) quantized spatial BTreeMap deduplication)
    let mut planes: Vec<Plane> = vec![];
    let mut owners: Vec<Vec<(usize, usize, f64)>> = vec![];
    let mut owner_bboxes: Vec<Vec<(usize, Aabb)>> = vec![];
    let mut plane_buckets: BTreeMap<(i64, i64, i64, i64), Vec<usize>> = BTreeMap::new();
    let merge_tol = 1e-12 * diag;
    let w_n = 1e-2_f64;
    let delta_n = 1.5e-5_f64; // > sqrt(2 * 1e-10) ≈ 1.4142e-5
    let w_d = (64.0 * tol).max(1e-300);
    for (i, p) in prims.iter().enumerate() {
        for (j, f) in p.poly.as_ref().unwrap().faces.iter().enumerate() {
            if f.ring.iter().any(|q| (dot3(f.n, *q) - f.d).abs() > 8.0 * tol) {
                return Err(GeomError(format!("a face of '{}' is not planar within the tolerance", p.name)));
            }
            let mut f_bbox = Aabb::EMPTY;
            for &q in &f.ring {
                f_bbox.grow(q);
            }
            let f_bbox_pad = f_bbox.pad(band);
            let flip = (0..3).find(|&k| f.n[k].abs() > 1e-9).is_some_and(|k| f.n[k] < 0.0);
            let (n, d, sgn) = if flip { (mul3(f.n, -1.0), -f.d, -1.0) } else { (f.n, f.d, 1.0) };
            let d_rel = d - dot3(n, c0);
            // Since |Δn| < 1.42e-5 and |q.d - d| <= band, |(q.d - q.n·c0) - d_rel| <= band + |Δn| * |c0|.
            let d_slack = band + delta_n * norm3(c0);
            let w_dr = (64.0 * d_slack).max(w_d);
            let nx0 = ((n[0] - delta_n) / w_n).floor() as i64;
            let nx1 = ((n[0] + delta_n) / w_n).floor() as i64;
            let ny0 = ((n[1] - delta_n) / w_n).floor() as i64;
            let ny1 = ((n[1] + delta_n) / w_n).floor() as i64;
            let nz0 = ((n[2] - delta_n) / w_n).floor() as i64;
            let nz1 = ((n[2] + delta_n) / w_n).floor() as i64;
            let kd0 = ((d_rel - d_slack) / w_dr).floor() as i64;
            let kd1 = ((d_rel + d_slack) / w_dr).floor() as i64;
            let mut found_pid: Option<usize> = None;
            for nx in nx0..=nx1 {
                for ny in ny0..=ny1 {
                    for nz in nz0..=nz1 {
                        for kd in kd0..=kd1 {
                            if let Some(bucket) = plane_buckets.get(&(nx, ny, nz, kd)) {
                                for &cand_pid in bucket {
                                    let q = &planes[cand_pid];
                                    if dot3(q.n, n) > 1.0 - 1e-10 {
                                        let dd = (q.d - d).abs();
                                        if dd <= merge_tol {
                                            found_pid = Some(found_pid.map_or(cand_pid, |cur| cur.min(cand_pid)));
                                        } else if dd <= band {
                                            if let Some((oi, _)) = owner_bboxes[cand_pid]
                                                .iter()
                                                .find(|&&(oi, ref obb)| oi != i && f_bbox_pad.overlaps(obb))
                                            {
                                                return Err(GeomError(format!(
                                                    "faces of '{}' and '{}' lie on parallel planes {:.3e} m apart, close to but not within the tolerance {:.1e} m: make them coplanar or move them apart",
                                                    prims[*oi].name, p.name, dd, merge_tol
                                                )));
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            let pid = found_pid.unwrap_or_else(|| {
                let a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
                let u = unit3(cross3(n, a));
                let new_pid = planes.len();
                planes.push(Plane { n, d, o: mul3(n, d), u, v: cross3(n, u) });
                owners.push(vec![]);
                owner_bboxes.push(vec![]);
                let key = (
                    (n[0] / w_n).floor() as i64,
                    (n[1] / w_n).floor() as i64,
                    (n[2] / w_n).floor() as i64,
                    (d_rel / w_dr).floor() as i64,
                );
                plane_buckets.entry(key).or_default().push(new_pid);
                new_pid
            });
            owners[pid].push((i, j, sgn));
            owner_bboxes[pid].push((i, f_bbox));
        }
    }
    let nsr = scene.regions.len();
    let mut fin: Vec<Option<u32>> = vec![None; nsr];
    // generated (Pml) regions that end up with no face anywhere are dropped below
    let mut regions: Vec<Region> = vec![];
    for (i, r) in scene.regions.iter().enumerate() {
        if !matches!(r.kind, RegionKind::Hole | RegionKind::Void) {
            fin[i] = Some(regions.len() as u32);
            regions.push(Region {
                name: r.name.clone(),
                kind: r.kind,
                feature: r.feature,
                pinned_id: r.pinned_id,
                scene_index: i,
                measure: 0.0,
                bbox: Aabb::EMPTY,
                loops: vec![],
                parent: None,
            });
        }
    }
    let leaves: Vec<Vec<usize>> = scene
        .regions
        .iter()
        .map(|r| {
            let mut v = vec![];
            r.expr.leaves(&mut v);
            v.sort_unstable();
            v.dedup();
            v
        })
        .collect();
    let h = diag / (2.0 * 2f64.sqrt());
    let plane_bounds = Aabb::new([-h, -h, 0.0], [h, h, 0.0]);
    let prim_bvh = AabbBvh3::build(prims.iter().map(|p| Bbox3::from_aabb(&p.bbox3())).collect());

    let mut faces: Vec<Face> = vec![];
    let mut plane_data: Vec<PlaneData> = vec![];
    let mut cell_face: Vec<BTreeMap<u32, u32>> = vec![]; // per plane: 2D region id -> face id (filled after sorting)
    struct Cand {
        plane: usize,
        cell: u32,
        face: Face,
    }
    let mut cands: Vec<Cand> = vec![];
    for (pi, pl) in planes.iter().enumerate() {
        let to2 = |p: V3| -> V2 {
            let d = sub3(p, pl.o);
            [dot3(d, pl.u), dot3(d, pl.v)]
        };
        let mut own_map: BTreeMap<usize, (usize, f64)> = BTreeMap::new();
        let mut cand_prims: Vec<usize> = Vec::new();
        for &(i, j, sgn) in &owners[pi] {
            own_map.entry(i).or_insert((j, sgn));
            cand_prims.push(i);
        }
        prim_bvh.query_plane(pl.n, pl.d, 2.0 * tol, |id| cand_prims.push(id as usize));
        cand_prims.sort_unstable();
        cand_prims.dedup();

        let mut pmap: Vec<Option<usize>> = vec![None; prims.len()];
        let mut sprims: Vec<Arc<Prim>> = vec![];
        let mut interior_side: Vec<f64> = vec![]; // 0 for non-owners
        let mut section: Vec<Vec<V2>> = vec![];
        for i in cand_prims {
            let p = &prims[i];
            let poly = p.poly.as_ref().unwrap();
            let own = own_map.get(&i).copied();
            let pts: Vec<V2> = if let Some((j, _)) = own {
                poly.faces[j].ring.iter().map(|q| to2(*q)).collect()
            } else {
                let mut cr: Vec<V2> = vec![];
                for f in &poly.faces {
                    for k in 0..f.ring.len() {
                        let (a, b) = (f.ring[k], f.ring[(k + 1) % f.ring.len()]);
                        let (da, db) = (dot3(pl.n, a) - pl.d, dot3(pl.n, b) - pl.d);
                        if da.abs() <= tol {
                            cr.push(to2(a));
                        } else if (da < 0.0) != (db < 0.0) && db.abs() > tol {
                            cr.push(to2(add3(a, mul3(sub3(b, a), da / (da - db)))));
                        }
                    }
                }
                // merge crossings closer than the undecidable band (a plane through a corner crosses its edges at nearly one point)
                let mut uniq: Vec<V2> = vec![];
                for q in cr {
                    if !uniq.iter().any(|u| dist2(*u, q) <= band) {
                        uniq.push(q);
                    }
                }
                hull(uniq)
            };
            let mut pts = pts;
            if pts.len() < 3 || polygon_area(&pts).abs() < 1e-3 * band * band {
                continue;
            }
            if polygon_area(&pts) < 0.0 {
                pts.reverse();
            }
            let names: Vec<String> = (0..pts.len()).map(|k| format!("e{k}")).collect();
            let prim = Prim::new(p.feature, p.name.clone(), LShape::Poly { pts: pts.clone(), names }, Xf2::ID, p.aux)?;
            pmap[i] = Some(sprims.len());
            sprims.push(Arc::new(prim));
            interior_side.push(own.map_or(0.0, |o| -o.1));
            section.push(pts);
        }
        if sprims.is_empty() {
            plane_data.push(PlaneData { n: pl.n, d: pl.d, o: pl.o, u: pl.u, v: pl.v, cx: empty_complex(tol) });
            cell_face.push(BTreeMap::new());
            continue;
        }
        let exprs: Vec<Node> = scene.regions.iter().map(|r| map_node(&r.expr, &pmap).simplify(&sprims)).collect();
        let painter = |bit: &dyn Fn(usize) -> bool| -> Option<usize> {
            for (i, r) in scene.regions.iter().enumerate().rev() {
                if exprs[i].eval(bit) {
                    return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) { None } else { Some(i) };
                }
            }
            None
        };
        type ClassPair = (Option<usize>, Option<usize>);
        let classes: RefCell<(Vec<ClassPair>, BTreeMap<ClassPair, usize>)> = RefCell::new((vec![], BTreeMap::new()));
        let classify = |bit: &dyn Fn(usize) -> bool| -> Option<usize> {
            let above = painter(&|j| bit(j) && interior_side[j] >= 0.0);
            let below = painter(&|j| bit(j) && interior_side[j] <= 0.0);
            if above.is_none() && below.is_none() {
                return None;
            }
            let pair = (above, below);
            let mut st = classes.borrow_mut();
            if let Some(&idx) = st.1.get(&pair) {
                return Some(idx);
            }
            let idx = st.0.len();
            st.0.push(pair);
            st.1.insert(pair, idx);
            Some(idx)
        };
        let synth = || -> Vec<RegionX> {
            (0..classes.borrow().0.len())
                .map(|n| RegionX {
                    name: format!("c{n}"),
                    kind: RegionKind::Material,
                    feature: 0,
                    pinned_id: None,
                    expr: Node::Empty,
                    parent: None,
                    pml: None,
                })
                .collect()
        };
        let ps = Scene {
            dim: 2,
            env: scene.env.clone(),
            prims: sprims.clone(),
            regions: vec![],
            sheets: vec![],
            imprints: vec![],
            generated_regions: std::collections::BTreeSet::new(),
            split_wires: vec![],
            pins: vec![],
            bounds: plane_bounds,
            warnings: vec![],
            naming: NameScheme::Feature,
            axis: 2,
            auto_tags: vec![],
            outward_pmls: vec![],
            bvh3: OnceLock::new(),
        };
        let mut cx2 = arrange_with(&ps, cache, &classify, &synth).map_err(|e| {
            GeomError(format!("plane n = ({:.3}, {:.3}, {:.3}), d = {:.6e}: {}", pl.n[0], pl.n[1], pl.n[2], pl.d, e.0))
        })?;
        split_disjoint_region_components(&mut cx2);
        let tuples = classes.into_inner().0;
        let lift = |q: V2| add3(pl.o, add3(mul3(pl.u, q[0]), mul3(pl.v, q[1])));
        for (r, reg) in cx2.regions.iter().enumerate() {
            let (above, below) = tuples[reg.scene_index];
            if above == below || reg.loops.is_empty() || reg.measure <= 0.0 {
                continue;
            }
            let pt = planar_cell_interior_point(&cx2, r as u32);
            let (first, second) = (below.and_then(|s| fin[s]), above.and_then(|s| fin[s]));
            let name_prov = match (first, second) {
                (Some(x), Some(y)) => {
                    let (mut a, mut b) = (regions[x as usize].name.clone(), regions[y as usize].name.clone());
                    if a > b {
                        std::mem::swap(&mut a, &mut b);
                    }
                    (format!("{a}|{b}"), vec![])
                }
                _ => {
                    let (rs, side) = if second.is_some() { (above.unwrap(), 1.0) } else { (below.unwrap(), -1.0) };
                    let mut best: Option<(u8, u8, u32, String, String)> = None;
                    for &(i, j, sgn) in &owners[pi] {
                        let Some(k) = pmap[i] else { continue };
                        let s = &section[k];
                        let inside =
                            (0..s.len()).all(|e| cross2(sub2(s[(e + 1) % s.len()], s[e]), sub2(pt, s[e])) >= -band);
                        if !inside {
                            continue;
                        }
                        let p = &prims[i];
                        let cand = (
                            u8::from(leaves[rs].binary_search(&i).is_err()),
                            u8::from(-sgn != side),
                            p.feature,
                            p.name.clone(),
                            p.poly.as_ref().unwrap().faces[j].role.clone(),
                        );
                        if best.as_ref().is_none_or(|b| cand < *b) {
                            best = Some(cand);
                        }
                    }
                    let rname = &scene.regions[rs].name;
                    match best {
                        Some((_, _, feature, inst, role)) => {
                            let nm = match scene.naming {
                                NameScheme::Feature => format!("{inst}.{role}"),
                                _ => format!("{rname}.{role}"),
                            };
                            (nm, vec![Prov { feature, instance: inst, role }])
                        }
                        None => (format!("{rname}.face"), vec![]),
                    }
                }
            };
            let mut bbox = Aabb::EMPTY;
            for &l in &reg.loops {
                for &(e, _) in &cx2.loops[l as usize].edges {
                    let ed = &cx2.edges[e as usize];
                    let c = &cx2.curves[ed.curve as usize];
                    bbox.grow(lift(c.eval(ed.t0)));
                    bbox.grow(lift(c.eval(ed.t1)));
                }
            }
            cands.push(Cand {
                plane: pi,
                cell: r as u32,
                face: Face {
                    name: name_prov.0,
                    geom: FaceGeom::Planar { plane: pi as u32, cell: r as u32 },
                    first,
                    second,
                    prov: name_prov.1,
                    area: reg.measure,
                    bbox,
                },
            });
        }
        plane_data.push(PlaneData { n: pl.n, d: pl.d, o: pl.o, u: pl.u, v: pl.v, cx: cx2 });
        cell_face.push(BTreeMap::new());
    }
    // deterministic face order: first origin, then plane and cell
    cands.sort_by_key(|c| {
        let k = c.face.prov.iter().map(|p| (p.feature, p.instance.clone(), p.role.clone())).min().unwrap_or((
            u32::MAX,
            c.face.name.clone(),
            String::new(),
        ));
        (k, c.plane, c.cell)
    });
    for (fi, c) in cands.iter().enumerate() {
        cell_face[c.plane].insert(c.cell, fi as u32);
    }
    faces.extend(cands.into_iter().map(|c| c.face));
    if scene.naming == NameScheme::Numbered {
        let mut count = vec![0usize; regions.len()];
        for f in faces.iter_mut().filter(|f| f.first.is_none() || f.second.is_none()) {
            let r = f.first.or(f.second).unwrap() as usize;
            count[r] += 1;
            f.name = format!("{}.{}", regions[r].name, count[r]);
        }
    }
    // volumes by the divergence theorem, bounding boxes from the faces
    for f in &faces {
        let FaceGeom::Planar { plane, .. } = f.geom else { continue };
        let pd = &plane_data[plane as usize];
        let off = pd.d - dot3(pd.n, c0);
        if let Some(r) = f.first {
            regions[r as usize].measure += off * f.area / 3.0;
        }
        if let Some(r) = f.second {
            regions[r as usize].measure -= off * f.area / 3.0;
        }
        for r in [f.first, f.second].into_iter().flatten() {
            regions[r as usize].bbox = regions[r as usize].bbox.union(&f.bbox);
        }
    }
    // edges: cell boundaries merged by 3D line (O(E log E) via AabbBvh3 + deterministic union-find)
    struct RawSeg {
        p: V3,
        q: V3,
        d: V3,
        len: f64,
        faces: Vec<u32>,
    }
    struct Seg {
        a: f64,
        b: f64,
        faces: Vec<u32>,
    }
    struct Line {
        o: V3,
        d: V3,
        segs: Vec<Seg>,
    }
    let mut raw_segs: Vec<RawSeg> = Vec::new();
    let mut raw_boxes: Vec<Bbox3> = Vec::new();
    for (pi, pd) in plane_data.iter().enumerate() {
        let lift = |q: V2| add3(pd.o, add3(mul3(pd.u, q[0]), mul3(pd.v, q[1])));
        for ed in &pd.cx.edges {
            let fs: Vec<u32> =
                [ed.left, ed.right].into_iter().flatten().filter_map(|c| cell_face[pi].get(&c).copied()).collect();
            if fs.is_empty() {
                continue;
            }
            let c = &pd.cx.curves[ed.curve as usize];
            let (p, q) = (lift(c.eval(ed.t0)), lift(c.eval(ed.t1)));
            let diff = sub3(q, p);
            let len = norm3(diff);
            if len <= tol {
                continue;
            }
            let d = mul3(diff, 1.0 / len);
            raw_boxes.push(Bbox3::new(p, q));
            raw_segs.push(RawSeg { p, q, d, len, faces: fs });
        }
    }
    let n_raw = raw_segs.len();
    let mut uf_parent: Vec<usize> = (0..n_raw).collect();
    fn uf_find(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    if n_raw > 1 {
        let seg_bvh = AabbBvh3::build(raw_boxes.clone());
        for i in 0..n_raw {
            seg_bvh.query_box(&raw_boxes[i], 4.0 * tol, |j_u32| {
                let j = j_u32 as usize;
                if j <= i {
                    return;
                }
                let (si, sj) = (&raw_segs[i], &raw_segs[j]);
                let (ref_p, ref_d, o1, o2) =
                    if si.len >= sj.len { (si.p, si.d, sj.p, sj.q) } else { (sj.p, sj.d, si.p, si.q) };
                if norm3(cross3(ref_d, sub3(o1, ref_p))) <= 2.5 * tol
                    && norm3(cross3(ref_d, sub3(o2, ref_p))) <= 2.5 * tol
                {
                    let ri = uf_find(&mut uf_parent, i);
                    let rj = uf_find(&mut uf_parent, j);
                    if ri != rj {
                        let (lo, hi) = if ri < rj { (ri, rj) } else { (rj, ri) };
                        uf_parent[hi] = lo;
                    }
                }
            });
        }
    }
    let mut root_to_line: Vec<usize> = vec![usize::MAX; n_raw];
    let mut comp_members: Vec<Vec<usize>> = Vec::new();
    for i in 0..n_raw {
        let r = uf_find(&mut uf_parent, i);
        if root_to_line[r] == usize::MAX {
            root_to_line[r] = comp_members.len();
            comp_members.push(Vec::new());
        }
        comp_members[root_to_line[r]].push(i);
    }
    let mut lines: Vec<Line> = Vec::with_capacity(comp_members.len());
    for members in comp_members {
        let best_i =
            *members.iter().max_by(|&&a, &&b| raw_segs[a].len.total_cmp(&raw_segs[b].len).then(b.cmp(&a))).unwrap();
        let ref_seg = &raw_segs[best_i];
        let flip = (0..3).find(|&k| ref_seg.d[k].abs() > 1e-9).is_some_and(|k| ref_seg.d[k] < 0.0);
        let ld = if flip { mul3(ref_seg.d, -1.0) } else { ref_seg.d };
        let lo = raw_segs[members[0]].p;
        let mut segs = Vec::with_capacity(members.len());
        for idx in members {
            let s = &raw_segs[idx];
            let (sa, sb) = (dot3(ld, sub3(s.p, lo)), dot3(ld, sub3(s.q, lo)));
            segs.push(Seg { a: sa.min(sb), b: sa.max(sb), faces: s.faces.clone() });
        }
        lines.push(Line { o: lo, d: ld, segs });
    }
    let mut edges3: Vec<(u32, usize, f64, Edge3)> = vec![];
    for (li, l) in lines.iter().enumerate() {
        let mut bp: Vec<f64> = l.segs.iter().flat_map(|s| [s.a, s.b]).collect();
        bp.sort_by(f64::total_cmp);
        bp.dedup_by(|a, b| (*a - *b).abs() <= 2.0 * tol);
        let mut pieces: Vec<(f64, f64, Vec<u32>)> = vec![];
        for w in bp.windows(2) {
            let mut fs: Vec<u32> = l
                .segs
                .iter()
                .filter(|s| s.a <= w[0] + 2.0 * tol && s.b >= w[1] - 2.0 * tol)
                .flat_map(|s| s.faces.iter().copied())
                .collect();
            fs.sort_unstable();
            fs.dedup();
            if fs.is_empty() {
                continue;
            }
            if fs.len() < 2 {
                if (w[1] - w[0]) > 2.0 * tol {
                    return Err(GeomError(
                        "polyhedral faces graze within the geometric tolerance at a shallow angle; move or rotate near-grazing features apart"
                            .into(),
                    ));
                }
                continue;
            }
            match pieces.last_mut() {
                Some(last) if (last.1 - w[0]).abs() <= 2.0 * tol && last.2 == fs => last.1 = w[1],
                _ => pieces.push((w[0], w[1], fs)),
            }
        }
        for (a, b, fs) in pieces {
            let (pa, pb) = (add3(l.o, mul3(l.d, a)), add3(l.o, mul3(l.d, b)));
            let mut names: Vec<&str> = fs.iter().map(|&f| faces[f as usize].name.as_str()).collect();
            names.sort_unstable();
            let mut bb = Aabb::EMPTY;
            bb.grow(pa);
            bb.grow(pb);
            edges3.push((
                fs[0],
                li,
                a,
                Edge3 {
                    name: names.join("/"),
                    geom: EdgeGeom::Segment { a: pa, b: pb },
                    v0: 0,
                    v1: 0,
                    faces: fs.clone(),
                    length: b - a,
                    bbox: bb,
                },
            ));
        }
    }
    edges3.sort_by(|x, y| (x.0, x.1).cmp(&(y.0, y.1)).then(x.2.total_cmp(&y.2)));
    let mut vertices: Vec<Vertex> = vec![];
    let mut vert_buckets: BTreeMap<(i64, i64, i64), Vec<u32>> = BTreeMap::new();
    let v_rad = 2.0 * tol;
    let v_step = (64.0 * tol).max(1e-300);
    let mut edges: Vec<Edge3> = vec![];
    for (_, _, _, mut e) in edges3 {
        let EdgeGeom::Segment { a, b } = e.geom else { unreachable!() };
        let mut ids = [0u32; 2];
        for (k, p) in [a, b].into_iter().enumerate() {
            let rel = sub3(p, c0);
            let kx0 = ((rel[0] - v_rad) / v_step).floor() as i64;
            let kx1 = ((rel[0] + v_rad) / v_step).floor() as i64;
            let ky0 = ((rel[1] - v_rad) / v_step).floor() as i64;
            let ky1 = ((rel[1] + v_rad) / v_step).floor() as i64;
            let kz0 = ((rel[2] - v_rad) / v_step).floor() as i64;
            let kz1 = ((rel[2] + v_rad) / v_step).floor() as i64;
            let mut found: Option<u32> = None;
            for kx in kx0..=kx1 {
                for ky in ky0..=ky1 {
                    for kz in kz0..=kz1 {
                        if let Some(bucket) = vert_buckets.get(&(kx, ky, kz)) {
                            for &cand_id in bucket {
                                if norm3(sub3(vertices[cand_id as usize].p, p)) <= v_rad {
                                    found = Some(found.map_or(cand_id, |cur| cur.min(cand_id)));
                                }
                            }
                        }
                    }
                }
            }
            ids[k] = found.unwrap_or_else(|| {
                let vid = vertices.len() as u32;
                vertices.push(Vertex { p, name: String::new(), edges: vec![] });
                let key = (
                    (rel[0] / v_step).floor() as i64,
                    (rel[1] / v_step).floor() as i64,
                    (rel[2] / v_step).floor() as i64,
                );
                vert_buckets.entry(key).or_default().push(vid);
                vid
            });
        }
        (e.v0, e.v1) = (ids[0], ids[1]);
        edges.push(e);
    }
    for (ei, e) in edges.iter().enumerate() {
        for v in [e.v0, e.v1] {
            vertices[v as usize].edges.push(ei as u32);
        }
    }
    for v in &mut vertices {
        let mut names: Vec<&str> = v
            .edges
            .iter()
            .flat_map(|&e| edges[e as usize].faces.iter().map(|&f| faces[f as usize].name.as_str()))
            .collect();
        names.sort_unstable();
        names.dedup();
        v.name = names.join("/");
    }
    // drop generated (Pml) regions that have no face at all (painted over or outside every solid)
    let mut used = vec![false; regions.len()];
    for f in &faces {
        for r in [f.first, f.second].into_iter().flatten() {
            used[r as usize] = true;
        }
    }
    let keep: Vec<bool> =
        regions.iter().enumerate().map(|(i, r)| used[i] || scene.regions[r.scene_index].pml.is_none()).collect();
    if keep.iter().any(|k| !k) {
        let mut newid = vec![None; regions.len()];
        let mut kept = vec![];
        for (i, r) in regions.drain(..).enumerate() {
            if keep[i] {
                newid[i] = Some(kept.len() as u32);
                kept.push(r);
            }
        }
        regions = kept;
        for f in &mut faces {
            f.first = f.first.and_then(|r| newid[r as usize]);
            f.second = f.second.and_then(|r| newid[r as usize]);
        }
        for r in &mut regions {
            r.parent = r.parent.and_then(|p| newid[p as usize]);
        }
        for x in fin.iter_mut() {
            *x = x.and_then(|r| newid[r as usize]);
        }
    }
    Ok(Complex {
        dim: 3,
        tol,
        origin: [c0[0], c0[1]],
        curves: vec![],
        regions,
        edges: vec![],
        vertices,
        loops: vec![],
        scene_to_region: fin,
        faces,
        edges3: edges,
        stack: None,
        planar: plane_data,
        axis: 2,
        bvh: crate::bvh::ComplexBvh::default(),
        complex3: None,
    })
}

fn empty_complex(tol: f64) -> Complex {
    Complex {
        dim: 2,
        tol,
        origin: [0.0; 2],
        curves: vec![],
        regions: vec![],
        edges: vec![],
        vertices: vec![],
        loops: vec![],
        scene_to_region: vec![],
        faces: vec![],
        edges3: vec![],
        stack: None,
        planar: vec![],
        axis: 2,
        bvh: crate::bvh::ComplexBvh::default(),
        complex3: None,
    }
}

#[cfg(test)]
mod tests {
    use crate::eval::Tier;
    use crate::model::{Axis, Keep, Model, TStep};

    fn rot(axis: Axis, deg: f64, about: [f64; 3]) -> TStep {
        TStep::Rotate { axis, deg: deg.into(), about: [about[0].into(), about[1].into(), about[2].into()] }
    }

    #[test]
    fn submicron_soi_waveguide_taper_and_concave_notch_evaluate_cleanly() {
        // 500 x 220 nm SOI waveguide polygon tapered over 2 um (< 1 um^2 cross-section)
        let (w0, h0, len, deg) = (500e-9_f64, 220e-9_f64, 2.0e-6_f64, 2.0_f64);
        let mut m = Model::new_3d();
        let prof =
            m.polygon_named("soi_wg", &[(0.0, 0.0), (w0, 0.0), (w0, h0), (0.0, h0)], &["bot", "right", "top", "left"]);
        let taper = m.extrude_tapered("taper", prof, 0.0, len, deg);
        m.overlay(&[("si", taper)]);
        let ev = m.eval(Tier::Complex).expect("sub-um^2 SOI polygon taper must evaluate");
        ev.complex().check().unwrap();
        let off = len * deg.to_radians().tan();
        let (w1, h1) = (w0 - 2.0 * off, h0 - 2.0 * off);
        // Exact prismatoid integral of (w0 - 2*off*u)*(h0 - 2*off*u) over u in [0, 1]
        let expected_vol = len * (2.0 * w0 * h0 + 2.0 * w1 * h1 + w0 * h1 + w1 * h0) / 6.0;
        assert!((ev.volume(0) - expected_vol).abs() <= 1e-9 * expected_vol);

        // Concave 500 nm notch on a 2 um waveguide rotated about X must NOT be misclassified as convex
        let mut mc = Model::new_3d();
        let notched = mc.polygon(
            "notched",
            &[
                (0.0, 0.0),
                (2.0e-6, 0.0),
                (2.0e-6, 1.0e-6),
                (1.25e-6, 1.0e-6),
                (1.25e-6, 0.5e-6),
                (0.75e-6, 0.5e-6),
                (0.75e-6, 1.0e-6),
                (0.0, 1.0e-6),
            ],
        );
        let beam = mc.extrude("beam", notched, 0.0, 1.5e-6);
        let tilted = mc.transform("tilted", beam, vec![rot(Axis::X, 12.0, [0.0; 3])]);
        mc.overlay(&[("si", tilted)]);
        let ev_c = mc.eval(Tier::Complex).expect("um-scale notched waveguide must triangulate cleanly");
        ev_c.complex().check().unwrap();
        let expected_notched = (2.0e-6 * 1.0e-6 - 0.5e-6 * 0.5e-6) * 1.5e-6;
        assert!(
            (ev_c.volume(0) - expected_notched).abs() <= 1e-9 * expected_notched,
            "got {} vs {expected_notched}",
            ev_c.volume(0)
        );

        // Nanoscale slanted cut far from world origin (no +1.0 m precision loss or miss)
        let mut mcut = Model::new_3d();
        let ox = 5.0e-3_f64;
        let blk = mcut.box_("blk", (ox, ox, 0.0), (ox + 1.0e-6, ox + 1.0e-6, 1.0e-6));
        mcut.overlay(&[("blk", blk)]);
        mcut.cut("slant", (1.0, 0.0, 1.0), ox + 1.0e-6, Keep::Below);
        let ev_cut = mcut.eval(Tier::Complex).expect("offset sub-um slanted cut must evaluate");
        ev_cut.complex().check().unwrap();
        let expected_cut = 0.5 * 1.0e-18;
        assert!((ev_cut.volume(0) - expected_cut).abs() <= 1e-6 * expected_cut);
    }

    #[test]
    fn disjoint_planar_components_receive_distinct_faces_and_provenance() {
        let mut m = Model::new_3d();
        let bar = m.box_("bar", (0.0, 0.0, 0.0), (0.2, 1.0, 0.2));
        let tilted = m.transform("tilted", bar, vec![rot(Axis::X, 10.0, [0.0, 0.0, 0.0])]);
        let row = m.linear_pattern("row", tilted, (1.0, 0.0, 0.0), 4.0);
        m.overlay(&[("bars", row)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        assert_eq!(ev.faces().len(), 24);
        let names: Vec<&str> = ev.faces().iter().map(|f| f.name.as_str()).collect();
        for k in 0..4 {
            for role in ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"] {
                let want = format!("bar[{k}].{role}");
                assert!(names.contains(&want.as_str()), "missing {want} in {names:?}");
            }
        }
    }

    #[test]
    fn semantic_needs_planar_keeps_identity_and_sweep_rotations_and_axis_cuts_on_stack() {
        // 1. Cylinder + parametric 0-deg and 360-deg non-sweep rotations stay on LayerStack
        let mut m = Model::new_3d();
        m.param("tilt", 0.0).param("full", -360.0);
        let host = m.box_("host", (-4.0, -4.0, 0.0), (4.0, 4.0, 2.0));
        let cyl = m.cylinder("pin", (0.0, 0.0, 0.0), 1.0, 2.0);
        let t_cyl = m.transform(
            "t_cyl",
            cyl,
            vec![
                TStep::Rotate { axis: Axis::X, deg: "tilt".into(), about: [0.0.into(), 0.0.into(), 0.0.into()] },
                TStep::Rotate { axis: Axis::Y, deg: "full".into(), about: [1.0.into(), 0.0.into(), 0.0.into()] },
                TStep::Rotate { axis: Axis::Z, deg: 45.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] },
            ],
        );
        // Unreferenced tilted helper feature must NOT force planar
        let unused_box = m.box_("unused_b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let _unused_tilt = m.transform("unused_tilt", unused_box, vec![rot(Axis::X, 27.0, [0.0; 3])]);
        m.overlay(&[("host", host), ("pin", t_cyl)]);
        m.param("nx", 1.0).param("ny", 0.0);
        m.push(
            "sym_cut",
            crate::model::Op::Cut {
                normal: ["nx".into(), "ny".into(), 0.0.into()],
                offset: (-3.0).into(),
                keep: Keep::Above,
            },
        );
        assert!(!super::needs_planar(&m.list), "0/360 non-sweep rotations and parametric axis cut must stay prismatic");
        let ev = m.eval(Tier::Complex).expect("prismatic cylinder with 0-deg non-sweep transform must evaluate");
        assert!(ev.layer_stack().is_some());
        assert!(ev.complex3().is_some());

        // 2. Non-zero tilt param switches the exact same model to planar
        let tilted_list = m.list.with(&[("tilt", 15.0)]);
        assert!(super::needs_planar(&tilted_list));

        // 3. Canceling non-sweep rotations (+25 then -25 around X) stay prismatic
        let mut mc = Model::new_3d();
        let c = mc.cylinder("c", (0.0, 0.0, 0.0), 0.8, 1.5);
        let tc = mc.transform("tc", c, vec![rot(Axis::X, 25.0, [0.0; 3]), rot(Axis::X, -25.0, [0.0; 3])]);
        mc.overlay(&[("c", tc)]);
        assert!(!super::needs_planar(&mc.list));
        assert!(mc.eval(Tier::Complex).unwrap().layer_stack().is_some());

        // 4. 90-deg and 180-deg non-sweep rotations still route to planar
        let mut m90 = Model::new_3d();
        let b90 = m90.box_("b", (0.0, 0.0, 0.0), (1.0, 2.0, 3.0));
        let t90 = m90.transform("t", b90, vec![rot(Axis::X, 90.0, [0.0; 3])]);
        m90.overlay(&[("b", t90)]);
        assert!(super::needs_planar(&m90.list));
        assert!(m90.eval(Tier::Complex).unwrap().layer_stack().is_none());
    }
}
