// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Prismatic 3D models as a *layer stack*: the model is cut at every z level where a solid starts or ends; each layer is a 2D
//! arrangement of the solids active in it, and the *overlay* is the common refinement of all layers (every layer boundary is an
//! edge of it, each overlay cell maps to one region per layer). 3D faces are derived from these: lateral faces are overlay
//! edges swept over runs of layers (merged while the sides, name and edge stay the same), caps are overlay cells at a level where
//! the region below differs from the region above. Names follow the 2D rules: `A|B` for interfaces, `<feature>.<role>` for boundaries.
//!
//! Exactness: volumes, face areas and projections are analytic (a lateral patch is a 2D curve times an interval; a cap is a
//! 2D cell), and the closure of every region (sum of outward area vectors = 0) is a self-check.

use crate::arrange::{arrange, arrange_with};
use crate::complex::*;
use crate::error::{GeomError, GeomResult};
use crate::math::*;
use crate::model::{Axis, NameScheme, RegionKind};
use crate::scene::{Cache, Node, RegionX, Scene};
use std::cell::RefCell;
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct Layer {
    pub z0: f64,
    pub z1: f64,
    /// the 2D partition of this layer (its own region ids; see `region_ids`)
    pub partition: Complex,
    /// final region id of every region of `partition`
    pub region_ids: Vec<Option<u32>>,
    /// final region id of every overlay cell in this layer (`None`: void or conductor cavity)
    pub region_of: Vec<Option<u32>>,
    /// true for overlay cells in this layer that lie inside a finite-thickness `Op::Sheet` conductor cavity (`[z_s, z_s + t_m]`)
    pub is_conductor_cavity: Vec<bool>,
}

#[derive(Clone, Debug)]
pub struct LayerStack {
    pub axis: Axis,
    pub layers: Vec<Layer>,
    /// the common refinement of all layer partitions and 2D sheets
    pub overlay: Complex,
    /// sheet name -> physical metal film thickness `t_m` (m) for `Op::Sheet` features
    pub sheet_thickness_m: std::collections::BTreeMap<String, f64>,
    /// sheet name -> substrate over-etch trench depth `t_e` (m) for `Op::Sheet` features
    pub sheet_etch_depth_m: std::collections::BTreeMap<String, f64>,
}

impl LayerStack {
    /// Number of cells of the common refinement (a count: the overlay itself lives in the internal sweep frame).
    pub fn overlay_region_count(&self) -> usize {
        self.overlay.regions.len()
    }
    pub fn overlay_edge_count(&self) -> usize {
        self.overlay.edges.len()
    }

    /// Z levels where layers start or end, ascending.
    pub fn levels(&self) -> Vec<f64> {
        let mut v: Vec<f64> = self.layers.iter().flat_map(|l| [l.z0, l.z1]).collect();
        v.dedup_by(|a, b| (*a - *b).abs() <= 1e-12 * a.abs().max(b.abs()).max(1.0));
        v
    }
}

fn substitute(n: &Node, active: &[bool]) -> Node {
    match n {
        Node::Prim(i) if !active[*i] => Node::Empty,
        Node::Union(v) => Node::Union(v.iter().map(|x| substitute(x, active)).collect()),
        Node::Inter(v) => Node::Inter(v.iter().map(|x| substitute(x, active)).collect()),
        Node::Diff(a, b) => {
            Node::Diff(Box::new(substitute(a, active)), b.iter().map(|x| substitute(x, active)).collect())
        }
        o => o.clone(),
    }
}

/// The painter rule over the regions whose expression is not `Empty` in a layer (`live`, ascending scene order).
fn painter(regions: &[RegionX], exprs: &[Node], live: &[usize], bit: &dyn Fn(usize) -> bool) -> Option<usize> {
    for &i in live.iter().rev() {
        if exprs[i].eval(bit) {
            let r = &regions[i];
            return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) { None } else { Some(i) };
        }
    }
    None
}

/// Boolean `Difference` / `Intersect` nodes that mix a curved solid (sphere, torus, cone, revolve) with a prismatic solid are
/// refused: the layers only see the prismatic operand (curved solids are not part of the planar arrangement) and the body pass
/// only sees the curved one, so `sphere - box` would silently lose its cavity and `box & sphere` its trimmed part. Auxiliary
/// primitives (Cut half-spaces, Pml pieces) are ignored, so cutting or wrapping a curved region in a Pml keeps working; so do
/// curved-minus-curved shells (`outer_sphere - inner_sphere`) and a curved cavity in a prismatic solid (`box - sphere`), which
/// the body pass paints exactly.
fn check_curved_booleans(scene: &Scene) -> GeomResult<()> {
    let prims = &scene.prims;
    // non-auxiliary leaves of a sub-expression, split into curved and prismatic
    fn split(n: &Node, prims: &[Arc<crate::prim::Prim>], curved: &mut Vec<usize>, flat: &mut Vec<usize>) {
        let mut lv = vec![];
        n.leaves(&mut lv);
        for i in lv {
            let p = &prims[i];
            if p.aux {
                continue;
            }
            if p.is_curved_solid() {
                curved.push(i);
            } else {
                flat.push(i);
            }
        }
    }
    let clash = |curved: &[usize], flat: &[usize]| -> Option<(usize, usize)> {
        curved.iter().find_map(|&c| {
            let cb = prims[c].bbox3();
            flat.iter().find(|&&f| prims[f].bbox3().overlaps(&cb)).map(|&f| (c, f))
        })
    };
    type ClashFn<'a> = dyn Fn(&[usize], &[usize]) -> Option<(usize, usize)> + 'a;
    fn walk(n: &Node, prims: &[Arc<crate::prim::Prim>], clash: &ClashFn<'_>) -> Option<(&'static str, usize, usize)> {
        match n {
            Node::Empty | Node::Prim(_) => None,
            Node::Union(v) => v.iter().find_map(|x| walk(x, prims, clash)),
            Node::Diff(a, b) => {
                let (mut ca, mut fa, mut cb, mut fb) = (vec![], vec![], vec![], vec![]);
                split(a, prims, &mut ca, &mut fa);
                b.iter().for_each(|x| split(x, prims, &mut cb, &mut fb));
                if let Some((c, f)) = clash(&ca, &fb) {
                    return Some(("Difference", c, f));
                }
                walk(a, prims, clash).or_else(|| b.iter().find_map(|x| walk(x, prims, clash)))
            }
            Node::Inter(v) => {
                let parts: Vec<(Vec<usize>, Vec<usize>)> = v
                    .iter()
                    .map(|x| {
                        let (mut c, mut f) = (vec![], vec![]);
                        split(x, prims, &mut c, &mut f);
                        (c, f)
                    })
                    .collect();
                for (i, (ci, _)) in parts.iter().enumerate() {
                    for (j, (_, fj)) in parts.iter().enumerate() {
                        if i != j {
                            if let Some((c, f)) = clash(ci, fj) {
                                return Some(("Intersect", c, f));
                            }
                        }
                    }
                }
                v.iter().find_map(|x| walk(x, prims, clash))
            }
        }
    }
    for r in &scene.regions {
        if let Some((op, c, f)) = walk(&r.expr, prims, &clash) {
            let (pc, pf) = (&prims[c], &prims[f]);
            let kind = match (&pc.body, &pc.rev) {
                (Some(b), _) => b.kind(),
                _ => "revolve",
            };
            return Err(GeomError(format!(
                "region '{}': a {op} combines the curved solid {kind} '{}' with the prismatic solid '{}'; Boolean subtraction/intersection on curved solids is not supported in the layer stack yet (planned for Phase 2A): paint the curved body as its own Overlay region instead (a later region wins), or keep the curved solid clear of the prismatic one",
                r.name, pc.name, pf.name
            )));
        }
    }
    Ok(())
}

/// True when `p` lies inside region `region` of the 2D complex `cx` (odd number of its loops contain the point).
fn region_contains(cx: &Complex, region: u32, p: V2) -> bool {
    cx.regions[region as usize].loops.iter().filter(|&&l| cx.point_in_loop_idx(l as usize, p)).count() % 2 == 1
}

/// Shrinks `best` to the smallest ray parameter `s > s_min` where the ray `m + s n` (`n` a unit vector) crosses edge `e` of `cx`.
/// Lines and circles are intersected exactly; ellipses through a fine chord polygon with a tolerant chord parameter, so that a ray
/// through a chord vertex is never missed.
fn ray_edge_hit(cx: &Complex, e: u32, m: V2, n: V2, s_min: f64, best: &mut f64) {
    use crate::curve::Curve;
    let ed = &cx.edges[e as usize];
    let c = &cx.curves[ed.curve as usize];
    let chord = |a: V2, b: V2, best: &mut f64| {
        let d = sub2(b, a);
        let den = cross2(n, d);
        if den.abs() > 1e-300 {
            let w = sub2(a, m);
            let (s, u) = (cross2(w, d) / den, cross2(w, n) / den);
            if s > s_min && (-1e-9..=1.0 + 1e-9).contains(&u) && s < *best {
                *best = s;
            }
        }
    };
    match c {
        Curve::Line { .. } => chord(c.eval(ed.t0), c.eval(ed.t1), best),
        Curve::Circle { c: cc, r } => {
            let w = sub2(m, *cc);
            let bq = dot2(w, n);
            let disc = bq * bq - (dot2(w, w) - r * r);
            if disc >= 0.0 {
                let sq = disc.sqrt();
                for s in [-bq - sq, -bq + sq] {
                    if s > s_min && s < *best {
                        let (t, _) = c.closest(add2(m, mul2(n, s)));
                        if c.in_range(t, ed.t0, ed.t1, 1e-9) {
                            *best = s;
                        }
                    }
                }
            }
        }
        Curve::Ellipse { .. } | Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => {
            let k = 256;
            let mut prev = c.eval(ed.t0);
            for i in 1..=k {
                let q = c.eval(ed.t0 + (ed.t1 - ed.t0) * i as f64 / k as f64);
                chord(prev, q, best);
                prev = q;
            }
        }
    }
}

/// A point strictly inside a cell of a 2D complex: halfway along an inward ray from a boundary point to the next boundary
/// crossing, tried from several boundary edges and positions and verified by point-in-region; a centred grid scan of the cell's
/// box is the last resort. `None` only for a cell without area.
pub(crate) fn interior_point(cx: &Complex, region: u32) -> Option<V2> {
    let r = &cx.regions[region as usize];
    let bb = r.bbox;
    let scale = (bb.hi[0] - bb.lo[0]).hypot(bb.hi[1] - bb.lo[1]);
    let scale = if scale.is_finite() && scale > 0.0 { scale } else { 1.0 };
    let s_min = 1e-9 * scale;
    let ray_from = |e: u32, fwd: bool, f: f64| -> Option<V2> {
        let ed = &cx.edges[e as usize];
        let t = ed.t0 + f * (ed.t1 - ed.t0);
        let c = &cx.curves[ed.curve as usize];
        let (m, tg) = (c.eval(t), c.tangent(t));
        if !(tg[0].is_finite() && tg[1].is_finite()) {
            return None;
        }
        let tg = if fwd { tg } else { mul2(tg, -1.0) };
        let n = perp(tg); // the region is on the left of the travel direction
        let mut best = f64::INFINITY;
        for &lp in &r.loops {
            for &(e2, _) in &cx.loops[lp as usize].edges {
                ray_edge_hit(cx, e2, m, n, s_min, &mut best);
            }
        }
        if !best.is_finite() {
            return None;
        }
        let q = add2(m, mul2(n, 0.5 * best));
        region_contains(cx, region, q).then_some(q)
    };
    let mut outer: Vec<u32> = r.loops.iter().copied().filter(|&l| cx.loops[l as usize].area > 0.0).collect();
    outer.extend(r.loops.iter().copied().filter(|&l| cx.loops[l as usize].area <= 0.0));
    for f in [0.5, 0.3, 0.7, 0.1, 0.9] {
        for &l in &outer {
            for &(e, fwd) in cx.loops[l as usize].edges.iter().take(16) {
                if let Some(q) = ray_from(e, fwd, f) {
                    return Some(q);
                }
            }
        }
    }
    // last resort: the verified grid point nearest the middle of the cell's box
    if bb.is_empty() || !(bb.lo[0].is_finite() && bb.hi[0].is_finite() && bb.lo[1].is_finite() && bb.hi[1].is_finite())
    {
        return None;
    }
    let mid = [0.5 * (bb.lo[0] + bb.hi[0]), 0.5 * (bb.lo[1] + bb.hi[1])];
    for k in [8usize, 32, 128] {
        let mut found: Option<(f64, V2)> = None;
        for i in 0..k {
            for j in 0..k {
                let q = [
                    bb.lo[0] + (bb.hi[0] - bb.lo[0]) * (i as f64 + 0.5) / k as f64,
                    bb.lo[1] + (bb.hi[1] - bb.lo[1]) * (j as f64 + 0.5) / k as f64,
                ];
                let d = dist2(q, mid);
                if found.is_none_or(|b| d < b.0) && region_contains(cx, region, q) {
                    found = Some((d, q));
                }
            }
        }
        if let Some((_, q)) = found {
            return Some(q);
        }
    }
    None
}

/// One z slab's 2D arrangement and simplified per-region Boolean expressions.
struct Raw {
    z0: f64,
    z1: f64,
    exprs: Vec<Node>,
    /// regions whose expression is not `Empty` in this layer, ascending
    live: Vec<usize>,
    cx: Complex,
}

/// True when the per-z-slab local arrangement path applies: many straight-sided layers without 2D sheets, curved solids,
/// curved 2D edges, non-Cartesian PMLs, or Y-sweep (which downstream 2D-wafer extrusion consumes via `stack.overlay`).
fn slab_path_applies(scene: &Scene, raws: &[Raw]) -> bool {
    if !scene.sheets.is_empty() || scene.axis == 1 || raws.len() <= 8 {
        return false;
    }
    if scene.prims.iter().any(|p| p.is_curved_solid()) {
        return false;
    }
    if scene.outward_pmls.iter().any(|p| p.coord != crate::model::PmlCoordKind::Cartesian)
        || scene
            .regions
            .iter()
            .any(|r| r.pml.as_ref().is_some_and(|p| p.coord != crate::model::PmlCoordKind::Cartesian))
    {
        return false;
    }
    if !scene.prims.iter().all(|p| p.segs.iter().all(|s| matches!(s.geom, crate::prim::DGeom::Line { .. }))) {
        return false;
    }
    raws.iter().all(|r| r.cx.curves.iter().all(|c| matches!(c, crate::curve::Curve::Line { .. })))
}

/// Builds a 1-cell rectangular `PlaneData` for a vertical wall spanning `p0 -> p1` horizontally and `[z0, z1]` along z.
/// The plane basis `(u, v, n)` is right-handed with `n = u x v` pointing from `first` (left of `p0 -> p1`) to `second` (right).
fn make_rect_plane(p0: V2, p1: V2, z0: f64, z1: f64, tol: f64) -> PlaneData {
    use crate::curve::Curve;
    let d2 = sub2(p1, p0);
    let len = norm2(d2);
    let dir = mul2(d2, 1.0 / len);
    let h = z1 - z0;
    let u = [dir[0], dir[1], 0.0];
    let v = [0.0, 0.0, 1.0];
    let n = [dir[1], -dir[0], 0.0];
    let o = [p0[0], p0[1], z0];
    let d = dot3(n, o);

    let curves = vec![
        Curve::Line { o: [0.0, 0.0], d: [1.0, 0.0] },
        Curve::Line { o: [len, 0.0], d: [0.0, 1.0] },
        Curve::Line { o: [0.0, h], d: [1.0, 0.0] },
        Curve::Line { o: [0.0, 0.0], d: [0.0, 1.0] },
    ];
    let vertices = vec![
        Vertex { p: [0.0, 0.0, 0.0], name: String::new(), edges: vec![0, 3] },
        Vertex { p: [len, 0.0, 0.0], name: String::new(), edges: vec![0, 1] },
        Vertex { p: [len, h, 0.0], name: String::new(), edges: vec![1, 2] },
        Vertex { p: [0.0, h, 0.0], name: String::new(), edges: vec![2, 3] },
    ];
    let mk_edge =
        |curve: u32, t0: f64, t1: f64, v0: u32, v1: u32, left: Option<u32>, right: Option<u32>, a: V2, b: V2| Edge {
            name: String::new(),
            curve,
            t0,
            t1,
            v0,
            v1,
            left,
            right,
            prov: vec![],
            owner_prims: vec![],
            length: t1 - t0,
            bbox: Aabb::new([a[0].min(b[0]), a[1].min(b[1]), 0.0], [a[0].max(b[0]), a[1].max(b[1]), 0.0]),
        };
    let edges = vec![
        mk_edge(0, 0.0, len, 0, 1, Some(0), None, [0.0, 0.0], [len, 0.0]),
        mk_edge(1, 0.0, h, 1, 2, Some(0), None, [len, 0.0], [len, h]),
        mk_edge(2, 0.0, len, 3, 2, None, Some(0), [0.0, h], [len, h]),
        mk_edge(3, 0.0, h, 0, 3, None, Some(0), [0.0, 0.0], [0.0, h]),
    ];
    let loops =
        vec![Loop { region: 0, edges: vec![(0, true), (1, true), (2, false), (3, false)], area: len * h, outer: None }];
    let regions = vec![Region {
        name: "wall".to_string(),
        kind: RegionKind::Material,
        feature: 0,
        pinned_id: None,
        scene_index: 0,
        measure: len * h,
        bbox: Aabb::new([0.0, 0.0, 0.0], [len, h, 0.0]),
        loops: vec![0],
        parent: None,
    }];
    let mut cx = Complex {
        dim: 2,
        tol,
        origin: [0.5 * len, 0.5 * h],
        curves,
        regions,
        edges,
        vertices,
        loops,
        scene_to_region: vec![Some(0)],
        faces: vec![],
        edges3: vec![],
        planar: vec![],
        axis: 2,
        stack: None,
        bvh: crate::bvh::ComplexBvh::default(),
        complex3: None,
    };
    cx.rebuild_bvh();
    PlaneData { n, d, o, u, v, cx }
}

/// Builds 3D edges (`EdgeGeom::Segment`) and vertices for a slab-stitched complex in `O(E log E)` using spatial grid indices
/// for vertical/horizontal lines and vertices plus a 1D sweep line per shared line (no linear scans).
fn build_slab_edges3(
    faces: &[Face],
    planar: &[PlaneData],
    levels: &[f64],
    tol: f64,
    diag: f64,
) -> (Vec<Edge3>, Vec<Vertex>) {
    use std::collections::BTreeMap;
    struct Line3 {
        o: V3,
        d: V3,
        segs: Vec<(f64, f64, u32)>,
    }
    let floor = (1e-15 * diag).max(f64::MIN_POSITIVE);
    let grid_h = (32.0 * tol).max(floor);
    let line_tol = (8.0 * tol).max(floor);
    let t_snap = (8.0 * tol).max(floor);
    let v_tol = (8.0 * tol).max(floor);

    let mut vlines: Vec<Line3> = vec![];
    let mut vline_grid: BTreeMap<(i64, i64), Vec<usize>> = BTreeMap::new();

    let ang_h = 1e-4_f64;
    let n_ang = (std::f64::consts::PI / ang_h).ceil() as i64;
    let mut hlines: Vec<Line3> = vec![];
    let mut hline_grid: BTreeMap<(usize, i64, i64), Vec<usize>> = BTreeMap::new();

    let level_idx = |z: f64| -> usize {
        let i = levels.partition_point(|&lz| lz < z);
        let mut best = (f64::INFINITY, 0usize);
        for cand in [i.saturating_sub(1), i.min(levels.len().saturating_sub(1))] {
            let d = (levels[cand] - z).abs();
            if d < best.0 {
                best = (d, cand);
            }
        }
        best.1
    };

    for (fi, f) in faces.iter().enumerate() {
        let FaceGeom::Planar { plane, cell } = f.geom else { continue };
        let pd = &planar[plane as usize];
        let lift = |q: V2| add3(pd.o, add3(mul3(pd.u, q[0]), mul3(pd.v, q[1])));
        for &li in &pd.cx.regions[cell as usize].loops {
            for &(e2, fwd2) in &pd.cx.loops[li as usize].edges {
                let ed = &pd.cx.edges[e2 as usize];
                let c = &pd.cx.curves[ed.curve as usize];
                let (q0, q1) = if fwd2 { (c.eval(ed.t0), c.eval(ed.t1)) } else { (c.eval(ed.t1), c.eval(ed.t0)) };
                let (p0, p1) = (lift(q0), lift(q1));
                let d = sub3(p1, p0);
                let len = norm3(d);
                if len <= tol {
                    continue;
                }
                if d[0].abs().max(d[1].abs()) <= 1e-9 * len {
                    // vertical segment
                    let gx = (p0[0] / grid_h).floor() as i64;
                    let gy = (p0[1] / grid_h).floor() as i64;
                    let mut found: Option<usize> = None;
                    for dx in -1..=1 {
                        for dy in -1..=1 {
                            if let Some(bucket) = vline_grid.get(&(gx + dx, gy + dy)) {
                                for &lid in bucket {
                                    let l = &vlines[lid];
                                    if dist2([l.o[0], l.o[1]], [p0[0], p0[1]]) <= line_tol
                                        && found.is_none_or(|prev| lid < prev)
                                    {
                                        found = Some(lid);
                                    }
                                }
                            }
                        }
                    }
                    let lid = match found {
                        Some(id) => id,
                        None => {
                            let id = vlines.len();
                            vlines.push(Line3 { o: [p0[0], p0[1], 0.0], d: [0.0, 0.0, 1.0], segs: vec![] });
                            vline_grid.entry((gx, gy)).or_default().push(id);
                            id
                        }
                    };
                    let (t0, t1) = (p0[2].min(p1[2]), p0[2].max(p1[2]));
                    vlines[lid].segs.push((t0, t1, fi as u32));
                } else {
                    // horizontal segment at a snapped z level
                    let zi = level_idx(0.5 * (p0[2] + p1[2]));
                    let l2 = d[0].hypot(d[1]);
                    let mut d2 = [d[0] / l2, d[1] / l2];
                    let mut ang = d2[1].atan2(d2[0]);
                    if ang < 0.0 {
                        d2 = mul2(d2, -1.0);
                        ang += std::f64::consts::PI;
                    }
                    if ang >= std::f64::consts::PI - 1e-12 {
                        ang = 0.0;
                        d2 = [1.0, 0.0];
                    }
                    let n2 = [-d2[1], d2[0]];
                    let rho = dot2([p0[0], p0[1]], n2);
                    let ba = (ang / ang_h).floor() as i64;
                    let br = (rho / grid_h).floor() as i64;
                    let mut found: Option<usize> = None;
                    for da in -1..=1 {
                        let (wa, qrho) = if ba + da < 0 {
                            (ba + da + n_ang, -rho)
                        } else if ba + da >= n_ang {
                            (ba + da - n_ang, -rho)
                        } else {
                            (ba + da, rho)
                        };
                        let qbr = (qrho / grid_h).floor() as i64;
                        for dr in -1..=1 {
                            if let Some(bucket) = hline_grid.get(&(zi, wa, qbr + dr)) {
                                for &lid in bucket {
                                    let l = &hlines[lid];
                                    let ld = [l.d[0], l.d[1]];
                                    if cross2(d2, ld).abs() <= 1e-7 {
                                        let lo = [l.o[0], l.o[1]];
                                        let e0 = cross2(sub2([p0[0], p0[1]], lo), ld).abs();
                                        let e1 = cross2(sub2([p1[0], p1[1]], lo), ld).abs();
                                        if e0 <= line_tol && e1 <= line_tol && found.is_none_or(|prev| lid < prev) {
                                            found = Some(lid);
                                        }
                                    }
                                }
                            }
                        }
                    }
                    let lid = match found {
                        Some(id) => id,
                        None => {
                            let id = hlines.len();
                            hlines.push(Line3 {
                                o: [rho * n2[0], rho * n2[1], levels[zi]],
                                d: [d2[0], d2[1], 0.0],
                                segs: vec![],
                            });
                            hline_grid.entry((zi, ba, br)).or_default().push(id);
                            id
                        }
                    };
                    let l = &mut hlines[lid];
                    let s0 = dot3(sub3(p0, l.o), l.d);
                    let s1 = dot3(sub3(p1, l.o), l.d);
                    l.segs.push((s0.min(s1), s0.max(s1), fi as u32));
                }
            }
        }
    }

    // 1D sweep line per shared 3D line -> elementary segments with their incident face sets
    struct RawEdge {
        pa: V3,
        pb: V3,
        faces: Vec<u32>,
    }
    let mut raw_edges: Vec<RawEdge> = vec![];
    for l in vlines.iter().chain(hlines.iter()) {
        if l.segs.len() < 2 {
            continue;
        }
        let mut ts: Vec<f64> = l.segs.iter().flat_map(|&(a, b, _)| [a, b]).collect();
        ts.sort_by(f64::total_cmp);
        let mut uniq: Vec<f64> = Vec::with_capacity(ts.len());
        for t in ts {
            if !uniq.last().is_some_and(|&prev| (t - prev).abs() <= t_snap) {
                uniq.push(t);
            }
        }
        if uniq.len() < 2 {
            continue;
        }
        let idx_of = |t: f64| -> usize {
            let i = uniq.partition_point(|&u| u < t);
            let a = i.saturating_sub(1);
            let b = i.min(uniq.len() - 1);
            if (uniq[a] - t).abs() <= (uniq[b] - t).abs() {
                a
            } else {
                b
            }
        };
        let mut add_ev: Vec<Vec<u32>> = vec![vec![]; uniq.len()];
        let mut rem_ev: Vec<Vec<u32>> = vec![vec![]; uniq.len()];
        for &(a, b, fi) in &l.segs {
            let (ia, ib) = (idx_of(a), idx_of(b));
            if ia < ib {
                add_ev[ia].push(fi);
                rem_ev[ib].push(fi);
            }
        }
        let mut active: BTreeMap<u32, usize> = BTreeMap::new();
        for m in 0..uniq.len() - 1 {
            for &fi in &add_ev[m] {
                *active.entry(fi).or_insert(0) += 1;
            }
            for &fi in &rem_ev[m] {
                if let Some(cnt) = active.get_mut(&fi) {
                    *cnt -= 1;
                    if *cnt == 0 {
                        active.remove(&fi);
                    }
                }
            }
            if active.len() >= 2 && uniq[m + 1] - uniq[m] > t_snap {
                let fs: Vec<u32> = active.keys().copied().collect();
                let pa = add3(l.o, mul3(l.d, uniq[m]));
                let pb = add3(l.o, mul3(l.d, uniq[m + 1]));
                raw_edges.push(RawEdge { pa, pb, faces: fs });
            }
        }
    }

    // deterministic edge order before assigning vertex ids
    let q3 = |p: V3| -> [i64; 3] {
        [(p[0] / t_snap).round() as i64, (p[1] / t_snap).round() as i64, (p[2] / t_snap).round() as i64]
    };
    raw_edges.sort_by(|a, b| {
        a.faces.cmp(&b.faces).then_with(|| q3(a.pa).cmp(&q3(b.pa))).then_with(|| q3(a.pb).cmp(&q3(b.pb)))
    });

    // 3D spatial grid vertex deduplication
    let mut vertices: Vec<Vertex> = vec![];
    let mut v_grid: BTreeMap<(i64, i64, i64), Vec<u32>> = BTreeMap::new();
    let get_v = |vertices: &mut Vec<Vertex>, v_grid: &mut BTreeMap<(i64, i64, i64), Vec<u32>>, p: V3| -> u32 {
        let gx = (p[0] / grid_h).floor() as i64;
        let gy = (p[1] / grid_h).floor() as i64;
        let gz = (p[2] / grid_h).floor() as i64;
        let mut found: Option<u32> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = v_grid.get(&(gx + dx, gy + dy, gz + dz)) {
                        for &vid in bucket {
                            if norm3(sub3(vertices[vid as usize].p, p)) <= v_tol && found.is_none_or(|prev| vid < prev)
                            {
                                found = Some(vid);
                            }
                        }
                    }
                }
            }
        }
        if let Some(id) = found {
            return id;
        }
        let id = vertices.len() as u32;
        vertices.push(Vertex { p, name: String::new(), edges: vec![] });
        v_grid.entry((gx, gy, gz)).or_default().push(id);
        id
    };

    let mut edges: Vec<Edge3> = Vec::with_capacity(raw_edges.len());
    for re in raw_edges {
        let v0 = get_v(&mut vertices, &mut v_grid, re.pa);
        let v1 = get_v(&mut vertices, &mut v_grid, re.pb);
        if v0 == v1 {
            continue;
        }
        let (a, b) = (vertices[v0 as usize].p, vertices[v1 as usize].p);
        let length = norm3(sub3(b, a));
        if length <= tol {
            continue;
        }
        let mut names: Vec<&str> = re.faces.iter().map(|&f| faces[f as usize].name.as_str()).collect();
        names.sort_unstable();
        let ei = edges.len() as u32;
        edges.push(Edge3 {
            name: names.join("/"),
            geom: EdgeGeom::Segment { a, b },
            v0,
            v1,
            faces: re.faces,
            length,
            bbox: Aabb::new(a, b),
        });
        for v in [v0, v1] {
            if vertices[v as usize].edges.last() != Some(&ei) {
                vertices[v as usize].edges.push(ei);
            }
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
    (edges, vertices)
}

/// Per-z-slab local arrangement builder for deep straight-sided prismatic stacks (`> 8` slabs): builds vertical walls directly
/// from each slab's local arrangement (merging consecutive identical slabs) and horizontal caps from the local 2D arrangement
/// of only the primitives active just below or above each z interface, avoiding the global all-layers overlay blowup.
fn build_slabs(
    scene: &Scene,
    cache: &mut Cache,
    raws: &[Raw],
    fin: Vec<Option<u32>>,
    regions: Vec<Region>,
    tol: f64,
    band: f64,
) -> GeomResult<Complex> {
    use std::collections::{BTreeMap, BTreeSet};

    // 1. Snapped z levels and primitives starting/ending at each level (for O(local) cap naming)
    let mut levels: Vec<f64> = raws.iter().flat_map(|l| [l.z0, l.z1]).collect();
    levels.sort_by(f64::total_cmp);
    levels.dedup_by(|a, b| (*a - *b).abs() <= tol);
    let lev_of = |z: f64| -> usize {
        let i = levels.partition_point(|&lz| lz < z);
        let a = i.saturating_sub(1);
        let b = i.min(levels.len() - 1);
        if (levels[a] - z).abs() <= (levels[b] - z).abs() {
            a
        } else {
            b
        }
    };
    let mut prims_at_z0: Vec<Vec<usize>> = vec![vec![]; levels.len()];
    let mut prims_at_z1: Vec<Vec<usize>> = vec![vec![]; levels.len()];
    for (i, p) in scene.prims.iter().enumerate() {
        if p.is_curved_solid() {
            continue;
        }
        let l0 = lev_of(p.z.0);
        if (levels[l0] - p.z.0).abs() <= tol {
            prims_at_z0[l0].push(i);
        }
        let l1 = lev_of(p.z.1);
        if (levels[l1] - p.z.1).abs() <= tol {
            prims_at_z1[l1].push(i);
        }
    }
    let reg_leaves: Vec<BTreeSet<usize>> = scene
        .regions
        .iter()
        .map(|r| {
            let mut lv = vec![];
            r.expr.leaves(&mut lv);
            lv.into_iter().collect()
        })
        .collect();

    // 2. Vertical walls: merge consecutive slabs whose edges share endpoints, sides, and name via a 2D spatial grid
    struct VertRun {
        p0: V2,
        p1: V2,
        z0: f64,
        z1: f64,
        k1: usize,
        first: Option<u32>,
        second: Option<u32>,
        name: String,
        prov: Vec<Prov>,
    }
    let diag = scene.bounds.diagonal();
    let floor = (1e-15 * diag).max(f64::MIN_POSITIVE);
    let grid_h = (32.0 * tol).max(floor);
    let pt_tol = (4.0 * tol).max(floor);
    let cell2 = |p: V2| -> (i64, i64) { ((p[0] / grid_h).floor() as i64, (p[1] / grid_h).floor() as i64) };
    let mut finished_runs: Vec<VertRun> = vec![];
    let mut open_prev: Vec<VertRun> = vec![];
    let mut prev_grid: BTreeMap<(i64, i64), Vec<usize>> = BTreeMap::new();

    for (k, raw) in raws.iter().enumerate() {
        let can_merge = k > 0 && (raws[k - 1].z1 - raw.z0).abs() <= tol;
        if !can_merge {
            finished_runs.append(&mut open_prev);
            prev_grid.clear();
        }
        let mut prev_used = vec![false; open_prev.len()];
        let mut open_curr: Vec<VertRun> = Vec::with_capacity(raw.cx.edges.len());
        for ed in &raw.cx.edges {
            let c = &raw.cx.curves[ed.curve as usize];
            let (p0, p1) = (c.eval(ed.t0), c.eval(ed.t1));
            let first = ed.left.and_then(|r| fin[raw.cx.regions[r as usize].scene_index]);
            let second = ed.right.and_then(|r| fin[raw.cx.regions[r as usize].scene_index]);
            if first == second {
                continue;
            }
            let mut matched: Option<usize> = None;
            if can_merge {
                let (gx, gy) = cell2(p0);
                for dx in -1..=1 {
                    for dy in -1..=1 {
                        if let Some(bucket) = prev_grid.get(&(gx + dx, gy + dy)) {
                            for &idx in bucket {
                                if prev_used[idx] || matched.is_some_and(|m| idx >= m) {
                                    continue;
                                }
                                let r = &open_prev[idx];
                                if r.k1 + 1 != k || r.name != ed.name {
                                    continue;
                                }
                                let fwd_ok = dist2(r.p0, p0) <= pt_tol
                                    && dist2(r.p1, p1) <= pt_tol
                                    && r.first == first
                                    && r.second == second;
                                let rev_ok = dist2(r.p0, p1) <= pt_tol
                                    && dist2(r.p1, p0) <= pt_tol
                                    && r.first == second
                                    && r.second == first;
                                if fwd_ok || rev_ok {
                                    matched = Some(idx);
                                }
                            }
                        }
                    }
                }
            }
            if let Some(idx) = matched {
                prev_used[idx] = true;
                let r = &open_prev[idx];
                open_curr.push(VertRun {
                    p0: r.p0,
                    p1: r.p1,
                    z0: r.z0,
                    z1: raw.z1,
                    k1: k,
                    first: r.first,
                    second: r.second,
                    name: r.name.clone(),
                    prov: r.prov.clone(),
                });
            } else {
                open_curr.push(VertRun {
                    p0,
                    p1,
                    z0: raw.z0,
                    z1: raw.z1,
                    k1: k,
                    first,
                    second,
                    name: ed.name.clone(),
                    prov: ed.prov.clone(),
                });
            }
        }
        for (idx, r) in open_prev.drain(..).enumerate() {
            if !prev_used[idx] {
                finished_runs.push(r);
            }
        }
        prev_grid.clear();
        for (idx, r) in open_curr.iter().enumerate() {
            let c0 = cell2(r.p0);
            let c1 = cell2(r.p1);
            prev_grid.entry(c0).or_default().push(idx);
            if c1 != c0 {
                prev_grid.entry(c1).or_default().push(idx);
            }
        }
        open_prev = open_curr;
    }
    finished_runs.append(&mut open_prev);

    let mut planar: Vec<PlaneData> = Vec::with_capacity(finished_runs.len() + levels.len());
    let mut faces: Vec<Face> = Vec::with_capacity(finished_runs.len() + 2 * raws.len());
    for run in finished_runs {
        let len = dist2(run.p0, run.p1);
        let h = run.z1 - run.z0;
        if len <= tol || h <= tol {
            continue;
        }
        let plane_idx = planar.len() as u32;
        planar.push(make_rect_plane(run.p0, run.p1, run.z0, run.z1, tol));
        let bbox = Aabb::new(
            [run.p0[0].min(run.p1[0]), run.p0[1].min(run.p1[1]), run.z0],
            [run.p0[0].max(run.p1[0]), run.p0[1].max(run.p1[1]), run.z1],
        );
        faces.push(Face {
            name: run.name,
            geom: FaceGeom::Planar { plane: plane_idx, cell: 0 },
            first: run.first,
            second: run.second,
            prov: run.prov,
            area: len * h,
            bbox,
        });
    }

    // 3. Horizontal caps: at every z interface, arrange only the primitives active just below or above
    let nl = raws.len();
    for k in 0..=nl {
        let below = if k > 0 { Some(k - 1) } else { None };
        let above = if k < nl { Some(k) } else { None };
        let touching = matches!((below, above), (Some(b), Some(a)) if (raws[b].z1 - raws[a].z0).abs() <= tol);
        let mut jobs: Vec<(Option<usize>, Option<usize>, f64)> = vec![];
        match (below, above) {
            (Some(b), Some(a)) if !touching => {
                jobs.push((Some(b), None, raws[b].z1));
                jobs.push((None, Some(a), raws[a].z0));
            }
            (Some(b), Some(a)) => jobs.push((Some(b), Some(a), raws[b].z1.max(raws[a].z0))),
            (Some(b), None) => jobs.push((Some(b), None, raws[b].z1)),
            (None, Some(a)) => jobs.push((None, Some(a), raws[a].z0)),
            (None, None) => {}
        }
        type RegionPair = (Option<u32>, Option<u32>);
        for (b, a, z) in jobs {
            let (cx2, pairs): (Complex, Vec<RegionPair>) = match (b, a) {
                (Some(b), None) => {
                    let cx2 = raws[b].cx.clone();
                    let pairs = cx2.regions.iter().map(|r| (fin[r.scene_index], None)).collect();
                    (cx2, pairs)
                }
                (None, Some(a)) => {
                    let cx2 = raws[a].cx.clone();
                    let pairs = cx2.regions.iter().map(|r| (None, fin[r.scene_index])).collect();
                    (cx2, pairs)
                }
                (Some(b), Some(a)) => {
                    if raws[b].live == raws[a].live
                        && raws[b].live.iter().all(|&i| raws[b].exprs[i] == raws[a].exprs[i])
                    {
                        continue;
                    }
                    let mut lv = vec![];
                    for &i in &raws[b].live {
                        raws[b].exprs[i].leaves(&mut lv);
                    }
                    for &i in &raws[a].live {
                        raws[a].exprs[i].leaves(&mut lv);
                    }
                    lv.sort_unstable();
                    lv.dedup();
                    let mut kept: Vec<Arc<crate::prim::Prim>> = Vec::with_capacity(lv.len());
                    let mut lmap: BTreeMap<usize, usize> = BTreeMap::new();
                    for (local_i, &orig_i) in lv.iter().enumerate() {
                        lmap.insert(orig_i, local_i);
                        kept.push(scene.prims[orig_i].clone());
                    }
                    let remap_local = |n: &Node| -> Node {
                        fn go(n: &Node, m: &BTreeMap<usize, usize>) -> Node {
                            match n {
                                Node::Empty => Node::Empty,
                                Node::Prim(i) => Node::Prim(m[i]),
                                Node::Union(v) => Node::Union(v.iter().map(|x| go(x, m)).collect()),
                                Node::Inter(v) => Node::Inter(v.iter().map(|x| go(x, m)).collect()),
                                Node::Diff(a, b) => {
                                    Node::Diff(Box::new(go(a, m)), b.iter().map(|x| go(x, m)).collect())
                                }
                            }
                        }
                        go(n, &lmap)
                    };
                    let eb: Vec<(usize, Node)> =
                        raws[b].live.iter().map(|&i| (i, remap_local(&raws[b].exprs[i]))).collect();
                    let ea: Vec<(usize, Node)> =
                        raws[a].live.iter().map(|&i| (i, remap_local(&raws[a].exprs[i]))).collect();
                    let local_painter = |list: &[(usize, Node)], bit: &dyn Fn(usize) -> bool| -> Option<u32> {
                        for (i, expr) in list.iter().rev() {
                            if expr.eval(bit) {
                                let r = &scene.regions[*i];
                                return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) {
                                    None
                                } else {
                                    fin[*i]
                                };
                            }
                        }
                        None
                    };
                    let classes: RefCell<Vec<RegionPair>> = RefCell::new(vec![]);
                    let class_idx: RefCell<BTreeMap<RegionPair, usize>> = RefCell::new(BTreeMap::new());
                    let classify = |bit: &dyn Fn(usize) -> bool| -> Option<usize> {
                        let rb = local_painter(&eb, bit);
                        let ra = local_painter(&ea, bit);
                        if rb == ra {
                            return None;
                        }
                        let key = (rb, ra);
                        let mut idx = class_idx.borrow_mut();
                        if let Some(&k) = idx.get(&key) {
                            return Some(k);
                        }
                        let mut c = classes.borrow_mut();
                        idx.insert(key, c.len());
                        c.push(key);
                        Some(c.len() - 1)
                    };
                    let synth = || -> Vec<RegionX> {
                        (0..classes.borrow().len())
                            .map(|n| RegionX {
                                name: format!("cap{n}"),
                                kind: RegionKind::Material,
                                feature: 0,
                                pinned_id: None,
                                expr: Node::Empty,
                                parent: None,
                                pml: None,
                            })
                            .collect()
                    };
                    let cap_scene = Scene {
                        dim: 2,
                        env: scene.env.clone(),
                        prims: kept,
                        regions: vec![],
                        sheets: vec![],
                        imprints: vec![],
                        generated_regions: Default::default(),
                        split_wires: vec![],
                        pins: vec![],
                        bounds: scene.bounds,
                        warnings: vec![],
                        naming: NameScheme::Feature,
                        axis: 2,
                        auto_tags: vec![],
                        outward_pmls: vec![],
                        bvh3: Default::default(),
                    };
                    let cx2 = arrange_with(&cap_scene, cache, &classify, &synth)
                        .map_err(|e| GeomError(format!("interface z = {z:.6e}: {}", e.0)))?;
                    if cx2.regions.is_empty() {
                        continue;
                    }
                    let tuples = classes.into_inner();
                    let pairs = cx2.regions.iter().map(|r| tuples[r.scene_index]).collect();
                    (cx2, pairs)
                }
                (None, None) => continue,
            };
            if cx2.regions.is_empty() {
                continue;
            }
            let plane_idx = planar.len() as u32;
            planar.push(PlaneData {
                n: [0.0, 0.0, 1.0],
                d: z,
                o: [0.0, 0.0, z],
                u: [1.0, 0.0, 0.0],
                v: [0.0, 1.0, 0.0],
                cx: cx2,
            });
            let zi = lev_of(z);
            let ncells = planar[plane_idx as usize].cx.regions.len();
            for (c, &(rb, ra)) in pairs.iter().enumerate().take(ncells) {
                if rb == ra {
                    continue;
                }
                let cell_r = &planar[plane_idx as usize].cx.regions[c];
                if cell_r.measure <= 0.0 || cell_r.loops.is_empty() {
                    continue;
                }
                let name_prov = match (rb, ra) {
                    (Some(x), Some(y)) => {
                        let (mut p, mut q) = (regions[x as usize].name.clone(), regions[y as usize].name.clone());
                        if p > q {
                            std::mem::swap(&mut p, &mut q);
                        }
                        (format!("{p}|{q}"), vec![])
                    }
                    _ => {
                        let (layer, top) = if rb.is_some() { (b.unwrap(), true) } else { (a.unwrap(), false) };
                        let region = rb.or(ra).unwrap();
                        let sidx = regions[region as usize].scene_index;
                        let Some(pt) = interior_point(&planar[plane_idx as usize].cx, c as u32) else {
                            return Err(GeomError(format!(
                                "cap cell {c} (area {:.3e}) has no interior point to name its cap at z = {z:.6e}",
                                planar[plane_idx as usize].cx.regions[c].measure
                            )));
                        };
                        let (lz0, lz1) = (raws[layer].z0, raws[layer].z1);
                        let cands = if top { &prims_at_z1[zi] } else { &prims_at_z0[zi] };
                        let mut best: Option<(u8, u32, String)> = None;
                        for &i in cands {
                            let p = &scene.prims[i];
                            let ends = if top { (p.z.1 - lz1).abs() <= tol } else { (p.z.0 - lz0).abs() <= tol };
                            if !ends || p.z.0 > lz0 + tol || p.z.1 < lz1 - tol || p.sdf_near(pt, band) >= 0.0 {
                                continue;
                            }
                            let cand = (
                                u8::from(!reg_leaves[sidx].contains(&i)),
                                p.feature,
                                format!("{}.{}", p.name, p.caps[usize::from(top)]),
                            );
                            if best.as_ref().is_none_or(|x| cand < *x) {
                                best = Some(cand);
                            }
                        }
                        match best {
                            Some((_, feature, nm)) => {
                                let (inst, role) = nm.rsplit_once('.').unwrap();
                                let shown = if scene.naming == NameScheme::Feature {
                                    nm.clone()
                                } else {
                                    format!("{}.{role}", regions[region as usize].name)
                                };
                                (shown, vec![Prov { feature, instance: inst.to_string(), role: role.to_string() }])
                            }
                            None => (
                                format!(
                                    "{}.{}",
                                    regions[region as usize].name,
                                    crate::scene::cap_role(scene.axis, top)
                                ),
                                vec![],
                            ),
                        }
                    }
                };
                let cell = &planar[plane_idx as usize].cx.regions[c];
                let mut bbox = cell.bbox;
                bbox.lo[2] = z;
                bbox.hi[2] = z;
                faces.push(Face {
                    name: name_prov.0,
                    geom: FaceGeom::Planar { plane: plane_idx, cell: c as u32 },
                    first: rb,
                    second: ra,
                    prov: name_prov.1,
                    area: cell.measure,
                    bbox,
                });
            }
        }
    }

    // 4. Deterministic face order and optional Numbered naming
    let fkey = |f: &Face| -> (u32, String, String, u8, u32, u32, i64) {
        let (fe, ins, ro) = f.prov.iter().map(|p| (p.feature, p.instance.clone(), p.role.clone())).min().unwrap_or((
            u32::MAX,
            f.name.clone(),
            String::new(),
        ));
        let (plane, cell) = match f.geom {
            FaceGeom::Planar { plane, cell } => (plane, cell),
            _ => (0, 0),
        };
        let is_cap = u8::from(planar[plane as usize].n[2].abs() > 0.5);
        (fe, ins, ro, is_cap, plane, cell, (f.bbox.lo[2] / tol).round() as i64)
    };
    let mut keyed: Vec<_> = faces.into_iter().map(|f| (fkey(&f), f)).collect();
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    let mut faces: Vec<Face> = keyed.into_iter().map(|x| x.1).collect();
    if scene.naming == NameScheme::Numbered {
        let mut count = vec![0usize; regions.len()];
        for f in faces.iter_mut().filter(|f| !f.is_sheet() && (f.first.is_none() || f.second.is_none())) {
            let r = f.first.or(f.second).unwrap() as usize;
            count[r] += 1;
            f.name = format!("{}.{}", regions[r].name, count[r]);
        }
    }

    // 5. Edges3 and vertices in O(E log E), plus LayerStack wrapper
    let (edges3, vertices) = build_slab_edges3(&faces, &planar, &levels, tol, diag);
    let layers: Vec<Layer> = raws
        .iter()
        .map(|l| Layer {
            z0: l.z0,
            z1: l.z1,
            partition: l.cx.clone(),
            region_ids: l.cx.regions.iter().map(|r| fin[r.scene_index]).collect(),
            region_of: vec![],
            is_conductor_cavity: vec![],
        })
        .collect();
    let stack = LayerStack {
        axis: [Axis::X, Axis::Y, Axis::Z][scene.axis],
        layers,
        overlay: Complex::default(),
        sheet_thickness_m: Default::default(),
        sheet_etch_depth_m: Default::default(),
    };
    let mut cx = Complex {
        dim: 3,
        tol,
        origin: [scene.bounds.center()[0], scene.bounds.center()[1]],
        curves: vec![],
        regions,
        edges: vec![],
        vertices,
        loops: vec![],
        scene_to_region: fin,
        faces,
        edges3,
        planar,
        axis: 2,
        stack: Some(Box::new(stack)),
        bvh: crate::bvh::ComplexBvh::default(),
        complex3: None,
    };
    cx.set_world_frame(scene.axis);
    Ok(cx)
}

pub fn build(scene: &Scene, cache: &mut Cache) -> GeomResult<Complex> {
    let diag = scene.bounds.diagonal();
    if diag.is_nan() || diag <= 0.0 || !diag.is_finite() {
        return Err(GeomError("the model has no extent: no region has any volume".into()));
    }
    check_curved_booleans(scene)?;
    let has_thick_or_etch = scene.sheets.iter().any(|s| s.thickness > 0.0 || s.etch_depth > 0.0);
    let base_tol = 1e-9 * diag;
    let band = crate::arrange::GRAZE_K * base_tol;
    let tol = if has_thick_or_etch {
        let min_slab = scene
            .sheets
            .iter()
            .flat_map(|s| [s.thickness, s.etch_depth])
            .filter(|&d| d > 0.0)
            .fold(f64::INFINITY, f64::min);
        base_tol.min(1e-3 * min_slab)
    } else {
        base_tol
    };
    let prims = &scene.prims;
    let np = prims.len();

    // z levels (from 3D primitives and 2D sheets)
    let mut zs: Vec<(f64, String)> = prims
        .iter()
        .filter(|p| !p.is_curved_solid())
        .flat_map(|p| [(p.z.0, p.name.clone()), (p.z.1, p.name.clone())])
        .chain(scene.sheets.iter().map(|s| (s.z, s.name.clone())))
        .collect();
    zs.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    let mut levels: Vec<f64> = vec![];
    for (k, (z, name)) in zs.iter().enumerate() {
        let z = *z;
        match levels.last() {
            Some(&l) if z - l <= tol => {}
            Some(&l) if z - l <= band => {
                let other = zs[..k].iter().rev().find(|x| (x.0 - l).abs() <= tol).map_or("", |x| x.1.as_str());
                return Err(GeomError(format!(
                    "the z levels of '{other}' and '{name}' differ by {:.3e} m, close to but not within the tolerance {:.1e} m: make them equal or move them apart",
                    z - l, tol
                )));
            }
            _ => levels.push(z),
        }
    }
    if has_thick_or_etch {
        if levels.len() >= 2 {
            let z_min_outer = levels[0];
            let z_max_outer = *levels.last().unwrap();
            for s in &scene.sheets {
                if s.thickness > 0.0 || s.etch_depth > 0.0 {
                    let z_bot = s.z - s.etch_depth;
                    let z_top = s.z + s.thickness;
                    if z_bot <= z_min_outer + tol
                        || z_top >= z_max_outer - tol
                        || s.z <= z_min_outer + tol
                        || s.z >= z_max_outer - tol
                    {
                        return Err(GeomError(format!(
                            "Sheet '{}' at z = {:.3e} m (thickness = {:.3e} m, etch_depth = {:.3e} m) touches or exceeds the outer z bounds [{:.3e}, {:.3e}] m",
                            s.name, s.z, s.thickness, s.etch_depth, z_min_outer, z_max_outer
                        )));
                    }
                }
            }
        }
        let mut all_zs = levels.clone();
        for s in &scene.sheets {
            let sz = levels.iter().copied().find(|l| (s.z - l).abs() <= tol).unwrap_or(s.z);
            if s.etch_depth > 0.0 {
                all_zs.push(sz - s.etch_depth);
            }
            if s.thickness > 0.0 {
                all_zs.push(sz + s.thickness);
            }
        }
        all_zs.sort_by(f64::total_cmp);
        levels.clear();
        for z in all_zs {
            if !levels.last().is_some_and(|&l| z - l <= tol) {
                levels.push(z);
            }
        }
    }
    let snap = |z: f64| -> f64 { levels.iter().copied().find(|l| (z - l).abs() <= tol).unwrap_or(z) };

    // layers: the 2D partition of the solids active between two levels
    let mut raws: Vec<Raw> = vec![];
    for w in levels.windows(2) {
        let (z0, z1) = (w[0], w[1]);
        let active: Vec<bool> =
            prims.iter().map(|p| !p.is_curved_solid() && snap(p.z.0) <= z0 && snap(p.z.1) >= z1).collect();
        let exprs: Vec<Node> = scene.regions.iter().map(|r| substitute(&r.expr, &active).simplify(prims)).collect();
        if exprs.iter().all(|e| *e == Node::Empty) {
            continue;
        }
        // compact the primitives of this layer
        let mut used = vec![false; np];
        let mut lv = vec![];
        exprs.iter().for_each(|e| e.leaves(&mut lv));
        lv.iter().for_each(|&i| used[i] = true);
        let mut map = vec![usize::MAX; np];
        let mut kept: Vec<Arc<crate::prim::Prim>> = vec![];
        for i in 0..np {
            if used[i] {
                map[i] = kept.len();
                kept.push(prims[i].clone());
            }
        }
        let mut regions = scene.regions.clone();
        for (r, e) in regions.iter_mut().zip(&exprs) {
            r.expr = e.clone();
            r.expr.remap(&map);
        }
        let ls = Scene {
            dim: 2,
            env: scene.env.clone(),
            prims: kept,
            regions,
            sheets: vec![],
            imprints: vec![],
            generated_regions: Default::default(),
            split_wires: vec![],
            pins: vec![],
            bounds: scene.bounds,
            warnings: vec![],
            // numbering is applied to the 3D faces at the end; the layers keep role names so fragments can be matched and merged
            naming: if scene.naming == NameScheme::Numbered { NameScheme::Region } else { scene.naming },
            axis: 2,
            auto_tags: vec![],
            outward_pmls: vec![],
            bvh3: Default::default(),
        };
        let cx = arrange(&ls, cache).map_err(|e| GeomError(format!("layer z = {z0:.6e}..{z1:.6e}: {}", e.0)))?;
        let live: Vec<usize> = (0..exprs.len()).filter(|&i| exprs[i] != Node::Empty).collect();
        raws.push(Raw { z0, z1, exprs, live, cx });
    }
    let has_sphere_host = prims.iter().any(|p| matches!(p.body, Some(crate::prim::Body::Sphere { .. })));
    if raws.is_empty() && !has_sphere_host {
        return Err(GeomError("the model has no prismatic host: curved bodies (sphere, torus) must sit inside a box, cylinder or extruded solid in this build".into()));
    }

    // final regions: every declared region, and generated (Pml) ones that exist in some layer or curved body
    let nsr = scene.regions.len();
    let mut present = vec![false; nsr];
    for (i, r) in scene.regions.iter().enumerate() {
        if matches!(r.kind, RegionKind::Hole | RegionKind::Void) {
            continue;
        }
        let has_curved = {
            let mut lv = vec![];
            r.expr.leaves(&mut lv);
            lv.iter().any(|&li| prims[li].is_curved_solid())
        };
        present[i] =
            r.pml.is_none() || raws.iter().any(|l| l.cx.regions.iter().any(|x| x.scene_index == i)) || has_curved;
    }
    let mut fin: Vec<Option<u32>> = vec![None; nsr];
    let mut regions: Vec<Region> = vec![];
    for (i, r) in scene.regions.iter().enumerate() {
        if present[i] {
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
    for i in 0..regions.len() {
        if let Some(pn) = &scene.regions[regions[i].scene_index].parent {
            regions[i].parent = regions.iter().position(|r| &r.name == pn).map(|p| p as u32);
        }
    }
    for l in &raws {
        for r in &l.cx.regions {
            if let Some(g) = fin[r.scene_index] {
                let g = &mut regions[g as usize];
                g.measure += r.measure * (l.z1 - l.z0);
                let mut b = r.bbox;
                b.lo[2] = l.z0;
                b.hi[2] = l.z1;
                g.bbox = g.bbox.union(&b);
            }
        }
    }
    // many layers of straight-sided solids: stitch the slabs locally instead of refining all layers against each other
    if slab_path_applies(scene, &raws) {
        return build_slabs(scene, cache, &raws, fin, regions, tol, band);
    }

    // group 2D sheets by their snapped z level (later add_sheet has higher painter priority)
    let mut sheet_levels: Vec<(f64, Vec<usize>)> = vec![];
    for (si, s) in scene.sheets.iter().enumerate() {
        let sz = snap(s.z);
        match sheet_levels.iter_mut().find(|(lz, _)| (*lz - sz).abs() <= tol) {
            Some((_, list)) => list.push(si),
            None => sheet_levels.push((sz, vec![si])),
        }
    }
    if has_thick_or_etch {
        for &(sz, ref idxs) in &sheet_levels {
            for a in 0..idxs.len() {
                for b in (a + 1)..idxs.len() {
                    let (sa, sb) = (&scene.sheets[idxs[a]], &scene.sheets[idxs[b]]);
                    if (sa.etch_depth - sb.etch_depth).abs() > tol {
                        return Err(GeomError(format!(
                            "sheets '{}' and '{}' at z = {:.3e} m specify conflicting etch_depth ({:.3e} m vs {:.3e} m) on the same plane",
                            sa.name, sb.name, sz, sa.etch_depth, sb.etch_depth
                        )));
                    }
                }
            }
        }
    }
    let sheet_painter = |indices: &[usize], bit: &dyn Fn(usize) -> bool| -> Option<usize> {
        indices.iter().rev().copied().find(|&si| scene.sheets[si].expr.eval(bit))
    };

    // overlay: classes are pairs of (per-layer 3D region tuple, per-sheet-level winning 2D sheet tuple)
    type ClassTuple = (Vec<Option<u32>>, Vec<Option<usize>>);
    // class list in order of first appearance, and an ordered index into it (no linear scans)
    let classes: RefCell<Vec<ClassTuple>> = RefCell::new(vec![]);
    let class_index: RefCell<std::collections::BTreeMap<ClassTuple, usize>> = RefCell::new(Default::default());
    let sheet_conflict: RefCell<Option<String>> = RefCell::new(None);
    let classify = |bit: &dyn Fn(usize) -> bool| -> Option<usize> {
        if has_thick_or_etch && sheet_conflict.borrow().is_none() {
            for &(sz, ref idxs) in &sheet_levels {
                let active: Vec<usize> = idxs.iter().copied().filter(|&si| scene.sheets[si].expr.eval(bit)).collect();
                for a in 0..active.len() {
                    for b in (a + 1)..active.len() {
                        let (sa, sb) = (&scene.sheets[active[a]], &scene.sheets[active[b]]);
                        if (sa.thickness - sb.thickness).abs() > tol || (sa.etch_depth - sb.etch_depth).abs() > tol {
                            *sheet_conflict.borrow_mut() = Some(format!(
                                "overlapping sheets '{}' and '{}' at z = {:.3e} m have conflicting thickness ({:.3e} m vs {:.3e} m) or etch_depth ({:.3e} m vs {:.3e} m)",
                                sa.name, sb.name, sz, sa.thickness, sb.thickness, sa.etch_depth, sb.etch_depth
                            ));
                        }
                    }
                }
            }
        }
        let rtuple: Vec<Option<u32>> =
            raws.iter().map(|l| painter(&scene.regions, &l.exprs, &l.live, bit).and_then(|s| fin[s])).collect();
        let stuple: Vec<Option<usize>> = sheet_levels.iter().map(|(_, idxs)| sheet_painter(idxs, bit)).collect();
        if rtuple.iter().all(|t| t.is_none()) && stuple.iter().all(|t| t.is_none()) {
            return None;
        }
        let pair = (rtuple, stuple);
        let mut idx = class_index.borrow_mut();
        if let Some(&k) = idx.get(&pair) {
            return Some(k);
        }
        let mut c = classes.borrow_mut();
        idx.insert(pair.clone(), c.len());
        c.push(pair);
        Some(c.len() - 1)
    };
    let synth = || -> Vec<RegionX> {
        (0..classes.borrow().len())
            .map(|n| RegionX {
                name: format!("cell{n}"),
                kind: RegionKind::Material,
                feature: 0,
                pinned_id: None,
                expr: Node::Empty,
                parent: None,
                pml: None,
            })
            .collect()
    };
    let ov_scene = Scene {
        dim: 2,
        env: scene.env.clone(),
        prims: prims.clone(),
        regions: vec![],
        sheets: vec![],
        imprints: vec![],
        generated_regions: Default::default(),
        split_wires: vec![],
        pins: vec![],
        bounds: scene.bounds,
        warnings: vec![],
        naming: NameScheme::Feature,
        axis: 2,
        auto_tags: vec![],
        outward_pmls: vec![],
        bvh3: Default::default(),
    };
    let mut overlay = arrange_with(&ov_scene, cache, &classify, &synth)?;
    if let Some(msg) = sheet_conflict.into_inner() {
        return Err(GeomError(msg));
    }
    let tuples = classes.into_inner();
    let ncell = overlay.regions.len();
    let cell_tuple: Vec<&Vec<Option<u32>>> = overlay.regions.iter().map(|r| &tuples[r.scene_index].0).collect();
    let cell_sheets: Vec<&Vec<Option<usize>>> = overlay.regions.iter().map(|r| &tuples[r.scene_index].1).collect();
    for r in &mut overlay.regions {
        r.name = format!("cell{}", r.scene_index);
    }
    if has_thick_or_etch {
        for oe in &overlay.edges {
            if let (Some(cl), Some(cr)) = (oe.left, oe.right) {
                for (sl, &(sz, _)) in sheet_levels.iter().enumerate() {
                    if let (Some(si_l), Some(si_r)) = (cell_sheets[cl as usize][sl], cell_sheets[cr as usize][sl]) {
                        if si_l != si_r {
                            let (sa, sb) = (&scene.sheets[si_l], &scene.sheets[si_r]);
                            if (sa.thickness - sb.thickness).abs() > tol || (sa.etch_depth - sb.etch_depth).abs() > tol
                            {
                                return Err(GeomError(format!(
                                    "touching sheets '{}' and '{}' at z = {:.3e} m have conflicting thickness ({:.3e} m vs {:.3e} m) or etch_depth ({:.3e} m vs {:.3e} m)",
                                    sa.name, sb.name, sz, sa.thickness, sb.thickness, sa.etch_depth, sb.etch_depth
                                )));
                            }
                        }
                    }
                }
            }
        }
    }

    // per-layer tables (incorporating thick-sheet conductor cavities `[z_s, z_s + t_m]` and over-etch trenches `[z_s - t_e, z_s]`)
    let mut conductor_sheet: Vec<Vec<Option<usize>>> = vec![vec![None; ncell]; raws.len()];
    let layers: Vec<Layer> = raws
        .iter()
        .enumerate()
        .map(|(k, l)| {
            let mut region_of: Vec<Option<u32>> = (0..ncell).map(|c| cell_tuple[c][k]).collect();
            let mut is_conductor_cavity = vec![false; ncell];
            if has_thick_or_etch {
                for (sl, &(sz, ref idxs)) in sheet_levels.iter().enumerate() {
                    let t_e_plane = idxs.iter().map(|&si| scene.sheets[si].etch_depth).fold(0.0_f64, f64::max);
                    if t_e_plane > 0.0 && l.z0 >= sz - t_e_plane - tol && l.z1 <= sz + tol {
                        let k_above = raws.iter().position(|r| (r.z0 - sz).abs() <= tol);
                        for c in 0..ncell {
                            if cell_sheets[c][sl].is_none() && region_of[c].is_some() {
                                if let Some(r_above) = k_above.and_then(|ka| cell_tuple[c][ka]) {
                                    region_of[c] = Some(r_above);
                                }
                            }
                        }
                    }
                    for c in 0..ncell {
                        if let Some(si) = cell_sheets[c][sl] {
                            let t_m = scene.sheets[si].thickness;
                            if t_m > 0.0 && l.z0 >= sz - tol && l.z1 <= sz + t_m + tol {
                                region_of[c] = None;
                                is_conductor_cavity[c] = true;
                                conductor_sheet[k][c] = Some(si);
                            }
                        }
                    }
                }
            }
            Layer {
                z0: l.z0,
                z1: l.z1,
                partition: l.cx.clone(),
                region_ids: l.cx.regions.iter().map(|r| fin[r.scene_index]).collect(),
                region_of,
                is_conductor_cavity,
            }
        })
        .collect();

    if has_thick_or_etch {
        for r in &mut regions {
            r.measure = 0.0;
            r.bbox = Aabb::EMPTY;
        }
        for l in &layers {
            let dz = l.z1 - l.z0;
            for (c, &r_opt) in l.region_of.iter().enumerate() {
                if let Some(g) = r_opt {
                    let cell = &overlay.regions[c];
                    let reg = &mut regions[g as usize];
                    reg.measure += cell.measure * dz;
                    let mut b = cell.bbox;
                    b.lo[2] = l.z0;
                    b.hi[2] = l.z1;
                    reg.bbox = reg.bbox.union(&b);
                }
            }
        }
    }

    // lateral faces: overlay edges against the edges of each layer (plus thick-sheet and trench vertical sidewalls)
    struct Lat {
        edge: u32,
        k0: usize,
        k1: usize,
        name: String,
        first: Option<u32>,
        second: Option<u32>,
        prov: Vec<Prov>,
    }
    // the closest layer edge (within 8 tol) of the middle of every (overlay edge, layer) pair, found from the layer edges
    // through the overlay edge BVH: output-sensitive instead of querying every layer for every overlay edge
    let ov_mid: Vec<(V2, V2)> = overlay
        .edges
        .iter()
        .map(|oe| {
            let c = &overlay.curves[oe.curve as usize];
            let t = 0.5 * (oe.t0 + oe.t1);
            (c.eval(t), c.tangent(t))
        })
        .collect();
    let mut closest: std::collections::BTreeMap<(u32, usize), (f64, u32)> = std::collections::BTreeMap::new();
    {
        let ov_bvh = overlay.bvh.edges.item_boxes.len() == overlay.edges.len() && !overlay.bvh.edges.is_empty();
        for (k, l) in layers.iter().enumerate() {
            let part = &l.partition;
            let part_bvh = part.bvh.edges.item_boxes.len() == part.edges.len() && !part.bvh.edges.is_empty();
            for (li, le) in part.edges.iter().enumerate() {
                let li = li as u32;
                let lbox = if part_bvh {
                    part.bvh.edges.item_boxes[li as usize]
                } else {
                    crate::bvh::Bbox2::from_aabb_xy(&le.bbox)
                };
                if lbox.is_empty() {
                    continue;
                }
                let mut visit = |ei: u32| {
                    let mid = ov_mid[ei as usize].0;
                    if !lbox.contains_point(mid, 8.0 * tol) {
                        return;
                    }
                    let d = dist2(part.project_edge(li, mid), mid);
                    if d <= 8.0 * tol {
                        let e = closest.entry((ei, k)).or_insert((d, li));
                        if d < e.0 || (d == e.0 && li < e.1) {
                            *e = (d, li);
                        }
                    }
                };
                if ov_bvh {
                    overlay.bvh.edges.query_box(&lbox, 8.0 * tol, &mut visit);
                } else {
                    (0..overlay.edges.len() as u32).for_each(&mut visit);
                }
            }
        }
    }
    let has_sheet_cap_at = |edge: u32, z: f64, k_above: usize| -> bool {
        let Some(sl) = sheet_levels.iter().position(|(lz, _)| (*lz - z).abs() <= tol) else {
            return false;
        };
        let k_below = k_above - 1;
        let oe = &overlay.edges[edge as usize];
        [oe.left, oe.right].into_iter().flatten().any(|cu| {
            let c = cu as usize;
            let rb = layers[k_below].region_of[c];
            let ra = layers[k_above].region_of[c];
            (rb.is_some() || ra.is_some()) && cell_sheets[c][sl].is_some_and(|si| scene.sheets[si].thickness == 0.0)
        })
    };
    let mut lats: Vec<Lat> = vec![];
    let push_lat = |lats: &mut Vec<Lat>, lat: Lat| {
        if let Some(prev) = lats.last_mut() {
            if prev.edge == lat.edge
                && prev.k1 + 1 == lat.k0
                && prev.first == lat.first
                && prev.second == lat.second
                && prev.name == lat.name
                && (layers[lat.k0 - 1].z1 - layers[lat.k0].z0).abs() <= tol
                && !has_sheet_cap_at(lat.edge, layers[lat.k0].z0, lat.k0)
            {
                prev.k1 = lat.k0;
                return;
            }
        }
        lats.push(lat);
    };
    if !has_thick_or_etch {
        for (&(ei, k), &(_, li)) in &closest {
            let l = &layers[k];
            let (mid, tg) = ov_mid[ei as usize];
            let le = &l.partition.edges[li as usize];
            let lc = &l.partition.curves[le.curve as usize];
            let ltg = lc.tangent(lc.closest(mid).0);
            let (a, b) =
                (le.left.and_then(|r| l.region_ids[r as usize]), le.right.and_then(|r| l.region_ids[r as usize]));
            let (first, second) = if dot2(ltg, tg) >= 0.0 { (a, b) } else { (b, a) };
            push_lat(
                &mut lats,
                Lat { edge: ei, k0: k, k1: k, name: le.name.clone(), first, second, prov: le.prov.clone() },
            );
        }
    } else {
        for (ei, oe) in overlay.edges.iter().enumerate() {
            for (k, l) in layers.iter().enumerate() {
                let first = oe.left.and_then(|c| l.region_of[c as usize]);
                let second = oe.right.and_then(|c| l.region_of[c as usize]);
                if first == second {
                    continue;
                }
                let cav_l = oe.left.and_then(|c| conductor_sheet[k][c as usize]);
                let cav_r = oe.right.and_then(|c| conductor_sheet[k][c as usize]);
                let (name, prov) = if let Some(si) = cav_l.or(cav_r) {
                    let sh = &scene.sheets[si];
                    (
                        sh.name.clone(),
                        vec![Prov { feature: sh.feature, instance: sh.name.clone(), role: "sheet".to_string() }],
                    )
                } else {
                    let best = closest.get(&(ei as u32, k)).copied();
                    match (first, second, best) {
                        (Some(x), Some(y), _) => {
                            let (mut p, mut q) = (regions[x as usize].name.clone(), regions[y as usize].name.clone());
                            if p > q {
                                std::mem::swap(&mut p, &mut q);
                            }
                            let prov =
                                best.map_or_else(Vec::new, |(_, li)| l.partition.edges[li as usize].prov.clone());
                            (format!("{p}|{q}"), prov)
                        }
                        (_, _, Some((_, li))) => {
                            let le = &l.partition.edges[li as usize];
                            (le.name.clone(), le.prov.clone())
                        }
                        _ => continue,
                    }
                };
                push_lat(&mut lats, Lat { edge: ei as u32, k0: k, k1: k, name, first, second, prov });
            }
        }
    }
    let mut faces: Vec<Face> = vec![];
    for f in lats {
        let oe = &overlay.edges[f.edge as usize];
        let (z0, z1) = (layers[f.k0].z0, layers[f.k1].z1);
        let mut bbox = oe.bbox;
        bbox.lo[2] = z0;
        bbox.hi[2] = z1;
        faces.push(Face {
            name: f.name,
            geom: FaceGeom::Lateral { edge: f.edge, z0, z1 },
            first: f.first,
            second: f.second,
            prov: f.prov,
            area: oe.length * (z1 - z0),
            bbox,
        });
    }

    // caps: at every level, cells whose region below differs from the region above
    let mut cell_pt: Vec<Option<V2>> = vec![];
    for c in 0..ncell {
        cell_pt.push(interior_point(&overlay, c as u32));
    }
    let nl = layers.len();
    for k in 0..=nl {
        let below = if k > 0 { Some(k - 1) } else { None };
        let above = if k < nl { Some(k) } else { None };
        // a level between two layers that do not touch is two levels
        let touching = matches!((below, above), (Some(b), Some(a)) if (layers[b].z1 - layers[a].z0).abs() <= tol);
        let mut jobs: Vec<(Option<usize>, Option<usize>, f64)> = vec![];
        match (below, above) {
            (Some(b), Some(a)) if !touching => {
                jobs.push((Some(b), None, layers[b].z1));
                jobs.push((None, Some(a), layers[a].z0));
            }
            (Some(b), Some(a)) => jobs.push((Some(b), Some(a), layers[b].z1.max(layers[a].z0))),
            (Some(b), None) => jobs.push((Some(b), None, layers[b].z1)),
            (None, Some(a)) => jobs.push((None, Some(a), layers[a].z0)),
            (None, None) => {}
        }
        for (b, a, z) in jobs {
            let sl_idx = sheet_levels.iter().position(|(lz, _)| (*lz - z).abs() <= tol);
            #[allow(clippy::needless_range_loop)]
            for c in 0..ncell {
                let (rb, ra) = (b.and_then(|b| layers[b].region_of[c]), a.and_then(|a| layers[a].region_of[c]));
                if rb.is_none() && ra.is_none() {
                    continue;
                }
                let cav_b = b.and_then(|b| conductor_sheet[b][c]);
                let cav_a = a.and_then(|a| conductor_sheet[a][c]);
                let sheet_cap_si = sl_idx
                    .and_then(|sl| cell_sheets[c][sl])
                    .filter(|&si| scene.sheets[si].thickness == 0.0)
                    .or_else(|| if cav_a != cav_b { cav_a.or(cav_b) } else { None });
                if let Some(si) = sheet_cap_si {
                    let sh = &scene.sheets[si];
                    let cell = &overlay.regions[c];
                    let mut bbox = cell.bbox;
                    bbox.lo[2] = z;
                    bbox.hi[2] = z;
                    faces.push(Face {
                        name: sh.name.clone(),
                        geom: FaceGeom::Cap { cell: c as u32, z },
                        first: rb,
                        second: ra,
                        prov: vec![Prov { feature: sh.feature, instance: sh.name.clone(), role: "sheet".to_string() }],
                        area: cell.measure,
                        bbox,
                    });
                    continue;
                }
                if rb == ra {
                    continue;
                }
                let name_prov = match (rb, ra) {
                    (Some(x), Some(y)) => {
                        let (mut p, mut q) = (regions[x as usize].name.clone(), regions[y as usize].name.clone());
                        if p > q {
                            std::mem::swap(&mut p, &mut q);
                        }
                        (format!("{p}|{q}"), vec![])
                    }
                    _ => {
                        // the solid that ends (top cap) or starts (bottom cap) here and contains the cell
                        let (layer, top) = if rb.is_some() { (b.unwrap(), true) } else { (a.unwrap(), false) };
                        let region = rb.or(ra).unwrap();
                        let sidx = regions[region as usize].scene_index;
                        let mut lv = vec![];
                        scene.regions[sidx].expr.leaves(&mut lv);
                        // a point strictly inside the cell: the naming depends on the owning primitive there only
                        let Some(pt) = cell_pt[c] else {
                            return Err(GeomError(format!(
                                "overlay cell {c} (area {:.3e}) has no interior point to name its cap at z = {z:.6e}",
                                overlay.regions[c].measure
                            )));
                        };
                        let (lz0, lz1) = (layers[layer].z0, layers[layer].z1);
                        let mut best: Option<(u8, u32, String)> = None;
                        for (i, p) in prims.iter().enumerate() {
                            let ends = if top { (p.z.1 - lz1).abs() <= tol } else { (p.z.0 - lz0).abs() <= tol };
                            if !ends || p.z.0 > lz0 + tol || p.z.1 < lz1 - tol || p.sdf_near(pt, band) >= 0.0 {
                                continue;
                            }
                            let cand = (
                                u8::from(!lv.contains(&i)),
                                p.feature,
                                format!("{}.{}", p.name, p.caps[usize::from(top)]),
                            );
                            if best.as_ref().is_none_or(|x| cand < *x) {
                                best = Some(cand);
                            }
                        }
                        match best {
                            Some((_, feature, nm)) => {
                                let (inst, role) = nm.rsplit_once('.').unwrap();
                                let shown = if scene.naming == NameScheme::Feature {
                                    nm.clone()
                                } else {
                                    format!("{}.{role}", regions[region as usize].name)
                                };
                                (shown, vec![Prov { feature, instance: inst.to_string(), role: role.to_string() }])
                            }
                            None => (
                                format!(
                                    "{}.{}",
                                    regions[region as usize].name,
                                    crate::scene::cap_role(scene.axis, top)
                                ),
                                vec![],
                            ),
                        }
                    }
                };
                let cell = &overlay.regions[c];
                let mut bbox = cell.bbox;
                bbox.lo[2] = z;
                bbox.hi[2] = z;
                faces.push(Face {
                    name: name_prov.0,
                    geom: FaceGeom::Cap { cell: c as u32, z },
                    first: rb,
                    second: ra,
                    prov: name_prov.1,
                    area: cell.measure,
                    bbox,
                });
            }
        }
    }

    // deterministic order: first origin, then lateral before caps, then edge / cell and height
    let fkey = |f: &Face| -> (u32, String, String, u8, u32, i64) {
        let (fe, ins, ro) = f.prov.iter().map(|p| (p.feature, p.instance.clone(), p.role.clone())).min().unwrap_or((
            u32::MAX,
            f.name.clone(),
            String::new(),
        ));
        match f.geom {
            FaceGeom::Lateral { edge, z0, .. } => (fe, ins, ro, 0, edge, (z0 / tol).round() as i64),
            FaceGeom::Cap { cell, z } => (fe, ins, ro, 1, cell, (z / tol).round() as i64),
            FaceGeom::Quadric(_) | FaceGeom::Planar { .. } => (fe, ins, ro, 2, 0, 0),
        }
    };
    let mut keyed: Vec<_> = faces.into_iter().map(|f| (fkey(&f), f)).collect();
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    let mut faces: Vec<Face> = keyed.into_iter().map(|x| x.1).collect();
    if scene.naming == NameScheme::Numbered {
        let mut count = vec![0usize; regions.len()];
        for f in faces.iter_mut().filter(|f| !f.is_sheet() && (f.first.is_none() || f.second.is_none())) {
            let r = f.first.or(f.second).unwrap() as usize;
            count[r] += 1;
            f.name = format!("{}.{}", regions[r].name, count[r]);
        }
    }

    let mut sheet_thickness_m = std::collections::BTreeMap::new();
    let mut sheet_etch_depth_m = std::collections::BTreeMap::new();
    for s in &scene.sheets {
        sheet_thickness_m.insert(s.name.clone(), s.thickness);
        sheet_etch_depth_m.insert(s.name.clone(), s.etch_depth);
    }
    let stack = LayerStack {
        axis: [Axis::X, Axis::Y, Axis::Z][scene.axis],
        layers,
        overlay: overlay.clone(),
        sheet_thickness_m,
        sheet_etch_depth_m,
    };
    let cx = Complex {
        dim: 3,
        tol,
        origin: [scene.bounds.center()[0], scene.bounds.center()[1]],
        curves: overlay.curves.clone(),
        regions,
        edges: vec![],
        vertices: vec![],
        loops: vec![],
        scene_to_region: fin,
        faces,
        edges3: vec![],
        planar: vec![],
        axis: 2,
        stack: Some(Box::new(stack)),
        bvh: crate::bvh::ComplexBvh::default(),
        complex3: None,
    };
    let mut cx = cx;
    let circles = add_bodies(scene, &mut cx, band)?;
    let (edges3, vertices) = crate::topo3::build(&cx);
    cx.edges3 = edges3;
    cx.vertices = vertices;
    for (c, r, fs) in circles {
        // a circle edge has one seam vertex at angle 0
        let seam = add3(c, [r, 0.0, 0.0]);
        cx.vertices.push(Vertex { p: seam, name: String::new(), edges: vec![cx.edges3.len() as u32] });
        let v = (cx.vertices.len() - 1) as u32;
        let mut names: Vec<String> = fs.iter().map(|&f| cx.faces[f as usize].name.clone()).collect();
        names.sort();
        let mut bb = Aabb::EMPTY;
        bb.grow(sub3(c, [r, r, 0.0]));
        bb.grow(add3(c, [r, r, 0.0]));
        cx.vertices[v as usize].name = names.join("/");
        cx.edges3.push(Edge3 {
            name: names.join("/"),
            geom: EdgeGeom::Circle { c, r },
            v0: v,
            v1: v,
            faces: fs,
            length: TAU * r,
            bbox: bb,
        });
    }
    cx.set_world_frame(scene.axis);
    Ok(cx)
}

/// An analytic surface that bounds faces (what an isosurface-stuffing mesher intersects its lattice with).
#[derive(Clone, Debug, PartialEq)]
pub enum Surface {
    /// `n . p = d`, `n` a unit normal
    Plane {
        n: V3,
        d: f64,
    },
    /// the axis through `c` along `axis` (unit), radius `r`
    Cylinder {
        c: V3,
        axis: V3,
        r: f64,
    },
    Sphere {
        c: V3,
        r: f64,
    },
    Torus {
        c: V3,
        major: f64,
        minor: f64,
    },
}

/// One surface with the faces on it and the extent of those faces, so a mesher keeps a *local* surface list per lattice cell.
#[derive(Clone, Debug)]
pub struct StuffSurface {
    pub surface: Surface,
    pub face_aabb: Aabb,
    pub faces: Vec<u32>,
}

impl crate::eval::Evaluated {
    /// Surfaces (planes and cylinders; coincident faces share one) with the face extents, in a deterministic order.
    #[deprecated(note = "Replaced by Complex3 / TaggedPlc Surface3 oracles; kept temporarily for compatibility")]
    pub fn surfaces_for_stuffing(&self) -> Vec<StuffSurface> {
        let cx = self.complex();
        let Some(st) = &cx.stack else { return vec![] };
        let tol = cx.tol;
        let mut out: Vec<StuffSurface> = vec![];
        for (i, f) in cx.faces.iter().enumerate() {
            let surf = match f.geom {
                FaceGeom::Lateral { edge, .. } => {
                    match &st.overlay.curves[st.overlay.edges[edge as usize].curve as usize] {
                        crate::curve::Curve::Line { o, d } => {
                            let n = [d[1], -d[0], 0.0];
                            Surface::Plane { n: cx.wv(n), d: n[0] * o[0] + n[1] * o[1] }
                        }
                        crate::curve::Curve::Circle { c, r } => {
                            Surface::Cylinder { c: cx.wv([c[0], c[1], 0.0]), axis: cx.wv([0.0, 0.0, 1.0]), r: *r }
                        }
                        _ => continue,
                    }
                }
                FaceGeom::Cap { z, .. } => Surface::Plane { n: cx.wv([0.0, 0.0, 1.0]), d: z },
                FaceGeom::Planar { plane, .. } => {
                    let pd = &cx.planar[plane as usize];
                    Surface::Plane { n: cx.wv(pd.n), d: pd.d }
                }
                FaceGeom::Quadric(crate::prim::Body::CylSide { c, r, .. }) => {
                    Surface::Cylinder { c: cx.wv([c[0], c[1], 0.0]), axis: cx.wv([0.0, 0.0, 1.0]), r }
                }
                FaceGeom::Quadric(crate::prim::Body::Annulus { c, up, .. }) => Surface::Plane {
                    n: cx.wv([0.0, 0.0, if up { 1.0 } else { -1.0 }]),
                    d: c[2] * if up { 1.0 } else { -1.0 },
                },
                FaceGeom::Quadric(crate::prim::Body::Disk { c, up, .. }) => Surface::Plane {
                    n: cx.wv([0.0, 0.0, if up { 1.0 } else { -1.0 }]),
                    d: c[2] * if up { 1.0 } else { -1.0 },
                },
                FaceGeom::Quadric(crate::prim::Body::Sphere { c, r }) => Surface::Sphere { c: cx.wv(c), r },
                FaceGeom::Quadric(crate::prim::Body::Cone { .. } | crate::prim::Body::ConeSide { .. }) => continue,
                FaceGeom::Quadric(crate::prim::Body::Torus { c, big, small }) => {
                    Surface::Torus { c, major: big, minor: small }
                }
            };
            let same = |a: &Surface| match (a, &surf) {
                (Surface::Plane { n: n1, d: d1 }, Surface::Plane { n: n2, d: d2 }) => {
                    norm3(sub3(*n1, *n2)) < 1e-12 && (d1 - d2).abs() <= tol
                }
                (Surface::Cylinder { c: c1, r: r1, .. }, Surface::Cylinder { c: c2, r: r2, .. }) => {
                    norm3(sub3(*c1, *c2)) <= tol && (r1 - r2).abs() <= tol
                }
                (Surface::Sphere { c: c1, r: r1 }, Surface::Sphere { c: c2, r: r2 }) => {
                    norm3(sub3(*c1, *c2)) <= tol && (r1 - r2).abs() <= tol
                }
                _ => false,
            };
            match out.iter_mut().find(|s| same(&s.surface)) {
                Some(s) => {
                    s.face_aabb = s.face_aabb.union(&f.bbox);
                    s.faces.push(i as u32);
                }
                None => out.push(StuffSurface { surface: surf, face_aabb: f.bbox, faces: vec![i as u32] }),
            }
        }
        out
    }
}

/// Curved bodies (sphere, torus) are added to the host stack as closed faces without edges, provided every body is clear of every
/// other face and body (disjoint or nested spheres): the distance is exact for spheres, a bounding-box test for tori. Anything that
/// touches or crosses is refused with both names; the intersection curves of general quadrics are not implemented.
/// Circle edges of the bodies added: centre, radius and the faces that meet there.
type BodyCircles = Vec<(V3, f64, Vec<u32>)>;

/// Faces `(role, geometry)` of a curved solid and its rim circles `(centre, radius, indices of the two faces)`.
type SolidParts = (Vec<(String, crate::prim::Body)>, Vec<(V3, f64, [usize; 2])>);

/// A curved solid of the scene: a single-surface body or a solid of revolution.
enum Solid<'a> {
    B(crate::prim::Body),
    R(&'a crate::prim::Revolved),
}

impl Solid<'_> {
    fn kind(&self) -> &'static str {
        match self {
            Solid::B(b) => b.kind(),
            Solid::R(_) => "revolve",
        }
    }
    fn bbox(&self) -> Aabb {
        match self {
            Solid::B(b) => b.bbox(),
            Solid::R(r) => r.bbox(),
        }
    }
    fn volume(&self) -> f64 {
        match self {
            Solid::B(b) => b.volume(),
            Solid::R(r) => r.volume(),
        }
    }
    fn surface_point(&self) -> V3 {
        use crate::prim::Body;
        match self {
            Solid::B(Body::Sphere { c, r }) => [c[0] + r, c[1], c[2]],
            Solid::B(Body::Torus { c, big, small }) => [c[0] + big + small, c[1], c[2]],
            Solid::B(Body::Cone { c, r0, r1, h }) => [c[0] + 0.5 * (r0 + r1), c[1], c[2] + 0.5 * h],
            Solid::B(_) => unreachable!(),
            Solid::R(r) => r.surface_point(),
        }
    }
    /// The faces (role, geometry) and the circle edges as pairs of face indices into that list with centre and radius.
    fn parts(&self) -> SolidParts {
        use crate::prim::Body;
        match self {
            Solid::B(Body::Cone { c, r0, r1, h }) => {
                let (c, r0, r1, h) = (*c, *r0, *r1, *h);
                let mut v = vec![("side".to_string(), Body::ConeSide { c, r0, r1, h, flip: false })];
                let mut circles = vec![];
                if r0 > 0.0 {
                    v.push(("bottom".to_string(), Body::Disk { c, r: r0, up: false }));
                    circles.push((c, r0, [0, v.len() - 1]));
                }
                if r1 > 0.0 {
                    let top = [c[0], c[1], c[2] + h];
                    v.push(("top".to_string(), Body::Disk { c: top, r: r1, up: true }));
                    circles.push((top, r1, [0, v.len() - 1]));
                }
                (v, circles)
            }
            Solid::B(b) => (vec![("surface".to_string(), *b)], vec![]),
            Solid::R(r) => {
                let faces = r.faces();
                let n = r.pts.len();
                let index_of = |seg: usize| faces.iter().position(|f| f.seg == seg);
                let mut circles = vec![];
                for i in 0..n {
                    // the corner pts[i] joins segment i-1 and segment i
                    if r.pts[i][0] > 0.0 {
                        if let (Some(a), Some(b)) = (index_of((i + n - 1) % n), index_of(i)) {
                            circles.push(([r.c[0], r.c[1], r.c[2] + r.pts[i][1]], r.pts[i][0], [a, b]));
                        }
                    }
                }
                (faces.into_iter().map(|f| (f.role, f.body)).collect(), circles)
            }
        }
    }
}

fn add_bodies(scene: &Scene, cx: &mut Complex, band: f64) -> GeomResult<BodyCircles> {
    use crate::prim::Body;
    let prims = &scene.prims;
    let solids: Vec<(usize, Solid)> = prims
        .iter()
        .enumerate()
        .filter_map(|(i, p)| match (&p.body, &p.rev) {
            (Some(b), _) => Some((i, Solid::B(*b))),
            (_, Some(r)) => Some((i, Solid::R(r))),
            _ => None,
        })
        .collect();
    let mut circles: BodyCircles = vec![];
    if solids.is_empty() {
        return Ok(circles);
    }
    let mut nhost = cx.faces.len();
    for (a, (ia, sa)) in solids.iter().enumerate() {
        let name = &prims[*ia].name;
        for fi in 0..nhost {
            let fname = &cx.faces[fi].name;
            let clear = match sa {
                Solid::B(Body::Sphere { c, r }) => {
                    let d_min = norm3(sub3(cx.facet_project(fi as u32, *c), *c));
                    let fb = cx.faces[fi].bbox;
                    let mut d_max = 0.0_f64;
                    for &x in &[fb.lo[0], fb.hi[0]] {
                        for &y in &[fb.lo[1], fb.hi[1]] {
                            for &z in &[fb.lo[2], fb.hi[2]] {
                                d_max = d_max.max(norm3(sub3([x, y, z], *c)));
                            }
                        }
                    }
                    d_min > r + band || d_max < r - band
                }
                _ => !sa.bbox().pad(band).overlaps(&cx.faces[fi].bbox),
            };
            if !clear {
                return Err(GeomError(format!(
                    "{} '{name}' touches, crosses or encloses the face '{fname}'; a curved body must lie clear of every other face (its intersection curves are not implemented): move it by more than {band:.1e} m",
                    sa.kind()
                )));
            }
        }
        for (ib, sb) in &solids[a + 1..] {
            let other = &prims[*ib].name;
            let ok = match (sa, sb) {
                (Solid::B(Body::Sphere { c: c1, r: r1 }), Solid::B(Body::Sphere { c: c2, r: r2 })) => {
                    let d = norm3(sub3(*c1, *c2));
                    d > r1 + r2 + band || d + r1.min(*r2) < r1.max(*r2) - band
                }
                _ => !sa.bbox().pad(band).overlaps(&sb.bbox()),
            };
            if !ok {
                return Err(GeomError(format!(
                    "{} '{name}' and {} '{other}' intersect or touch; only disjoint bodies, or one sphere strictly inside another, are supported",
                    sa.kind(),
                    sb.kind()
                )));
            }
        }
    }
    // the region inside and outside every body at a point of its surface (the painter rule with the body's bit forced)
    struct Applied {
        ia: usize,
        rin: Option<u32>,
        rout: Option<u32>,
    }
    let mut applied: Vec<Applied> = vec![];
    for (ia, sa) in &solids {
        let p0 = sa.surface_point();
        let region_at = |inside: bool| -> Option<u32> {
            let bits: Vec<bool> =
                prims.iter().enumerate().map(|(i, q)| if i == *ia { inside } else { q.sdf3(p0, band) < 0.0 }).collect();
            scene.region_of(&|i| bits[i]).and_then(|s| cx.scene_to_region[s])
        };
        let (rin, rout) = (region_at(true), region_at(false));
        if rin == rout {
            continue;
        }
        let v = sa.volume();
        if let Some(r) = rin {
            cx.regions[r as usize].measure += v;
            cx.regions[r as usize].bbox = cx.regions[r as usize].bbox.union(&sa.bbox());
        }
        if let Some(r) = rout {
            cx.regions[r as usize].measure -= v;
        }
        applied.push(Applied { ia: *ia, rin, rout });
    }

    // Host cells and faces enclosed by a sphere. The body pass above moved the whole sphere volume from `rout` to `rin`, which
    // is exact only where the prismatic region inside the sphere was `rout` and the painted one is `rin`. A prismatic core
    // inside the sphere (painted before or after it), or a void, needs the exact painter at the cell: every primitive is
    // evaluated there (what `Scene::classify` answers), the naive contributions are taken back and the true region credited.
    let spheres: Vec<(usize, V3, f64)> = solids
        .iter()
        .filter_map(|(i, s)| match s {
            Solid::B(Body::Sphere { c, r }) => Some((*i, *c, *r)),
            _ => None,
        })
        .collect();
    if nhost > 0 && !spheres.is_empty() {
        let corners_inside = |bb: Aabb, sc: V3, sr: f64| -> bool {
            let mut d_max = 0.0_f64;
            for &x in &[bb.lo[0], bb.hi[0]] {
                for &y in &[bb.lo[1], bb.hi[1]] {
                    for &z in &[bb.lo[2], bb.hi[2]] {
                        d_max = d_max.max(norm3(sub3([x, y, z], sc)));
                    }
                }
            }
            d_max < sr - band
        };
        let true_region = |p: V3| -> Option<u32> { scene.classify(p).and_then(|s| cx.scene_to_region[s]) };
        if let Some(st) = &cx.stack {
            let ov = &st.overlay;
            // farthest distance (squared, in the plane) from `q` to a cell: on its boundary; exact for lines and circle arcs,
            // the edge's bounding box (conservative) for ellipses
            let cell_far2 = |c: usize, q: V2| -> f64 {
                let mut far = 0.0_f64;
                for &l in &ov.regions[c].loops {
                    for &(e, _) in &ov.loops[l as usize].edges {
                        let ed = &ov.edges[e as usize];
                        let cv = &ov.curves[ed.curve as usize];
                        let mut pts = vec![cv.eval(ed.t0), cv.eval(ed.t1)];
                        match cv {
                            crate::curve::Curve::Line { .. } => {}
                            crate::curve::Curve::Circle { c: cc, r } => {
                                let w = sub2(*cc, q);
                                let lw = norm2(w);
                                let far_pt = if lw > 0.0 { add2(*cc, mul2(w, r / lw)) } else { add2(*cc, [*r, 0.0]) };
                                if lw == 0.0 || cv.in_range(cv.closest(far_pt).0, ed.t0, ed.t1, 1e-12) {
                                    pts.push(far_pt);
                                }
                            }
                            crate::curve::Curve::Ellipse { .. }
                            | crate::curve::Curve::QuadraticBezier { .. }
                            | crate::curve::Curve::CubicBezier { .. } => {
                                let b = ed.bbox;
                                pts.extend([
                                    [b.lo[0], b.lo[1]],
                                    [b.lo[0], b.hi[1]],
                                    [b.hi[0], b.lo[1]],
                                    [b.hi[0], b.hi[1]],
                                ]);
                            }
                        }
                        for p in pts {
                            let d = sub2(p, q);
                            far = far.max(dot2(d, d));
                        }
                    }
                }
                far
            };
            let mut deltas: Vec<(u32, f64)> = vec![];
            let mut cell_pt: Vec<Option<Option<V2>>> = vec![None; ov.regions.len()];
            for l in &st.layers {
                let dz = l.z1 - l.z0;
                let z_mid = 0.5 * (l.z0 + l.z1);
                for (c, (&r_opt, &is_cav)) in l.region_of.iter().zip(&l.is_conductor_cavity).enumerate() {
                    let cb = ov.regions[c].bbox;
                    // spheres that hold the whole prism of the cell
                    let enclosing: Vec<usize> = spheres
                        .iter()
                        .filter(|&&(_, sc, sr)| {
                            let dzm = (l.z0 - sc[2]).abs().max((l.z1 - sc[2]).abs());
                            if cb.lo[0] < sc[0] - sr
                                || cb.hi[0] > sc[0] + sr
                                || cb.lo[1] < sc[1] - sr
                                || cb.hi[1] > sc[1] + sr
                            {
                                return false;
                            }
                            let lim = sr - band;
                            lim > 0.0 && dzm < lim && cell_far2(c, [sc[0], sc[1]]) + dzm * dzm < lim * lim
                        })
                        .map(|&(i, _, _)| i)
                        .collect();
                    if enclosing.is_empty() {
                        continue;
                    }
                    let Some(pt) = *cell_pt[c].get_or_insert_with(|| interior_point(ov, c as u32)) else { continue };
                    // a thick-sheet conductor cavity stays a cavity: the sheet is the conductor
                    let actual = if is_cav { None } else { true_region([pt[0], pt[1], z_mid]) };
                    let dv = ov.regions[c].measure * dz;
                    let mut credit = |r: Option<u32>, s: f64| {
                        if let Some(r) = r {
                            deltas.push((r, s * dv));
                        }
                    };
                    credit(actual, 1.0);
                    credit(r_opt, -1.0);
                    for a in applied.iter().filter(|a| enclosing.contains(&a.ia)) {
                        credit(a.rin, -1.0);
                        credit(a.rout, 1.0);
                    }
                }
            }
            for (r, dv) in deltas {
                cx.regions[r as usize].measure += dv;
            }
        }
        // host faces inside a sphere: the regions on their two sides by the exact painter just off the face; a face with the
        // same region on both sides (a core the sphere was painted over) is removed
        let mut drop = vec![false; nhost];
        for (fi, drop_slot) in drop.iter_mut().enumerate() {
            let fb = cx.faces[fi].bbox;
            if cx.faces[fi].is_conductor_cavity() || !spheres.iter().any(|&(_, sc, sr)| corners_inside(fb, sc, sr)) {
                continue;
            }
            // a point inside the face and the normal from `first` to `second` there
            let (p_mid, n_fs) = match cx.faces[fi].geom {
                FaceGeom::Lateral { edge, z0, z1 } => {
                    let ov = &cx.stack.as_ref().expect("a layer stack").overlay;
                    let ed = &ov.edges[edge as usize];
                    let t = 0.5 * (ed.t0 + ed.t1);
                    let q = ov.curves[ed.curve as usize].eval(t);
                    let n = ov.edge_normal(edge, t);
                    ([q[0], q[1], 0.5 * (z0 + z1)], [n[0], n[1], 0.0])
                }
                FaceGeom::Cap { cell, z } => {
                    let ov = &cx.stack.as_ref().expect("a layer stack").overlay;
                    let Some(q) = interior_point(ov, cell) else { continue };
                    ([q[0], q[1], z], [0.0, 0.0, 1.0])
                }
                FaceGeom::Quadric(_) | FaceGeom::Planar { .. } => continue,
            };
            let first = true_region(sub3(p_mid, mul3(n_fs, 2.0 * band)));
            let second = true_region(add3(p_mid, mul3(n_fs, 2.0 * band)));
            let f = &mut cx.faces[fi];
            if f.is_sheet() {
                f.first = first;
                f.second = second;
                continue;
            }
            if first == second {
                *drop_slot = true;
                continue;
            }
            if (first, second) == (f.first, f.second) {
                continue;
            }
            let was = f.first.or(f.second);
            f.first = first;
            f.second = second;
            match (first, second) {
                (Some(a), Some(b)) => {
                    let (mut a, mut b) = (cx.regions[a as usize].name.clone(), cx.regions[b as usize].name.clone());
                    if a > b {
                        std::mem::swap(&mut a, &mut b);
                    }
                    let f = &mut cx.faces[fi];
                    f.name = format!("{a}|{b}");
                    f.prov.clear();
                }
                (Some(r), None) | (None, Some(r)) if Some(r) != was => {
                    // a boundary face now bounds another region: keep its role, name it after that region
                    let role = f.prov.first().map_or_else(|| "boundary".to_string(), |p| p.role.clone());
                    if scene.naming != NameScheme::Feature || f.prov.is_empty() {
                        f.name = format!("{}.{role}", cx.regions[r as usize].name);
                    }
                }
                _ => {}
            }
        }
        if drop.iter().any(|&d| d) {
            let mut k = 0;
            cx.faces.retain(|_| {
                let keep = k >= nhost || !drop[k];
                k += 1;
                keep
            });
            nhost -= drop.iter().filter(|&&d| d).count();
        }
        // round-off of the volume bookkeeping: a region painted over entirely has no volume
        let vscale = cx.regions.iter().map(|r| r.measure.abs()).fold(0.0, f64::max);
        for r in &mut cx.regions {
            if r.measure.abs() <= 1e-12 * vscale {
                r.measure = 0.0;
            }
        }
    }
    let _ = nhost;

    // the faces of the bodies and the circles where two of their faces meet
    for a in &applied {
        let (ia, rin, rout) = (a.ia, a.rin, a.rout);
        let sa = &solids.iter().find(|(i, _)| *i == ia).expect("a solid").1;
        let p = &prims[ia];
        let interface = match (rin, rout) {
            (Some(x), Some(y)) => {
                let (mut a, mut b) = (cx.regions[x as usize].name.clone(), cx.regions[y as usize].name.clone());
                if a > b {
                    std::mem::swap(&mut a, &mut b);
                }
                Some(format!("{a}|{b}"))
            }
            _ => None,
        };
        let (mut parts, rims) = sa.parts();
        for (role, _) in &mut parts {
            // the end disks of a cone are the caps of its sweep axis
            match role.as_str() {
                "bottom" => *role = crate::scene::cap_role(scene.axis, false),
                "top" => *role = crate::scene::cap_role(scene.axis, true),
                _ => {}
            }
        }
        let first_id = cx.faces.len() as u32;
        for (role, part) in &parts {
            let name = interface.clone().unwrap_or_else(|| match scene.naming {
                crate::model::NameScheme::Feature => format!("{}.{role}", p.name),
                _ => format!("{}.{role}", cx.regions[rin.or(rout).unwrap() as usize].name),
            });
            cx.faces.push(Face {
                name,
                geom: FaceGeom::Quadric(*part),
                first: rin,
                second: rout,
                prov: vec![Prov { feature: p.feature, instance: p.name.clone(), role: role.clone() }],
                area: part.area(),
                bbox: part.bbox(),
            });
        }
        for (c, r, [i, j]) in rims {
            circles.push((c, r, vec![first_id + i as u32, first_id + j as u32]));
        }
    }
    // Drop generated (Pml) regions that ended up with no face and no volume
    let mut used = vec![false; cx.regions.len()];
    for f in &cx.faces {
        for r in [f.first, f.second].into_iter().flatten() {
            used[r as usize] = true;
        }
    }
    let keep: Vec<bool> = cx
        .regions
        .iter()
        .enumerate()
        .map(|(i, r)| used[i] || r.measure > 0.0 || scene.regions[r.scene_index].pml.is_none())
        .collect();
    if keep.iter().any(|k| !k) {
        let mut newid = vec![None; cx.regions.len()];
        let mut kept = vec![];
        for (i, r) in cx.regions.drain(..).enumerate() {
            if keep[i] {
                newid[i] = Some(kept.len() as u32);
                kept.push(r);
            }
        }
        cx.regions = kept;
        for f in &mut cx.faces {
            f.first = f.first.and_then(|r| newid[r as usize]);
            f.second = f.second.and_then(|r| newid[r as usize]);
        }
        for r in &mut cx.regions {
            r.parent = r.parent.and_then(|p| newid[p as usize]);
        }
        for x in cx.scene_to_region.iter_mut() {
            *x = x.and_then(|r| newid[r as usize]);
        }
        if let Some(st) = &mut cx.stack {
            for l in &mut st.layers {
                for r in &mut l.region_ids {
                    *r = r.and_then(|x| newid[x as usize]);
                }
                for r in &mut l.region_of {
                    *r = r.and_then(|x| newid[x as usize]);
                }
            }
        }
    }
    if scene.naming == NameScheme::Numbered {
        let mut count = vec![0usize; cx.regions.len()];
        for f in cx.faces.iter_mut().filter(|f| f.first.is_none() || f.second.is_none()) {
            let r = f.first.or(f.second).unwrap() as usize;
            count[r] += 1;
            f.name = format!("{}.{}", cx.regions[r].name, count[r]);
        }
    }
    Ok(circles)
}

#[cfg(test)]
mod tests {
    use crate::complex::FaceGeom;
    use crate::eval::{Evaluated, Tier};
    use crate::math::*;
    use crate::model::*;
    use std::f64::consts::PI;

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-9 * a.abs().max(b.abs()).max(1.0)
    }
    fn vol(ev: &Evaluated, n: &str) -> f64 {
        ev.regions().iter().find(|r| r.name == n).map_or(f64::NAN, |r| r.measure)
    }
    fn rid(ev: &Evaluated, n: &str) -> Option<u32> {
        ev.regions().iter().position(|r| r.name == n).map(|i| i as u32)
    }
    fn v_sphere(r: f64) -> f64 {
        4.0 / 3.0 * PI * r.powi(3)
    }

    /// Every face separates exactly the regions that `Scene::classify` (the painter rule on all primitives) reports just off it.
    fn faces_agree_with_classify(ev: &Evaluated) {
        let cx = ev.complex();
        let eps = 1e-6 * ev.bounds().diagonal();
        for (i, f) in cx.faces.iter().enumerate() {
            let samples = cx.facet_samples(i as u32);
            let normals = cx.facet_normals(i as u32);
            let (p, n) = match f.geom {
                FaceGeom::Lateral { .. } => (samples[7], normals[1]),
                FaceGeom::Quadric(_) => (samples[12], normals[1]),
                FaceGeom::Cap { .. } | FaceGeom::Planar { .. } => (*samples.last().unwrap(), normals[0]),
            };
            // `facet_normals` points towards the void for boundary faces; the geometric normal runs from first to second
            let n = if f.first.is_none() { mul3(n, -1.0) } else { n };
            let (a, b) = (ev.classify(sub3(p, mul3(n, eps))), ev.classify(add3(p, mul3(n, eps))));
            assert_eq!((a, b), (f.first, f.second), "face {i} '{}' at {p:?}", f.name);
        }
    }

    #[test]
    fn a_sphere_painted_over_an_enclosed_box_core_replaces_it() {
        // core painted first, the sphere after it: the core is gone, its faces with it
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let core = m.box_("core", (1.6, 1.6, 1.6), (2.4, 2.4, 2.4));
        let ball = m.sphere("ball", (2.0, 2.0, 2.0), 1.0);
        m.overlay(&[("host", host), ("core", core), ("ball", ball)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        assert!(close(vol(&ev, "ball"), v_sphere(1.0)), "{}", vol(&ev, "ball"));
        assert!(close(vol(&ev, "core"), 0.0), "{}", vol(&ev, "core"));
        assert!(close(vol(&ev, "host"), 64.0 - v_sphere(1.0)), "{}", vol(&ev, "host"));
        // the six host walls (the top and bottom split into two fragments at the core footprint) and the sphere
        assert_eq!(ev.faces().len(), 9, "{:?}", ev.faces().iter().map(|f| &f.name).collect::<Vec<_>>());
        assert!(ev.faces().iter().all(|f| !f.name.contains("core")));
        assert_eq!(ev.classify([2.0, 2.0, 2.0]), rid(&ev, "ball"));
        faces_agree_with_classify(&ev);

        // core painted after the sphere: the core stays, bounded by the sphere region
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let core = m.box_("core", (1.6, 1.6, 1.6), (2.4, 2.4, 2.4));
        let ball = m.sphere("ball", (2.0, 2.0, 2.0), 1.0);
        m.overlay(&[("host", host), ("ball", ball), ("core", core)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        let vc = 0.8f64.powi(3);
        assert!(close(vol(&ev, "core"), vc));
        assert!(close(vol(&ev, "ball"), v_sphere(1.0) - vc), "{}", vol(&ev, "ball"));
        assert!(close(vol(&ev, "host"), 64.0 - v_sphere(1.0)), "{}", vol(&ev, "host"));
        assert_eq!(ev.faces().len(), 15);
        assert_eq!(ev.faces().iter().filter(|f| f.name == "ball|core").count(), 6);
        assert!(ev.faces().iter().all(|f| f.name != "core|host"));
        faces_agree_with_classify(&ev);

        // a cylinder core whose bounding box pokes out of the sphere while the cylinder itself is inside
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let ball = m.sphere("ball", (2.0, 2.0, 2.0), 1.0);
        let pin = m.cylinder("pin", (2.0, 2.0, 1.75), 0.66, 0.5);
        m.overlay(&[("host", host), ("pin", pin), ("ball", ball)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        assert!(close(vol(&ev, "ball"), v_sphere(1.0)), "{}", vol(&ev, "ball"));
        assert!(close(vol(&ev, "pin"), 0.0));
        faces_agree_with_classify(&ev);
    }

    #[test]
    fn booleans_mixing_curved_and_prismatic_solids_are_refused() {
        let make_model = |build: &dyn Fn(&mut Model) -> FeatureId| -> Model {
            let mut m = Model::new_3d();
            let host = m.box_("host", (-4.0, -4.0, -4.0), (4.0, 4.0, 4.0));
            let r = build(&mut m);
            m.overlay(&[("host", host), ("part", r)]);
            m
        };
        let stack_refused = |m: &Model| -> String {
            let mut cache = crate::stack::Cache::default();
            let sc = crate::scene::build_scene(&m.list, &mut cache).unwrap();
            crate::stack::build(&sc, &mut cache).expect_err("expected LayerStack refusal").0
        };

        // Direct LayerStack still refuses mixed curved/prismatic Booleans, while full eval routes them cleanly via Option 1.5 (plc3).
        let m1 = make_model(&|m| {
            let s = m.sphere("ball", (0.0, 0.0, 0.0), 1.0);
            let b = m.box_("notch", (0.0, -0.3, -0.3), (2.0, 0.3, 0.3));
            m.difference("cut_ball", s, &[b])
        });
        let e = stack_refused(&m1);
        assert!(
            e.contains("'part'") && e.contains("Difference") && e.contains("'ball'") && e.contains("'notch'"),
            "{e}"
        );
        assert!(e.contains("Phase 2A"), "{e}");
        let ev1 = m1.eval(Tier::Complex).unwrap();
        ev1.complex().check().unwrap();
        ev1.tagged_plc().unwrap().watertight_check().unwrap();

        let m2 = make_model(&|m| {
            let s = m.cone("horn", (0.0, 0.0, -1.0), 1.0, 0.5, 2.0);
            let b = m.box_("slab", (-2.0, -2.0, 0.0), (2.0, 2.0, 0.5));
            m.difference("cut_horn", s, &[b])
        });
        let e = stack_refused(&m2);
        assert!(e.contains("cone 'horn'") && e.contains("'slab'"), "{e}");
        let ev2 = m2.eval(Tier::Complex).unwrap();
        ev2.complex().check().unwrap();
        ev2.tagged_plc().unwrap().watertight_check().unwrap();

        let m3 = make_model(&|m| {
            let s = m.sphere("ball", (0.0, 0.0, 0.0), 1.0);
            let b = m.box_("half", (0.0, -2.0, -2.0), (2.0, 2.0, 2.0));
            m.intersect("dome", &[b, s])
        });
        let e = stack_refused(&m3);
        assert!(e.contains("Intersect") && e.contains("'ball'") && e.contains("'half'"), "{e}");
        let ev3 = m3.eval(Tier::Complex).unwrap();
        ev3.complex().check().unwrap();
        ev3.tagged_plc().unwrap().watertight_check().unwrap();

        // a spherical cavity in a prismatic solid is painted exactly by the body pass
        let mut m = Model::new_3d();
        let blk = m.box_("blk", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let s = m.sphere("hole", (2.0, 2.0, 2.0), 1.0);
        let d = m.difference("holed", blk, &[s]);
        m.overlay(&[("holed", d)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        assert!(close(vol(&ev, "holed"), 64.0 - v_sphere(1.0)));
        faces_agree_with_classify(&ev);
        // a curved body cut by a Cut (auxiliary half-space) is not a mixed Boolean
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let s = m.sphere("ball", (2.0, 2.0, 2.0), 0.5);
        m.overlay(&[("host", host), ("ball", s)]);
        m.cut("sym", (0.0, 0.0, 1.0), 3.0, Keep::Below);
        m.eval(Tier::Complex).unwrap().complex().check().unwrap();
    }

    #[test]
    fn interior_points_of_disks_annuli_and_thin_cells_are_found_and_inside() {
        let mut m = Model::new_2d();
        let outer = m.circle("outer", (0.0, 0.0), 2.0);
        let inner = m.circle("inner", (0.0, 0.0), 1.0);
        let sliver = m.rect("sliver", (2.5, -1.0), (2.5 + 1e-4, 1.0));
        let ell = m.ellipse("ell", (6.0, 0.0), (1.5, 0.2), 17.0);
        m.overlay(&[("ring", outer), ("core", inner), ("sliver", sliver), ("ell", ell)]);
        let mut cache = crate::scene::Cache::new();
        let scene = crate::scene::build_scene(&m.list, &mut cache).unwrap();
        let cx = crate::arrange::arrange(&scene, &mut cache).unwrap();
        assert_eq!(cx.regions.len(), 4);
        for r in 0..cx.regions.len() as u32 {
            let p = super::interior_point(&cx, r)
                .unwrap_or_else(|| panic!("no interior point in '{}'", cx.regions[r as usize].name));
            assert!(super::region_contains(&cx, r, p), "{p:?} not in '{}'", cx.regions[r as usize].name);
            assert_eq!(cx.locate(p), Some(r));
        }
    }

    #[test]
    fn cut_or_pml_before_the_overlay_is_refused() {
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        m.cut("sym", (0.0, 0.0, 1.0), 2.0, Keep::Below);
        m.overlay(&[("host", host)]);
        let e = m.eval(Tier::Complex).err().expect("Cut before Overlay").0;
        assert!(e.contains("Cut 'sym' comes before Overlay"), "{e}");
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        m.absorbing_layer("pml", PmlCoordKind::Cartesian, 0.5, 4.0);
        m.overlay(&[("host", host)]);
        let e = m.eval(Tier::Complex).err().expect("Pml before Overlay").0;
        assert!(e.contains("Pml 'pml' comes before Overlay"), "{e}");
        // a suppressed one is ignored
        let mut m = Model::new_3d();
        let host = m.box_("host", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let c = m.cut("sym", (0.0, 0.0, 1.0), 2.0, Keep::Below);
        m.overlay(&[("host", host)]);
        m.list.features.iter_mut().find(|f| f.id == c).unwrap().suppressed = true;
        m.eval(Tier::Complex).unwrap();
    }

    #[test]
    fn spherical_pml_sheet_check_uses_the_sweep_frame() {
        // swept along x: sheet levels are world x, sheet profiles world (y, z); the sheet sits well inside the sphere
        let mut m = Model::new_3d();
        let air = m.sphere("air", (0.0, 0.0, 1.5), 2.0);
        let wire = m.cylinder_along("wire", Axis::X, (-1.2, 0.0, 1.5), 0.3, 0.4);
        let film = m.rect("film_p", (-0.5, 1.0), (0.5, 2.0));
        m.overlay(&[("air", air), ("wire", wire)]);
        m.sheet("film", film, 0.0);
        m.absorbing_layer("pml", PmlCoordKind::Spherical, 0.5, 6.0);
        let ev = m.eval(Tier::Complex).unwrap();
        assert!(ev.pml_regions().iter().any(|p| p.coord == PmlCoordKind::Spherical));
        ev.validate_pml_ray_invariance().unwrap();

        // Now move the sweep-X sheet so it pierces the sphere along world y (internal x = [-3, 3]): must be rejected
        let mut m2 = Model::new_3d();
        let air2 = m2.sphere("air", (0.0, 0.0, 1.5), 2.0);
        let wire2 = m2.cylinder_along("wire", Axis::X, (-1.2, 0.0, 1.5), 0.3, 0.4);
        let wide = m2.rect("wide_p", (-3.0, 1.0), (3.0, 2.0));
        m2.overlay(&[("air", air2), ("wire", wire2)]);
        m2.sheet("wide", wide, 0.0);
        m2.absorbing_layer("pml", PmlCoordKind::Spherical, 0.5, 6.0);
        let err = m2.eval(Tier::Complex).err().expect("piercing sweep-X sheet must fail ray invariance").0;
        assert!(err.contains("Spherical PML"), "{err}");
    }

    #[test]
    fn off_origin_single_circle_cap_naming_does_not_fall_back_to_origin() {
        // Two disjoint cylinders: Pin centered at (0, 0) and Pillar at (3, 0). Each cap must get its own feature name,
        // never falling back to [0, 0] (which would misname Pillar.top as Pin.top).
        let mut m = Model::new_3d();
        let pin = m.cylinder("Pin", (0.0, 0.0, 0.0), 0.5, 1.0);
        let pillar = m.cylinder("Pillar", (3.0, 0.0, 0.0), 0.5, 1.0);
        m.overlay(&[("pin_r", pin), ("pillar_r", pillar)]);
        let ev = m.eval(Tier::Complex).unwrap();
        ev.complex().check().unwrap();
        let names: Vec<&str> = ev.faces().iter().map(|f| f.name.as_str()).collect();
        assert!(names.contains(&"Pin.top") && names.contains(&"Pin.bottom"), "{names:?}");
        assert!(names.contains(&"Pillar.top") && names.contains(&"Pillar.bottom"), "{names:?}");
        assert_eq!(names.iter().filter(|&&n| n == "Pin.top").count(), 1);
        assert_eq!(names.iter().filter(|&&n| n == "Pillar.top").count(), 1);
    }

    #[test]
    fn slab_fast_path_handles_128_crossing_bars_and_mixed_topology() {
        // 128 alternating X and Y crossing bars inside a host box (128 slabs -> slab fast path, O(N log N))
        let mut m = Model::new_3d();
        let host = m.box_("host", (-1.0, -1.0, -1.0), (66.0, 66.0, 129.0));
        let mut bars = Vec::with_capacity(128);
        let mut bar_vol = 0.0;
        for i in 0..128usize {
            let z0 = i as f64;
            let z1 = z0 + 1.0;
            let b = if i % 2 == 0 {
                let k = (i / 2) as f64;
                bar_vol += 64.0 * 0.5 * 1.0;
                m.box_(&format!("bx{i}"), (0.0, k, z0), (64.0, k + 0.5, z1))
            } else {
                let k = (i / 2) as f64;
                bar_vol += 0.5 * 64.0 * 1.0;
                m.box_(&format!("by{i}"), (k, 0.0, z0), (k + 0.5, 64.0, z1))
            };
            bars.push(b);
        }
        let all_bars = m.union("bars", &bars);
        m.overlay(&[("host", host), ("bars", all_bars)]);
        let t0 = std::time::Instant::now();
        let ev = m.eval(Tier::Complex).unwrap();
        let elapsed = t0.elapsed();
        assert!(ev.layer_stack().is_some());
        assert_eq!(ev.layer_stack().unwrap().layers.len(), 130);
        // Should stay O(N), not O(N^2) ~30,000 faces
        assert!(ev.faces().len() < 2000, "too many faces: {}", ev.faces().len());
        assert!(ev.faces().iter().all(|f| matches!(f.geom, FaceGeom::Planar { .. })));
        ev.complex().check().unwrap();
        let host_total = 67.0 * 67.0 * 130.0;
        assert!(close(vol(&ev, "bars"), bar_vol), "bars={} expected={bar_vol}", vol(&ev, "bars"));
        assert!(close(vol(&ev, "host"), host_total - bar_vol));
        faces_agree_with_classify(&ev);
        assert!(elapsed.as_secs_f64() < 10.0, "128 crossing bars took {elapsed:?}");

        // Disconnected slabs, T-junctions, holes, and X-sweep (> 8 slabs)
        let mut mx = Model::new_3d();
        let mut parts = vec![];
        let mut expected = 0.0;
        for i in 0..10usize {
            let x0 = (i as f64) * 1.5;
            let x1 = x0 + 1.0; // gaps between slabs
            let p = mx.rect(&format!("p{i}"), (0.0, 0.0), (2.0 + 0.1 * (i as f64), 2.0));
            let ex = mx.extrude_along(&format!("e{i}"), Axis::X, p, x0, x1);
            expected += (2.0 + 0.1 * (i as f64)) * 2.0 * 1.0;
            parts.push(ex);
        }
        let u = mx.union("u", &parts);
        mx.overlay(&[("stack", u)]);
        let evx = mx.eval(Tier::Complex).unwrap();
        assert!(evx.layer_stack().is_some());
        evx.complex().check().unwrap();
        assert!(close(vol(&evx, "stack"), expected));
        faces_agree_with_classify(&evx);

        // Touching bars (T-junctions on vertical walls & horizontal caps), rotated polygons, through-hole, Cartesian PML, and determinism
        let mut mr = Model::new_3d();
        let host = mr.box_("host", (-4.0, -4.0, 0.0), (4.0, 4.0, 10.0));
        let hole = mr.box_("hole", (-0.4, -0.4, -1.0), (0.4, 0.4, 11.0));
        let host_h = mr.difference("host_h", host, &[hole]);
        let mut slabs_a = vec![];
        let mut slabs_b = vec![];
        for i in 0..10usize {
            let z0 = i as f64;
            let z1 = z0 + 1.0;
            // rotated diamond polygon (slanted 2D edges) touching z-interfaces with shifted sizes
            let r = 1.2 + 0.1 * ((i % 3) as f64);
            let p = mr.polygon(&format!("dia{i}"), &[(r, 0.0), (0.0, r), (-r, 0.0), (0.0, -r)]);
            let ex = mr.extrude_along(&format!("ex{i}"), Axis::Z, p, z0, z1);
            if i % 2 == 0 {
                slabs_a.push(ex);
            } else {
                slabs_b.push(ex);
            }
        }
        let ua = mr.union("ua", &slabs_a);
        let ub = mr.union("ub", &slabs_b);
        mr.overlay(&[("host", host_h), ("even", ua), ("odd", ub)]);
        mr.absorbing_layer("pml", PmlCoordKind::Cartesian, 0.5, 4.0);
        let ev1 = mr.eval(Tier::Complex).unwrap();
        let ev2 = mr.eval(Tier::Complex).unwrap();
        ev1.complex().check().unwrap();
        assert!(ev1.faces().iter().all(|f| matches!(f.geom, FaceGeom::Planar { .. })));
        assert_eq!(ev1.topology_signature(), ev2.topology_signature());
        assert_eq!(ev1.faces().len(), ev2.faces().len());
        assert_eq!(ev1.edges3().len(), ev2.edges3().len());
        assert_eq!(ev1.vertices().len(), ev2.vertices().len());
        let mesh = ev1.tessellate(1e-2);
        assert!(!mesh.tris.is_empty());
        faces_agree_with_classify(&ev1);
    }
}
