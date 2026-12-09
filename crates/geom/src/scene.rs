// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! From a feature list to a *scene*: parameters evaluated, every profile instantiated (with transforms and pattern copies)
//! into world-frame primitives, and one Boolean expression over primitives per overlay region (Cut and Pml already folded
//! in). This is the Classify tier: it needs no arrangement. `Scene::classify` answers inside/outside with the painter rule.

use crate::bvh::{AabbBvh3, Bbox3};
use crate::error::{GeomError, GeomResult};
use crate::expr::Env;
use crate::math::*;
use crate::model::*;
use crate::prim::*;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::{Arc, OnceLock};

/// Boolean expression over primitive indices.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Node {
    Empty,
    Prim(usize),
    Union(Vec<Node>),
    Inter(Vec<Node>),
    Diff(Box<Node>, Vec<Node>),
}

impl Node {
    pub fn eval(&self, bit: &dyn Fn(usize) -> bool) -> bool {
        match self {
            Node::Empty => false,
            Node::Prim(i) => bit(*i),
            Node::Union(v) => v.iter().any(|n| n.eval(bit)),
            Node::Inter(v) => !v.is_empty() && v.iter().all(|n| n.eval(bit)),
            Node::Diff(a, b) => a.eval(bit) && !b.iter().any(|n| n.eval(bit)),
        }
    }
    /// Conservative bounding box.
    pub fn bbox(&self, prims: &[Arc<Prim>]) -> Aabb {
        match self {
            Node::Empty => Aabb::EMPTY,
            Node::Prim(i) => prims[*i].bbox3(),
            Node::Union(v) => v.iter().fold(Aabb::EMPTY, |a, n| a.union(&n.bbox(prims))),
            Node::Inter(v) => {
                let mut r: Option<Aabb> = None;
                for n in v {
                    let b = n.bbox(prims);
                    r = Some(match r {
                        None => b,
                        Some(a) => Aabb {
                            lo: [0, 1, 2].map(|k| a.lo[k].max(b.lo[k])),
                            hi: [0, 1, 2].map(|k| a.hi[k].min(b.hi[k])),
                        },
                    });
                }
                r.unwrap_or(Aabb::EMPTY)
            }
            Node::Diff(a, _) => a.bbox(prims),
        }
    }
    /// Normalisation: flatten nested Unions / Intersections, drop empty operands, remove duplicates (`A cap A = A`), turn
    /// bounding-box-disjoint intersections into `Empty` and drop difference operands that cannot touch the minuend.
    pub fn simplify(self, prims: &[Arc<Prim>]) -> Node {
        fn flat(v: Vec<Node>, union: bool, prims: &[Arc<Prim>]) -> Vec<Node> {
            let mut out: Vec<Node> = vec![];
            for n in v {
                match n.simplify(prims) {
                    Node::Union(c) if union => out.extend(c),
                    Node::Inter(c) if !union => out.extend(c),
                    Node::Empty if union => {}
                    n => out.push(n),
                }
            }
            let mut uniq: Vec<Node> = Vec::with_capacity(out.len());
            if out.len() <= 8 {
                for n in out {
                    if !uniq.contains(&n) {
                        uniq.push(n);
                    }
                }
            } else {
                let mut seen_empty = false;
                let mut seen_prims: BTreeSet<usize> = BTreeSet::new();
                let mut seen_other: BTreeSet<Node> = BTreeSet::new();
                for n in out {
                    let is_new = match &n {
                        Node::Empty => {
                            let fresh = !seen_empty;
                            seen_empty = true;
                            fresh
                        }
                        Node::Prim(i) => seen_prims.insert(*i),
                        other => {
                            !seen_other.contains(other) && {
                                seen_other.insert(other.clone());
                                true
                            }
                        }
                    };
                    if is_new {
                        uniq.push(n);
                    }
                }
            }
            uniq
        }
        match self {
            Node::Union(v) => {
                let mut u = flat(v, true, prims);
                match u.len() {
                    0 => Node::Empty,
                    1 => u.remove(0),
                    _ => Node::Union(u),
                }
            }
            Node::Inter(v) => {
                let mut u = flat(v, false, prims);
                if u.contains(&Node::Empty) || u.is_empty() {
                    return Node::Empty;
                }
                let boxes: Vec<Aabb> = u.iter().map(|n| n.bbox(prims)).collect();
                for i in 0..boxes.len() {
                    for j in i + 1..boxes.len() {
                        if boxes[i].is_empty() || boxes[j].is_empty() || !boxes[i].overlaps(&boxes[j]) {
                            return Node::Empty;
                        }
                    }
                }
                if u.len() == 1 {
                    u.remove(0)
                } else {
                    Node::Inter(u)
                }
            }
            Node::Diff(a, b) => {
                let a = a.simplify(prims);
                if a == Node::Empty {
                    return a;
                }
                let ab = a.bbox(prims);
                let b: Vec<Node> = flat(b, true, prims)
                    .into_iter()
                    .filter(|n| *n != Node::Empty && n.bbox(prims).overlaps(&ab))
                    .collect();
                if b.contains(&a) {
                    return Node::Empty;
                }
                if b.is_empty() {
                    a
                } else {
                    Node::Diff(Box::new(a), b)
                }
            }
            n => n,
        }
    }

    pub fn remap(&mut self, map: &[usize]) {
        match self {
            Node::Prim(i) => *i = map[*i],
            Node::Union(v) | Node::Inter(v) => v.iter_mut().for_each(|n| n.remap(map)),
            Node::Diff(a, b) => {
                a.remap(map);
                b.iter_mut().for_each(|n| n.remap(map));
            }
            Node::Empty => {}
        }
    }

    pub fn leaves(&self, out: &mut Vec<usize>) {
        match self {
            Node::Empty => {}
            Node::Prim(i) => out.push(*i),
            Node::Union(v) | Node::Inter(v) => v.iter().for_each(|n| n.leaves(out)),
            Node::Diff(a, b) => {
                a.leaves(out);
                b.iter().for_each(|n| n.leaves(out));
            }
        }
    }
}

/// Data attached to a region generated by `Pml`.
#[derive(Clone, Debug, PartialEq)]
pub struct PmlInfo {
    pub feature: FeatureId,
    /// per axis -1, 0 or +1: the side(s) of the window the layer sits on
    pub sides: [i8; 3],
    pub window: Aabb,
    pub thickness: f64,
    pub layers: f64,
    pub grading: f64,
    pub coord: PmlCoordKind,
    pub mode: PmlGrowMode,
    pub center: [f64; 3],
    pub axis: [f64; 3],
    pub r_in: f64,
    pub z_range: [f64; 2],
    pub layer_grading: f64,
    pub role: PmlRole,
}

/// Specification of an outward boundary-extruded absorbing layer evaluated at the `Scene` tier
/// and expanded into outward `Region`s and `PmlRegion`s at the `Complex` tier (`compute_sim`).
#[derive(Clone, Debug, PartialEq)]
pub struct OutwardPmlSpec {
    pub feature: FeatureId,
    pub name: String,
    pub sides: Vec<Side>,
    pub window: Aabb,
    pub thickness: f64,
    pub layers: f64,
    pub grading: f64,
    pub layer_grading: f64,
    pub coord: PmlCoordKind,
    pub center: [f64; 3],
    pub axis: [f64; 3],
    pub r_in: f64,
    pub z_range: [f64; 2],
    pub regions: Vec<String>,
    /// True when the outer boundary in 2D/3D is an actual curved circle/cylinder/sphere rather than a box/rect.
    pub curved_outer: bool,
}

#[derive(Clone, Debug)]
pub struct RegionX {
    pub name: String,
    pub kind: RegionKind,
    pub feature: FeatureId,
    pub pinned_id: Option<i32>,
    pub expr: Node,
    /// name of the region this one was cut from (Pml pieces)
    pub parent: Option<String>,
    pub pml: Option<PmlInfo>,
}

/// An evaluated 2D sheet embedded in a 2D model (zero thickness) or at plane `z` in a 3D layer-stack
/// model (with optional finite metal `thickness` `[z, z + thickness]` and substrate `etch_depth` trench).
#[derive(Clone, Debug)]
pub struct SheetX {
    pub name: String,
    pub feature: FeatureId,
    pub z: f64,
    pub thickness: f64,
    pub etch_depth: f64,
    pub expr: Node,
}

/// An evaluated 2D imprint (`Op::Imprint`) embedded in a 2D scene without altering region areas.
#[derive(Clone, Debug)]
pub struct ImprintX {
    pub name: String,
    pub feature: FeatureId,
    pub target: Node,
    pub tool: Node,
}

#[derive(Debug)]
pub struct Scene {
    pub dim: u8,
    pub env: Env,
    pub prims: Vec<Arc<Prim>>,
    pub regions: Vec<RegionX>,
    pub sheets: Vec<SheetX>,
    pub imprints: Vec<ImprintX>,
    /// Scene region indices generated by expanding `Op::Split` (empty sub-pieces are dropped cleanly).
    pub generated_regions: BTreeSet<usize>,
    /// `(region_x_index, wire_prim_indices)` for 2D `Op::Split` cuts along open wires.
    pub split_wires: Vec<(usize, Vec<usize>)>,
    pub pins: Vec<LabelPin>,
    /// union of the non-auxiliary primitives
    pub bounds: Aabb,
    pub warnings: Vec<String>,
    pub naming: NameScheme,
    /// the stack axis (0, 1, 2) of a prismatic 3D model; the internal frame is `(axis+1, axis+2, axis)`
    pub axis: usize,
    /// (feature, role, tag) added by the operations (Cut: `symmetry`)
    pub auto_tags: Vec<(FeatureId, String, String)>,
    /// outward boundary-extruded absorbing layer specs to attach to the evaluated physical `Complex`
    pub outward_pmls: Vec<OutwardPmlSpec>,
    /// Lazy 3D AABB BVH over `prims` (in `Scene`'s internal frame) for `O(log P)` point/margin queries.
    pub bvh3: OnceLock<AabbBvh3>,
}

#[derive(Default, Debug, Clone, Copy, PartialEq, Eq)]
pub struct Stats {
    pub prims_built: usize,
    pub prims_cached: usize,
    pub pairs_computed: usize,
    pub pairs_cached: usize,
}

/// Evaluation cache shared across evaluations of related feature lists (parameter sweeps, GUI edits).
#[derive(Default)]
pub struct Cache {
    pub(crate) prims: HashMap<u64, Arc<Prim>>,
    pub(crate) pairs: HashMap<(u64, u64), Arc<crate::arrange::PairRes>>,
    pub stats: Stats,
}

impl Cache {
    pub fn new() -> Cache {
        Cache::default()
    }
    pub fn clear(&mut self) {
        self.prims.clear();
        self.pairs.clear();
    }
}

impl Scene {
    /// Lazily builds and returns the deterministic 3D AABB BVH over `self.prims` in `Scene`'s internal frame.
    pub fn prim_bvh(&self) -> &AabbBvh3 {
        self.bvh3.get_or_init(|| {
            let boxes: Vec<Bbox3> = self
                .prims
                .iter()
                .map(|q| {
                    let b = q.bbox3();
                    if b.is_empty() {
                        Bbox3::EMPTY
                    } else if self.dim == 2 {
                        Bbox3::new([b.lo[0], b.lo[1], 0.0], [b.hi[0], b.hi[1], 0.0])
                    } else if !q.is_curved_solid() && q.poly.is_none() && q.z.0 == q.z.1 {
                        // 2D sheet primitive in a 3D scene: `Prim::sdf3` ignores `p[2]` when `z.0 == z.1`.
                        Bbox3::new([b.lo[0], b.lo[1], -1e100], [b.hi[0], b.hi[1], 1e100])
                    } else {
                        Bbox3::from_aabb(&b)
                    }
                })
                .collect();
            AabbBvh3::build(boxes)
        })
    }

    /// Region index of the point `p` (painter rule: the last region that contains it wins; holes and voids give `None`).
    pub fn classify(&self, p: V3) -> Option<usize> {
        if self.regions.is_empty() || self.prims.is_empty() {
            return None;
        }
        let qp = if self.dim == 2 { [p[0], p[1], 0.0] } else { p };
        let pad = 1e-9 * self.bounds.diagonal().max(1.0);
        let mut inline_hits = [0usize; 32];
        let mut n_hits = 0usize;
        let mut spill_hits: Vec<usize> = Vec::new();
        self.prim_bvh().query_point(qp, pad, |id| {
            let idx = id as usize;
            if self.prims[idx].sdf3(p, 0.0) < 0.0 {
                if spill_hits.is_empty() {
                    if n_hits < inline_hits.len() {
                        inline_hits[n_hits] = idx;
                        n_hits += 1;
                    } else {
                        spill_hits.reserve(64);
                        spill_hits.extend_from_slice(&inline_hits);
                        spill_hits.push(idx);
                    }
                } else {
                    spill_hits.push(idx);
                }
            }
        });
        if spill_hits.is_empty() {
            let active = &inline_hits[..n_hits];
            self.region_of(&|i| active.contains(&i))
        } else {
            spill_hits.sort_unstable();
            self.region_of(&|i| spill_hits.binary_search(&i).is_ok())
        }
    }

    pub fn region_of(&self, bit: &dyn Fn(usize) -> bool) -> Option<usize> {
        for (i, r) in self.regions.iter().enumerate().rev() {
            if r.expr.eval(bit) {
                return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) { None } else { Some(i) };
            }
        }
        None
    }

    /// Returns `(material_name, hole_name)` for each `Material` region that appears after a `Hole`
    /// region in painter order and actually paints over part of that hole instead of subtracting it.
    pub fn find_filled_hole_overlaps(&self) -> Vec<(String, String)> {
        collect_filled_hole_overlaps(
            self.dim,
            &self.regions,
            &|i| self.prims.get(i).map_or(Aabb::EMPTY, |q| q.bbox3()),
            &|p, hi, mi| {
                if self.prims.is_empty() {
                    return false;
                }
                let qp = if self.dim == 2 { [p[0], p[1], 0.0] } else { p };
                let pad = 1e-9 * self.bounds.diagonal().max(1.0);
                let mut hits: Vec<usize> = Vec::new();
                self.prim_bvh().query_point(qp, pad, |id| {
                    let idx = id as usize;
                    if self.prims[idx].sdf3(qp, 0.0) < 0.0 {
                        hits.push(idx);
                    }
                });
                hits.sort_unstable();
                let bit = |i: usize| hits.binary_search(&i).is_ok();
                self.regions[hi].expr.eval(&bit) && self.region_of(&bit) == Some(mi)
            },
        )
    }

    /// Smallest distance from `p` to any primitive boundary, capped at `margin`.
    pub fn sdf_bound(&self, p: V3, margin: f64) -> f64 {
        if margin <= 0.0 || self.prims.is_empty() {
            return margin;
        }
        let qp = if self.dim == 2 { [p[0], p[1], 0.0] } else { p };
        let pad = margin + 1e-9 * self.bounds.diagonal().max(1.0);
        let mut best = margin;
        self.prim_bvh().query_point(qp, pad, |id| {
            let q = &self.prims[id as usize];
            if !q.aux {
                best = best.min(q.sdf3(p, best).abs());
            }
        });
        best
    }
}

/// The sweep axis shared by all cylinders, cones, revolves, tori, and extrusions of a model (z when there are none). A 2D model
/// sweeps along y: the wafer frame has the cross-section in the x-z plane and the propagation direction y out of it.
pub fn stack_axis(list: &FeatureList) -> GeomResult<usize> {
    let mut found: Option<(usize, &str)> = None;
    for f in list.features.iter().filter(|f| !f.suppressed) {
        let a = match &f.op {
            Op::Cylinder { axis, .. }
            | Op::Extrude { axis, .. }
            | Op::Cone { axis, .. }
            | Op::Revolve { axis, .. }
            | Op::Torus { axis, .. } => axis.index(),
            _ => continue,
        };
        match found {
            None => found = Some((a, &f.name)),
            Some((b, n)) if b != a => {
                return Err(GeomError(format!(
                    "'{n}' runs along {} but '{}' along {}: prismatic solids of one model must share a sweep axis (mixed axes need curved-surface intersections, which are not implemented)",
                    ["x", "y", "z"][b],
                    f.name,
                    ["x", "y", "z"][a]
                )));
            }
            _ => {}
        }
    }
    Ok(found.map_or(2, |x| x.0))
}

/// Sweep-frame axis `i` is world axis `perm[i]`. The sweep frame has the sweep axis last and the plane of the 2D profiles (the
/// profile frame) first. A sweep along y (the wafer frame's propagation direction) has the profile in the x-z plane (profile axes x, z),
/// which is the cross-section as it is drawn; the other axes keep the cyclic order.
pub fn axis_perm(a: usize) -> [usize; 3] {
    if a == 1 {
        [0, 2, 1]
    } else {
        [(a + 1) % 3, (a + 2) % 3, a]
    }
}

/// -1 when the sweep frame of this sweep axis is left-handed in world coordinates (the wafer frame's
/// x-z-y), so that a counter-clockwise turn in the profile frame is a clockwise one about the world axis.
pub fn axis_handedness(a: usize) -> f64 {
    if a == 1 {
        -1.0
    } else {
        1.0
    }
}

/// Role of the cap of a sweep along world axis `axis` at its upper or lower end: `top` / `bottom` along z (the wafer normal),
/// `xmin` / `ymax` ... along the others.
pub fn cap_role(axis: usize, top: bool) -> String {
    if axis == 2 {
        (if top { "top" } else { "bottom" }).to_string()
    } else {
        format!("{}{}", ["x", "y", "z"][axis], if top { "max" } else { "min" })
    }
}

#[derive(Clone, Copy)]
struct Aff2 {
    m: [[f64; 2]; 2],
    t: V2,
}

impl Aff2 {
    const ID: Self = Self { m: [[1.0, 0.0], [0.0, 1.0]], t: [0.0, 0.0] };

    fn from_xf2(xf: &Xf2) -> Self {
        Self { m: xf.m, t: xf.t }
    }

    fn apply(&self, p: V2) -> V2 {
        [self.m[0][0] * p[0] + self.m[0][1] * p[1] + self.t[0], self.m[1][0] * p[0] + self.m[1][1] * p[1] + self.t[1]]
    }

    fn after(&self, o: &Self) -> Self {
        Self {
            m: [
                [
                    self.m[0][0] * o.m[0][0] + self.m[0][1] * o.m[1][0],
                    self.m[0][0] * o.m[0][1] + self.m[0][1] * o.m[1][1],
                ],
                [
                    self.m[1][0] * o.m[0][0] + self.m[1][1] * o.m[1][0],
                    self.m[1][0] * o.m[0][1] + self.m[1][1] * o.m[1][1],
                ],
            ],
            t: [
                self.m[0][0] * o.t[0] + self.m[0][1] * o.t[1] + self.t[0],
                self.m[1][0] * o.t[0] + self.m[1][1] * o.t[1] + self.t[1],
            ],
        }
    }

    fn det(&self) -> f64 {
        self.m[0][0] * self.m[1][1] - self.m[0][1] * self.m[1][0]
    }

    fn is_similarity(&self) -> Option<Xf2> {
        let c0 = [self.m[0][0], self.m[1][0]];
        let c1 = [self.m[0][1], self.m[1][1]];
        let n0 = norm2(c0);
        let n1 = norm2(c1);
        let max_n = n0.max(n1).max(1e-30);
        if (n0 - n1).abs() <= 1e-12 * max_n && dot2(c0, c1).abs() <= 1e-12 * max_n * max_n {
            Some(Xf2 { m: self.m, t: self.t })
        } else {
            None
        }
    }

    fn is_axis_aligned(&self) -> bool {
        let max_e =
            self.m[0][0].abs().max(self.m[0][1].abs()).max(self.m[1][0].abs()).max(self.m[1][1].abs()).max(1e-30);
        let tol = 1e-12 * max_e;
        let col0 = self.m[0][0].abs() <= tol || self.m[1][0].abs() <= tol;
        let col1 = self.m[0][1].abs() <= tol || self.m[1][1].abs() <= tol;
        col0 && col1
    }
}

fn is_axis_aligned_mat3(m: &[[f64; 3]; 3]) -> bool {
    let max_e = m.iter().flatten().fold(0.0_f64, |a, &x| a.max(x.abs())).max(1e-30);
    let tol = 1e-12 * max_e;
    let cols_ok = (0..3).all(|col| m.iter().filter(|row| row[col].abs() > tol).count() == 1);
    let rows_ok = m.iter().all(|row| row.iter().filter(|&&v| v.abs() > tol).count() == 1);
    cols_ok && rows_ok
}

fn eval_tstep_aff3(s: &TStep, env: &Env, feat: &Feature) -> GeomResult<(Aff3, bool)> {
    let ev = |e: &crate::expr::Expr, w: &str| env.eval(e, &format!("{w} of feature '{}'", feat.name));
    let ev3 = |e: &[crate::expr::Expr; 3], w: &str| -> GeomResult<[f64; 3]> {
        Ok([ev(&e[0], w)?, ev(&e[1], w)?, ev(&e[2], w)?])
    };
    let axis_vec = |a: Axis| match a {
        Axis::X => [1.0, 0.0, 0.0],
        Axis::Y => [0.0, 1.0, 0.0],
        Axis::Z => [0.0, 0.0, 1.0],
    };
    match s {
        TStep::Translate(v) => Ok((Aff3::translate(ev3(v, "translation")?), false)),
        TStep::Rotate { axis, deg, about } => {
            let rad = ev(deg, "rotation angle")?.to_radians();
            let c = ev3(about, "rotation centre")?;
            Ok((Aff3::rotation(axis_vec(*axis), rad, c), false))
        }
        TStep::Mirror { axis, at } => Ok((Aff3::mirror(axis.index(), ev(at, "mirror position")?), false)),
        TStep::Scale { factor, about } => {
            let k = ev(factor, "scale factor")?;
            if !k.is_finite() || k <= 0.0 {
                return Err(GeomError(format!("Transform '{}' has scale factor {k}; it must be positive", feat.name)));
            }
            Ok((Aff3::scaling(k, ev3(about, "scale centre")?), false))
        }
        TStep::ScaleAniso { factors, about } => {
            let f = ev3(factors, "scale factors")?;
            let c = ev3(about, "scale centre")?;
            if f.iter().any(|&v| !v.is_finite() || v <= 0.0) {
                return Err(GeomError(format!(
                    "Transform '{}' ScaleAniso factors {f:?} must be finite and positive",
                    feat.name
                )));
            }
            let max_f = f[0].max(f[1]).max(f[2]);
            let is_uni = (f[0] - f[1]).abs() <= 1e-12 * max_f && (f[1] - f[2]).abs() <= 1e-12 * max_f;
            if is_uni {
                return Ok((Aff3::scaling(f[0], c), false));
            }
            let aff = Aff3 {
                m: [[f[0], 0.0, 0.0], [0.0, f[1], 0.0], [0.0, 0.0, f[2]]],
                t: [c[0] * (1.0 - f[0]), c[1] * (1.0 - f[1]), c[2] * (1.0 - f[2])],
            };
            Ok((aff, true))
        }
    }
}

fn eval_tstep_aff2(s: &TStep, env: &Env, feat: &Feature, perm: [usize; 3]) -> GeomResult<(Aff2, bool)> {
    let ev = |e: &crate::expr::Expr, w: &str| env.eval(e, &format!("{w} of feature '{}'", feat.name));
    let [u, v, w] = perm;
    match s {
        TStep::Translate(vec) => {
            let dx = ev(&vec[u], "u translation")?;
            let dy = ev(&vec[v], "v translation")?;
            let dz = ev(&vec[w], "out-of-plane translation")?;
            if dz.abs() > 1e-12 {
                return Err(GeomError(format!(
                    "2D Transform '{}' has non-zero out-of-plane translation ({dz}); expected 0",
                    feat.name
                )));
            }
            Ok((Aff2 { m: [[1.0, 0.0], [0.0, 1.0]], t: [dx, dy] }, false))
        }
        TStep::Rotate { axis, deg, about } => {
            let a = ev(deg, "rotation angle")?;
            let rem = a.rem_euclid(360.0);
            if axis.index() != w && rem.abs() > 1e-9 && (360.0 - rem).abs() > 1e-9 {
                return Err(GeomError(format!(
                    "2D Transform '{}' rotates around {axis:?}; only the sweep axis is valid for 2D profiles",
                    feat.name
                )));
            }
            let ang = axis_handedness(w) * a.to_radians();
            let c = [ev(&about[u], "rotation centre u")?, ev(&about[v], "rotation centre v")?];
            let xf = Xf2::translate(c).after(&Xf2::rotate(ang)).after(&Xf2::translate([-c[0], -c[1]]));
            Ok((Aff2::from_xf2(&xf), false))
        }
        TStep::Mirror { axis, at } => {
            let Some(k) = [u, v].iter().position(|&ax| ax == axis.index()) else {
                return Err(GeomError(format!(
                    "2D Transform '{}' mirrors across out-of-plane {axis:?}; only in-plane axes are valid for 2D profiles",
                    feat.name
                )));
            };
            let p = ev(at, "mirror position")?;
            Ok((Aff2::from_xf2(&Xf2::mirror(k, p)), false))
        }
        TStep::Scale { factor, about } => {
            let k = ev(factor, "scale factor")?;
            if !k.is_finite() || k <= 0.0 {
                return Err(GeomError(format!("Transform '{}' has scale factor {k}; it must be positive", feat.name)));
            }
            let c = [ev(&about[u], "scale centre u")?, ev(&about[v], "scale centre v")?];
            let xf = Xf2::translate(c).after(&Xf2::scaling(k)).after(&Xf2::translate([-c[0], -c[1]]));
            Ok((Aff2::from_xf2(&xf), false))
        }
        TStep::ScaleAniso { factors, about } => {
            let fv = [
                ev(&factors[0], "scale factor x")?,
                ev(&factors[1], "scale factor y")?,
                ev(&factors[2], "scale factor z")?,
            ];
            if fv.iter().any(|&val| !val.is_finite() || val <= 0.0) {
                return Err(GeomError(format!(
                    "Transform '{}' ScaleAniso factors {fv:?} must be finite positive numbers",
                    feat.name
                )));
            }
            let sx = fv[u];
            let sy = fv[v];
            let c = [ev(&about[u], "scale centre u")?, ev(&about[v], "scale centre v")?];
            let is_uni = (sx - sy).abs() <= 1e-12 * sx.max(sy);
            let aff = Aff2 { m: [[sx, 0.0], [0.0, sy]], t: [c[0] * (1.0 - sx), c[1] * (1.0 - sy)] };
            Ok((aff, !is_uni))
        }
    }
}

fn apply_aff2_to_dgeom(g: &DGeom, aff: &Aff2) -> Vec<DGeom> {
    if let Some(xf) = aff.is_similarity() {
        return vec![g.map(&xf)];
    }
    match *g {
        DGeom::Line { p0, p1 } => vec![DGeom::Line { p0: aff.apply(p0), p1: aff.apply(p1) }],
        DGeom::QuadBezier { p0, p1, p2 } => {
            vec![DGeom::QuadBezier { p0: aff.apply(p0), p1: aff.apply(p1), p2: aff.apply(p2) }]
        }
        DGeom::CubicBezier { p0, p1, p2, p3 } => {
            vec![DGeom::CubicBezier { p0: aff.apply(p0), p1: aff.apply(p1), p2: aff.apply(p2), p3: aff.apply(p3) }]
        }
        DGeom::Ell { c, a, b, phi } => {
            let (sp, cp) = phi.sin_cos();
            let v1 = [a * cp, a * sp];
            let v2 = [-b * sp, b * cp];
            let w1 = [aff.m[0][0] * v1[0] + aff.m[0][1] * v1[1], aff.m[1][0] * v1[0] + aff.m[1][1] * v1[1]];
            let w2 = [aff.m[0][0] * v2[0] + aff.m[0][1] * v2[1], aff.m[1][0] * v2[0] + aff.m[1][1] * v2[1]];
            let g00 = w1[0] * w1[0] + w2[0] * w2[0];
            let g11 = w1[1] * w1[1] + w2[1] * w2[1];
            let g01 = w1[0] * w1[1] + w2[0] * w2[1];
            let tr = 0.5 * (g00 + g11);
            let disc = (0.5 * (g00 - g11)).hypot(g01);
            vec![DGeom::Ell {
                c: aff.apply(c),
                a: (tr + disc).max(0.0).sqrt(),
                b: (tr - disc).max(0.0).sqrt(),
                phi: 0.5 * (2.0 * g01).atan2(g00 - g11),
            }]
        }
        DGeom::Arc { c, r, a0, sweep } => {
            if sweep.abs() >= TAU - 1e-12 {
                return apply_aff2_to_dgeom(&DGeom::Ell { c, a: r, b: r, phi: 0.0 }, aff);
            }
            let max_step = std::f64::consts::PI / 48.0;
            let n = ((sweep.abs() / max_step).ceil() as usize).max(1);
            let dt = sweep / (n as f64);
            let k = (4.0 / 3.0) * (0.25 * dt).tan();
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                let t0 = a0 + (i as f64) * dt;
                let t1 = t0 + dt;
                let (s0, c0) = t0.sin_cos();
                let (s1, c1) = t1.sin_cos();
                let p0 = [c[0] + r * c0, c[1] + r * s0];
                let p3 = [c[0] + r * c1, c[1] + r * s1];
                let p1 = [p0[0] - k * r * s0, p0[1] + k * r * c0];
                let p2 = [p3[0] + k * r * s1, p3[1] - k * r * c1];
                out.push(DGeom::CubicBezier {
                    p0: aff.apply(p0),
                    p1: aff.apply(p1),
                    p2: aff.apply(p2),
                    p3: aff.apply(p3),
                });
            }
            out
        }
        DGeom::EllArc { c, a, b, phi, a0, sweep } => {
            if sweep.abs() >= TAU - 1e-12 {
                return apply_aff2_to_dgeom(&DGeom::Ell { c, a, b, phi }, aff);
            }
            if aff.m[0][1].abs() <= 1e-12
                && aff.m[1][0].abs() <= 1e-12
                && aff.m[0][0] > 0.0
                && aff.m[1][1] > 0.0
                && phi.abs() <= 1e-12
            {
                return vec![DGeom::EllArc {
                    c: aff.apply(c),
                    a: a * aff.m[0][0],
                    b: b * aff.m[1][1],
                    phi: 0.0,
                    a0,
                    sweep,
                }];
            }
            let (sp, cp) = phi.sin_cos();
            let eval_e = |th: f64| -> V2 {
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (a * ct, b * st);
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            };
            let deriv_e = |th: f64| -> V2 {
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-a * st, b * ct);
                [cp * lx - sp * ly, sp * lx + cp * ly]
            };
            let max_step = std::f64::consts::PI / 48.0;
            let n = ((sweep.abs() / max_step).ceil() as usize).max(1);
            let dt = sweep / (n as f64);
            let k = (4.0 / 3.0) * (0.25 * dt).tan();
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                let t0 = a0 + (i as f64) * dt;
                let t1 = t0 + dt;
                let p0 = eval_e(t0);
                let p3 = eval_e(t1);
                let d0 = deriv_e(t0);
                let d1 = deriv_e(t1);
                let p1 = [p0[0] + k * d0[0], p0[1] + k * d0[1]];
                let p2 = [p3[0] - k * d1[0], p3[1] - k * d1[1]];
                out.push(DGeom::CubicBezier {
                    p0: aff.apply(p0),
                    p1: aff.apply(p1),
                    p2: aff.apply(p2),
                    p3: aff.apply(p3),
                });
            }
            out
        }
    }
}

fn apply_aff2_to_shape(
    shape: LShape,
    aff: Aff2,
    op_name: &str,
    oblique_before_aniso: bool,
) -> GeomResult<(LShape, Xf2)> {
    if let Some(xf) = aff.is_similarity() {
        return Ok((shape, xf));
    }
    match shape {
        LShape::Rounded { .. } => {
            Err(GeomError(format!("ScaleAniso is unsupported on RoundedRect '{}' when anisotropic", op_name)))
        }
        LShape::Circle { c, r } => {
            if oblique_before_aniso || !aff.is_axis_aligned() {
                return Err(GeomError(format!(
                    "ScaleAniso is unsupported on rotated Circle '{}' when anisotropic",
                    op_name
                )));
            }
            let c2 = aff.apply(c);
            let sx = (aff.m[0][0].abs() + aff.m[0][1].abs()).max(1e-30);
            let sy = (aff.m[1][0].abs() + aff.m[1][1].abs()).max(1e-30);
            Ok((LShape::Ellipse { c: c2, a: r * sx, b: r * sy }, Xf2::ID))
        }
        LShape::Ellipse { c, a, b } => {
            if oblique_before_aniso || !aff.is_axis_aligned() {
                return Err(GeomError(format!(
                    "ScaleAniso is unsupported on rotated Ellipse '{}' when anisotropic",
                    op_name
                )));
            }
            let w1 = [aff.m[0][0] * a, aff.m[1][0] * a];
            let w2 = [aff.m[0][1] * b, aff.m[1][1] * b];
            let (rx, ry) = (norm2(w1).max(norm2([aff.m[0][1] * b, 0.0])), norm2(w2));
            let _ = (rx, ry);
            let ell_mapped = apply_aff2_to_dgeom(&DGeom::Ell { c, a, b, phi: 0.0 }, &aff);
            let [DGeom::Ell { c: cn, a: an, b: bn, phi }] = ell_mapped.as_slice() else { unreachable!() };
            let rot = Xf2::translate(*cn).after(&Xf2::rotate(*phi)).after(&Xf2::translate(mul2(*cn, -1.0)));
            Ok((LShape::Ellipse { c: *cn, a: *an, b: *bn }, rot))
        }
        LShape::Rect { lo, hi } => {
            if aff.is_axis_aligned() && aff.det() > 0.0 {
                let p0 = aff.apply(lo);
                let p1 = aff.apply(hi);
                return Ok((
                    LShape::Rect { lo: [p0[0].min(p1[0]), p0[1].min(p1[1])], hi: [p0[0].max(p1[0]), p0[1].max(p1[1])] },
                    Xf2::ID,
                ));
            }
            let pts = vec![aff.apply(lo), aff.apply([hi[0], lo[1]]), aff.apply(hi), aff.apply([lo[0], hi[1]])];
            let names = ["bottom", "right", "top", "left"].map(String::from).to_vec();
            let (pts_ccw, nm_ccw) = ccw_polygon(&pts, &names);
            Ok((LShape::Poly { pts: pts_ccw, names: nm_ccw }, Xf2::ID))
        }
        LShape::Poly { pts, names } => {
            let tp: Vec<V2> = pts.iter().map(|&p| aff.apply(p)).collect();
            let (pts_ccw, nm_ccw) = ccw_polygon(&tp, &names);
            Ok((LShape::Poly { pts: pts_ccw, names: nm_ccw }, Xf2::ID))
        }
        LShape::Polyline { pts, names } => {
            let tp: Vec<V2> = pts.iter().map(|&p| aff.apply(p)).collect();
            Ok((LShape::Polyline { pts: tp, names }, Xf2::ID))
        }
        LShape::Contour { mut segs } => {
            if aff.det() < 0.0 {
                for s in &mut segs {
                    s.geom = s.geom.reversed();
                }
                segs.reverse();
            }
            let mut out = Vec::with_capacity(segs.len());
            for s in segs {
                let mapped = apply_aff2_to_dgeom(&s.geom, &aff);
                if mapped.len() == 1 {
                    out.push(DSeg { geom: mapped.into_iter().next().unwrap(), role: s.role });
                } else {
                    for (k, g) in mapped.into_iter().enumerate() {
                        out.push(DSeg { geom: g, role: format!("{}_{k}", s.role) });
                    }
                }
            }
            let out = validate_and_orient_contour(out, op_name)?;
            Ok((LShape::Contour { segs: out }, Xf2::ID))
        }
    }
}

fn shape_to_ccw_dsegs(shape: &LShape, xf: &Xf2) -> Vec<DSeg> {
    let mut segs: Vec<DSeg> = shape.local_segs().into_iter().map(|(g, role)| DSeg { geom: g.map(xf), role }).collect();
    if xf.mirrored() {
        for s in &mut segs {
            s.geom = s.geom.reversed();
        }
        segs.reverse();
    }
    segs
}

type ProfileLoops2d = (Vec<(LShape, Xf2)>, Vec<(LShape, Xf2)>);

#[allow(clippy::too_many_arguments)]
fn eval_2d_profile_loops_with_aff(
    list: &FeatureList,
    by_id: &impl Fn(FeatureId) -> Option<usize>,
    env: &Env,
    id: FeatureId,
    aff: Aff2,
    oblique_before_aniso: bool,
    in_2d_sheet: bool,
    external_pins: &[V2],
    perm: [usize; 3],
    depth: usize,
) -> GeomResult<ProfileLoops2d> {
    if depth > 256 {
        return Err(GeomError("2D profile nested more than 256 levels deep".into()));
    }
    let Some(fi) = by_id(id) else {
        return Err(GeomError(format!("unknown feature id {id}")));
    };
    let f = &list.features[fi];
    if f.suppressed {
        return Ok((vec![], vec![]));
    }
    let ev = |e: &crate::expr::Expr, w: &str| env.eval(e, &format!("{w} of feature '{}'", f.name));
    let ev2 = |e: &[crate::expr::Expr; 2], w: &str| Ok([ev(&e[0], w)?, ev(&e[1], w)?]);
    let pos = |w: &str, v: f64| -> GeomResult<f64> {
        if v > 0.0 && v.is_finite() {
            Ok(v)
        } else {
            Err(GeomError(format!("{} '{}' has {w} {v}; it must be positive", f.op.kind(), f.name)))
        }
    };
    match &f.op {
        Op::Rect { min, max } | Op::RoundedRect { min, max, .. } => {
            let (a, b) = (ev2(min, "min corner")?, ev2(max, "max corner")?);
            let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
            let dx = hi[0] - lo[0];
            let dy = hi[1] - lo[1];
            if in_2d_sheet && ((dx == 0.0) ^ (dy == 0.0)) {
                if let Op::RoundedRect { r, .. } = &f.op {
                    let rv = ev(r, "corner radius")?;
                    if rv != 0.0 {
                        return Err(GeomError(format!(
                            "RoundedRect '{}' has corner radius {rv}; zero-width sheet edges cannot be rounded",
                            f.name
                        )));
                    }
                }
                let s = apply_aff2_to_shape(
                    LShape::Polyline { pts: vec![lo, hi], names: vec!["sheet".into()] },
                    aff,
                    &f.name,
                    oblique_before_aniso,
                )?;
                return Ok((vec![s], vec![]));
            }
            pos("width", dx)?;
            pos("height", dy)?;
            let shape = if let Op::RoundedRect { r, .. } = &f.op {
                let rv = ev(r, "corner radius")?;
                if rv < 0.0 || rv > 0.5 * dx.min(dy) {
                    return Err(GeomError(format!(
                        "RoundedRect '{}' has corner radius {rv}; it must lie between 0 and half the smaller side",
                        f.name
                    )));
                }
                if rv == 0.0 {
                    LShape::Rect { lo, hi }
                } else {
                    LShape::Rounded { lo, hi, r: rv }
                }
            } else {
                LShape::Rect { lo, hi }
            };
            let s = apply_aff2_to_shape(shape, aff, &f.name, oblique_before_aniso)?;
            Ok((vec![s], vec![]))
        }
        Op::Circle { center, r } => {
            let (c, rv) = (ev2(center, "centre")?, ev(r, "radius")?);
            pos("radius", rv)?;
            let s = apply_aff2_to_shape(LShape::Circle { c, r: rv }, aff, &f.name, oblique_before_aniso)?;
            Ok((vec![s], vec![]))
        }
        Op::Ellipse { center, radii, angle_deg } => {
            let (c, ab, ang) = (ev2(center, "centre")?, ev2(radii, "radii")?, ev(angle_deg, "angle")?);
            pos("semi-axis", ab[0])?;
            pos("semi-axis", ab[1])?;
            let rem = ang.rem_euclid(90.0);
            let rot_oblique = rem.abs() > 1e-9 && (90.0 - rem).abs() > 1e-9;
            let rot = Aff2::from_xf2(&Xf2::translate(c).after(&Xf2::rotate(ang.to_radians())));
            let total = aff.after(&rot);
            let s = apply_aff2_to_shape(
                LShape::Ellipse { c: [0.0, 0.0], a: ab[0], b: ab[1] },
                total,
                &f.name,
                oblique_before_aniso || (aff.is_similarity().is_none() && rot_oblique),
            )?;
            Ok((vec![s], vec![]))
        }
        Op::Polygon { pts, names } => {
            let min_pts = if in_2d_sheet { 2 } else { 3 };
            if pts.len() < min_pts {
                return Err(GeomError(format!("Polygon '{}' needs at least {min_pts} points", f.name)));
            }
            let p: Vec<V2> = pts.iter().map(|q| ev2(q, "point")).collect::<GeomResult<_>>()?;
            let scale = p.iter().map(|q| q[0].abs().max(q[1].abs())).fold(0.0, f64::max);
            let area_tol = 1e-12 * scale * scale;
            let open_by_names = in_2d_sheet
                && ((p.len() == 2 && names.is_empty()) || (!names.is_empty() && names.len() + 1 == p.len()));
            let open_by_zero_area =
                in_2d_sheet && names.is_empty() && p.len() >= 3 && polygon_area(&p).abs() <= area_tol;
            if open_by_names || open_by_zero_area {
                let nm: Vec<String> =
                    if names.is_empty() { (0..p.len() - 1).map(|i| format!("s{i}")).collect() } else { names.clone() };
                if (0..nm.len()).any(|i| nm[..i].contains(&nm[i])) {
                    return Err(GeomError(format!("Polygon '{}' has repeated edge names", f.name)));
                }
                let s =
                    apply_aff2_to_shape(LShape::Polyline { pts: p, names: nm }, aff, &f.name, oblique_before_aniso)?;
                return Ok((vec![s], vec![]));
            }
            if !names.is_empty() && names.len() != pts.len() {
                return Err(GeomError(format!(
                    "Polygon '{}' has {} points but {} edge names",
                    f.name,
                    pts.len(),
                    names.len()
                )));
            }
            let nm: Vec<String> =
                if names.is_empty() { (0..p.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
            if (0..nm.len()).any(|i| nm[..i].contains(&nm[i])) {
                return Err(GeomError(format!("Polygon '{}' has repeated edge names", f.name)));
            }
            if polygon_area(&p).abs() <= area_tol {
                return Err(GeomError(format!("Polygon '{}' has zero area", f.name)));
            }
            let (pts_ccw, nm_ccw) = ccw_polygon(&p, &nm);
            let s =
                apply_aff2_to_shape(LShape::Poly { pts: pts_ccw, names: nm_ccw }, aff, &f.name, oblique_before_aniso)?;
            Ok((vec![s], vec![]))
        }
        Op::Contour { segs } => {
            let sh = eval_contour_shape(&f.name, segs, env)?;
            let s = apply_aff2_to_shape(sh, aff, &f.name, oblique_before_aniso)?;
            Ok((vec![s], vec![]))
        }
        Op::Polygons { polygons, holes, simplify_tol, min_hole_area, arc_tol } => {
            if polygons.is_empty() {
                return Err(GeomError(format!("Polygons '{}' needs at least one outer polygon", f.name)));
            }
            let tol = ev(simplify_tol, "simplify_tol")?;
            let min_hole = ev(min_hole_area, "min_hole_area")?;
            let atol = ev(arc_tol, "arc_tol")?;
            if atol < 0.0 || !atol.is_finite() {
                return Err(GeomError(format!(
                    "Polygons '{}' has arc_tol ({atol}); it must be non-negative and finite",
                    f.name
                )));
            }
            let mut raw_polys = Vec::with_capacity(polygons.len());
            for ring in polygons {
                raw_polys.push(ring.iter().map(|q| ev2(q, "point")).collect::<GeomResult<Vec<_>>>()?);
            }
            let mut raw_holes = Vec::with_capacity(holes.len());
            for ring in holes {
                raw_holes.push(ring.iter().map(|q| ev2(q, "hole point")).collect::<GeomResult<Vec<_>>>()?);
            }
            let sim_xf = aff.is_similarity().unwrap_or(Xf2::ID);
            let inv_xy = sim_xf.inverse();
            let sc = sim_xf.scale().max(1e-30);
            let ext: Vec<V2> = external_pins.iter().map(|&p| inv_xy.apply(p)).collect();
            let (outers, holes_out): (Vec<LShape>, Vec<LShape>) = if atol / sc > 0.0 {
                let (o, h) = crate::poly_batch::fit_rings_with_pins(
                    &raw_polys,
                    &raw_holes,
                    &ext,
                    tol / sc,
                    min_hole / (sc * sc),
                    atol / sc,
                )?;
                (
                    o.into_iter().map(|segs| LShape::Contour { segs }).collect(),
                    h.into_iter().map(|segs| LShape::Contour { segs }).collect(),
                )
            } else {
                let (o, h) = crate::poly_batch::simplify_rings_with_pins(
                    &raw_polys,
                    &raw_holes,
                    &ext,
                    tol / sc,
                    min_hole / (sc * sc),
                )?;
                let to_p = |p: Vec<V2>| {
                    let nm: Vec<String> = (0..p.len()).map(|i| format!("e{i}")).collect();
                    let (pts_ccw, nm_ccw) = ccw_polygon(&p, &nm);
                    LShape::Poly { pts: pts_ccw, names: nm_ccw }
                };
                (o.into_iter().map(to_p).collect(), h.into_iter().map(to_p).collect())
            };
            let mapped_o = outers
                .into_iter()
                .map(|s| apply_aff2_to_shape(s, aff, &f.name, oblique_before_aniso))
                .collect::<GeomResult<Vec<_>>>()?;
            let mapped_h = holes_out
                .into_iter()
                .map(|s| apply_aff2_to_shape(s, aff, &f.name, oblique_before_aniso))
                .collect::<GeomResult<Vec<_>>>()?;
            Ok((mapped_o, mapped_h))
        }
        Op::Transform { input, steps } => {
            let mut eval_steps = Vec::with_capacity(steps.len());
            let mut last_aniso: Option<usize> = None;
            for (k, s) in steps.iter().enumerate() {
                let (st, aniso) = eval_tstep_aff2(s, env, f, perm)?;
                if aniso {
                    last_aniso = Some(k);
                }
                eval_steps.push(st);
            }
            if let Some(idx) = last_aniso {
                let mut pre = Aff2::ID;
                for st in &eval_steps[..idx] {
                    pre = st.after(&pre);
                }
                let pre_oblique = oblique_before_aniso || !pre.is_axis_aligned();
                let mut pre_and_aniso = Aff2::ID;
                for st in &eval_steps[..=idx] {
                    pre_and_aniso = st.after(&pre_and_aniso);
                }
                let mut post = Aff2::ID;
                for st in &eval_steps[idx + 1..] {
                    post = st.after(&post);
                }
                if let Some(post_xf) = post.is_similarity() {
                    let (outers, holes) = eval_2d_profile_loops_with_aff(
                        list,
                        by_id,
                        env,
                        *input,
                        pre_and_aniso,
                        pre_oblique,
                        in_2d_sheet,
                        external_pins,
                        perm,
                        depth + 1,
                    )?;
                    let map_res = |(sh, lx): (LShape, Xf2)| {
                        let sim_xf = post_xf.after(&lx);
                        let comb = aff.after(&Aff2::from_xf2(&sim_xf));
                        apply_aff2_to_shape(sh, comb, &f.name, oblique_before_aniso)
                    };
                    return Ok((
                        outers.into_iter().map(map_res).collect::<GeomResult<Vec<_>>>()?,
                        holes.into_iter().map(map_res).collect::<GeomResult<Vec<_>>>()?,
                    ));
                }
            }
            let mut total = Aff2::ID;
            for st in eval_steps {
                total = st.after(&total);
            }
            eval_2d_profile_loops_with_aff(
                list,
                by_id,
                env,
                *input,
                aff.after(&total),
                oblique_before_aniso,
                in_2d_sheet,
                external_pins,
                perm,
                depth + 1,
            )
        }
        Op::Fillet2d { target, radius, corners } => {
            let rv = ev(radius, "fillet radius")?;
            let (outers, holes) = eval_2d_profile_loops_with_aff(
                list,
                by_id,
                env,
                *target,
                Aff2::ID,
                false,
                false,
                external_pins,
                perm,
                depth + 1,
            )?;
            if outers.is_empty() {
                return Err(GeomError(format!("Fillet2d '{}' target is empty", f.name)));
            }
            let mut out_res = Vec::with_capacity(outers.len());
            for (sh, xf) in outers {
                if matches!(sh, LShape::Polyline { .. }) {
                    return Err(GeomError(format!("Fillet2d '{}' requires a closed 2D profile", f.name)));
                }
                let segs = shape_to_ccw_dsegs(&sh, &xf);
                let filleted = fillet_dsegs(&segs, rv, corners, &f.name)?;
                out_res.push(apply_aff2_to_shape(
                    LShape::Contour { segs: filleted },
                    aff,
                    &f.name,
                    oblique_before_aniso,
                )?);
            }
            let mut hole_res = Vec::with_capacity(holes.len());
            for (sh, xf) in holes {
                let segs = shape_to_ccw_dsegs(&sh, &xf);
                let filleted = fillet_dsegs(&segs, rv, corners, &f.name)?;
                hole_res.push(apply_aff2_to_shape(
                    LShape::Contour { segs: filleted },
                    aff,
                    &f.name,
                    oblique_before_aniso,
                )?);
            }
            Ok((out_res, hole_res))
        }
        Op::Chamfer2d { target, dist, corners } => {
            let dv = ev(dist, "chamfer distance")?;
            let (outers, holes) = eval_2d_profile_loops_with_aff(
                list,
                by_id,
                env,
                *target,
                Aff2::ID,
                false,
                false,
                external_pins,
                perm,
                depth + 1,
            )?;
            if outers.is_empty() {
                return Err(GeomError(format!("Chamfer2d '{}' target is empty", f.name)));
            }
            let mut out_res = Vec::with_capacity(outers.len());
            for (sh, xf) in outers {
                if matches!(sh, LShape::Polyline { .. }) {
                    return Err(GeomError(format!("Chamfer2d '{}' requires a closed 2D profile", f.name)));
                }
                let segs = shape_to_ccw_dsegs(&sh, &xf);
                let chamfered = chamfer_dsegs(&segs, dv, corners, &f.name)?;
                out_res.push(apply_aff2_to_shape(
                    LShape::Contour { segs: chamfered },
                    aff,
                    &f.name,
                    oblique_before_aniso,
                )?);
            }
            let mut hole_res = Vec::with_capacity(holes.len());
            for (sh, xf) in holes {
                let segs = shape_to_ccw_dsegs(&sh, &xf);
                let chamfered = chamfer_dsegs(&segs, dv, corners, &f.name)?;
                hole_res.push(apply_aff2_to_shape(
                    LShape::Contour { segs: chamfered },
                    aff,
                    &f.name,
                    oblique_before_aniso,
                )?);
            }
            Ok((out_res, hole_res))
        }
        Op::Offset2d { target, delta, join } => {
            let dv = ev(delta, "offset delta")?;
            let (outers, existing_holes) = eval_2d_profile_loops_with_aff(
                list,
                by_id,
                env,
                *target,
                Aff2::ID,
                false,
                false,
                external_pins,
                perm,
                depth + 1,
            )?;
            if outers.is_empty() {
                return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate empty profile", f.name)));
            }
            let mut all_outers = Vec::new();
            let mut all_holes = Vec::new();
            for (sh, xf) in outers {
                if matches!(sh, LShape::Polyline { .. }) {
                    return Err(GeomError(format!("Offset2d '{}' requires a closed 2D profile", f.name)));
                }
                let base_sh = if xf == Xf2::ID { sh } else { LShape::Contour { segs: shape_to_ccw_dsegs(&sh, &xf) } };
                match crate::arrange::eval_offset_2d(&f.name, &base_sh, dv, *join) {
                    Ok((o, h)) => {
                        for s in o {
                            all_outers.push(apply_aff2_to_shape(s, aff, &f.name, oblique_before_aniso)?);
                        }
                        for s in h {
                            all_holes.push(apply_aff2_to_shape(s, aff, &f.name, oblique_before_aniso)?);
                        }
                    }
                    Err(e) => {
                        if all_outers.is_empty() {
                            return Err(e);
                        }
                    }
                }
            }
            for (sh, xf) in existing_holes {
                let base_sh = if xf == Xf2::ID { sh } else { LShape::Contour { segs: shape_to_ccw_dsegs(&sh, &xf) } };
                if let Ok((ho, _)) = crate::arrange::eval_offset_2d(&f.name, &base_sh, -dv, *join) {
                    for s in ho {
                        all_holes.push(apply_aff2_to_shape(s, aff, &f.name, oblique_before_aniso)?);
                    }
                }
            }
            if all_outers.is_empty() {
                return Err(GeomError(format!("Offset2d '{}' collapsed to degenerate empty profile", f.name)));
            }
            Ok((all_outers, all_holes))
        }
        op => Err(GeomError(format!("feature '{}' ({}) is not a 2D profile", f.name, op.kind()))),
    }
}

fn eval_revolve_angles(
    env: &Env,
    f: &Feature,
    angle_deg: &crate::expr::Expr,
    start_deg: &crate::expr::Expr,
) -> GeomResult<(f64, f64)> {
    let angle = env.eval(angle_deg, &format!("revolve angle of feature '{}'", f.name))?;
    let start = env.eval(start_deg, &format!("revolve start angle of feature '{}'", f.name))?;
    if !angle.is_finite() || !start.is_finite() {
        return Err(GeomError(format!("Revolve '{}' angles must be finite numbers", f.name)));
    }
    if angle.abs() <= 1e-12 || angle.abs() > 360.0 + 1e-12 {
        return Err(GeomError(format!("Revolve '{}' angle_deg ({angle}) must satisfy 0 < |angle_deg| <= 360", f.name)));
    }
    let clamped = if angle.abs() > 360.0 { angle.signum() * 360.0 } else { angle };
    Ok((start.to_radians(), clamped.to_radians()))
}

fn is_2d_profile_or_sheet_tree(
    id: FeatureId,
    by_id: &impl Fn(FeatureId) -> Option<usize>,
    list: &FeatureList,
    depth: usize,
) -> bool {
    if depth > 256 {
        return false;
    }
    let Some(fi) = by_id(id) else {
        return false;
    };
    let f = &list.features[fi];
    if f.suppressed {
        return false;
    }
    match &f.op {
        Op::Rect { .. }
        | Op::RoundedRect { .. }
        | Op::Circle { .. }
        | Op::Ellipse { .. }
        | Op::Polygon { .. }
        | Op::Polygons { .. }
        | Op::Contour { .. }
        | Op::Fillet2d { .. }
        | Op::Chamfer2d { .. }
        | Op::Offset2d { .. }
        | Op::Sheet { .. } => true,
        Op::Transform { input, .. } | Op::Pattern { input, .. } => {
            is_2d_profile_or_sheet_tree(*input, by_id, list, depth + 1)
        }
        Op::Union { ids } | Op::Intersect { ids } => {
            !ids.is_empty() && ids.iter().all(|&c| is_2d_profile_or_sheet_tree(c, by_id, list, depth + 1))
        }
        Op::Difference { a, b } => {
            is_2d_profile_or_sheet_tree(*a, by_id, list, depth + 1)
                && b.iter().all(|&c| is_2d_profile_or_sheet_tree(c, by_id, list, depth + 1))
        }
        _ => false,
    }
}

fn collect_consumed_tool_sheets(
    list: &FeatureList,
    by_id: &impl Fn(FeatureId) -> Option<usize>,
) -> BTreeSet<FeatureId> {
    let mut tool_roots: Vec<(FeatureId, usize)> = Vec::new();
    for f in &list.features {
        if f.suppressed {
            continue;
        }
        match &f.op {
            Op::Imprint { tool, .. } | Op::Split { tool, .. } => tool_roots.push((*tool, 0)),
            _ => {}
        }
    }
    let mut seen = BTreeSet::new();
    let mut consumed = BTreeSet::new();
    while let Some((id, depth)) = tool_roots.pop() {
        if depth > 256 || !seen.insert(id) {
            continue;
        }
        let Some(fi) = by_id(id) else {
            continue;
        };
        let f = &list.features[fi];
        if f.suppressed {
            continue;
        }
        if matches!(f.op, Op::Sheet { .. }) {
            consumed.insert(f.id);
        }
        for c in f.op.inputs() {
            tool_roots.push((c, depth + 1));
        }
    }
    consumed
}

fn half_space_poly3(q: V3, n: V3, sgn: f64, big: f64, cut_role: &str) -> Poly3 {
    let ref_a = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit3(cross3(n, ref_a));
    let v = cross3(n, u);
    let corner =
        |x: f64, y: f64, z: f64| add3(add3(q, add3(mul3(u, x * big), mul3(v, y * big))), mul3(n, sgn * z * big));
    let c = |i: usize, j: usize, k: usize| corner([-1.0, 1.0][i], [-1.0, 1.0][j], k as f64);
    let rings = vec![
        (vec![c(0, 0, 0), c(1, 0, 0), c(1, 1, 0), c(0, 1, 0)], cut_role.to_string()),
        (vec![c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], "far0".to_string()),
        (vec![c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], "far1".to_string()),
        (vec![c(0, 1, 0), c(1, 1, 0), c(1, 1, 1), c(0, 1, 1)], "far2".to_string()),
        (vec![c(0, 0, 0), c(0, 1, 0), c(0, 1, 1), c(0, 0, 1)], "far3".to_string()),
        (vec![c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], "far4".to_string()),
    ];
    Poly3::new(rings)
}

fn is_open_wire_2d_tree(
    id: FeatureId,
    by_id: &impl Fn(FeatureId) -> Option<usize>,
    list: &FeatureList,
    env: &Env,
    depth: usize,
) -> bool {
    if depth > 256 {
        return false;
    }
    let Some(fi) = by_id(id) else {
        return false;
    };
    let f = &list.features[fi];
    if f.suppressed {
        return false;
    }
    match &f.op {
        Op::Polygon { pts, names } => {
            let p: Vec<V2> = match pts.iter().map(|q| env.eval2(q, "")).collect::<GeomResult<_>>() {
                Ok(v) => v,
                Err(_) => return false,
            };
            let scale = p.iter().map(|q| q[0].abs().max(q[1].abs())).fold(0.0, f64::max);
            let area_tol = 1e-12 * scale * scale;
            ((p.len() == 2 && names.is_empty()) || (!names.is_empty() && names.len() + 1 == p.len()))
                || (names.is_empty() && p.len() >= 3 && polygon_area(&p).abs() <= area_tol)
        }
        Op::Rect { min, max } => {
            if let (Ok(a), Ok(b)) = (env.eval2(min, ""), env.eval2(max, "")) {
                let dx = (a[0] - b[0]).abs();
                let dy = (a[1] - b[1]).abs();
                (dx == 0.0) ^ (dy == 0.0)
            } else {
                false
            }
        }
        Op::Transform { input, .. } | Op::Pattern { input, .. } => {
            is_open_wire_2d_tree(*input, by_id, list, env, depth + 1)
        }
        Op::Union { ids } => {
            !ids.is_empty() && ids.iter().all(|&c| is_open_wire_2d_tree(c, by_id, list, env, depth + 1))
        }
        _ => false,
    }
}

type MemoKey = (FeatureId, [u64; 8], String, u64, u64, u8);
type PinInstanceKey = (FeatureId, [u64; 8], String);

struct Builder<'a> {
    perm: [usize; 3],
    list: &'a FeatureList,
    env: &'a Env,
    cache: &'a mut Cache,
    prims: Vec<Arc<Prim>>,
    memo: HashMap<MemoKey, usize>,
    index: HashMap<FeatureId, usize>,
    depth: usize,
    /// z interval and naming style while instantiating the profile of an `Extrude`
    extrude: Option<(f64, f64)>,
    /// z coordinate while instantiating the 2D profile/boolean input of a `Sheet`
    sheet_z: Option<f64>,
    /// transformed 2D profile-frame corners per instance `(feature_id, xf.key(), suffix)`, used to pin shared vertices across sibling instances
    polygon_pins: Vec<(PinInstanceKey, Vec<V2>)>,
    imprints: Vec<ImprintX>,
}

const MAX_INSTANCES: f64 = 100_000.0;

fn collapse_nodes(nodes: Vec<Node>) -> Node {
    let mut non_empty: Vec<Node> = nodes.into_iter().filter(|n| *n != Node::Empty).collect();
    match non_empty.len() {
        0 => Node::Empty,
        1 => non_empty.remove(0),
        _ => Node::Union(non_empty),
    }
}

impl Builder<'_> {
    fn ev(&self, e: &crate::expr::Expr, feat: &Feature, what: &str) -> GeomResult<f64> {
        self.env.eval(e, &format!("{what} of feature '{}'", feat.name))
    }
    fn ev2(&self, e: &[crate::expr::Expr; 2], f: &Feature, what: &str) -> GeomResult<V2> {
        Ok([self.ev(&e[0], f, what)?, self.ev(&e[1], f, what)?])
    }
    fn ev3(&self, e: &[crate::expr::Expr; 3], f: &Feature, what: &str) -> GeomResult<V3> {
        let w = [self.ev(&e[0], f, what)?, self.ev(&e[1], f, what)?, self.ev(&e[2], f, what)?];
        Ok([w[self.perm[0]], w[self.perm[1]], w[self.perm[2]]])
    }
    fn dim(&self) -> u8 {
        self.list.dim
    }

    fn step_xf(&self, s: &TStep, f: &Feature) -> GeomResult<Xf3> {
        let three = self.dim() == 3 && self.sheet_z.is_none();
        let xy = |x: Xf2| Xf3 { xy: x, zs: 1.0, zt: 0.0 };
        Ok(match s {
            TStep::Translate(v) => {
                let v = self.ev3(v, f, "translation")?;
                if v[2] != 0.0 && !three {
                    return Err(GeomError(format!(
                        "Transform '{}' moves a 2D profile along y, which is out of the x-z cross-section",
                        f.name
                    )));
                }
                Xf3 { xy: Xf2::translate([v[0], v[1]]), zs: 1.0, zt: v[2] }
            }
            TStep::Rotate { axis, deg, about } => {
                if axis.index() != self.perm[2] {
                    return Err(GeomError(format!(
                        "Transform '{}' rotates about the {} axis; prismatic solids can only turn about their sweep axis (a rotation about another axis makes the model polyhedral, which cannot contain curved solids)",
                        f.name,
                        axis.name()
                    )));
                }
                // right-handed about the named world axis; the internal (u, v) turn is counter-clockwise
                let sgn = axis_handedness(self.perm[2]);
                let (a, c) =
                    (sgn * self.ev(deg, f, "rotation angle")?.to_radians(), self.ev3(about, f, "rotation centre")?);
                let c = [c[0], c[1]];
                xy(Xf2::translate(c).after(&Xf2::rotate(a)).after(&Xf2::translate(mul2(c, -1.0))))
            }
            TStep::Mirror { axis, at } => {
                let at = self.ev(at, f, "mirror position")?;
                let k = self.perm.iter().position(|&w| w == axis.index()).unwrap_or(2);
                match k {
                    2 if three => Xf3 { xy: Xf2::ID, zs: -1.0, zt: 2.0 * at },
                    2 => {
                        let msg = format!("Transform '{}' mirrors a 2D profile across a y plane, which is out of the x-z cross-section", f.name);
                        return Err(GeomError(msg));
                    }
                    k => xy(Xf2::mirror(k, at)),
                }
            }
            TStep::Scale { factor, about } => {
                let (s, c) = (self.ev(factor, f, "scale factor")?, self.ev3(about, f, "scale centre")?);
                if s <= 0.0 {
                    return Err(GeomError(format!("Transform '{}' has scale factor {s}; it must be positive", f.name)));
                }
                let cxy = [c[0], c[1]];
                Xf3 {
                    xy: Xf2::translate(cxy).after(&Xf2::scaling(s)).after(&Xf2::translate(mul2(cxy, -1.0))),
                    zs: s,
                    zt: c[2] * (1.0 - s),
                }
            }
            TStep::ScaleAniso { factors, about } => {
                let (aff, is_aniso) = eval_tstep_aff3(s, self.env, f)?;
                let _ = aff;
                let _ = is_aniso;
                let fv = [
                    self.ev(&factors[0], f, "scale factor x")?,
                    self.ev(&factors[1], f, "scale factor y")?,
                    self.ev(&factors[2], f, "scale factor z")?,
                ];
                let cw = self.ev3(about, f, "scale centre")?;
                let cxy = [cw[0], cw[1]];
                let s = fv[self.perm[0]];
                Xf3 {
                    xy: Xf2::translate(cxy).after(&Xf2::scaling(s)).after(&Xf2::translate(mul2(cxy, -1.0))),
                    zs: fv[self.perm[2]],
                    zt: cw[2] * (1.0 - fv[self.perm[2]]),
                }
            }
        })
    }

    fn emit_2d_loops(
        &mut self,
        f: &Feature,
        outers: Vec<(LShape, Xf2)>,
        holes: Vec<(LShape, Xf2)>,
        xf: Xf3,
        suffix: &str,
    ) -> GeomResult<Node> {
        let n_out = outers.len();
        let n_holes = holes.len();
        let mut outer_nodes = Vec::with_capacity(n_out);
        for (pi, (shape, lxf)) in outers.into_iter().enumerate() {
            let sfx = if n_out == 1 && n_holes == 0 { suffix.to_string() } else { format!("{suffix}[{pi}]") };
            outer_nodes.push(self.profile(f, shape, Xf3 { xy: xf.xy.after(&lxf), ..xf }, &sfx)?);
        }
        let mut hole_nodes = Vec::with_capacity(n_holes);
        for (hi, (shape, lxf)) in holes.into_iter().enumerate() {
            let sfx = format!("{suffix}[h{hi}]");
            hole_nodes.push(self.profile(f, shape, Xf3 { xy: xf.xy.after(&lxf), ..xf }, &sfx)?);
        }
        let outer = if outer_nodes.is_empty() {
            Node::Empty
        } else if outer_nodes.len() == 1 {
            outer_nodes.remove(0)
        } else {
            Node::Union(outer_nodes)
        };
        if hole_nodes.is_empty() || outer == Node::Empty {
            Ok(outer)
        } else {
            Ok(Node::Diff(Box::new(outer), hole_nodes))
        }
    }

    fn inst_aniso3(
        &mut self,
        id: FeatureId,
        aff3: Aff3,
        pre_oblique: bool,
        post_xf: Xf3,
        suffix: &str,
    ) -> GeomResult<Node> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return Ok(Node::Empty);
        }
        self.depth += 1;
        if self.depth > 256 {
            return Err(GeomError(format!("feature '{}' is nested more than 256 levels deep", f.name)));
        }
        let res = (|| -> GeomResult<Node> {
            let pos = |what: &str, v: f64| -> GeomResult<f64> {
                if v > 0.0 && v.is_finite() {
                    Ok(v)
                } else {
                    Err(GeomError(format!("{} '{}' has {what} {v}; it must be positive", f.op.kind(), f.name)))
                }
            };
            let to_perm_aff2 = |m: &Aff3| -> Option<(Aff2, f64, f64)> {
                let [u, v, w] = self.perm;
                let tol = 1e-12 * m.m.iter().flatten().fold(0.0_f64, |a, &x| a.max(x.abs())).max(1e-30);
                if m.m[u][w].abs() > tol || m.m[v][w].abs() > tol || m.m[w][u].abs() > tol || m.m[w][v].abs() > tol {
                    return None;
                }
                let aff2 = Aff2 { m: [[m.m[u][u], m.m[u][v]], [m.m[v][u], m.m[v][v]]], t: [m.t[u], m.t[v]] };
                Some((aff2, m.m[w][w], m.t[w]))
            };
            match &f.op {
                Op::Box { min, max } => {
                    let (a, b) = (self.ev3(min, f, "min corner")?, self.ev3(max, f, "max corner")?);
                    let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                    pos("x extent", hi[0] - lo[0])?;
                    pos("y extent", hi[1] - lo[1])?;
                    pos("z extent", (a[2] - b[2]).abs())?;
                    let Some((aff2, zw_s, zw_t)) = to_perm_aff2(&aff3) else {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on tilted Box '{}' in LayerStack",
                            f.name
                        )));
                    };
                    let (shape, lxf) = apply_aff2_to_shape(LShape::Rect { lo, hi }, aff2, &f.name, pre_oblique)?;
                    let z0 = zw_s * a[2].min(b[2]) + zw_t;
                    let z1 = zw_s * a[2].max(b[2]) + zw_t;
                    let style = if matches!(shape, LShape::Rect { .. }) { Style::Box } else { Style::Extrude };
                    self.leaf(
                        f,
                        shape,
                        Xf3 { xy: post_xf.xy.after(&lxf), ..post_xf },
                        suffix,
                        style,
                        (z0.min(z1), z0.max(z1)),
                    )
                }
                Op::Cylinder { base, r, h, .. } => {
                    if pre_oblique || !is_axis_aligned_mat3(&aff3.m) {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on rotated Cylinder '{}' when anisotropic",
                            f.name
                        )));
                    }
                    let (c, rv, hv) = (self.ev3(base, f, "base")?, self.ev(r, f, "radius")?, self.ev(h, f, "height")?);
                    pos("radius", rv)?;
                    pos("height", hv.abs())?;
                    let Some((aff2, zw_s, zw_t)) = to_perm_aff2(&aff3) else {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on rotated Cylinder '{}' when anisotropic",
                            f.name
                        )));
                    };
                    let (shape, lxf) =
                        apply_aff2_to_shape(LShape::Circle { c: [c[0], c[1]], r: rv }, aff2, &f.name, false)?;
                    let z0 = zw_s * c[2].min(c[2] + hv) + zw_t;
                    let z1 = zw_s * c[2].max(c[2] + hv) + zw_t;
                    self.leaf(
                        f,
                        shape,
                        Xf3 { xy: post_xf.xy.after(&lxf), ..post_xf },
                        suffix,
                        Style::Cylinder,
                        (z0.min(z1), z0.max(z1)),
                    )
                }
                Op::Extrude { profile, from: z0, to: z1, taper_deg, .. } => {
                    if taper_deg.is_some() {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on tapered Extrude '{}' when anisotropic",
                            f.name
                        )));
                    }
                    let (a, b) = (self.ev(z0, f, "z0")?, self.ev(z1, f, "z1")?);
                    pos("height", (b - a).abs())?;
                    let Some((aff2, zw_s, zw_t)) = to_perm_aff2(&aff3) else {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on tilted Extrude '{}' when anisotropic",
                            f.name
                        )));
                    };
                    let za = zw_s * a.min(b) + zw_t;
                    let zb = zw_s * a.max(b) + zw_t;
                    let (outers, holes) = eval_2d_profile_loops_with_aff(
                        self.list,
                        &|cid| self.index.get(&cid).copied(),
                        self.env,
                        *profile,
                        aff2,
                        pre_oblique,
                        false,
                        &[],
                        self.perm,
                        0,
                    )?;
                    let saved = self.extrude.replace((za.min(zb), za.max(zb)));
                    let r = self.emit_2d_loops(f, outers, holes, post_xf, suffix);
                    self.extrude = saved;
                    r
                }
                Op::Transform { input, steps } => {
                    let mut sub = Aff3::ID;
                    let mut local_oblique = pre_oblique;
                    for s in steps {
                        let (st, aniso) = eval_tstep_aff3(s, self.env, f)?;
                        if !is_axis_aligned_mat3(&st.m) && !aniso {
                            local_oblique = true;
                        }
                        sub = st.after(&sub);
                    }
                    self.inst_aniso3(*input, aff3.after(&sub), local_oblique, post_xf, suffix)
                }
                Op::Sphere { .. }
                | Op::Cone { .. }
                | Op::Torus { .. }
                | Op::Revolve { .. }
                | Op::Sweep { .. }
                | Op::Loft { .. } => Err(GeomError(format!(
                    "ScaleAniso is unsupported on {} '{}' when anisotropic",
                    f.op.kind(),
                    f.name
                ))),
                Op::Union { ids } => {
                    let v = ids
                        .iter()
                        .map(|cid| self.inst_aniso3(*cid, aff3, pre_oblique, post_xf, suffix))
                        .collect::<GeomResult<Vec<_>>>()?;
                    Ok(Node::Union(v.into_iter().filter(|n| *n != Node::Empty).collect()))
                }
                Op::Intersect { ids } => {
                    let v: Vec<Node> = ids
                        .iter()
                        .map(|cid| self.inst_aniso3(*cid, aff3, pre_oblique, post_xf, suffix))
                        .collect::<GeomResult<Vec<_>>>()?
                        .into_iter()
                        .filter(|n| *n != Node::Empty)
                        .collect();
                    Ok(if v.is_empty() { Node::Empty } else { Node::Inter(v) })
                }
                Op::Difference { a, b } => {
                    let na = self.inst_aniso3(*a, aff3, pre_oblique, post_xf, suffix)?;
                    if na == Node::Empty {
                        return Ok(na);
                    }
                    let nb = b
                        .iter()
                        .map(|cid| self.inst_aniso3(*cid, aff3, pre_oblique, post_xf, suffix))
                        .collect::<GeomResult<Vec<_>>>()?;
                    Ok(Node::Diff(Box::new(na), nb.into_iter().filter(|n| *n != Node::Empty).collect()))
                }
                Op::Imprint { target, .. } => self.inst_aniso3(*target, aff3, pre_oblique, post_xf, suffix),
                _ => {
                    // Fallback: try evaluating as 2D profile (e.g., if `ScaleAniso` hits an un-extruded 2D profile).
                    let Some((aff2, _, _)) = to_perm_aff2(&aff3) else {
                        return Err(GeomError(format!("ScaleAniso is unsupported on {} '{}'", f.op.kind(), f.name)));
                    };
                    let (outers, holes) = eval_2d_profile_loops_with_aff(
                        self.list,
                        &|cid| self.index.get(&cid).copied(),
                        self.env,
                        id,
                        aff2,
                        pre_oblique,
                        self.dim() == 2 && self.sheet_z.is_some(),
                        &[],
                        self.perm,
                        0,
                    )?;
                    self.emit_2d_loops(f, outers, holes, post_xf, suffix)
                }
            }
        })();
        self.depth -= 1;
        res
    }

    fn leaf(
        &mut self,
        f: &Feature,
        shape: LShape,
        xf: Xf3,
        suffix: &str,
        style: Style,
        zl: (f64, f64),
    ) -> GeomResult<Node> {
        let z = if self.sheet_z.is_some() {
            zl
        } else if self.dim() == 3 {
            xf.interval(zl)
        } else {
            (0.0, 0.0)
        };
        let z0_bits = if z.0 == 0.0 { 0 } else { z.0.to_bits() };
        let z1_bits = if z.1 == 0.0 { 0 } else { z.1.to_bits() };
        let key = (f.id, xf.key(), suffix.to_string(), z0_bits, z1_bits, style as u8);
        if let Some(&i) = self.memo.get(&key) {
            return Ok(Node::Prim(i));
        }
        let name = format!("{}{}", f.name, suffix);
        let prim = Prim::new_styled(f.id, name, shape, xf.xy, false, style, z, self.perm[2])?;
        let prim = match self.cache.prims.get(&prim.key) {
            Some(p) => {
                self.cache.stats.prims_cached += 1;
                p.clone()
            }
            None => {
                self.cache.stats.prims_built += 1;
                let p = Arc::new(prim);
                self.cache.prims.insert(p.key, p.clone());
                p
            }
        };
        self.prims.push(prim);
        self.memo.insert(key, self.prims.len() - 1);
        Ok(Node::Prim(self.prims.len() - 1))
    }

    /// The counter-clockwise polygon of a `Rect` or `Polygon` profile and its edge roles (for `Revolve`).
    fn profile_raw(&self, id: FeatureId) -> GeomResult<(Vec<V2>, Vec<String>)> {
        let Some(&fi) = self.index.get(&id) else { return Err(GeomError(format!("unknown feature id {id}"))) };
        let f = &self.list.features[fi];
        match &f.op {
            Op::Rect { min, max } => {
                let (a, b) = (self.ev2(min, f, "min corner")?, self.ev2(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                if hi[0] <= lo[0] || hi[1] <= lo[1] {
                    return Err(GeomError(format!("Rect '{}' has zero or negative width or height", f.name)));
                }
                Ok((
                    vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]],
                    ["bottom", "right", "top", "left"].map(String::from).to_vec(),
                ))
            }
            Op::Polygon { pts, names } => {
                let p: Vec<V2> = pts.iter().map(|q| self.ev2(q, f, "point")).collect::<GeomResult<_>>()?;
                let nm: Vec<String> =
                    if names.is_empty() { (0..p.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
                if p.len() < 3 || nm.len() != p.len() || polygon_area(&p).abs() <= 1e-300 {
                    return Err(GeomError(format!(
                        "Polygon '{}' needs 3 or more points, one name per edge, and an area",
                        f.name
                    )));
                }
                Ok(ccw_polygon(&p, &nm))
            }
            op => Err(GeomError(format!(
                "{} '{}' cannot be revolved: only Rect and Polygon profiles can",
                op.kind(),
                f.name
            ))),
        }
    }

    fn inst(&mut self, id: FeatureId, xf: Xf3, suffix: &str) -> GeomResult<Node> {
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

    /// A 2D profile leaf: plain in a 2D model or inside a `Sheet`, extruded (with a z interval) inside an `Extrude`.
    fn profile(&mut self, f: &Feature, shape: LShape, xf: Xf3, suffix: &str) -> GeomResult<Node> {
        match (self.dim(), self.extrude, self.sheet_z) {
            (2, _, _) => self.leaf(f, shape, xf, suffix, Style::Plain, (0.0, 0.0)),
            (_, Some(z), _) => self.leaf(f, shape, xf, suffix, Style::Extrude, z),
            (_, None, Some(z0)) => self.leaf(f, shape, xf, suffix, Style::Plain, (z0, z0)),
            _ => Err(GeomError(format!(
                "{} '{}' is a 2D profile: in a 3D model it must be the input of an Extrude or Sheet",
                f.op.kind(),
                f.name
            ))),
        }
    }

    fn inst_op(&mut self, f: &Feature, xf: Xf3, suffix: &str) -> GeomResult<Node> {
        let pos = |what: &str, v: f64| -> GeomResult<f64> {
            if v > 0.0 {
                Ok(v)
            } else {
                Err(GeomError(format!("{} '{}' has {what} {v}; it must be positive", f.op.kind(), f.name)))
            }
        };
        let solid_only = |this: &Self| -> GeomResult<()> {
            if this.sheet_z.is_some() {
                Err(GeomError(format!(
                    "{} '{}' is a 3D solid; a Sheet requires a 2D profile or 2D boolean",
                    f.op.kind(),
                    f.name
                )))
            } else if this.dim() == 3 {
                Ok(())
            } else {
                Err(GeomError(format!("{} '{}' is a 3D solid; this is a 2D model", f.op.kind(), f.name)))
            }
        };
        let in_2d_sheet = self.dim() == 2 && self.sheet_z.is_some();
        match &f.op {
            Op::Rect { min, max } | Op::RoundedRect { min, max, .. } => {
                let (a, b) = (self.ev2(min, f, "min corner")?, self.ev2(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                let dx = hi[0] - lo[0];
                let dy = hi[1] - lo[1];
                if in_2d_sheet && ((dx == 0.0) ^ (dy == 0.0)) {
                    if let Op::RoundedRect { r, .. } = &f.op {
                        let r = self.ev(r, f, "corner radius")?;
                        if r != 0.0 {
                            return Err(GeomError(format!(
                                "RoundedRect '{}' has corner radius {r}; zero-width sheet edges cannot be rounded",
                                f.name
                            )));
                        }
                    }
                    return self.profile(
                        f,
                        LShape::Polyline { pts: vec![lo, hi], names: vec!["sheet".to_string()] },
                        xf,
                        suffix,
                    );
                }
                pos("width", dx)?;
                pos("height", dy)?;
                let shape = if let Op::RoundedRect { r, .. } = &f.op {
                    let r = self.ev(r, f, "corner radius")?;
                    if r < 0.0 || r > 0.5 * (hi[0] - lo[0]).min(hi[1] - lo[1]) {
                        return Err(GeomError(format!(
                            "RoundedRect '{}' has corner radius {r}; it must lie between 0 and half the smaller side",
                            f.name
                        )));
                    }
                    if r == 0.0 {
                        LShape::Rect { lo, hi }
                    } else {
                        LShape::Rounded { lo, hi, r }
                    }
                } else {
                    LShape::Rect { lo, hi }
                };
                self.profile(f, shape, xf, suffix)
            }
            Op::Circle { center, r } => {
                let (c, r) = (self.ev2(center, f, "centre")?, self.ev(r, f, "radius")?);
                pos("radius", r)?;
                self.profile(f, LShape::Circle { c, r }, xf, suffix)
            }
            Op::Ellipse { center, radii, angle_deg } => {
                let (c, ab, ang) =
                    (self.ev2(center, f, "centre")?, self.ev2(radii, f, "radii")?, self.ev(angle_deg, f, "angle")?);
                pos("semi-axis", ab[0])?;
                pos("semi-axis", ab[1])?;
                let rot = Xf2::translate(c).after(&Xf2::rotate(ang.to_radians()));
                self.profile(
                    f,
                    LShape::Ellipse { c: [0.0, 0.0], a: ab[0], b: ab[1] },
                    Xf3 { xy: xf.xy.after(&rot), ..xf },
                    suffix,
                )
            }
            Op::Polygon { pts, names } => {
                let min_pts = if in_2d_sheet { 2 } else { 3 };
                if pts.len() < min_pts {
                    return Err(GeomError(format!("Polygon '{}' needs at least {min_pts} points", f.name)));
                }
                let p: Vec<V2> = pts.iter().map(|q| self.ev2(q, f, "point")).collect::<GeomResult<_>>()?;
                let scale = p.iter().map(|q| q[0].abs().max(q[1].abs())).fold(0.0, f64::max);
                let area_tol = 1e-12 * scale * scale;
                let open_by_names = in_2d_sheet
                    && ((p.len() == 2 && names.is_empty()) || (!names.is_empty() && names.len() + 1 == p.len()));
                let open_by_zero_area =
                    in_2d_sheet && names.is_empty() && p.len() >= 3 && polygon_area(&p).abs() <= area_tol;
                if open_by_names || open_by_zero_area {
                    validate_polygon_segments(&f.name, &p, false)?;
                    let nm: Vec<String> = if names.is_empty() {
                        (0..p.len() - 1).map(|i| format!("s{i}")).collect()
                    } else {
                        names.clone()
                    };
                    if (0..nm.len()).any(|i| nm[..i].contains(&nm[i])) {
                        return Err(GeomError(format!("Polygon '{}' has repeated edge names", f.name)));
                    }
                    return self.profile(f, LShape::Polyline { pts: p, names: nm }, xf, suffix);
                }
                if !names.is_empty() && names.len() != pts.len() {
                    return Err(GeomError(format!(
                        "Polygon '{}' has {} points but {} edge names",
                        f.name,
                        pts.len(),
                        names.len()
                    )));
                }
                let nm: Vec<String> =
                    if names.is_empty() { (0..p.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
                if (0..nm.len()).any(|i| nm[..i].contains(&nm[i])) {
                    return Err(GeomError(format!("Polygon '{}' has repeated edge names", f.name)));
                }
                validate_polygon_segments(&f.name, &p, true)?;
                if polygon_area(&p).abs() <= area_tol {
                    return Err(GeomError(format!("Polygon '{}' has zero area", f.name)));
                }
                let (pts, names) = ccw_polygon(&p, &nm);
                self.profile(f, LShape::Poly { pts, names }, xf, suffix)
            }
            Op::Contour { segs } => {
                let shape = eval_contour_shape(&f.name, segs, self.env)?;
                self.profile(f, shape, xf, suffix)
            }
            Op::Fillet2d { .. } | Op::Chamfer2d { .. } | Op::Offset2d { .. } => {
                if self.dim() == 3 && self.extrude.is_none() && self.sheet_z.is_none() {
                    return Err(GeomError(format!(
                        "{} '{}' is a 2D profile: in a 3D model it must be the input of an Extrude or Sheet",
                        f.op.kind(),
                        f.name
                    )));
                }
                let (outers, holes) = eval_2d_profile_loops_with_aff(
                    self.list,
                    &|cid| self.index.get(&cid).copied(),
                    self.env,
                    f.id,
                    Aff2::ID,
                    false,
                    in_2d_sheet,
                    &[],
                    self.perm,
                    0,
                )?;
                self.emit_2d_loops(f, outers, holes, xf, suffix)
            }
            Op::Polygons { polygons, holes, simplify_tol, min_hole_area, arc_tol } => {
                if polygons.is_empty() {
                    return Err(GeomError(format!("Polygons '{}' needs at least one outer polygon", f.name)));
                }
                let tol = self.ev(simplify_tol, f, "simplify_tol")?;
                let min_hole = self.ev(min_hole_area, f, "min_hole_area")?;
                let atol = self.ev(arc_tol, f, "arc_tol")?;
                if atol < 0.0 || !atol.is_finite() {
                    return Err(GeomError(format!(
                        "Polygons '{}' has arc_tol ({atol}); it must be non-negative and finite",
                        f.name
                    )));
                }
                let mut raw_polys = Vec::with_capacity(polygons.len());
                for ring in polygons {
                    let pts: Vec<V2> = ring.iter().map(|q| self.ev2(q, f, "point")).collect::<GeomResult<_>>()?;
                    raw_polys.push(pts);
                }
                let mut raw_holes = Vec::with_capacity(holes.len());
                for ring in holes {
                    let pts: Vec<V2> = ring.iter().map(|q| self.ev2(q, f, "hole point")).collect::<GeomResult<_>>()?;
                    raw_holes.push(pts);
                }
                let my_key: PinInstanceKey = (f.id, xf.key(), suffix.to_string());
                let inv_xy = xf.xy.inverse();
                let scale = xf.xy.scale().max(1e-30);
                let local_tol = tol / scale;
                let local_min_hole = min_hole / (scale * scale);
                let local_atol = atol / scale;
                let external_pins: Vec<V2> = self
                    .polygon_pins
                    .iter()
                    .filter(|(k, _)| *k != my_key)
                    .flat_map(|(_, pts)| pts.iter().map(|&p| inv_xy.apply(p)))
                    .collect();
                if local_atol > 0.0 {
                    let (outers, surviving_holes) = crate::poly_batch::fit_rings_with_pins(
                        &raw_polys,
                        &raw_holes,
                        &external_pins,
                        local_tol,
                        local_min_hole,
                        local_atol,
                    )?;
                    let n_out = outers.len();
                    let n_holes = surviving_holes.len();
                    let mut outer_nodes = Vec::with_capacity(n_out);
                    for (pi, segs) in outers.into_iter().enumerate() {
                        let sfx =
                            if n_out == 1 && n_holes == 0 { suffix.to_string() } else { format!("{suffix}[{pi}]") };
                        outer_nodes.push(self.profile(f, LShape::Contour { segs }, xf, &sfx)?);
                    }
                    let mut hole_nodes = Vec::with_capacity(n_holes);
                    for (hi, segs) in surviving_holes.into_iter().enumerate() {
                        let sfx = format!("{suffix}[h{hi}]");
                        hole_nodes.push(self.profile(f, LShape::Contour { segs }, xf, &sfx)?);
                    }
                    let outer = if outer_nodes.len() == 1 { outer_nodes.remove(0) } else { Node::Union(outer_nodes) };
                    if hole_nodes.is_empty() {
                        Ok(outer)
                    } else {
                        Ok(Node::Diff(Box::new(outer), hole_nodes))
                    }
                } else {
                    let (outers, surviving_holes) = crate::poly_batch::simplify_rings_with_pins(
                        &raw_polys,
                        &raw_holes,
                        &external_pins,
                        local_tol,
                        local_min_hole,
                    )?;
                    let mut outer_nodes = Vec::with_capacity(outers.len());
                    for (pi, p) in outers.iter().enumerate() {
                        let nm: Vec<String> = (0..p.len()).map(|i| format!("e{i}")).collect();
                        let (pts, names) = ccw_polygon(p, &nm);
                        let sfx = if outers.len() == 1 && surviving_holes.is_empty() {
                            suffix.to_string()
                        } else {
                            format!("{suffix}[{pi}]")
                        };
                        outer_nodes.push(self.profile(f, LShape::Poly { pts, names }, xf, &sfx)?);
                    }
                    let mut hole_nodes = Vec::with_capacity(surviving_holes.len());
                    for (hi, h) in surviving_holes.iter().enumerate() {
                        let nm: Vec<String> = (0..h.len()).map(|i| format!("e{i}")).collect();
                        let (pts, names) = ccw_polygon(h, &nm);
                        let sfx = format!("{suffix}[h{hi}]");
                        hole_nodes.push(self.profile(f, LShape::Poly { pts, names }, xf, &sfx)?);
                    }
                    let outer = if outer_nodes.len() == 1 { outer_nodes.remove(0) } else { Node::Union(outer_nodes) };
                    if hole_nodes.is_empty() {
                        Ok(outer)
                    } else {
                        Ok(Node::Diff(Box::new(outer), hole_nodes))
                    }
                }
            }
            Op::Box { min, max } => {
                solid_only(self)?;
                let (a, b) = (self.ev3(min, f, "min corner")?, self.ev3(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                pos("x extent", hi[0] - lo[0])?;
                pos("y extent", hi[1] - lo[1])?;
                pos("z extent", (a[2] - b[2]).abs())?;
                self.leaf(f, LShape::Rect { lo, hi }, xf, suffix, Style::Box, (a[2].min(b[2]), a[2].max(b[2])))
            }
            Op::Cylinder { base, r, h, .. } => {
                solid_only(self)?;
                let (c, r, h) = (self.ev3(base, f, "base")?, self.ev(r, f, "radius")?, self.ev(h, f, "height")?);
                pos("radius", r)?;
                pos("height", h.abs())?;
                self.leaf(
                    f,
                    LShape::Circle { c: [c[0], c[1]], r },
                    xf,
                    suffix,
                    Style::Cylinder,
                    (c[2].min(c[2] + h), c[2].max(c[2] + h)),
                )
            }
            Op::Sphere { center, r } | Op::Torus { center, major: r, .. } => {
                solid_only(self)?;
                if let Op::Torus { axis, .. } = &f.op {
                    if axis.index() != self.perm[2] {
                        return Err(GeomError(format!(
                            "Torus '{}' runs along {} while the model sweep axis is {}: curved solids in one model must share a sweep axis",
                            f.name,
                            axis.name(),
                            ["x", "y", "z"][self.perm[2]]
                        )));
                    }
                }
                let c = self.ev3(center, f, "centre")?;
                let k = xf.xy.scale();
                let c_xy = xf.xy.apply([c[0], c[1]]);
                let c = [c_xy[0], c_xy[1], xf.zs * c[2] + xf.zt];
                let a = self.ev(r, f, if matches!(f.op, Op::Sphere { .. }) { "radius" } else { "major radius" })?;
                pos("radius", a)?;
                let body = if let Op::Torus { minor, .. } = &f.op {
                    let m = self.ev(minor, f, "minor radius")?;
                    pos("minor radius", m)?;
                    if m >= a {
                        return Err(GeomError(format!(
                            "Torus '{}' has minor radius {m} not smaller than its major radius {a}",
                            f.name
                        )));
                    }
                    Body::Torus { c, big: a * k, small: m * k }
                } else {
                    Body::Sphere { c, r: a * k }
                };
                let key = (f.id, xf.key(), suffix.to_string(), 0, 0, 100);
                if let Some(&i) = self.memo.get(&key) {
                    return Ok(Node::Prim(i));
                }
                self.prims.push(Arc::new(Prim::new_body(f.id, format!("{}{}", f.name, suffix), body)));
                self.memo.insert(key, self.prims.len() - 1);
                Ok(Node::Prim(self.prims.len() - 1))
            }
            Op::Revolve { profile, center, angle_deg, start_deg, .. } => {
                solid_only(self)?;
                let (_start_rad, sweep_rad) = eval_revolve_angles(self.env, f, angle_deg, start_deg)?;
                if sweep_rad.abs() < TAU - 1e-10 {
                    return Err(GeomError(format!(
                        "partial Revolve '{}' requires the 3D B-rep pipeline (unsupported in LayerStack)",
                        f.name
                    )));
                }
                let c = self.ev3(center, f, "centre")?;
                let (pts, roles) = self.profile_raw(*profile)?;
                if pts.iter().any(|p| p[0] < 0.0) {
                    return Err(GeomError(format!(
                        "Revolve '{}': the profile crosses the axis (a point has negative radius); keep the profile at x >= 0",
                        f.name
                    )));
                }
                let n = pts.len();
                for i in 0..n {
                    for j in i + 2..n {
                        if i == 0 && j == n - 1 {
                            continue;
                        }
                        let (a, b, c2, d) = (pts[i], pts[(i + 1) % n], pts[j], pts[(j + 1) % n]);
                        let (d1, d2, d3, d4) = (
                            cross2(sub2(b, a), sub2(c2, a)),
                            cross2(sub2(b, a), sub2(d, a)),
                            cross2(sub2(d, c2), sub2(a, c2)),
                            cross2(sub2(d, c2), sub2(b, c2)),
                        );
                        if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
                            return Err(GeomError(format!(
                                "Revolve '{}': the profile '{}' crosses itself",
                                f.name, roles[i]
                            )));
                        }
                    }
                }
                let k = xf.xy.scale();
                let o = xf.xy.apply([c[0], c[1]]);
                let moved: Vec<V2> = pts.iter().map(|p| [p[0] * k, xf.zs * p[1]]).collect();
                let (pts2, roles2) = ccw_polygon(&moved, &roles);
                let rev = Revolved { c: [o[0], o[1], xf.zs * c[2] + xf.zt], pts: pts2, roles: roles2 };
                let key = (f.id, xf.key(), suffix.to_string(), 0, 0, 101);
                if let Some(&i) = self.memo.get(&key) {
                    return Ok(Node::Prim(i));
                }
                self.prims.push(Arc::new(Prim::new_revolved(f.id, format!("{}{}", f.name, suffix), rev)));
                self.memo.insert(key, self.prims.len() - 1);
                Ok(Node::Prim(self.prims.len() - 1))
            }
            Op::Cone { base, r0, r1, h, .. } => {
                solid_only(self)?;
                let c = self.ev3(base, f, "base")?;
                let (a, b, hh) =
                    (self.ev(r0, f, "bottom radius")?, self.ev(r1, f, "top radius")?, self.ev(h, f, "height")?);
                if a < 0.0 || b < 0.0 || a + b <= 0.0 {
                    return Err(GeomError(format!("Cone '{}' needs non-negative radii, not both zero", f.name)));
                }
                pos("height", hh.abs())?;
                let k = xf.xy.scale();
                let (cx, cy) = (xf.xy.apply([c[0], c[1]])[0], xf.xy.apply([c[0], c[1]])[1]);
                let (z_a, z_b) = (xf.zs * c[2] + xf.zt, xf.zs * (c[2] + hh) + xf.zt);
                // a negative height or a mirror in z turns the cone over
                let (zlo, zhi, ra, rb) = if z_a <= z_b { (z_a, z_b, a * k, b * k) } else { (z_b, z_a, b * k, a * k) };
                let body = Body::Cone { c: [cx, cy, zlo], r0: ra, r1: rb, h: zhi - zlo };
                let key = (f.id, xf.key(), suffix.to_string(), 0, 0, 102);
                if let Some(&i) = self.memo.get(&key) {
                    return Ok(Node::Prim(i));
                }
                self.prims.push(Arc::new(Prim::new_body(f.id, format!("{}{}", f.name, suffix), body)));
                self.memo.insert(key, self.prims.len() - 1);
                Ok(Node::Prim(self.prims.len() - 1))
            }
            Op::Extrude { profile, from: z0, to: z1, taper_deg, .. } => {
                if taper_deg.is_some() {
                    return Err(GeomError(format!("Extrude '{}' is tapered: tapered solids are polyhedral and are handled by the planar path (internal dispatch error)", f.name)));
                }
                solid_only(self)?;
                let (a, b) = (self.ev(z0, f, "z0")?, self.ev(z1, f, "z1")?);
                pos("height", (b - a).abs())?;
                let saved = self.extrude.replace((a.min(b), a.max(b)));
                let r = self.inst(*profile, xf, suffix);
                self.extrude = saved;
                r
            }
            Op::Transform { input, steps } => {
                let mut evaluated = Vec::with_capacity(steps.len());
                let mut last_aniso: Option<usize> = None;
                for (k, s) in steps.iter().enumerate() {
                    let (aff, is_aniso) = eval_tstep_aff3(s, self.env, f)?;
                    if is_aniso {
                        last_aniso = Some(k);
                    }
                    evaluated.push((s, aff, is_aniso));
                }
                if let Some(idx) = last_aniso {
                    let mut pre = Aff3::ID;
                    let mut pre_oblique = false;
                    for (_, st, aniso) in &evaluated[..idx] {
                        if !*aniso && !is_axis_aligned_mat3(&st.m) {
                            pre_oblique = true;
                        }
                        pre = st.after(&pre);
                    }
                    let pre_and_aniso = evaluated[idx].1.after(&pre);
                    let mut post_xf = Xf3::ID;
                    for (s, _, _) in &evaluated[idx + 1..] {
                        post_xf = self.step_xf(s, f)?.after(&post_xf);
                    }
                    if self.dim() == 2 || self.extrude.is_some() || self.sheet_z.is_some() {
                        let tol =
                            1e-12 * pre_and_aniso.m.iter().flatten().fold(0.0_f64, |a, &x| a.max(x.abs())).max(1e-30);
                        let (u, v, w) = (self.perm[0], self.perm[1], self.perm[2]);
                        if (pre_and_aniso.m[u][w].abs() > tol
                            || pre_and_aniso.m[v][w].abs() > tol
                            || pre_and_aniso.m[w][u].abs() > tol
                            || pre_and_aniso.m[w][v].abs() > tol)
                            || (self.dim() == 2 && pre_and_aniso.t[w].abs() > tol)
                        {
                            return Err(GeomError(format!(
                                "ScaleAniso is unsupported on out-of-plane 2D profile '{}'",
                                f.name
                            )));
                        }
                        let aff2 = Aff2 {
                            m: [
                                [pre_and_aniso.m[u][u], pre_and_aniso.m[u][v]],
                                [pre_and_aniso.m[v][u], pre_and_aniso.m[v][v]],
                            ],
                            t: [pre_and_aniso.t[u], pre_and_aniso.t[v]],
                        };
                        let (outers, holes) = eval_2d_profile_loops_with_aff(
                            self.list,
                            &|cid| self.index.get(&cid).copied(),
                            self.env,
                            *input,
                            aff2,
                            pre_oblique,
                            self.dim() == 2 && self.sheet_z.is_some(),
                            &[],
                            self.perm,
                            0,
                        )?;
                        let f_in = &self.list.features[self.index[input]];
                        return self.emit_2d_loops(f_in, outers, holes, xf.after(&post_xf), suffix);
                    }
                    return self.inst_aniso3(*input, pre_and_aniso, pre_oblique, xf.after(&post_xf), suffix);
                }
                let mut t = Xf3::ID;
                for s in steps {
                    t = self.step_xf(s, f)?.after(&t);
                }
                self.inst(*input, xf.after(&t), suffix)
            }
            Op::Pattern { input, kind, n } => {
                let nn = self.ev(n, f, "count")?;
                if nn.fract() != 0.0 || !(1.0..=MAX_INSTANCES).contains(&nn) {
                    return Err(GeomError(format!(
                        "Pattern '{}' count {nn} must be a whole number between 1 and {MAX_INSTANCES}",
                        f.name
                    )));
                }
                let nn = nn as usize;
                let mut out = Vec::with_capacity(nn);
                for i in 0..nn {
                    let t = match kind {
                        PatternKind::Linear { step } => {
                            let s = self.ev3(step, f, "step")?;
                            Xf3 { xy: Xf2::translate([s[0] * i as f64, s[1] * i as f64]), zs: 1.0, zt: s[2] * i as f64 }
                        }
                        PatternKind::Polar { axis, center, total_deg } => {
                            if axis.index() != self.perm[2] {
                                return Err(GeomError(format!(
                                    "Pattern '{}' rotates about {}; use the sweep axis",
                                    f.name,
                                    axis.name()
                                )));
                            }
                            let (c, tot) = (
                                self.ev3(center, f, "centre")?,
                                axis_handedness(self.perm[2]) * self.ev(total_deg, f, "angle")?,
                            );
                            let c = [c[0], c[1]];
                            Xf3 {
                                xy: Xf2::translate(c)
                                    .after(&Xf2::rotate((tot * i as f64 / nn as f64).to_radians()))
                                    .after(&Xf2::translate(mul2(c, -1.0))),
                                zs: 1.0,
                                zt: 0.0,
                            }
                        }
                    };
                    out.push(self.inst(*input, xf.after(&t), &format!("{suffix}[{i}]"))?);
                }
                Ok(Node::Union(out))
            }
            Op::Union { ids } => {
                let v = ids.iter().map(|i| self.inst(*i, xf, suffix)).collect::<GeomResult<Vec<_>>>()?;
                Ok(Node::Union(v.into_iter().filter(|n| *n != Node::Empty).collect()))
            }
            Op::Intersect { ids } => {
                let v = ids.iter().map(|i| self.inst(*i, xf, suffix)).collect::<GeomResult<Vec<_>>>()?;
                let v: Vec<Node> = v.into_iter().filter(|n| *n != Node::Empty).collect();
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
            Op::Sheet { input, .. } if self.sheet_z.is_some() => self.inst(*input, xf, suffix),
            Op::Imprint { target, tool } => {
                if self.dim() != 2 {
                    return Err(GeomError(format!("3D Imprint '{}' requires the 3D B-rep pipeline", f.name)));
                }
                let (pieces, _) = self.inst_pieces(*target, xf, suffix)?;
                let target_node = collapse_nodes(pieces);
                if target_node == Node::Empty {
                    return Ok(Node::Empty);
                }
                self.record_imprint(f, &target_node, *tool, xf, suffix)?;
                Ok(target_node)
            }
            Op::Split { .. } => {
                let (pieces, _) = self.inst_pieces(f.id, xf, suffix)?;
                Ok(collapse_nodes(pieces))
            }
            Op::Chamfer3d { .. } | Op::Fillet3d { .. } | Op::Shell { .. } => {
                Err(GeomError(format!("{} '{}' requires a 3D model", f.op.kind(), f.name)))
            }
            op => {
                if matches!(op, Op::Sheet { .. }) {
                    return Err(GeomError(format!(
                        "feature '{}' (Sheet) cannot be used as a shape; place transforms, patterns, or booleans on the 2D profile inside Sheet instead",
                        f.name
                    )));
                }
                Err(GeomError(format!("feature '{}' ({}) cannot be used as a shape", f.name, op.kind())))
            }
        }
    }

    fn record_imprint(
        &mut self,
        f: &Feature,
        target_node: &Node,
        tool: FeatureId,
        xf: Xf3,
        suffix: &str,
    ) -> GeomResult<()> {
        let saved_sz = self.sheet_z.replace(0.0);
        let tool_res = self.inst(tool, xf, suffix);
        self.sheet_z = saved_sz;
        let tool_node = tool_res?;
        if tool_node != Node::Empty {
            self.imprints.push(ImprintX {
                name: format!("{}{suffix}", f.name),
                feature: f.id,
                target: target_node.clone(),
                tool: tool_node,
            });
        }
        Ok(())
    }

    fn inst_pieces(&mut self, id: FeatureId, xf: Xf3, suffix: &str) -> GeomResult<(Vec<Node>, Vec<usize>)> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return Ok((vec![Node::Empty], vec![]));
        }
        match &f.op {
            Op::Imprint { target, tool } => {
                if self.dim() != 2 {
                    return Err(GeomError(format!("3D Imprint '{}' requires the 3D B-rep pipeline", f.name)));
                }
                let (t_pieces, wires) = self.inst_pieces(*target, xf, suffix)?;
                let target_node = collapse_nodes(t_pieces.clone());
                if target_node != Node::Empty {
                    self.record_imprint(f, &target_node, *tool, xf, suffix)?;
                }
                Ok((t_pieces, wires))
            }
            Op::Split { target, tool } => {
                let (t_pieces, mut wires) = self.inst_pieces(*target, xf, suffix)?;
                if self.dim() != 2 {
                    return Err(GeomError(format!("3D Split '{}' requires the 3D B-rep pipeline", f.name)));
                }
                if is_open_wire_2d_tree(*tool, &|cid| self.index.get(&cid).copied(), self.list, self.env, 0) {
                    let saved_sz = self.sheet_z.replace(0.0);
                    let wire_res = self.inst(*tool, xf, suffix);
                    self.sheet_z = saved_sz;
                    let wnode = wire_res?;
                    let mut leaves = Vec::new();
                    wnode.leaves(&mut leaves);
                    wires.extend(leaves);
                    return Ok((t_pieces, wires));
                }
                let tool_node = self.inst(*tool, xf, suffix)?;
                if tool_node == Node::Empty {
                    return Ok((t_pieces, wires));
                }
                let mut out = Vec::with_capacity(t_pieces.len() * 2);
                for p in t_pieces {
                    if p == Node::Empty {
                        continue;
                    }
                    out.push(Node::Diff(Box::new(p.clone()), vec![tool_node.clone()]));
                    out.push(Node::Inter(vec![p, tool_node.clone()]));
                }
                if out.is_empty() {
                    out.push(Node::Empty);
                }
                Ok((out, wires))
            }
            Op::Difference { a, b } => {
                let (a_pieces, wires) = self.inst_pieces(*a, xf, suffix)?;
                let bs: Vec<Node> = b
                    .iter()
                    .map(|i| self.inst(*i, xf, suffix))
                    .collect::<GeomResult<Vec<_>>>()?
                    .into_iter()
                    .filter(|n| *n != Node::Empty)
                    .collect();
                let out = a_pieces
                    .into_iter()
                    .map(|p| if p == Node::Empty || bs.is_empty() { p } else { Node::Diff(Box::new(p), bs.clone()) })
                    .collect();
                Ok((out, wires))
            }
            Op::Transform { input, steps } if !steps.iter().any(|s| matches!(s, TStep::ScaleAniso { .. })) => {
                let mut t = Xf3::ID;
                for s in steps {
                    t = self.step_xf(s, f)?.after(&t);
                }
                self.inst_pieces(*input, xf.after(&t), suffix)
            }
            _ => Ok((vec![self.inst(id, xf, suffix)?], vec![])),
        }
    }

    fn record_pins(&mut self, key: PinInstanceKey, local_pts: &[V2], xy: &Xf2) {
        if local_pts.is_empty() || self.polygon_pins.iter().any(|(k, _)| *k == key) {
            return;
        }
        let world_pts: Vec<V2> = local_pts.iter().map(|&p| xy.apply(p)).collect();
        self.polygon_pins.push((key, world_pts));
    }

    /// Recursive DAG pre-pass collecting transformed 2D profile-frame vertices across all active features and pattern/transform instances.
    fn collect_pins(&mut self, id: FeatureId, xf: Xf3, suffix: &str, depth: usize) {
        if depth > 256 {
            return;
        }
        let Some(&fi) = self.index.get(&id) else { return };
        let f = &self.list.features[fi];
        if f.suppressed {
            return;
        }
        let key: PinInstanceKey = (f.id, xf.key(), suffix.to_string());
        match &f.op {
            Op::Rect { min, max } => {
                if let (Ok(a), Ok(b)) = (self.ev2(min, f, ""), self.ev2(max, f, "")) {
                    let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                    let pts = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
                    self.record_pins(key, &pts, &xf.xy);
                }
            }
            Op::RoundedRect { min, max, r } => {
                if let (Ok(a), Ok(b), Ok(rv)) = (self.ev2(min, f, ""), self.ev2(max, f, ""), self.ev(r, f, "")) {
                    let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                    let mut pts = vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
                    if rv > 0.0 {
                        pts.extend([
                            [lo[0] + rv, lo[1]],
                            [hi[0] - rv, lo[1]],
                            [hi[0], lo[1] + rv],
                            [hi[0], hi[1] - rv],
                            [hi[0] - rv, hi[1]],
                            [lo[0] + rv, hi[1]],
                            [lo[0], hi[1] - rv],
                            [lo[0], lo[1] + rv],
                        ]);
                    }
                    self.record_pins(key, &pts, &xf.xy);
                }
            }
            Op::Polygon { pts: ring, .. } => {
                let mut pts = Vec::with_capacity(ring.len());
                for q in ring {
                    if let Ok(p) = self.ev2(q, f, "") {
                        pts.push(p);
                    }
                }
                self.record_pins(key, &pts, &xf.xy);
            }
            Op::Polygons { polygons, holes, .. } => {
                let mut pts = Vec::new();
                for ring in polygons.iter().chain(holes.iter()) {
                    for q in ring {
                        if let Ok(p) = self.ev2(q, f, "") {
                            pts.push(p);
                        }
                    }
                }
                self.record_pins(key, &pts, &xf.xy);
            }
            Op::Box { min, max } => {
                if let (Ok(a), Ok(b)) = (self.ev3(min, f, ""), self.ev3(max, f, "")) {
                    let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                    let pts = [lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]];
                    self.record_pins(key, &pts, &xf.xy);
                }
            }
            Op::Extrude { profile, taper_deg: None, .. } => {
                self.collect_pins(*profile, xf, suffix, depth + 1);
            }
            Op::Transform { input, steps } => {
                let mut t = Xf3::ID;
                for s in steps {
                    let Ok(st) = self.step_xf(s, f) else { return };
                    t = st.after(&t);
                }
                self.collect_pins(*input, xf.after(&t), suffix, depth + 1);
            }
            Op::Pattern { input, kind, n } => {
                let Ok(nn) = self.ev(n, f, "") else { return };
                if nn.fract() != 0.0 || !(1.0..=MAX_INSTANCES).contains(&nn) {
                    return;
                }
                let nn = nn as usize;
                for i in 0..nn {
                    let t = match kind {
                        PatternKind::Linear { step } => {
                            let Ok(s) = self.ev3(step, f, "") else { return };
                            Xf3 { xy: Xf2::translate([s[0] * i as f64, s[1] * i as f64]), zs: 1.0, zt: s[2] * i as f64 }
                        }
                        PatternKind::Polar { axis, center, total_deg } => {
                            if axis.index() != self.perm[2] {
                                return;
                            }
                            let (Ok(c), Ok(tot_deg)) = (self.ev3(center, f, ""), self.ev(total_deg, f, "")) else {
                                return;
                            };
                            let tot = axis_handedness(self.perm[2]) * tot_deg;
                            let c = [c[0], c[1]];
                            Xf3 {
                                xy: Xf2::translate(c)
                                    .after(&Xf2::rotate((tot * i as f64 / nn as f64).to_radians()))
                                    .after(&Xf2::translate(mul2(c, -1.0))),
                                zs: 1.0,
                                zt: 0.0,
                            }
                        }
                    };
                    self.collect_pins(*input, xf.after(&t), &format!("{suffix}[{i}]"), depth + 1);
                }
            }
            Op::Union { ids } | Op::Intersect { ids } => {
                let ids = ids.clone();
                for child in ids {
                    self.collect_pins(child, xf, suffix, depth + 1);
                }
            }
            Op::Difference { a, b } => {
                let (a, b) = (*a, b.clone());
                self.collect_pins(a, xf, suffix, depth + 1);
                for child in b {
                    self.collect_pins(child, xf, suffix, depth + 1);
                }
            }
            Op::Imprint { target, tool } | Op::Split { target, tool } => {
                let (target, tool) = (*target, *tool);
                self.collect_pins(target, xf, suffix, depth + 1);
                self.collect_pins(tool, xf, suffix, depth + 1);
            }
            Op::Fillet2d { target, .. } | Op::Chamfer2d { target, .. } | Op::Offset2d { target, .. } => {
                let target = *target;
                self.collect_pins(target, xf, suffix, depth + 1);
            }
            Op::Contour { segs } => {
                if let Ok(LShape::Contour { segs: evaled }) = eval_contour_shape(&f.name, segs, self.env) {
                    let pts: Vec<V2> = evaled.iter().map(|s| s.geom.endpoints().0).collect();
                    self.record_pins(key, &pts, &xf.xy);
                }
            }
            _ => {}
        }
    }
}

/// Validates that consecutive polygon/polyline segments have finite coordinates and non-zero length.
fn validate_polygon_segments(name: &str, pts: &[V2], closed: bool) -> GeomResult<()> {
    if pts.is_empty() {
        return Ok(());
    }
    let (mut min_x, mut max_x, mut min_y, mut max_y, mut max_abs) =
        (pts[0][0], pts[0][0], pts[0][1], pts[0][1], 0.0_f64);
    for (i, q) in pts.iter().enumerate() {
        if !q[0].is_finite() || !q[1].is_finite() {
            return Err(GeomError(format!("Polygon '{name}' has non-finite vertex {i}")));
        }
        min_x = min_x.min(q[0]);
        max_x = max_x.max(q[0]);
        min_y = min_y.min(q[1]);
        max_y = max_y.max(q[1]);
        max_abs = max_abs.max(q[0].abs()).max(q[1].abs());
    }
    let extent = (max_x - min_x).hypot(max_y - min_y);
    let tol = (1e-10 * extent).max(64.0 * f64::EPSILON * max_abs).max(1e-30);
    let seg_count = if closed { pts.len() } else { pts.len().saturating_sub(1) };
    for i in 0..seg_count {
        let next = (i + 1) % pts.len();
        let len = (pts[next][0] - pts[i][0]).hypot(pts[next][1] - pts[i][1]);
        if len <= tol {
            return Err(GeomError(format!(
                "Polygon '{name}' has zero-length or duplicate consecutive edge from vertex {i} to {next} at ({:.6e}, {:.6e})",
                pts[i][0], pts[i][1]
            )));
        }
    }
    Ok(())
}

/// Refuses operations (`Transform`, `Pattern`, booleans, `Extrude`, `Revolve`, `Sweep`, `Loft`, `Sheet`, `Pml`)
/// whose input directly or transitively references an active `Op::Sheet` feature (which cannot be evaluated
/// outside its own `Sheet` node and would otherwise be silently ignored if unreferenced by `Overlay`).
fn check_no_ops_on_sheets(list: &FeatureList) -> GeomResult<()> {
    let mut sheet_source: BTreeMap<FeatureId, String> = BTreeMap::new();
    for f in list.features.iter().filter(|f| !f.suppressed) {
        if matches!(f.op, Op::Sheet { .. }) {
            for inp in f.op.inputs() {
                if let Some(sh) = sheet_source.get(&inp) {
                    return Err(GeomError(format!(
                        "{} '{}' cannot take Sheet '{}' as an input; place transforms, patterns, or booleans on the 2D profile inside Sheet instead",
                        f.op.kind(),
                        f.name,
                        sh
                    )));
                }
            }
            sheet_source.insert(f.id, f.name.clone());
            continue;
        }
        if matches!(f.op, Op::Overlay { .. }) {
            // `Overlay` regions calling `Sheet` directly fail in `inst_op` with `"cannot be used as a shape"`;
            // however, any `Transform`/`Pattern`/boolean wrapping a `Sheet` already records `sheet_source` below.
            continue;
        }
        let check_inputs: Vec<FeatureId> = match &f.op {
            // `Imprint` and `Split` legitimately consume a `Sheet` as their cutting/imprinting `tool`.
            Op::Imprint { target, .. } | Op::Split { target, .. } => vec![*target],
            other => other.inputs(),
        };
        for inp in check_inputs {
            if let Some(sh) = sheet_source.get(&inp) {
                return Err(GeomError(format!(
                    "{} '{}' cannot take Sheet '{}' as an input (cannot be used as a shape); apply transforms, patterns, or booleans to the 2D profile inside Sheet instead",
                    f.op.kind(),
                    f.name,
                    sh
                )));
            }
        }
    }
    Ok(())
}

fn node_aabb_with(n: &Node, prim_bbox: &dyn Fn(usize) -> Aabb) -> Aabb {
    match n {
        Node::Empty => Aabb::EMPTY,
        Node::Prim(i) => prim_bbox(*i),
        Node::Union(v) => v.iter().fold(Aabb::EMPTY, |a, c| a.union(&node_aabb_with(c, prim_bbox))),
        Node::Inter(v) => {
            let mut r: Option<Aabb> = None;
            for c in v {
                let b = node_aabb_with(c, prim_bbox);
                r = Some(match r {
                    None => b,
                    Some(a) => Aabb {
                        lo: [0, 1, 2].map(|k| a.lo[k].max(b.lo[k])),
                        hi: [0, 1, 2].map(|k| a.hi[k].min(b.hi[k])),
                    },
                });
            }
            r.unwrap_or(Aabb::EMPTY)
        }
        Node::Diff(a, _) => node_aabb_with(a, prim_bbox),
    }
}

fn collect_filled_hole_overlaps(
    dim: u8,
    regions: &[RegionX],
    prim_bbox: &dyn Fn(usize) -> Aabb,
    probe: &dyn Fn(V3, usize, usize) -> bool,
) -> Vec<(String, String)> {
    let intersect_box = |a: &Aabb, b: &Aabb| -> Option<Aabb> {
        if a.is_empty() || b.is_empty() {
            return None;
        }
        let lo = [0, 1, 2].map(|k| a.lo[k].max(b.lo[k]));
        let hi = [0, 1, 2].map(|k| a.hi[k].min(b.hi[k]));
        let d = (dim as usize).min(3);
        for k in 0..d {
            if lo[k] >= hi[k] {
                return None;
            }
        }
        if dim == 2 && lo[2] > hi[2] {
            return None;
        }
        Some(Aabb { lo, hi })
    };
    let mut out = Vec::new();
    let mut hole_boxes: Vec<Option<Aabb>> = vec![None; regions.len()];
    for (i, r) in regions.iter().enumerate() {
        if matches!(r.kind, RegionKind::Hole) {
            hole_boxes[i] = Some(node_aabb_with(&r.expr, prim_bbox));
        }
    }
    let mat_boxes: Vec<Option<Aabb>> = regions
        .iter()
        .map(|r| if matches!(r.kind, RegionKind::Material) { Some(node_aabb_with(&r.expr, prim_bbox)) } else { None })
        .collect();
    for hi in 0..regions.len() {
        let Some(hb) = &hole_boxes[hi] else { continue };
        if hb.is_empty() {
            continue;
        }
        let mut leaves = Vec::new();
        regions[hi].expr.leaves(&mut leaves);
        leaves.sort_unstable();
        leaves.dedup();
        for mi in (hi + 1)..regions.len() {
            let Some(mb) = &mat_boxes[mi] else { continue };
            let Some(ov) = intersect_box(hb, mb) else { continue };
            let mut filled = false;
            for &li in &leaves {
                let lb = prim_bbox(li);
                if let Some(lv) = intersect_box(&lb, mb) {
                    let mut c = lv.center();
                    if dim == 2 {
                        c[2] = 0.0;
                    }
                    if probe(c, hi, mi) {
                        filled = true;
                        break;
                    }
                }
            }
            if !filled {
                let (nx, ny, nz) = (5usize, 5usize, if dim == 3 { 3usize } else { 1usize });
                'grid: for iz in 0..nz {
                    let pz =
                        if dim == 2 { 0.0 } else { ov.lo[2] + (iz as f64 + 0.5) / (nz as f64) * (ov.hi[2] - ov.lo[2]) };
                    for iy in 0..ny {
                        let py = ov.lo[1] + (iy as f64 + 0.5) / (ny as f64) * (ov.hi[1] - ov.lo[1]);
                        for ix in 0..nx {
                            let px = ov.lo[0] + (ix as f64 + 0.5) / (nx as f64) * (ov.hi[0] - ov.lo[0]);
                            if probe([px, py, pz], hi, mi) {
                                filled = true;
                                break 'grid;
                            }
                        }
                    }
                }
            }
            if filled {
                out.push((regions[mi].name.clone(), regions[hi].name.clone()));
            }
        }
    }
    out
}

/// Builds the scene of a feature list (validates it first).
pub fn build_scene(list: &FeatureList, cache: &mut Cache) -> GeomResult<Scene> {
    list.validate()?;
    check_no_ops_on_sheets(list)?;
    let dim = list.dim as usize;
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
    let axis = if list.dim == 3 { stack_axis(list)? } else { 1 };
    let mut b = Builder {
        perm: axis_perm(axis),
        list,
        env: &env,
        cache,
        prims: vec![],
        memo: HashMap::new(),
        index,
        depth: 0,
        extrude: None,
        sheet_z: None,
        polygon_pins: Vec::new(),
        imprints: Vec::new(),
    };
    for r in regions {
        b.collect_pins(r.input, Xf3::ID, "", 0);
    }
    let sheet_xf = |z0: f64| -> Xf3 {
        if dim == 2 && z0 != 0.0 {
            Xf3 { xy: Xf2::translate([0.0, z0]), zs: 1.0, zt: 0.0 }
        } else {
            Xf3::ID
        }
    };
    for f in list.features.iter().filter(|f| !f.suppressed) {
        if let Op::Sheet { input, z, .. } = &f.op {
            if let Ok(z0) = b.ev(z, f, "z") {
                b.sheet_z = Some(z0);
                b.collect_pins(*input, sheet_xf(z0), "", 0);
                b.sheet_z = None;
            }
        }
    }
    let mut rx: Vec<RegionX> = vec![];
    let mut sheets: Vec<SheetX> = vec![];
    let mut generated_regions: BTreeSet<usize> = BTreeSet::new();
    let mut split_wires: Vec<(usize, Vec<usize>)> = vec![];
    let mut warnings = vec![];
    for r in regions {
        let (pieces, wire_prims) = b.inst_pieces(r.input, Xf3::ID, "")?;
        if pieces.len() <= 1 {
            let expr = pieces.into_iter().next().unwrap_or(Node::Empty);
            if expr == Node::Empty {
                warnings.push(format!("region '{}' is built from a suppressed or empty feature", r.name));
            }
            let r_idx = rx.len();
            rx.push(RegionX {
                name: r.name.clone(),
                kind: r.kind,
                feature: r.input,
                pinned_id: r.pinned_id,
                expr,
                parent: None,
                pml: None,
            });
            if !wire_prims.is_empty() {
                split_wires.push((r_idx, wire_prims));
            }
        } else {
            for (k, expr) in pieces.into_iter().enumerate() {
                let r_idx = rx.len();
                generated_regions.insert(r_idx);
                rx.push(RegionX {
                    name: format!("{}_{k}", r.name),
                    kind: r.kind,
                    feature: r.input,
                    pinned_id: if k == 0 { r.pinned_id } else { None },
                    expr,
                    parent: None,
                    pml: None,
                });
                if !wire_prims.is_empty() {
                    split_wires.push((r_idx, wire_prims.clone()));
                }
            }
        }
    }
    let consumed_tool_sheets = collect_consumed_tool_sheets(list, &|cid| b.index.get(&cid).copied());
    for f in list.features.iter().filter(|f| !f.suppressed) {
        let Op::Sheet { input, z, thickness, etch_depth } = &f.op else { continue };
        if consumed_tool_sheets.contains(&f.id) {
            continue;
        }
        let z0 = b.ev(z, f, "z")?;
        let t_m = b.ev(thickness, f, "thickness")?;
        let t_e = b.ev(etch_depth, f, "etch_depth")?;
        if !t_m.is_finite() || t_m < 0.0 {
            return Err(GeomError(format!("Sheet '{}' has thickness {t_m}; it must be non-negative", f.name)));
        }
        if !t_e.is_finite() || t_e < 0.0 {
            return Err(GeomError(format!("Sheet '{}' has etch_depth {t_e}; it must be non-negative", f.name)));
        }
        if dim == 2 {
            if t_m > 0.0 {
                return Err(GeomError(format!(
                    "Sheet '{}' in a 2D model must have thickness 0 (zero-thickness sheet conductor); model finite-thickness 2D conductors as planar regions",
                    f.name
                )));
            }
            if t_e > 0.0 {
                return Err(GeomError(format!("Sheet '{}' in a 2D model must have etch_depth 0", f.name)));
            }
        } else {
            if t_m > 0.0 && t_m < 1e-9 {
                return Err(GeomError(format!(
                    "Sheet '{}' thickness {t_m:.3e} m is below the minimum 1.0e-9 m nanometer film tolerance",
                    f.name
                )));
            }
            if t_e > 0.0 && t_e < 1e-9 {
                return Err(GeomError(format!(
                    "Sheet '{}' etch_depth {t_e:.3e} m is below the minimum 1.0e-9 m nanometer trench tolerance",
                    f.name
                )));
            }
        }
        b.sheet_z = Some(z0);
        let expr = b.inst(*input, sheet_xf(z0), "");
        b.sheet_z = None;
        let expr = expr?;
        if expr == Node::Empty {
            warnings.push(format!("sheet '{}' is built from a suppressed or empty feature", f.name));
        } else {
            sheets.push(SheetX { name: f.name.clone(), feature: f.id, z: z0, thickness: t_m, etch_depth: t_e, expr });
        }
    }
    let model_box = |prims: &[Arc<Prim>]| prims.iter().filter(|p| !p.aux).fold(Aabb::EMPTY, |a, p| a.union(&p.bbox3()));
    let mb = model_box(&b.prims);
    let diag = mb.diagonal();
    let mut auto_tags = vec![];
    let after = list.features.iter().position(|f| f.id == overlay.id).unwrap_or(0);
    let big_z = if diag > 0.0 { 10.0 * diag } else { 1.0 };
    // Cut: intersect every region with a half-space solid whose face `cut` lies on the plane (axis-aligned planes in 3D)
    for f in list.features[after..].iter().filter(|f| !f.suppressed) {
        let Op::Cut { normal, offset, keep } = &f.op else { continue };
        let n = b.ev3(normal, f, "normal")?;
        let off = b.ev(offset, f, "offset")?;
        let nl = norm3(n);
        if nl < 1e-12 {
            return Err(GeomError(format!("Cut '{}' needs a nonzero normal", f.name)));
        }
        let (n, off) = (mul3(n, 1.0 / nl), off / nl);
        let s = if *keep == Keep::Above { 1.0 } else { -1.0 };
        let (prim, zcut) = if n[2].abs() > 1e-12 {
            if dim == 2 {
                return Err(GeomError(format!(
                    "Cut '{}' has a y component in its normal, but y is out of the x-z cross-section of a 2D model",
                    f.name
                )));
            }
            if n[0].abs() > 1e-12 || n[1].abs() > 1e-12 {
                return Err(GeomError(format!(
                    "Cut '{}' is a slanted plane; this build cuts only along axes (a slanted cut needs the general 3D arrangement)",
                    f.name
                )));
            }
            // z plane: a slab above or below `z = off / n_z`
            let zc = off / n[2];
            let keep_up = s * n[2] > 0.0;
            let span_z = if mb.is_empty() {
                4.0 * zc.abs() + 1.0
            } else {
                (10.0 * (diag + (mb.center()[2] - zc).abs())).max(1e-30)
            };
            let (z0, z1) = if keep_up { (zc, zc + span_z) } else { (zc - span_z, zc) };
            let lo = [scene_lo(&b.prims, 0) - big_z, scene_lo(&b.prims, 1) - big_z];
            let hi = [lo[0] + 3.0 * big_z + diag, lo[1] + 3.0 * big_z + diag];
            let mut p = Prim::new_styled(
                f.id,
                f.name.clone(),
                LShape::Rect { lo, hi },
                Xf2::ID,
                true,
                Style::Box,
                (z0, z1),
                b.perm[2],
            )?;
            p.caps = if keep_up {
                ["cut".to_string(), cap_role(b.perm[2], true)]
            } else {
                [cap_role(b.perm[2], false), "cut".to_string()]
            };
            (p, true)
        } else {
            let (n2, off2) = ([n[0], n[1]], off);
            let mc2 = if mb.is_empty() { [0.0, 0.0] } else { [mb.center()[0], mb.center()[1]] };
            let q = sub2(mc2, mul2(n2, dot2(n2, mc2) - off2));
            let d = perp(n2);
            let big = if mb.is_empty() {
                4.0 * off2.abs() + 1.0
            } else {
                (10.0 * (diag + (dot2(n2, mc2) - off2).abs())).max(1e-30)
            };
            let sv = mul2(n2, s);
            let (p0, p1) = (sub2(q, mul2(d, big)), add2(q, mul2(d, big)));
            let pts = vec![p0, p1, add2(p1, mul2(sv, big)), add2(p0, mul2(sv, big))];
            let names = vec!["cut".to_string(), "far1".into(), "far2".into(), "far3".into()];
            let (pts, names) = ccw_polygon(&pts, &names);
            let z = if dim == 3 {
                (-big_z + scene_lo(&b.prims, 2), big_z + scene_lo(&b.prims, 2) + diag)
            } else {
                (0.0, 0.0)
            };
            let style = if dim == 3 { Style::Extrude } else { Style::Plain };
            let mut p = Prim::new_styled(
                f.id,
                f.name.clone(),
                LShape::Poly { pts, names },
                Xf2::ID,
                true,
                style,
                z,
                b.perm[2],
            )?;
            for sg in &mut p.segs {
                if sg.role == "side:cut" {
                    sg.role = "cut".to_string();
                }
            }
            (p, false)
        };
        let _ = zcut;
        let role = "cut";
        b.prims.push(Arc::new(prim));
        let h = Node::Prim(b.prims.len() - 1);
        for r in &mut rx {
            if r.expr != Node::Empty {
                r.expr = Node::Inter(vec![std::mem::replace(&mut r.expr, Node::Empty), h.clone()]);
            }
        }
        if !zcut {
            for s in &mut sheets {
                if s.expr != Node::Empty {
                    s.expr = Node::Inter(vec![std::mem::replace(&mut s.expr, Node::Empty), h.clone()]);
                }
            }
        }
        auto_tags.push((f.id, role.to_string(), "symmetry".to_string()));
    }
    // Pml: split matching regions into the physical part and one piece per side combination (Inward)
    // or record outward absorbing-layer specifications (Outward)
    let mut outward_pmls: Vec<OutwardPmlSpec> = vec![];
    for f in list.features[after..].iter().filter(|f| !f.suppressed) {
        let Op::Pml {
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
        } = &f.op
        else {
            continue;
        };
        let mark = b.prims.len();
        let mut target_leaves: Vec<usize> = vec![];
        let win = match window.filter(|&w| w != 0) {
            Some(win_id) => {
                let wnode = b.inst(win_id, Xf3::ID, "")?;
                wnode.leaves(&mut target_leaves);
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
                        r.expr.leaves(&mut target_leaves);
                    }
                }
                bb
            }
        };
        target_leaves.sort_unstable();
        target_leaves.dedup();
        if win.is_empty() {
            b.prims.truncate(mark);
            b.memo.retain(|_, v| *v < mark);
            return Err(GeomError(format!("Pml '{}' has an empty window", f.name)));
        }

        let tol = (1e-5 * win.diagonal()).max(1e-12);
        let (detected_coord, det_center, det_axis, det_r_in, det_z_range, curved_outer) =
            detect_pml_shape(dim, &win, &target_leaves, &b.prims, tol);

        b.prims.truncate(mark);
        b.memo.retain(|_, v| *v < mark);

        let resolved_coord = if *coord == PmlCoordKind::Auto { detected_coord } else { *coord };
        let mut pml_center = match center {
            Some(ce) => b.ev3(ce, f, "center")?,
            None => det_center,
        };
        let mut pml_axis_vec = match pml_axis {
            Some(ax) => {
                let mut w = [0.0; 3];
                w[ax.index()] = 1.0;
                [w[b.perm[0]], w[b.perm[1]], w[b.perm[2]]]
            }
            None => det_axis,
        };
        let mut r_in = det_r_in;
        let z_range = det_z_range;
        if dim == 2 && resolved_coord == PmlCoordKind::Cylindrical && r_in <= 0.0 {
            if win.lo[0].abs() <= tol && win.hi[0] > tol {
                r_in = win.hi[0];
                if center.is_none() {
                    pml_center = [0.0, 0.5 * (win.lo[1] + win.hi[1]), 0.0];
                }
                if pml_axis.is_none() {
                    pml_axis_vec = [0.0, 1.0, 0.0];
                }
            } else {
                r_in = 0.5 * (win.hi[0] - win.lo[0]).max(win.hi[1] - win.lo[1]);
            }
        }
        if resolved_coord == PmlCoordKind::Spherical && r_in <= 0.0 {
            r_in = if dim == 2 && win.lo[0].abs() <= tol {
                win.hi[0]
            } else {
                0.5 * (win.hi[0] - win.lo[0]).max(win.hi[1] - win.lo[1])
            };
            if dim == 2 && pml_axis.is_none() {
                pml_axis_vec = [0.0, 1.0, 0.0];
            }
        }

        let is_auto_expr = |e: &crate::expr::Expr| -> bool {
            match e {
                crate::expr::Expr::Text(s) => s.trim().eq_ignore_ascii_case("auto") && b.env.get(s.trim()).is_none(),
                crate::expr::Expr::Num(v) => *mode == PmlGrowMode::Outward && *v <= 0.0,
            }
        };
        let char_span = if r_in > 0.0 {
            2.0 * r_in
        } else {
            (win.hi[0] - win.lo[0]).max(win.hi[1] - win.lo[1]).max(if dim == 3 { win.hi[2] - win.lo[2] } else { 0.0 })
        };
        let t = if is_auto_expr(thickness) { (0.1 * char_span).max(1e-6) } else { b.ev(thickness, f, "thickness")? };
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
            return Err(GeomError(format!("Pml '{}' needs thickness > 0, layers >= 1 and grading > 0", f.name)));
        }

        let all: Vec<Side> = vec![Side::XMin, Side::XMax, Side::YMin, Side::YMax, Side::ZMin, Side::ZMax];
        // the sides that exist: those of the axes of the profile plane (x and z in 2D) and of the sweep axis in 3D
        let present: Vec<Side> = (0..dim).flat_map(|a| [all[2 * b.perm[a]], all[2 * b.perm[a] + 1]]).collect();
        let mut sel: Vec<Side> = if sides.is_empty() { present.clone() } else { sides.clone() };
        if let Some(bad) = sel.iter().find(|s| !present.contains(s)) {
            return Err(GeomError(format!(
                "Pml '{}' lists the side {} in a 2D model, whose cross-section is the x-z plane",
                f.name,
                bad.name()
            )));
        }
        // 2D axisymmetric Rect touching x = 0: auto-omit XMin when sides are not explicitly specified
        if dim == 2 && sides.is_empty() && win.lo[0].abs() <= tol && win.hi[0] > tol {
            let model_touches_neg_x = *mode == PmlGrowMode::Inward
                && rx.iter().any(|r| {
                    r.pml.is_none()
                        && matches!(r.kind, RegionKind::Material)
                        && (only.is_empty() || only.contains(&r.name))
                        && r.expr.bbox(&b.prims).lo[0] < -tol
                });
            if !model_touches_neg_x {
                sel.retain(|&s| s != Side::XMin);
            }
        }

        if *mode == PmlGrowMode::Outward {
            outward_pmls.push(OutwardPmlSpec {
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
                r_in,
                z_range,
                regions: only.clone(),
                curved_outer,
            });
            continue;
        }

        let mut pieces: Vec<(Node, [i8; 3], String, PmlRole)> = vec![];
        if resolved_coord == PmlCoordKind::Spherical && dim == 3 && r_in > 0.0 {
            let find_or_add_sphere = |prims: &mut Vec<Arc<Prim>>, r_val: f64, label: String| -> usize {
                if let Some((idx, _)) = prims.iter().enumerate().find(|(_, p)| {
                    matches!(p.body, Some(Body::Sphere { c, r }) if norm3(sub3(c, pml_center)) <= tol && (r - r_val).abs() <= tol)
                }) {
                    idx
                } else {
                    prims.push(Arc::new(Prim::new_body(f.id, label, Body::Sphere { c: pml_center, r: r_val })));
                    prims.len() - 1
                }
            };
            let inner_idx = find_or_add_sphere(&mut b.prims, r_in, format!("{}[spherical_in]", f.name));
            let outer_idx = find_or_add_sphere(&mut b.prims, r_in + t, format!("{}[spherical_out]", f.name));
            let shell = Node::Diff(Box::new(Node::Prim(outer_idx)), vec![Node::Prim(inner_idx)]);
            pieces.push((shell, [1, 1, 1], "spherical".to_string(), PmlRole::SphericalShell));
        } else if resolved_coord == PmlCoordKind::Spherical && dim == 2 && r_in > 0.0 {
            let c2 = [pml_center[0], pml_center[1]];
            let p_in = Prim::new_styled(
                f.id,
                format!("{}[spherical_in]", f.name),
                LShape::Circle { c: c2, r: r_in },
                Xf2::ID,
                true,
                Style::Plain,
                (0.0, 0.0),
                b.perm[2],
            )?;
            let p_out = Prim::new_styled(
                f.id,
                format!("{}[spherical_out]", f.name),
                LShape::Circle { c: c2, r: r_in + t },
                Xf2::ID,
                true,
                Style::Plain,
                (0.0, 0.0),
                b.perm[2],
            )?;
            b.prims.push(Arc::new(p_in));
            let in_idx = b.prims.len() - 1;
            b.prims.push(Arc::new(p_out));
            let out_idx = b.prims.len() - 1;
            let shell = Node::Diff(Box::new(Node::Prim(out_idx)), vec![Node::Prim(in_idx)]);
            pieces.push((shell, [1, 1, 0], "spherical".to_string(), PmlRole::SphericalShell));
        } else if resolved_coord == PmlCoordKind::Cylindrical && dim == 2 && curved_outer && r_in > 0.0 {
            let c2 = [pml_center[0], pml_center[1]];
            let p_in = Prim::new_styled(
                f.id,
                format!("{}[radial_in]", f.name),
                LShape::Circle { c: c2, r: r_in },
                Xf2::ID,
                true,
                Style::Plain,
                (0.0, 0.0),
                b.perm[2],
            )?;
            let p_out = Prim::new_styled(
                f.id,
                format!("{}[radial_out]", f.name),
                LShape::Circle { c: c2, r: r_in + t },
                Xf2::ID,
                true,
                Style::Plain,
                (0.0, 0.0),
                b.perm[2],
            )?;
            b.prims.push(Arc::new(p_in));
            let in_idx = b.prims.len() - 1;
            b.prims.push(Arc::new(p_out));
            let out_idx = b.prims.len() - 1;
            let shell = Node::Diff(Box::new(Node::Prim(out_idx)), vec![Node::Prim(in_idx)]);
            pieces.push((shell, [1, 0, 0], "radial".to_string(), PmlRole::RadialShell));
        } else if resolved_coord == PmlCoordKind::Cylindrical && dim == 3 && curved_outer && r_in > 0.0 {
            let c2 = [pml_center[0], pml_center[1]];
            let (z0, z1) = (z_range[0], z_range[1]);
            let (cap_min_name, cap_max_name) = match b.perm[2] {
                0 => ("xmin", "xmax"),
                1 => ("ymin", "ymax"),
                _ => ("zmin", "zmax"),
            };
            let (min_side, max_side) = (all[2 * b.perm[2]], all[2 * b.perm[2] + 1]);
            let radial_active = sides.is_empty() || sel.iter().any(|&s| s != min_side && s != max_side);
            let min_cap_active = sel.contains(&min_side);
            let max_cap_active = sel.contains(&max_side);
            let mut add_cyl = |tag: &str, r_val: f64, zr: (f64, f64)| -> GeomResult<Node> {
                let p = Prim::new_styled(
                    f.id,
                    format!("{}[{tag}]", f.name),
                    LShape::Circle { c: c2, r: r_val },
                    Xf2::ID,
                    true,
                    Style::Cylinder,
                    zr,
                    b.perm[2],
                )?;
                b.prims.push(Arc::new(p));
                Ok(Node::Prim(b.prims.len() - 1))
            };
            if radial_active {
                let c_in = add_cyl("radial_in", r_in, (z0, z1))?;
                let c_out = add_cyl("radial_out", r_in + t, (z0, z1))?;
                pieces.push((
                    Node::Diff(Box::new(c_out), vec![c_in]),
                    [0, 0, 0],
                    "radial".to_string(),
                    PmlRole::RadialShell,
                ));
            }
            if min_cap_active {
                let cap = add_cyl(cap_min_name, r_in, (z0 - t, z0))?;
                pieces.push((cap, [0, 0, -1], cap_min_name.to_string(), PmlRole::EndCap));
            }
            if max_cap_active {
                let cap = add_cyl(cap_max_name, r_in, (z1, z1 + t))?;
                pieces.push((cap, [0, 0, 1], cap_max_name.to_string(), PmlRole::EndCap));
            }
            if radial_active && min_cap_active {
                let tag = format!("radial_{cap_min_name}");
                let c_in = add_cyl(&format!("{tag}_in"), r_in, (z0 - t, z0))?;
                let c_out = add_cyl(&format!("{tag}_out"), r_in + t, (z0 - t, z0))?;
                pieces.push((Node::Diff(Box::new(c_out), vec![c_in]), [0, 0, -1], tag, PmlRole::CornerAnnulus));
            }
            if radial_active && max_cap_active {
                let tag = format!("radial_{cap_max_name}");
                let c_in = add_cyl(&format!("{tag}_in"), r_in, (z1, z1 + t))?;
                let c_out = add_cyl(&format!("{tag}_out"), r_in + t, (z1, z1 + t))?;
                pieces.push((Node::Diff(Box::new(c_out), vec![c_in]), [0, 0, 1], tag, PmlRole::CornerAnnulus));
            }
        } else {
            // side combinations: fewer sides first (faces, then edges, then corners); deterministic order
            let mut combos: Vec<[i8; 3]> = vec![];
            let total = 3usize.pow(dim as u32);
            for code in 0..total {
                let mut c = [0i8; 3];
                let mut k = code;
                for ci in c.iter_mut().take(dim) {
                    *ci = (k % 3) as i8 - 1;
                    k /= 3;
                }
                let ok = c != [0, 0, 0]
                    && (0..dim).all(|a| {
                        c[a] == 0 || sel.contains(&if c[a] < 0 { all[2 * b.perm[a]] } else { all[2 * b.perm[a] + 1] })
                    });
                if ok {
                    combos.push(c);
                }
            }
            combos.sort_by_key(|c| {
                let n = c.iter().filter(|&&x| x != 0).count();
                let single = (0..dim).find(|&a| c[a] != 0).map_or(0, |a| 2 * a + (c[a] > 0) as usize);
                (n, if n == 1 { single } else { 0 }, (0..dim).rev().map(|a| c[a] + 1).collect::<Vec<_>>())
            });
            for c in &combos {
                let rng = |k: usize| match c[k] {
                    -1 => (win.lo[k] - t, win.lo[k]),
                    0 => (win.lo[k], win.hi[k]),
                    _ => (win.hi[k], win.hi[k] + t),
                };
                let mut toks: Vec<(usize, String)> = (0..dim)
                    .filter(|&a| c[a] != 0)
                    .map(|a| {
                        (b.perm[a], format!("{}{}", ["x", "y", "z"][b.perm[a]], if c[a] < 0 { "min" } else { "max" }))
                    })
                    .collect();
                toks.sort();
                let piece = toks.into_iter().map(|t| t.1).collect::<Vec<_>>().join("_");
                let (x, y) = (rng(0), rng(1));
                let (style, z) = if dim == 3 { (Style::Box, rng(2)) } else { (Style::Plain, (0.0, 0.0)) };
                let prim = Prim::new_styled(
                    f.id,
                    format!("{}[{piece}]", f.name),
                    LShape::Rect { lo: [x.0, y.0], hi: [x.1, y.1] },
                    Xf2::ID,
                    true,
                    style,
                    z,
                    b.perm[2],
                )?;
                b.prims.push(Arc::new(prim));
                let nz = c.iter().filter(|&&x| x != 0).count();
                let role = if dim == 2 && resolved_coord == PmlCoordKind::Cylindrical {
                    match (c[0], c[1]) {
                        (1, 0) => PmlRole::RadialShell,
                        (0, _) => PmlRole::EndCap,
                        _ => PmlRole::CornerAnnulus,
                    }
                } else if dim == 2 {
                    if nz == 1 {
                        PmlRole::Face
                    } else {
                        PmlRole::Corner
                    }
                } else {
                    match nz {
                        1 => PmlRole::Face,
                        2 => PmlRole::Edge,
                        _ => PmlRole::Corner,
                    }
                };
                pieces.push((Node::Prim(b.prims.len() - 1), *c, piece, role));
            }
        }
        let mut out: Vec<RegionX> = vec![];
        let pad_bb: Vec<Aabb> = pieces.iter().map(|(n, _, _, _)| n.bbox(&b.prims)).collect();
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
            let all_pieces: Vec<Node> = pieces.iter().map(|p| p.0.clone()).collect();
            let mut phys = r.clone();
            phys.expr = Node::Diff(Box::new(r.expr.clone()), all_pieces);
            out.push(phys);
            for ((node, c, piece, role), bb) in pieces.iter().zip(&pad_bb) {
                if !eb.overlaps(bb) {
                    continue;
                }
                out.push(RegionX {
                    name: format!("{}.pml_{piece}", r.name),
                    kind: RegionKind::Pml,
                    feature: r.feature,
                    pinned_id: None,
                    expr: Node::Inter(vec![r.expr.clone(), node.clone()]),
                    parent: Some(r.name.clone()),
                    pml: Some(PmlInfo {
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
                        r_in,
                        z_range,
                        layer_grading: lg,
                        role: *role,
                    }),
                });
            }
        }
        rx = out;
    }
    // normalise, then drop primitives that no region, sheet, imprint, or split wire refers to any more
    let mut prims = b.prims;
    let mut imprints = b.imprints;
    for r in &mut rx {
        r.expr = std::mem::replace(&mut r.expr, Node::Empty).simplify(&prims);
    }
    for s in &mut sheets {
        s.expr = std::mem::replace(&mut s.expr, Node::Empty).simplify(&prims);
    }
    sheets.retain(|s| s.expr != Node::Empty);
    for imp in &mut imprints {
        imp.target = std::mem::replace(&mut imp.target, Node::Empty).simplify(&prims);
        imp.tool = std::mem::replace(&mut imp.tool, Node::Empty).simplify(&prims);
    }
    imprints.retain(|imp| imp.target != Node::Empty && imp.tool != Node::Empty);
    let mut used = vec![false; prims.len()];
    let mut leaves = vec![];
    for r in &rx {
        r.expr.leaves(&mut leaves);
    }
    for s in &sheets {
        s.expr.leaves(&mut leaves);
    }
    for imp in &imprints {
        imp.target.leaves(&mut leaves);
        imp.tool.leaves(&mut leaves);
    }
    for (_, wps) in &split_wires {
        leaves.extend(wps.iter().copied());
    }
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
    for r in &mut rx {
        r.expr.remap(&map);
    }
    for s in &mut sheets {
        s.expr.remap(&map);
    }
    for imp in &mut imprints {
        imp.target.remap(&map);
        imp.tool.remap(&map);
    }
    for (_, wps) in &mut split_wires {
        wps.retain_mut(|w| {
            let nw = map[*w];
            if nw != usize::MAX {
                *w = nw;
                true
            } else {
                false
            }
        });
    }
    let prims = kept;
    let bounds = model_box(&prims);
    Ok(Scene {
        dim: list.dim,
        env,
        prims,
        regions: rx,
        sheets,
        imprints,
        generated_regions,
        split_wires,
        pins: pins.clone(),
        bounds,
        warnings,
        naming: *naming,
        axis,
        auto_tags,
        outward_pmls,
        bvh3: OnceLock::new(),
    })
}

fn sphere_matches_win(cw: V3, rw: f64, win: &Aabb, tol: f64) -> bool {
    let sb = Aabb::new(sub3(cw, [rw; 3]), add3(cw, [rw; 3]));
    (0..3).all(|k| {
        win.lo[k] >= sb.lo[k] - tol
            && win.hi[k] <= sb.hi[k] + tol
            && ((sb.lo[k] - win.lo[k]).abs() <= tol || (cw[k] - win.lo[k]).abs() <= tol)
            && ((sb.hi[k] - win.hi[k]).abs() <= tol || (cw[k] - win.hi[k]).abs() <= tol)
            && ((sb.lo[k] - win.lo[k]).abs() <= tol || (sb.hi[k] - win.hi[k]).abs() <= tol)
    })
}

/// Auto-detects the canonical coordinate system (`Cartesian`, `Cylindrical`, `Spherical`) and reference parameters
/// `(center, axis, r_in, z_range, curved_outer)` in the internal sweep frame from the window/host primitives.
fn detect_pml_shape(
    dim: usize,
    win: &Aabb,
    leaves: &[usize],
    prims: &[Arc<Prim>],
    tol: f64,
) -> (PmlCoordKind, [f64; 3], [f64; 3], f64, [f64; 2], bool) {
    if dim == 3 {
        // 1. Check for outer 3D Sphere host (full or symmetry-cut half/quarter/octant)
        for &li in leaves {
            if let Some(Body::Sphere { c, r }) = prims[li].body {
                if sphere_matches_win(c, r, win, tol) {
                    return (PmlCoordKind::Spherical, c, [0.0, 0.0, 1.0], r, [c[2] - r, c[2] + r], true);
                }
            }
        }
        // 2. Check for outer 3D Cylinder host (or stack of coaxial cylinders)
        let mut outer_cyl: Option<(V2, f64)> = None;
        let mut has_outer_rect = false;
        for &li in leaves {
            let p = &prims[li];
            if p.aux {
                continue;
            }
            match &p.shape {
                LShape::Circle { c, r } => {
                    let c_uv = p.xf.apply(*c);
                    let r_uv = *r * p.xf.scale();
                    if (c_uv[0] - r_uv - win.lo[0]).abs() <= tol
                        && (c_uv[0] + r_uv - win.hi[0]).abs() <= tol
                        && (c_uv[1] - r_uv - win.lo[1]).abs() <= tol
                        && (c_uv[1] + r_uv - win.hi[1]).abs() <= tol
                    {
                        outer_cyl = Some((c_uv, r_uv));
                    }
                }
                LShape::Rect { .. } | LShape::Rounded { .. } | LShape::Poly { .. } => {
                    let pb = p.bbox3();
                    if (pb.lo[0] - win.lo[0]).abs() <= tol
                        && (pb.hi[0] - win.hi[0]).abs() <= tol
                        && (pb.lo[1] - win.lo[1]).abs() <= tol
                        && (pb.hi[1] - win.hi[1]).abs() <= tol
                    {
                        has_outer_rect = true;
                    }
                }
                _ => {}
            }
        }
        if let Some((c_uv, r_uv)) = outer_cyl {
            if !has_outer_rect {
                return (
                    PmlCoordKind::Cylindrical,
                    [c_uv[0], c_uv[1], 0.5 * (win.lo[2] + win.hi[2])],
                    [0.0, 0.0, 1.0],
                    r_uv,
                    [win.lo[2], win.hi[2]],
                    true,
                );
            }
        }
        return (PmlCoordKind::Cartesian, win.center(), [0.0, 0.0, 1.0], 0.0, [win.lo[2], win.hi[2]], false);
    }

    // 2D model: internal frame `(u, v)` is world `(x, z)`
    let mut outer_circle: Option<(V2, f64)> = None;
    let mut has_outer_rect = false;
    for &li in leaves {
        let p = &prims[li];
        if p.aux {
            continue;
        }
        match &p.shape {
            LShape::Circle { c, r } => {
                let c_uv = p.xf.apply(*c);
                let r_uv = *r * p.xf.scale();
                let full_match = (c_uv[0] - r_uv - win.lo[0]).abs() <= tol
                    && (c_uv[0] + r_uv - win.hi[0]).abs() <= tol
                    && (c_uv[1] - r_uv - win.lo[1]).abs() <= tol
                    && (c_uv[1] + r_uv - win.hi[1]).abs() <= tol;
                let semi_match = c_uv[0].abs() <= tol
                    && win.lo[0].abs() <= tol
                    && (r_uv - win.hi[0]).abs() <= tol
                    && (c_uv[1] - r_uv - win.lo[1]).abs() <= tol
                    && (c_uv[1] + r_uv - win.hi[1]).abs() <= tol;
                if full_match || semi_match {
                    outer_circle = Some((c_uv, r_uv));
                }
            }
            LShape::Rect { .. } | LShape::Rounded { .. } | LShape::Poly { .. } => {
                let pb = p.bbox3();
                // An intersecting half-plane bounding box `[0, R_in]` used to clip a semicircle has corners outside the circle;
                // only treat a Rect/Poly as the outer boundary if no Circle matches or if it is the sole outer shape.
                if outer_circle.is_none()
                    && (pb.lo[0] - win.lo[0]).abs() <= tol
                    && (pb.hi[0] - win.hi[0]).abs() <= tol
                    && (pb.lo[1] - win.lo[1]).abs() <= tol
                    && (pb.hi[1] - win.hi[1]).abs() <= tol
                {
                    has_outer_rect = true;
                }
            }
            _ => {}
        }
    }
    if let Some((c_uv, r_uv)) = outer_circle {
        // Check if a rect with larger or equal area was painted AFTER the circle to overwrite the outer boundary
        let _ = has_outer_rect;
        if c_uv[0].abs() <= tol && win.lo[0] >= -tol {
            // 2D axisymmetric semicircle centered at x = 0 in x >= 0 -> Spherical
            return (
                PmlCoordKind::Spherical,
                [0.0, c_uv[1], 0.0],
                [0.0, 1.0, 0.0],
                r_uv,
                [c_uv[1] - r_uv, c_uv[1] + r_uv],
                true,
            );
        } else {
            // 2D full circle or off-axis circle -> Cylindrical
            return (
                PmlCoordKind::Cylindrical,
                [c_uv[0], c_uv[1], 0.0],
                [0.0, 0.0, 1.0],
                r_uv,
                [c_uv[1] - r_uv, c_uv[1] + r_uv],
                true,
            );
        }
    }
    (PmlCoordKind::Cartesian, win.center(), [0.0, 0.0, 1.0], 0.0, [win.lo[1], win.hi[1]], false)
}

/// Lower corner of the non-auxiliary primitives along an axis.
fn scene_lo(prims: &[Arc<Prim>], axis: usize) -> f64 {
    let m = prims.iter().filter(|p| !p.aux).fold(Aabb::EMPTY, |a, p| a.union(&p.bbox3()));
    if m.is_empty() {
        0.0
    } else {
        m.lo[axis]
    }
}

// ============================================================================
// World-Frame Posed 3D Scene (`Plc3Scene`), `needs_plc3`, & `build_plc3_scene`
// ============================================================================

/// World-frame 3D CSG scene over posed [`Prim3`] solids, [`RegionX`] painter layers,
/// posed [`crate::plc3::SheetSpec`] sheets, imprints, half-space cuts, and [`OutwardPmlSpec`] absorbing specs.
#[derive(Debug)]
pub struct Plc3Scene {
    pub dim: u8,
    pub env: Env,
    pub prims3: Vec<Prim3>,
    pub prim_taper_rad: Vec<f64>,
    pub regions: Vec<RegionX>,
    pub sheets: Vec<crate::plc3::SheetSpec>,
    pub imprints: Vec<ImprintSpec3>,
    pub generated_regions: BTreeSet<usize>,
    pub cuts: Vec<([f64; 3], f64, Keep, FeatureId, String)>,
    pub pins: Vec<LabelPin>,
    pub bounds: Aabb,
    pub warnings: Vec<String>,
    pub naming: NameScheme,
    pub axis: usize,
    pub auto_tags: Vec<(FeatureId, String, String)>,
    pub outward_pmls: Vec<OutwardPmlSpec>,
    pub bvh3: OnceLock<AabbBvh3>,
}

/// An evaluated 3D imprint (`Op::Imprint`) embedded conformally onto `target` in [`Plc3Scene`].
#[derive(Clone, Debug)]
pub struct ImprintSpec3 {
    pub name: String,
    pub feature: FeatureId,
    pub target: Node,
    pub tool: Node,
    pub tool_is_lamina: bool,
    pub tool_prims: Vec<usize>,
}

impl Plc3Scene {
    pub fn prim_bvh(&self) -> &AabbBvh3 {
        self.bvh3.get_or_init(|| {
            let boxes: Vec<Bbox3> = self
                .prims3
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if p.bbox.is_empty() {
                        return Bbox3::EMPTY;
                    }
                    let taper = self.prim_taper_rad.get(i).copied().unwrap_or(0.0);
                    if taper < 0.0 {
                        if let SolidGeom::Prism { z, .. } = &p.solid {
                            let flare = ((z.1 - z.0).abs() * (-taper).tan()) * p.pose.scale;
                            return Bbox3::from_aabb(&p.bbox.pad(flare));
                        }
                    }
                    Bbox3::from_aabb(&p.bbox)
                })
                .collect();
            AabbBvh3::build(boxes)
        })
    }

    fn prim_contains(&self, idx: usize, p_world: V3) -> bool {
        let p = &self.prims3[idx];
        let taper = self.prim_taper_rad.get(idx).copied().unwrap_or(0.0);
        if taper != 0.0 {
            if let SolidGeom::Prism { shape, xf, z, axis, .. } = &p.solid {
                let q = p.pose.inv_apply(p_world);
                let (zlo, zhi) = (z.0.min(z.1), z.0.max(z.1));
                if q[2] < zlo || q[2] > zhi {
                    return false;
                }
                let off_z = (q[2] - zlo) * taper.tan();
                if let Ok(pr2) = Prim::new_styled(
                    p.feature,
                    String::new(),
                    shape.clone(),
                    *xf,
                    true,
                    Style::Plain,
                    (0.0, 0.0),
                    *axis,
                ) {
                    return pr2.sdf([q[0], q[1]]) < -off_z;
                }
            }
        }
        p.sdf(p_world) < 0.0
    }

    pub fn region_of(&self, bit: &dyn Fn(usize) -> bool) -> Option<usize> {
        for (i, r) in self.regions.iter().enumerate().rev() {
            if r.expr.eval(bit) {
                return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) { None } else { Some(i) };
            }
        }
        None
    }

    /// World-frame point classification (painter rule; holes, voids, and thick-sheet cavities return `None`).
    pub fn classify(&self, p_world: V3) -> Option<usize> {
        if self.regions.is_empty() || self.prims3.is_empty() {
            return None;
        }
        let pad = 1e-9 * self.bounds.diagonal().max(1.0);
        let mut hits: Vec<usize> = Vec::new();
        self.prim_bvh().query_point(p_world, pad, |id| {
            let idx = id as usize;
            if self.prim_contains(idx, p_world) {
                hits.push(idx);
            }
        });
        hits.sort_unstable();
        let reg = self.region_of(&|i| hits.binary_search(&i).is_ok())?;
        // Check if `p_world` lies inside a finite-thickness sheet conductor cavity (`[z_local, z_local + thickness]`).
        for sh in &self.sheets {
            if sh.thickness <= 0.0 {
                continue;
            }
            let q = sh.pose.inv_apply(p_world);
            if q[2] > sh.z_local && q[2] < sh.z_local + sh.thickness {
                let src: &[Prim3] = if sh.prims.is_empty() { &self.prims3 } else { &sh.prims };
                let in_sh = sh.expr.eval(&|pidx| {
                    let Some(lp) = src.get(pidx) else { return false };
                    let SolidGeom::Prism { shape, xf, axis, .. } = &lp.solid else { return false };
                    let ql = lp.pose.inv_apply(p_world);
                    Prim::new_styled(
                        lp.feature,
                        String::new(),
                        shape.clone(),
                        *xf,
                        true,
                        Style::Plain,
                        (0.0, 0.0),
                        *axis,
                    )
                    .is_ok_and(|pr2| pr2.sdf([ql[0], ql[1]]) < 0.0)
                });
                if in_sh {
                    return None;
                }
            }
        }
        Some(reg)
    }

    /// Returns `(material_name, hole_name)` for each `Material` region that appears after a `Hole`
    /// region in painter order and actually paints over part of that hole instead of subtracting it.
    pub fn find_filled_hole_overlaps(&self) -> Vec<(String, String)> {
        collect_filled_hole_overlaps(
            self.dim,
            &self.regions,
            &|i| self.prims3.get(i).map_or(Aabb::EMPTY, |p| p.bbox),
            &|p_world, hi, mi| {
                if self.prims3.is_empty() {
                    return false;
                }
                let pad = 1e-9 * self.bounds.diagonal().max(1.0);
                let mut hits: Vec<usize> = Vec::new();
                self.prim_bvh().query_point(p_world, pad, |id| {
                    let idx = id as usize;
                    if self.prim_contains(idx, p_world) {
                        hits.push(idx);
                    }
                });
                hits.sort_unstable();
                let bit = |i: usize| hits.binary_search(&i).is_ok();
                self.regions[hi].expr.eval(&bit) && self.region_of(&bit) == Some(mi)
            },
        )
    }

    /// Conservative world-frame unsigned distance bound capped at `margin`.
    pub fn sdf_bound(&self, p_world: V3, margin: f64) -> f64 {
        if margin <= 0.0 || self.prims3.is_empty() {
            return margin;
        }
        let pad = margin + 1e-9 * self.bounds.diagonal().max(1.0);
        let mut best = margin;
        self.prim_bvh().query_point(p_world, pad, |id| {
            let idx = id as usize;
            let q = &self.prims3[idx];
            if !q.aux {
                let taper = self.prim_taper_rad.get(idx).copied().unwrap_or(0.0);
                if taper != 0.0 {
                    // Safe conservative bound for tapered curved/contour extrude: 0 inside/near wall.
                    best = 0.0;
                } else {
                    best = best.min(q.sdf(p_world).abs());
                }
            }
        });
        best
    }

    /// Converts metadata and bounding boxes into a compatible world-frame `Scene` (`axis = 2`).
    pub fn to_scene(&self) -> Scene {
        let prims: Vec<Arc<Prim>> = self
            .prims3
            .iter()
            .map(|p3| {
                let b = if p3.bbox.is_empty() { Aabb::new([0.0, 0.0, 0.0], [1e-9, 1e-9, 1e-9]) } else { p3.bbox };
                let rings = plc3_rings_of_box(
                    [b.lo[0], b.lo[1], b.lo[2]],
                    [b.hi[0].max(b.lo[0] + 1e-15), b.hi[1].max(b.lo[1] + 1e-15), b.hi[2].max(b.lo[2] + 1e-15)],
                );
                Arc::new(Prim::new_poly(p3.feature, p3.name.clone(), Poly3::new(rings), p3.aux))
            })
            .collect();
        Scene {
            dim: self.dim,
            env: self.env.clone(),
            prims,
            regions: self.regions.clone(),
            sheets: Vec::new(),
            imprints: Vec::new(),
            generated_regions: self.generated_regions.clone(),
            split_wires: Vec::new(),
            pins: self.pins.clone(),
            bounds: self.bounds,
            warnings: self.warnings.clone(),
            naming: self.naming,
            axis: 2,
            auto_tags: self.auto_tags.clone(),
            outward_pmls: self.outward_pmls.clone(),
            bvh3: OnceLock::new(),
        }
    }
}

fn axis_pose_3d(axis: usize) -> Pose3 {
    let pm = axis_perm(axis);
    let mut axes = [[0.0; 3]; 3];
    for i in 0..3 {
        axes[i][pm[i]] = 1.0;
    }
    Pose3 { origin: [0.0; 3], axes, scale: 1.0 }
}

fn plc3_rings_of_box(lo: V3, hi: V3) -> Vec<(Vec<V3>, String)> {
    let c = |x: usize, y: usize, z: usize| [[lo[0], hi[0]][x], [lo[1], hi[1]][y], [lo[2], hi[2]][z]];
    vec![
        (vec![c(0, 0, 0), c(0, 1, 0), c(1, 1, 0), c(1, 0, 0)], "zmin".into()),
        (vec![c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)], "zmax".into()),
        (vec![c(0, 0, 0), c(1, 0, 0), c(1, 0, 1), c(0, 0, 1)], "ymin".into()),
        (vec![c(0, 1, 0), c(0, 1, 1), c(1, 1, 1), c(1, 1, 0)], "ymax".into()),
        (vec![c(0, 0, 0), c(0, 0, 1), c(0, 1, 1), c(0, 1, 0)], "xmin".into()),
        (vec![c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)], "xmax".into()),
    ]
}

fn node_bbox3(n: &Node, prims: &[Prim3]) -> Aabb {
    match n {
        Node::Empty => Aabb::EMPTY,
        Node::Prim(i) => prims.get(*i).map_or(Aabb::EMPTY, |p| p.bbox),
        Node::Union(v) => v.iter().fold(Aabb::EMPTY, |a, x| a.union(&node_bbox3(x, prims))),
        Node::Inter(v) => {
            let mut r: Option<Aabb> = None;
            for x in v {
                let b = node_bbox3(x, prims);
                r = Some(match r {
                    None => b,
                    Some(a) => Aabb {
                        lo: [0, 1, 2].map(|k| a.lo[k].max(b.lo[k])),
                        hi: [0, 1, 2].map(|k| a.hi[k].min(b.hi[k])),
                    },
                });
            }
            r.unwrap_or(Aabb::EMPTY)
        }
        Node::Diff(a, _) => node_bbox3(a, prims),
    }
}

/// Checks whether `stack::build` can evaluate `scene`'s curved bodies without hitting a LayerStack limitation.
fn stack_can_place_curved_bodies(scene: &Scene) -> bool {
    let diag = scene.bounds.diagonal();
    if !diag.is_finite() || diag <= 0.0 {
        return true;
    }
    let band = crate::arrange::GRAZE_K * 1e-9 * diag;
    let prims = &scene.prims;

    // 1. Check curved boolean clashes (`Diff(curved, flat)` or `Inter` mixing curved + flat or overlapping curved).
    fn split_cf(n: &Node, prims: &[Arc<Prim>], curved: &mut Vec<usize>, flat: &mut Vec<usize>) {
        let mut lv = Vec::new();
        n.leaves(&mut lv);
        for i in lv {
            if prims[i].is_curved_solid() {
                curved.push(i);
            } else {
                flat.push(i);
            }
        }
    }
    let clash_cf = |curved: &[usize], flat: &[usize]| -> bool {
        curved.iter().any(|&c| {
            let cb = prims[c].bbox3();
            flat.iter().any(|&f| prims[f].bbox3().overlaps(&cb))
        })
    };
    let clash_cc = |ca: &[usize], cb: &[usize]| -> bool {
        ca.iter().any(|&a| {
            cb.iter().any(|&b| {
                if a == b {
                    return false;
                }
                match (prims[a].body, prims[b].body) {
                    (Some(Body::Sphere { c: c1, r: r1 }), Some(Body::Sphere { c: c2, r: r2 })) => {
                        let d = norm3(sub3(c1, c2));
                        !(d > r1 + r2 + band || d + r1.min(r2) < r1.max(r2) - band)
                    }
                    _ => prims[a].bbox3().pad(band).overlaps(&prims[b].bbox3()),
                }
            })
        })
    };
    fn has_bad_bool(
        n: &Node,
        prims: &[Arc<Prim>],
        clash_cf: &dyn Fn(&[usize], &[usize]) -> bool,
        clash_cc: &dyn Fn(&[usize], &[usize]) -> bool,
    ) -> bool {
        match n {
            Node::Empty | Node::Prim(_) => false,
            Node::Union(v) => v.iter().any(|x| has_bad_bool(x, prims, clash_cf, clash_cc)),
            Node::Diff(a, b) => {
                let (mut ca, mut fa, mut cb, mut fb) = (vec![], vec![], vec![], vec![]);
                split_cf(a, prims, &mut ca, &mut fa);
                b.iter().for_each(|x| split_cf(x, prims, &mut cb, &mut fb));
                if clash_cf(&ca, &fb) || clash_cc(&ca, &cb) {
                    return true;
                }
                has_bad_bool(a, prims, clash_cf, clash_cc)
                    || b.iter().any(|x| has_bad_bool(x, prims, clash_cf, clash_cc))
            }
            Node::Inter(v) => {
                let parts: Vec<(Vec<usize>, Vec<usize>)> = v
                    .iter()
                    .map(|x| {
                        let (mut c, mut f) = (vec![], vec![]);
                        split_cf(x, prims, &mut c, &mut f);
                        (c, f)
                    })
                    .collect();
                for i in 0..parts.len() {
                    for j in 0..parts.len() {
                        if i != j && (clash_cf(&parts[i].0, &parts[j].1) || clash_cc(&parts[i].0, &parts[j].0)) {
                            return true;
                        }
                    }
                }
                v.iter().any(|x| has_bad_bool(x, prims, clash_cf, clash_cc))
            }
        }
    }
    if scene.regions.iter().any(|r| has_bad_bool(&r.expr, prims, &clash_cf, &clash_cc)) {
        return false;
    }

    // 2. Standalone non-sphere curved body without prismatic host (`raws.is_empty() && !has_sphere_host`).
    let has_prismatic = prims.iter().any(|p| !p.is_curved_solid() && p.z.1 > p.z.0);
    let has_sphere = prims.iter().any(|p| matches!(p.body, Some(Body::Sphere { .. })));
    if !has_prismatic && !has_sphere {
        return false;
    }

    // 3. Collect curved bodies and check pairwise clearance (`add_bodies`).
    let curved_indices: Vec<usize> = (0..prims.len()).filter(|&i| prims[i].is_curved_solid()).collect();
    for (ai, &ia) in curved_indices.iter().enumerate() {
        let ba = prims[ia].bbox3();
        for &ib in &curved_indices[ai + 1..] {
            let bb = prims[ib].bbox3();
            let ok = match (prims[ia].body, prims[ib].body) {
                (Some(Body::Sphere { c: c1, r: r1 }), Some(Body::Sphere { c: c2, r: r2 })) => {
                    let d = norm3(sub3(c1, c2));
                    d > r1 + r2 + band || d + r1.min(r2) < r1.max(r2) - band
                }
                _ => !ba.pad(band).overlaps(&bb),
            };
            if !ok {
                return false;
            }
        }
    }

    // 4. Check curved bodies against all non-curved primitives and sheets.
    let corners_inside_sphere = |bb: Aabb, sc: V3, sr: f64| -> bool {
        if sr <= band {
            return false;
        }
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

    for &ia in &curved_indices {
        let cp = &prims[ia];
        let cb = cp.bbox3();
        match cp.body {
            Some(Body::Sphere { c, r }) => {
                // Check sheets
                for sh in &scene.sheets {
                    let sb = sh.expr.bbox(prims);
                    let sheet_bb = Aabb::new(
                        [sb.lo[0], sb.lo[1], sh.z - sh.etch_depth],
                        [sb.hi[0], sb.hi[1], sh.z + sh.thickness],
                    );
                    if cb.pad(band).overlaps(&sheet_bb) && !corners_inside_sphere(sheet_bb, c, r) {
                        return false;
                    }
                }
                // Check non-curved prim caps and lateral walls
                for (fi, fp) in prims.iter().enumerate() {
                    if fi == ia || fp.is_curved_solid() {
                        continue;
                    }
                    let fb = fp.bbox3();
                    if !cb.pad(band).overlaps(&fb) {
                        continue;
                    }
                    if corners_inside_sphere(fb, c, r) {
                        continue;
                    }
                    // Sphere must lie strictly inside `fp` clear of its z-caps and lateral walls by `> band`.
                    let (zlo, zhi) = (fp.z.0.min(fp.z.1), fp.z.0.max(fp.z.1));
                    if c[2] - r <= zlo + band || c[2] + r >= zhi - band {
                        return false;
                    }
                    if fp.sdf([c[0], c[1]]) >= -(r + band) {
                        return false;
                    }
                }
            }
            _ => {
                // Non-sphere curved solid (`Torus`, `Cone`, `Revolve`): `cb.pad(band)` must not touch any flat face or sheet.
                for sh in &scene.sheets {
                    let sb = sh.expr.bbox(prims);
                    let sheet_bb = Aabb::new(
                        [sb.lo[0], sb.lo[1], sh.z - sh.etch_depth],
                        [sb.hi[0], sb.hi[1], sh.z + sh.thickness],
                    );
                    if cb.pad(band).overlaps(&sheet_bb) {
                        return false;
                    }
                }
                for (fi, fp) in prims.iter().enumerate() {
                    if fi == ia || fp.is_curved_solid() {
                        continue;
                    }
                    let fb = fp.bbox3();
                    if !cb.pad(band).overlaps(&fb) {
                        continue;
                    }
                    let (zlo, zhi) = (fp.z.0.min(fp.z.1), fp.z.0.max(fp.z.1));
                    if cb.lo[2] <= zlo + band || cb.hi[2] >= zhi - band {
                        return false;
                    }
                    // All 4 XY bbox corners must lie strictly inside `fp` by `> band`, and no 2D edge of `fp` may overlap `cb`.
                    for &qx in &[cb.lo[0], cb.hi[0]] {
                        for &qy in &[cb.lo[1], cb.hi[1]] {
                            if fp.sdf([qx, qy]) >= -band {
                                return false;
                            }
                        }
                    }
                    let pad_xy =
                        Aabb::new([cb.lo[0] - band, cb.lo[1] - band, 0.0], [cb.hi[0] + band, cb.hi[1] + band, 0.0]);
                    let seg_hits_pad = |g: &DGeom| -> bool {
                        let bb = match *g {
                            DGeom::Line { p0, p1 } => Aabb::new(
                                [p0[0].min(p1[0]), p0[1].min(p1[1]), 0.0],
                                [p0[0].max(p1[0]), p0[1].max(p1[1]), 0.0],
                            ),
                            DGeom::Arc { c, r, .. } => Aabb::new([c[0] - r, c[1] - r, 0.0], [c[0] + r, c[1] + r, 0.0]),
                            DGeom::Ell { c, a, b, .. } | DGeom::EllArc { c, a, b, .. } => {
                                let rm = a.max(b);
                                Aabb::new([c[0] - rm, c[1] - rm, 0.0], [c[0] + rm, c[1] + rm, 0.0])
                            }
                            DGeom::QuadBezier { p0, p1, p2 } => {
                                let lo = [p0[0].min(p1[0]).min(p2[0]), p0[1].min(p1[1]).min(p2[1]), 0.0];
                                let hi = [p0[0].max(p1[0]).max(p2[0]), p0[1].max(p1[1]).max(p2[1]), 0.0];
                                Aabb::new(lo, hi)
                            }
                            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                                let lo = [
                                    p0[0].min(p1[0]).min(p2[0]).min(p3[0]),
                                    p0[1].min(p1[1]).min(p2[1]).min(p3[1]),
                                    0.0,
                                ];
                                let hi = [
                                    p0[0].max(p1[0]).max(p2[0]).max(p3[0]),
                                    p0[1].max(p1[1]).max(p2[1]).max(p3[1]),
                                    0.0,
                                ];
                                Aabb::new(lo, hi)
                            }
                        };
                        bb.overlaps(&pad_xy)
                    };
                    if fp.segs.iter().any(|s| seg_hits_pad(&s.geom)) {
                        return false;
                    }
                }
            }
        }
    }

    true
}

/// Semantic classifier returning `true` when a 3D `FeatureList` requires the general Option 1.5
/// `build_plc3_scene` + `plc3` pipeline rather than `LayerStack` or pure-polyhedral `planar`.
pub fn needs_plc3(list: &FeatureList) -> bool {
    if list.dim != 3 || list.validate().is_err() {
        return false;
    }
    let mut env = Env::default();
    for p in &list.params {
        let Ok(v) = env.eval(&p.value, "") else {
            return false;
        };
        if !v.is_finite() {
            return false;
        }
        env.vars.push((p.name.clone(), v));
    }

    let Some(ov_pos) = list.features.iter().position(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) else {
        return false;
    };
    let Op::Overlay { regions, .. } = &list.features[ov_pos].op else {
        return false;
    };

    // Collect reachable active features from Overlay regions, Sheets, and post-Overlay Pml windows.
    let by_id: BTreeMap<FeatureId, &Feature> = list.features.iter().map(|f| (f.id, f)).collect();
    let mut reachable: BTreeSet<FeatureId> = BTreeSet::new();
    let mut stack: Vec<(FeatureId, usize)> = Vec::new();
    for r in regions {
        stack.push((r.input, 0));
    }
    let mut has_active_sheet = false;
    let mut sheet_inputs: Vec<FeatureId> = Vec::new();
    for f in list.features.iter().filter(|f| !f.suppressed) {
        if let Op::Sheet { input, .. } = &f.op {
            has_active_sheet = true;
            sheet_inputs.push(*input);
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

    // Genuine validity errors (un-extruded 2D profile directly in Overlay, or 3D solid inside Sheet)
    // stay false so `build_scene` / `planar::build_scene` reports their standard diagnostic.
    fn is_3d_solid_tree(id: FeatureId, by_id: &BTreeMap<FeatureId, &Feature>, depth: usize) -> bool {
        if depth > 256 {
            return true;
        }
        let Some(&f) = by_id.get(&id) else {
            return true;
        };
        if f.suppressed {
            return true;
        }
        match &f.op {
            Op::Rect { .. }
            | Op::RoundedRect { .. }
            | Op::Circle { .. }
            | Op::Ellipse { .. }
            | Op::Polygon { .. }
            | Op::Polygons { .. }
            | Op::Contour { .. }
            | Op::Fillet2d { .. }
            | Op::Chamfer2d { .. }
            | Op::Offset2d { .. } => false,
            Op::Imprint { target, .. }
            | Op::Split { target, .. }
            | Op::Chamfer3d { target, .. }
            | Op::Fillet3d { target, .. }
            | Op::Shell { target, .. } => is_3d_solid_tree(*target, by_id, depth + 1),
            Op::Transform { input, .. } | Op::Pattern { input, .. } => is_3d_solid_tree(*input, by_id, depth + 1),
            Op::Union { ids } | Op::Intersect { ids } => ids.iter().all(|&c| is_3d_solid_tree(c, by_id, depth + 1)),
            Op::Difference { a, b } => {
                is_3d_solid_tree(*a, by_id, depth + 1) && b.iter().all(|&c| is_3d_solid_tree(c, by_id, depth + 1))
            }
            _ => true,
        }
    }
    for r in regions {
        if !is_3d_solid_tree(r.input, &by_id, 0) {
            return false;
        }
    }

    // 0. General 3D Bishop sweeps and smooth C1/C2 lofts always use Option 1.5 plc3.
    let has_sweep_or_loft = list
        .features
        .iter()
        .filter(|f| !f.suppressed && reachable.contains(&f.id))
        .any(|f| matches!(f.op, Op::Sweep { .. } | Op::Loft { .. }));
    if has_sweep_or_loft {
        return true;
    }

    // 0b. 3D non-destructive Imprint / Split / Chamfer3d / Fillet3d / Shell / ImportPlc always route through Option 1.5 plc3.
    let has_imprint_or_split = list.features.iter().filter(|f| !f.suppressed && reachable.contains(&f.id)).any(|f| {
        matches!(
            f.op,
            Op::Imprint { .. }
                | Op::Split { .. }
                | Op::Chamfer3d { .. }
                | Op::Fillet3d { .. }
                | Op::Shell { .. }
                | Op::ImportPlc { .. }
        )
    });
    if has_imprint_or_split {
        return true;
    }

    // 0c. Partial, shifted-start, or curved-profile Revolves always route through plc3.
    let has_advanced_revolve = list.features.iter().filter(|f| !f.suppressed && reachable.contains(&f.id)).any(|f| {
        if let Op::Revolve { profile, angle_deg, start_deg, .. } = &f.op {
            let angle_ok =
                env.eval(angle_deg, "").ok().is_some_and(|a| a.is_finite() && a > 0.0 && (a - 360.0).abs() <= 1e-10);
            let start_ok = env.eval(start_deg, "").ok().is_some_and(|s| s.is_finite() && s.abs() <= 1e-10);
            let straight_prof = by_id
                .get(profile)
                .is_some_and(|pf| !pf.suppressed && matches!(pf.op, Op::Rect { .. } | Op::Polygon { .. }));
            !(angle_ok && start_ok && straight_prof)
        } else {
            false
        }
    });
    if has_advanced_revolve {
        return true;
    }

    // 1. Mixed sweep axes across reachable/active sweep features -> requires plc3!
    let Ok(sweep_ax) = stack_axis(list) else {
        return true;
    };

    // 2. Sheet with out-of-plane 3D transform (translate/mirror along sweep axis, or non-sweep rotate/polar).
    let mut sheet_stack: Vec<(FeatureId, usize)> = sheet_inputs.iter().map(|&id| (id, 0)).collect();
    let mut sheet_seen: BTreeSet<FeatureId> = BTreeSet::new();
    while let Some((id, depth)) = sheet_stack.pop() {
        if depth > 256 || !sheet_seen.insert(id) {
            continue;
        }
        let Some(&f) = by_id.get(&id) else {
            continue;
        };
        if f.suppressed {
            continue;
        }
        match &f.op {
            Op::Transform { input, steps } => {
                for s in steps {
                    match s {
                        TStep::Translate(v) => {
                            if env.eval(&v[sweep_ax], "").is_ok_and(|val| val.abs() > 1e-15) {
                                return true;
                            }
                        }
                        TStep::Mirror { axis, .. } if axis.index() == sweep_ax => return true,
                        TStep::Rotate { axis, deg, .. }
                            if axis.index() != sweep_ax
                                && env.eval(deg, "").is_ok_and(|d| (d.rem_euclid(360.0)).abs() > 1e-9) =>
                        {
                            return true;
                        }
                        _ => {}
                    }
                }
                sheet_stack.push((*input, depth + 1));
            }
            Op::Pattern { input, kind: PatternKind::Polar { axis, .. }, .. } if axis.index() != sweep_ax => {
                return true;
            }
            _ => {
                for c in f.op.inputs() {
                    sheet_stack.push((c, depth + 1));
                }
            }
        }
    }

    // 3. When `planar::needs_planar(list)` is true, check if any feature goes beyond pure-polyhedral `planar`.
    if crate::planar::needs_planar(list) {
        if has_active_sheet {
            return true;
        }
        let has_non_planar_geom =
            list.features.iter().filter(|f| !f.suppressed && reachable.contains(&f.id)).any(|f| match &f.op {
                Op::Cylinder { .. }
                | Op::Sphere { .. }
                | Op::Cone { .. }
                | Op::Torus { .. }
                | Op::Revolve { .. }
                | Op::Circle { .. }
                | Op::Ellipse { .. }
                | Op::RoundedRect { .. }
                | Op::Polygons { .. }
                | Op::Contour { .. }
                | Op::Fillet2d { .. }
                | Op::Chamfer2d { .. }
                | Op::Offset2d { .. } => true,
                Op::Extrude { profile, taper_deg: Some(t), .. } => {
                    if env.eval(t, "").is_ok_and(|tv| tv.abs() > 0.0) {
                        if let Some(&pf) = by_id.get(profile) {
                            if let Op::Polygon { pts, .. } = &pf.op {
                                let p2: Vec<V2> = pts
                                    .iter()
                                    .filter_map(|q| Some([env.eval(&q[0], "").ok()?, env.eval(&q[1], "").ok()?]))
                                    .collect();
                                if p2.len() == pts.len() && p2.len() >= 3 {
                                    let (ccw, _) = ccw_polygon(&p2, &vec![String::new(); p2.len()]);
                                    let n = ccw.len();
                                    let convex = (0..n).all(|i| {
                                        let e1 = sub2(ccw[(i + 1) % n], ccw[i]);
                                        let e2 = sub2(ccw[(i + 2) % n], ccw[(i + 1) % n]);
                                        cross2(e1, e2) >= -1e-12 * norm2(e1) * norm2(e2)
                                    });
                                    return !convex;
                                }
                            }
                        }
                    }
                    false
                }
                _ => false,
            });
        if has_non_planar_geom {
            return true;
        }
        return false;
    }

    // 4. Single-axis model with curved 3D bodies (`Sphere`, `Cone`, `Torus`, `Revolve`):
    // keep `LayerStack` when all curved bodies sit clear of flat faces and booleans; route to `plc3` otherwise!
    let has_curved_body = list
        .features
        .iter()
        .filter(|f| !f.suppressed && reachable.contains(&f.id))
        .any(|f| matches!(f.op, Op::Sphere { .. } | Op::Cone { .. } | Op::Torus { .. } | Op::Revolve { .. }));
    if has_curved_body {
        if has_active_sheet {
            return true;
        }
        let mut tmp_cache = Cache::new();
        let probe = if let Some(norm_list) = crate::planar::normalize_for_stack(list) {
            build_scene(&norm_list, &mut tmp_cache)
        } else {
            build_scene(list, &mut tmp_cache)
        };
        if let Ok(sc) = probe {
            if !stack_can_place_curved_bodies(&sc) {
                return true;
            }
        }
    }

    false
}

#[derive(Clone, Copy)]
struct ExtrudeCtx {
    axis: usize,
    zlo: f64,
    zhi: f64,
    taper_rad: f64,
}

#[derive(Clone, Copy)]
struct SheetCtx {
    axis: usize,
    z_local: f64,
}

type Plc3MemoKey = (FeatureId, u64, String, u64, u64, u64, u8);

#[derive(Clone)]
enum ProfileExpr2 {
    Empty,
    Leaf { fid: FeatureId, shape: LShape, xf: Xf2, tag: String },
    Union(Vec<ProfileExpr2>),
    Inter(Vec<ProfileExpr2>),
    Diff(Box<ProfileExpr2>, Vec<ProfileExpr2>),
}

impl ProfileExpr2 {
    fn into_single_leaf(self) -> Option<(LShape, Xf2)> {
        match self {
            ProfileExpr2::Leaf { shape, xf, .. } => Some((shape, xf)),
            ProfileExpr2::Union(mut v) | ProfileExpr2::Inter(mut v) if v.len() == 1 => {
                v.pop().and_then(Self::into_single_leaf)
            }
            _ => None,
        }
    }
}

struct Plc3Builder<'a> {
    list: &'a FeatureList,
    env: &'a Env,
    plc_assets: &'a BTreeMap<String, crate::surface3::TaggedPlc>,
    prims3: Vec<Prim3>,
    prim_taper_rad: Vec<f64>,
    memo: BTreeMap<Plc3MemoKey, usize>,
    index: BTreeMap<FeatureId, usize>,
    depth: usize,
    extrude: Option<ExtrudeCtx>,
    sheet: Option<SheetCtx>,
    default_sheet_axis: usize,
    aux_only: bool,
    imprints: Vec<ImprintSpec3>,
    polygon_pins: Vec<((FeatureId, u64, String), Vec<V2>)>,
}

fn prim3_node_bbox3(n: &Node, prims: &[Prim3]) -> Aabb {
    match n {
        Node::Empty => Aabb::EMPTY,
        Node::Prim(i) => prims.get(*i).map_or(Aabb::EMPTY, |p| p.bbox),
        Node::Union(v) => v.iter().fold(Aabb::EMPTY, |a, x| a.union(&prim3_node_bbox3(x, prims))),
        Node::Inter(v) => {
            let mut r: Option<Aabb> = None;
            for x in v {
                let b = prim3_node_bbox3(x, prims);
                r = Some(match r {
                    None => b,
                    Some(prev) => Aabb {
                        lo: [prev.lo[0].max(b.lo[0]), prev.lo[1].max(b.lo[1]), prev.lo[2].max(b.lo[2])],
                        hi: [prev.hi[0].min(b.hi[0]), prev.hi[1].min(b.hi[1]), prev.hi[2].min(b.hi[2])],
                    },
                });
            }
            r.unwrap_or(Aabb::EMPTY)
        }
        Node::Diff(a, _) => prim3_node_bbox3(a, prims),
    }
}

fn extrude_aff3_to_perm_aff2(aff3: &Aff3, in_ax: usize, out_ax: usize) -> Option<(Aff2, f64, f64)> {
    let pm_in = axis_perm(in_ax);
    let pm_out = axis_perm(out_ax);
    let basis = |k: usize| -> V3 {
        let mut e = [0.0; 3];
        e[k] = 1.0;
        e
    };
    let tu = aff3.apply_dir(basis(pm_in[0]));
    let tv = aff3.apply_dir(basis(pm_in[1]));
    let tw = aff3.apply_dir(basis(in_ax));
    let tol = 1e-12 * aff3.m.iter().flatten().fold(0.0_f64, |a, &x| a.max(x.abs())).max(1e-30);
    if tu[out_ax].abs() > tol || tv[out_ax].abs() > tol || tw[pm_out[0]].abs() > tol || tw[pm_out[1]].abs() > tol {
        return None;
    }
    let aff2 = Aff2 {
        m: [[tu[pm_out[0]], tv[pm_out[0]]], [tu[pm_out[1]], tv[pm_out[1]]]],
        t: [aff3.t[pm_out[0]], aff3.t[pm_out[1]]],
    };
    Some((aff2, tw[out_ax], aff3.t[out_ax]))
}

impl Plc3Builder<'_> {
    fn ev(&self, e: &crate::expr::Expr, feat: &Feature, what: &str) -> GeomResult<f64> {
        self.env.eval(e, &format!("{what} of feature '{}'", feat.name))
    }
    fn ev2(&self, e: &[crate::expr::Expr; 2], f: &Feature, what: &str) -> GeomResult<V2> {
        Ok([self.ev(&e[0], f, what)?, self.ev(&e[1], f, what)?])
    }
    fn ev3_world(&self, e: &[crate::expr::Expr; 3], f: &Feature, what: &str) -> GeomResult<V3> {
        Ok([self.ev(&e[0], f, what)?, self.ev(&e[1], f, what)?, self.ev(&e[2], f, what)?])
    }

    fn pose_hash(pose: &Pose3) -> u64 {
        let mut h = Hasher64::new();
        let clean = |x: f64| if x == 0.0 { 0.0 } else { x };
        h.f64(clean(pose.origin[0])).f64(clean(pose.origin[1])).f64(clean(pose.origin[2]));
        for ax in &pose.axes {
            h.f64(clean(ax[0])).f64(clean(ax[1])).f64(clean(ax[2]));
        }
        h.f64(clean(pose.scale));
        h.finish()
    }

    fn step_pose(&self, s: &TStep, f: &Feature) -> GeomResult<Pose3> {
        let axis_vec = |a: Axis| match a {
            Axis::X => [1.0, 0.0, 0.0],
            Axis::Y => [0.0, 1.0, 0.0],
            Axis::Z => [0.0, 0.0, 1.0],
        };
        Ok(match s {
            TStep::Translate(v) => Pose3 { origin: self.ev3_world(v, f, "translation")?, ..Pose3::ID },
            TStep::Rotate { axis, deg, about } => {
                let ang = self.ev(deg, f, "rotation angle")?.to_radians();
                let c = self.ev3_world(about, f, "rotation centre")?;
                let aff = Aff3::rotation(axis_vec(*axis), ang, c);
                Pose3 {
                    origin: aff.t,
                    axes: [
                        aff.apply_dir([1.0, 0.0, 0.0]),
                        aff.apply_dir([0.0, 1.0, 0.0]),
                        aff.apply_dir([0.0, 0.0, 1.0]),
                    ],
                    scale: 1.0,
                }
            }
            TStep::Mirror { axis, at } => {
                let pos = self.ev(at, f, "mirror position")?;
                let k = axis.index();
                let mut origin = [0.0; 3];
                origin[k] = 2.0 * pos;
                let mut axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
                axes[k][k] = -1.0;
                Pose3 { origin, axes, scale: 1.0 }
            }
            TStep::Scale { factor, about } => {
                let k = self.ev(factor, f, "scale factor")?;
                if k <= 0.0 || !k.is_finite() {
                    return Err(GeomError(format!("Transform '{}' has scale factor {k}; it must be positive", f.name)));
                }
                let c = self.ev3_world(about, f, "scale centre")?;
                Pose3 { origin: mul3(c, 1.0 - k), axes: Pose3::ID.axes, scale: k }
            }
            TStep::ScaleAniso { factors, about } => {
                let fv = self.ev3_world(factors, f, "scale factors")?;
                let c = self.ev3_world(about, f, "scale centre")?;
                if fv.iter().any(|&v| !v.is_finite() || v <= 0.0) {
                    return Err(GeomError(format!(
                        "Transform '{}' ScaleAniso factors {fv:?} must be finite and positive",
                        f.name
                    )));
                }
                let max_f = fv[0].max(fv[1]).max(fv[2]);
                if (fv[0] - fv[1]).abs() <= 1e-12 * max_f && (fv[1] - fv[2]).abs() <= 1e-12 * max_f {
                    Pose3 { origin: mul3(c, 1.0 - fv[0]), axes: Pose3::ID.axes, scale: fv[0] }
                } else {
                    return Err(GeomError(format!(
                        "ScaleAniso is unsupported on {} '{}' when anisotropic",
                        f.op.kind(),
                        f.name
                    )));
                }
            }
        })
    }

    fn push_prim(&mut self, mut key: Plc3MemoKey, mut p3: Prim3, taper_rad: f64) -> Node {
        if self.aux_only {
            p3.aux = true;
            key.6 |= 0x80;
        }
        if let Some(&idx) = self.memo.get(&key) {
            return Node::Prim(idx);
        }
        let idx = self.prims3.len();
        self.prims3.push(p3);
        self.prim_taper_rad.push(taper_rad);
        self.memo.insert(key, idx);
        Node::Prim(idx)
    }

    fn profile_raw(&self, id: FeatureId) -> GeomResult<(Vec<V2>, Vec<String>)> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        match &f.op {
            Op::Rect { min, max } => {
                let (a, b) = (self.ev2(min, f, "min corner")?, self.ev2(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                if hi[0] <= lo[0] || hi[1] <= lo[1] {
                    return Err(GeomError(format!("Rect '{}' has zero or negative width or height", f.name)));
                }
                Ok((
                    vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]],
                    ["bottom", "right", "top", "left"].map(String::from).to_vec(),
                ))
            }
            Op::Polygon { pts, names } => {
                let p: Vec<V2> = pts.iter().map(|q| self.ev2(q, f, "point")).collect::<GeomResult<_>>()?;
                let nm: Vec<String> =
                    if names.is_empty() { (0..p.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
                if p.len() < 3 || nm.len() != p.len() || polygon_area(&p).abs() <= 1e-300 {
                    return Err(GeomError(format!(
                        "Polygon '{}' needs 3 or more points, one name per edge, and an area",
                        f.name
                    )));
                }
                Ok(ccw_polygon(&p, &nm))
            }
            op => Err(GeomError(format!(
                "{} '{}' cannot be revolved: only Rect and Polygon profiles can",
                op.kind(),
                f.name
            ))),
        }
    }

    fn tapered_poly_prim(
        &self,
        f: &Feature,
        pts: &[V2],
        roles: &[String],
        (zlo, zhi, taper_rad, axis): (f64, f64, f64, usize),
        pose: Pose3,
        suffix: &str,
    ) -> GeomResult<Prim3> {
        let off = (zhi - zlo) * taper_rad.tan();
        let n = pts.len();
        let top: Vec<V2> = if off == 0.0 {
            pts.to_vec()
        } else {
            let lines: Vec<(V2, V2)> = (0..n)
                .map(|i| {
                    let (a, b) = (pts[i], pts[(i + 1) % n]);
                    let d = sub2(b, a);
                    let nrm = mul2(perp(d), 1.0 / norm2(d).max(1e-30));
                    (add2(a, mul2(nrm, off)), d)
                })
                .collect();
            let mut out = Vec::with_capacity(n);
            for i in 0..n {
                let (p, d) = lines[(i + n - 1) % n];
                let (q, e) = lines[i];
                let den = cross2(e, d);
                if den.abs() < 1e-12 * norm2(d) * norm2(e) {
                    return Err(GeomError(format!(
                        "Extrude '{}': two neighbouring edges are parallel; a tapered extrusion needs corners",
                        f.name
                    )));
                }
                out.push(add2(q, mul2(e, cross2(sub2(p, q), d) / den)));
            }
            let area = polygon_area(&out);
            let flipped = (0..n).any(|i| dot2(sub2(out[(i + 1) % n], out[i]), sub2(pts[(i + 1) % n], pts[i])) <= 0.0);
            if area <= 1e-9 * polygon_area(pts) || flipped {
                return Err(GeomError(format!(
                    "Extrude '{}': the taper closes the profile before reaching the top; use a smaller angle or height",
                    f.name
                )));
            }
            out
        };
        let perm = axis_perm(axis);
        let lift = |q: V2, z: f64| -> V3 {
            let mut o = [0.0; 3];
            o[perm[0]] = q[0];
            o[perm[1]] = q[1];
            o[perm[2]] = z;
            o
        };
        let flip = axis_handedness(axis) < 0.0;
        let orient_ring = |mut r: Vec<V3>| -> Vec<V3> {
            if flip {
                r.reverse();
            }
            r
        };
        let mut rings = vec![
            (orient_ring(pts.iter().rev().map(|&q| lift(q, zlo)).collect()), cap_role(axis, false)),
            (orient_ring(top.iter().map(|&q| lift(q, zhi)).collect()), cap_role(axis, true)),
        ];
        for i in 0..n {
            let j = (i + 1) % n;
            rings.push((
                orient_ring(vec![lift(pts[i], zlo), lift(pts[j], zlo), lift(top[j], zhi), lift(top[i], zhi)]),
                format!("side:{}", roles[i]),
            ));
        }
        Ok(Prim3::new(f.id, format!("{}{suffix}", f.name), pose, SolidGeom::Poly(Poly3::new(rings)), false))
    }

    fn eval_basic_profile_shape(&self, f: &Feature) -> GeomResult<(LShape, Xf2)> {
        let pos = |what: &str, v: f64| -> GeomResult<f64> {
            if v > 0.0 && v.is_finite() {
                Ok(v)
            } else {
                Err(GeomError(format!("{} '{}' has {what} {v}; it must be positive", f.op.kind(), f.name)))
            }
        };
        let in_2d_sheet = false;
        let _ = in_2d_sheet;
        match &f.op {
            Op::Rect { min, max } | Op::RoundedRect { min, max, .. } => {
                let (a, b) = (self.ev2(min, f, "min corner")?, self.ev2(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                pos("width", hi[0] - lo[0])?;
                pos("height", hi[1] - lo[1])?;
                let shape = if let Op::RoundedRect { r, .. } = &f.op {
                    let rv = self.ev(r, f, "corner radius")?;
                    if rv < 0.0 || rv > 0.5 * (hi[0] - lo[0]).min(hi[1] - lo[1]) {
                        return Err(GeomError(format!(
                            "RoundedRect '{}' has corner radius {rv}; it must lie between 0 and half the smaller side",
                            f.name
                        )));
                    }
                    if rv == 0.0 {
                        LShape::Rect { lo, hi }
                    } else {
                        LShape::Rounded { lo, hi, r: rv }
                    }
                } else {
                    LShape::Rect { lo, hi }
                };
                Ok((shape, Xf2::ID))
            }
            Op::Circle { center, r } => {
                let (c, rv) = (self.ev2(center, f, "centre")?, self.ev(r, f, "radius")?);
                pos("radius", rv)?;
                Ok((LShape::Circle { c, r: rv }, Xf2::ID))
            }
            Op::Ellipse { center, radii, angle_deg } => {
                let (c, ab, ang) =
                    (self.ev2(center, f, "centre")?, self.ev2(radii, f, "radii")?, self.ev(angle_deg, f, "angle")?);
                pos("semi-axis", ab[0])?;
                pos("semi-axis", ab[1])?;
                let rot = Xf2::translate(c).after(&Xf2::rotate(ang.to_radians()));
                Ok((LShape::Ellipse { c: [0.0, 0.0], a: ab[0], b: ab[1] }, rot))
            }
            Op::Polygon { pts, names } => {
                if pts.len() < 3 {
                    return Err(GeomError(format!("Polygon '{}' needs at least 3 points", f.name)));
                }
                if !names.is_empty() && names.len() != pts.len() {
                    return Err(GeomError(format!(
                        "Polygon '{}' has {} points but {} edge names",
                        f.name,
                        pts.len(),
                        names.len()
                    )));
                }
                let p: Vec<V2> = pts.iter().map(|q| self.ev2(q, f, "point")).collect::<GeomResult<_>>()?;
                let nm: Vec<String> =
                    if names.is_empty() { (0..p.len()).map(|i| format!("e{i}")).collect() } else { names.clone() };
                if (0..nm.len()).any(|i| nm[..i].contains(&nm[i])) {
                    return Err(GeomError(format!("Polygon '{}' has repeated edge names", f.name)));
                }
                validate_polygon_segments(&f.name, &p, true)?;
                if polygon_area(&p).abs()
                    <= 1e-12 * p.iter().map(|q| q[0].abs().max(q[1].abs())).fold(0.0, f64::max).powi(2)
                {
                    return Err(GeomError(format!("Polygon '{}' has zero area", f.name)));
                }
                let (pts_ccw, nm_ccw) = ccw_polygon(&p, &nm);
                Ok((LShape::Poly { pts: pts_ccw, names: nm_ccw }, Xf2::ID))
            }
            Op::Contour { segs } => {
                let shape = eval_contour_shape(&f.name, segs, self.env)?;
                Ok((shape, Xf2::ID))
            }
            op => Err(GeomError(format!("feature '{}' ({}) is not a basic 2D profile", f.name, op.kind()))),
        }
    }

    fn eval_polygons_lshapes(&self, f: &Feature, scale: f64) -> GeomResult<(Vec<LShape>, Vec<LShape>)> {
        let Op::Polygons { polygons, holes, simplify_tol, min_hole_area, arc_tol } = &f.op else {
            return Err(GeomError(format!("feature '{}' is not Polygons", f.name)));
        };
        if polygons.is_empty() {
            return Err(GeomError(format!("Polygons '{}' needs at least one outer polygon", f.name)));
        }
        let tol = self.ev(simplify_tol, f, "simplify_tol")?;
        let min_hole = self.ev(min_hole_area, f, "min_hole_area")?;
        let atol = self.ev(arc_tol, f, "arc_tol")?;
        if atol < 0.0 || !atol.is_finite() {
            return Err(GeomError(format!(
                "Polygons '{}' has arc_tol ({atol}); it must be non-negative and finite",
                f.name
            )));
        }
        let mut raw_polys = Vec::with_capacity(polygons.len());
        for ring in polygons {
            raw_polys.push(ring.iter().map(|q| self.ev2(q, f, "point")).collect::<GeomResult<Vec<_>>>()?);
        }
        let mut raw_holes = Vec::with_capacity(holes.len());
        for ring in holes {
            raw_holes.push(ring.iter().map(|q| self.ev2(q, f, "hole point")).collect::<GeomResult<Vec<_>>>()?);
        }
        let sc = scale.max(1e-30);
        let local_tol = tol / sc;
        let local_min_hole = min_hole / (sc * sc);
        let local_atol = atol / sc;
        if local_atol > 0.0 {
            let (outers, surviving_holes) = crate::poly_batch::fit_rings_with_pins(
                &raw_polys,
                &raw_holes,
                &[],
                local_tol,
                local_min_hole,
                local_atol,
            )?;
            Ok((
                outers.into_iter().map(|segs| LShape::Contour { segs }).collect(),
                surviving_holes.into_iter().map(|segs| LShape::Contour { segs }).collect(),
            ))
        } else {
            let (outers, surviving_holes) =
                crate::poly_batch::simplify_rings_with_pins(&raw_polys, &raw_holes, &[], local_tol, local_min_hole)?;
            let to_poly = |p: Vec<V2>| -> LShape {
                let nm: Vec<String> = (0..p.len()).map(|i| format!("e{i}")).collect();
                let (pts_ccw, nm_ccw) = ccw_polygon(&p, &nm);
                LShape::Poly { pts: pts_ccw, names: nm_ccw }
            };
            Ok((outers.into_iter().map(to_poly).collect(), surviving_holes.into_iter().map(to_poly).collect()))
        }
    }

    fn step_xf2(&self, s: &TStep, f: &Feature) -> GeomResult<Xf2> {
        Ok(match s {
            TStep::Translate(v) => {
                let dx = self.ev(&v[0], f, "x translation")?;
                let dy = self.ev(&v[1], f, "y translation")?;
                let dz = self.ev(&v[2], f, "z translation")?;
                if dz.abs() > 1e-12 {
                    return Err(GeomError(format!(
                        "2D Transform '{}' has non-zero z translation ({dz}); expected 0",
                        f.name
                    )));
                }
                Xf2::translate([dx, dy])
            }
            TStep::Rotate { axis, deg, about } => {
                let a = self.ev(deg, f, "rotation angle")?;
                let rem = a.rem_euclid(360.0);
                if *axis != Axis::Z && rem.abs() > 1e-9 && (360.0 - rem).abs() > 1e-9 {
                    return Err(GeomError(format!(
                        "2D Transform '{}' rotates around {axis:?}; only Axis::Z is valid for 2D profiles",
                        f.name
                    )));
                }
                let c = [self.ev(&about[0], f, "rotation centre x")?, self.ev(&about[1], f, "rotation centre y")?];
                Xf2::translate(c).after(&Xf2::rotate(a.to_radians())).after(&Xf2::translate([-c[0], -c[1]]))
            }
            TStep::Mirror { axis, at } => {
                if *axis == Axis::Z {
                    return Err(GeomError(format!(
                        "2D Transform '{}' mirrors across Z; only X or Y is valid for 2D profiles",
                        f.name
                    )));
                }
                let p = self.ev(at, f, "mirror position")?;
                Xf2::mirror(axis.index(), p)
            }
            TStep::Scale { factor, about } => {
                let k = self.ev(factor, f, "scale factor")?;
                if k <= 0.0 || !k.is_finite() {
                    return Err(GeomError(format!("Transform '{}' has scale factor {k}; it must be positive", f.name)));
                }
                let c = [self.ev(&about[0], f, "scale centre x")?, self.ev(&about[1], f, "scale centre y")?];
                Xf2::translate(c).after(&Xf2::scaling(k)).after(&Xf2::translate([-c[0], -c[1]]))
            }
            TStep::ScaleAniso { factors, about } => {
                let fv = self.ev3_world(factors, f, "scale factors")?;
                if fv.iter().any(|&v| !v.is_finite() || v <= 0.0) {
                    return Err(GeomError(format!(
                        "Transform '{}' ScaleAniso factors {fv:?} must be finite and positive",
                        f.name
                    )));
                }
                if (fv[0] - fv[1]).abs() > 1e-12 * fv[0].max(fv[1]) {
                    return Err(GeomError(format!(
                        "ScaleAniso is unsupported on 2D Sweep/Loft Transform '{}' when anisotropic in-plane",
                        f.name
                    )));
                }
                let c = [self.ev(&about[0], f, "scale centre x")?, self.ev(&about[1], f, "scale centre y")?];
                Xf2::translate(c).after(&Xf2::scaling(fv[0])).after(&Xf2::translate([-c[0], -c[1]]))
            }
        })
    }

    fn loops_to_profile_expr2(
        fid: FeatureId,
        xf2: Xf2,
        tag: &str,
        outers: Vec<(LShape, Xf2)>,
        holes: Vec<(LShape, Xf2)>,
    ) -> ProfileExpr2 {
        if outers.is_empty() {
            return ProfileExpr2::Empty;
        }
        let n_out = outers.len();
        let n_holes = holes.len();
        let mut outer_nodes = Vec::with_capacity(n_out);
        for (pi, (shape, lx)) in outers.into_iter().enumerate() {
            let sfx = if n_out == 1 && n_holes == 0 { tag.to_string() } else { format!("{tag}[{pi}]") };
            outer_nodes.push(ProfileExpr2::Leaf { fid, shape, xf: xf2.after(&lx), tag: sfx });
        }
        let outer = if outer_nodes.len() == 1 { outer_nodes.remove(0) } else { ProfileExpr2::Union(outer_nodes) };
        if n_holes == 0 {
            outer
        } else {
            let hole_nodes = holes
                .into_iter()
                .enumerate()
                .map(|(hi, (shape, lx))| ProfileExpr2::Leaf {
                    fid,
                    shape,
                    xf: xf2.after(&lx),
                    tag: format!("{tag}[h{hi}]"),
                })
                .collect();
            ProfileExpr2::Diff(Box::new(outer), hole_nodes)
        }
    }

    fn eval_profile_node(
        &self,
        id: FeatureId,
        xf2: Xf2,
        depth: usize,
        scale: f64,
        tag: &str,
    ) -> GeomResult<ProfileExpr2> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return Ok(ProfileExpr2::Empty);
        }
        if depth > 256 {
            return Err(GeomError(format!("feature '{}' is nested more than 256 levels deep", f.name)));
        }
        match &f.op {
            Op::Rect { .. }
            | Op::RoundedRect { .. }
            | Op::Circle { .. }
            | Op::Ellipse { .. }
            | Op::Polygon { .. }
            | Op::Contour { .. } => {
                let (shape, local_xf) = self.eval_basic_profile_shape(f)?;
                Ok(ProfileExpr2::Leaf { fid: f.id, shape, xf: xf2.after(&local_xf), tag: tag.to_string() })
            }
            Op::Polygons { .. } => {
                let (outers, holes) = self.eval_polygons_lshapes(f, scale)?;
                Ok(Self::loops_to_profile_expr2(
                    f.id,
                    xf2,
                    tag,
                    outers.into_iter().map(|s| (s, Xf2::ID)).collect(),
                    holes.into_iter().map(|s| (s, Xf2::ID)).collect(),
                ))
            }
            Op::Fillet2d { .. } | Op::Chamfer2d { .. } | Op::Offset2d { .. } => {
                let (outers, holes) = eval_2d_profile_loops_with_aff(
                    self.list,
                    &|cid| self.index.get(&cid).copied(),
                    self.env,
                    f.id,
                    Aff2::ID,
                    false,
                    false,
                    &[],
                    [0, 1, 2],
                    depth + 1,
                )?;
                Ok(Self::loops_to_profile_expr2(f.id, xf2, tag, outers, holes))
            }
            Op::Transform { input, steps } => {
                let mut eval_steps = Vec::with_capacity(steps.len());
                let mut last_aniso: Option<usize> = None;
                for (k, s) in steps.iter().enumerate() {
                    let (st, aniso) = eval_tstep_aff2(s, self.env, f, [0, 1, 2])?;
                    if aniso {
                        last_aniso = Some(k);
                    }
                    eval_steps.push(st);
                }
                if let Some(idx) = last_aniso {
                    let mut pre = Aff2::ID;
                    for st in &eval_steps[..idx] {
                        pre = st.after(&pre);
                    }
                    let pre_oblique = !pre.is_axis_aligned();
                    let mut pre_and_aniso = Aff2::ID;
                    for st in &eval_steps[..=idx] {
                        pre_and_aniso = st.after(&pre_and_aniso);
                    }
                    let mut post = Aff2::ID;
                    for st in &eval_steps[idx + 1..] {
                        post = st.after(&post);
                    }
                    if let Some(post_xf) = post.is_similarity() {
                        let (outers, holes) = eval_2d_profile_loops_with_aff(
                            self.list,
                            &|cid| self.index.get(&cid).copied(),
                            self.env,
                            *input,
                            pre_and_aniso,
                            pre_oblique,
                            false,
                            &[],
                            [0, 1, 2],
                            depth + 1,
                        )?;
                        let f_in = &self.list.features[self.index[input]];
                        return Ok(Self::loops_to_profile_expr2(f_in.id, xf2.after(&post_xf), tag, outers, holes));
                    }
                }
                let mut t = Xf2::ID;
                for s in steps {
                    t = self.step_xf2(s, f)?.after(&t);
                }
                self.eval_profile_node(*input, xf2.after(&t), depth + 1, scale, tag)
            }
            Op::Pattern { input, kind, n } => {
                let nn = self.ev(n, f, "count")?;
                if nn.fract() != 0.0 || !(1.0..=MAX_INSTANCES).contains(&nn) {
                    return Err(GeomError(format!(
                        "Pattern '{}' count {nn} must be a whole number between 1 and {MAX_INSTANCES}",
                        f.name
                    )));
                }
                let nn = nn as usize;
                let mut out = Vec::with_capacity(nn);
                for i in 0..nn {
                    let step_xf = match kind {
                        PatternKind::Linear { step } => {
                            let sx = self.ev(&step[0], f, "step x")?;
                            let sy = self.ev(&step[1], f, "step y")?;
                            let sz = self.ev(&step[2], f, "step z")?;
                            if sz.abs() > 1e-12 {
                                return Err(GeomError(format!(
                                    "2D Pattern '{}' has non-zero z step ({sz}); expected 0",
                                    f.name
                                )));
                            }
                            Xf2::translate([sx * (i as f64), sy * (i as f64)])
                        }
                        PatternKind::Polar { axis, center, total_deg } => {
                            if *axis != Axis::Z {
                                return Err(GeomError(format!(
                                    "2D Pattern '{}' uses polar axis {axis:?}; only Axis::Z is valid in 2D profiles",
                                    f.name
                                )));
                            }
                            let cx = self.ev(&center[0], f, "centre x")?;
                            let cy = self.ev(&center[1], f, "centre y")?;
                            let tot = self.ev(total_deg, f, "angle")?;
                            let ang = (tot * (i as f64) / (nn as f64)).to_radians();
                            Xf2::translate([cx, cy]).after(&Xf2::rotate(ang)).after(&Xf2::translate([-cx, -cy]))
                        }
                    };
                    out.push(self.eval_profile_node(
                        *input,
                        xf2.after(&step_xf),
                        depth + 1,
                        scale,
                        &format!("{tag}[{i}]"),
                    )?);
                }
                Ok(ProfileExpr2::Union(out))
            }
            Op::Union { ids } => {
                let mut v = Vec::with_capacity(ids.len());
                for &cid in ids {
                    let n = self.eval_profile_node(cid, xf2, depth + 1, scale, tag)?;
                    if !matches!(n, ProfileExpr2::Empty) {
                        v.push(n);
                    }
                }
                Ok(if v.is_empty() { ProfileExpr2::Empty } else { ProfileExpr2::Union(v) })
            }
            Op::Intersect { ids } => {
                let mut v = Vec::with_capacity(ids.len());
                for &cid in ids {
                    let n = self.eval_profile_node(cid, xf2, depth + 1, scale, tag)?;
                    if matches!(n, ProfileExpr2::Empty) {
                        return Ok(ProfileExpr2::Empty);
                    }
                    v.push(n);
                }
                Ok(if v.is_empty() { ProfileExpr2::Empty } else { ProfileExpr2::Inter(v) })
            }
            Op::Difference { a, b } => {
                let na = self.eval_profile_node(*a, xf2, depth + 1, scale, tag)?;
                if matches!(na, ProfileExpr2::Empty) {
                    return Ok(ProfileExpr2::Empty);
                }
                let mut nbs = Vec::with_capacity(b.len());
                for &cid in b {
                    let nb = self.eval_profile_node(cid, xf2, depth + 1, scale, tag)?;
                    if !matches!(nb, ProfileExpr2::Empty) {
                        nbs.push(nb);
                    }
                }
                Ok(ProfileExpr2::Diff(Box::new(na), nbs))
            }
            op => Err(GeomError(format!("{} '{}' cannot be used as a 2D Sweep/Loft profile", op.kind(), f.name))),
        }
    }

    fn eval_spine_segs(&self, f: &Feature, spine: &[SpineSeg]) -> GeomResult<Vec<crate::sweep_loft::SpineSeg3>> {
        if spine.is_empty() {
            return Err(GeomError(format!("Sweep '{}' needs at least one spine segment", f.name)));
        }
        let mut out = Vec::with_capacity(spine.len());
        for seg in spine {
            match seg {
                SpineSeg::Line { p0, p1 } => {
                    let a = self.ev3_world(p0, f, "spine line p0")?;
                    let b = self.ev3_world(p1, f, "spine line p1")?;
                    out.push(crate::sweep_loft::SpineSeg3::Line { p0: a, p1: b });
                }
                SpineSeg::Arc { center, start, axis, angle_deg } => {
                    let c = self.ev3_world(center, f, "spine arc center")?;
                    let s = self.ev3_world(start, f, "spine arc start")?;
                    let ax = self.ev3_world(axis, f, "spine arc axis")?;
                    let ang = self.ev(angle_deg, f, "spine arc angle_deg")?.to_radians();
                    out.push(
                        crate::sweep_loft::SpineSeg3::arc_from_points(c, s, ax, ang)
                            .map_err(|e| GeomError(format!("Sweep '{}': {}", f.name, e.0)))?,
                    );
                }
                SpineSeg::QuadBezier { p0, p1, p2 } => {
                    let a = self.ev3_world(p0, f, "spine quad p0")?;
                    let b = self.ev3_world(p1, f, "spine quad p1")?;
                    let c = self.ev3_world(p2, f, "spine quad p2")?;
                    out.push(crate::sweep_loft::SpineSeg3::QuadBezier { p0: a, p1: b, p2: c });
                }
                SpineSeg::CubicBezier { p0, p1, p2, p3 } => {
                    let a = self.ev3_world(p0, f, "spine cubic p0")?;
                    let b = self.ev3_world(p1, f, "spine cubic p1")?;
                    let c = self.ev3_world(p2, f, "spine cubic p2")?;
                    let d = self.ev3_world(p3, f, "spine cubic p3")?;
                    out.push(crate::sweep_loft::SpineSeg3::CubicBezier { p0: a, p1: b, p2: c, p3: d });
                }
            }
        }
        Ok(out)
    }

    fn profile_to_sweep_node(
        &mut self,
        f: &Feature,
        expr: ProfileExpr2,
        (spine, up, closed): (&[crate::sweep_loft::SpineSeg3], Option<V3>, bool),
        pose: Pose3,
        suffix: &str,
    ) -> GeomResult<Node> {
        match expr {
            ProfileExpr2::Empty => Ok(Node::Empty),
            ProfileExpr2::Leaf { fid, shape, xf, tag } => {
                let solid_data = crate::sweep_loft::SweepSolid {
                    spine: crate::sweep_loft::Spine3::Segs(spine.to_vec()),
                    shape,
                    xf,
                    up,
                    closed,
                };
                solid_data.validate().map_err(|e| GeomError(format!("Sweep '{}': {}", f.name, e.0)))?;
                let solid = SolidGeom::Swept(solid_data);
                let mut sh = Hasher64::new();
                solid.key(&mut sh);
                let s_hash = sh.finish();
                let leaf_hash = Hasher64::new().u64(fid as u64).str(&tag).finish();
                let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), s_hash, leaf_hash, 0, 3);
                let p3 = Prim3::new(f.id, format!("{}{suffix}{tag}", f.name), pose, solid, false);
                Ok(self.push_prim(key, p3, 0.0))
            }
            ProfileExpr2::Union(vs) => {
                let mut nodes = Vec::with_capacity(vs.len());
                for v in vs {
                    let n = self.profile_to_sweep_node(f, v, (spine, up, closed), pose, suffix)?;
                    if n != Node::Empty {
                        nodes.push(n);
                    }
                }
                Ok(if nodes.is_empty() { Node::Empty } else { Node::Union(nodes) })
            }
            ProfileExpr2::Inter(vs) => {
                let mut nodes = Vec::with_capacity(vs.len());
                for v in vs {
                    let n = self.profile_to_sweep_node(f, v, (spine, up, closed), pose, suffix)?;
                    if n == Node::Empty {
                        return Ok(Node::Empty);
                    }
                    nodes.push(n);
                }
                Ok(if nodes.is_empty() { Node::Empty } else { Node::Inter(nodes) })
            }
            ProfileExpr2::Diff(a, bs) => {
                let na = self.profile_to_sweep_node(f, *a, (spine, up, closed), pose, suffix)?;
                if na == Node::Empty {
                    return Ok(Node::Empty);
                }
                let mut nbs = Vec::with_capacity(bs.len());
                for b in bs {
                    let nb = self.profile_to_sweep_node(f, b, (spine, up, closed), pose, suffix)?;
                    if nb != Node::Empty {
                        nbs.push(nb);
                    }
                }
                Ok(Node::Diff(Box::new(na), nbs))
            }
        }
    }

    fn emit_profile(
        &mut self,
        f: &Feature,
        shape: LShape,
        xf2: Xf2,
        world_pose: Pose3,
        suffix: &str,
    ) -> GeomResult<Node> {
        if let Some(ec) = self.extrude {
            let leaf_pose = world_pose.after(&axis_pose_3d(ec.axis));
            let z0_bits = if ec.zlo == 0.0 { 0 } else { ec.zlo.to_bits() };
            let z1_bits = if ec.zhi == 0.0 { 0 } else { ec.zhi.to_bits() };
            let tap_bits = if ec.taper_rad == 0.0 { 0 } else { ec.taper_rad.to_bits() };
            let key = (
                f.id,
                Self::pose_hash(&leaf_pose) ^ Hasher64::new().f64(xf2.t[0]).f64(xf2.t[1]).finish(),
                suffix.to_string(),
                z0_bits,
                z1_bits,
                tap_bits,
                1,
            );

            if ec.taper_rad != 0.0 {
                let off = (ec.zhi - ec.zlo) * ec.taper_rad.tan();
                match &shape {
                    LShape::Circle { c, r } if !xf2.mirrored() => {
                        let c2 = xf2.apply(*c);
                        let r0 = *r * xf2.scale();
                        let r1 = r0 - off;
                        if r1 < 0.0 || r0 + r1 <= 0.0 {
                            return Err(GeomError(format!(
                                "Extrude '{}': the taper closes the profile before reaching the top; use a smaller angle or height",
                                f.name
                            )));
                        }
                        let pm = axis_perm(ec.axis);
                        let mut base_w = [0.0; 3];
                        base_w[pm[0]] = c2[0];
                        base_w[pm[1]] = c2[1];
                        base_w[pm[2]] = ec.zlo;
                        let cpose = world_pose.after(&Pose3::from_axis(base_w, ec.axis));
                        let p3 = Prim3::new(
                            f.id,
                            format!("{}{suffix}", f.name),
                            cpose,
                            SolidGeom::Body(Body::Cone { c: [0.0; 3], r0, r1, h: ec.zhi - ec.zlo }),
                            false,
                        );
                        return Ok(self.push_prim(key, p3, 0.0));
                    }
                    LShape::Rect { lo, hi } if xf2 == Xf2::ID => {
                        let pts = vec![*lo, [hi[0], lo[1]], *hi, [lo[0], hi[1]]];
                        let roles = ["bottom", "right", "top", "left"].map(String::from).to_vec();
                        let p3 = self.tapered_poly_prim(
                            f,
                            &pts,
                            &roles,
                            (ec.zlo, ec.zhi, ec.taper_rad, ec.axis),
                            world_pose,
                            suffix,
                        )?;
                        return Ok(self.push_prim(key, p3, 0.0));
                    }
                    LShape::Poly { pts, names } if xf2 == Xf2::ID => {
                        let p3 = self.tapered_poly_prim(
                            f,
                            pts,
                            names,
                            (ec.zlo, ec.zhi, ec.taper_rad, ec.axis),
                            world_pose,
                            suffix,
                        )?;
                        return Ok(self.push_prim(key, p3, 0.0));
                    }
                    LShape::Rounded { lo, hi, r } => {
                        let r_sc = *r * xf2.scale();
                        let w_sc = (hi[0] - lo[0]) * xf2.scale();
                        let h_sc = (hi[1] - lo[1]) * xf2.scale();
                        if off >= r_sc || 2.0 * off >= w_sc.min(h_sc) {
                            return Err(GeomError(format!(
                                "Extrude '{}': the taper closes the profile before reaching the top; use a smaller angle or height",
                                f.name
                            )));
                        }
                    }
                    LShape::Ellipse { a, b, .. } if off >= a.min(*b) * xf2.scale() => {
                        return Err(GeomError(format!(
                            "Extrude '{}': the taper closes the profile before reaching the top; use a smaller angle or height",
                            f.name
                        )));
                    }
                    _ => {}
                }
            }

            let solid = SolidGeom::Prism { shape, xf: xf2, z: (ec.zlo, ec.zhi), axis: ec.axis, style: Style::Extrude };
            let p3 = Prim3::new(f.id, format!("{}{suffix}", f.name), leaf_pose, solid, false);
            return Ok(self.push_prim(key, p3, ec.taper_rad));
        }

        if let Some(sc) = self.sheet {
            let leaf_pose = world_pose.after(&axis_pose_3d(sc.axis));
            let z_bits = if sc.z_local == 0.0 { 0 } else { sc.z_local.to_bits() };
            let key = (f.id, Self::pose_hash(&leaf_pose), suffix.to_string(), z_bits, z_bits, 0, 2);
            let solid =
                SolidGeom::Prism { shape, xf: xf2, z: (sc.z_local, sc.z_local), axis: sc.axis, style: Style::Plain };
            let p3 = Prim3::new(f.id, format!("{}{suffix}", f.name), leaf_pose, solid, true);
            return Ok(self.push_prim(key, p3, 0.0));
        }

        Err(GeomError(format!(
            "{} '{}' is a 2D profile: in a 3D model it must be the input of an Extrude or Sheet",
            f.op.kind(),
            f.name
        )))
    }

    fn emit_2d_loops_plc3(
        &mut self,
        f: &Feature,
        outers: Vec<(LShape, Xf2)>,
        holes: Vec<(LShape, Xf2)>,
        world_pose: Pose3,
        suffix: &str,
    ) -> GeomResult<Node> {
        let n_out = outers.len();
        let n_holes = holes.len();
        let mut outer_nodes = Vec::with_capacity(n_out);
        for (pi, (shape, xf2)) in outers.into_iter().enumerate() {
            let sfx = if n_out == 1 && n_holes == 0 { suffix.to_string() } else { format!("{suffix}[{pi}]") };
            outer_nodes.push(self.emit_profile(f, shape, xf2, world_pose, &sfx)?);
        }
        let mut hole_nodes = Vec::with_capacity(n_holes);
        for (hi, (shape, xf2)) in holes.into_iter().enumerate() {
            let sfx = format!("{suffix}[h{hi}]");
            hole_nodes.push(self.emit_profile(f, shape, xf2, world_pose, &sfx)?);
        }
        if outer_nodes.is_empty() {
            return Ok(Node::Empty);
        }
        let outer = if outer_nodes.len() == 1 { outer_nodes.remove(0) } else { Node::Union(outer_nodes) };
        if hole_nodes.is_empty() {
            Ok(outer)
        } else {
            Ok(Node::Diff(Box::new(outer), hole_nodes))
        }
    }

    fn inst_aniso3(
        &mut self,
        id: FeatureId,
        aff3: Aff3,
        pre_oblique: bool,
        post_pose: Pose3,
        suffix: &str,
    ) -> GeomResult<Node> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return Ok(Node::Empty);
        }
        self.depth += 1;
        if self.depth > 256 {
            self.depth -= 1;
            return Err(GeomError(format!("feature '{}' is nested more than 256 levels deep", f.name)));
        }
        let pos = |what: &str, v: f64| -> GeomResult<f64> {
            if v > 0.0 && v.is_finite() {
                Ok(v)
            } else {
                Err(GeomError(format!("{} '{}' has {what} {v}; it must be positive", f.op.kind(), f.name)))
            }
        };
        let res = (|| -> GeomResult<Node> {
            match &f.op {
                Op::Box { min, max } => {
                    let (a, b) = (self.ev3_world(min, f, "min corner")?, self.ev3_world(max, f, "max corner")?);
                    let lo = [a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])];
                    let hi = [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])];
                    pos("x extent", hi[0] - lo[0])?;
                    pos("y extent", hi[1] - lo[1])?;
                    pos("z extent", hi[2] - lo[2])?;
                    if !pre_oblique && is_axis_aligned_mat3(&aff3.m) && aff3.det() > 0.0 {
                        let p0 = aff3.apply(lo);
                        let p1 = aff3.apply(hi);
                        let blo = [p0[0].min(p1[0]), p0[1].min(p1[1]), p0[2].min(p1[2])];
                        let bhi = [p0[0].max(p1[0]), p0[1].max(p1[1]), p0[2].max(p1[2])];
                        let solid = SolidGeom::Prism {
                            shape: LShape::Rect { lo: [blo[0], blo[1]], hi: [bhi[0], bhi[1]] },
                            xf: Xf2::ID,
                            z: (blo[2], bhi[2]),
                            axis: 2,
                            style: Style::Box,
                        };
                        let mut sh = Hasher64::new();
                        solid.key(&mut sh);
                        let key = (f.id, Self::pose_hash(&post_pose), suffix.to_string(), sh.finish(), 0, 0, 20);
                        return Ok(self.push_prim(
                            key,
                            Prim3::new(f.id, format!("{}{suffix}", f.name), post_pose, solid, false),
                            0.0,
                        ));
                    }
                    let pt = |ix: usize, iy: usize, iz: usize| {
                        aff3.apply([[lo[0], hi[0]][ix], [lo[1], hi[1]][iy], [lo[2], hi[2]][iz]])
                    };
                    let mut rings = vec![
                        (vec![pt(0, 0, 0), pt(0, 0, 1), pt(0, 1, 1), pt(0, 1, 0)], "xmin".into()),
                        (vec![pt(1, 0, 0), pt(1, 1, 0), pt(1, 1, 1), pt(1, 0, 1)], "xmax".into()),
                        (vec![pt(0, 0, 0), pt(1, 0, 0), pt(1, 0, 1), pt(0, 0, 1)], "ymin".into()),
                        (vec![pt(0, 1, 0), pt(0, 1, 1), pt(1, 1, 1), pt(1, 1, 0)], "ymax".into()),
                        (vec![pt(0, 0, 0), pt(0, 1, 0), pt(1, 1, 0), pt(1, 0, 0)], "zmin".into()),
                        (vec![pt(0, 0, 1), pt(1, 0, 1), pt(1, 1, 1), pt(0, 1, 1)], "zmax".into()),
                    ];
                    if aff3.det() < 0.0 {
                        for (ring, _) in &mut rings {
                            ring.reverse();
                        }
                    }
                    let poly = Poly3::new(rings);
                    let mut sh = Hasher64::new();
                    poly.key(&mut sh);
                    let key = (f.id, Self::pose_hash(&post_pose), suffix.to_string(), sh.finish(), 0, 0, 21);
                    Ok(self.push_prim(
                        key,
                        Prim3::new(f.id, format!("{}{suffix}", f.name), post_pose, SolidGeom::Poly(poly), false),
                        0.0,
                    ))
                }
                Op::Cylinder { base, axis, r, h } => {
                    if pre_oblique || !is_axis_aligned_mat3(&aff3.m) {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on rotated Cylinder '{}' when anisotropic",
                            f.name
                        )));
                    }
                    let (bw, rv, hv) =
                        (self.ev3_world(base, f, "base")?, self.ev(r, f, "radius")?, self.ev(h, f, "height")?);
                    pos("radius", rv)?;
                    pos("height", hv.abs())?;
                    let in_ax = axis.index();
                    let mut e_in = [0.0; 3];
                    e_in[in_ax] = 1.0;
                    let tw = aff3.apply_dir(e_in);
                    let out_ax = (0..3).max_by(|&i, &j| tw[i].abs().total_cmp(&tw[j].abs())).unwrap_or(in_ax);
                    let Some((aff2, zw_s, zw_t)) = extrude_aff3_to_perm_aff2(&aff3, in_ax, out_ax) else {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on rotated Cylinder '{}' when anisotropic",
                            f.name
                        )));
                    };
                    let pm_in = axis_perm(in_ax);
                    let c2 = [bw[pm_in[0]], bw[pm_in[1]]];
                    let (shape, lxf) = apply_aff2_to_shape(LShape::Circle { c: c2, r: rv }, aff2, &f.name, false)?;
                    let zb = bw[in_ax];
                    let z0 = zw_s * zb.min(zb + hv) + zw_t;
                    let z1 = zw_s * zb.max(zb + hv) + zw_t;
                    let cpose = post_pose.after(&axis_pose_3d(out_ax));
                    let solid = SolidGeom::Prism {
                        shape,
                        xf: lxf,
                        z: (z0.min(z1), z0.max(z1)),
                        axis: out_ax,
                        style: Style::Cylinder,
                    };
                    let mut sh = Hasher64::new();
                    solid.key(&mut sh);
                    let key = (f.id, Self::pose_hash(&cpose), suffix.to_string(), sh.finish(), 0, 0, 22);
                    Ok(self.push_prim(key, Prim3::new(f.id, format!("{}{suffix}", f.name), cpose, solid, false), 0.0))
                }
                Op::Extrude { profile, axis, from: z0, to: z1, taper_deg } => {
                    if taper_deg.is_some() {
                        return Err(GeomError(format!(
                            "ScaleAniso is unsupported on tapered Extrude '{}' when anisotropic",
                            f.name
                        )));
                    }
                    let (a, b) = (self.ev(z0, f, "z0")?, self.ev(z1, f, "z1")?);
                    pos("height", (b - a).abs())?;
                    let in_ax = axis.index();
                    let mut e_in = [0.0; 3];
                    e_in[in_ax] = 1.0;
                    let tw = aff3.apply_dir(e_in);
                    let out_ax = (0..3).max_by(|&i, &j| tw[i].abs().total_cmp(&tw[j].abs())).unwrap_or(in_ax);
                    if let Some((aff2, zw_s, zw_t)) = extrude_aff3_to_perm_aff2(&aff3, in_ax, out_ax) {
                        let za = zw_s * a.min(b) + zw_t;
                        let zb = zw_s * a.max(b) + zw_t;
                        let (outers, holes) = eval_2d_profile_loops_with_aff(
                            self.list,
                            &|cid| self.index.get(&cid).copied(),
                            self.env,
                            *profile,
                            aff2,
                            pre_oblique,
                            false,
                            &[],
                            [0, 1, 2],
                            0,
                        )?;
                        let saved = self.extrude.replace(ExtrudeCtx {
                            axis: out_ax,
                            zlo: za.min(zb),
                            zhi: za.max(zb),
                            taper_rad: 0.0,
                        });
                        let r = self.emit_2d_loops_plc3(f, outers, holes, post_pose, suffix);
                        self.extrude = saved;
                        return r;
                    }
                    // Tilted / out-of-axis oblique transform: only straight polyhedral Extrude is supported cleanly.
                    let (outers, holes) = eval_2d_profile_loops_with_aff(
                        self.list,
                        &|cid| self.index.get(&cid).copied(),
                        self.env,
                        *profile,
                        Aff2::ID,
                        false,
                        false,
                        &[],
                        [0, 1, 2],
                        0,
                    )?;
                    let to_poly_pts = |sh: &LShape, lx: &Xf2| -> GeomResult<(Vec<V2>, Vec<String>)> {
                        match sh {
                            LShape::Rect { lo, hi } if *lx == Xf2::ID => Ok((
                                vec![*lo, [hi[0], lo[1]], *hi, [lo[0], hi[1]]],
                                ["bottom", "right", "top", "left"].map(String::from).to_vec(),
                            )),
                            LShape::Poly { pts, names } => {
                                let p: Vec<V2> = pts.iter().map(|&q| lx.apply(q)).collect();
                                Ok(ccw_polygon(&p, names))
                            }
                            LShape::Rect { lo, hi } => {
                                let p =
                                    [lx.apply(*lo), lx.apply([hi[0], lo[1]]), lx.apply(*hi), lx.apply([lo[0], hi[1]])];
                                let nm = ["bottom", "right", "top", "left"].map(String::from).to_vec();
                                Ok(ccw_polygon(&p, &nm))
                            }
                            _ => Err(GeomError(format!(
                                "ScaleAniso is unsupported on tilted curved Extrude '{}' when anisotropic",
                                f.name
                            ))),
                        }
                    };
                    let map_poly3 = |pts: &[V2], roles: &[String]| -> Poly3 {
                        let base = self
                            .tapered_poly_prim(f, pts, roles, (a.min(b), a.max(b), 0.0, in_ax), Pose3::ID, suffix)
                            .unwrap();
                        let SolidGeom::Poly(q) = base.solid else { unreachable!() };
                        let flip_w = aff3.det() < 0.0;
                        let rings = q
                            .faces
                            .into_iter()
                            .map(|face| {
                                let mut r: Vec<V3> = face.ring.into_iter().map(|p| aff3.apply(p)).collect();
                                if flip_w {
                                    r.reverse();
                                }
                                (r, face.role)
                            })
                            .collect();
                        Poly3::new(rings)
                    };
                    let n_out = outers.len();
                    let n_holes = holes.len();
                    let mut out_polys = Vec::with_capacity(n_out);
                    for (pi, (sh, lx)) in outers.iter().enumerate() {
                        let (pts, roles) = to_poly_pts(sh, lx)?;
                        let poly = map_poly3(&pts, &roles);
                        let sfx =
                            if n_out == 1 && n_holes == 0 { suffix.to_string() } else { format!("{suffix}[{pi}]") };
                        out_polys.push((poly, sfx));
                    }
                    let mut hole_polys = Vec::with_capacity(n_holes);
                    for (hi, (sh, lx)) in holes.iter().enumerate() {
                        let (pts, roles) = to_poly_pts(sh, lx)?;
                        let poly = map_poly3(&pts, &roles);
                        let sfx = format!("{suffix}[h{hi}]");
                        hole_polys.push((poly, sfx));
                    }
                    let mut out_nodes = Vec::with_capacity(out_polys.len());
                    for (poly, sfx) in out_polys {
                        let mut sh_h = Hasher64::new();
                        poly.key(&mut sh_h);
                        let key = (f.id, Self::pose_hash(&post_pose), sfx.clone(), sh_h.finish(), 0, 0, 23);
                        out_nodes.push(self.push_prim(
                            key,
                            Prim3::new(f.id, format!("{}{sfx}", f.name), post_pose, SolidGeom::Poly(poly), false),
                            0.0,
                        ));
                    }
                    let mut h_nodes = Vec::with_capacity(hole_polys.len());
                    for (poly, sfx) in hole_polys {
                        let mut sh_h = Hasher64::new();
                        poly.key(&mut sh_h);
                        let key = (f.id, Self::pose_hash(&post_pose), sfx.clone(), sh_h.finish(), 0, 0, 24);
                        h_nodes.push(self.push_prim(
                            key,
                            Prim3::new(f.id, format!("{}{sfx}", f.name), post_pose, SolidGeom::Poly(poly), false),
                            0.0,
                        ));
                    }
                    if out_nodes.is_empty() {
                        return Ok(Node::Empty);
                    }
                    let outer = if out_nodes.len() == 1 { out_nodes.remove(0) } else { Node::Union(out_nodes) };
                    Ok(if h_nodes.is_empty() { outer } else { Node::Diff(Box::new(outer), h_nodes) })
                }
                Op::Transform { input, steps } => {
                    let mut sub = Aff3::ID;
                    let mut local_oblique = pre_oblique;
                    for s in steps {
                        let (st, aniso) = eval_tstep_aff3(s, self.env, f)?;
                        if !aniso && !is_axis_aligned_mat3(&st.m) {
                            local_oblique = true;
                        }
                        sub = st.after(&sub);
                    }
                    self.inst_aniso3(*input, aff3.after(&sub), local_oblique, post_pose, suffix)
                }
                Op::Sphere { .. }
                | Op::Cone { .. }
                | Op::Torus { .. }
                | Op::Revolve { .. }
                | Op::Sweep { .. }
                | Op::Loft { .. } => Err(GeomError(format!(
                    "ScaleAniso is unsupported on {} '{}' when anisotropic",
                    f.op.kind(),
                    f.name
                ))),
                Op::Union { ids } => {
                    let v = ids
                        .iter()
                        .map(|cid| self.inst_aniso3(*cid, aff3, pre_oblique, post_pose, suffix))
                        .collect::<GeomResult<Vec<_>>>()?;
                    Ok(Node::Union(v.into_iter().filter(|n| *n != Node::Empty).collect()))
                }
                Op::Intersect { ids } => {
                    let v: Vec<Node> = ids
                        .iter()
                        .map(|cid| self.inst_aniso3(*cid, aff3, pre_oblique, post_pose, suffix))
                        .collect::<GeomResult<Vec<_>>>()?
                        .into_iter()
                        .filter(|n| *n != Node::Empty)
                        .collect();
                    Ok(if v.is_empty() { Node::Empty } else { Node::Inter(v) })
                }
                Op::Difference { a, b } => {
                    let na = self.inst_aniso3(*a, aff3, pre_oblique, post_pose, suffix)?;
                    if na == Node::Empty {
                        return Ok(na);
                    }
                    let nb = b
                        .iter()
                        .map(|cid| self.inst_aniso3(*cid, aff3, pre_oblique, post_pose, suffix))
                        .collect::<GeomResult<Vec<_>>>()?;
                    Ok(Node::Diff(Box::new(na), nb.into_iter().filter(|n| *n != Node::Empty).collect()))
                }
                Op::Imprint { target, .. } => self.inst_aniso3(*target, aff3, pre_oblique, post_pose, suffix),
                _ => Err(GeomError(format!("ScaleAniso is unsupported on {} '{}'", f.op.kind(), f.name))),
            }
        })();
        self.depth -= 1;
        res
    }

    fn inst(&mut self, id: FeatureId, pose: Pose3, suffix: &str) -> GeomResult<Node> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return Ok(Node::Empty);
        }
        self.depth += 1;
        if self.depth > 256 {
            return Err(GeomError(format!("feature '{}' is nested more than 256 levels deep", f.name)));
        }
        let r = self.inst_op(f, pose, suffix);
        self.depth -= 1;
        r
    }

    fn inst_op(&mut self, f: &Feature, pose: Pose3, suffix: &str) -> GeomResult<Node> {
        let pos = |what: &str, v: f64| -> GeomResult<f64> {
            if v > 0.0 && v.is_finite() {
                Ok(v)
            } else {
                Err(GeomError(format!("{} '{}' has {what} {v}; it must be positive", f.op.kind(), f.name)))
            }
        };
        let solid_only = |this: &Self| -> GeomResult<()> {
            if this.sheet.is_some() {
                Err(GeomError(format!(
                    "{} '{}' is a 3D solid; a Sheet requires a 2D profile or 2D boolean",
                    f.op.kind(),
                    f.name
                )))
            } else if this.extrude.is_some() {
                Err(GeomError(format!("{} '{}' is a 3D solid; Extrude requires a 2D profile", f.op.kind(), f.name)))
            } else {
                Ok(())
            }
        };

        match &f.op {
            Op::Rect { .. }
            | Op::RoundedRect { .. }
            | Op::Circle { .. }
            | Op::Ellipse { .. }
            | Op::Polygon { .. }
            | Op::Contour { .. } => {
                let (shape, xf2) = self.eval_basic_profile_shape(f)?;
                self.emit_profile(f, shape, xf2, pose, suffix)
            }
            Op::Fillet2d { .. } | Op::Chamfer2d { .. } | Op::Offset2d { .. } => {
                if self.extrude.is_none() && self.sheet.is_none() {
                    return Err(GeomError(format!(
                        "{} '{}' is a 2D profile: in a 3D model it must be the input of an Extrude or Sheet",
                        f.op.kind(),
                        f.name
                    )));
                }
                let perm = axis_perm(self.extrude.map(|e| e.axis).or_else(|| self.sheet.map(|s| s.axis)).unwrap_or(2));
                let (outers, holes) = eval_2d_profile_loops_with_aff(
                    self.list,
                    &|cid| self.index.get(&cid).copied(),
                    self.env,
                    f.id,
                    Aff2::ID,
                    false,
                    false,
                    &[],
                    perm,
                    0,
                )?;
                self.emit_2d_loops_plc3(f, outers, holes, pose, suffix)
            }
            Op::Polygons { .. } => {
                let _ = &self.polygon_pins;
                let (outers, surviving_holes) = self.eval_polygons_lshapes(f, pose.scale)?;
                let n_out = outers.len();
                let n_holes = surviving_holes.len();
                let mut outer_nodes = Vec::with_capacity(n_out);
                for (pi, shape) in outers.into_iter().enumerate() {
                    let sfx = if n_out == 1 && n_holes == 0 { suffix.to_string() } else { format!("{suffix}[{pi}]") };
                    outer_nodes.push(self.emit_profile(f, shape, Xf2::ID, pose, &sfx)?);
                }
                let mut hole_nodes = Vec::with_capacity(n_holes);
                for (hi, shape) in surviving_holes.into_iter().enumerate() {
                    let sfx = format!("{suffix}[h{hi}]");
                    hole_nodes.push(self.emit_profile(f, shape, Xf2::ID, pose, &sfx)?);
                }
                let outer = if outer_nodes.len() == 1 { outer_nodes.remove(0) } else { Node::Union(outer_nodes) };
                if hole_nodes.is_empty() {
                    Ok(outer)
                } else {
                    Ok(Node::Diff(Box::new(outer), hole_nodes))
                }
            }
            Op::Box { min, max } => {
                solid_only(self)?;
                let (a, b) = (self.ev3_world(min, f, "min corner")?, self.ev3_world(max, f, "max corner")?);
                let lo = [a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])];
                let hi = [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])];
                pos("x extent", hi[0] - lo[0])?;
                pos("y extent", hi[1] - lo[1])?;
                pos("z extent", hi[2] - lo[2])?;
                let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), lo[2].to_bits(), hi[2].to_bits(), 0, 10);
                let solid = SolidGeom::Prism {
                    shape: LShape::Rect { lo: [lo[0], lo[1]], hi: [hi[0], hi[1]] },
                    xf: Xf2::ID,
                    z: (lo[2], hi[2]),
                    axis: 2,
                    style: Style::Box,
                };
                Ok(self.push_prim(key, Prim3::new(f.id, format!("{}{suffix}", f.name), pose, solid, false), 0.0))
            }
            Op::Cylinder { base, axis, r, h } => {
                solid_only(self)?;
                let (bw, rv, hv) =
                    (self.ev3_world(base, f, "base")?, self.ev(r, f, "radius")?, self.ev(h, f, "height")?);
                pos("radius", rv)?;
                pos("height", hv.abs())?;
                let ax = axis.index();
                let pm = axis_perm(ax);
                let c2 = [bw[pm[0]], bw[pm[1]]];
                let zb = bw[pm[2]];
                let zl = (zb.min(zb + hv), zb.max(zb + hv));
                let cpose = pose.after(&axis_pose_3d(ax));
                let key = (f.id, Self::pose_hash(&cpose), suffix.to_string(), zl.0.to_bits(), zl.1.to_bits(), 0, 11);
                let solid = SolidGeom::Prism {
                    shape: LShape::Circle { c: c2, r: rv },
                    xf: Xf2::ID,
                    z: zl,
                    axis: ax,
                    style: Style::Cylinder,
                };
                Ok(self.push_prim(key, Prim3::new(f.id, format!("{}{suffix}", f.name), cpose, solid, false), 0.0))
            }
            Op::Sphere { center, r } => {
                solid_only(self)?;
                let cw = self.ev3_world(center, f, "centre")?;
                let rv = self.ev(r, f, "radius")?;
                pos("radius", rv)?;
                let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), 0, 0, 0, 12);
                let p3 = Prim3::new(
                    f.id,
                    format!("{}{suffix}", f.name),
                    pose,
                    SolidGeom::Body(Body::Sphere { c: cw, r: rv }),
                    false,
                );
                Ok(self.push_prim(key, p3, 0.0))
            }
            Op::Torus { center, axis, major, minor } => {
                solid_only(self)?;
                let cw = self.ev3_world(center, f, "centre")?;
                let big = self.ev(major, f, "major radius")?;
                let small = self.ev(minor, f, "minor radius")?;
                pos("major radius", big)?;
                pos("minor radius", small)?;
                if small >= big {
                    return Err(GeomError(format!(
                        "Torus '{}' has minor radius {small} not smaller than its major radius {big}",
                        f.name
                    )));
                }
                let tpose = pose.after(&Pose3::from_axis(cw, axis.index()));
                let key = (f.id, Self::pose_hash(&tpose), suffix.to_string(), 0, 0, 0, 13);
                let p3 = Prim3::new(
                    f.id,
                    format!("{}{suffix}", f.name),
                    tpose,
                    SolidGeom::Body(Body::Torus { c: [0.0; 3], big, small }),
                    false,
                );
                Ok(self.push_prim(key, p3, 0.0))
            }
            Op::Cone { base, axis, r0, r1, h } => {
                solid_only(self)?;
                let bw = self.ev3_world(base, f, "base")?;
                let (a, b, hh) =
                    (self.ev(r0, f, "bottom radius")?, self.ev(r1, f, "top radius")?, self.ev(h, f, "height")?);
                if a < 0.0 || b < 0.0 || a + b <= 0.0 {
                    return Err(GeomError(format!("Cone '{}' needs non-negative radii, not both zero", f.name)));
                }
                pos("height", hh.abs())?;
                let ax = axis.index();
                let mut base_eff = bw;
                let (ra, rb, h_eff) = if hh >= 0.0 {
                    (a, b, hh)
                } else {
                    base_eff[ax] += hh;
                    (b, a, -hh)
                };
                let cpose = pose.after(&Pose3::from_axis(base_eff, ax));
                let key = (f.id, Self::pose_hash(&cpose), suffix.to_string(), 0, 0, 0, 14);
                let p3 = Prim3::new(
                    f.id,
                    format!("{}{suffix}", f.name),
                    cpose,
                    SolidGeom::Body(Body::Cone { c: [0.0; 3], r0: ra, r1: rb, h: h_eff }),
                    false,
                );
                Ok(self.push_prim(key, p3, 0.0))
            }
            Op::Revolve { profile, axis, center, angle_deg, start_deg } => {
                solid_only(self)?;
                let (start_rad, sweep_rad) = eval_revolve_angles(self.env, f, angle_deg, start_deg)?;
                let cw = self.ev3_world(center, f, "centre")?;
                let pose_det = dot3(pose.axes[0], cross3(pose.axes[1], pose.axes[2]));
                let full_unshifted = (sweep_rad - TAU).abs() <= 1e-10 && start_rad.abs() <= 1e-10 && pose_det >= 0.0;
                if full_unshifted {
                    if let Ok((pts, roles)) = self.profile_raw(*profile) {
                        if pts.iter().any(|p| p[0] < 0.0) {
                            return Err(GeomError(format!(
                                "Revolve '{}': the profile crosses the axis (a point has negative radius); keep the profile at x >= 0",
                                f.name
                            )));
                        }
                        let n = pts.len();
                        for i in 0..n {
                            for j in i + 2..n {
                                if i == 0 && j == n - 1 {
                                    continue;
                                }
                                let (a, b, c2, d) = (pts[i], pts[(i + 1) % n], pts[j], pts[(j + 1) % n]);
                                let (d1, d2, d3, d4) = (
                                    cross2(sub2(b, a), sub2(c2, a)),
                                    cross2(sub2(b, a), sub2(d, a)),
                                    cross2(sub2(d, c2), sub2(a, c2)),
                                    cross2(sub2(d, c2), sub2(b, c2)),
                                );
                                if d1 * d2 < 0.0 && d3 * d4 < 0.0 {
                                    return Err(GeomError(format!(
                                        "Revolve '{}': the profile '{}' crosses itself",
                                        f.name, roles[i]
                                    )));
                                }
                            }
                        }
                        let rpose = pose.after(&Pose3::from_axis(cw, axis.index()));
                        let key = (f.id, Self::pose_hash(&rpose), suffix.to_string(), 0, 0, 0, 15);
                        let rev = Revolved { c: [0.0; 3], pts, roles };
                        let p3 =
                            Prim3::new(f.id, format!("{}{suffix}", f.name), rpose, SolidGeom::Revolved(rev), false);
                        return Ok(self.push_prim(key, p3, 0.0));
                    }
                }
                let (outers, holes) = eval_2d_profile_loops_with_aff(
                    self.list,
                    &|cid| self.index.get(&cid).copied(),
                    self.env,
                    *profile,
                    Aff2::ID,
                    false,
                    false,
                    &[],
                    [0, 1, 2],
                    0,
                )?;
                if outers.is_empty() {
                    return Err(GeomError(format!("Revolve '{}': profile is empty", f.name)));
                }
                let (s_rad, w_rad) =
                    if sweep_rad >= 0.0 { (start_rad, sweep_rad) } else { (start_rad + sweep_rad, -sweep_rad) };
                let rpose = pose.after(&Pose3::from_axis(cw, axis.index()));
                let mut make_rev_prim = |sh: &LShape, xf2: &Xf2, tag_sfx: &str| -> GeomResult<Node> {
                    let raw = shape_to_ccw_dsegs(sh, xf2);
                    let segs = validate_and_orient_contour(raw, &f.name)?;
                    let bb = dsegs_bbox(&segs);
                    let diag = bb.diagonal().max(1e-30);
                    if bb.lo[0] < -1e-12 * diag {
                        return Err(GeomError(format!(
                            "Revolve '{}': the profile crosses the axis (a point has negative radius); keep the profile at x >= 0",
                            f.name
                        )));
                    }
                    let rev = RevolvedSolid {
                        segs: segs.clone(),
                        shape: LShape::Contour { segs },
                        start_rad: s_rad,
                        sweep_rad: w_rad,
                    };
                    let mut sh_h = Hasher64::new();
                    rev.key(&mut sh_h);
                    let key = (f.id, Self::pose_hash(&rpose), tag_sfx.to_string(), sh_h.finish(), 0, 0, 16);
                    let p3 =
                        Prim3::new(f.id, format!("{}{tag_sfx}", f.name), rpose, SolidGeom::RevolvedSolid(rev), false);
                    Ok(self.push_prim(key, p3, 0.0))
                };
                let n_out = outers.len();
                let n_holes = holes.len();
                let mut outer_nodes = Vec::with_capacity(n_out);
                for (pi, (sh, lx)) in outers.iter().enumerate() {
                    let sfx = if n_out == 1 && n_holes == 0 { suffix.to_string() } else { format!("{suffix}[{pi}]") };
                    outer_nodes.push(make_rev_prim(sh, lx, &sfx)?);
                }
                let mut hole_nodes = Vec::with_capacity(n_holes);
                for (hi, (sh, lx)) in holes.iter().enumerate() {
                    hole_nodes.push(make_rev_prim(sh, lx, &format!("{suffix}[h{hi}]"))?);
                }
                let outer = if outer_nodes.len() == 1 { outer_nodes.remove(0) } else { Node::Union(outer_nodes) };
                Ok(if hole_nodes.is_empty() { outer } else { Node::Diff(Box::new(outer), hole_nodes) })
            }
            Op::Extrude { profile, axis, from: z0, to: z1, taper_deg } => {
                solid_only(self)?;
                let (a, b) = (self.ev(z0, f, "z0")?, self.ev(z1, f, "z1")?);
                pos("height", (b - a).abs())?;
                let taper_rad = match taper_deg {
                    Some(t) => self.ev(t, f, "taper angle")?.to_radians(),
                    None => 0.0,
                };
                let saved =
                    self.extrude.replace(ExtrudeCtx { axis: axis.index(), zlo: a.min(b), zhi: a.max(b), taper_rad });
                let r = self.inst(*profile, pose, suffix);
                self.extrude = saved;
                r
            }
            Op::Sweep { profile, spine, up, closed } => {
                solid_only(self)?;
                let segs = self.eval_spine_segs(f, spine)?;
                let up_v = up.as_ref().map(|u| self.ev3_world(u, f, "sweep up vector")).transpose()?;
                let pexpr = self.eval_profile_node(*profile, Xf2::ID, 0, pose.scale, "")?;
                self.profile_to_sweep_node(f, pexpr, (&segs, up_v, *closed), pose, suffix)
            }
            Op::Loft { sections, axis, interp } => {
                solid_only(self)?;
                if sections.len() < 2 {
                    return Err(GeomError(format!("Loft '{}' needs at least 2 cross-section stations", f.name)));
                }
                let mut sec_data = Vec::with_capacity(sections.len());
                for sec in sections {
                    let pexpr = self.eval_profile_node(sec.profile, Xf2::ID, 0, pose.scale, "")?;
                    let Some((shape, xf)) = pexpr.into_single_leaf() else {
                        return Err(GeomError(format!(
                            "Loft '{}' section profile must resolve to a single closed 2D contour",
                            f.name
                        )));
                    };
                    let origin = self.ev3_world(&sec.origin, f, "loft section origin")?;
                    let normal =
                        sec.normal.as_ref().map(|n| self.ev3_world(n, f, "loft section normal")).transpose()?;
                    if let Some(nv) = normal {
                        if !nv.iter().all(|c| c.is_finite()) || norm3(nv) <= 1e-15 {
                            return Err(GeomError(format!(
                                "Loft '{}' has a zero or non-finite section normal",
                                f.name
                            )));
                        }
                    }
                    let up = sec.up.as_ref().map(|u| self.ev3_world(u, f, "loft section up")).transpose()?;
                    if let Some(uv) = up {
                        if !uv.iter().all(|c| c.is_finite()) || norm3(uv) <= 1e-15 {
                            return Err(GeomError(format!(
                                "Loft '{}' has a zero or non-finite section up vector",
                                f.name
                            )));
                        }
                    }
                    sec_data.push(crate::sweep_loft::LoftSectionData { shape, xf, origin, normal, up });
                }
                let loft = crate::sweep_loft::LoftedSolid { sections: sec_data, axis: *axis, interp: *interp };
                loft.validate().map_err(|e| GeomError(format!("Loft '{}': {}", f.name, e.0)))?;
                let solid = SolidGeom::Lofted(loft);
                let mut sh = Hasher64::new();
                solid.key(&mut sh);
                let s_hash = sh.finish();
                let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), s_hash, 0, 0, 4);
                let p3 = Prim3::new(f.id, format!("{}{suffix}", f.name), pose, solid, false);
                Ok(self.push_prim(key, p3, 0.0))
            }
            Op::Transform { input, steps } => {
                let mut evaluated = Vec::with_capacity(steps.len());
                let mut last_aniso: Option<usize> = None;
                for (k, s) in steps.iter().enumerate() {
                    let (aff, is_aniso) = eval_tstep_aff3(s, self.env, f)?;
                    if is_aniso {
                        last_aniso = Some(k);
                    }
                    evaluated.push((s, aff, is_aniso));
                }
                if let Some(idx) = last_aniso {
                    let mut pre = Aff3::ID;
                    let mut pre_oblique = false;
                    for (_, st, aniso) in &evaluated[..idx] {
                        if !*aniso && !is_axis_aligned_mat3(&st.m) {
                            pre_oblique = true;
                        }
                        pre = st.after(&pre);
                    }
                    let pre_and_aniso = evaluated[idx].1.after(&pre);
                    let mut post_pose = Pose3::ID;
                    for (s, _, _) in &evaluated[idx + 1..] {
                        post_pose = self.step_pose(s, f)?.after(&post_pose);
                    }
                    if let Some(ec) = self.extrude {
                        let perm = axis_perm(ec.axis);
                        let Some((aff2, zw_s, zw_t)) = extrude_aff3_to_perm_aff2(&pre_and_aniso, ec.axis, ec.axis)
                        else {
                            return Err(GeomError(format!(
                                "ScaleAniso is unsupported on out-of-plane 2D profile '{}'",
                                f.name
                            )));
                        };
                        let (outers, holes) = eval_2d_profile_loops_with_aff(
                            self.list,
                            &|cid| self.index.get(&cid).copied(),
                            self.env,
                            *input,
                            aff2,
                            pre_oblique,
                            false,
                            &[],
                            perm,
                            0,
                        )?;
                        let za = zw_s * ec.zlo + zw_t;
                        let zb = zw_s * ec.zhi + zw_t;
                        let saved = self.extrude.replace(ExtrudeCtx { zlo: za.min(zb), zhi: za.max(zb), ..ec });
                        let f_in = &self.list.features[self.index[input]];
                        let r = self.emit_2d_loops_plc3(f_in, outers, holes, pose.after(&post_pose), suffix);
                        self.extrude = saved;
                        return r;
                    }
                    if let Some(sc) = self.sheet {
                        let perm = axis_perm(sc.axis);
                        let Some((aff2, zw_s, zw_t)) = extrude_aff3_to_perm_aff2(&pre_and_aniso, sc.axis, sc.axis)
                        else {
                            return Err(GeomError(format!(
                                "ScaleAniso is unsupported on out-of-plane 2D profile '{}'",
                                f.name
                            )));
                        };
                        let (outers, holes) = eval_2d_profile_loops_with_aff(
                            self.list,
                            &|cid| self.index.get(&cid).copied(),
                            self.env,
                            *input,
                            aff2,
                            pre_oblique,
                            false,
                            &[],
                            perm,
                            0,
                        )?;
                        let saved = self.sheet.replace(SheetCtx { z_local: zw_s * sc.z_local + zw_t, ..sc });
                        let f_in = &self.list.features[self.index[input]];
                        let r = self.emit_2d_loops_plc3(f_in, outers, holes, pose.after(&post_pose), suffix);
                        self.sheet = saved;
                        return r;
                    }
                    return self.inst_aniso3(*input, pre_and_aniso, pre_oblique, pose.after(&post_pose), suffix);
                }
                let mut t = Pose3::ID;
                for s in steps {
                    t = self.step_pose(s, f)?.after(&t);
                }
                self.inst(*input, pose.after(&t), suffix)
            }
            Op::Pattern { input, kind, n } => {
                let nn = self.ev(n, f, "count")?;
                if nn.fract() != 0.0 || !(1.0..=MAX_INSTANCES).contains(&nn) {
                    return Err(GeomError(format!(
                        "Pattern '{}' count {nn} must be a whole number between 1 and {MAX_INSTANCES}",
                        f.name
                    )));
                }
                let nn = nn as usize;
                let mut out = Vec::with_capacity(nn);
                for i in 0..nn {
                    let t = match kind {
                        PatternKind::Linear { step } => {
                            let s = self.ev3_world(step, f, "step")?;
                            Pose3 { origin: mul3(s, i as f64), ..Pose3::ID }
                        }
                        PatternKind::Polar { axis, center, total_deg } => {
                            let c = self.ev3_world(center, f, "centre")?;
                            let tot = self.ev(total_deg, f, "angle")?;
                            let ang = (tot * (i as f64) / (nn as f64)).to_radians();
                            let av = match axis {
                                Axis::X => [1.0, 0.0, 0.0],
                                Axis::Y => [0.0, 1.0, 0.0],
                                Axis::Z => [0.0, 0.0, 1.0],
                            };
                            let aff = Aff3::rotation(av, ang, c);
                            Pose3 {
                                origin: aff.t,
                                axes: [
                                    aff.apply_dir([1.0, 0.0, 0.0]),
                                    aff.apply_dir([0.0, 1.0, 0.0]),
                                    aff.apply_dir([0.0, 0.0, 1.0]),
                                ],
                                scale: 1.0,
                            }
                        }
                    };
                    out.push(self.inst(*input, pose.after(&t), &format!("{suffix}[{i}]"))?);
                }
                Ok(Node::Union(out))
            }
            Op::Union { ids } => {
                let v = ids.iter().map(|i| self.inst(*i, pose, suffix)).collect::<GeomResult<Vec<_>>>()?;
                Ok(Node::Union(v.into_iter().filter(|n| *n != Node::Empty).collect()))
            }
            Op::Intersect { ids } => {
                let v = ids.iter().map(|i| self.inst(*i, pose, suffix)).collect::<GeomResult<Vec<_>>>()?;
                let v: Vec<Node> = v.into_iter().filter(|n| *n != Node::Empty).collect();
                Ok(if v.is_empty() { Node::Empty } else { Node::Inter(v) })
            }
            Op::Difference { a, b } => {
                let a = self.inst(*a, pose, suffix)?;
                if a == Node::Empty {
                    return Ok(a);
                }
                let b = b.iter().map(|i| self.inst(*i, pose, suffix)).collect::<GeomResult<Vec<_>>>()?;
                Ok(Node::Diff(Box::new(a), b.into_iter().filter(|n| *n != Node::Empty).collect()))
            }
            Op::Sheet { input, z, thickness, etch_depth } if self.sheet.is_some() => {
                let z0 = self.ev(z, f, "z")?;
                let t_m = self.ev(thickness, f, "thickness")?;
                let t_e = self.ev(etch_depth, f, "etch_depth")?;
                if !t_m.is_finite() || t_m != 0.0 || !t_e.is_finite() || t_e != 0.0 {
                    return Err(GeomError(format!(
                        "Sheet '{}' used inside Imprint/Split tool must have thickness 0 and etch_depth 0",
                        f.name
                    )));
                }
                let saved = self.sheet.replace(SheetCtx { axis: self.default_sheet_axis, z_local: z0 });
                let r = self.inst(*input, pose, suffix);
                self.sheet = saved;
                r
            }
            Op::Imprint { target, tool } => {
                let target_node = collapse_nodes(self.inst_pieces(*target, pose, suffix)?);
                if target_node == Node::Empty {
                    return Ok(Node::Empty);
                }
                self.record_imprint(f, target_node.clone(), *tool, pose, suffix)?;
                Ok(target_node)
            }
            Op::Split { .. } => Ok(collapse_nodes(self.inst_pieces(f.id, pose, suffix)?)),
            Op::Chamfer3d { target, edges, dist } => {
                solid_only(self)?;
                let dist_val = self.ev(dist, f, "dist")?;
                let target_node = self.inst(*target, pose, suffix)?;
                if target_node == Node::Empty {
                    return Ok(Node::Empty);
                }
                let (concave_wedges, convex_wedges) =
                    crate::cad3::build_chamfer_3d_wedges(self.list, f, *target, edges, dist_val, self.env)?;
                let mut cur = target_node;
                if !concave_wedges.is_empty() {
                    let mut union_list = vec![cur];
                    for (wi, w) in concave_wedges.into_iter().enumerate() {
                        let w_pose = Prim3::new(f.id, format!("{}{suffix}", f.name), pose, w.solid, false);
                        let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), w_pose.key, wi as u64, 0, 5);
                        union_list.push(self.push_prim(key, w_pose, 0.0));
                    }
                    cur = Node::Union(union_list);
                }
                if !convex_wedges.is_empty() {
                    let mut cut_list = Vec::with_capacity(convex_wedges.len());
                    for (wi, w) in convex_wedges.into_iter().enumerate() {
                        let w_pose = Prim3::new(f.id, format!("{}{suffix}", f.name), pose, w.solid, false);
                        let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), w_pose.key, wi as u64, 1, 5);
                        cut_list.push(self.push_prim(key, w_pose, 0.0));
                    }
                    cur = Node::Diff(Box::new(cur), cut_list);
                }
                Ok(cur)
            }
            Op::Fillet3d { target, edges, radius } => {
                solid_only(self)?;
                let rad_val = self.ev(radius, f, "radius")?;
                let brep = crate::cad3::build_fillet_3d_solid(self.list, f, *target, edges, rad_val, self.env)?;
                let solid = SolidGeom::Brep(brep);
                let mut sh = Hasher64::new();
                solid.key(&mut sh);
                let s_hash = sh.finish();
                let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), s_hash, 0, 0, 6);
                let p3 = Prim3::new(f.id, format!("{}{suffix}", f.name), pose, solid, false);
                Ok(self.push_prim(key, p3, 0.0))
            }
            Op::Shell { target, thickness, open_faces } => {
                solid_only(self)?;
                let thick_val = self.ev(thickness, f, "thickness")?;
                match crate::cad3::build_shell_output(
                    self.list,
                    f,
                    *target,
                    thick_val,
                    open_faces.as_ref(),
                    &pose,
                    self.env,
                )? {
                    crate::cad3::ShellOutput::DirectBrep(brep) => {
                        let solid = SolidGeom::Brep(brep);
                        let mut sh = Hasher64::new();
                        solid.key(&mut sh);
                        let s_hash = sh.finish();
                        let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), s_hash, 0, 0, 7);
                        let p3 = Prim3::new(f.id, format!("{}{suffix}", f.name), pose, solid, false);
                        Ok(self.push_prim(key, p3, 0.0))
                    }
                    crate::cad3::ShellOutput::SubtractInner(inner_prim) => {
                        let outer_node = self.inst(*target, pose, suffix)?;
                        if outer_node == Node::Empty {
                            return Ok(Node::Empty);
                        }
                        let key = (f.id, Self::pose_hash(&pose), suffix.to_string(), inner_prim.key, 0, 0, 7);
                        let inner_node = self.push_prim(key, *inner_prim, 0.0);
                        Ok(Node::Diff(Box::new(outer_node), vec![inner_node]))
                    }
                }
            }
            Op::ImportPlc { asset_hash, name_prefix, unit_scale } => {
                solid_only(self)?;
                let scale = self.ev(unit_scale, f, "unit_scale")?;
                if !(scale > 0.0 && scale.is_finite()) {
                    return Err(GeomError(format!(
                        "ImportPlc '{}': unit_scale must be finite and positive (got {scale})",
                        f.name
                    )));
                }
                let Some(plc) = self.plc_assets.get(asset_hash) else {
                    return Err(GeomError(format!(
                        "ImportPlc '{}': missing PLC asset '{asset_hash}' in Evaluator plc_assets",
                        f.name
                    )));
                };
                let breps = crate::cad3::tagged_plc_to_breps(plc, &f.name, name_prefix)?;
                let total_pose = if scale == 1.0 {
                    pose
                } else {
                    pose.after(&Pose3 { origin: [0.0; 3], axes: Pose3::ID.axes, scale })
                };
                let mut nodes = Vec::with_capacity(breps.len());
                for (reg, brep) in breps {
                    let solid = SolidGeom::Brep(brep);
                    let mut sh = Hasher64::new();
                    solid.key(&mut sh);
                    let s_hash = sh.finish();
                    let key = (f.id, Self::pose_hash(&total_pose), suffix.to_string(), s_hash, reg as u64, 0, 8);
                    let p3 = Prim3::new(f.id, format!("{}{suffix}", f.name), total_pose, solid, false);
                    nodes.push(self.push_prim(key, p3, 0.0));
                }
                Ok(if nodes.len() == 1 { nodes.remove(0) } else { Node::Union(nodes) })
            }
            op => {
                if matches!(op, Op::Sheet { .. }) {
                    return Err(GeomError(format!(
                        "feature '{}' (Sheet) cannot be used as a shape; place transforms, patterns, or booleans on the 2D profile inside Sheet instead",
                        f.name
                    )));
                }
                Err(GeomError(format!("feature '{}' ({}) cannot be used as a shape", f.name, op.kind())))
            }
        }
    }

    fn record_imprint(
        &mut self,
        f: &Feature,
        target_node: Node,
        tool: FeatureId,
        pose: Pose3,
        suffix: &str,
    ) -> GeomResult<()> {
        let tool_is_lamina = is_2d_profile_or_sheet_tree(tool, &|cid| self.index.get(&cid).copied(), self.list, 0);
        let saved_aux = self.aux_only;
        let saved_sheet = self.sheet;
        self.aux_only = true;
        if tool_is_lamina && self.sheet.is_none() {
            self.sheet = Some(SheetCtx { axis: self.default_sheet_axis, z_local: 0.0 });
        }
        let tool_res = self.inst(tool, pose, suffix);
        self.sheet = saved_sheet;
        self.aux_only = saved_aux;
        let tool_node = tool_res?;
        if tool_node != Node::Empty {
            let mut tool_prims = Vec::new();
            tool_node.leaves(&mut tool_prims);
            tool_prims.sort_unstable();
            tool_prims.dedup();
            self.imprints.push(ImprintSpec3 {
                name: format!("{}{suffix}", f.name),
                feature: f.id,
                target: target_node,
                tool: tool_node,
                tool_is_lamina,
                tool_prims,
            });
        }
        Ok(())
    }

    fn inst_pieces(&mut self, id: FeatureId, pose: Pose3, suffix: &str) -> GeomResult<Vec<Node>> {
        let Some(&fi) = self.index.get(&id) else {
            return Err(GeomError(format!("unknown feature id {id}")));
        };
        let f = &self.list.features[fi];
        if f.suppressed {
            return Ok(vec![Node::Empty]);
        }
        self.depth += 1;
        if self.depth > 256 {
            self.depth -= 1;
            return Err(GeomError(format!("feature '{}' is nested more than 256 levels deep", f.name)));
        }
        let res = (|| -> GeomResult<Vec<Node>> {
            match &f.op {
                Op::Imprint { target, tool } => {
                    let t_pieces = self.inst_pieces(*target, pose, suffix)?;
                    let target_node = collapse_nodes(t_pieces.clone());
                    if target_node != Node::Empty {
                        self.record_imprint(f, target_node, *tool, pose, suffix)?;
                    }
                    Ok(t_pieces)
                }
                Op::Split { target, tool } => {
                    let t_pieces = self.inst_pieces(*target, pose, suffix)?;
                    let tool_is_lamina =
                        is_2d_profile_or_sheet_tree(*tool, &|cid| self.index.get(&cid).copied(), self.list, 0);
                    let saved_aux = self.aux_only;
                    let saved_sheet = self.sheet;
                    self.aux_only = true;
                    if tool_is_lamina && self.sheet.is_none() {
                        self.sheet = Some(SheetCtx { axis: self.default_sheet_axis, z_local: 0.0 });
                    }
                    let tool_res = self.inst(*tool, pose, suffix);
                    self.sheet = saved_sheet;
                    self.aux_only = saved_aux;
                    let raw_tool = tool_res?;
                    if raw_tool == Node::Empty {
                        return Ok(t_pieces);
                    }
                    let split_node = if tool_is_lamina {
                        let mut leaves = Vec::new();
                        raw_tool.leaves(&mut leaves);
                        leaves.sort_unstable();
                        leaves.dedup();
                        let target_bb =
                            t_pieces.iter().fold(Aabb::EMPTY, |acc, n| acc.union(&prim3_node_bbox3(n, &self.prims3)));
                        let diag = target_bb.diagonal().max(1.0);
                        let mc = if target_bb.is_empty() { [0.0; 3] } else { target_bb.center() };
                        let mut slabs = Vec::new();
                        for (si, &li) in leaves.iter().enumerate() {
                            let Some(lp) = self.prims3.get(li) else { continue };
                            if let SolidGeom::Prism { z: (z0, _), .. } = &lp.solid {
                                let q_pt = lp.pose.apply([0.0, 0.0, *z0]);
                                let n = unit3(lp.pose.apply_dir([0.0, 0.0, 1.0]));
                                let off = dot3(n, q_pt);
                                let dist_mc = (dot3(n, mc) - off).abs();
                                let q = sub3(mc, mul3(n, dot3(n, mc) - off));
                                let big = 10.0 * (diag + dist_mc);
                                let poly = half_space_poly3(q, n, 1.0, big, "split");
                                let mut sh_h = Hasher64::new();
                                poly.key(&mut sh_h);
                                let key = (
                                    f.id,
                                    Self::pose_hash(&pose),
                                    format!("{suffix}[s{si}]"),
                                    sh_h.finish(),
                                    li as u64,
                                    0,
                                    30,
                                );
                                let prim_idx_node = {
                                    let saved = self.aux_only;
                                    self.aux_only = true;
                                    let node = self.push_prim(
                                        key,
                                        Prim3::new(
                                            f.id,
                                            format!("{}{suffix}", f.name),
                                            Pose3::ID,
                                            SolidGeom::Poly(poly),
                                            true,
                                        ),
                                        0.0,
                                    );
                                    self.aux_only = saved;
                                    node
                                };
                                slabs.push(prim_idx_node);
                            }
                        }
                        if slabs.is_empty() {
                            raw_tool
                        } else if slabs.len() == 1 {
                            slabs.remove(0)
                        } else {
                            Node::Union(slabs)
                        }
                    } else {
                        raw_tool
                    };
                    let mut out = Vec::with_capacity(t_pieces.len() * 2);
                    for p in t_pieces {
                        if p == Node::Empty {
                            continue;
                        }
                        out.push(Node::Diff(Box::new(p.clone()), vec![split_node.clone()]));
                        out.push(Node::Inter(vec![p, split_node.clone()]));
                    }
                    if out.is_empty() {
                        out.push(Node::Empty);
                    }
                    Ok(out)
                }
                Op::Difference { a, b } => {
                    let a_pieces = self.inst_pieces(*a, pose, suffix)?;
                    let bs: Vec<Node> = b
                        .iter()
                        .map(|cid| self.inst(*cid, pose, suffix))
                        .collect::<GeomResult<Vec<_>>>()?
                        .into_iter()
                        .filter(|n| *n != Node::Empty)
                        .collect();
                    Ok(a_pieces
                        .into_iter()
                        .map(
                            |p| if p == Node::Empty || bs.is_empty() { p } else { Node::Diff(Box::new(p), bs.clone()) },
                        )
                        .collect())
                }
                Op::Transform { input, steps } if !steps.iter().any(|s| matches!(s, TStep::ScaleAniso { .. })) => {
                    let mut t = Pose3::ID;
                    for s in steps {
                        t = self.step_pose(s, f)?.after(&t);
                    }
                    self.inst_pieces(*input, pose.after(&t), suffix)
                }
                _ => Ok(vec![self.inst(id, pose, suffix)?]),
            }
        })();
        self.depth -= 1;
        res
    }
}

/// Builds a world-frame posed 3D [`Plc3Scene`] from `list` with an empty PLC asset map.
pub fn build_plc3_scene(list: &FeatureList, cache: &mut Cache) -> GeomResult<Plc3Scene> {
    let empty = BTreeMap::new();
    build_plc3_scene_with_assets(list, &empty, cache)
}

/// Builds a world-frame posed 3D [`Plc3Scene`] from `list`, resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn build_plc3_scene_with_assets(
    list: &FeatureList,
    plc_assets: &BTreeMap<String, crate::surface3::TaggedPlc>,
    _cache: &mut Cache,
) -> GeomResult<Plc3Scene> {
    list.validate()?;
    check_no_ops_on_sheets(list)?;
    if list.dim != 3 {
        return Err(GeomError("build_plc3_scene requires a 3D FeatureList".into()));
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
    let index: BTreeMap<FeatureId, usize> = list.features.iter().enumerate().map(|(i, f)| (f.id, i)).collect();
    let default_sheet_axis = stack_axis(list).unwrap_or(2);

    let mut b = Plc3Builder {
        list,
        env: &env,
        plc_assets,
        prims3: Vec::new(),
        prim_taper_rad: Vec::new(),
        memo: BTreeMap::new(),
        index,
        depth: 0,
        extrude: None,
        sheet: None,
        default_sheet_axis,
        aux_only: false,
        imprints: Vec::new(),
        polygon_pins: Vec::new(),
    };

    let mut rx: Vec<RegionX> = Vec::new();
    let mut generated_names: BTreeSet<String> = BTreeSet::new();
    let mut sheets: Vec<crate::plc3::SheetSpec> = Vec::new();
    let mut warnings: Vec<String> = Vec::new();

    for r in regions {
        let pieces = b.inst_pieces(r.input, Pose3::ID, "")?;
        if pieces.len() <= 1 {
            let expr = pieces.into_iter().next().unwrap_or(Node::Empty);
            if expr == Node::Empty {
                warnings.push(format!("region '{}' is built from a suppressed or empty feature", r.name));
            }
            rx.push(RegionX {
                name: r.name.clone(),
                kind: r.kind,
                feature: r.input,
                pinned_id: r.pinned_id,
                expr,
                parent: None,
                pml: None,
            });
        } else {
            for (k, expr) in pieces.into_iter().enumerate() {
                let piece_name = format!("{}_{k}", r.name);
                generated_names.insert(piece_name.clone());
                rx.push(RegionX {
                    name: piece_name,
                    kind: r.kind,
                    feature: r.input,
                    pinned_id: if k == 0 { r.pinned_id } else { None },
                    expr,
                    parent: None,
                    pml: None,
                });
            }
        }
    }

    let consumed_tool_sheets = collect_consumed_tool_sheets(list, &|cid| b.index.get(&cid).copied());
    for f in list.features.iter().filter(|f| !f.suppressed) {
        let Op::Sheet { input, z, thickness, etch_depth } = &f.op else { continue };
        if consumed_tool_sheets.contains(&f.id) {
            continue;
        }
        let z0 = b.ev(z, f, "z")?;
        let t_m = b.ev(thickness, f, "thickness")?;
        let t_e = b.ev(etch_depth, f, "etch_depth")?;
        if !t_m.is_finite() || t_m < 0.0 {
            return Err(GeomError(format!("Sheet '{}' has thickness {t_m}; it must be non-negative", f.name)));
        }
        if !t_e.is_finite() || t_e < 0.0 {
            return Err(GeomError(format!("Sheet '{}' has etch_depth {t_e}; it must be non-negative", f.name)));
        }
        if t_m > 0.0 && t_m < 1e-9 {
            return Err(GeomError(format!(
                "Sheet '{}' thickness {t_m:.3e} m is below the minimum 1.0e-9 m nanometer film tolerance",
                f.name
            )));
        }
        if t_e > 0.0 && t_e < 1e-9 {
            return Err(GeomError(format!(
                "Sheet '{}' etch_depth {t_e:.3e} m is below the minimum 1.0e-9 m nanometer trench tolerance",
                f.name
            )));
        }
        b.sheet = Some(SheetCtx { axis: default_sheet_axis, z_local: z0 });
        let expr_res = b.inst(*input, Pose3::ID, "");
        b.sheet = None;
        let expr = expr_res?;
        if expr == Node::Empty {
            warnings.push(format!("sheet '{}' is built from a suppressed or empty feature", f.name));
        } else {
            let mut leaves = Vec::new();
            expr.leaves(&mut leaves);
            leaves.sort_unstable();
            leaves.dedup();
            let sh_pose = leaves
                .first()
                .and_then(|&li| b.prims3.get(li))
                .map_or_else(|| axis_pose_3d(default_sheet_axis), |lp| lp.pose);
            sheets.push(crate::plc3::SheetSpec {
                name: f.name.clone(),
                feature: f.id,
                pose: sh_pose,
                z_local: z0,
                thickness: t_m,
                etch_depth: t_e,
                shape_prims: leaves,
                prims: Vec::new(),
                expr,
            });
        }
    }

    let model_box3 = |prims: &[Prim3]| {
        prims.iter().filter(|p| !p.aux && !p.bbox.is_empty()).fold(Aabb::EMPTY, |a, p| a.union(&p.bbox))
    };
    let mb = model_box3(&b.prims3);
    let diag = mb.diagonal().max(1.0);
    let after = list.features.iter().position(|f| f.id == overlay.id).unwrap_or(0);

    let mut cuts: Vec<([f64; 3], f64, Keep, FeatureId, String)> = Vec::new();
    let mut auto_tags: Vec<(FeatureId, String, String)> = Vec::new();

    // Fold post-Overlay Cuts directly into `b.prims3` + `rx` (and record in `cuts`).
    for f in list.features[after..].iter().filter(|f| !f.suppressed) {
        let Op::Cut { normal, offset, keep } = &f.op else { continue };
        let n_raw = b.ev3_world(normal, f, "normal")?;
        let off_raw = b.ev(offset, f, "offset")?;
        let nl = norm3(n_raw);
        if nl < 1e-12 {
            return Err(GeomError(format!("Cut '{}' needs a nonzero normal", f.name)));
        }
        let n = mul3(n_raw, 1.0 / nl);
        let off = off_raw / nl;
        cuts.push((n, off, *keep, f.id, f.name.clone()));

        let sgn = if *keep == Keep::Above { 1.0 } else { -1.0 };
        let mc = if mb.is_empty() { [0.0; 3] } else { mb.center() };
        let dist_mc = (dot3(n, mc) - off).abs();
        let big = if mb.is_empty() { 10.0 * off.abs().max(1.0) } else { (10.0 * (diag + dist_mc)).max(1e-6) };
        let q = sub3(mc, mul3(n, dot3(n, mc) - off));
        let poly = half_space_poly3(q, n, sgn, big, "cut");
        let cut_idx = b.prims3.len();
        b.prims3.push(Prim3::new(f.id, f.name.clone(), Pose3::ID, SolidGeom::Poly(poly), true));
        b.prim_taper_rad.push(0.0);
        let h = Node::Prim(cut_idx);
        for r in &mut rx {
            if r.expr != Node::Empty {
                r.expr = Node::Inter(vec![std::mem::replace(&mut r.expr, Node::Empty), h.clone()]);
            }
        }
        auto_tags.push((f.id, "cut".to_string(), "symmetry".to_string()));
    }

    // Fold post-Overlay Pml features (OutwardPmlSpec or Inward pieces in world frame `axis = 2`).
    let mut outward_pmls: Vec<OutwardPmlSpec> = Vec::new();
    for f in list.features[after..].iter().filter(|f| !f.suppressed) {
        let Op::Pml {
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
        } = &f.op
        else {
            continue;
        };
        let mark = b.prims3.len();
        let mut target_leaves: Vec<usize> = Vec::new();
        let win = match window.filter(|&w| w != 0) {
            Some(win_id) => {
                let wnode = b.inst(win_id, Pose3::ID, "")?;
                wnode.leaves(&mut target_leaves);
                node_bbox3(&wnode, &b.prims3)
            }
            None => {
                if *mode == PmlGrowMode::Inward {
                    return Err(GeomError(format!(
                        "Pml '{}' in Inward mode requires a window feature (or set mode = Outward)",
                        f.name
                    )));
                }
                let mut bb = Aabb::EMPTY;
                for r in &rx {
                    let cand = r.pml.is_none()
                        && r.parent.is_none()
                        && matches!(r.kind, RegionKind::Material)
                        && (only.is_empty() || only.contains(&r.name));
                    if cand && r.expr != Node::Empty {
                        bb = bb.union(&node_bbox3(&r.expr, &b.prims3));
                        r.expr.leaves(&mut target_leaves);
                    }
                }
                bb
            }
        };
        target_leaves.sort_unstable();
        target_leaves.dedup();
        if win.is_empty() {
            b.prims3.truncate(mark);
            b.prim_taper_rad.truncate(mark);
            b.memo.retain(|_, v| *v < mark);
            return Err(GeomError(format!("Pml '{}' has an empty window", f.name)));
        }

        let tol = (1e-5 * win.diagonal()).max(1e-12);
        // Detect Spherical / Cylindrical / Cartesian in world frame (`axis = 2`).
        let mut det_coord = PmlCoordKind::Cartesian;
        let mut det_center = win.center();
        let mut det_axis = [0.0, 0.0, 1.0];
        let mut det_r_in = 0.0;
        let mut det_z_range = [win.lo[2], win.hi[2]];
        let mut curved_outer = false;
        for &li in &target_leaves {
            if let Some(p3) = b.prims3.get(li) {
                if p3.aux {
                    continue;
                }
                if let SolidGeom::Body(Body::Sphere { c, r }) = p3.solid {
                    let cw = p3.pose.apply(c);
                    let rw = p3.pose.scale * r;
                    if sphere_matches_win(cw, rw, &win, tol) {
                        det_coord = PmlCoordKind::Spherical;
                        det_center = cw;
                        det_r_in = rw;
                        det_z_range = [cw[2] - rw, cw[2] + rw];
                        curved_outer = true;
                        break;
                    }
                } else if let SolidGeom::Prism { shape: LShape::Circle { c, r }, xf, z, .. } = &p3.solid {
                    let ax_w = unit3(p3.pose.axes[2]);
                    if (ax_w[2].abs() - 1.0).abs() <= 1e-9 {
                        let cw = p3.pose.apply([xf.apply(*c)[0], xf.apply(*c)[1], 0.5 * (z.0 + z.1)]);
                        let rw = p3.pose.scale * xf.scale() * (*r);
                        if (cw[0] - rw - win.lo[0]).abs() <= tol
                            && (cw[0] + rw - win.hi[0]).abs() <= tol
                            && (cw[1] - rw - win.lo[1]).abs() <= tol
                            && (cw[1] + rw - win.hi[1]).abs() <= tol
                        {
                            det_coord = PmlCoordKind::Cylindrical;
                            det_center = cw;
                            det_axis = [0.0, 0.0, 1.0];
                            det_r_in = rw;
                            det_z_range = [win.lo[2], win.hi[2]];
                            curved_outer = true;
                        }
                    }
                }
            }
        }

        b.prims3.truncate(mark);
        b.prim_taper_rad.truncate(mark);
        b.memo.retain(|_, v| *v < mark);

        let resolved_coord = if *coord == PmlCoordKind::Auto { det_coord } else { *coord };
        let pml_center = match center {
            Some(ce) => b.ev3_world(ce, f, "center")?,
            None => det_center,
        };
        let pml_axis_vec = match pml_axis {
            Some(ax) => {
                let mut w = [0.0; 3];
                w[ax.index()] = 1.0;
                w
            }
            None => det_axis,
        };
        let r_in = if resolved_coord == PmlCoordKind::Spherical && det_r_in <= 0.0 {
            0.5 * (win.hi[0] - win.lo[0]).max(win.hi[1] - win.lo[1])
        } else {
            det_r_in
        };
        let z_range = det_z_range;

        let is_auto_expr = |e: &crate::expr::Expr| -> bool {
            match e {
                crate::expr::Expr::Text(s) => s.trim().eq_ignore_ascii_case("auto") && b.env.get(s.trim()).is_none(),
                crate::expr::Expr::Num(v) => *mode == PmlGrowMode::Outward && *v <= 0.0,
            }
        };
        let char_span = if r_in > 0.0 {
            2.0 * r_in
        } else {
            (win.hi[0] - win.lo[0]).max(win.hi[1] - win.lo[1]).max(win.hi[2] - win.lo[2])
        };
        let t = if is_auto_expr(thickness) { (0.1 * char_span).max(1e-6) } else { b.ev(thickness, f, "thickness")? };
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
            return Err(GeomError(format!("Pml '{}' needs thickness > 0, layers >= 1 and grading > 0", f.name)));
        }

        let all = [Side::XMin, Side::XMax, Side::YMin, Side::YMax, Side::ZMin, Side::ZMax];
        let sel: Vec<Side> = if sides.is_empty() { all.to_vec() } else { sides.clone() };

        if *mode == PmlGrowMode::Outward {
            outward_pmls.push(OutwardPmlSpec {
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
                r_in,
                z_range,
                regions: only.clone(),
                curved_outer,
            });
            continue;
        }

        // Inward PML pieces in world frame (`axis = 2`).
        let mut pieces: Vec<(Node, [i8; 3], String, PmlRole)> = Vec::new();
        if resolved_coord == PmlCoordKind::Spherical && r_in > 0.0 {
            let in_idx = b.prims3.len();
            b.prims3.push(Prim3::new(
                f.id,
                format!("{}[spherical_in]", f.name),
                Pose3::ID,
                SolidGeom::Body(Body::Sphere { c: pml_center, r: r_in }),
                true,
            ));
            b.prim_taper_rad.push(0.0);
            let out_idx = b.prims3.len();
            b.prims3.push(Prim3::new(
                f.id,
                format!("{}[spherical_out]", f.name),
                Pose3::ID,
                SolidGeom::Body(Body::Sphere { c: pml_center, r: r_in + t }),
                true,
            ));
            b.prim_taper_rad.push(0.0);
            pieces.push((
                Node::Diff(Box::new(Node::Prim(out_idx)), vec![Node::Prim(in_idx)]),
                [1, 1, 1],
                "spherical".into(),
                PmlRole::SphericalShell,
            ));
        } else {
            let mut combos: Vec<[i8; 3]> = Vec::new();
            for code in 0..27usize {
                let mut c = [0i8; 3];
                let mut k = code;
                for ci in &mut c {
                    *ci = (k % 3) as i8 - 1;
                    k /= 3;
                }
                let ok = c != [0, 0, 0]
                    && (0..3).all(|a| c[a] == 0 || sel.contains(&if c[a] < 0 { all[2 * a] } else { all[2 * a + 1] }));
                if ok {
                    combos.push(c);
                }
            }
            combos.sort_by_key(|c| {
                let n = c.iter().filter(|&&x| x != 0).count();
                let single = (0..3).find(|&a| c[a] != 0).map_or(0, |a| 2 * a + (c[a] > 0) as usize);
                (n, if n == 1 { single } else { 0 }, (0..3).rev().map(|a| c[a] + 1).collect::<Vec<_>>())
            });
            for c in &combos {
                let rng = |k: usize| match c[k] {
                    -1 => (win.lo[k] - t, win.lo[k]),
                    0 => (win.lo[k], win.hi[k]),
                    _ => (win.hi[k], win.hi[k] + t),
                };
                let mut toks: Vec<(usize, String)> = (0..3)
                    .filter(|&a| c[a] != 0)
                    .map(|a| (a, format!("{}{}", ["x", "y", "z"][a], if c[a] < 0 { "min" } else { "max" })))
                    .collect();
                toks.sort();
                let piece = toks.into_iter().map(|x| x.1).collect::<Vec<_>>().join("_");
                let (xr, yr, zr) = (rng(0), rng(1), rng(2));
                let idx = b.prims3.len();
                b.prims3.push(Prim3::new(
                    f.id,
                    format!("{}[{piece}]", f.name),
                    Pose3::ID,
                    SolidGeom::Prism {
                        shape: LShape::Rect { lo: [xr.0, yr.0], hi: [xr.1, yr.1] },
                        xf: Xf2::ID,
                        z: zr,
                        axis: 2,
                        style: Style::Box,
                    },
                    true,
                ));
                b.prim_taper_rad.push(0.0);
                let nz = c.iter().filter(|&&x| x != 0).count();
                let role = match nz {
                    1 => PmlRole::Face,
                    2 => PmlRole::Edge,
                    _ => PmlRole::Corner,
                };
                pieces.push((Node::Prim(idx), *c, piece, role));
            }
        }
        let mut out_rx: Vec<RegionX> = Vec::new();
        let pad_bb: Vec<Aabb> = pieces.iter().map(|(n, _, _, _)| node_bbox3(n, &b.prims3)).collect();
        for r in &rx {
            let cand = r.pml.is_none()
                && r.parent.is_none()
                && matches!(r.kind, RegionKind::Material)
                && (only.is_empty() || only.contains(&r.name));
            if !cand || r.expr == Node::Empty {
                out_rx.push(r.clone());
                continue;
            }
            let eb = node_bbox3(&r.expr, &b.prims3);
            let all_pieces: Vec<Node> = pieces.iter().map(|p| p.0.clone()).collect();
            let mut phys = r.clone();
            phys.expr = Node::Diff(Box::new(r.expr.clone()), all_pieces);
            out_rx.push(phys);
            for ((node, c, piece, role), bb) in pieces.iter().zip(&pad_bb) {
                if !eb.overlaps(bb) {
                    continue;
                }
                out_rx.push(RegionX {
                    name: format!("{}.pml_{piece}", r.name),
                    kind: RegionKind::Pml,
                    feature: r.feature,
                    pinned_id: None,
                    expr: Node::Inter(vec![r.expr.clone(), node.clone()]),
                    parent: Some(r.name.clone()),
                    pml: Some(PmlInfo {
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
                        r_in,
                        z_range,
                        layer_grading: lg,
                        role: *role,
                    }),
                });
            }
        }
        rx = out_rx;
    }

    // Also add conductor-cavity Hole regions to `Plc3Scene.regions` for any finite-thickness sheets (`thickness > 0`)
    // so `Plc3Scene::classify` returns `None` inside conductor cavities at `Tier::Classify` as well!
    let Plc3Builder { prims3, prim_taper_rad, imprints, .. } = b;
    let mut generated_regions = BTreeSet::new();
    for (idx, r) in rx.iter().enumerate() {
        if generated_names.contains(&r.name) || r.parent.as_ref().is_some_and(|p| generated_names.contains(p)) {
            generated_regions.insert(idx);
        }
    }
    let mut bounds = model_box3(&prims3);
    for (i, p) in prims3.iter().enumerate() {
        if !p.aux && prim_taper_rad[i] < 0.0 {
            if let SolidGeom::Prism { z, .. } = &p.solid {
                let flare = ((z.1 - z.0).abs() * (-prim_taper_rad[i]).tan()) * p.pose.scale;
                bounds = bounds.union(&p.bbox.pad(flare));
            }
        }
    }

    Ok(Plc3Scene {
        dim: 3,
        env,
        prims3,
        prim_taper_rad,
        regions: rx,
        sheets,
        imprints,
        generated_regions,
        cuts,
        pins: pins.clone(),
        bounds,
        warnings,
        naming: *naming,
        axis: 2,
        auto_tags,
        outward_pmls,
        bvh3: OnceLock::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::Tier;

    #[test]
    fn simplify_large_union_deduplicates_deterministically() {
        let n: usize = if cfg!(miri) { 64 } else { 2_048 };
        let mut prims = Vec::with_capacity(n);
        for i in 0..n {
            let x = i as f64;
            prims.push(Arc::new(
                Prim::new_styled(
                    1,
                    format!("p{i}"),
                    LShape::Rect { lo: [x, 0.0], hi: [x + 0.5, 1.0] },
                    Xf2::ID,
                    false,
                    Style::Plain,
                    (0.0, 0.0),
                    1,
                )
                .unwrap(),
            ));
        }
        let mut children = Vec::with_capacity(2 * n);
        for i in 0..n {
            children.push(Node::Prim(n - 1 - i));
            children.push(Node::Prim(n - 1 - i));
        }
        let simplified = Node::Union(children).simplify(&prims);
        let expected: Vec<Node> = (0..n).map(|i| Node::Prim(n - 1 - i)).collect();
        assert_eq!(simplified, Node::Union(expected));
    }

    #[test]
    fn torus_axis_participates_in_stack_axis_and_refuses_mixed_axes() {
        let mut m = Model::new_3d();
        let host = m.box_("host", (-4.0, -4.0, -4.0), (4.0, 4.0, 4.0));
        let ring = m.push(
            "ring_x",
            Op::Torus {
                center: [1.0.into(), 0.5.into(), (-0.5).into()],
                axis: Axis::X,
                major: 1.5.into(),
                minor: 0.3.into(),
            },
        );
        m.overlay(&[("host", host), ("ring", ring)]);
        let ev = m.eval(Tier::Complex).unwrap();
        assert_eq!(ev.scene().axis, 0);
        // On ring_x (axis X, center (1.0, 0.5, -0.5)), point (1.0, 0.5 + 1.5, -0.5) is inside ring
        assert_eq!(ev.classify([1.0, 2.0, -0.5]), Some(1));
        assert_eq!(ev.classify([1.0, 0.5, -0.5]), Some(0));

        // Adding a Z-cylinder alongside X-torus refuses single-axis `stack_axis`, while evaluating cleanly via `plc3`!
        let mut mixed = Model::new_3d();
        let h2 = mixed.box_("host", (-4.0, -4.0, -4.0), (4.0, 4.0, 4.0));
        let rx = mixed.push(
            "ring_x",
            Op::Torus {
                center: [0.0.into(), 0.0.into(), 0.0.into()],
                axis: Axis::X,
                major: 1.5.into(),
                minor: 0.3.into(),
            },
        );
        let cz = mixed.cylinder_along("cyl_z", Axis::Z, (2.5, 2.5, -1.0), 0.2, 2.0);
        mixed.overlay(&[("host", h2), ("ring", rx), ("cyl", cz)]);
        let err = stack_axis(&mixed.list).expect_err("stack_axis must refuse mixed X torus + Z cylinder").0;
        assert!(err.contains("sweep axis"), "unexpected error: {err}");
        assert!(needs_plc3(&mixed.list));
        let ev_mixed = mixed.eval(Tier::Complex).expect("mixed X torus + Z cylinder evaluates via plc3");
        ev_mixed.complex().check().unwrap();
    }

    #[test]
    fn scene_bvh3_classify_and_sdf_bound_match_brute_force() {
        let mut m = Model::new_3d();
        let host = m.box_("host", (-5.0, -5.0, -5.0), (5.0, 5.0, 5.0));
        let mut rods = Vec::new();
        for ix in -2..=2 {
            for iy in -2..=2 {
                rods.push(m.cylinder(
                    &format!("rod_{}_{}", ix + 2, iy + 2),
                    (ix as f64 * 1.5, iy as f64 * 1.5, -2.0),
                    0.35,
                    4.0,
                ));
            }
        }
        let u = m.union("rods", &rods);
        let pad = m.rect("pad_rect", (-1.0, -1.0), (1.0, 1.0));
        m.sheet("pad", pad, 0.0);
        m.overlay(&[("host", host), ("rods", u)]);
        let ev = m.eval(Tier::Classify).unwrap();
        let sc = ev.scene();

        let mut seed = 0x1234_5678_9ABC_DEF0_u64;
        let mut next_f = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((seed >> 11) as f64) / ((1u64 << 53) as f64) * 12.0 - 6.0
        };
        for _ in 0..64 {
            let p = [next_f(), next_f(), next_f()];
            let brute_bits: Vec<bool> = sc.prims.iter().map(|q| q.sdf3(p, 0.0) < 0.0).collect();
            let brute_cls = sc.region_of(&|i| brute_bits[i]);
            assert_eq!(sc.classify(p), brute_cls, "classify mismatch at {p:?}");

            let margin = 0.8;
            let brute_sdf = sc.prims.iter().filter(|q| !q.aux).map(|q| q.sdf3(p, margin).abs()).fold(margin, f64::min);
            assert!(
                (sc.sdf_bound(p, margin) - brute_sdf).abs() <= 1e-12,
                "sdf_bound mismatch at {p:?}: got {} vs {brute_sdf}",
                sc.sdf_bound(p, margin)
            );
        }
    }
}
