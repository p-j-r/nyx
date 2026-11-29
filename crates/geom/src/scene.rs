//! From a feature list to a *scene*: parameters evaluated, every profile instantiated (with transforms and pattern copies)
//! into world-frame primitives, and one Boolean expression over primitives per overlay region (Cut and Pml already folded
//! in). This is the Classify tier: it needs no arrangement. `Scene::classify` answers inside/outside with the painter rule.

use crate::error::{GeomError, GeomResult};
use crate::expr::Env;
use crate::math::*;
use crate::model::*;
use crate::prim::*;
use std::collections::HashMap;
use std::sync::Arc;

/// Boolean expression over primitive indices.
#[derive(Clone, Debug, PartialEq)]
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
            let mut uniq: Vec<Node> = vec![];
            for n in out {
                if !uniq.contains(&n) {
                    uniq.push(n);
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

/// An evaluated 2D sheet embedded at plane `z` in a 3D layer-stack model, with optional finite metal
/// `thickness` (`[z, z + thickness]`) and substrate `etch_depth` trench (`[z - etch_depth, z]`).
#[derive(Clone, Debug)]
pub struct SheetX {
    pub name: String,
    pub feature: FeatureId,
    pub z: f64,
    pub thickness: f64,
    pub etch_depth: f64,
    pub expr: Node,
}

#[derive(Debug)]
pub struct Scene {
    pub dim: u8,
    pub env: Env,
    pub prims: Vec<Arc<Prim>>,
    pub regions: Vec<RegionX>,
    pub sheets: Vec<SheetX>,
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
    pub(crate) pairs: HashMap<(u64, u64, u64), Arc<crate::arrange::PairRes>>,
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
    /// Region index of the point `p` (painter rule: the last region that contains it wins; holes and voids give `None`).
    pub fn classify(&self, p: V3) -> Option<usize> {
        let bits: Vec<bool> = self.prims.iter().map(|q| q.sdf3(p, 0.0) < 0.0).collect();
        self.region_of(&|i| bits[i])
    }
    pub fn region_of(&self, bit: &dyn Fn(usize) -> bool) -> Option<usize> {
        for (i, r) in self.regions.iter().enumerate().rev() {
            if r.expr.eval(bit) {
                return if matches!(r.kind, RegionKind::Hole | RegionKind::Void) { None } else { Some(i) };
            }
        }
        None
    }
    /// Smallest distance from `p` to any primitive boundary, capped at `margin`.
    pub fn sdf_bound(&self, p: V3, margin: f64) -> f64 {
        self.prims.iter().filter(|q| !q.aux).map(|q| q.sdf3(p, margin).abs()).fold(margin, f64::min)
    }
}

/// The sweep axis shared by all cylinders and extrusions of a model (z when there are none). A 2D model sweeps along y: the
/// wafer frame has the cross-section in the x-z plane and the propagation direction y out of it.
pub fn stack_axis(list: &FeatureList) -> GeomResult<usize> {
    let mut found: Option<(usize, &str)> = None;
    for f in list.features.iter().filter(|f| !f.suppressed) {
        let a = match &f.op {
            Op::Cylinder { axis, .. } | Op::Extrude { axis, .. } | Op::Cone { axis, .. } | Op::Revolve { axis, .. } => {
                axis.index()
            }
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
}

const MAX_INSTANCES: f64 = 100_000.0;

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
        })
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
        match &f.op {
            Op::Rect { min, max } | Op::RoundedRect { min, max, .. } => {
                let (a, b) = (self.ev2(min, f, "min corner")?, self.ev2(max, f, "max corner")?);
                let (lo, hi) = ([a[0].min(b[0]), a[1].min(b[1])], [a[0].max(b[0]), a[1].max(b[1])]);
                pos("width", hi[0] - lo[0])?;
                pos("height", hi[1] - lo[1])?;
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
                if polygon_area(&p).abs()
                    <= 1e-12 * p.iter().map(|q| q[0].abs().max(q[1].abs())).fold(0.0, f64::max).powi(2)
                {
                    return Err(GeomError(format!("Polygon '{}' has zero area", f.name)));
                }
                let (pts, names) = ccw_polygon(&p, &nm);
                self.profile(f, LShape::Poly { pts, names }, xf, suffix)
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
                let c = self.ev3(center, f, "centre")?;
                let k = xf.xy.scale();
                let c = [xf.xy.apply([c[0], c[1]])[0], xf.xy.apply([c[0], c[1]])[1], xf.zs * c[2] + xf.zt];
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
            Op::Revolve { profile, center, .. } => {
                solid_only(self)?;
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
            op => Err(GeomError(format!("feature '{}' ({}) cannot be used as a shape", f.name, op.kind()))),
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
            _ => {}
        }
    }
}

/// Builds the scene of a feature list (validates it first).
pub fn build_scene(list: &FeatureList, cache: &mut Cache) -> GeomResult<Scene> {
    list.validate()?;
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
    };
    for r in regions {
        b.collect_pins(r.input, Xf3::ID, "", 0);
    }
    for f in list.features.iter().filter(|f| !f.suppressed) {
        if let Op::Sheet { input, z, .. } = &f.op {
            if let Ok(z0) = b.ev(z, f, "z") {
                b.sheet_z = Some(z0);
                b.collect_pins(*input, Xf3::ID, "", 0);
                b.sheet_z = None;
            }
        }
    }
    let mut rx: Vec<RegionX> = vec![];
    let mut sheets: Vec<SheetX> = vec![];
    let mut warnings = vec![];
    for r in regions {
        let expr = b.inst(r.input, Xf3::ID, "")?;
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
    }
    for f in list.features.iter().filter(|f| !f.suppressed) {
        let Op::Sheet { input, z, thickness, etch_depth } = &f.op else { continue };
        if dim != 3 {
            return Err(GeomError(format!("Sheet '{}' is a 3D operation; this is a 2D model", f.name)));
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
        b.sheet_z = Some(z0);
        let expr = b.inst(*input, Xf3::ID, "");
        b.sheet_z = None;
        let expr = expr?;
        if expr == Node::Empty {
            warnings.push(format!("sheet '{}' is built from a suppressed or empty feature", f.name));
        } else {
            sheets.push(SheetX { name: f.name.clone(), feature: f.id, z: z0, thickness: t_m, etch_depth: t_e, expr });
        }
    }
    let model_box = |prims: &[Arc<Prim>]| prims.iter().filter(|p| !p.aux).fold(Aabb::EMPTY, |a, p| a.union(&p.bbox3()));
    let diag = model_box(&b.prims).diagonal();
    let mut auto_tags = vec![];
    let after = list.features.iter().position(|f| f.id == overlay.id).unwrap_or(0);
    let big_z = 4.0 * diag + 1.0;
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
            let (z0, z1) = if keep_up { (zc, zc + big_z) } else { (zc - big_z, zc) };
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
            let (q, d) = (mul2(n2, off2), perp(n2));
            let big = 4.0 * diag + 4.0 * off2.abs() + 1.0;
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
    // normalise, then drop primitives that no region or sheet refers to any more
    let mut prims = b.prims;
    for r in &mut rx {
        r.expr = std::mem::replace(&mut r.expr, Node::Empty).simplify(&prims);
    }
    for s in &mut sheets {
        s.expr = std::mem::replace(&mut s.expr, Node::Empty).simplify(&prims);
    }
    sheets.retain(|s| s.expr != Node::Empty);
    let mut used = vec![false; prims.len()];
    let mut leaves = vec![];
    for r in &rx {
        r.expr.leaves(&mut leaves);
    }
    for s in &sheets {
        s.expr.leaves(&mut leaves);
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
    let prims = kept;
    let bounds = model_box(&prims);
    Ok(Scene {
        dim: list.dim,
        env,
        prims,
        regions: rx,
        sheets,
        pins: pins.clone(),
        bounds,
        warnings,
        naming: *naming,
        axis,
        auto_tags,
        outward_pmls,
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
        // 1. Check for outer 3D Sphere host
        for &li in leaves {
            if let Some(Body::Sphere { c, r }) = prims[li].body {
                let sb = Body::Sphere { c, r }.bbox();
                if (0..3).all(|k| (sb.lo[k] - win.lo[k]).abs() <= tol && (sb.hi[k] - win.hi[k]).abs() <= tol) {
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
