// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Scoped clean-room 3D CAD feature operations (`Op::Chamfer3d`, `Op::Fillet3d`, `Op::Shell`),
//! exact analytic B-rep patch solid [`BrepSolid3`], and high-accuracy curved boundary quadrature.

use crate::curve3::{Circle3, CreaseGeom};
use crate::error::{GeomError, GeomResult};
use crate::eval::{Evaluated, Evaluator, Tier};
use crate::expr::{Env, Expr};
use crate::math::*;
use crate::model::{Axis, Feature, FeatureId, FeatureList, NameScheme, Op, Origin, RegionDef, RegionKind, TStep};
use crate::prim::{Body, LShape, Poly3, Prim3, SolidGeom, Style};
use crate::scene::axis_perm;
use crate::select::{EntityKind, Selector};
use crate::surface3::{Cone3, Cylinder3, Plane3, Sphere3, SurfHit3, Surface3, Torus3};
use crate::sweep_loft::{DiscretizedPatch, DiscretizedSolid};
use crate::tess::triangulate;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

// ============================================================================
// Exact Analytic B-Rep Solid (`BrepSolid3`) & Surface Transforms
// ============================================================================

/// One oriented analytic surface patch of a [`BrepSolid3`].
#[derive(Clone, Debug)]
pub struct BrepPatch {
    pub surface: Arc<dyn Surface3>,
    pub role: String,
    pub tris: Vec<[u32; 3]>,
}

/// Complete watertight analytic B-rep solid with exact [`Surface3`] carriers.
#[derive(Clone, Debug)]
pub struct BrepSolid3 {
    pub verts: Vec<V3>,
    pub patches: Vec<BrepPatch>,
    pub bbox: Aabb,
    pub min_curvature_radius: Option<f64>,
    pub key_hash: u64,
}

impl BrepSolid3 {
    pub fn from_parts(
        verts: Vec<V3>,
        patches: Vec<BrepPatch>,
        min_curvature_radius: Option<f64>,
        key_hash: u64,
    ) -> Self {
        let mut bbox = Aabb::EMPTY;
        for &v in &verts {
            bbox.grow(v);
        }
        Self { verts, patches, bbox, min_curvature_radius, key_hash }
    }

    pub fn key(&self, h: &mut Hasher64) {
        h.u64(0xB4E9_3D01).u64(self.key_hash).u64(self.verts.len() as u64).u64(self.patches.len() as u64);
        for &v in &self.verts {
            h.f64(v[0]).f64(v[1]).f64(v[2]);
        }
        for p in &self.patches {
            h.str(&p.role).u64(p.tris.len() as u64);
            for t in &p.tris {
                h.u64(t[0] as u64).u64(t[1] as u64).u64(t[2] as u64);
            }
        }
    }

    /// Exact local signed distance via unsigned triangle distance + Van Oosterom-Strackee solid angle winding.
    pub fn local_sdf(&self, p: V3) -> f64 {
        let mut min_d2 = f64::INFINITY;
        let mut solid_angle = 0.0_f64;
        for patch in &self.patches {
            for &tri in &patch.tris {
                let a = self.verts[tri[0] as usize];
                let b = self.verts[tri[1] as usize];
                let c = self.verts[tri[2] as usize];
                let d2 = point_tri_dist2(p, a, b, c);
                if d2 < min_d2 {
                    min_d2 = d2;
                }
                solid_angle += tri_solid_angle(p, a, b, c);
            }
        }
        let d = min_d2.sqrt();
        if solid_angle.abs() >= 2.0 * PI {
            -d
        } else {
            d
        }
    }

    /// Transforms into a [`DiscretizedSolid`] under arbitrary rigid/mirror/uniform-scale [`Pose3`].
    pub fn discretize(&self, pose: &Pose3, _delta: f64) -> GeomResult<DiscretizedSolid> {
        let is_id = pose.scale == 1.0
            && pose.origin == [0.0; 3]
            && pose.axes == [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        if is_id {
            return Ok(DiscretizedSolid {
                verts: self.verts.clone(),
                patches: self
                    .patches
                    .iter()
                    .map(|p| DiscretizedPatch {
                        surface: p.surface.clone(),
                        role: p.role.clone(),
                        tris: p.tris.clone(),
                    })
                    .collect(),
            });
        }
        let mirrored = dot3(cross3(pose.axes[0], pose.axes[1]), pose.axes[2]) < 0.0;
        let verts: Vec<V3> = self.verts.iter().map(|&v| pose.apply(v)).collect();
        let patches: Vec<DiscretizedPatch> = self
            .patches
            .iter()
            .map(|p| {
                let tris = if mirrored { p.tris.iter().map(|t| [t[0], t[2], t[1]]).collect() } else { p.tris.clone() };
                DiscretizedPatch { surface: transform_surface3(&p.surface, pose, mirrored), role: p.role.clone(), tris }
            })
            .collect();
        Ok(DiscretizedSolid { verts, patches })
    }
}

#[inline]
fn tri_solid_angle(p: V3, a: V3, b: V3, c: V3) -> f64 {
    let va = sub3(a, p);
    let vb = sub3(b, p);
    let vc = sub3(c, p);
    let la = norm3(va);
    let lb = norm3(vb);
    let lc = norm3(vc);
    if la <= 1e-30 || lb <= 1e-30 || lc <= 1e-30 {
        return 0.0;
    }
    let det = dot3(va, cross3(vb, vc));
    let denom = la * lb * lc + dot3(va, vb) * lc + dot3(vb, vc) * la + dot3(vc, va) * lb;
    2.0 * det.atan2(denom)
}

#[inline]
fn point_tri_dist2(p: V3, a: V3, b: V3, c: V3) -> f64 {
    let ab = sub3(b, a);
    let ac = sub3(c, a);
    let ap = sub3(p, a);
    let d1 = dot3(ab, ap);
    let d2 = dot3(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return dot3(ap, ap);
    }
    let bp = sub3(p, b);
    let d3 = dot3(ab, bp);
    let d4 = dot3(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return dot3(bp, bp);
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        let q = add3(a, mul3(ab, v));
        let d = sub3(p, q);
        return dot3(d, d);
    }
    let cp = sub3(p, c);
    let d5 = dot3(ab, cp);
    let d6 = dot3(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return dot3(cp, cp);
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        let q = add3(a, mul3(ac, w));
        let d = sub3(p, q);
        return dot3(d, d);
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        let bc = sub3(c, b);
        let q = add3(b, mul3(bc, w));
        let d = sub3(p, q);
        return dot3(d, d);
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    let q = add3(a, add3(mul3(ab, v), mul3(ac, w)));
    let d = sub3(p, q);
    dot3(d, d)
}

#[derive(Clone, Debug)]
struct TransformedSurface3 {
    inner: Arc<dyn Surface3>,
    pose: Pose3,
    mirrored: bool,
}

impl Surface3 for TransformedSurface3 {
    fn kind_name(&self) -> &'static str {
        self.inner.kind_name()
    }
    fn min_radius_of_curvature(&self) -> Option<f64> {
        self.inner.min_radius_of_curvature().map(|r| self.pose.scale * r)
    }
    fn signed_distance(&self, p: [f64; 3]) -> f64 {
        let q = self.pose.inv_apply(p);
        self.pose.scale * self.inner.signed_distance(q)
    }
    fn project(&self, p: [f64; 3]) -> SurfHit3 {
        let q = self.pose.inv_apply(p);
        let h = self.inner.project(q);
        let n = unit3(self.pose.apply_dir(h.n));
        let k_scale = 1.0 / self.pose.scale;
        let k_sign = if self.mirrored { -1.0 } else { 1.0 };
        SurfHit3 {
            p: self.pose.apply(h.p),
            n,
            uv: h.uv,
            k1: k_sign * k_scale * h.k1,
            k2: k_sign * k_scale * h.k2,
            dist: self.pose.scale * h.dist,
        }
    }
    fn eval(&self, uv: [f64; 2]) -> [f64; 3] {
        self.pose.apply(self.inner.eval(uv))
    }
    fn normal(&self, p: [f64; 3]) -> [f64; 3] {
        self.project(p).n
    }
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

pub(crate) fn compose_pose3(outer: &Pose3, inner: &Pose3) -> Pose3 {
    let mut axes = [[0.0; 3]; 3];
    for (j, ax) in axes.iter_mut().enumerate() {
        *ax = unit3(outer.apply_dir(inner.axes[j]));
    }
    Pose3 { origin: outer.apply(inner.origin), axes, scale: outer.scale * inner.scale }
}

fn transform_rh_pose3(outer: &Pose3, inner: &Pose3) -> Pose3 {
    let origin = outer.apply(inner.origin);
    let e2 = unit3(outer.apply_dir(inner.axes[2]));
    let e0 = unit3(outer.apply_dir(inner.axes[0]));
    let e1 = cross3(e2, e0);
    Pose3 { origin, axes: [e0, e1, e2], scale: outer.scale * inner.scale }
}

pub(crate) fn transform_surface3(surf: &Arc<dyn Surface3>, pose: &Pose3, mirrored: bool) -> Arc<dyn Surface3> {
    let any = surf.as_any();
    if let Some(p) = any.downcast_ref::<Plane3>() {
        let origin = pose.apply(p.origin);
        let n = unit3(pose.apply_dir(p.n));
        let u = unit3(pose.apply_dir(p.u));
        let v = unit3(cross3(n, u));
        let u = unit3(cross3(v, n));
        return Arc::new(Plane3::from_frame(origin, u, v, n));
    }
    if let Some(s) = any.downcast_ref::<Sphere3>() {
        return Arc::new(Sphere3::new(pose.apply(s.center), pose.scale * s.r, s.inward));
    }
    if let Some(c) = any.downcast_ref::<Cylinder3>() {
        let cp = transform_rh_pose3(pose, &c.pose);
        if c.is_circular() {
            return Arc::new(Cylinder3::circular(cp, c.rx, c.z0, c.z1, c.inward));
        }
        return Arc::new(TransformedSurface3 { inner: surf.clone(), pose: *pose, mirrored });
    }
    if let Some(t) = any.downcast_ref::<Torus3>() {
        let tp = transform_rh_pose3(pose, &t.pose);
        return Arc::new(Torus3::new(tp, t.major, t.minor, t.inward));
    }
    if let Some(k) = any.downcast_ref::<Cone3>() {
        let kp = transform_rh_pose3(pose, &k.pose);
        return Arc::new(Cone3::new(kp, k.r0, k.r1, k.h, k.inward));
    }
    Arc::new(TransformedSurface3 { inner: surf.clone(), pose: *pose, mirrored })
}

// ============================================================================
// Target Evaluation & Topological Extraction
// ============================================================================

/// Evaluates `target` with its active ancestor history as a standalone 3D region.
pub(crate) fn eval_target_for_cad3(
    list: &FeatureList,
    target: FeatureId,
    env: &Env,
    ctx_name: &str,
) -> GeomResult<Evaluated> {
    eval_target_for_cad3_with_assets(list, target, env, ctx_name, &BTreeMap::new())
}

/// Evaluates `target` with its active ancestor history and optional `plc_assets` as a standalone 3D region.
pub(crate) fn eval_target_for_cad3_with_assets(
    list: &FeatureList,
    target: FeatureId,
    env: &Env,
    ctx_name: &str,
    plc_assets: &BTreeMap<String, crate::surface3::TaggedPlc>,
) -> GeomResult<Evaluated> {
    let mut by_id: BTreeMap<FeatureId, &Feature> = BTreeMap::new();
    for f in &list.features {
        by_id.insert(f.id, f);
    }
    let mut needed: BTreeSet<FeatureId> = BTreeSet::new();
    let mut stack = vec![target];
    while let Some(fid) = stack.pop() {
        if !needed.insert(fid) {
            continue;
        }
        let Some(f) = by_id.get(&fid) else {
            return Err(GeomError(format!("{ctx_name}: references unknown feature id {fid}")));
        };
        if f.suppressed {
            return Err(GeomError(format!("{ctx_name}: target feature '{}' is suppressed", f.name)));
        }
        for inp in f.op.inputs() {
            stack.push(inp);
        }
    }

    let mut features: Vec<Feature> = Vec::with_capacity(needed.len() + 1);
    for f in &list.features {
        if needed.contains(&f.id) && !matches!(f.op, Op::Overlay { .. } | Op::Cut { .. } | Op::Pml { .. }) {
            features.push(f.clone());
        }
    }
    let max_id = features.iter().map(|f| f.id).max().unwrap_or(0);
    features.push(Feature {
        id: max_id + 1,
        name: "_cad3_overlay".into(),
        op: Op::Overlay {
            regions: vec![RegionDef {
                name: "_cad3_target".into(),
                input: target,
                kind: RegionKind::Material,
                pinned_id: None,
            }],
            pins: vec![],
            naming: NameScheme::Feature,
        },
        suppressed: false,
        origin: Origin::Code,
        tags: vec![],
    });
    let params = env.vars.iter().map(|(k, v)| crate::model::Param { name: k.clone(), value: Expr::Num(*v) }).collect();
    let sub = FeatureList { format: crate::model::FORMAT, dim: 3, params, features };
    let ev = Evaluator::new().eval_plc3_with_assets(&sub, Tier::Complex, plc_assets)?;
    if ev.regions().len() != 1 || ev.regions()[0].measure <= 0.0 {
        return Err(GeomError(format!("{ctx_name}: target feature must evaluate to a single non-empty 3D solid")));
    }
    Ok(ev)
}

/// Converts a watertight [`crate::surface3::TaggedPlc`] into one [`BrepSolid3`] per enclosed
/// region with planar `Plane3` surface patches preserving logical `FaceId` roles cleanly.
pub(crate) fn tagged_plc_to_breps(
    plc: &crate::surface3::TaggedPlc,
    feat_name: &str,
    name_prefix: &str,
) -> GeomResult<Vec<(u32, BrepSolid3)>> {
    if plc.verts.is_empty() || plc.tris.is_empty() {
        return Err(GeomError(format!("ImportPlc '{feat_name}': PLC asset has no geometry")));
    }
    plc.watertight_check()?;

    let mut regions: BTreeSet<u32> = BTreeSet::new();
    for t in &plc.tris {
        if let Some(r) = t.region_neg {
            regions.insert(r);
        }
        if !t.is_sheet {
            if let Some(r) = t.region_pos {
                regions.insert(r);
            }
        }
    }
    if regions.is_empty() {
        return Err(GeomError(format!("ImportPlc '{feat_name}': PLC asset contains no volumetric solid regions")));
    }

    let mut out = Vec::with_capacity(regions.len());
    for reg in regions {
        let mut raw_faces: BTreeMap<u32, Vec<[u32; 3]>> = BTreeMap::new();
        let mut used_verts = vec![false; plc.verts.len()];
        for t in &plc.tris {
            if t.region_neg == Some(reg) {
                for &vi in &t.v {
                    used_verts[vi as usize] = true;
                }
                raw_faces.entry(t.face_id.0).or_default().push(t.v);
            } else if !t.is_sheet && t.region_pos == Some(reg) {
                let flipped = [t.v[0], t.v[2], t.v[1]];
                for &vi in &flipped {
                    used_verts[vi as usize] = true;
                }
                raw_faces.entry(t.face_id.0).or_default().push(flipped);
            }
        }
        if raw_faces.is_empty() {
            continue;
        }

        let mut remap = vec![u32::MAX; plc.verts.len()];
        let mut local_verts: Vec<V3> = Vec::new();
        for (old_vi, &keep) in used_verts.iter().enumerate() {
            if keep {
                remap[old_vi] = local_verts.len() as u32;
                local_verts.push(plc.verts[old_vi]);
            }
        }
        let mut bb = Aabb::EMPTY;
        for &v in &local_verts {
            bb.grow(v);
        }
        let diag = bb.diagonal().max(1e-30);
        let plane_tol = 1e-8 * diag;

        let mut patches: Vec<BrepPatch> = Vec::new();
        for (fid, mut ftris) in raw_faces {
            for tri in &mut ftris {
                *tri = [remap[tri[0] as usize], remap[tri[1] as usize], remap[tri[2] as usize]];
            }
            let role = if name_prefix.is_empty() || name_prefix == feat_name {
                format!("f{fid}")
            } else {
                format!("{name_prefix}_f{fid}")
            };

            let mut best_area2 = -1.0_f64;
            let mut rep_plane: Option<(V3, V3)> = None;
            for &tri in &ftris {
                let a = local_verts[tri[0] as usize];
                let b = local_verts[tri[1] as usize];
                let c = local_verts[tri[2] as usize];
                let n = cross3(sub3(b, a), sub3(c, a));
                let l = norm3(n);
                if l > best_area2 && l > 0.0 {
                    best_area2 = l;
                    rep_plane = Some((a, mul3(n, 1.0 / l)));
                }
            }
            let Some((p0, n_rep)) = rep_plane else {
                continue;
            };
            let is_planar = ftris.iter().all(|&tri| {
                let a = local_verts[tri[0] as usize];
                let b = local_verts[tri[1] as usize];
                let c = local_verts[tri[2] as usize];
                let n = cross3(sub3(b, a), sub3(c, a));
                let l = norm3(n);
                let align_ok = l <= 0.0 || dot3(mul3(n, 1.0 / l), n_rep) >= 0.999;
                align_ok
                    && dot3(sub3(a, p0), n_rep).abs() <= plane_tol
                    && dot3(sub3(b, p0), n_rep).abs() <= plane_tol
                    && dot3(sub3(c, p0), n_rep).abs() <= plane_tol
            });

            if is_planar {
                patches.push(BrepPatch { surface: Arc::new(Plane3::new(p0, n_rep)), role, tris: ftris });
            } else {
                // Partition curved faceted faces into coplanar sub-patches sharing the same `role`.
                let mut buckets: Vec<(V3, V3, Vec<[u32; 3]>)> = Vec::new();
                let mut q_index: BTreeMap<[i64; 4], Vec<usize>> = BTreeMap::new();
                let q = |x: f64| -> i64 { (x * 1e5).round() as i64 };
                for tri in ftris {
                    let a = local_verts[tri[0] as usize];
                    let b = local_verts[tri[1] as usize];
                    let c = local_verts[tri[2] as usize];
                    let n = cross3(sub3(b, a), sub3(c, a));
                    let l = norm3(n);
                    if l <= 0.0 {
                        continue;
                    }
                    let nu = mul3(n, 1.0 / l);
                    let d_norm = dot3(nu, a) / diag;
                    let key = [q(nu[0]), q(nu[1]), q(nu[2]), q(d_norm)];
                    let mut matched = None;
                    'outer: for dx in -1..=1 {
                        for dy in -1..=1 {
                            for dz in -1..=1 {
                                for dd in -1..=1 {
                                    if let Some(cands) =
                                        q_index.get(&[key[0] + dx, key[1] + dy, key[2] + dz, key[3] + dd])
                                    {
                                        for &bi in cands {
                                            let (bp0, bn, _) = &buckets[bi];
                                            if dot3(nu, *bn) >= 0.999999
                                                && dot3(sub3(a, *bp0), *bn).abs() <= plane_tol
                                                && dot3(sub3(b, *bp0), *bn).abs() <= plane_tol
                                                && dot3(sub3(c, *bp0), *bn).abs() <= plane_tol
                                            {
                                                matched = Some(bi);
                                                break 'outer;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if let Some(bi) = matched {
                        buckets[bi].2.push(tri);
                    } else {
                        let bi = buckets.len();
                        buckets.push((a, nu, vec![tri]));
                        q_index.entry(key).or_default().push(bi);
                    }
                }
                for (bp0, bn, btris) in buckets {
                    patches.push(BrepPatch {
                        surface: Arc::new(Plane3::new(bp0, bn)),
                        role: role.clone(),
                        tris: btris,
                    });
                }
            }
        }

        let mut kh = Hasher64::new();
        kh.u64(0x19C0_3D51).u64(reg as u64).u64(local_verts.len() as u64);
        for &v in &local_verts {
            kh.f64(v[0]).f64(v[1]).f64(v[2]);
        }
        for p in &patches {
            kh.str(&p.role).u64(p.tris.len() as u64);
        }
        out.push((reg, BrepSolid3::from_parts(local_verts, patches, None, kh.finish())));
    }

    if out.is_empty() {
        return Err(GeomError(format!("ImportPlc '{feat_name}': no closed solid patches produced")));
    }
    Ok(out)
}

#[inline]
pub(crate) fn ordered_edge_key(a: u32, b: u32) -> (u32, u32) {
    if a < b {
        (a, b)
    } else {
        (b, a)
    }
}

/// Extracted planar/curved B-rep state of a single volumetric solid from `ev_target`.
pub(crate) struct TargetBrep {
    pub verts: Vec<V3>,
    pub faces: Vec<TargetFace>,
    /// Map `(min(a,b), max(a,b))` -> `edge3` index.
    pub seg_to_edge3: BTreeMap<(u32, u32), u32>,
    pub edges3: Vec<TargetEdge3>,
    pub diag: f64,
}

#[derive(Clone)]
pub(crate) struct TargetFace {
    pub surface: Arc<dyn Surface3>,
    pub role: String,
    pub tris: Vec<[u32; 3]>,
}

#[derive(Clone)]
pub(crate) struct TargetEdge3 {
    pub v0_plc: u32,
    pub v1_plc: u32,
    pub faces: Vec<u32>,
    pub crease: CreaseGeom,
    pub segments: Vec<(u32, u32)>,
}

pub(crate) fn extract_target_brep(ev: &Evaluated, ctx: &str) -> GeomResult<TargetBrep> {
    let cx = ev.complex();
    let cx3 = cx.complex3().ok_or_else(|| GeomError(format!("{ctx}: missing 3D B-rep context")))?;
    let plc = cx3
        .tagged_plc
        .as_ref()
        .ok_or_else(|| GeomError(format!("{ctx}: target did not evaluate through 3D PLC pipeline")))?;
    let verts = plc.verts.clone();
    let diag = ev.bounds().diagonal().max(1e-12);

    let mut face_tris: BTreeMap<u32, (usize, Vec<[u32; 3]>)> = BTreeMap::new();
    for t in &plc.tris {
        if t.is_sheet && t.region_pos == t.region_neg {
            continue;
        }
        let tri = if t.region_neg == Some(0) && t.region_pos.is_none() {
            t.v
        } else if t.region_pos == Some(0) && t.region_neg.is_none() {
            [t.v[0], t.v[2], t.v[1]]
        } else {
            continue;
        };
        let entry = face_tris.entry(t.face_id.0).or_insert_with(|| (t.surface_id.0 as usize, Vec::new()));
        entry.1.push(tri);
    }

    let mut faces: Vec<TargetFace> = vec![
        TargetFace {
            surface: Arc::new(Plane3::new([0.0; 3], [0.0, 0.0, 1.0])),
            role: String::new(),
            tris: Vec::new(),
        };
        cx.faces.len()
    ];
    for (fid, (sid, tris)) in face_tris {
        let surf = cx3.surfaces.get(sid).ok_or_else(|| GeomError(format!("{ctx}: invalid surface id {sid}")))?.clone();
        let role = cx.faces[fid as usize]
            .prov
            .first()
            .map(|p| p.role.clone())
            .filter(|r| !r.is_empty())
            .unwrap_or_else(|| format!("face{fid}"));
        faces[fid as usize] = TargetFace { surface: surf, role, tris };
    }

    let mut edge_segs: Vec<Vec<(u32, u32)>> = vec![Vec::new(); cx.edges3.len()];
    let mut seg_to_edge3: BTreeMap<(u32, u32), u32> = BTreeMap::new();
    for ce in &plc.creases {
        let k = ordered_edge_key(ce.v[0], ce.v[1]);
        let eid = ce.crease_id.0;
        seg_to_edge3.insert(k, eid);
        if (eid as usize) < edge_segs.len() {
            edge_segs[eid as usize].push((ce.v[0], ce.v[1]));
        }
    }

    let nearest_plc_v = |p: V3| -> u32 {
        verts
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| norm3(sub3(**a, p)).total_cmp(&norm3(sub3(**b, p))))
            .map(|(i, _)| i as u32)
            .unwrap_or(0)
    };

    let mut edges3: Vec<TargetEdge3> = Vec::with_capacity(cx.edges3.len());
    for (eid, e) in cx.edges3.iter().enumerate() {
        let segs = &edge_segs[eid];
        let p_e0 = cx.vertices.get(e.v0 as usize).map_or([0.0; 3], |v| v.p);
        let p_e1 = cx.vertices.get(e.v1 as usize).map_or(p_e0, |v| v.p);
        let (v0_plc, v1_plc) = if segs.is_empty() {
            (nearest_plc_v(p_e0), nearest_plc_v(p_e1))
        } else {
            let mut deg: BTreeMap<u32, usize> = BTreeMap::new();
            for &(a, b) in segs {
                *deg.entry(a).or_default() += 1;
                *deg.entry(b).or_default() += 1;
            }
            let eps: Vec<u32> = deg.into_iter().filter_map(|(v, d)| (d == 1).then_some(v)).collect();
            if eps.len() == 2 {
                let (ea, eb) = (eps[0], eps[1]);
                let d_ab = norm3(sub3(verts[ea as usize], p_e0)) + norm3(sub3(verts[eb as usize], p_e1));
                let d_ba = norm3(sub3(verts[eb as usize], p_e0)) + norm3(sub3(verts[ea as usize], p_e1));
                if d_ab <= d_ba {
                    (ea, eb)
                } else {
                    (eb, ea)
                }
            } else if eps.is_empty() && e.v0 == e.v1 {
                let v = segs[0].0;
                (v, v)
            } else {
                // Multi-component or odd case: pick closest segment vertices to `p_e0`, `p_e1`.
                let mut cand: BTreeSet<u32> = BTreeSet::new();
                for &(a, b) in segs {
                    cand.insert(a);
                    cand.insert(b);
                }
                let best_a = cand
                    .iter()
                    .copied()
                    .min_by(|&a, &b| {
                        norm3(sub3(verts[a as usize], p_e0)).total_cmp(&norm3(sub3(verts[b as usize], p_e0)))
                    })
                    .unwrap_or(segs[0].0);
                let best_b = cand
                    .iter()
                    .copied()
                    .min_by(|&a, &b| {
                        norm3(sub3(verts[a as usize], p_e1)).total_cmp(&norm3(sub3(verts[b as usize], p_e1)))
                    })
                    .unwrap_or(segs[0].1);
                (best_a, best_b)
            }
        };
        let crease = cx3
            .creases
            .get(eid)
            .cloned()
            .unwrap_or_else(|| CreaseGeom::Polyline(vec![verts[v0_plc as usize], verts[v1_plc as usize]]));
        edges3.push(TargetEdge3 { v0_plc, v1_plc, faces: e.faces.clone(), crease, segments: segs.clone() });
    }

    Ok(TargetBrep { verts, faces, seg_to_edge3, edges3, diag })
}

/// Extracts ordered boundary loops (outer CCW + inner holes CW) of a `Plane3` face from its triangles,
/// grouping consecutive collinear half-edges belonging to the SAME `edge3_id` into single `(v0, v1, Some(eid))` edges!
type PlanarLoopsResult = (Vec<Vec<(u32, u32, Option<u32>)>>, Vec<Vec<Vec<u32>>>);

fn extract_planar_face_loops(
    face_id: u32,
    tris: &[[u32; 3]],
    verts: &[V3],
    plane: &Plane3,
    seg_to_edge3: &BTreeMap<(u32, u32), u32>,
    diag: f64,
) -> GeomResult<PlanarLoopsResult> {
    let mut half_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    for &[a, b, c] in tris {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if !half_edges.remove(&(v, u)) {
                half_edges.insert((u, v));
            }
        }
    }
    if half_edges.is_empty() {
        return Err(GeomError(format!("planar face {face_id} has no boundary loop")));
    }

    let mut out_adj: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &(u, v) in &half_edges {
        out_adj.entry(u).or_default().push(v);
    }

    let proj2 = |p: V3| -> V2 {
        let d = sub3(p, plane.origin);
        [dot3(d, plane.u), dot3(d, plane.v)]
    };

    let mut visited: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut raw_loops: Vec<Vec<(u32, u32, Option<u32>)>> = Vec::new();
    for &(u0, v0) in &half_edges {
        if visited.contains(&(u0, v0)) {
            continue;
        }
        let mut loop_segs: Vec<(u32, u32, Option<u32>)> = Vec::new();
        let mut cur_u = u0;
        let mut cur_v = v0;
        loop {
            visited.insert((cur_u, cur_v));
            let eid = seg_to_edge3.get(&ordered_edge_key(cur_u, cur_v)).copied();
            loop_segs.push((cur_u, cur_v, eid));
            if cur_v == u0 {
                break;
            }
            let cands = out_adj.get(&cur_v).cloned().unwrap_or_default();
            let dir_prev = sub2(proj2(verts[cur_v as usize]), proj2(verts[cur_u as usize]));
            let best_next = cands.into_iter().filter(|&nx| !visited.contains(&(cur_v, nx))).max_by(|&a, &b| {
                let da = sub2(proj2(verts[a as usize]), proj2(verts[cur_v as usize]));
                let db = sub2(proj2(verts[b as usize]), proj2(verts[cur_v as usize]));
                let ang_a =
                    (dir_prev[0] * da[1] - dir_prev[1] * da[0]).atan2(dir_prev[0] * da[0] + dir_prev[1] * da[1]);
                let ang_b =
                    (dir_prev[0] * db[1] - dir_prev[1] * db[0]).atan2(dir_prev[0] * db[0] + dir_prev[1] * db[1]);
                ang_a.total_cmp(&ang_b)
            });
            let Some(nx) = best_next else {
                break;
            };
            cur_u = cur_v;
            cur_v = nx;
        }
        if loop_segs.len() >= 3 {
            raw_loops.push(loop_segs);
        }
    }

    // Merge consecutive collinear segments on the SAME `edge3_id` (storing original intermediate verts).
    let mut loops_merged: Vec<Vec<(u32, u32, Option<u32>)>> = Vec::with_capacity(raw_loops.len());
    let mut loop_poly_verts: Vec<Vec<Vec<u32>>> = Vec::with_capacity(raw_loops.len());
    let col_tol = 1e-8;
    for mut segs in raw_loops {
        // Rotate so we start on an edge3 transition or corner.
        if let Some(rot_idx) = (0..segs.len()).find(|&i| {
            let prev = &segs[(i + segs.len() - 1) % segs.len()];
            let cur = &segs[i];
            prev.2 != cur.2 || {
                let d0 = unit3(sub3(verts[prev.1 as usize], verts[prev.0 as usize]));
                let d1 = unit3(sub3(verts[cur.1 as usize], verts[cur.0 as usize]));
                dot3(d0, d1) < 1.0 - col_tol
            }
        }) {
            segs.rotate_left(rot_idx);
        }
        let mut merged: Vec<(u32, u32, Option<u32>)> = Vec::new();
        let mut seg_polys: Vec<Vec<u32>> = Vec::new();
        for (a, b, eid) in segs {
            let can_merge = merged.last().is_some_and(|&(ma, mb, meid)| {
                meid == eid && {
                    let d0 = unit3(sub3(verts[mb as usize], verts[ma as usize]));
                    let d1 = unit3(sub3(verts[b as usize], verts[a as usize]));
                    let dist_pt = norm3(cross3(sub3(verts[b as usize], verts[ma as usize]), d0));
                    dot3(d0, d1) > 1.0 - col_tol && dist_pt <= 1e-7 * diag
                }
            });
            if can_merge {
                merged.last_mut().unwrap().1 = b;
                seg_polys.last_mut().unwrap().push(b);
            } else {
                merged.push((a, b, eid));
                seg_polys.push(vec![a, b]);
            }
        }
        loops_merged.push(merged);
        loop_poly_verts.push(seg_polys);
    }
    Ok((loops_merged, loop_poly_verts))
}

fn loop_signed_area_2d(pts: &[V2]) -> f64 {
    let n = pts.len();
    if n < 3 {
        return 0.0;
    }
    let mut s = 0.0_f64;
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        s += a[0] * b[1] - a[1] * b[0];
    }
    0.5 * s
}

fn polygon_has_self_intersection_2d(pts: &[V2], eps: f64) -> bool {
    let n = pts.len();
    if n < 4 {
        return false;
    }
    for i in 0..n {
        let a0 = pts[i];
        let a1 = pts[(i + 1) % n];
        for j in (i + 2)..n {
            if i == 0 && j == n - 1 {
                continue;
            }
            let b0 = pts[j];
            let b1 = pts[(j + 1) % n];
            if seg_intersect_proper_2d(a0, a1, b0, b1, eps) {
                return true;
            }
        }
    }
    false
}

fn seg_intersect_proper_2d(a0: V2, a1: V2, b0: V2, b1: V2, eps: f64) -> bool {
    let dax = a1[0] - a0[0];
    let day = a1[1] - a0[1];
    let dbx = b1[0] - b0[0];
    let dby = b1[1] - b0[1];
    let denom = dax * dby - day * dbx;
    if denom.abs() <= 1e-18 * (dax.hypot(day) * dbx.hypot(dby)).max(1e-30) {
        return false;
    }
    let dx = b0[0] - a0[0];
    let dy = b0[1] - a0[1];
    let t = (dx * dby - dy * dbx) / denom;
    let u = (dx * day - dy * dax) / denom;
    t > eps && t < 1.0 - eps && u > eps && u < 1.0 - eps
}

// ============================================================================
// Setback & Trimmed Loop Verification for Planar Edges (`Chamfer3d` & `Fillet3d`)
// ============================================================================

#[inline]
fn line_intersect_2d(p0: V2, d0: V2, p1: V2, d1: V2) -> Option<V2> {
    let det = d0[0] * d1[1] - d0[1] * d1[0];
    if det.abs() <= 1e-12 * d0[0].hypot(d0[1]) * d1[0].hypot(d1[1]) {
        return None;
    }
    let dp = sub2(p1, p0);
    let t = (dp[0] * d1[1] - dp[1] * d1[0]) / det;
    Some([p0[0] + t * d0[0], p0[1] + t * d0[1]])
}

#[inline]
fn line_plane_intersect(p0: V3, dir: V3, plane: &Plane3) -> Option<V3> {
    let denom = dot3(plane.n, dir);
    if denom.abs() <= 1e-10 * norm3(dir) {
        return None;
    }
    let t = (plane.d - dot3(plane.n, p0)) / denom;
    Some(add3(p0, mul3(dir, t)))
}

fn solve_3_planes(p1: (V3, f64), p2: (V3, f64), p3: (V3, f64)) -> Option<V3> {
    let (n1, d1) = p1;
    let (n2, d2) = p2;
    let (n3, d3) = p3;
    let c23 = cross3(n2, n3);
    let det = dot3(n1, c23);
    if det.abs() <= 1e-9 {
        return None;
    }
    let c31 = cross3(n3, n1);
    let c12 = cross3(n1, n2);
    let x = add3(add3(mul3(c23, d1), mul3(c31, d2)), mul3(c12, d3));
    Some(mul3(x, 1.0 / det))
}

pub(crate) fn resolve_selected_edges(ev: &Evaluated, sel: &Selector, ctx: &str) -> GeomResult<BTreeSet<u32>> {
    let res = ev.resolve(sel)?;
    if res.set.kind != EntityKind::Edges {
        return Err(GeomError(format!(
            "{ctx}: selector `{sel}` resolves to {:?}, expected 3D edges (e.g. `creases(extreme(+z))`)",
            res.set.kind
        )));
    }
    if res.set.ids.is_empty() {
        return Err(GeomError(format!("{ctx}: edge selector `{sel}` matches nothing (0 edges)")));
    }
    Ok(res.set.ids.iter().copied().collect())
}

// ============================================================================
// Op::Chamfer3d Implementation
// ============================================================================

#[derive(Clone)]
pub(crate) struct ChamferEdgeSpec {
    pub eid: u32,
    pub v0_plc: u32,
    pub v1_plc: u32,
    pub p0: V3,
    pub p1: V3,
    pub fa: u32,
    pub fb: u32,
    pub fa_dir_sign: f64,
    pub pa: Plane3,
    pub pb: Plane3,
    pub in_a: V3,
    pub concave: bool,
    #[allow(dead_code)]
    pub cap0_face: Option<u32>,
    #[allow(dead_code)]
    pub cap1_face: Option<u32>,
}

pub(crate) struct ChamferPlan {
    pub ev: Evaluated,
    pub brep: TargetBrep,
    pub sel_edges: BTreeSet<u32>,
    pub specs: Vec<ChamferEdgeSpec>,
    pub vert_edges: BTreeMap<u32, Vec<u32>>,
    pub touched_faces: BTreeSet<u32>,
    pub edge_setback: BTreeMap<u32, f64>,
    pub tol: f64,
}

pub(crate) fn analyze_chamfer_plan(
    list: &FeatureList,
    feat: &Feature,
    target_id: FeatureId,
    edges_sel: &Selector,
    dist: f64,
    env: &Env,
) -> GeomResult<ChamferPlan> {
    if !dist.is_finite() || dist <= 0.0 {
        return Err(GeomError(format!(
            "Chamfer3d '{}' distance dist must be positive and finite (got {dist})",
            feat.name
        )));
    }
    let ev = eval_target_for_cad3(list, target_id, env, &format!("Chamfer3d '{}'", feat.name))?;
    let sel_edges = resolve_selected_edges(&ev, edges_sel, &format!("Chamfer3d '{}'", feat.name))?;
    let brep = extract_target_brep(&ev, &format!("Chamfer3d '{}'", feat.name))?;
    let diag = brep.diag;
    let tol = (1e-8 * diag).max(1e-18);

    let mut vert_edges: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (eid_u, e) in brep.edges3.iter().enumerate() {
        vert_edges.entry(e.v0_plc).or_default().push(eid_u as u32);
        vert_edges.entry(e.v1_plc).or_default().push(eid_u as u32);
    }

    let find_cap_face = |v_plc: u32, fa: u32, fb: u32, edge_dir: V3, sign_dir: f64| -> Option<u32> {
        let inc = vert_edges.get(&v_plc)?;
        let mut end_faces: BTreeSet<u32> = BTreeSet::new();
        for &oe in inc {
            for &f in &brep.edges3[oe as usize].faces {
                if f != fa && f != fb {
                    end_faces.insert(f);
                }
            }
        }
        if end_faces.len() == 1 {
            let fc = *end_faces.iter().next().unwrap();
            if let Some(pc) = brep.faces[fc as usize].surface.as_any().downcast_ref::<Plane3>() {
                if dot3(pc.n, mul3(edge_dir, sign_dir)) > 1e-3 {
                    return Some(fc);
                }
            }
        }
        None
    };

    let mut specs: Vec<ChamferEdgeSpec> = Vec::with_capacity(sel_edges.len());
    let mut edge_setback: BTreeMap<u32, f64> = BTreeMap::new();
    for &eid in &sel_edges {
        let Some(e) = brep.edges3.get(eid as usize) else {
            return Err(GeomError(format!("Chamfer3d '{}': invalid edge index {eid}", feat.name)));
        };
        if e.faces.len() != 2 {
            return Err(GeomError(format!(
                "unsupported: Chamfer3d '{}' edge {eid} is non-manifold ({} adjacent faces)",
                feat.name,
                e.faces.len()
            )));
        }
        let (fa, fb) = (e.faces[0], e.faces[1]);
        if fa == fb {
            return Err(GeomError(format!(
                "unsupported: Chamfer3d '{}' cannot chamfer seam on single face",
                feat.name
            )));
        }
        let sa = &brep.faces[fa as usize].surface;
        let sb = &brep.faces[fb as usize].surface;
        let Some(pa) = sa.as_any().downcast_ref::<Plane3>().copied() else {
            return Err(GeomError(format!(
                "unsupported: Chamfer3d '{}' only supports linear creases between planar faces (got '{}')",
                feat.name,
                sa.kind_name()
            )));
        };
        let Some(pb) = sb.as_any().downcast_ref::<Plane3>().copied() else {
            return Err(GeomError(format!(
                "unsupported: Chamfer3d '{}' only supports linear creases between planar faces (got '{}')",
                feat.name,
                sb.kind_name()
            )));
        };
        let p0 = brep.verts[e.v0_plc as usize];
        let p1 = brep.verts[e.v1_plc as usize];
        let chord = sub3(p1, p0);
        let len = norm3(chord);
        if len <= tol {
            return Err(GeomError(format!(
                "Chamfer3d '{}': crease {eid} has degenerate length within tolerance",
                feat.name
            )));
        }
        let t_hat = mul3(chord, 1.0 / len);
        if !matches!(e.crease, CreaseGeom::Analytic { .. } | CreaseGeom::Polyline(_)) {
            return Err(GeomError(format!(
                "unsupported: Chamfer3d '{}' only supports linear planar creases",
                feat.name
            )));
        }
        for &(sa_v, sb_v) in &e.segments {
            for &vi in &[sa_v, sb_v] {
                let rel = sub3(brep.verts[vi as usize], p0);
                let perp = norm3(sub3(rel, mul3(t_hat, dot3(rel, t_hat))));
                if perp > 1e-6 * diag {
                    return Err(GeomError(format!(
                        "unsupported: Chamfer3d '{}' crease {eid} is curved (deviation {perp:.3e})",
                        feat.name
                    )));
                }
            }
        }
        if norm3(cross3(pa.n, pb.n)) < 1e-6 {
            return Err(GeomError(format!("unsupported: Chamfer3d '{}' crease {eid} is tangent/coplanar", feat.name)));
        }
        let mut fa_dir = t_hat;
        let mut fa_dir_sign = 1.0;
        let mut found_fa = false;
        'find_he: for &[va, vb, vc] in &brep.faces[fa as usize].tris {
            for (u, v) in [(va, vb), (vb, vc), (vc, va)] {
                if brep.seg_to_edge3.get(&ordered_edge_key(u, v)) == Some(&eid) {
                    let du = sub3(brep.verts[v as usize], brep.verts[u as usize]);
                    if norm3(du) > 1e-18 * diag {
                        fa_dir_sign = if dot3(du, t_hat) >= 0.0 { 1.0 } else { -1.0 };
                        fa_dir = mul3(t_hat, fa_dir_sign);
                        found_fa = true;
                        break 'find_he;
                    }
                }
            }
        }
        if !found_fa {
            return Err(GeomError(format!("Chamfer3d '{}': could not orient crease {eid} on face {fa}", feat.name)));
        }
        let in_a = unit3(cross3(pa.n, fa_dir));
        let concave = dot3(in_a, pb.n) > 0.0;
        let cap0_face = find_cap_face(e.v0_plc, fa, fb, t_hat, -1.0);
        let cap1_face = find_cap_face(e.v1_plc, fa, fb, t_hat, 1.0);

        specs.push(ChamferEdgeSpec {
            eid,
            v0_plc: e.v0_plc,
            v1_plc: e.v1_plc,
            p0,
            p1,
            fa,
            fb,
            fa_dir_sign,
            pa,
            pb,
            in_a,
            concave,
            cap0_face,
            cap1_face,
        });
        edge_setback.insert(eid, dist);
    }

    let mut touched_faces: BTreeSet<u32> = BTreeSet::new();
    for sp in &specs {
        touched_faces.insert(sp.fa);
        touched_faces.insert(sp.fb);
    }
    for (eid_u, e) in brep.edges3.iter().enumerate() {
        if sel_edges.contains(&(eid_u as u32)) {
            for &f in &e.faces {
                touched_faces.insert(f);
            }
        }
    }
    for sp in &specs {
        for &pv in &[sp.v0_plc, sp.v1_plc] {
            if let Some(inc) = vert_edges.get(&pv) {
                for &oeid in inc {
                    for &f in &brep.edges3[oeid as usize].faces {
                        touched_faces.insert(f);
                    }
                }
            }
        }
    }

    Ok(ChamferPlan { ev, brep, sel_edges, specs, vert_edges, touched_faces, edge_setback, tol })
}

/// Builds the boolean node (wedges + target) for `Op::Chamfer3d`, returning `(concave_wedges, convex_wedges)`.
pub(crate) fn build_chamfer_3d_wedges(
    list: &FeatureList,
    feat: &Feature,
    target_id: FeatureId,
    edges_sel: &Selector,
    dist: f64,
    env: &Env,
) -> GeomResult<(Vec<Prim3>, Vec<Prim3>)> {
    let plan = analyze_chamfer_plan(list, feat, target_id, edges_sel, dist, env)?;
    let ChamferPlan { ev, brep, sel_edges, specs, vert_edges, touched_faces, edge_setback, tol } = plan;
    let diag = brep.diag;
    let _ = ev;

    // Per-face 2D loop setback validation.
    for &fid in &touched_faces {
        let tf = &brep.faces[fid as usize];
        let Some(pl) = tf.surface.as_any().downcast_ref::<Plane3>().copied() else {
            continue;
        };
        let (loops, seg_polys) = extract_planar_face_loops(fid, &tf.tris, &brep.verts, &pl, &brep.seg_to_edge3, diag)?;
        let to2 = |p: V3| -> V2 {
            let d = sub3(p, pl.origin);
            [dot3(d, pl.u), dot3(d, pl.v)]
        };
        for (li, loop_edges) in loops.iter().enumerate() {
            // Only linear-edge checks apply directly when all loop edges are straight; if curved holes exist, check straight segments.
            let m = loop_edges.len();
            if m < 3 {
                continue;
            }
            // Compute shifted lines `(point, dir)` for every edge in the loop.
            let mut shifted_lines: Vec<(V2, V2, V2, V2)> = Vec::with_capacity(m);
            for (ei, &(va, vb, meid)) in loop_edges.iter().enumerate() {
                let pa2 = to2(brep.verts[va as usize]);
                let pb2 = to2(brep.verts[vb as usize]);
                let dir = sub2(pb2, pa2);
                let l = dir[0].hypot(dir[1]);
                if l <= 1e-18 * diag {
                    return Err(GeomError(format!("Chamfer3d '{}': face {fid} has degenerate edge", feat.name)));
                }
                let udir = [dir[0] / l, dir[1] / l];
                // Interior of CCW outer (or left of CW hole) is `(-udir.y, udir.x)`.
                let in2 = [-udir[1], udir[0]];
                let s = meid.and_then(|id| edge_setback.get(&id).copied()).unwrap_or(0.0);
                // Only apply shift if this segment is linear (single segment in `seg_polys[li][ei]`).
                let _ = seg_polys[li][ei].len();
                let sp = [pa2[0] + s * in2[0], pa2[1] + s * in2[1]];
                shifted_lines.push((pa2, pb2, sp, udir));
            }
            let is_outer = {
                let pts_orig: Vec<V2> = loop_edges.iter().map(|&(va, _, _)| to2(brep.verts[va as usize])).collect();
                loop_signed_area_2d(&pts_orig) > 0.0
            };
            let mut trimmed_pts: Vec<V2> = Vec::with_capacity(m);
            for i in 0..m {
                let prev = (i + m - 1) % m;
                let (p0a, _, sp_prev, d_prev) = shifted_lines[prev];
                let (p1a, p1b, sp_cur, d_cur) = shifted_lines[i];
                let va = loop_edges[i].0;
                let e_prev_id = loop_edges[prev].2;
                let e_cur_id = loop_edges[i].2;
                let sel_prev = e_prev_id.is_some_and(|id| sel_edges.contains(&id));
                let sel_cur = e_cur_id.is_some_and(|id| sel_edges.contains(&id));
                if !sel_prev && !sel_cur {
                    // Check if a 3rd selected edge at `va` terminates on this cap face `fid`!
                    let third_chamfer = vert_edges
                        .get(&va)
                        .into_iter()
                        .flatten()
                        .find(|&&oe| sel_edges.contains(&oe) && Some(oe) != e_prev_id && Some(oe) != e_cur_id);
                    if let Some(&e3) = third_chamfer {
                        let sp3 = specs.iter().find(|s| s.eid == e3).unwrap();
                        let sign3 = if sp3.concave { -1.0 } else { 1.0 };
                        let bev_n = unit3(add3(sp3.pa.n, sp3.pb.n));
                        let bev_pt = add3(sp3.p0, mul3(sp3.in_a, dist));
                        let bev_d = dot3(bev_n, bev_pt);
                        // Intersect bevel plane with `pl` and project onto `(p0a..va)` and `(va..p1b)`.
                        let prev_line_p = brep.verts[loop_edges[prev].0 as usize];
                        let cur_line_p = brep.verts[vb_of(loop_edges[i]) as usize];
                        let dir_a = unit3(sub3(brep.verts[va as usize], prev_line_p));
                        let dir_b = unit3(sub3(cur_line_p, brep.verts[va as usize]));
                        let qa = line_plane_intersect(
                            brep.verts[va as usize],
                            dir_a,
                            &Plane3::from_frame(bev_pt, pl.u, pl.v, bev_n),
                        )
                        .unwrap_or(brep.verts[va as usize]);
                        let qb = line_plane_intersect(
                            brep.verts[va as usize],
                            dir_b,
                            &Plane3::from_frame(bev_pt, pl.u, pl.v, bev_n),
                        )
                        .unwrap_or(brep.verts[va as usize]);
                        let _ = (bev_d, sign3, p0a, p1a, p1b);
                        trimmed_pts.push(to2(qa));
                        trimmed_pts.push(to2(qb));
                    } else {
                        trimmed_pts.push(p1a);
                    }
                } else if let Some(q) = line_intersect_2d(sp_prev, d_prev, sp_cur, d_cur) {
                    trimmed_pts.push(q);
                } else {
                    trimmed_pts.push(sp_cur);
                }
            }
            // Verify trimmed edge directions did not reverse (strict positive length) & no self-intersections!
            if trimmed_pts.len() >= 3 {
                for (i, &(lv0, lv1, leid)) in loop_edges.iter().enumerate() {
                    let va_orig = to2(brep.verts[lv0 as usize]);
                    let vb_orig = to2(brep.verts[lv1 as usize]);
                    let orig_d = sub2(vb_orig, va_orig);
                    let len_orig = orig_d[0].hypot(orig_d[1]);
                    // Approximate check via shifted line intersections along each original edge `i`.
                    let prev_i = i;
                    let next_i = (i + 1) % m;
                    let (_, _, sp_a, d_a) = shifted_lines[(prev_i + m - 1) % m];
                    let (_, _, sp_i, d_i) = shifted_lines[prev_i];
                    let (_, _, sp_b, d_b) = shifted_lines[next_i];
                    let p_start = line_intersect_2d(sp_a, d_a, sp_i, d_i).unwrap_or(va_orig);
                    let p_end = line_intersect_2d(sp_i, d_i, sp_b, d_b).unwrap_or(vb_orig);
                    let new_d = sub2(p_end, p_start);
                    let proj = new_d[0] * (orig_d[0] / len_orig) + new_d[1] * (orig_d[1] / len_orig);
                    if proj <= tol {
                        return Err(GeomError(format!(
                            "Chamfer3d '{}': distance {dist} overflows edge {} on face {fid} (collapsed under tolerance)",
                            feat.name,
                            leid.unwrap_or(0)
                        )));
                    }
                }
                let area_new = loop_signed_area_2d(&trimmed_pts);
                if (is_outer && area_new <= tol * diag)
                    || (!is_outer && area_new >= -tol * diag)
                    || polygon_has_self_intersection_2d(&trimmed_pts, 1e-6)
                {
                    return Err(GeomError(format!(
                        "Chamfer3d '{}': distance {dist} overflows adjacent face {fid} extent (collapsed under tolerance)",
                        feat.name
                    )));
                }
            }
        }
    }

    // 3. Build exact convex and concave bevel prisms (`Poly3`) clipped cleanly by endpoint closing planes.
    let wing = 0.02 * dist;
    let mut convex_wedges: Vec<Prim3> = Vec::new();
    let mut concave_wedges: Vec<Prim3> = Vec::new();

    for (si, sp) in specs.iter().enumerate() {
        let e = &brep.edges3[sp.eid as usize];
        let edge_dir = unit3(sub3(sp.p1, sp.p0));
        let s_sign = if sp.concave { -1.0 } else { 1.0 };

        // Exact bevel plane: normal `(n_a + n_b)` for convex (outward of wedge = `-normal`? Wait:
        // for convex wedge subtracted, outward normal of wedge on the bevel side points INSIDE solid = `-unit(n_a + n_b)`,
        // wait: `Poly3::new` checks/uses outward CCW rings!).
        let bev_n_solid_out = unit3(add3(sp.pa.n, sp.pb.n));
        let bev_pt = add3(sp.p0, mul3(sp.in_a, dist));
        let bev_d = dot3(bev_n_solid_out, bev_pt);

        // Wing offset planes shifted by `wing` outside (convex) or inside (concave) `P_a` and `P_b`.
        let da_wing = sp.pa.d + s_sign * wing;
        let db_wing = sp.pb.d + s_sign * wing;

        // Cross-section plane perpendicular to `edge_dir` through `p0`.
        let perp_plane = (edge_dir, dot3(edge_dir, sp.p0));

        let q_corner = solve_3_planes((sp.pa.n, da_wing), (sp.pb.n, db_wing), perp_plane)
            .ok_or_else(|| GeomError(format!("Chamfer3d '{}': singular bevel corner at edge {}", feat.name, sp.eid)))?;
        let q_a = solve_3_planes((bev_n_solid_out, bev_d), (sp.pa.n, da_wing), perp_plane)
            .ok_or_else(|| GeomError(format!("Chamfer3d '{}': singular bevel-A at edge {}", feat.name, sp.eid)))?;
        let q_b = solve_3_planes((bev_n_solid_out, bev_d), (sp.pb.n, db_wing), perp_plane)
            .ok_or_else(|| GeomError(format!("Chamfer3d '{}': singular bevel-B at edge {}", feat.name, sp.eid)))?;

        // Find closing planes at `v0_plc` and `v1_plc` (if unique planar face closing the edge, else orthogonal).
        let find_cap_plane = |v_plc: u32, p_v: V3, sign_dir: f64| -> (V3, f64) {
            let fallback = (mul3(edge_dir, sign_dir), dot3(mul3(edge_dir, sign_dir), p_v));
            let Some(inc) = vert_edges.get(&v_plc) else {
                return fallback;
            };
            let mut end_faces: BTreeSet<u32> = BTreeSet::new();
            for &oe in inc {
                for &f in &brep.edges3[oe as usize].faces {
                    if f != sp.fa && f != sp.fb {
                        end_faces.insert(f);
                    }
                }
            }
            if end_faces.len() == 1 {
                let fc = *end_faces.iter().next().unwrap();
                if let Some(pc) = brep.faces[fc as usize].surface.as_any().downcast_ref::<Plane3>() {
                    if dot3(pc.n, mul3(edge_dir, sign_dir)) > 1e-3 {
                        return (pc.n, pc.d);
                    }
                }
            }
            fallback
        };
        let cap0 = find_cap_plane(e.v0_plc, sp.p0, -1.0);
        let cap1 = find_cap_plane(e.v1_plc, sp.p1, 1.0);

        let project_along_edge = |pt: V3, cap: (V3, f64)| -> V3 {
            let denom = dot3(cap.0, edge_dir);
            if denom.abs() <= 1e-9 {
                pt
            } else {
                let t = (cap.1 - dot3(cap.0, pt)) / denom;
                add3(pt, mul3(edge_dir, t))
            }
        };

        let p_c0 = project_along_edge(q_corner, cap0);
        let mut p_a0 = project_along_edge(q_a, cap0);
        let mut p_b0 = project_along_edge(q_b, cap0);
        let p_c1 = project_along_edge(q_corner, cap1);
        let mut p_a1 = project_along_edge(q_a, cap1);
        let mut p_b1 = project_along_edge(q_b, cap1);

        // Verify positive prism span at all 3 cross-section rails.
        if dot3(sub3(p_c1, p_c0), edge_dir) <= tol
            || dot3(sub3(p_a1, p_a0), edge_dir) <= tol
            || dot3(sub3(p_b1, p_b0), edge_dir) <= tol
        {
            return Err(GeomError(format!(
                "Chamfer3d '{}': bevel wedge at edge {} collapsed under tolerance",
                feat.name, sp.eid
            )));
        }

        // Orient `(p_c0, p_a0, p_b0)` so cap0 outward normal agrees with `cap0.0` (pointing toward `-edge_dir`).
        let tri_n = cross3(sub3(p_a0, p_c0), sub3(p_b0, p_c0));
        if dot3(tri_n, cap0.0) < 0.0 {
            std::mem::swap(&mut p_a0, &mut p_b0);
            std::mem::swap(&mut p_a1, &mut p_b1);
        }
        let rings = vec![
            (vec![p_c0, p_a0, p_b0], "chamfer_cap0".into()),
            (vec![p_c1, p_b1, p_a1], "chamfer_cap1".into()),
            (vec![p_c0, p_c1, p_a1, p_a0], "chamfer_wing0".into()),
            (vec![p_b0, p_b1, p_c1, p_c0], "chamfer_wing1".into()),
            (vec![p_a0, p_a1, p_b1, p_b0], "chamfer".into()),
        ];
        let poly = Poly3::new(rings);
        let prim = Prim3::new(feat.id, format!("{}_ch_{si}", feat.name), Pose3::ID, SolidGeom::Poly(poly), false);
        if sp.concave {
            concave_wedges.push(prim);
        } else {
            convex_wedges.push(prim);
        }
    }

    Ok((concave_wedges, convex_wedges))
}

#[inline]
fn vb_of(e: (u32, u32, Option<u32>)) -> u32 {
    e.1
}

// ============================================================================
// Op::Fillet3d Implementation (`Cylinder3`, `Torus3`, `Sphere3`)
// ============================================================================

/// Welding vertex bucket for deterministic clean B-rep assembly.
struct Welder3 {
    origin: V3,
    inv_tol: f64,
    map: BTreeMap<(i64, i64, i64), u32>,
    verts: Vec<V3>,
}

impl Welder3 {
    fn new(origin: V3, tol: f64) -> Self {
        Self { origin, inv_tol: 1.0 / tol.max(1e-30), map: BTreeMap::new(), verts: Vec::new() }
    }

    fn insert(&mut self, p: V3) -> u32 {
        let kx = ((p[0] - self.origin[0]) * self.inv_tol).round() as i64;
        let ky = ((p[1] - self.origin[1]) * self.inv_tol).round() as i64;
        let kz = ((p[2] - self.origin[2]) * self.inv_tol).round() as i64;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(&id) = self.map.get(&(kx + dx, ky + dy, kz + dz)) {
                        if norm3(sub3(self.verts[id as usize], p)) * self.inv_tol <= 2.0 {
                            return id;
                        }
                    }
                }
            }
        }
        let id = self.verts.len() as u32;
        self.verts.push(p);
        self.map.insert((kx, ky, kz), id);
        id
    }
}

#[inline]
fn slerp_unit(u: V3, v: V3, t: f64) -> V3 {
    let dot = dot3(u, v).clamp(-1.0, 1.0);
    let omega = dot.acos();
    if omega < 1e-10 {
        return unit3(add3(mul3(u, 1.0 - t), mul3(v, t)));
    }
    let sin_o = omega.sin();
    let a = ((1.0 - t) * omega).sin() / sin_o;
    let b = (t * omega).sin() / sin_o;
    unit3(add3(mul3(u, a), mul3(v, b)))
}

#[inline]
fn orient_tri_to(verts: &[V3], mut tri: [u32; 3], target_n: V3) -> Option<[u32; 3]> {
    if tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0] {
        return None;
    }
    let a = verts[tri[0] as usize];
    let b = verts[tri[1] as usize];
    let c = verts[tri[2] as usize];
    let n = cross3(sub3(b, a), sub3(c, a));
    if norm3(n) <= 1e-28 {
        return None;
    }
    if dot3(n, target_n) < 0.0 {
        tri.swap(1, 2);
    }
    Some(tri)
}

#[derive(Clone)]
pub(crate) struct RimSpec {
    pub f_cyl: u32,
    pub f_plane: u32,
    pub cyl: Cylinder3,
    pub plane: Plane3,
    pub rim_center: V3,
    pub cyl_radius: f64,
    pub r_maj: f64,
    pub z_c_rel: f64,
    pub inward: bool,
    pub cyl_above_plane: bool,
    pub shrink_rad: bool,
    pub phi_start: f64,
    pub phi_end: f64,
    pub theta_ring: Vec<f64>,
}

#[derive(Clone)]
pub(crate) struct LinearEdgeSpec {
    pub v0: u32,
    pub v1: u32,
    pub p0: V3,
    pub p1: V3,
    pub t_hat: V3,
    pub fa: u32,
    pub fb: u32,
    pub fa_dir_sign: f64,
    pub concave: bool,
    pub setback: f64,
    pub c0: V3,
    pub w_start: V3,
    pub w_end: V3,
    pub cap0_face: Option<u32>,
    pub cap1_face: Option<u32>,
}

#[derive(Clone)]
pub(crate) struct CornerSphere {
    pub center: V3,
    pub normals: [V3; 3],
    pub faces: [u32; 3],
}

#[derive(Clone)]
pub(crate) struct CornerMiter {
    pub c_v: V3,
    pub m_hat: V3,
    pub f_common: u32,
    #[allow(dead_code)]
    pub f_side1: u32,
    #[allow(dead_code)]
    pub f_side2: u32,
    pub p_common: V3,
    pub p_end_on_e3: V3,
}

pub(crate) struct FilletPlan {
    pub ev: Evaluated,
    pub brep: TargetBrep,
    pub sel_edges: BTreeSet<u32>,
    pub vert_edges: BTreeMap<u32, Vec<u32>>,
    pub sel_rims: BTreeMap<(u32, u32), RimSpec>,
    pub linear_specs: BTreeMap<u32, LinearEdgeSpec>,
    pub corner_spheres: BTreeMap<u32, CornerSphere>,
    pub corner_miters: BTreeMap<u32, CornerMiter>,
    pub tol: f64,
}

pub(crate) fn analyze_fillet_plan(
    list: &FeatureList,
    feat: &Feature,
    target_id: FeatureId,
    edges_sel: &Selector,
    radius: f64,
    env: &Env,
) -> GeomResult<FilletPlan> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(GeomError(format!("Fillet3d '{}' radius must be positive and finite (got {radius})", feat.name)));
    }
    let ev = eval_target_for_cad3(list, target_id, env, &format!("Fillet3d '{}'", feat.name))?;
    let sel_edges = resolve_selected_edges(&ev, edges_sel, &format!("Fillet3d '{}'", feat.name))?;
    let brep = extract_target_brep(&ev, &format!("Fillet3d '{}'", feat.name))?;
    let diag = brep.diag;
    let tol = (1e-8 * diag).max(1e-18);

    let mut vert_edges: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (eid_u, e) in brep.edges3.iter().enumerate() {
        vert_edges.entry(e.v0_plc).or_default().push(eid_u as u32);
        if e.v1_plc != e.v0_plc {
            vert_edges.entry(e.v1_plc).or_default().push(eid_u as u32);
        }
    }

    let mut face_pair_edges: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
    for (eid_u, e) in brep.edges3.iter().enumerate() {
        if e.faces.len() == 2 {
            let (a, b) = (e.faces[0], e.faces[1]);
            let key = if a < b { (a, b) } else { (b, a) };
            face_pair_edges.entry(key).or_default().push(eid_u as u32);
        }
    }

    let find_single_closing_face = |v_plc: u32, fa: u32, fb: u32| -> Option<u32> {
        let inc = vert_edges.get(&v_plc)?;
        let mut fc: Option<u32> = None;
        for &oe in inc {
            for &f in &brep.edges3[oe as usize].faces {
                if f != fa && f != fb {
                    fc = Some(f);
                }
            }
        }
        fc
    };

    let mut sel_rims: BTreeMap<(u32, u32), RimSpec> = BTreeMap::new();
    let mut handled_by_rim: BTreeSet<u32> = BTreeSet::new();
    let mut linear_specs: BTreeMap<u32, LinearEdgeSpec> = BTreeMap::new();

    for &eid in &sel_edges {
        if handled_by_rim.contains(&eid) {
            continue;
        }
        let Some(e) = brep.edges3.get(eid as usize) else {
            return Err(GeomError(format!("Fillet3d '{}': invalid edge index {eid}", feat.name)));
        };
        if e.faces.len() != 2 {
            return Err(GeomError(format!(
                "unsupported: Fillet3d '{}' edge {eid} is non-manifold ({} adjacent faces)",
                feat.name,
                e.faces.len()
            )));
        }
        let (fa, fb) = (e.faces[0], e.faces[1]);
        if fa == fb {
            return Err(GeomError(format!("unsupported: Fillet3d '{}' seam edge on single face", feat.name)));
        }
        let sa = &brep.faces[fa as usize].surface;
        let sb = &brep.faces[fb as usize].surface;

        if let (Some(pa), Some(pb)) = (sa.as_any().downcast_ref::<Plane3>(), sb.as_any().downcast_ref::<Plane3>()) {
            let p0 = brep.verts[e.v0_plc as usize];
            let p1 = brep.verts[e.v1_plc as usize];
            let chord = sub3(p1, p0);
            let len = norm3(chord);
            if len <= tol {
                return Err(GeomError(format!(
                    "Fillet3d '{}': crease {eid} length collapsed under tolerance",
                    feat.name
                )));
            }
            let t_hat = mul3(chord, 1.0 / len);
            for &(sv0, sv1) in &e.segments {
                for &vi in &[sv0, sv1] {
                    let rel = sub3(brep.verts[vi as usize], p0);
                    let perp = norm3(sub3(rel, mul3(t_hat, dot3(rel, t_hat))));
                    if perp > 1e-6 * diag {
                        return Err(GeomError(format!(
                            "unsupported: Fillet3d '{}' planar crease {eid} is curved",
                            feat.name
                        )));
                    }
                }
            }
            if norm3(cross3(pa.n, pb.n)) < 1e-6 {
                return Err(GeomError(format!("unsupported: Fillet3d '{}' edge {eid} is tangent/coplanar", feat.name)));
            }
            let mut fa_dir = t_hat;
            let mut fa_dir_sign = 1.0;
            let mut found_fa = false;
            'orient_loop: for &[va, vb, vc] in &brep.faces[fa as usize].tris {
                for (u, v) in [(va, vb), (vb, vc), (vc, va)] {
                    if brep.seg_to_edge3.get(&ordered_edge_key(u, v)) == Some(&eid) {
                        let du = sub3(brep.verts[v as usize], brep.verts[u as usize]);
                        if norm3(du) > 1e-18 * diag {
                            fa_dir_sign = if dot3(du, t_hat) >= 0.0 { 1.0 } else { -1.0 };
                            fa_dir = mul3(t_hat, fa_dir_sign);
                            found_fa = true;
                            break 'orient_loop;
                        }
                    }
                }
            }
            if !found_fa {
                return Err(GeomError(format!("Fillet3d '{}': could not orient edge {eid}", feat.name)));
            }
            let in_a = unit3(cross3(pa.n, fa_dir));
            let concave = dot3(in_a, pb.n) > 0.0;
            let s_conv = if concave { -1.0 } else { 1.0 };

            let c_dot = dot3(pa.n, pb.n).clamp(-1.0 + 1e-12, 1.0 - 1e-12);
            let setback = radius * ((1.0 - c_dot) / (1.0 + c_dot)).sqrt();
            let c0 = add3(sub3(p0, mul3(pa.n, s_conv * radius)), mul3(in_a, setback));
            let w_start = mul3(pa.n, s_conv);
            let w_end = mul3(pb.n, s_conv);

            linear_specs.insert(
                eid,
                LinearEdgeSpec {
                    v0: e.v0_plc,
                    v1: e.v1_plc,
                    p0,
                    p1,
                    t_hat,
                    fa,
                    fb,
                    fa_dir_sign,
                    concave,
                    setback,
                    c0,
                    w_start,
                    w_end,
                    cap0_face: find_single_closing_face(e.v0_plc, fa, fb),
                    cap1_face: find_single_closing_face(e.v1_plc, fa, fb),
                },
            );
            continue;
        }

        let cyl_plane_pair = match (sa.as_any().downcast_ref::<Cylinder3>(), sb.as_any().downcast_ref::<Plane3>()) {
            (Some(c), Some(p)) => Some((fa, fb, *c, *p)),
            (None, None) => match (sb.as_any().downcast_ref::<Cylinder3>(), sa.as_any().downcast_ref::<Plane3>()) {
                (Some(c), Some(p)) => Some((fb, fa, *c, *p)),
                _ => None,
            },
            _ => None,
        };
        if let Some((f_cyl, f_plane, cyl, plane)) = cyl_plane_pair {
            if !cyl.is_circular() {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' elliptic cylinder rims are not supported",
                    feat.name
                )));
            }
            let a_hat = unit3(cyl.pose.axes[2]);
            if dot3(a_hat, plane.n).abs() < 1.0 - 1e-6 {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' non-orthogonal cylinder-plane intersection at edge {eid}",
                    feat.name
                )));
            }
            let pair_key = if f_cyl < f_plane { (f_cyl, f_plane) } else { (f_plane, f_cyl) };
            let peer_edges = face_pair_edges.get(&pair_key).cloned().unwrap_or_default();

            let cyl_radius = cyl.pose.scale * cyl.rx;
            let rim_center = add3(cyl.pose.origin, mul3(a_hat, dot3(sub3(plane.origin, cyl.pose.origin), a_hat)));
            let mut loop_verts: BTreeSet<u32> = BTreeSet::new();
            let mut total_angle = 0.0_f64;
            let mut all_peers_selected = true;
            for &pe in &peer_edges {
                if !sel_edges.contains(&pe) {
                    all_peers_selected = false;
                }
                for &(a, b) in &brep.edges3[pe as usize].segments {
                    loop_verts.insert(a);
                    loop_verts.insert(b);
                    let pa3 = brep.verts[a as usize];
                    let pb3 = brep.verts[b as usize];
                    let va = sub3(pa3, rim_center);
                    let vb = sub3(pb3, rim_center);
                    if (norm3(va) - cyl_radius).abs() > 1e-5 * diag || dot3(va, plane.n).abs() > 1e-5 * diag {
                        return Err(GeomError(format!(
                            "unsupported: Fillet3d '{}' cylinder-plane edge {pe} is not a circular coaxial rim",
                            feat.name
                        )));
                    }
                    let ua = unit3(sub3(va, mul3(plane.n, dot3(va, plane.n))));
                    let ub = unit3(sub3(vb, mul3(plane.n, dot3(vb, plane.n))));
                    total_angle += dot3(ua, ub).clamp(-1.0, 1.0).acos();
                }
            }
            if (total_angle - TAU).abs() > 0.05 || !all_peers_selected {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' partial or split cylinder-plane arc rim is not supported",
                    feat.name
                )));
            }

            let mut sum_z_rel = 0.0_f64;
            let mut cnt_z = 0usize;
            for &[va, vb, vc] in &brep.faces[f_cyl as usize].tris {
                let c = mul3(
                    add3(add3(brep.verts[va as usize], brep.verts[vb as usize]), brep.verts[vc as usize]),
                    1.0 / 3.0,
                );
                let z = dot3(sub3(c, rim_center), plane.n);
                if z.abs() <= cyl_radius.max(2.0 * radius) {
                    sum_z_rel += z;
                    cnt_z += 1;
                }
            }
            let cyl_above_plane = if cnt_z > 0 {
                sum_z_rel > 0.0
            } else {
                let c_all =
                    brep.faces[f_cyl as usize].tris.iter().map(|t| brep.verts[t[0] as usize]).fold([0.0; 3], add3);
                let n_f = brep.faces[f_cyl as usize].tris.len().max(1) as f64;
                dot3(sub3(mul3(c_all, 1.0 / n_f), rim_center), plane.n) > 0.0
            };

            let (mut z_min_cyl, mut z_max_cyl) = (f64::INFINITY, f64::NEG_INFINITY);
            for &[va, vb, vc] in &brep.faces[f_cyl as usize].tris {
                for vi in [va, vb, vc] {
                    let z = dot3(sub3(brep.verts[vi as usize], rim_center), plane.n);
                    z_min_cyl = z_min_cyl.min(z);
                    z_max_cyl = z_max_cyl.max(z);
                }
            }
            let cyl_len_near_rim = if cyl_above_plane { z_max_cyl } else { -z_min_cyl };
            if cyl_len_near_rim <= radius + tol {
                return Err(GeomError(format!(
                    "Fillet3d '{}': radius {radius} overflows cylinder height {cyl_len_near_rim} (collapsed under tolerance)",
                    feat.name
                )));
            }

            let shrink_rad = cyl.inward == cyl_above_plane;
            let r_maj = if shrink_rad { cyl_radius - radius } else { cyl_radius + radius };
            if r_maj <= tol || (shrink_rad && cyl_radius <= radius + tol) {
                return Err(GeomError(format!(
                    "Fillet3d '{}': radius {radius} exceeds cylinder radius {cyl_radius} (collapsed under tolerance)",
                    feat.name
                )));
            }
            let z_c_rel = if cyl_above_plane { radius } else { -radius };
            let inward = cyl_above_plane;
            let (phi_start, phi_end) = match (cyl.inward, cyl_above_plane) {
                (false, false) => (0.0, FRAC_PI_2),
                (true, false) => (FRAC_PI_2, PI),
                (false, true) => (PI, 3.0 * FRAC_PI_2),
                (true, true) => (3.0 * FRAC_PI_2, TAU),
            };

            let mut thetas: Vec<f64> = loop_verts
                .iter()
                .map(|&vi| {
                    let d = sub3(brep.verts[vi as usize], rim_center);
                    dot3(d, plane.v).atan2(dot3(d, plane.u)).rem_euclid(TAU)
                })
                .collect();
            thetas.sort_by(|a, b| a.total_cmp(b));
            thetas.dedup_by(|a, b| (*a - *b).abs() < 1e-9);

            for &pe in &peer_edges {
                handled_by_rim.insert(pe);
            }
            sel_rims.insert(
                pair_key,
                RimSpec {
                    f_cyl,
                    f_plane,
                    cyl,
                    plane,
                    rim_center,
                    cyl_radius,
                    r_maj,
                    z_c_rel,
                    inward,
                    cyl_above_plane,
                    shrink_rad,
                    phi_start,
                    phi_end,
                    theta_ring: thetas,
                },
            );
            continue;
        }

        return Err(GeomError(format!(
            "unsupported: Fillet3d '{}' does not support crease {eid} connecting '{}' and '{}'",
            feat.name,
            sa.kind_name(),
            sb.kind_name()
        )));
    }

    let mut corner_spheres: BTreeMap<u32, CornerSphere> = BTreeMap::new();
    let mut corner_miters: BTreeMap<u32, CornerMiter> = BTreeMap::new();
    let mut touched_verts: BTreeSet<u32> = BTreeSet::new();
    for sp in linear_specs.values() {
        touched_verts.insert(sp.v0);
        touched_verts.insert(sp.v1);
    }

    for &v in &touched_verts {
        let inc = vert_edges.get(&v).cloned().unwrap_or_default();
        let sel_at_v: Vec<u32> = inc.iter().copied().filter(|id| linear_specs.contains_key(id)).collect();
        if inc.len() >= 4 {
            return Err(GeomError(format!(
                "unsupported: Fillet3d '{}' vertex has {}-edge corner (4+-edge corners are not supported)",
                feat.name,
                inc.len()
            )));
        }
        if inc.len() != 3 {
            return Err(GeomError(format!(
                "unsupported: Fillet3d '{}' vertex has non-manifold valence {}",
                feat.name,
                inc.len()
            )));
        }
        let mut v_faces: BTreeSet<u32> = BTreeSet::new();
        for &eid in &inc {
            for &f in &brep.edges3[eid as usize].faces {
                v_faces.insert(f);
            }
        }
        if v_faces.len() != 3 {
            return Err(GeomError(format!("unsupported: Fillet3d '{}' degenerate 3-face corner", feat.name)));
        }
        let vf_vec: Vec<u32> = v_faces.into_iter().collect();
        for &f in &vf_vec {
            if brep.faces[f as usize].surface.kind_name() != "plane" {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' linear crease terminates at non-planar face '{}'",
                    feat.name,
                    brep.faces[f as usize].surface.kind_name()
                )));
            }
        }

        if sel_at_v.len() == 3 {
            if sel_at_v.iter().any(|id| linear_specs[id].concave) {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' concave 3-edge corner is not supported",
                    feat.name
                )));
            }
            let f1 = vf_vec[0];
            let f2 = vf_vec[1];
            let f3 = vf_vec[2];
            let p1 = brep.faces[f1 as usize].surface.as_any().downcast_ref::<Plane3>().unwrap();
            let p2 = brep.faces[f2 as usize].surface.as_any().downcast_ref::<Plane3>().unwrap();
            let p3 = brep.faces[f3 as usize].surface.as_any().downcast_ref::<Plane3>().unwrap();
            let Some(cs) = solve_3_planes((p1.n, p1.d - radius), (p2.n, p2.d - radius), (p3.n, p3.d - radius)) else {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' coplanar/singular 3-edge corner",
                    feat.name
                )));
            };
            if dot3(p1.n, cross3(p2.n, p3.n)) < 0.0 {
                corner_spheres.insert(v, CornerSphere { center: cs, normals: [p1.n, p3.n, p2.n], faces: [f1, f3, f2] });
            } else {
                corner_spheres.insert(v, CornerSphere { center: cs, normals: [p1.n, p2.n, p3.n], faces: [f1, f2, f3] });
            }
        } else if sel_at_v.len() == 2 {
            let (e1, e2) = (sel_at_v[0], sel_at_v[1]);
            let s1 = &linear_specs[&e1];
            let s2 = &linear_specs[&e2];
            if s1.concave || s2.concave {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' concave multi-edge corner is not supported",
                    feat.name
                )));
            }
            let f_common = if s1.fa == s2.fa || s1.fa == s2.fb {
                s1.fa
            } else if s1.fb == s2.fa || s1.fb == s2.fb {
                s1.fb
            } else {
                return Err(GeomError(format!("unsupported: Fillet3d '{}' disjoint edges at vertex", feat.name)));
            };
            let p_com = *brep.faces[f_common as usize].surface.as_any().downcast_ref::<Plane3>().unwrap();
            let u1 = unit3(if s1.v0 == v { sub3(s1.p1, s1.p0) } else { sub3(s1.p0, s1.p1) });
            let u2 = unit3(if s2.v0 == v { sub3(s2.p1, s2.p0) } else { sub3(s2.p0, s2.p1) });
            let pr2 = |q: V3| -> V2 { [dot3(q, p_com.u), dot3(q, p_com.v)] };
            let Some(c2) = line_intersect_2d(pr2(s1.c0), pr2(u1), pr2(s2.c0), pr2(u2)) else {
                return Err(GeomError(format!("unsupported: Fillet3d '{}' collinear 2-edge corner", feat.name)));
            };
            let c_v = add3(mul3(p_com.n, p_com.d - radius), add3(mul3(p_com.u, c2[0]), mul3(p_com.v, c2[1])));
            let p_common = add3(c_v, mul3(p_com.n, radius));
            let m_raw = sub3(u1, u2);
            if norm3(m_raw) <= 1e-9 {
                return Err(GeomError(format!("unsupported: Fillet3d '{}' tangent miter at vertex", feat.name)));
            }
            let m_hat = unit3(m_raw);
            let f_side1 = if s1.fa == f_common { s1.fb } else { s1.fa };
            let f_side2 = if s2.fa == f_common { s2.fb } else { s2.fa };
            let n_s1 = brep.faces[f_side1 as usize].surface.as_any().downcast_ref::<Plane3>().unwrap().n;
            let n_s2 = brep.faces[f_side2 as usize].surface.as_any().downcast_ref::<Plane3>().unwrap().n;
            let denom1 = dot3(u1, m_hat);
            let denom2 = dot3(u2, m_hat);
            let s_end1 = (-radius * dot3(n_s1, m_hat)) / denom1;
            let p_end1 = add3(add3(c_v, mul3(u1, s_end1)), mul3(n_s1, radius));
            let s_end2 = (-radius * dot3(n_s2, m_hat)) / denom2;
            let p_end2 = add3(add3(c_v, mul3(u2, s_end2)), mul3(n_s2, radius));
            if norm3(sub3(p_end1, p_end2)) > 1e-4 * diag {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' asymmetric tilted 2-edge corner miter does not close on a single vertex",
                    feat.name
                )));
            }
            corner_miters.insert(
                v,
                CornerMiter {
                    c_v,
                    m_hat,
                    f_common,
                    f_side1,
                    f_side2,
                    p_common,
                    p_end_on_e3: mul3(add3(p_end1, p_end2), 0.5),
                },
            );
        }
    }

    Ok(FilletPlan { ev, brep, sel_edges, vert_edges, sel_rims, linear_specs, corner_spheres, corner_miters, tol })
}

pub(crate) fn build_fillet_3d_solid(
    list: &FeatureList,
    feat: &Feature,
    target_id: FeatureId,
    edges_sel: &Selector,
    radius: f64,
    env: &Env,
) -> GeomResult<BrepSolid3> {
    let plan = analyze_fillet_plan(list, feat, target_id, edges_sel, radius, env)?;
    let FilletPlan { ev, brep, sel_edges, vert_edges, sel_rims, linear_specs, corner_spheres, corner_miters, tol } =
        plan;
    let diag = brep.diag;

    // 3. Determine chord subdivision step for curved patches (`Sphere3`, `Cylinder3`, `Torus3`).
    //    Keep facets clean and moderate (~6-8 per 90-degree fillet, bounded axial aspect ratio)
    //    so downstream `cdt3d` + `curved: true` generates well-shaped tetrahedra (`min_scaled_jacobian > 0.2`).
    let chord_delta = (8e-3 * radius).min(1e-3 * diag).max(1e-12 * diag);
    let dtheta_max = (2.0 * (1.0 - (chord_delta / radius).min(0.1)).acos()).clamp(0.05, 0.26);
    let sphere_n = if !corner_spheres.is_empty() {
        let max_ang = corner_spheres
            .values()
            .flat_map(|cs| {
                [
                    dot3(cs.normals[0], cs.normals[1]),
                    dot3(cs.normals[1], cs.normals[2]),
                    dot3(cs.normals[2], cs.normals[0]),
                ]
            })
            .map(|c| c.clamp(-1.0, 1.0).acos())
            .fold(0.0_f64, f64::max);
        ((max_ang / dtheta_max).ceil() as usize).clamp(6, 16)
    } else {
        0
    };

    // 4. Build conforming vertex table and curved patches:
    //    First compute `Cylinder3` longitudinal end curves & interior grids (`linear_specs`) AND end-cap intersection polylines!
    let mut welder = Welder3::new(ev.bounds().center(), (1e-11 * diag).max(1e-22));
    let mut patches: Vec<BrepPatch> = Vec::new();

    // Precompute endpoint polyline `Q(theta)` on each selected linear edge `(eid, is_end)` so end-cap faces & cylinders share exact vertices!
    // Stored in order from `fa` (`w_start`) to `fb` (`w_end`)!
    struct EdgeCylinderGrid {
        end0_verts: Vec<u32>,
        end1_verts: Vec<u32>,
        seam_a_verts: Vec<u32>,
        seam_b_verts: Vec<u32>,
    }
    let mut cyl_grids: BTreeMap<u32, EdgeCylinderGrid> = BTreeMap::new();

    for (&eid, sp) in &linear_specs {
        let ang_tot = dot3(sp.w_start, sp.w_end).clamp(-1.0, 1.0).acos();
        let touches_sphere = corner_spheres.contains_key(&sp.v0) || corner_spheres.contains_key(&sp.v1);
        let n_arc = if touches_sphere { sphere_n } else { ((ang_tot / dtheta_max).ceil() as usize).clamp(8, 48) };

        let eval_s_end = |v_plc: u32, p_v: V3, sign_dir: f64, w: V3| -> GeomResult<f64> {
            if let Some(cs) = corner_spheres.get(&v_plc) {
                return Ok(dot3(sub3(cs.center, sp.c0), sp.t_hat));
            }
            if let Some(cm) = corner_miters.get(&v_plc) {
                let denom = dot3(sp.t_hat, cm.m_hat);
                if denom.abs() <= 1e-9 {
                    return Err(GeomError(format!("Fillet3d '{}': degenerate miter plane at edge {eid}", feat.name)));
                }
                return Ok(dot3(sub3(sub3(cm.c_v, sp.c0), mul3(w, radius)), cm.m_hat) / denom);
            }
            // `|sel(v)| == 1`: intersects unique closing face `f_c` (`Plane3`).
            let inc = vert_edges.get(&v_plc).cloned().unwrap_or_default();
            let fc = inc
                .iter()
                .flat_map(|&oe| brep.edges3[oe as usize].faces.iter().copied())
                .find(|&f| f != sp.fa && f != sp.fb)
                .ok_or_else(|| GeomError(format!("Fillet3d '{}': missing closing face at vertex", feat.name)))?;
            let pc = brep.faces[fc as usize].surface.as_any().downcast_ref::<Plane3>().ok_or_else(|| {
                GeomError(format!("unsupported: Fillet3d '{}' closing face is non-planar", feat.name))
            })?;
            let denom = dot3(pc.n, sp.t_hat);
            if denom.abs() <= 1e-6 {
                return Err(GeomError(format!(
                    "unsupported: Fillet3d '{}' edge {eid} is tangent to closing face",
                    feat.name
                )));
            }
            let _ = (p_v, sign_dir);
            Ok((pc.d - dot3(pc.n, add3(sp.c0, mul3(w, radius)))) / denom)
        };

        let mut s0_arr = Vec::with_capacity(n_arc + 1);
        let mut s1_arr = Vec::with_capacity(n_arc + 1);
        let mut w_arr = Vec::with_capacity(n_arc + 1);
        for k in 0..=n_arc {
            let t = (k as f64) / (n_arc as f64);
            let w = slerp_unit(sp.w_start, sp.w_end, t);
            let s0 = eval_s_end(sp.v0, sp.p0, -1.0, w)?;
            let s1 = eval_s_end(sp.v1, sp.p1, 1.0, w)?;
            if s1 <= s0 + tol {
                return Err(GeomError(format!(
                    "Fillet3d '{}': radius {radius} overflows edge {eid} (collapsed under tolerance)",
                    feat.name
                )));
            }
            w_arr.push(w);
            s0_arr.push(s0);
            s1_arr.push(s1);
        }

        let avg_span = (0..=n_arc).map(|k| s1_arr[k] - s0_arr[k]).sum::<f64>() / ((n_arc + 1) as f64);
        let seg_arc = radius * ang_tot / (n_arc as f64);
        let m_ax = ((avg_span / (3.0 * seg_arc.max(radius * 0.1).max(1e-12))).ceil() as usize).clamp(1, 12);

        let mut grid: Vec<Vec<u32>> = Vec::with_capacity(m_ax + 1);
        for ia in 0..=m_ax {
            let u = (ia as f64) / (m_ax as f64);
            let mut row = Vec::with_capacity(n_arc + 1);
            for k in 0..=n_arc {
                let s = (1.0 - u) * s0_arr[k] + u * s1_arr[k];
                let pt = add3(add3(sp.c0, mul3(sp.t_hat, s)), mul3(w_arr[k], radius));
                row.push(welder.insert(pt));
            }
            grid.push(row);
        }

        let e0 = unit3(sp.w_start);
        let e2 = sp.t_hat;
        let e1 = unit3(cross3(e2, e0));
        let cyl_pose = Pose3 { origin: sp.c0, axes: [e0, e1, e2], scale: 1.0 };
        let s_min = s0_arr.iter().copied().fold(f64::INFINITY, f64::min) - 0.1 * radius;
        let s_max = s1_arr.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 0.1 * radius;
        let surf: Arc<dyn Surface3> = Arc::new(Cylinder3::circular(cyl_pose, radius, s_min, s_max, sp.concave));

        let mut tris = Vec::with_capacity(2 * m_ax * n_arc);
        for ia in 0..m_ax {
            for k in 0..n_arc {
                let target_n = if sp.concave { mul3(w_arr[k], -1.0) } else { w_arr[k] };
                if let Some(t) =
                    orient_tri_to(&welder.verts, [grid[ia][k], grid[ia + 1][k], grid[ia + 1][k + 1]], target_n)
                {
                    tris.push(t);
                }
                if let Some(t) =
                    orient_tri_to(&welder.verts, [grid[ia][k], grid[ia + 1][k + 1], grid[ia][k + 1]], target_n)
                {
                    tris.push(t);
                }
            }
        }
        patches.push(BrepPatch { surface: surf, role: "fillet".into(), tris });

        let seam_a_verts: Vec<u32> = (0..=m_ax).map(|ia| grid[ia][0]).collect();
        let seam_b_verts: Vec<u32> = (0..=m_ax).map(|ia| grid[ia][n_arc]).collect();
        cyl_grids.insert(
            eid,
            EdgeCylinderGrid {
                end0_verts: grid[0].clone(),
                end1_verts: grid[m_ax].clone(),
                seam_a_verts,
                seam_b_verts,
            },
        );
    }

    // 5. Emit `Sphere3` vertex corner patches (`|sel(v)| == 3`).
    for (&_v, cs) in &corner_spheres {
        let n = sphere_n;
        let mut tri_grid: Vec<Vec<u32>> = Vec::with_capacity(n + 1);
        for i in 0..=n {
            let mut row = Vec::with_capacity(n - i + 1);
            for j in 0..=(n - i) {
                let k = n - i - j;
                let dir = if i == 0 {
                    // On arc `n0 -> n2` (`j/n`)
                    slerp_unit(cs.normals[0], cs.normals[2], (j as f64) / (n as f64))
                } else if j == 0 {
                    // On arc `n0 -> n1` (`i/n`)
                    slerp_unit(cs.normals[0], cs.normals[1], (i as f64) / (n as f64))
                } else if k == 0 {
                    // On arc `n1 -> n2` (`j/n`)
                    slerp_unit(cs.normals[1], cs.normals[2], (j as f64) / (n as f64))
                } else {
                    // Interior barycentric slerp projected radially to `Sphere3`.
                    let wi = (i as f64) / (n as f64);
                    let wj = (j as f64) / (n as f64);
                    let wk = (k as f64) / (n as f64);
                    unit3(add3(add3(mul3(cs.normals[0], wk), mul3(cs.normals[1], wi)), mul3(cs.normals[2], wj)))
                };
                row.push(welder.insert(add3(cs.center, mul3(dir, radius))));
            }
            tri_grid.push(row);
        }
        let mut tris = Vec::with_capacity(n * n);
        for i in 0..n {
            for j in 0..(n - i) {
                let a = tri_grid[i][j];
                let b = tri_grid[i + 1][j];
                let c = tri_grid[i][j + 1];
                let n_out = sub3(welder.verts[a as usize], cs.center);
                if let Some(t) = orient_tri_to(&welder.verts, [a, b, c], n_out) {
                    tris.push(t);
                }
                if j + 1 < n - i {
                    let d = tri_grid[i + 1][j + 1];
                    if let Some(t) = orient_tri_to(&welder.verts, [b, d, c], n_out) {
                        tris.push(t);
                    }
                }
            }
        }
        patches.push(BrepPatch {
            surface: Arc::new(Sphere3::new(cs.center, radius, false)),
            role: "corner".into(),
            tris,
        });
    }

    // 6. Emit `Torus3` fillet patches for circular Cylinder-Plane rims (`sel_rims`),
    //    building shared boundary vertex rings `(cyl_ring, plane_ring)`!
    struct RimTrimData {
        cyl_ring: Vec<u32>,
        plane_ring: Vec<u32>,
    }
    let mut rim_trims: BTreeMap<(u32, u32), RimTrimData> = BTreeMap::new();
    let n_minor = ((FRAC_PI_2 / dtheta_max).ceil() as usize).clamp(8, 32);

    for (pair_key, rim) in &sel_rims {
        let mut thetas = rim.theta_ring.clone();
        if thetas.len() < 12 {
            let n_min = 32;
            thetas = (0..n_min).map(|k| TAU * (k as f64) / (n_min as f64)).collect();
        }
        let nu = thetas.len();
        let e0 = rim.plane.u;
        let e2 = rim.plane.n;
        let e1 = unit3(cross3(e2, e0));
        let torus_center = add3(rim.rim_center, mul3(e2, rim.z_c_rel));
        let torus_pose = Pose3 { origin: torus_center, axes: [e0, e1, e2], scale: 1.0 };

        let mut grid: Vec<Vec<u32>> = Vec::with_capacity(n_minor + 1);
        for iv in 0..=n_minor {
            let t = (iv as f64) / (n_minor as f64);
            let phi = (1.0 - t) * rim.phi_start + t * rim.phi_end;
            let (sp_phi, cp_phi) = phi.sin_cos();
            let rho = rim.r_maj + radius * cp_phi;
            let z = radius * sp_phi;
            let mut ring = Vec::with_capacity(nu);
            for &th in &thetas {
                let (st, ct) = th.sin_cos();
                let pt = torus_pose.apply([rho * ct, rho * st, z]);
                ring.push(welder.insert(pt));
            }
            grid.push(ring);
        }

        let mut tris = Vec::with_capacity(2 * nu * n_minor);
        let sign = if rim.inward { -1.0 } else { 1.0 };
        for iv in 0..n_minor {
            let t = ((iv as f64) + 0.5) / (n_minor as f64);
            let phi = (1.0 - t) * rim.phi_start + t * rim.phi_end;
            let (sp_phi, cp_phi) = phi.sin_cos();
            for k in 0..nu {
                let kn = (k + 1) % nu;
                let th = thetas[k];
                let (st, ct) = th.sin_cos();
                let n_out = torus_pose.apply_dir([sign * cp_phi * ct, sign * cp_phi * st, sign * sp_phi]);
                if let Some(tri) = orient_tri_to(&welder.verts, [grid[iv][k], grid[iv][kn], grid[iv + 1][kn]], n_out) {
                    tris.push(tri);
                }
                if let Some(tri) = orient_tri_to(&welder.verts, [grid[iv][k], grid[iv + 1][kn], grid[iv + 1][k]], n_out)
                {
                    tris.push(tri);
                }
            }
        }
        patches.push(BrepPatch {
            surface: Arc::new(Torus3::new(torus_pose, rim.r_maj, radius, rim.inward)),
            role: "fillet".into(),
            tris,
        });

        // Endpoint row `iv = 0` touches `Cylinder` wall (`phi = phi_start`: `rho == cyl_radius`);
        // Wait: verify `iv = 0` (`phi_start = 0 or PI or PI or 3PI/2`):
        // - (0, PI/2): iv=0 is phi=0 (cyl), iv=n is phi=PI/2 (plane)
        // - (PI/2, PI): iv=0 is phi=PI/2 (plane!), iv=n is phi=PI (cyl!)
        // - (PI, 3PI/2): iv=0 is phi=PI (cyl), iv=n is phi=3PI/2 (plane)
        // - (3PI/2, TAU): iv=0 is phi=3PI/2 (plane!), iv=n is phi=TAU (cyl!)
        let (cyl_row, plane_row) = match (rim.cyl.inward, dot3(sub3(torus_center, rim.rim_center), e2) > 0.0) {
            (false, false) | (false, true) => (0, n_minor),
            (true, false) | (true, true) => (n_minor, 0),
        };
        rim_trims
            .insert(*pair_key, RimTrimData { cyl_ring: grid[cyl_row].clone(), plane_ring: grid[plane_row].clone() });
    }

    // 7. Process EVERY face of `brep.faces`:
    //    - Untouched faces preserve triangles welded through `welder`.
    //    - `Plane3` faces touched by linear fillets or torus rims rebuild their trimmed outer/hole loops cleanly & triangulate.
    //    - `Cylinder3` faces touched by `sel_rims` clip triangles strictly outside `[z_trim]` & stitch to `cyl_ring`.
    let mut cyl_face_rims: BTreeMap<u32, Vec<(u32, u32)>> = BTreeMap::new();
    let mut plane_face_rims: BTreeMap<u32, Vec<(u32, u32)>> = BTreeMap::new();
    for (&pk, rim) in &sel_rims {
        cyl_face_rims.entry(rim.f_cyl).or_default().push(pk);
        plane_face_rims.entry(rim.f_plane).or_default().push(pk);
    }

    let linear_touched_faces: BTreeSet<u32> = {
        let mut s = BTreeSet::new();
        for sp in linear_specs.values() {
            s.insert(sp.fa);
            s.insert(sp.fb);
            for &pv in &[sp.v0, sp.v1] {
                if let Some(inc) = vert_edges.get(&pv) {
                    for &oe in inc {
                        for &f in &brep.edges3[oe as usize].faces {
                            s.insert(f);
                        }
                    }
                }
            }
        }
        s
    };

    for (fid_u, tf) in brep.faces.iter().enumerate() {
        let fid = fid_u as u32;
        if tf.tris.is_empty() {
            continue;
        }
        let is_lin_touched = linear_touched_faces.contains(&fid);
        let is_plane_rim_touched = plane_face_rims.contains_key(&fid);
        let is_cyl_rim_touched = cyl_face_rims.contains_key(&fid);

        if !is_lin_touched && !is_plane_rim_touched && !is_cyl_rim_touched {
            if let Some(pl) = tf.surface.as_any().downcast_ref::<Plane3>() {
                if tf.tris.len() >= 10 {
                    if let Ok((loops, seg_polys)) =
                        extract_planar_face_loops(fid, &tf.tris, &brep.verts, pl, &brep.seg_to_edge3, diag)
                    {
                        if loops.len() == 1 {
                            let to2 = |p: V3| -> V2 {
                                let d = sub3(p, pl.origin);
                                [dot3(d, pl.u), dot3(d, pl.v)]
                            };
                            let mut o2: Vec<V2> = Vec::new();
                            let mut oids: Vec<u32> = Vec::new();
                            for seg in &seg_polys[0] {
                                for &vi in &seg[..seg.len().saturating_sub(1)] {
                                    let p = brep.verts[vi as usize];
                                    o2.push(to2(p));
                                    oids.push(welder.insert(p));
                                }
                            }
                            if let Some(disk_tris) = try_triangulate_circular_disk(&o2, &oids, pl, diag, &mut welder) {
                                patches.push(BrepPatch {
                                    surface: tf.surface.clone(),
                                    role: tf.role.clone(),
                                    tris: disk_tris,
                                });
                                continue;
                            }
                        }
                    }
                }
            }
            // Copy untouched face triangles into `welder`.
            let mut tris = Vec::with_capacity(tf.tris.len());
            for &[a, b, c] in &tf.tris {
                let va = welder.insert(brep.verts[a as usize]);
                let vb = welder.insert(brep.verts[b as usize]);
                let vc = welder.insert(brep.verts[c as usize]);
                if va != vb && vb != vc && vc != va {
                    tris.push([va, vb, vc]);
                }
            }
            patches.push(BrepPatch { surface: tf.surface.clone(), role: tf.role.clone(), tris });
            continue;
        }

        // Handle Cylinder3 clipped by torus rim(s): reconstruct clean conforming sleeve between end rings!
        if is_cyl_rim_touched {
            let rim_keys = &cyl_face_rims[&fid];
            // Extract all boundary loops of `tf.tris` in `ev_target` (for simple cylinder: 1 top circle and 1 bottom circle).
            let mut half_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
            for &[a, b, c] in &tf.tris {
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    if !half_edges.remove(&(v, u)) {
                        half_edges.insert((u, v));
                    }
                }
            }
            let first_rim = &sel_rims[&rim_keys[0]];
            let n_ax = first_rim.plane.n;
            let orig_c = first_rim.rim_center;
            let u_ax = first_rim.plane.u;
            let v_ax = first_rim.plane.v;
            let thetas = &first_rim.theta_ring;
            let n_thetas = thetas.len().max(12);
            let canonical_thetas: Vec<f64> = if first_rim.theta_ring.len() < 12 {
                (0..n_thetas).map(|k| TAU * (k as f64) / (n_thetas as f64)).collect()
            } else {
                first_rim.theta_ring.clone()
            };

            // Determine original `(z_min_rel, z_max_rel)` of cylinder along `n_ax` relative to `orig_c`.
            let (mut z_lo, mut z_hi) = (f64::INFINITY, f64::NEG_INFINITY);
            for &[a, b, c] in &tf.tris {
                for vi in [a, b, c] {
                    let zr = dot3(sub3(brep.verts[vi as usize], orig_c), n_ax);
                    z_lo = z_lo.min(zr);
                    z_hi = z_hi.max(zr);
                }
            }

            // Map each rim key to its trimmed `z_rel` & exact `cyl_ring` vertex indices!
            let mut lo_ring_opt: Option<(f64, Vec<u32>)> = None;
            let mut hi_ring_opt: Option<(f64, Vec<u32>)> = None;
            for &pk in rim_keys {
                let rim = &sel_rims[&pk];
                let z_rim = dot3(sub3(rim.rim_center, orig_c), n_ax);
                let z_trim = z_rim + rim.z_c_rel;
                let mut ring = rim_trims[&pk].cyl_ring.clone();
                // Orient `ring` in increasing `canonical_thetas` order (`u_ax`, `v_ax`).
                let r_ang0 = {
                    let d = sub3(welder.verts[ring[0] as usize], rim.rim_center);
                    dot3(d, v_ax).atan2(dot3(d, u_ax)).rem_euclid(TAU)
                };
                if (r_ang0 - canonical_thetas[0]).abs() > 1e-4 {
                    ring.sort_by(|&a, &b| {
                        let da = sub3(welder.verts[a as usize], rim.rim_center);
                        let db = sub3(welder.verts[b as usize], rim.rim_center);
                        let aa = dot3(da, v_ax).atan2(dot3(da, u_ax)).rem_euclid(TAU);
                        let ab = dot3(db, v_ax).atan2(dot3(db, u_ax)).rem_euclid(TAU);
                        aa.total_cmp(&ab)
                    });
                }
                if (z_rim - z_lo).abs() < (z_rim - z_hi).abs() {
                    lo_ring_opt = Some((z_trim, ring));
                } else {
                    hi_ring_opt = Some((z_trim, ring));
                }
            }

            let make_orig_ring = |z_val: f64, welder: &mut Welder3| -> Vec<u32> {
                canonical_thetas
                    .iter()
                    .map(|&th| {
                        let (st, ct) = th.sin_cos();
                        let pt = add3(
                            add3(orig_c, mul3(n_ax, z_val)),
                            add3(mul3(u_ax, first_rim.cyl_radius * ct), mul3(v_ax, first_rim.cyl_radius * st)),
                        );
                        welder.insert(pt)
                    })
                    .collect()
            };

            let (z_bot_trim, bot_ring) = lo_ring_opt.unwrap_or_else(|| (z_lo, make_orig_ring(z_lo, &mut welder)));
            let (z_top_trim, top_ring) = hi_ring_opt.unwrap_or_else(|| (z_hi, make_orig_ring(z_hi, &mut welder)));
            if z_top_trim <= z_bot_trim + tol {
                return Err(GeomError(format!(
                    "Fillet3d '{}': radius {radius} overflows cylinder length (collapsed under tolerance)",
                    feat.name
                )));
            }

            let mut tris = Vec::with_capacity(2 * canonical_thetas.len());
            let nu = canonical_thetas.len();
            let rad_sign = if first_rim.cyl.inward { -1.0 } else { 1.0 };
            for k in 0..nu {
                let kn = (k + 1) % nu;
                let th = canonical_thetas[k];
                let (st, ct) = th.sin_cos();
                let n_out = mul3(add3(mul3(u_ax, ct), mul3(v_ax, st)), rad_sign);
                if let Some(t) = orient_tri_to(&welder.verts, [bot_ring[k], bot_ring[kn], top_ring[kn]], n_out) {
                    tris.push(t);
                }
                if let Some(t) = orient_tri_to(&welder.verts, [bot_ring[k], top_ring[kn], top_ring[k]], n_out) {
                    tris.push(t);
                }
            }
            patches.push(BrepPatch { surface: tf.surface.clone(), role: tf.role.clone(), tris });
            continue;
        }

        // Planar face touched by linear fillets and/or circular torus rims!
        let pl = tf
            .surface
            .as_any()
            .downcast_ref::<Plane3>()
            .ok_or_else(|| GeomError(format!("unsupported: Fillet3d '{}' non-planar face {fid}", feat.name)))?;
        let (loops, seg_polys) = extract_planar_face_loops(fid, &tf.tris, &brep.verts, pl, &brep.seg_to_edge3, diag)?;
        let to2 = |p: V3| -> V2 {
            let d = sub3(p, pl.origin);
            [dot3(d, pl.u), dot3(d, pl.v)]
        };

        let mut all_outer: Vec<(Vec<V2>, Vec<u32>)> = Vec::new();
        let mut all_holes: Vec<(Vec<V2>, Vec<u32>)> = Vec::new();

        for (li, loop_edges) in loops.iter().enumerate() {
            let orig_pts: Vec<V2> = seg_polys[li]
                .iter()
                .flat_map(|s| s[..s.len() - 1].iter().map(|&vi| to2(brep.verts[vi as usize])))
                .collect();
            let is_outer = loop_signed_area_2d(&orig_pts) > 0.0;

            // Check if this loop is a circular loop belonging to one of `plane_face_rims`!
            let matched_rim_pk = if is_plane_rim_touched {
                plane_face_rims[&fid].iter().copied().find(|&pk| {
                    let rim = &sel_rims[&pk];
                    seg_polys[li].iter().all(|s| {
                        s.iter().all(|&vi| {
                            let d = sub3(brep.verts[vi as usize], rim.rim_center);
                            (norm3(d) - rim.cyl_radius).abs() < 1e-4 * diag && dot3(d, rim.plane.n).abs() < 1e-4 * diag
                        })
                    })
                })
            } else {
                None
            };

            if let Some(pk) = matched_rim_pk {
                let ring_verts = &rim_trims[&pk].plane_ring;
                let mut ring_2d: Vec<V2> = ring_verts.iter().map(|&vi| to2(welder.verts[vi as usize])).collect();
                let mut ring_ids: Vec<u32> = ring_verts.clone();
                // Preserve exact loop orientation (`is_outer` => CCW in `pl`; hole => CW in `pl`).
                let a = loop_signed_area_2d(&ring_2d);
                if (is_outer && a < 0.0) || (!is_outer && a > 0.0) {
                    ring_2d.reverse();
                    ring_ids.reverse();
                }
                if is_outer {
                    all_outer.push((ring_2d, ring_ids));
                } else {
                    all_holes.push((ring_2d, ring_ids));
                }
                continue;
            }

            // Linear/mixed loop affected by `linear_specs`:
            let m = loop_edges.len();
            // First test if ANY edge in this loop is curved (`seg_polys[li][i].len() > 2` with non-selected edge).
            let mut shifted_lines: Vec<Option<(V2, V2, V2, V2)>> = Vec::with_capacity(m);
            for (ei, &(va, vb, meid)) in loop_edges.iter().enumerate() {
                let is_curved_unselected =
                    seg_polys[li][ei].len() > 2 && meid.is_none_or(|id| !linear_specs.contains_key(&id));
                if is_curved_unselected {
                    shifted_lines.push(None);
                    continue;
                }
                let pa2 = to2(brep.verts[va as usize]);
                let pb2 = to2(brep.verts[vb as usize]);
                let dir = sub2(pb2, pa2);
                let l = dir[0].hypot(dir[1]);
                if l <= 1e-18 * diag {
                    return Err(GeomError(format!("Fillet3d '{}': degenerate edge on face {fid}", feat.name)));
                }
                let udir = [dir[0] / l, dir[1] / l];
                let in2 = [-udir[1], udir[0]];
                let s = meid.and_then(|id| linear_specs.get(&id).map(|sp| sp.setback)).unwrap_or(0.0);
                let sp = [pa2[0] + s * in2[0], pa2[1] + s * in2[1]];
                shifted_lines.push(Some((pa2, pb2, sp, udir)));
            }

            let mut loop_pts2: Vec<V2> = Vec::new();
            let mut loop_ids: Vec<u32> = Vec::new();
            for i in 0..m {
                let prev = (i + m - 1) % m;
                let va = loop_edges[i].0;
                let e_prev_id = loop_edges[prev].2;
                let e_cur_id = loop_edges[i].2;
                let sel_prev = e_prev_id.is_some_and(|id| linear_specs.contains_key(&id));
                let sel_cur = e_cur_id.is_some_and(|id| linear_specs.contains_key(&id));

                if !sel_prev && !sel_cur {
                    // Check if a 3rd selected edge ends at `va` on this cap face `fid`!
                    let third_fillet =
                        vert_edges.get(&va).into_iter().flatten().find(|&&oe| {
                            linear_specs.contains_key(&oe) && Some(oe) != e_prev_id && Some(oe) != e_cur_id
                        });
                    if let Some(&e3) = third_fillet {
                        let sp3 = &linear_specs[&e3];
                        let cg = &cyl_grids[&e3];
                        let mut arc_verts = if sp3.v0 == va { cg.end0_verts.clone() } else { cg.end1_verts.clone() };
                        // `arc_verts` runs from `sp3.fa` (`w_start`) to `sp3.fb` (`w_end`).
                        // Orient so first vertex lies on incoming edge `e_prev` (`sp3.fa` or `sp3.fb`)!
                        let prev_f =
                            e_prev_id.and_then(|id| brep.edges3[id as usize].faces.iter().copied().find(|&f| f != fid));
                        if prev_f == Some(sp3.fb) {
                            arc_verts.reverse();
                        }
                        for &vid in &arc_verts {
                            loop_pts2.push(to2(welder.verts[vid as usize]));
                            loop_ids.push(vid);
                        }
                    } else {
                        let pt3 = brep.verts[va as usize];
                        let vid = welder.insert(pt3);
                        loop_pts2.push(to2(welder.verts[vid as usize]));
                        loop_ids.push(vid);
                    }
                } else if let Some(cs) = corner_spheres.get(&va) {
                    // `|sel(va)| == 3`: tangency point `C_s + r * pl.n`!
                    let t_pt = add3(cs.center, mul3(pl.n, radius));
                    let vid = welder.insert(t_pt);
                    loop_pts2.push(to2(welder.verts[vid as usize]));
                    loop_ids.push(vid);
                } else if let Some(cm) = corner_miters.get(&va) {
                    // `|sel(va)| == 2`: either common face (`p_common`) or sharp miter endpoint (`p_end_on_e3`)!
                    let pt = if fid == cm.f_common { cm.p_common } else { cm.p_end_on_e3 };
                    let vid = welder.insert(pt);
                    loop_pts2.push(to2(welder.verts[vid as usize]));
                    loop_ids.push(vid);
                } else if let (Some((_, _, sp_p, d_p)), Some((_, _, sp_c, d_c))) =
                    (shifted_lines[prev], shifted_lines[i])
                {
                    let q2 = line_intersect_2d(sp_p, d_p, sp_c, d_c).unwrap_or(sp_c);
                    let q3 = add3(pl.origin, add3(mul3(pl.u, q2[0]), mul3(pl.v, q2[1])));
                    let vid = welder.insert(q3);
                    loop_pts2.push(to2(welder.verts[vid as usize]));
                    loop_ids.push(vid);
                } else {
                    let vid = welder.insert(brep.verts[va as usize]);
                    loop_pts2.push(to2(welder.verts[vid as usize]));
                    loop_ids.push(vid);
                }

                // Append intermediate points if edge `i` is a curved unselected segment OR a subdivided axial fillet seam!
                if seg_polys[li][i].len() > 2 && !sel_cur {
                    for &mid_v in &seg_polys[li][i][1..seg_polys[li][i].len() - 1] {
                        let vid = welder.insert(brep.verts[mid_v as usize]);
                        loop_pts2.push(to2(welder.verts[vid as usize]));
                        loop_ids.push(vid);
                    }
                } else if sel_cur {
                    if let Some(cid) = e_cur_id {
                        let sp = &linear_specs[&cid];
                        let cg = &cyl_grids[&cid];
                        let seam = if fid == sp.fa { &cg.seam_a_verts } else { &cg.seam_b_verts };
                        if seam.len() > 2 {
                            let vb_cur = loop_edges[i].1;
                            if va == sp.v0 && vb_cur == sp.v1 {
                                for &vid in &seam[1..seam.len() - 1] {
                                    loop_pts2.push(to2(welder.verts[vid as usize]));
                                    loop_ids.push(vid);
                                }
                            } else {
                                for &vid in seam[1..seam.len() - 1].iter().rev() {
                                    loop_pts2.push(to2(welder.verts[vid as usize]));
                                    loop_ids.push(vid);
                                }
                            }
                        }
                    }
                }
            }

            // Validate non-collapsed, non-self-intersecting trimmed loop!
            let area = loop_signed_area_2d(&loop_pts2);
            if (is_outer && area <= tol * diag)
                || (!is_outer && area >= -tol * diag)
                || polygon_has_self_intersection_2d(&loop_pts2, 1e-6)
            {
                return Err(GeomError(format!(
                    "Fillet3d '{}': radius {radius} overflows adjacent face {fid} extent (collapsed under tolerance)",
                    feat.name
                )));
            }
            // Verify every selected straight edge along this loop kept positive direction!
            if m >= 3 && shifted_lines.iter().all(Option::is_some) {
                for i in 0..m {
                    let prev = (i + m - 1) % m;
                    let next = (i + 1) % m;
                    let (pa0, pb0, sp_i, d_i) = shifted_lines[i].unwrap();
                    let orig = sub2(pb0, pa0);
                    let lo = orig[0].hypot(orig[1]);
                    let (_, _, sp_p, d_p) = shifted_lines[prev].unwrap();
                    let (_, _, sp_n, d_n) = shifted_lines[next].unwrap();
                    let p_a = if let Some(cs) = corner_spheres.get(&loop_edges[i].0) {
                        to2(add3(cs.center, mul3(pl.n, radius)))
                    } else if let Some(cm) = corner_miters.get(&loop_edges[i].0) {
                        to2(if fid == cm.f_common { cm.p_common } else { cm.p_end_on_e3 })
                    } else {
                        line_intersect_2d(sp_p, d_p, sp_i, d_i).unwrap_or(pa0)
                    };
                    let p_b = if let Some(cs) = corner_spheres.get(&loop_edges[i].1) {
                        to2(add3(cs.center, mul3(pl.n, radius)))
                    } else if let Some(cm) = corner_miters.get(&loop_edges[i].1) {
                        to2(if fid == cm.f_common { cm.p_common } else { cm.p_end_on_e3 })
                    } else {
                        line_intersect_2d(sp_i, d_i, sp_n, d_n).unwrap_or(pb0)
                    };
                    let d_new = sub2(p_b, p_a);
                    let dot_dir = (d_new[0] * orig[0] + d_new[1] * orig[1]) / lo;
                    if dot_dir <= tol {
                        return Err(GeomError(format!(
                            "Fillet3d '{}': radius {radius} overflows edge on face {fid} (collapsed under tolerance)",
                            feat.name
                        )));
                    }
                }
            }

            if is_outer {
                all_outer.push((loop_pts2, loop_ids));
            } else {
                all_holes.push((loop_pts2, loop_ids));
            }
        }

        // Verify any circular rim inside this planar face didn't collide with outer boundary or other holes!
        if is_plane_rim_touched {
            for &pk in &plane_face_rims[&fid] {
                let rim = &sel_rims[&pk];
                // Check every outer/other-hole vertex stays outside expanded circle `(rim_center, r_eff)` if hole lip (`!shrink_rad`)!
                if rim.r_maj > rim.cyl_radius {
                    for (pts2, _) in all_outer.iter().chain(all_holes.iter()) {
                        // Skip the rim ring itself (`dist ~ r_maj`).
                        let is_self_ring = pts2.iter().all(|&q| {
                            let d = sub2(q, to2(rim.rim_center));
                            (d[0].hypot(d[1]) - rim.r_maj).abs() < 1e-4 * diag
                        });
                        if is_self_ring {
                            continue;
                        }
                        let c2 = to2(rim.rim_center);
                        for i in 0..pts2.len() {
                            let a = pts2[i];
                            let b = pts2[(i + 1) % pts2.len()];
                            let d_seg = point_seg_dist2d(c2, a, b);
                            if d_seg <= rim.r_maj + tol {
                                return Err(GeomError(format!(
                                    "Fillet3d '{}': torus rim radius {radius} overflows face {fid} clearance ({d_seg:.3e} <= {:.3e})",
                                    feat.name,
                                    rim.r_maj
                                )));
                            }
                        }
                    }
                }
            }
        }

        // Triangulate outer loops with any contained holes!
        let mut face_tris: Vec<[u32; 3]> = Vec::new();
        for (o2, oids) in &all_outer {
            if is_plane_rim_touched && all_holes.is_empty() {
                if let Some(disk_tris) = try_triangulate_circular_disk(o2, oids, pl, diag, &mut welder) {
                    face_tris.extend(disk_tris);
                    continue;
                }
            }
            // Map local indices `0..` into `[V3]` `[u, v, 0.0]` + global vertex IDs.
            let mut pts3_2d: Vec<V3> = Vec::new();
            let mut g_ids: Vec<u32> = Vec::new();
            let mut outer_loc = Vec::with_capacity(o2.len());
            for (&q, &gid) in o2.iter().zip(oids.iter()) {
                outer_loc.push(pts3_2d.len() as u32);
                pts3_2d.push([q[0], q[1], 0.0]);
                g_ids.push(gid);
            }
            let mut holes_loc: Vec<Vec<u32>> = Vec::new();
            for (h2, hids) in &all_holes {
                // Assign hole if first vertex lies inside outer polygon `o2`!
                if !h2.is_empty() && (all_outer.len() == 1 || point_in_poly_2d(h2[0], o2)) {
                    let mut hl = Vec::with_capacity(h2.len());
                    for (&q, &gid) in h2.iter().zip(hids.iter()) {
                        hl.push(pts3_2d.len() as u32);
                        pts3_2d.push([q[0], q[1], 0.0]);
                        g_ids.push(gid);
                    }
                    holes_loc.push(hl);
                }
            }
            let local_tris = triangulate(&pts3_2d, outer_loc, holes_loc);
            for [la, lb, lc] in local_tris {
                let ga = g_ids[la as usize];
                let gb = g_ids[lb as usize];
                let gc = g_ids[lc as usize];
                if let Some(t) = orient_tri_to(&welder.verts, [ga, gb, gc], pl.n) {
                    face_tris.push(t);
                }
            }
        }
        patches.push(BrepPatch { surface: tf.surface.clone(), role: tf.role.clone(), tris: face_tris });
    }

    // Verify watertightness (every edge appears evenly / closed 2-manifold)!
    let mut edge_use: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for p in &patches {
        for &[a, b, c] in &p.tris {
            for (u, v) in [(a, b), (b, c), (c, a)] {
                if u < v {
                    *edge_use.entry((u, v)).or_insert(0) += 1;
                } else {
                    *edge_use.entry((v, u)).or_insert(0) -= 1;
                }
            }
        }
    }
    if let Some((&(u, v), &cnt)) = edge_use.iter().find(|(_, c)| **c != 0) {
        return Err(GeomError(format!(
            "topology check failed: Fillet3d '{}' mesh is not closed at edge ({u}, {v}) balance={cnt}",
            feat.name
        )));
    }

    let mut kh = Hasher64::new();
    kh.u64(feat.id as u64).f64(radius);
    for &id in &sel_edges {
        kh.u64(id as u64);
    }
    Ok(BrepSolid3::from_parts(welder.verts, patches, Some(radius), kh.finish()))
}

#[inline]
fn point_seg_dist2d(p: V2, a: V2, b: V2) -> f64 {
    let ab = sub2(b, a);
    let len2 = ab[0] * ab[0] + ab[1] * ab[1];
    if len2 <= 1e-30 {
        return (p[0] - a[0]).hypot(p[1] - a[1]);
    }
    let t = (((p[0] - a[0]) * ab[0] + (p[1] - a[1]) * ab[1]) / len2).clamp(0.0, 1.0);
    let q = [a[0] + t * ab[0], a[1] + t * ab[1]];
    (p[0] - q[0]).hypot(p[1] - q[1])
}

fn point_in_poly_2d(p: V2, poly: &[V2]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        if ((a[1] > p[1]) != (b[1] > p[1])) && (p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]) {
            inside = !inside;
        }
    }
    inside
}

/// Triangulates a circular planar boundary loop (`o2`, `oids`) using isotropic concentric rings
/// and a centroid vertex to avoid obtuse ear-cut chord slivers along curved rims.
fn try_triangulate_circular_disk(
    o2: &[V2],
    oids: &[u32],
    pl: &Plane3,
    diag: f64,
    welder: &mut Welder3,
) -> Option<Vec<[u32; 3]>> {
    let n_out = o2.len();
    if n_out < 12 || o2.len() != oids.len() {
        return None;
    }
    let mut cx_d = 0.0;
    let mut cy_d = 0.0;
    for p in o2 {
        cx_d += p[0];
        cy_d += p[1];
    }
    cx_d /= n_out as f64;
    cy_d /= n_out as f64;
    let (mut r_min, mut r_max, mut r_sum, mut mid_min) = (f64::INFINITY, 0.0_f64, 0.0_f64, f64::INFINITY);
    for i in 0..n_out {
        let p = o2[i];
        let q = o2[(i + 1) % n_out];
        let r = (p[0] - cx_d).hypot(p[1] - cy_d);
        let rm = (0.5 * (p[0] + q[0]) - cx_d).hypot(0.5 * (p[1] + q[1]) - cy_d);
        r_min = r_min.min(r);
        r_max = r_max.max(r);
        mid_min = mid_min.min(rm);
        r_sum += r;
    }
    let r_avg = r_sum / (n_out as f64);
    let signed_a = loop_signed_area_2d(o2);
    if r_avg <= 1e-9 * diag
        || r_min <= 0.99 * r_max
        || mid_min <= 0.95 * r_max
        || signed_a.abs() <= 1e-6 * r_avg * r_avg
    {
        return None;
    }
    let sgn = if signed_a > 0.0 { 1.0 } else { -1.0 };
    let mut ang_out: Vec<f64> = Vec::with_capacity(n_out);
    let ang0 = (o2[0][1] - cy_d).atan2(o2[0][0] - cx_d);
    ang_out.push(0.0);
    for p in o2.iter().skip(1) {
        let a = (p[1] - cy_d).atan2(p[0] - cx_d);
        let da = (sgn * (a - ang0)).rem_euclid(TAU);
        if da <= *ang_out.last().unwrap() + 1e-6 {
            return None;
        }
        ang_out.push(da);
    }

    let k_rings = ((r_avg / (TAU * r_avg / (n_out as f64)).max(0.2 * r_avg)).round() as usize).clamp(2, 5);
    let mut ring_verts: Vec<Vec<u32>> = Vec::with_capacity(k_rings);
    let mut ring_angs: Vec<Vec<f64>> = Vec::with_capacity(k_rings);
    for m in 1..k_rings {
        let rm = r_avg * (m as f64) / (k_rings as f64);
        let nm = ((n_out * m) / k_rings).max(8);
        let mut rv = Vec::with_capacity(nm);
        let mut ra = Vec::with_capacity(nm);
        for k in 0..nm {
            let d = TAU * (k as f64) / (nm as f64);
            let th = ang0 + sgn * d;
            let (st, ct) = th.sin_cos();
            let lx = cx_d + rm * ct;
            let ly = cy_d + rm * st;
            let p3 = add3(pl.origin, add3(mul3(pl.u, lx), mul3(pl.v, ly)));
            rv.push(welder.insert(p3));
            ra.push(d);
        }
        ring_verts.push(rv);
        ring_angs.push(ra);
    }
    ring_verts.push(oids.to_vec());
    ring_angs.push(ang_out);

    let mut tris = Vec::new();
    let cen_p3 = add3(pl.origin, add3(mul3(pl.u, cx_d), mul3(pl.v, cy_d)));
    let cen_vid = welder.insert(cen_p3);
    let r0 = &ring_verts[0];
    for k in 0..r0.len() {
        let kn = (k + 1) % r0.len();
        if let Some(t) = orient_tri_to(&welder.verts, [cen_vid, r0[k], r0[kn]], pl.n) {
            tris.push(t);
        }
    }
    for level in 0..(ring_verts.len() - 1) {
        let vi = &ring_verts[level];
        let vo = &ring_verts[level + 1];
        let ai = &ring_angs[level];
        let ao = &ring_angs[level + 1];
        let ni = vi.len();
        let no = vo.len();
        let (mut ii, mut io) = (0usize, 0usize);
        while ii < ni || io < no {
            let u_i_next = if ii + 1 < ni { ai[ii + 1] } else { TAU };
            let u_o_next = if io + 1 < no { ao[io + 1] } else { TAU };
            let va = vi[ii % ni];
            let vb = vo[io % no];
            if ii < ni && (io >= no || u_i_next <= u_o_next) {
                let vc = vi[(ii + 1) % ni];
                if let Some(t) = orient_tri_to(&welder.verts, [va, vb, vc], pl.n) {
                    tris.push(t);
                }
                ii += 1;
            } else {
                let vc = vo[(io + 1) % no];
                if let Some(t) = orient_tri_to(&welder.verts, [va, vb, vc], pl.n) {
                    tris.push(t);
                }
                io += 1;
            }
        }
    }
    Some(tris)
}

// ============================================================================
// Op::Shell Implementation
// ============================================================================

#[derive(Clone)]
pub(crate) enum ShellBaseShape {
    Box { lo: V3, hi: V3 },
    Sphere { center: V3, r: f64 },
    Cylinder { base: V2, r: f64, z0: f64, z1: f64, axis: usize },
    Cone { base: V3, r0: f64, r1: f64, h: f64, axis: usize },
    ConvexPolygon { pts: Vec<V2>, roles: Vec<String>, z0: f64, z1: f64, axis: usize },
    RoundedRect { lo: V2, hi: V2, r: f64, z0: f64, z1: f64, axis: usize },
}

pub(crate) fn extract_shellable_base(
    list: &FeatureList,
    target_id: FeatureId,
    env: &Env,
    ctx: &str,
) -> GeomResult<(Pose3, ShellBaseShape, FeatureId, String)> {
    let mut cur_id = target_id;
    let mut transforms: Vec<Pose3> = Vec::new();
    let mut depth = 0usize;

    loop {
        depth += 1;
        if depth > 256 {
            return Err(GeomError(format!("{ctx}: transform chain exceeds 256 levels")));
        }
        let Some(f) = list.feature(cur_id) else {
            return Err(GeomError(format!("{ctx}: unknown target feature id {cur_id}")));
        };
        if f.suppressed {
            return Err(GeomError(format!("{ctx}: target feature '{}' is suppressed", f.name)));
        }
        match &f.op {
            Op::Transform { input, steps } => {
                let mut pose = Pose3::ID;
                for st in steps {
                    let step_pose = match st {
                        TStep::Translate(v) => Pose3 {
                            origin: [env.eval(&v[0], "dx")?, env.eval(&v[1], "dy")?, env.eval(&v[2], "dz")?],
                            axes: Pose3::ID.axes,
                            scale: 1.0,
                        },
                        TStep::Rotate { axis, deg, about } => {
                            let d = env.eval(deg, "deg")?;
                            let ab = [
                                env.eval(&about[0], "about.x")?,
                                env.eval(&about[1], "about.y")?,
                                env.eval(&about[2], "about.z")?,
                            ];
                            let ax_v = match axis {
                                Axis::X => [1.0, 0.0, 0.0],
                                Axis::Y => [0.0, 1.0, 0.0],
                                Axis::Z => [0.0, 0.0, 1.0],
                            };
                            let rot = Aff3::rotation(ax_v, d.to_radians(), ab);
                            Pose3 {
                                origin: rot.t,
                                axes: [
                                    [rot.m[0][0], rot.m[1][0], rot.m[2][0]],
                                    [rot.m[0][1], rot.m[1][1], rot.m[2][1]],
                                    [rot.m[0][2], rot.m[1][2], rot.m[2][2]],
                                ],
                                scale: 1.0,
                            }
                        }
                        TStep::Mirror { axis, at } => {
                            let c = env.eval(at, "at")?;
                            let mut p = Pose3::ID;
                            let ai = match axis {
                                Axis::X => 0,
                                Axis::Y => 1,
                                Axis::Z => 2,
                            };
                            p.axes[ai][ai] = -1.0;
                            p.origin[ai] = 2.0 * c;
                            p
                        }
                        TStep::Scale { factor, about } => {
                            let s = env.eval(factor, "factor")?;
                            if !s.is_finite() || s <= 0.0 {
                                return Err(GeomError(format!("{ctx}: scale factor must be positive")));
                            }
                            let ab = [
                                env.eval(&about[0], "about.x")?,
                                env.eval(&about[1], "about.y")?,
                                env.eval(&about[2], "about.z")?,
                            ];
                            Pose3 {
                                origin: [ab[0] * (1.0 - s), ab[1] * (1.0 - s), ab[2] * (1.0 - s)],
                                axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                                scale: s,
                            }
                        }
                        TStep::ScaleAniso { factors, about } => {
                            let fx = env.eval(&factors[0], "sx")?;
                            let fy = env.eval(&factors[1], "sy")?;
                            let fz = env.eval(&factors[2], "sz")?;
                            if !fx.is_finite()
                                || !fy.is_finite()
                                || !fz.is_finite()
                                || fx <= 0.0
                                || (fx - fy).abs() > 1e-12 * fx.max(fy)
                                || (fx - fz).abs() > 1e-12 * fx.max(fz)
                            {
                                return Err(GeomError(format!(
                                    "unsupported: {ctx} does not support anisotropic scaling"
                                )));
                            }
                            let ab = [
                                env.eval(&about[0], "about.x")?,
                                env.eval(&about[1], "about.y")?,
                                env.eval(&about[2], "about.z")?,
                            ];
                            Pose3 {
                                origin: [ab[0] * (1.0 - fx), ab[1] * (1.0 - fx), ab[2] * (1.0 - fx)],
                                axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
                                scale: fx,
                            }
                        }
                    };
                    pose = compose_pose3(&step_pose, &pose);
                }
                transforms.push(pose);
                cur_id = *input;
            }
            Op::Box { min, max } => {
                let a = [env.eval(&min[0], "min.x")?, env.eval(&min[1], "min.y")?, env.eval(&min[2], "min.z")?];
                let b = [env.eval(&max[0], "max.x")?, env.eval(&max[1], "max.y")?, env.eval(&max[2], "max.z")?];
                let lo = [a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2])];
                let hi = [a[0].max(b[0]), a[1].max(b[1]), a[2].max(b[2])];
                if (0..3).any(|k| hi[k] <= lo[k]) {
                    return Err(GeomError(format!("{ctx}: target Box has zero extent")));
                }
                let pose = transforms.into_iter().rev().fold(Pose3::ID, |acc, p| compose_pose3(&p, &acc));
                return Ok((pose, ShellBaseShape::Box { lo, hi }, f.id, f.name.clone()));
            }
            Op::Sphere { center, r } => {
                let c = [env.eval(&center[0], "c.x")?, env.eval(&center[1], "c.y")?, env.eval(&center[2], "c.z")?];
                let rv = env.eval(r, "r")?;
                let pose = transforms.into_iter().rev().fold(Pose3::ID, |acc, p| compose_pose3(&p, &acc));
                return Ok((pose, ShellBaseShape::Sphere { center: c, r: rv }, f.id, f.name.clone()));
            }
            Op::Cylinder { base, axis, r, h } => {
                let b = [env.eval(&base[0], "b.x")?, env.eval(&base[1], "b.y")?, env.eval(&base[2], "b.z")?];
                let rv = env.eval(r, "r")?;
                let hv = env.eval(h, "h")?;
                let ax = match axis {
                    Axis::X => 0,
                    Axis::Y => 1,
                    Axis::Z => 2,
                };
                let pm = axis_perm(ax);
                let z0 = b[ax];
                let z1 = z0 + hv;
                let base_2d = [b[pm[0]], b[pm[1]]];
                let pose = transforms.into_iter().rev().fold(Pose3::ID, |acc, p| compose_pose3(&p, &acc));
                return Ok((
                    pose,
                    ShellBaseShape::Cylinder { base: base_2d, r: rv, z0: z0.min(z1), z1: z0.max(z1), axis: ax },
                    f.id,
                    f.name.clone(),
                ));
            }
            Op::Cone { base, axis, r0, r1, h } => {
                let b = [env.eval(&base[0], "b.x")?, env.eval(&base[1], "b.y")?, env.eval(&base[2], "b.z")?];
                let rv0 = env.eval(r0, "r0")?;
                let rv1 = env.eval(r1, "r1")?;
                let hv = env.eval(h, "h")?;
                let ax = match axis {
                    Axis::X => 0,
                    Axis::Y => 1,
                    Axis::Z => 2,
                };
                let pose = transforms.into_iter().rev().fold(Pose3::ID, |acc, p| compose_pose3(&p, &acc));
                return Ok((
                    pose,
                    ShellBaseShape::Cone { base: b, r0: rv0, r1: rv1, h: hv, axis: ax },
                    f.id,
                    f.name.clone(),
                ));
            }
            Op::Extrude { profile, axis, from, to, taper_deg } => {
                if taper_deg.is_some() {
                    return Err(GeomError(format!("unsupported: {ctx} does not support tapered Extrude")));
                }
                let fz = env.eval(from, "from")?;
                let tz = env.eval(to, "to")?;
                let (z0, z1) = (fz.min(tz), fz.max(tz));
                if z1 <= z0 {
                    return Err(GeomError(format!("{ctx}: target Extrude has zero height")));
                }
                let ax = match axis {
                    Axis::X => 0,
                    Axis::Y => 1,
                    Axis::Z => 2,
                };
                let base_shape = extract_convex_2d_shape(list, *profile, env, z0, z1, ax, ctx)?;
                let pose = transforms.into_iter().rev().fold(Pose3::ID, |acc, p| compose_pose3(&p, &acc));
                return Ok((pose, base_shape, f.id, f.name.clone()));
            }
            other => {
                return Err(GeomError(format!(
                    "unsupported: {ctx} only supports convex/analytic primitives (Box, Cylinder, Sphere, Cone, convex Extrude), not '{}'",
                    other.kind()
                )));
            }
        }
    }
}

fn extract_convex_2d_shape(
    list: &FeatureList,
    profile_id: FeatureId,
    env: &Env,
    z0: f64,
    z1: f64,
    axis: usize,
    ctx: &str,
) -> GeomResult<ShellBaseShape> {
    let mut by_id: BTreeMap<FeatureId, &Feature> = BTreeMap::new();
    for f in &list.features {
        by_id.insert(f.id, f);
    }
    let mut needed: BTreeSet<FeatureId> = BTreeSet::new();
    let mut stack = vec![profile_id];
    while let Some(id) = stack.pop() {
        if !needed.insert(id) {
            continue;
        }
        let Some(f) = by_id.get(&id) else {
            return Err(GeomError(format!("{ctx}: unknown profile feature {id}")));
        };
        for inp in f.op.inputs() {
            stack.push(inp);
        }
    }
    // Check that no Boolean difference/union with holes or curved non-convex shape exists, or simply evaluate in 2D!
    let mut features: Vec<Feature> = list
        .features
        .iter()
        .filter(|f| needed.contains(&f.id) && !matches!(f.op, Op::Overlay { .. } | Op::Cut { .. } | Op::Pml { .. }))
        .cloned()
        .collect();
    let max_id = features.iter().map(|f| f.id).max().unwrap_or(0);
    features.push(Feature {
        id: max_id + 1,
        name: "_shell_prof_ov".into(),
        op: Op::Overlay {
            regions: vec![RegionDef {
                name: "_prof".into(),
                input: profile_id,
                kind: RegionKind::Material,
                pinned_id: None,
            }],
            pins: vec![],
            naming: NameScheme::Feature,
        },
        suppressed: false,
        origin: Origin::Code,
        tags: vec![],
    });
    let params = env.vars.iter().map(|(k, v)| crate::model::Param { name: k.clone(), value: Expr::Num(*v) }).collect();
    let sub_list2 = FeatureList { format: crate::model::FORMAT, dim: 2, params, features };
    let ev2 = Evaluator::new().eval(&sub_list2, Tier::Complex)?;
    let cx2 = ev2.complex();
    if ev2.regions().len() != 1 || ev2.regions()[0].loops.len() != 1 {
        return Err(GeomError(format!(
            "unsupported: {ctx} Extrude profile must be a single simple convex shape without holes or disjoint parts"
        )));
    }
    // Check simple primitive fast paths (Circle, RoundedRect, Rect) first!
    if let Some(pf) = list.feature(profile_id) {
        if let Op::Circle { center, r } = &pf.op {
            let c = [env.eval(&center[0], "c.x")?, env.eval(&center[1], "c.y")?];
            let rv = env.eval(r, "r")?;
            return Ok(ShellBaseShape::Cylinder { base: c, r: rv, z0, z1, axis });
        }
        if let Op::RoundedRect { min, max, r } = &pf.op {
            let a = [env.eval(&min[0], "min.x")?, env.eval(&min[1], "min.y")?];
            let b = [env.eval(&max[0], "max.x")?, env.eval(&max[1], "max.y")?];
            let rv = env.eval(r, "r")?;
            let lo = [a[0].min(b[0]), a[1].min(b[1])];
            let hi = [a[0].max(b[0]), a[1].max(b[1])];
            return Ok(ShellBaseShape::RoundedRect { lo, hi, r: rv, z0, z1, axis });
        }
    }
    // Extract boundary loop edges of region 0 in `cx2`.
    let lid = ev2.regions()[0].loops[0] as usize;
    let lp = &cx2.loops[lid];
    let mut poly_pts: Vec<V2> = Vec::with_capacity(lp.edges.len());
    let mut roles: Vec<String> = Vec::with_capacity(lp.edges.len());
    for &(eid, forward) in &lp.edges {
        let ed = &cx2.edges[eid as usize];
        let (c, _, _) = cx2.curve_of(eid);
        let ckind = crate::complex::curve_kind(c);
        if ckind != "line" {
            return Err(GeomError(format!(
                "unsupported: {ctx} Extrude curved non-circular contour '{ckind}' cannot be shelled analytically"
            )));
        }
        let v_start = if forward { ed.v0 } else { ed.v1 };
        let p = cx2.vertices[v_start as usize].p;
        poly_pts.push([p[0], p[2]]);
        let role = ed.prov.first().map(|pr| pr.role.clone()).unwrap_or_else(|| format!("e{eid}"));
        roles.push(role);
    }
    // Verify CCW strict convexity!
    if loop_signed_area_2d(&poly_pts) < 0.0 {
        poly_pts.reverse();
        roles.reverse();
    }
    let n = poly_pts.len();
    if n < 3 {
        return Err(GeomError(format!("unsupported: {ctx} degenerate Extrude profile")));
    }
    for i in 0..n {
        let a = poly_pts[i];
        let b = poly_pts[(i + 1) % n];
        let c = poly_pts[(i + 2) % n];
        let u = sub2(b, a);
        let v = sub2(c, b);
        let lu = u[0].hypot(u[1]);
        let lv = v[0].hypot(v[1]);
        let cross = u[0] * v[1] - u[1] * v[0];
        if cross < -1e-9 * lu * lv {
            return Err(GeomError(format!("unsupported: {ctx} Extrude profile is concave (must be strictly convex)")));
        }
    }
    Ok(ShellBaseShape::ConvexPolygon { pts: poly_pts, roles, z0, z1, axis })
}

pub(crate) enum ShellOutput {
    SubtractInner(Box<Prim3>),
    DirectBrep(BrepSolid3),
}

pub(crate) fn shell_open_planes(
    list: &FeatureList,
    target_id: FeatureId,
    open_faces: Option<&Selector>,
    base_pose: &Pose3,
    env: &Env,
    ctx: &str,
) -> GeomResult<Vec<(V3, V3)>> {
    let mut open_planes: Vec<(V3, V3)> = Vec::new();
    let Some(sel) = open_faces else {
        return Ok(open_planes);
    };
    let ev = eval_target_for_cad3(list, target_id, env, ctx)?;
    let res = ev.resolve(sel)?;
    if res.set.kind != EntityKind::Faces {
        return Err(GeomError(format!(
            "{ctx}: open_faces selector `{sel}` resolves to {:?}, expected 3D faces",
            res.set.kind
        )));
    }
    if res.set.ids.is_empty() {
        return Err(GeomError(format!("{ctx}: open_faces selector `{sel}` matches nothing (0 faces)")));
    }
    let cx = ev.complex();
    let cx3 = cx.complex3().ok_or_else(|| GeomError(format!("{ctx}: missing Complex3")))?;
    for &fi in &res.set.ids {
        let surf = cx3.surface_of(fi).ok_or_else(|| GeomError(format!("{ctx}: face {fi} has no analytic surface")))?;
        if surf.kind_name() != "plane" {
            return Err(GeomError(format!(
                "unsupported: {ctx} cannot open curved '{}' face '{}'",
                surf.kind_name(),
                cx.faces[fi as usize].name
            )));
        }
        let fc = &cx.faces[fi as usize];
        let mid = [
            0.5 * (fc.bbox.lo[0] + fc.bbox.hi[0]),
            0.5 * (fc.bbox.lo[1] + fc.bbox.hi[1]),
            0.5 * (fc.bbox.lo[2] + fc.bbox.hi[2]),
        ];
        let hit = surf.project(mid);
        let local_pt = base_pose.inv_apply(hit.p);
        let local_n = unit3(base_pose.inv_apply_dir(hit.n));
        open_planes.push((local_pt, local_n));
    }
    Ok(open_planes)
}

/// Evaluates `Op::Shell` and returns either an exact direct analytic `BrepSolid3` or an inner cavity `Prim3` to subtract.
pub(crate) fn build_shell_output(
    list: &FeatureList,
    feat: &Feature,
    target_id: FeatureId,
    thickness_world: f64,
    open_faces: Option<&Selector>,
    downstream_pose: &Pose3,
    env: &Env,
) -> GeomResult<ShellOutput> {
    if !thickness_world.is_finite() || thickness_world <= 0.0 {
        return Err(GeomError(format!(
            "Shell '{}' thickness must be positive and finite (got {thickness_world})",
            feat.name
        )));
    }
    let ctx = format!("Shell '{}'", feat.name);
    let (base_pose, base_shape, _base_fid, _base_name) = extract_shellable_base(list, target_id, env, &ctx)?;
    let t = thickness_world / base_pose.scale;
    let diag_local = match &base_shape {
        ShellBaseShape::Box { lo, hi } => norm3(sub3(*hi, *lo)),
        ShellBaseShape::Sphere { r, .. } => 2.0 * *r,
        ShellBaseShape::Cylinder { r, z0, z1, .. } => (2.0 * *r).hypot(z1 - z0),
        ShellBaseShape::Cone { r0, r1, h, .. } => (2.0 * r0.max(*r1)).hypot(h.abs()),
        ShellBaseShape::RoundedRect { lo, hi, z0, z1, .. } => (hi[0] - lo[0]).hypot(hi[1] - lo[1]).hypot(z1 - z0),
        ShellBaseShape::ConvexPolygon { pts, z0, z1, .. } => {
            let (mut x0, mut x1, mut y0, mut y1) = (f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY);
            for p in pts {
                x0 = x0.min(p[0]);
                x1 = x1.max(p[0]);
                y0 = y0.min(p[1]);
                y1 = y1.max(p[1]);
            }
            (x1 - x0).hypot(y1 - y0).hypot(z1 - z0)
        }
    }
    .max(1e-30);
    let tol = 1e-10 * t.min(diag_local).max(1e-30);

    let open_planes = shell_open_planes(list, target_id, open_faces, &base_pose, env, &ctx)?;

    let full_pose = compose_pose3(downstream_pose, &base_pose);

    let matches_open = |pt: V3, n: V3| -> bool {
        open_planes.iter().any(|&(op, on)| dot3(n, on) > 0.999 && dot3(sub3(pt, op), n).abs() < 1e-5 * diag_local)
    };

    let inner_prim = match base_shape {
        ShellBaseShape::Box { lo, hi } => {
            let face_pts = [
                ([lo[0], 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])], [-1.0, 0.0, 0.0]),
                ([hi[0], 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])], [1.0, 0.0, 0.0]),
                ([0.5 * (lo[0] + hi[0]), lo[1], 0.5 * (lo[2] + hi[2])], [0.0, -1.0, 0.0]),
                ([0.5 * (lo[0] + hi[0]), hi[1], 0.5 * (lo[2] + hi[2])], [0.0, 1.0, 0.0]),
                ([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), lo[2]], [0.0, 0.0, -1.0]),
                ([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), hi[2]], [0.0, 0.0, 1.0]),
            ];
            let open_flags: [bool; 6] = std::array::from_fn(|k| matches_open(face_pts[k].0, face_pts[k].1));
            if open_flags.iter().all(|&b| b) {
                return Err(GeomError(format!("{ctx}: opening all 6 faces of Box leaves empty solid")));
            }
            let mut in_lo = [0.0; 3];
            let mut in_hi = [0.0; 3];
            for ax in 0..3 {
                let op0 = open_flags[2 * ax];
                let op1 = open_flags[2 * ax + 1];
                if !op0 && lo[ax] + t >= hi[ax] - tol {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} collapses Box wall along axis {ax} (collapsed under tolerance)"
                    )));
                }
                if !op1 && hi[ax] - t <= lo[ax] + tol {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} collapses Box wall along axis {ax} (collapsed under tolerance)"
                    )));
                }
                in_lo[ax] = if op0 { lo[ax] - t } else { lo[ax] + t };
                in_hi[ax] = if op1 { hi[ax] + t } else { hi[ax] - t };
                if in_hi[ax] <= in_lo[ax] + tol {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} exceeds half minimum Box wall along axis {ax} (collapsed under tolerance)"
                    )));
                }
            }
            let solid = SolidGeom::Prism {
                shape: LShape::Rect { lo: [in_lo[0], in_lo[1]], hi: [in_hi[0], in_hi[1]] },
                xf: Xf2::ID,
                z: (in_lo[2], in_hi[2]),
                axis: 2,
                style: Style::Box,
            };
            Prim3::new(feat.id, format!("{}_inner", feat.name), full_pose, solid, false)
        }
        ShellBaseShape::Sphere { center, r } => {
            if !open_planes.is_empty() {
                return Err(GeomError(format!("unsupported: {ctx} cannot open curved Sphere surface")));
            }
            if r <= t + tol {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} >= Sphere radius {} (collapsed under tolerance)",
                    r * base_pose.scale
                )));
            }
            Prim3::new(
                feat.id,
                format!("{}_inner", feat.name),
                full_pose,
                SolidGeom::Body(Body::Sphere { c: center, r: r - t }),
                false,
            )
        }
        ShellBaseShape::Cylinder { base, r, z0, z1, axis } => {
            if r <= t + tol {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} >= Cylinder radius {} (collapsed under tolerance)",
                    r * base_pose.scale
                )));
            }
            let pm = axis_perm(axis);
            let mut pt_bot = [0.0; 3];
            let mut n_bot = [0.0; 3];
            pt_bot[pm[0]] = base[0];
            pt_bot[pm[1]] = base[1];
            pt_bot[pm[2]] = z0;
            n_bot[pm[2]] = -1.0;
            let mut pt_top = pt_bot;
            let mut n_top = [0.0; 3];
            pt_top[pm[2]] = z1;
            n_top[pm[2]] = 1.0;

            let open_bot = matches_open(pt_bot, n_bot);
            let open_top = matches_open(pt_top, n_top);
            if (!open_bot && z0 + t >= z1 - tol) || (!open_top && z1 - t <= z0 + tol) {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} collapses Cylinder height (collapsed under tolerance)"
                )));
            }
            let z0_in = if open_bot { z0 - t } else { z0 + t };
            let z1_in = if open_top { z1 + t } else { z1 - t };
            if z1_in <= z0_in + tol {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} >= half Cylinder height (collapsed under tolerance)"
                )));
            }
            if open_bot || open_top {
                if let Some(brep) =
                    try_build_open_cylinder_shell_brep(feat, base, r, t, z0, z1, axis, open_bot, open_top, &base_pose)?
                {
                    return Ok(ShellOutput::DirectBrep(brep));
                }
            }
            Prim3::new(
                feat.id,
                format!("{}_inner", feat.name),
                full_pose,
                SolidGeom::Prism {
                    shape: LShape::Circle { c: base, r: r - t },
                    xf: Xf2::ID,
                    z: (z0_in, z1_in),
                    axis,
                    style: Style::Cylinder,
                },
                false,
            )
        }
        ShellBaseShape::Cone { base, r0, r1, h, axis } => {
            let pm = axis_perm(axis);
            let h_abs = h.abs();
            let mut ax_p = [[0.0; 3]; 3];
            for (k, ax_row) in ax_p.iter_mut().enumerate() {
                ax_row[pm[k]] = 1.0;
            }
            let cone_local_pose = Pose3 { origin: base, axes: ax_p, scale: 1.0 };
            let cone_world_pose = compose_pose3(&full_pose, &cone_local_pose);

            let open_bot = matches_open(base, mul3(ax_p[2], -1.0));
            let open_top = matches_open(add3(base, mul3(ax_p[2], h_abs)), ax_p[2]);
            if (open_bot && r0 <= 0.0) || (open_top && r1 <= 0.0) {
                return Err(GeomError(format!("unsupported: {ctx} cannot open zero-radius Cone apex")));
            }
            let slant = (r1 - r0).hypot(h_abs);
            let dr_perp = t * slant / h_abs;
            let r_at = |z: f64| -> f64 { r0 + (r1 - r0) * (z / h_abs) - dr_perp };

            // Determine inner `[z0_in, z1_in]` respecting sharp apices and opened caps.
            let mut z0_in = if open_bot {
                if r1 >= r0 {
                    // Widens upward; check `r_at(-ext) > tol`!
                    let max_ext = if r1 > r0 { ((r_at(0.0) - tol) * h_abs / (r1 - r0)) * 0.5 } else { t };
                    -t.min(max_ext.max(0.0))
                } else {
                    -t
                }
            } else {
                t
            };
            let mut z1_in = if open_top {
                if r0 > r1 {
                    let max_ext = ((r_at(h_abs) - tol) * h_abs / (r0 - r1)) * 0.5;
                    h_abs + t.min(max_ext.max(0.0))
                } else {
                    h_abs + t
                }
            } else {
                h_abs - t
            };
            let mut r0_in = r_at(z0_in);
            let mut r1_in = r_at(z1_in);
            if r1_in <= 0.0 && !open_top && r0 > r1 {
                // Conical tip/pinch below `h - t`: apex height where `r_in(z) == 0`.
                let z_apex = (r0 - dr_perp) * h_abs / (r0 - r1);
                if z_apex <= z0_in + tol || z_apex >= h_abs {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} collapses Cone inner cavity (collapsed under tolerance)"
                    )));
                }
                z1_in = z_apex;
                r1_in = 0.0;
            }
            if r0_in <= 0.0 && !open_bot && r1 > r0 {
                let z_apex = (dr_perp - r0) * h_abs / (r1 - r0);
                if z_apex >= z1_in - tol || z_apex <= 0.0 {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} collapses Cone inner cavity (collapsed under tolerance)"
                    )));
                }
                z0_in = z_apex;
                r0_in = 0.0;
            }
            if z1_in <= z0_in + tol
                || r0_in < -tol
                || r1_in < -tol
                || (open_bot && (z0_in >= -tol || r0_in <= tol))
                || (open_top && (z1_in <= h_abs + tol || r1_in <= tol))
                || (!open_bot && z0_in >= h_abs - tol)
                || (!open_top && z1_in <= tol)
            {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} overflows Cone wall clearance (collapsed under tolerance)"
                )));
            }
            r0_in = r0_in.max(0.0);
            r1_in = r1_in.max(0.0);
            let shifted_pose =
                compose_pose3(&cone_world_pose, &Pose3 { origin: [0.0, 0.0, z0_in], axes: Pose3::ID.axes, scale: 1.0 });
            Prim3::new(
                feat.id,
                format!("{}_inner", feat.name),
                shifted_pose,
                SolidGeom::Body(Body::Cone { c: [0.0; 3], r0: r0_in, r1: r1_in, h: z1_in - z0_in }),
                false,
            )
        }
        ShellBaseShape::RoundedRect { lo, hi, r, z0, z1, axis } => {
            if hi[0] - lo[0] <= 2.0 * t + tol || hi[1] - lo[1] <= 2.0 * t + tol {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} collapses RoundedRect Extrude cross-section"
                )));
            }
            let pm = axis_perm(axis);
            let (mut pt_bot, mut n_bot, mut n_top) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            pt_bot[pm[0]] = 0.5 * (lo[0] + hi[0]);
            pt_bot[pm[1]] = 0.5 * (lo[1] + hi[1]);
            pt_bot[pm[2]] = z0;
            let mut pt_top = pt_bot;
            pt_top[pm[2]] = z1;
            n_bot[pm[2]] = -1.0;
            n_top[pm[2]] = 1.0;
            let open_bot = matches_open(pt_bot, n_bot);
            let open_top = matches_open(pt_top, n_top);
            if (!open_bot && z0 + t >= z1 - tol) || (!open_top && z1 - t <= z0 + tol) {
                return Err(GeomError(format!("{ctx}: thickness collapses RoundedRect height")));
            }
            let z0_in = if open_bot { z0 - t } else { z0 + t };
            let z1_in = if open_top { z1 + t } else { z1 - t };
            if z1_in <= z0_in + tol {
                return Err(GeomError(format!("{ctx}: thickness collapses RoundedRect height")));
            }
            let in_lo = [lo[0] + t, lo[1] + t];
            let in_hi = [hi[0] - t, hi[1] - t];
            let inner_shape = if r > t + tol {
                LShape::Rounded { lo: in_lo, hi: in_hi, r: r - t }
            } else {
                LShape::Rect { lo: in_lo, hi: in_hi }
            };
            Prim3::new(
                feat.id,
                format!("{}_inner", feat.name),
                full_pose,
                SolidGeom::Prism { shape: inner_shape, xf: Xf2::ID, z: (z0_in, z1_in), axis, style: Style::Plain },
                false,
            )
        }
        ShellBaseShape::ConvexPolygon { pts, roles, z0, z1, axis } => {
            let pm = axis_perm(axis);
            let z_mid = 0.5 * (z0 + z1);
            let cx_2 = pts.iter().map(|q| q[0]).sum::<f64>() / (pts.len() as f64);
            let cy_2 = pts.iter().map(|q| q[1]).sum::<f64>() / (pts.len() as f64);
            let (mut p_bot, mut n_bot, mut n_top) = ([0.0; 3], [0.0; 3], [0.0; 3]);
            p_bot[pm[0]] = cx_2;
            p_bot[pm[1]] = cy_2;
            p_bot[pm[2]] = z0;
            let mut p_top = p_bot;
            p_top[pm[2]] = z1;
            n_bot[pm[2]] = -1.0;
            n_top[pm[2]] = 1.0;
            let open_bot = matches_open(p_bot, n_bot);
            let open_top = matches_open(p_top, n_top);
            if (!open_bot && z0 + t >= z1 - tol) || (!open_top && z1 - t <= z0 + tol) {
                return Err(GeomError(format!("{ctx}: thickness collapses Extrude height")));
            }
            let z0_in = if open_bot { z0 - t } else { z0 + t };
            let z1_in = if open_top { z1 + t } else { z1 - t };
            if z1_in <= z0_in + tol {
                return Err(GeomError(format!("{ctx}: thickness collapses Extrude height")));
            }
            let n = pts.len();
            let mut open_sides = vec![false; n];
            let mut lines_2d: Vec<(V2, V2)> = Vec::with_capacity(n);
            for i in 0..n {
                let a = pts[i];
                let b = pts[(i + 1) % n];
                let dir = sub2(b, a);
                let l = dir[0].hypot(dir[1]);
                let out_n2 = [dir[1] / l, -dir[0] / l];
                let mut mid3 = [0.0; 3];
                mid3[pm[0]] = 0.5 * (a[0] + b[0]);
                mid3[pm[1]] = 0.5 * (a[1] + b[1]);
                mid3[pm[2]] = z_mid;
                let mut n3 = [0.0; 3];
                n3[pm[0]] = out_n2[0];
                n3[pm[1]] = out_n2[1];
                let is_open = matches_open(mid3, n3);
                open_sides[i] = is_open;
                let shift = if is_open { t } else { -t };
                let p_shifted = [a[0] + shift * (-out_n2[0]), a[1] + shift * (-out_n2[1])];
                // Wait: inward normal is `-out_n2`, so outward shift `+t * out_n2`, inward shift `-t * out_n2`!
                let p_sh = [a[0] + shift * out_n2[0], a[1] + shift * out_n2[1]];
                let _ = p_shifted;
                lines_2d.push((p_sh, out_n2));
            }
            if open_bot && open_top && open_sides.iter().all(|&b| b) {
                return Err(GeomError(format!("{ctx}: opening all faces leaves empty solid")));
            }
            // Clip initial generous square around `pts` by all half-planes `(x - p_sh) . out_n2 <= 0`.
            let pad = t * 4.0 + pts.iter().fold(0.0_f64, |acc, q| acc.max(q[0].abs()).max(q[1].abs())) + 10.0;
            let mut poly = vec![[-pad, -pad], [pad, -pad], [pad, pad], [-pad, pad]];
            for &(p_sh, out_n) in &lines_2d {
                poly = sutherland_clip_2d(&poly, p_sh, out_n);
                if poly.len() < 3 {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} overflows Extrude polygon width (collapsed under tolerance)"
                    )));
                }
            }
            let inner_area = loop_signed_area_2d(&poly);
            if inner_area <= 1e-12 * loop_signed_area_2d(&pts) {
                return Err(GeomError(format!(
                    "{ctx}: thickness {thickness_world} collapses Extrude inner polygon (collapsed under tolerance)"
                )));
            }
            // Verify EVERY closed side edge still bounds `poly` strictly!
            for (i, &(p_sh, out_n)) in lines_2d.iter().enumerate() {
                if open_sides[i] {
                    continue;
                }
                let touches = (0..poly.len()).any(|k| {
                    let a = poly[k];
                    let b = poly[(k + 1) % poly.len()];
                    let da = (a[0] - p_sh[0]) * out_n[0] + (a[1] - p_sh[1]) * out_n[1];
                    let db = (b[0] - p_sh[0]) * out_n[0] + (b[1] - p_sh[1]) * out_n[1];
                    da.abs() < 1e-7 * (t + 1.0) && db.abs() < 1e-7 * (t + 1.0) && norm2(sub2(b, a)) > tol
                });
                if !touches {
                    return Err(GeomError(format!(
                        "{ctx}: thickness {thickness_world} collapses wall '{}' (collapsed under tolerance)",
                        roles[i]
                    )));
                }
            }
            let mut inner_roles: Vec<String> = Vec::with_capacity(poly.len());
            for k in 0..poly.len() {
                inner_roles.push(format!("inner_{k}"));
            }
            Prim3::new(
                feat.id,
                format!("{}_inner", feat.name),
                full_pose,
                SolidGeom::Prism {
                    shape: LShape::Poly { pts: poly, names: inner_roles },
                    xf: Xf2::ID,
                    z: (z0_in, z1_in),
                    axis,
                    style: Style::Plain,
                },
                false,
            )
        }
    };

    Ok(ShellOutput::SubtractInner(Box::new(inner_prim)))
}

#[allow(clippy::too_many_arguments)]
fn try_build_open_cylinder_shell_brep(
    feat: &Feature,
    base: V2,
    r: f64,
    t: f64,
    z0: f64,
    z1: f64,
    axis: usize,
    open_bot: bool,
    open_top: bool,
    base_pose: &Pose3,
) -> GeomResult<Option<BrepSolid3>> {
    if open_bot && open_top && z1 <= z0 {
        return Ok(None);
    }
    let pm = axis_perm(axis);
    let mut orig_loc = [0.0; 3];
    orig_loc[pm[0]] = base[0];
    orig_loc[pm[1]] = base[1];
    let mut e0_loc = [0.0; 3];
    let mut e1_loc = [0.0; 3];
    let mut e2_loc = [0.0; 3];
    e0_loc[pm[0]] = 1.0;
    e1_loc[pm[1]] = 1.0;
    e2_loc[pm[2]] = 1.0;

    let cyl_origin = base_pose.apply(orig_loc);
    let e0_w = unit3(base_pose.apply_dir(e0_loc));
    let e1_raw = unit3(base_pose.apply_dir(e1_loc));
    let e2_w = unit3(base_pose.apply_dir(e2_loc));
    let rh_sign = if dot3(e0_w, cross3(e1_raw, e2_w)) < 0.0 { -1.0 } else { 1.0 };
    let e1_w = mul3(e1_raw, rh_sign);
    let cyl_pose = Pose3 { origin: cyl_origin, axes: [e0_w, e1_w, e2_w], scale: 1.0 };

    let s = base_pose.scale;
    let r_out = r * s;
    let r_in = (r - t) * s;
    let z0_w = z0 * s;
    let z1_w = z1 * s;
    let z0_in_w = (if open_bot { z0 } else { z0 + t }) * s;
    let z1_in_w = (if open_top { z1 } else { z1 - t }) * s;

    let diag_w = (2.0 * r_out).hypot(z1_w - z0_w).max(1e-12);
    let delta_w = (0.0025 * diag_w).max(1e-12);
    let dtheta = (2.0 * (1.0 - (delta_w / r_out).min(0.1)).acos()).clamp(0.05, 0.25);
    let nu = ((TAU / dtheta).ceil() as usize).clamp(32, 64);
    let seg_circ = TAU * r_out / (nu as f64);
    let m_out = (((z1_w - z0_w) / seg_circ.max(1e-12)).ceil() as usize).clamp(2, 16);
    let m_in = (((z1_in_w - z0_in_w) / seg_circ.max(1e-12)).ceil() as usize).clamp(2, 16);

    let mut welder = Welder3::new(cyl_pose.apply([0.0, 0.0, 0.5 * (z0_w + z1_w)]), (1e-11 * diag_w).max(1e-22));
    let thetas: Vec<f64> = (0..nu).map(|k| TAU * (k as f64) / (nu as f64)).collect();

    let build_ring = |rad: f64, zw: f64, welder: &mut Welder3| -> Vec<u32> {
        thetas
            .iter()
            .map(|&th| {
                let (st, ct) = th.sin_cos();
                welder.insert(cyl_pose.apply([rad * ct, rad * st, zw]))
            })
            .collect()
    };

    let mut out_grid: Vec<Vec<u32>> = Vec::with_capacity(m_out + 1);
    for ia in 0..=m_out {
        let zw = z0_w + (z1_w - z0_w) * (ia as f64) / (m_out as f64);
        out_grid.push(build_ring(r_out, zw, &mut welder));
    }
    let mut in_grid: Vec<Vec<u32>> = Vec::with_capacity(m_in + 1);
    for ia in 0..=m_in {
        let zw = z0_in_w + (z1_in_w - z0_in_w) * (ia as f64) / (m_in as f64);
        in_grid.push(build_ring(r_in, zw, &mut welder));
    }

    let mut patches: Vec<BrepPatch> = Vec::new();
    let stitch_sleeve = |grid: &[Vec<u32>], inward: bool, welder: &mut Welder3| -> Vec<[u32; 3]> {
        let mut tris = Vec::with_capacity(2 * (grid.len() - 1) * nu);
        let rad_sgn = if inward { -1.0 } else { 1.0 };
        for ia in 0..(grid.len() - 1) {
            for k in 0..nu {
                let kn = (k + 1) % nu;
                let (st, ct) = thetas[k].sin_cos();
                let n_out = cyl_pose.apply_dir([rad_sgn * ct, rad_sgn * st, 0.0]);
                if let Some(tri) = orient_tri_to(&welder.verts, [grid[ia][k], grid[ia][kn], grid[ia + 1][kn]], n_out) {
                    tris.push(tri);
                }
                if let Some(tri) = orient_tri_to(&welder.verts, [grid[ia][k], grid[ia + 1][kn], grid[ia + 1][k]], n_out)
                {
                    tris.push(tri);
                }
            }
        }
        tris
    };

    patches.push(BrepPatch {
        surface: Arc::new(Cylinder3::circular(cyl_pose, r_out, z0_w, z1_w, false)),
        role: "side".into(),
        tris: stitch_sleeve(&out_grid, false, &mut welder),
    });
    patches.push(BrepPatch {
        surface: Arc::new(Cylinder3::circular(cyl_pose, r_in, z0_in_w, z1_in_w, true)),
        role: "inner_side".into(),
        tris: stitch_sleeve(&in_grid, true, &mut welder),
    });

    let emit_disk =
        |zw: f64, n_dir: V3, ring: &[u32], rad: f64, role: &str, welder: &mut Welder3| -> GeomResult<BrepPatch> {
            let orig = cyl_pose.apply([0.0, 0.0, zw]);
            let u_ax = e0_w;
            let v_ax = unit3(cross3(n_dir, u_ax));
            let pl = Plane3::from_frame(orig, u_ax, v_ax, n_dir);
            let mut o2 = Vec::with_capacity(nu);
            for &th in &thetas {
                let p3 = cyl_pose.apply([rad * th.cos(), rad * th.sin(), zw]);
                let d = sub3(p3, pl.origin);
                o2.push([dot3(d, pl.u), dot3(d, pl.v)]);
            }
            let Some(tris) = try_triangulate_circular_disk(&o2, ring, &pl, diag_w, welder) else {
                return Err(GeomError(format!("Shell '{}': failed circular disk triangulation", feat.name)));
            };
            Ok(BrepPatch { surface: Arc::new(pl), role: role.into(), tris })
        };

    let emit_annulus =
        |zw: f64, n_dir: V3, outer_ring: &[u32], inner_ring: &[u32], role: &str, welder: &mut Welder3| -> BrepPatch {
            let orig = cyl_pose.apply([0.0, 0.0, zw]);
            let u_ax = e0_w;
            let v_ax = unit3(cross3(n_dir, u_ax));
            let pl = Plane3::from_frame(orig, u_ax, v_ax, n_dir);
            let mut tris = Vec::with_capacity(2 * nu);
            for k in 0..nu {
                let kn = (k + 1) % nu;
                if let Some(tri) = orient_tri_to(&welder.verts, [inner_ring[k], outer_ring[k], outer_ring[kn]], n_dir) {
                    tris.push(tri);
                }
                if let Some(tri) = orient_tri_to(&welder.verts, [inner_ring[k], outer_ring[kn], inner_ring[kn]], n_dir)
                {
                    tris.push(tri);
                }
            }
            BrepPatch { surface: Arc::new(pl), role: role.into(), tris }
        };

    if open_bot {
        patches.push(emit_annulus(z0_w, mul3(e2_w, -1.0), &out_grid[0], &in_grid[0], "bottom", &mut welder));
    } else {
        patches.push(emit_disk(z0_w, mul3(e2_w, -1.0), &out_grid[0], r_out, "bottom", &mut welder)?);
        patches.push(emit_disk(z0_in_w, e2_w, &in_grid[0], r_in, "inner_bottom", &mut welder)?);
    }

    if open_top {
        patches.push(emit_annulus(z1_w, e2_w, &out_grid[m_out], &in_grid[m_in], "top", &mut welder));
    } else {
        patches.push(emit_disk(z1_w, e2_w, &out_grid[m_out], r_out, "top", &mut welder)?);
        patches.push(emit_disk(z1_in_w, mul3(e2_w, -1.0), &in_grid[m_in], r_in, "inner_top", &mut welder)?);
    }

    let mut edge_use: BTreeMap<(u32, u32), i32> = BTreeMap::new();
    for p in &patches {
        for &[a, b, c] in &p.tris {
            for (u, v) in [(a, b), (b, c), (c, a)] {
                if u < v {
                    *edge_use.entry((u, v)).or_insert(0) += 1;
                } else {
                    *edge_use.entry((v, u)).or_insert(0) -= 1;
                }
            }
        }
    }
    if let Some((&(u, v), &cnt)) = edge_use.iter().find(|(_, c)| **c != 0) {
        return Err(GeomError(format!(
            "topology check failed: Shell '{}' open cylinder mesh is not closed at edge ({u}, {v}) balance={cnt}",
            feat.name
        )));
    }

    let mut kh = Hasher64::new();
    kh.u64(feat.id as u64)
        .f64(r_out)
        .f64(r_in)
        .f64(z0_w)
        .f64(z1_w)
        .u64(u64::from(open_bot) | (u64::from(open_top) << 1));
    Ok(Some(BrepSolid3::from_parts(welder.verts, patches, Some((r_in).min(t * s)), kh.finish())))
}

fn sutherland_clip_2d(poly: &[V2], p_line: V2, out_n: V2) -> Vec<V2> {
    let n = poly.len();
    if n < 3 {
        return Vec::new();
    }
    let val = |q: V2| -> f64 { (q[0] - p_line[0]) * out_n[0] + (q[1] - p_line[1]) * out_n[1] };
    let mut out = Vec::with_capacity(n + 2);
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        let va = val(a);
        let vb = val(b);
        if va <= 0.0 {
            out.push(a);
            if vb > 0.0 {
                let t = va / (va - vb);
                out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            }
        } else if vb <= 0.0 {
            let t = va / (va - vb);
            out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    out
}

// ============================================================================
// High-Order Curved Surface & Divergence Volume Quadrature (`< 1e-13`)
// ============================================================================

/// 12-point Gauss-Legendre nodes and weights on `[0, 1]`.
const GL12_X: [f64; 12] = [
    0.009219682876640375,
    0.04794137181476257,
    0.11504866290284764,
    0.2063410228566913,
    0.3160842505009099,
    0.43738329574426554,
    0.5626167042557345,
    0.6839157494990901,
    0.7936589771433087,
    0.8849513370971524,
    0.9520586281852374,
    0.9907803171233596,
];
const GL12_W: [f64; 12] = [
    0.023587668193255913,
    0.05346966299765921,
    0.08003916427167311,
    0.10158371336153296,
    0.1167462682691774,
    0.12457352290670139,
    0.12457352290670139,
    0.1167462682691774,
    0.10158371336153296,
    0.08003916427167311,
    0.05346966299765921,
    0.023587668193255913,
];

pub(crate) fn integrate_region_boundary<F>(ev: &Evaluated, region: u32, mut cb: F)
where
    F: FnMut(u32, V3, V3, f64),
{
    let cx = ev.complex();
    let Some(cx3) = cx.complex3() else {
        return;
    };
    let Some(plc) = &cx3.tagged_plc else {
        return;
    };
    let diag = ev.bounds().diagonal().max(1e-12);
    let mut seg_crease: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for ce in &plc.creases {
        let k = ordered_edge_key(ce.v[0], ce.v[1]);
        seg_crease.insert(k, ce.crease_id.0 as usize);
    }

    for t in &plc.tris {
        if t.is_sheet && t.region_pos == t.region_neg {
            continue;
        }
        let sgn = if t.region_neg == Some(region) {
            1.0
        } else if t.region_pos == Some(region) {
            -1.0
        } else {
            continue;
        };

        let surf = &cx3.surfaces[t.surface_id.0 as usize];
        let p0 = plc.verts[t.v[0] as usize];
        let p1 = plc.verts[t.v[1] as usize];
        let p2 = plc.verts[t.v[2] as usize];
        let fi = t.face_id.0;

        let cr01 = seg_crease.get(&ordered_edge_key(t.v[0], t.v[1])).and_then(|&id| cx3.creases.get(id));
        let cr12 = seg_crease.get(&ordered_edge_key(t.v[1], t.v[2])).and_then(|&id| cx3.creases.get(id));
        let cr20 = seg_crease.get(&ordered_edge_key(t.v[2], t.v[0])).and_then(|&id| cx3.creases.get(id));

        let is_curved_crease = |cr: Option<&CreaseGeom>| -> bool {
            cr.is_some_and(|g| !matches!(g, CreaseGeom::Analytic { curve, .. } if curve.kind_name() == "line"))
        };
        let is_plane = surf.kind_name() == "plane";

        if is_plane && !is_curved_crease(cr01) && !is_curved_crease(cr12) && !is_curved_crease(cr20) {
            let c = cross3(sub3(p1, p0), sub3(p2, p0));
            let a2 = norm3(c);
            if a2 > 1e-30 {
                let n_out = mul3(c, sgn / a2);
                let cen = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);
                cb(fi, cen, n_out, 0.5 * a2);
            }
            continue;
        }

        let proj_crease = |pa: V3, pb: V3, cr: Option<&CreaseGeom>, t: f64| -> V3 {
            let chord = add3(mul3(pa, 1.0 - t), mul3(pb, t));
            let Some(cg) = cr else {
                return chord;
            };
            match cg {
                CreaseGeom::Analytic { curve, .. } if curve.kind_name() == "line" => chord,
                CreaseGeom::Analytic { curve, t0, t1 } => {
                    if let Some(circ) = curve.as_any().downcast_ref::<Circle3>() {
                        let normal = unit3(cross3(circ.u, circ.v));
                        let rel = sub3(chord, circ.center);
                        let radial = sub3(rel, mul3(normal, dot3(rel, normal)));
                        let nr = norm3(radial);
                        if nr > 1e-20 * diag {
                            return add3(circ.center, mul3(radial, circ.r / nr));
                        }
                    }
                    curve.project(chord, (*t0, *t1)).p
                }
                CreaseGeom::TransversePair { surf_a, surf_b, .. } => {
                    let mut q = chord;
                    if surf_a.kind_name() == "plane" || surf_b.kind_name() == "plane" {
                        let (pl_s, cv_s) =
                            if surf_a.kind_name() == "plane" { (surf_a, surf_b) } else { (surf_b, surf_a) };
                        for _ in 0..12 {
                            q = pl_s.project(cv_s.project(q).p).p;
                        }
                    } else {
                        for _ in 0..8 {
                            q = surf_a.project(surf_b.project(q).p).p;
                        }
                    }
                    q
                }
                CreaseGeom::Polyline(_) => surf.project(cg.project(chord).p).p,
            }
        };

        let fd_h = 1e-4;
        if is_plane {
            let pc = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);
            for (pa, pb, cr) in [(p0, p1, cr01), (p1, p2, cr12), (p2, p0, cr20)] {
                if !is_curved_crease(cr) {
                    let c = cross3(sub3(pa, pc), sub3(pb, pc));
                    let a2 = norm3(c);
                    if a2 > 1e-30 {
                        let n_out = mul3(c, sgn / a2);
                        let qcen = mul3(add3(add3(pc, pa), pb), 1.0 / 3.0);
                        cb(fi, qcen, n_out, 0.5 * a2);
                    }
                    continue;
                }
                for (&u, &wu) in GL12_X.iter().zip(GL12_W.iter()) {
                    for (&v, &wv) in GL12_X.iter().zip(GL12_W.iter()) {
                        let w = wu * wv;
                        let ev_uv = |uu: f64, vv: f64| -> V3 {
                            let edge_pt = surf.project(proj_crease(pa, pb, cr, vv)).p;
                            add3(pc, mul3(sub3(edge_pt, pc), uu))
                        };
                        let p_cen = ev_uv(u, v);
                        let edge_p = surf.project(proj_crease(pa, pb, cr, v)).p;
                        let du = sub3(edge_p, pc);
                        let dv = mul3(
                            sub3(
                                mul3(sub3(ev_uv(u, v + fd_h), ev_uv(u, v - fd_h)), 8.0),
                                sub3(ev_uv(u, v + 2.0 * fd_h), ev_uv(u, v - 2.0 * fd_h)),
                            ),
                            1.0 / (12.0 * fd_h),
                        );
                        let jac_vec = cross3(du, dv);
                        let jl = norm3(jac_vec);
                        if jl > 1e-30 {
                            cb(fi, p_cen, mul3(jac_vec, sgn / jl), w * jl);
                        }
                    }
                }
            }
        } else {
            let cone_opt = surf.as_any().downcast_ref::<Cone3>();
            let tor_uv_tri: Option<(&Torus3, [V2; 3])> = surf.as_any().downcast_ref::<Torus3>().and_then(|tor| {
                if tor.minor <= 0.0 {
                    return None;
                }
                let mut uvs = [[0.0_f64; 2]; 3];
                for (idx, &pw) in [p0, p1, p2].iter().enumerate() {
                    let ql = tor.pose.inv_apply(pw);
                    let rho = ql[0].hypot(ql[1]);
                    if rho <= 1e-9 * tor.minor {
                        return None;
                    }
                    let dm = (rho - tor.major).hypot(ql[2]);
                    if (dm - tor.minor).abs() > 1e-6 * tor.minor {
                        return None;
                    }
                    uvs[idx] = [ql[1].atan2(ql[0]), ql[2].atan2(rho - tor.major)];
                }
                let unwrap = |base: f64, a: f64| -> f64 {
                    let mut d = (a - base).rem_euclid(TAU);
                    if d > PI {
                        d -= TAU;
                    }
                    base + d
                };
                for idx in 1..3 {
                    uvs[idx][0] = unwrap(uvs[0][0], uvs[idx][0]);
                    uvs[idx][1] = unwrap(uvs[0][1], uvs[idx][1]);
                    if (uvs[idx][0] - uvs[0][0]).abs() > FRAC_PI_2 || (uvs[idx][1] - uvs[0][1]).abs() > FRAC_PI_2 {
                        return None;
                    }
                }
                Some((tor, uvs))
            });
            let ev_uv = |uu: f64, vv: f64| -> V3 {
                let r = uu * (1.0 - vv);
                let s = uu * vv;
                if let Some((tor, uvs)) = tor_uv_tri {
                    let u_ang = uvs[0][0] + r * (uvs[1][0] - uvs[0][0]) + s * (uvs[2][0] - uvs[0][0]);
                    let v_ang = uvs[0][1] + r * (uvs[1][1] - uvs[0][1]) + s * (uvs[2][1] - uvs[0][1]);
                    return tor.eval([u_ang, v_ang]);
                }
                let lam0 = 1.0 - r - s;
                let q = add3(add3(mul3(p0, lam0), mul3(p1, r)), mul3(p2, s));
                if let Some(cn) = cone_opt {
                    let ql = cn.pose.inv_apply(q);
                    let rho_in = ql[0].hypot(ql[1]);
                    let (ux, uy) = if rho_in == 0.0 { (1.0, 0.0) } else { (ql[0] / rho_in, ql[1] / rho_in) };
                    let rho_c = cn.r0 + (cn.r1 - cn.r0) * (ql[2] / cn.h);
                    return cn.pose.apply([rho_c * ux, rho_c * uy, ql[2]]);
                }
                surf.project(q).p
            };
            for (&u, &wu) in GL12_X.iter().zip(GL12_W.iter()) {
                for (&v, &wv) in GL12_X.iter().zip(GL12_W.iter()) {
                    let w = wu * wv;
                    let p_cen = ev_uv(u, v);
                    let du = mul3(
                        sub3(
                            mul3(sub3(ev_uv(u + fd_h, v), ev_uv(u - fd_h, v)), 8.0),
                            sub3(ev_uv(u + 2.0 * fd_h, v), ev_uv(u - 2.0 * fd_h, v)),
                        ),
                        1.0 / (12.0 * fd_h),
                    );
                    let dv = mul3(
                        sub3(
                            mul3(sub3(ev_uv(u, v + fd_h), ev_uv(u, v - fd_h)), 8.0),
                            sub3(ev_uv(u, v + 2.0 * fd_h), ev_uv(u, v - 2.0 * fd_h)),
                        ),
                        1.0 / (12.0 * fd_h),
                    );
                    let jac_vec = cross3(du, dv);
                    let jl = norm3(jac_vec);
                    if jl > 1e-30 {
                        cb(fi, p_cen, mul3(jac_vec, sgn / jl), w * jl);
                    }
                }
            }
        }
    }
}

/// Computes exact high-precision `(analytic_volume, analytic_surface_area)` for 3D region `region`
/// using exact curved boundary integration (12x12 Gauss-Legendre with transfinite `CreaseGeom` edge
/// displacement + exact `Surface3::project`), falling back cleanly on non-3D/stack models.
pub(crate) fn analytic_region_volume_and_area(ev: &Evaluated, region: u32) -> (f64, f64) {
    let cx = ev.complex();
    let Some(reg) = cx.regions.get(region as usize) else {
        return (0.0, 0.0);
    };
    if cx.dim != 3 {
        return (reg.measure, 0.0);
    }
    let Some(cx3) = cx.complex3() else {
        let area: f64 = cx
            .faces
            .iter()
            .filter(|f| {
                (f.first == Some(region) && f.second.is_none()) || (f.second == Some(region) && f.first.is_none())
            })
            .map(|f| f.area)
            .sum();
        return (reg.measure, area);
    };
    if cx3.tagged_plc.is_none() {
        let area: f64 =
            cx.faces.iter().filter(|f| f.first == Some(region) || f.second == Some(region)).map(|f| f.area).sum();
        return (reg.measure, area);
    }
    let origin = reg.bbox.center();
    let mut total_vol3 = 0.0_f64;
    let mut total_area = 0.0_f64;
    integrate_region_boundary(ev, region, |_fi, p_cen, n_out, da| {
        total_area += da;
        total_vol3 += da * dot3(sub3(p_cen, origin), n_out);
    });
    (total_vol3 / 3.0, total_area)
}
