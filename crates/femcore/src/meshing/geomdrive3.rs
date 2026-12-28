//! From a 3D `geom` model to a tetrahedral mesh: the adapter between `geom::Evaluated` and the lattice mesher (`mesher3d`), which only knows
//! the trait `Domain3`.
//!
//! * which region a point is in: `Evaluated::classify` (the painter rule over the exact primitives, no tessellation);
//! * where a new vertex on a boundary goes: `Complex::facet_project`, the closest point of the exact face (plane, cylinder wall, sphere,
//!   torus), so refinement lands on the true surface;
//! * the integers: the model's `LabelMap`. Cells carry the domain number of their region (1-based, overlay order), boundary facets (the
//!   outer faces and the faces between regions) the boundary number of the geom face they lie on (1-based, one per face unless pinned).
//!
//! Same axes as the model, nothing converted: x lateral, y the direction of propagation, z the surface normal (ADR 1). Holes and voids give
//! no cells. What geom can evaluate in 3D is a prismatic stack, curved bodies inside a prismatic host, or a polyhedral model; this adapter
//! meshes whatever it evaluates and adds no restriction of its own.

use crate::mesh::cells::CellMesh;
use crate::mesh::SimplexMesh;
use crate::meshing::bvh3::{Aabb3, Bvh3};
use crate::meshing::curve3::curve_boundary_edges;
use crate::meshing::geomdrive::{GeomMeshOpts, MeshedGeom};
use crate::meshing::mesher3d::{mesh_3d, Domain3, PeriodicAxis3, Report3d, Spec3d};
use geom::complex::{EdgeGeom, FaceGeom};
use geom::curve::Curve;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::RegionKind;
use geom::select::EntityKind;

/// Minimum radius of curvature of 3D edge `ei` in `cx`, if curved.
pub(crate) fn edge3_radius(cx: &geom::complex::Complex, ei: usize) -> Option<f64> {
    let e = cx.edges3.get(ei)?;
    match e.geom {
        EdgeGeom::Circle { r, .. } if r > 0.0 && r.is_finite() => Some(r),
        EdgeGeom::Horizontal { edge, .. } => {
            let st = cx.stack.as_ref()?;
            match st.overlay.curves[st.overlay.edges[edge as usize].curve as usize] {
                Curve::Circle { r, .. } if r > 0.0 && r.is_finite() => Some(r),
                Curve::Ellipse { a, b, .. }
                    if a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite() =>
                {
                    let lo = a.min(b);
                    let hi = a.max(b);
                    Some((lo * lo) / hi)
                }
                _ => None,
            }
        }
        _ => None,
    }
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// Projects `start` onto the intersection crease `S_1 ∩ S_2` of two smooth surfaces in the plane
/// orthogonal to `∇F_1 × ∇F_2` passing through `anchor`, using coupled 2-surface Newton iteration
/// with damped backtracking line search and a nearly-tangent guard (`F0.4`).
///
/// Each surface oracle `surf_i(q)` returns `(closest_point, unit_normal)` at `q`. Returns `None`
/// when surfaces are nearly tangent (`||n_1 × n_2|| < 1e-3`) or Newton fails to converge tightly.
pub fn project_crease_newton<F1, F2>(
    anchor: [f64; 3],
    start: [f64; 3],
    scale: f64,
    surf1: F1,
    surf2: F2,
) -> Option<[f64; 3]>
where
    F1: Fn([f64; 3]) -> ([f64; 3], [f64; 3]),
    F2: Fn([f64; 3]) -> ([f64; 3], [f64; 3]),
{
    let scale = scale.abs().max(1e-30);
    let mut q = start;
    let max_step = 0.5 * scale;
    let conv_tol = 1e-13 * scale;

    for _iter in 0..16 {
        let (p1, n1_raw) = surf1(q);
        let (p2, n2_raw) = surf2(q);
        let l1 = norm3(n1_raw);
        let l2 = norm3(n2_raw);
        if !(l1 > 1e-12 && l2 > 1e-12 && l1.is_finite() && l2.is_finite()) {
            return None;
        }
        let n1 = [n1_raw[0] / l1, n1_raw[1] / l1, n1_raw[2] / l1];
        let n2 = [n2_raw[0] / l2, n2_raw[1] / l2, n2_raw[2] / l2];

        let t_raw = cross3(n1, n2);
        let sin_theta = norm3(t_raw);
        // Nearly-tangent guard: abort cleanly when dihedral angle is below ~0.057 deg.
        if !(sin_theta >= 1e-3 && sin_theta.is_finite()) {
            return None;
        }
        let t_hat = [
            t_raw[0] / sin_theta,
            t_raw[1] / sin_theta,
            t_raw[2] / sin_theta,
        ];

        let f1 = dot3(sub3(q, p1), n1);
        let f2 = dot3(sub3(q, p2), n2);
        let rt = dot3(sub3(q, anchor), t_hat);
        let surf_res = f1.hypot(f2);
        let full_res = (f1 * f1 + f2 * f2 + rt * rt).sqrt();
        if surf_res <= conv_tol && rt.abs() <= conv_tol {
            return q.iter().all(|x| x.is_finite()).then_some(q);
        }

        // Exact solution of:
        //   n1 · dq = -f1
        //   n2 · dq = -f2
        //   t_hat · dq = -rt
        // in the basis {n1, n2, t_hat} where det(Gram(n1, n2)) = 1 - (n1·n2)^2 = sin^2(theta).
        let c = dot3(n1, n2);
        let inv_s2 = 1.0 / (sin_theta * sin_theta);
        let alpha = (-f1 + c * f2) * inv_s2;
        let beta = (-f2 + c * f1) * inv_s2;
        let gamma = -rt;
        let mut dq = [
            alpha * n1[0] + beta * n2[0] + gamma * t_hat[0],
            alpha * n1[1] + beta * n2[1] + gamma * t_hat[1],
            alpha * n1[2] + beta * n2[2] + gamma * t_hat[2],
        ];
        if !dq.iter().all(|x| x.is_finite()) {
            return None;
        }
        let step_len = norm3(dq);
        if step_len > max_step {
            let s = max_step / step_len;
            dq = [dq[0] * s, dq[1] * s, dq[2] * s];
        }

        // Damped backtracking line search decreasing combined surface + plane residual.
        let mut accepted = None;
        let mut damp = 1.0;
        for _ls in 0..8 {
            let cand = [
                q[0] + damp * dq[0],
                q[1] + damp * dq[1],
                q[2] + damp * dq[2],
            ];
            if cand.iter().all(|x| x.is_finite()) {
                let (cp1, cn1_raw) = surf1(cand);
                let (cp2, cn2_raw) = surf2(cand);
                let cl1 = norm3(cn1_raw);
                let cl2 = norm3(cn2_raw);
                if cl1 > 1e-12 && cl2 > 1e-12 {
                    let cn1 = [cn1_raw[0] / cl1, cn1_raw[1] / cl1, cn1_raw[2] / cl1];
                    let cn2 = [cn2_raw[0] / cl2, cn2_raw[1] / cl2, cn2_raw[2] / cl2];
                    let ct_raw = cross3(cn1, cn2);
                    let cs = norm3(ct_raw);
                    if cs >= 1e-3 {
                        let ct_hat = [ct_raw[0] / cs, ct_raw[1] / cs, ct_raw[2] / cs];
                        let cf1 = dot3(sub3(cand, cp1), cn1);
                        let cf2 = dot3(sub3(cand, cp2), cn2);
                        let crt = dot3(sub3(cand, anchor), ct_hat);
                        let c_full = (cf1 * cf1 + cf2 * cf2 + crt * crt).sqrt();
                        if c_full < full_res
                            || (cf1.hypot(cf2) <= conv_tol && crt.abs() <= conv_tol)
                        {
                            accepted = Some(cand);
                            break;
                        }
                    }
                }
            }
            damp *= 0.5;
        }
        let Some(next_q) = accepted else {
            break;
        };
        let moved = norm3(sub3(next_q, q));
        q = next_q;
        if moved <= conv_tol {
            break;
        }
    }

    if !q.iter().all(|x| x.is_finite()) {
        return None;
    }
    let (p1, n1_raw) = surf1(q);
    let (p2, n2_raw) = surf2(q);
    let l1 = norm3(n1_raw);
    let l2 = norm3(n2_raw);
    if l1 <= 1e-12 || l2 <= 1e-12 {
        return None;
    }
    let n1 = [n1_raw[0] / l1, n1_raw[1] / l1, n1_raw[2] / l1];
    let n2 = [n2_raw[0] / l2, n2_raw[1] / l2, n2_raw[2] / l2];
    if norm3(cross3(n1, n2)) < 1e-3 {
        return None;
    }
    let d1 = norm3(sub3(q, p1));
    let d2 = norm3(sub3(q, p2));
    (d1.hypot(d2) <= 1e-10 * scale).then_some(q)
}

/// Evaluates `(closest_point, unit_normal)` on face `fi` of `cx` at `q` using `facet_project`.
fn complex_face_project_and_normal(
    cx: &geom::complex::Complex,
    fi: u32,
    q: [f64; 3],
    probe_eps: f64,
) -> ([f64; 3], [f64; 3]) {
    let hit = cx.facet_project(fi, q);
    let diff = sub3(q, hit);
    let d = norm3(diff);
    if d > 1e-9 * probe_eps {
        return (hit, [diff[0] / d, diff[1] / d, diff[2] / d]);
    }
    let eps = probe_eps.max(1e-12);
    let mut best_n = [0.0f64; 3];
    let mut best_len = 0.0f64;
    for axis in 0..3 {
        let mut qp = hit;
        qp[axis] += eps;
        let hp = cx.facet_project(fi, qp);
        let r = sub3(qp, hp);
        let rl = norm3(r);
        if rl > best_len {
            best_len = rl;
            best_n = [r[0] / rl, r[1] / rl, r[2] / rl];
        }
    }
    if best_len > 0.0 {
        (hit, best_n)
    } else {
        let n = cx
            .facet_normals(fi)
            .into_iter()
            .next()
            .unwrap_or([0.0, 0.0, 1.0]);
        (hit, n)
    }
}

/// Coupled 2-surface Newton projection onto the intersection crease of two faces `(fi_a, fi_b)`
/// of a `geom::complex::Complex` (`F0.4`), shared by `GeomDomain3` and `adapt3d::GeomOracle3`.
pub fn project_crease_from_complex(
    cx: &geom::complex::Complex,
    fi_a: u32,
    fi_b: u32,
    anchor: [f64; 3],
    scale: f64,
) -> Option<[f64; 3]> {
    let probe_eps = (1e-6 * scale).max(1e-12);
    project_crease_newton(
        anchor,
        anchor,
        scale,
        |q| complex_face_project_and_normal(cx, fi_a, q, probe_eps),
        |q| complex_face_project_and_normal(cx, fi_b, q, probe_eps),
    )
}

/// Maps a 1-based solver boundary label to its primary 0-based `geom::surface3::FaceId` (`F2.3`).
///
/// For unpinned faces this is a 1-to-1 bijection. For pinned groups sharing one label across
/// multiple face fragments, returns the lowest deterministic `FaceId` (use [`face_ids_for_label`]
/// to inspect all member faces).
pub fn face_id_for_label(labels: &LabelMap, label: i32) -> Option<geom::surface3::FaceId> {
    labels
        .edges_of_label(label)
        .into_iter()
        .min()
        .map(geom::surface3::FaceId)
}

/// Returns all 0-based `geom::surface3::FaceId`s belonging to a 1-based solver boundary label (`F2.3`),
/// sorted ascending and deduplicated.
pub fn face_ids_for_label(labels: &LabelMap, label: i32) -> Vec<geom::surface3::FaceId> {
    let mut ids = labels.edges_of_label(label);
    ids.sort_unstable();
    ids.dedup();
    ids.into_iter().map(geom::surface3::FaceId).collect()
}

/// Resolves the [`geom::surface3::CreaseId`] in `Complex3` that contains mesh edge `(pa, pb)` within
/// tolerance `tol` (`F2.3`), querying `c3.crease_bvh` and exact `CreaseGeom::project` on endpoints
/// and chord midpoint.
pub fn crease_of_edge(
    c3: &geom::complex::Complex3,
    pa: [f64; 3],
    pb: [f64; 3],
    tol: f64,
) -> Option<geom::surface3::CreaseId> {
    if c3.creases.is_empty() {
        return None;
    }
    let mid = [
        0.5 * (pa[0] + pb[0]),
        0.5 * (pa[1] + pb[1]),
        0.5 * (pa[2] + pb[2]),
    ];
    let elen = norm3(sub3(pb, pa));
    let pad = tol.max(0.25 * elen).max(1e-12);
    let mut cands: Vec<u32> = Vec::new();
    if !c3.crease_bvh.is_empty() {
        c3.crease_bvh.query_point(mid, pad, |ci| cands.push(ci));
        cands.sort_unstable();
        cands.dedup();
    } else {
        cands.extend(0..c3.creases.len() as u32);
    }
    let mut best: Option<(f64, u32)> = None;
    for ci in cands {
        let Some(cr) = c3.crease(ci) else { continue };
        let ha = cr.project(pa);
        let hb = cr.project(pb);
        let hm = cr.project(mid);
        let d_end = ha.dist.max(hb.dist);
        if d_end <= tol && hm.dist <= pad {
            let score = d_end.max(0.5 * hm.dist);
            if best.is_none_or(|(bs, bi)| score < bs || (score == bs && ci < bi)) {
                best = Some((score, ci));
            }
        }
    }
    best.map(|(_, ci)| geom::surface3::CreaseId(ci))
}

/// A `geom` model as the geometry of the lattice mesher.
pub struct GeomDomain3<'a> {
    ev: &'a Evaluated,
    labels: &'a LabelMap,
    /// element size per region (the global size, lowered by `Size` rules on regions and by the layers of an absorbing piece)
    region_h: Vec<f64>,
    meshable: Vec<bool>,
    /// per face: the regions on its two sides, its box
    sides: Vec<(Option<u32>, Option<u32>)>,
    boxes: Vec<geom::math::Aabb>,
    face_label: Vec<i32>,
    /// per face: its unit normal when the face is planar (`None`: curved), so a mesh facet only takes the label of a plane it lies in
    face_plane_n: Vec<Option<[f64; 3]>>,
    /// per face: the element size next to it that a `Size` rule or the chord limit asks for (infinite: none), ADR 83
    face_h: Vec<f64>,
    /// per 3D edge (`Complex::edges3`): target element size from `EntityKind::Edges` `Size` rules (`F0.5`)
    edge3_h: Vec<f64>,
    /// per 3D vertex (`Evaluated::vertices`): target element size from `EntityKind::Vertices` `Size` rules (`F0.5`)
    vert_h: Vec<f64>,
    /// flat 3D BVH over all CAD faces (`F0.2`)
    face_bvh: Bvh3,
    /// flat 3D BVH over all `Complex::edges3` (`F0.2`)
    edge3_bvh: Bvh3,
    /// spatial indices over active sized faces/edges/vertices padded by their graded influence radius (`F0.2`, `F0.5`)
    size_face_bvh: Bvh3,
    sized_faces: Vec<(usize, f64)>,
    size_edge_bvh: Bvh3,
    sized_edges: Vec<(usize, f64)>,
    size_vert_bvh: Bvh3,
    sized_verts: Vec<([f64; 3], f64)>,
    /// box-scoped size rules (`lo`, `hi`, optional allowed region IDs, target `h`)
    box_rules: Vec<crate::meshing::cdt3d::BoxSizeRule3>,
    /// axis-aligned periodic face pairs whose planes are aligned and enforced parent->child by the lattice mesher
    periodic_axes: Vec<PeriodicAxis3>,
}

impl<'a> GeomDomain3<'a> {
    pub fn new(ev: &'a Evaluated, labels: &'a LabelMap, h: f64) -> Result<Self, String> {
        Self::new_with(ev, labels, h, &Sizes3::default())
    }

    /// Like `new`, with the extra requests of `sizes`: a finer element size per region (the wavelength of a study, ADR 50) and regions that
    /// are left out of the mesh (the absorbing pieces when the layers are built structured, ADR 52).
    pub fn new_with(
        ev: &'a Evaluated,
        labels: &'a LabelMap,
        h: f64,
        sizes: &Sizes3,
    ) -> Result<Self, String> {
        if ev.list.dim != 3 {
            return Err("the 3D mesher needs a 3D model".into());
        }
        let nr = ev.regions().len();
        let mut region_h = vec![h; nr];
        for p in ev.pml_regions() {
            if !sizes.skip.get(p.region as usize).copied().unwrap_or(false) {
                region_h[p.region as usize] =
                    region_h[p.region as usize].min(p.thickness / p.layers);
            }
        }
        let cx = ev.complex();
        // Honor 3D `Size` rules across Regions, Faces, Edges, and Vertices (`F0.5`, ADR 83).
        let mut face_h = vec![f64::INFINITY; cx.facet_count()];
        let mut edge3_h = vec![f64::INFINITY; cx.edges3.len()];
        let mut vert_h = vec![f64::INFINITY; ev.vertices().len()];
        let mut box_rules: Vec<crate::meshing::cdt3d::BoxSizeRule3> = Vec::new();
        for rule in ev.size_rules() {
            if let Some([b_lo, b_hi]) = rule.region_box {
                if let Some(rh) = rule.h {
                    let lo = [
                        b_lo[0].min(b_hi[0]),
                        b_lo[1].min(b_hi[1]),
                        b_lo[2].min(b_hi[2]),
                    ];
                    let hi = [
                        b_lo[0].max(b_hi[0]),
                        b_lo[1].max(b_hi[1]),
                        b_lo[2].max(b_hi[2]),
                    ];
                    let rf = (rule.entities.kind == EntityKind::Regions)
                        .then(|| rule.entities.ids.clone());
                    box_rules.push((lo, hi, rf, rh));
                }
                continue;
            }
            match rule.entities.kind {
                EntityKind::Regions => {
                    if let Some(rh) = rule.h {
                        for &r in &rule.entities.ids {
                            if let Some(slot) = region_h.get_mut(r as usize) {
                                *slot = slot.min(rh);
                            }
                        }
                    }
                }
                EntityKind::Faces => {
                    for &i in &rule.entities.ids {
                        let i = i as usize;
                        if i >= face_h.len() {
                            continue;
                        }
                        if let Some(rh) = rule.h {
                            face_h[i] = face_h[i].min(rh);
                        }
                        if let (Some(md), Some(r)) = (rule.max_dev, cx.facet_radius(i as u32)) {
                            face_h[i] = face_h[i].min(chord_size(r, md));
                        }
                        if let Some(md) = rule.max_dev {
                            for (ei, e3) in cx.edges3.iter().enumerate() {
                                if e3.faces.contains(&(i as u32)) {
                                    if let Some(r) = edge3_radius(cx, ei) {
                                        face_h[i] = face_h[i].min(chord_size(r, md));
                                    }
                                }
                            }
                        }
                    }
                }
                EntityKind::Edges => {
                    for &i in &rule.entities.ids {
                        let i = i as usize;
                        if i >= edge3_h.len() {
                            continue;
                        }
                        if let Some(rh) = rule.h {
                            edge3_h[i] = edge3_h[i].min(rh);
                        }
                        if let (Some(md), Some(r)) = (rule.max_dev, edge3_radius(cx, i)) {
                            let hc = chord_size(r, md);
                            edge3_h[i] = edge3_h[i].min(hc);
                            for &fi in &cx.edges3[i].faces {
                                if let Some(fh) = face_h.get_mut(fi as usize) {
                                    *fh = fh.min(hc);
                                }
                            }
                        }
                    }
                }
                EntityKind::Vertices => {
                    if let Some(rh) = rule.h {
                        for &i in &rule.entities.ids {
                            if let Some(slot) = vert_h.get_mut(i as usize) {
                                *slot = slot.min(rh);
                            }
                        }
                    }
                }
            }
        }
        // the wave sizes of a study ask for finer elements only; a region that is not meshed needs none
        for (r, &want) in sizes.region_h.iter().enumerate().take(nr) {
            if want.is_finite() && want > 0.0 {
                region_h[r] = region_h[r].min(want);
            }
        }
        let skipped = |r: usize| sizes.skip.get(r).copied().unwrap_or(false);
        let meshable: Vec<bool> = (0..nr)
            .map(|r| {
                !skipped(r)
                    && !matches!(labels.domains[r].kind, RegionKind::Hole | RegionKind::Void)
            })
            .collect();
        let nf = cx.facet_count();
        // a face between a meshed region and a skipped one is a boundary of the mesh like a face to the void
        let eff = |s: Option<u32>| s.filter(|&r| meshable[r as usize]);
        let sides = (0..nf as u32)
            .map(|i| {
                let (a, b) = cx.facet_sides(i);
                if sizes.skip.iter().any(|&s| s) {
                    (eff(a), eff(b))
                } else {
                    (a, b)
                }
            })
            .collect();
        let boxes: Vec<geom::math::Aabb> = (0..nf as u32).map(|i| cx.facet_bbox(i)).collect();
        let face_bvh = Bvh3::build(boxes.iter().map(Aabb3::from_geom).collect());
        let edge3_bvh = Bvh3::build(
            cx.edges3
                .iter()
                .map(|e| Aabb3::from_geom(&e.bbox))
                .collect(),
        );
        let face_label = (0..nf as u32)
            .map(|i| {
                labels
                    .label_of_edge(i)
                    .ok_or_else(|| format!("face '{}' has no boundary label", cx.facet_name(i)))
            })
            .collect::<Result<Vec<i32>, String>>()?;
        let face_plane_n = (0..nf as u32)
            .map(|i| {
                if cx.facet_kind(i) != "plane" {
                    return None;
                }
                let ns = cx.facet_normals(i);
                let n0 = *ns.first()?;
                let l0 = norm3(n0);
                if !(l0 > 0.0 && l0.is_finite()) {
                    return None;
                }
                let u = [n0[0] / l0, n0[1] / l0, n0[2] / l0];
                // a face whose sampled normals disagree is not flat: no orientation filter for it
                ns.iter()
                    .all(|n| {
                        let l = norm3(*n);
                        l > 0.0 && (dot3(*n, u) / l).abs() >= 1.0 - 1e-9
                    })
                    .then_some(u)
            })
            .collect();
        let mut periodic_axes: Vec<PeriodicAxis3> = Vec::new();
        for pp in ev.periodic_pairs() {
            if let Some(pa) = Self::extract_periodic_axis(pp, &boxes) {
                if !periodic_axes.iter().any(|x| x.axis == pa.axis) {
                    periodic_axes.push(pa);
                }
            }
        }
        periodic_axes.sort_by_key(|p| p.axis);
        let mut dom = GeomDomain3 {
            ev,
            labels,
            region_h,
            meshable,
            sides,
            boxes,
            face_label,
            face_plane_n,
            face_h,
            edge3_h,
            vert_h,
            face_bvh,
            edge3_bvh,
            size_face_bvh: Bvh3::default(),
            sized_faces: Vec::new(),
            size_edge_bvh: Bvh3::default(),
            sized_edges: Vec::new(),
            size_vert_bvh: Bvh3::default(),
            sized_verts: Vec::new(),
            box_rules,
            periodic_axes,
        };
        dom.rebuild_size_bvhs();
        Ok(dom)
    }

    fn rebuild_size_bvhs(&mut self) {
        let h_glob = self.coarsest_meshed_size();
        let cx = self.ev.complex();

        self.sized_faces.clear();
        let mut f_boxes = Vec::new();
        for (i, &hf) in self.face_h.iter().enumerate() {
            if hf.is_finite() && hf < h_glob {
                let cap = (h_glob - hf) / 0.3;
                self.sized_faces.push((i, hf));
                f_boxes.push(Aabb3::from_geom(&self.boxes[i]).pad(cap));
            }
        }
        self.size_face_bvh = Bvh3::build(f_boxes);

        self.sized_edges.clear();
        let mut e_boxes = Vec::new();
        for (i, &he) in self.edge3_h.iter().enumerate() {
            if he.is_finite() && he < h_glob {
                let cap = (h_glob - he) / 0.3;
                self.sized_edges.push((i, he));
                e_boxes.push(Aabb3::from_geom(&cx.edges3[i].bbox).pad(cap));
            }
        }
        self.size_edge_bvh = Bvh3::build(e_boxes);

        self.sized_verts.clear();
        let mut v_boxes = Vec::new();
        for (i, &hv) in self.vert_h.iter().enumerate() {
            if hv.is_finite() && hv < h_glob {
                let p = self.ev.vertices()[i].p;
                let cap = (h_glob - hv) / 0.3;
                self.sized_verts.push((p, hv));
                v_boxes.push(Aabb3::from_point(p).pad(cap));
            }
        }
        self.size_vert_bvh = Bvh3::build(v_boxes);
    }

    fn extract_periodic_axis(
        pp: &geom::sim::PeriodicPair,
        boxes: &[geom::math::Aabb],
    ) -> Option<PeriodicAxis3> {
        if pp.a.kind != EntityKind::Faces
            || pp.b.kind != EntityKind::Faces
            || pp.a.ids.is_empty()
            || pp.b.ids.is_empty()
        {
            return None;
        }
        let t = pp.translation;
        let t_len = (t[0] * t[0] + t[1] * t[1] + t[2] * t[2]).sqrt();
        if !(t_len > 0.0 && t_len.is_finite()) {
            return None;
        }
        let axis = (0..3).find(|&k| (0..3).all(|m| m == k || t[m].abs() <= 1e-9 * t_len))?;
        let union_box = |ids: &[u32]| -> geom::math::Aabb {
            ids.iter().fold(geom::math::Aabb::EMPTY, |acc, &id| {
                acc.union(&boxes[id as usize])
            })
        };
        let (ba, bb) = (union_box(&pp.a.ids), union_box(&pp.b.ids));
        if (ba.hi[axis] - ba.lo[axis]).abs() > 1e-6 * t_len
            || (bb.hi[axis] - bb.lo[axis]).abs() > 1e-6 * t_len
        {
            return None;
        }
        let ca = 0.5 * (ba.lo[axis] + ba.hi[axis]);
        let cb = 0.5 * (bb.lo[axis] + bb.hi[axis]);
        let (lo, hi) = (ca.min(cb), ca.max(cb));
        if ((hi - lo) - t_len).abs() <= 1e-6 * t_len {
            Some(PeriodicAxis3 { axis, lo, hi })
        } else {
            None
        }
    }

    /// Adds the chord limit `max_dev` (metres) of the request to every curved face: the element size at which a chord stays within it
    /// (ADR 83). `None`: no limit, so a mesh without face rules is the mesh it always was.
    pub fn with_max_dev(self, max_dev: Option<f64>) -> Self {
        self.with_max_dev_and_curved_ho(max_dev, false)
    }

    /// Adds the chord limit `max_dev` (if `Some`) and, when `curved_45deg` is true (`curved && geom_order >= 3`),
    /// caps curved face and edge sizes at `2 * R * sin(pi / 8)` (>= 1 curved cell per 45° of arc).
    pub fn with_max_dev_and_curved_ho(mut self, max_dev: Option<f64>, curved_45deg: bool) -> Self {
        if max_dev.is_none() && !curved_45deg {
            return self;
        }
        let cx = self.ev.complex();
        let mut changed = false;
        for i in 0..self.face_h.len() {
            if let Some(r) = cx.facet_radius(i as u32) {
                let mut hc = f64::INFINITY;
                if let Some(md) = max_dev {
                    hc = hc.min(chord_size(r, md));
                }
                if curved_45deg {
                    hc = hc.min(crate::meshing::geomdrive::curved_ho_chord_cap(r));
                }
                if hc.is_finite() {
                    self.face_h[i] = self.face_h[i].min(hc);
                    changed = true;
                }
            }
        }
        for i in 0..self.edge3_h.len() {
            if let Some(r) = edge3_radius(cx, i) {
                let mut hc = f64::INFINITY;
                if let Some(md) = max_dev {
                    hc = hc.min(chord_size(r, md));
                }
                if curved_45deg {
                    hc = hc.min(crate::meshing::geomdrive::curved_ho_chord_cap(r));
                }
                if hc.is_finite() {
                    self.edge3_h[i] = self.edge3_h[i].min(hc);
                    for &fi in &cx.edges3[i].faces {
                        if let Some(fh) = self.face_h.get_mut(fi as usize) {
                            *fh = fh.min(hc);
                        }
                    }
                    changed = true;
                }
            }
        }
        if changed {
            self.rebuild_size_bvhs();
        }
        self
    }

    /// A face with a size request that a non-axis-aligned periodic face is within reach of: refused when not handled by axis-aligned
    /// parent->child periodic conformance.
    pub fn check_periodic_faces(&self) -> Result<(), String> {
        if !self.face_h.iter().any(|h| h.is_finite()) {
            return Ok(());
        }
        let h_glob = self.coarsest_meshed_size();
        let gap = |a: &geom::math::Aabb, b: &geom::math::Aabb| {
            (0..3)
                .map(|k| (a.lo[k] - b.hi[k]).max(b.lo[k] - a.hi[k]).max(0.0))
                .fold(0.0, f64::max)
        };
        for pp in self.ev.periodic_pairs() {
            if Self::extract_periodic_axis(pp, &self.boxes).is_some_and(|pa| {
                self.periodic_axes.iter().any(|x| {
                    x.axis == pa.axis
                        && (x.lo - pa.lo).abs() <= 1e-6 * (pa.hi - pa.lo)
                        && (x.hi - pa.hi).abs() <= 1e-6 * (pa.hi - pa.lo)
                })
            }) {
                continue;
            }
            for &pf in pp.a.ids.iter().chain(pp.b.ids.iter()) {
                for (i, &hf) in self.face_h.iter().enumerate() {
                    if hf.is_finite()
                        && gap(&self.boxes[pf as usize], &self.boxes[i])
                            < (h_glob - hf).max(0.0) / 0.3 + 1e-12
                    {
                        return Err(format!(
                            "the size requested at face '{}' reaches the periodic face '{}': the two faces of a periodic pair would be meshed differently. Keep faces with a size away from periodic faces (a distance of {:.3e} m) or use a uniform size",
                            self.ev.complex().facet_name(i as u32),
                            self.ev.complex().facet_name(pf),
                            (h_glob - hf).max(0.0) / 0.3
                        ));
                    }
                }
            }
        }
        Ok(())
    }

    /// The element size of each geom region (global size lowered by `Size` rules, absorbing layers and requested sizes).
    pub fn region_sizes(&self) -> &[f64] {
        &self.region_h
    }

    /// Whether a region contributes cells.
    pub fn is_meshed(&self, r: u32) -> bool {
        self.meshable[r as usize]
    }

    /// The largest element size any meshed region asks for.
    pub fn coarsest_meshed_size(&self) -> f64 {
        (0..self.region_h.len())
            .filter(|&r| self.meshable[r])
            .map(|r| self.region_h[r])
            .fold(0.0, f64::max)
    }

    /// Distance from `p` to face `i`, with a cheap lower bound from its box.
    fn face_distance(&self, i: usize, p: [f64; 3], cap: f64) -> f64 {
        let b = &self.boxes[i];
        let d = (0..3)
            .map(|k| (b.lo[k] - p[k]).max(p[k] - b.hi[k]).max(0.0).powi(2))
            .sum::<f64>()
            .sqrt();
        if d > cap {
            return d;
        }
        let q = self.ev.complex().facet_project(i as u32, p);
        ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt()
    }

    fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
        ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
    }

    /// Label of the face nearest to `p` among the faces between `a` and `b` (`sides_only`) or all faces, whose plane (when `unit_n`
    /// is given) is parallel to `unit_n` and contains `p` within `1e-3 * cap`, and which lies within `cap` of `p`.
    fn nearest_face_label(
        &self,
        p: [f64; 3],
        a: Option<u32>,
        b: Option<u32>,
        sides_only: bool,
        unit_n: Option<[f64; 3]>,
        cap: f64,
    ) -> Option<i32> {
        let plane_tol = 1e-3 * cap;
        self.face_bvh
            .nearest_point(p, cap, |id, cur_cap| {
                let i = id as usize;
                let s = self.sides[i];
                if sides_only && !(s == (a, b) || s == (b, a)) {
                    return None;
                }
                if let (Some(nt), Some(nf)) = (unit_n, self.face_plane_n[i]) {
                    if dot3(nt, nf).abs() < 1.0 - 1e-6 {
                        return None;
                    }
                    let bx = &self.boxes[i];
                    let box_d2 = (0..3)
                        .map(|k| (bx.lo[k] - p[k]).max(p[k] - bx.hi[k]).max(0.0).powi(2))
                        .sum::<f64>();
                    if cur_cap.is_finite() && box_d2 > cur_cap * cur_cap {
                        return None;
                    }
                    let q = self.ev.complex().facet_project(i as u32, p);
                    if dot3(sub3(p, q), nf).abs() > plane_tol {
                        return None;
                    }
                    let d = Self::dist3(p, q);
                    return (d <= cur_cap).then_some((d, self.face_label[i]));
                }
                let d = self.face_distance(i, p, cur_cap);
                (d <= cur_cap).then_some((d, self.face_label[i]))
            })
            .map(|(_, _, lab)| lab)
    }

    /// Projects an edge lying along a curved B-Rep crease (circular/elliptic `Edge3` or smooth curved
    /// face-intersection curve `S_i ∩ S_j`, including curved-face/cap rims and curved/periodic seams).
    /// Returns `None` for non-crease edges, straight creases, and unprojectable sharp corners.
    fn curved_crease_projection(
        &self,
        mid: [f64; 3],
        pa: [f64; 3],
        pb: [f64; 3],
    ) -> Option<[f64; 3]> {
        let len = Self::dist3(pa, pb);
        if len <= 0.0 {
            return None;
        }
        let tol = 1e-6 * len;
        let cx = self.ev.complex();
        let edge_box = Aabb3::from_point(pa).union(&Aabb3::from_point(pb)).pad(tol);

        // 1. Exact curved 3D crease edges in `cx.edges3` via `edge3_bvh` (`F0.2`)
        let mut edge_cands = Vec::new();
        self.edge3_bvh.query_aabb(&edge_box, &mut edge_cands);
        for ei_u32 in edge_cands {
            let ei = ei_u32 as usize;
            let e = &cx.edges3[ei];
            let is_curved_edge3 = match e.geom {
                EdgeGeom::Circle { .. } => true,
                EdgeGeom::Horizontal { edge, .. } => cx.stack.as_ref().is_some_and(|st| {
                    matches!(
                        st.overlay.curves[st.overlay.edges[edge as usize].curve as usize],
                        Curve::Circle { .. } | Curve::Ellipse { .. }
                    )
                }),
                EdgeGeom::Vertical { .. } | EdgeGeom::Segment { .. } => false,
            };
            let qa = cx.edge3_closest(ei_u32, pa).0;
            let qb = cx.edge3_closest(ei_u32, pb).0;
            if Self::dist3(qa, pa) <= tol && Self::dist3(qb, pb) <= tol {
                if is_curved_edge3 {
                    let qm = cx.edge3_closest(ei_u32, mid).0;
                    if qm.iter().all(|x| x.is_finite()) && Self::dist3(qm, mid) < 0.25 * len {
                        return Some(qm);
                    }
                } else {
                    return None;
                }
            }
        }

        // 2. Smooth multi-face curved crease via coupled 2-surface Newton (`F0.4`) + `face_bvh` (`F0.2`)
        let mut face_cands = Vec::new();
        self.face_bvh.query_aabb(&edge_box, &mut face_cands);
        let mut incident: Vec<usize> = Vec::new();
        for fi_u32 in face_cands {
            let i = fi_u32 as usize;
            if self.face_distance(i, pa, tol) <= tol && self.face_distance(i, pb, tol) <= tol {
                incident.push(i);
            }
        }
        if incident.len() < 2 {
            return None;
        }
        let is_curved = |fi: usize| {
            matches!(
                cx.faces[fi].geom,
                FaceGeom::Quadric(_) | FaceGeom::Lateral { .. }
            ) && cx.facet_kind(fi as u32) != "plane"
        };
        if !incident.iter().any(|&fi| is_curved(fi)) {
            return None;
        }
        // Choose the most transverse incident pair that includes at least one curved face.
        let probe_eps = (1e-6 * len).max(1e-12);
        let normals: Vec<[f64; 3]> = incident
            .iter()
            .map(|&fi| complex_face_project_and_normal(cx, fi as u32, mid, probe_eps).1)
            .collect();
        let mut best_pair: Option<(f64, usize, usize)> = None;
        for ia in 0..incident.len() {
            for ib in (ia + 1)..incident.len() {
                if !is_curved(incident[ia]) && !is_curved(incident[ib]) {
                    continue;
                }
                let s = norm3(cross3(normals[ia], normals[ib]));
                if s >= 1e-3 && best_pair.is_none_or(|(bs, _, _)| s > bs) {
                    best_pair = Some((s, incident[ia], incident[ib]));
                }
            }
        }
        let (_, fa, fb) = best_pair?;
        let q = project_crease_from_complex(cx, fa as u32, fb as u32, mid, len)?;
        if q.iter().all(|x| x.is_finite())
            && Self::dist3(q, mid) < 0.25 * len
            && incident
                .iter()
                .all(|&fi| self.face_distance(fi, q, tol) <= tol)
        {
            Some(q)
        } else {
            None
        }
    }
}

impl Domain3 for GeomDomain3<'_> {
    fn region_at(&self, p: [f64; 3]) -> Option<u32> {
        self.ev.classify(p).filter(|&r| self.meshable[r as usize])
    }
    fn n_regions(&self) -> usize {
        self.meshable.len()
    }
    fn region_box(&self, r: u32) -> ([f64; 3], [f64; 3]) {
        if !self.meshable[r as usize] {
            return ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        }
        let b = self.ev.regions()[r as usize].bbox;
        (b.lo, b.hi)
    }
    fn region_size(&self, r: u32) -> Option<f64> {
        Some(self.region_h[r as usize])
    }
    fn region_label(&self, r: u32) -> i32 {
        self.labels.domains[r as usize].id
    }
    fn boundary_label(&self, p: [f64; 3], a: Option<u32>, b: Option<u32>) -> i32 {
        // Among the faces between exactly these two regions, the nearest; else the nearest of all (`Bvh3`, `F0.2`).
        for sides_only in [true, false] {
            if let Some(lab) = self.nearest_face_label(p, a, b, sides_only, None, f64::INFINITY) {
                return lab;
            }
        }
        1
    }
    fn boundary_label_tri(&self, tri: [[f64; 3]; 3], a: Option<u32>, b: Option<u32>) -> i32 {
        // The centroid alone can be as close to a wall the facet crosses at right angles as to the face it lies on (a floor facet at
        // the foot of a wall, a tie broken by the BVH order, C5). A planar face is a candidate only when the facet lies in a parallel
        // plane within one facet diameter; a facet that is not flat on any face (a chamfer of the lattice at a crease) keeps the nearest.
        let cen = [
            (tri[0][0] + tri[1][0] + tri[2][0]) / 3.0,
            (tri[0][1] + tri[1][1] + tri[2][1]) / 3.0,
            (tri[0][2] + tri[1][2] + tri[2][2]) / 3.0,
        ];
        let n = cross3(sub3(tri[1], tri[0]), sub3(tri[2], tri[0]));
        let len = norm3(n);
        let diam = Self::dist3(tri[0], tri[1])
            .max(Self::dist3(tri[1], tri[2]))
            .max(Self::dist3(tri[2], tri[0]));
        if len > 0.0 && len.is_finite() && diam > 0.0 {
            let unit = [n[0] / len, n[1] / len, n[2] / len];
            for sides_only in [true, false] {
                if let Some(lab) = self.nearest_face_label(cen, a, b, sides_only, Some(unit), diam)
                {
                    return lab;
                }
            }
        }
        self.boundary_label(cen, a, b)
    }
    fn project_edge(&self, mid: [f64; 3], pa: [f64; 3], pb: [f64; 3]) -> Option<[f64; 3]> {
        if let Some(q) = self.curved_crease_projection(mid, pa, pb) {
            return Some(q);
        }
        let len = Self::dist3(pa, pb);
        let tol = 1e-6 * len;
        let cx = self.ev.complex();
        let query = Aabb3::from_point(pa).union(&Aabb3::from_point(pb)).pad(tol);
        let mut cands = Vec::new();
        self.face_bvh.query_aabb(&query, &mut cands);
        for id in cands {
            let i = id as usize;
            if self.face_distance(i, pa, tol) <= tol && self.face_distance(i, pb, tol) <= tol {
                return Some(cx.facet_project(id, mid));
            }
        }
        None
    }
    fn project_face_point(
        &self,
        p: [f64; 3],
        v0: [f64; 3],
        v1: [f64; 3],
        v2: [f64; 3],
    ) -> Option<[f64; 3]> {
        let diam = Self::dist3(v0, v1)
            .max(Self::dist3(v1, v2))
            .max(Self::dist3(v2, v0));
        if !(diam > 0.0 && diam.is_finite()) {
            return None;
        }
        let tol = 1e-5 * diam;
        let cx = self.ev.complex();
        let query = Aabb3::from_point(v0)
            .union(&Aabb3::from_point(v1))
            .union(&Aabb3::from_point(v2))
            .pad(tol);
        let mut cands = Vec::new();
        self.face_bvh.query_aabb(&query, &mut cands);
        cands.sort_unstable();
        cands.dedup();
        let mut best_curved: Option<(f64, u32)> = None;
        let mut best_planar: Option<(f64, u32)> = None;
        for id in cands {
            let i = id as usize;
            let d0 = self.face_distance(i, v0, tol);
            if d0 > tol {
                continue;
            }
            let d1 = self.face_distance(i, v1, tol);
            if d1 > tol {
                continue;
            }
            let d2 = self.face_distance(i, v2, tol);
            if d2 > tol {
                continue;
            }
            let score = d0.max(d1).max(d2);
            let is_curved = cx.facet_kind(id) != "plane";
            let slot = if is_curved {
                &mut best_curved
            } else {
                &mut best_planar
            };
            if slot.is_none_or(|(bs, bi)| score < bs || (score == bs && id < bi)) {
                *slot = Some((score, id));
            }
        }
        let (_, fid) = best_curved.or(best_planar)?;
        let q = cx.facet_project(fid, p);
        (q.iter().all(|x| x.is_finite()) && Self::dist3(q, p) < 0.5 * diam).then_some(q)
    }
    fn asks_size_at(&self) -> bool {
        let h_glob = self.coarsest_meshed_size();
        self.face_h
            .iter()
            .any(|&h| h.is_finite() && h < 0.999 * h_glob)
            || self
                .edge3_h
                .iter()
                .any(|&h| h.is_finite() && h < 0.999 * h_glob)
            || self
                .vert_h
                .iter()
                .any(|&h| h.is_finite() && h < 0.999 * h_glob)
            || self
                .box_rules
                .iter()
                .any(|&(_, _, _, h)| h.is_finite() && h < 0.999 * h_glob)
    }
    fn size_at(&self, p: [f64; 3]) -> Option<f64> {
        // Smallest graded size requested by any face, 3D edge, 3D vertex, or box-scoped rule (`F0.2`, `F0.5`, `O2-1`).
        let h_glob = self.coarsest_meshed_size();
        let mut best: Option<f64> = None;
        let qbox = Aabb3::from_point(p);

        for (blo, bhi, reg_filter, bh) in &self.box_rules {
            if let Some(rids) = reg_filter {
                if !self.ev.classify(p).is_some_and(|r| rids.contains(&r)) {
                    continue;
                }
            }
            let cap = (h_glob - bh) / 0.3;
            let dx = (blo[0] - p[0]).max(p[0] - bhi[0]).max(0.0);
            let dy = (blo[1] - p[1]).max(p[1] - bhi[1]).max(0.0);
            let dz = (blo[2] - p[2]).max(p[2] - bhi[2]).max(0.0);
            let d = (dx * dx + dy * dy + dz * dz).sqrt();
            if d < cap {
                let s = bh + 0.3 * d;
                best = Some(best.map_or(s, |b: f64| b.min(s)));
            }
        }

        if !self.size_face_bvh.is_empty() {
            self.size_face_bvh.visit_aabb(&qbox, |idx| {
                let (fi, hf) = self.sized_faces[idx as usize];
                let cap = (h_glob - hf) / 0.3;
                let d = self.face_distance(fi, p, cap);
                if d < cap {
                    let s = hf + 0.3 * d;
                    best = Some(best.map_or(s, |b: f64| b.min(s)));
                }
            });
        }
        if !self.size_edge_bvh.is_empty() {
            let cx = self.ev.complex();
            self.size_edge_bvh.visit_aabb(&qbox, |idx| {
                let (ei, he) = self.sized_edges[idx as usize];
                let cap = (h_glob - he) / 0.3;
                let q = cx.edge3_closest(ei as u32, p).0;
                let d = Self::dist3(q, p);
                if d < cap {
                    let s = he + 0.3 * d;
                    best = Some(best.map_or(s, |b: f64| b.min(s)));
                }
            });
        }
        if !self.size_vert_bvh.is_empty() {
            self.size_vert_bvh.visit_aabb(&qbox, |idx| {
                let (vp, hv) = self.sized_verts[idx as usize];
                let cap = (h_glob - hv) / 0.3;
                let d = Self::dist3(vp, p);
                if d < cap {
                    let s = hv + 0.3 * d;
                    best = Some(best.map_or(s, |b: f64| b.min(s)));
                }
            });
        }
        best
    }
    fn edge_on_crease(&self, pa: [f64; 3], pb: [f64; 3]) -> bool {
        let len = Self::dist3(pa, pb);
        let tol = 1e-6 * len;
        let cx = self.ev.complex();
        let mid = [
            (pa[0] + pb[0]) / 2.0,
            (pa[1] + pb[1]) / 2.0,
            (pa[2] + pb[2]) / 2.0,
        ];
        if self.curved_crease_projection(mid, pa, pb).is_some() {
            return false;
        }
        // Only treat straight/unprojectable surface seams as non-curved creases when incident faces disagree
        let query = Aabb3::from_point(pa).union(&Aabb3::from_point(pb)).pad(tol);
        let mut cands = Vec::new();
        self.face_bvh.query_aabb(&query, &mut cands);
        let mut first: Option<[f64; 3]> = None;
        for id in cands {
            let i = id as usize;
            if self.face_distance(i, pa, tol) <= tol && self.face_distance(i, pb, tol) <= tol {
                let q = cx.facet_project(id, mid);
                match first {
                    None => first = Some(q),
                    Some(f) => {
                        if Self::dist3(q, f) > tol {
                            return true;
                        }
                    }
                }
            }
        }
        false
    }
    fn classify_and_project_edge(
        &self,
        mid: [f64; 3],
        pa: [f64; 3],
        pb: [f64; 3],
    ) -> Option<[f64; 3]> {
        if let Some(q) = self.curved_crease_projection(mid, pa, pb) {
            return Some(q);
        }
        let len = Self::dist3(pa, pb);
        let tol = 1e-6 * len;
        let cx = self.ev.complex();
        let query = Aabb3::from_point(pa).union(&Aabb3::from_point(pb)).pad(tol);
        let mut cands = Vec::new();
        self.face_bvh.query_aabb(&query, &mut cands);
        let mut first: Option<[f64; 3]> = None;
        for id in cands {
            let i = id as usize;
            if self.face_distance(i, pa, tol) <= tol && self.face_distance(i, pb, tol) <= tol {
                let q = cx.facet_project(id, mid);
                match first {
                    None => first = Some(q),
                    Some(f) if Self::dist3(q, f) > tol => return None,
                    Some(_) => {}
                }
            }
        }
        first
    }
    fn periodic_axes(&self) -> Vec<PeriodicAxis3> {
        self.periodic_axes.clone()
    }
    fn periodic_pairs_3d(&self) -> Vec<(Vec<i32>, Vec<i32>, [f64; 3])> {
        crate::meshing::curve3::periodic_pairs_from_eval(self.ev, self.labels)
    }
}

/// The element size at which a chord of a surface with radius of curvature `r` stays within `max_dev` of it (the formula of the adaptive
/// mesher, `adapt3d`).
fn chord_size(r: f64, max_dev: f64) -> f64 {
    2.0 * (2.0 * r * max_dev).sqrt()
}

/// What a caller asks of the 3D mesh beyond the model's own sizes.
#[derive(Clone, Debug, Default)]
pub struct Sizes3 {
    /// element size wanted per geom region (index = region); `f64::INFINITY`, a missing entry or zero: no request. A request only
    /// makes the region finer than the global size. When any is given the lattice itself is made at the coarsest size any meshed
    /// region needs (never above the global one) and the finer regions are refined locally, so a study whose waves are short everywhere
    /// is not meshed at a coarse size and refined afterwards.
    pub region_h: Vec<f64>,
    /// regions left out of the mesh (index = region); the lattice is aligned with the box of the regions that are meshed
    pub skip: Vec<bool>,
}

/// Meshes a 3D model with tetrahedra at element size `opts.h`: cells labelled by region (domain numbers), boundary facets by geom face.
pub fn mesh_geom_3d(ev: Evaluated, opts: &GeomMeshOpts) -> Result<MeshedGeom, String> {
    mesh_geom_3d_report(ev, opts).map(|x| x.0)
}

/// Like `mesh_geom_3d`, with the report of the mesher.
pub fn mesh_geom_3d_report(
    ev: Evaluated,
    opts: &GeomMeshOpts,
) -> Result<(MeshedGeom, Report3d), String> {
    mesh_geom_3d_with(ev, opts, &Sizes3::default())
}

/// Default overridable cell cap for `Mesher::Simple` / `geomdrive3` (`10_000_000`).
pub const DEFAULT_SIMPLE_MAX_CELLS: usize = 10_000_000;

/// Resolves the effective cell limit for simple meshing, honoring explicit `opts.max_cells` first,
/// then optional `NYX_MAX_MESH_CELLS`, falling back to [`DEFAULT_SIMPLE_MAX_CELLS`].
pub fn effective_simple_max_cells(explicit: Option<usize>) -> usize {
    explicit.unwrap_or_else(|| {
        std::env::var("NYX_MAX_MESH_CELLS")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .filter(|&n| n >= 1)
            .unwrap_or(DEFAULT_SIMPLE_MAX_CELLS)
    })
}

/// Like `mesh_geom_3d_report`, with the extra requests of `sizes` (ADR 50, 52).
pub fn mesh_geom_3d_with(
    ev: Evaluated,
    opts: &GeomMeshOpts,
    sizes: &Sizes3,
) -> Result<(MeshedGeom, Report3d), String> {
    if ev.list.dim != 3 {
        return Err("mesh_geom_3d needs a 3D model".into());
    }
    if !(opts.h > 0.0 && opts.h.is_finite()) {
        return Err("the element size must be positive".into());
    }
    if let Some(mc) = opts.max_cells {
        if mc < 1 {
            return Err("max_cells must be at least 1".into());
        }
    }
    let eff_max_cells = effective_simple_max_cells(opts.max_cells);
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let (cells, report, ho_warnings) = {
        let curved_45deg = crate::meshing::geomdrive::is_curved_ho(opts);
        let dom = GeomDomain3::new_with(&ev, &labels, opts.h, sizes)?
            .with_max_dev_and_curved_ho(opts.max_dev, curved_45deg);
        dom.check_periodic_faces()?;
        let h_lattice = if sizes.region_h.iter().any(|h| h.is_finite() && *h > 0.0) {
            dom.coarsest_meshed_size().min(opts.h)
        } else {
            opts.h
        };
        let (mut cells, mut report) =
            mesh_3d(&dom, &Spec3d::new(h_lattice).with_max_cells(eff_max_cells))?;
        if cells.n_cells() > eff_max_cells {
            return Err(format!(
                "3D mesh exceeds max_cells limit: cells={} > max_cells={eff_max_cells}; increase h or raise max_cells",
                cells.n_cells()
            ));
        }
        // curved (quadratic or high-order) geometry for the cells on a curved surface (ADR 82), after the last change of the connectivity
        let mut ho_warnings = Vec::new();
        if opts.curved {
            if let Some(p) = opts.geom_order.filter(|&p| p >= 3) {
                let ho_rep = crate::meshing::curve_ho::curve_high_order_3d(
                    &mut cells,
                    &dom,
                    ev.complex3(),
                    Some(&labels),
                    p,
                    true,
                );
                report.curve = Some(crate::meshing::curve3::CurveReport {
                    curved_edges: ho_rep.curved_edges,
                    curved_cells: ho_rep.curved_cells,
                    relaxed: ho_rep.downgraded_cells,
                    straightened: 0,
                    min_scaled_jacobian: ho_rep.min_scaled_jacobian,
                });
                ho_warnings = ho_rep.warnings;
            } else {
                report.curve = Some(curve_boundary_edges(&mut cells, &dom));
            }
        }
        (cells, report, ho_warnings)
    };
    let mesh = SimplexMesh::from_cells(&cells)?;
    let mut warnings = collect_3d_mesh_audit_warnings(&cells, &ev, &labels, &sizes.skip);
    warnings.extend(ho_warnings);
    Ok((
        MeshedGeom {
            mesh,
            cells: Some(crate::mesh::Mesh::D3(cells)),
            labels,
            eval: std::sync::Arc::new(ev),
            warnings,
        },
        report,
    ))
}

/// Checks per-region meshed volume vs CAD `Region::measure` (`> 1%` relative difference) and checks
/// for `LabelMap::boundaries` whose adjacent regions are meshed in `cells` yet have `0` emitted facets.
pub(crate) fn collect_3d_mesh_audit_warnings(
    cells: &CellMesh<3>,
    eval: &Evaluated,
    labels: &LabelMap,
    skip_regions: &[bool],
) -> Vec<String> {
    use std::collections::{HashMap, HashSet};

    if eval.list.dim != 3 {
        return Vec::new();
    }
    let mut vol_by_dom: HashMap<i32, f64> = HashMap::new();
    let mut cnt_by_dom: HashMap<i32, usize> = HashMap::new();
    for &lab in &cells.label {
        *cnt_by_dom.entry(lab).or_insert(0) += 1;
    }
    if cells.edge_nodes.is_empty() && !cells.has_high_order_geom() {
        for c in 0..cells.n_cells() {
            *vol_by_dom.entry(cells.label[c]).or_insert(0.0) += cells.measure(c);
        }
    } else if let Ok(md) = crate::mesh::MixedDiscretisation::from_cell_mesh(cells) {
        for c in 0..cells.n_cells() {
            let v = if md.cell_is_curved(c) {
                crate::fem_mixed::IsoparametricCell::from_mesh(&md, c).measure()
            } else {
                cells.measure(c)
            };
            *vol_by_dom.entry(cells.label[c]).or_insert(0.0) += v;
        }
    } else {
        for c in 0..cells.n_cells() {
            *vol_by_dom.entry(cells.label[c]).or_insert(0.0) += cells.measure(c);
        }
    }

    let cx = eval.complex();
    // Area over radius, summed over the curved faces of each region: flat triangles of edge `h` cut a mean `h^2 / (8 R)` off a
    // surface of radius `R`, so a straight mesh may miss the volume `h^2 / 8` times this sum.
    let mut area_over_radius = vec![0.0_f64; eval.regions().len()];
    if cells.edge_nodes.is_empty() && !cells.has_high_order_geom() {
        for (fi, f) in cx.faces.iter().enumerate() {
            if let Some(rad) = cx
                .facet_radius(fi as u32)
                .filter(|&x| x > 0.0 && x.is_finite())
            {
                for r in [f.first, f.second].into_iter().flatten() {
                    if let Some(sum) = area_over_radius.get_mut(r as usize) {
                        *sum += f.area / rad;
                    }
                }
            }
        }
    }

    let mut out = Vec::new();
    let nr = eval.regions().len().min(labels.domains.len());
    for r in 0..nr {
        if skip_regions.get(r).copied().unwrap_or(false) {
            continue;
        }
        let reg = &eval.regions()[r];
        if matches!(reg.kind, RegionKind::Hole | RegionKind::Void) {
            continue;
        }
        let v_cad = reg.measure;
        if !(v_cad > 0.0 && v_cad.is_finite()) {
            continue;
        }
        let dom_id = labels.domains[r].id;
        let v_mesh = vol_by_dom.get(&dom_id).copied().unwrap_or(0.0);
        let rel_diff = (v_mesh - v_cad).abs() / v_cad;
        // Planar regions and curved isoparametric meshes use strict 1%; a straight mesh of a curved region is allowed 1.5 times
        // the volume its chords cut off (capped at 8%), so one tight radius does not excuse a lost edge elsewhere.
        let mut tol_rel = 0.01_f64;
        let n_dom = cnt_by_dom.get(&dom_id).copied().unwrap_or(0);
        if n_dom > 0 && v_mesh > 0.0 {
            let h_char = (12.0 * v_mesh / (n_dom as f64)).cbrt();
            let chords = area_over_radius[r] * h_char * h_char / 8.0 / v_cad;
            tol_rel = tol_rel.max((1.5 * chords).min(0.08));
        }
        if rel_diff > tol_rel {
            out.push(format!(
                "region '{}' meshed volume ({v_mesh:.4e} m^3) differs from CAD volume ({v_cad:.4e} m^3) by {:.2}%",
                reg.name,
                100.0 * rel_diff
            ));
        }
    }

    let emitted_facets: HashSet<i32> = cells.facet_label.iter().copied().collect();
    let meshed_doms: HashSet<i32> = cells.label.iter().copied().collect();
    let is_skip = |r: u32| skip_regions.get(r as usize).copied().unwrap_or(false);
    let is_hole = |r: u32| {
        (r as usize) < eval.regions().len()
            && matches!(
                eval.regions()[r as usize].kind,
                RegionKind::Hole | RegionKind::Void
            )
    };
    let is_pml = |r: u32| {
        (r as usize) < eval.regions().len() && eval.regions()[r as usize].kind == RegionKind::Pml
    };
    let is_meshed = |r: u32| {
        (r as usize) < labels.domains.len()
            && !is_skip(r)
            && meshed_doms.contains(&labels.domains[r as usize].id)
    };
    for b in &labels.boundaries {
        if emitted_facets.contains(&b.id) {
            continue;
        }
        let expected_in_mesh = b.entities.iter().any(|&fi| {
            let Some(f) = cx.faces.get(fi as usize) else {
                return false;
            };
            if !(f.area > 0.0) {
                return false;
            }
            let adj: Vec<u32> = [f.first, f.second]
                .into_iter()
                .flatten()
                .filter(|&r| !is_hole(r))
                .collect();
            !adj.is_empty() && adj.iter().any(|&r| !is_pml(r)) && adj.iter().all(|&r| is_meshed(r))
        });
        if expected_in_mesh {
            out.push(format!(
                "boundary '{}' (label {}) adjacent to meshed region(s) has 0 facets in the 3D mesh",
                b.name, b.id
            ));
        }
    }
    out
}

/// A spherical cavity of radius `r` centred at the origin, meshed at element size `h`: one domain (`cavity`) and one boundary, the surface of
/// the sphere (`cavity.surface`). The sphere sits in a host box that is a hole, so nothing but the ball is meshed. The quick problem for the
/// closed-form PEC cavity (lowest mode `k r = 2.7437`), tests and benchmarks.
pub fn sphere_cavity(r: f64, h: f64) -> Result<MeshedGeom, String> {
    sphere_cavity_with(r, &GeomMeshOpts::new(h))
}

/// `sphere_cavity` with the mesh options of the caller (`curved`, `max_dev`).
pub fn sphere_cavity_with(r: f64, opts: &GeomMeshOpts) -> Result<MeshedGeom, String> {
    let mut m = geom::model::Model::new_3d();
    let host = m.box_(
        "host",
        (-2.0 * r, -2.0 * r, -2.0 * r),
        (2.0 * r, 2.0 * r, 2.0 * r),
    );
    let ball = m.sphere("cavity", (0.0, 0.0, 0.0), r);
    m.overlay_full(
        &[
            ("host", host, RegionKind::Hole, None),
            ("cavity", ball, RegionKind::Material, None),
        ],
        &[],
    );
    mesh_geom_3d(crate::meshing::geomdrive::evaluate(&m.list)?, opts)
}

#[cfg(test)]
mod sec22_tests {
    use super::*;
    use crate::meshing::MeshPlan;

    #[test]
    fn sec22_simple_default_max_cells_and_override() {
        assert_eq!(DEFAULT_SIMPLE_MAX_CELLS, 10_000_000);
        assert_eq!(MeshPlan::simple(0.1).opts.max_cells, Some(10_000_000));

        // Direct small override rejects a coarser sphere cavity cleanly
        let mut opts = GeomMeshOpts::new(0.25);
        opts.max_cells = Some(1);
        let err = sphere_cavity_with(0.5, &opts)
            .err()
            .expect("tiny max_cells override must reject mesh");
        assert!(
            err.contains("max_cells") || err.contains("cells"),
            "got: {err}"
        );

        // Overriding default cap upward works cleanly when mesh fits under override
        opts.max_cells = Some(25_000_000);
        assert!(sphere_cavity_with(0.5, &opts).is_ok());
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn coupled_newton_crease_projection_achieves_1e12_on_shallow_cylinder_plane_and_sphere_plane() {
        // 1. Cylinder of radius R = 1 along Z intersected by a shallowly tilted plane (10 deg off vertical)
        let r = 1.0f64;
        let cyl = |q: [f64; 3]| -> ([f64; 3], [f64; 3]) {
            let rho = q[0].hypot(q[1]).max(1e-30);
            let n = [q[0] / rho, q[1] / rho, 0.0];
            ([r * n[0], r * n[1], q[2]], n)
        };
        let theta = 10.0f64.to_radians();
        // Plane normal tilted 10 deg from +X toward +Z, passing through (r * cos(0.3), r * sin(0.3), 0.25)
        let p_ref = [r * 0.3f64.cos(), r * 0.3f64.sin(), 0.25];
        let pn = [theta.cos(), 0.0, theta.sin()];
        let pd = dot3(pn, p_ref);
        let plane = |q: [f64; 3]| -> ([f64; 3], [f64; 3]) {
            let sd = dot3(pn, q) - pd;
            (
                [q[0] - sd * pn[0], q[1] - sd * pn[1], q[2] - sd * pn[2]],
                pn,
            )
        };

        let start = [p_ref[0] + 0.04, p_ref[1] - 0.03, p_ref[2] + 0.02];
        let hit = project_crease_newton(start, start, 1.0, cyl, plane)
            .expect("coupled Newton must converge on shallow 10 deg cylinder-plane crease");
        let err_cyl = (hit[0].hypot(hit[1]) - r).abs();
        let err_plane = (dot3(pn, hit) - pd).abs();
        assert!(err_cyl < 1e-12, "cylinder residual {err_cyl:e} >= 1e-12");
        assert!(err_plane < 1e-12, "plane residual {err_plane:e} >= 1e-12");

        // 2. Sphere of radius R = 2 intersected by z = 0.6 plane
        let rs = 2.0f64;
        let sphere = |q: [f64; 3]| -> ([f64; 3], [f64; 3]) {
            let rad = norm3(q).max(1e-30);
            let n = [q[0] / rad, q[1] / rad, q[2] / rad];
            ([rs * n[0], rs * n[1], rs * n[2]], n)
        };
        let zplane = |q: [f64; 3]| -> ([f64; 3], [f64; 3]) { ([q[0], q[1], 0.6], [0.0, 0.0, 1.0]) };
        let q0 = [1.4, 1.2, 0.72];
        let sh = project_crease_newton(q0, q0, 2.0, sphere, zplane)
            .expect("coupled Newton must converge on sphere-plane circle");
        assert!(
            (norm3(sh) - rs).abs() < 1e-12,
            "sphere error: {:e}",
            (norm3(sh) - rs).abs()
        );
        assert!(
            (sh[2] - 0.6).abs() < 1e-12,
            "plane error: {:e}",
            (sh[2] - 0.6).abs()
        );

        // 3. Nearly-tangent surfaces must return None cleanly without diverging
        let plane_a =
            |q: [f64; 3]| -> ([f64; 3], [f64; 3]) { ([q[0], q[1], 0.0], [0.0, 0.0, 1.0]) };
        let plane_b = |q: [f64; 3]| -> ([f64; 3], [f64; 3]) {
            let n = [1e-5, 0.0, (1.0 - 1e-10f64).sqrt()];
            let sd = dot3(n, q);
            ([q[0] - sd * n[0], q[1] - sd * n[1], q[2] - sd * n[2]], n)
        };
        assert!(
            project_crease_newton([0.1, 0.1, 0.01], [0.1, 0.1, 0.01], 1.0, plane_a, plane_b)
                .is_none(),
            "nearly-tangent guard must reject parallel/grazing surfaces"
        );
    }

    #[test]
    fn size_at_honors_3d_edge_and_vertex_size_rules() {
        let mut m = geom::model::Model::new_3d();
        let bx = m.box_("box", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m.overlay(&[("box", bx)]);
        // Discover an exact vertex name at (1, 1, 1) from an initial evaluation so Selector::Name selects EntityKind::Vertices.
        let ev0 = crate::meshing::geomdrive::evaluate(&m.list).expect("eval base 3D box");
        let corner_v = ev0
            .vertices()
            .iter()
            .find(|v| {
                (v.p[0] - 1.0).abs() < 1e-9
                    && (v.p[1] - 1.0).abs() < 1e-9
                    && (v.p[2] - 1.0).abs() < 1e-9
            })
            .expect("box corner vertex at (1, 1, 1)")
            .name
            .clone();

        m.size(
            "fine_edge",
            geom::select::Selector::parse(
                "creases(boundary(region(box))) & in_box([-0.1, -0.1, -0.1], [0.1, 1.1, 0.1])",
            )
            .unwrap(),
            Some(0.05.into()),
            None,
            None,
        );
        m.size(
            "fine_corner",
            geom::select::Selector::Name(corner_v),
            Some(0.04.into()),
            None,
            None,
        );
        let ev = crate::meshing::geomdrive::evaluate(&m.list)
            .expect("eval 3D box with edge/vertex rules");
        assert!(ev
            .size_rules()
            .iter()
            .any(|r| r.entities.kind == EntityKind::Edges && !r.entities.ids.is_empty()));
        assert!(ev
            .size_rules()
            .iter()
            .any(|r| r.entities.kind == EntityKind::Vertices && !r.entities.ids.is_empty()));

        let labels = ev.label_map().unwrap();
        let dom = GeomDomain3::new(&ev, &labels, 0.4).unwrap();
        assert!(dom.asks_size_at());

        // Right on the targeted edge (x=0, y=0.5, z=0)
        let he = dom.size_at([0.0, 0.5, 0.0]).expect("edge size active");
        assert!(
            (he - 0.05).abs() < 1e-9,
            "expected 0.05 on targeted edge, got {he}"
        );

        // Right on the targeted corner vertex (1, 1, 1)
        let hv = dom.size_at([1.0, 1.0, 1.0]).expect("vertex size active");
        assert!(
            (hv - 0.04).abs() < 1e-9,
            "expected 0.04 on targeted corner, got {hv}"
        );
    }

    /// Facets of `mesh` whose label is selected by `sel`: (area, area of the facets whose normal is not along `axis`).
    fn wall_area(
        mesh: &SimplexMesh,
        ev: &Evaluated,
        labels: &LabelMap,
        sel: &str,
        axis: usize,
    ) -> (f64, f64) {
        let s = geom::select::Selector::parse(sel).unwrap();
        let r = ev.resolve(&s).unwrap();
        let labs: Vec<i32> = r
            .set
            .ids
            .iter()
            .filter_map(|&f| labels.label_of_edge(f))
            .collect();
        assert!(!labs.is_empty(), "{sel} selects no boundary");
        let (mut area, mut off) = (0.0, 0.0);
        for f in 0..mesh.n_facets() {
            if !labs.contains(&mesh.facet_labels[f]) {
                continue;
            }
            let v = mesh.facet(f);
            let p = [0, 1, 2].map(|k| {
                let q = mesh.point(v[k] as usize);
                [q[0], q[1], q[2]]
            });
            let n = cross3(sub3(p[1], p[0]), sub3(p[2], p[0]));
            let len = norm3(n);
            area += 0.5 * len;
            if (n[axis] / len).abs() < 1.0 - 1e-9 {
                off += 0.5 * len;
            }
        }
        (area, off)
    }

    /// C5: a swept film with a hole that opens onto the `x = 0` wall. A substrate floor facet at the foot of the wall, inside the hole,
    /// is as close (by its centroid) to the wall as to the floor; it must take the floor's label, never the wall's.
    #[test]
    fn c5_swept_wall_label_never_lands_on_hole_floor() {
        use crate::meshing::mesher::{sweep_model_3d_axis, Layer};
        let (t, d, ye, ym) = (100e-9, 247.487e-9, 483.103e-9, 763.103e-9);
        let mut m = geom::model::Model::new_3d();
        let strip = m.rect("strip", (0.0, -ye), (d, ye));
        let mid = m.rect("mid", (0.0, -ym), (d, ym));
        let pts: Vec<(f64, f64)> = [
            (66.82, 24.75),
            (51.97, 32.17),
            (0.0, 185.62),
            (0.0, -185.62),
            (66.82, -24.75),
            (185.62, 0.0),
        ]
        .iter()
        .map(|p| (p.0 * 1e-9, p.1 * 1e-9))
        .collect();
        let hole = m.polygon("hole", &pts);
        let strip_h = m.difference("strip_h", strip, &[hole]);
        let film = m.extrude_along("film", geom::model::Axis::Z, strip_h, 0.0, t);
        let sub = m.extrude_along("sub", geom::model::Axis::Z, mid, -t, 0.0);
        m.overlay(&[("Sub", sub), ("Film", film)]);
        let ev = crate::meshing::geomdrive::evaluate(&m.list).unwrap();
        let labels = ev.label_map().unwrap();
        let layer = |th: f64| {
            (
                Layer {
                    thickness: th,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                std::collections::BTreeMap::new(),
            )
        };
        // the x = 0 wall: the substrate (2 ym x t) and the film outside the opening of the hole (2 (ye - 185.62 nm) x t)
        let drawn = 2.0 * ym * t + 2.0 * (ye - 185.62e-9) * t;
        for h_nm in [100.0, 84.0, 77.0, 70.0, 60.0, 50.0] {
            let mesh = sweep_model_3d_axis(
                &ev,
                &labels,
                h_nm * 1e-9,
                None,
                25.0,
                &Sizes3::default(),
                &[layer(t), layer(t)],
                geom::model::Axis::Z,
            )
            .unwrap();
            let (area, off) = wall_area(&mesh, &ev, &labels, "outer & plane(x = 0.0)", 0);
            assert_eq!(
                off, 0.0,
                "h = {h_nm} nm: facets off the x = 0 plane carry its label"
            );
            assert!(
                (area - drawn).abs() <= 1e-9 * drawn,
                "h = {h_nm} nm: x = 0 area {area:e} != drawn {drawn:e}"
            );
        }
    }

    /// C3: a free (unswept) mesh of a substrate and a film notched by two arms at the corner. The lattice chamfers the concave
    /// creases of the notch (tilted wall facets, lost area); the stack goes to the conformal prism mesher, and every planar wall keeps
    /// facets in its plane with the drawn area.
    #[test]
    fn c3_free_mesh_notched_film_keeps_exact_planar_walls() {
        let mut m = geom::model::Model::new_3d();
        let sub = m.box_("sub", (0.0, 0.0, -3e-6), (0.5e-6, 0.5e-6, 0.0));
        let film = m.box_("film", (0.0, 0.0, 0.0), (0.5e-6, 0.5e-6, 0.6e-6));
        let arm1 = m.box_("arm1", (-0.1e-6, -0.1e-6, 0.0), (0.4e-6, 0.1e-6, 0.7e-6));
        let arm2 = m.box_("arm2", (-0.1e-6, -0.1e-6, 0.0), (0.1e-6, 0.4e-6, 0.7e-6));
        let arms = m.union("arms", &[arm1, arm2]);
        let slab = m.difference("slab", film, &[arms]);
        m.overlay(&[("Sub", sub), ("Film", slab)]);
        let g = crate::meshing::mesh_model(&m.list, &crate::meshing::MeshPlan::simple(0.15e-6))
            .unwrap();
        g.mesh.check().unwrap();
        let walls = [
            (
                "outer & plane(x = 0)",
                0usize,
                0.5e-6 * 3.0e-6 + 0.1e-6 * 0.6e-6,
            ),
            ("outer & plane(x = 5e-7)", 0, 0.5e-6 * 3.6e-6),
            ("outer & plane(y = 0)", 1, 0.5e-6 * 3.0e-6 + 0.1e-6 * 0.6e-6),
            ("outer & plane(y = 5e-7)", 1, 0.5e-6 * 3.6e-6),
        ];
        for (sel, axis, drawn) in walls {
            let (area, off) = wall_area(&g.mesh, &g.eval, &g.labels, sel, axis);
            assert_eq!(off, 0.0, "{sel}: facets tilt off the wall plane");
            assert!(
                (area - drawn).abs() <= 1e-9 * drawn,
                "{sel}: area {area:e} != drawn {drawn:e}"
            );
        }
        // the volume of the film is the drawn one (the lattice lost 12 % of it)
        let film_id = g.labels.domain("Film").unwrap();
        let vol: f64 = (0..g.mesh.n_cells())
            .filter(|&c| g.mesh.cell_labels[c] == film_id)
            .map(|c| {
                let v = g.mesh.cell(c);
                let p = [0, 1, 2, 3].map(|k| {
                    let q = g.mesh.point(v[k] as usize);
                    [q[0], q[1], q[2]]
                });
                dot3(sub3(p[1], p[0]), cross3(sub3(p[2], p[0]), sub3(p[3], p[0]))).abs() / 6.0
            })
            .sum();
        let drawn_vol = (0.25e-12 - 0.4e-6 * 0.1e-6 - 0.1e-6 * 0.3e-6) * 0.6e-6;
        assert!(
            (vol - drawn_vol).abs() <= 1e-9 * drawn_vol,
            "film volume {vol:e} != drawn {drawn_vol:e}"
        );
    }

    #[test]
    fn with_max_dev_and_curved_ho_caps_curved_faces_and_edges_at_45deg() {
        let mut m = geom::model::Model::new_3d();
        let cyl = m.cylinder("cyl", (0.0, 0.0, 0.0), 1.0, 2.0);
        m.overlay(&[("Cyl", cyl)]);
        let ev = crate::meshing::evaluate(&m.list).unwrap();
        let labels = ev.label_map().unwrap();
        let dom_legacy = GeomDomain3::new(&ev, &labels, 10.0)
            .unwrap()
            .with_max_dev(None);
        assert!(
            dom_legacy.face_h.iter().all(|h| !h.is_finite()),
            "legacy with_max_dev(None) must leave face_h unconstrained"
        );
        let dom_ho = GeomDomain3::new(&ev, &labels, 10.0)
            .unwrap()
            .with_max_dev_and_curved_ho(None, true);
        let cap = crate::meshing::geomdrive::curved_ho_chord_cap(1.0);
        let min_face = dom_ho.face_h.iter().copied().fold(f64::INFINITY, f64::min);
        let min_edge = dom_ho.edge3_h.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(
            (min_face - cap).abs() <= 1e-12,
            "curved face_h={min_face} should equal 45-deg chord cap {cap}"
        );
        assert!(
            (min_edge - cap).abs() <= 1e-12,
            "curved edge3_h={min_edge} should equal 45-deg chord cap {cap}"
        );
    }
}
