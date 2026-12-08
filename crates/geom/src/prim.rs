// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! 2D and 3D primitives in the world frame: a local shape (rectangle, rounded rectangle, circle, ellipse, polygon, contour),
//! the similarity transform that placed it, its directed boundary pieces with role names (interior always on the left), an exact
//! signed distance in the local frame, and a bounding box. Curves are *not* interned here; the arrangement does that once the
//! model tolerance is known.

use crate::curve::Curve;
use crate::error::{GeomError, GeomResult};
use crate::math::*;
use std::collections::{BTreeMap, VecDeque};

/// Local-frame shape. Polygons are counter-clockwise with `names[i]` the role of the edge `pts[i] -> pts[i+1]`.
#[derive(Clone, Debug, PartialEq)]
pub enum LShape {
    Rect { lo: V2, hi: V2 },
    Rounded { lo: V2, hi: V2, r: f64 },
    Circle { c: V2, r: f64 },
    Ellipse { c: V2, a: f64, b: f64 },
    Poly { pts: Vec<V2>, names: Vec<String> },
    Polyline { pts: Vec<V2>, names: Vec<String> },
    Contour { segs: Vec<DSeg> },
}

/// A directed boundary piece in world coordinates; the primitive's interior is on the left of the travel direction.
#[derive(Clone, Debug, PartialEq)]
pub enum DGeom {
    Line {
        p0: V2,
        p1: V2,
    },
    /// counter-clockwise arc from angle `a0` over `sweep` (`TAU`: the full circle)
    Arc {
        c: V2,
        r: f64,
        a0: f64,
        sweep: f64,
    },
    /// full ellipse
    Ell {
        c: V2,
        a: f64,
        b: f64,
        phi: f64,
    },
    /// counter-clockwise or clockwise elliptical arc in local parameter `t` from `a0` over `sweep`
    EllArc {
        c: V2,
        a: f64,
        b: f64,
        phi: f64,
        a0: f64,
        sweep: f64,
    },
    /// quadratic Bézier curve from `p0` to `p2` with control point `p1`
    QuadBezier {
        p0: V2,
        p1: V2,
        p2: V2,
    },
    /// cubic Bézier curve from `p0` to `p3` with control points `p1` and `p2`
    CubicBezier {
        p0: V2,
        p1: V2,
        p2: V2,
        p3: V2,
    },
}

#[derive(Clone, Debug, PartialEq)]
pub struct DSeg {
    pub geom: DGeom,
    pub role: String,
}

/// A closed polyhedron (convex or non-convex): planar faces whose rings are counter-clockwise seen from outside.
#[derive(Clone, Debug)]
pub struct Poly3 {
    pub faces: Vec<PFace>,
}

#[derive(Clone, Debug)]
pub struct PFace {
    pub ring: Vec<V3>,
    pub role: String,
    /// outward unit normal and plane offset (`n . p = d`)
    pub n: V3,
    pub d: f64,
}

fn newell_normal(r: &[V3]) -> V3 {
    let mut n = [0.0; 3];
    for i in 0..r.len() {
        let (a, b) = (r[i], r[(i + 1) % r.len()]);
        n[0] += (a[1] - b[1]) * (a[2] + b[2]);
        n[1] += (a[2] - b[2]) * (a[0] + b[0]);
        n[2] += (a[0] - b[0]) * (a[1] + b[1]);
    }
    unit3(n)
}

/// Right-handed orthonormal basis `(o, u, v, n)` on a face plane with `cross3(u, v) == n`.
fn face_basis(ring: &[V3], n_hint: V3) -> Option<(V3, V3, V3, V3)> {
    if ring.len() < 3 {
        return None;
    }
    let n = if norm3(n_hint) > 0.5 { unit3(n_hint) } else { newell_normal(ring) };
    if norm3(n) <= 0.5 {
        return None;
    }
    let ax = if n[0].abs() <= n[1].abs() && n[0].abs() <= n[2].abs() {
        [1.0, 0.0, 0.0]
    } else if n[1].abs() <= n[2].abs() {
        [0.0, 1.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let u = unit3(cross3(ax, n));
    let v = cross3(n, u);
    Some((ring[0], u, v, n))
}

#[inline]
fn point_segment_dist_sq_3(p: V3, a: V3, b: V3) -> f64 {
    let ab = sub3(b, a);
    let l2 = dot3(ab, ab);
    if l2 <= 0.0 {
        let d = sub3(p, a);
        return dot3(d, d);
    }
    let t = (dot3(sub3(p, a), ab) / l2).clamp(0.0, 1.0);
    let q = add3(a, mul3(ab, t));
    let d = sub3(p, q);
    dot3(d, d)
}

#[inline]
fn point_in_poly_2d(q: V2, poly: &[V2]) -> bool {
    let n = poly.len();
    let mut inside = false;
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
    }
    inside
}

/// Ear-clips a simple 2D polygon (convex or concave) into CCW triangles `[i0, i1, i2]` indexing `poly`.
/// Triangles are oriented CCW in `(u, v)` so their 3D normals align with `+n` of the right-handed basis `(u, v, n)`.
fn ear_clip_2d(poly: &[V2]) -> Vec<[usize; 3]> {
    let m = poly.len();
    if m < 3 {
        return Vec::new();
    }
    if m == 3 {
        let area2 = cross2(sub2(poly[1], poly[0]), sub2(poly[2], poly[0]));
        return if area2 >= 0.0 { vec![[0, 1, 2]] } else { vec![[0, 2, 1]] };
    }
    let mut lo = [f64::INFINITY; 2];
    let mut hi = [f64::NEG_INFINITY; 2];
    for &p in poly {
        lo[0] = lo[0].min(p[0]);
        lo[1] = lo[1].min(p[1]);
        hi[0] = hi[0].max(p[0]);
        hi[1] = hi[1].max(p[1]);
    }
    let span = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).max(1e-30);
    let area = poly_area(poly);
    let mut idx: Vec<usize> = if area >= 0.0 { (0..m).collect() } else { (0..m).rev().collect() };

    // Remove consecutive duplicate vertices.
    let dup_eps = 1e-14 * span;
    let mut cleaned: Vec<usize> = Vec::with_capacity(idx.len());
    for &i in &idx {
        if cleaned.last().is_none_or(|&prev| dist2(poly[prev], poly[i]) > dup_eps) {
            cleaned.push(i);
        }
    }
    while cleaned.len() > 2 && dist2(poly[*cleaned.first().unwrap()], poly[*cleaned.last().unwrap()]) <= dup_eps {
        cleaned.pop();
    }
    idx = cleaned;
    if idx.len() < 3 {
        return Vec::new();
    }

    let area_eps = 1e-12 * span * span;
    let pt_eps = 1e-13 * span;
    let mut tris = Vec::with_capacity(idx.len() - 2);

    while idx.len() > 3 {
        let n = idx.len();
        let mut clipped = false;

        // Pass 0: strict convex ear; Pass 1: allow near-collinear ear.
        for pass in 0..2 {
            let min_cross = if pass == 0 { area_eps } else { -area_eps };
            for k in 0..n {
                let ip = idx[(k + n - 1) % n];
                let ic = idx[k];
                let inx = idx[(k + 1) % n];
                let (a, b, c) = (poly[ip], poly[ic], poly[inx]);
                let cr = cross2(sub2(b, a), sub2(c, a));
                if cr <= min_cross {
                    continue;
                }
                let mut contains_other = false;
                let ab = sub2(b, a);
                let bc = sub2(c, b);
                let ca = sub2(a, c);
                for (j, &io) in idx.iter().enumerate() {
                    if j == k || j == (k + n - 1) % n || j == (k + 1) % n {
                        continue;
                    }
                    let q = poly[io];
                    if dist2(q, a) <= pt_eps || dist2(q, b) <= pt_eps || dist2(q, c) <= pt_eps {
                        continue;
                    }
                    let c0 = cross2(ab, sub2(q, a));
                    let c1 = cross2(bc, sub2(q, b));
                    let c2 = cross2(ca, sub2(q, c));
                    let tol_in = if pass == 0 { -area_eps } else { area_eps };
                    if c0 >= tol_in && c1 >= tol_in && c2 >= tol_in {
                        contains_other = true;
                        break;
                    }
                }
                if !contains_other {
                    if cr > 1e-30 * span * span {
                        tris.push([ip, ic, inx]);
                    }
                    idx.remove(k);
                    clipped = true;
                    break;
                }
            }
            if clipped {
                break;
            }
        }

        if !clipped {
            // Degenerate fallback: clip vertex with largest signed ear area so loop always terminates.
            let mut best_k = 0usize;
            let mut best_cr = f64::NEG_INFINITY;
            for k in 0..n {
                let a = poly[idx[(k + n - 1) % n]];
                let b = poly[idx[k]];
                let c = poly[idx[(k + 1) % n]];
                let cr = cross2(sub2(b, a), sub2(c, a));
                if cr > best_cr {
                    best_cr = cr;
                    best_k = k;
                }
            }
            let ip = idx[(best_k + n - 1) % n];
            let ic = idx[best_k];
            let inx = idx[(best_k + 1) % n];
            if best_cr > 1e-30 * span * span {
                tris.push([ip, ic, inx]);
            }
            idx.remove(best_k);
        }
    }

    if idx.len() == 3 {
        let cr = cross2(sub2(poly[idx[1]], poly[idx[0]]), sub2(poly[idx[2]], poly[idx[0]]));
        if cr > 1e-30 * span * span {
            tris.push([idx[0], idx[1], idx[2]]);
        }
    }
    tris
}

/// Van Oosterom & Strackee (1983) signed solid angle subtended by triangle `(a, b, c)` at point `p`.
#[inline]
fn solid_angle_tri(p: V3, a: V3, b: V3, c: V3) -> f64 {
    let ra = sub3(a, p);
    let rb = sub3(b, p);
    let rc = sub3(c, p);
    let la = norm3(ra);
    let lb = norm3(rb);
    let lc = norm3(rc);
    let num = dot3(ra, cross3(rb, rc));
    let den = la * lb * lc + dot3(ra, rb) * lc + dot3(rb, rc) * la + dot3(rc, ra) * lb;
    2.0 * num.atan2(den)
}

/// Attempts manifold-consistent outward face orientation using shared-edge BFS + signed volume.
/// Returns `Some(flips)` when the faces form a closed orientable 2-manifold, or `None` otherwise.
fn orient_closed_manifold_faces(rings: &[(Vec<V3>, String)]) -> Option<Vec<bool>> {
    let nf = rings.len();
    if nf < 4 {
        return None;
    }
    let mut bb = Aabb::EMPTY;
    for (r, _) in rings {
        for &p in r {
            bb.grow(p);
        }
    }
    let diag = bb.diagonal().max(1e-30);
    let v_tol = 1e-9 * diag;

    // Deterministic vertex deduplication: exact bit key first, then tolerance merge if needed.
    let mut exact_map: BTreeMap<[u64; 3], usize> = BTreeMap::new();
    let mut vpos: Vec<V3> = Vec::new();
    let mut face_vids: Vec<Vec<usize>> = Vec::with_capacity(nf);
    for (r, _) in rings {
        let mut vids = Vec::with_capacity(r.len());
        for &p in r {
            let key = [
                if p[0] == 0.0 { 0 } else { p[0].to_bits() },
                if p[1] == 0.0 { 0 } else { p[1].to_bits() },
                if p[2] == 0.0 { 0 } else { p[2].to_bits() },
            ];
            let vid = *exact_map.entry(key).or_insert_with(|| {
                let id = vpos.len();
                vpos.push(p);
                id
            });
            vids.push(vid);
        }
        face_vids.push(vids);
    }

    let build_edges = |fvids: &[Vec<usize>]| -> BTreeMap<(usize, usize), Vec<(usize, bool)>> {
        let mut edges: BTreeMap<(usize, usize), Vec<(usize, bool)>> = BTreeMap::new();
        for (fi, vids) in fvids.iter().enumerate() {
            let m = vids.len();
            for i in 0..m {
                let u = vids[i];
                let v = vids[(i + 1) % m];
                if u == v {
                    continue;
                }
                let (key, fwd) = if u < v { ((u, v), true) } else { ((v, u), false) };
                edges.entry(key).or_default().push((fi, fwd));
            }
        }
        edges
    };

    let mut edges = build_edges(&face_vids);
    if !edges.values().all(|inc| inc.len() == 2) && vpos.len() <= 2048 {
        // Retry with deterministic tolerance clustering if floating-point vertices differed by <= 1e-9*diag.
        let mut canon: Vec<V3> = Vec::new();
        let mut remap = vec![0usize; vpos.len()];
        for (i, &p) in vpos.iter().enumerate() {
            if let Some(j) = canon.iter().position(|&q| norm3(sub3(p, q)) <= v_tol) {
                remap[i] = j;
            } else {
                remap[i] = canon.len();
                canon.push(p);
            }
        }
        for vids in &mut face_vids {
            for v in vids.iter_mut() {
                *v = remap[*v];
            }
        }
        edges = build_edges(&face_vids);
    }

    if edges.is_empty() || !edges.values().all(|inc| inc.len() == 2) {
        return None;
    }

    // Build face adjacency from shared edges.
    let mut adj: Vec<Vec<(usize, bool)>> = vec![Vec::new(); nf];
    for inc in edges.values() {
        let (f0, fwd0) = inc[0];
        let (f1, fwd1) = inc[1];
        if f0 == f1 {
            return None;
        }
        // Adjacent faces must traverse the shared edge in opposite directions;
        // `same_dir == true` means their relative flip differs.
        let same_dir = fwd0 == fwd1;
        adj[f0].push((f1, same_dir));
        adj[f1].push((f0, same_dir));
    }

    let mut visited = vec![false; nf];
    let mut flip = vec![false; nf];
    let mut queue = VecDeque::new();

    for start in 0..nf {
        if visited[start] {
            continue;
        }
        let mut comp = Vec::new();
        visited[start] = true;
        flip[start] = false;
        queue.push_back(start);
        while let Some(u) = queue.pop_front() {
            comp.push(u);
            for &(v, diff_flip) in &adj[u] {
                let want = flip[u] ^ diff_flip;
                if !visited[v] {
                    visited[v] = true;
                    flip[v] = want;
                    queue.push_back(v);
                } else if flip[v] != want {
                    return None; // non-orientable
                }
            }
        }

        // Compute signed volume of this closed component under the tentative flip assignment.
        let p0 = rings[comp[0]].0.first().copied().unwrap_or([0.0; 3]);
        let mut vol6 = 0.0;
        for &fi in &comp {
            let raw = &rings[fi].0;
            let ring: Vec<V3> = if flip[fi] { raw.iter().rev().copied().collect() } else { raw.clone() };
            let n = newell_normal(&ring);
            let Some((o, u, v, _)) = face_basis(&ring, n) else {
                continue;
            };
            let poly2: Vec<V2> = ring
                .iter()
                .map(|&p| {
                    let d = sub3(p, o);
                    [dot3(d, u), dot3(d, v)]
                })
                .collect();
            for [i0, i1, i2] in ear_clip_2d(&poly2) {
                let a = sub3(ring[i0], p0);
                let b = sub3(ring[i1], p0);
                let c = sub3(ring[i2], p0);
                vol6 += dot3(a, cross3(b, c));
            }
        }
        if vol6 < 0.0 {
            for &fi in &comp {
                flip[fi] = !flip[fi];
            }
        }
    }
    Some(flip)
}

impl Poly3 {
    /// Builds a polyhedron from face rings in any orientation.
    /// Closed orientable manifold polyhedra (convex or non-convex) are oriented consistently outward via shared-edge BFS
    /// and signed volume; open or non-manifold face soups fall back to centroid outward orientation.
    pub fn new(rings: Vec<(Vec<V3>, String)>) -> Poly3 {
        if let Some(flips) = orient_closed_manifold_faces(&rings) {
            let faces = rings
                .into_iter()
                .zip(flips)
                .map(|((mut ring, role), do_flip)| {
                    if do_flip {
                        ring.reverse();
                    }
                    let n = newell_normal(&ring);
                    let d = if ring.is_empty() {
                        0.0
                    } else {
                        ring.iter().map(|p| dot3(n, *p)).sum::<f64>() / ring.len() as f64
                    };
                    PFace { ring, role, n, d }
                })
                .collect();
            return Poly3 { faces };
        }
        let pts: Vec<V3> = rings.iter().flat_map(|r| r.0.iter().copied()).collect();
        let c = if pts.is_empty() {
            [0.0; 3]
        } else {
            mul3(pts.iter().fold([0.0; 3], |a, p| add3(a, *p)), 1.0 / pts.len() as f64)
        };
        let faces = rings
            .into_iter()
            .map(|(mut ring, role)| {
                let mut n = newell_normal(&ring);
                let fc = if ring.is_empty() {
                    [0.0; 3]
                } else {
                    mul3(ring.iter().fold([0.0; 3], |a, p| add3(a, *p)), 1.0 / ring.len() as f64)
                };
                if dot3(n, sub3(fc, c)) < 0.0 {
                    ring.reverse();
                    n = mul3(n, -1.0);
                }
                let d = if ring.is_empty() {
                    0.0
                } else {
                    ring.iter().map(|p| dot3(n, *p)).sum::<f64>() / ring.len() as f64
                };
                PFace { ring, role, n, d }
            })
            .collect();
        Poly3 { faces }
    }
    pub fn bbox(&self) -> Aabb {
        let mut b = Aabb::EMPTY;
        self.faces.iter().flat_map(|f| f.ring.iter()).for_each(|p| b.grow(*p));
        b
    }
    /// Exact signed point-to-closed-polyhedron distance (negative inside, positive outside, zero on boundary),
    /// valid for both convex and non-convex (concave / L-shaped / notched / tapered) polyhedra.
    pub fn sdf(&self, p: V3) -> f64 {
        if self.faces.is_empty() {
            return f64::INFINITY;
        }
        let mut min_dist_sq = f64::INFINITY;
        let mut tris: Vec<[V3; 3]> = Vec::with_capacity(self.faces.len() * 2);

        for f in &self.faces {
            let m = f.ring.len();
            if m < 3 {
                continue;
            }
            if let Some((o, u, v, n)) = face_basis(&f.ring, f.n) {
                let dp = sub3(p, o);
                let d_plane = dot3(dp, n);
                let q2 = [dot3(dp, u), dot3(dp, v)];
                let poly2: Vec<V2> = f
                    .ring
                    .iter()
                    .map(|&pt| {
                        let d = sub3(pt, o);
                        [dot3(d, u), dot3(d, v)]
                    })
                    .collect();
                if point_in_poly_2d(q2, &poly2) {
                    min_dist_sq = min_dist_sq.min(d_plane * d_plane);
                } else {
                    for i in 0..m {
                        let a = f.ring[i];
                        let b = f.ring[(i + 1) % m];
                        min_dist_sq = min_dist_sq.min(point_segment_dist_sq_3(p, a, b));
                    }
                }
                for [i0, i1, i2] in ear_clip_2d(&poly2) {
                    tris.push([f.ring[i0], f.ring[i1], f.ring[i2]]);
                }
            } else {
                for i in 0..m {
                    let a = f.ring[i];
                    let b = f.ring[(i + 1) % m];
                    min_dist_sq = min_dist_sq.min(point_segment_dist_sq_3(p, a, b));
                }
            }
        }

        let dist = min_dist_sq.sqrt();
        if !dist.is_finite() || dist == 0.0 || tris.is_empty() {
            return dist;
        }

        // Exact inside/outside parity via deterministic non-grazing ray casting (invariant to individual face flips),
        // with Van Oosterom & Strackee solid-angle winding fallback if all rays graze an edge or vertex.
        const RAYS: [V3; 7] = [
            [0.9238795325112867, 0.3430854672227922, 0.1695713167608222],
            [0.2419218955996677, 0.9335804264972017, 0.2643850908012302],
            [0.2957080464617908, 0.2145966026289347, 0.930_862_483_157_253],
            [-0.871_575_537_124_549, 0.4121320343559643, 0.2655245965661467],
            [0.4472135954999579, -0.8366600265340756, 0.3162277660168379],
            [0.196_116_135_138_184, 0.4902903378454601, -0.8492077937221492],
            [-0.5773502691896258, -0.5144957554275266, 0.6340347009430956],
        ];
        const BARY_EPS: f64 = 1e-10;
        let t_eps = 1e-12 * dist.max(1e-30);

        for &raw_dir in &RAYS {
            let dir = unit3(raw_dir);
            let mut crossings = 0usize;
            let mut ambiguous = false;
            for &[a, b, c] in &tris {
                let e1 = sub3(b, a);
                let e2 = sub3(c, a);
                let tri_n = cross3(e1, e2);
                let tri_scale = norm3(tri_n);
                if tri_scale <= 0.0 {
                    continue;
                }
                let h = cross3(dir, e2);
                let det = dot3(e1, h);
                if det.abs() < 1e-11 * tri_scale {
                    let n_unit = mul3(tri_n, 1.0 / tri_scale);
                    let d_pl = dot3(sub3(p, a), n_unit).abs();
                    if d_pl < 1e-9 * tri_scale.sqrt().max(dist) {
                        ambiguous = true;
                        break;
                    }
                    continue;
                }
                let inv_det = 1.0 / det;
                let s = sub3(p, a);
                let u = inv_det * dot3(s, h);
                let q = cross3(s, e1);
                let v = inv_det * dot3(dir, q);
                let w = 1.0 - u - v;
                let t = inv_det * dot3(e2, q);
                if t > -t_eps && u >= -BARY_EPS && v >= -BARY_EPS && w >= -BARY_EPS {
                    if u <= BARY_EPS || v <= BARY_EPS || w <= BARY_EPS || t <= t_eps {
                        ambiguous = true;
                        break;
                    }
                    crossings += 1;
                }
            }
            if !ambiguous {
                return if crossings % 2 == 1 { -dist } else { dist };
            }
        }

        let omega: f64 = tris.iter().map(|&[a, b, c]| solid_angle_tri(p, a, b, c)).sum();
        if omega.abs() > 2.0 * std::f64::consts::PI {
            -dist
        } else {
            dist
        }
    }
    pub fn key(&self, h: &mut Hasher64) {
        for f in &self.faces {
            h.str(&f.role);
            f.ring.iter().for_each(|p| {
                h.f64(p[0]).f64(p[1]).f64(p[2]);
            });
        }
    }
}

/// A curved solid and the curved faces it is made of: sphere and torus (one closed face, no edges), a cone frustum along z, and the
/// faces of cones and revolved profiles (`ConeSide`, `CylSide`, `Disk`, `Annulus`). Exact volume, area, distance, projection and
/// parametrisation (`u`: azimuth, `v`: polar / minor angle / height / radius, as fractions).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Body {
    Sphere {
        c: V3,
        r: f64,
    },
    Torus {
        c: V3,
        big: f64,
        small: f64,
    },
    /// frustum from the base centre `c` up by `h`, radius `r0` at the bottom and `r1` at the top (either may be 0)
    Cone {
        c: V3,
        r0: f64,
        r1: f64,
        h: f64,
    },
    /// `flip`: the outward normal of the solid points towards the axis
    ConeSide {
        c: V3,
        r0: f64,
        r1: f64,
        h: f64,
        flip: bool,
    },
    Disk {
        c: V3,
        r: f64,
        up: bool,
    },
    /// a cylinder wall from `c` up by `h`; `inward`: the outward normal of the solid points towards the axis
    CylSide {
        c: V3,
        r: f64,
        h: f64,
        inward: bool,
    },
    /// a flat ring between two radii at the height of `c`
    Annulus {
        c: V3,
        r_in: f64,
        r_out: f64,
        up: bool,
    },
}

impl Body {
    pub fn kind(&self) -> &'static str {
        match self {
            Body::Sphere { .. } => "sphere",
            Body::Torus { .. } => "torus",
            Body::Cone { .. } | Body::ConeSide { .. } => "cone",
            Body::Disk { .. } | Body::Annulus { .. } => "plane",
            Body::CylSide { .. } => "cylinder",
        }
    }
    pub fn volume(&self) -> f64 {
        let pi = std::f64::consts::PI;
        match self {
            Body::Sphere { r, .. } => 4.0 / 3.0 * pi * r.powi(3),
            Body::Torus { big, small, .. } => 2.0 * pi.powi(2) * big * small * small,
            Body::Cone { r0, r1, h, .. } => pi * h * (r0 * r0 + r0 * r1 + r1 * r1) / 3.0,
            _ => 0.0,
        }
    }
    pub fn area(&self) -> f64 {
        let pi = std::f64::consts::PI;
        match self {
            Body::Sphere { r, .. } => 4.0 * pi * r * r,
            Body::Torus { big, small, .. } => 4.0 * pi.powi(2) * big * small,
            Body::Cone { .. } => 0.0,
            Body::ConeSide { r0, r1, h, .. } => pi * (r0 + r1) * h.hypot(r0 - r1),
            Body::Disk { r, .. } => pi * r * r,
            Body::CylSide { r, h, .. } => TAU * r * h,
            Body::Annulus { r_in, r_out, .. } => pi * (r_out * r_out - r_in * r_in),
        }
    }
    /// Total length of the circle edges around a face.
    pub fn perimeter(&self) -> f64 {
        match self {
            Body::ConeSide { r0, r1, .. } => TAU * (r0 + r1),
            Body::Disk { r, .. } => TAU * r,
            Body::CylSide { r, .. } => 2.0 * TAU * r,
            Body::Annulus { r_in, r_out, .. } => TAU * (r_in + r_out),
            _ => 0.0,
        }
    }
    /// Analytic integral of the outward unit normal over the surface (`\iint_S n dA`) in the internal frame.
    pub fn area_vector(&self) -> V3 {
        let pi = std::f64::consts::PI;
        match *self {
            Body::Sphere { .. } | Body::Torus { .. } | Body::CylSide { .. } | Body::Cone { .. } => [0.0; 3],
            Body::Disk { r, up, .. } => [0.0, 0.0, if up { pi * r * r } else { -pi * r * r }],
            Body::Annulus { r_in, r_out, up, .. } => {
                let a = pi * (r_out * r_out - r_in * r_in);
                [0.0, 0.0, if up { a } else { -a }]
            }
            Body::ConeSide { r0, r1, flip, .. } => {
                let az = pi * (r0 * r0 - r1 * r1);
                [0.0, 0.0, if flip { -az } else { az }]
            }
        }
    }
    /// Analytic divergence-theorem volume integral `\frac{1}{3} \iint_S (p - p0) \cdot n \, dA` in the internal frame.
    pub fn volume_flux(&self, p0: V3) -> f64 {
        let pi = std::f64::consts::PI;
        let shift = |c: V3| dot3(sub3(c, p0), self.area_vector()) / 3.0;
        match *self {
            Body::Sphere { .. } | Body::Torus { .. } | Body::Cone { .. } => self.volume(),
            Body::CylSide { c, r, h, inward } => {
                let s = if inward { -1.0 } else { 1.0 };
                s * (2.0 / 3.0) * pi * r * r * h + shift(c)
            }
            Body::Disk { c, .. } | Body::Annulus { c, .. } => shift(c),
            Body::ConeSide { c, r0, r1, h, flip } => {
                let s = if flip { -1.0 } else { 1.0 };
                s * (pi / 3.0) * h * r0 * (r0 + r1) + shift(c)
            }
        }
    }
    pub fn bbox(&self) -> Aabb {
        match self {
            Body::Sphere { c, r } => Aabb::new(sub3(*c, [*r; 3]), add3(*c, [*r; 3])),
            Body::Torus { c, big, small } => {
                let e = big + small;
                Aabb::new([c[0] - e, c[1] - e, c[2] - small], [c[0] + e, c[1] + e, c[2] + small])
            }
            Body::Cone { c, r0, r1, h } | Body::ConeSide { c, r0, r1, h, .. } => {
                let r = r0.max(*r1);
                Aabb::new([c[0] - r, c[1] - r, c[2]], [c[0] + r, c[1] + r, c[2] + h])
            }
            Body::Disk { c, r, .. } => Aabb::new([c[0] - r, c[1] - r, c[2]], [c[0] + r, c[1] + r, c[2]]),
            Body::CylSide { c, r, h, .. } => Aabb::new([c[0] - r, c[1] - r, c[2]], [c[0] + r, c[1] + r, c[2] + h]),
            Body::Annulus { c, r_out, .. } => {
                Aabb::new([c[0] - r_out, c[1] - r_out, c[2]], [c[0] + r_out, c[1] + r_out, c[2]])
            }
        }
    }
    /// Distance from `q = (rho, z)` to the segment `a -> b`, and the nearest point.
    pub(crate) fn seg(q: V2, a: V2, b: V2) -> (f64, V2) {
        let d = sub2(b, a);
        let l2 = dot2(d, d);
        let t = if l2 > 0.0 { (dot2(sub2(q, a), d) / l2).clamp(0.0, 1.0) } else { 0.0 };
        let n = add2(a, mul2(d, t));
        (dist2(q, n), n)
    }
    /// Signed distance of a solid (negative inside); infinite for face-only variants.
    pub fn sdf(&self, p: V3) -> f64 {
        match self {
            Body::Sphere { c, r } => norm3(sub3(p, *c)) - r,
            Body::Torus { c, big, small } => {
                let d = sub3(p, *c);
                (((d[0].hypot(d[1]) - big).powi(2) + d[2] * d[2]).sqrt()) - small
            }
            Body::Cone { c, r0, r1, h } => {
                let d = sub3(p, *c);
                let q = [d[0].hypot(d[1]), d[2]];
                let dist = [(0.0, 0.0, *r0, 0.0), (*r0, 0.0, *r1, *h), (*r1, *h, 0.0, *h)]
                    .iter()
                    .map(|&(x0, y0, x1, y1)| Body::seg(q, [x0, y0], [x1, y1]).0)
                    .fold(f64::INFINITY, f64::min);
                let inside = q[1] >= 0.0 && q[1] <= *h && q[0] <= r0 + (r1 - r0) * q[1] / h;
                if inside {
                    -dist
                } else {
                    dist
                }
            }
            _ => f64::INFINITY,
        }
    }
    /// Closest point of the surface (of the face, for the face-only variants).
    pub fn project(&self, p: V3) -> V3 {
        match self {
            Body::Sphere { c, r } => {
                let d = sub3(p, *c);
                let n = norm3(d);
                if n == 0.0 {
                    add3(*c, [*r, 0.0, 0.0])
                } else {
                    add3(*c, mul3(d, r / n))
                }
            }
            Body::Torus { c, big, small } => {
                let d = sub3(p, *c);
                let rho = d[0].hypot(d[1]);
                let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (d[0] / rho, d[1] / rho) };
                let ring = [c[0] + big * ux, c[1] + big * uy, c[2]];
                let e = sub3(p, ring);
                let n = norm3(e);
                if n == 0.0 {
                    add3(ring, [small * ux, small * uy, 0.0])
                } else {
                    add3(ring, mul3(e, small / n))
                }
            }
            Body::Cone { c, r0, r1, h } => {
                let parts = [
                    Body::ConeSide { c: *c, r0: *r0, r1: *r1, h: *h, flip: false },
                    Body::Disk { c: *c, r: *r0, up: false },
                    Body::Disk { c: add3(*c, [0.0, 0.0, *h]), r: *r1, up: true },
                ];
                parts
                    .iter()
                    .map(|b| b.project(p))
                    .min_by(|a, b| norm3(sub3(*a, p)).total_cmp(&norm3(sub3(*b, p))))
                    .unwrap()
            }
            Body::ConeSide { c, r0, r1, h, .. } => {
                let d = sub3(p, *c);
                let rho = d[0].hypot(d[1]);
                let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (d[0] / rho, d[1] / rho) };
                let (_, n) = Body::seg([rho, d[2]], [*r0, 0.0], [*r1, *h]);
                [c[0] + n[0] * ux, c[1] + n[0] * uy, c[2] + n[1]]
            }
            Body::Disk { c, r, .. } => {
                let d = sub3(p, *c);
                let rho = d[0].hypot(d[1]);
                let k = if rho > *r { r / rho } else { 1.0 };
                [c[0] + d[0] * k, c[1] + d[1] * k, c[2]]
            }
            Body::CylSide { c, r, h, .. } => {
                let d = sub3(p, *c);
                let rho = d[0].hypot(d[1]);
                let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (d[0] / rho, d[1] / rho) };
                [c[0] + r * ux, c[1] + r * uy, c[2] + d[2].clamp(0.0, *h)]
            }
            Body::Annulus { c, r_in, r_out, .. } => {
                let d = sub3(p, *c);
                let rho = d[0].hypot(d[1]);
                let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (d[0] / rho, d[1] / rho) };
                let k = rho.clamp(*r_in, *r_out);
                [c[0] + k * ux, c[1] + k * uy, c[2]]
            }
        }
    }
    /// Outward unit normal (outward from the solid) at the surface point nearest `p`.
    pub fn normal(&self, p: V3) -> V3 {
        match self {
            Body::Sphere { c, .. } => unit3(sub3(self.project(p), *c)),
            Body::Torus { c, big, .. } => {
                let q = self.project(p);
                let d = sub3(q, *c);
                let rho = d[0].hypot(d[1]).max(1e-300);
                unit3(sub3(q, [c[0] + big * d[0] / rho, c[1] + big * d[1] / rho, c[2]]))
            }
            Body::Cone { .. } => unit3(sub3(p, self.project(p))),
            Body::ConeSide { c, r0, r1, h, flip } => {
                let d = sub3(self.project(p), *c);
                let rho = d[0].hypot(d[1]);
                let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (d[0] / rho, d[1] / rho) };
                let s = h.hypot(r0 - r1);
                let n = [h / s * ux, h / s * uy, (r0 - r1) / s];
                if *flip {
                    mul3(n, -1.0)
                } else {
                    n
                }
            }
            Body::CylSide { c, inward, .. } => {
                let d = sub3(self.project(p), *c);
                let rho = d[0].hypot(d[1]).max(1e-300);
                let s = if *inward { -1.0 } else { 1.0 };
                [s * d[0] / rho, s * d[1] / rho, 0.0]
            }
            Body::Disk { up, .. } | Body::Annulus { up, .. } => [0.0, 0.0, if *up { 1.0 } else { -1.0 }],
        }
    }
    /// Point at the fractions `(u, v)`.
    pub fn point_at(&self, u: f64, v: f64) -> V3 {
        let (a, b) = (u * TAU, v * TAU);
        match self {
            Body::Sphere { c, r } => {
                // v runs from the south pole (0) to the north pole (1)
                let th = v * std::f64::consts::PI;
                [c[0] + r * th.sin() * a.cos(), c[1] + r * th.sin() * a.sin(), c[2] - r * th.cos()]
            }
            Body::Torus { c, big, small } => {
                let rho = big + small * b.cos();
                [c[0] + rho * a.cos(), c[1] + rho * a.sin(), c[2] + small * b.sin()]
            }
            Body::Cone { c, r0, r1, h } | Body::ConeSide { c, r0, r1, h, .. } => {
                let rho = r0 + (r1 - r0) * v;
                [c[0] + rho * a.cos(), c[1] + rho * a.sin(), c[2] + h * v]
            }
            Body::Disk { c, r, .. } => [c[0] + v * r * a.cos(), c[1] + v * r * a.sin(), c[2]],
            Body::CylSide { c, r, h, .. } => [c[0] + r * a.cos(), c[1] + r * a.sin(), c[2] + h * v],
            Body::Annulus { c, r_in, r_out, .. } => {
                let rho = r_in + (r_out - r_in) * v;
                [c[0] + rho * a.cos(), c[1] + rho * a.sin(), c[2]]
            }
        }
    }
    /// Fractions of the surface point nearest `p`.
    pub fn fractions(&self, p: V3) -> (f64, f64) {
        let q = self.project(p);
        let turn = |d: V3| (d[1].atan2(d[0]) / TAU).rem_euclid(1.0);
        match self {
            Body::Sphere { c, r } => {
                let d = sub3(q, *c);
                (turn(d), ((-d[2] / r).clamp(-1.0, 1.0).acos()) / std::f64::consts::PI)
            }
            Body::Torus { c, big, .. } => {
                let d = sub3(q, *c);
                let rho = d[0].hypot(d[1]);
                (turn(d), (d[2].atan2(rho - big) / TAU).rem_euclid(1.0))
            }
            Body::Cone { c, h, .. } | Body::ConeSide { c, h, .. } | Body::CylSide { c, h, .. } => {
                let d = sub3(q, *c);
                (turn(d), (d[2] / h).clamp(0.0, 1.0))
            }
            Body::Disk { c, r, .. } => {
                let d = sub3(q, *c);
                (turn(d), if *r > 0.0 { (d[0].hypot(d[1]) / r).clamp(0.0, 1.0) } else { 0.0 })
            }
            Body::Annulus { c, r_in, r_out, .. } => {
                let d = sub3(q, *c);
                let w = r_out - r_in;
                (turn(d), if w > 0.0 { ((d[0].hypot(d[1]) - r_in) / w).clamp(0.0, 1.0) } else { 0.0 })
            }
        }
    }
    pub fn radius_of_curvature(&self) -> f64 {
        match self {
            Body::Sphere { r, .. } => *r,
            Body::Torus { small, .. } => *small,
            Body::Cone { r0, r1, .. } | Body::ConeSide { r0, r1, .. } => r0.max(*r1),
            Body::Disk { r, .. } | Body::CylSide { r, .. } => *r,
            Body::Annulus { r_out, .. } => *r_out,
        }
    }
    pub fn key(&self, h: &mut Hasher64) {
        match self {
            Body::Sphere { c, r } => {
                h.u64(7).f64(c[0]).f64(c[1]).f64(c[2]).f64(*r);
            }
            Body::Torus { c, big, small } => {
                h.u64(8).f64(c[0]).f64(c[1]).f64(c[2]).f64(*big).f64(*small);
            }
            Body::Cone { c, r0, r1, h: hh } | Body::ConeSide { c, r0, r1, h: hh, .. } => {
                h.u64(9).f64(c[0]).f64(c[1]).f64(c[2]).f64(*r0).f64(*r1).f64(*hh);
            }
            Body::Disk { c, r, up } => {
                h.u64(10).f64(c[0]).f64(c[1]).f64(c[2]).f64(*r).u64(*up as u64);
            }
            Body::CylSide { c, r, h: hh, inward } => {
                h.u64(11).f64(c[0]).f64(c[1]).f64(c[2]).f64(*r).f64(*hh).u64(*inward as u64);
            }
            Body::Annulus { c, r_in, r_out, up } => {
                h.u64(12).f64(c[0]).f64(c[1]).f64(c[2]).f64(*r_in).f64(*r_out).u64(*up as u64);
            }
        }
    }
}

/// A solid of revolution: a closed counter-clockwise profile in the `(rho, z)` half plane (`rho >= 0`) turned once about the axis through
/// `c`. Exact volume (Pappus), distance and faces: one per profile segment off the axis (cone side, cylinder wall or flat ring), with a
/// circle edge at every profile corner off the axis.
#[derive(Clone, Debug, PartialEq)]
pub struct Revolved {
    pub c: V3,
    pub pts: Vec<V2>,
    /// role of the segment `pts[i] -> pts[i+1]`
    pub roles: Vec<String>,
}

/// One face of a revolved solid: its role, geometry, and the profile corner (index) at its end.
pub struct RevFace {
    pub role: String,
    pub body: Body,
    /// index of the profile segment
    pub seg: usize,
}

impl Revolved {
    pub fn volume(&self) -> f64 {
        let n = self.pts.len();
        let s: f64 = (0..n)
            .map(|i| {
                let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
                (a[0] + b[0]) * (a[0] * b[1] - b[0] * a[1])
            })
            .sum();
        TAU / 6.0 * s
    }
    pub fn bbox(&self) -> Aabb {
        let rm = self.pts.iter().map(|p| p[0]).fold(0.0, f64::max);
        let (z0, z1) = self.pts.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |a, p| (a.0.min(p[1]), a.1.max(p[1])));
        Aabb::new([self.c[0] - rm, self.c[1] - rm, self.c[2] + z0], [self.c[0] + rm, self.c[1] + rm, self.c[2] + z1])
    }
    fn on_axis(a: V2, b: V2, tol: f64) -> bool {
        a[0] <= tol && b[0] <= tol
    }
    /// Signed distance (negative inside) to the surface, ignoring the segments on the axis.
    pub fn sdf(&self, p: V3) -> f64 {
        let d = sub3(p, self.c);
        let q = [d[0].hypot(d[1]), d[2]];
        let n = self.pts.len();
        let (mut dist, mut inside) = (f64::INFINITY, false);
        for i in 0..n {
            let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
            if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) + a[0] {
                inside = !inside;
            }
            if !Revolved::on_axis(a, b, 0.0) {
                dist = dist.min(Body::seg(q, a, b).0);
            }
        }
        if inside {
            -dist
        } else {
            dist
        }
    }
    /// The faces (profile segments off the axis).
    pub fn faces(&self) -> Vec<RevFace> {
        let n = self.pts.len();
        let mut out = vec![];
        for i in 0..n {
            let (a, b) = (self.pts[i], self.pts[(i + 1) % n]);
            if Revolved::on_axis(a, b, 0.0) {
                continue;
            }
            let (dr, dz) = (b[0] - a[0], b[1] - a[1]);
            let role = format!("swept:{}", self.roles[i]);
            let at = |z: f64| [self.c[0], self.c[1], self.c[2] + z];
            let body = if dz == 0.0 {
                // flat ring; the solid is on the left of the travel direction, so the outward normal is +z when moving to smaller rho
                Body::Annulus { c: at(a[1]), r_in: a[0].min(b[0]), r_out: a[0].max(b[0]), up: dr < 0.0 }
            } else if dr == 0.0 {
                Body::CylSide { c: at(a[1].min(b[1])), r: a[0], h: dz.abs(), inward: dz < 0.0 }
            } else {
                let (lo, hi) = if a[1] < b[1] { (a, b) } else { (b, a) };
                Body::ConeSide { c: at(lo[1]), r0: lo[0], r1: hi[0], h: hi[1] - lo[1], flip: dz < 0.0 }
            };
            out.push(RevFace { role, body, seg: i });
        }
        out
    }
    /// A point on the surface away from the edges (the middle of the longest segment off the axis).
    pub fn surface_point(&self) -> V3 {
        let n = self.pts.len();
        let (a, b) = (0..n)
            .map(|i| (self.pts[i], self.pts[(i + 1) % n]))
            .filter(|(a, b)| !Revolved::on_axis(*a, *b, 0.0))
            .max_by(|x, y| dist2(x.0, x.1).total_cmp(&dist2(y.0, y.1)))
            .unwrap_or((self.pts[0], self.pts[1]));
        [self.c[0] + 0.5 * (a[0] + b[0]), self.c[1], self.c[2] + 0.5 * (a[1] + b[1])]
    }
    pub fn key(&self, h: &mut Hasher64) {
        h.u64(13).f64(self.c[0]).f64(self.c[1]).f64(self.c[2]);
        for (p, r) in self.pts.iter().zip(&self.roles) {
            h.f64(p[0]).f64(p[1]).str(r);
        }
    }
}

/// How the boundary pieces are named in 3D: a rectangle read as a box, a circle read as a cylinder, any profile extruded, or plain 2D.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Style {
    Plain,
    Box,
    Cylinder,
    Extrude,
}

#[derive(Clone, Debug)]
pub struct Prim {
    /// a solid of revolution (then `segs` is empty and the xy shape is only a placeholder)
    pub rev: Option<Revolved>,
    /// a polyhedral solid (then `segs` is empty and the xy shape is only a placeholder)
    pub poly: Option<Poly3>,
    /// a curved body (then `segs` is empty and the xy shape is only a placeholder)
    pub body: Option<Body>,
    /// z interval of the solid (a prism over this profile); `(0, 0)` for 2D models
    pub z: (f64, f64),
    /// roles of the bottom and top faces
    pub caps: [String; 2],
    pub feature: u32,
    /// instance name: feature name plus pattern indices (`hole[3]`)
    pub name: String,
    pub shape: LShape,
    pub xf: Xf2,
    pub segs: Vec<DSeg>,
    pub bbox: Aabb,
    /// helper primitives (cut half-planes) do not count towards the model size
    pub aux: bool,
    pub key: u64,
}

fn poly_area(p: &[V2]) -> f64 {
    0.5 * (0..p.len()).map(|i| cross2(p[i], p[(i + 1) % p.len()])).sum::<f64>()
}

impl LShape {
    /// Local segments (counter-clockwise) as `(geometry, role)`.
    pub(crate) fn local_segs(&self) -> Vec<(DGeom, String)> {
        let line = |p0: V2, p1: V2, r: &str| (DGeom::Line { p0, p1 }, r.to_string());
        let arc = |c: V2, r: f64, a0: f64, name: &str| {
            (DGeom::Arc { c, r, a0, sweep: std::f64::consts::FRAC_PI_2 }, name.to_string())
        };
        match self {
            LShape::Rect { lo, hi } => vec![
                line([lo[0], lo[1]], [hi[0], lo[1]], "bottom"),
                line([hi[0], lo[1]], [hi[0], hi[1]], "right"),
                line([hi[0], hi[1]], [lo[0], hi[1]], "top"),
                line([lo[0], hi[1]], [lo[0], lo[1]], "left"),
            ],
            LShape::Rounded { lo, hi, r } => {
                let r = *r;
                let (x0, y0, x1, y1) = (lo[0], lo[1], hi[0], hi[1]);
                let mut v = vec![];
                let h = std::f64::consts::FRAC_PI_2;
                let push_line = |v: &mut Vec<(DGeom, String)>, p0: V2, p1: V2, role: &str| {
                    if dist2(p0, p1) > 0.0 {
                        v.push(line(p0, p1, role));
                    }
                };
                push_line(&mut v, [x0 + r, y0], [x1 - r, y0], "bottom");
                v.push(arc([x1 - r, y0 + r], r, -h, "c_br"));
                push_line(&mut v, [x1, y0 + r], [x1, y1 - r], "right");
                v.push(arc([x1 - r, y1 - r], r, 0.0, "c_tr"));
                push_line(&mut v, [x1 - r, y1], [x0 + r, y1], "top");
                v.push(arc([x0 + r, y1 - r], r, h, "c_tl"));
                push_line(&mut v, [x0, y1 - r], [x0, y0 + r], "left");
                v.push(arc([x0 + r, y0 + r], r, 2.0 * h, "c_bl"));
                v
            }
            LShape::Circle { c, r } => vec![(DGeom::Arc { c: *c, r: *r, a0: 0.0, sweep: TAU }, "edge".into())],
            LShape::Ellipse { c, a, b } => vec![(DGeom::Ell { c: *c, a: *a, b: *b, phi: 0.0 }, "edge".into())],
            LShape::Poly { pts, names } => (0..pts.len())
                .map(|i| (DGeom::Line { p0: pts[i], p1: pts[(i + 1) % pts.len()] }, names[i].clone()))
                .collect(),
            LShape::Polyline { pts, names } => (0..pts.len().saturating_sub(1))
                .map(|i| (DGeom::Line { p0: pts[i], p1: pts[i + 1] }, names[i].clone()))
                .collect(),
            LShape::Contour { segs } => segs.iter().map(|s| (s.geom.clone(), s.role.clone())).collect(),
        }
    }

    /// Signed distance in the local frame (negative inside).
    pub(crate) fn sdf(&self, p: V2) -> f64 {
        let boxd = |lo: V2, hi: V2| {
            let (c, h) =
                ([0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])], [0.5 * (hi[0] - lo[0]), 0.5 * (hi[1] - lo[1])]);
            let q = [(p[0] - c[0]).abs() - h[0], (p[1] - c[1]).abs() - h[1]];
            q[0].max(0.0).hypot(q[1].max(0.0)) + q[0].max(q[1]).min(0.0)
        };
        match self {
            LShape::Rect { lo, hi } => boxd(*lo, *hi),
            LShape::Rounded { lo, hi, r } => boxd([lo[0] + r, lo[1] + r], [hi[0] - r, hi[1] - r]) - r,
            LShape::Circle { c, r } => dist2(p, *c) - r,
            LShape::Ellipse { c, a, b } => Curve::Ellipse { c: *c, a: *a, b: *b, phi: 0.0 }.sdf(p).unwrap_or(0.0),
            LShape::Poly { pts, .. } => {
                let n = pts.len();
                let (mut d2, mut inside) = (f64::INFINITY, false);
                for i in 0..n {
                    let (a, b) = (pts[i], pts[(i + 1) % n]);
                    let ab = sub2(b, a);
                    let t = (dot2(sub2(p, a), ab) / dot2(ab, ab)).clamp(0.0, 1.0);
                    let q = add2(a, mul2(ab, t));
                    d2 = d2.min(dot2(sub2(p, q), sub2(p, q)));
                    if (a[1] > p[1]) != (b[1] > p[1]) && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0] {
                        inside = !inside;
                    }
                }
                if inside {
                    -d2.sqrt()
                } else {
                    d2.sqrt()
                }
            }
            LShape::Polyline { pts, .. } => {
                let mut d2 = f64::INFINITY;
                for w in pts.windows(2) {
                    let (a, b) = (w[0], w[1]);
                    let ab = sub2(b, a);
                    let l2 = dot2(ab, ab);
                    let t = if l2 > 0.0 { (dot2(sub2(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                    let q = add2(a, mul2(ab, t));
                    let dp = sub2(p, q);
                    d2 = d2.min(dot2(dp, dp));
                }
                d2.sqrt()
            }
            LShape::Contour { segs } => {
                let (mut d, mut inside) = (f64::INFINITY, false);
                for s in segs {
                    match &s.geom {
                        DGeom::Line { p0, p1 } => {
                            let (a, b) = (*p0, *p1);
                            let ab = sub2(b, a);
                            let l2 = dot2(ab, ab);
                            let t = if l2 > 0.0 { (dot2(sub2(p, a), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
                            let q = add2(a, mul2(ab, t));
                            d = d.min(dist2(p, q));
                            if (a[1] > p[1]) != (b[1] > p[1])
                                && p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0]
                            {
                                inside = !inside;
                            }
                        }
                        DGeom::Arc { c, r, a0, sweep } => {
                            let span = sweep.abs();
                            if span >= TAU - 1e-12 {
                                let dc = dist2(p, *c);
                                d = d.min((dc - *r).abs());
                                if dc < *r {
                                    inside = !inside;
                                }
                            } else {
                                let (a_lo, a_hi) = if *sweep >= 0.0 {
                                    let lo = a0.rem_euclid(TAU);
                                    (lo, lo + *sweep)
                                } else {
                                    let lo = (a0 + *sweep).rem_euclid(TAU);
                                    (lo, lo - *sweep)
                                };
                                let p_start = [c[0] + r * a0.cos(), c[1] + r * a0.sin()];
                                let p_end = [c[0] + r * (a0 + sweep).cos(), c[1] + r * (a0 + sweep).sin()];
                                let (p_lo, p_hi) = if *sweep >= 0.0 { (p_start, p_end) } else { (p_end, p_start) };
                                d = d.min(dist2(p, p_lo)).min(dist2(p, p_hi));
                                let v = sub2(p, *c);
                                if v != [0.0, 0.0] {
                                    let th = v[1].atan2(v[0]).rem_euclid(TAU);
                                    if (Curve::Circle { c: *c, r: *r }).in_range(th, a_lo, a_hi, 0.0) {
                                        d = d.min((norm2(v) - *r).abs());
                                    }
                                }
                                let hpi = std::f64::consts::FRAC_PI_2;
                                let mut cuts = [a_lo, a_hi, 0.0, 0.0, 0.0, 0.0];
                                let mut n_cuts = 2usize;
                                for k in 0..4 {
                                    let tk = hpi * (1 + 2 * k) as f64;
                                    if tk > a_lo + 1e-12 && tk < a_hi - 1e-12 {
                                        cuts[n_cuts] = tk;
                                        n_cuts += 1;
                                    }
                                }
                                cuts[..n_cuts].sort_by(|x, y| x.total_cmp(y));
                                for w in cuts[..n_cuts].windows(2) {
                                    let (t0, t1) = (w[0], w[1]);
                                    let q0 = if t0 == a_lo { p_lo } else { [c[0] + r * t0.cos(), c[1] + r * t0.sin()] };
                                    let q1 = if t1 == a_hi { p_hi } else { [c[0] + r * t1.cos(), c[1] + r * t1.sin()] };
                                    if (q0[1] > p[1]) != (q1[1] > p[1]) {
                                        let dy = p[1] - c[1];
                                        let dx = (r * r - dy * dy).max(0.0).sqrt();
                                        let sgn = if (0.5 * (t0 + t1)).cos() >= 0.0 { 1.0 } else { -1.0 };
                                        if p[0] < c[0] + sgn * dx {
                                            inside = !inside;
                                        }
                                    }
                                }
                            }
                        }
                        DGeom::Ell { c, a, b, phi } => {
                            let ed = Curve::Ellipse { c: *c, a: *a, b: *b, phi: *phi }.sdf(p).unwrap_or(0.0);
                            d = d.min(ed.abs());
                            if ed < 0.0 {
                                inside = !inside;
                            }
                        }
                        DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                            let span = sweep.abs();
                            if span >= TAU - 1e-12 {
                                let ed = Curve::Ellipse { c: *c, a: *a, b: *b, phi: *phi }.sdf(p).unwrap_or(0.0);
                                d = d.min(ed.abs());
                                if ed < 0.0 {
                                    inside = !inside;
                                }
                            } else {
                                let (cv, t_lo, t_hi) = canonical_ellipse_range(*c, *a, *b, *phi, *a0, *sweep);
                                let p_lo = cv.eval(t_lo);
                                let p_hi = cv.eval(t_hi);
                                d = d.min(dist2(p, p_lo)).min(dist2(p, p_hi));
                                let (t_cl, q_cl) = cv.closest(p);
                                if cv.in_range(t_cl, t_lo, t_hi, 0.0) {
                                    d = d.min(dist2(p, q_cl));
                                }
                                let (aa, bb, pphi) = match cv {
                                    Curve::Ellipse { a, b, phi, .. } => (a, b, phi),
                                    _ => (1.0, 1.0, 0.0),
                                };
                                // Exact interior roots of y'(t) = -a*sin(phi)*sin(t) + b*cos(phi)*cos(t) = 0
                                let t_ext = (bb * pphi.cos()).atan2(aa * pphi.sin());
                                let mut cuts = [t_lo, t_hi, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
                                let mut n_cuts = 2usize;
                                let pi = std::f64::consts::PI;
                                let k0 = ((t_lo - t_ext) / pi).floor() as i64 - 1;
                                let k1 = ((t_hi - t_ext) / pi).ceil() as i64 + 1;
                                for k in k0..=k1 {
                                    let tk = t_ext + (k as f64) * pi;
                                    if tk > t_lo + 1e-12 && tk < t_hi - 1e-12 && n_cuts < cuts.len() {
                                        cuts[n_cuts] = tk;
                                        n_cuts += 1;
                                    }
                                }
                                cuts[..n_cuts].sort_by(|x, y| x.total_cmp(y));
                                for w in cuts[..n_cuts].windows(2) {
                                    let (t0, t1) = (w[0], w[1]);
                                    let q0 = if t0 == t_lo { p_lo } else { cv.eval(t0) };
                                    let q1 = if t1 == t_hi { p_hi } else { cv.eval(t1) };
                                    if (q0[1] > p[1]) != (q1[1] > p[1]) {
                                        let mut lo = t0;
                                        let mut hi = t1;
                                        let lo_above = q0[1] > p[1];
                                        for _ in 0..60 {
                                            let mid = 0.5 * (lo + hi);
                                            if (cv.eval(mid)[1] > p[1]) == lo_above {
                                                lo = mid;
                                            } else {
                                                hi = mid;
                                            }
                                        }
                                        let x_hit = cv.eval(0.5 * (lo + hi))[0];
                                        if p[0] < x_hit {
                                            inside = !inside;
                                        }
                                    }
                                }
                            }
                        }
                        DGeom::QuadBezier { p0, p1, p2 } => {
                            let c = Curve::QuadraticBezier { p0: *p0, p1: *p1, p2: *p2 };
                            let (t_cl, q_cl) = c.closest(p);
                            let q_cl = if (0.0..=1.0).contains(&t_cl) { q_cl } else { c.eval(t_cl.clamp(0.0, 1.0)) };
                            d = d.min(dist2(p, q_cl)).min(dist2(p, *p0)).min(dist2(p, *p2));
                            // Split at interior y'(t) = 0 extremum for exact y-monotone ray parity
                            let ay = p0[1] - 2.0 * p1[1] + p2[1];
                            let by = 2.0 * (p1[1] - p0[1]);
                            let mut cuts = [0.0_f64, 1.0, 0.0];
                            let mut n_cuts = 2usize;
                            if ay.abs() > 1e-30 {
                                let te = -by / (2.0 * ay);
                                if te > 1e-12 && te < 1.0 - 1e-12 {
                                    cuts[n_cuts] = te;
                                    n_cuts += 1;
                                }
                            }
                            cuts[..n_cuts].sort_by(|x, y| x.total_cmp(y));
                            for w in cuts[..n_cuts].windows(2) {
                                let (t0, t1) = (w[0], w[1]);
                                let q0 = if t0 == 0.0 { *p0 } else { c.eval(t0) };
                                let q1 = if t1 == 1.0 { *p2 } else { c.eval(t1) };
                                if (q0[1] > p[1]) != (q1[1] > p[1]) {
                                    let mut lo = t0;
                                    let mut hi = t1;
                                    let lo_above = q0[1] > p[1];
                                    for _ in 0..60 {
                                        let mid = 0.5 * (lo + hi);
                                        if (c.eval(mid)[1] > p[1]) == lo_above {
                                            lo = mid;
                                        } else {
                                            hi = mid;
                                        }
                                    }
                                    let x_hit = c.eval(0.5 * (lo + hi))[0];
                                    if p[0] < x_hit {
                                        inside = !inside;
                                    }
                                }
                            }
                        }
                        DGeom::CubicBezier { p0, p1, p2, p3 } => {
                            let c = Curve::CubicBezier { p0: *p0, p1: *p1, p2: *p2, p3: *p3 };
                            let (t_cl, q_cl) = c.closest(p);
                            let q_cl = if (0.0..=1.0).contains(&t_cl) { q_cl } else { c.eval(t_cl.clamp(0.0, 1.0)) };
                            d = d.min(dist2(p, q_cl)).min(dist2(p, *p0)).min(dist2(p, *p3));
                            // Split at interior roots of y'(t)/3 = a*t^2 + 2*b*t + c = 0
                            let cy = p1[1] - p0[1];
                            let by = p2[1] - 2.0 * p1[1] + p0[1];
                            let ay = p3[1] - 3.0 * p2[1] + 3.0 * p1[1] - p0[1];
                            let mut cuts = [0.0_f64, 1.0, 0.0, 0.0];
                            let mut n_cuts = 2usize;
                            let scale = ay.abs().max(by.abs()).max(cy.abs());
                            if ay.abs() <= 1e-14 * scale.max(1e-30) {
                                if by.abs() > 1e-30 {
                                    let r = -cy / (2.0 * by);
                                    if r > 1e-12 && r < 1.0 - 1e-12 {
                                        cuts[n_cuts] = r;
                                        n_cuts += 1;
                                    }
                                }
                            } else {
                                let disc = by * by - ay * cy;
                                if disc >= 0.0 {
                                    let s = disc.sqrt();
                                    for r in [(-by - s) / ay, (-by + s) / ay] {
                                        if r > 1e-12 && r < 1.0 - 1e-12 {
                                            cuts[n_cuts] = r;
                                            n_cuts += 1;
                                        }
                                    }
                                }
                            }
                            cuts[..n_cuts].sort_by(|x, y| x.total_cmp(y));
                            for w in cuts[..n_cuts].windows(2) {
                                let (t0, t1) = (w[0], w[1]);
                                let q0 = if t0 == 0.0 { *p0 } else { c.eval(t0) };
                                let q1 = if t1 == 1.0 { *p3 } else { c.eval(t1) };
                                if (q0[1] > p[1]) != (q1[1] > p[1]) {
                                    let mut lo = t0;
                                    let mut hi = t1;
                                    let lo_above = q0[1] > p[1];
                                    for _ in 0..60 {
                                        let mid = 0.5 * (lo + hi);
                                        if (c.eval(mid)[1] > p[1]) == lo_above {
                                            lo = mid;
                                        } else {
                                            hi = mid;
                                        }
                                    }
                                    let x_hit = c.eval(0.5 * (lo + hi))[0];
                                    if p[0] < x_hit {
                                        inside = !inside;
                                    }
                                }
                            }
                        }
                    }
                }
                if inside {
                    -d
                } else {
                    d
                }
            }
        }
    }

    pub(crate) fn hash(&self, h: &mut Hasher64) {
        match self {
            LShape::Rect { lo, hi } => {
                h.u64(1).f64(lo[0]).f64(lo[1]).f64(hi[0]).f64(hi[1]);
            }
            LShape::Rounded { lo, hi, r } => {
                h.u64(2).f64(lo[0]).f64(lo[1]).f64(hi[0]).f64(hi[1]).f64(*r);
            }
            LShape::Circle { c, r } => {
                h.u64(3).f64(c[0]).f64(c[1]).f64(*r);
            }
            LShape::Ellipse { c, a, b } => {
                h.u64(4).f64(c[0]).f64(c[1]).f64(*a).f64(*b);
            }
            LShape::Poly { pts, names } => {
                h.u64(5);
                for (p, n) in pts.iter().zip(names) {
                    h.f64(p[0]).f64(p[1]).str(n);
                }
            }
            LShape::Polyline { pts, names } => {
                h.u64(7).u64(pts.len() as u64);
                for p in pts {
                    h.f64(p[0]).f64(p[1]);
                }
                for n in names {
                    h.str(n);
                }
            }
            LShape::Contour { segs } => {
                h.u64(6);
                for s in segs {
                    match &s.geom {
                        DGeom::Line { p0, p1 } => {
                            h.u64(1).f64(p0[0]).f64(p0[1]).f64(p1[0]).f64(p1[1]);
                        }
                        DGeom::Arc { c, r, a0, sweep } => {
                            h.u64(2).f64(c[0]).f64(c[1]).f64(*r).f64(*a0).f64(*sweep);
                        }
                        DGeom::Ell { c, a, b, phi } => {
                            h.u64(3).f64(c[0]).f64(c[1]).f64(*a).f64(*b).f64(*phi);
                        }
                        DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                            h.u64(6).f64(c[0]).f64(c[1]).f64(*a).f64(*b).f64(*phi).f64(*a0).f64(*sweep);
                        }
                        DGeom::QuadBezier { p0, p1, p2 } => {
                            h.u64(4).f64(p0[0]).f64(p0[1]).f64(p1[0]).f64(p1[1]).f64(p2[0]).f64(p2[1]);
                        }
                        DGeom::CubicBezier { p0, p1, p2, p3 } => {
                            h.u64(5)
                                .f64(p0[0])
                                .f64(p0[1])
                                .f64(p1[0])
                                .f64(p1[1])
                                .f64(p2[0])
                                .f64(p2[1])
                                .f64(p3[0])
                                .f64(p3[1]);
                        }
                    }
                    h.str(&s.role);
                }
            }
        }
    }
}

/// Maps an ellipse arc `(c, a, b, phi, a0, sweep)` onto the canonical `Curve::Ellipse` (`a >= b`,
/// `phi in (-pi/2, pi/2]`) and returns `(curve, t_lo, t_hi)` with `t_hi >= t_lo`.
pub(crate) fn canonical_ellipse_range(c: V2, a: f64, b: f64, phi: f64, a0: f64, sweep: f64) -> (Curve, f64, f64) {
    let cv = crate::curve::canonical_ellipse(c, a, b, phi, 0.0);
    let (phi_swapped, swap_shift) =
        if a >= b { (phi, 0.0) } else { (phi + std::f64::consts::FRAC_PI_2, -std::f64::consts::FRAC_PI_2) };
    let pphi = match cv {
        Curve::Ellipse { phi, .. } => phi,
        _ => phi_swapped,
    };
    let pi_k = ((pphi - phi_swapped) / std::f64::consts::PI).round() as i64;
    let pi_shift = if pi_k.rem_euclid(2) != 0 { std::f64::consts::PI } else { 0.0 };
    let t_start = a0 + swap_shift + pi_shift;
    let (t_lo, t_hi) = if sweep >= 0.0 {
        let lo = t_start.rem_euclid(TAU);
        (lo, lo + sweep)
    } else {
        let lo = (t_start + sweep).rem_euclid(TAU);
        (lo, lo - sweep)
    };
    (cv, t_lo, t_hi)
}

impl DGeom {
    pub fn curve_range(&self) -> (Curve, f64, f64) {
        match self {
            DGeom::Line { p0, p1 } => {
                let (c, rev) = crate::curve::canonical_line(*p0, sub2(*p1, *p0));
                let (a, b) = (c.closest(*p0).0, c.closest(*p1).0);
                let _ = rev;
                (c, a.min(b), a.max(b))
            }
            DGeom::Arc { c, r, a0, sweep } => {
                if *sweep >= 0.0 {
                    let a = a0.rem_euclid(TAU);
                    (Curve::Circle { c: *c, r: *r }, a, a + sweep)
                } else {
                    let a = (a0 + sweep).rem_euclid(TAU);
                    (Curve::Circle { c: *c, r: *r }, a, a - sweep)
                }
            }
            DGeom::Ell { c, a, b, phi } => (crate::curve::canonical_ellipse(*c, *a, *b, *phi, 0.0), 0.0, TAU),
            DGeom::EllArc { c, a, b, phi, a0, sweep } => canonical_ellipse_range(*c, *a, *b, *phi, *a0, *sweep),
            DGeom::QuadBezier { p0, p1, p2 } => (Curve::QuadraticBezier { p0: *p0, p1: *p1, p2: *p2 }, 0.0, 1.0),
            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                (Curve::CubicBezier { p0: *p0, p1: *p1, p2: *p2, p3: *p3 }, 0.0, 1.0)
            }
        }
    }
    pub(crate) fn map(&self, xf: &Xf2) -> DGeom {
        match self {
            DGeom::Line { p0, p1 } => DGeom::Line { p0: xf.apply(*p0), p1: xf.apply(*p1) },
            DGeom::Arc { c, r, a0, sweep } => {
                let c2 = xf.apply(*c);
                let at = |a: f64| xf.apply([c[0] + r * a.cos(), c[1] + r * a.sin()]);
                let start = if xf.mirrored() { at(a0 + sweep) } else { at(*a0) };
                let v = sub2(start, c2);
                DGeom::Arc { c: c2, r: r * xf.scale(), a0: v[1].atan2(v[0]), sweep: *sweep }
            }
            DGeom::Ell { c, a, b, phi } => {
                let (sp, cp) = phi.sin_cos();
                let e1 = xf.apply_dir([cp, sp]);
                DGeom::Ell { c: xf.apply(*c), a: a * xf.scale(), b: b * xf.scale(), phi: e1[1].atan2(e1[0]) }
            }
            DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                let (sp, cp) = phi.sin_cos();
                let e1 = xf.apply_dir([cp, sp]);
                let new_a0 = if xf.mirrored() { -(a0 + sweep) } else { *a0 };
                DGeom::EllArc {
                    c: xf.apply(*c),
                    a: a * xf.scale(),
                    b: b * xf.scale(),
                    phi: e1[1].atan2(e1[0]),
                    a0: new_a0,
                    sweep: *sweep,
                }
            }
            DGeom::QuadBezier { p0, p1, p2 } => {
                DGeom::QuadBezier { p0: xf.apply(*p0), p1: xf.apply(*p1), p2: xf.apply(*p2) }
            }
            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                DGeom::CubicBezier { p0: xf.apply(*p0), p1: xf.apply(*p1), p2: xf.apply(*p2), p3: xf.apply(*p3) }
            }
        }
    }

    pub(crate) fn endpoints(&self) -> (V2, V2) {
        match *self {
            DGeom::Line { p0, p1 } => (p0, p1),
            DGeom::Arc { c, r, a0, sweep } => (
                [c[0] + r * a0.cos(), c[1] + r * a0.sin()],
                [c[0] + r * (a0 + sweep).cos(), c[1] + r * (a0 + sweep).sin()],
            ),
            DGeom::Ell { c, a, b, phi } => {
                let p = [c[0] + a * phi.cos(), c[1] + a * phi.sin()];
                let _ = b;
                (p, p)
            }
            DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                let (sp, cp) = phi.sin_cos();
                let eval_e = |th: f64| -> V2 {
                    let (st, ct) = th.sin_cos();
                    let (lx, ly) = (a * ct, b * st);
                    [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
                };
                (eval_e(a0), eval_e(a0 + sweep))
            }
            DGeom::QuadBezier { p0, p2, .. } => (p0, p2),
            DGeom::CubicBezier { p0, p3, .. } => (p0, p3),
        }
    }

    pub(crate) fn reversed(&self) -> DGeom {
        match *self {
            DGeom::Line { p0, p1 } => DGeom::Line { p0: p1, p1: p0 },
            DGeom::Arc { c, r, a0, sweep } => DGeom::Arc { c, r, a0: a0 + sweep, sweep: -sweep },
            DGeom::Ell { c, a, b, phi } => DGeom::Ell { c, a, b, phi },
            DGeom::EllArc { c, a, b, phi, a0, sweep } => DGeom::EllArc { c, a, b, phi, a0: a0 + sweep, sweep: -sweep },
            DGeom::QuadBezier { p0, p1, p2 } => DGeom::QuadBezier { p0: p2, p1, p2: p0 },
            DGeom::CubicBezier { p0, p1, p2, p3 } => DGeom::CubicBezier { p0: p3, p1: p2, p2: p1, p3: p0 },
        }
    }

    pub(crate) fn length(&self) -> f64 {
        match *self {
            DGeom::Line { p0, p1 } => dist2(p0, p1),
            DGeom::Arc { r, sweep, .. } => r * sweep.abs(),
            DGeom::Ell { .. } | DGeom::EllArc { .. } | DGeom::QuadBezier { .. } | DGeom::CubicBezier { .. } => {
                let (c, a, b) = self.curve_range();
                c.length(a, b)
            }
        }
    }

    pub(crate) fn eval_u(&self, u: f64) -> V2 {
        let u = u.clamp(0.0, 1.0);
        match *self {
            DGeom::Line { p0, p1 } => [p0[0] + (p1[0] - p0[0]) * u, p0[1] + (p1[1] - p0[1]) * u],
            DGeom::Arc { c, r, a0, sweep } => {
                let ang = a0 + sweep * u;
                [c[0] + r * ang.cos(), c[1] + r * ang.sin()]
            }
            DGeom::Ell { c, a, b, phi } => Curve::Ellipse { c, a, b, phi }.eval(u * TAU),
            DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                let th = a0 + sweep * u;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (a * ct, b * st);
                [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
            }
            DGeom::QuadBezier { p0, p1, p2 } => Curve::QuadraticBezier { p0, p1, p2 }.eval(u),
            DGeom::CubicBezier { p0, p1, p2, p3 } => Curve::CubicBezier { p0, p1, p2, p3 }.eval(u),
        }
    }

    pub(crate) fn deriv_u(&self, u: f64) -> V2 {
        let u = u.clamp(0.0, 1.0);
        match *self {
            DGeom::Line { p0, p1 } => sub2(p1, p0),
            DGeom::Arc { r, a0, sweep, .. } => {
                let ang = a0 + sweep * u;
                [-r * sweep * ang.sin(), r * sweep * ang.cos()]
            }
            DGeom::Ell { c, a, b, phi } => mul2(Curve::Ellipse { c, a, b, phi }.deriv(u * TAU), TAU),
            DGeom::EllArc { a, b, phi, a0, sweep, .. } => {
                let th = a0 + sweep * u;
                let (sp, cp) = phi.sin_cos();
                let (st, ct) = th.sin_cos();
                let (lx, ly) = (-a * sweep * st, b * sweep * ct);
                [cp * lx - sp * ly, sp * lx + cp * ly]
            }
            DGeom::QuadBezier { p0, p1, p2 } => Curve::QuadraticBezier { p0, p1, p2 }.deriv(u),
            DGeom::CubicBezier { p0, p1, p2, p3 } => Curve::CubicBezier { p0, p1, p2, p3 }.deriv(u),
        }
    }

    pub(crate) fn unit_tangent_u(&self, u: f64) -> V2 {
        let d = self.deriv_u(u);
        let l = norm2(d);
        if l > 1e-30 {
            mul2(d, 1.0 / l)
        } else {
            // Degenerate endpoint derivative (e.g. repeated control points): fallback to secant.
            let eps = 1e-5;
            let (ua, ub) = if u < 0.5 { (u, (u + eps).min(1.0)) } else { ((u - eps).max(0.0), u) };
            let s = sub2(self.eval_u(ub), self.eval_u(ua));
            let sl = norm2(s);
            if sl > 1e-30 {
                mul2(s, 1.0 / sl)
            } else {
                [1.0, 0.0]
            }
        }
    }

    pub(crate) fn green_signed(&self, o: V2) -> f64 {
        match *self {
            DGeom::Line { p0, p1 } => cross2(sub2(p0, o), sub2(p1, o)),
            DGeom::Arc { sweep, .. } | DGeom::EllArc { sweep, .. } => {
                let (c, a, b) = self.curve_range();
                let g = c.green(a, b, o);
                if sweep < 0.0 {
                    -g
                } else {
                    g
                }
            }
            _ => {
                let (c, a, b) = self.curve_range();
                c.green(a, b, o)
            }
        }
    }

    /// Fractional parameter `u in [0, 1]` located `s_from_start` arc-length units from start.
    pub(crate) fn param_at_arc_length(&self, s_from_start: f64) -> f64 {
        let total = self.length();
        if total <= 0.0 || s_from_start <= 0.0 {
            return 0.0;
        }
        if s_from_start >= total {
            return 1.0;
        }
        match *self {
            DGeom::Line { .. } | DGeom::Arc { .. } => (s_from_start / total).clamp(0.0, 1.0),
            _ => {
                let rev = matches!(*self, DGeom::EllArc { sweep, .. } if sweep < 0.0);
                let target_from_a = if rev { total - s_from_start } else { s_from_start };
                let (cv, a, b) = self.curve_range();
                let mut lo = a;
                let mut hi = b;
                let mut u = a + (b - a) * (target_from_a / total);
                for _ in 0..48 {
                    let cur = cv.length(a, u) - target_from_a;
                    if cur.abs() <= 1e-13 * total || (hi - lo) <= 1e-14 * (b - a).abs() {
                        break;
                    }
                    if cur < 0.0 {
                        lo = u;
                    } else {
                        hi = u;
                    }
                    let sp = norm2(cv.deriv(u));
                    let next = if sp > 1e-30 { u - cur / sp } else { 0.5 * (lo + hi) };
                    u = if next > lo && next < hi { next } else { 0.5 * (lo + hi) };
                }
                let frac = ((u - a) / (b - a)).clamp(0.0, 1.0);
                if rev {
                    1.0 - frac
                } else {
                    frac
                }
            }
        }
    }

    /// Trims to parameter sub-interval `[u0, u1]` within `[0, 1]` along traversal.
    pub(crate) fn trim_params(&self, u0: f64, u1: f64) -> Option<DGeom> {
        let u0 = u0.clamp(0.0, 1.0);
        let u1 = u1.clamp(0.0, 1.0);
        if u1 - u0 <= 1e-12 {
            return None;
        }
        Some(match *self {
            DGeom::Line { p0, p1 } => DGeom::Line {
                p0: [p0[0] + (p1[0] - p0[0]) * u0, p0[1] + (p1[1] - p0[1]) * u0],
                p1: [p0[0] + (p1[0] - p0[0]) * u1, p0[1] + (p1[1] - p0[1]) * u1],
            },
            DGeom::Arc { c, r, a0, sweep } => DGeom::Arc { c, r, a0: a0 + sweep * u0, sweep: sweep * (u1 - u0) },
            DGeom::EllArc { c, a, b, phi, a0, sweep } => {
                DGeom::EllArc { c, a, b, phi, a0: a0 + sweep * u0, sweep: sweep * (u1 - u0) }
            }
            DGeom::QuadBezier { p0, p1, p2 } => {
                let lerp = |a: V2, b: V2, t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
                let blossom = |s: f64, t: f64| {
                    let q0 = lerp(p0, p1, s);
                    let q1 = lerp(p1, p2, s);
                    lerp(q0, q1, t)
                };
                DGeom::QuadBezier { p0: blossom(u0, u0), p1: blossom(u0, u1), p2: blossom(u1, u1) }
            }
            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                let lerp = |a: V2, b: V2, t: f64| [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t];
                let blossom = |r: f64, s: f64, t: f64| {
                    let a0 = lerp(p0, p1, r);
                    let a1 = lerp(p1, p2, r);
                    let a2 = lerp(p2, p3, r);
                    let b0 = lerp(a0, a1, s);
                    let b1 = lerp(a1, a2, s);
                    lerp(b0, b1, t)
                };
                DGeom::CubicBezier {
                    p0: blossom(u0, u0, u0),
                    p1: blossom(u0, u0, u1),
                    p2: blossom(u0, u1, u1),
                    p3: blossom(u1, u1, u1),
                }
            }
            DGeom::Ell { c, a, b, phi } => {
                // Convert trimmed ellipse arc to accurate cubic Béziers if trimmed strictly;
                // callers split or handle via ContourSeg/subdivision when needed.
                let _ = (c, a, b, phi);
                return None;
            }
        })
    }
}

pub(crate) fn dgeom_dist(g: &DGeom, p: V2) -> f64 {
    match *g {
        DGeom::Line { p0, p1 } => {
            let ab = sub2(p1, p0);
            let l2 = dot2(ab, ab);
            let t = if l2 > 0.0 { (dot2(sub2(p, p0), ab) / l2).clamp(0.0, 1.0) } else { 0.0 };
            dist2(p, add2(p0, mul2(ab, t)))
        }
        DGeom::Arc { c, r, a0: _, sweep } => {
            if sweep.abs() >= TAU - 1e-12 {
                return (dist2(p, c) - r).abs();
            }
            let (p_start, p_end) = g.endpoints();
            let mut d = dist2(p, p_start).min(dist2(p, p_end));
            let v = sub2(p, c);
            if v != [0.0, 0.0] {
                let (cv, a_lo, a_hi) = g.curve_range();
                let th = v[1].atan2(v[0]).rem_euclid(TAU);
                if cv.in_range(th, a_lo, a_hi, 0.0) {
                    d = d.min((norm2(v) - r).abs());
                }
            }
            d
        }
        DGeom::Ell { c, a, b, phi } => Curve::Ellipse { c, a, b, phi }.sdf(p).unwrap_or(0.0).abs(),
        DGeom::EllArc { sweep, .. } => {
            let (cv, a_lo, a_hi) = g.curve_range();
            if sweep.abs() >= TAU - 1e-12 {
                return cv.sdf(p).unwrap_or(0.0).abs();
            }
            let (p_start, p_end) = g.endpoints();
            let mut d = dist2(p, p_start).min(dist2(p, p_end));
            let (t_cl, q_cl) = cv.closest(p);
            if cv.in_range(t_cl, a_lo, a_hi, 0.0) {
                d = d.min(dist2(p, q_cl));
            }
            d
        }
        DGeom::QuadBezier { p0, p1, p2 } => {
            let cv = Curve::QuadraticBezier { p0, p1, p2 };
            let (t, q) = cv.closest(p);
            let q = if (0.0..=1.0).contains(&t) { q } else { cv.eval(t.clamp(0.0, 1.0)) };
            dist2(p, q).min(dist2(p, p0)).min(dist2(p, p2))
        }
        DGeom::CubicBezier { p0, p1, p2, p3 } => {
            let cv = Curve::CubicBezier { p0, p1, p2, p3 };
            let (t, q) = cv.closest(p);
            let q = if (0.0..=1.0).contains(&t) { q } else { cv.eval(t.clamp(0.0, 1.0)) };
            dist2(p, q).min(dist2(p, p0)).min(dist2(p, p3))
        }
    }
}

pub(crate) fn dsegs_bbox(segs: &[DSeg]) -> Aabb {
    let mut bb = Aabb::EMPTY;
    for s in segs {
        let (c, a, b) = s.geom.curve_range();
        bb = bb.union(&c.bbox(a, b));
    }
    bb
}

pub(crate) fn dsegs_signed_area(segs: &[DSeg]) -> f64 {
    let bb = dsegs_bbox(segs);
    if bb.is_empty() {
        return 0.0;
    }
    let c = bb.center();
    let o = [c[0], c[1]];
    0.5 * segs.iter().map(|s| s.geom.green_signed(o)).sum::<f64>()
}

fn cubic_self_intersects(p0: V2, p1: V2, p2: V2, p3: V2, span: f64) -> bool {
    // B(t) = a t^3 + b t^2 + c t + d
    let c = [3.0 * (p1[0] - p0[0]), 3.0 * (p1[1] - p0[1])];
    let b = [3.0 * (p2[0] - 2.0 * p1[0] + p0[0]), 3.0 * (p2[1] - 2.0 * p1[1] + p0[1])];
    let a = [p3[0] - 3.0 * p2[0] + 3.0 * p1[0] - p0[0], p3[1] - 3.0 * p2[1] + 3.0 * p1[1] - p0[1]];
    let ab = cross2(a, b);
    let ac = cross2(a, c);
    let bc = cross2(b, c);
    let scale = span * span;
    if ab.abs() <= 1e-12 * scale {
        // Collinear/degenerate direction: check if derivative reverses along dominant chord direction.
        let mut ref_d = sub2(p3, p0);
        if norm2(ref_d) <= 1e-12 * span {
            ref_d = c;
        }
        let rl = norm2(ref_d);
        if rl <= 1e-30 {
            return false;
        }
        let u = mul2(ref_d, 1.0 / rl);
        let cv = Curve::CubicBezier { p0, p1, p2, p3 };
        let samples = 32;
        let mut has_pos = false;
        let mut has_neg = false;
        for i in 0..=samples {
            let dp = dot2(cv.deriv((i as f64) / (samples as f64)), u);
            if dp > 1e-9 * span {
                has_pos = true;
            }
            if dp < -1e-9 * span {
                has_neg = true;
            }
        }
        return has_pos && has_neg && ac.abs() <= 1e-10 * scale && bc.abs() <= 1e-10 * scale;
    }
    let s = -ac / ab;
    let sp = bc / ab;
    let p = s * s - sp;
    let resid = [a[0] * sp + b[0] * s + c[0], a[1] * sp + b[1] * s + c[1]];
    if norm2(resid) > 1e-8 * span {
        return false;
    }
    let disc = s * s - 4.0 * p;
    if disc <= 1e-14 {
        return false;
    }
    let sd = disc.sqrt();
    let t1 = 0.5 * (s - sd);
    let t2 = 0.5 * (s + sd);
    t1 >= -1e-9 && t2 <= 1.0 + 1e-9 && (t2 - t1) > 1e-7 && !(t1 <= 1e-7 && t2 >= 1.0 - 1e-7)
}

pub(crate) fn validate_and_orient_contour(mut segs: Vec<DSeg>, op_name: &str) -> GeomResult<Vec<DSeg>> {
    if segs.is_empty() {
        return Err(GeomError(format!("Contour '{}' cannot be empty", op_name)));
    }
    let bb = dsegs_bbox(&segs);
    let span = bb.diagonal().max(1e-12);
    let n = segs.len();
    for (i, s) in segs.iter().enumerate() {
        let len = s.geom.length();
        if !len.is_finite() || len <= 1e-13 * span {
            return Err(GeomError(format!(
                "Contour '{}' segment {i} ('{}') collapsed to degenerate zero length",
                op_name, s.role
            )));
        }
        if let DGeom::CubicBezier { p0, p1, p2, p3 } = s.geom {
            if cubic_self_intersects(p0, p1, p2, p3, span) {
                return Err(GeomError(format!(
                    "Contour '{}' segment {i} ('{}') is invalid: cubic Bézier self-intersects",
                    op_name, s.role
                )));
            }
        }
    }
    if n == 1 {
        let single_closed = matches!(segs[0].geom, DGeom::Ell { .. })
            || matches!(
                segs[0].geom,
                DGeom::Arc { sweep, .. } | DGeom::EllArc { sweep, .. } if sweep.abs() >= TAU - 1e-12
            );
        if !single_closed {
            return Err(GeomError(format!("Contour '{}' has a single open segment and is not closed", op_name)));
        }
    } else {
        let gap_tol = 1e-6 * span.max(1e-9);
        for i in 0..n {
            let j = (i + 1) % n;
            let (_, e0) = segs[i].geom.endpoints();
            let (s1, _) = segs[j].geom.endpoints();
            let gap = dist2(e0, s1);
            if !gap.is_finite() || gap > gap_tol {
                return Err(GeomError(format!(
                    "Contour '{}' is invalid: gap of {:.3e} between segment {i} and segment {j}",
                    op_name, gap
                )));
            }
        }
    }

    // Reject self-intersections between segments.
    let tol = 1e-9 * span;
    for i in 0..n {
        let (ci, a0, a1) = segs[i].geom.curve_range();
        let bi = ci.bbox(a0, a1).pad(tol);
        let (si_p0, si_p1) = segs[i].geom.endpoints();
        for j in (i + 1)..n {
            let (cj, b0, b1) = segs[j].geom.curve_range();
            let bj = cj.bbox(b0, b1).pad(tol);
            if !bi.overlaps(&bj) {
                continue;
            }
            let adj_next = (i + 1) % n == j;
            let adj_prev = (j + 1) % n == i;
            let inter = crate::curve::intersect(&ci, &cj, (a0, a1), (b0, b1), tol, 0.0);
            if inter.near {
                return Err(GeomError(format!("Contour '{}' segments {i} and {j} overlap / self-intersect", op_name)));
            }
            for hp in inter.hits.iter().map(|h| h.p).chain(inter.graze.iter().copied()) {
                let on_i = {
                    let (t, _) = ci.closest(hp);
                    ci.in_range(t, a0, a1, 1e-7) && dgeom_dist(&segs[i].geom, hp) <= 10.0 * tol
                };
                let on_j = {
                    let (t, _) = cj.closest(hp);
                    cj.in_range(t, b0, b1, 1e-7) && dgeom_dist(&segs[j].geom, hp) <= 10.0 * tol
                };
                if !on_i || !on_j {
                    continue;
                }
                let ok_shared =
                    (adj_next && dist2(hp, si_p1) <= 1e-6 * span) || (adj_prev && dist2(hp, si_p0) <= 1e-6 * span);
                if !ok_shared {
                    return Err(GeomError(format!(
                        "Contour '{}' self-intersects between segments {i} and {j} at ({:.6e}, {:.6e})",
                        op_name, hp[0], hp[1]
                    )));
                }
            }
        }
    }

    let area = dsegs_signed_area(&segs);
    if !area.is_finite() || area.abs() <= 1e-12 * span * span {
        return Err(GeomError(format!("Contour '{}' collapsed to degenerate zero area ({:.3e})", op_name, area)));
    }
    if area < 0.0 {
        for s in &mut segs {
            s.geom = s.geom.reversed();
        }
        segs.reverse();
    }
    Ok(segs)
}

pub(crate) fn eval_contour_shape(
    op_name: &str,
    raw_segs: &[crate::model::ContourSeg],
    env: &crate::expr::Env,
) -> GeomResult<LShape> {
    if raw_segs.is_empty() {
        return Err(GeomError(format!("Contour '{}' must not be empty", op_name)));
    }
    let ev1 = |e: &crate::expr::Expr, what: &str| env.eval(e, &format!("{what} of '{op_name}'"));
    let mut segs = Vec::with_capacity(raw_segs.len());
    for (i, seg) in raw_segs.iter().enumerate() {
        let role = seg.role().map(str::to_string).unwrap_or_else(|| format!("e{i}"));
        let geom = match seg {
            crate::model::ContourSeg::Line { p0, p1, .. } => {
                DGeom::Line { p0: env.eval2(p0, "contour line start")?, p1: env.eval2(p1, "contour line end")? }
            }
            crate::model::ContourSeg::Arc { center, r, a0_deg, sweep_deg, .. } => {
                let c = env.eval2(center, "contour arc centre")?;
                let rv = ev1(r, "contour arc radius")?;
                if !rv.is_finite() || rv <= 0.0 {
                    return Err(GeomError(format!(
                        "Contour '{}' arc segment {i} needs positive finite radius, got {rv}",
                        op_name
                    )));
                }
                let a0_d = ev1(a0_deg, "contour arc start angle")?;
                let sweep_d = ev1(sweep_deg, "contour arc sweep angle")?;
                if !a0_d.is_finite() || !sweep_d.is_finite() || sweep_d.abs() <= 0.0 {
                    return Err(GeomError(format!(
                        "Contour '{}' arc segment {i} needs finite nonzero sweep angle",
                        op_name
                    )));
                }
                DGeom::Arc { c, r: rv, a0: a0_d.to_radians(), sweep: sweep_d.to_radians() }
            }
            crate::model::ContourSeg::EllArc { center, radii, angle_deg, a0_deg, sweep_deg, .. } => {
                let c = env.eval2(center, "contour elliptical arc centre")?;
                let ab = env.eval2(radii, "contour elliptical arc radii")?;
                if !ab[0].is_finite() || !ab[1].is_finite() || ab[0] <= 0.0 || ab[1] <= 0.0 {
                    return Err(GeomError(format!(
                        "Contour '{}' elliptical arc segment {i} needs finite positive radii",
                        op_name
                    )));
                }
                let phi_d = ev1(angle_deg, "contour elliptical arc angle")?;
                let a0_d = ev1(a0_deg, "contour elliptical arc start angle")?;
                let sweep_d = ev1(sweep_deg, "contour elliptical arc sweep angle")?;
                if !phi_d.is_finite() || !a0_d.is_finite() || !sweep_d.is_finite() || sweep_d.abs() <= 0.0 {
                    return Err(GeomError(format!(
                        "Contour '{}' elliptical arc segment {i} needs finite nonzero sweep angle",
                        op_name
                    )));
                }
                DGeom::EllArc {
                    c,
                    a: ab[0],
                    b: ab[1],
                    phi: phi_d.to_radians(),
                    a0: a0_d.to_radians(),
                    sweep: sweep_d.to_radians(),
                }
            }
            crate::model::ContourSeg::QuadBezier { p0, p1, p2, .. } => DGeom::QuadBezier {
                p0: env.eval2(p0, "contour quad p0")?,
                p1: env.eval2(p1, "contour quad p1")?,
                p2: env.eval2(p2, "contour quad p2")?,
            },
            crate::model::ContourSeg::CubicBezier { p0, p1, p2, p3, .. } => DGeom::CubicBezier {
                p0: env.eval2(p0, "contour cubic p0")?,
                p1: env.eval2(p1, "contour cubic p1")?,
                p2: env.eval2(p2, "contour cubic p2")?,
                p3: env.eval2(p3, "contour cubic p3")?,
            },
        };
        segs.push(DSeg { geom, role });
    }
    Ok(LShape::Contour { segs: validate_and_orient_contour(segs, op_name)? })
}

fn solve_fillet_corner(prev: &DGeom, next: &DGeom, r: f64, span: f64) -> GeomResult<Option<(f64, f64, DGeom)>> {
    let lp = prev.length();
    let ln = next.length();
    let t_prev = prev.unit_tangent_u(1.0);
    let t_next = next.unit_tangent_u(0.0);
    let cr = cross2(t_prev, t_next);
    let dp = dot2(t_prev, t_next);
    // Smooth G1 continuation
    if cr.abs() <= 1e-10 && dp > 0.0 {
        return Ok(None);
    }
    // 180 deg hairpin reversal
    if cr.abs() <= 1e-10 && dp < 0.0 {
        return Err(GeomError("corner reversal collapsed to degenerate hairpin".into()));
    }
    // Closed form for Line-Line
    if let (DGeom::Line { .. }, DGeom::Line { .. }) = (prev, next) {
        let d1 = [-t_prev[0], -t_prev[1]];
        let d2 = t_next;
        let cos_a = dot2(d1, d2).clamp(-1.0, 1.0);
        let sin_a = cross2(d1, d2).abs();
        if 1.0 + cos_a <= 1e-12 {
            return Err(GeomError("corner collapsed to degenerate hairpin".into()));
        }
        let tan_half = if cos_a >= 0.0 { sin_a / (1.0 + cos_a) } else { (1.0 - cos_a) / sin_a };
        let d_trim = r / tan_half;
        let bis_sum = add2(d1, d2);
        let bl = norm2(bis_sum);
        if bl <= 1e-30 {
            return Err(GeomError("corner collapsed to degenerate hairpin".into()));
        }
        let bis = mul2(bis_sum, 1.0 / bl);
        let (_, vertex) = prev.endpoints();
        let center = add2(vertex, mul2(bis, r.hypot(d_trim)));
        let p_start = add2(vertex, mul2(d1, d_trim));
        let _p_end = add2(vertex, mul2(d2, d_trim));
        let a0 = (p_start[1] - center[1]).atan2(p_start[0] - center[0]);
        let sweep_mag = std::f64::consts::PI - cos_a.acos();
        let sweep = if cross2(d1, d2) < 0.0 { sweep_mag } else { -sweep_mag };
        let u0 = (1.0 - d_trim / lp).clamp(0.0, 1.0);
        let v0 = (d_trim / ln).clamp(0.0, 1.0);
        if d_trim > lp + 1e-9 * span || d_trim > ln + 1e-9 * span {
            return Err(GeomError("fillet radius overflows edge: collapsed to degenerate".into()));
        }
        return Ok(Some((1.0 - u0, v0, DGeom::Arc { c: center, r, a0, sweep })));
    }

    // General Newton-Raphson solver for curved/mixed corners:
    // F(u, v) = (prev(u) + sign * r * n_left(u)) - (next(v) + sign * r * n_left(v)) = 0.
    let sign = if cr >= 0.0 { 1.0 } else { -1.0 };
    let n_left = |t: V2| [-t[1], t[0]];
    let offset_pt = |g: &DGeom, u: f64| -> V2 {
        let p = g.eval_u(u);
        let nl = n_left(g.unit_tangent_u(u));
        [p[0] + sign * r * nl[0], p[1] + sign * r * nl[1]]
    };

    // Linear tangent initial guess
    let cos_init = (-dot2(t_prev, t_next)).clamp(-1.0, 1.0);
    let sin_init = cross2(t_prev, t_next).abs().max(1e-6);
    let tan_half_init = if cos_init >= 0.0 { sin_init / (1.0 + cos_init) } else { (1.0 - cos_init) / sin_init };
    let d_init = (r / tan_half_init).min(0.45 * lp.min(ln));
    let mut u = (1.0 - d_init / lp).clamp(0.01, 0.99);
    let mut v = (d_init / ln).clamp(0.01, 0.99);

    let f_val = |uu: f64, vv: f64| sub2(offset_pt(prev, uu), offset_pt(next, vv));
    let eps = 1e-6;
    for _ in 0..40 {
        let f = f_val(u, v);
        let err = norm2(f);
        if err <= 1e-12 * r.max(span) {
            break;
        }
        let du = mul2(
            sub2(f_val((u + eps).min(1.0), v), f_val((u - eps).max(0.0), v)),
            1.0 / ((u + eps).min(1.0) - (u - eps).max(0.0)).max(1e-12),
        );
        let dv = mul2(
            sub2(f_val(u, (v + eps).min(1.0)), f_val(u, (v - eps).max(0.0))),
            1.0 / ((v + eps).min(1.0) - (v - eps).max(0.0)).max(1e-12),
        );
        let det = cross2(du, dv);
        if det.abs() <= 1e-24 * span * span {
            break;
        }
        let step_u = -cross2(f, dv) / det;
        let step_v = -cross2(du, f) / det;
        let mut alpha = 1.0;
        let mut accepted = false;
        while alpha >= 1e-4 {
            let nu = (u + alpha * step_u).clamp(0.0, 1.0);
            let nv = (v + alpha * step_v).clamp(0.0, 1.0);
            if norm2(f_val(nu, nv)) < err {
                u = nu;
                v = nv;
                accepted = true;
                break;
            }
            alpha *= 0.5;
        }
        if !accepted {
            break;
        }
    }
    let c1 = offset_pt(prev, u);
    let c2 = offset_pt(next, v);
    if dist2(c1, c2) > 1e-7 * r.max(span) {
        return Err(GeomError("Fillet2d radius collapsed to degenerate geometry on curved corner".into()));
    }
    let center = [0.5 * (c1[0] + c2[0]), 0.5 * (c1[1] + c2[1])];
    let p_start = prev.eval_u(u);
    let p_end = next.eval_u(v);
    let tu = prev.unit_tangent_u(u);
    let tv = next.unit_tangent_u(v);
    let a0 = (p_start[1] - center[1]).atan2(p_start[0] - center[0]);
    let a1 = (p_end[1] - center[1]).atan2(p_end[0] - center[0]);
    let ccw_arc = cross2(tu, tv) >= 0.0;
    let da = (a1 - a0).rem_euclid(TAU);
    let sweep = if ccw_arc {
        if da <= 1e-12 {
            TAU
        } else {
            da
        }
    } else if (TAU - da) <= 1e-12 {
        -TAU
    } else {
        -(TAU - da)
    };
    Ok(Some((1.0 - u, v, DGeom::Arc { c: center, r, a0, sweep })))
}

pub(crate) fn fillet_dsegs(segs: &[DSeg], radius: f64, corners: &[usize], op_name: &str) -> GeomResult<Vec<DSeg>> {
    if !radius.is_finite() || radius <= 0.0 {
        return Err(GeomError(format!(
            "Fillet2d '{}' radius must be a finite positive number (got {radius})",
            op_name
        )));
    }
    let n = segs.len();
    if n < 2 {
        if !corners.is_empty() {
            return Err(GeomError(format!(
                "Fillet2d '{}' corner index {} is out of bounds for smooth 1-segment profile (0 corners)",
                op_name, corners[0]
            )));
        }
        return Ok(segs.to_vec());
    }
    let mut active = vec![corners.is_empty(); n];
    for &c in corners {
        if c >= n {
            return Err(GeomError(format!(
                "Fillet2d '{}' corner index {c} is out of bounds for {n}-segment profile",
                op_name
            )));
        }
        active[c] = true;
    }
    let span = dsegs_bbox(segs).diagonal().max(1e-6);
    let mut trim_u_start = vec![0.0_f64; n];
    let mut trim_u_end = vec![0.0_f64; n];
    let mut corner_arc: Vec<Option<DGeom>> = vec![None; n];
    for k in 0..n {
        if !active[k] {
            continue;
        }
        let ip = (k + n - 1) % n;
        match solve_fillet_corner(&segs[ip].geom, &segs[k].geom, radius, span) {
            Ok(Some((u_from_end, u_from_start, arc))) => {
                trim_u_end[ip] = u_from_end;
                trim_u_start[k] = u_from_start;
                corner_arc[k] = Some(arc);
            }
            Ok(None) => {}
            Err(e) => {
                return Err(GeomError(format!("Fillet2d '{}' corner {k}: {}", op_name, e)));
            }
        }
    }
    for i in 0..n {
        if trim_u_start[i] + trim_u_end[i] > 1.0 + 1e-9 {
            return Err(GeomError(format!(
                "Fillet2d '{}' radius {radius} overflows edge {i} ('{}'): collapsed to degenerate",
                op_name, segs[i].role
            )));
        }
    }
    let mut out = Vec::with_capacity(n * 2);
    for i in 0..n {
        if let Some(arc) = corner_arc[i].take() {
            out.push(DSeg { geom: arc, role: format!("fillet_{i}") });
        }
        if let Some(trimmed) = segs[i].geom.trim_params(trim_u_start[i], 1.0 - trim_u_end[i]) {
            if trimmed.length() > 1e-11 * span {
                out.push(DSeg { geom: trimmed, role: segs[i].role.clone() });
            }
        }
    }
    if out.is_empty() {
        return Err(GeomError(format!("Fillet2d '{}' collapsed to degenerate empty profile", op_name)));
    }
    validate_and_orient_contour(out, op_name)
}

pub(crate) fn chamfer_dsegs(segs: &[DSeg], dist: f64, corners: &[usize], op_name: &str) -> GeomResult<Vec<DSeg>> {
    if !dist.is_finite() || dist <= 0.0 {
        return Err(GeomError(format!(
            "Chamfer2d '{}' distance must be a finite positive number (got {dist})",
            op_name
        )));
    }
    let n = segs.len();
    if n < 2 {
        if !corners.is_empty() {
            return Err(GeomError(format!(
                "Chamfer2d '{}' corner index {} is out of bounds for smooth 1-segment profile (0 corners)",
                op_name, corners[0]
            )));
        }
        return Ok(segs.to_vec());
    }
    let mut active = vec![corners.is_empty(); n];
    for &c in corners {
        if c >= n {
            return Err(GeomError(format!(
                "Chamfer2d '{}' corner index {c} is out of bounds for {n}-segment profile",
                op_name
            )));
        }
        active[c] = true;
    }
    let span = dsegs_bbox(segs).diagonal().max(1e-6);
    let lens: Vec<f64> = segs.iter().map(|s| s.geom.length()).collect();
    let mut trim_u_start = vec![0.0_f64; n];
    let mut trim_u_end = vec![0.0_f64; n];
    let mut corner_bevel: Vec<Option<DGeom>> = vec![None; n];
    for k in 0..n {
        if !active[k] {
            continue;
        }
        let ip = (k + n - 1) % n;
        let tp = segs[ip].geom.unit_tangent_u(1.0);
        let tn = segs[k].geom.unit_tangent_u(0.0);
        if cross2(tp, tn).abs() <= 1e-10 && dot2(tp, tn) > 0.0 {
            continue;
        }
        if dist > lens[ip] + 1e-9 * span || dist > lens[k] + 1e-9 * span {
            return Err(GeomError(format!(
                "Chamfer2d '{}' distance {dist} overflows adjacent edges at corner {k}: collapsed to degenerate",
                op_name
            )));
        }
        let u_prev = segs[ip].geom.param_at_arc_length((lens[ip] - dist).max(0.0));
        let u_next = segs[k].geom.param_at_arc_length(dist.min(lens[k]));
        let p0 = segs[ip].geom.eval_u(u_prev);
        let p1 = segs[k].geom.eval_u(u_next);
        if dist2(p0, p1) <= 1e-12 * span {
            return Err(GeomError(format!("Chamfer2d '{}' at corner {k} collapsed to degenerate zero bevel", op_name)));
        }
        trim_u_end[ip] = 1.0 - u_prev;
        trim_u_start[k] = u_next;
        corner_bevel[k] = Some(DGeom::Line { p0, p1 });
    }
    for i in 0..n {
        if trim_u_start[i] + trim_u_end[i] > 1.0 + 1e-9 {
            return Err(GeomError(format!(
                "Chamfer2d '{}' distance {dist} overflows edge {i} ('{}'): collapsed to degenerate",
                op_name, segs[i].role
            )));
        }
    }
    let mut out = Vec::with_capacity(n * 2);
    for i in 0..n {
        if let Some(bevel) = corner_bevel[i].take() {
            out.push(DSeg { geom: bevel, role: format!("chamfer_{i}") });
        }
        if let Some(trimmed) = segs[i].geom.trim_params(trim_u_start[i], 1.0 - trim_u_end[i]) {
            if trimmed.length() > 1e-11 * span {
                out.push(DSeg { geom: trimmed, role: segs[i].role.clone() });
            }
        }
    }
    if out.is_empty() {
        return Err(GeomError(format!("Chamfer2d '{}' collapsed to degenerate empty profile", op_name)));
    }
    validate_and_orient_contour(out, op_name)
}

impl Prim {
    pub fn new(feature: u32, name: String, shape: LShape, xf: Xf2, aux: bool) -> GeomResult<Prim> {
        Prim::new_styled(feature, name, shape, xf, aux, Style::Plain, (0.0, 0.0), 2)
    }

    #[allow(clippy::too_many_arguments)]
    pub fn new_styled(
        feature: u32,
        name: String,
        shape: LShape,
        xf: Xf2,
        aux: bool,
        style: Style,
        z: (f64, f64),
        axis: usize,
    ) -> GeomResult<Prim> {
        let mut segs: Vec<DSeg> =
            shape.local_segs().into_iter().map(|(g, role)| DSeg { geom: g.map(&xf), role }).collect();
        if xf.mirrored() {
            // reflection reverses the travel direction of lines and Béziers (arcs were re-anchored above); restore counter-clockwise order
            for s in &mut segs {
                match &mut s.geom {
                    DGeom::Line { p0, p1 } => std::mem::swap(p0, p1),
                    DGeom::QuadBezier { p0, p2, .. } => std::mem::swap(p0, p2),
                    DGeom::CubicBezier { p0, p1, p2, p3 } => {
                        std::mem::swap(p0, p3);
                        std::mem::swap(p1, p2);
                    }
                    DGeom::Arc { .. } | DGeom::Ell { .. } | DGeom::EllArc { .. } => {}
                }
            }
            segs.reverse();
        }
        let names = ["x", "y", "z"];
        for s in &mut segs {
            s.role = match style {
                Style::Plain => continue,
                Style::Extrude => format!("side:{}", s.role),
                Style::Cylinder => "side".to_string(),
                Style::Box => {
                    // internal x and y are the world axes `axis_perm` assigns; roles carry the world names
                    let pm = crate::scene::axis_perm(axis);
                    let (nx, ny) = (names[pm[0]], names[pm[1]]);
                    match s.role.as_str() {
                        "left" => format!("{nx}min"),
                        "right" => format!("{nx}max"),
                        "bottom" => format!("{ny}min"),
                        _ => format!("{ny}max"),
                    }
                }
            };
        }
        let caps = if style == Style::Box {
            [format!("{}min", names[axis]), format!("{}max", names[axis])]
        } else {
            [crate::scene::cap_role(axis, false), crate::scene::cap_role(axis, true)]
        };
        let mut bbox = Aabb::EMPTY;
        for s in &segs {
            let (c, a, b) = s.geom.curve_range();
            bbox = bbox.union(&c.bbox(a, b));
        }
        let mut h = Hasher64::new();
        shape.hash(&mut h);
        h.u64(axis as u64)
            .u64(style as u64)
            .f64(z.0)
            .f64(z.1)
            .f64(xf.m[0][0])
            .f64(xf.m[0][1])
            .f64(xf.m[1][0])
            .f64(xf.m[1][1])
            .f64(xf.t[0])
            .f64(xf.t[1])
            .str(&name)
            .u64(aux as u64)
            .u64(feature as u64);
        Ok(Prim {
            rev: None,
            poly: None,
            body: None,
            z,
            caps,
            feature,
            name,
            shape,
            xf,
            segs,
            bbox,
            aux,
            key: h.finish(),
        })
    }

    pub fn new_body(feature: u32, name: String, body: Body) -> Prim {
        let b = body.bbox();
        let mut h = Hasher64::new();
        body.key(&mut h);
        h.str(&name).u64(feature as u64);
        Prim {
            rev: None,
            poly: None,
            body: Some(body),
            z: (b.lo[2], b.hi[2]),
            caps: ["surface".to_string(), "surface".to_string()],
            feature,
            name,
            shape: LShape::Circle { c: [b.lo[0], b.lo[1]], r: 0.0 },
            xf: Xf2::ID,
            segs: vec![],
            bbox: Aabb::new([b.lo[0], b.lo[1], 0.0], [b.hi[0], b.hi[1], 0.0]),
            aux: false,
            key: h.finish(),
        }
    }

    pub fn new_revolved(feature: u32, name: String, rev: Revolved) -> Prim {
        let b = rev.bbox();
        let mut h = Hasher64::new();
        rev.key(&mut h);
        h.str(&name).u64(feature as u64);
        Prim {
            rev: Some(rev),
            poly: None,
            body: None,
            z: (b.lo[2], b.hi[2]),
            caps: ["surface".to_string(), "surface".to_string()],
            feature,
            name,
            shape: LShape::Circle { c: [b.lo[0], b.lo[1]], r: 0.0 },
            xf: Xf2::ID,
            segs: vec![],
            bbox: Aabb::new([b.lo[0], b.lo[1], 0.0], [b.hi[0], b.hi[1], 0.0]),
            aux: false,
            key: h.finish(),
        }
    }

    /// True for solids that take no part in the planar / prismatic arrangement (bodies and solids of revolution).
    pub fn is_curved_solid(&self) -> bool {
        self.body.is_some() || self.rev.is_some()
    }

    pub fn new_poly(feature: u32, name: String, poly: Poly3, aux: bool) -> Prim {
        let b = poly.bbox();
        let mut h = Hasher64::new();
        poly.key(&mut h);
        h.str(&name).u64(feature as u64).u64(aux as u64);
        Prim {
            rev: None,
            poly: Some(poly),
            body: None,
            z: (b.lo[2], b.hi[2]),
            caps: ["bottom".to_string(), "top".to_string()],
            feature,
            name,
            shape: LShape::Circle { c: [b.lo[0], b.lo[1]], r: 0.0 },
            xf: Xf2::ID,
            segs: vec![],
            bbox: Aabb::new([b.lo[0], b.lo[1], 0.0], [b.hi[0], b.hi[1], 0.0]),
            aux,
            key: h.finish(),
        }
    }

    /// Bounding box including the z interval.
    pub fn bbox3(&self) -> Aabb {
        Aabb { lo: [self.bbox.lo[0], self.bbox.lo[1], self.z.0], hi: [self.bbox.hi[0], self.bbox.hi[1], self.z.1] }
    }

    /// Signed distance estimate of the prism in 3D (negative inside).
    pub fn sdf3(&self, p: V3, reach: f64) -> f64 {
        if let Some(b) = &self.body {
            return b.sdf(p);
        }
        if let Some(q) = &self.poly {
            return q.sdf(p);
        }
        if let Some(r) = &self.rev {
            return r.sdf(p);
        }
        let dxy = self.sdf_near([p[0], p[1]], reach);
        if self.z.0 == self.z.1 {
            return dxy;
        }
        let dz = (self.z.0 - p[2]).max(p[2] - self.z.1);
        if dxy > 0.0 || dz > 0.0 {
            dxy.max(0.0).hypot(dz.max(0.0))
        } else {
            dxy.max(dz)
        }
    }

    /// Signed distance estimate in world units (negative inside); exact for polygons, rectangles and circles.
    pub fn sdf(&self, p: V2) -> f64 {
        self.xf.scale() * self.shape.sdf(self.xf.inverse().apply(p))
    }

    /// Signed distance, skipping the evaluation when `p` is farther than `reach` from the bounding box.
    pub fn sdf_near(&self, p: V2, reach: f64) -> f64 {
        if self.is_curved_solid() || self.poly.is_some() {
            return f64::INFINITY; // curved bodies take no part in the planar arrangement
        }
        let b = &self.bbox;
        let d = (b.lo[0] - p[0]).max(p[0] - b.hi[0]).max(b.lo[1] - p[1]).max(p[1] - b.hi[1]);
        if d > reach {
            d
        } else {
            self.sdf(p)
        }
    }
}

/// Pure 2D primitive separated from 3D solid variants (`Prim3`), with exact world-frame SDF and lossless
/// conversion to/from the backward-compatible [`Prim`].
#[derive(Clone, Debug)]
pub struct Prim2 {
    pub feature: u32,
    pub name: String,
    pub shape: LShape,
    pub xf: Xf2,
    pub segs: Vec<DSeg>,
    pub bbox: Aabb,
    pub aux: bool,
    pub key: u64,
}

impl Prim2 {
    pub fn new(feature: u32, name: String, shape: LShape, xf: Xf2, aux: bool) -> GeomResult<Prim2> {
        let p = Prim::new(feature, name, shape, xf, aux)?;
        Ok(Prim2 {
            feature: p.feature,
            name: p.name,
            shape: p.shape,
            xf: p.xf,
            segs: p.segs,
            bbox: p.bbox,
            aux: p.aux,
            key: p.key,
        })
    }

    /// Extracts a pure 2D primitive from `p` when `p` is not a 3D solid (`Body`, `Revolved`, or `Poly3`).
    pub fn from_prim(p: &Prim) -> Option<Prim2> {
        if p.body.is_some() || p.rev.is_some() || p.poly.is_some() {
            return None;
        }
        Some(Prim2 {
            feature: p.feature,
            name: p.name.clone(),
            shape: p.shape.clone(),
            xf: p.xf,
            segs: p.segs.clone(),
            bbox: p.bbox,
            aux: p.aux,
            key: p.key,
        })
    }

    /// Converts this 2D primitive into a backward-compatible [`Prim`] with `z = (0.0, 0.0)`.
    pub fn to_prim(&self) -> Prim {
        Prim {
            rev: None,
            poly: None,
            body: None,
            z: (0.0, 0.0),
            caps: [crate::scene::cap_role(2, false), crate::scene::cap_role(2, true)],
            feature: self.feature,
            name: self.name.clone(),
            shape: self.shape.clone(),
            xf: self.xf,
            segs: self.segs.clone(),
            bbox: self.bbox,
            aux: self.aux,
            key: self.key,
        }
    }

    /// Signed distance in world units (negative inside).
    pub fn sdf(&self, p: V2) -> f64 {
        self.xf.scale() * self.shape.sdf(self.xf.inverse().apply(p))
    }

    /// Signed distance, skipping exact evaluation when `p` is farther than `reach` from the bounding box.
    pub fn sdf_near(&self, p: V2, reach: f64) -> f64 {
        let b = &self.bbox;
        let d = (b.lo[0] - p[0]).max(p[0] - b.hi[0]).max(b.lo[1] - p[1]).max(p[1] - b.hi[1]);
        if d > reach {
            d
        } else {
            self.sdf(p)
        }
    }
}

/// Clean 3D solid geometry variants decoupled from 2D primitives.
#[derive(Clone, Debug)]
pub enum SolidGeom {
    Prism { shape: LShape, xf: Xf2, z: (f64, f64), axis: usize, style: Style },
    Body(Body),
    Revolved(Revolved),
    RevolvedSolid(RevolvedSolid),
    Poly(Poly3),
    Swept(crate::sweep_loft::SweepSolid),
    Lofted(crate::sweep_loft::LoftedSolid),
    Brep(crate::cad3::BrepSolid3),
}

/// Partial and/or curved solid of revolution in the canonical right-handed axis frame
/// (`local Z` = revolution axis, `(rho, z)` = closed CCW meridian profile with `rho >= 0`,
/// swept over `[start_rad, start_rad + sweep_rad]` with `0 < |sweep_rad| <= TAU`).
#[derive(Clone, Debug)]
pub struct RevolvedSolid {
    pub segs: Vec<DSeg>,
    pub shape: LShape,
    pub start_rad: f64,
    pub sweep_rad: f64,
}

impl RevolvedSolid {
    pub fn is_full(&self) -> bool {
        self.sweep_rad.abs() >= TAU - 1e-12
    }

    pub fn angle_range(&self) -> (f64, f64) {
        if self.sweep_rad >= 0.0 {
            (self.start_rad, self.start_rad + self.sweep_rad)
        } else {
            (self.start_rad + self.sweep_rad, self.start_rad)
        }
    }

    fn meridian_bbox(&self) -> Aabb {
        dsegs_bbox(&self.segs)
    }

    pub fn bbox(&self) -> Aabb {
        let mb = self.meridian_bbox();
        if mb.is_empty() {
            return Aabb::EMPTY;
        }
        let rmax = mb.hi[0].max(0.0);
        let (z0, z1) = (mb.lo[1], mb.hi[1]);
        if self.is_full() {
            return Aabb::new([-rmax, -rmax, z0], [rmax, rmax, z1]);
        }
        let rmin = mb.lo[0].max(0.0);
        let (a_lo, a_hi) = self.angle_range();
        let mut xlo = f64::INFINITY;
        let mut xhi = f64::NEG_INFINITY;
        let mut ylo = f64::INFINITY;
        let mut yhi = f64::NEG_INFINITY;
        let mut grow_ang = |ang: f64| {
            let (s, c) = ang.sin_cos();
            for r in [rmin, rmax] {
                let x = r * c;
                let y = r * s;
                xlo = xlo.min(x);
                xhi = xhi.max(x);
                ylo = ylo.min(y);
                yhi = yhi.max(y);
            }
        };
        grow_ang(a_lo);
        grow_ang(a_hi);
        let span = a_hi - a_lo;
        for q in 0..8 {
            let cand = (q as f64) * std::f64::consts::FRAC_PI_2;
            let rel = (cand - a_lo).rem_euclid(TAU);
            if rel <= span + 1e-12 {
                grow_ang(a_lo + rel);
            }
        }
        Aabb::new([xlo, ylo, z0], [xhi, yhi, z1])
    }

    fn contains_angle(&self, phi: f64) -> bool {
        if self.is_full() {
            return true;
        }
        let (a_lo, a_hi) = self.angle_range();
        (phi - a_lo).rem_euclid(TAU) <= (a_hi - a_lo) + 1e-12
    }

    fn meridian_inside_and_dist_off_axis(&self, q: V2) -> (bool, f64) {
        let diag = self.meridian_bbox().diagonal().max(1e-30);
        let axis_tol = 1e-12 * diag;
        let mut d_off = f64::INFINITY;
        for s in &self.segs {
            let is_axis_line = match s.geom {
                DGeom::Line { p0, p1 } => p0[0].abs() <= axis_tol && p1[0].abs() <= axis_tol,
                _ => false,
            };
            if !is_axis_line {
                d_off = d_off.min(dgeom_dist(&s.geom, q));
            }
        }
        let inside = self.shape.sdf(q) < 0.0;
        if !d_off.is_finite() {
            d_off = self.shape.sdf(q).abs();
        }
        (inside, d_off)
    }

    pub fn sdf(&self, p: V3) -> f64 {
        let p_xy = [p[0], p[1]];
        let rho = p_xy[0].hypot(p_xy[1]);
        let q2 = [rho, p[2]];
        let (inside_mer, d_mer_abs) = self.meridian_inside_and_dist_off_axis(q2);
        if self.is_full() {
            return if inside_mer { -d_mer_abs } else { d_mer_abs };
        }
        let phi = p_xy[1].atan2(p_xy[0]);
        let in_sec = rho <= 1e-14 || self.contains_angle(phi);
        let (a_lo, a_hi) = self.angle_range();

        // Distance from p to one flat meridian cap at azimuth ang (inward cap normal points into sector).
        let cap_dist = |ang: f64, is_lo: bool| -> (f64, f64) {
            let (s, c) = ang.sin_cos();
            let u = [c, s];
            // Normal pointing inside the sector across this cap ray
            let n_in = if is_lo { [-s, c] } else { [s, -c] };
            let r_proj = dot2(p_xy, u);
            let h_perp = dot2(p_xy, n_in);
            let d_in_mer = if r_proj >= 0.0 {
                self.shape.sdf([r_proj, p[2]])
            } else {
                // Points with r_proj < 0 lie outside the r >= 0 meridian half-plane.
                self.shape.sdf([0.0, p[2]]).max(0.0).hypot(-r_proj)
            };
            let d_in_cap = d_in_mer.max(0.0);
            (d_in_cap.hypot(h_perp), h_perp)
        };

        let (d_c0, h0) = cap_dist(a_lo, true);
        let (d_c1, h1) = cap_dist(a_hi, false);
        let min_cap = d_c0.min(d_c1);

        if in_sec && inside_mer {
            // Strictly inside: nearest boundary is either the off-axis revolved skin or one of the two end caps.
            let cap_in = if h0 >= 0.0 && h1 >= 0.0 {
                d_c0.min(d_c1)
            } else if h0 >= 0.0 {
                d_c0
            } else {
                d_c1
            };
            -d_mer_abs.min(cap_in)
        } else if in_sec {
            d_mer_abs.min(min_cap)
        } else {
            min_cap
        }
    }

    pub fn key(&self, h: &mut Hasher64) {
        h.u64(14).f64(self.start_rad).f64(self.sweep_rad);
        self.shape.hash(h);
    }
}

impl SolidGeom {
    /// Local-frame bounding box of the solid prior to [`Prim3::pose`].
    pub fn local_bbox(&self) -> Aabb {
        match self {
            SolidGeom::Prism { shape, xf, z, .. } => {
                let mut bb = Aabb::EMPTY;
                for (g, _) in shape.local_segs() {
                    let mapped = g.map(xf);
                    let (c, a, b) = mapped.curve_range();
                    bb = bb.union(&c.bbox(a, b));
                }
                if bb.is_empty() {
                    bb
                } else {
                    let (z0, z1) = (z.0.min(z.1), z.0.max(z.1));
                    Aabb::new([bb.lo[0], bb.lo[1], z0], [bb.hi[0], bb.hi[1], z1])
                }
            }
            SolidGeom::Body(b) => b.bbox(),
            SolidGeom::Revolved(r) => r.bbox(),
            SolidGeom::RevolvedSolid(r) => r.bbox(),
            SolidGeom::Poly(q) => q.bbox(),
            SolidGeom::Swept(s) => s.local_bbox(),
            SolidGeom::Lofted(l) => l.local_bbox(),
            SolidGeom::Brep(b) => b.bbox,
        }
    }

    /// Exact or analytic signed distance in the solid's local frame (negative inside).
    pub fn local_sdf(&self, p: V3) -> f64 {
        match self {
            SolidGeom::Body(b) => b.sdf(p),
            SolidGeom::Revolved(r) => r.sdf(p),
            SolidGeom::RevolvedSolid(r) => r.sdf(p),
            SolidGeom::Poly(q) => q.sdf(p),
            SolidGeom::Swept(s) => s.local_sdf(p),
            SolidGeom::Lofted(l) => l.local_sdf(p),
            SolidGeom::Brep(b) => b.local_sdf(p),
            SolidGeom::Prism { shape, xf, z, .. } => {
                let dxy = xf.scale() * shape.sdf(xf.inverse().apply([p[0], p[1]]));
                let (z0, z1) = (z.0.min(z.1), z.0.max(z.1));
                if z0 == z1 {
                    return dxy;
                }
                let dz = (z0 - p[2]).max(p[2] - z1);
                if dxy > 0.0 || dz > 0.0 {
                    dxy.max(0.0).hypot(dz.max(0.0))
                } else {
                    dxy.max(dz)
                }
            }
        }
    }

    /// Deterministic content hash of this solid geometry.
    pub fn key(&self, h: &mut Hasher64) {
        match self {
            SolidGeom::Prism { shape, xf, z, axis, style } => {
                h.u64(1);
                shape.hash(h);
                h.u64(*axis as u64)
                    .u64(*style as u64)
                    .f64(z.0)
                    .f64(z.1)
                    .f64(xf.m[0][0])
                    .f64(xf.m[0][1])
                    .f64(xf.m[1][0])
                    .f64(xf.m[1][1])
                    .f64(xf.t[0])
                    .f64(xf.t[1]);
            }
            SolidGeom::Body(b) => {
                h.u64(2);
                b.key(h);
            }
            SolidGeom::Revolved(r) => {
                h.u64(3);
                r.key(h);
            }
            SolidGeom::Poly(q) => {
                h.u64(4);
                q.key(h);
            }
            SolidGeom::Swept(s) => {
                h.u64(5);
                s.key(h);
            }
            SolidGeom::Lofted(l) => {
                h.u64(6);
                l.key(h);
            }
            SolidGeom::RevolvedSolid(r) => {
                h.u64(14);
                r.key(h);
            }
            SolidGeom::Brep(b) => {
                h.u64(15);
                b.key(h);
            }
        }
    }
}

/// Pure 3D primitive carrying an explicit rigid/uniform-scale [`Pose3`] and typed [`SolidGeom`].
#[derive(Clone, Debug)]
pub struct Prim3 {
    pub feature: u32,
    pub name: String,
    pub pose: Pose3,
    pub solid: SolidGeom,
    pub bbox: Aabb,
    pub aux: bool,
    pub key: u64,
}

fn transform_aabb(pose: &Pose3, local: Aabb) -> Aabb {
    if local.is_empty() {
        return Aabb::EMPTY;
    }
    let mut out = Aabb::EMPTY;
    for ix in 0..2 {
        let x = if ix == 0 { local.lo[0] } else { local.hi[0] };
        for iy in 0..2 {
            let y = if iy == 0 { local.lo[1] } else { local.hi[1] };
            for iz in 0..2 {
                let z = if iz == 0 { local.lo[2] } else { local.hi[2] };
                out.grow(pose.apply([x, y, z]));
            }
        }
    }
    out
}

impl Prim3 {
    pub fn new(feature: u32, name: String, pose: Pose3, solid: SolidGeom, aux: bool) -> Prim3 {
        let bbox = transform_aabb(&pose, solid.local_bbox());
        let mut h = Hasher64::new();
        solid.key(&mut h);
        pose.key(&mut h);
        h.str(&name).u64(aux as u64).u64(feature as u64);
        Prim3 { feature, name, pose, solid, bbox, aux, key: h.finish() }
    }

    /// Wraps an existing [`Prim`] into a typed [`Prim3`] using the sweep-axis frame `axis`.
    pub fn from_prim(p: &Prim, axis: usize) -> Prim3 {
        let (pose, solid) = if let Some(q) = &p.poly {
            (Pose3::ID, SolidGeom::Poly(q.clone()))
        } else {
            let pm = crate::scene::axis_perm(axis);
            let mut axes = [[0.0; 3]; 3];
            for i in 0..3 {
                axes[i][pm[i]] = 1.0;
            }
            let pose = Pose3 { origin: [0.0; 3], axes, scale: 1.0 };
            let solid = if let Some(b) = p.body {
                SolidGeom::Body(b)
            } else if let Some(r) = &p.rev {
                SolidGeom::Revolved(r.clone())
            } else {
                SolidGeom::Prism { shape: p.shape.clone(), xf: p.xf, z: p.z, axis, style: Style::Plain }
            };
            (pose, solid)
        };
        Prim3::new(p.feature, p.name.clone(), pose, solid, p.aux)
    }

    /// World-frame signed distance (negative inside).
    pub fn sdf(&self, p: V3) -> f64 {
        self.pose.scale * self.solid.local_sdf(self.pose.inv_apply(p))
    }
}

/// Counter-clockwise copy of a polygon with the edge names reordered to match.
pub fn ccw_polygon(pts: &[V2], names: &[String]) -> (Vec<V2>, Vec<String>) {
    if poly_area(pts) >= 0.0 {
        return (pts.to_vec(), names.to_vec());
    }
    let n = pts.len();
    let q: Vec<V2> = pts.iter().rev().copied().collect();
    // edge j of the reversed polygon joins pts[n-1-j] and pts[n-2-j], which is the original edge n-2-j
    let nm = (0..n).map(|j| names[(2 * n - 2 - j) % n].clone()).collect();
    (q, nm)
}

pub fn polygon_area(p: &[V2]) -> f64 {
    poly_area(p)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn box_poly(lo: V3, hi: V3) -> Poly3 {
        let (x0, y0, z0) = (lo[0], lo[1], lo[2]);
        let (x1, y1, z1) = (hi[0], hi[1], hi[2]);
        Poly3::new(vec![
            (vec![[x0, y0, z0], [x0, y1, z0], [x1, y1, z0], [x1, y0, z0]], "zmin".into()),
            (vec![[x0, y0, z1], [x1, y0, z1], [x1, y1, z1], [x0, y1, z1]], "zmax".into()),
            (vec![[x0, y0, z0], [x1, y0, z0], [x1, y0, z1], [x0, y0, z1]], "ymin".into()),
            (vec![[x0, y1, z0], [x0, y1, z1], [x1, y1, z1], [x1, y1, z0]], "ymax".into()),
            (vec![[x0, y0, z0], [x0, y0, z1], [x0, y1, z1], [x0, y1, z0]], "xmin".into()),
            (vec![[x1, y0, z0], [x1, y1, z0], [x1, y1, z1], [x1, y0, z1]], "xmax".into()),
        ])
    }

    fn extruded_poly(pts: &[V2], z0: f64, z1: f64) -> Poly3 {
        let n = pts.len();
        let mut rings = Vec::with_capacity(n + 2);
        // Bottom cap (CW when viewed from +z, outward normal -z)
        rings.push((pts.iter().rev().map(|&p| [p[0], p[1], z0]).collect(), "bottom".into()));
        // Top cap (CCW when viewed from +z, outward normal +z)
        rings.push((pts.iter().map(|&p| [p[0], p[1], z1]).collect(), "top".into()));
        for i in 0..n {
            let a = pts[i];
            let b = pts[(i + 1) % n];
            rings.push((
                vec![[a[0], a[1], z0], [b[0], b[1], z0], [b[0], b[1], z1], [a[0], a[1], z1]],
                format!("side{i}"),
            ));
        }
        Poly3::new(rings)
    }

    #[test]
    fn poly3_sdf_exact_on_convex_box() {
        let bx = box_poly([0.0, 0.0, 0.0], [2.0, 4.0, 6.0]);
        // Interior center: nearest faces are x=0, x=2 at distance 1.0
        assert!((bx.sdf([1.0, 2.0, 3.0]) - (-1.0)).abs() < 1e-12);
        // Interior near corner (0.2, 0.5, 0.7): nearest face is x=0 at distance 0.2
        assert!((bx.sdf([0.2, 0.5, 0.7]) - (-0.2)).abs() < 1e-12);
        // On face boundary
        assert!(bx.sdf([2.0, 2.0, 3.0]).abs() < 1e-12);
        // Outside face normal
        assert!((bx.sdf([3.5, 2.0, 3.0]) - 1.5).abs() < 1e-12);
        // Outside edge: (3.0, 5.0, 3.0) -> distance to edge x=2, y=4 is sqrt(2)
        assert!((bx.sdf([3.0, 5.0, 3.0]) - 2.0_f64.sqrt()).abs() < 1e-12);
        // Outside corner: (-1.0, -2.0, -2.0) -> distance to origin is 3.0
        assert!((bx.sdf([-1.0, -2.0, -2.0]) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn poly3_sdf_exact_on_concave_l_shape_and_notched_prism() {
        // Deep L-shape: [0,10]x[0,10] \ (1,10]x(1,10], z in [0,2].
        // Centroid lies OUTSIDE the solid (in the notch), testing both manifold orientation in Poly3::new and exact sdf!
        let l_pts = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 1.0], [1.0, 1.0], [1.0, 10.0], [0.0, 10.0]];
        let l_poly = extruded_poly(&l_pts, 0.0, 2.0);

        // Verify notch face normals point outward into the notch (+x for x=1 face, +y for y=1 face)
        let side_x1 = l_poly.faces.iter().find(|f| f.role == "side3").unwrap();
        assert!((side_x1.n[0] - 1.0).abs() < 1e-12, "notch face normal should be +x, got {:?}", side_x1.n);
        let side_y1 = l_poly.faces.iter().find(|f| f.role == "side2").unwrap();
        assert!((side_y1.n[1] - 1.0).abs() < 1e-12, "notch face normal should be +y, got {:?}", side_y1.n);

        // Strictly inside horizontal arm (5.0, 0.5, 1.0): nearest boundary is y=0 or y=1 at 0.5
        assert!((l_poly.sdf([5.0, 0.5, 1.0]) - (-0.5)).abs() < 1e-12);
        // Strictly inside vertical arm (0.3, 6.0, 1.0): nearest boundary is x=0 at 0.3
        assert!((l_poly.sdf([0.3, 6.0, 1.0]) - (-0.3)).abs() < 1e-12);
        // Strictly inside corner elbow near reflex corner (0.8, 0.8, 1.0): distance to reflex edge (1,1,z) is sqrt(0.08)
        let d_reflex = l_poly.sdf([0.8, 0.8, 1.0]);
        assert!((d_reflex - (-0.2_f64.hypot(0.2))).abs() < 1e-12, "got {d_reflex}");
        // In the CONCAVE NOTCH (outside the L, inside its convex hull!): (3.0, 4.0, 1.0)
        // Nearest face is x=1 at distance 2.0 (convex-only SDF gave completely wrong values!)
        let d_notch = l_poly.sdf([3.0, 4.0, 1.0]);
        assert!((d_notch - 2.0).abs() < 1e-12, "notch point should have +2.0, got {d_notch}");
        // Deep in notch near both notch faces: (1.5, 2.5, 1.0) -> nearest is x=1 at 0.5
        let d_notch2 = l_poly.sdf([1.5, 2.5, 1.0]);
        assert!((d_notch2 - 0.5).abs() < 1e-12, "got {d_notch2}");
        // Above notch: (3.0, 3.0, 3.0) -> nearest point on L is (1.0, 3.0, 2.0) or (3.0, 1.0, 2.0) at dist sqrt(5)
        let d_above = l_poly.sdf([3.0, 3.0, 3.0]);
        assert!((d_above - 5.0_f64.sqrt()).abs() < 1e-12, "got {d_above}");

        // U-shaped notched prism: [0,6]x[0,4] with notch [2,4]x[1,4], z in [0,1]
        let u_pts =
            vec![[0.0, 0.0], [6.0, 0.0], [6.0, 4.0], [4.0, 4.0], [4.0, 1.0], [2.0, 1.0], [2.0, 4.0], [0.0, 4.0]];
        let u_poly = extruded_poly(&u_pts, 0.0, 1.0);
        // Inside slot (3.0, 2.5, 0.5): outside solid, distance 1.0 to x=2 or x=4 wall
        assert!((u_poly.sdf([3.0, 2.5, 0.5]) - 1.0).abs() < 1e-12);
        // Inside base bridge (3.0, 0.5, 0.5): inside solid, distance -0.5
        assert!((u_poly.sdf([3.0, 0.5, 0.5]) - (-0.5)).abs() < 1e-12);
        // Inside left prong (1.0, 3.0, 0.5): inside solid, nearest z=0 or z=1 at -0.5
        assert!((u_poly.sdf([1.0, 3.0, 0.5]) - (-0.5)).abs() < 1e-12);
    }

    #[test]
    fn poly3_sdf_exact_on_tapered_frustum() {
        // Tapered pyramidal frustum: base [-2,2]^2 at z=0, top [-1,1]^2 at z=2
        let b0 = [[-2.0, -2.0, 0.0], [2.0, -2.0, 0.0], [2.0, 2.0, 0.0], [-2.0, 2.0, 0.0]];
        let t0 = [[-1.0, -1.0, 2.0], [1.0, -1.0, 2.0], [1.0, 1.0, 2.0], [-1.0, 1.0, 2.0]];
        let mut rings =
            vec![(vec![b0[0], b0[3], b0[2], b0[1]], "bottom".into()), (vec![t0[0], t0[1], t0[2], t0[3]], "top".into())];
        for i in 0..4 {
            let j = (i + 1) % 4;
            rings.push((vec![b0[i], b0[j], t0[j], t0[i]], format!("side{i}")));
        }
        let frustum = Poly3::new(rings);
        // Inside center (0, 0, 1): distance to top/bottom is 1.0, to slanted side (x + z/2 = 2) is (2 - 0.5)/sqrt(1.25) = 1.5/sqrt(1.25) > 1.0
        assert!((frustum.sdf([0.0, 0.0, 1.0]) - (-1.0)).abs() < 1e-12);
        // Outside slanted wall at (2.0, 0.0, 1.5): slanted plane 2x + z = 4 has unit normal [2,0,1]/sqrt(5),
        // distance = (4 + 1.5 - 4)/sqrt(5) = 1.5/sqrt(5)
        let want = 1.5 / 5.0_f64.sqrt();
        assert!((frustum.sdf([2.0, 0.0, 1.5]) - want).abs() < 1e-12);
    }

    #[test]
    fn prim2_roundtrip_and_sdf() {
        let p = Prim::new(
            7,
            "pad".into(),
            LShape::Rect { lo: [0.0, 0.0], hi: [2.0, 4.0] },
            Xf2::translate([1.0, -1.0]),
            false,
        )
        .unwrap();
        let p2 = Prim2::from_prim(&p).expect("2D prim converts to Prim2");
        assert_eq!(p2.feature, 7);
        assert_eq!(p2.name, "pad");
        assert!((p2.sdf([2.0, 1.0]) - p.sdf([2.0, 1.0])).abs() < 1e-15);
        assert!((p2.sdf([2.0, 1.0]) - (-1.0)).abs() < 1e-12);
        let back = p2.to_prim();
        assert_eq!(back.key, p.key);
        assert_eq!(back.segs, p.segs);

        let sph = Prim::new_body(8, "s".into(), Body::Sphere { c: [0.0; 3], r: 1.0 });
        assert!(Prim2::from_prim(&sph).is_none());
    }

    #[test]
    fn prim3_pose_and_solid_geom_sdf_and_bbox() {
        // Rotated & scaled prism via Pose3
        let rot = Aff3::rotation(unit3([0.0, 0.0, 1.0]), std::f64::consts::FRAC_PI_2, [0.0; 3]);
        let pose = Pose3 {
            origin: [10.0, 20.0, 30.0],
            axes: [rot.apply_dir([1.0, 0.0, 0.0]), rot.apply_dir([0.0, 1.0, 0.0]), rot.apply_dir([0.0, 0.0, 1.0])],
            scale: 2.0,
        };
        let solid = SolidGeom::Prism {
            shape: LShape::Rect { lo: [-1.0, -2.0], hi: [1.0, 2.0] },
            xf: Xf2::ID,
            z: (0.0, 3.0),
            axis: 2,
            style: Style::Box,
        };
        let p3 = Prim3::new(1, "rot_box".into(), pose, solid, false);
        // Local [-1,1]x[-2,2]x[0,3] rotated +90 deg around Z -> [-2,2]x[-1,1]x[0,3], scaled by 2 -> [-4,4]x[-2,2]x[0,6],
        // shifted by (10,20,30) -> [6,14]x[18,22]x[30,36]
        assert!(norm3(sub3(p3.bbox.lo, [6.0, 18.0, 30.0])) < 1e-12);
        assert!(norm3(sub3(p3.bbox.hi, [14.0, 22.0, 36.0])) < 1e-12);
        // Center (10, 20, 33): nearest face is y=18 or y=22 at distance 2.0
        assert!((p3.sdf([10.0, 20.0, 33.0]) - (-2.0)).abs() < 1e-12);
        // Outside +x at (15.5, 20.0, 33.0): distance 1.5
        assert!((p3.sdf([15.5, 20.0, 33.0]) - 1.5).abs() < 1e-12);

        // From legacy Prim across all 3 sweep axes
        for axis in 0..3 {
            let legacy = Prim::new_styled(
                2,
                "cyl".into(),
                LShape::Circle { c: [1.0, -2.0], r: 0.5 },
                Xf2::ID,
                false,
                Style::Cylinder,
                (0.0, 4.0),
                axis,
            )
            .unwrap();
            let wrapped = Prim3::from_prim(&legacy, axis);
            let pm = crate::scene::axis_perm(axis);
            let mut world_center = [0.0; 3];
            world_center[pm[0]] = 1.0;
            world_center[pm[1]] = -2.0;
            world_center[pm[2]] = 2.0;
            assert!((wrapped.sdf(world_center) - (-0.5)).abs() < 1e-12);
        }
    }

    #[test]
    fn bezier_dgeom_contour_sdf_mirror_and_curve_range() {
        // Closed CCW contour: bottom line (0,0)->(2,0), right quadratic arch (2,0)->(2,2) bulging right to p1=(3,1),
        // top cubic wave (2,2)->(0,2) with control points (1.5, 2.8) and (0.5, 1.4), left line (0,2)->(0,0).
        let contour = LShape::Contour {
            segs: vec![
                DSeg { geom: DGeom::Line { p0: [0.0, 0.0], p1: [2.0, 0.0] }, role: "bot".into() },
                DSeg {
                    geom: DGeom::QuadBezier { p0: [2.0, 0.0], p1: [3.0, 1.0], p2: [2.0, 2.0] },
                    role: "qarch".into(),
                },
                DSeg {
                    geom: DGeom::CubicBezier { p0: [2.0, 2.0], p1: [1.5, 2.8], p2: [0.5, 1.4], p3: [0.0, 2.0] },
                    role: "cwave".into(),
                },
                DSeg { geom: DGeom::Line { p0: [0.0, 2.0], p1: [0.0, 0.0] }, role: "left".into() },
            ],
        };
        let p = Prim::new(10, "bez".into(), contour.clone(), Xf2::ID, false).unwrap();
        // Right bulge midpoint of QuadBezier at t=0.5 is (2.5, 1.0)
        assert!(p.sdf([2.3, 1.0]) < 0.0, "inside quad arch bulge");
        assert!((p.sdf([2.5, 1.0])).abs() < 1e-12, "on quad arch midpoint");
        assert!((p.sdf([3.5, 1.0]) - 1.0).abs() < 1e-12, "outside quad arch midpoint by 1.0");
        // Center (1.0, 1.0) is strictly inside
        assert!(p.sdf([1.0, 1.0]) < -0.5);
        // Outside left (-0.5, 1.0)
        assert!((p.sdf([-0.5, 1.0]) - 0.5).abs() < 1e-12);
        // Curve ranges map to QuadraticBezier / CubicBezier on [0, 1]
        let (cq, a0, a1) = p.segs[1].geom.curve_range();
        assert!(matches!(cq, Curve::QuadraticBezier { .. }));
        assert_eq!((a0, a1), (0.0, 1.0));
        let (cc, b0, b1) = p.segs[2].geom.curve_range();
        assert!(matches!(cc, Curve::CubicBezier { .. }));
        assert_eq!((b0, b1), (0.0, 1.0));

        // Mirror across x = 0: reflected segments must reverse control points so contour stays CCW and SDF matches!
        let m = Xf2::mirror(0, 0.0);
        let pm = Prim::new(11, "bez_mir".into(), contour, m, false).unwrap();
        assert_ne!(pm.key, p.key);
        // Mirrored segments are reversed in order: left, cwave, qarch, bot
        match pm.segs[1].geom {
            DGeom::CubicBezier { p0, p1, p2, p3 } => {
                assert_eq!(p0, [0.0, 2.0]);
                assert_eq!(p1, [-0.5, 1.4]);
                assert_eq!(p2, [-1.5, 2.8]);
                assert_eq!(p3, [-2.0, 2.0]);
            }
            ref other => panic!("expected reversed CubicBezier, got {other:?}"),
        }
        match pm.segs[2].geom {
            DGeom::QuadBezier { p0, p1, p2 } => {
                assert_eq!(p0, [-2.0, 2.0]);
                assert_eq!(p1, [-3.0, 1.0]);
                assert_eq!(p2, [-2.0, 0.0]);
            }
            ref other => panic!("expected reversed QuadBezier, got {other:?}"),
        }
        for q in [[1.0, 1.0], [2.3, 1.0], [3.5, 1.0], [-0.5, 1.0]] {
            let qm = m.apply(q);
            assert!((pm.sdf(qm) - p.sdf(q)).abs() < 1e-12, "mirrored sdf mismatch at {q:?}");
        }
    }

    #[test]
    fn revolved_solid_partial_bbox_and_sdf() {
        let shape = LShape::Rect { lo: [1.0, 0.0], hi: [2.0, 1.0] };
        let segs: Vec<DSeg> = shape.local_segs().into_iter().map(|(geom, role)| DSeg { geom, role }).collect();
        let rev = RevolvedSolid { segs, shape, start_rad: 0.0, sweep_rad: std::f64::consts::FRAC_PI_2 };
        let bb = rev.bbox();
        assert!(bb.lo[0].abs() < 1e-12 && (bb.hi[0] - 2.0).abs() < 1e-12);
        assert!(bb.lo[1].abs() < 1e-12 && (bb.hi[1] - 2.0).abs() < 1e-12);
        assert!(bb.lo[2].abs() < 1e-12 && (bb.hi[2] - 1.0).abs() < 1e-12);
        // Inside sector at 45 deg, r = 1.5, z = 0.5 -> dist to nearest surface = 0.5
        let ang = std::f64::consts::FRAC_PI_4;
        let pin = [1.5 * ang.cos(), 1.5 * ang.sin(), 0.5];
        assert!((rev.sdf(pin) - (-0.5)).abs() < 1e-12);
        // Outside sector at -45 deg, r = 1.5, z = 0.5 -> perpendicular distance to phi=0 cap = 1.5 * sin(45 deg)
        let pout = [1.5 * ang.cos(), -1.5 * ang.sin(), 0.5];
        assert!((rev.sdf(pout) - 1.5 * ang.sin()).abs() < 1e-12);
    }

    #[test]
    fn ellarc_dgeom_contour_sdf_mirror_and_curve_range() {
        use std::f64::consts::{FRAC_PI_2, PI};
        let c = [0.0, 0.0];
        let a = 1.0;
        let b = 2.0; // a < b triggers swap in canonical_ellipse_range
        let phi = 30.0_f64.to_radians();
        let a0 = 0.0;
        let sweep = FRAC_PI_2;
        let eval_ell = |th: f64| -> V2 {
            let (sp, cp) = phi.sin_cos();
            let (st, ct) = th.sin_cos();
            let (lx, ly) = (a * ct, b * st);
            [c[0] + cp * lx - sp * ly, c[1] + sp * lx + cp * ly]
        };
        let p_start = eval_ell(a0);
        let p_mid = eval_ell(a0 + 0.5 * sweep);
        let p_end = eval_ell(a0 + sweep);
        let seg = DGeom::EllArc { c, a, b, phi, a0, sweep };
        let (cv, t_lo, t_hi) = seg.curve_range();
        assert!(matches!(cv, Curve::Ellipse { .. }));
        assert!(dist2(cv.eval(t_lo), p_start) < 1e-12);
        assert!(dist2(cv.eval(0.5 * (t_lo + t_hi)), p_mid) < 1e-12);
        assert!(dist2(cv.eval(t_hi), p_end) < 1e-12);

        let contour = LShape::Contour {
            segs: vec![
                DSeg { geom: DGeom::Line { p0: c, p1: p_start }, role: "r0".into() },
                DSeg { geom: seg, role: "arc".into() },
                DSeg { geom: DGeom::Line { p0: p_end, p1: c }, role: "r1".into() },
            ],
        };
        let p = Prim::new(12, "ell_sec".into(), contour.clone(), Xf2::ID, false).unwrap();
        let p_in = [0.5 * p_mid[0], 0.5 * p_mid[1]];
        let p_out = [1.5 * p_mid[0], 1.5 * p_mid[1]];
        assert!(p.sdf(p_in) < -1e-3, "inside sector: {}", p.sdf(p_in));
        assert!(p.sdf(p_mid).abs() < 1e-10, "on ell arc: {}", p.sdf(p_mid));
        assert!(p.sdf(p_out) > 1e-3, "outside sector: {}", p.sdf(p_out));

        let m = Xf2::mirror(0, 0.0);
        let pm = Prim::new(13, "ell_sec_mir".into(), contour, m, false).unwrap();
        assert!((pm.sdf(m.apply(p_in)) - p.sdf(p_in)).abs() < 1e-11);
        assert!((pm.sdf(m.apply(p_mid)) - p.sdf(p_mid)).abs() < 1e-10);
        assert!((pm.sdf(m.apply(p_out)) - p.sdf(p_out)).abs() < 1e-11);
        let _ = PI;
    }
}
