//! Geometry oracle for 3D: where may a vertex of a surface patch or a crease curve go?
//!
//! By default a patch is the set of triangles of the input mesh and a curve the polyline of its crease edges, so flat faces and straight
//! creases are preserved exactly (a sliding vertex is projected onto the closest point of the patch or curve). A patch can be given an
//! analytic projector, for example onto a sphere or onto the zero set of a signed-distance function, so that new vertices land on the true
//! surface and the discrete domain converges to the exact one under refinement. Closest-point queries run over all triangles of the
//! patch, linear in their number: fine for the sizes of the tests and of one adaptation cycle of a chip; a bounding-volume tree is the
//! next step when a patch has millions of triangles.

use super::topo::Sig;
use super::topo3::{Face, Work3};
use std::sync::Arc;

type Projector = Arc<dyn Fn([f64; 3]) -> [f64; 3] + Send + Sync>;
type AnalyticOracle = Arc<dyn Geometry3 + Send + Sync>;

pub trait Geometry3: Sync {
    /// Closest admissible point of surface patch `patch` to `p`.
    fn project_surface(&self, p: [f64; 3], patch: u32) -> [f64; 3];
    /// Closest admissible point of crease curve `curve` to `p`.
    fn project_crease(&self, p: [f64; 3], curve: u32) -> [f64; 3];
    /// Optional analytic unit normal of surface patch `_surf` at `_p`.
    fn surface_normal(&self, _surf: usize, _p: [f64; 3]) -> Option<[f64; 3]> {
        None
    }
    /// Optional maximum principal curvature `max(|k1|, |k2|)` of surface patch `_surf` at `_p`.
    fn surface_curvature(&self, _surf: usize, _p: [f64; 3]) -> Option<f64> {
        None
    }
    /// Optional maximum Hausdorff chord distance from segment `[_a, _b]` to surface patch `_surf`.
    fn max_chord_distance(&self, _surf: usize, _a: [f64; 3], _b: [f64; 3]) -> Option<f64> {
        None
    }
}

/// Triangles and polylines taken from the input mesh, with optional analytic overrides per boundary/face label.
pub struct FacetGeometry {
    tris: Vec<Vec<[[f64; 3]; 3]>>,
    segs: Vec<Vec<([f64; 3], [f64; 3])>>,
    over: Vec<Option<Projector>>,
    analytic: Vec<Option<AnalyticOracle>>,
    sigs: Vec<Sig>,
    face_ids: Vec<Option<i32>>,
}

impl FacetGeometry {
    pub fn from_work(w: &Work3) -> Self {
        let mut tris = vec![Vec::new(); w.patches.len()];
        let mut fs: Vec<(&Face, &u32)> = w.patch_of.iter().collect();
        fs.sort_unstable();
        for (f, &p) in fs {
            tris[p as usize].push([
                w.pts[f[0] as usize],
                w.pts[f[1] as usize],
                w.pts[f[2] as usize],
            ]);
        }
        let mut segs = vec![Vec::new(); w.curves.len()];
        let mut es: Vec<_> = w.curve_of.iter().collect();
        es.sort_unstable();
        for (e, &c) in es {
            segs[c as usize].push((w.pts[e[0] as usize], w.pts[e[1] as usize]));
        }
        let np = w.patches.len();
        FacetGeometry {
            tris,
            segs,
            over: vec![None; np],
            analytic: vec![None; np],
            sigs: w.patches.iter().map(|p| p.sig).collect(),
            face_ids: w.patches.iter().map(|p| p.face_id).collect(),
        }
    }

    /// Use `f` to project every patch of boundary label `label`.
    pub fn with_projector(
        mut self,
        label: i32,
        f: impl Fn([f64; 3]) -> [f64; 3] + Send + Sync + 'static,
    ) -> Self {
        let f: Projector = Arc::new(f);
        for p in 0..self.sigs.len() {
            if self.sigs[p] == Sig::Bnd(label) || self.face_ids[p] == Some(label) {
                self.over[p] = Some(f.clone());
            }
        }
        self
    }

    /// Attach a full [`Geometry3`] oracle (projection, normal, curvature, and chord distance) to every patch matching `label`.
    pub fn with_geometry(mut self, label: i32, geom: impl Geometry3 + Send + 'static) -> Self {
        let g: AnalyticOracle = Arc::new(geom);
        for p in 0..self.sigs.len() {
            if matches!(self.sigs[p], Sig::Bnd(l) | Sig::Sheet(l) if l == label)
                || self.face_ids[p] == Some(label)
            {
                self.analytic[p] = Some(g.clone());
            }
        }
        self
    }
}

impl Geometry3 for FacetGeometry {
    fn project_surface(&self, p: [f64; 3], patch: u32) -> [f64; 3] {
        if let Some(Some(g)) = self.analytic.get(patch as usize) {
            return g.project_surface(p, patch);
        }
        if let Some(Some(f)) = self.over.get(patch as usize) {
            return f(p);
        }
        let mut best = (f64::INFINITY, p);
        for t in &self.tris[patch as usize] {
            let q = closest_on_triangle(p, t);
            let r2 = d2(q, p);
            if r2 < best.0 {
                best = (r2, q);
            }
        }
        best.1
    }

    fn project_crease(&self, p: [f64; 3], curve: u32) -> [f64; 3] {
        let mut best = (f64::INFINITY, p);
        for (a, b) in &self.segs[curve as usize] {
            let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let l2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
            let t = if l2 > 1e-300 {
                (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1] + (p[2] - a[2]) * d[2]) / l2)
                    .clamp(0.0, 1.0)
            } else {
                0.0
            };
            let q = [a[0] + t * d[0], a[1] + t * d[1], a[2] + t * d[2]];
            let r2 = d2(q, p);
            if r2 < best.0 {
                best = (r2, q);
            }
        }
        best.1
    }

    fn surface_normal(&self, surf: usize, p: [f64; 3]) -> Option<[f64; 3]> {
        self.analytic.get(surf)?.as_ref()?.surface_normal(surf, p)
    }

    fn surface_curvature(&self, surf: usize, p: [f64; 3]) -> Option<f64> {
        self.analytic
            .get(surf)?
            .as_ref()?
            .surface_curvature(surf, p)
    }

    fn max_chord_distance(&self, surf: usize, a: [f64; 3], b: [f64; 3]) -> Option<f64> {
        self.analytic
            .get(surf)?
            .as_ref()?
            .max_chord_distance(surf, a, b)
    }
}

fn d2(a: [f64; 3], b: [f64; 3]) -> f64 {
    (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Closest point of triangle `t` to `p` (the case analysis of Ericson, *Real-Time Collision Detection*, 5.1.5).
pub fn closest_on_triangle(p: [f64; 3], t: &[[f64; 3]; 3]) -> [f64; 3] {
    let [a, b, c] = *t;
    let (ab, ac, ap) = (sub(b, a), sub(c, a), sub(p, a));
    let (d1, d2_) = (dot(ab, ap), dot(ac, ap));
    if d1 <= 0.0 && d2_ <= 0.0 {
        return a;
    }
    let bp = sub(p, b);
    let (d3, d4) = (dot(ab, bp), dot(ac, bp));
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2_;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return [a[0] + v * ab[0], a[1] + v * ab[1], a[2] + v * ab[2]];
    }
    let cp = sub(p, c);
    let (d5, d6) = (dot(ab, cp), dot(ac, cp));
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2_ - d1 * d6;
    if vb <= 0.0 && d2_ >= 0.0 && d6 <= 0.0 {
        let w = d2_ / (d2_ - d6);
        return [a[0] + w * ac[0], a[1] + w * ac[1], a[2] + w * ac[2]];
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return [
            b[0] + w * (c[0] - b[0]),
            b[1] + w * (c[1] - b[1]),
            b[2] + w * (c[2] - b[2]),
        ];
    }
    let denom = 1.0 / (va + vb + vc);
    let (v, w) = (vb * denom, vc * denom);
    [
        a[0] + ab[0] * v + ac[0] * w,
        a[1] + ab[1] * v + ac[1] * w,
        a[2] + ab[2] * v + ac[2] * w,
    ]
}

/// Analytic [`Geometry3`] oracle for a sphere of given `centre` and `radius` (`F1.2`).
#[derive(Clone, Copy, Debug)]
pub struct SphereProjector {
    pub centre: [f64; 3],
    pub radius: f64,
}

impl SphereProjector {
    pub fn new(centre: [f64; 3], radius: f64) -> Self {
        SphereProjector { centre, radius }
    }

    pub fn project_point(&self, p: [f64; 3]) -> [f64; 3] {
        let d = sub(p, self.centre);
        let r = dot(d, d).sqrt();
        if r > 1e-300 {
            [
                self.centre[0] + d[0] / r * self.radius,
                self.centre[1] + d[1] / r * self.radius,
                self.centre[2] + d[2] / r * self.radius,
            ]
        } else {
            [self.centre[0] + self.radius, self.centre[1], self.centre[2]]
        }
    }
}

impl Geometry3 for SphereProjector {
    fn project_surface(&self, p: [f64; 3], _patch: u32) -> [f64; 3] {
        self.project_point(p)
    }

    fn project_crease(&self, p: [f64; 3], _curve: u32) -> [f64; 3] {
        self.project_point(p)
    }

    fn surface_normal(&self, _surf: usize, p: [f64; 3]) -> Option<[f64; 3]> {
        let d = sub(p, self.centre);
        let r = dot(d, d).sqrt();
        if r > 1e-300 {
            Some([d[0] / r, d[1] / r, d[2] / r])
        } else {
            None
        }
    }

    fn surface_curvature(&self, _surf: usize, _p: [f64; 3]) -> Option<f64> {
        if self.radius > 0.0 && self.radius.is_finite() {
            Some(1.0 / self.radius)
        } else {
            None
        }
    }

    fn max_chord_distance(&self, _surf: usize, a: [f64; 3], b: [f64; 3]) -> Option<f64> {
        if !(self.radius > 0.0 && self.radius.is_finite()) {
            return None;
        }
        let r = self.radius;
        let da = sub(a, self.centre);
        let db = sub(b, self.centre);
        let ab = sub(b, a);
        let ra = dot(da, da).sqrt();
        let rb = dot(db, db).sqrt();
        let l2 = dot(ab, ab);
        let t_star = if l2 > 1e-300 {
            (-dot(da, ab) / l2).clamp(0.0, 1.0)
        } else {
            0.0
        };
        let eval_dev = |t: f64| -> f64 {
            let qt = [da[0] + t * ab[0], da[1] + t * ab[1], da[2] + t * ab[2]];
            let rq = dot(qt, qt).sqrt();
            let denom = rq + r;
            if denom <= 1e-300 {
                0.0
            } else {
                // Exact cancellation-free radial residual |(1-t)(ra^2 - r^2) + t(rb^2 - r^2) - t(1-t)|b-a|^2| / (|q-c| + r)
                let num =
                    (1.0 - t) * (ra - r) * (ra + r) + t * (rb - r) * (rb + r) - t * (1.0 - t) * l2;
                num.abs() / denom
            }
        };
        let mut best = 0.0_f64;
        for t in [0.0, 0.5, 1.0, t_star] {
            best = best.max(eval_dev(t));
        }
        Some(best)
    }
}

/// Implicit signed-distance / level-set [`Geometry3`] oracle (`F1.2`).
pub struct SdfProjector<F> {
    sdf: F,
    step: f64,
}

impl<F> SdfProjector<F>
where
    F: Fn(&[f64; 3]) -> f64 + Send + Sync,
{
    pub fn new(sdf: F) -> Self {
        SdfProjector { sdf, step: 1e-6 }
    }

    pub fn with_step(mut self, step: f64) -> Self {
        self.step = step;
        self
    }

    #[inline]
    fn scale_at(&self, p: [f64; 3], f0: f64) -> f64 {
        let pmax = p[0].abs().max(p[1].abs()).max(p[2].abs()).max(f0.abs());
        if pmax > 0.0 {
            pmax
        } else {
            1.0
        }
    }

    fn grad_at(&self, p: [f64; 3], h: f64) -> [f64; 3] {
        let mut g = [0.0; 3];
        for k in 0..3 {
            let (mut hi, mut lo) = (p, p);
            hi[k] += h;
            lo[k] -= h;
            g[k] = ((self.sdf)(&hi) - (self.sdf)(&lo)) / (2.0 * h);
        }
        g
    }

    pub fn project_point(&self, mut p: [f64; 3]) -> [f64; 3] {
        for _ in 0..30 {
            let f0 = (self.sdf)(&p);
            let scale = self.scale_at(p, f0);
            let h = (self.step * scale).max(1e-30);
            let g = self.grad_at(p, h);
            let g2 = dot(g, g);
            if f0.abs() < 1e-14 * scale || g2 <= 1e-300 {
                break;
            }
            p = [
                p[0] - f0 * g[0] / g2,
                p[1] - f0 * g[1] / g2,
                p[2] - f0 * g[2] / g2,
            ];
        }
        p
    }
}

impl<F> Geometry3 for SdfProjector<F>
where
    F: Fn(&[f64; 3]) -> f64 + Send + Sync,
{
    fn project_surface(&self, p: [f64; 3], _patch: u32) -> [f64; 3] {
        self.project_point(p)
    }

    fn project_crease(&self, p: [f64; 3], _curve: u32) -> [f64; 3] {
        self.project_point(p)
    }

    fn surface_normal(&self, _surf: usize, p: [f64; 3]) -> Option<[f64; 3]> {
        let f0 = (self.sdf)(&p);
        let h = (self.step * self.scale_at(p, f0)).max(1e-30);
        let g = self.grad_at(p, h);
        let gn = dot(g, g).sqrt();
        if gn > 1e-300 {
            Some([g[0] / gn, g[1] / gn, g[2] / gn])
        } else {
            None
        }
    }

    fn surface_curvature(&self, _surf: usize, p: [f64; 3]) -> Option<f64> {
        let f0 = (self.sdf)(&p);
        let scale = self.scale_at(p, f0);
        let h1 = (self.step * scale).max(1e-30);
        let g = self.grad_at(p, h1);
        let gn = dot(g, g).sqrt();
        if !(gn > 1e-300 && gn.is_finite()) {
            return None;
        }
        let n = [g[0] / gn, g[1] / gn, g[2] / gn];
        // Build an orthonormal basis (t1, t2) of the tangent plane n^\perp.
        let ref_axis = if n[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let proj = dot(ref_axis, n);
        let raw_t1 = [
            ref_axis[0] - proj * n[0],
            ref_axis[1] - proj * n[1],
            ref_axis[2] - proj * n[2],
        ];
        let t1_n = dot(raw_t1, raw_t1).sqrt();
        let t1 = [raw_t1[0] / t1_n, raw_t1[1] / t1_n, raw_t1[2] / t1_n];
        let t2 = [
            n[1] * t1[2] - n[2] * t1[1],
            n[2] * t1[0] - n[0] * t1[2],
            n[0] * t1[1] - n[1] * t1[0],
        ];
        // Second-derivative step balanced for IEEE-754 f64 O(eps / h^2) vs O(h^2).
        let h2 = (1e-4 * scale).max(1e-20);
        let mut hess = [[0.0; 3]; 3];
        for i in 0..3 {
            let (mut hi, mut lo) = (p, p);
            hi[i] += h2;
            lo[i] -= h2;
            hess[i][i] = ((self.sdf)(&hi) - 2.0 * f0 + (self.sdf)(&lo)) / (h2 * h2);
            for j in (i + 1)..3 {
                let (mut pp, mut pm, mut mp, mut mm) = (p, p, p, p);
                pp[i] += h2;
                pp[j] += h2;
                pm[i] += h2;
                pm[j] -= h2;
                mp[i] -= h2;
                mp[j] += h2;
                mm[i] -= h2;
                mm[j] -= h2;
                let v = ((self.sdf)(&pp) - (self.sdf)(&pm) - (self.sdf)(&mp) + (self.sdf)(&mm))
                    / (4.0 * h2 * h2);
                hess[i][j] = v;
                hess[j][i] = v;
            }
        }
        let quad = |u: [f64; 3], v: [f64; 3]| -> f64 {
            let mut s = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    s += u[i] * hess[i][j] * v[j];
                }
            }
            s / gn
        };
        let (s00, s01, s11) = (quad(t1, t1), quad(t1, t2), quad(t2, t2));
        let mean = 0.5 * (s00 + s11);
        let diff = (0.5 * (s00 - s11)).hypot(s01);
        let kmax = mean.abs() + diff;
        kmax.is_finite().then_some(kmax)
    }

    fn max_chord_distance(&self, _surf: usize, a: [f64; 3], b: [f64; 3]) -> Option<f64> {
        let mut best = 0.0_f64;
        for t in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let q = [
                a[0] + t * (b[0] - a[0]),
                a[1] + t * (b[1] - a[1]),
                a[2] + t * (b[2] - a[2]),
            ];
            let proj = self.project_point(q);
            best = best.max(d2(q, proj).sqrt());
        }
        Some(best)
    }
}

/// Projector onto the sphere of the given centre and radius.
pub fn sphere_projector(
    centre: [f64; 3],
    radius: f64,
) -> impl Fn([f64; 3]) -> [f64; 3] + Send + Sync + 'static {
    let sp = SphereProjector::new(centre, radius);
    move |p| sp.project_point(p)
}

/// Projector onto the zero set of a smooth signed-distance-like function (Newton steps along the numerical gradient).
pub fn sdf_projector3(
    sdf: impl Fn(&[f64; 3]) -> f64 + Send + Sync + 'static,
) -> impl Fn([f64; 3]) -> [f64; 3] + Send + Sync + 'static {
    let proj = SdfProjector::new(sdf);
    move |p| proj.project_point(p)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adapt::field::UniformSize;
    use crate::adapt::topo3::{TopoOptions3, VClass3};
    use crate::mesh::fixtures::box_tet;

    #[test]
    fn triangle_closest_point_covers_face_edge_and_vertex_regions() {
        let t = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let q = closest_on_triangle([0.2, 0.2, 5.0], &t);
        assert!(d2(q, [0.2, 0.2, 0.0]) < 1e-28);
        assert_eq!(closest_on_triangle([0.5, -1.0, 0.3], &t), [0.5, 0.0, 0.0]);
        assert_eq!(closest_on_triangle([-1.0, -1.0, 1.0], &t), [0.0, 0.0, 0.0]);
        let q = closest_on_triangle([1.0, 1.0, 0.0], &t);
        assert!((q[0] - 0.5).abs() < 1e-15 && (q[1] - 0.5).abs() < 1e-15);
    }

    #[test]
    fn patches_and_creases_of_a_box_project_onto_the_box() {
        let m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [3, 3, 3]);
        let w = Work3::from_mesh(&m, &UniformSize(0.3), &TopoOptions3::default()).unwrap();
        let g = FacetGeometry::from_work(&w);
        assert!(g.surface_normal(0, [0.0, 0.5, 0.5]).is_none());
        assert!(g.surface_curvature(0, [0.0, 0.5, 0.5]).is_none());
        assert!(g
            .max_chord_distance(0, [0.0, 0.0, 0.0], [0.0, 1.0, 0.0])
            .is_none());
        // a face vertex and a crease vertex of the box
        let fv = (0..w.pts.len())
            .find(|&v| matches!(w.vclass[v], VClass3::Surface(_)) && w.pts[v][0] == 0.0)
            .unwrap();
        let VClass3::Surface(p) = w.vclass[fv] else {
            unreachable!()
        };
        let q = g.project_surface([-0.4, w.pts[fv][1], w.pts[fv][2]], p);
        assert!(q[0].abs() < 1e-15);
        let cv = (0..w.pts.len())
            .find(|&v| {
                matches!(w.vclass[v], VClass3::Crease(_))
                    && w.pts[v][0] == 0.0
                    && w.pts[v][1] == 0.0
            })
            .unwrap();
        let VClass3::Crease(c) = w.vclass[cv] else {
            unreachable!()
        };
        let q = g.project_crease([0.3, 0.2, w.pts[cv][2]], c);
        assert!(q[0].abs() < 1e-15 && q[1].abs() < 1e-15);
    }

    #[test]
    fn sphere_and_sdf_projectors_agree() {
        let s = sphere_projector([0.5, 0.0, -1.0], 2.0);
        let f = sdf_projector3(|p| {
            ((p[0] - 0.5).powi(2) + p[1].powi(2) + (p[2] + 1.0).powi(2)).sqrt() - 2.0
        });
        for p in [[1.0, 1.0, 1.0], [-3.0, 0.2, 0.0], [0.5, 3.1, -2.0]] {
            let (a, b) = (s(p), f(p));
            assert!(d2(a, b) < 1e-16);
        }
    }

    #[test]
    fn analytic_geometry3_queries_on_sphere_and_sdf_agree() {
        let c = [0.5, -0.25, 1.0];
        let r = 2.5;
        let sp = SphereProjector::new(c, r);
        let sdf = SdfProjector::new(move |p: &[f64; 3]| {
            // Test a non-unit-gradient quadratic implicit function ||p - c||^2 - r^2 as well!
            (p[0] - c[0]).powi(2) + (p[1] - c[1]).powi(2) + (p[2] - c[2]).powi(2) - r * r
        });
        let theta = 0.4_f64;
        let pa = [c[0] + r * theta.cos(), c[1] + r * theta.sin(), c[2]];
        let pb = [c[0] + r * (-theta).cos(), c[1] + r * (-theta).sin(), c[2]];

        let ns = sp.surface_normal(0, pa).unwrap();
        let nf = sdf.surface_normal(0, pa).unwrap();
        assert!(d2(ns, [theta.cos(), theta.sin(), 0.0]) < 1e-28);
        assert!(d2(ns, nf) < 1e-12);

        let ks = sp.surface_curvature(0, pa).unwrap();
        let kf = sdf.surface_curvature(0, pa).unwrap();
        assert!((ks - 1.0 / r).abs() < 1e-15);
        assert!((ks - kf).abs() < 1e-6, "ks={ks}, kf={kf}");

        let exact_sagitta = r * (1.0 - theta.cos());
        let ds = sp.max_chord_distance(0, pa, pb).unwrap();
        let df = sdf.max_chord_distance(0, pa, pb).unwrap();
        assert!((ds - exact_sagitta).abs() < 1e-15);
        assert!((ds - df).abs() < 1e-12);

        // Cancellation-free check on tiny chord L ~ 2e-7 * R.
        let eps = 1e-7_f64;
        let qa = [c[0] + r * eps.cos(), c[1] + r * eps.sin(), c[2]];
        let qb = [c[0] + r * eps.cos(), c[1] - r * eps.sin(), c[2]];
        let tiny_exact = 0.5 * r * eps * eps;
        let tiny_ds = sp.max_chord_distance(0, qa, qb).unwrap();
        assert!(((tiny_ds - tiny_exact) / tiny_exact).abs() < 1e-6);

        // Cylinder SDF principal curvature max(|1/R_cyl|, |0|) == 1/R_cyl and FacetGeometry delegation.
        let cyl = SdfProjector::new(|p: &[f64; 3]| (p[0] * p[0] + p[1] * p[1]).sqrt() - 0.4);
        assert!((cyl.surface_curvature(0, [0.4, 0.0, 1.3]).unwrap() - 2.5).abs() < 1e-6);

        let m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [2, 2, 2]);
        let w = Work3::from_mesh(&m, &UniformSize(0.5), &TopoOptions3::default()).unwrap();
        let label = m.facet_label[0];
        let pid = w
            .patches
            .iter()
            .position(|p| p.sig == Sig::Bnd(label))
            .unwrap();
        let fg = FacetGeometry::from_work(&w).with_geometry(label, sp);
        assert!((fg.surface_curvature(pid, pa).unwrap() - 1.0 / r).abs() < 1e-15);
    }
}
