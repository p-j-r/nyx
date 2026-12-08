// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Exact geometric predicates (re-exported from `geom::predicates`) and local tetrahedral
//! geometry / dihedral-angle & gradient helpers for `cdt3d`.

pub use geom::predicates::{
    in_circumsphere_sos, insphere, insphere_exact, orient3d, orient3d_exact, tet_orient,
};
use std::f64::consts::{FRAC_PI_2, PI};

pub(super) const NONE: u32 = u32::MAX;
pub(super) const VOID_TAG: u32 = u32::MAX - 1;
pub(super) const UNSET_TAG: u32 = u32::MAX;

/// Outward-oriented local face opposite vertex `k` of a positively oriented tet `(v0, v1, v2, v3)`:
/// `tet_orient(f0, f1, f2, v[k]) < 0`, so coning from an interior point `p` as `[f0, f2, f1, p]`
/// produces a strictly positive tet (`tet_orient > 0`).
pub(super) const OUTWARD_FACE: [[usize; 3]; 4] = [
    [1, 2, 3], // opposite v0
    [0, 3, 2], // opposite v1
    [0, 1, 3], // opposite v2
    [0, 2, 1], // opposite v3
];

pub(super) const TET_EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

/// For each edge `(i, j)` in `TET_EDGES`, the two local face indices `(f1, f2)` that share it.
const EDGE_FACES: [(usize, usize); 6] = [
    (2, 3), // edge (0, 1): opposite v2, v3
    (1, 3), // edge (0, 2): opposite v1, v3
    (1, 2), // edge (0, 3): opposite v1, v2
    (0, 3), // edge (1, 2): opposite v0, v3
    (0, 2), // edge (1, 3): opposite v0, v2
    (0, 1), // edge (2, 3): opposite v0, v1
];

#[inline]
pub(super) fn sorted_edge(a: u32, b: u32) -> [u32; 2] {
    [a.min(b), a.max(b)]
}

#[inline]
pub(super) fn sorted_face(a: u32, b: u32, c: u32) -> [u32; 3] {
    let mut f = [a, b, c];
    f.sort_unstable();
    f
}

#[inline]
pub(super) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub(super) fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(super) fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub(super) fn dist2(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub3(a, b);
    dot3(d, d)
}

#[inline]
pub(super) fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    dist2(a, b).sqrt()
}

/// 30-bit 3D Morton code (10 bits per axis) for cache-friendly, deterministic vertex insertion order.
pub(super) fn morton3(p: [f64; 3], lo: [f64; 3], inv_span: [f64; 3]) -> u32 {
    let expand = |mut x: u32| -> u32 {
        x &= 0x3FF;
        x = (x | (x << 16)) & 0x0300_00FF;
        x = (x | (x << 8)) & 0x0300_F00F;
        x = (x | (x << 4)) & 0x030C_30C3;
        x = (x | (x << 2)) & 0x0924_9249;
        x
    };
    let q = |k: usize| -> u32 {
        (((p[k] - lo[k]) * inv_span[k]).clamp(0.0, 1.0) * 1023.0).round() as u32
    };
    expand(q(0)) | (expand(q(1)) << 1) | (expand(q(2)) << 2)
}

/// Plain `f64` triple-product `6 * signed_volume` matching `SimplexMesh::measure`.
#[inline]
pub(super) fn tet_det6_f64(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let v = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let w = [d[0] - a[0], d[1] - a[1], d[2] - a[2]];
    u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0])
}

pub(super) fn orient_positive_tet(pts: &[[f64; 3]], mut v: [u32; 4]) -> Option<[u32; 4]> {
    let o = tet_orient(
        pts[v[0] as usize],
        pts[v[1] as usize],
        pts[v[2] as usize],
        pts[v[3] as usize],
    );
    if o == 0.0 {
        return None;
    }
    if o < 0.0 {
        v.swap(1, 2);
        if tet_orient(
            pts[v[0] as usize],
            pts[v[1] as usize],
            pts[v[2] as usize],
            pts[v[3] as usize],
        ) <= 0.0
        {
            return None;
        }
    }
    if tet_det6_f64(
        pts[v[0] as usize],
        pts[v[1] as usize],
        pts[v[2] as usize],
        pts[v[3] as usize],
    ) <= 0.0
    {
        return None;
    }
    Some(v)
}

/// Computes circumcenter and circumradius of a positively oriented tetrahedron.
pub fn tet_circumsphere(
    p0: [f64; 3],
    p1: [f64; 3],
    p2: [f64; 3],
    p3: [f64; 3],
) -> Option<([f64; 3], f64)> {
    let a = sub3(p1, p0);
    let b = sub3(p2, p0);
    let c = sub3(p3, p0);
    let a2 = dot3(a, a);
    let b2 = dot3(b, b);
    let c2 = dot3(c, c);
    let bc = cross3(b, c);
    let ca = cross3(c, a);
    let ab = cross3(a, b);
    let denom = 2.0 * dot3(a, bc);
    if !denom.is_finite() || denom.abs() <= 1e-300 {
        return None;
    }
    let inv = 1.0 / denom;
    let d = [
        (a2 * bc[0] + b2 * ca[0] + c2 * ab[0]) * inv,
        (a2 * bc[1] + b2 * ca[1] + c2 * ab[1]) * inv,
        (a2 * bc[2] + b2 * ca[2] + c2 * ab[2]) * inv,
    ];
    let cc = [p0[0] + d[0], p0[1] + d[1], p0[2] + d[2]];
    let r = dot3(d, d).sqrt();
    (cc.iter().all(|x| x.is_finite()) && r.is_finite()).then_some((cc, r))
}

/// Mean-ratio quality metric in `[0, 1]` for tetrahedron `tv` (`1.0` = regular, `0.0` = degenerate).
pub(super) fn tet_mean_ratio(pts: &[[f64; 3]], tv: [u32; 4]) -> f64 {
    let p = [
        pts[tv[0] as usize],
        pts[tv[1] as usize],
        pts[tv[2] as usize],
        pts[tv[3] as usize],
    ];
    let det6 = tet_det6_f64(p[0], p[1], p[2], p[3]);
    if !(det6 > 0.0 && det6.is_finite()) {
        return 0.0;
    }
    let mut sum_l2 = 0.0f64;
    for &(i, j) in &TET_EDGES {
        let d = sub3(p[i], p[j]);
        sum_l2 += dot3(d, d);
    }
    if !(sum_l2 > 0.0 && sum_l2.is_finite()) {
        return 0.0;
    }
    (12.0 * (0.5 * det6).cbrt().powi(2) / sum_l2).clamp(0.0, 1.0)
}

/// Computes `(min_dihedral_rad, max_dihedral_rad, min_sin_dihedral)` for a positively oriented tet.
/// Returns `None` if any face is degenerate.
pub(super) fn tet_dihedral_stats(pts: &[[f64; 3]], tv: [u32; 4]) -> Option<(f64, f64, f64)> {
    let p = [
        pts[tv[0] as usize],
        pts[tv[1] as usize],
        pts[tv[2] as usize],
        pts[tv[3] as usize],
    ];
    if tet_det6_f64(p[0], p[1], p[2], p[3]) <= 0.0 {
        return None;
    }
    let mut un = [[0.0f64; 3]; 4];
    for (k, f) in OUTWARD_FACE.iter().enumerate() {
        let n = cross3(sub3(p[f[1]], p[f[0]]), sub3(p[f[2]], p[f[0]]));
        let len2 = dot3(n, n);
        if !(len2 > 0.0 && len2.is_finite()) {
            return None;
        }
        let inv = 1.0 / len2.sqrt();
        un[k] = [n[0] * inv, n[1] * inv, n[2] * inv];
    }
    let mut min_ang = f64::INFINITY;
    let mut max_ang = 0.0f64;
    let mut min_sin = f64::INFINITY;
    for &(f1, f2) in &EDGE_FACES {
        let c = cross3(un[f1], un[f2]);
        let s = dot3(c, c).sqrt();
        let cs = -dot3(un[f1], un[f2]);
        let ang = s.atan2(cs);
        if !ang.is_finite() {
            return None;
        }
        min_ang = min_ang.min(ang);
        max_ang = max_ang.max(ang);
        min_sin = min_sin.min(s);
    }
    Some((min_ang, max_ang, min_sin))
}

/// Minimum sine of all 6 dihedral angles (`0.0` if degenerate, `2*sqrt(2)/3 ~= 0.9428` if regular).
#[inline]
#[allow(dead_code)]
pub(super) fn tet_min_sin_dihedral(pts: &[[f64; 3]], tv: [u32; 4]) -> f64 {
    tet_dihedral_stats(pts, tv).map_or(0.0, |(_, _, ms)| ms)
}

#[derive(Clone, Copy)]
struct D3 {
    v: f64,
    g: [f64; 3],
}

impl D3 {
    #[inline]
    fn c(v: f64) -> Self {
        Self { v, g: [0.0; 3] }
    }

    #[inline]
    fn sub(self, rhs: Self) -> Self {
        Self {
            v: self.v - rhs.v,
            g: [
                self.g[0] - rhs.g[0],
                self.g[1] - rhs.g[1],
                self.g[2] - rhs.g[2],
            ],
        }
    }

    #[inline]
    fn add(self, rhs: Self) -> Self {
        Self {
            v: self.v + rhs.v,
            g: [
                self.g[0] + rhs.g[0],
                self.g[1] + rhs.g[1],
                self.g[2] + rhs.g[2],
            ],
        }
    }

    #[inline]
    fn mul(self, rhs: Self) -> Self {
        Self {
            v: self.v * rhs.v,
            g: [
                self.v * rhs.g[0] + rhs.v * self.g[0],
                self.v * rhs.g[1] + rhs.v * self.g[1],
                self.v * rhs.g[2] + rhs.v * self.g[2],
            ],
        }
    }

    #[inline]
    fn div(self, rhs: Self) -> Self {
        let inv = 1.0 / rhs.v;
        let inv2 = inv * inv;
        Self {
            v: self.v * inv,
            g: [
                (self.g[0] * rhs.v - self.v * rhs.g[0]) * inv2,
                (self.g[1] * rhs.v - self.v * rhs.g[1]) * inv2,
                (self.g[2] * rhs.v - self.v * rhs.g[2]) * inv2,
            ],
        }
    }

    #[inline]
    fn sqrt(self) -> Self {
        let s = self.v.sqrt();
        let inv = 0.5 / s;
        Self {
            v: s,
            g: [self.g[0] * inv, self.g[1] * inv, self.g[2] * inv],
        }
    }

    #[inline]
    fn atan2(y: Self, x: Self) -> Self {
        let r2 = x.v * x.v + y.v * y.v;
        let inv = 1.0 / r2;
        Self {
            v: y.v.atan2(x.v),
            g: [
                (x.v * y.g[0] - y.v * x.g[0]) * inv,
                (x.v * y.g[1] - y.v * x.g[1]) * inv,
                (x.v * y.g[2] - y.v * x.g[2]) * inv,
            ],
        }
    }
}

#[inline]
fn d3_sub3(a: [D3; 3], b: [D3; 3]) -> [D3; 3] {
    [a[0].sub(b[0]), a[1].sub(b[1]), a[2].sub(b[2])]
}

#[inline]
fn d3_dot3(a: [D3; 3], b: [D3; 3]) -> D3 {
    a[0].mul(b[0]).add(a[1].mul(b[1])).add(a[2].mul(b[2]))
}

#[inline]
fn d3_cross3(a: [D3; 3], b: [D3; 3]) -> [D3; 3] {
    [
        a[1].mul(b[2]).sub(a[2].mul(b[1])),
        a[2].mul(b[0]).sub(a[0].mul(b[2])),
        a[0].mul(b[1]).sub(a[1].mul(b[0])),
    ]
}

/// Computes `(folded_angle = min(theta, pi - theta), grad_wrt_v0)` for all 6 edges of positively
/// oriented tet `[v0, v1, v2, v3]` where `v0` is the moving vertex (`p[0]`).
pub(super) fn tet_folded_dihedrals_with_grad_v0(p: [[f64; 3]; 4]) -> Option<[(f64, [f64; 3]); 6]> {
    let dp: [[D3; 3]; 4] = [
        [
            D3 {
                v: p[0][0],
                g: [1.0, 0.0, 0.0],
            },
            D3 {
                v: p[0][1],
                g: [0.0, 1.0, 0.0],
            },
            D3 {
                v: p[0][2],
                g: [0.0, 0.0, 1.0],
            },
        ],
        [D3::c(p[1][0]), D3::c(p[1][1]), D3::c(p[1][2])],
        [D3::c(p[2][0]), D3::c(p[2][1]), D3::c(p[2][2])],
        [D3::c(p[3][0]), D3::c(p[3][1]), D3::c(p[3][2])],
    ];
    let mut un = [[D3::c(0.0); 3]; 4];
    for (k, f) in OUTWARD_FACE.iter().enumerate() {
        let n = d3_cross3(d3_sub3(dp[f[1]], dp[f[0]]), d3_sub3(dp[f[2]], dp[f[0]]));
        let len2 = d3_dot3(n, n);
        if !(len2.v > 0.0 && len2.v.is_finite()) {
            return None;
        }
        let len = len2.sqrt();
        un[k] = [n[0].div(len), n[1].div(len), n[2].div(len)];
    }
    let mut out = [(0.0f64, [0.0f64; 3]); 6];
    for (idx, &(f1, f2)) in EDGE_FACES.iter().enumerate() {
        let c = d3_cross3(un[f1], un[f2]);
        let s2 = d3_dot3(c, c);
        if !(s2.v > 1e-28 && s2.v.is_finite()) {
            let cs = -(un[f1][0].v * un[f2][0].v
                + un[f1][1].v * un[f2][1].v
                + un[f1][2].v * un[f2][2].v);
            let ang_v = s2.v.max(0.0).sqrt().atan2(cs);
            out[idx] = (ang_v.min(PI - ang_v), [0.0; 3]);
            continue;
        }
        let s = s2.sqrt();
        let cs = D3::c(0.0).sub(d3_dot3(un[f1], un[f2]));
        let ang = D3::atan2(s, cs);
        if !ang.v.is_finite() || !ang.g.iter().all(|x| x.is_finite()) {
            return None;
        }
        if ang.v <= FRAC_PI_2 {
            out[idx] = (ang.v, ang.g);
        } else {
            out[idx] = (PI - ang.v, [-ang.g[0], -ang.g[1], -ang.g[2]]);
        }
    }
    Some(out)
}

/// Closest distance from point `p` to triangle `(a, b, c)`.
pub(super) fn point_triangle_dist(p: [f64; 3], a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let q = crate::adapt::geom3::closest_on_triangle(p, &[a, b, c]);
    dist3(p, q)
}
