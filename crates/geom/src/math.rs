// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Small vector, box and similarity-transform helpers (2D and 3D, `f64`, plain arrays).

pub type V2 = [f64; 2];
pub type V3 = [f64; 3];

pub const TAU: f64 = std::f64::consts::TAU;

#[inline]
pub fn add2(a: V2, b: V2) -> V2 {
    [a[0] + b[0], a[1] + b[1]]
}
#[inline]
pub fn sub2(a: V2, b: V2) -> V2 {
    [a[0] - b[0], a[1] - b[1]]
}
#[inline]
pub fn mul2(a: V2, s: f64) -> V2 {
    [a[0] * s, a[1] * s]
}
#[inline]
pub fn dot2(a: V2, b: V2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
#[inline]
pub fn cross2(a: V2, b: V2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
#[inline]
pub fn norm2(a: V2) -> f64 {
    a[0].hypot(a[1])
}
#[inline]
pub fn dist2(a: V2, b: V2) -> f64 {
    norm2(sub2(a, b))
}
/// Rotation by +90 degrees (the left normal of a direction).
#[inline]
pub fn perp(a: V2) -> V2 {
    [-a[1], a[0]]
}

#[inline]
pub fn sub3(a: V3, b: V3) -> V3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
pub fn add3(a: V3, b: V3) -> V3 {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
#[inline]
pub fn mul3(a: V3, s: f64) -> V3 {
    [a[0] * s, a[1] * s, a[2] * s]
}
#[inline]
pub fn dot3(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
#[inline]
pub fn cross3(a: V3, b: V3) -> V3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
pub fn norm3(a: V3) -> f64 {
    dot3(a, a).sqrt()
}
#[inline]
pub fn unit3(a: V3) -> V3 {
    let n = norm3(a);
    if n > 0.0 {
        mul3(a, 1.0 / n)
    } else {
        a
    }
}
#[inline]
pub fn to3(p: V2) -> V3 {
    [p[0], p[1], 0.0]
}

/// Angle of `a` relative to `base`, wrapped into `[base, base + TAU)`.
#[inline]
pub fn wrap_from(t: f64, base: f64) -> f64 {
    base + (t - base).rem_euclid(TAU)
}

/// Axis-aligned box (2D or 3D; 2D boxes keep z = 0).
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Aabb {
    pub lo: V3,
    pub hi: V3,
}

impl Aabb {
    pub const EMPTY: Aabb = Aabb { lo: [f64::INFINITY; 3], hi: [f64::NEG_INFINITY; 3] };

    pub fn new(lo: V3, hi: V3) -> Aabb {
        Aabb { lo, hi }
    }
    pub fn is_empty(&self) -> bool {
        (0..3).any(|k| self.lo[k] > self.hi[k])
    }
    pub fn grow(&mut self, p: V3) {
        for (k, &x) in p.iter().enumerate() {
            self.lo[k] = self.lo[k].min(x);
            self.hi[k] = self.hi[k].max(x);
        }
    }
    pub fn union(&self, o: &Aabb) -> Aabb {
        let mut r = *self;
        if !o.is_empty() {
            r.grow(o.lo);
            r.grow(o.hi);
        }
        r
    }
    pub fn pad(&self, d: f64) -> Aabb {
        Aabb { lo: sub3(self.lo, [d; 3]), hi: add3(self.hi, [d; 3]) }
    }
    pub fn overlaps(&self, o: &Aabb) -> bool {
        (0..3).all(|k| self.lo[k] <= o.hi[k] && o.lo[k] <= self.hi[k])
    }
    pub fn contains(&self, p: V3) -> bool {
        (0..3).all(|k| p[k] >= self.lo[k] && p[k] <= self.hi[k])
    }
    pub fn diagonal(&self) -> f64 {
        if self.is_empty() {
            0.0
        } else {
            norm3(sub3(self.hi, self.lo))
        }
    }
    pub fn center(&self) -> V3 {
        mul3(add3(self.lo, self.hi), 0.5)
    }
}

/// Similarity transform of the plane: `p -> m p + t` with `m = s * R` or `s * R * mirror`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Xf2 {
    pub m: [[f64; 2]; 2],
    pub t: V2,
}

impl Xf2 {
    pub const ID: Xf2 = Xf2 { m: [[1.0, 0.0], [0.0, 1.0]], t: [0.0; 2] };

    pub fn apply(&self, p: V2) -> V2 {
        [self.m[0][0] * p[0] + self.m[0][1] * p[1] + self.t[0], self.m[1][0] * p[0] + self.m[1][1] * p[1] + self.t[1]]
    }
    /// Linear part only (directions).
    pub fn apply_dir(&self, p: V2) -> V2 {
        [self.m[0][0] * p[0] + self.m[0][1] * p[1], self.m[1][0] * p[0] + self.m[1][1] * p[1]]
    }
    pub fn det(&self) -> f64 {
        self.m[0][0] * self.m[1][1] - self.m[0][1] * self.m[1][0]
    }
    /// Uniform scale factor.
    pub fn scale(&self) -> f64 {
        self.det().abs().sqrt()
    }
    pub fn mirrored(&self) -> bool {
        self.det() < 0.0
    }
    /// `self` applied after `o`.
    pub fn after(&self, o: &Xf2) -> Xf2 {
        let (a, b) = (self.m, o.m);
        let m = [
            [a[0][0] * b[0][0] + a[0][1] * b[1][0], a[0][0] * b[0][1] + a[0][1] * b[1][1]],
            [a[1][0] * b[0][0] + a[1][1] * b[1][0], a[1][0] * b[0][1] + a[1][1] * b[1][1]],
        ];
        Xf2 { m, t: self.apply(o.t) }
    }
    pub fn inverse(&self) -> Xf2 {
        let d = self.det();
        let m = [[self.m[1][1] / d, -self.m[0][1] / d], [-self.m[1][0] / d, self.m[0][0] / d]];
        let inv = Xf2 { m, t: [0.0; 2] };
        Xf2 { m, t: mul2(inv.apply(self.t), -1.0) }
    }
    pub fn translate(t: V2) -> Xf2 {
        Xf2 { m: Xf2::ID.m, t }
    }
    pub fn rotate(rad: f64) -> Xf2 {
        let (s, c) = rad.sin_cos();
        Xf2 { m: [[c, -s], [s, c]], t: [0.0; 2] }
    }
    pub fn scaling(s: f64) -> Xf2 {
        Xf2 { m: [[s, 0.0], [0.0, s]], t: [0.0; 2] }
    }
    /// Reflection across the line `p[axis] = at`.
    pub fn mirror(axis: usize, at: f64) -> Xf2 {
        let mut m = Xf2::ID.m;
        m[axis][axis] = -1.0;
        let mut t = [0.0; 2];
        t[axis] = 2.0 * at;
        Xf2 { m, t }
    }
}

/// 64-bit content hasher (splitmix-style mixing); deterministic across runs and platforms.
#[derive(Clone, Copy, Debug)]
pub struct Hasher64(pub u64);

impl Hasher64 {
    pub fn new() -> Self {
        Hasher64(0x9E37_79B9_7F4A_7C15)
    }
    pub fn u64(&mut self, v: u64) -> &mut Self {
        let mut z = (self.0 ^ v).wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        self.0 = z ^ (z >> 31);
        self
    }
    pub fn f64(&mut self, v: f64) -> &mut Self {
        self.u64(if v == 0.0 { 0 } else { v.to_bits() })
    }
    pub fn str(&mut self, s: &str) -> &mut Self {
        self.u64(s.len() as u64);
        for b in s.bytes() {
            self.u64(b as u64);
        }
        self
    }
    pub fn finish(&self) -> u64 {
        self.0
    }
}

impl Default for Hasher64 {
    fn default() -> Self {
        Self::new()
    }
}

/// Placement of a solid: a plane similarity plus an affine map of z (`z -> zs * z + zt`, `zs = +-scale`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Xf3 {
    pub xy: Xf2,
    pub zs: f64,
    pub zt: f64,
}

impl Xf3 {
    pub const ID: Xf3 = Xf3 { xy: Xf2::ID, zs: 1.0, zt: 0.0 };
    /// `self` applied after `o`.
    pub fn after(&self, o: &Xf3) -> Xf3 {
        Xf3 { xy: self.xy.after(&o.xy), zs: self.zs * o.zs, zt: self.zs * o.zt + self.zt }
    }
    pub fn interval(&self, z: (f64, f64)) -> (f64, f64) {
        let (a, b) = (self.zs * z.0 + self.zt, self.zs * z.1 + self.zt);
        (a.min(b), a.max(b))
    }
    pub fn key(&self) -> [u64; 8] {
        let f = |v: f64| if v == 0.0 { 0 } else { v.to_bits() };
        [
            self.xy.m[0][0],
            self.xy.m[0][1],
            self.xy.m[1][0],
            self.xy.m[1][1],
            self.xy.t[0],
            self.xy.t[1],
            self.zs,
            self.zt,
        ]
        .map(f)
    }
}

/// General affine map of space (rotations about any axis, mirrors, uniform scale, translation), used by polyhedral solids.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Aff3 {
    pub m: [[f64; 3]; 3],
    pub t: V3,
}

impl Aff3 {
    pub const ID: Aff3 = Aff3 { m: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], t: [0.0; 3] };
    pub fn apply(&self, p: V3) -> V3 {
        let r = |i: usize| self.m[i][0] * p[0] + self.m[i][1] * p[1] + self.m[i][2] * p[2] + self.t[i];
        [r(0), r(1), r(2)]
    }
    /// Linear part only (directions).
    pub fn apply_dir(&self, v: V3) -> V3 {
        let r = |i: usize| self.m[i][0] * v[0] + self.m[i][1] * v[1] + self.m[i][2] * v[2];
        [r(0), r(1), r(2)]
    }
    pub fn det(&self) -> f64 {
        let m = &self.m;
        m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
    }
    /// Cofactor matrix of `self.m`.
    fn cofactor(&self) -> [[f64; 3]; 3] {
        let m = &self.m;
        [
            [
                m[1][1] * m[2][2] - m[1][2] * m[2][1],
                m[1][2] * m[2][0] - m[1][0] * m[2][2],
                m[1][0] * m[2][1] - m[1][1] * m[2][0],
            ],
            [
                m[0][2] * m[2][1] - m[0][1] * m[2][2],
                m[0][0] * m[2][2] - m[0][2] * m[2][0],
                m[0][1] * m[2][0] - m[0][0] * m[2][1],
            ],
            [
                m[0][1] * m[1][2] - m[0][2] * m[1][1],
                m[0][2] * m[1][0] - m[0][0] * m[1][2],
                m[0][0] * m[1][1] - m[0][1] * m[1][0],
            ],
        ]
    }
    /// General 3x3 inverse via adjugate / determinant; `None` if singular or non-finite.
    pub fn inverse(&self) -> Option<Aff3> {
        let d = self.det();
        if !d.is_finite() || d == 0.0 {
            return None;
        }
        let inv_d = 1.0 / d;
        if !inv_d.is_finite() {
            return None;
        }
        let c = self.cofactor();
        let m = [
            [c[0][0] * inv_d, c[1][0] * inv_d, c[2][0] * inv_d],
            [c[0][1] * inv_d, c[1][1] * inv_d, c[2][1] * inv_d],
            [c[0][2] * inv_d, c[1][2] * inv_d, c[2][2] * inv_d],
        ];
        let inv_lin = Aff3 { m, t: [0.0; 3] };
        let t = mul3(inv_lin.apply_dir(self.t), -1.0);
        if m.iter().flatten().all(|x| x.is_finite()) && t.iter().all(|x| x.is_finite()) {
            Some(Aff3 { m, t })
        } else {
            None
        }
    }
    /// Inverse-transpose unit normal (`unit3(M^{-T} n)`), handling reflections via `det.signum()`.
    pub fn apply_normal(&self, n: V3) -> V3 {
        let d = self.det();
        if !d.is_finite() || d == 0.0 {
            return [0.0; 3];
        }
        let c = self.cofactor();
        // M^{-T} = cofactor(M) / det(M); normalizing divides out |det(M)| leaving sign(det(M)).
        let v = [
            c[0][0] * n[0] + c[0][1] * n[1] + c[0][2] * n[2],
            c[1][0] * n[0] + c[1][1] * n[1] + c[1][2] * n[2],
            c[2][0] * n[0] + c[2][1] * n[1] + c[2][2] * n[2],
        ];
        unit3(mul3(v, d.signum()))
    }
    /// `self` applied after `o`.
    pub fn after(&self, o: &Aff3) -> Aff3 {
        let mut m = [[0.0; 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x = (0..3).map(|k| self.m[i][k] * o.m[k][j]).sum();
            }
        }
        Aff3 { m, t: self.apply(o.t) }
    }
    pub fn translate(t: V3) -> Aff3 {
        Aff3 { t, ..Aff3::ID }
    }
    pub fn scaling(s: f64, about: V3) -> Aff3 {
        Aff3 { m: [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]], t: mul3(about, 1.0 - s) }
    }
    /// Reflection across the plane `p[axis] = at`.
    pub fn mirror(axis: usize, at: f64) -> Aff3 {
        let mut a = Aff3::ID;
        a.m[axis][axis] = -1.0;
        a.t[axis] = 2.0 * at;
        a
    }
    /// Rotation by `rad` about the line through `about` along the unit vector `k` (Rodrigues).
    pub fn rotation(k: V3, rad: f64, about: V3) -> Aff3 {
        let (s, c) = rad.sin_cos();
        let m = [
            [c + k[0] * k[0] * (1.0 - c), k[0] * k[1] * (1.0 - c) - k[2] * s, k[0] * k[2] * (1.0 - c) + k[1] * s],
            [k[1] * k[0] * (1.0 - c) + k[2] * s, c + k[1] * k[1] * (1.0 - c), k[1] * k[2] * (1.0 - c) - k[0] * s],
            [k[2] * k[0] * (1.0 - c) - k[1] * s, k[2] * k[1] * (1.0 - c) + k[0] * s, c + k[2] * k[2] * (1.0 - c)],
        ];
        let r = Aff3 { m, t: [0.0; 3] };
        Aff3::translate(about).after(&r).after(&Aff3::translate(mul3(about, -1.0)))
    }
    pub fn key(&self) -> [u64; 12] {
        let f = |v: f64| if v == 0.0 { 0 } else { v.to_bits() };
        [
            self.m[0][0],
            self.m[0][1],
            self.m[0][2],
            self.m[1][0],
            self.m[1][1],
            self.m[1][2],
            self.m[2][0],
            self.m[2][1],
            self.m[2][2],
            self.t[0],
            self.t[1],
            self.t[2],
        ]
        .map(f)
    }
}

/// Right-handed rigid orthonormal 3D frame (`axes[0] x axes[1] = axes[2]`) plus uniform positive `scale > 0`.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Pose3 {
    pub origin: V3,
    pub axes: [V3; 3],
    pub scale: f64,
}

impl Default for Pose3 {
    fn default() -> Self {
        Self::ID
    }
}

impl Pose3 {
    pub const ID: Pose3 = Pose3 {
        origin: [0.0; 3],
        axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        scale: 1.0,
    };

    /// Right-handed orthonormal frame at `origin` whose local Z axis (`axes[2]`) is world axis `axis % 3`.
    pub fn from_axis(origin: V3, axis: usize) -> Pose3 {
        let a = axis % 3;
        let b = (a + 1) % 3;
        let c = (a + 2) % 3;
        let mut e0 = [0.0; 3];
        let mut e1 = [0.0; 3];
        let mut e2 = [0.0; 3];
        e0[b] = 1.0;
        e1[c] = 1.0;
        e2[a] = 1.0;
        Pose3 { origin, axes: [e0, e1, e2], scale: 1.0 }
    }

    #[inline]
    pub fn apply(&self, p: V3) -> V3 {
        let s = self.scale;
        [
            self.origin[0] + s * (p[0] * self.axes[0][0] + p[1] * self.axes[1][0] + p[2] * self.axes[2][0]),
            self.origin[1] + s * (p[0] * self.axes[0][1] + p[1] * self.axes[1][1] + p[2] * self.axes[2][1]),
            self.origin[2] + s * (p[0] * self.axes[0][2] + p[1] * self.axes[1][2] + p[2] * self.axes[2][2]),
        ]
    }

    /// Rotates a direction vector into world coordinates without scaling or translation.
    #[inline]
    pub fn apply_dir(&self, v: V3) -> V3 {
        [
            v[0] * self.axes[0][0] + v[1] * self.axes[1][0] + v[2] * self.axes[2][0],
            v[0] * self.axes[0][1] + v[1] * self.axes[1][1] + v[2] * self.axes[2][1],
            v[0] * self.axes[0][2] + v[1] * self.axes[1][2] + v[2] * self.axes[2][2],
        ]
    }

    /// Rotates a world direction vector into local coordinates without scaling or translation.
    #[inline]
    pub fn inv_apply_dir(&self, v: V3) -> V3 {
        [dot3(self.axes[0], v), dot3(self.axes[1], v), dot3(self.axes[2], v)]
    }

    /// Maps a world point into local coordinates.
    #[inline]
    pub fn inv_apply(&self, p: V3) -> V3 {
        let d = sub3(p, self.origin);
        mul3(self.inv_apply_dir(d), 1.0 / self.scale)
    }

    pub fn inverse(&self) -> Pose3 {
        let inv_scale = 1.0 / self.scale;
        let inv_axes = [
            [self.axes[0][0], self.axes[1][0], self.axes[2][0]],
            [self.axes[0][1], self.axes[1][1], self.axes[2][1]],
            [self.axes[0][2], self.axes[1][2], self.axes[2][2]],
        ];
        let inv_origin = mul3(self.inv_apply_dir(self.origin), -inv_scale);
        Pose3 { origin: inv_origin, axes: inv_axes, scale: inv_scale }
    }

    /// `self` applied after `o`.
    pub fn after(&self, o: &Pose3) -> Pose3 {
        Pose3 {
            origin: self.apply(o.origin),
            axes: [self.apply_dir(o.axes[0]), self.apply_dir(o.axes[1]), self.apply_dir(o.axes[2])],
            scale: self.scale * o.scale,
        }
    }

    pub fn to_aff3(&self) -> Aff3 {
        let s = self.scale;
        Aff3 {
            m: [
                [s * self.axes[0][0], s * self.axes[1][0], s * self.axes[2][0]],
                [s * self.axes[0][1], s * self.axes[1][1], s * self.axes[2][1]],
                [s * self.axes[0][2], s * self.axes[1][2], s * self.axes[2][2]],
            ],
            t: self.origin,
        }
    }

    pub fn key(&self, h: &mut Hasher64) {
        h.f64(self.origin[0]).f64(self.origin[1]).f64(self.origin[2]);
        for ax in &self.axes {
            h.f64(ax[0]).f64(ax[1]).f64(ax[2]);
        }
        h.f64(self.scale);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pose3_axis_and_inverse_roundtrip() {
        for axis in 0..3 {
            let p = Pose3::from_axis([1.0, -2.0, 3.0], axis);
            // Right-handed: axes[0] x axes[1] == axes[2]
            assert!(norm3(sub3(cross3(p.axes[0], p.axes[1]), p.axes[2])) < 1e-15);
            assert!(norm3(sub3(p.axes[2], Pose3::ID.axes[axis])) < 1e-15);
        }

        let k = unit3([1.0, 2.0, -1.0]);
        let r = Aff3::rotation(k, 0.73, [0.0; 3]);
        let pose = Pose3 {
            origin: [3.5, -1.25, 4.0],
            axes: [r.apply_dir([1.0, 0.0, 0.0]), r.apply_dir([0.0, 1.0, 0.0]), r.apply_dir([0.0, 0.0, 1.0])],
            scale: 2.5,
        };
        let inv = pose.inverse();
        let pt = [1.2, -3.4, 5.6];
        let w = pose.apply(pt);
        assert!(norm3(sub3(pose.inv_apply(w), pt)) < 1e-14);
        assert!(norm3(sub3(inv.apply(w), pt)) < 1e-14);
        assert!(norm3(sub3(pose.to_aff3().apply(pt), w)) < 1e-14);

        let dir = unit3([0.3, -0.7, 0.2]);
        let wd = pose.apply_dir(dir);
        assert!((norm3(wd) - 1.0).abs() < 1e-14);
        assert!(norm3(sub3(pose.inv_apply_dir(wd), dir)) < 1e-14);
        assert!(norm3(sub3(inv.apply_dir(wd), dir)) < 1e-14);

        let p2 = Pose3::from_axis([-0.5, 2.0, 1.0], 0);
        let comp = pose.after(&p2);
        assert!(norm3(sub3(comp.apply(pt), pose.apply(p2.apply(pt)))) < 1e-13);
        let aff_comp = pose.to_aff3().after(&p2.to_aff3());
        assert!(norm3(sub3(comp.to_aff3().apply(pt), aff_comp.apply(pt))) < 1e-13);

        let mut h1 = Hasher64::new();
        let mut h2 = Hasher64::new();
        pose.key(&mut h1);
        pose.key(&mut h2);
        assert_eq!(h1.finish(), h2.finish());
    }

    #[test]
    fn aff3_inverse_dir_and_normal_transform() {
        // Non-uniform scaling + shear + rotation + reflection
        let rot = Aff3::rotation(unit3([0.0, 1.0, 1.0]), 0.4, [1.0, 2.0, 3.0]);
        let non_uniform = Aff3 { m: [[2.0, 0.5, 0.0], [0.0, 3.0, -0.2], [0.0, 0.0, -1.5]], t: [-4.0, 1.0, 2.5] };
        let a = rot.after(&non_uniform);
        let inv = a.inverse().expect("invertible affine map");
        let p = [0.7, -1.3, 2.1];
        assert!(norm3(sub3(inv.apply(a.apply(p)), p)) < 1e-13);
        assert!(norm3(sub3(a.apply(inv.apply(p)), p)) < 1e-13);

        // Tangents u, v transformed by apply_dir remain orthogonal to apply_normal(u x v)
        let u = [1.0, 0.2, -0.3];
        let v = [-0.4, 1.1, 0.5];
        let n = unit3(cross3(u, v));
        let tu = a.apply_dir(u);
        let tv = a.apply_dir(v);
        let tn = a.apply_normal(n);
        assert!((norm3(tn) - 1.0).abs() < 1e-14);
        assert!(dot3(tu, tn).abs() < 1e-14);
        assert!(dot3(tv, tn).abs() < 1e-14);
        // Orientation sign: reflected frame flips outward normal consistently with M^{-T} n
        let mirror = Aff3::mirror(0, 1.0);
        assert!(norm3(sub3(mirror.apply_normal([1.0, 0.0, 0.0]), [-1.0, 0.0, 0.0])) < 1e-14);

        let singular = Aff3 { m: [[1.0, 2.0, 3.0], [2.0, 4.0, 6.0], [0.0, 1.0, 0.0]], t: [0.0; 3] };
        assert!(singular.inverse().is_none());
    }
}
