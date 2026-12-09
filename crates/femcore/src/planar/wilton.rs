// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Exact analytical Wilton et al. (1984) 2D triangle potential integrals for `1 / R`,
//! where `R = sqrt(|p - r'|^2 + d^2)` with vertical offset `d >= 0` and arbitrary
//! observation point `p` (interior, edge/vertex, or exterior) and triangle orientation.

/// Evaluates both the scalar single-layer potential integral
/// `I_0(p, T, d) = int_T dA' / sqrt(|p - r'|^2 + d^2)` and the linear vector integral
/// `I_1(p, T, d) = int_T (r' - p) / sqrt(|p - r'|^2 + d^2) dA' = oint_{dT} u_hat sqrt(|r' - p|^2 + d^2) dl'`
/// over a 2D triangle `tri = [v0, v1, v2]` (either CCW or CW orientation) for any
/// observation point `p` (interior, boundary, or exterior) and vertical offset `d`
/// (using `|d| >= 0`).
pub fn triangle_potentials_at(p: [f64; 2], mut tri: [[f64; 2]; 3], d: f64) -> (f64, [f64; 2]) {
    let e01 = [tri[1][0] - tri[0][0], tri[1][1] - tri[0][1]];
    let e12 = [tri[2][0] - tri[1][0], tri[2][1] - tri[1][1]];
    let e20 = [tri[0][0] - tri[2][0], tri[0][1] - tri[2][1]];
    let lmax = e01[0]
        .hypot(e01[1])
        .max(e12[0].hypot(e12[1]))
        .max(e20[0].hypot(e20[1]));
    let det = e01[0] * (-e20[1]) - e01[1] * (-e20[0]);
    if lmax == 0.0 || det.abs() <= 1.0e-30 * lmax * lmax {
        return (0.0, [0.0, 0.0]);
    }
    if det < 0.0 {
        tri.swap(1, 2);
    }

    let d_abs = d.abs();
    let mut i0 = 0.0_f64;
    let mut i1 = [0.0_f64; 2];

    for i in 0..3 {
        let a = [tri[i][0] - p[0], tri[i][1] - p[1]];
        let b = [tri[(i + 1) % 3][0] - p[0], tri[(i + 1) % 3][1] - p[1]];
        let e = [b[0] - a[0], b[1] - a[1]];
        let len = e[0].hypot(e[1]);
        if len <= 1.0e-30 * lmax {
            continue;
        }
        let t = [e[0] / len, e[1] / len];
        // Outward unit normal for a CCW triangle: u = (t_y, -t_x).
        let u = [t[1], -t[0]];
        // Signed outward perpendicular distance: h = a . u > 0 when p is on the interior side.
        let h_signed = a[0] * t[1] - a[1] * t[0];
        let h_abs = h_signed.abs();
        let s0 = a[0] * t[0] + a[1] * t[1];
        let s1 = b[0] * t[0] + b[1] * t[1];

        let hd = h_abs.hypot(d_abs);
        let r0 = hd.hypot(s0);
        let r1 = hd.hypot(s1);

        // Cancellation-free evaluation of asinh(s1 / hd) - asinh(s0 / hd) when hd > 0.
        let delta_asinh = if hd > 1.0e-30 * len {
            if s0 >= 0.0 && s1 >= 0.0 {
                let u0 = s0 + r0;
                if u0 > 0.0 {
                    (len * (1.0 + (s1 + s0) / (r1 + r0)) / u0).ln_1p()
                } else {
                    (s1 / hd).asinh() - (s0 / hd).asinh()
                }
            } else if s0 <= 0.0 && s1 <= 0.0 {
                let as0 = -s0;
                let as1 = -s1;
                let u1 = as1 + r1;
                if u1 > 0.0 {
                    (len * (1.0 + (as0 + as1) / (r0 + r1)) / u1).ln_1p()
                } else {
                    (s1 / hd).asinh() - (s0 / hd).asinh()
                }
            } else {
                (s1 / hd).asinh() - (s0 / hd).asinh()
            }
        } else {
            0.0
        };

        // Scalar I_0 edge term (vanishes smoothly as h_abs -> 0).
        if h_abs > 1.0e-30 * len {
            let term_asinh = h_signed * delta_asinh;
            let term_atan = if d_abs > 1.0e-30 * len {
                let h2 = h_abs * h_abs;
                let rho0_sq = h2 + s0 * s0;
                let rho1_sq = h2 + s1 * s1;
                // Exact identity: atan(d*s/(h*r)) - atan(s/h) = -atan2(h*s*(h^2+s^2), (h^2*r + d*s^2)*(r + d)),
                // avoiding catastrophic cancellation when d >> diam(T).
                let a0 = -(h_abs * s0 * rho0_sq).atan2((h2 * r0 + d_abs * s0 * s0) * (r0 + d_abs));
                let a1 = -(h_abs * s1 * rho1_sq).atan2((h2 * r1 + d_abs * s1 * s1) * (r1 + d_abs));
                h_signed.signum() * d_abs * (a1 - a0)
            } else {
                0.0
            };
            i0 += term_asinh + term_atan;
        }

        // Vector I_1 edge term: u_hat * int_{s0}^{s1} (sqrt(hd^2 + s^2) - d_abs) ds.
        // Subtracting the constant d_abs around the closed boundary (oint u_hat d_abs dl = 0)
        // prevents catastrophic O(d * eps_mach) precision loss when d_abs >> diam(T).
        let line_int = if d_abs > 0.0 && s0.abs().max(s1.abs()) <= 0.05 * hd {
            // Cancellation-free evaluation for d_abs dominating |s|:
            // int (R(s) - |d|) ds = 0.5*(s1*q1 - s0*q0) + 0.5*h^2/(hd+|d|)*len + 0.5*hd^2*(f_ho(x1)-f_ho(x0))
            // where q_k = (h^2 + s_k^2)/(r_k + |d|) and f_ho(x) = asinh(x) - x.
            let h2 = h_abs * h_abs;
            let d1 = r1 + d_abs;
            let d0 = r0 + d_abs;
            let q1 = (h2 + s1 * s1) / d1;
            let q0 = (h2 + s0 * s0) / d0;
            let sq_term = if s0 >= 0.0 && s1 >= 0.0 || (s0 <= 0.0 && s1 <= 0.0) {
                let dq = len * (s1 + s0) * (d0 - (h2 + s0 * s0) / (r1 + r0)) / (d1 * d0);
                len * q1 + s0 * dq
            } else {
                s1 * q1 - s0 * q0
            };
            let h_term = (h2 / (hd + d_abs)) * len;
            // Taylor series for (asinh(x1) - x1) - (asinh(x0) - x0) = dx * sum_{m=1}^6 c_m * sum_{j=0}^{2m} x1^{2m-j} x0^j
            const COEFFS: [f64; 6] = [
                -1.0 / 6.0,
                3.0 / 40.0,
                -5.0 / 112.0,
                35.0 / 1152.0,
                -63.0 / 2816.0,
                231.0 / 13312.0,
            ];
            let x0 = s0 / hd;
            let x1 = s1 / hd;
            let dx = len / hd;
            let mut ho_sum = 0.0_f64;
            let p0 = x0 * x0;
            let p1 = x1 * x1;
            let x01 = x0 * x1;
            // For degree 2m (m = 1..=6), S_m = sum_{j=0}^{2m} x1^{2m-j} x0^j satisfies:
            // S_1 = x1^2 + x1*x0 + x0^2, S_m = x1^{2m} + x1^{2m-1}*x0 + x0^2 * S_{m-1}.
            let mut s_prev = p1 + x01 + p0;
            ho_sum += COEFFS[0] * s_prev;
            let mut x1_pow = p1;
            for &c_m in &COEFFS[1..] {
                let x1_next = x1_pow * p1;
                let s_curr = x1_next + x1_pow * x01 + p0 * s_prev;
                ho_sum += c_m * s_curr;
                s_prev = s_curr;
                x1_pow = x1_next;
            }
            let ho_diff = dx * ho_sum;
            0.5 * (sq_term + h_term + hd * hd * ho_diff)
        } else {
            let sr_diff = if s0 >= 0.0 && s1 >= 0.0 {
                let denom = r1 + r0;
                if denom > 0.0 {
                    len * (r1 + s0 * (s1 + s0) / denom)
                } else {
                    0.0
                }
            } else if s0 <= 0.0 && s1 <= 0.0 {
                let denom = r0 + r1;
                if denom > 0.0 {
                    len * (r0 + (-s1) * ((-s0) + (-s1)) / denom)
                } else {
                    0.0
                }
            } else {
                s1 * r1 - s0 * r0
            };
            0.5 * (sr_diff + hd * hd * delta_asinh) - d_abs * len
        };
        i1[0] += u[0] * line_int;
        i1[1] += u[1] * line_int;
    }

    (i0, i1)
}

/// Exact analytical scalar surface integral
/// `I_0(p, T, d) = int_T dA' / sqrt(|p - r'|^2 + d^2)` over 2D triangle `tri = [v0, v1, v2]`
/// for any observation point `p` (interior, boundary, or exterior) and offset `d` (using `|d| >= 0`).
#[inline]
pub fn triangle_layer_potential_at(p: [f64; 2], tri: [[f64; 2]; 3], d: f64) -> f64 {
    triangle_potentials_at(p, tri, d).0
}

/// Exact analytical linear vector surface integral
/// `I_1(p, T, d) = int_T (r' - p) / sqrt(|p - r'|^2 + d^2) dA'` over 2D triangle `tri = [v0, v1, v2]`
/// for any observation point `p` (interior, boundary, or exterior) and offset `d` (using `|d| >= 0`).
#[inline]
pub fn triangle_linear_potential_at(p: [f64; 2], tri: [[f64; 2]; 3], d: f64) -> [f64; 2] {
    triangle_potentials_at(p, tri, d).1
}

/// Evaluates the RWG basis potential integral
/// `int_T (r' - opp_vertex) / sqrt(|p - r'|^2 + d^2) dA' = I_1(p, T, d) + (p - opp_vertex) I_0(p, T, d)`
/// over 2D triangle `tri` for arbitrary `p`, `opp_vertex`, and `d`.
#[inline]
pub fn triangle_rwg_potential_at(
    p: [f64; 2],
    tri: [[f64; 2]; 3],
    opp_vertex: [f64; 2],
    d: f64,
) -> [f64; 2] {
    let (i0, i1) = triangle_potentials_at(p, tri, d);
    [
        i1[0] + (p[0] - opp_vertex[0]) * i0,
        i1[1] + (p[1] - opp_vertex[1]) * i0,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 16-point Gauss-Legendre nodes and weights on `[-1, 1]`.
    const GL16_X: [f64; 16] = [
        -0.989_400_934_991_649_9,
        -0.944_575_023_073_232_6,
        -0.865_631_202_387_831_8,
        -0.755_404_408_355_003,
        -0.617_876_244_402_643_8,
        -0.458_016_777_657_227_4,
        -0.281_603_550_779_258_9,
        -0.095_012_509_837_637_44,
        0.095_012_509_837_637_44,
        0.281_603_550_779_258_9,
        0.458_016_777_657_227_4,
        0.617_876_244_402_643_8,
        0.755_404_408_355_003,
        0.865_631_202_387_831_8,
        0.944_575_023_073_232_6,
        0.989_400_934_991_649_9,
    ];
    const GL16_W: [f64; 16] = [
        0.027_152_459_411_754_095,
        0.062_253_523_938_647_89,
        0.095_158_511_682_492_78,
        0.124_628_971_255_533_87,
        0.149_595_988_816_576_73,
        0.169_156_519_395_002_54,
        0.182_603_415_044_923_59,
        0.189_450_610_455_068_5,
        0.189_450_610_455_068_5,
        0.182_603_415_044_923_59,
        0.169_156_519_395_002_54,
        0.149_595_988_816_576_73,
        0.124_628_971_255_533_87,
        0.095_158_511_682_492_78,
        0.062_253_523_938_647_89,
        0.027_152_459_411_754_095,
    ];

    /// High-order 2D composite Duffy/Gauss-Legendre numerical quadrature of
    /// `(I_0, I_1)` over triangle `tri` around observation point `p`:
    /// splits `tri` into 3 signed subtriangles `[p, v_i, v_{i+1}]` and maps `(u, v) in [0, 1]^2`
    /// with `r'(u, v) = p + u * ((1 - v) * a + v * b)` where the Duffy Jacobian `2 * area_sub * u`
    /// cancels the `1 / |r' - p|` singularity at `u = 0`.
    fn duffy_quad_i0_i1(
        p: [f64; 2],
        tri: [[f64; 2]; 3],
        d: f64,
        n_panels_u: usize,
        n_panels_v: usize,
    ) -> (f64, [f64; 2]) {
        let mut tri_ccw = tri;
        let det_tri = (tri[1][0] - tri[0][0]) * (tri[2][1] - tri[0][1])
            - (tri[1][1] - tri[0][1]) * (tri[2][0] - tri[0][0]);
        if det_tri < 0.0 {
            tri_ccw.swap(1, 2);
        }
        let mut i0 = 0.0_f64;
        let mut i1 = [0.0_f64; 2];

        for k in 0..3 {
            let a = [tri_ccw[k][0] - p[0], tri_ccw[k][1] - p[1]];
            let b = [
                tri_ccw[(k + 1) % 3][0] - p[0],
                tri_ccw[(k + 1) % 3][1] - p[1],
            ];
            let signed_det = a[0] * b[1] - a[1] * b[0];
            if signed_det.abs() <= 1.0e-30 {
                continue;
            }
            // Build geometric panel breaks along u in [0, 1] and v in [0, 1].
            let mut v_breaks = vec![0.0_f64];
            let ab = [b[0] - a[0], b[1] - a[1]];
            let ab2 = ab[0] * ab[0] + ab[1] * ab[1];
            let v_proj = if ab2 > 0.0 {
                -(a[0] * ab[0] + a[1] * ab[1]) / ab2
            } else {
                -1.0
            };
            for iv in 1..n_panels_v {
                v_breaks.push(iv as f64 / n_panels_v as f64);
            }
            if v_proj > 1.0e-12 && v_proj < 1.0 - 1.0e-12 {
                v_breaks.push(v_proj);
            }
            if (-0.2..=1.2).contains(&v_proj) {
                let mut step = 0.25_f64;
                for _ in 0..16 {
                    let vl = v_proj - step;
                    let vr = v_proj + step;
                    if vl > 1.0e-12 && vl < 1.0 - 1.0e-12 {
                        v_breaks.push(vl);
                    }
                    if vr > 1.0e-12 && vr < 1.0 - 1.0e-12 {
                        v_breaks.push(vr);
                    }
                    step *= 0.25;
                }
            }
            v_breaks.push(1.0);
            v_breaks.sort_by(|x, y| x.total_cmp(y));
            v_breaks.dedup_by(|a, b| (*a - *b).abs() <= 1.0e-14);

            let mut u_breaks = Vec::with_capacity(n_panels_u + 1);
            for iu in 0..=n_panels_u {
                // Graded u mesh clusters near u = 0 to resolve small d > 0 boundary layers too.
                let t = iu as f64 / n_panels_u as f64;
                u_breaks.push(t * t);
            }

            for vw in v_breaks.windows(2) {
                let (va, vb) = (vw[0], vw[1]);
                let dv = 0.5 * (vb - va);
                if dv <= 0.0 {
                    continue;
                }
                let vm = 0.5 * (va + vb);
                for (&xv, &wv) in GL16_X.iter().zip(&GL16_W) {
                    let v = vm + dv * xv;
                    let w_v = dv * wv;
                    let dir = [(1.0 - v) * a[0] + v * b[0], (1.0 - v) * a[1] + v * b[1]];
                    let dir_norm2 = dir[0] * dir[0] + dir[1] * dir[1];
                    for uw in u_breaks.windows(2) {
                        let (ua, ub) = (uw[0], uw[1]);
                        let du = 0.5 * (ub - ua);
                        if du <= 0.0 {
                            continue;
                        }
                        let um = 0.5 * (ua + ub);
                        for (&xu, &wu) in GL16_X.iter().zip(&GL16_W) {
                            let u = um + du * xu;
                            let w_uv = du * wu * w_v;
                            let r = (u * u * dir_norm2 + d * d).sqrt();
                            let jac_u_over_r = signed_det * u / r;
                            i0 += w_uv * jac_u_over_r;
                            i1[0] += w_uv * jac_u_over_r * u * dir[0];
                            i1[1] += w_uv * jac_u_over_r * u * dir[1];
                        }
                    }
                }
            }
        }

        (i0, i1)
    }

    #[test]
    fn wilton_i0_i1_and_rwg_match_duffy_quadrature_across_cases() {
        let tri_ccw = [[0.1, -0.2], [1.3, 0.15], [0.45, 1.1]];
        let tri_cw = [tri_ccw[0], tri_ccw[2], tri_ccw[1]];
        let opp_vertex = tri_ccw[2];

        let points = [
            ("interior", [0.55, 0.25]),
            ("near_edge", [0.7, -0.05 + 1.0e-7]),
            ("on_edge_mid", [0.7, -0.025]),
            ("on_vertex", [0.1, -0.2]),
            ("exterior_close", [0.0, 0.4]),
            ("exterior_far", [3.2, -1.8]),
        ];
        let ds = [0.0, 0.02, 0.35, 4.5];

        for &d in &ds {
            for (tag, p) in &points {
                let (i0_ccw, i1_ccw) = triangle_potentials_at(*p, tri_ccw, d);
                let (i0_cw, i1_cw) = triangle_potentials_at(*p, tri_cw, d);
                assert!(
                    (i0_ccw - i0_cw).abs() < 1.0e-14,
                    "orientation mismatch I_0 ({tag}, d={d}): {i0_ccw} vs {i0_cw}"
                );
                assert!(
                    (i1_ccw[0] - i1_cw[0]).abs() < 1.0e-14
                        && (i1_ccw[1] - i1_cw[1]).abs() < 1.0e-14,
                    "orientation mismatch I_1 ({tag}, d={d}): {i1_ccw:?} vs {i1_cw:?}"
                );

                let (q0, q1) = duffy_quad_i0_i1(*p, tri_ccw, d, 8, 8);
                let scale0 = q0.abs().max(1.0);
                assert!(
                    (i0_ccw - q0).abs() < 1.0e-12 * scale0,
                    "I_0 mismatch ({tag}, d={d}): got {i0_ccw:.16e}, quad {q0:.16e}, err {:.3e}",
                    (i0_ccw - q0).abs()
                );
                let scale1 = q1[0].hypot(q1[1]).max(1.0);
                let err1 = (i1_ccw[0] - q1[0]).hypot(i1_ccw[1] - q1[1]);
                assert!(
                    err1 < 1.0e-12 * scale1,
                    "I_1 mismatch ({tag}, d={d}): got {i1_ccw:?}, quad {q1:?}, err {err1:.3e}"
                );

                let rwg = triangle_rwg_potential_at(*p, tri_ccw, opp_vertex, d);
                let rwg_quad = [
                    q1[0] + (p[0] - opp_vertex[0]) * q0,
                    q1[1] + (p[1] - opp_vertex[1]) * q0,
                ];
                let rwg_err = (rwg[0] - rwg_quad[0]).hypot(rwg[1] - rwg_quad[1]);
                assert!(
                    rwg_err < 1.0e-12 * rwg_quad[0].hypot(rwg_quad[1]).max(1.0),
                    "RWG mismatch ({tag}, d={d}): err {rwg_err:.3e}"
                );
            }
        }
    }

    #[test]
    fn wilton_i0_far_vertical_offset_avoids_atan_cancellation() {
        let tri = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        let area = 0.5_f64;
        let d = 1.0e9_f64;
        let p = [0.25, 0.25];
        let (i0, i1) = triangle_potentials_at(p, tri, d);
        let expected_i0 = area / d;
        assert!(
            (i0 - expected_i0).abs() < 1.0e-12 * expected_i0,
            "large-d I_0 cancellation: got {i0:.16e}, expected {expected_i0:.16e}"
        );
        // Centroid of tri is (1/3, 1/3), so r'_c - p = (1/12, 1/12).
        let expected_i1 = [area * (1.0 / 12.0) / d, area * (1.0 / 12.0) / d];
        assert!(
            (i1[0] - expected_i1[0]).hypot(i1[1] - expected_i1[1]) < 1.0e-12 * expected_i0,
            "large-d I_1 mismatch: got {i1:?}, expected {expected_i1:?}"
        );
    }
}
