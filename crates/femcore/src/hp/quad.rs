// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order quadrature rules for `femcore::hp` on all five reference cell shapes
//! (`Tri`, `Quad`, `Tet`, `Prism`, `Hex`).
//!
//! Tensor cells (`Quad`, `Hex`) use tensor-product Gauss–Legendre rules on `[-1, 1]^d`.
//! Simplices (`Tri`, `Tet`) use collapsed Duffy/Stroud conical products combining
//! Gauss–Jacobi `(\alpha, 0)` rules (absorbing the `(1 - u)^\alpha` Duffy Jacobian factor)
//! with Gauss–Legendre rules, computed via the Golub–Welsch symmetric tridiagonal QL
//! algorithm. `Prism` is the product of the `Tri` rule and 1D Gauss–Legendre on `[-1, 1]`.

use crate::hp::HpQuadRule;
use crate::mesh::cells::CellType;

/// Computes `n` (`>= 1`) 1D Gauss–Legendre nodes and weights on `[-1, 1]`.
///
/// Nodes are sorted ascending in `(-1, 1)` and weights sum to `2.0`, integrating all
/// polynomials of degree `<= 2*n - 1` to near machine precision (`< 1e-14`).
pub fn gauss_legendre_1d(n: usize) -> Vec<(f64, f64)> {
    let n = n.max(1);
    let mut out = vec![(0.0, 0.0); n];
    let m = n.div_ceil(2);
    for i in 0..m {
        // Initial guess for the i-th root from the left (negative side for i < n/2).
        let mut x = -(std::f64::consts::PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
        for _ in 0..100 {
            let (mut p0, mut p1) = (1.0, x);
            for k in 2..=n {
                let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            let dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
            let dx = p1 / dp;
            x -= dx;
            if dx.abs() <= 1e-15 * (1.0 + x.abs()) {
                break;
            }
        }
        // Re-evaluate derivative at converged root for accurate weight.
        let (mut p0, mut p1) = (1.0, x);
        for k in 2..=n {
            let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
            p0 = p1;
            p1 = p2;
        }
        let dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
        let w = 2.0 / ((1.0 - x * x) * dp * dp);
        let j = n - 1 - i;
        if i == j {
            out[i] = (0.0, w);
        } else {
            out[i] = (x, w);
            out[j] = (-x, w);
        }
    }
    out
}

/// Computes `n` (`>= 1`) 1D Gauss–Legendre nodes and weights mapped to `[0, 1]`.
///
/// Weights sum to `1.0` and integrate polynomials of degree `<= 2*n - 1` exactly.
pub fn gauss_legendre_01(n: usize) -> Vec<(f64, f64)> {
    gauss_legendre_1d(n)
        .into_iter()
        .map(|(x, w)| (0.5 * (x + 1.0), 0.5 * w))
        .collect()
}

/// Computes `n` (`>= 1`) 1D Gauss–Jacobi nodes and weights on `[-1, 1]` for weight
/// `w(x) = (1 - x)^\alpha` (`\beta = 0`, `\alpha > -1`).
///
/// Uses the Golub–Welsch formulation with an implicit-shift symmetric tridiagonal QL
/// eigensolver accumulating only the first row of eigenvectors (`O(n^2)` time, `O(n)` memory).
/// Weights sum to `2^{\alpha + 1} / (\alpha + 1)` and integrate
/// `\int_{-1}^{1} f(x) (1 - x)^\alpha dx` exactly for all polynomials `f` of degree `<= 2*n - 1`.
pub fn gauss_jacobi_alpha0_1d(n: usize, alpha: f64) -> Vec<(f64, f64)> {
    assert!(
        alpha > -1.0 && alpha.is_finite(),
        "Jacobi parameter alpha={alpha} must be finite and > -1"
    );
    let n = n.max(1);
    let mu0 = 2.0_f64.powf(alpha + 1.0) / (alpha + 1.0);
    if n == 1 {
        return vec![(-alpha / (alpha + 2.0), mu0)];
    }

    // Build symmetric tridiagonal Jacobi matrix for monic Jacobi polynomials with beta = 0.
    let mut d = vec![0.0; n];
    let mut e = vec![0.0; n]; // e[i] = off-diagonal (i, i+1), e[n-1] = 0
    d[0] = -alpha / (alpha + 2.0);
    for k in 1..n {
        let kf = k as f64;
        let t = 2.0 * kf + alpha;
        d[k] = -(alpha * alpha) / (t * (t + 2.0));
        let bk = 4.0 * kf * kf * (kf + alpha) * (kf + alpha) / ((t - 1.0) * t * t * (t + 1.0));
        e[k - 1] = bk.sqrt();
    }

    // First row of the orthogonal eigenvector matrix, initialized to e_0^T.
    let mut z = vec![0.0; n];
    z[0] = 1.0;

    // Implicit-shift symmetric tridiagonal QL algorithm (`tqli`, 0-indexed).
    for l in 0..n {
        let mut iter = 0usize;
        loop {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() + dd == dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            iter += 1;
            assert!(
                iter <= 100,
                "Golub-Welsch tridiagonal QL failed to converge for n={n}, alpha={alpha}"
            );
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[m] - d[l] + e[l] / (g + r.copysign(g));
            let mut s = 1.0;
            let mut c = 1.0;
            let mut p = 0.0;
            let mut deflated = false;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                r = f.hypot(g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    deflated = true;
                    break;
                }
                s = f / r;
                c = g / r;
                g = d[i + 1] - p;
                r = (d[i] - g) * s + 2.0 * c * b;
                p = s * r;
                d[i + 1] = g + p;
                g = c * r - b;
                let fz = z[i + 1];
                z[i + 1] = s * z[i] + c * fz;
                z[i] = c * z[i] - s * fz;
            }
            if !deflated {
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        }
    }

    let mut out: Vec<(f64, f64)> = (0..n).map(|i| (d[i], mu0 * z[i] * z[i])).collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Collapsed Gauss–Jacobi `(1, 0)` × Gauss–Legendre rule on the reference triangle
/// `{(xi, eta) : xi >= 0, eta >= 0, xi + eta <= 1}` (weights sum to `0.5`).
fn tri_collapsed_rule(degree: usize) -> (Vec<[f64; 2]>, Vec<f64>) {
    let n = (degree + 1).div_ceil(2).max(1);
    let gx = gauss_jacobi_alpha0_1d(n, 1.0); // weight (1 - x) on [-1, 1]
    let gy = gauss_legendre_1d(n); // weight 1 on [-1, 1]
    let mut pts = Vec::with_capacity(n * n);
    let mut w = Vec::with_capacity(n * n);
    for &(x, wx) in &gx {
        let u = 0.5 * (x + 1.0);
        let one_minus_u = 1.0 - u;
        for &(y, wy) in &gy {
            let v = 0.5 * (y + 1.0);
            pts.push([u, one_minus_u * v]);
            // (1 - u) du dv = (1/8) (1 - x) dx dy
            w.push(0.125 * wx * wy);
        }
    }
    (pts, w)
}

/// Builds a quadrature rule on reference `cell_type` integrating all polynomials of total
/// (`Tri`, `Tet`), coordinate (`Quad`, `Hex`), or mixed (`Prism`) degree `<= degree` exactly.
///
/// Reference-cell measures equal `sum(rule.w)`:
/// - `Tri`: `0.5`
/// - `Quad`: `4.0`
/// - `Tet`: `1.0 / 6.0`
/// - `Prism`: `1.0`
/// - `Hex`: `8.0`
pub fn hp_quad_rule(cell_type: CellType, degree: usize) -> HpQuadRule {
    let n = (degree + 1).div_ceil(2).max(1);
    match cell_type {
        CellType::Tri => {
            let (p2, w) = tri_collapsed_rule(degree);
            let pts = p2.into_iter().map(|p| [p[0], p[1], 0.0]).collect();
            HpQuadRule { cell_type, pts, w }
        }
        CellType::Quad => {
            let g = gauss_legendre_1d(n);
            let mut pts = Vec::with_capacity(n * n);
            let mut w = Vec::with_capacity(n * n);
            for &(eta, wy) in &g {
                for &(xi, wx) in &g {
                    pts.push([xi, eta, 0.0]);
                    w.push(wx * wy);
                }
            }
            HpQuadRule { cell_type, pts, w }
        }
        CellType::Tet => {
            let gx = gauss_jacobi_alpha0_1d(n, 2.0); // weight (1 - x)^2 on [-1, 1]
            let gy = gauss_jacobi_alpha0_1d(n, 1.0); // weight (1 - y) on [-1, 1]
            let gz = gauss_legendre_1d(n); // weight 1 on [-1, 1]
            let mut pts = Vec::with_capacity(n * n * n);
            let mut w = Vec::with_capacity(n * n * n);
            for &(x, wx) in &gx {
                let u = 0.5 * (x + 1.0);
                let omu = 1.0 - u;
                for &(y, wy) in &gy {
                    let v = 0.5 * (y + 1.0);
                    let omv = 1.0 - v;
                    for &(z, wz) in &gz {
                        let t = 0.5 * (z + 1.0);
                        pts.push([u, omu * v, omu * omv * t]);
                        // (1 - u)^2 (1 - v) du dv dt = (1/64) (1 - x)^2 (1 - y) dx dy dz
                        w.push((1.0 / 64.0) * wx * wy * wz);
                    }
                }
            }
            HpQuadRule { cell_type, pts, w }
        }
        CellType::Prism => {
            let (tri_pts, tri_w) = tri_collapsed_rule(degree);
            let gz = gauss_legendre_1d(n);
            let mut pts = Vec::with_capacity(tri_pts.len() * n);
            let mut w = Vec::with_capacity(tri_pts.len() * n);
            for &(zeta, wz) in &gz {
                for (tp, &wt) in tri_pts.iter().zip(&tri_w) {
                    pts.push([tp[0], tp[1], zeta]);
                    w.push(wt * wz);
                }
            }
            HpQuadRule { cell_type, pts, w }
        }
        CellType::Hex => {
            let g = gauss_legendre_1d(n);
            let mut pts = Vec::with_capacity(n * n * n);
            let mut w = Vec::with_capacity(n * n * n);
            for &(zeta, wz) in &g {
                for &(eta, wy) in &g {
                    for &(xi, wx) in &g {
                        pts.push([xi, eta, zeta]);
                        w.push(wx * wy * wz);
                    }
                }
            }
            HpQuadRule { cell_type, pts, w }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn beta_int_01(a: u32, b: u32) -> f64 {
        // Exact integral \int_0^1 x^a (1 - x)^b dx = a! b! / (a + b + 1)!
        let mut num = 1.0_f64;
        for k in 1..=a {
            num *= k as f64;
        }
        for k in 1..=b {
            num *= k as f64;
        }
        let mut den = 1.0_f64;
        for k in 1..=(a + b + 1) {
            den *= k as f64;
        }
        num / den
    }

    fn simplex_monomial_exact_2d(a: u32, b: u32) -> f64 {
        // \iint_T x^a y^b dx dy = a! b! / (a + b + 2)!
        let mut val = 1.0_f64;
        for k in 1..=a {
            val *= k as f64;
        }
        for k in 1..=b {
            val *= k as f64;
        }
        for k in 1..=(a + b + 2) {
            val /= k as f64;
        }
        val
    }

    fn simplex_monomial_exact_3d(a: u32, b: u32, c: u32) -> f64 {
        // \iiint_K x^a y^b z^c dx dy dz = a! b! c! / (a + b + c + 3)!
        let mut val = 1.0_f64;
        for k in 1..=a {
            val *= k as f64;
        }
        for k in 1..=b {
            val *= k as f64;
        }
        for k in 1..=c {
            val *= k as f64;
        }
        for k in 1..=(a + b + c + 3) {
            val /= k as f64;
        }
        val
    }

    fn interval_monomial_exact(a: u32) -> f64 {
        if a % 2 == 1 {
            0.0
        } else {
            2.0 / (a as f64 + 1.0)
        }
    }

    #[test]
    fn gauss_legendre_1d_exact_up_to_n28() {
        for n in 1..=28 {
            let gl = gauss_legendre_1d(n);
            assert_eq!(gl.len(), n);
            let wsum: f64 = gl.iter().map(|&(_, w)| w).sum();
            assert!((wsum - 2.0).abs() < 1e-14, "n={n} wsum={wsum}");
            // Verify strict ascending symmetry and positivity.
            for i in 0..n {
                assert!(gl[i].0 > -1.0 && gl[i].0 < 1.0);
                assert!(gl[i].1 > 0.0);
                if i > 0 {
                    assert!(gl[i].0 > gl[i - 1].0);
                }
                let j = n - 1 - i;
                assert!((gl[i].0 + gl[j].0).abs() < 1e-15);
                assert!((gl[i].1 - gl[j].1).abs() < 1e-15);
            }
            let max_deg = (2 * n - 1).min(30);
            for d in 0..=max_deg {
                let got: f64 = gl.iter().map(|&(x, w)| w * x.powi(d as i32)).sum();
                let exp = interval_monomial_exact(d as u32);
                assert!(
                    (got - exp).abs() < 1e-14,
                    "n={n}, deg={d}: got={got}, exp={exp}, err={}",
                    (got - exp).abs()
                );
            }
        }
    }

    #[test]
    fn gauss_jacobi_alpha0_exact_through_degree_24() {
        for alpha in [0u32, 1, 2, 4] {
            let n = 13usize; // exact through degree 25
            let gj = gauss_jacobi_alpha0_1d(n, alpha as f64);
            assert_eq!(gj.len(), n);
            for i in 0..n {
                assert!(gj[i].0 > -1.0 && gj[i].0 < 1.0);
                assert!(gj[i].1 > 0.0);
                if i > 0 {
                    assert!(gj[i].0 > gj[i - 1].0);
                }
            }
            // Test shifted monomials u^d with u = (1 + x)/2:
            // \int_{-1}^1 ((1+x)/2)^d (1 - x)^\alpha dx = 2^{\alpha+1} \int_0^1 u^d (1-u)^\alpha du
            let scale = 2.0_f64.powi(alpha as i32 + 1);
            for d in 0..=24u32 {
                let got: f64 = gj
                    .iter()
                    .map(|&(x, w)| w * (0.5 * (x + 1.0)).powi(d as i32))
                    .sum();
                let exp = scale * beta_int_01(d, alpha);
                assert!(
                    (got - exp).abs() < 1e-13 * (1.0 + exp.abs()),
                    "alpha={alpha}, d={d}: got={got}, exp={exp}, err={}",
                    (got - exp).abs()
                );
            }
            // Also verify direct matches to Gauss-Legendre when alpha = 0.
            if alpha == 0 {
                let gl = gauss_legendre_1d(n);
                for (a, b) in gj.iter().zip(&gl) {
                    assert!((a.0 - b.0).abs() < 1e-14);
                    assert!((a.1 - b.1).abs() < 1e-14);
                }
            }
        }
    }

    #[test]
    fn hp_quad_rule_exact_monomials_degree_18_all_five_shapes() {
        let deg = 18usize;
        let expected_vol = [
            (CellType::Tri, 0.5),
            (CellType::Quad, 4.0),
            (CellType::Tet, 1.0 / 6.0),
            (CellType::Prism, 1.0),
            (CellType::Hex, 8.0),
        ];
        for (ct, vol) in expected_vol {
            let q = hp_quad_rule(ct, deg);
            let wsum: f64 = q.w.iter().sum();
            assert!(
                (wsum - vol).abs() < 1e-14 * vol.max(1.0),
                "{ct:?}: vol={wsum}, expected={vol}"
            );
            assert!(q.w.iter().all(|&wi| wi > 0.0));
        }

        // Tri: all x^a y^b with a + b <= 18
        let q_tri = hp_quad_rule(CellType::Tri, deg);
        for a in 0..=deg as u32 {
            for b in 0..=(deg as u32 - a) {
                let got: f64 = q_tri
                    .pts
                    .iter()
                    .zip(&q_tri.w)
                    .map(|(p, &w)| w * p[0].powi(a as i32) * p[1].powi(b as i32))
                    .sum();
                let exp = simplex_monomial_exact_2d(a, b);
                assert!(
                    (got - exp).abs() < 1e-14,
                    "Tri ({a},{b}): err={}",
                    (got - exp).abs()
                );
            }
        }

        // Quad: all x^a y^b with a <= 18, b <= 18 (even-degree sample + corners)
        let q_quad = hp_quad_rule(CellType::Quad, deg);
        for a in 0..=deg as u32 {
            for b in [0u32, 1, 2, 7, 12, 17, 18] {
                let got: f64 = q_quad
                    .pts
                    .iter()
                    .zip(&q_quad.w)
                    .map(|(p, &w)| w * p[0].powi(a as i32) * p[1].powi(b as i32))
                    .sum();
                let exp = interval_monomial_exact(a) * interval_monomial_exact(b);
                assert!(
                    (got - exp).abs() < 1e-13,
                    "Quad ({a},{b}): err={}",
                    (got - exp).abs()
                );
            }
        }

        // Tet: all x^a y^b z^c with a + b + c <= 18
        let q_tet = hp_quad_rule(CellType::Tet, deg);
        for a in 0..=deg as u32 {
            for b in 0..=(deg as u32 - a) {
                for c in 0..=(deg as u32 - a - b) {
                    let got: f64 = q_tet
                        .pts
                        .iter()
                        .zip(&q_tet.w)
                        .map(|(p, &w)| {
                            w * p[0].powi(a as i32) * p[1].powi(b as i32) * p[2].powi(c as i32)
                        })
                        .sum();
                    let exp = simplex_monomial_exact_3d(a, b, c);
                    assert!(
                        (got - exp).abs() < 1e-14,
                        "Tet ({a},{b},{c}): err={}",
                        (got - exp).abs()
                    );
                }
            }
        }

        // Prism: all x^a y^b z^c with a + b <= 18 and c <= 18
        let q_prism = hp_quad_rule(CellType::Prism, deg);
        for a in (0..=deg as u32).step_by(2) {
            for b in (0..=(deg as u32 - a)).step_by(2) {
                for c in [0u32, 1, 4, 9, 14, 17, 18] {
                    let got: f64 = q_prism
                        .pts
                        .iter()
                        .zip(&q_prism.w)
                        .map(|(p, &w)| {
                            w * p[0].powi(a as i32) * p[1].powi(b as i32) * p[2].powi(c as i32)
                        })
                        .sum();
                    let exp = simplex_monomial_exact_2d(a, b) * interval_monomial_exact(c);
                    assert!(
                        (got - exp).abs() < 1e-14,
                        "Prism ({a},{b},{c}): err={}",
                        (got - exp).abs()
                    );
                }
            }
        }

        // Hex: representative x^a y^b z^c with max(a, b, c) <= 18
        let q_hex = hp_quad_rule(CellType::Hex, deg);
        for a in [0u32, 1, 6, 13, 18] {
            for b in [0u32, 3, 10, 17, 18] {
                for c in [0u32, 2, 11, 16, 18] {
                    let got: f64 = q_hex
                        .pts
                        .iter()
                        .zip(&q_hex.w)
                        .map(|(p, &w)| {
                            w * p[0].powi(a as i32) * p[1].powi(b as i32) * p[2].powi(c as i32)
                        })
                        .sum();
                    let exp = interval_monomial_exact(a)
                        * interval_monomial_exact(b)
                        * interval_monomial_exact(c);
                    assert!(
                        (got - exp).abs() < 1e-13,
                        "Hex ({a},{b},{c}): err={}",
                        (got - exp).abs()
                    );
                }
            }
        }
    }
}
