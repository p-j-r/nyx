// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Generalized $M$-layer planar dielectric stack (`LayeredStack`), static ($f = 0$) $M$-layer
//! Hankel/image Green's functions (`StaticGreenTable`), and dynamic ($\omega > 0$) $2 \times 2$
//! TE/TM spectral transmission-line impedances (`spectral_te_tm_impedances`).
//!
//! Time-harmonic sign convention is $\exp(+i\omega t)$, so passive dielectric loss corresponds to
//! $\tilde{\varepsilon}_r = \varepsilon_r (1 - i \tan\delta)$ and outgoing/decaying waves satisfy
//! $\operatorname{Im}(k_z) \le 0$.

use crate::linalg::scalar::{Scalar, C64};
use crate::par;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Vacuum electric permittivity $\varepsilon_0$ (F/m, CODATA 2018; matches `nyx-dfs` and `femcore::optical`).
pub const EPS0: f64 = 8.854_187_812_8e-12;
/// Speed of light in vacuum $c_0$ (m/s).
pub const C0: f64 = 299_792_458.0;
/// Vacuum magnetic permeability $\mu_0 = 1 / (\varepsilon_0 c_0^2)$ (H/m).
pub const MU0: f64 = 1.0 / (EPS0 * C0 * C0);
/// Vacuum wave impedance $\eta_0 = \mu_0 c_0 = \sqrt{\mu_0 / \varepsilon_0}$ ($\Omega$).
pub const ETA0: f64 = MU0 * C0;

/// Single homogeneous isotropic planar layer occupying $[z_0, z_1]$ along the vertical $z$-axis.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DielectricLayer {
    pub z0: f64,
    pub z1: f64,
    pub eps_r: f64,
    pub mu_r: f64,
    pub tan_delta: f64,
    #[serde(default)]
    pub sigma: f64,
    #[serde(default)]
    pub eps_tensor: Option<[[f64; 3]; 3]>,
    pub label: Option<i32>,
    pub name: String,
}

/// Returns `true` when symmetric 3x3 permittivity tensor `m` exhibits non-negligible anisotropy.
#[inline]
pub fn tensor_is_anisotropic(m: [[f64; 3]; 3]) -> bool {
    let diag_min = m[0][0].min(m[1][1]).min(m[2][2]);
    let diag_max = m[0][0].max(m[1][1]).max(m[2][2]);
    let scale = diag_max.abs().max(1.0);
    let off = m[0][1].abs().max(m[0][2].abs()).max(m[1][2].abs());
    (diag_max - diag_min).abs() > 1.0e-9 * scale || off > 1.0e-9 * scale
}

/// Exact 2x2 lateral Schur cofactor $\mathbf{A} = \varepsilon_{zz}\boldsymbol{\varepsilon}_\parallel - \mathbf{c}\mathbf{c}^T$
/// governing the quasi-static half-space potential across an anisotropic dielectric interface.
#[inline]
pub fn aniso_schur_2x2(m: [[f64; 3]; 3]) -> [[f64; 2]; 2] {
    let ezz = m[2][2];
    [
        [
            ezz * m[0][0] - m[0][2] * m[0][2],
            ezz * m[0][1] - m[0][2] * m[1][2],
        ],
        [
            ezz * m[1][0] - m[1][2] * m[0][2],
            ezz * m[1][1] - m[1][2] * m[1][2],
        ],
    ]
}

/// Equivalent isotropic relative permittivity $\varepsilon_{\mathrm{eq}} = (\det\mathbf{A})^{1/4}$
/// matching the azimuthal geometric mean of the Schur-cofactor interface singularity.
#[inline]
pub fn aniso_equiv_eps(m: [[f64; 3]; 3]) -> f64 {
    let a = aniso_schur_2x2(m);
    let det = (a[0][0] * a[1][1] - a[0][1] * a[1][0]).max(1.0e-30);
    det.powf(0.25)
}

impl DielectricLayer {
    /// Physical layer thickness $z_1 - z_0 \ge 0$ (m).
    #[inline]
    pub fn thickness_m(&self) -> f64 {
        (self.z1 - self.z0).max(0.0)
    }

    /// Complex relative permittivity $\tilde{\varepsilon}_r = \varepsilon_r (1 - i \tan\delta) - i \sigma / (\omega \varepsilon_0)$
    /// under the $\exp(+i\omega t)$ convention.
    #[inline]
    pub fn complex_eps_r(&self, freq_hz: f64) -> C64 {
        let e_sig = if self.sigma != 0.0 && freq_hz > 0.0 && freq_hz.is_finite() {
            self.sigma / (2.0 * std::f64::consts::PI * freq_hz * EPS0)
        } else {
            0.0
        };
        C64::new(self.eps_r, -(self.eps_r * self.tan_delta + e_sig))
    }
}

/// Arbitrary $M \ge 1$-layer planar dielectric and PEC boundary stack centered around a conductor
/// sheet plane $z = z_{\text{sheet}}$.
///
/// Layers in [`Self::layers`] are ordered ascending bottom-to-top in $z$.
/// When `bottom_pec` (`top_pec`) is `false`, the region below `layers[0].z0` (above
/// `layers.last().z1`) is a semi-infinite homogeneous half-space with permittivity `bot_eps_r`
/// and loss tangent `bot_tan_delta` (`top_eps_r` and `top_tan_delta`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LayeredStack {
    pub layers: Vec<DielectricLayer>,
    pub z_sheet: f64,
    pub bottom_pec: bool,
    pub top_pec: bool,
    pub bot_eps_r: f64,
    pub bot_tan_delta: f64,
    #[serde(default)]
    pub bot_sigma: f64,
    pub top_eps_r: f64,
    pub top_tan_delta: f64,
    #[serde(default)]
    pub top_sigma: f64,
    #[serde(default)]
    pub top_eps_tensor: Option<[[f64; 3]; 3]>,
    #[serde(default)]
    pub bot_eps_tensor: Option<[[f64; 3]; 3]>,
    pub box_bounds: Option<([f64; 2], [f64; 2])>,
}

/// Decomposed real electrostatic Green's function $G(\rho; z_{\text{obs}}, z_{\text{src}}) = G_{\text{sing}} + G_{\text{reg}}$.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StaticGreenParts {
    /// Dimensionless high-$k_\rho$ asymptotic inverse permittivity $C_\infty$ such that
    /// $G_{\text{sing}} = C_\infty / (4 \pi \varepsilon_0 \sqrt{\rho^2 + |z_{\text{obs}} - z_{\text{src}}|^2})$.
    pub c_inf: f64,
    pub g_sing: f64,
    pub g_reg: f64,
    pub g_total: f64,
}

/// Decomposed complex electrostatic Green's function for lossy $\tan\delta > 0$ stacks.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct StaticGreenComplexParts {
    pub c_inf: C64,
    pub g_sing: C64,
    pub g_reg: C64,
    pub g_total: C64,
}

/// Exact spectral TE/TM parallel impedances, total admittances, dispersion determinants, and
/// Michalski-Zheng MPIE Green's weights at the source plane $z = z_{\text{sheet}}$.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SpectralImpedances {
    pub z_te: C64,
    pub z_tm: C64,
    pub y_te: C64,
    pub y_tm: C64,
    pub y_te_up: C64,
    pub y_te_down: C64,
    pub y_tm_up: C64,
    pub y_tm_down: C64,
    /// Pole-free TE dispersion determinant $a_{\text{up}} b_{\text{down}} + a_{\text{down}} b_{\text{up}}$.
    pub te_det: C64,
    /// Pole-free TM dispersion determinant $a_{\text{up}} b_{\text{down}} + a_{\text{down}} b_{\text{up}}$.
    pub tm_det: C64,
    /// Vector potential spectral kernel $\tilde{G}_{xx}^A(k_t, \omega) = Z_{\text{TE}} / (i \omega)$.
    pub g_a: C64,
    /// Scalar potential spectral kernel $\tilde{G}_\phi(k_t, \omega) = i \omega (Z_{\text{TM}} - Z_{\text{TE}}) / k_t^2$.
    pub g_phi: C64,
}

/// Fast-path closed-form image series for classic $\le 3$-layer open-top stacks (`!top_pec`,
/// uniform semi-infinite top half-space `eps_top`, at most one substrate layer below `z_sheet`).
#[derive(Clone, Debug, PartialEq)]
pub struct ImageSeriesFastPath {
    pub eps_top: f64,
    pub tan_top: f64,
    pub eps_sub: f64,
    pub tan_sub: f64,
    pub eps_bot: f64,
    pub tan_bot: f64,
    pub t_sub: f64,
    pub grounded_backplane: bool,
    pub real_images: Vec<(f64, f64)>,
    pub complex_images: Vec<(C64, f64)>,
    pub c_inf_real: f64,
    pub c_inf_complex: C64,
}

impl ImageSeriesFastPath {
    /// Evaluates same-plane ($z_{\text{obs}} = z_{\text{src}} = z_{\text{sheet}}$) real regular part $G_{\text{reg}}(\rho)$.
    pub fn eval_reg_real(&self, rho: f64) -> f64 {
        let c0 = self.c_inf_real / (4.0 * PI * EPS0);
        let mut s = 0.0_f64;
        for &(w_n, d_n) in &self.real_images {
            s += w_n / rho.hypot(d_n);
        }
        c0 * s
    }

    /// Evaluates same-plane ($z_{\text{obs}} = z_{\text{src}} = z_{\text{sheet}}$) real total $G(\rho)$.
    pub fn eval_real(&self, rho: f64) -> f64 {
        let g_sing = self.c_inf_real / (4.0 * PI * EPS0 * rho);
        (g_sing + self.eval_reg_real(rho)).max(0.0)
    }

    /// Evaluates same-plane complex regular part $G_{\text{reg}}(\rho)$ (`exp(+i omega t)`).
    pub fn eval_reg_complex(&self, rho: f64) -> C64 {
        let c0 = self.c_inf_complex.scale(1.0 / (4.0 * PI * EPS0));
        let mut s = C64::new(0.0, 0.0);
        for &(w_n, d_n) in &self.complex_images {
            s += w_n.scale(1.0 / rho.hypot(d_n));
        }
        c0 * s
    }

    /// Evaluates same-plane complex total $G(\rho)$ (`exp(+i omega t)`).
    pub fn eval_complex(&self, rho: f64) -> C64 {
        let g_sing = self.c_inf_complex.scale(1.0 / (4.0 * PI * EPS0 * rho));
        g_sing + self.eval_reg_complex(rho)
    }
}

/// Precomputed Chebyshev-in-$\log\rho$ lookup table (plus optional analytic image-series fast path)
/// for fast $O(1)$ same-plane $G(\rho; z_{\text{sheet}}, z_{\text{sheet}})$ evaluations and general
/// off-plane $G(\rho; z_{\text{obs}}, z_{\text{src}})$ evaluation.
#[derive(Clone, Debug)]
pub struct StaticGreenTable {
    stack: LayeredStack,
    c_inf_real: f64,
    c_inf_complex: C64,
    h_ref: f64,
    rho_min: f64,
    rho_max: f64,
    u_min: f64,
    inv_du: f64,
    n_panels: usize,
    degree: usize,
    g_reg_zero_real: f64,
    g_reg_zero_complex: C64,
    real_coeffs: Vec<Vec<f64>>,
    complex_coeffs: Option<Vec<Vec<[f64; 2]>>>,
    fast_images: Option<ImageSeriesFastPath>,
}

impl StaticGreenTable {
    /// Builds a deterministic precomputed Chebyshev-in-$\log\rho$ table for same-plane
    /// `z_obs = z_src = stack.z_sheet` over `[rho_min, rho_max]`.
    pub fn new(stack: &LayeredStack, rho_min: f64, rho_max: f64) -> Self {
        let (h_min_l, h_tot) = stack.scale_bounds();
        let h_ref = h_min_l.max(1.0e-6 * h_tot);
        let r_min = rho_min.max(1.0e-30);
        let r_max = rho_max.max(r_min * 10.0);
        let fast_images = stack.try_image_series();

        let (c_inf_real, g_reg_zero_real) = if let Some(ref fp) = fast_images {
            (fp.c_inf_real, fp.eval_reg_real(0.0))
        } else {
            let parts =
                stack.eval_static_green_hankel_parts::<f64>(0.0, stack.z_sheet, stack.z_sheet);
            (parts.0, parts.2)
        };
        let (c_inf_complex, g_reg_zero_complex) = if let Some(ref fp) = fast_images {
            (fp.c_inf_complex, fp.eval_reg_complex(0.0))
        } else if stack.is_lossy() {
            let parts =
                stack.eval_static_green_hankel_parts::<C64>(0.0, stack.z_sheet, stack.z_sheet);
            (parts.0, parts.2)
        } else {
            (C64::new(c_inf_real, 0.0), C64::new(g_reg_zero_real, 0.0))
        };

        if fast_images.is_some() {
            return Self {
                stack: stack.clone(),
                c_inf_real,
                c_inf_complex,
                h_ref,
                rho_min: r_min,
                rho_max: r_max,
                u_min: r_min.ln(),
                inv_du: 1.0,
                n_panels: 0,
                degree: 0,
                g_reg_zero_real,
                g_reg_zero_complex,
                real_coeffs: Vec::new(),
                complex_coeffs: None,
                fast_images,
            };
        }

        let u_min = r_min.ln();
        let u_max = r_max.ln();
        let decades = (u_max - u_min) / std::f64::consts::LN_10;
        let n_panels = ((decades * 3.0).ceil() as usize).clamp(8, 48);
        let degree = 12usize;
        let du = (u_max - u_min) / (n_panels as f64);
        let inv_du = 1.0 / du;
        let n_nodes = degree + 1;

        // Precompute Chebyshev-Gauss-Lobatto nodes on [-1, 1]: x_j = cos(pi * j / N)
        let cos_nodes: Vec<f64> = (0..n_nodes)
            .map(|j| (PI * (j as f64) / (degree as f64)).cos())
            .collect();

        let total_samples = n_panels * n_nodes;
        let parallel = total_samples >= 48 && par::threads() > 1;
        let is_lossy = stack.is_lossy();
        let zs = stack.z_sheet;

        let sample_vals: Vec<(f64, Option<C64>)> = par::chunk_map(total_samples, parallel, |idx| {
            let p = idx / n_nodes;
            let j = idx % n_nodes;
            let ua = u_min + (p as f64) * du;
            let ub = ua + du;
            let u = 0.5 * (ua + ub) + 0.5 * (ub - ua) * cos_nodes[j];
            let rho = u.exp();
            let scale = 1.0 + rho / h_ref;
            let (_, _, g_reg) = stack.eval_static_green_hankel_parts::<f64>(rho, zs, zs);
            let g_c = if is_lossy {
                Some(
                    stack
                        .eval_static_green_hankel_parts::<C64>(rho, zs, zs)
                        .2
                        .scale(scale),
                )
            } else {
                None
            };
            (g_reg * scale, g_c)
        });

        let mut real_coeffs = Vec::with_capacity(n_panels);
        let mut complex_coeffs_vec = if is_lossy {
            Some(Vec::with_capacity(n_panels))
        } else {
            None
        };

        for p in 0..n_panels {
            let base = p * n_nodes;
            let r_vals: Vec<f64> = (0..n_nodes).map(|j| sample_vals[base + j].0).collect();
            real_coeffs.push(cheb_lobatto_coeffs(&r_vals));
            if let Some(ref mut cc) = complex_coeffs_vec {
                let c_vals: Vec<C64> = (0..n_nodes)
                    .map(|j| sample_vals[base + j].1.unwrap_or_default())
                    .collect();
                cc.push(cheb_lobatto_coeffs_complex(&c_vals));
            }
        }

        Self {
            stack: stack.clone(),
            c_inf_real,
            c_inf_complex,
            h_ref,
            rho_min: r_min,
            rho_max: r_max,
            u_min,
            inv_du,
            n_panels,
            degree,
            g_reg_zero_real,
            g_reg_zero_complex,
            real_coeffs,
            complex_coeffs: complex_coeffs_vec,
            fast_images: None,
        }
    }

    /// Same-plane real regular part $G_{\text{reg}}(\rho; z_{\text{sheet}}, z_{\text{sheet}})$ (finite at $\rho = 0$).
    pub fn eval_sheet_reg(&self, rho: f64) -> f64 {
        let rho = rho.abs();
        if let Some(ref fp) = self.fast_images {
            return fp.eval_reg_real(rho);
        }
        if rho == 0.0 {
            return self.g_reg_zero_real;
        }
        if rho < self.rho_min {
            let g_edge = self.eval_panel_real(0, -1.0) / (1.0 + self.rho_min / self.h_ref);
            let t2 = (rho / self.rho_min).powi(2);
            return self.g_reg_zero_real + (g_edge - self.g_reg_zero_real) * t2;
        }
        if rho > self.rho_max {
            return self
                .stack
                .eval_static_green_hankel_parts::<f64>(rho, self.stack.z_sheet, self.stack.z_sheet)
                .2;
        }
        let u = rho.ln();
        let pos = ((u - self.u_min) * self.inv_du).clamp(0.0, (self.n_panels as f64) - 1.0e-12);
        let p = (pos.floor() as usize).min(self.n_panels - 1);
        let xi = (2.0 * (pos - p as f64) - 1.0).clamp(-1.0, 1.0);
        self.eval_panel_real(p, xi) / (1.0 + rho / self.h_ref)
    }

    /// Same-plane real total Green's function $G(\rho; z_{\text{sheet}}, z_{\text{sheet}})$.
    pub fn eval_sheet(&self, rho: f64) -> f64 {
        let rho = rho.abs();
        if let Some(ref fp) = self.fast_images {
            return fp.eval_real(rho);
        }
        let g_sing = self.c_inf_real / (4.0 * PI * EPS0 * rho);
        (g_sing + self.eval_sheet_reg(rho)).max(0.0)
    }

    /// Same-plane complex regular part $G_{\text{reg}}(\rho; z_{\text{sheet}}, z_{\text{sheet}})$.
    pub fn eval_sheet_reg_complex(&self, rho: f64) -> C64 {
        let rho = rho.abs();
        if let Some(ref fp) = self.fast_images {
            return fp.eval_reg_complex(rho);
        }
        let Some(ref cc) = self.complex_coeffs else {
            return C64::new(self.eval_sheet_reg(rho), 0.0);
        };
        if rho == 0.0 {
            return self.g_reg_zero_complex;
        }
        if rho < self.rho_min {
            let g_edge = eval_cheb_clenshaw_complex(&cc[0], -1.0)
                .scale(1.0 / (1.0 + self.rho_min / self.h_ref));
            let t2 = (rho / self.rho_min).powi(2);
            return self.g_reg_zero_complex + (g_edge - self.g_reg_zero_complex).scale(t2);
        }
        if rho > self.rho_max {
            return self
                .stack
                .eval_static_green_hankel_parts::<C64>(rho, self.stack.z_sheet, self.stack.z_sheet)
                .2;
        }
        let u = rho.ln();
        let pos = ((u - self.u_min) * self.inv_du).clamp(0.0, (self.n_panels as f64) - 1.0e-12);
        let p = (pos.floor() as usize).min(self.n_panels - 1);
        let xi = (2.0 * (pos - p as f64) - 1.0).clamp(-1.0, 1.0);
        eval_cheb_clenshaw_complex(&cc[p], xi).scale(1.0 / (1.0 + rho / self.h_ref))
    }

    /// Same-plane complex total Green's function $G(\rho; z_{\text{sheet}}, z_{\text{sheet}})$.
    pub fn eval_sheet_complex(&self, rho: f64) -> C64 {
        let rho = rho.abs();
        if let Some(ref fp) = self.fast_images {
            return fp.eval_complex(rho);
        }
        let g_sing = self.c_inf_complex.scale(1.0 / (4.0 * PI * EPS0 * rho));
        g_sing + self.eval_sheet_reg_complex(rho)
    }

    /// Evaluates real static Green's function for arbitrary $(z_{\text{obs}}, z_{\text{src}})$,
    /// routing same-plane `z_sheet` queries through the $O(1)$ precomputed Chebyshev/image table.
    pub fn eval(&self, rho: f64, z_obs: f64, z_src: f64) -> f64 {
        let (_, h_tot) = self.stack.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        if (z_obs - self.stack.z_sheet).abs() <= z_tol
            && (z_src - self.stack.z_sheet).abs() <= z_tol
        {
            return self.eval_sheet(rho);
        }
        self.stack.eval_static_green(rho, z_obs, z_src)
    }

    /// Evaluates complex static Green's function for arbitrary $(z_{\text{obs}}, z_{\text{src}})$.
    pub fn eval_complex(&self, rho: f64, z_obs: f64, z_src: f64) -> C64 {
        let (_, h_tot) = self.stack.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        if (z_obs - self.stack.z_sheet).abs() <= z_tol
            && (z_src - self.stack.z_sheet).abs() <= z_tol
        {
            return self.eval_sheet_complex(rho);
        }
        self.stack.eval_static_green_complex(rho, z_obs, z_src)
    }

    /// Asymptotic singularity coefficient $C_\infty$ at $z_{\text{sheet}}$ (`1 / eps_eff(z_sheet)`).
    #[inline]
    pub fn c_inf_sheet(&self) -> f64 {
        self.c_inf_real
    }

    /// Complex asymptotic singularity coefficient $C_\infty$ at $z_{\text{sheet}}$.
    #[inline]
    pub fn c_inf_sheet_complex(&self) -> C64 {
        self.c_inf_complex
    }

    /// Underlying [`LayeredStack`].
    #[inline]
    pub fn stack(&self) -> &LayeredStack {
        &self.stack
    }

    #[inline]
    fn eval_panel_real(&self, panel: usize, xi: f64) -> f64 {
        let _ = self.degree;
        eval_cheb_clenshaw(&self.real_coeffs[panel], xi)
    }
}

impl LayeredStack {
    /// Convenience constructor for the classic 3-layer stack (`eps_top`, `eps_sub` of thickness
    /// `t_sub`, and `eps_bot` or `grounded_backplane` at `z_sheet - t_sub`) with `z_sheet = 0.0`.
    pub fn three_layer(
        eps_top: f64,
        eps_sub: f64,
        eps_bot: f64,
        t_sub: f64,
        grounded_backplane: bool,
    ) -> Self {
        let h_sub = if t_sub.is_finite() && t_sub > 0.0 {
            t_sub
        } else {
            1.0
        };
        let eff_bot = if !t_sub.is_finite() { eps_sub } else { eps_bot };
        Self {
            layers: vec![DielectricLayer {
                z0: -h_sub,
                z1: 0.0,
                eps_r: eps_sub,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
                label: None,
                name: "substrate".to_string(),
            }],
            z_sheet: 0.0,
            bottom_pec: t_sub.is_finite() && grounded_backplane,
            top_pec: false,
            bot_eps_r: eff_bot,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: eps_top,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: None,
        }
    }

    /// Convenience constructor for a homogeneous infinite dielectric with relative permittivity `eps_r`.
    pub fn homogeneous(eps_r: f64) -> Self {
        Self::three_layer(eps_r, eps_r, eps_r, f64::INFINITY, false)
    }

    /// Vertical extent `(z_min, z_max)` spanned by [`Self::layers`].
    pub fn z_bounds(&self) -> (f64, f64) {
        match (self.layers.first(), self.layers.last()) {
            (Some(a), Some(b)) => (a.z0, b.z1),
            _ => (self.z_sheet - 1.0, self.z_sheet + 1.0),
        }
    }

    /// Total height `z_max - z_min` (m) of [`Self::layers`].
    pub fn total_height_m(&self) -> f64 {
        let (z0, z1) = self.z_bounds();
        (z1 - z0).max(0.0)
    }

    /// Returns `(min_nonzero_layer_thickness, total_height)` used for scaling quadrature & tables.
    fn scale_bounds(&self) -> (f64, f64) {
        let h_tot = self.total_height_m().max(1.0e-30);
        let h_min = self
            .layers
            .iter()
            .map(DielectricLayer::thickness_m)
            .filter(|&h| h > 1.0e-14 * h_tot)
            .fold(h_tot, f64::min);
        (h_min, h_tot)
    }

    /// Returns `true` if any layer or active semi-infinite outer region has `tan_delta > 0` or `sigma > 0`.
    pub fn is_lossy(&self) -> bool {
        self.layers
            .iter()
            .any(|l| l.tan_delta > 0.0 || l.sigma > 0.0)
            || (!self.bottom_pec && (self.bot_tan_delta > 0.0 || self.bot_sigma > 0.0))
            || (!self.top_pec && (self.top_tan_delta > 0.0 || self.top_sigma > 0.0))
    }

    /// Returns `true` if any layer or active outer half-space has bulk Ohmic conductivity `sigma > 0`.
    pub fn is_conductive(&self) -> bool {
        self.layers.iter().any(|l| l.sigma > 0.0)
            || (!self.bottom_pec && self.bot_sigma > 0.0)
            || (!self.top_pec && self.top_sigma > 0.0)
    }

    /// Permittivity immediately below and above `z` as `(eps_below, eps_above)`.
    fn adj_eps_at<S: Scalar + StackPermittivity>(&self, z: f64) -> (S, S) {
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        let eps_bot = S::from_eps_td(self.bot_eps_r, self.bot_tan_delta);
        let eps_top = S::from_eps_td(self.top_eps_r, self.top_tan_delta);
        if self.layers.is_empty() {
            return (eps_bot, eps_top);
        }
        let mut below = eps_bot;
        for l in &self.layers {
            if z > l.z0 + z_tol {
                below = S::from_eps_td(l.eps_r, l.tan_delta);
            }
        }
        let mut above = eps_top;
        for l in self.layers.iter().rev() {
            if z < l.z1 - z_tol {
                above = S::from_eps_td(l.eps_r, l.tan_delta);
            }
        }
        (below, above)
    }

    /// Effective average relative permittivity `0.5 * (eps_below + eps_above)` at plane `z`.
    pub fn eps_eff_at(&self, z: f64) -> f64 {
        let (eb, ea) = self.adj_eps_at::<f64>(z);
        0.5 * (eb + ea)
    }

    /// Effective complex relative permittivity `0.5 * (eps_below + eps_above)` at plane `z` (`exp(+i omega t)`).
    pub fn complex_eps_eff_at(&self, z: f64, freq_hz: f64) -> C64 {
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        let half_space_eps = |eps_r: f64, tan_d: f64, sigma: f64| -> C64 {
            let e_sig = if sigma != 0.0 && freq_hz > 0.0 && freq_hz.is_finite() {
                sigma / (2.0 * std::f64::consts::PI * freq_hz * EPS0)
            } else {
                0.0
            };
            C64::new(eps_r, -(eps_r * tan_d + e_sig))
        };
        let eps_bot = half_space_eps(self.bot_eps_r, self.bot_tan_delta, self.bot_sigma);
        let eps_top = half_space_eps(self.top_eps_r, self.top_tan_delta, self.top_sigma);
        if self.layers.is_empty() {
            return (eps_bot + eps_top).scale(0.5);
        }
        let mut below = eps_bot;
        for l in &self.layers {
            if z > l.z0 + z_tol {
                below = l.complex_eps_r(freq_hz);
            }
        }
        let mut above = eps_top;
        for l in self.layers.iter().rev() {
            if z < l.z1 - z_tol {
                above = l.complex_eps_r(freq_hz);
            }
        }
        (below + above).scale(0.5)
    }

    /// Returns a fast-path closed-form image series when `layers.len() <= 2 && !top_pec` and the
    /// stack reduces to uniform `top_eps_r` above `z_sheet` with at most one finite layer below `z_sheet`.
    pub fn try_image_series(&self) -> Option<ImageSeriesFastPath> {
        if self.top_pec || self.layers.is_empty() || self.layers.len() > 2 || self.is_conductive() {
            return None;
        }
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        let zs = self.z_sheet;

        // Check all layers above z_sheet match top_eps_r / top_tan_delta.
        let mut below_layer: Option<&DielectricLayer> = None;
        for l in &self.layers {
            if l.thickness_m() <= z_tol {
                continue;
            }
            if l.z0 >= zs - z_tol {
                if (l.eps_r - self.top_eps_r).abs() > 1.0e-12 * self.top_eps_r.max(1.0)
                    || (l.tan_delta - self.top_tan_delta).abs() > 1.0e-14
                {
                    return None;
                }
            } else if l.z1 <= zs + z_tol {
                if below_layer.is_some() {
                    return None;
                }
                below_layer = Some(l);
            } else {
                // z_sheet splits a uniform layer into [z0, zs] and [zs, z1] — only simple if top half matches top_eps_r
                if (l.eps_r - self.top_eps_r).abs() > 1.0e-12 * self.top_eps_r.max(1.0)
                    || (l.tan_delta - self.top_tan_delta).abs() > 1.0e-14
                {
                    return None;
                }
                if below_layer.is_some() {
                    return None;
                }
                below_layer = Some(l);
            }
        }

        let (eps_sub, tan_sub, t_sub) = match below_layer {
            Some(l) => (l.eps_r, l.tan_delta, (zs - l.z0).max(0.0)),
            None => (self.bot_eps_r, self.bot_tan_delta, f64::INFINITY),
        };
        let is_inf_sub = !self.bottom_pec
            && ((eps_sub - self.bot_eps_r).abs() <= 1.0e-12 * eps_sub.max(1.0))
            && (tan_sub - self.bot_tan_delta).abs() <= 1.0e-14;
        let t_eff = if is_inf_sub { f64::INFINITY } else { t_sub };

        let e1_r = self.top_eps_r;
        let e2_r = eps_sub;
        let e3_r = self.bot_eps_r;
        let c_inf_real = 2.0 / (e1_r + e2_r);

        let e1_c = C64::new(self.top_eps_r, -self.top_eps_r * self.top_tan_delta);
        let e2_c = C64::new(eps_sub, -eps_sub * tan_sub);
        let e3_c = C64::new(self.bot_eps_r, -self.bot_eps_r * self.bot_tan_delta);
        let c_inf_complex = C64::new(2.0, 0.0) / (e1_c + e2_c);

        const MAX_IMAGES: usize = 256;
        const IMAGE_TOL: f64 = 1.0e-14;

        let mut real_images = Vec::new();
        let mut complex_images = Vec::new();
        if t_eff.is_finite() && t_eff > 0.0 {
            let k21_r = (e2_r - e1_r) / (e2_r + e1_r);
            let k23_r = if self.bottom_pec {
                -1.0
            } else {
                (e2_r - e3_r) / (e2_r + e3_r)
            };
            if k23_r.abs() >= 1.0e-15 {
                let scale_r = 2.0 * e2_r / (e1_r + e2_r);
                let mut coeff = k23_r;
                let ratio = k21_r * k23_r;
                let mut last_n = 0usize;
                for n in 1..=MAX_IMAGES {
                    if coeff.abs() < IMAGE_TOL {
                        break;
                    }
                    real_images.push((scale_r * coeff, 2.0 * (n as f64) * t_eff));
                    last_n = n;
                    coeff *= ratio;
                }
                if last_n == MAX_IMAGES && coeff.abs() >= IMAGE_TOL && (1.0 - ratio).abs() > 1.0e-12
                {
                    real_images.push((
                        scale_r * coeff / (1.0 - ratio),
                        2.0 * ((MAX_IMAGES + 1) as f64) * t_eff,
                    ));
                }
            }

            let k21_c = (e2_c - e1_c) / (e2_c + e1_c);
            let k23_c = if self.bottom_pec {
                C64::new(-1.0, 0.0)
            } else {
                (e2_c - e3_c) / (e2_c + e3_c)
            };
            if k23_c.norm() >= 1.0e-15 {
                let scale_c = e2_c.scale(2.0) / (e1_c + e2_c);
                let mut coeff = k23_c;
                let ratio = k21_c * k23_c;
                let mut last_n = 0usize;
                for n in 1..=MAX_IMAGES {
                    if coeff.norm() < IMAGE_TOL {
                        break;
                    }
                    complex_images.push((scale_c * coeff, 2.0 * (n as f64) * t_eff));
                    last_n = n;
                    coeff *= ratio;
                }
                let one_m_r = C64::new(1.0, 0.0) - ratio;
                if last_n == MAX_IMAGES && coeff.norm() >= IMAGE_TOL && one_m_r.norm() > 1.0e-12 {
                    complex_images.push((
                        scale_c * (coeff / one_m_r),
                        2.0 * ((MAX_IMAGES + 1) as f64) * t_eff,
                    ));
                }
            }
        }

        Some(ImageSeriesFastPath {
            eps_top: self.top_eps_r,
            tan_top: self.top_tan_delta,
            eps_sub,
            tan_sub,
            eps_bot: self.bot_eps_r,
            tan_bot: self.bot_tan_delta,
            t_sub: t_eff,
            grounded_backplane: self.bottom_pec,
            real_images,
            complex_images,
            c_inf_real,
            c_inf_complex,
        })
    }

    /// Builds a [`StaticGreenTable`] with default radial range adapted to stack dimensions.
    pub fn static_green_table(&self) -> StaticGreenTable {
        let (h_min, h_tot) = self.scale_bounds();
        let rho_min = 1.0e-5 * h_min;
        let rho_max = 1.0e3 * h_tot.max(h_min);
        StaticGreenTable::new(self, rho_min, rho_max)
    }

    /// Builds a [`StaticGreenTable`] covering `[rho_min, rho_max]` for same-plane sheet lookup.
    pub fn static_green_table_with_range(&self, rho_min: f64, rho_max: f64) -> StaticGreenTable {
        StaticGreenTable::new(self, rho_min, rho_max)
    }

    /// Evaluates the Hankel spectral Green's function $\tilde{G}(k_\rho; z_{\text{obs}}, z_{\text{src}})$
    /// for real lossless permittivities ($k_\rho > 0$).
    pub fn spectral_static_green(&self, k_rho: f64, z_obs: f64, z_src: f64) -> f64 {
        let Some(plan) = StaticCascadePlan::<f64>::build(self, z_obs, z_src) else {
            return 0.0;
        };
        if k_rho <= 0.0 {
            return f64::INFINITY;
        }
        plan.eval_k_mul_tilde_g(k_rho) / k_rho
    }

    /// Evaluates the Hankel spectral Green's function $\tilde{G}(k_\rho; z_{\text{obs}}, z_{\text{src}})$
    /// for complex permittivities $\tilde{\varepsilon}_r = \varepsilon_r (1 - i \tan\delta)$.
    pub fn spectral_static_green_complex(&self, k_rho: f64, z_obs: f64, z_src: f64) -> C64 {
        let Some(plan) = StaticCascadePlan::<C64>::build(self, z_obs, z_src) else {
            return C64::new(0.0, 0.0);
        };
        if k_rho <= 0.0 {
            return C64::new(f64::INFINITY, 0.0);
        }
        plan.eval_k_mul_tilde_g(k_rho).scale(1.0 / k_rho)
    }

    /// Evaluates the real static ($f = 0$) $M$-layer Green's function $G(\rho; z_{\text{obs}}, z_{\text{src}})$
    /// in units of $\text{F}^{-1}$ for arbitrary $M \ge 1$ layers, optional `bottom_pec`/`top_pec`, and
    /// arbitrary same-plane or off-plane $(z_{\text{obs}}, z_{\text{src}})$.
    pub fn eval_static_green(&self, rho: f64, z_obs: f64, z_src: f64) -> f64 {
        let rho = rho.abs();
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        if (z_obs - self.z_sheet).abs() <= z_tol && (z_src - self.z_sheet).abs() <= z_tol {
            if let Some(fp) = self.try_image_series() {
                return fp.eval_real(rho);
            }
        }
        let (_, g_sing, g_reg) = self.eval_static_green_hankel_parts::<f64>(rho, z_obs, z_src);
        (g_sing + g_reg).max(0.0)
    }

    /// Evaluates the decomposed real static Green's function `(c_inf, g_sing, g_reg, g_total)`
    /// for arbitrary $(z_{\text{obs}}, z_{\text{src}})$.
    pub fn eval_static_green_split(&self, rho: f64, z_obs: f64, z_src: f64) -> StaticGreenParts {
        let rho = rho.abs();
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        if (z_obs - self.z_sheet).abs() <= z_tol && (z_src - self.z_sheet).abs() <= z_tol {
            if let Some(fp) = self.try_image_series() {
                let g_sing = fp.c_inf_real / (4.0 * PI * EPS0 * rho);
                let g_reg = fp.eval_reg_real(rho);
                return StaticGreenParts {
                    c_inf: fp.c_inf_real,
                    g_sing,
                    g_reg,
                    g_total: (g_sing + g_reg).max(0.0),
                };
            }
        }
        let (c_inf, g_sing, g_reg) = self.eval_static_green_hankel_parts::<f64>(rho, z_obs, z_src);
        StaticGreenParts {
            c_inf,
            g_sing,
            g_reg,
            g_total: (g_sing + g_reg).max(0.0),
        }
    }

    /// Evaluates the complex static ($f = 0$) $M$-layer Green's function $G(\rho; z_{\text{obs}}, z_{\text{src}})$
    /// with $\tilde{\varepsilon}_r = \varepsilon_r (1 - i \tan\delta)$ under $\exp(+i\omega t)$.
    pub fn eval_static_green_complex(&self, rho: f64, z_obs: f64, z_src: f64) -> C64 {
        let rho = rho.abs();
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        if (z_obs - self.z_sheet).abs() <= z_tol && (z_src - self.z_sheet).abs() <= z_tol {
            if let Some(fp) = self.try_image_series() {
                return fp.eval_complex(rho);
            }
        }
        let (_, g_sing, g_reg) = self.eval_static_green_hankel_parts::<C64>(rho, z_obs, z_src);
        g_sing + g_reg
    }

    /// Evaluates the decomposed complex static Green's function `(c_inf, g_sing, g_reg, g_total)`.
    pub fn eval_static_green_split_complex(
        &self,
        rho: f64,
        z_obs: f64,
        z_src: f64,
    ) -> StaticGreenComplexParts {
        let rho = rho.abs();
        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        if (z_obs - self.z_sheet).abs() <= z_tol && (z_src - self.z_sheet).abs() <= z_tol {
            if let Some(fp) = self.try_image_series() {
                let g_sing = fp.c_inf_complex.scale(1.0 / (4.0 * PI * EPS0 * rho));
                let g_reg = fp.eval_reg_complex(rho);
                return StaticGreenComplexParts {
                    c_inf: fp.c_inf_complex,
                    g_sing,
                    g_reg,
                    g_total: g_sing + g_reg,
                };
            }
        }
        let (c_inf, g_sing, g_reg) = self.eval_static_green_hankel_parts::<C64>(rho, z_obs, z_src);
        StaticGreenComplexParts {
            c_inf,
            g_sing,
            g_reg,
            g_total: g_sing + g_reg,
        }
    }

    fn eval_static_green_hankel_parts<S: Scalar + StackPermittivity>(
        &self,
        rho: f64,
        z_obs: f64,
        z_src: f64,
    ) -> (S, S, S) {
        let Some(plan) = StaticCascadePlan::<S>::build(self, z_obs, z_src) else {
            return (S::ZERO, S::ZERO, S::ZERO);
        };
        let dz = (z_obs - z_src).abs();
        let r = rho.hypot(dz);
        let c_inf = plan.c_inf();
        let g_sing = if r > 0.0 {
            c_inf.scale(1.0 / (4.0 * PI * EPS0 * r))
        } else {
            S::from_f64(f64::INFINITY)
        };
        let g_reg = plan.integrate_regular(rho);
        (c_inf, g_sing, g_reg)
    }

    /// Evaluates the exact overflow-safe $2 \times 2$ $M$-layer TE and TM spectral transmission-line
    /// impedances/admittances and MPIE Green's kernels at the conductor sheet plane $z = z_{\text{sheet}}$
    /// for transverse wavenumber $k_t \ge 0$ and angular frequency $\omega > 0$ ($\exp(+i\omega t)$).
    pub fn spectral_te_tm_impedances(&self, kt: f64, omega: f64) -> SpectralImpedances {
        let freq_hz = omega / (2.0 * PI);
        let k0 = omega / C0;
        let k02 = k0 * k0;
        let kt2 = kt * kt;

        let (_, h_tot) = self.scale_bounds();
        let z_tol = 1.0e-11 * h_tot;
        let zs = self.z_sheet;

        // Partition layers into sub-layers below z_sheet and sub-layers above z_sheet.
        let mut below: Vec<(f64, C64, f64)> = Vec::new();
        let mut above: Vec<(f64, C64, f64)> = Vec::new();
        for l in &self.layers {
            let eps = l.complex_eps_r(freq_hz);
            if l.z1 <= zs + z_tol {
                let h = l.thickness_m();
                if h > z_tol {
                    below.push((h, eps, l.mu_r));
                }
            } else if l.z0 >= zs - z_tol {
                let h = l.thickness_m();
                if h > z_tol {
                    above.push((h, eps, l.mu_r));
                }
            } else {
                let hb = zs - l.z0;
                let ha = l.z1 - zs;
                if hb > z_tol {
                    below.push((hb, eps, l.mu_r));
                }
                if ha > z_tol {
                    above.push((ha, eps, l.mu_r));
                }
            }
        }

        // Initial downward projective admittances (a, b) with Y = a / b at bottom boundary.
        let half_space_eps_c = |eps_r: f64, tan_d: f64, sigma: f64| -> C64 {
            let e_sig = if sigma != 0.0 && freq_hz > 0.0 && freq_hz.is_finite() {
                sigma / (omega * EPS0)
            } else {
                0.0
            };
            C64::new(eps_r, -(eps_r * tan_d + e_sig))
        };
        let eps_b = half_space_eps_c(self.bot_eps_r, self.bot_tan_delta, self.bot_sigma);
        let eps_t = half_space_eps_c(self.top_eps_r, self.top_tan_delta, self.top_sigma);
        let (mut te_a_dn, mut te_b_dn) = if self.bottom_pec {
            (C64::new(1.0, 0.0), C64::new(0.0, 0.0))
        } else {
            let kz_b = branch_kz(eps_b.scale(k02) - C64::new(kt2, 0.0));
            let y_te_b = kz_b / C64::new(omega * MU0, 0.0);
            (y_te_b, C64::new(1.0, 0.0))
        };
        let (mut tm_a_dn, mut tm_b_dn) = if self.bottom_pec {
            (C64::new(1.0, 0.0), C64::new(0.0, 0.0))
        } else {
            let kz_b = branch_kz(eps_b.scale(k02) - C64::new(kt2, 0.0));
            let z_tm_b = kz_b / eps_b.scale(omega * EPS0);
            (C64::new(1.0, 0.0), z_tm_b)
        };
        for &(h, eps, mu) in &below {
            let kz2 = eps.scale(k02 * mu) - C64::new(kt2, 0.0);
            (te_a_dn, te_b_dn) = te_step(te_a_dn, te_b_dn, kz2, h, omega * MU0 * mu);
            (tm_a_dn, tm_b_dn) = tm_step(tm_a_dn, tm_b_dn, kz2, h, eps.scale(omega * EPS0));
        }

        // Initial upward projective admittances (a, b) with Y = a / b at top boundary.
        let (mut te_a_up, mut te_b_up) = if self.top_pec {
            (C64::new(1.0, 0.0), C64::new(0.0, 0.0))
        } else {
            let kz_t = branch_kz(eps_t.scale(k02) - C64::new(kt2, 0.0));
            let y_te_t = kz_t / C64::new(omega * MU0, 0.0);
            (y_te_t, C64::new(1.0, 0.0))
        };
        let (mut tm_a_up, mut tm_b_up) = if self.top_pec {
            (C64::new(1.0, 0.0), C64::new(0.0, 0.0))
        } else {
            let kz_t = branch_kz(eps_t.scale(k02) - C64::new(kt2, 0.0));
            let z_tm_t = kz_t / eps_t.scale(omega * EPS0);
            (C64::new(1.0, 0.0), z_tm_t)
        };
        for &(h, eps, mu) in above.iter().rev() {
            let kz2 = eps.scale(k02 * mu) - C64::new(kt2, 0.0);
            (te_a_up, te_b_up) = te_step(te_a_up, te_b_up, kz2, h, omega * MU0 * mu);
            (tm_a_up, tm_b_up) = tm_step(tm_a_up, tm_b_up, kz2, h, eps.scale(omega * EPS0));
        }

        let te_det = te_a_up * te_b_dn + te_a_dn * te_b_up;
        let tm_det = tm_a_up * tm_b_dn + tm_a_dn * tm_b_up;

        let safe_div = |num: C64, den: C64| -> C64 {
            if den.norm_sqr() > 0.0 {
                num / den
            } else {
                C64::new(f64::INFINITY, 0.0)
            }
        };

        let y_te_up = safe_div(te_a_up, te_b_up);
        let y_te_down = safe_div(te_a_dn, te_b_dn);
        let y_te = safe_div(te_det, te_b_up * te_b_dn);
        let z_te = if (te_b_up * te_b_dn).norm_sqr() == 0.0 {
            C64::new(0.0, 0.0)
        } else {
            safe_div(te_b_up * te_b_dn, te_det)
        };

        let y_tm_up = safe_div(tm_a_up, tm_b_up);
        let y_tm_down = safe_div(tm_a_dn, tm_b_dn);
        let y_tm = safe_div(tm_det, tm_b_up * tm_b_dn);
        let z_tm = if (tm_b_up * tm_b_dn).norm_sqr() == 0.0 {
            C64::new(0.0, 0.0)
        } else {
            safe_div(tm_b_up * tm_b_dn, tm_det)
        };

        let i_omega = C64::new(0.0, omega);
        let g_a = if omega > 0.0 {
            z_te / i_omega
        } else {
            C64::new(0.0, 0.0)
        };
        let g_phi = if kt > 1.0e-30 && omega > 0.0 {
            (i_omega * (z_tm - z_te)).scale(1.0 / kt2)
        } else {
            C64::new(0.0, 0.0)
        };

        SpectralImpedances {
            z_te,
            z_tm,
            y_te,
            y_tm,
            y_te_up,
            y_te_down,
            y_tm_up,
            y_tm_down,
            te_det,
            tm_det,
            g_a,
            g_phi,
        }
    }
}

/// Selects the passive wave root $k_z$ with $\operatorname{Im}(k_z) \le 0$ and
/// $\operatorname{Re}(k_z) \ge 0$ when $\operatorname{Im}(k_z) == 0$ (for $\exp(+i\omega t - i k_z z)$).
#[inline]
fn branch_kz(kz2: C64) -> C64 {
    let w = kz2.sqrt();
    if w.im > 0.0 || (w.im == 0.0 && w.re < 0.0) {
        -w
    } else {
        w
    }
}

/// Computes `p2 = exp(-2 * i * kz * h)` (`|p2| <= 1`) and
/// `s_e = (1 - p2) / (i * kz) = 2 * h * exp(-i * kz * h) * sinc(kz * h)` without cutoff $0/0$.
#[inline]
fn dynamic_prop_factors(kz2: C64, h: f64) -> (C64, C64) {
    let kz = branch_kz(kz2);
    let x = kz2.scale(h * h);
    let z = kz.scale(h);
    let neg_i_z = C64::new(z.im, -z.re);
    let p = neg_i_z.exp();
    let p2 = p * p;
    let s_e = if x.norm() < 1.0e-4 {
        let sinc = C64::new(1.0, 0.0) - x.scale(1.0 / 6.0) + (x * x).scale(1.0 / 120.0);
        (p * sinc).scale(2.0 * h)
    } else {
        let one_m_p2 = C64::new(1.0, 0.0) - p2;
        one_m_p2 / C64::new(-kz.im, kz.re)
    };
    (p2, s_e)
}

#[inline]
fn normalize_pair(a: C64, b: C64) -> (C64, C64) {
    let m = a.norm().max(b.norm());
    if m > 0.0 && m.is_finite() {
        (a.scale(1.0 / m), b.scale(1.0 / m))
    } else {
        (a, b)
    }
}

/// Exact overflow-safe, cutoff-safe TE projective admittance propagation across layer of
/// thickness `h` and `w_mu = omega * MU0 * mu_r`.
#[inline]
fn te_step(a0: C64, b0: C64, kz2: C64, h: f64, w_mu: f64) -> (C64, C64) {
    let alpha = 1.0 / w_mu;
    let kz_re = branch_kz(kz2).re;
    let phase_undo = C64::cis(kz_re * h);
    let (p2, s_e) = dynamic_prop_factors(kz2, h);
    let one_p_p2 = C64::new(1.0, 0.0) + p2;
    let i_se = C64::new(-s_e.im, s_e.re);
    let a1 = (a0 * one_p_p2 + (kz2 * b0 * i_se).scale(alpha)).scale(alpha) * phase_undo;
    let b1 = ((b0 * one_p_p2).scale(alpha) + a0 * i_se) * phase_undo;
    normalize_pair(a1, b1)
}

/// Exact overflow-safe, cutoff-safe TM projective admittance propagation (`Y = a / b`) across layer
/// of thickness `h` and `w_eps = omega * EPS0 * eps_r_complex`.
#[inline]
fn tm_step(a0: C64, b0: C64, kz2: C64, h: f64, w_eps: C64) -> (C64, C64) {
    let beta = C64::new(1.0, 0.0) / w_eps;
    let kz_re = branch_kz(kz2).re;
    let phase_undo = C64::cis(kz_re * h);
    let (p2, s_e) = dynamic_prop_factors(kz2, h);
    let one_p_p2 = C64::new(1.0, 0.0) + p2;
    let i_se = C64::new(-s_e.im, s_e.re);
    let b1 = beta * (b0 * one_p_p2 + beta * kz2 * a0 * i_se) * phase_undo;
    let a1 = (beta * a0 * one_p_p2 + b0 * i_se) * phase_undo;
    normalize_pair(a1, b1)
}

trait StackPermittivity: Sized {
    fn from_eps_td(eps_r: f64, tan_delta: f64) -> Self;
}

impl StackPermittivity for f64 {
    #[inline]
    fn from_eps_td(eps_r: f64, _tan_delta: f64) -> Self {
        eps_r
    }
}

impl StackPermittivity for C64 {
    #[inline]
    fn from_eps_td(eps_r: f64, tan_delta: f64) -> Self {
        C64::new(eps_r, -eps_r * tan_delta)
    }
}

#[derive(Clone, Copy, Debug)]
struct SubLayer<S> {
    z0: f64,
    z1: f64,
    eps: S,
}

#[derive(Clone, Copy, Debug)]
struct SingleBounce<S> {
    gamma: S,
    eps_host: S,
    dist: f64,
}

struct StaticCascadePlan<S> {
    below: Vec<SubLayer<S>>,
    between: Vec<SubLayer<S>>,
    above: Vec<SubLayer<S>>,
    bottom_pec: bool,
    top_pec: bool,
    eps_bot: S,
    eps_top: S,
    dz: f64,
    c_inf: S,
    bounces: [Option<SingleBounce<S>>; 2],
    k_scales: Vec<f64>,
    h_tot: f64,
}

impl<S: Scalar + StackPermittivity> StaticCascadePlan<S> {
    fn build(stack: &LayeredStack, z_obs: f64, z_src: f64) -> Option<Self> {
        let (z_bot0, z_top0) = stack.z_bounds();
        let h_tot_base = (z_top0 - z_bot0).max(1.0e-30);
        let z_tol = 1.0e-11 * h_tot_base;

        if stack.bottom_pec && ((z_obs - z_bot0).abs() <= z_tol || (z_src - z_bot0).abs() <= z_tol)
        {
            return None;
        }
        if stack.top_pec && ((z_obs - z_top0).abs() <= z_tol || (z_src - z_top0).abs() <= z_tol) {
            return None;
        }

        let eps_bot = S::from_eps_td(stack.bot_eps_r, stack.bot_tan_delta);
        let eps_top = S::from_eps_td(stack.top_eps_r, stack.top_tan_delta);

        let mut base: Vec<SubLayer<S>> = Vec::with_capacity(stack.layers.len() + 2);
        let z_lo = z_obs.min(z_src);
        let z_hi = z_obs.max(z_src);

        if !stack.bottom_pec && z_lo < z_bot0 - z_tol {
            base.push(SubLayer {
                z0: z_lo - 0.1 * h_tot_base,
                z1: z_bot0,
                eps: eps_bot,
            });
        }
        for l in &stack.layers {
            if l.z1 - l.z0 > z_tol {
                base.push(SubLayer {
                    z0: l.z0,
                    z1: l.z1,
                    eps: S::from_eps_td(l.eps_r, l.tan_delta),
                });
            }
        }
        if !stack.top_pec && z_hi > z_top0 + z_tol {
            base.push(SubLayer {
                z0: z_top0,
                z1: z_hi + 0.1 * h_tot_base,
                eps: eps_top,
            });
        }
        if base.is_empty() {
            base.push(SubLayer {
                z0: z_lo - 1.0,
                z1: z_hi + 1.0,
                eps: eps_top,
            });
        }

        let split_at = |segs: Vec<SubLayer<S>>, z_cut: f64| -> Vec<SubLayer<S>> {
            let mut out = Vec::with_capacity(segs.len() + 1);
            for s in segs {
                if z_cut > s.z0 + z_tol && z_cut < s.z1 - z_tol {
                    out.push(SubLayer {
                        z0: s.z0,
                        z1: z_cut,
                        eps: s.eps,
                    });
                    out.push(SubLayer {
                        z0: z_cut,
                        z1: s.z1,
                        eps: s.eps,
                    });
                } else {
                    out.push(s);
                }
            }
            out
        };

        let segs = split_at(split_at(base, z_lo), z_hi);
        let mut below = Vec::new();
        let mut between = Vec::new();
        let mut above = Vec::new();
        for s in segs {
            if s.z1 <= z_lo + z_tol {
                below.push(s);
            } else if s.z0 >= z_hi - z_tol {
                above.push(s);
            } else {
                between.push(s);
            }
        }

        let h_tot = (above.last().map_or(z_hi, |s| s.z1) - below.first().map_or(z_lo, |s| s.z0))
            .max(1.0e-30);

        let mut plan = Self {
            below,
            between,
            above,
            bottom_pec: stack.bottom_pec,
            top_pec: stack.top_pec,
            eps_bot,
            eps_top,
            dz: (z_hi - z_lo).abs(),
            c_inf: S::ZERO,
            bounces: [None, None],
            k_scales: Vec::new(),
            h_tot,
        };
        plan.c_inf = plan.compute_c_inf();

        // When both z_lo and z_hi lie strictly inside the same original dielectric layer [za, zb],
        // subtract immediate single-reflection wall bounces analytically so Delta tilde_G decays on
        // the full layer scale even when z_obs and z_src approach the same wall/interface.
        if plan.between.len() == 1 && !plan.below.is_empty() && !plan.above.is_empty() {
            let eps_host = plan.between[0].eps;
            if let Some((za, eps_below_za, is_pec_a)) = plan.find_lower_reflector(eps_host, z_tol) {
                let d_a = (z_lo - za) + (z_hi - za);
                if d_a > z_tol {
                    let gamma = if is_pec_a {
                        -S::ONE
                    } else {
                        (eps_host - eps_below_za) / (eps_host + eps_below_za)
                    };
                    if gamma.modulus() > 1.0e-14 {
                        plan.bounces[0] = Some(SingleBounce {
                            gamma,
                            eps_host,
                            dist: d_a,
                        });
                    }
                }
            }
            if let Some((zb, eps_above_zb, is_pec_b)) = plan.find_upper_reflector(eps_host, z_tol) {
                let d_b = (zb - z_lo) + (zb - z_hi);
                if d_b > z_tol {
                    let gamma = if is_pec_b {
                        -S::ONE
                    } else {
                        (eps_host - eps_above_zb) / (eps_host + eps_above_zb)
                    };
                    if gamma.modulus() > 1.0e-14 {
                        plan.bounces[1] = Some(SingleBounce {
                            gamma,
                            eps_host,
                            dist: d_b,
                        });
                    }
                }
            }
        }

        let mut scales = Vec::new();
        scales.push(1.0 / h_tot);
        for s in plan.below.iter().chain(&plan.between).chain(&plan.above) {
            let h = s.z1 - s.z0;
            if h > z_tol {
                scales.push(1.0 / h);
            }
        }
        if plan.dz > z_tol {
            scales.push(1.0 / plan.dz);
        }
        scales.sort_by(f64::total_cmp);
        scales.dedup_by(|a, b| (*a - *b).abs() <= 0.1 * (*a).max(*b));
        plan.k_scales = scales;

        Some(plan)
    }

    fn find_lower_reflector(&self, eps_host: S, _z_tol: f64) -> Option<(f64, S, bool)> {
        let mut za = self.below.last()?.z0;
        for (idx, s) in self.below.iter().enumerate().rev() {
            if (s.eps - eps_host).modulus() > 1.0e-12 * eps_host.modulus().max(1.0) {
                return Some((za, s.eps, false));
            }
            za = s.z0;
            if idx == 0 {
                return Some((za, self.eps_bot, self.bottom_pec));
            }
        }
        None
    }

    fn find_upper_reflector(&self, eps_host: S, _z_tol: f64) -> Option<(f64, S, bool)> {
        let mut zb = self.above.first()?.z1;
        for (idx, s) in self.above.iter().enumerate() {
            if (s.eps - eps_host).modulus() > 1.0e-12 * eps_host.modulus().max(1.0) {
                return Some((zb, s.eps, false));
            }
            zb = s.z1;
            if idx + 1 == self.above.len() {
                return Some((zb, self.eps_top, self.top_pec));
            }
        }
        None
    }

    fn compute_c_inf(&self) -> S {
        let eps_dn = self.below.last().map_or(self.eps_bot, |s| s.eps);
        let mut eps_up = self.above.first().map_or(self.eps_top, |s| s.eps);
        let mut trans = S::ONE;
        for s in self.between.iter().rev() {
            trans *= s.eps.scale(2.0) / (s.eps + eps_up);
            eps_up = s.eps;
        }
        (S::from_f64(2.0) / (eps_up + eps_dn)) * trans
    }

    #[inline]
    fn c_inf(&self) -> S {
        self.c_inf
    }

    /// Evaluates $k_\rho \tilde{G}(k_\rho; z_{\text{obs}}, z_{\text{src}})$ stably for all $k_\rho \ge 0$.
    fn eval_k_mul_tilde_g(&self, k_rho: f64) -> S {
        let (mut a_dn, mut b_dn) = if self.bottom_pec {
            (S::ONE, S::ZERO)
        } else {
            (self.eps_bot, S::ONE)
        };
        for s in &self.below {
            let h = s.z1 - s.z0;
            let (a_n, b_n, _) = static_layer_step(a_dn, b_dn, s.eps, k_rho, h);
            a_dn = a_n;
            b_dn = b_n;
        }

        let (mut a_up, mut b_up) = if self.top_pec {
            (S::ONE, S::ZERO)
        } else {
            (self.eps_top, S::ONE)
        };
        for s in self.above.iter().rev() {
            let h = s.z1 - s.z0;
            let (a_n, b_n, _) = static_layer_step(a_up, b_up, s.eps, k_rho, h);
            a_up = a_n;
            b_up = b_n;
        }

        let mut transfer = S::ONE;
        for s in self.between.iter().rev() {
            let h = s.z1 - s.z0;
            let (a_n, b_n, t_factor) = static_layer_step(a_up, b_up, s.eps, k_rho, h);
            transfer *= t_factor;
            a_up = a_n;
            b_up = b_n;
        }

        let denom = a_up * b_dn + a_dn * b_up;
        if denom.modulus_sq() == 0.0 {
            return S::ZERO;
        }
        let k_v_lo = (b_up * b_dn / denom).scale(1.0 / EPS0);
        k_v_lo * transfer
    }

    /// Evaluates the regular kernel remainder $f(k_\rho) = k_\rho (\tilde{G} - \tilde{G}_\infty - \tilde{G}_{\text{bounces}})$
    /// in spectral space.
    #[inline]
    fn eval_integrand_f(&self, k_rho: f64) -> S {
        let mut f = self.eval_k_mul_tilde_g(k_rho)
            - self.c_inf.scale(0.5 / EPS0 * (-k_rho * self.dz).exp());
        for b in self.bounces.iter().flatten() {
            let w = (b.gamma / b.eps_host).scale(0.5 / EPS0 * (-k_rho * b.dist).exp());
            f -= w;
        }
        f
    }

    /// Integrates $\frac{1}{2\pi} \int_0^\infty f(k_\rho) J_0(k_\rho \rho) dk_\rho$ and adds back
    /// any subtracted analytical single-bounce wall images.
    fn integrate_regular(&self, rho: f64) -> S {
        let mut bounce_sum = S::ZERO;
        for b in self.bounces.iter().flatten() {
            let rb = rho.hypot(b.dist);
            if rb > 0.0 {
                bounce_sum += (b.gamma / b.eps_host).scale(1.0 / (4.0 * PI * EPS0 * rb));
            }
        }

        let k_low = 0.05 / self.h_tot.max(rho).max(1.0e-30);
        let k_max = 45.0 * self.k_scales.last().copied().unwrap_or(1.0 / self.h_tot);
        let k_osc = if rho > 0.0 {
            (J0_ZEROS[0] / rho).min(k_max)
        } else {
            k_max
        };

        let mut acc = S::ZERO;
        let mut f_max = 0.0_f64;
        let mut a = 0.0_f64;
        let mut b = k_low.min(k_osc);
        let mut quiet_panels = 0usize;
        let k_hi_scale = self.k_scales.last().copied().unwrap_or(k_low);
        let mut done_before_osc = false;

        while a < k_osc {
            let (panel_val, panel_max) =
                integrate_gl16_j0(a, b, rho, &|k| self.eval_integrand_f(k));
            acc += panel_val;
            f_max = f_max.max(panel_max);
            if a >= k_hi_scale
                && panel_val.modulus() <= 1.0e-15 * (acc.modulus() + f_max * (b - a)).max(1.0e-30)
                && panel_max <= 1.0e-15 * f_max.max(1.0e-30)
            {
                quiet_panels += 1;
                if quiet_panels >= 2 {
                    done_before_osc = true;
                    break;
                }
            } else {
                quiet_panels = 0;
            }
            a = b;
            b = (b * 3.2).min(k_osc);
            if b <= a {
                break;
            }
        }

        if rho > 0.0
            && !done_before_osc
            && (k_osc - J0_ZEROS[0] / rho).abs() <= 1.0e-12 * k_osc.max(1.0)
        {
            let tail = self.integrate_oscillatory_tail(rho, f_max.max(acc.modulus()));
            acc += tail;
        }

        bounce_sum + acc.scale(1.0 / (2.0 * PI))
    }

    fn integrate_oscillatory_tail(&self, rho: f64, ref_scale: f64) -> S {
        const MAX_CYCLES: usize = 32;
        let mut partial_sums: Vec<S> = Vec::with_capacity(MAX_CYCLES);
        let mut running = S::ZERO;
        let mut prev_est: Option<S> = None;

        for m in 0..MAX_CYCLES {
            let ka = j0_zero(m + 1) / rho;
            let kb = j0_zero(m + 2) / rho;
            let (seg, seg_max) = integrate_gl16_j0(ka, kb, rho, &|k| self.eval_integrand_f(k));
            running += seg;
            partial_sums.push(running);

            let scale = running.modulus().max(ref_scale).max(1.0e-30);
            if m >= 3 && seg.modulus() <= 1.0e-15 * scale && seg_max * (kb - ka) <= 1.0e-15 * scale
            {
                return running;
            }
            if m >= 6 && m % 2 == 0 {
                let est = wynn_epsilon_latest(&partial_sums);
                if let Some(prev) = prev_est {
                    if (est - prev).modulus() <= 1.0e-13 * (est.modulus() + scale) {
                        return est;
                    }
                }
                prev_est = Some(est);
            }
        }

        wynn_epsilon_latest(&partial_sums)
    }
}

/// Overflow-safe electrostatic projective step across layer thickness `h` (`t = exp(-k*h) <= 1`).
#[inline]
fn static_layer_step<S: Scalar>(a1: S, b1: S, eps: S, k_rho: f64, h: f64) -> (S, S, S) {
    let kh = k_rho * h;
    let t = (-kh).exp();
    let t2 = t * t;
    let one_m_t2 = -(-2.0 * kh).exp_m1();
    let one_p_t2 = 1.0 + t2;

    let a0_raw = eps * (a1.scale(one_p_t2) + eps * b1.scale(one_m_t2));
    let b0_raw = eps * b1.scale(one_p_t2) + a1.scale(one_m_t2);
    let transfer = if b0_raw.modulus_sq() > 0.0 {
        (eps * b1).scale(2.0 * t) / b0_raw
    } else {
        S::ZERO
    };
    let norm = a0_raw.modulus().max(b0_raw.modulus());
    if norm > 0.0 && norm.is_finite() {
        (a0_raw.scale(1.0 / norm), b0_raw.scale(1.0 / norm), transfer)
    } else {
        (a0_raw, b0_raw, transfer)
    }
}

/// 16-point Gauss-Legendre abscissas on `[-1, 1]`.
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

/// 16-point Gauss-Legendre weights on `[-1, 1]`.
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

#[inline]
fn integrate_gl16_j0<S: Scalar, F: Fn(f64) -> S>(a: f64, b: f64, rho: f64, f: &F) -> (S, f64) {
    let half = 0.5 * (b - a);
    let mid = 0.5 * (a + b);
    let mut sum = S::ZERO;
    let mut f_max = 0.0_f64;
    for (&x, &w) in GL16_X.iter().zip(&GL16_W) {
        let k = mid + half * x;
        let val = f(k);
        f_max = f_max.max(val.modulus());
        let j0 = if rho > 0.0 { bessel_j0(k * rho) } else { 1.0 };
        sum += val.scale(half * w * j0);
    }
    (sum, f_max)
}

/// First 16 positive zeros of $J_0(x)$ to full `f64` precision.
const J0_ZEROS: [f64; 16] = [
    2.404_825_557_695_773,
    5.520_078_110_286_311,
    8.653_727_912_911_013,
    11.791_534_439_014_281,
    14.930_917_708_487_787,
    18.071_063_967_910_924,
    21.211_636_629_879_26,
    24.352_471_530_749_302,
    27.493_479_132_040_253,
    30.634_606_468_431_976,
    33.775_820_213_573_57,
    36.917_098_353_664_04,
    40.058_425_764_628_24,
    43.199_791_713_176_73,
    46.341_188_371_661_814,
    49.482_609_897_397_81,
];

/// Returns the `n`-th positive zero of $J_0(x)$ (`n >= 1`, 1-based).
#[inline]
fn j0_zero(n: usize) -> f64 {
    if n >= 1 && n <= J0_ZEROS.len() {
        return J0_ZEROS[n - 1];
    }
    // McMahon asymptotic expansion + 2 Newton steps using J_0'(x) = -J_1(x).
    let beta = ((n as f64) - 0.25) * PI;
    let inv8b = 1.0 / (8.0 * beta);
    let mu2 = inv8b * inv8b;
    let mut x = beta + inv8b * (1.0 - (124.0 / 3.0) * mu2);
    for _ in 0..2 {
        let (j0, j1) = bessel_j0_j1(x);
        if j1.abs() > 1.0e-30 {
            x += j0 / j1;
        }
    }
    x
}

/// Evaluates $J_0(x)$ to $< 10^{-14}$ precision for arbitrary real $x$.
#[inline]
pub fn bessel_j0(x: f64) -> f64 {
    bessel_j0_j1(x).0
}

/// Evaluates $(J_0(x), J_1(x))$ to $< 10^{-14}$ precision for arbitrary real $x$.
fn bessel_j0_j1(x: f64) -> (f64, f64) {
    let sgn1 = if x < 0.0 { -1.0 } else { 1.0 };
    let ax = x.abs();
    if ax < 1.0e-8 {
        let x2 = ax * ax;
        return (1.0 - 0.25 * x2, sgn1 * 0.5 * ax * (1.0 - 0.125 * x2));
    }
    if ax < 8.0 {
        let mut j0 = 1.0_f64;
        let mut t0 = 1.0_f64;
        let mut j1 = 0.5 * ax;
        let mut t1 = 0.5 * ax;
        let q = -0.25 * ax * ax;
        for k in 1..40 {
            let kf = k as f64;
            t0 *= q / (kf * kf);
            j0 += t0;
            t1 *= q / (kf * (kf + 1.0));
            j1 += t1;
            if t0.abs() < 1.0e-17 * j0.abs().max(1.0) && t1.abs() < 1.0e-17 * j1.abs().max(1.0) {
                break;
            }
        }
        return (j0, sgn1 * j1);
    }
    if ax < 20.0 {
        // Exponentially convergent trapezoid rule on Bessel's integral on [0, 2*pi].
        let m = 2 * (ax.ceil() as usize) + 64;
        let h = (2.0 * PI) / (m as f64);
        let mut s0 = 0.0_f64;
        let mut s1 = 0.0_f64;
        for i in 0..m {
            let t = (i as f64) * h;
            let phase = ax * t.sin();
            s0 += phase.cos();
            s1 += (t - phase).cos();
        }
        return (s0 / (m as f64), sgn1 * (s1 / (m as f64)));
    }
    // Hankel asymptotic series for x >= 20 via exact ODE coefficient recurrence.
    let inv_x = 1.0 / ax;
    let mut p0 = 1.0_f64;
    let mut q0 = 0.0_f64;
    let mut c_re = 1.0_f64;
    let mut c_im = 0.0_f64;

    let mut p1 = 1.0_f64;
    let mut q1 = 0.0_f64;
    let mut d_re = 1.0_f64;
    let mut d_im = 0.0_f64;

    for k in 0..18usize {
        // d_{k+1} = -i * ((2k+1)^2 - 4 nu^2) / (8 (k+1) x) * d_k
        let num0 = ((2 * k + 1) as f64).powi(2);
        let f0 = num0 * inv_x / (8.0 * ((k + 1) as f64));
        let next_c_re = c_im * f0;
        let next_c_im = -c_re * f0;
        c_re = next_c_re;
        c_im = next_c_im;
        if k % 2 == 0 {
            q0 += c_im;
        } else {
            p0 += c_re;
        }

        let num1 = num0 - 4.0;
        let f1 = num1 * inv_x / (8.0 * ((k + 1) as f64));
        let next_d_re = d_im * f1;
        let next_d_im = -d_re * f1;
        d_re = next_d_re;
        d_im = next_d_im;
        if k % 2 == 0 {
            q1 += d_im;
        } else {
            p1 += d_re;
        }
    }
    let scale = (2.0 / (PI * ax)).sqrt();
    let th0 = ax - 0.25 * PI;
    let th1 = ax - 0.75 * PI;
    let j0 = scale * (p0 * th0.cos() - q0 * th0.sin());
    let j1 = scale * (p1 * th1.cos() - q1 * th1.sin());
    (j0, sgn1 * j1)
}

/// Computes the latest diagonal even-column estimate from Wynn's $\epsilon$-algorithm.
fn wynn_epsilon_latest<S: Scalar>(s: &[S]) -> S {
    let n = s.len();
    if n == 0 {
        return S::ZERO;
    }
    if n < 3 {
        return s[n - 1];
    }
    let mut prev = vec![S::ZERO; n + 1];
    let mut curr = s.to_vec();
    let mut best = s[n - 1];
    for k in 1..n {
        let len = n - k;
        let mut next = vec![S::ZERO; len];
        let mut valid_even = k % 2 == 0;
        for i in 0..len {
            let diff = curr[i + 1] - curr[i];
            if diff.modulus_sq() <= 1.0e-300 {
                valid_even = false;
                break;
            }
            next[i] = prev[i + 1] + S::ONE / diff;
        }
        if !valid_even && len == 0 {
            break;
        }
        if k % 2 == 0 {
            if let Some(&val) = next.first() {
                if val.is_finite() {
                    best = val;
                } else {
                    break;
                }
            }
        }
        prev = curr;
        curr = next;
        if curr.len() < 2 {
            break;
        }
    }
    best
}

/// Computes Chebyshev expansion coefficients $c_0, \dots, c_N$ on `[-1, 1]` from function values
/// at Gauss-Lobatto nodes $x_j = \cos(\pi j / N)$.
fn cheb_lobatto_coeffs(vals: &[f64]) -> Vec<f64> {
    let n = vals.len() - 1;
    let nf = n as f64;
    let mut coeffs = vec![0.0_f64; n + 1];
    for k in 0..=n {
        let mut sum = 0.0_f64;
        for (j, &vj) in vals.iter().enumerate() {
            let wj = if j == 0 || j == n { 0.5 } else { 1.0 };
            sum += wj * vj * (PI * (k as f64) * (j as f64) / nf).cos();
        }
        let ck_scale = if k == 0 || k == n { 1.0 / nf } else { 2.0 / nf };
        coeffs[k] = ck_scale * sum;
    }
    coeffs
}

fn cheb_lobatto_coeffs_complex(vals: &[C64]) -> Vec<[f64; 2]> {
    let re: Vec<f64> = vals.iter().map(|v| v.re).collect();
    let im: Vec<f64> = vals.iter().map(|v| v.im).collect();
    let cr = cheb_lobatto_coeffs(&re);
    let ci = cheb_lobatto_coeffs(&im);
    cr.into_iter().zip(ci).map(|(r, i)| [r, i]).collect()
}

#[inline]
fn eval_cheb_clenshaw(coeffs: &[f64], xi: f64) -> f64 {
    let n = coeffs.len();
    if n == 0 {
        return 0.0;
    }
    let two_x = 2.0 * xi;
    let mut b1 = 0.0_f64;
    let mut b2 = 0.0_f64;
    for &c in coeffs[1..].iter().rev() {
        let b0 = c + two_x * b1 - b2;
        b2 = b1;
        b1 = b0;
    }
    coeffs[0] + xi * b1 - b2
}

#[inline]
fn eval_cheb_clenshaw_complex(coeffs: &[[f64; 2]], xi: f64) -> C64 {
    let n = coeffs.len();
    if n == 0 {
        return C64::new(0.0, 0.0);
    }
    let two_x = 2.0 * xi;
    let mut b1 = C64::new(0.0, 0.0);
    let mut b2 = C64::new(0.0, 0.0);
    for &[cr, ci] in coeffs[1..].iter().rev() {
        let b0 = C64::new(cr, ci) + b1.scale(two_x) - b2;
        b2 = b1;
        b1 = b0;
    }
    C64::new(coeffs[0][0], coeffs[0][1]) + b1.scale(xi) - b2
}

#[cfg(test)]
mod tests {
    use super::*;

    fn closed_form_3layer_images(
        rho: f64,
        eps_top: f64,
        eps_sub: f64,
        eps_bot: f64,
        t_sub: f64,
        grounded_backplane: bool,
    ) -> f64 {
        let eps_eff = 0.5 * (eps_top + eps_sub);
        let c0 = 1.0 / (4.0 * PI * EPS0 * eps_eff);
        let k21 = (eps_sub - eps_top) / (eps_sub + eps_top);
        let k23 = if grounded_backplane {
            -1.0
        } else {
            (eps_sub - eps_bot) / (eps_sub + eps_bot)
        };
        let scale = 2.0 * eps_sub / (eps_top + eps_sub);
        let mut s = 1.0 / rho;
        if t_sub.is_finite() && t_sub > 0.0 {
            let mut coeff = k23;
            for n in 1..=512 {
                if coeff.abs() < 1.0e-15 {
                    break;
                }
                let d_n = 2.0 * (n as f64) * t_sub;
                s += scale * coeff / rho.hypot(d_n);
                coeff *= k21 * k23;
            }
        }
        c0 * s
    }

    #[test]
    fn bessel_j0_j1_match_reference_values() {
        let cases = [
            (0.0, 1.0, 0.0),
            (1.0, 0.765_197_686_557_966_6, 0.440_050_585_744_933_5),
            (2.404_825_557_695_773, 0.0, 0.519_147_497_289_465_5),
            (10.0, -0.245_935_764_451_348_3, 0.043_472_746_168_861_44),
            (25.0, 0.096_266_783_275_958_07, -0.125_350_249_580_289_92),
            (100.0, 0.019_985_850_304_222_365, -0.077_145_352_014_112_27),
        ];
        for (x, j0_exp, j1_exp) in cases {
            let (j0, j1) = bessel_j0_j1(x);
            assert!(
                (j0 - j0_exp).abs() < 1.0e-13,
                "J0({x}): got {j0:.16e}, expected {j0_exp:.16e}"
            );
            assert!(
                (j1 - j1_exp).abs() < 1.0e-13,
                "J1({x}): got {j1:.16e}, expected {j1_exp:.16e}"
            );
        }
    }

    #[test]
    fn static_hankel_matches_closed_form_2layer_and_3layer_images() {
        // Test both grounded backplane and ungrounded 3-layer stack over wide rho span.
        let configs = [
            (1.0, 11.45, 1.0, 500.0e-6, false),
            (1.0, 11.45, 1.0, 500.0e-6, true),
            (1.0, 9.8, 3.9, 430.0e-6, false),
            (3.9, 11.45, 1.0, 250.0e-6, true),
        ];
        let rhos = [1.0e-6, 10.0e-6, 100.0e-6, 500.0e-6, 2.5e-3, 15.0e-3];

        for &(et, es, eb, t, gnd) in &configs {
            let stack = LayeredStack::three_layer(et, es, eb, t, gnd);
            let table = stack.static_green_table();
            for &rho in &rhos {
                let g_ref = closed_form_3layer_images(rho, et, es, eb, t, gnd);
                // Direct Hankel evaluation (bypassing fast image path!)
                let (_, g_sing, g_reg) =
                    stack.eval_static_green_hankel_parts::<f64>(rho, stack.z_sheet, stack.z_sheet);
                let g_hankel = g_sing + g_reg;
                let rel_hankel = (g_hankel - g_ref).abs() / g_ref;
                assert!(
                    rel_hankel < 1.0e-10,
                    "Hankel mismatch (et={et}, es={es}, eb={eb}, t={t}, gnd={gnd}, rho={rho}): got {g_hankel:.15e}, ref {g_ref:.15e}, rel {rel_hankel:.3e}"
                );
                let g_tab = table.eval_sheet(rho);
                let rel_tab = (g_tab - g_ref).abs() / g_ref;
                assert!(
                    rel_tab < 1.0e-10,
                    "Table mismatch (rho={rho}): got {g_tab:.15e}, ref {g_ref:.15e}, rel {rel_tab:.3e}"
                );
            }
        }
    }

    #[test]
    fn static_hankel_reciprocity_off_plane_and_pec_lid_walls() {
        // 5-layer stack with top + bottom PEC lids and multi-scale layer thicknesses (2 um oxide + 500 um Si)
        let stack = LayeredStack {
            layers: vec![
                DielectricLayer {
                    z0: -1.0e-3,
                    z1: -500.0e-6,
                    eps_r: 1.0,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(1),
                    name: "bot_vac".into(),
                },
                DielectricLayer {
                    z0: -500.0e-6,
                    z1: -2.0e-6,
                    eps_r: 11.45,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(2),
                    name: "si".into(),
                },
                DielectricLayer {
                    z0: -2.0e-6,
                    z1: 0.0,
                    eps_r: 3.9,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(3),
                    name: "sio2".into(),
                },
                DielectricLayer {
                    z0: 0.0,
                    z1: 5.0e-6,
                    eps_r: 9.8,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(4),
                    name: "alox".into(),
                },
                DielectricLayer {
                    z0: 5.0e-6,
                    z1: 1.5e-3,
                    eps_r: 1.0,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(5),
                    name: "top_vac".into(),
                },
            ],
            z_sheet: 0.0,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([-2.0e-3, 2.0e-3], [-2.0e-3, 2.0e-3])),
        };

        let table = stack.static_green_table();
        // Verify Chebyshev table matches direct Hankel to < 1e-11 on 5-layer stack with PEC lids
        for &rho in &[1.0e-7, 2.0e-6, 40.0e-6, 250.0e-6, 1.2e-3, 3.0e-3] {
            let g_tab = table.eval_sheet(rho);
            let g_dir = stack.eval_static_green(rho, 0.0, 0.0);
            let rel = (g_tab - g_dir).abs() / g_dir.max(1.0e-30);
            assert!(
                rel < 1.0e-11,
                "5-layer Chebyshev table rho={rho}: rel={rel:.3e}"
            );
        }

        // Verify exact reciprocity G(rho, z_a, z_b) == G(rho, z_b, z_a) across layers & near PEC walls
        let z_pairs = [
            (0.0, 0.4e-3),
            (0.0, -250.0e-6),
            (-999.0e-6, -998.0e-6), // near bottom PEC wall
            (1.499e-3, 1.498e-3),   // near top PEC lid
            (-200.0e-6, 800.0e-6),
        ];
        for &(za, zb) in &z_pairs {
            for &rho in &[5.0e-6, 200.0e-6, 1.5e-3] {
                let g_ab = stack.eval_static_green(rho, za, zb);
                let g_ba = stack.eval_static_green(rho, zb, za);
                assert!(
                    g_ab > 0.0 && g_ab.is_finite(),
                    "G({rho}, {za}, {zb}) = {g_ab}"
                );
                assert!(
                    (g_ab - g_ba).abs() <= 1.0e-13 * g_ab,
                    "reciprocity ({za}, {zb}) at rho={rho}: {g_ab} vs {g_ba}"
                );
            }
        }

        // PEC boundary condition: G == 0 identically on bottom_pec and top_pec
        assert_eq!(stack.eval_static_green(100.0e-6, -1.0e-3, 0.0), 0.0);
        assert_eq!(stack.eval_static_green(100.0e-6, 1.5e-3, 0.0), 0.0);
    }

    #[test]
    fn static_green_parallel_plate_closed_form_sum_and_complex_loss() {
        // Homogeneous parallel-plate PEC box [0, d] with eps_r = 4.0:
        // exact image series G(rho; z, z') = 1/(4*pi*eps0*eps) sum_{n=-inf}^inf (1/R_{n+} - 1/R_{n-}).
        let d = 1.0e-3;
        let eps = 4.0;
        let z_s = 0.35e-3;
        let z_o = 0.72e-3;
        let stack = LayeredStack {
            layers: vec![DielectricLayer {
                z0: 0.0,
                z1: d,
                eps_r: eps,
                mu_r: 1.0,
                tan_delta: 1.0e-3,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(1),
                name: "diel".into(),
            }],
            z_sheet: z_s,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: None,
        };

        // Exact exponentially convergent parallel-plate modal Bessel K_0 series:
        // G(rho; zo, zs) = 1/(pi*eps0*eps*d) sum_{m=1}^inf sin(m*pi*zo/d)*sin(m*pi*zs/d)*K_0(m*pi*rho/d).
        let k0_exact = |x: f64| -> f64 {
            let t_max = (40.0_f64 / x.max(1.0e-8)).acosh().min(14.0);
            let n_steps = 256usize;
            let dt = t_max / (n_steps as f64);
            let mut sum = 0.5 * (-x).exp();
            for i in 1..n_steps {
                let t = (i as f64) * dt;
                sum += (-x * t.cosh()).exp();
            }
            sum * dt
        };
        let exact_pp = |rho: f64, zo: f64, zs: f64| -> f64 {
            let mut s = 0.0;
            for m in 1..=2500 {
                let x = (m as f64) * PI * rho / d;
                if x > 40.0 {
                    break;
                }
                s += ((m as f64) * PI * zo / d).sin()
                    * ((m as f64) * PI * zs / d).sin()
                    * k0_exact(x);
            }
            s / (PI * EPS0 * eps * d)
        };

        for &(zo, zs) in &[(z_s, z_s), (z_o, z_s)] {
            for &rho in &[10.0e-6, 200.0e-6, 800.0e-6] {
                let g_got = stack.eval_static_green(rho, zo, zs);
                let g_ref = exact_pp(rho, zo, zs);
                assert!(
                    (g_got - g_ref).abs() < 1.0e-10 * g_ref,
                    "parallel plate ({zo}, {zs}) rho={rho}: got {g_got:.14e}, ref {g_ref:.14e}"
                );

                // In homogeneous lossy dielectric with tan_delta, G_complex == G_real / (1 - i * tan_delta).
                let g_c = stack.eval_static_green_complex(rho, zo, zs);
                let g_c_ref = C64::new(g_ref, 0.0) / C64::new(1.0, -1.0e-3);
                assert!(
                    (g_c - g_c_ref).norm() < 1.0e-10 * g_c_ref.norm(),
                    "complex loss mismatch: got {g_c:?}, ref {g_c_ref:?}"
                );
                assert!(
                    g_c.im > 0.0,
                    "1/eps_tilde has Im > 0 under exp(+i omega t): {g_c:?}"
                );
            }
        }
    }

    #[test]
    fn dynamic_te_tm_cascade_matches_closed_form_box_resonance_roots() {
        // Closed PEC rectangular cavity [0, a] x [0, b] x [0, d] with 1 and 2 layers:
        let a = 20.0e-3;
        let b = 12.0e-3;
        let h1 = 0.5e-3;
        let h2 = 3.5e-3;
        let eps1 = 11.45;
        let eps2 = 1.0;

        // 1) Homogeneous box: exact TE_101 and TM_110 roots
        let d = h1 + h2;
        let hom_stack = LayeredStack {
            layers: vec![DielectricLayer {
                z0: 0.0,
                z1: d,
                eps_r: 2.2,
                mu_r: 1.0,
                tan_delta: 0.0,
                sigma: 0.0,
                eps_tensor: None,
                label: Some(1),
                name: "ptfe".into(),
            }],
            z_sheet: 1.3e-3,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([0.0, a], [0.0, b])),
        };
        let kt_te101 = PI / a;
        let f_te101 =
            (C0 / (2.0 * 2.2_f64.sqrt())) * ((1.0 / a).powi(2) + (1.0 / d).powi(2)).sqrt();
        let imp_te = hom_stack.spectral_te_tm_impedances(kt_te101, 2.0 * PI * f_te101);
        assert!(
            imp_te.te_det.norm() < 1.0e-11,
            "TE101 dispersion det: {:?}",
            imp_te.te_det
        );
        assert!(
            imp_te.y_te.norm() < 1.0e-11,
            "TE101 y_te: {:?}",
            imp_te.y_te
        );

        let kt_tm110 = ((PI / a).powi(2) + (PI / b).powi(2)).sqrt();
        let f_tm110 =
            (C0 / (2.0 * 2.2_f64.sqrt())) * ((1.0 / a).powi(2) + (1.0 / b).powi(2)).sqrt();
        let imp_tm = hom_stack.spectral_te_tm_impedances(kt_tm110, 2.0 * PI * f_tm110);
        assert!(
            imp_tm.tm_det.norm() < 1.0e-11,
            "TM110 cutoff dispersion det (kz == 0!): {:?}",
            imp_tm.tm_det
        );

        // 2) Two-layer Si/vacuum box: compare TE_101 / TM_110 root of y_te / y_tm against exact transcendental equation
        let two_stack = LayeredStack {
            layers: vec![
                DielectricLayer {
                    z0: 0.0,
                    z1: h1,
                    eps_r: eps1,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(1),
                    name: "si".into(),
                },
                DielectricLayer {
                    z0: h1,
                    z1: h1 + h2,
                    eps_r: eps2,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(2),
                    name: "vac".into(),
                },
            ],
            z_sheet: h1,
            bottom_pec: true,
            top_pec: true,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: Some(([0.0, a], [0.0, b])),
        };

        // Bisect first TE_101 root in [30 GHz, 38 GHz]
        let f_root_te = bisect_imag_root(30.0e9, 38.0e9, |f| {
            two_stack
                .spectral_te_tm_impedances(kt_te101, 2.0 * PI * f)
                .te_det
                .im
        });
        let k0_te = 2.0 * PI * f_root_te / C0;
        let kz1 = (k0_te * k0_te * eps1 - kt_te101 * kt_te101).sqrt();
        let kz2 = branch_kz(C64::new(k0_te * k0_te * eps2 - kt_te101 * kt_te101, 0.0));
        // Exact TE dispersion: kz1 * cot(kz1 * h1) + kz2 * cot(kz2 * h2) = 0
        let te_res = (C64::new(kz1 * (kz1 * h1).cos(), 0.0) * (kz2 * h2).sin()
            + kz2 * (kz2 * h2).cos() * (kz1 * h1).sin())
        .norm();
        assert!(
            te_res < 1.0e-10,
            "2-layer TE_101 root f={:.6e} Hz transcendental residual={te_res:.3e}",
            f_root_te
        );

        // Bisect first TM_110 root in [10 GHz, 18 GHz]
        let f_root_tm = bisect_imag_root(10.0e9, 18.0e9, |f| {
            two_stack
                .spectral_te_tm_impedances(kt_tm110, 2.0 * PI * f)
                .tm_det
                .im
        });
        let k0_tm = 2.0 * PI * f_root_tm / C0;
        let kz1_tm = branch_kz(C64::new(k0_tm * k0_tm * eps1 - kt_tm110 * kt_tm110, 0.0));
        let kz2_tm = branch_kz(C64::new(k0_tm * k0_tm * eps2 - kt_tm110 * kt_tm110, 0.0));
        // Exact TM dispersion: (eps1 / kz1) * cot(kz1 * h1) + (eps2 / kz2) * cot(kz2 * h2) = 0
        let tm_res = ((kz1_tm * h1).cos() * kz2_tm * (kz2_tm * h2).sin() * eps1
            + (kz2_tm * h2).cos() * kz1_tm * (kz1_tm * h1).sin() * eps2)
            .norm();
        assert!(
            tm_res < 1.0e-10,
            "2-layer TM_110 root f={:.6e} Hz transcendental residual={tm_res:.3e}",
            f_root_tm
        );

        // Static limit of g_phi as omega -> 0 matches spectral_static_green!
        let kt_test = 1500.0;
        let omega_low = 2.0 * PI * 1.0; // 1 Hz (quasi-static)
        let imp_qs = two_stack.spectral_te_tm_impedances(kt_test, omega_low);
        let g_stat = two_stack.spectral_static_green(kt_test, h1, h1);
        assert!(
            (imp_qs.g_phi.re - g_stat).abs() / g_stat < 1.0e-10,
            "quasi-static g_phi limit: {} vs {g_stat}",
            imp_qs.g_phi.re
        );
    }

    #[test]
    fn multiscale_nanometer_oxide_and_table_determinism() {
        // 2 nm oxide passivation layer on 500 um Si substrate with air above (aspect ratio 2.5e5)
        let stack = LayeredStack {
            layers: vec![
                DielectricLayer {
                    z0: -500.0e-6,
                    z1: -2.0e-9,
                    eps_r: 11.45,
                    mu_r: 1.0,
                    tan_delta: 2.0e-5,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(1),
                    name: "si".into(),
                },
                DielectricLayer {
                    z0: -2.0e-9,
                    z1: 0.0,
                    eps_r: 3.9,
                    mu_r: 1.0,
                    tan_delta: 1.0e-3,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(2),
                    name: "oxide".into(),
                },
                DielectricLayer {
                    z0: 0.0,
                    z1: 2.0e-3,
                    eps_r: 1.0,
                    mu_r: 1.0,
                    tan_delta: 0.0,
                    sigma: 0.0,
                    eps_tensor: None,
                    label: Some(3),
                    name: "air".into(),
                },
            ],
            z_sheet: 0.0,
            bottom_pec: true,
            top_pec: false,
            bot_eps_r: 1.0,
            bot_tan_delta: 0.0,
            bot_sigma: 0.0,
            top_eps_r: 1.0,
            top_tan_delta: 0.0,
            top_sigma: 0.0,
            top_eps_tensor: None,
            bot_eps_tensor: None,
            box_bounds: None,
        };
        let t1 = stack.static_green_table();
        let t2 = stack.static_green_table();
        for &rho in &[0.5e-9, 5.0e-9, 100.0e-9, 10.0e-6, 100.0e-6, 1.0e-3] {
            let g1 = t1.eval_sheet(rho);
            let g2 = t2.eval_sheet(rho);
            let g_dir = stack.eval_static_green(rho, 0.0, 0.0);
            assert_eq!(g1.to_bits(), g2.to_bits(), "0-ULP determinism at rho={rho}");
            assert!(
                (g1 - g_dir).abs() < 1.0e-10 * g_dir,
                "multiscale table vs direct at rho={rho}: {g1:.12e} vs {g_dir:.12e}"
            );
            let gc = t1.eval_sheet_complex(rho);
            assert!(gc.re > 0.0 && gc.im > 0.0 && gc.is_finite());
        }
        // At rho = 100 um >> 2 nm, the thin oxide barely shifts G compared to bare Si+grounded backplane!
        let bare = LayeredStack::three_layer(1.0, 11.45, 1.0, 500.0e-6, true);
        let g_ox = stack.eval_static_green(100.0e-6, 0.0, 0.0);
        let g_bare = bare.eval_static_green(100.0e-6, 0.0, 0.0);
        assert!(
            (g_ox - g_bare).abs() / g_bare < 1.0e-3,
            "2 nm oxide at 100 um should match bare Si within 0.1%: ox={g_ox:.6e}, bare={g_bare:.6e}"
        );
    }

    fn bisect_imag_root<F: Fn(f64) -> f64>(mut a: f64, mut b: f64, f: F) -> f64 {
        let mut fa = f(a);
        let fb = f(b);
        assert!(
            fa * fb <= 0.0,
            "bisect bracket [{a}, {b}] has same sign: {fa}, {fb}"
        );
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            let fm = f(m);
            if fm == 0.0 || (b - a) <= 1.0e-14 * m {
                return m;
            }
            if fa * fm <= 0.0 {
                b = m;
            } else {
                a = m;
                fa = fm;
            }
        }
        0.5 * (a + b)
    }
}
