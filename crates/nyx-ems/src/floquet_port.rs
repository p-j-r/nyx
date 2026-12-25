// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Floquet diffraction ports (`diffraction_port`, FR-36, ADR 138) on the planar faces of a transversely Floquet-periodic unit cell.
//!
//! On a port face with outward normal $\hat{\mathbf{n}}$, area $A$ and rectangular lattice $(\Lambda_1, \Lambda_2)$ the tangential field
//! is expanded in orthonormal Rayleigh-Floquet harmonics
//! $$\mathbf{e}_{mn}^{\sigma}(\mathbf{r}_t) = \hat{\mathbf{u}}_{mn}^{\sigma}\,\frac{e^{-i\mathbf{k}_{t,mn}\cdot(\mathbf{r}-\mathbf{r}_0)}}{\sqrt{A}},\qquad
//! \mathbf{k}_{t,mn} = \mathbf{k}_{t,0} + 2\pi\Big(\tfrac{m}{\Lambda_1}, \tfrac{n}{\Lambda_2}\Big),$$
//! with $\hat{\mathbf{u}}^{\text{TM}} = \mathbf{k}_t/|\mathbf{k}_t|$ and $\hat{\mathbf{u}}^{\text{TE}} = \hat{\mathbf{a}}_n\times\hat{\mathbf{u}}^{\text{TM}}$
//! ($\hat{\mathbf{a}}_n$ the positive coordinate axis normal to the face, shared by both ports of a cell). The Bloch vector
//! $\mathbf{k}_{t,0}$ follows from the Floquet phases of the periodic pairs ($\mathbf{k}_{t,0}\cdot\mathbf{s} = \varphi$ for a pair shifted
//! by $\mathbf{s}$). For an outgoing harmonic ($e^{-i\beta\zeta}$ along $\hat{\mathbf{n}}$, $\beta = \sqrt{k^2-|\mathbf{k}_t|^2}$, $\operatorname{Im}\beta\le 0$)
//! the exact Dirichlet-to-Neumann map is $\hat{\mathbf{n}}\times\mu_r^{-1}\nabla\times\mathbf{E} = \gamma\,\mathbf{E}_t$ with
//! $\gamma^{\text{TE}} = i\beta/\mu_r$ and $\gamma^{\text{TM}} = i k^2/(\beta\mu_r)$; the port adds the rank-one terms
//! $\gamma_h(\omega)\,\mathbf{c}_h\bar{\mathbf{c}}_h^{T}$ ($\mathbf{c}_h = \int_\Gamma \mathbf{e}_h\cdot\boldsymbol{\psi}\,dS$) to the curl-curl operator,
//! and an incident harmonic of amplitude $a$ adds $2\gamma_h a\,\mathbf{c}_h$ to the right-hand side. The modal admittance is
//! $Y_h = \gamma_h/(i\omega\mu_0)$; propagating harmonics are the driven-port channels of the S-matrix (unit-power waves,
//! $|S_{pq}|^2$ = diffraction efficiency), evanescent harmonics only enter the DtN operator.

use crate::cavity::{basis3_keyed, Ned3};
use crate::ibc::{sorted3, MU0};
use crate::mixed_ops::MixedCellMaterials;
use crate::modes::C0;
use crate::problem::{DiffractionPortBc, Problem, Study};
use femcore::fem::{build_face_to_cell_3d, geometry};
use femcore::linalg::csr::{c, C};
use femcore::props::CellRef;
use nyx_physics::{Discretisation, DrivenPortData};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// One Rayleigh-Floquet harmonic of a diffraction port.
#[derive(Clone, Debug)]
pub struct FloquetHarmonic {
    pub m: i32,
    pub n: i32,
    /// `true` for TE (`E_t` perpendicular to `k_t`), `false` for TM.
    pub te: bool,
    /// Transverse wavevector in the port's `(axis_1, axis_2)` coordinates (1/m).
    pub kt: [f64; 2],
    /// Unit tangential polarization vector in 3D.
    pub u_hat: [f64; 3],
    /// Drive functional `c_h = int e_h . psi dS` on full Nedelec DOFs (sparse `(dof, value)`, sorted by dof).
    pub c_full: Vec<(usize, C)>,
}

/// One assembled diffraction port.
#[derive(Clone, Debug)]
pub struct AssembledFloquetPort {
    pub bc: DiffractionPortBc,
    /// Outward unit normal.
    pub n_out: [f64; 3],
    /// Coordinate axis normal to the face and the two transverse axes.
    pub axis_n: usize,
    pub axes_t: [usize; 2],
    /// Rectangular lattice constants along `axes_t` (m) and port area (m^2).
    pub lattice: [f64; 2],
    pub area: f64,
    /// Phase origin of the harmonics (minimum corner of the face).
    pub origin: [f64; 3],
    /// Complex relative permittivity $\varepsilon_r = \varepsilon' - i\varepsilon''$ (`exp(+i omega t)` convention) and permeability of the homogeneous port medium.
    pub eps_r: C,
    pub mu_r: f64,
    /// Bloch transverse wavevector from the periodic phases (1/m).
    pub kt0: [f64; 2],
    pub harmonics: Vec<FloquetHarmonic>,
}

impl AssembledFloquetPort {
    /// Port-medium wavenumber $k(\omega) = \omega\sqrt{\varepsilon_r\mu_r}/c_0$ (with $\operatorname{Im} k \le 0$).
    #[inline]
    pub fn k(&self, omega: f64) -> C {
        let mut n = (self.eps_r * self.mu_r).sqrt();
        if n.im > 0.0 || (n.im == 0.0 && n.re < 0.0) {
            n = -n;
        }
        n * (omega / C0)
    }

    /// $(\beta, \beta', \beta'')$ of harmonic `h` at `omega` ($\operatorname{Im}\beta \le 0$; guarded away from the Wood anomaly).
    pub fn beta(&self, h: usize, omega: f64) -> (C, C, C) {
        let hm = &self.harmonics[h];
        let mut n = (self.eps_r * self.mu_r).sqrt();
        if n.im > 0.0 || (n.im == 0.0 && n.re < 0.0) {
            n = -n;
        }
        let k = n * (omega / C0);
        let dk = n / C0;
        let kt2 = hm.kt[0] * hm.kt[0] + hm.kt[1] * hm.kt[1];
        let b2 = k * k - c(kt2, 0.0);
        let floor = 1e-9 * k.norm().max(1e-300);
        let mut beta = b2.sqrt();
        if beta.im > 0.0 || (beta.im == 0.0 && beta.re < 0.0) {
            beta = -beta;
        }
        if beta.norm() < floor {
            beta = if b2.re >= 0.0 { c(floor, 0.0) } else { c(0.0, -floor) };
        }
        let dbeta = (k * dk) / beta;
        let d2beta = (dk * dk - dbeta * dbeta) / beta;
        (beta, dbeta, d2beta)
    }

    /// Whether harmonic `h` propagates at `omega` (above cutoff with positive real modal admittance).
    #[inline]
    pub fn propagating(&self, h: usize, omega: f64) -> bool {
        let hm = &self.harmonics[h];
        let k = self.k(omega);
        let kt2 = hm.kt[0] * hm.kt[0] + hm.kt[1] * hm.kt[1];
        (k * k).re - kt2 > 1e-10 * k.norm_sqr() && self.admittance(h, omega).re > 0.0
    }

    /// DtN coefficient $(\gamma_h, \gamma_h', \gamma_h'')$ at `omega`.
    pub fn gamma(&self, h: usize, omega: f64) -> (C, C, C) {
        let (b, b1, b2) = self.beta(h, omega);
        let i = c(0.0, 1.0);
        let inv_mu = 1.0 / self.mu_r;
        if self.harmonics[h].te {
            (i * b * inv_mu, i * b1 * inv_mu, i * b2 * inv_mu)
        } else {
            // gamma = i (eps_r / c^2) omega^2 / beta
            let s = self.eps_r / (C0 * C0);
            let w = c(omega, 0.0);
            let r0 = w * w / b;
            let r1 = w * 2.0 / b - w * w * b1 / (b * b);
            let r2 =
                c(2.0, 0.0) / b - w * b1 * 4.0 / (b * b) + w * w * b1 * b1 * 2.0 / (b * b * b) - w * w * b2 / (b * b);
            (i * r0 * s, i * r1 * s, i * r2 * s)
        }
    }

    /// Modal admittance $Y_h = \gamma_h / (i\omega\mu_0)$ (S).
    #[inline]
    pub fn admittance(&self, h: usize, omega: f64) -> C {
        self.gamma(h, omega).0 / c(0.0, omega * MU0)
    }

    /// Power-wave excitation multiplier $g = 2\gamma_h\sqrt{2/\operatorname{Re}Y_h}$ and its derivatives wrt real `omega` (zero when evanescent).
    pub fn excitation(&self, h: usize, omega: f64) -> (f64, C, C, C) {
        if !self.propagating(h, omega) {
            return (f64::INFINITY, c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
        }
        let (g0, g1, g2) = self.gamma(h, omega);
        let iw = c(0.0, omega * MU0);
        let iw2 = c(0.0, omega * omega * MU0);
        let iw3 = c(0.0, omega * omega * omega * MU0);
        let y0 = g0 / iw;
        let y1 = (g1 * omega - g0) / iw2;
        let y2 = (g2 * (omega * omega) - g1 * (2.0 * omega) + g0 * 2.0) / iw3;
        let u = y0.re.max(1e-300);
        let u1 = y1.re;
        let u2 = y2.re;
        // q(omega) = sqrt(2 / Re Y_h(omega)) = sqrt(2) * u^(-1/2)
        let q0 = (2.0 / u).sqrt();
        let q1 = -0.5 * q0 * u1 / u;
        let q2 = q0 * (-0.5 * u2 / u + 0.75 * (u1 / u) * (u1 / u));
        let ex0 = g0 * (2.0 * q0);
        let ex1 = (g1 * q0 + g0 * q1) * 2.0;
        let ex2 = (g2 * q0 + g1 * (2.0 * q1) + g0 * q2) * 2.0;
        // 1 W peak-phasor convention: z_wave = 1 / Re Y_h
        (1.0 / u, ex0, ex1, ex2)
    }

    /// Name of the channel of harmonic `h` (`port:(m,n)TE`).
    pub fn channel_name(&self, h: usize) -> String {
        let hm = &self.harmonics[h];
        format!("{}:({},{}){}", self.bc.name, hm.m, hm.n, if hm.te { "TE" } else { "TM" })
    }
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}
#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// Degree-4 Dunavant rule on 4 congruent sub-triangles (24 points): barycentric points and weights summing to 1.
fn face_rule() -> Vec<([f64; 3], f64)> {
    let base = femcore::fem::quad_rule(2, 4);
    let subs: [[[f64; 3]; 3]; 4] = [
        [[1.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5]],
        [[0.5, 0.5, 0.0], [0.0, 1.0, 0.0], [0.0, 0.5, 0.5]],
        [[0.5, 0.0, 0.5], [0.0, 0.5, 0.5], [0.0, 0.0, 1.0]],
        [[0.5, 0.5, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5]],
    ];
    let mut out = Vec::with_capacity(4 * base.w.len());
    for s in &subs {
        for q in 0..base.w.len() {
            let l = &base.lam[q];
            let mut b = [0.0; 3];
            for k in 0..3 {
                b[k] = l[0] * s[0][k] + l[1] * s[1][k] + l[2] * s[2][k];
            }
            out.push((b, 0.25 * base.w[q]));
        }
    }
    out
}

/// Assembles every `diffraction_port` of `ports` on a straight-faced simplex mesh.
///
/// `periodic_shifts` are the `(shift vector, phase)` pairs of the Floquet-periodic boundaries (`k_t0 . shift = phase`);
/// `eps`, `mur` are the real cell permittivity tensors and permeabilities; `f_max` sets the automatic order truncation.
#[allow(clippy::too_many_arguments)]
pub fn assemble_floquet_ports_3d(
    mesh: &Discretisation,
    ned: &Ned3,
    ports: &[DiffractionPortBc],
    pec_labels: &[i32],
    periodic_shifts: &[([f64; 3], f64)],
    eps: &[[[f64; 3]; 3]],
    eps_im: &[[[f64; 3]; 3]],
    mur: &[f64],
    f_max: f64,
) -> Result<Vec<AssembledFloquetPort>, String> {
    assemble_floquet_ports_3d_ref(
        mesh,
        ned,
        ports,
        pec_labels,
        periodic_shifts,
        CellRef::Slice(eps),
        CellRef::Slice(eps_im),
        CellRef::Slice(mur),
        f_max,
    )
}

struct PortFaceGeom {
    tris: Vec<[u32; 3]>,
    cells: Vec<usize>,
    n_out: [f64; 3],
    axis_n: usize,
    axes_t: [usize; 2],
    lattice: [f64; 2],
    area: f64,
    origin: [f64; 3],
    eps_r: C,
    mu_r: f64,
}

fn extract_port_face_geom(
    mesh: &Discretisation,
    face_to_cell: &BTreeMap<[u32; 3], (usize, [usize; 3])>,
    bc: &DiffractionPortBc,
    pec_labels: &[i32],
    eps: CellRef<'_, [[f64; 3]; 3]>,
    eps_im: CellRef<'_, [[f64; 3]; 3]>,
    mur: CellRef<'_, f64>,
) -> Result<PortFaceGeom, String> {
    let mut tris = Vec::new();
    let mut seen = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        let l = mesh.facet_labels[f];
        if !bc.labels.contains(&l) || pec_labels.contains(&l) {
            continue;
        }
        let fv = mesh.facet(f);
        let key = sorted3(fv[0], fv[1], fv[2]);
        if seen.insert(key) {
            tris.push(key);
        }
    }
    if tris.is_empty() {
        return Err(format!("diffraction_port '{}' selects no boundary triangles", bc.name));
    }
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    let mut n_acc = [0.0; 3];
    let mut area = 0.0;
    let mut eps_vals = Vec::with_capacity(tris.len());
    let mut cells = Vec::with_capacity(tris.len());
    for &t in &tris {
        let &(ci, _) = face_to_cell
            .get(&t)
            .ok_or_else(|| format!("diffraction_port '{}': facet {t:?} has no adjacent tetrahedron", bc.name))?;
        if mesh.cell_is_curved(ci) {
            return Err(format!("diffraction_port '{}' does not support curved adjacent cells", bc.name));
        }
        let p: Vec<[f64; 3]> = t
            .iter()
            .map(|&v| {
                let q = mesh.point(v as usize);
                [q[0], q[1], q[2]]
            })
            .collect();
        for q in &p {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
        let cv = mesh.cell(ci);
        let opp = cv.iter().find(|v| !t.contains(v)).copied().unwrap_or(cv[0]);
        let po = mesh.point(opp as usize);
        let mut nr = cross3(sub3(p[1], p[0]), sub3(p[2], p[0]));
        if dot3(nr, sub3(p[0], [po[0], po[1], po[2]])) < 0.0 {
            nr = [-nr[0], -nr[1], -nr[2]];
        }
        let a2 = dot3(nr, nr).sqrt();
        area += 0.5 * a2;
        for k in 0..3 {
            n_acc[k] += 0.5 * nr[k];
        }
        eps_vals.push((
            *eps.get_cell(&mesh.cell_labels, ci),
            *eps_im.get_cell(&mesh.cell_labels, ci),
            *mur.get_cell(&mesh.cell_labels, ci),
        ));
        cells.push(ci);
    }
    let nl = dot3(n_acc, n_acc).sqrt();
    if nl <= 0.0 {
        return Err(format!("diffraction_port '{}' has a zero net normal", bc.name));
    }
    let n_out = [n_acc[0] / nl, n_acc[1] / nl, n_acc[2] / nl];
    let axis_n = (0..3).max_by(|&a, &b| n_out[a].abs().total_cmp(&n_out[b].abs())).unwrap_or(2);
    if n_out[axis_n].abs() < 1.0 - 1e-9
        || (hi[axis_n] - lo[axis_n]).abs() > 1e-9 * (hi[0] - lo[0]).abs().max(hi[1] - lo[1]).max(hi[2] - lo[2])
    {
        return Err(format!("diffraction_port '{}' must be a planar face normal to a coordinate axis", bc.name));
    }
    let axes_t = match axis_n {
        0 => [1, 2],
        1 => [2, 0],
        _ => [0, 1],
    };
    let lattice = [hi[axes_t[0]] - lo[axes_t[0]], hi[axes_t[1]] - lo[axes_t[1]]];
    if !(lattice[0] > 0.0 && lattice[1] > 0.0) {
        return Err(format!("diffraction_port '{}' has a degenerate lattice {lattice:?}", bc.name));
    }
    if (area - lattice[0] * lattice[1]).abs() > 1e-6 * lattice[0] * lattice[1] {
        return Err(format!(
            "diffraction_port '{}' must cover the full rectangular unit-cell face (area {area:.6e} vs lattice {:.6e})",
            bc.name,
            lattice[0] * lattice[1]
        ));
    }
    let (e0, ei0, m0) = eps_vals[0];
    let eps_re = e0[axes_t[0]][axes_t[0]];
    let eps_im_loss = ei0[axes_t[0]][axes_t[0]];
    for (e, ei, m) in &eps_vals {
        let iso_re = (0..3).all(|a| {
            (0..3).all(|b| (e[a][b] - if a == b { eps_re } else { 0.0 }).abs() <= 1e-9 * eps_re.abs().max(1.0))
        });
        let iso_im = (0..3).all(|a| {
            (0..3).all(|b| {
                (ei[a][b] - if a == b { eps_im_loss } else { 0.0 }).abs()
                    <= 1e-9 * eps_im_loss.abs().max(eps_re.abs()).max(1.0)
            })
        });
        if !iso_re || !iso_im || (m - m0).abs() > 1e-9 {
            return Err(format!(
                "diffraction_port '{}' requires a homogeneous, isotropic medium adjacent to the port face",
                bc.name
            ));
        }
    }
    if m0 <= 0.0 || (eps_re <= 0.0 && eps_im_loss <= 0.0) {
        return Err(format!("diffraction_port '{}' needs a valid passive port-medium eps_r and mu_r > 0", bc.name));
    }
    Ok(PortFaceGeom {
        tris,
        cells,
        n_out,
        axis_n,
        axes_t,
        lattice,
        area,
        origin: lo,
        eps_r: c(eps_re, -eps_im_loss),
        mu_r: m0,
    })
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_floquet_ports_3d_ref(
    mesh: &Discretisation,
    ned: &Ned3,
    ports: &[DiffractionPortBc],
    pec_labels: &[i32],
    periodic_shifts: &[([f64; 3], f64)],
    eps: CellRef<'_, [[f64; 3]; 3]>,
    eps_im: CellRef<'_, [[f64; 3]; 3]>,
    mur: CellRef<'_, f64>,
    f_max: f64,
) -> Result<Vec<AssembledFloquetPort>, String> {
    if ports.is_empty() {
        return Ok(Vec::new());
    }
    if periodic_shifts.is_empty() {
        return Err(
            "diffraction_port requires transverse Floquet-periodic boundary pairs ('periodic') on the unit cell".into(),
        );
    }
    let geo = geometry(mesh);
    let face_to_cell = build_face_to_cell_3d(mesh);
    let rule = face_rule();
    let n_dofs = ned.n_dofs();
    let mut out = Vec::with_capacity(ports.len());
    for bc in ports {
        let PortFaceGeom { tris, cells, n_out, axis_n, axes_t, lattice, area, origin, eps_r, mu_r: m0 } =
            extract_port_face_geom(mesh, &face_to_cell, bc, pec_labels, eps, eps_im, mur)?;
        // ---- Bloch vector from the periodic phases (least squares on k_t . s_t = phase)
        let (mut a11, mut a12, mut a22, mut r1, mut r2) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for (s, ph) in periodic_shifts {
            let (s1, s2) = (s[axes_t[0]], s[axes_t[1]]);
            if s[axis_n].abs() > 1e-9 * (s1.abs() + s2.abs()) {
                continue;
            }
            a11 += s1 * s1;
            a12 += s1 * s2;
            a22 += s2 * s2;
            r1 += s1 * ph;
            r2 += s2 * ph;
        }
        let det = a11 * a22 - a12 * a12;
        let kt0 = if det.abs() > 1e-30 * (a11 * a22).max(1e-300) {
            [(a22 * r1 - a12 * r2) / det, (a11 * r2 - a12 * r1) / det]
        } else if a11 > 0.0 {
            [r1 / a11, 0.0]
        } else if a22 > 0.0 {
            [0.0, r2 / a22]
        } else {
            return Err(format!("diffraction_port '{}': no periodic pair is transverse to the port face", bc.name));
        };
        // ---- harmonic set
        let k_max = 2.0 * PI * f_max * (eps_r.norm() * m0).sqrt() / C0;
        let auto = |lat: f64, kt: f64| -> i32 { (((k_max + kt.abs()) * lat / (2.0 * PI)).floor() as i32 + 1).max(1) };
        let m_max = bc.m_max.unwrap_or_else(|| auto(lattice[0], kt0[0])).max(0);
        let n_max = bc.n_max.unwrap_or_else(|| auto(lattice[1], kt0[1])).max(0);
        if (2 * m_max + 1) * (2 * n_max + 1) > 2500 {
            return Err(format!("diffraction_port '{}': too many Floquet harmonics ({m_max}, {n_max})", bc.name));
        }
        let a_n = {
            let mut v = [0.0; 3];
            v[axis_n] = 1.0;
            v
        };
        let e1 = {
            let mut v = [0.0; 3];
            v[axes_t[0]] = 1.0;
            v
        };
        let inv_sqrt_a = 1.0 / area.sqrt();
        // Tangential traces of the port triangles at the face rule: (dofs, weights, positions, psi)
        let mut traces = Vec::with_capacity(tris.len());
        let (mut w, mut cu) = (Vec::new(), Vec::new());
        for (&t, &ci) in tris.iter().zip(&cells) {
            let v = mesh.cell(ci);
            let mut lf = [0usize; 3];
            for (k, &tv) in t.iter().enumerate() {
                lf[k] = v.iter().position(|&cv| cv == tv).ok_or("diffraction_port: triangle vertex not in its cell")?;
            }
            let bnd = ned.boundary_dofs(mesh, t);
            let cd = ned.cell_dofs(ci);
            let slots: Vec<usize> = bnd
                .iter()
                .map(|gd| {
                    cd.iter()
                        .position(|&d| d as usize == *gd)
                        .ok_or("diffraction_port: boundary dof not in its cell".to_string())
                })
                .collect::<Result<_, _>>()?;
            let gid = ned.key_pairs(mesh, ci);
            let mut gs = [[0.0; 3]; 4];
            for b in 0..4 {
                for k in 0..3 {
                    gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                }
            }
            let p: Vec<[f64; 3]> = t
                .iter()
                .map(|&vv| {
                    let q = mesh.point(vv as usize);
                    [q[0], q[1], q[2]]
                })
                .collect();
            let tri_area = 0.5
                * dot3(cross3(sub3(p[1], p[0]), sub3(p[2], p[0])), cross3(sub3(p[1], p[0]), sub3(p[2], p[0]))).sqrt();
            let mut pts = Vec::with_capacity(rule.len());
            for (b3, wq) in &rule {
                let mut lam4 = [0.0; 4];
                for k in 0..3 {
                    lam4[lf[k]] = b3[k];
                }
                basis3_keyed(ned.order, &lam4, &gs, &gid, &mut w, &mut cu);
                let x = [
                    b3[0] * p[0][0] + b3[1] * p[1][0] + b3[2] * p[2][0],
                    b3[0] * p[0][1] + b3[1] * p[1][1] + b3[2] * p[2][1],
                    b3[0] * p[0][2] + b3[1] * p[1][2] + b3[2] * p[2][2],
                ];
                let psi: Vec<[f64; 3]> = slots
                    .iter()
                    .map(|&s| {
                        let ws = w[s];
                        let wn = ws[axis_n];
                        let mut r = ws;
                        r[axis_n] -= wn;
                        r
                    })
                    .collect();
                pts.push((wq * tri_area, x, psi));
            }
            traces.push((bnd, pts));
        }
        let mut harmonics = Vec::new();
        for m in -m_max..=m_max {
            for n in -n_max..=n_max {
                let kt = [kt0[0] + 2.0 * PI * m as f64 / lattice[0], kt0[1] + 2.0 * PI * n as f64 / lattice[1]];
                let ktn = (kt[0] * kt[0] + kt[1] * kt[1]).sqrt();
                let tm_hat = if ktn > 1e-12 * k_max.max(1e-300) {
                    let mut v = [0.0; 3];
                    v[axes_t[0]] = kt[0] / ktn;
                    v[axes_t[1]] = kt[1] / ktn;
                    v
                } else {
                    e1
                };
                let te_hat = cross3(a_n, tm_hat);
                let mut kt3 = [0.0; 3];
                kt3[axes_t[0]] = kt[0];
                kt3[axes_t[1]] = kt[1];
                for (te, u_hat) in [(true, te_hat), (false, tm_hat)] {
                    let mut acc: std::collections::BTreeMap<usize, C> = std::collections::BTreeMap::new();
                    for (bnd, pts) in &traces {
                        for (wq, x, psi) in pts {
                            let ph = -dot3(kt3, sub3(*x, origin));
                            let e = c(ph.cos(), ph.sin()) * (inv_sqrt_a * wq);
                            for (s, &d) in bnd.iter().enumerate() {
                                let val = dot3(psi[s], u_hat);
                                if val != 0.0 {
                                    *acc.entry(d).or_insert(c(0.0, 0.0)) += e * val;
                                }
                            }
                        }
                    }
                    let c_full: Vec<(usize, C)> = acc.into_iter().filter(|(d, _)| *d < n_dofs).collect();
                    harmonics.push(FloquetHarmonic { m, n, te, kt, u_hat, c_full });
                }
            }
        }
        out.push(AssembledFloquetPort {
            bc: bc.clone(),
            n_out,
            axis_n,
            axes_t,
            lattice,
            area,
            origin,
            eps_r,
            mu_r: m0,
            kt0,
            harmonics,
        });
    }
    Ok(out)
}

/// One scan angle / frequency / polarization sample of Floquet active reflection $\Gamma_{\text{active}}(\theta, \phi)$
/// (`FR-G-5`).
///
/// Metrics follow phased-array conventions for uniform unit-cell excitation:
/// - `active_reflection_mag`: $|S_{00}|$
/// - `active_reflection_db`: $20\log_{10}(\max(|S_{00}|, 10^{-15}))$ (dB)
/// - `scan_vswr`: $(1 + |S_{00}|) / (1 - |S_{00}|)$ (capped cleanly as $|S_{00}| \to 1$ so JSON stays finite)
/// - `scan_loss_db`: $-10\log_{10}(\max(1 - |S_{00}|^2, 10^{-15}))$ (dB scan mismatch loss, $\ge 0$)
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ActiveReflectionPoint {
    pub theta_deg: f64,
    pub phi_deg: f64,
    pub freq_hz: f64,
    pub s00_re: f64,
    pub s00_im: f64,
    pub active_reflection_mag: f64,
    pub active_reflection_db: f64,
    pub scan_vswr: f64,
    pub scan_loss_db: f64,
    pub te_tm: String,
}

/// Computes Floquet Bloch phase shifts $\varphi_i = \mathbf{k}_t \cdot \mathbf{s}_i$ (rad) for each periodic pair shift
/// $\mathbf{s}_i$ given scan angles `(theta_deg, phi_deg)`, frequency `freq_hz`, port tangential axes `axes_t`, and
/// port exterior medium relative permittivity `eps_r_out` and permeability `mu_r_out` (`FR-G-5`).
pub fn compute_bloch_scan_phases(
    periodic_shifts: &[[f64; 3]],
    axes_t: [usize; 2],
    theta_deg: f64,
    phi_deg: f64,
    freq_hz: f64,
    eps_r_out: f64,
    mu_r_out: f64,
) -> Result<Vec<f64>, String> {
    if axes_t[0] >= 3 || axes_t[1] >= 3 || axes_t[0] == axes_t[1] {
        return Err(format!("invalid tangential port axes {axes_t:?}"));
    }
    if !theta_deg.is_finite() || !(-180.0..=180.0).contains(&theta_deg) || !phi_deg.is_finite() {
        return Err(format!("invalid scan angle (theta_deg={theta_deg}, phi_deg={phi_deg})"));
    }
    if !freq_hz.is_finite() || freq_hz <= 0.0 {
        return Err(format!("frequency must be positive and finite (got {freq_hz})"));
    }
    if !eps_r_out.is_finite() || eps_r_out <= 0.0 || !mu_r_out.is_finite() || mu_r_out <= 0.0 {
        return Err(format!(
            "exterior port medium must have positive finite eps_r and mu_r (got eps_r={eps_r_out}, mu_r={mu_r_out})"
        ));
    }
    let k_out = (2.0 * PI * freq_hz / C0) * (eps_r_out * mu_r_out).sqrt();
    let th = theta_deg.to_radians();
    let ph = phi_deg.to_radians();
    let mut kt3 = [0.0; 3];
    kt3[axes_t[0]] = k_out * th.sin() * ph.cos();
    kt3[axes_t[1]] = k_out * th.sin() * ph.sin();
    Ok(periodic_shifts.iter().map(|&s| dot3(kt3, s)).collect())
}

/// Converts a complex active reflection coefficient $S_{00} = s_{00,\text{re}} + i s_{00,\text{im}}$ into an
/// [`ActiveReflectionPoint`] (`FR-G-5`).
pub fn active_reflection_from_s(
    theta_deg: f64,
    phi_deg: f64,
    freq_hz: f64,
    s00_re: f64,
    s00_im: f64,
    te_tm: impl Into<String>,
) -> ActiveReflectionPoint {
    let mag = s00_re.hypot(s00_im);
    let active_reflection_db = 20.0 * mag.max(1e-15).log10();
    let mag_vswr = mag.min(1.0 - 1e-12);
    let scan_vswr = (1.0 + mag_vswr) / (1.0 - mag_vswr);
    let trans_power = (1.0 - mag * mag).clamp(1e-15, 1.0);
    let scan_loss_db = -10.0 * trans_power.log10();
    ActiveReflectionPoint {
        theta_deg,
        phi_deg,
        freq_hz,
        s00_re,
        s00_im,
        active_reflection_mag: mag,
        active_reflection_db,
        scan_vswr,
        scan_loss_db,
        te_tm: te_tm.into(),
    }
}

fn infer_periodic_axes_t(periodic_shifts: &[[f64; 3]]) -> [usize; 2] {
    let mut span = [0.0_f64; 3];
    for s in periodic_shifts {
        for k in 0..3 {
            span[k] = span[k].max(s[k].abs());
        }
    }
    let axis_n = (0..3).min_by(|&a, &b| span[a].total_cmp(&span[b])).unwrap_or(2);
    match axis_n {
        0 => [1, 2],
        1 => [2, 0],
        _ => [0, 1],
    }
}

fn infer_channel_pol(channel: &str) -> String {
    if channel.ends_with("TE") {
        "TE".into()
    } else if channel.ends_with("TM") {
        "TM".into()
    } else {
        "PORT".into()
    }
}

fn resolve_active_channels(
    ports: &[String],
    diffraction_ports: &[DiffractionPortBc],
    port_name: Option<&str>,
) -> Result<Vec<(usize, String)>, String> {
    let fundamental_for = |prefix: &str| -> Vec<(usize, String)> {
        let mut found = Vec::new();
        for pol in ["TE", "TM"] {
            let target = format!("{prefix}:(0,0){pol}");
            if let Some(idx) = ports.iter().position(|p| p == &target) {
                found.push((idx, pol.into()));
            }
        }
        found
    };
    if let Some(name) = port_name {
        if let Some(idx) = ports.iter().position(|p| p == name) {
            return Ok(vec![(idx, infer_channel_pol(name))]);
        }
        let fund = fundamental_for(name);
        if !fund.is_empty() {
            return Ok(fund);
        }
        let pref = format!("{name}:");
        let prefixed: Vec<(usize, String)> = ports
            .iter()
            .enumerate()
            .filter(|(_, p)| p.starts_with(&pref))
            .map(|(i, p)| (i, infer_channel_pol(p)))
            .collect();
        if !prefixed.is_empty() {
            return Ok(prefixed);
        }
        return Err(format!("active reflection port '{name}' not found among driven channels {ports:?}"));
    }
    if let Some(dp) = diffraction_ports.first() {
        let fund = fundamental_for(&dp.name);
        if !fund.is_empty() {
            return Ok(fund);
        }
    }
    for (idx, p) in ports.iter().enumerate() {
        if p.ends_with(":(0,0)TE") || p.ends_with(":(0,0)TM") {
            let prefix = p.split(':').next().unwrap_or(p);
            let fund = fundamental_for(prefix);
            if !fund.is_empty() {
                return Ok(fund);
            }
            return Ok(vec![(idx, infer_channel_pol(p))]);
        }
    }
    if let Some(first) = ports.first() {
        return Ok(vec![(0, infer_channel_pol(first))]);
    }
    Err("driven solve produced no S-parameter port channels for active reflection extraction".into())
}

fn push_active_points_from_data(
    out: &mut Vec<ActiveReflectionPoint>,
    data: &DrivenPortData,
    diffraction_ports: &[DiffractionPortBc],
    port_name: Option<&str>,
    theta: f64,
    phi: f64,
) -> Result<(), String> {
    let channels = resolve_active_channels(&data.ports, diffraction_ports, port_name)?;
    for (fi, &f_hz) in data.freqs_hz.iter().enumerate() {
        for &(idx, ref pol) in &channels {
            let [re, im] = data.s_matrix[fi][idx][idx];
            out.push(active_reflection_from_s(theta, phi, f_hz, re, im, pol.as_str()));
        }
    }
    Ok(())
}

/// Sweeps Floquet active reflection over explicit `(theta_deg, phi_deg)` angle pairs (`FR-G-5`).
pub fn sweep_active_reflection_pairs(
    mesh: &Discretisation,
    base_problem: &Problem,
    angles_theta_phi_deg: &[(f64, f64)],
    port_name: Option<&str>,
) -> Result<Vec<ActiveReflectionPoint>, String> {
    if mesh.dim != 3 {
        return Err("active reflection sweep requires a 3D mesh".into());
    }
    if angles_theta_phi_deg.is_empty() {
        return Err("sweep_active_reflection requires at least one scan angle".into());
    }
    if base_problem.periodic.is_empty() {
        return Err("active reflection sweep requires Floquet 'periodic' boundary pairs on the unit cell".into());
    }
    let Study::Driven { f_min, f_max, n_points, ref freqs_hz, ref solver, blr_tol, .. } = base_problem.study else {
        return Err("sweep_active_reflection requires Study::Driven".into());
    };
    let freqs: Vec<f64> = if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
        fs.clone()
    } else if n_points <= 1 {
        vec![f_min]
    } else {
        (0..n_points).map(|i| f_min + (f_max - f_min) * (i as f64) / ((n_points - 1) as f64)).collect()
    };
    if freqs.is_empty() || freqs.iter().any(|f| !f.is_finite() || *f <= 0.0) {
        return Err("sweep_active_reflection requires positive finite driven frequencies".into());
    }

    let mut periodic_shifts = Vec::with_capacity(base_problem.periodic.len());
    for p in &base_problem.periodic {
        let m = femcore::periodic::match_vertices(mesh, p)?;
        let s = |k: usize| m.shift.get(k).copied().unwrap_or(0.0);
        periodic_shifts.push([s(0), s(1), s(2)]);
    }

    let chosen_dp = port_name
        .and_then(|name| {
            let root = name.split(':').next().unwrap_or(name);
            base_problem.diffraction_ports.iter().find(|dp| dp.name == name || dp.name == root)
        })
        .or_else(|| base_problem.diffraction_ports.first());

    let (axes_t, eps_r_out, mu_r_out) = if let Some(dp) = chosen_dp {
        let mats = MixedCellMaterials::from_simplex_3d(mesh, base_problem)?;
        let face_to_cell = build_face_to_cell_3d(mesh);
        let geom = extract_port_face_geom(
            mesh,
            &face_to_cell,
            dp,
            &base_problem.pec,
            mats.eps_phys_re.as_ref(),
            mats.eps_phys_im.as_ref(),
            mats.mur_phys.as_ref(),
        )?;
        if !(geom.eps_r.re > 0.0 && geom.eps_r.re.is_finite()) {
            return Err(format!("diffraction_port '{}' needs positive Re(eps_r) for scan phase calculation", dp.name));
        }
        (geom.axes_t, geom.eps_r.re, geom.mu_r)
    } else {
        (infer_periodic_axes_t(&periodic_shifts), 1.0, 1.0)
    };

    let mut out = Vec::with_capacity(angles_theta_phi_deg.len() * freqs.len() * 2);
    for &(theta, phi) in angles_theta_phi_deg {
        if theta.abs() <= 1e-12 {
            // Broadside (sin(theta) == 0): Bloch phase shift is zero across all frequencies, so one sweep suffices.
            let phases =
                compute_bloch_scan_phases(&periodic_shifts, axes_t, theta, phi, freqs[0], eps_r_out, mu_r_out)?;
            let mut prob = base_problem.clone();
            for (p, ph) in prob.periodic.iter_mut().zip(&phases) {
                p.phase = *ph;
            }
            let res = crate::driven::solve_driven(mesh, &prob)?;
            let data = DrivenPortData::of(&res)
                .ok_or_else(|| "driven solve produced no DrivenPortData for active reflection".to_string())?;
            push_active_points_from_data(&mut out, &data, &prob.diffraction_ports, port_name, theta, phi)?;
        } else {
            // Oblique scan: fixed (theta, phi) implies frequency-dependent Bloch phase k_t(omega) . s.
            for &f_hz in &freqs {
                let phases =
                    compute_bloch_scan_phases(&periodic_shifts, axes_t, theta, phi, f_hz, eps_r_out, mu_r_out)?;
                let mut prob = base_problem.clone();
                for (p, ph) in prob.periodic.iter_mut().zip(&phases) {
                    p.phase = *ph;
                }
                prob.study = Study::Driven {
                    f_min: f_hz,
                    f_max: f_hz,
                    n_points: 1,
                    freqs_hz: Some(vec![f_hz]),
                    prom_tol: None,
                    max_hdm_solves: 1,
                    strict_prom_tol: false,
                    seed_freqs_hz: Vec::new(),
                    store_fields_at: Vec::new(),
                    solver: solver.clone(),
                    blr_tol,
                    sweep_mode: "auto".into(),
                    aaa_tol: 1e-3,
                };
                let res = crate::driven::solve_driven(mesh, &prob)?;
                let data = DrivenPortData::of(&res)
                    .ok_or_else(|| "driven solve produced no DrivenPortData for active reflection".to_string())?;
                push_active_points_from_data(&mut out, &data, &prob.diffraction_ports, port_name, theta, phi)?;
            }
        }
    }
    Ok(out)
}

/// Sweeps Floquet active reflection over the Cartesian grid of scan angles `phi_deg x theta_deg` (`FR-G-5`).
pub fn sweep_active_reflection(
    mesh: &Discretisation,
    base_problem: &Problem,
    theta_deg: &[f64],
    phi_deg: &[f64],
    port_name: Option<&str>,
) -> Result<Vec<ActiveReflectionPoint>, String> {
    if theta_deg.is_empty() || phi_deg.is_empty() {
        return Err("sweep_active_reflection requires non-empty theta_deg and phi_deg slices".into());
    }
    let mut angles = Vec::with_capacity(theta_deg.len() * phi_deg.len());
    for &phi in phi_deg {
        for &theta in theta_deg {
            angles.push((theta, phi));
        }
    }
    sweep_active_reflection_pairs(mesh, base_problem, &angles, port_name)
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::fixtures::brick_tet;
    use femcore::props::Periodic;

    #[test]
    fn bloch_scan_phases_and_active_reflection_metrics_match_theory() {
        let freq = 10.0e9;
        let a = 0.015;
        let k0 = 2.0 * PI * freq / C0;
        let shifts = [[a, 0.0, 0.0], [0.0, a, 0.0]];

        let p_e = compute_bloch_scan_phases(&shifts, [0, 1], 30.0, 0.0, freq, 1.0, 1.0).unwrap();
        assert!((p_e[0] - k0 * 0.5 * a).abs() < 1e-12);
        assert!(p_e[1].abs() < 1e-12);

        let p_h = compute_bloch_scan_phases(&shifts, [0, 1], 30.0, 90.0, freq, 2.25, 1.0).unwrap();
        assert!(p_h[0].abs() < 1e-12);
        assert!((p_h[1] - 1.5 * k0 * 0.5 * a).abs() < 1e-12);

        assert!(compute_bloch_scan_phases(&shifts, [0, 0], 0.0, 0.0, freq, 1.0, 1.0).is_err());
        assert!(compute_bloch_scan_phases(&shifts, [0, 1], 0.0, 0.0, 0.0, 1.0, 1.0).is_err());
        assert!(compute_bloch_scan_phases(&shifts, [0, 1], 0.0, 0.0, freq, 0.0, 1.0).is_err());

        let pt = active_reflection_from_s(30.0, 0.0, freq, 0.3, 0.4, "TE");
        assert!((pt.active_reflection_mag - 0.5).abs() < 1e-12);
        assert!((pt.active_reflection_db - 20.0 * 0.5_f64.log10()).abs() < 1e-12);
        assert!((pt.scan_vswr - 3.0).abs() < 1e-12);
        assert!((pt.scan_loss_db - (-10.0 * 0.75_f64.log10())).abs() < 1e-12);
        assert_eq!(pt.te_tm, "TE");

        let blind = active_reflection_from_s(60.0, 0.0, freq, 1.0, 0.0, "TM");
        assert!(blind.scan_vswr.is_finite() && blind.scan_loss_db.is_finite());
        assert!(serde_json::to_string(&blind).is_ok());
    }

    #[test]
    fn sweep_active_reflection_computes_oblique_floquet_scan_on_unit_cell() {
        let freq = 10.0e9;
        let lam = C0 / freq;
        // Sub-wavelength pitch a = 0.4 * lam keeps only the (0,0) Floquet order propagating through theta = 30 deg.
        let a = 0.4 * lam;
        let h = 0.6 * lam;
        let xs = [0.0, 0.5 * a, a];
        let zs = [0.0, h / 3.0, 2.0 * h / 3.0, h];
        let mut mesh = femcore::adapt::work::simplex_from_adapt(&brick_tet(&xs, &xs, &zs));
        for ci in 0..mesh.n_cells() {
            let cv = mesh.cell(ci);
            let zc = cv.iter().map(|&v| mesh.point(v as usize)[2]).sum::<f64>() / 4.0;
            if zc > zs[1] && zc < zs[2] {
                mesh.cell_labels[ci] = 2;
            }
        }

        let study = Study::Driven {
            f_min: freq,
            f_max: freq,
            n_points: 1,
            freqs_hz: Some(vec![freq]),
            prom_tol: None,
            max_hdm_solves: 4,
            strict_prom_tol: false,
            seed_freqs_hz: Vec::new(),
            store_fields_at: Vec::new(),
            solver: "auto".into(),
            blr_tol: 1e-6,
            sweep_mode: "auto".into(),
            aaa_tol: 1e-3,
        };
        let mut prob = Problem::new(study, 2);
        prob.materials.set(1, "eps_r", 1.0);
        prob.materials.set(2, "eps_r", 4.0);
        prob.periodic.push(Periodic { source: vec![1], dest: vec![2], phase: 0.0 });
        prob.periodic.push(Periodic { source: vec![3], dest: vec![4], phase: 0.0 });
        prob.diffraction_ports.push(DiffractionPortBc {
            labels: vec![5],
            name: "bot".into(),
            m_max: None,
            n_max: None,
        });
        prob.diffraction_ports.push(DiffractionPortBc {
            labels: vec![6],
            name: "top".into(),
            m_max: None,
            n_max: None,
        });

        let pts = sweep_active_reflection(&mesh, &prob, &[0.0, 30.0], &[0.0], Some("top")).unwrap();
        assert_eq!(pts.len(), 4, "expected 2 angles x (TE, TM), got {pts:?}");
        for pt in &pts {
            assert!(pt.active_reflection_mag > 0.01 && pt.active_reflection_mag < 1.0, "{pt:?}");
            assert!(pt.scan_vswr > 1.0 && pt.scan_vswr.is_finite(), "{pt:?}");
            assert!(pt.scan_loss_db > 0.0 && pt.scan_loss_db.is_finite(), "{pt:?}");
            assert!(pt.te_tm == "TE" || pt.te_tm == "TM");
        }
        assert_eq!(pts[0].theta_deg, 0.0);
        assert_eq!(pts[0].te_tm, "TE");
        assert_eq!(pts[1].theta_deg, 0.0);
        assert_eq!(pts[1].te_tm, "TM");
        assert_eq!(pts[2].theta_deg, 30.0);
        assert_eq!(pts[2].te_tm, "TE");
        assert_eq!(pts[3].theta_deg, 30.0);
        assert_eq!(pts[3].te_tm, "TM");
        // For eps_r=4 dielectric slab in E-plane scan below Brewster angle, TE reflection rises while TM falls.
        assert!(pts[2].active_reflection_mag > pts[0].active_reflection_mag, "{pts:?}");
        assert!(pts[3].active_reflection_mag < pts[1].active_reflection_mag, "{pts:?}");
    }
}
