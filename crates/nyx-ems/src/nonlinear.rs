// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Frequency-domain nonlinear optics solvers (`Study::NonlinearDriven` and `Study::NonlinearModes`, ADR 143):
//!
//! 1. **Single-tone $\chi^{(3)}$ Kerr + TPA + FCA/FCD Harmonic Balance FEM (`process = "chi3"`)**:
//!    - Solves the real $2N_{\text{red}} \times 2N_{\text{red}}$ split $(\operatorname{Re}\hat{\mathbf{y}}, \operatorname{Im}\hat{\mathbf{y}})$
//!      curl-curl system
//!      $$\hat{\mathbf{F}}(\hat{\mathbf{y}}, \alpha) = \hat{\mathbf{A}}(\omega)\hat{\mathbf{y}} - k_0^2 \hat{\mathbf{g}}_{\text{NL}}(\hat{\mathbf{y}}) - \alpha \hat{\mathbf{b}}_{\text{ref}} = \mathbf{0}$$
//!      with full cross-polarization vector Kerr susceptibility
//!      $\mathbf{P}^{(3,\text{Kerr})}(\omega) = \varepsilon_0\big[A(\mathbf{E}\cdot\mathbf{E}^*)\mathbf{E} + \frac{1}{2}B(\mathbf{E}\cdot\mathbf{E})\mathbf{E}^*\big]$
//!      (plus rotated cubic `m-3m` anisotropy), two-photon absorption $\beta_{\text{TPA}}$, and steady-state
//!      TPA-generated free-carrier dispersion/absorption $N_c(\mathbf{E}) = \frac{\tau_c \beta_{\text{TPA}}}{2\hbar\omega} I(\mathbf{E})^2$.
//!    - Exact Wirtinger Fréchet Jacobian $\mathbf{J} = \partial\hat{\mathbf{F}}/\partial(\operatorname{Re}\hat{\mathbf{y}}, \operatorname{Im}\hat{\mathbf{y}})$
//!      reusing a single static CSR symbolic analysis across `femcore::linalg::snes::newton` (or `snes::jfnk`).
//!    - Supports both monotonic `power_ramp` continuation and bordered $(2N_{\text{red}} + 1)$ Keller
//!      **pseudo-arclength continuation** (`continuation = "arclength"`) tracing S-shaped optical bistability
//!      curves cleanly across upper and lower saddle-node turning points.
//!
//! 2. **Two-tone $\chi^{(3)}$ Cross-Phase Modulation (`process = "chi3_xpm"`)**:
//!    - Coupled $(\omega_1, \omega_2)$ Harmonic Balance FEM capturing both co-polarized ($2 n_2 I_1$) and
//!      orthogonally polarized ($\frac{2}{3} n_2 I_1$) Maker–Terhune cross-phase modulation and two-photon cross-absorption.
//!
//! 3. **Multi-Harmonic $\chi^{(2)}$ Coupled-Wave FEM (`process = "shg" | "sfg" | "dfg" | "opa"`)**:
//!    - Degenerate second-harmonic generation ($\omega_2 = 2\omega_1$) and 3-wave mixing ($\omega_3 = \omega_1 + \omega_2$)
//!      with chromatically dispersive `[optical]` evaluation at each harmonic $\lambda_m = c_0 / f_m$,
//!      Gauss-quadrature quasi-phase-matching (`QpmSpec::poling_sign_at`), fast `undepleted` sequential solves,
//!      and exact `depleted` coupled Newton (`snes::newton` / `snes::jfnk`) satisfying discrete Manley–Rowe
//!      photon-flux conservation to solver tolerance.
//!
//! 4. **2D Cross-Section Nonlinear Eigenmodes (`Study::NonlinearModes`)**:
//!    - Full-vectorial waveguide nonlinear parameter $\gamma$ ($\text{W}^{-1}\text{m}^{-1}$), effective nonlinear
//!      mode area $A_{\text{eff}}$ ($\text{m}^2$), TPA figure of merit, and fixed-power bordered Newton continuation
//!      computing power-dependent complex effective index $n_{\text{eff}}(P)$ on $(\mathbf{e}_t, \tilde{\boldsymbol{\phi}}, \beta)$.

use crate::cavity::{basis3_keyed, safe_curved_jacobian};
use crate::driven::{assemble_emw_driven, DrivenAssembly};
use crate::ibc::{EPS0, MU0};
use crate::modes::C0;
use crate::modes_complex::{
    assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp, cell_field_lagrange_space, classify_mode_class,
    eval_cvec3_at_quad, find_complex_e_cell_fields, find_complex_h_cell_fields, mode_fields_complex_cells,
    read_mode_freq_hz, solution_neff_c, solve_mode_pairs_complex, ModeAssemblyC, ModesC, WaveguideModeClass,
};
use crate::problem::{Problem, Study};
use femcore::edge::{cell_data, edge_basis, tri_g};
use femcore::fem::{geometry, quad_rule, shape, CurvedTet};
use femcore::fem_mixed::{lagrange_nloc, lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace};
use femcore::fields::{local_bary, node_average, CellFields};
use femcore::linalg::csr::{c, CCsr, RCsr, C};
use femcore::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver, SingularRecovery};
use femcore::linalg::ksp::{Gmres, GmresOptions, PcSide, Tolerances};
use femcore::linalg::linop::{FnOperator, Preconditioner};
use femcore::linalg::snes::{jfnk, newton, JfnkOptions, LineSearch, NewtonOptions};
use femcore::linalg::vecops;
use femcore::material::{Chi3, Library, QpmSpec, HBAR};
use femcore::optical::{cell_materials, EpsC, MuC};
use nyx_physics::{
    cell_fields_of, discretise_mixed, Ctx, Discretisation, DrivenPortData, Field, LabelResolver, Mesh, Physics,
    ProblemSpec, Scalar, Solution, SolveResult,
};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::time::Instant;

/// Allowed choices for `Study::NonlinearDriven` `process`.
pub const NONLINEAR_PROCESS_CHOICES: [&str; 7] = ["auto", "chi3", "chi3_xpm", "shg", "sfg", "dfg", "opa"];

/// Allowed choices for `Study::NonlinearDriven` `continuation`.
pub const NONLINEAR_CONTINUATION_CHOICES: [&str; 2] = ["power_ramp", "arclength"];

/// Allowed choices for `Study::NonlinearDriven` `coupling`.
pub const CHI2_COUPLING_CHOICES: [&str; 2] = ["depleted", "undepleted"];

/// Allowed choices for `Study::NonlinearDriven` `nl_solver`.
pub const NONLINEAR_SOLVER_CHOICES: [&str; 2] = ["newton", "jfnk"];

/// Nonlinear optical process solved by `Study::NonlinearDriven`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NonlinearProcess {
    #[default]
    Auto,
    Chi3,
    Chi3Xpm,
    Shg,
    Sfg,
    Dfg,
    Opa,
}

impl NonlinearProcess {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "auto" | "" => Ok(Self::Auto),
            "chi3" => Ok(Self::Chi3),
            "chi3_xpm" => Ok(Self::Chi3Xpm),
            "shg" => Ok(Self::Shg),
            "sfg" => Ok(Self::Sfg),
            "dfg" => Ok(Self::Dfg),
            "opa" => Ok(Self::Opa),
            other => {
                Err(format!("unknown nonlinear process '{other}' (expected one of {NONLINEAR_PROCESS_CHOICES:?})"))
            }
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Chi3 => "chi3",
            Self::Chi3Xpm => "chi3_xpm",
            Self::Shg => "shg",
            Self::Sfg => "sfg",
            Self::Dfg => "dfg",
            Self::Opa => "opa",
        }
    }
}

/// Continuation strategy for `Study::NonlinearDriven`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NonlinearContinuation {
    #[default]
    PowerRamp,
    Arclength,
}

impl NonlinearContinuation {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "power_ramp" | "" => Ok(Self::PowerRamp),
            "arclength" => Ok(Self::Arclength),
            other => {
                Err(format!("unknown continuation '{other}' (expected one of {NONLINEAR_CONTINUATION_CHOICES:?})"))
            }
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::PowerRamp => "power_ramp",
            Self::Arclength => "arclength",
        }
    }
}

/// Depleted vs undepleted coupling mode for multi-harmonic $\chi^{(2)}$ and XPM solves.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Chi2CouplingMode {
    #[default]
    Depleted,
    Undepleted,
}

impl Chi2CouplingMode {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "depleted" | "" => Ok(Self::Depleted),
            "undepleted" => Ok(Self::Undepleted),
            other => Err(format!("unknown coupling '{other}' (expected one of {CHI2_COUPLING_CHOICES:?})")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Depleted => "depleted",
            Self::Undepleted => "undepleted",
        }
    }
}

/// Nonlinear algebraic solver backend (`snes::newton` vs preconditioned `snes::jfnk`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum NonlinearSolverKind {
    #[default]
    Newton,
    Jfnk,
}

impl NonlinearSolverKind {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "newton" | "" => Ok(Self::Newton),
            "jfnk" => Ok(Self::Jfnk),
            other => Err(format!("unknown nl_solver '{other}' (expected one of {NONLINEAR_SOLVER_CHOICES:?})")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Newton => "newton",
            Self::Jfnk => "jfnk",
        }
    }
}

/// Typed parameters of `Study::NonlinearDriven` (`"nonlinear_driven"`).
#[derive(Clone, Debug, PartialEq)]
pub struct NonlinearDrivenSpec {
    pub process: NonlinearProcess,
    /// Primary pump frequency $f_1 = \omega_1 / (2\pi)$ in Hz.
    pub freq: f64,
    /// Optional second frequency $f_2$ in Hz for `sfg` ($\omega_3 = \omega_1 + \omega_2$), `dfg`/`opa` ($\omega_1, \omega_2$ with pump $\omega_3 = \omega_1 + \omega_2$), or `chi3_xpm`.
    pub freq_2: f64,
    /// Nominal input pump power $P_{\text{in}}$ in Watts (used when `powers_w` is empty and `n_steps == 1`).
    pub power_w: f64,
    /// Optional explicit sequence of input powers in Watts for `power_ramp` sweeps.
    pub powers_w: Vec<f64>,
    /// Minimum sweep power in Watts when `n_steps > 1` and `powers_w` is empty.
    pub power_min_w: f64,
    /// Maximum sweep power in Watts (or target power ceiling for `arclength` continuation).
    pub power_max_w: f64,
    /// Number of power steps for `power_ramp` when `powers_w` is empty (default `1`).
    pub n_steps: usize,
    /// 0-based driven port index receiving the primary pump (default `0`).
    pub drive_port: usize,
    /// Optional per-port incident powers (W) at $\omega_1$ overriding `power_w` on `drive_port` (scaled proportionally during sweeps).
    pub port_powers_w: Vec<f64>,
    /// Optional per-port incident phases (rad) at $\omega_1$.
    pub port_phases_rad: Vec<f64>,
    /// Secondary/signal input power $P_2$ in Watts for `sfg`, `dfg`, `opa`, or `chi3_xpm`.
    pub signal_power_w: f64,
    /// 0-based port index for the secondary/signal wave (default `0`).
    pub signal_port: usize,
    /// Secondary/signal input phase in radians.
    pub signal_phase_rad: f64,
    pub continuation: NonlinearContinuation,
    pub coupling: Chi2CouplingMode,
    pub nl_solver: NonlinearSolverKind,
    pub rtol: f64,
    pub max_it: usize,
    /// Dimensionless initial pseudo-arclength step $\Delta s$ (default `0.08`).
    pub arclength_ds: f64,
    /// Maximum number of pseudo-arclength continuation steps (default `240`).
    pub arclength_max_steps: usize,
}

impl Default for NonlinearDrivenSpec {
    fn default() -> Self {
        Self {
            process: NonlinearProcess::Auto,
            freq: 1.934_144_89e14,
            freq_2: 0.0,
            power_w: 1.0,
            powers_w: Vec::new(),
            power_min_w: 0.0,
            power_max_w: 0.0,
            n_steps: 1,
            drive_port: 0,
            port_powers_w: Vec::new(),
            port_phases_rad: Vec::new(),
            signal_power_w: 0.0,
            signal_port: 0,
            signal_phase_rad: 0.0,
            continuation: NonlinearContinuation::PowerRamp,
            coupling: Chi2CouplingMode::Depleted,
            nl_solver: NonlinearSolverKind::Newton,
            rtol: 1e-10,
            max_it: 40,
            arclength_ds: 0.08,
            arclength_max_steps: 240,
        }
    }
}

impl NonlinearDrivenSpec {
    pub fn is_finite(&self) -> bool {
        self.freq.is_finite()
            && self.freq_2.is_finite()
            && self.power_w.is_finite()
            && self.power_min_w.is_finite()
            && self.power_max_w.is_finite()
            && self.signal_power_w.is_finite()
            && self.signal_phase_rad.is_finite()
            && self.rtol.is_finite()
            && self.arclength_ds.is_finite()
            && self.powers_w.iter().all(|v| v.is_finite())
            && self.port_powers_w.iter().all(|v| v.is_finite())
            && self.port_phases_rad.iter().all(|v| v.is_finite())
    }
}

/// Typed parameters of `Study::NonlinearModes` (`"nonlinear_modes"`).
#[derive(Clone, Debug, PartialEq)]
pub struct NonlinearModesSpec {
    pub freq: f64,
    pub n_target: f64,
    pub evanescent: bool,
    /// 1-based mode index from the linear eigensolve to track across optical power `P` (default `1`).
    pub mode_index: usize,
    /// Single target optical power $P$ in Watts when `powers_w` is empty (default `1.0` W).
    pub power_w: f64,
    /// Optional sequence of guided optical powers $P_k \ge 0$ in Watts for continuation.
    pub powers_w: Vec<f64>,
    pub rtol: f64,
    pub max_it: usize,
}

impl Default for NonlinearModesSpec {
    fn default() -> Self {
        Self {
            freq: 1.934_144_89e14,
            n_target: 1.8,
            evanescent: false,
            mode_index: 1,
            power_w: 1.0,
            powers_w: Vec::new(),
            rtol: 1e-10,
            max_it: 30,
        }
    }
}

impl NonlinearModesSpec {
    pub fn is_finite(&self) -> bool {
        self.freq.is_finite()
            && self.n_target.is_finite()
            && self.power_w.is_finite()
            && self.rtol.is_finite()
            && self.powers_w.iter().all(|v| v.is_finite())
    }
}

// =============================================================================================
// Pre-rotated per-domain nonlinear constitutive data & CSR fast-update pattern
// =============================================================================================

#[derive(Clone, Debug)]
struct DomainChi2Data {
    /// Global-frame rank-3 $d^{\text{glob}}_{ijk}$ ($\text{m/V}$, symmetric in `(j, k)`).
    d_rank3: [[[f64; 3]; 3]; 3],
    qpm: QpmSpec,
}

#[derive(Clone, Debug)]
struct DomainChi3Data {
    chi3: Chi3,
    n0: f64,
    euler_deg: [f64; 3],
    has_cubic: bool,
    a_mt: f64,
    b_mt: f64,
    rank4_glob: [[[[f64; 3]; 3]; 3]; 3],
}

/// Precomputed cell basis evaluations at Gauss quadrature points for fast deterministic assembly.
#[derive(Clone, Debug)]
struct TetQuadPoint3d {
    wq_vol: f64,
    pos: [f64; 3],
    w_basis: Vec<[f64; 3]>,
}

#[derive(Clone, Debug)]
struct ActiveCell3d {
    dom: i32,
    /// Reduced DOF index (`usize::MAX` if fixed PEC) and complex Floquet*Ruiz factor `d_ruiz[r] * ratio[full_dof]` per local basis slot.
    red_map: Vec<(usize, C)>,
    qpts: Vec<TetQuadPoint3d>,
}

/// Static sorted CSR sparsity pattern allowing $O(\text{nnz}\log d)$ zero-allocation numeric assembly
/// with constant `indptr` and `indices` across every Newton and continuation step.
#[derive(Clone, Debug)]
pub struct StaticRealPattern {
    pub nrows: usize,
    pub ncols: usize,
    pub indptr: Vec<usize>,
    pub indices: Vec<usize>,
}

impl StaticRealPattern {
    fn from_pairs(nrows: usize, ncols: usize, pairs: impl IntoIterator<Item = (usize, usize)>) -> Self {
        let mut rows: Vec<Vec<usize>> = vec![Vec::new(); nrows];
        for (r, c_idx) in pairs {
            if r < nrows && c_idx < ncols {
                rows[r].push(c_idx);
            }
        }
        let mut indptr = Vec::with_capacity(nrows + 1);
        let mut indices = Vec::new();
        indptr.push(0);
        for row in &mut rows {
            row.sort_unstable();
            row.dedup();
            indices.extend_from_slice(row);
            indptr.push(indices.len());
        }
        Self { nrows, ncols, indptr, indices }
    }

    #[inline]
    pub fn zero_values(&self) -> Vec<f64> {
        vec![0.0; self.indices.len()]
    }

    #[inline]
    fn add_entry(&self, vals: &mut [f64], row: usize, col: usize, v: f64) {
        if v == 0.0 {
            return;
        }
        let start = self.indptr[row];
        let end = self.indptr[row + 1];
        if let Ok(off) = self.indices[start..end].binary_search(&col) {
            vals[start + off] += v;
        }
    }

    /// Adds a complex Wirtinger pair `(j1, j2)` at complex block `(r, s)` into the `2x2` real split slots `(2r..2r+2, 2s..2s+2)`.
    #[inline]
    fn add_wirtinger_2x2(&self, vals: &mut [f64], r: usize, s: usize, j1: C, j2: C) {
        let rr = 2 * r;
        let cc = 2 * s;
        let a00 = (j1 + j2).re;
        let a01 = -(j1 - j2).im;
        let a10 = (j1 + j2).im;
        let a11 = (j1 - j2).re;
        self.add_entry(vals, rr, cc, a00);
        self.add_entry(vals, rr, cc + 1, a01);
        self.add_entry(vals, rr + 1, cc, a10);
        self.add_entry(vals, rr + 1, cc + 1, a11);
    }

    pub fn into_csr(&self, vals: Vec<f64>) -> RCsr {
        RCsr::from_raw(self.nrows, self.ncols, self.indptr.clone(), self.indices.clone(), vals)
    }
}

/// Bordered `(n_real + 2) x (n_real + 2)` Jacobian for 2D `Study::NonlinearModes` stored with a purely
/// sparse `n_real x n_real` interior block `uu_vals` (on `NonlinearModesAssembly::uu_pattern`) plus explicit
/// dense border slices `c_cols` (`n_real x 2`), `g_rows` (`2 x n_real`), and `d_2x2` (`2 x 2`).
///
/// Keeping the two dense border rows/columns out of `ShiftedFactorization` avoids catastrophic COLAMD
/// fill-in and symbolic LU OOM on refined order-2 meshes (N9).
pub(crate) struct BorderedModeJacobian {
    pub uu_vals: Vec<f64>,
    pub c_cols: [Vec<f64>; 2],
    pub g_rows: [Vec<f64>; 2],
    pub d_2x2: [[f64; 2]; 2],
}

impl BorderedModeJacobian {
    pub(crate) fn zero(uu_pat: &StaticRealPattern) -> Self {
        let n_real = uu_pat.nrows;
        Self {
            uu_vals: uu_pat.zero_values(),
            c_cols: [vec![0.0; n_real], vec![0.0; n_real]],
            g_rows: [vec![0.0; n_real], vec![0.0; n_real]],
            d_2x2: [[0.0; 2]; 2],
        }
    }

    pub(crate) fn clear(&mut self) {
        self.uu_vals.fill(0.0);
        self.c_cols[0].fill(0.0);
        self.c_cols[1].fill(0.0);
        self.g_rows[0].fill(0.0);
        self.g_rows[1].fill(0.0);
        self.d_2x2 = [[0.0; 2]; 2];
    }

    /// Deterministic two-sided (unsymmetric) Ruiz infinity-norm equilibration across the full
    /// `(n_real + 2) x (n_real + 2)` bordered Jacobian `(uu_vals, c_cols, g_rows, d_2x2)`: on return
    /// every block is scaled to $\mathbf{D}_r \mathbf{J} \mathbf{D}_c$, where `d_r` / `d_c` enter as
    /// structural initial scalings and leave as the accumulated diagonal factors.
    ///
    /// Every factor is rounded to the nearest power of two, so scaling is exact in IEEE-754 binary floating
    /// point and all sweeps run serially in fixed index order (bit-identical across thread counts, ADR 11).
    pub(crate) fn equilibrate_two_sided(
        &mut self,
        uu_pat: &StaticRealPattern,
        d_r: &mut [f64],
        d_c: &mut [f64],
        passes: usize,
    ) {
        let n_real = uu_pat.nrows;
        let n_sys = n_real + 2;
        debug_assert_eq!(self.uu_vals.len(), uu_pat.indices.len());
        debug_assert_eq!(d_r.len(), n_sys);
        debug_assert_eq!(d_c.len(), n_sys);

        for dr in d_r.iter_mut() {
            *dr = pow2_nearest(*dr);
        }
        for dc in d_c.iter_mut() {
            *dc = pow2_nearest(*dc);
        }

        for r in 0..n_real {
            let dr = d_r[r];
            for p in uu_pat.indptr[r]..uu_pat.indptr[r + 1] {
                self.uu_vals[p] *= dr * d_c[uu_pat.indices[p]];
            }
            self.c_cols[0][r] *= dr * d_c[n_real];
            self.c_cols[1][r] *= dr * d_c[n_real + 1];
        }
        for b in 0..2 {
            let dr = d_r[n_real + b];
            for col in 0..n_real {
                self.g_rows[b][col] *= dr * d_c[col];
            }
            for b2 in 0..2 {
                self.d_2x2[b][b2] *= dr * d_c[n_real + b2];
            }
        }

        let mut row_s = vec![1.0_f64; n_sys];
        let mut col_max = vec![0.0_f64; n_sys];
        for _ in 0..passes {
            col_max.fill(0.0);
            let mut balanced = true;
            for r in 0..n_real {
                let mut row_max = 0.0_f64;
                for p in uu_pat.indptr[r]..uu_pat.indptr[r + 1] {
                    let a = self.uu_vals[p].abs();
                    row_max = row_max.max(a);
                    let cm = &mut col_max[uu_pat.indices[p]];
                    *cm = cm.max(a);
                }
                for b in 0..2 {
                    let a = self.c_cols[b][r].abs();
                    row_max = row_max.max(a);
                    let cm = &mut col_max[n_real + b];
                    *cm = cm.max(a);
                }
                let rs = if row_max > 0.0 && row_max.is_finite() { pow2_nearest(1.0 / row_max.sqrt()) } else { 1.0 };
                row_s[r] = rs;
                balanced &= rs == 1.0;
            }
            for b in 0..2 {
                let mut row_max = 0.0_f64;
                for col in 0..n_real {
                    let a = self.g_rows[b][col].abs();
                    row_max = row_max.max(a);
                    let cm = &mut col_max[col];
                    *cm = cm.max(a);
                }
                for b2 in 0..2 {
                    let a = self.d_2x2[b][b2].abs();
                    row_max = row_max.max(a);
                    let cm = &mut col_max[n_real + b2];
                    *cm = cm.max(a);
                }
                let rs = if row_max > 0.0 && row_max.is_finite() { pow2_nearest(1.0 / row_max.sqrt()) } else { 1.0 };
                row_s[n_real + b] = rs;
                balanced &= rs == 1.0;
            }
            for cm in col_max.iter_mut() {
                *cm = if *cm > 0.0 && cm.is_finite() { pow2_nearest(1.0 / cm.sqrt()) } else { 1.0 };
                balanced &= *cm == 1.0;
            }
            if balanced {
                break;
            }
            for r in 0..n_real {
                let rs = row_s[r];
                d_r[r] *= rs;
                for p in uu_pat.indptr[r]..uu_pat.indptr[r + 1] {
                    self.uu_vals[p] *= rs * col_max[uu_pat.indices[p]];
                }
                self.c_cols[0][r] *= rs * col_max[n_real];
                self.c_cols[1][r] *= rs * col_max[n_real + 1];
            }
            for b in 0..2 {
                let rs = row_s[n_real + b];
                d_r[n_real + b] *= rs;
                for col in 0..n_real {
                    self.g_rows[b][col] *= rs * col_max[col];
                }
                for b2 in 0..2 {
                    self.d_2x2[b][b2] *= rs * col_max[n_real + b2];
                }
            }
            for (dc, &cs) in d_c.iter_mut().zip(&col_max) {
                *dc *= cs;
            }
        }
    }
}

/// Nearest power of two to a positive finite `s` (ties toward the larger exponent), computed exactly from the
/// IEEE-754 bit pattern without `libm` so it is bit-reproducible everywhere; non-normal or non-finite inputs map to `1.0`.
#[inline]
fn pow2_nearest(s: f64) -> f64 {
    if !(s.is_normal() && s > 0.0) {
        return 1.0;
    }
    let bits = s.to_bits();
    let mut e = ((bits >> 52) & 0x7ff) as i64 - 1023;
    let mant = f64::from_bits((bits & ((1_u64 << 52) - 1)) | (1023_u64 << 52)); // in [1, 2)
    if mant >= std::f64::consts::SQRT_2 {
        e += 1;
    }
    let e = e.clamp(-1000, 1000);
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// Linear LU preconditioner wrapping a `ShiftedFactorization<f64>` of the linear Jacobian $\mathbf{J}(\mathbf{0})$ for `snes::jfnk`.
struct FactoredRealPc {
    fac: ShiftedFactorization<f64>,
}

impl Preconditioner<f64> for FactoredRealPc {
    fn apply(&self, x: &[f64], y: &mut [f64]) {
        y.copy_from_slice(x);
        let _ = self.fac.solve_block_in_place(y, 1);
    }
}

#[inline]
fn join_real_to_complex(r: &[f64]) -> Vec<C> {
    let n = r.len() / 2;
    (0..n).map(|i| c(r[2 * i], r[2 * i + 1])).collect()
}

/// Error-free product `a * b = p + e` using exact FMA (`f64::mul_add`).
#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = a.mul_add(b, -p);
    (p, e)
}

/// Error-free sum `a + b = s + e` (Knuth 2Sum).
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    let e = (a - (s - v)) + (b - v);
    (s, e)
}

/// Deterministic compensated linear residual `(A y - rhs)` written as interleaved `[re, im]`
/// pairs into `out_re_im` using 106-bit double-double accumulation in serial CSR index order
/// (`ADR 11`). Eliminates `f64` cancellation noise on high-contrast Ruiz + waveport DtN blocks
/// where `||A|| * ||y|| >> ||rhs||`.
fn eval_linear_residual_compensated(a_lin: &CCsr, y: &[C], rhs: &[C], out_re_im: &mut [f64]) {
    let n = a_lin.nrows();
    debug_assert_eq!(rhs.len(), n);
    debug_assert_eq!(out_re_im.len(), 2 * n);
    for r in 0..n {
        let mut re_hi = -rhs[r].re;
        let mut re_lo = 0.0_f64;
        let mut im_hi = -rhs[r].im;
        let mut im_lo = 0.0_f64;
        let (cols, vals) = a_lin.row(r);
        for (&col, &val) in cols.iter().zip(vals) {
            let yc = y[col as usize];
            let (vr, vi) = (val.re, val.im);
            let (yr, yi) = (yc.re, yc.im);

            let (p, pe) = two_prod(vr, yr);
            let (s, se) = two_sum(re_hi, p);
            re_hi = s;
            re_lo += se + pe;

            let (p, pe) = two_prod(-vi, yi);
            let (s, se) = two_sum(re_hi, p);
            re_hi = s;
            re_lo += se + pe;

            let (p, pe) = two_prod(vr, yi);
            let (s, se) = two_sum(im_hi, p);
            im_hi = s;
            im_lo += se + pe;

            let (p, pe) = two_prod(vi, yr);
            let (s, se) = two_sum(im_hi, p);
            im_hi = s;
            im_lo += se + pe;
        }
        out_re_im[2 * r] = re_hi + re_lo;
        out_re_im[2 * r + 1] = im_hi + im_lo;
    }
}

fn clone_problem_at_freq(problem: &Problem, freq_hz: f64) -> Result<Problem, String> {
    let orig_freq = problem.study.reference_freq();
    let mut p = problem.clone();
    p.study = Study::Driven {
        f_min: freq_hz,
        f_max: freq_hz,
        n_points: 1,
        freqs_hz: Some(vec![freq_hz]),
        prom_tol: None,
        max_hdm_solves: 4,
        strict_prom_tol: false,
        seed_freqs_hz: Vec::new(),
        store_fields_at: Vec::new(),
        solver: "direct".into(),
        blr_tol: 1e-6,
        sweep_mode: "auto".into(),
        aaa_tol: 1e-3,
    };
    // Re-evaluate library [optical] permittivity when cloning to a distinct harmonic frequency
    // (omega_m != orig_freq) so multi-harmonic SHG/SFG/DFG/OPA captures chromatic dispersion n(omega_m) != n(omega_1),
    // while preserving the primary study's decoded permittivity (including any explicit Ctx::wavelength) at orig_freq.
    let lambda_m = C0 / freq_hz.max(1.0);
    let temp_k = problem.fallback_temperature;
    if (freq_hz - orig_freq).abs() > 1e-12 * orig_freq.max(1.0) {
        for (&dom, td) in &problem.thermo_optic_domains {
            if let Some(p_td) = p.thermo_optic_domains.get_mut(&dom) {
                p_td.wavelength_m = Some(lambda_m);
                p_td.frequency_hz = Some(freq_hz);
            }
            let has_em_section = td.spec.dielectric.is_some()
                || td.spec.electrical.permittivity.is_some()
                || td.spec.electrical.conductivity.is_some();
            if td.spec.optical.is_some() && (lambda_m <= 3e-4 || !has_em_section) {
                let eps_cryst = td.spec.optical_permittivity(lambda_m, temp_k, [0.0; 3]).map_err(|e| e.to_string())?;
                let eps_glob =
                    td.spec.optical_permittivity(lambda_m, temp_k, td.euler_deg).map_err(|e| e.to_string())?;
                let re_cryst = [
                    [eps_cryst[0][0].re, eps_cryst[0][1].re, eps_cryst[0][2].re],
                    [eps_cryst[1][0].re, eps_cryst[1][1].re, eps_cryst[1][2].re],
                    [eps_cryst[2][0].re, eps_cryst[2][1].re, eps_cryst[2][2].re],
                ];
                let re_glob = [
                    [eps_glob[0][0].re, eps_glob[0][1].re, eps_glob[0][2].re],
                    [eps_glob[1][0].re, eps_glob[1][1].re, eps_glob[1][2].re],
                    [eps_glob[2][0].re, eps_glob[2][1].re, eps_glob[2][2].re],
                ];
                let scale = re_glob[0][0].abs().max(re_glob[1][1].abs()).max(re_glob[2][2].abs()).max(1.0);
                let iso = (re_glob[0][0] - re_glob[1][1]).abs()
                    + (re_glob[1][1] - re_glob[2][2]).abs()
                    + re_glob[0][1].abs()
                    + re_glob[0][2].abs()
                    + re_glob[1][2].abs()
                    < 1e-12 * scale;
                if iso {
                    p.materials.set(dom, "eps_r", re_glob[0][0]);
                    if let Some(an) = p.materials.aniso.get_mut(&dom) {
                        an.permittivity = None;
                    }
                } else {
                    p.materials.aniso.entry(dom).or_default().permittivity =
                        Some(femcore::material::Tensor::Symmetric {
                            xx: re_cryst[0][0],
                            yy: re_cryst[1][1],
                            zz: re_cryst[2][2],
                            xy: 0.5 * (re_cryst[0][1] + re_cryst[1][0]),
                            yz: 0.5 * (re_cryst[1][2] + re_cryst[2][1]),
                            xz: 0.5 * (re_cryst[0][2] + re_cryst[2][0]),
                        });
                }
            }
        }
    }
    Ok(p)
}

fn build_active_cells_3d(
    mesh: &Discretisation,
    asm: &DrivenAssembly,
    active_domains: &BTreeSet<i32>,
) -> Vec<ActiveCell3d> {
    let geo = geometry(mesh);
    let quad = quad_rule(3, 4);
    let nb = asm.ned.nb();
    let (mut w, mut cu) = (Vec::new(), Vec::new());
    let mut gs = [[0.0; 3]; 4];
    let mut out = Vec::new();

    for ci in 0..mesh.n_cells() {
        if asm.pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let dom = mesh.cell_labels[ci];
        if !active_domains.contains(&dom) {
            continue;
        }
        let cdofs = asm.ned.cell_dofs(ci);
        let red_map: Vec<(usize, C)> = cdofs
            .iter()
            .map(|&gd| {
                let gd = gd as usize;
                let r = asm.red.index_of[gd];
                if r == usize::MAX {
                    (usize::MAX, c(0.0, 0.0))
                } else {
                    (r, asm.red.ratio[gd] * asm.d_ruiz[r])
                }
            })
            .collect();
        if red_map.iter().all(|&(r, _)| r == usize::MAX) {
            continue;
        }
        let gid = asm.ned.key_pairs(mesh, ci);
        for b in 0..4 {
            for k in 0..3 {
                gs[b][k] = geo.g[ci * 12 + b * 3 + k];
            }
        }
        let v_tet = mesh.cell(ci);
        let pts_tet = [
            mesh.point(v_tet[0] as usize),
            mesh.point(v_tet[1] as usize),
            mesh.point(v_tet[2] as usize),
            mesh.point(v_tet[3] as usize),
        ];
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        let mut qpts = Vec::with_capacity(quad.w.len());
        for (q, l) in quad.lam.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            let (vol_q, pos_q) = match &curved {
                Some(ct) => {
                    let gq = safe_curved_jacobian(ct, &lam, &gs);
                    basis3_keyed(asm.order, &lam, &gq, &gid, &mut w, &mut cu);
                    let det_j = ct.jacobian(&lam).1.abs();
                    let vol_c = if det_j.is_finite() && det_j > 0.0 { det_j / 6.0 } else { geo.vol[ci] };
                    (vol_c, ct.position(&lam))
                }
                None => {
                    basis3_keyed(asm.order, &lam, &gs, &gid, &mut w, &mut cu);
                    let mut xq = [0.0; 3];
                    for b in 0..4 {
                        for k in 0..3 {
                            xq[k] += lam[b] * pts_tet[b][k];
                        }
                    }
                    (geo.vol[ci], xq)
                }
            };
            qpts.push(TetQuadPoint3d { wq_vol: quad.w[q] * vol_q, pos: pos_q, w_basis: w[..nb].to_vec() });
        }
        out.push(ActiveCell3d { dom, red_map, qpts });
    }
    out
}

fn extract_domain_nonlinear_maps(
    problem: &Problem,
    _asm: &DrivenAssembly,
) -> Result<(BTreeMap<i32, DomainChi2Data>, BTreeMap<i32, DomainChi3Data>), String> {
    let mut dom_n0: BTreeMap<i32, f64> = BTreeMap::new();
    let mut chi2_map = BTreeMap::new();
    let mut chi3_map = BTreeMap::new();
    for (&dom, an) in &problem.materials.aniso {
        let Some(ref nl) = an.nonlinear else { continue };
        let n0 = an
            .permittivity
            .as_ref()
            .map(|t| {
                let m = t.matrix();
                ((m[0][0] + m[1][1] + m[2][2]) / 3.0).max(1.0).sqrt()
            })
            .or_else(|| problem.materials.get(dom, "eps_r").map(|e| e.max(1.0).sqrt()))
            .unwrap_or(1.0);
        dom_n0.insert(dom, n0);
        if let Some(ref c2) = nl.chi2 {
            let d_glob = c2.d_global(an.euler_deg);
            let max_d = d_glob.iter().flatten().fold(0.0_f64, |a, &x| a.max(x.abs()));
            if max_d > 0.0 {
                let qpm = nl.qpm.clone().unwrap_or_default();
                qpm.validate()?;
                chi2_map.insert(dom, DomainChi2Data { d_rank3: femcore::material::d_voigt_to_rank3(&d_glob), qpm });
            }
        }
        if let Some(ref c3) = nl.chi3 {
            c3.validate()?;
            if c3.is_active() {
                let (a_mt, b_mt) = c3.isotropic_ab(n0);
                let has_cubic = c3.has_cubic_anisotropy(n0);
                let rank4_glob = c3.rank4_global(n0, an.euler_deg);
                chi3_map.insert(
                    dom,
                    DomainChi3Data { chi3: c3.clone(), n0, euler_deg: an.euler_deg, has_cubic, a_mt, b_mt, rank4_glob },
                );
            }
        }
    }
    Ok((chi2_map, chi3_map))
}

// =============================================================================================
// Pointwise Wirtinger Constitutive Kernels (chi3 + TPA + FCA/FCD and multi-harmonic chi2)
// =============================================================================================

/// Evaluates $\frac{1}{\varepsilon_0}\mathbf{P}_{\text{NL}}(\mathbf{E})$ and its two $3 \times 3$ complex Wirtinger
/// Jacobian blocks $J^{(1)}_{im} = \frac{\partial (P_{\text{NL},i}/\varepsilon_0)}{\partial E_m}$ and
/// $J^{(2)}_{im} = \frac{\partial (P_{\text{NL},i}/\varepsilon_0)}{\partial E_m^*}$ at a single quadrature point.
#[inline]
fn eval_chi3_point_wirtinger(
    d3: &DomainChi3Data,
    omega: f64,
    k0: f64,
    e: &[C; 3],
) -> ([C; 3], [[C; 3]; 3], [[C; 3]; 3], f64) {
    let s = e[0].norm_sqr() + e[1].norm_sqr() + e[2].norm_sqr();
    let mut p_over_eps0 = [c(0.0, 0.0); 3];
    let mut j1 = [[c(0.0, 0.0); 3]; 3];
    let mut j2 = [[c(0.0, 0.0); 3]; 3];

    if !d3.has_cubic {
        let a_mt = d3.a_mt;
        let b_mt = d3.b_mt;
        if a_mt != 0.0 || b_mt != 0.0 {
            let e_dot_e = e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
            let ca = a_mt * s;
            let cb = 0.5 * b_mt * e_dot_e;
            for i in 0..3 {
                p_over_eps0[i] += e[i] * ca + cb * e[i].conj();
                j1[i][i] += c(ca, 0.0);
                for m in 0..3 {
                    // d/dE_m [ A (E.E^*) E_i + 0.5 B (E.E) E_i^* ] = A s delta_im + A E_i E_m^* + B E_i^* E_m
                    j1[i][m] += e[i] * e[m].conj() * a_mt + e[i].conj() * e[m] * b_mt;
                    // d/dE_m^* [ A (E.E^*) E_i + 0.5 B (E.E) E_i^* ] = A E_i E_m + 0.5 B (E.E) delta_im
                    j2[i][m] += e[i] * e[m] * a_mt;
                }
                j2[i][i] += cb;
            }
        }
    } else {
        for i in 0..3 {
            let mut acc = c(0.0, 0.0);
            for j in 0..3 {
                for k in 0..3 {
                    let ejk = e[j] * e[k];
                    for l in 0..3 {
                        let chi = d3.rank4_glob[i][j][k][l];
                        if chi != 0.0 {
                            acc += ejk * e[l].conj() * (0.75 * chi);
                            // Symmetry in (j, k) gives factor 2 * 0.75 = 1.5 for d/dE_j
                            j1[i][j] += e[k] * e[l].conj() * (1.5 * chi);
                            j2[i][l] += ejk * (0.75 * chi);
                        }
                    }
                }
            }
            p_over_eps0[i] += acc;
        }
    }

    // Two-photon absorption (TPA) + steady-state free-carrier dispersion/absorption (FCD/FCA):
    // I(s) = 0.5 * c0 * eps0 * n0 * s = kappa_I * s
    // N_c(s) = (tau_c * beta_tpa / (2 * hbar * omega)) * I(s)^2 = c_nc * s^2
    // alpha_tilde(s) * E:
    //   Re(alpha_tilde) = 2 * n0 * k_fcd * N_c(s) = c_fcd * s^2
    //   Im(alpha_tilde) = -(n0 / k0) * (beta_tpa * I(s) + sigma_fca * N_c(s)) = -(c_tpa * s + c_fca * s^2)
    let kappa_i = 0.5 * C0 * EPS0 * d3.n0;
    let beta_tpa = d3.chi3.beta_tpa.unwrap_or(0.0);
    let sigma_fca = d3.chi3.sigma_fca.unwrap_or(0.0);
    let k_fcd = d3.chi3.k_fcd.unwrap_or(0.0);
    let tau_c = d3.chi3.tau_c.unwrap_or(0.0);

    let mut nc_steady = 0.0;
    if beta_tpa != 0.0 || sigma_fca != 0.0 || k_fcd != 0.0 {
        let c_tpa = (d3.n0 / k0.max(1e-30)) * beta_tpa * kappa_i;
        let c_nc = if beta_tpa > 0.0 && tau_c > 0.0 && omega > 0.0 {
            (tau_c * beta_tpa / (2.0 * HBAR * omega)) * kappa_i * kappa_i
        } else {
            0.0
        };
        nc_steady = c_nc * s * s;
        let c_fcd = 2.0 * d3.n0 * k_fcd * c_nc;
        let c_fca = (d3.n0 / k0.max(1e-30)) * sigma_fca * c_nc;

        let alpha_s = c(c_fcd * s * s, -(c_tpa * s + c_fca * s * s));
        let dalpha_ds = c(2.0 * c_fcd * s, -(c_tpa + 2.0 * c_fca * s));
        for i in 0..3 {
            p_over_eps0[i] += alpha_s * e[i];
            j1[i][i] += alpha_s;
            for m in 0..3 {
                j1[i][m] += dalpha_ds * e[i] * e[m].conj();
                j2[i][m] += dalpha_ds * e[i] * e[m];
            }
        }
    }

    (p_over_eps0, j1, j2, nc_steady)
}

// =============================================================================================
// Stage 1 / Stage 2 / Stage 3 of 3D Study::NonlinearDriven
// =============================================================================================

/// Stage 1 of `Study::NonlinearDriven`: harmonic linear `DrivenAssembly` blocks, active nonlinear cell
/// quadrature tables, and static CSR Jacobian sparsity patterns.
pub struct NonlinearDrivenAssembly {
    pub spec: NonlinearDrivenSpec,
    pub resolved_process: NonlinearProcess,
    /// Harmonic frequencies $[f_1]$ (`chi3`), $[f_1, 2 f_1]$ (`shg`), $[f_1, f_2]$ (`chi3_xpm`), or $[f_1, f_2, f_1 + f_2]$ (`sfg`/`dfg`/`opa`).
    pub harmonic_freqs_hz: Vec<f64>,
    pub harmonics: Vec<DrivenAssembly>,
    active_cells: Vec<Vec<ActiveCell3d>>,
    chi2_domains: BTreeMap<i32, DomainChi2Data>,
    chi3_domains: BTreeMap<i32, DomainChi3Data>,
    /// Static $2 N_0 \times 2 N_0$ real CSR pattern for single-tone `chi3` Newton solves.
    pub single_pattern: Option<StaticRealPattern>,
    /// Static $(2 N_0 + 1) \times (2 N_0 + 1)$ bordered real CSR pattern for Keller pseudo-arclength continuation.
    pub bordered_pattern: Option<StaticRealPattern>,
    /// Static coupled real CSR pattern (`4 N` or `6 N`) for multi-harmonic `depleted` Newton solves.
    pub coupled_pattern: Option<StaticRealPattern>,
}

/// Record of one converged operating point along a power ramp or pseudo-arclength continuation curve.
#[derive(Clone, Debug)]
pub struct NonlinearDrivenStep {
    /// Primary input power $P_{\text{in}}$ in Watts.
    pub power_in_w: f64,
    /// Per-harmonic unscaled reduced field vectors `x_red[m]` ($\text{V/m}$ peak phasor).
    pub x_red: Vec<Vec<C>>,
    /// Per-harmonic, per-port incident power $P_{\text{in},p}^{(m)}$ in Watts.
    pub port_p_in_w: Vec<Vec<f64>>,
    /// Per-harmonic, per-port outgoing power $P_{\text{out},p}^{(m)} = |b_{\text{out},p}^{(m)}|^2$ in Watts.
    pub port_p_out_w: Vec<Vec<f64>>,
    /// Per-harmonic, per-port outgoing complex power-wave amplitude $b_{\text{out},p}^{(m)}$ ($\text{W}^{1/2}$).
    pub port_b_out: Vec<Vec<C>>,
    /// Stored electromagnetic electric-mode energy $\frac{1}{2}\int_{\Omega\setminus\text{PML}} \varepsilon_0 \mathbf{E}_1^* \cdot \operatorname{Re}(\boldsymbol{\varepsilon}_r)\mathbf{E}_1\,\mathrm{d}V$ (J) at $\omega_1$.
    pub stored_energy_j: f64,
    /// Peak steady-state free-carrier density $\max_{\mathbf{x}} N_c(\mathbf{x})$ ($\text{m}^{-3}$).
    pub max_carrier_density_m3: f64,
    /// Signed parameter tangent $t_\alpha = \mathrm{d}\alpha / \mathrm{d}s$ along pseudo-arclength continuation (`1.0` for `power_ramp`).
    pub tangent_alpha: f64,
    pub newton_iterations: usize,
    pub residual_norm: f64,
}

/// Stage 2 output of `Study::NonlinearDriven`.
#[derive(Clone, Debug)]
pub struct NonlinearDrivenSolve {
    pub steps: Vec<NonlinearDrivenStep>,
    /// Turning-point input powers $P_{\text{in},*}$ (W) detected along pseudo-arclength continuation where $\dot{\alpha}(s) = 0$.
    pub turning_point_powers_w: Vec<f64>,
    pub total_newton_iterations: usize,
    pub total_factorizations: usize,
    pub symbolic_analyses: usize,
    pub solve_seconds: f64,
}

fn build_chi3_patterns(
    asm: &DrivenAssembly,
    omega: f64,
    cells: &[ActiveCell3d],
    with_bordered: bool,
) -> (StaticRealPattern, Option<StaticRealPattern>) {
    let nsys = asm.n_sys();
    let n_real = 2 * nsys;
    let a_lin = asm.assemble_matrix_at(omega);
    let mut complex_pairs: Vec<(usize, usize)> = Vec::new();
    for r in 0..nsys {
        complex_pairs.push((r, r));
        let (cols, _) = a_lin.row(r);
        for &col in cols {
            complex_pairs.push((r, col as usize));
        }
    }
    for cell in cells {
        for &(r, _) in &cell.red_map {
            if r == usize::MAX {
                continue;
            }
            for &(s, _) in &cell.red_map {
                if s != usize::MAX {
                    complex_pairs.push((r, s));
                }
            }
        }
    }
    complex_pairs.sort_unstable();
    complex_pairs.dedup();

    let mut real_pairs = Vec::with_capacity(4 * complex_pairs.len());
    for &(r, s) in &complex_pairs {
        for dr in 0..2 {
            for ds in 0..2 {
                real_pairs.push((2 * r + dr, 2 * s + ds));
            }
        }
    }
    let single = StaticRealPattern::from_pairs(n_real, n_real, real_pairs.iter().copied());
    let bordered = if with_bordered {
        let border = n_real;
        for i in 0..n_real {
            real_pairs.push((i, border));
            real_pairs.push((border, i));
        }
        real_pairs.push((border, border));
        Some(StaticRealPattern::from_pairs(n_real + 1, n_real + 1, real_pairs))
    } else {
        None
    };
    (single, bordered)
}

fn build_coupled_pattern(
    harmonics: &[DrivenAssembly],
    omegas: &[f64],
    active_cells: &[Vec<ActiveCell3d>],
) -> StaticRealPattern {
    let m_cnt = harmonics.len();
    let mut offsets = vec![0usize; m_cnt + 1];
    for m in 0..m_cnt {
        offsets[m + 1] = offsets[m] + 2 * harmonics[m].n_sys();
    }
    let n_tot_real = offsets[m_cnt];
    let mut real_pairs = Vec::new();

    for m in 0..m_cnt {
        let a_lin = harmonics[m].assemble_matrix_at(omegas[m]);
        let base = offsets[m];
        for r in 0..harmonics[m].n_sys() {
            let (cols, _) = a_lin.row(r);
            for &col in cols {
                let s = col as usize;
                for dr in 0..2 {
                    for ds in 0..2 {
                        real_pairs.push((base + 2 * r + dr, base + 2 * s + ds));
                    }
                }
            }
        }
    }
    if !active_cells.is_empty() {
        let n_active = active_cells[0].len();
        for idx in 0..n_active {
            for m1 in 0..m_cnt {
                let base1 = offsets[m1];
                for &(r, _) in &active_cells[m1][idx].red_map {
                    if r == usize::MAX {
                        continue;
                    }
                    for m2 in 0..m_cnt {
                        let base2 = offsets[m2];
                        for &(s, _) in &active_cells[m2][idx].red_map {
                            if s == usize::MAX {
                                continue;
                            }
                            for dr in 0..2 {
                                for ds in 0..2 {
                                    real_pairs.push((base1 + 2 * r + dr, base2 + 2 * s + ds));
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    StaticRealPattern::from_pairs(n_tot_real, n_tot_real, real_pairs)
}

/// Assembles Stage 1 (`NonlinearDrivenAssembly`) for a 3D `Study::NonlinearDriven` problem.
pub fn assemble_nonlinear_driven(mesh: &Discretisation, problem: &Problem) -> Result<NonlinearDrivenAssembly, String> {
    if mesh.dim != 3 {
        return Err("the 'nonlinear_driven' study requires a 3D mesh".into());
    }
    let Study::NonlinearDriven(ref spec) = problem.study else {
        return Err("assemble_nonlinear_driven requires Study::NonlinearDriven".into());
    };
    if !(spec.freq > 0.0 && spec.freq.is_finite()) {
        return Err(format!("nonlinear_driven requires positive finite freq (got {})", spec.freq));
    }
    if spec.power_w < 0.0 || spec.power_min_w < 0.0 || spec.power_max_w < 0.0 || spec.signal_power_w < 0.0 {
        return Err("nonlinear_driven optical powers must be non-negative".into());
    }

    // Build harmonic-1 linear DrivenAssembly first to inspect ports and domain nonlinearities.
    let p1 = clone_problem_at_freq(problem, spec.freq)?;
    let asm1 = assemble_emw_driven(mesh, &p1)?;
    if asm1.ports.is_empty() {
        return Err("nonlinear_driven requires at least one 'waveport' or 'lumped_port'".into());
    }
    if spec.drive_port >= asm1.ports.len() {
        return Err(format!(
            "nonlinear_driven drive_port {} is out of range (problem has {} port(s))",
            spec.drive_port,
            asm1.ports.len()
        ));
    }

    let (chi2_domains, chi3_domains) = extract_domain_nonlinear_maps(problem, &asm1)?;
    let resolved_process = match spec.process {
        NonlinearProcess::Auto => {
            if spec.freq_2 > 0.0 && !chi2_domains.is_empty() {
                NonlinearProcess::Sfg
            } else if !chi2_domains.is_empty() && chi3_domains.is_empty() {
                NonlinearProcess::Shg
            } else {
                NonlinearProcess::Chi3
            }
        }
        other => other,
    };

    let harmonic_freqs_hz = match resolved_process {
        NonlinearProcess::Auto | NonlinearProcess::Chi3 => vec![spec.freq],
        NonlinearProcess::Shg => vec![spec.freq, 2.0 * spec.freq],
        NonlinearProcess::Chi3Xpm => {
            if !(spec.freq_2 > 0.0 && spec.freq_2.is_finite()) {
                return Err("nonlinear_driven process 'chi3_xpm' requires positive 'freq_2'".into());
            }
            vec![spec.freq, spec.freq_2]
        }
        NonlinearProcess::Sfg => {
            if !(spec.freq_2 > 0.0 && spec.freq_2.is_finite()) {
                return Err("nonlinear_driven process 'sfg' requires positive 'freq_2'".into());
            }
            vec![spec.freq, spec.freq_2, spec.freq + spec.freq_2]
        }
        NonlinearProcess::Dfg | NonlinearProcess::Opa => {
            // Pump at `freq` = f_3 (highest frequency), signal at `freq_2` = f_1 (< freq), idler at f_2 = freq - freq_2!
            // Or if freq_2 > freq: f_1 = freq, f_2 = freq_2 - freq, f_3 = freq_2.
            if !(spec.freq_2 > 0.0 && spec.freq_2.is_finite()) {
                return Err(format!(
                    "nonlinear_driven process '{}' requires positive signal frequency 'freq_2'",
                    resolved_process.as_str()
                ));
            }
            if (spec.freq - spec.freq_2).abs() <= 1e-9 * spec.freq {
                return Err(
                    "for degenerate 2:1 mixing use process = 'shg' (non-degenerate dfg/opa requires freq != freq_2)"
                        .into(),
                );
            }
            if spec.freq > spec.freq_2 {
                // Ordered (omega_1 = signal, omega_2 = idler = pump - signal, omega_3 = pump) so omega_3 = omega_1 + omega_2!
                vec![spec.freq_2, spec.freq - spec.freq_2, spec.freq]
            } else {
                vec![spec.freq, spec.freq_2 - spec.freq, spec.freq_2]
            }
        }
    };

    let mut harmonics = Vec::with_capacity(harmonic_freqs_hz.len());
    for &fm in &harmonic_freqs_hz {
        if (fm - spec.freq).abs() <= 1e-15 * spec.freq {
            harmonics.push(assemble_emw_driven(mesh, &p1)?);
        } else {
            let pm = clone_problem_at_freq(problem, fm)?;
            harmonics.push(assemble_emw_driven(mesh, &pm)?);
        }
    }
    for h in &harmonics {
        if spec.signal_port >= h.ports.len() {
            return Err(format!(
                "nonlinear_driven signal_port {} is out of range (harmonic has {} port(s))",
                spec.signal_port,
                h.ports.len()
            ));
        }
    }

    // Refine per-domain refractive index n0 from actual harmonic-1 cell permittivity tensors!
    let mut chi3_domains = chi3_domains;
    let mut dom_eps_acc: BTreeMap<i32, (f64, usize)> = BTreeMap::new();
    for ci in 0..mesh.n_cells() {
        if harmonics[0].pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let dom = mesh.cell_labels[ci];
        let e = harmonics[0].eps_cells.get_cell(&mesh.cell_labels, ci);
        let tr = ((e[0][0].re + e[1][1].re + e[2][2].re) / 3.0).max(1.0);
        let entry = dom_eps_acc.entry(dom).or_insert((0.0, 0));
        entry.0 += tr;
        entry.1 += 1;
    }
    for (&dom, d3) in &mut chi3_domains {
        if let Some(&(sum_eps, cnt)) = dom_eps_acc.get(&dom) {
            if cnt > 0 {
                let n0 = (sum_eps / cnt as f64).max(1.0).sqrt();
                d3.n0 = n0;
                let (a_mt, b_mt) = d3.chi3.isotropic_ab(n0);
                d3.a_mt = a_mt;
                d3.b_mt = b_mt;
                d3.has_cubic = d3.chi3.has_cubic_anisotropy(n0);
                d3.rank4_glob = d3.chi3.rank4_global(n0, d3.euler_deg);
            }
        }
    }

    let active_dom_set: BTreeSet<i32> = match resolved_process {
        NonlinearProcess::Auto | NonlinearProcess::Chi3 | NonlinearProcess::Chi3Xpm => {
            chi3_domains.keys().copied().collect()
        }
        NonlinearProcess::Shg | NonlinearProcess::Sfg | NonlinearProcess::Dfg | NonlinearProcess::Opa => {
            chi2_domains.keys().copied().collect()
        }
    };

    let active_cells: Vec<Vec<ActiveCell3d>> =
        harmonics.iter().map(|h| build_active_cells_3d(mesh, h, &active_dom_set)).collect();

    let omegas: Vec<f64> = harmonic_freqs_hz.iter().map(|&f| 2.0 * PI * f).collect();
    let (single_pattern, bordered_pattern, coupled_pattern) = if harmonics.len() == 1 {
        let with_bordered = spec.continuation == NonlinearContinuation::Arclength;
        let (s_pat, b_pat) = build_chi3_patterns(&harmonics[0], omegas[0], &active_cells[0], with_bordered);
        (Some(s_pat), b_pat, None)
    } else {
        let c_pat = build_coupled_pattern(&harmonics, &omegas, &active_cells);
        (None, None, Some(c_pat))
    };

    Ok(NonlinearDrivenAssembly {
        spec: spec.clone(),
        resolved_process,
        harmonic_freqs_hz,
        harmonics,
        active_cells,
        chi2_domains,
        chi3_domains,
        single_pattern,
        bordered_pattern,
        coupled_pattern,
    })
}

/// Evaluates the single-tone $\chi^{(3)}$ + TPA + FCA/FCD residual $\hat{\mathbf{F}}(\hat{\mathbf{y}}) \in \mathbb{R}^{2 N_{\text{red}}}$
/// and (optionally) its exact Wirtinger Jacobian values on `asm.single_pattern`, returning peak steady-state carrier density $N_c$ ($\text{m}^{-3}$).
pub fn eval_chi3_residual_and_jacobian(
    asm: &NonlinearDrivenAssembly,
    y_real: &[f64],
    rhs_hat: &[C],
    res_out: &mut [f64],
    mut jac_vals: Option<&mut [f64]>,
) -> f64 {
    let h0 = &asm.harmonics[0];
    let nsys = h0.n_sys();
    let omega = 2.0 * PI * asm.harmonic_freqs_hz[0];
    let k0 = omega / C0;
    let k0_2 = k0 * k0;

    let y_c = join_real_to_complex(y_real);
    let a_lin = h0.assemble_matrix_at(omega);
    eval_linear_residual_compensated(&a_lin, &y_c, rhs_hat, &mut res_out[..2 * nsys]);

    let pat = asm.single_pattern.as_ref();
    if let (Some(jv), Some(p)) = (jac_vals.as_deref_mut(), pat) {
        jv.fill(0.0);
        for r in 0..nsys {
            let (cols, vals) = a_lin.row(r);
            for (&col, &val) in cols.iter().zip(vals) {
                p.add_wirtinger_2x2(jv, r, col as usize, val, c(0.0, 0.0));
            }
        }
    }

    let mut max_nc = 0.0_f64;
    for cell in &asm.active_cells[0] {
        let Some(d3) = asm.chi3_domains.get(&cell.dom) else { continue };
        let nb = cell.red_map.len();
        let mut x_loc = vec![c(0.0, 0.0); nb];
        for s in 0..nb {
            let (r, scale) = cell.red_map[s];
            if r != usize::MAX {
                x_loc[s] = scale * y_c[r];
            }
        }
        for qp in &cell.qpts {
            let mut e_pt = [c(0.0, 0.0); 3];
            for s in 0..nb {
                let c_s = x_loc[s];
                if c_s.re != 0.0 || c_s.im != 0.0 {
                    e_pt[0] += c_s * qp.w_basis[s][0];
                    e_pt[1] += c_s * qp.w_basis[s][1];
                    e_pt[2] += c_s * qp.w_basis[s][2];
                }
            }
            let (p_nl, j1_pt, j2_pt, nc_pt) = eval_chi3_point_wirtinger(d3, omega, k0, &e_pt);
            max_nc = max_nc.max(nc_pt);
            let w_k2 = -k0_2 * qp.wq_vol;

            for a in 0..nb {
                let (ra, sc_a) = cell.red_map[a];
                if ra == usize::MAX {
                    continue;
                }
                let wa = qp.w_basis[a];
                let dot_wp = p_nl[0] * wa[0] + p_nl[1] * wa[1] + p_nl[2] * wa[2];
                let contrib = sc_a.conj() * dot_wp * w_k2;
                res_out[2 * ra] += contrib.re;
                res_out[2 * ra + 1] += contrib.im;

                if let (Some(jv), Some(p)) = (jac_vals.as_deref_mut(), pat) {
                    let w_j1 = [
                        j1_pt[0][0] * wa[0] + j1_pt[1][0] * wa[1] + j1_pt[2][0] * wa[2],
                        j1_pt[0][1] * wa[0] + j1_pt[1][1] * wa[1] + j1_pt[2][1] * wa[2],
                        j1_pt[0][2] * wa[0] + j1_pt[1][2] * wa[1] + j1_pt[2][2] * wa[2],
                    ];
                    let w_j2 = [
                        j2_pt[0][0] * wa[0] + j2_pt[1][0] * wa[1] + j2_pt[2][0] * wa[2],
                        j2_pt[0][1] * wa[0] + j2_pt[1][1] * wa[1] + j2_pt[2][1] * wa[2],
                        j2_pt[0][2] * wa[0] + j2_pt[1][2] * wa[1] + j2_pt[2][2] * wa[2],
                    ];
                    let sca_conj_wk2 = sc_a.conj() * w_k2;
                    for b in 0..nb {
                        let (rb, sc_b) = cell.red_map[b];
                        if rb == usize::MAX {
                            continue;
                        }
                        let wb = qp.w_basis[b];
                        let m1 = w_j1[0] * wb[0] + w_j1[1] * wb[1] + w_j1[2] * wb[2];
                        let m2 = w_j2[0] * wb[0] + w_j2[1] * wb[1] + w_j2[2] * wb[2];
                        let j1_ab = sca_conj_wk2 * sc_b * m1;
                        let j2_ab = sca_conj_wk2 * sc_b.conj() * m2;
                        p.add_wirtinger_2x2(jv, ra, rb, j1_ab, j2_ab);
                    }
                }
            }
        }
    }
    max_nc
}

/// Builds the reference peak-phasor equilibrated RHS $\hat{\mathbf{b}}_{\text{ref}}$ and port incident power-waves $a_{\text{in},p}$ ($\text{W}^{1/2}$)
/// for a given total scale `power_scale` (so incident port powers equal `base_port_powers * power_scale`).
pub(crate) fn build_harmonic_drive_rhs(
    h: &DrivenAssembly,
    omega: f64,
    base_port_powers_w: &[f64],
    port_phases_rad: &[f64],
    power_scale: f64,
) -> (Vec<C>, Vec<C>, Vec<f64>) {
    let n_ports = h.ports.len();
    let mut rhs_hat = vec![c(0.0, 0.0); h.n_sys()];
    let mut a_in = vec![c(0.0, 0.0); n_ports];
    let mut p_in = vec![0.0; n_ports];
    for p in 0..n_ports {
        let pw = base_port_powers_w.get(p).copied().unwrap_or(0.0).max(0.0) * power_scale.max(0.0);
        let ph = port_phases_rad.get(p).copied().unwrap_or(0.0);
        p_in[p] = pw;
        if pw > 0.0 {
            let phase_c = c(ph.cos(), ph.sin());
            a_in[p] = phase_c * pw.sqrt();
            // Ports are unified on 1 W peak-phasor convention (E_peak for 1 W at a_in = 1)
            let amp_peak = phase_c * pw.sqrt();
            let port_rhs = h.ports[p].build_rhs_hat(h.n_sys(), omega, amp_peak, &h.waveports, &h.floquet_ports);
            for (ri, bi) in rhs_hat.iter_mut().zip(port_rhs) {
                *ri += bi;
            }
        }
    }
    (rhs_hat, a_in, p_in)
}

/// Computes outgoing complex power-wave amplitudes $b_{\text{out},p}$ ($\text{W}^{1/2}$) and powers $P_{\text{out},p} = |b_{\text{out},p}|^2$ (W)
/// from an equilibrated solution vector `y_hat` and incident amplitudes `a_in` ($\text{W}^{1/2}$).
pub(crate) fn compute_port_outputs(h: &DrivenAssembly, omega: f64, y_hat: &[C], a_in: &[C]) -> (Vec<C>, Vec<f64>) {
    let n_ports = h.ports.len();
    let mut b_out = Vec::with_capacity(n_ports);
    let mut p_out = Vec::with_capacity(n_ports);
    for p in 0..n_ports {
        let (z0_wave, _, _, _) = h.ports[p].excitation_coeffs_complex(omega, &h.waveports, &h.floquet_ports);
        let b_p = if h.ports[p].huygens_hat.is_some() {
            h.ports[p].eval_s_entry(false, omega, z0_wave, y_hat)
        } else {
            let v_peak = h.ports[p].recv_dot(y_hat);
            v_peak * crate::driven::inv_sqrt_2z_c(z0_wave) - a_in[p]
        };
        p_out.push(b_p.norm_sqr());
        b_out.push(b_p);
    }
    (b_out, p_out)
}

/// Computes time-averaged stored electric-mode energy $U \approx \frac{1}{2}\int_{\Omega\setminus\text{PML}} \varepsilon_0 \mathbf{E}^* \cdot \operatorname{Re}(\boldsymbol{\varepsilon}_r)\mathbf{E}\,\mathrm{d}V$ (Joules)
/// for peak-phasor unscaled reduced field `x_red` ($\text{V/m}$).
pub(crate) fn compute_stored_energy_3d(mesh: &Discretisation, h: &DrivenAssembly, x_red: &[C]) -> f64 {
    let x_full = h.red.expand(x_red);
    let geo = geometry(mesh);
    let quad = quad_rule(3, 4);
    let nb = h.ned.nb();
    let (mut w, mut cu) = (Vec::new(), Vec::new());
    let mut gs = [[0.0; 3]; 4];
    let mut u_sum = 0.0_f64;

    for ci in 0..mesh.n_cells() {
        if h.pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let cdofs = h.ned.cell_dofs(ci);
        if cdofs.iter().all(|&gd| x_full[gd as usize].re == 0.0 && x_full[gd as usize].im == 0.0) {
            continue;
        }
        let gid = h.ned.key_pairs(mesh, ci);
        for b in 0..4 {
            for k in 0..3 {
                gs[b][k] = geo.g[ci * 12 + b * 3 + k];
            }
        }
        let eps_c = h.eps_cells.get_cell(&mesh.cell_labels, ci);
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        for (q, l) in quad.lam.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            match &curved {
                Some(ct) => {
                    let gq = safe_curved_jacobian(ct, &lam, &gs);
                    basis3_keyed(h.order, &lam, &gq, &gid, &mut w, &mut cu);
                }
                None => basis3_keyed(h.order, &lam, &gs, &gid, &mut w, &mut cu),
            }
            let mut e_q = [c(0.0, 0.0); 3];
            for s in 0..nb {
                let cf = x_full[cdofs[s] as usize];
                e_q[0] += cf * w[s][0];
                e_q[1] += cf * w[s][1];
                e_q[2] += cf * w[s][2];
            }
            let mut e_eps_e = 0.0;
            for a in 0..3 {
                for b in 0..3 {
                    e_eps_e += eps_c[a][b].re * (e_q[a].conj() * e_q[b]).re;
                }
            }
            // Total stored EM energy of a resonant mode equals 2 * time-averaged electric energy = 2 * (1/4) eps0 int E^* eps E dV = (1/2) eps0 int E^* eps E dV.
            u_sum += 0.5 * EPS0 * e_eps_e * quad.w[q] * geo.vol[ci];
        }
    }
    u_sum * h.symmetry_factor
}

fn build_base_port_powers_w(spec: &NonlinearDrivenSpec, n_ports: usize) -> (Vec<f64>, f64) {
    if !spec.port_powers_w.is_empty() {
        let mut v = vec![0.0; n_ports];
        let mut tot = 0.0;
        for (i, &pw) in spec.port_powers_w.iter().take(n_ports).enumerate() {
            v[i] = pw.max(0.0);
            tot += v[i];
        }
        let p_nom = if tot > 0.0 { tot } else { 1.0 };
        for vi in &mut v {
            *vi /= p_nom;
        }
        (v, if spec.power_w > 0.0 && !spec.powers_w.is_empty() { tot.max(1.0) } else { tot })
    } else {
        let mut v = vec![0.0; n_ports];
        v[spec.drive_port.min(n_ports - 1)] = 1.0;
        (v, spec.power_w)
    }
}

fn solve_chi3_power_ramp(
    mesh: &Discretisation,
    asm: &NonlinearDrivenAssembly,
    t0: Instant,
) -> Result<NonlinearDrivenSolve, String> {
    let spec = &asm.spec;
    let h0 = &asm.harmonics[0];
    let nsys = h0.n_sys();
    let n_real = 2 * nsys;
    let omega = 2.0 * PI * asm.harmonic_freqs_hz[0];
    let pat = asm.single_pattern.as_ref().ok_or("missing single_pattern chi3 solve")?;

    let (unit_port_weights, default_power_w) = build_base_port_powers_w(spec, h0.ports.len());
    let powers: Vec<f64> = if !spec.powers_w.is_empty() {
        spec.powers_w.clone()
    } else if spec.n_steps > 1 {
        let p_hi = if spec.power_max_w > 0.0 { spec.power_max_w } else { default_power_w };
        (0..spec.n_steps)
            .map(|k| spec.power_min_w + (p_hi - spec.power_min_w) * (k as f64) / ((spec.n_steps - 1) as f64))
            .collect()
    } else {
        vec![default_power_w]
    };

    let mut y_prev = vec![0.0_f64; n_real];
    let mut prev_p = 0.0_f64;
    let mut steps = Vec::with_capacity(powers.len());
    let mut tot_iters = 0usize;
    let mut tot_facs = 0usize;
    let mut tot_sym = 0usize;

    // Optional JFNK linear preconditioner factored once at zero field:
    let jfnk_pc = if spec.nl_solver == NonlinearSolverKind::Jfnk {
        let mut dummy_res = vec![0.0; n_real];
        let mut j0_vals = pat.zero_values();
        eval_chi3_residual_and_jacobian(asm, &y_prev, &vec![c(0.0, 0.0); nsys], &mut dummy_res, Some(&mut j0_vals));
        let j0_csr = pat.into_csr(j0_vals);
        let mut fac = ShiftedFactorization::new(&j0_csr, None, Definiteness::General).map_err(|e| e.to_string())?;
        fac.set_shift(0.0).map_err(|e| e.to_string())?;
        tot_facs += 1;
        tot_sym += 1;
        Some(FactoredRealPc { fac })
    } else {
        None
    };

    let run_one_power =
        |p_target: f64,
         y_init: &[f64]|
         -> Result<(femcore::linalg::snes::NonlinearResult<f64>, Vec<C>, Vec<C>, Vec<f64>), String> {
            let (rhs_hat, a_in, p_in) =
                build_harmonic_drive_rhs(h0, omega, &unit_port_weights, &spec.port_phases_rad, p_target);
            let rhs_norm = rhs_hat.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
            let atol = (1e-14 * rhs_norm).max(1e-30);

            let nl_res = match spec.nl_solver {
                NonlinearSolverKind::Newton => {
                    let mut f_clos = |x: &[f64], out: &mut [f64]| {
                        eval_chi3_residual_and_jacobian(asm, x, &rhs_hat, out, None);
                    };
                    let mut j_clos = |x: &[f64]| -> RCsr {
                        let mut dummy = vec![0.0; n_real];
                        let mut jv = pat.zero_values();
                        eval_chi3_residual_and_jacobian(asm, x, &rhs_hat, &mut dummy, Some(&mut jv));
                        pat.into_csr(jv)
                    };
                    let opts = NewtonOptions {
                        rtol: spec.rtol,
                        atol,
                        stol: 1e-13,
                        max_it: spec.max_it,
                        line_search: LineSearch::default(),
                        jacobian_lag: 1,
                        definiteness: Definiteness::General,
                    };
                    newton(&mut f_clos, &mut j_clos, y_init, &opts).map_err(|e| format!("chi3 Newton failed: {e}"))?
                }
                NonlinearSolverKind::Jfnk => {
                    let mut f_clos = |x: &[f64], out: &mut [f64]| {
                        eval_chi3_residual_and_jacobian(asm, x, &rhs_hat, out, None);
                    };
                    let opts = JfnkOptions {
                        rtol: spec.rtol,
                        atol,
                        max_it: spec.max_it,
                        line_search: LineSearch::default(),
                        ..Default::default()
                    };
                    jfnk(&mut f_clos, y_init, jfnk_pc.as_ref().map(|p| p as &dyn Preconditioner<f64>), &opts)
                }
            };
            Ok((nl_res, rhs_hat, a_in, p_in))
        };

    for &pw in &powers {
        femcore::progress::check()?;
        // Adaptive homotopy sub-stepping when a large jump into stiff FCA/FCD saturation exceeds Newton's single-step basin:
        let mut pending = vec![pw];
        let mut bisections = 0usize;
        let mut final_iters = 0usize;
        let mut final_rnorm = 0.0_f64;
        let mut rhs_hat = Vec::new();
        let mut a_in = Vec::new();
        let mut p_in = Vec::new();

        while let Some(p_try) = pending.pop() {
            femcore::progress::check()?;
            let mut y_init = if prev_p > 0.0 && p_try > 0.0 {
                let ratio = (p_try / prev_p).sqrt();
                y_prev.iter().map(|&v| v * ratio).collect::<Vec<f64>>()
            } else {
                y_prev.clone()
            };
            if p_try == 0.0 {
                y_init.fill(0.0);
            }

            let (mut nl_res, mut rh, mut ai, mut pi) = run_one_power(p_try, &y_init)?;
            if !nl_res.converged() && prev_p > 0.0 && p_try > prev_p {
                // Under strong TPA/FCA clamping, unscaled y_prev is often closer than sqrt(p_try/prev_p) * y_prev:
                let (nl_alt, rh_alt, ai_alt, pi_alt) = run_one_power(p_try, &y_prev)?;
                tot_iters += nl_res.iterations;
                tot_facs += nl_res.factorizations;
                tot_sym += nl_res.symbolic_analyses;
                nl_res = nl_alt;
                rh = rh_alt;
                ai = ai_alt;
                pi = pi_alt;
            }

            if nl_res.converged() {
                tot_iters += nl_res.iterations;
                tot_facs += nl_res.factorizations;
                tot_sym += nl_res.symbolic_analyses;
                y_prev.copy_from_slice(&nl_res.x);
                prev_p = p_try;
                if pending.is_empty() {
                    final_iters = nl_res.iterations;
                    final_rnorm = *nl_res.residual_norms.last().unwrap_or(&0.0);
                    rhs_hat = rh;
                    a_in = ai;
                    p_in = pi;
                }
            } else if bisections < 16 && (p_try - prev_p).abs() > 1e-12 * p_try.abs().max(1e-30) {
                tot_iters += nl_res.iterations;
                tot_facs += nl_res.factorizations;
                tot_sym += nl_res.symbolic_analyses;
                let p_mid = 0.5 * (prev_p + p_try);
                pending.push(p_try);
                pending.push(p_mid);
                bisections += 1;
            } else {
                return Err(format!(
                    "chi3 nonlinear solver did not converge at P_in = {p_try:.4e} W: {:?} (residual = {:.3e})",
                    nl_res.reason,
                    nl_res.residual_norms.last().copied().unwrap_or(f64::NAN)
                ));
            }
        }

        let mut res_chk = vec![0.0; n_real];
        let max_nc = eval_chi3_residual_and_jacobian(asm, &y_prev, &rhs_hat, &mut res_chk, None);
        let y_hat_c = join_real_to_complex(&y_prev);
        let x_red: Vec<C> = y_hat_c.iter().take(h0.nred).zip(&h0.d_ruiz).map(|(&y, &d)| y * d).collect();
        let (b_out, p_out) = compute_port_outputs(h0, omega, &y_hat_c, &a_in);
        let u_j = compute_stored_energy_3d(mesh, h0, &x_red);

        steps.push(NonlinearDrivenStep {
            power_in_w: pw,
            x_red: vec![x_red],
            port_p_in_w: vec![p_in],
            port_p_out_w: vec![p_out],
            port_b_out: vec![b_out],
            stored_energy_j: u_j,
            max_carrier_density_m3: max_nc,
            tangent_alpha: 1.0,
            newton_iterations: final_iters,
            residual_norm: final_rnorm,
        });
    }

    Ok(NonlinearDrivenSolve {
        steps,
        turning_point_powers_w: Vec::new(),
        total_newton_iterations: tot_iters,
        total_factorizations: tot_facs,
        symbolic_analyses: tot_sym,
        solve_seconds: t0.elapsed().as_secs_f64(),
    })
}

/// Solves single-tone $\chi^{(3)}$ Harmonic Balance FEM along a Keller **pseudo-arclength continuation** path
/// parameterized by $\alpha = \sqrt{P_{\text{in}} / P_{\text{ref}}} \ge 0$, using a nonsingular $(2N_{\text{red}} + 1)$
/// bordered sparse LU factorization to traverse upper and lower optical-bistability turning points cleanly.
fn solve_chi3_arclength(
    mesh: &Discretisation,
    asm: &NonlinearDrivenAssembly,
    t0: Instant,
) -> Result<NonlinearDrivenSolve, String> {
    let spec = &asm.spec;
    let h0 = &asm.harmonics[0];
    let nsys = h0.n_sys();
    let n_real = 2 * nsys;
    let border = n_real;
    let omega = 2.0 * PI * asm.harmonic_freqs_hz[0];
    let s_pat = asm.single_pattern.as_ref().ok_or("missing single_pattern")?;
    let b_pat = asm.bordered_pattern.as_ref().ok_or("missing bordered_pattern")?;

    let (unit_port_weights, default_power_w) = build_base_port_powers_w(spec, h0.ports.len());
    let p_max = if spec.power_max_w > 0.0 {
        spec.power_max_w
    } else if !spec.powers_w.is_empty() {
        spec.powers_w.iter().copied().fold(0.0, f64::max)
    } else {
        default_power_w.max(1e-6)
    };
    let p_ref = p_max.max(1e-30);
    let alpha_stop = 1.0_f64; // alpha = sqrt(P / P_ref), so alpha = 1 corresponds to P = p_max!

    let (rhs_ref_hat, a_in_ref, p_in_ref) =
        build_harmonic_drive_rhs(h0, omega, &unit_port_weights, &spec.port_phases_rad, p_ref);
    let mut f_alpha = vec![0.0; n_real]; // dF / d(alpha) = -b_ref_real
    for r in 0..nsys {
        f_alpha[2 * r] = -rhs_ref_hat[r].re;
        f_alpha[2 * r + 1] = -rhs_ref_hat[r].im;
    }
    let rhs_ref_norm = f_alpha.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30);

    // 1. Compute linear response v0 = J(0)^(-1) * b_ref_real to calibrate balanced Keller field scale y_scale = ||v0||_2:
    let mut y_cur = vec![0.0; n_real];
    let mut alpha_cur = (spec.power_min_w.max(0.0) / p_ref).sqrt();
    let mut res_buf = vec![0.0; n_real];
    let mut j0_single = s_pat.zero_values();
    eval_chi3_residual_and_jacobian(asm, &y_cur, &vec![c(0.0, 0.0); nsys], &mut res_buf, Some(&mut j0_single));
    let j0_row_scale = (j0_single.iter().map(|v| v * v).sum::<f64>() / (n_real.max(1) as f64)).sqrt().max(1.0);

    // Equilibrate column `border` by 1 / rhs_ref_norm (unknown = rhs_ref_norm * d_alpha) and row `border` by v0_norm
    // so every block of the bordered matrix is O(1) even inside ultra-high-Q (Q >= 1e5) resonators!
    let inv_rhs_norm = 1.0 / rhs_ref_norm;
    let f_alpha_unit: Vec<f64> = f_alpha.iter().map(|&v| v * inv_rhs_norm).collect();
    let assemble_bordered = |j_single: &[f64], wy_scaled: &[f64], w_alpha_col: f64| -> RCsr {
        let mut b_vals = b_pat.zero_values();
        for r in 0..n_real {
            let s0 = s_pat.indptr[r];
            let s1 = s_pat.indptr[r + 1];
            for p in s0..s1 {
                b_pat.add_entry(&mut b_vals, r, s_pat.indices[p], j_single[p]);
            }
            b_pat.add_entry(&mut b_vals, r, border, f_alpha_unit[r]);
            b_pat.add_entry(&mut b_vals, border, r, wy_scaled[r]);
        }
        b_pat.add_entry(&mut b_vals, border, border, w_alpha_col);
        b_pat.into_csr(b_vals)
    };

    // Factor bordered matrix at (0, 0) with wy = 0, w_alpha_col = 1 => solves J(0) v0 + f_alpha_unit * (rhs_ref_norm * 1) = 0:
    let zero_wy = vec![0.0; n_real];
    let b0_csr = assemble_bordered(&j0_single, &zero_wy, 1.0);
    let mut fac = ShiftedFactorization::new(&b0_csr, None, Definiteness::General).map_err(|e| e.to_string())?;
    fac.set_shift(0.0).map_err(|e| e.to_string())?;
    let mut tang_rhs = vec![0.0; n_real + 1];
    tang_rhs[border] = rhs_ref_norm;
    fac.solve_block_in_place(&mut tang_rhs, 1).map_err(|e| e.to_string())?;
    let v0_norm = tang_rhs[..n_real].iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30);
    let inv_yscale2 = 1.0 / (v0_norm * v0_norm);

    let normalize_w = |ty: &mut [f64], ta: &mut f64| {
        let ny2: f64 = ty.iter().map(|v| v * v).sum();
        let nrm = (ny2 * inv_yscale2 + (*ta) * (*ta)).sqrt().max(1e-30);
        for v in ty.iter_mut() {
            *v /= nrm;
        }
        *ta /= nrm;
    };

    let mut t_y: Vec<f64> = tang_rhs[..n_real].to_vec();
    let mut t_alpha = tang_rhs[border] * inv_rhs_norm;
    normalize_w(&mut t_y, &mut t_alpha);

    // If power_min_w > 0, converge the starting point at alpha_cur first!
    if alpha_cur > 0.0 {
        for i in 0..n_real {
            y_cur[i] = alpha_cur * tang_rhs[i];
        }
        let rhs_start: Vec<C> = rhs_ref_hat.iter().map(|&z| z * alpha_cur).collect();
        let mut f_clos = |x: &[f64], out: &mut [f64]| {
            eval_chi3_residual_and_jacobian(asm, x, &rhs_start, out, None);
        };
        let mut j_clos = |x: &[f64]| -> RCsr {
            let mut dummy = vec![0.0; n_real];
            let mut jv = s_pat.zero_values();
            eval_chi3_residual_and_jacobian(asm, x, &rhs_start, &mut dummy, Some(&mut jv));
            s_pat.into_csr(jv)
        };
        let start_res = newton(
            &mut f_clos,
            &mut j_clos,
            &y_cur,
            &NewtonOptions { rtol: spec.rtol, atol: 1e-13 * rhs_ref_norm, max_it: spec.max_it, ..Default::default() },
        )
        .map_err(|e| e.to_string())?;
        if !start_res.converged() {
            return Err("arclength start point failed to converge".into());
        }
        y_cur = start_res.x;
    }

    let make_step_record = |y_vec: &[f64], alpha_val: f64, ta: f64, iters: usize, rnorm: f64| -> NonlinearDrivenStep {
        let pw = alpha_val * alpha_val * p_ref;
        let rhs_cur: Vec<C> = rhs_ref_hat.iter().map(|&z| z * alpha_val).collect();
        let a_in_cur: Vec<C> = a_in_ref.iter().map(|&z| z * alpha_val).collect();
        let p_in_cur: Vec<f64> = p_in_ref.iter().map(|&p| p * alpha_val * alpha_val).collect();
        let mut rchk = vec![0.0; n_real];
        let max_nc = eval_chi3_residual_and_jacobian(asm, y_vec, &rhs_cur, &mut rchk, None);
        let y_hat_c = join_real_to_complex(y_vec);
        let x_red: Vec<C> = y_hat_c.iter().take(h0.nred).zip(&h0.d_ruiz).map(|(&y, &d)| y * d).collect();
        let (b_out, p_out) = compute_port_outputs(h0, omega, &y_hat_c, &a_in_cur);
        let u_j = compute_stored_energy_3d(mesh, h0, &x_red);
        NonlinearDrivenStep {
            power_in_w: pw,
            x_red: vec![x_red],
            port_p_in_w: vec![p_in_cur],
            port_p_out_w: vec![p_out],
            port_b_out: vec![b_out],
            stored_energy_j: u_j,
            max_carrier_density_m3: max_nc,
            tangent_alpha: ta,
            newton_iterations: iters,
            residual_norm: rnorm,
        }
    };

    let mut steps = Vec::new();
    steps.push(make_step_record(&y_cur, alpha_cur, t_alpha, 0, 0.0));

    let mut ds = spec.arclength_ds.clamp(1e-4, 0.5);
    let ds_min = 1e-5;
    let ds_max = (2.5 * spec.arclength_ds).clamp(0.02, 0.35);
    let mut s_cur = 0.0_f64;
    let mut turning_points_w = Vec::new();
    let mut tot_iters = 0usize;

    for _step_idx in 0..spec.arclength_max_steps {
        femcore::progress::check()?;
        let wy: Vec<f64> = t_y.iter().map(|&v| v * inv_yscale2).collect();
        let wy_scaled: Vec<f64> = t_y.iter().map(|&v| v / v0_norm).collect();
        let w_alpha = t_alpha;
        let w_alpha_col = v0_norm * t_alpha * inv_rhs_norm;

        let mut accepted = None;
        for _retry in 0..8 {
            // Predictor:
            let mut y_m: Vec<f64> = y_cur.iter().zip(&t_y).map(|(&y, &ty)| y + ds * ty).collect();
            let mut alpha_m = alpha_cur + ds * t_alpha;
            if alpha_m < 0.0 {
                ds *= 0.5;
                if ds < ds_min {
                    break;
                }
                continue;
            }

            // Bordered Newton corrector on (y, alpha):
            let mut converged = false;
            let mut it_used = 0usize;
            let mut final_res = f64::INFINITY;
            let mut j_single = s_pat.zero_values();

            for it in 0..spec.max_it {
                let rhs_m: Vec<C> = rhs_ref_hat.iter().map(|&z| z * alpha_m).collect();
                eval_chi3_residual_and_jacobian(asm, &y_m, &rhs_m, &mut res_buf, Some(&mut j_single));
                let mut n_constraint = -ds;
                for i in 0..n_real {
                    n_constraint += wy[i] * (y_m[i] - y_cur[i]);
                }
                n_constraint += w_alpha * (alpha_m - alpha_cur);

                let f_norm = res_buf.iter().map(|v| v * v).sum::<f64>().sqrt();
                let y_norm = y_m.iter().map(|v| v * v).sum::<f64>().sqrt();
                let op_scale = rhs_ref_norm + j0_row_scale * y_norm;
                let f_tol = (spec.rtol * rhs_ref_norm).max(5e-13 * op_scale);
                let n_tol = spec.rtol.max(1e-12) * ds.max(1.0);
                final_res = f_norm / op_scale.max(1e-30);
                if f_norm <= f_tol && n_constraint.abs() <= n_tol {
                    converged = true;
                    it_used = it;
                    break;
                }

                let b_csr = assemble_bordered(&j_single, &wy_scaled, w_alpha_col);
                if fac.replace_matrices(&b_csr, None).is_err() || fac.set_shift(0.0).is_err() {
                    break;
                }
                let mut delta = Vec::with_capacity(n_real + 1);
                for &fi in &res_buf {
                    delta.push(-fi);
                }
                delta.push(-v0_norm * n_constraint);
                if fac.solve_block_in_place(&mut delta, 1).is_err() || delta.iter().any(|v| !v.is_finite()) {
                    break;
                }
                let d_alpha = delta[border] * inv_rhs_norm;

                // Damped step if alpha_m + d_alpha would cross below 0:
                let mut damp = 1.0_f64;
                if alpha_m + d_alpha < 0.0 {
                    damp = (0.8 * alpha_m / (-d_alpha).max(1e-30)).clamp(0.05, 1.0);
                }
                for i in 0..n_real {
                    y_m[i] += damp * delta[i];
                }
                alpha_m += damp * d_alpha;
                it_used = it + 1;
            }

            if converged && alpha_m >= 0.0 {
                // Solve for next unit tangent on the converged bordered Jacobian!
                let rhs_m: Vec<C> = rhs_ref_hat.iter().map(|&z| z * alpha_m).collect();
                eval_chi3_residual_and_jacobian(asm, &y_m, &rhs_m, &mut res_buf, Some(&mut j_single));
                let b_csr = assemble_bordered(&j_single, &wy_scaled, w_alpha_col);
                if fac.replace_matrices(&b_csr, None).is_ok() && fac.set_shift(0.0).is_ok() {
                    let mut next_t = vec![0.0; n_real + 1];
                    next_t[border] = v0_norm;
                    if fac.solve_block_in_place(&mut next_t, 1).is_ok() && next_t.iter().all(|v| v.is_finite()) {
                        let mut nt_y = next_t[..n_real].to_vec();
                        let mut nt_a = next_t[border] * inv_rhs_norm;
                        normalize_w(&mut nt_y, &mut nt_a);
                        accepted = Some((y_m, alpha_m, nt_y, nt_a, it_used, final_res));
                        break;
                    }
                }
            }

            ds *= 0.5;
            if ds < ds_min {
                break;
            }
        }

        let Some((y_next, alpha_next, nt_y, nt_a, it_used, final_res)) = accepted else {
            return Err(format!(
                "pseudo-arclength continuation stalled near P_in = {:.4e} W (ds dropped below {ds_min:.1e})",
                alpha_cur * alpha_cur * p_ref
            ));
        };

        tot_iters += it_used;
        let ds_used = ds;

        // Detect saddle-node turning point when t_alpha changes sign between s_cur and s_cur + ds_used!
        if (t_alpha > 0.0 && nt_a <= 0.0) || (t_alpha < 0.0 && nt_a >= 0.0) {
            // Cubic Hermite interpolation of alpha(s) for s = u * ds_used, u in [0, 1]:
            // alpha(u) = (2u^3 - 3u^2 + 1) a0 + (u^3 - 2u^2 + u) (ds * ta0) + (-2u^3 + 3u^2) a1 + (u^3 - u^2) (ds * ta1)
            // Find root of alpha'(u) = 0 in [0, 1] by bisection (monotone derivative near simple fold):
            let a0 = alpha_cur;
            let a1 = alpha_next;
            let m0 = ds_used * t_alpha;
            let m1 = ds_used * nt_a;
            let d_hermite = |u: f64| -> f64 {
                (6.0 * u * u - 6.0 * u) * (a0 - a1) + (3.0 * u * u - 4.0 * u + 1.0) * m0 + (3.0 * u * u - 2.0 * u) * m1
            };
            let eval_hermite = |u: f64| -> f64 {
                let u2 = u * u;
                let u3 = u2 * u;
                (2.0 * u3 - 3.0 * u2 + 1.0) * a0
                    + (u3 - 2.0 * u2 + u) * m0
                    + (-2.0 * u3 + 3.0 * u2) * a1
                    + (u3 - u2) * m1
            };
            let mut lo = 0.0_f64;
            let mut hi = 1.0_f64;
            let d_lo = d_hermite(lo);
            for _ in 0..50 {
                let mid = 0.5 * (lo + hi);
                let dm = d_hermite(mid);
                if (d_lo >= 0.0 && dm >= 0.0) || (d_lo <= 0.0 && dm <= 0.0) {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let alpha_star = eval_hermite(0.5 * (lo + hi)).max(0.0);
            turning_points_w.push(alpha_star * alpha_star * p_ref);
        }

        s_cur += ds_used;
        let _ = s_cur;
        y_cur = y_next;
        alpha_cur = alpha_next;
        t_y = nt_y;
        t_alpha = nt_a;

        steps.push(make_step_record(&y_cur, alpha_cur, t_alpha, it_used, final_res));

        // Stop cleanly once we are on the forward upper branch (t_alpha > 0) and have reached P_max (alpha >= 1.0):
        if alpha_cur >= alpha_stop && t_alpha > 0.0 {
            break;
        }

        // Gentle step adaptation: hold step steady near folds (|t_alpha| <= 0.35) and grow mildly on smooth branches:
        if it_used <= 3 && t_alpha.abs() > 0.35 {
            ds = (ds * 1.15).min(ds_max);
        } else if it_used >= 7 {
            ds = (ds * 0.75).max(ds_min);
        }
    }

    let stats = fac.stats();
    Ok(NonlinearDrivenSolve {
        steps,
        turning_point_powers_w: turning_points_w,
        total_newton_iterations: tot_iters,
        total_factorizations: stats.numeric_count,
        symbolic_analyses: stats.symbolic_count,
        solve_seconds: t0.elapsed().as_secs_f64(),
    })
}

// =============================================================================================
// Multi-Harmonic Chi^(2) (SHG / SFG / DFG / OPA) & Two-Tone Chi^(3) XPM Residual + Jacobian
// =============================================================================================

/// Evaluates the coupled real residual and (optionally) exact Wirtinger block Jacobian on `asm.coupled_pattern`
/// for multi-harmonic `shg` ($2$ harmonics), `chi3_xpm` ($2$ harmonics), or `sfg`/`dfg`/`opa` ($3$ harmonics).
pub fn eval_chi2_residual_and_jacobian(
    asm: &NonlinearDrivenAssembly,
    y_real: &[f64],
    rhs_hats: &[Vec<C>],
    include_backaction: bool,
    res_out: &mut [f64],
    mut jac_vals: Option<&mut [f64]>,
) {
    let m_cnt = asm.harmonics.len();
    let mut offsets = vec![0usize; m_cnt + 1];
    let mut c_offsets = vec![0usize; m_cnt + 1];
    for m in 0..m_cnt {
        c_offsets[m + 1] = c_offsets[m] + asm.harmonics[m].n_sys();
        offsets[m + 1] = offsets[m] + 2 * asm.harmonics[m].n_sys();
    }

    let omegas: Vec<f64> = asm.harmonic_freqs_hz.iter().map(|&f| 2.0 * PI * f).collect();
    let k0_2: Vec<f64> = omegas.iter().map(|&w| (w / C0).powi(2)).collect();

    let y_c: Vec<Vec<C>> = (0..m_cnt).map(|m| join_real_to_complex(&y_real[offsets[m]..offsets[m + 1]])).collect();

    let pat = asm.coupled_pattern.as_ref();
    if let Some(jv) = jac_vals.as_deref_mut() {
        jv.fill(0.0);
    }

    // Linear curl-curl blocks A_m(omega_m) y_m - rhs_m:
    for m in 0..m_cnt {
        let h = &asm.harmonics[m];
        let a_lin = h.assemble_matrix_at(omegas[m]);
        let base_r = offsets[m];
        let base_c = c_offsets[m];
        eval_linear_residual_compensated(&a_lin, &y_c[m], &rhs_hats[m], &mut res_out[base_r..base_r + 2 * h.n_sys()]);
        if let (Some(jv), Some(p)) = (jac_vals.as_deref_mut(), pat) {
            for r in 0..h.n_sys() {
                let (cols, vals) = a_lin.row(r);
                for (&col, &val) in cols.iter().zip(vals) {
                    p.add_wirtinger_2x2(jv, base_c + r, base_c + col as usize, val, c(0.0, 0.0));
                }
            }
        }
    }

    let n_active = asm.active_cells.first().map_or(0, Vec::len);
    for idx in 0..n_active {
        let dom = asm.active_cells[0][idx].dom;

        if asm.resolved_process == NonlinearProcess::Chi3Xpm {
            let Some(d3) = asm.chi3_domains.get(&dom) else { continue };
            let c1 = &asm.active_cells[0][idx];
            let c2 = &asm.active_cells[1][idx];
            let nb = c1.red_map.len();
            let mut x1 = vec![c(0.0, 0.0); nb];
            let mut x2 = vec![c(0.0, 0.0); nb];
            for s in 0..nb {
                let (r1, sc1) = c1.red_map[s];
                if r1 != usize::MAX {
                    x1[s] = sc1 * y_c[0][r1];
                }
                let (r2, sc2) = c2.red_map[s];
                if r2 != usize::MAX {
                    x2[s] = sc2 * y_c[1][r2];
                }
            }
            let a_mt = d3.a_mt;
            let b_mt = d3.b_mt;
            let kappa_i = 0.5 * C0 * EPS0 * d3.n0;
            let beta_tpa = d3.chi3.beta_tpa.unwrap_or(0.0);

            for q_idx in 0..c1.qpts.len() {
                let qp = &c1.qpts[q_idx];
                let mut e1 = [c(0.0, 0.0); 3];
                let mut e2 = [c(0.0, 0.0); 3];
                for s in 0..nb {
                    for k in 0..3 {
                        e1[k] += x1[s] * qp.w_basis[s][k];
                        e2[k] += x2[s] * qp.w_basis[s][k];
                    }
                }
                // SPM + Maker-Terhune XPM at (omega_1, omega_2):
                // P_NL(omega_2)/eps0 = SPM(E2) + A [(E1.E1^*) E2 + (E1^*.E2) E1] + B (E1.E2) E1^* - i (2 n0 / k0_2) beta_tpa I_1 E_2
                let (mut p1, mut j1_11, j2_11, _) = eval_chi3_point_wirtinger(d3, omegas[0], omegas[0] / C0, &e1);
                let (mut p2, mut j1_22, j2_22, _) = eval_chi3_point_wirtinger(d3, omegas[1], omegas[1] / C0, &e2);

                let e1_n2 = e1[0].norm_sqr() + e1[1].norm_sqr() + e1[2].norm_sqr();
                let e2_n2 = e2[0].norm_sqr() + e2[1].norm_sqr() + e2[2].norm_sqr();
                let e1c_e2 = e1[0].conj() * e2[0] + e1[1].conj() * e2[1] + e1[2].conj() * e2[2];
                let e1_e2 = e1[0] * e2[0] + e1[1] * e2[1] + e1[2] * e2[2];
                let x_tpa_2 = -2.0 * (d3.n0 / (omegas[1] / C0).max(1e-30)) * beta_tpa * kappa_i;
                let x_tpa_1 = -2.0 * (d3.n0 / (omegas[0] / C0).max(1e-30)) * beta_tpa * kappa_i;

                let mut j1_21 = [[c(0.0, 0.0); 3]; 3];
                let mut j2_21 = [[c(0.0, 0.0); 3]; 3];
                let mut j1_12 = [[c(0.0, 0.0); 3]; 3];
                let mut j2_12 = [[c(0.0, 0.0); 3]; 3];

                for i in 0..3 {
                    let xpm_2 = e2[i] * c(a_mt * e1_n2, x_tpa_2 * e1_n2)
                        + e1[i] * (a_mt * e1c_e2)
                        + e1[i].conj() * (b_mt * e1_e2);
                    p2[i] += xpm_2;
                    j1_22[i][i] += c(a_mt * e1_n2, x_tpa_2 * e1_n2);
                    for m in 0..3 {
                        j1_22[i][m] += e1[i] * e1[m].conj() * a_mt + e1[i].conj() * e1[m] * b_mt;
                        j1_21[i][m] += e2[i] * e1[m].conj() * c(a_mt, x_tpa_2) + e1[i].conj() * e2[m] * b_mt;
                        if i == m {
                            j1_21[i][m] += e1c_e2 * a_mt;
                        }
                        j2_21[i][m] += e2[i] * e1[m] * c(a_mt, x_tpa_2) + e1[i] * e2[m] * a_mt;
                        if i == m {
                            j2_21[i][m] += e1_e2 * b_mt;
                        }
                    }

                    if include_backaction {
                        let xpm_1 = e1[i] * c(a_mt * e2_n2, x_tpa_1 * e2_n2)
                            + e2[i] * (a_mt * e1c_e2.conj())
                            + e2[i].conj() * (b_mt * e1_e2);
                        p1[i] += xpm_1;
                        j1_11[i][i] += c(a_mt * e2_n2, x_tpa_1 * e2_n2);
                        for m in 0..3 {
                            j1_11[i][m] += e2[i] * e2[m].conj() * a_mt + e2[i].conj() * e2[m] * b_mt;
                            j1_12[i][m] += e1[i] * e2[m].conj() * c(a_mt, x_tpa_1) + e2[i].conj() * e1[m] * b_mt;
                            if i == m {
                                j1_12[i][m] += e1c_e2.conj() * a_mt;
                            }
                            j2_12[i][m] += e1[i] * e2[m] * c(a_mt, x_tpa_1) + e2[i] * e1[m] * a_mt;
                            if i == m {
                                j2_12[i][m] += e1_e2 * b_mt;
                            }
                        }
                    }
                }

                let p_arr = [p1, p2];
                let cells_pair = [c1, c2];
                for m_row in 0..2 {
                    let w_k2 = -k0_2[m_row] * qp.wq_vol;
                    let base_r = offsets[m_row];
                    for a in 0..nb {
                        let (ra, sc_a) = cells_pair[m_row].red_map[a];
                        if ra == usize::MAX {
                            continue;
                        }
                        let wa = qp.w_basis[a];
                        let dot_wp = p_arr[m_row][0] * wa[0] + p_arr[m_row][1] * wa[1] + p_arr[m_row][2] * wa[2];
                        let contrib = sc_a.conj() * dot_wp * w_k2;
                        res_out[base_r + 2 * ra] += contrib.re;
                        res_out[base_r + 2 * ra + 1] += contrib.im;
                    }
                }

                if let (Some(jv), Some(p)) = (jac_vals.as_deref_mut(), pat) {
                    let blocks = [
                        (0usize, 0usize, &j1_11, &j2_11),
                        (0usize, 1usize, &j1_12, &j2_12),
                        (1usize, 0usize, &j1_21, &j2_21),
                        (1usize, 1usize, &j1_22, &j2_22),
                    ];
                    for (mr, mc, j1_b, j2_b) in blocks {
                        if !include_backaction && mr == 0 && mc == 1 {
                            continue;
                        }
                        let w_k2 = -k0_2[mr] * qp.wq_vol;
                        let bc_r = c_offsets[mr];
                        let bc_c = c_offsets[mc];
                        for a in 0..nb {
                            let (ra, sc_a) = cells_pair[mr].red_map[a];
                            if ra == usize::MAX {
                                continue;
                            }
                            let wa = qp.w_basis[a];
                            let sca_w = sc_a.conj() * w_k2;
                            for b in 0..nb {
                                let (rb, sc_b) = cells_pair[mc].red_map[b];
                                if rb == usize::MAX {
                                    continue;
                                }
                                let wb = qp.w_basis[b];
                                let (mut m1, mut m2) = (c(0.0, 0.0), c(0.0, 0.0));
                                for ii in 0..3 {
                                    for mm in 0..3 {
                                        let wab = wa[ii] * wb[mm];
                                        m1 += j1_b[ii][mm] * wab;
                                        m2 += j2_b[ii][mm] * wab;
                                    }
                                }
                                p.add_wirtinger_2x2(
                                    jv,
                                    bc_r + ra,
                                    bc_c + rb,
                                    sca_w * sc_b * m1,
                                    sca_w * sc_b.conj() * m2,
                                );
                            }
                        }
                    }
                }
            }
            continue;
        }

        // Second-order chi^(2): SHG (m_cnt == 2) or 3-wave SFG/DFG/OPA (m_cnt == 3):
        let Some(d2) = asm.chi2_domains.get(&dom) else { continue };
        let d_r3 = &d2.d_rank3;
        let nb = asm.active_cells[0][idx].red_map.len();

        if m_cnt == 2 {
            // Degenerate SHG (omega_2 = 2 omega_1):
            // P(omega_2)/eps0 = s_q * sum_{j,k} d_{ijk} E_{1,j} E_{1,k}
            // P(omega_1)/eps0 = 2 * s_q * sum_{i,k} d_{ijk} E_{2,i} E_{1,k}^* (when include_backaction)
            let c1 = &asm.active_cells[0][idx];
            let c2 = &asm.active_cells[1][idx];
            let mut x1 = vec![c(0.0, 0.0); nb];
            let mut x2 = vec![c(0.0, 0.0); nb];
            for s in 0..nb {
                let (r1, sc1) = c1.red_map[s];
                if r1 != usize::MAX {
                    x1[s] = sc1 * y_c[0][r1];
                }
                let (r2, sc2) = c2.red_map[s];
                if r2 != usize::MAX {
                    x2[s] = sc2 * y_c[1][r2];
                }
            }
            for q_idx in 0..c1.qpts.len() {
                let qp = &c1.qpts[q_idx];
                let sq = d2.qpm.poling_sign_at(qp.pos);
                let mut e1 = [c(0.0, 0.0); 3];
                let mut e2 = [c(0.0, 0.0); 3];
                for s in 0..nb {
                    for k in 0..3 {
                        e1[k] += x1[s] * qp.w_basis[s][k];
                        e2[k] += x2[s] * qp.w_basis[s][k];
                    }
                }
                let mut p_w2 = [c(0.0, 0.0); 3];
                let mut p_w1 = [c(0.0, 0.0); 3];
                // Local 3x3 Wirtinger derivatives:
                // d(P2_i/eps0)/dE1_m = 2 s_q sum_k d_{imk} E1_k  (holomorphic J1_{2,1})
                // d(P1_j/eps0)/dE2_m = 2 s_q sum_k d_{mjk} E1_k^* (holomorphic J1_{1,2})
                // d(P1_j/eps0)/dE1_m^* = 2 s_q sum_i d_{ijm} E2_i (conjugate J2_{1,1})
                let mut j1_21 = [[c(0.0, 0.0); 3]; 3];
                let mut j1_12 = [[c(0.0, 0.0); 3]; 3];
                let mut j2_11 = [[c(0.0, 0.0); 3]; 3];

                for i in 0..3 {
                    for j in 0..3 {
                        for k in 0..3 {
                            let dijk = sq * d_r3[i][j][k];
                            if dijk == 0.0 {
                                continue;
                            }
                            p_w2[i] += e1[j] * e1[k] * dijk;
                            j1_21[i][j] += e1[k] * (2.0 * dijk);
                            if include_backaction {
                                p_w1[j] += e2[i] * e1[k].conj() * (2.0 * dijk);
                                j1_12[j][i] += e1[k].conj() * (2.0 * dijk);
                                j2_11[j][k] += e2[i] * (2.0 * dijk);
                            }
                        }
                    }
                }

                let wk2_1 = -k0_2[0] * qp.wq_vol;
                let wk2_2 = -k0_2[1] * qp.wq_vol;
                let base_r1 = offsets[0];
                let base_r2 = offsets[1];
                for a in 0..nb {
                    let wa = qp.w_basis[a];
                    if include_backaction {
                        let (ra1, sc_a1) = c1.red_map[a];
                        if ra1 != usize::MAX {
                            let dot1 = p_w1[0] * wa[0] + p_w1[1] * wa[1] + p_w1[2] * wa[2];
                            let c_val = sc_a1.conj() * dot1 * wk2_1;
                            res_out[base_r1 + 2 * ra1] += c_val.re;
                            res_out[base_r1 + 2 * ra1 + 1] += c_val.im;
                        }
                    }
                    let (ra2, sc_a2) = c2.red_map[a];
                    if ra2 != usize::MAX {
                        let dot2 = p_w2[0] * wa[0] + p_w2[1] * wa[1] + p_w2[2] * wa[2];
                        let c_val = sc_a2.conj() * dot2 * wk2_2;
                        res_out[base_r2 + 2 * ra2] += c_val.re;
                        res_out[base_r2 + 2 * ra2 + 1] += c_val.im;
                    }
                }

                if let (Some(jv), Some(p)) = (jac_vals.as_deref_mut(), pat) {
                    let bc1 = c_offsets[0];
                    let bc2 = c_offsets[1];
                    for a in 0..nb {
                        let wa = qp.w_basis[a];
                        // Row in omega_2, col in omega_1 (J1_21):
                        let (ra2, sc_a2) = c2.red_map[a];
                        if ra2 != usize::MAX {
                            let sca_w2 = sc_a2.conj() * wk2_2;
                            for b in 0..nb {
                                let (rb1, sc_b1) = c1.red_map[b];
                                if rb1 == usize::MAX {
                                    continue;
                                }
                                let wb = qp.w_basis[b];
                                let mut m1 = c(0.0, 0.0);
                                for ii in 0..3 {
                                    for mm in 0..3 {
                                        m1 += j1_21[ii][mm] * (wa[ii] * wb[mm]);
                                    }
                                }
                                p.add_wirtinger_2x2(jv, bc2 + ra2, bc1 + rb1, sca_w2 * sc_b1 * m1, c(0.0, 0.0));
                            }
                        }
                        // Back-action rows in omega_1:
                        if include_backaction {
                            let (ra1, sc_a1) = c1.red_map[a];
                            if ra1 != usize::MAX {
                                let sca_w1 = sc_a1.conj() * wk2_1;
                                for b in 0..nb {
                                    let wb = qp.w_basis[b];
                                    // Col in omega_1 (J2_11):
                                    let (rb1, sc_b1) = c1.red_map[b];
                                    if rb1 != usize::MAX {
                                        let mut m2 = c(0.0, 0.0);
                                        for ii in 0..3 {
                                            for mm in 0..3 {
                                                m2 += j2_11[ii][mm] * (wa[ii] * wb[mm]);
                                            }
                                        }
                                        p.add_wirtinger_2x2(
                                            jv,
                                            bc1 + ra1,
                                            bc1 + rb1,
                                            c(0.0, 0.0),
                                            sca_w1 * sc_b1.conj() * m2,
                                        );
                                    }
                                    // Col in omega_2 (J1_12):
                                    let (rb2, sc_b2) = c2.red_map[b];
                                    if rb2 != usize::MAX {
                                        let mut m1 = c(0.0, 0.0);
                                        for ii in 0..3 {
                                            for mm in 0..3 {
                                                m1 += j1_12[ii][mm] * (wa[ii] * wb[mm]);
                                            }
                                        }
                                        p.add_wirtinger_2x2(jv, bc1 + ra1, bc2 + rb2, sca_w1 * sc_b2 * m1, c(0.0, 0.0));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        } else if m_cnt == 3 {
            // Non-degenerate 3-wave mixing (omega_3 = omega_1 + omega_2):
            // P_i(omega_3)/eps0 = 2 s_q sum_{j,k} d_{ijk} E_{1,j} E_{2,k}
            // P_j(omega_1)/eps0 = 2 s_q sum_{i,k} d_{ijk} E_{3,i} E_{2,k}^*
            // P_k(omega_2)/eps0 = 2 s_q sum_{i,j} d_{ijk} E_{3,i} E_{1,j}^*
            let c1 = &asm.active_cells[0][idx];
            let c2 = &asm.active_cells[1][idx];
            let c3 = &asm.active_cells[2][idx];
            let mut x1 = vec![c(0.0, 0.0); nb];
            let mut x2 = vec![c(0.0, 0.0); nb];
            let mut x3 = vec![c(0.0, 0.0); nb];
            for s in 0..nb {
                if c1.red_map[s].0 != usize::MAX {
                    x1[s] = c1.red_map[s].1 * y_c[0][c1.red_map[s].0];
                }
                if c2.red_map[s].0 != usize::MAX {
                    x2[s] = c2.red_map[s].1 * y_c[1][c2.red_map[s].0];
                }
                if c3.red_map[s].0 != usize::MAX {
                    x3[s] = c3.red_map[s].1 * y_c[2][c3.red_map[s].0];
                }
            }
            let undepleted_sfg = !include_backaction && asm.resolved_process == NonlinearProcess::Sfg;
            let undepleted_dfg =
                !include_backaction && matches!(asm.resolved_process, NonlinearProcess::Dfg | NonlinearProcess::Opa);

            for q_idx in 0..c1.qpts.len() {
                let qp = &c1.qpts[q_idx];
                let sq2 = 2.0 * d2.qpm.poling_sign_at(qp.pos);
                let mut e1 = [c(0.0, 0.0); 3];
                let mut e2 = [c(0.0, 0.0); 3];
                let mut e3 = [c(0.0, 0.0); 3];
                for s in 0..nb {
                    for k in 0..3 {
                        e1[k] += x1[s] * qp.w_basis[s][k];
                        e2[k] += x2[s] * qp.w_basis[s][k];
                        e3[k] += x3[s] * qp.w_basis[s][k];
                    }
                }
                let mut p_w = [[c(0.0, 0.0); 3]; 3];
                let mut j1_31 = [[c(0.0, 0.0); 3]; 3];
                let mut j1_32 = [[c(0.0, 0.0); 3]; 3];
                let mut j1_13 = [[c(0.0, 0.0); 3]; 3];
                let mut j2_12 = [[c(0.0, 0.0); 3]; 3];
                let mut j1_23 = [[c(0.0, 0.0); 3]; 3];
                let mut j2_21 = [[c(0.0, 0.0); 3]; 3];

                let active_w3 = !undepleted_dfg; // in undepleted DFG/OPA, pump omega_3 is fixed!
                let active_w12 = !undepleted_sfg; // in undepleted SFG, pumps omega_1 & omega_2 are fixed!

                for i in 0..3 {
                    for j in 0..3 {
                        for k in 0..3 {
                            let d_val = sq2 * d_r3[i][j][k];
                            if d_val == 0.0 {
                                continue;
                            }
                            if active_w3 {
                                p_w[2][i] += e1[j] * e2[k] * d_val;
                                j1_31[i][j] += e2[k] * d_val;
                                j1_32[i][k] += e1[j] * d_val;
                            }
                            if active_w12 {
                                p_w[0][j] += e3[i] * e2[k].conj() * d_val;
                                p_w[1][k] += e3[i] * e1[j].conj() * d_val;
                                j1_13[j][i] += e2[k].conj() * d_val;
                                j2_12[j][k] += e3[i] * d_val;
                                j1_23[k][i] += e1[j].conj() * d_val;
                                j2_21[k][j] += e3[i] * d_val;
                            }
                        }
                    }
                }

                let cells_3 = [c1, c2, c3];
                for m in 0..3 {
                    if (m == 2 && !active_w3) || (m < 2 && !active_w12) {
                        continue;
                    }
                    let wk2 = -k0_2[m] * qp.wq_vol;
                    let base_r = offsets[m];
                    for a in 0..nb {
                        let (ra, sc_a) = cells_3[m].red_map[a];
                        if ra == usize::MAX {
                            continue;
                        }
                        let wa = qp.w_basis[a];
                        let dot_m = p_w[m][0] * wa[0] + p_w[m][1] * wa[1] + p_w[m][2] * wa[2];
                        let cv = sc_a.conj() * dot_m * wk2;
                        res_out[base_r + 2 * ra] += cv.re;
                        res_out[base_r + 2 * ra + 1] += cv.im;
                    }
                }

                if let (Some(jv), Some(p)) = (jac_vals.as_deref_mut(), pat) {
                    let zero3 = [[c(0.0, 0.0); 3]; 3];
                    let couplings: &[(usize, usize, &[[C; 3]; 3], &[[C; 3]; 3], bool)] = &[
                        (2, 0, &j1_31, &zero3, active_w3),
                        (2, 1, &j1_32, &zero3, active_w3),
                        (0, 2, &j1_13, &zero3, active_w12),
                        (0, 1, &zero3, &j2_12, active_w12),
                        (1, 2, &j1_23, &zero3, active_w12),
                        (1, 0, &zero3, &j2_21, active_w12),
                    ];
                    for &(mr, mc, j1_b, j2_b, en) in couplings {
                        if !en {
                            continue;
                        }
                        let wk2 = -k0_2[mr] * qp.wq_vol;
                        let bcr = c_offsets[mr];
                        let bcc = c_offsets[mc];
                        for a in 0..nb {
                            let (ra, sc_a) = cells_3[mr].red_map[a];
                            if ra == usize::MAX {
                                continue;
                            }
                            let wa = qp.w_basis[a];
                            let sca_w = sc_a.conj() * wk2;
                            for b in 0..nb {
                                let (rb, sc_b) = cells_3[mc].red_map[b];
                                if rb == usize::MAX {
                                    continue;
                                }
                                let wb = qp.w_basis[b];
                                let (mut m1, mut m2) = (c(0.0, 0.0), c(0.0, 0.0));
                                for ii in 0..3 {
                                    for mm in 0..3 {
                                        let wab = wa[ii] * wb[mm];
                                        m1 += j1_b[ii][mm] * wab;
                                        m2 += j2_b[ii][mm] * wab;
                                    }
                                }
                                p.add_wirtinger_2x2(
                                    jv,
                                    bcr + ra,
                                    bcc + rb,
                                    sca_w * sc_b * m1,
                                    sca_w * sc_b.conj() * m2,
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

fn solve_multi_harmonic_coupled(
    mesh: &Discretisation,
    asm: &NonlinearDrivenAssembly,
    t0: Instant,
) -> Result<NonlinearDrivenSolve, String> {
    let spec = &asm.spec;
    let m_cnt = asm.harmonics.len();
    let omegas: Vec<f64> = asm.harmonic_freqs_hz.iter().map(|&f| 2.0 * PI * f).collect();
    let pat = asm.coupled_pattern.as_ref().ok_or("missing coupled_pattern")?;

    let mut offsets = vec![0usize; m_cnt + 1];
    for m in 0..m_cnt {
        offsets[m + 1] = offsets[m] + 2 * asm.harmonics[m].n_sys();
    }
    let n_tot_real = offsets[m_cnt];

    let (unit_pump_weights, default_power_w) = build_base_port_powers_w(spec, asm.harmonics[0].ports.len());
    let powers: Vec<f64> = if !spec.powers_w.is_empty() {
        spec.powers_w.clone()
    } else if spec.n_steps > 1 {
        let p_hi = if spec.power_max_w > 0.0 { spec.power_max_w } else { default_power_w };
        (0..spec.n_steps)
            .map(|k| spec.power_min_w + (p_hi - spec.power_min_w) * (k as f64) / ((spec.n_steps - 1) as f64))
            .collect()
    } else {
        vec![default_power_w]
    };

    let include_backaction = spec.coupling == Chi2CouplingMode::Depleted;
    let mut y_prev = vec![0.0_f64; n_tot_real];
    let mut steps = Vec::with_capacity(powers.len());
    let mut tot_iters = 0usize;
    let mut tot_facs = 0usize;
    let mut tot_sym = 0usize;

    // Optional JFNK block-diagonal linear preconditioner:
    let jfnk_pc = if spec.nl_solver == NonlinearSolverKind::Jfnk {
        let zero_rhs: Vec<Vec<C>> = asm.harmonics.iter().map(|h| vec![c(0.0, 0.0); h.n_sys()]).collect();
        let mut dummy = vec![0.0; n_tot_real];
        let mut j0_vals = pat.zero_values();
        eval_chi2_residual_and_jacobian(asm, &y_prev, &zero_rhs, include_backaction, &mut dummy, Some(&mut j0_vals));
        let j0_csr = pat.into_csr(j0_vals);
        let mut fac = ShiftedFactorization::new(&j0_csr, None, Definiteness::General).map_err(|e| e.to_string())?;
        fac.set_shift(0.0).map_err(|e| e.to_string())?;
        tot_facs += 1;
        tot_sym += 1;
        Some(FactoredRealPc { fac })
    } else {
        None
    };

    for (step_idx, &pw) in powers.iter().enumerate() {
        femcore::progress::check()?;

        // Assign drive powers to each harmonic according to process:
        let mut rhs_hats = Vec::with_capacity(m_cnt);
        let mut a_ins = Vec::with_capacity(m_cnt);
        let mut p_ins = Vec::with_capacity(m_cnt);

        for m in 0..m_cnt {
            let h = &asm.harmonics[m];
            let np = h.ports.len();
            let mut sig_weights = vec![0.0; np];
            sig_weights[spec.signal_port.min(np - 1)] = 1.0;
            let mut sig_phases = vec![0.0; np];
            sig_phases[spec.signal_port.min(np - 1)] = spec.signal_phase_rad;

            let (rh, ai, pi) = match asm.resolved_process {
                NonlinearProcess::Shg => {
                    if m == 0 {
                        build_harmonic_drive_rhs(h, omegas[m], &unit_pump_weights, &spec.port_phases_rad, pw)
                    } else {
                        build_harmonic_drive_rhs(h, omegas[m], &sig_weights, &sig_phases, spec.signal_power_w)
                    }
                }
                NonlinearProcess::Chi3Xpm | NonlinearProcess::Sfg => {
                    if m == 0 {
                        build_harmonic_drive_rhs(h, omegas[m], &unit_pump_weights, &spec.port_phases_rad, pw)
                    } else if m == 1 {
                        build_harmonic_drive_rhs(h, omegas[m], &sig_weights, &sig_phases, spec.signal_power_w)
                    } else {
                        build_harmonic_drive_rhs(h, omegas[m], &vec![0.0; np], &[], 0.0)
                    }
                }
                NonlinearProcess::Dfg | NonlinearProcess::Opa => {
                    // Harmonic 2 is the high-frequency pump omega_3 = omega_1 + omega_2; harmonic 0 is signal omega_1!
                    if m == 2 {
                        build_harmonic_drive_rhs(h, omegas[m], &unit_pump_weights, &spec.port_phases_rad, pw)
                    } else if m == 0 {
                        build_harmonic_drive_rhs(h, omegas[m], &sig_weights, &sig_phases, spec.signal_power_w)
                    } else {
                        build_harmonic_drive_rhs(h, omegas[m], &vec![0.0; np], &[], 0.0)
                    }
                }
                _ => build_harmonic_drive_rhs(h, omegas[m], &unit_pump_weights, &spec.port_phases_rad, pw),
            };
            rhs_hats.push(rh);
            a_ins.push(ai);
            p_ins.push(pi);
        }

        // Fast exact sequential solve for undepleted SHG / SFG (each harmonic is an N x N complex linear solve!):
        if !include_backaction && matches!(asm.resolved_process, NonlinearProcess::Shg | NonlinearProcess::Sfg) {
            let mut y_seq = vec![0.0_f64; n_tot_real];
            for m in 0..(m_cnt - 1) {
                let a_m = asm.harmonics[m].assemble_matrix_at(omegas[m]);
                let mut fac_m =
                    ShiftedFactorization::new(&a_m, None, Definiteness::General).map_err(|e| e.to_string())?;
                fac_m.set_shift(c(0.0, 0.0)).map_err(|e| e.to_string())?;
                let mut ym = rhs_hats[m].clone();
                fac_m.solve_block_in_place(&mut ym, 1).map_err(|e| e.to_string())?;
                tot_facs += 1;
                tot_sym += 1;
                for (i, &zi) in ym.iter().enumerate() {
                    y_seq[offsets[m] + 2 * i] = zi.re;
                    y_seq[offsets[m] + 2 * i + 1] = zi.im;
                }
            }
            let last = m_cnt - 1;
            let mut res_nl_eval = vec![0.0_f64; n_tot_real];
            eval_chi2_residual_and_jacobian(asm, &y_seq, &rhs_hats, false, &mut res_nl_eval, None);
            let n_last = asm.harmonics[last].n_sys();
            let mut rhs_last: Vec<C> = (0..n_last)
                .map(|i| c(-res_nl_eval[offsets[last] + 2 * i], -res_nl_eval[offsets[last] + 2 * i + 1]))
                .collect();
            let a_last = asm.harmonics[last].assemble_matrix_at(omegas[last]);
            let mut fac_last =
                ShiftedFactorization::new(&a_last, None, Definiteness::General).map_err(|e| e.to_string())?;
            fac_last.set_shift(c(0.0, 0.0)).map_err(|e| e.to_string())?;
            fac_last.solve_block_in_place(&mut rhs_last, 1).map_err(|e| e.to_string())?;
            tot_facs += 1;
            tot_sym += 1;
            for (i, &zi) in rhs_last.iter().enumerate() {
                y_seq[offsets[last] + 2 * i] = zi.re;
                y_seq[offsets[last] + 2 * i + 1] = zi.im;
            }
            y_prev.copy_from_slice(&y_seq);

            let mut x_reds = Vec::with_capacity(m_cnt);
            let mut port_b_outs = Vec::with_capacity(m_cnt);
            let mut port_p_outs = Vec::with_capacity(m_cnt);
            for m in 0..m_cnt {
                let h = &asm.harmonics[m];
                let ym_c = join_real_to_complex(&y_prev[offsets[m]..offsets[m + 1]]);
                let xr: Vec<C> = ym_c.iter().take(h.nred).zip(&h.d_ruiz).map(|(&y, &d)| y * d).collect();
                let (bo, po) = compute_port_outputs(h, omegas[m], &ym_c, &a_ins[m]);
                x_reds.push(xr);
                port_b_outs.push(bo);
                port_p_outs.push(po);
            }
            let u_j = compute_stored_energy_3d(mesh, &asm.harmonics[0], &x_reds[0]);
            steps.push(NonlinearDrivenStep {
                power_in_w: pw,
                x_red: x_reds,
                port_p_in_w: p_ins,
                port_p_out_w: port_p_outs,
                port_b_out: port_b_outs,
                stored_energy_j: u_j,
                max_carrier_density_m3: 0.0,
                tangent_alpha: 1.0,
                newton_iterations: 1,
                residual_norm: 0.0,
            });
            tot_iters += 1;
            continue;
        }

        // For JFNK, seed step 0 with one exact linear solve; for Newton, start directly from
        // `y_prev = 0` so iteration 1 computes the identical linear step while reusing symbolic LU
        // and preserving the true uncollapsed initial residual norm `f0 = ||rhs||`.
        let mut y_init = y_prev.clone();
        if step_idx == 0 && spec.nl_solver == NonlinearSolverKind::Jfnk {
            let mut seed_res = vec![0.0; n_tot_real];
            let mut j0_vals = pat.zero_values();
            eval_chi2_residual_and_jacobian(asm, &y_init, &rhs_hats, false, &mut seed_res, Some(&mut j0_vals));
            let j0_csr = pat.into_csr(j0_vals);
            if let Ok(mut fac) = ShiftedFactorization::new(&j0_csr, None, Definiteness::General) {
                if fac.set_shift(0.0).is_ok() {
                    let mut d1: Vec<f64> = seed_res.iter().map(|&v| -v).collect();
                    if fac.solve_block_in_place(&mut d1, 1).is_ok() {
                        y_init = d1;
                        tot_facs += 1;
                        tot_sym += 1;
                    }
                }
            }
        }

        let rhs_tot_norm: f64 = rhs_hats.iter().flat_map(|v| v.iter()).map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        let atol = (spec.rtol * rhs_tot_norm).max(1e-30);

        let nl_res = match spec.nl_solver {
            NonlinearSolverKind::Newton => {
                let mut f_clos = |x: &[f64], out: &mut [f64]| {
                    eval_chi2_residual_and_jacobian(asm, x, &rhs_hats, include_backaction, out, None);
                };
                let mut j_clos = |x: &[f64]| -> RCsr {
                    let mut dummy = vec![0.0; n_tot_real];
                    let mut jv = pat.zero_values();
                    eval_chi2_residual_and_jacobian(asm, x, &rhs_hats, include_backaction, &mut dummy, Some(&mut jv));
                    pat.into_csr(jv)
                };
                let opts = NewtonOptions {
                    rtol: spec.rtol,
                    atol,
                    stol: 1e-13,
                    max_it: spec.max_it,
                    line_search: LineSearch::default(),
                    jacobian_lag: 1,
                    definiteness: Definiteness::General,
                };
                newton(&mut f_clos, &mut j_clos, &y_init, &opts)
                    .map_err(|e| format!("coupled nonlinear Newton failed: {e}"))?
            }
            NonlinearSolverKind::Jfnk => {
                let mut f_clos = |x: &[f64], out: &mut [f64]| {
                    eval_chi2_residual_and_jacobian(asm, x, &rhs_hats, include_backaction, out, None);
                };
                let opts = JfnkOptions {
                    rtol: spec.rtol,
                    atol,
                    max_it: spec.max_it,
                    line_search: LineSearch::default(),
                    restart: 40,
                    max_linear_it: 160,
                    ..Default::default()
                };
                jfnk(&mut f_clos, &y_init, jfnk_pc.as_ref().map(|p| p as &dyn Preconditioner<f64>), &opts)
            }
        };

        if !nl_res.converged() {
            return Err(format!(
                "multi-harmonic '{}' nonlinear solve did not converge at P_in = {pw:.4e} W: {:?} (residual = {:.3e})",
                asm.resolved_process.as_str(),
                nl_res.reason,
                nl_res.residual_norms.last().copied().unwrap_or(f64::NAN)
            ));
        }

        tot_iters += nl_res.iterations;
        tot_facs += nl_res.factorizations;
        tot_sym += nl_res.symbolic_analyses;
        y_prev.copy_from_slice(&nl_res.x);

        let mut x_reds = Vec::with_capacity(m_cnt);
        let mut port_b_outs = Vec::with_capacity(m_cnt);
        let mut port_p_outs = Vec::with_capacity(m_cnt);
        for m in 0..m_cnt {
            let h = &asm.harmonics[m];
            let ym_c = join_real_to_complex(&y_prev[offsets[m]..offsets[m + 1]]);
            let xr: Vec<C> = ym_c.iter().take(h.nred).zip(&h.d_ruiz).map(|(&y, &d)| y * d).collect();
            let (bo, po) = compute_port_outputs(h, omegas[m], &ym_c, &a_ins[m]);
            x_reds.push(xr);
            port_b_outs.push(bo);
            port_p_outs.push(po);
        }
        let u_j = compute_stored_energy_3d(mesh, &asm.harmonics[0], &x_reds[0]);

        steps.push(NonlinearDrivenStep {
            power_in_w: pw,
            x_red: x_reds,
            port_p_in_w: p_ins,
            port_p_out_w: port_p_outs,
            port_b_out: port_b_outs,
            stored_energy_j: u_j,
            max_carrier_density_m3: 0.0,
            tangent_alpha: 1.0,
            newton_iterations: nl_res.iterations,
            residual_norm: *nl_res.residual_norms.last().unwrap_or(&0.0),
        });
    }

    Ok(NonlinearDrivenSolve {
        steps,
        turning_point_powers_w: Vec::new(),
        total_newton_iterations: tot_iters,
        total_factorizations: tot_facs,
        symbolic_analyses: tot_sym,
        solve_seconds: t0.elapsed().as_secs_f64(),
    })
}

/// Stage 2 of `Study::NonlinearDriven`: solves the single-tone or multi-harmonic nonlinear FEM system.
pub fn solve_nonlinear_driven_system(
    mesh: &Discretisation,
    asm: &NonlinearDrivenAssembly,
) -> Result<NonlinearDrivenSolve, String> {
    let t0 = Instant::now();
    match asm.resolved_process {
        NonlinearProcess::Auto | NonlinearProcess::Chi3 => match asm.spec.continuation {
            NonlinearContinuation::PowerRamp => solve_chi3_power_ramp(mesh, asm, t0),
            NonlinearContinuation::Arclength => solve_chi3_arclength(mesh, asm, t0),
        },
        NonlinearProcess::Chi3Xpm
        | NonlinearProcess::Shg
        | NonlinearProcess::Sfg
        | NonlinearProcess::Dfg
        | NonlinearProcess::Opa => solve_multi_harmonic_coupled(mesh, asm, t0),
    }
}

fn build_nonlinear_3d_solution(
    mesh: &Discretisation,
    h: &DrivenAssembly,
    freq_hz: f64,
    x_red: &[C],
    label: String,
    power_in_w: f64,
) -> Solution {
    let x = h.red.expand(x_red);
    let geo = geometry(mesh);
    let lamn = local_bary(3, 2);
    let nloc = lamn.len();
    let nc = mesh.n_cells();
    let nb = h.ned.nb();

    let mut e = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let mut curl_e = vec![[c(0.0, 0.0); 3]; nc * nloc];
    let (mut w, mut cu) = (Vec::new(), Vec::new());
    let mut gs = [[0.0; 3]; 4];

    for ci in 0..nc {
        let gid = h.ned.key_pairs(mesh, ci);
        for b in 0..4 {
            for kk in 0..3 {
                gs[b][kk] = geo.g[ci * 12 + b * 3 + kk];
            }
        }
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        for (a, l) in lamn.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            match &curved {
                Some(ct) => {
                    let gq = safe_curved_jacobian(ct, &lam, &gs);
                    basis3_keyed(h.order, &lam, &gq, &gid, &mut w, &mut cu);
                }
                None => basis3_keyed(h.order, &lam, &gs, &gid, &mut w, &mut cu),
            }
            let mut val = [c(0.0, 0.0); 3];
            let mut cval = [c(0.0, 0.0); 3];
            let cdofs = h.ned.cell_dofs(ci);
            for s in 0..nb {
                let coef = x[cdofs[s] as usize];
                for kk in 0..3 {
                    val[kk] += coef * w[s][kk];
                    cval[kk] += coef * cu[s][kk];
                }
            }
            e[ci * nloc + a] = val;
            curl_e[ci * nloc + a] = cval;
        }
    }

    let big =
        e.iter().flat_map(|v| v.iter()).cloned().fold(c(0.0, 0.0), |m, z| if z.norm() > m.norm() { z } else { m });
    let rot = if big.norm() > 0.0 { big.conj() / big.norm() } else { c(1.0, 0.0) };
    let mag: Vec<f64> = e.iter().map(|v| (v[0].norm_sqr() + v[1].norm_sqr() + v[2].norm_sqr()).sqrt()).collect();
    let s = 1.0 / mag.iter().cloned().fold(0.0, f64::max).max(1e-300);
    let avg = |vals: Vec<f64>| node_average(mesh, &vals.iter().map(|x| x * s).collect::<Vec<f64>>(), 1, 2);

    let fields = vec![
        Field::scalar("|E|", "a.u.", avg(mag)),
        Field::scalar("Re Ex", "a.u.", avg(e.iter().map(|v| (v[0] * rot).re).collect())),
        Field::scalar("Re Ey", "a.u.", avg(e.iter().map(|v| (v[1] * rot).re).collect())),
        Field::scalar("Re Ez", "a.u.", avg(e.iter().map(|v| (v[2] * rot).re).collect())),
    ];

    let mut cells = CellFields::new(mesh, 2);
    for (k, name) in ["Ex", "Ey", "Ez"].iter().enumerate() {
        let z: Vec<C> = e.iter().map(|v| v[k]).collect();
        cells.push_complex(*name, "V/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }
    let omega = (2.0 * PI * freq_hz).max(1e-300);
    let h_prefactor = c(0.0, 1.0 / (omega * MU0));
    for (k, name) in ["Hx", "Hy", "Hz"].iter().enumerate() {
        let z: Vec<C> = (0..nc * nloc)
            .map(|idx| {
                let ci = idx / nloc;
                let mui = c(1.0 / *h.mur_phys.get_cell(&mesh.cell_labels, ci), 0.0);
                curl_e[idx][k] * mui * h_prefactor
            })
            .collect();
        cells.push_complex(*name, "A/m", z.iter().map(|x| x.re).collect(), z.iter().map(|x| x.im).collect());
    }

    Solution {
        label,
        fields,
        cell_fields: cell_fields_of(&cells),
        value: Some(power_in_w),
        eigenvalue: Some([freq_hz, 0.0]),
    }
}

/// Stage 3 of `Study::NonlinearDriven`: extracts `SolveResult` solutions, port powers, conversion efficiencies,
/// Manley–Rowe photon-flux conservation metrics, and bistability turning points.
pub fn nonlinear_driven_fields(
    mesh: &Discretisation,
    asm: &NonlinearDrivenAssembly,
    solved: &NonlinearDrivenSolve,
) -> Result<SolveResult, String> {
    let m_cnt = asm.harmonics.len();
    let n_steps = solved.steps.len();
    let mut solutions = Vec::new();
    let mut scalars: Vec<(String, Scalar)> = vec![
        ("process".into(), Scalar::Text(asm.resolved_process.as_str().into())),
        ("continuation".into(), Scalar::Text(asm.spec.continuation.as_str().into())),
        ("n_steps".into(), Scalar::Num(n_steps as f64)),
        ("newton_iterations".into(), Scalar::Num(solved.total_newton_iterations as f64)),
        ("factorizations".into(), Scalar::Num(solved.total_factorizations as f64)),
        ("symbolic_analyses".into(), Scalar::Num(solved.symbolic_analyses as f64)),
    ];

    for (ti, &tp_w) in solved.turning_point_powers_w.iter().enumerate() {
        scalars.push((format!("turning_point_power {} (W)", ti + 1), Scalar::Num(tp_w)));
    }
    scalars.push(("n_turning_points".into(), Scalar::Num(solved.turning_point_powers_w.len() as f64)));

    // Record step-by-step continuation curves in JSON-friendly scalars + final/representative field solutions:
    let mut curve_p_in = Vec::with_capacity(n_steps);
    let mut curve_u_j = Vec::with_capacity(n_steps);
    let mut curve_ta = Vec::with_capacity(n_steps);

    for (si, st) in solved.steps.iter().enumerate() {
        curve_p_in.push(st.power_in_w);
        curve_u_j.push(st.stored_energy_j);
        curve_ta.push(st.tangent_alpha);

        let step_tag = if n_steps == 1 { String::new() } else { format!(" step {}", si + 1) };
        scalars.push((format!("P_in{step_tag} (W)"), Scalar::Num(st.power_in_w)));
        scalars.push((format!("U_stored{step_tag} (J)"), Scalar::Num(st.stored_energy_j)));
        if st.max_carrier_density_m3 > 0.0 {
            scalars.push((format!("max_N_c{step_tag} (1/m^3)"), Scalar::Num(st.max_carrier_density_m3)));
        }
        if asm.spec.continuation == NonlinearContinuation::Arclength {
            scalars.push((format!("tangent_alpha{step_tag}"), Scalar::Num(st.tangent_alpha)));
        }

        for m in 0..m_cnt {
            let h = &asm.harmonics[m];
            let p_tot_in: f64 = st.port_p_in_w[m].iter().sum();
            let p_tot_out: f64 = st.port_p_out_w[m].iter().sum();
            scalars.push((format!("harmonic {} P_in_total{step_tag} (W)", m + 1), Scalar::Num(p_tot_in)));
            scalars.push((format!("harmonic {} P_out_total{step_tag} (W)", m + 1), Scalar::Num(p_tot_out)));
            for (pi, port) in h.ports.iter().enumerate() {
                let bo = st.port_b_out[m][pi];
                scalars.push((
                    format!("harmonic {} port '{}' P_out{step_tag} (W)", m + 1, port.name),
                    Scalar::Num(st.port_p_out_w[m][pi]),
                ));
                scalars.push((
                    format!("harmonic {} port '{}' b_out_re{step_tag} (W^0.5)", m + 1, port.name),
                    Scalar::Num(bo.re),
                ));
                scalars.push((
                    format!("harmonic {} port '{}' b_out_im{step_tag} (W^0.5)", m + 1, port.name),
                    Scalar::Num(bo.im),
                ));
            }
        }

        // Conversion efficiency & Manley-Rowe photon-flux conservation for SHG / SFG / DFG / OPA:
        if asm.resolved_process == NonlinearProcess::Shg && m_cnt == 2 {
            let w1 = 2.0 * PI * asm.harmonic_freqs_hz[0];
            let w2 = 2.0 * PI * asm.harmonic_freqs_hz[1];
            let p1_in: f64 = st.port_p_in_w[0].iter().sum();
            let p2_in: f64 = st.port_p_in_w[1].iter().sum();
            let p1_out: f64 = st.port_p_out_w[0].iter().sum();
            let p2_out: f64 = st.port_p_out_w[1].iter().sum();
            let eta = if p1_in > 0.0 { p2_out / p1_in } else { 0.0 };
            let n_in = p1_in / (HBAR * w1) + 2.0 * p2_in / (HBAR * w2);
            let n_out = p1_out / (HBAR * w1) + 2.0 * p2_out / (HBAR * w2);
            let mr_rel = if n_in > 0.0 { (n_out - n_in).abs() / n_in } else { 0.0 };
            scalars.push((format!("shg_efficiency{step_tag}"), Scalar::Num(eta)));
            scalars.push((format!("manley_rowe_rel_err{step_tag}"), Scalar::Num(mr_rel)));
        } else if matches!(asm.resolved_process, NonlinearProcess::Sfg | NonlinearProcess::Dfg | NonlinearProcess::Opa)
            && m_cnt == 3
        {
            let n_flux = |m: usize, p_vec: &[f64]| -> f64 {
                let wm = 2.0 * PI * asm.harmonic_freqs_hz[m];
                p_vec.iter().sum::<f64>() / (HBAR * wm)
            };
            let n1_in = n_flux(0, &st.port_p_in_w[0]);
            let n2_in = n_flux(1, &st.port_p_in_w[1]);
            let n3_in = n_flux(2, &st.port_p_in_w[2]);
            let n1_out = n_flux(0, &st.port_p_out_w[0]);
            let n2_out = n_flux(1, &st.port_p_out_w[1]);
            let n3_out = n_flux(2, &st.port_p_out_w[2]);
            let scale = (n1_in + n2_in + 2.0 * n3_in).max(1e-30);
            // Manley-Rowe invariants: N_1 + N_3 = const and N_2 + N_3 = const!
            let mr_13 = ((n1_out + n3_out) - (n1_in + n3_in)).abs() / scale;
            let mr_23 = ((n2_out + n3_out) - (n2_in + n3_in)).abs() / scale;
            scalars.push((format!("manley_rowe_13_rel_err{step_tag}"), Scalar::Num(mr_13)));
            scalars.push((format!("manley_rowe_23_rel_err{step_tag}"), Scalar::Num(mr_23)));
            scalars.push((format!("manley_rowe_rel_err{step_tag}"), Scalar::Num(mr_13.max(mr_23))));
        }
    }

    // Emit full 3D fields for all steps when n_steps <= 8, or for the final step (plus turning-point neighborhoods) on long sweeps:
    let emit_all = n_steps <= 8;
    for (si, st) in solved.steps.iter().enumerate() {
        if !emit_all && si + 1 != n_steps && si != 0 && si != n_steps / 2 {
            continue;
        }
        for m in 0..m_cnt {
            let f_hz = asm.harmonic_freqs_hz[m];
            let lbl = if m_cnt == 1 {
                format!("step {}: P_in = {:.4e} W (f = {:.4e} Hz)", si + 1, st.power_in_w, f_hz)
            } else {
                format!("step {} harmonic {} (f = {:.4e} Hz, P_in = {:.4e} W)", si + 1, m + 1, f_hz, st.power_in_w)
            };
            solutions.push(build_nonlinear_3d_solution(
                mesh,
                &asm.harmonics[m],
                f_hz,
                &st.x_red[m],
                lbl,
                st.power_in_w,
            ));
        }
    }
    let _ = (curve_p_in, curve_u_j, curve_ta);

    let mut diag = crate::diag::EmsDiag::new(asm.spec.nl_solver.as_str());
    let final_res = solved.steps.last().map_or(0.0, |s| s.residual_norm);
    diag.record_mode_residuals("nonlinear_harmonic_balance", vec![final_res], true, None);
    let (diagnostics, error_budget) = diag.finish();

    let d_port_dummy: Option<DrivenPortData> = None;
    let _ = d_port_dummy;

    Ok(SolveResult {
        physics: "ems".into(),
        study: "nonlinear_driven".into(),
        order: asm.harmonics[0].order as u8,
        dim: 3,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log: vec![format!(
            "nonlinear_driven ({}, {}): {} step(s), {} Newton iterations, {} factorizations ({} symbolic)",
            asm.resolved_process.as_str(),
            asm.spec.continuation.as_str(),
            n_steps,
            solved.total_newton_iterations,
            solved.total_factorizations,
            solved.symbolic_analyses,
        )],
        seconds: solved.solve_seconds,
        dofs: asm.harmonics.iter().map(|h| h.nred).sum(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

/// One-call 3D `Study::NonlinearDriven` solver.
pub fn solve_nonlinear_driven(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    let asm = assemble_nonlinear_driven(mesh, problem)?;
    let solved = solve_nonlinear_driven_system(mesh, &asm)?;
    nonlinear_driven_fields(mesh, &asm, &solved)
}

// =============================================================================================
// Stage 1 / Stage 2 / Stage 3 of 2D Study::NonlinearModes
// =============================================================================================

#[derive(Clone, Debug)]
struct QuadPoint2d {
    wq_area: f64,
    w_basis: Vec<[f64; 2]>,
    n_shape: Vec<f64>,
}

#[derive(Clone, Debug)]
struct ActiveCell2d {
    dom: i32,
    /// Index in `asm.free` (`usize::MAX` if PEC-clamped) for each local edge basis slot `0..nloc_e`.
    free_e: Vec<usize>,
    /// Index in `asm.free` (`usize::MAX` if PEC-clamped) for each local scalar `phi` slot `0..nl`.
    free_p: Vec<usize>,
    qpts: Vec<QuadPoint2d>,
}

/// Stage 1 of 2D `Study::NonlinearModes`: linear `ModeAssemblyC`, cell material tables, active Kerr/TPA cells,
/// and static $2 N_{\text{free}} \times 2 N_{\text{free}}$ sparse interior Jacobian sparsity pattern (`uu_pattern`).
pub struct NonlinearModesAssembly {
    pub spec: NonlinearModesSpec,
    pub order: usize,
    pub mode_asm: ModeAssemblyC,
    pub eps_cells: Vec<EpsC>,
    pub mu_cells: Vec<MuC>,
    pub pml_cells: Vec<bool>,
    active_cells: Vec<ActiveCell2d>,
    chi3_domains: BTreeMap<i32, DomainChi3Data>,
    pub uu_pattern: StaticRealPattern,
}

/// Upper bound on the two-sided Ruiz infinity-norm sweeps applied to each `nonlinear_modes` bordered Newton Jacobian
/// (sweeps stop early, deterministically, once every power-of-two row/column factor is `1`).
pub const NONLINEAR_MODES_RUIZ_PASSES: usize = 12;

/// Converged nonlinear waveguide mode at one guided optical power $P$ (W).
#[derive(Clone, Debug)]
pub struct NonlinearModeStep {
    pub power_w: f64,
    pub neff: C,
    /// Full unscaled transverse Nedelec DOFs `et` (`net`).
    pub et: Vec<C>,
    /// Full unscaled longitudinal potential DOFs `phi = tilde_phi / k0` (`nphi`), where $E_y = i\beta\phi$.
    pub phi: Vec<C>,
    pub newton_iterations: usize,
    pub residual_norm: f64,
}

/// Stage 2 output of `Study::NonlinearModes`.
#[derive(Clone, Debug)]
pub struct NonlinearModesSolve {
    pub neff_linear: C,
    /// Full-vectorial nonlinear waveguide parameter $\gamma = \frac{\omega}{4 P_0^2}\operatorname{Re}\int \mathbf{E}_0^* \cdot \mathbf{P}^{(3,\text{Kerr})}(\mathbf{E}_0)\,\mathrm{d}A$ ($\text{W}^{-1}\text{m}^{-1}$).
    pub gamma_w_inv_m_inv: f64,
    /// Imaginary nonlinear TPA waveguide parameter $\gamma_{\text{TPA}} = -\frac{\omega}{4 P_0^2}\operatorname{Im}\int \mathbf{E}_0^* \cdot \mathbf{P}_{\text{NL}}(\mathbf{E}_0)\,\mathrm{d}A$ ($\text{W}^{-1}\text{m}^{-1}$, where $\mathrm{d}P/\mathrm{d}y = -2\gamma_{\text{TPA}} P^2$).
    pub gamma_tpa_w_inv_m_inv: f64,
    /// Effective nonlinear mode area $A_{\text{eff}} = \frac{\big(\int \|\mathbf{E}_0\|^2\,\mathrm{d}A\big)^2}{\int_{\text{NL}} \|\mathbf{E}_0\|^4\,\mathrm{d}A}$ ($\text{m}^2$).
    pub a_eff_m2: f64,
    pub steps: Vec<NonlinearModeStep>,
    pub total_newton_iterations: usize,
    pub total_factorizations: usize,
    pub symbolic_analyses: usize,
    pub solve_seconds: f64,
}

/// Assembles Stage 1 (`NonlinearModesAssembly`) for a 2D `Study::NonlinearModes` problem.
pub fn assemble_nonlinear_modes(mesh: &Discretisation, problem: &Problem) -> Result<NonlinearModesAssembly, String> {
    if mesh.dim != 2 {
        return Err("the 'nonlinear_modes' study requires a 2D cross-section mesh".into());
    }
    let Study::NonlinearModes(ref spec) = problem.study else {
        return Err("assemble_nonlinear_modes requires Study::NonlinearModes".into());
    };
    if !(spec.freq > 0.0 && spec.freq.is_finite()) {
        return Err(format!("nonlinear_modes requires positive finite freq (got {})", spec.freq));
    }
    if spec.mode_index < 1 {
        return Err("nonlinear_modes requires mode_index >= 1".into());
    }
    if spec.power_w < 0.0 || spec.powers_w.iter().any(|&p| p < 0.0) {
        return Err("nonlinear_modes optical power must be non-negative".into());
    }

    let (mut eps_cells, mu_cells) = cell_materials(mesh, &problem.materials)?;
    let mode_asm = if problem.has_cell_material_perturbation() {
        let eo_pe = problem.domain_eo_pe_global();
        let tens = problem.cell_complex_permittivity(mesh)?;
        let axes = [0usize, 2, 1];
        for ci in 0..mesh.n_cells() {
            let dom = mesh.cell_labels[ci];
            if problem.thermo_optic_domains.contains_key(&dom) || eo_pe.contains_key(&dom) {
                let mut eps_w = [[c(0.0, 0.0); 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        eps_w[i][j] = c(tens[ci].0[i][j], -tens[ci].1[i][j]);
                    }
                }
                let mut eps_loc = [[c(0.0, 0.0); 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        eps_loc[i][j] = eps_w[axes[i]][axes[j]];
                    }
                }
                eps_cells[ci] = femcore::optical::EpsC::from_matrix(&eps_loc);
            }
        }
        let pml_table = crate::mixed_ops::EmPmlTable::from_simplex(mesh, &problem.materials, spec.freq, true, false);
        crate::modes_complex::assemble_modes_complex_quad_pml(mesh, problem, spec.freq, &pml_table)?
    } else {
        assemble_modes_complex_with_bcs_and_symmetry_and_sheets_with_temp(
            mesh,
            spec.freq,
            &eps_cells,
            &mu_cells,
            problem.order,
            &problem.pec,
            &problem.surface_impedance,
            &problem.sheet_2d,
            problem.imported_potential.as_deref(),
            problem.sheet2d_temperature(),
            problem.cell_temperatures.as_deref(),
            &problem.pmc,
            problem.symmetry,
        )?
    };

    let pml_cells: Vec<bool> = (0..mesh.n_cells())
        .map(|ci| problem.materials.pml.get(&mesh.cell_labels[ci]).is_some_and(femcore::props::Pml::is_active))
        .collect();

    // Extract Chi3 domains on the 2D cross-section:
    let mut chi3_domains = BTreeMap::new();
    for (&dom, an) in &problem.materials.aniso {
        let Some(ref nl) = an.nonlinear else { continue };
        let Some(ref c3) = nl.chi3 else { continue };
        c3.validate()?;
        if !c3.is_active() {
            continue;
        }
        let n0 = an
            .permittivity
            .as_ref()
            .map(|t| {
                let m = t.matrix();
                ((m[0][0] + m[1][1] + m[2][2]) / 3.0).max(1.0).sqrt()
            })
            .or_else(|| problem.materials.get(dom, "eps_r").map(|e| e.max(1.0).sqrt()))
            .unwrap_or(1.0);
        let (a_mt, b_mt) = c3.isotropic_ab(n0);
        let has_cubic = c3.has_cubic_anisotropy(n0);
        let rank4_glob = c3.rank4_global(n0, an.euler_deg);
        chi3_domains.insert(
            dom,
            DomainChi3Data { chi3: c3.clone(), n0, euler_deg: an.euler_deg, has_cubic, a_mt, b_mt, rank4_glob },
        );
    }

    let n_free = mode_asm.free.len();
    let mut free_of_full = vec![usize::MAX; mode_asm.n_tot];
    for (fi, &gd) in mode_asm.free.iter().enumerate() {
        free_of_full[gd] = fi;
    }

    let geo = geometry(mesh);
    let cd = cell_data(mesh, problem.order);
    let nl = mesh.nloc(problem.order);
    let nloc_e = if problem.order == 1 { 3 } else { 8 };
    let quad = quad_rule(2, 6);
    let tab: Vec<(Vec<f64>, Vec<f64>)> = quad.lam.iter().map(|l| shape(l, problem.order)).collect();
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut active_cells = Vec::new();

    for ci in 0..mesh.n_cells() {
        if pml_cells[ci] {
            continue;
        }
        let dom = mesh.cell_labels[ci];
        if !chi3_domains.contains_key(&dom) {
            continue;
        }
        mesh.cell_dofs(ci, problem.order, &mut pd);
        let free_e: Vec<usize> = cd.gdofs[ci].iter().map(|&gd| free_of_full[gd]).collect();
        let free_p: Vec<usize> = pd.iter().take(nl).map(|&p| free_of_full[mode_asm.net + p]).collect();
        if free_e.iter().all(|&f| f == usize::MAX) && free_p.iter().all(|&f| f == usize::MAX) {
            continue;
        }
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        let mut qpts = Vec::with_capacity(quad.w.len());
        for (q, l) in quad.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], problem.order, &mut w, &mut curl);
            qpts.push(QuadPoint2d { wq_area: quad.w[q] * area, w_basis: w.clone(), n_shape: tab[q].0.clone() });
        }
        active_cells.push(ActiveCell2d { dom, free_e, free_p, qpts });
    }

    // Build static (2 * n_free + 2) x (2 * n_free + 2) bordered CSR pattern for (Re u, Im u, Re beta, Im beta):
    let mut c_pairs = Vec::new();
    for r in 0..n_free {
        c_pairs.push((r, r));
        for &col in mode_asm.a.row(r).0 {
            c_pairs.push((r, col as usize));
        }
        for &col in mode_asm.b.row(r).0 {
            c_pairs.push((r, col as usize));
        }
        if let Some(ref a1) = mode_asm.a1 {
            for &col in a1.row(r).0 {
                c_pairs.push((r, col as usize));
            }
        }
    }
    for cell in &active_cells {
        let all_dofs: Vec<usize> =
            cell.free_e.iter().chain(cell.free_p.iter()).copied().filter(|&f| f != usize::MAX).collect();
        for &r in &all_dofs {
            for &s in &all_dofs {
                c_pairs.push((r, s));
            }
        }
    }
    c_pairs.sort_unstable();
    c_pairs.dedup();

    let n_real = 2 * n_free;
    let mut r_pairs = Vec::with_capacity(4 * c_pairs.len());
    for &(r, s) in &c_pairs {
        for dr in 0..2 {
            for ds in 0..2 {
                r_pairs.push((2 * r + dr, 2 * s + ds));
            }
        }
    }
    let uu_pattern = StaticRealPattern::from_pairs(n_real, n_real, r_pairs);

    Ok(NonlinearModesAssembly {
        spec: spec.clone(),
        order: problem.order,
        mode_asm,
        eps_cells,
        mu_cells,
        pml_cells,
        active_cells,
        chi3_domains,
        uu_pattern,
    })
}

/// Computes the exact cross-section time-averaged Poynting power $P(\mathbf{u}, \beta)$ (W) on physical (non-PML) cells
/// and its gradient $(\partial P/\partial(\operatorname{Re}\mathbf{u}, \operatorname{Im}\mathbf{u}), \partial P/\partial\operatorname{Re}\beta, \partial P/\partial\operatorname{Im}\beta)$.
fn eval_2d_poynting_power_and_grad(
    mesh: &Discretisation,
    asm: &NonlinearModesAssembly,
    u_free: &[C],
    beta: C,
) -> (f64, Vec<f64>, f64, f64) {
    let ma = &asm.mode_asm;
    let n_free = ma.free.len();
    let k0 = ma.k0;
    let omega = k0 * C0;
    let mut x_tot = vec![c(0.0, 0.0); ma.n_tot];
    for (fi, &gd) in ma.free.iter().enumerate() {
        x_tot[gd] = u_free[fi];
    }

    let geo = geometry(mesh);
    let cd = cell_data(mesh, asm.order);
    let nl = mesh.nloc(asm.order);
    let nloc_e = if asm.order == 1 { 3 } else { 8 };
    let quad = quad_rule(2, 4);
    let tab: Vec<(Vec<f64>, Vec<f64>)> = quad.lam.iter().map(|l| shape(l, asm.order)).collect();
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let mut gn = vec![[0.0; 2]; nl];

    let mut free_of_full = vec![usize::MAX; ma.n_tot];
    for (fi, &gd) in ma.free.iter().enumerate() {
        free_of_full[gd] = fi;
    }

    let mut p_val = 0.0_f64;
    let mut dp_du_real = vec![0.0_f64; 2 * n_free];
    let mut dp_db_re = 0.0_f64;
    let mut dp_db_im = 0.0_f64;

    let inv_2om_mu0 = 0.5 / (omega * MU0);
    for ci in 0..mesh.n_cells() {
        if asm.pml_cells[ci] {
            continue;
        }
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        mesh.cell_dofs(ci, asm.order, &mut pd);
        let m = asm.mu_cells[ci];
        // Isotropic/diagonal mu: H_x = beta/(om mu0 mu_z_wafer) * (Ez + dphi/dz), H_z = -beta/(om mu0 mu_x_wafer) * (Ex + dphi/dx)
        // Note in local_tensor (x, z, y): m.x = mu_xx, m.y = mu_zz!
        let inv_mux = (c(1.0, 0.0) / m.x).re;
        let inv_muz = (c(1.0, 0.0) / m.y).re;

        for (q, l) in quad.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], asm.order, &mut w, &mut curl);
            let (_, dn) = &tab[q];
            for a in 0..nl {
                gn[a][0] = (0..3).map(|b| dn[a * 3 + b] * g[b][0]).sum();
                gn[a][1] = (0..3).map(|b| dn[a * 3 + b] * g[b][1]).sum();
            }
            let wq = quad.w[q] * area * inv_2om_mu0;
            let (mut ex, mut ez) = (c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..nloc_e {
                let cf = x_tot[cd.gdofs[ci][s]];
                ex += cf * w[s][0];
                ez += cf * w[s][1];
            }
            let (mut dphi_dx, mut dphi_dz) = (c(0.0, 0.0), c(0.0, 0.0));
            for a in 0..nl {
                let pf = x_tot[ma.net + pd[a]] / k0;
                dphi_dx += pf * gn[a][0];
                dphi_dz += pf * gn[a][1];
            }
            // S_y = 0.5 Re(Ez^* Hx - Ex^* Hz) = inv_2om_mu0 * Re[ beta * (inv_muz * Ez^* (Ez + dphi_dz) + inv_mux * Ex^* (Ex + dphi_dx)) ]
            let q_term = ez.conj() * (ez + dphi_dz) * inv_muz + ex.conj() * (ex + dphi_dx) * inv_mux;
            p_val += wq * (beta * q_term).re;
            dp_db_re += wq * q_term.re;
            dp_db_im += -wq * q_term.im;

            // Wirtinger derivative dP / du_f: P = wq * Re(beta * q_term); for real G(u), dG = 2 Re( (dG/du) du ) => grad_re = 2 Re(dG/du), grad_im = -2 Im(dG/du)!
            // Let F_c = wq * beta * q_term; then P = Re(F_c), so:
            // dP/d(Re u_k) = Re( dF_c/du_k + (dF_c/du_k^*)^* ), dP/d(Im u_k) = Re( i dF_c/du_k - i (dF_c/du_k^*)^* ) = -Im( dF_c/du_k - (dF_c/du_k^*)^* )!
            let wb = beta * wq;
            for s in 0..nloc_e {
                let fi = free_of_full[cd.gdofs[ci][s]];
                if fi == usize::MAX {
                    continue;
                }
                let wx = w[s][0];
                let wz = w[s][1];
                // d(F_c)/du_s = wb * (inv_muz * ez^* * wz + inv_mux * ex^* * wx)
                // d(F_c)/du_s^* = wb * (inv_muz * (ez + dphi_dz) * wz + inv_mux * (ex + dphi_dx) * wx)
                let df_du = wb * (ez.conj() * (inv_muz * wz) + ex.conj() * (inv_mux * wx));
                let df_duc = wb * ((ez + dphi_dz) * (inv_muz * wz) + (ex + dphi_dx) * (inv_mux * wx));
                let g_c = df_du + df_duc.conj();
                dp_du_real[2 * fi] += g_c.re;
                dp_du_real[2 * fi + 1] += -g_c.im;
            }
            for a in 0..nl {
                let fi = free_of_full[ma.net + pd[a]];
                if fi == usize::MAX {
                    continue;
                }
                let gnx = gn[a][0] / k0;
                let gnz = gn[a][1] / k0;
                let df_du = wb * (ez.conj() * (inv_muz * gnz) + ex.conj() * (inv_mux * gnx));
                dp_du_real[2 * fi] += df_du.re;
                dp_du_real[2 * fi + 1] += -df_du.im;
            }
        }
    }
    (p_val, dp_du_real, dp_db_re, dp_db_im)
}

/// Evaluates the 2D nonlinear waveguide mode residual and bordered Jacobian on `(Re u, Im u, Re beta, Im beta)`.
pub(crate) fn eval_nonlinear_mode_bordered(
    mesh: &Discretisation,
    asm: &NonlinearModesAssembly,
    u_free: &[C],
    beta: C,
    u_ref: &[C],
    p_target: f64,
    p_scale: f64,
    gauge_scale: f64,
    res_out: &mut [f64],
    mut jac_out: Option<&mut BorderedModeJacobian>,
) {
    let ma = &asm.mode_asm;
    let n_free = ma.free.len();
    let n_real = 2 * n_free;
    let k0 = ma.k0;
    let k0_2 = k0 * k0;
    let omega = k0 * C0;
    let jb = c(0.0, 1.0) * beta;
    let beta2 = beta * beta;

    // 1. Linear operator residual r_lin = (A + j beta A1 + beta^2 B) u_free:
    let au = ma.a.matvec(u_free);
    let bu = ma.b.matvec(u_free);
    let a1u = ma.a1.as_ref().map(|a1| a1.matvec(u_free));

    // Also compute dr/dbeta = (j A1 + 2 beta B) u_free:
    let mut dr_dbeta = vec![c(0.0, 0.0); n_free];
    for r in 0..n_free {
        let mut val = au[r] + beta2 * bu[r];
        let mut db = bu[r] * (2.0 * beta);
        if let Some(ref a1v) = a1u {
            val += jb * a1v[r];
            db += c(0.0, 1.0) * a1v[r];
        }
        res_out[2 * r] = val.re;
        res_out[2 * r + 1] = val.im;
        dr_dbeta[r] = db;
    }

    let pat = &asm.uu_pattern;
    if let Some(j) = jac_out.as_deref_mut() {
        j.clear();
        let jv = &mut j.uu_vals;
        for r in 0..n_free {
            for (&col, &v) in ma.a.row(r).0.iter().zip(ma.a.row(r).1) {
                pat.add_wirtinger_2x2(jv, r, col as usize, v, c(0.0, 0.0));
            }
            for (&col, &v) in ma.b.row(r).0.iter().zip(ma.b.row(r).1) {
                pat.add_wirtinger_2x2(jv, r, col as usize, beta2 * v, c(0.0, 0.0));
            }
            if let Some(ref a1) = ma.a1 {
                for (&col, &v) in a1.row(r).0.iter().zip(a1.row(r).1) {
                    pat.add_wirtinger_2x2(jv, r, col as usize, jb * v, c(0.0, 0.0));
                }
            }
        }
    }

    // 2. Nonlinear Kerr + TPA + FCA/FCD cross-section integral:
    // E(x) = [ Ex, i*(beta/k0)*tilde_phi, Ez ] in wafer axes (0=x, 1=y, 2=z)!
    let ib_k0 = c(0.0, 1.0) * beta / k0;
    let i_k0 = c(0.0, 1.0) / k0;
    let mut dr_dbeta_conj = vec![c(0.0, 0.0); n_free]; // non-holomorphic d(r_NL)/d(beta^*) through Ey^* = -i*(beta^*/k0)*tilde_phi^*

    for cell in &asm.active_cells {
        let Some(d3) = asm.chi3_domains.get(&cell.dom) else { continue };
        let nloc_e = cell.free_e.len();
        let nl = cell.free_p.len();
        for qp in &cell.qpts {
            let (mut ex, mut ez, mut tphi) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..nloc_e {
                let fi = cell.free_e[s];
                if fi != usize::MAX {
                    ex += u_free[fi] * qp.w_basis[s][0];
                    ez += u_free[fi] * qp.w_basis[s][1];
                }
            }
            for a in 0..nl {
                let fi = cell.free_p[a];
                if fi != usize::MAX {
                    tphi += u_free[fi] * qp.n_shape[a];
                }
            }
            let ey = ib_k0 * tphi;
            let e_wafer = [ex, ey, ez];
            let (p_nl, j1_pt, j2_pt, _) = eval_chi3_point_wirtinger(d3, omega, k0, &e_wafer);

            let wq = qp.wq_area;
            let wk2 = -k0_2 * wq;
            let ib_k0_wq = c(0.0, k0 * wq) * beta; // +i * beta * k0 * wq

            // d(Ey)/d(beta) = (i/k0)*tphi, d(Ey^*)/d(beta^*) = (-i/k0)*tphi^*:
            let dey_db = i_k0 * tphi;
            let deyc_dbc = (-i_k0) * tphi.conj();
            let dp_db = [j1_pt[0][1] * dey_db, j1_pt[1][1] * dey_db, j1_pt[2][1] * dey_db];
            let dp_dbc = [j2_pt[0][1] * deyc_dbc, j2_pt[1][1] * deyc_dbc, j2_pt[2][1] * deyc_dbc];

            // Transverse rows (s in 0..nloc_e):
            for s in 0..nloc_e {
                let fs = cell.free_e[s];
                if fs == usize::MAX {
                    continue;
                }
                let wx = qp.w_basis[s][0];
                let wz = qp.w_basis[s][1];
                let cv = (p_nl[0] * wx + p_nl[2] * wz) * wk2;
                res_out[2 * fs] += cv.re;
                res_out[2 * fs + 1] += cv.im;

                dr_dbeta[fs] += (dp_db[0] * wx + dp_db[2] * wz) * wk2;
                dr_dbeta_conj[fs] += (dp_dbc[0] * wx + dp_dbc[2] * wz) * wk2;

                if let Some(j) = jac_out.as_deref_mut() {
                    let jv = &mut j.uu_vals;
                    // Cols in transverse t:
                    for t in 0..nloc_e {
                        let ft = cell.free_e[t];
                        if ft == usize::MAX {
                            continue;
                        }
                        let wtx = qp.w_basis[t][0];
                        let wtz = qp.w_basis[t][1];
                        let m1 =
                            (j1_pt[0][0] * wtx + j1_pt[0][2] * wtz) * wx + (j1_pt[2][0] * wtx + j1_pt[2][2] * wtz) * wz;
                        let m2 =
                            (j2_pt[0][0] * wtx + j2_pt[0][2] * wtz) * wx + (j2_pt[2][0] * wtx + j2_pt[2][2] * wtz) * wz;
                        pat.add_wirtinger_2x2(jv, fs, ft, m1 * wk2, m2 * wk2);
                    }
                    // Cols in longitudinal tilde_phi_b (Ey = ib_k0 * tphi, Ey^* = conj(ib_k0) * tphi^*):
                    for b in 0..nl {
                        let fb = cell.free_p[b];
                        if fb == usize::MAX {
                            continue;
                        }
                        let nb_val = qp.n_shape[b];
                        let m1 = (j1_pt[0][1] * wx + j1_pt[2][1] * wz) * (ib_k0 * nb_val * wk2);
                        let m2 = (j2_pt[0][1] * wx + j2_pt[2][1] * wz) * (ib_k0.conj() * nb_val * wk2);
                        pat.add_wirtinger_2x2(jv, fs, fb, m1, m2);
                    }
                }
            }

            // Longitudinal rows (a in 0..nl): r_NL = +i * beta * k0 * int N_a * (P_NL,y / eps0) dA
            for a in 0..nl {
                let fa = cell.free_p[a];
                if fa == usize::MAX {
                    continue;
                }
                let na = qp.n_shape[a];
                let cv = ib_k0_wq * (p_nl[1] * na);
                res_out[2 * fa] += cv.re;
                res_out[2 * fa + 1] += cv.im;

                dr_dbeta[fa] += c(0.0, k0 * wq * na) * p_nl[1] + ib_k0_wq * (dp_db[1] * na);
                dr_dbeta_conj[fa] += ib_k0_wq * (dp_dbc[1] * na);

                if let Some(j) = jac_out.as_deref_mut() {
                    let jv = &mut j.uu_vals;
                    let row_pref = ib_k0_wq * na;
                    for t in 0..nloc_e {
                        let ft = cell.free_e[t];
                        if ft == usize::MAX {
                            continue;
                        }
                        let wtx = qp.w_basis[t][0];
                        let wtz = qp.w_basis[t][1];
                        let m1 = row_pref * (j1_pt[1][0] * wtx + j1_pt[1][2] * wtz);
                        let m2 = row_pref * (j2_pt[1][0] * wtx + j2_pt[1][2] * wtz);
                        pat.add_wirtinger_2x2(jv, fa, ft, m1, m2);
                    }
                    for b in 0..nl {
                        let fb = cell.free_p[b];
                        if fb == usize::MAX {
                            continue;
                        }
                        let nb_val = qp.n_shape[b];
                        let m1 = row_pref * j1_pt[1][1] * (ib_k0 * nb_val);
                        let m2 = row_pref * j2_pt[1][1] * (ib_k0.conj() * nb_val);
                        pat.add_wirtinger_2x2(jv, fa, fb, m1, m2);
                    }
                }
            }
        }
    }

    // Add beta columns (n_real, n_real + 1) to Jacobian:
    if let Some(j) = jac_out.as_deref_mut() {
        for r in 0..n_free {
            let j1 = dr_dbeta[r];
            let j2 = dr_dbeta_conj[r];
            let rr = 2 * r;
            j.c_cols[0][rr] += (j1 + j2).re;
            j.c_cols[1][rr] += -(j1 - j2).im;
            j.c_cols[0][rr + 1] += (j1 + j2).im;
            j.c_cols[1][rr + 1] += (j1 - j2).re;
        }
    }

    // 3. Constraint row n_real: Poynting power (P(u, beta) - p_target) * p_scale = 0
    let (p_cur, dp_du, dp_db_re, dp_db_im) = eval_2d_poynting_power_and_grad(mesh, asm, u_free, beta);
    res_out[n_real] = (p_cur - p_target) * p_scale;
    if let Some(j) = jac_out.as_deref_mut() {
        for col in 0..n_real {
            j.g_rows[0][col] += dp_du[col] * p_scale;
        }
        j.d_2x2[0][0] += dp_db_re * p_scale;
        j.d_2x2[0][1] += dp_db_im * p_scale;
    }

    // 4. Constraint row n_real + 1: Phase gauge Im(u_ref^H u_free) * gauge_scale = 0, where
    //    Im(u_ref^H u_free) = sum_k (-Im(u_ref[k]) Re(u_k) + Re(u_ref[k]) Im(u_k)) and `gauge_scale` (= `au_scale`)
    //    balances it against the operator rows and the power row like `p_scale` does.
    let mut gauge = 0.0_f64;
    for k in 0..n_free {
        gauge += -u_ref[k].im * u_free[k].re + u_ref[k].re * u_free[k].im;
    }
    res_out[n_real + 1] = gauge * gauge_scale;
    if let Some(j) = jac_out {
        for k in 0..n_free {
            j.g_rows[1][2 * k] += -u_ref[k].im * gauge_scale;
            j.g_rows[1][2 * k + 1] += u_ref[k].re * gauge_scale;
        }
    }
}

/// Evaluates the full-vectorial waveguide nonlinear parameter $\gamma$ ($\text{W}^{-1}\text{m}^{-1}$),
/// TPA parameter $\gamma_{\text{TPA}}$, and effective mode area $A_{\text{eff}}$ ($\text{m}^2$) on the linear eigenmode `(u_0, beta_0)`.
fn compute_waveguide_gamma_and_aeff(
    mesh: &Discretisation,
    asm: &NonlinearModesAssembly,
    u0_free: &[C],
    beta0: C,
) -> (f64, f64, f64, f64) {
    let ma = &asm.mode_asm;
    let k0 = ma.k0;
    let omega = k0 * C0;
    let (p0, _, _, _) = eval_2d_poynting_power_and_grad(mesh, asm, u0_free, beta0);
    let p0_abs = p0.abs().max(1e-30);

    // Total int |E|^2 dA over non-PML cross-section for A_eff:
    let mut x_tot = vec![c(0.0, 0.0); ma.n_tot];
    for (fi, &gd) in ma.free.iter().enumerate() {
        x_tot[gd] = u0_free[fi];
    }
    let geo = geometry(mesh);
    let cd = cell_data(mesh, asm.order);
    let nl = mesh.nloc(asm.order);
    let nloc_e = if asm.order == 1 { 3 } else { 8 };
    let quad = quad_rule(2, 6);
    let tab: Vec<(Vec<f64>, Vec<f64>)> = quad.lam.iter().map(|l| shape(l, asm.order)).collect();
    let mut w = vec![[0.0; 2]; nloc_e];
    let mut curl = vec![0.0; nloc_e];
    let mut pd = Vec::new();
    let ib_k0 = c(0.0, 1.0) * beta0 / k0;

    let mut int_e2 = 0.0_f64;
    let mut int_e4_nl = 0.0_f64;
    for ci in 0..mesh.n_cells() {
        if asm.pml_cells[ci] {
            continue;
        }
        let g = tri_g(&geo, ci);
        let area = geo.vol[ci];
        mesh.cell_dofs(ci, asm.order, &mut pd);
        let is_nl = asm.chi3_domains.contains_key(&mesh.cell_labels[ci]);
        for (q, l) in quad.lam.iter().enumerate() {
            edge_basis(l, &g, &cd.sign[ci], asm.order, &mut w, &mut curl);
            let (mut ex, mut ez, mut tphi) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..nloc_e {
                let cf = x_tot[cd.gdofs[ci][s]];
                ex += cf * w[s][0];
                ez += cf * w[s][1];
            }
            for a in 0..nl {
                tphi += x_tot[ma.net + pd[a]] * tab[q].0[a];
            }
            let ey = ib_k0 * tphi;
            let e2 = ex.norm_sqr() + ey.norm_sqr() + ez.norm_sqr();
            let wq = quad.w[q] * area;
            int_e2 += e2 * wq;
            if is_nl {
                int_e4_nl += e2 * e2 * wq;
            }
        }
    }

    let mut int_ep_kerr = c(0.0, 0.0);
    for cell in &asm.active_cells {
        let Some(d3) = asm.chi3_domains.get(&cell.dom) else { continue };
        for qp in &cell.qpts {
            let (mut ex, mut ez, mut tphi) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..cell.free_e.len() {
                let fi = cell.free_e[s];
                if fi != usize::MAX {
                    ex += u0_free[fi] * qp.w_basis[s][0];
                    ez += u0_free[fi] * qp.w_basis[s][1];
                }
            }
            for a in 0..cell.free_p.len() {
                let fi = cell.free_p[a];
                if fi != usize::MAX {
                    tphi += u0_free[fi] * qp.n_shape[a];
                }
            }
            let ey = ib_k0 * tphi;
            let e_w = [ex, ey, ez];
            let (p_over_eps0, _, _, _) = eval_chi3_point_wirtinger(d3, omega, k0, &e_w);
            let dot_ep =
                (e_w[0].conj() * p_over_eps0[0] + e_w[1].conj() * p_over_eps0[1] + e_w[2].conj() * p_over_eps0[2])
                    * EPS0;
            int_ep_kerr += dot_ep * qp.wq_area;
        }
    }

    let pref = omega / (4.0 * p0_abs * p0_abs);
    let gamma_re = pref * int_ep_kerr.re;
    let gamma_tpa = -pref * int_ep_kerr.im;
    let a_eff = if int_e4_nl > 0.0 { (int_e2 * int_e2) / int_e4_nl } else { 0.0 };
    (p0_abs, gamma_re, gamma_tpa, a_eff)
}

/// Structural initial row / column scalings `(d_r, d_c)` of the real `(2 N_free + 2)` bordered `nonlinear_modes`
/// Jacobian (N9): mirror `ModeComplexSession::new` (`u = D u_hat`, `D = diag(I_e, k0 I_phi)` on both rows and
/// columns of the `(Re, Im)` split operator block) and solve for $\Delta n_{\text{eff}} = \Delta\beta / k_0$ in the
/// two beta columns; the power and phase-gauge rows are already balanced by `au_scale`.
pub(crate) fn nonlinear_modes_structural_scaling(asm: &NonlinearModesAssembly) -> (Vec<f64>, Vec<f64>) {
    let ma = &asm.mode_asm;
    let n_real = 2 * ma.free.len();
    let k_scale = if ma.k0 > 0.0 && ma.k0.is_finite() { ma.k0 } else { 1.0 };
    let mut d_r = vec![1.0_f64; n_real + 2];
    for (fi, &gd) in ma.free.iter().enumerate() {
        if gd >= ma.net {
            d_r[2 * fi] = k_scale;
            d_r[2 * fi + 1] = k_scale;
        }
    }
    let mut d_c = d_r.clone();
    d_c[n_real] = k_scale;
    d_c[n_real + 1] = k_scale;
    (d_r, d_c)
}

/// Pivoted $2\times 2$ dense linear solve `a * x = b`. Returns `None` if singular or non-finite.
#[inline]
fn solve_2x2(a: &[[f64; 2]; 2], b: [f64; 2]) -> Option<[f64; 2]> {
    let mut m = *a;
    let mut r = b;
    if m[1][0].abs() > m[0][0].abs() {
        m.swap(0, 1);
        r.swap(0, 1);
    }
    let piv = m[0][0];
    if piv == 0.0 || !piv.is_finite() {
        return None;
    }
    let f = m[1][0] / piv;
    let d1 = m[1][1] - f * m[0][1];
    if d1 == 0.0 || !d1.is_finite() {
        return None;
    }
    let x1 = (r[1] - f * r[0]) / d1;
    let x0 = (r[0] - m[0][1] * x1) / piv;
    (x0.is_finite() && x1.is_finite()).then_some([x0, x1])
}

/// Bordered 2x2 Schur-complement preconditioner wrapping a sparse `ShiftedFactorization<f64>` of
/// $P_{uu} = J_{uu} + \delta I$ (or its transpose).
struct BorderedSchurPc<'a> {
    fac: &'a ShiftedFactorization<f64>,
    n_real: usize,
    transpose: bool,
    v_rows: [&'a [f64]; 2],
    z0: &'a [f64],
    z1: &'a [f64],
    s_inv_2x2: [[f64; 2]; 2],
}

impl Preconditioner<f64> for BorderedSchurPc<'_> {
    fn apply(&self, x: &[f64], y: &mut [f64]) {
        let n = self.n_real;
        y[..n].copy_from_slice(&x[..n]);
        let ok = if self.transpose {
            self.fac.solve_transpose_block_in_place(&mut y[..n], 1)
        } else {
            self.fac.solve_block_in_place(&mut y[..n], 1)
        };
        if ok.is_err() {
            y.fill(0.0);
            return;
        }
        let rhs0 = x[n] - vecops::dotu(self.v_rows[0], &y[..n]);
        let rhs1 = x[n + 1] - vecops::dotu(self.v_rows[1], &y[..n]);
        let b0 = self.s_inv_2x2[0][0] * rhs0 + self.s_inv_2x2[0][1] * rhs1;
        let b1 = self.s_inv_2x2[1][0] * rhs0 + self.s_inv_2x2[1][1] * rhs1;
        for i in 0..n {
            y[i] -= b0 * self.z0[i] + b1 * self.z1[i];
        }
        y[n] = b0;
        y[n + 1] = b1;
    }
}

/// Solves an equilibrated `(n_real + 2) x (n_real + 2)` bordered system `M * y = rhs_eq` (or `M^T * y = rhs_eq`
/// when `transpose == true`) by factoring ONLY the sparse `n_real x n_real` interior block `J_uu` inside
/// `ShiftedFactorization` (reusing symbolic LU via `fac_slot`) plus a `2x2` Schur complement and deterministic
/// bordered iterative refinement / right-preconditioned GMRES.
pub(crate) fn solve_bordered_mode_system(
    uu_pat: &StaticRealPattern,
    jac: &BorderedModeJacobian,
    rhs_eq: &[f64],
    transpose: bool,
    fac_slot: &mut Option<ShiftedFactorization<f64>>,
) -> Result<Vec<f64>, String> {
    let n_real = uu_pat.nrows;
    let n_sys = n_real + 2;
    debug_assert_eq!(rhs_eq.len(), n_sys);
    let b_norm = vecops::norm2(rhs_eq);
    if b_norm == 0.0 {
        return Ok(vec![0.0; n_sys]);
    }
    if !b_norm.is_finite() {
        return Err("non-finite bordered right-hand side".into());
    }

    let j_uu_csr = uu_pat.into_csr(jac.uu_vals.clone());
    let j_uu_t = transpose.then(|| j_uu_csr.transpose());
    let op_csr = j_uu_t.as_ref().unwrap_or(&j_uu_csr);
    let (u_cols, v_rows, w_2x2) = if transpose {
        (
            [jac.g_rows[0].as_slice(), jac.g_rows[1].as_slice()],
            [jac.c_cols[0].as_slice(), jac.c_cols[1].as_slice()],
            [[jac.d_2x2[0][0], jac.d_2x2[1][0]], [jac.d_2x2[0][1], jac.d_2x2[1][1]]],
        )
    } else {
        (
            [jac.c_cols[0].as_slice(), jac.c_cols[1].as_slice()],
            [jac.g_rows[0].as_slice(), jac.g_rows[1].as_slice()],
            jac.d_2x2,
        )
    };

    let apply_m = |x: &[f64], y: &mut [f64]| {
        op_csr.spmv(&x[..n_real], &mut y[..n_real]);
        let x0 = x[n_real];
        let x1 = x[n_real + 1];
        for i in 0..n_real {
            y[i] += x0 * u_cols[0][i] + x1 * u_cols[1][i];
        }
        for r in 0..2 {
            y[n_real + r] = vecops::dotu(v_rows[r], &x[..n_real]) + w_2x2[r][0] * x0 + w_2x2[r][1] * x1;
        }
    };

    let ff = match fac_slot.as_mut() {
        Some(ff) => {
            ff.replace_matrices(&j_uu_csr, None).map_err(|e| e.to_string())?;
            ff
        }
        None => {
            let mut f = ShiftedFactorization::new(&j_uu_csr, None, Definiteness::General).map_err(|e| e.to_string())?;
            f.recovery = SingularRecovery::Disabled;
            fac_slot.insert(f)
        }
    };

    let mut best_y: Option<Vec<f64>> = None;
    let mut best_rel = f64::INFINITY;
    let mut last_err: Option<String> = None;

    for &delta in &[0.0_f64, 1e-6, 1e-4, 1e-2] {
        // `set_shift(sigma)` factors `J_uu - sigma * I`, so `sigma = -delta` gives `J_uu + delta * I`.
        if let Err(e) = ff.set_shift(-delta) {
            if std::env::var("N9TRACE").is_ok() {
                eprintln!("N9TRACE set_shift(-{delta:e}) ERR: {e} diag={:?}", ff.diagnostics());
            }
            last_err = Some(e.to_string());
            continue;
        }

        let mut z_blk = Vec::with_capacity(2 * n_real);
        z_blk.extend_from_slice(u_cols[0]);
        z_blk.extend_from_slice(u_cols[1]);
        let solve_z = if transpose {
            ff.solve_transpose_block_in_place(&mut z_blk, 2)
        } else {
            ff.solve_block_in_place(&mut z_blk, 2)
        };
        if let Err(e) = solve_z {
            last_err = Some(e.to_string());
            continue;
        }
        let (z0, z1) = z_blk.split_at(n_real);
        let s_2x2 = [
            [w_2x2[0][0] - vecops::dotu(v_rows[0], z0), w_2x2[0][1] - vecops::dotu(v_rows[0], z1)],
            [w_2x2[1][0] - vecops::dotu(v_rows[1], z0), w_2x2[1][1] - vecops::dotu(v_rows[1], z1)],
        ];
        let (Some(c0), Some(c1)) = (solve_2x2(&s_2x2, [1.0, 0.0]), solve_2x2(&s_2x2, [0.0, 1.0])) else {
            last_err = Some("2x2 bordered Schur complement is singular".into());
            continue;
        };
        let s_inv_2x2 = [[c0[0], c1[0]], [c0[1], c1[1]]];
        let pc = BorderedSchurPc { fac: ff, n_real, transpose, v_rows, z0, z1, s_inv_2x2 };

        let mut y = vec![0.0_f64; n_sys];
        pc.apply(rhs_eq, &mut y);
        let mut my = vec![0.0_f64; n_sys];
        let mut r = vec![0.0_f64; n_sys];
        let residual_of = |cand: &[f64], my_buf: &mut [f64], r_buf: &mut [f64]| -> f64 {
            apply_m(cand, my_buf);
            for i in 0..n_sys {
                r_buf[i] = rhs_eq[i] - my_buf[i];
            }
            vecops::norm2(r_buf) / b_norm
        };

        let mut rel = residual_of(&y, &mut my, &mut r);
        if delta == 0.0 && rel.is_finite() && rel > 1e-12 {
            let mut dy = vec![0.0_f64; n_sys];
            let mut y_try = vec![0.0_f64; n_sys];
            for _ in 0..3 {
                pc.apply(&r, &mut dy);
                for i in 0..n_sys {
                    y_try[i] = y[i] + dy[i];
                }
                let rel_try = residual_of(&y_try, &mut my, &mut r);
                if rel_try.is_finite() && rel_try < rel {
                    y.copy_from_slice(&y_try);
                    rel = rel_try;
                    if rel <= 1e-12 {
                        break;
                    }
                } else {
                    rel = residual_of(&y, &mut my, &mut r);
                    break;
                }
            }
        }

        if !rel.is_finite() || rel > 1e-10 {
            let op = FnOperator::new(n_sys, |x: &[f64], out: &mut [f64]| apply_m(x, out));
            let mut gmres = Gmres::new(GmresOptions {
                tol: Tolerances { rtol: 1e-12, atol: 1e-30 * b_norm, dtol: 1e4, max_it: 20 },
                restart: 20,
                side: PcSide::Right,
                ..GmresOptions::default()
            });
            let mut corr = vec![0.0_f64; n_sys];
            let _info = if rel.is_finite() {
                gmres.solve(&op, &pc, &r, &mut corr);
                for i in 0..n_sys {
                    corr[i] += y[i];
                }
                corr
            } else {
                gmres.solve(&op, &pc, rhs_eq, &mut corr);
                corr
            };
            let mut r_g = vec![0.0_f64; n_sys];
            let rel_g = residual_of(&_info, &mut my, &mut r_g);
            if rel_g.is_finite() && (!rel.is_finite() || rel_g < rel) {
                y = _info;
                rel = rel_g;
            }
        }

        if rel.is_finite() && y.iter().all(|v| v.is_finite()) && rel < best_rel {
            best_rel = rel;
            best_y = Some(y);
            if best_rel <= 1e-10 {
                break;
            }
        }
    }

    if let Some(y) = best_y {
        if best_rel <= 1e-6 {
            return Ok(y);
        }
        return Err(format!("bordered mode solve did not converge (rel_res = {best_rel:.3e})"));
    }
    Err(last_err.unwrap_or_else(|| "bordered mode solve failed for all preconditioner shifts".into()))
}

/// Stage 2 of `Study::NonlinearModes`: solves linear mode `mode_index`, evaluates exact vectorial $\gamma$ and $A_{\text{eff}}$,
/// and tracks power-dependent $n_{\text{eff}}(P)$ by fixed-power bordered Newton continuation.
///
/// Every Newton Jacobian is equilibrated two-sidedly ($\mathbf{D}_r \mathbf{J} \mathbf{D}_c$, structural
/// `diag(I_e, k0 I_phi)` / $\Delta\beta = k_0 \Delta n_{\text{eff}}$ scaling followed by at most
/// [`NONLINEAR_MODES_RUIZ_PASSES`] serial Ruiz sweeps) and solved via the sparse `J_uu` factorization plus
/// `2x2` Schur complement so refined order-2 meshes avoid dense-border COLAMD fill-in and false singularity (N9).
pub fn solve_nonlinear_modes_continuation(
    mesh: &Discretisation,
    asm: &NonlinearModesAssembly,
) -> Result<NonlinearModesSolve, String> {
    let t0 = Instant::now();
    let spec = &asm.spec;
    let ma = &asm.mode_asm;
    let k0 = ma.k0;

    let target = if spec.evanescent { c(0.0, spec.n_target) } else { c(spec.n_target, 0.0) };
    let n_ask = (spec.mode_index + 3).max(4).min(ma.free.len().saturating_sub(1).max(1));
    let lin_modes = solve_mode_pairs_complex(ma, target, n_ask)?;
    if lin_modes.neff.len() < spec.mode_index {
        return Err(format!(
            "nonlinear_modes requested mode_index = {}, but only {} linear mode(s) converged near n_target = {}",
            spec.mode_index,
            lin_modes.neff.len(),
            spec.n_target
        ));
    }
    let m_idx = spec.mode_index - 1;
    let neff0 = lin_modes.neff[m_idx];
    let beta0 = neff0 * k0;

    // Reconstruct scaled free vector u0_free from (et, k0 * phi):
    let mut x0_tot = vec![c(0.0, 0.0); ma.n_tot];
    x0_tot[..ma.net].copy_from_slice(&lin_modes.et[m_idx]);
    for (p, &pv) in lin_modes.phi[m_idx].iter().enumerate() {
        x0_tot[ma.net + p] = pv * k0;
    }
    let mut u0_free: Vec<C> = ma.free.iter().map(|&gd| x0_tot[gd]).collect();

    let (p0_raw, gamma_re, gamma_tpa, a_eff) = compute_waveguide_gamma_and_aeff(mesh, asm, &u0_free, beta0);
    if p0_raw <= 1e-30 {
        return Err("selected waveguide mode carries zero propagating Poynting power (evanescent/cutoff)".into());
    }
    // Normalize u0_free to 1 Watt Poynting power and unit phase gauge!
    let scale_1w = (1.0 / p0_raw).sqrt();
    for v in &mut u0_free {
        *v *= scale_1w;
    }
    let u0_norm = u0_free.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-30);
    let u_ref: Vec<C> = u0_free.iter().map(|&z| z / u0_norm).collect();

    let powers: Vec<f64> = if !spec.powers_w.is_empty() { spec.powers_w.clone() } else { vec![spec.power_w] };

    let n_free = ma.free.len();
    let n_real = 2 * n_free;
    let n_sys = n_real + 2;
    let pat = &asm.uu_pattern;

    let (d_r_struct, d_c_struct) = nonlinear_modes_structural_scaling(asm);
    let mut d_r = vec![1.0_f64; n_sys];
    let mut d_c = vec![1.0_f64; n_sys];
    let mut jac = BorderedModeJacobian::zero(pat);

    let mut fac: Option<ShiftedFactorization<f64>> = None;
    let mut steps = Vec::with_capacity(powers.len());
    let mut tot_iters = 0usize;

    let mut prev_p = 0.0_f64;
    let mut u_prev = u0_free.clone();
    let mut beta_prev = beta0;

    for &pw in &powers {
        femcore::progress::check()?;
        if pw == 0.0 {
            let et_z = vec![c(0.0, 0.0); ma.net];
            let phi_z = vec![c(0.0, 0.0); ma.n_tot - ma.net];
            steps.push(NonlinearModeStep {
                power_w: 0.0,
                neff: neff0,
                et: et_z,
                phi: phi_z,
                newton_iterations: 0,
                residual_norm: 0.0,
            });
            continue;
        }

        // Initial guess at power `pw`:
        let (mut u_cur, mut beta_cur) = if prev_p > 0.0 {
            let ratio = (pw / prev_p).sqrt();
            (
                u_prev.iter().map(|&z| z * ratio).collect::<Vec<C>>(),
                beta_prev + c(gamma_re * (pw - prev_p), -gamma_tpa * (pw - prev_p)),
            )
        } else {
            let amp = pw.sqrt();
            (u0_free.iter().map(|&z| z * amp).collect::<Vec<C>>(), beta0 + c(gamma_re * pw, -gamma_tpa * pw))
        };

        // Characteristic scales ||A u_cur||_2, P, and ||u_cur||_2 so operator, power, and phase-gauge
        // residuals all have unit sensitivity O(au_scale * ||du|| / ||u||):
        let au_scale = ma.a.matvec(&u_cur).iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1.0);
        let u_scale = u_cur.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1.0);
        let p_scale = au_scale / pw.max(1e-30);
        let gauge_scale = au_scale / u_scale;

        let mut res = vec![0.0; n_sys];
        let mut converged = false;
        let mut it_used = 0usize;
        let mut rel_res = f64::INFINITY;

        for it in 0..spec.max_it {
            eval_nonlinear_mode_bordered(
                mesh,
                asm,
                &u_cur,
                beta_cur,
                &u_ref,
                pw,
                p_scale,
                gauge_scale,
                &mut res,
                Some(&mut jac),
            );
            let r_norm = res.iter().map(|v| v * v).sum::<f64>().sqrt();
            rel_res = r_norm / au_scale;
            if rel_res <= spec.rtol || r_norm <= 1e-13 * au_scale {
                converged = true;
                it_used = it;
                break;
            }

            // Equilibrate J -> D_r J D_c in place across (J_uu, C, G^T, D), solve via sparse J_uu + 2x2 Schur
            // complement (reusing symbolic LU), and recover Delta = D_c y.
            d_r.copy_from_slice(&d_r_struct);
            d_c.copy_from_slice(&d_c_struct);
            jac.equilibrate_two_sided(pat, &mut d_r, &mut d_c, NONLINEAR_MODES_RUIZ_PASSES);

            let rhs_eq: Vec<f64> = res.iter().zip(&d_r).map(|(&v, &dr)| -v * dr).collect();
            let mut delta = solve_bordered_mode_system(pat, &jac, &rhs_eq, false, &mut fac)?;
            for (dv, &dc) in delta.iter_mut().zip(&d_c) {
                *dv *= dc;
            }
            if delta.iter().any(|v| !v.is_finite()) {
                return Err(format!("nonlinear_modes linear solve produced non-finite step at P = {pw:.4e} W"));
            }

            // Armijo backtracking on ||res||_2:
            let mut alpha = 1.0_f64;
            let mut trial_res = vec![0.0; n_sys];
            let mut accepted_ls = false;
            for _bt in 0..12 {
                let u_try: Vec<C> =
                    (0..n_free).map(|k| u_cur[k] + c(alpha * delta[2 * k], alpha * delta[2 * k + 1])).collect();
                let b_try = beta_cur + c(alpha * delta[n_real], alpha * delta[n_real + 1]);
                eval_nonlinear_mode_bordered(
                    mesh,
                    asm,
                    &u_try,
                    b_try,
                    &u_ref,
                    pw,
                    p_scale,
                    gauge_scale,
                    &mut trial_res,
                    None,
                );
                let t_norm = trial_res.iter().map(|v| v * v).sum::<f64>().sqrt();
                if t_norm.is_finite() && t_norm <= (1.0 - 1e-4 * alpha) * r_norm {
                    u_cur = u_try;
                    beta_cur = b_try;
                    accepted_ls = true;
                    break;
                }
                alpha *= 0.5;
            }
            if !accepted_ls {
                for k in 0..n_free {
                    u_cur[k] += c(alpha * delta[2 * k], alpha * delta[2 * k + 1]);
                }
                beta_cur += c(alpha * delta[n_real], alpha * delta[n_real + 1]);
            }
            it_used = it + 1;
        }

        if !converged {
            return Err(format!(
                "nonlinear_modes Newton continuation did not converge at P = {pw:.4e} W (rel_res = {rel_res:.3e})"
            ));
        }

        tot_iters += it_used;
        prev_p = pw;
        u_prev = u_cur.clone();
        beta_prev = beta_cur;

        let mut x_full = vec![c(0.0, 0.0); ma.n_tot];
        for (fi, &gd) in ma.free.iter().enumerate() {
            x_full[gd] = u_cur[fi];
        }
        let et = x_full[..ma.net].to_vec();
        let phi: Vec<C> = x_full[ma.net..].iter().map(|&v| v / k0).collect();

        steps.push(NonlinearModeStep {
            power_w: pw,
            neff: beta_cur / k0,
            et,
            phi,
            newton_iterations: it_used,
            residual_norm: rel_res,
        });
    }

    let (fz, sy) = fac.as_ref().map_or((0, 0), |ff| (ff.stats().numeric_count, ff.stats().symbolic_count));
    Ok(NonlinearModesSolve {
        neff_linear: neff0,
        gamma_w_inv_m_inv: gamma_re,
        gamma_tpa_w_inv_m_inv: gamma_tpa,
        a_eff_m2: a_eff,
        steps,
        total_newton_iterations: tot_iters,
        total_factorizations: fz,
        symbolic_analyses: sy,
        solve_seconds: t0.elapsed().as_secs_f64(),
    })
}

/// Stage 3 of `Study::NonlinearModes`: builds `SolveResult` solutions and nonlinear waveguide scalars
/// (`neff_0`, `gamma (1/(W*m))`, `gamma_tpa (1/(W*m))`, `A_eff (m^2)`, `fom_tpa`, `neff(P)`, `delta_neff(P)`).
pub fn nonlinear_modes_fields(
    mesh: &Discretisation,
    asm: &NonlinearModesAssembly,
    solved: &NonlinearModesSolve,
) -> Result<SolveResult, String> {
    let freq = asm.spec.freq;
    let k0 = asm.mode_asm.k0;
    let mut solutions = Vec::with_capacity(solved.steps.len());
    let mut scalars: Vec<(String, Scalar)> = vec![
        ("neff_linear_re".into(), Scalar::Num(solved.neff_linear.re)),
        ("neff_linear_im".into(), Scalar::Num(solved.neff_linear.im)),
        ("gamma (1/(W*m))".into(), Scalar::Num(solved.gamma_w_inv_m_inv)),
        ("gamma_tpa (1/(W*m))".into(), Scalar::Num(solved.gamma_tpa_w_inv_m_inv)),
        ("A_eff (m^2)".into(), Scalar::Num(solved.a_eff_m2)),
    ];
    if solved.gamma_tpa_w_inv_m_inv > 1e-30 {
        // Standard two-photon figure of merit FOM_TPA = n_2 / (lambda_0 * beta_TPA) = gamma / (4 pi * gamma_TPA)
        let fom = solved.gamma_w_inv_m_inv.abs() / (4.0 * PI * solved.gamma_tpa_w_inv_m_inv);
        scalars.push(("fom_tpa".into(), Scalar::Num(fom)));
    }
    scalars.push(("newton_iterations".into(), Scalar::Num(solved.total_newton_iterations as f64)));

    let n_steps = solved.steps.len();
    for (si, st) in solved.steps.iter().enumerate() {
        let mc = ModesC {
            neff: vec![st.neff],
            et: vec![st.et.clone()],
            phi: vec![st.phi.clone()],
            et_left: vec![st.et.iter().map(|z| z.conj()).collect()],
            phi_left: vec![st.phi.iter().map(|z| z.conj()).collect()],
            biorth_norms: vec![c(1.0, 0.0)],
            is_non_symmetric: asm.mode_asm.is_non_symmetric,
            et_bwd: Vec::new(),
            phi_bwd: Vec::new(),
            bwd_residuals: Vec::new(),
            residuals: vec![st.residual_norm],
            restarts: 0,
            matvecs: 0,
            converged: true,
        };
        let (fields, cell_fields) = if st.power_w > 0.0 {
            mode_fields_complex_cells(mesh, &mc, 0, freq, asm.order)
        } else {
            let n = mesh.n_dofs(asm.order);
            let zf = vec![0.0; n];
            let fields = vec![
                Field::scalar("|E|", "a.u.", zf.clone()),
                Field::scalar("|Exz|", "a.u.", zf.clone()),
                Field::scalar("|Ey|", "a.u.", zf.clone()),
                Field::scalar("Re Ex", "a.u.", zf.clone()),
                Field::scalar("Re Ez", "a.u.", zf.clone()),
                Field::scalar("Re Ey", "a.u.", zf),
            ];
            let mut cells = CellFields::new(mesh, asm.order);
            let nc_tot = mesh.n_cells() * mesh.nloc(asm.order);
            for nm in ["Ex", "Ez", "Ey"] {
                cells.push_complex(nm, "a.u.", vec![0.0; nc_tot], vec![0.0; nc_tot]);
            }
            (fields, cells)
        };
        let txt = format!("{:.8} {:+.3e}i", st.neff.re, st.neff.im);
        solutions.push(Solution {
            label: format!("P = {:.4e} W: neff = {txt}", st.power_w),
            fields,
            cell_fields: cell_fields_of(&cell_fields),
            value: Some(st.power_w),
            eigenvalue: Some([st.neff.re, st.neff.im]),
        });

        let tag = if n_steps == 1 { String::new() } else { format!(" {}", si + 1) };
        let dneff = st.neff - solved.neff_linear;
        scalars.push((format!("power{tag} (W)"), Scalar::Num(st.power_w)));
        scalars.push((format!("neff_re{tag}"), Scalar::Num(st.neff.re)));
        scalars.push((format!("neff_im{tag}"), Scalar::Num(st.neff.im)));
        scalars.push((format!("delta_neff_re{tag}"), Scalar::Num(dneff.re)));
        scalars.push((format!("delta_neff_im{tag}"), Scalar::Num(dneff.im)));
        scalars.push((format!("delta_beta_re{tag} (1/m)"), Scalar::Num(dneff.re * k0)));
    }

    let mut diag = crate::diag::EmsDiag::new("nonlinear_mode_newton");
    let final_res = solved.steps.last().map_or(0.0, |s| s.residual_norm);
    diag.record_mode_residuals("nonlinear_modes", vec![final_res], true, None);
    let (diagnostics, error_budget) = diag.finish();

    Ok(SolveResult {
        physics: "ems".into(),
        study: "nonlinear_modes".into(),
        order: asm.order as u8,
        dim: 2,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log: vec![format!(
            "nonlinear_modes: neff(0) = {:.6}, gamma = {:.4e} 1/(W*m), A_eff = {:.4e} m^2, {} power step(s)",
            solved.neff_linear.re, solved.gamma_w_inv_m_inv, solved.a_eff_m2, n_steps
        )],
        seconds: solved.solve_seconds,
        dofs: mesh.n_dofs(asm.order),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

/// One-call 2D `Study::NonlinearModes` solver.
pub fn solve_nonlinear_modes(mesh: &Discretisation, problem: &Problem) -> Result<SolveResult, String> {
    let asm = assemble_nonlinear_modes(mesh, problem)?;
    let solved = solve_nonlinear_modes_continuation(mesh, &asm)?;
    nonlinear_modes_fields(mesh, &asm, &solved)
}

// =============================================================================================
// Wafer Crystal-Cut Euler Recipes (UX-E1-1), 2D->1D chi2 Recipe (FR-E1-5), & EO V_pi*L (FR-E2-5)
// =============================================================================================

/// Canonical crystal-cut orientations in nyx wafer coordinates (`x` lateral/in-plane, `y` waveguide
/// propagation, `z` wafer surface normal) using Bunge Z-X-Z Euler angles `[phi1, Phi, phi2]` in degrees
/// (`R = Rz(phi1) * Rx(Phi) * Rz(phi2)`, mapping crystal column vectors `v_global = R * v_crystal`, `UX-E1-1`).
///
/// Note for trigonal `3m` crystals such as $\text{LiNbO}_3$ (`lithium_niobate`, `lithium_niobate_mgo`):
/// linear permittivity is uniaxial ($n_x = n_y = n_o, n_z = n_e$), so any `phi2` rotation about crystal $+Z$
/// preserves $\boldsymbol{\varepsilon}$ (`diag(eps_e, eps_o, eps_o)`), whereas `r22 = -r12`, `r42 = r51`, and
/// `d22 = -d12` break azimuthal symmetry:
/// - `[90, 90, 90]` puts crystal $+X$ along wafer normal $+z$ and $+Z$ along lateral $+x$ (**X-cut, Y-prop**).
/// - `[90, 90, 0]` puts crystal $+Y$ along wafer normal $+z$ and $+Z$ along lateral $+x$ (**Y-cut, X-prop**).
/// - `[0, 0, 0]` puts crystal $+Z$ along wafer normal $+z$ (**Z-cut, Y-prop**).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum WaferCutOrientation {
    /// X-cut, Y-propagating (`euler_deg = [90, 90, 90]`: crystal `+X -> +z` normal, `-Y -> +y` prop, `+Z -> +x` TE).
    XCutYProp,
    /// X-cut, Z-propagating (`euler_deg = [180, 90, 90]`: crystal `+X -> +z` normal, `+Z -> +y` prop, `+Y -> +x` TE).
    XCutZProp,
    /// Y-cut, X-propagating (`euler_deg = [90, 90, 0]`: crystal `+Y -> +z` normal, `+X -> +y` prop, `+Z -> +x` TE).
    YCutXProp,
    /// Y-cut, Z-propagating (`euler_deg = [180, 90, 0]`: crystal `+Y -> +z` normal, `+Z -> +y` prop, `-X -> +x` TE).
    YCutZProp,
    /// Z-cut, Y-propagating (`euler_deg = [0, 0, 0]`: crystal `+Z -> +z` normal TM, `+Y -> +y` prop, `+X -> +x` TE).
    ZCutYProp,
    /// Z-cut, X-propagating (`euler_deg = [90, 0, 0]`: crystal `+Z -> +z` normal TM, `+X -> +y` prop, `+Y -> -x` TE).
    ZCutXProp,
}

impl WaferCutOrientation {
    /// Returns the Bunge Z-X-Z Euler angles `[phi1, Phi, phi2]` in degrees.
    pub fn euler_deg(self) -> [f64; 3] {
        match self {
            Self::XCutYProp => [90.0, 90.0, 90.0],
            Self::XCutZProp => [180.0, 90.0, 90.0],
            Self::YCutXProp => [90.0, 90.0, 0.0],
            Self::YCutZProp => [180.0, 90.0, 0.0],
            Self::ZCutYProp => [0.0, 0.0, 0.0],
            Self::ZCutXProp => [90.0, 0.0, 0.0],
        }
    }

    /// Returns the global wafer axes `[ex_crystal, ey_crystal, ez_crystal]` aligned with the crystal axes `(X_c, Y_c, Z_c)`.
    pub fn crystal_axes_in_wafer(self) -> [[f64; 3]; 3] {
        let r = femcore::material::rotation(self.euler_deg());
        [[r[0][0], r[1][0], r[2][0]], [r[0][1], r[1][1], r[2][1]], [r[0][2], r[1][2], r[2][2]]]
    }
}

/// Computes Bunge Z-X-Z Euler angles `[phi1, Phi, phi2]` (degrees) mapping crystal axes `(X_c, Y_c, Z_c)`
/// into global wafer coordinates `(x, y, z)` from desired directions `x_c_in_wafer` and `y_c_in_wafer` (`UX-E1-1`).
pub fn euler_from_crystal_axes(x_c_in_wafer: [f64; 3], y_c_in_wafer: [f64; 3]) -> Result<[f64; 3], String> {
    let norm = |v: [f64; 3]| -> f64 { (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt() };
    let nx = norm(x_c_in_wafer);
    if !nx.is_finite() || nx <= 1e-12 {
        return Err("crystal X axis vector in wafer frame must be non-zero".into());
    }
    let ex = [x_c_in_wafer[0] / nx, x_c_in_wafer[1] / nx, x_c_in_wafer[2] / nx];
    let dot_xy = ex[0] * y_c_in_wafer[0] + ex[1] * y_c_in_wafer[1] + ex[2] * y_c_in_wafer[2];
    let y_orth = [y_c_in_wafer[0] - dot_xy * ex[0], y_c_in_wafer[1] - dot_xy * ex[1], y_c_in_wafer[2] - dot_xy * ex[2]];
    let ny = norm(y_orth);
    if !ny.is_finite() || ny <= 1e-12 {
        return Err("crystal X and Y axis vectors in wafer frame must not be collinear".into());
    }
    let ey = [y_orth[0] / ny, y_orth[1] / ny, y_orth[2] / ny];
    let ez = [ex[1] * ey[2] - ex[2] * ey[1], ex[2] * ey[0] - ex[0] * ey[2], ex[0] * ey[1] - ex[1] * ey[0]];
    let rot = [[ex[0], ey[0], ez[0]], [ex[1], ey[1], ez[1]], [ex[2], ey[2], ez[2]]];
    Ok(femcore::material::euler_from_rotation(&rot))
}

fn eval_cell_poynting_and_energy(
    mixed: &femcore::mesh::mixed::MixedDiscretisation,
    sol: &Solution,
    neff_re: f64,
    eps_by_dom: &BTreeMap<i32, [[f64; 3]; 3]>,
    order: u8,
) -> Result<(f64, f64, f64), String> {
    let ef = find_complex_e_cell_fields(sol)?;
    let hf_opt = find_complex_h_cell_fields(sol);
    let space_e = cell_field_lagrange_space(ef.x.sample_order.unwrap_or(order), ef.x.nloc);
    let nc = mixed.n_cells();
    if ef.x.re.len() < nc * ef.x.nloc {
        return Err("optical cell_fields length does not match 2D mesh cell count".into());
    }
    let space_h = hf_opt.as_ref().map(|h| cell_field_lagrange_space(h.x.sample_order.unwrap_or(order), h.x.nloc));
    let mut nv_e = Vec::new();
    let mut nv_h = Vec::new();
    let mut dxi = Vec::new();
    let mut jac_n = Vec::new();
    let mut jac_dn = Vec::new();
    let mut poynting_y = 0.0_f64;
    let mut int_e_sq = 0.0_f64;
    let mut int_e_eps_e = 0.0_f64;

    for ci in 0..nc {
        let dom = mixed.cell_labels[ci];
        let er = eps_by_dom.get(&dom).copied().unwrap_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let le = lagrange_nloc(iso.cell_type, space_e);
        let base_e = ci * ef.x.nloc;
        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut jac_n, &mut jac_dn);
            let wq = w_ref * jac.det.abs();
            lagrange_shape_into(iso.cell_type, space_e, xi, &mut nv_e, &mut dxi);
            let e = eval_cvec3_at_quad(&ef, base_e, &nv_e[..le]);
            let e2 = e[0].norm_sqr() + e[1].norm_sqr() + e[2].norm_sqr();
            int_e_sq += e2 * wq;
            for a in 0..3 {
                for b in 0..3 {
                    int_e_eps_e += er[a][b] * (e[a].conj() * e[b]).re * wq;
                }
            }
            if let (Some(hf), Some(sh)) = (&hf_opt, space_h) {
                let lh = lagrange_nloc(iso.cell_type, sh);
                lagrange_shape_into(iso.cell_type, sh, xi, &mut nv_h, &mut dxi);
                let h = eval_cvec3_at_quad(hf, ci * hf.x.nloc, &nv_h[..lh]);
                poynting_y += 0.5 * (e[2].conj() * h[0] - e[0].conj() * h[2]).re * wq;
            }
        }
    }
    if hf_opt.is_none() || poynting_y.abs() <= 1e-300 {
        let eta0 = (MU0 / EPS0).sqrt();
        poynting_y = 0.5 * (neff_re.abs().max(1.0) / eta0) * int_e_sq;
    }
    Ok((poynting_y.abs(), int_e_sq, int_e_eps_e))
}

/// Per-domain optical and $\chi^{(2)}$ parameters for [`compute_chi2_overlap`] (`FR-E1-5`).
#[derive(Clone, Debug)]
pub struct Chi2OverlapDomainMaterial {
    /// Linear relative permittivity tensor at $\omega_1$ in global wafer coordinates.
    pub eps_r_1: [[f64; 3]; 3],
    /// Linear relative permittivity tensor at $\omega_2 = 2\omega_1$ in global wafer coordinates.
    pub eps_r_2: [[f64; 3]; 3],
    /// Rotated second-order nonlinear susceptibility tensor $d_{ijk}$ ($\text{m/V}$) in global wafer coordinates.
    pub d_global_rank3: [[[f64; 3]; 3]; 3],
    /// Periodic QPM order $m \ge 1$ (default `1`).
    pub qpm_order: usize,
    /// Periodic QPM duty cycle $D \in (0, 1)$ (default `0.5`).
    pub qpm_duty_cycle: f64,
    /// Optional periodic QPM poling period $\Lambda$ (m) when specified on the domain material.
    pub qpm_period_m: Option<f64>,
}

/// Configuration options for [`compute_chi2_overlap`] (`FR-E1-5`).
#[derive(Clone, Debug)]
pub struct Chi2OverlapOptions {
    /// 0-based solution index in the fundamental ($\omega_1$) result (default `0`).
    pub fundamental_solution: usize,
    /// 0-based solution index in the harmonic ($\omega_2$) result (default `0`).
    pub harmonic_solution: usize,
    /// Optional fundamental frequency $f_1$ (Hz) if not exported on the `SolveResult`.
    pub freq_1_hz: Option<f64>,
    /// Optional harmonic frequency $f_2$ (Hz); defaults to `"freq (Hz)"` on harmonic result or `2 * f_1`.
    pub freq_2_hz: Option<f64>,
    /// Optional QPM period $\Lambda$ (m) overriding domain material QPM period (`None` uses ideal $2 L_c$).
    pub qpm_period_m: Option<f64>,
    /// Optional QPM order $m \ge 1$ (`None` uses domain material QPM order or `1`).
    pub qpm_order: Option<usize>,
    /// Optional QPM duty cycle $D \in (0, 1)$ (`None` uses domain material duty cycle or `0.5`).
    pub qpm_duty_cycle: Option<f64>,
    /// Device interaction length $L$ (m) for $\text{sinc}^2$ acceptance bandwidth and conversion estimate (default `4.0e-3`).
    pub length_m: f64,
    /// Reference input pump power $P_1$ (W) for conversion efficiency estimates (default `1.0`).
    pub pump_power_w: f64,
}

impl Default for Chi2OverlapOptions {
    fn default() -> Self {
        Self {
            fundamental_solution: 0,
            harmonic_solution: 0,
            freq_1_hz: None,
            freq_2_hz: None,
            qpm_period_m: None,
            qpm_order: None,
            qpm_duty_cycle: None,
            length_m: 4.0e-3,
            pump_power_w: 1.0,
        }
    }
}

/// Reduced 1D $\chi^{(2)}$ SHG coupling parameters, QPM matching period, group-velocity mismatch,
/// and $\text{sinc}^2$ acceptance bandwidth from two 2D `ems::modes` solves (`FR-E1-5`).
#[derive(Clone, Debug, Serialize)]
pub struct Chi2OverlapReport {
    pub freq_1_hz: f64,
    pub freq_2_hz: f64,
    pub wavelength_1_m: f64,
    pub wavelength_2_m: f64,
    pub fundamental_mode: usize,
    pub harmonic_mode: usize,
    pub fundamental_class: WaveguideModeClass,
    pub harmonic_class: WaveguideModeClass,
    pub neff_1_re: f64,
    pub neff_2_re: f64,
    pub n_g_1: Option<f64>,
    pub n_g_2: Option<f64>,
    pub d_eff_m_per_v: f64,
    pub d_eff_pm_per_v: f64,
    pub d_eff_qpm_m_per_v: f64,
    pub d_eff_qpm_pm_per_v: f64,
    pub a_eff_m2: f64,
    pub a_eff_um2: f64,
    pub eta_unpoled_per_w_m2: f64,
    pub eta_unpoled_pct_per_w_cm2: f64,
    pub eta_qpm_per_w_m2: f64,
    pub eta_qpm_pct_per_w_cm2: f64,
    pub delta_beta_rad_per_m: f64,
    pub delta_k_effective_rad_per_m: f64,
    pub coherence_length_m: f64,
    pub qpm_period_ideal_m: f64,
    pub qpm_period_used_m: f64,
    pub qpm_order: usize,
    pub qpm_duty_cycle: f64,
    pub qpm_fourier_factor: f64,
    pub gvm_s_per_m: Option<f64>,
    pub gvm_fs_per_mm: Option<f64>,
    pub length_m: f64,
    pub pump_power_w: f64,
    pub sinc2_acceptance: f64,
    pub bandwidth_delta_k_fwhm_rad_per_m: f64,
    pub bandwidth_fwhm_hz: Option<f64>,
    pub bandwidth_fwhm_nm: Option<f64>,
    pub shg_conversion_small_signal: f64,
    pub shg_conversion_depleted: f64,
}

fn materials_eps_tensor(mats: &femcore::props::Materials, dom: i32) -> [[f64; 3]; 3] {
    mats.aniso
        .get(&dom)
        .and_then(|a| a.permittivity.as_ref().map(|t| femcore::material::tensor_global(t, a.euler_deg)))
        .unwrap_or_else(|| {
            let e = mats.get(dom, "eps_r").unwrap_or(1.0);
            [[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e]]
        })
}

/// Extracts per-domain [`Chi2OverlapDomainMaterial`] definitions from two assembled 2D [`Problem`] objects.
pub fn chi2_domains_from_problems(
    mesh: &Mesh,
    problem_1: &Problem,
    problem_2: &Problem,
) -> Result<BTreeMap<i32, Chi2OverlapDomainMaterial>, String> {
    let mut doms = BTreeSet::new();
    match mesh {
        Mesh::D2(s) => {
            for &l in &s.label {
                doms.insert(l);
            }
        }
        Mesh::D3(_) => return Err("chi2_overlap requires a 2D waveguide cross-section mesh".into()),
    }
    let mut out = BTreeMap::new();
    for dom in doms {
        let eps_r_1 = materials_eps_tensor(&problem_1.materials, dom);
        let eps_r_2 = materials_eps_tensor(&problem_2.materials, dom);
        let mut d_global_rank3 = [[[0.0_f64; 3]; 3]; 3];
        let mut qpm_order = 1usize;
        let mut qpm_duty_cycle = 0.5_f64;
        let mut qpm_period_m = None;
        if let Some(an) = problem_1.materials.aniso.get(&dom).or_else(|| problem_2.materials.aniso.get(&dom)) {
            if let Some(ref nl) = an.nonlinear {
                if let Some(ref c2) = nl.chi2 {
                    let d_glob = c2.d_global(an.euler_deg);
                    d_global_rank3 = femcore::material::d_voigt_to_rank3(&d_glob);
                }
                if let Some(ref qpm) = nl.qpm {
                    qpm.validate()?;
                    qpm_order = 1;
                    qpm_duty_cycle = qpm.duty_cycle;
                    qpm_period_m = qpm.period.filter(|&p| p > 0.0 && p.is_finite());
                }
            }
        }
        out.insert(
            dom,
            Chi2OverlapDomainMaterial { eps_r_1, eps_r_2, d_global_rank3, qpm_order, qpm_duty_cycle, qpm_period_m },
        );
    }
    Ok(out)
}

/// Extracts per-domain [`Chi2OverlapDomainMaterial`] definitions from two engine [`ProblemSpec`] definitions.
pub fn chi2_domains_from_problem_specs(
    mesh: &Mesh,
    spec_1: &ProblemSpec,
    spec_2: &ProblemSpec,
    library: Option<&std::sync::Arc<Library>>,
    resolver: &dyn LabelResolver,
    freq_1_hz: f64,
    freq_2_hz: f64,
) -> Result<BTreeMap<i32, Chi2OverlapDomainMaterial>, String> {
    let props = crate::Ems.properties();
    let mut ctx1 = Ctx::new(resolver);
    ctx1.library = library.cloned();
    ctx1.frequency = Some(freq_1_hz);
    ctx1.wavelength = Some(C0 / freq_1_hz);
    let mats1 = nyx_physics::decode::materials_by_label(spec_1, &ctx1, &props).map_err(|e| e.to_string())?;

    let mut ctx2 = Ctx::new(resolver);
    ctx2.library = library.cloned();
    ctx2.frequency = Some(freq_2_hz);
    ctx2.wavelength = Some(C0 / freq_2_hz);
    let mats2 = nyx_physics::decode::materials_by_label(spec_2, &ctx2, &props).map_err(|e| e.to_string())?;

    let mut p1 = Problem::new(Study::Modes { freq: freq_1_hz, n_target: 1.0, evanescent: false, n_modes: 1 }, 1);
    p1.materials = mats1;
    let mut p2 = Problem::new(Study::Modes { freq: freq_2_hz, n_target: 1.0, evanescent: false, n_modes: 1 }, 1);
    p2.materials = mats2;
    chi2_domains_from_problems(mesh, &p1, &p2)
}

fn exact_scalar_num(res: &SolveResult, name: &str) -> Option<f64> {
    res.scalars.iter().find(|(k, _)| k == name).and_then(|(_, v)| match v {
        Scalar::Num(x) if x.is_finite() => Some(*x),
        _ => None,
    })
}

fn read_group_index(res: &SolveResult, idx: usize) -> Option<f64> {
    let m_num = idx + 1;
    if let Some(ng) = exact_scalar_num(res, &format!("n_g {m_num}")).filter(|v| v.abs() > 1e-6) {
        return Some(ng);
    }
    exact_scalar_num(res, &format!("v_g {m_num} (m/s)")).filter(|v| v.abs() > 1e-9 * C0).map(|vg| C0 / vg)
}

fn read_mode_class(res: &SolveResult, idx: usize) -> WaveguideModeClass {
    let m_num = idx + 1;
    let ex = exact_scalar_num(res, &format!("Ex share {m_num}")).unwrap_or(0.0);
    let ey = exact_scalar_num(res, &format!("Ey share {m_num}")).unwrap_or(0.0);
    let ez = exact_scalar_num(res, &format!("Ez share {m_num}")).unwrap_or(0.0);
    classify_mode_class([ex, ey, ez])
}

/// Computes the 2D-to-1D $\chi^{(2)}$ SHG coupling recipe (`chi2_overlap`, `FR-E1-5`):
/// effective $d_{\text{eff}}$ (including QPM duty-cycle Fourier factor $\frac{2\sin(\pi m D)}{\pi m}$),
/// effective area $A_{\text{eff}}$, normalized efficiency $\eta$ ($\text{W}^{-1}\text{m}^{-2}$ and $\%\,\text{W}^{-1}\text{cm}^{-2}$),
/// ideal QPM period $\Lambda_{\text{QPM}}$, group-velocity mismatch $\text{GVM}$, and $\text{sinc}^2$ acceptance bandwidth.
pub fn compute_chi2_overlap(
    mesh: &Mesh,
    res_1: &SolveResult,
    res_2: &SolveResult,
    domain_mats: &BTreeMap<i32, Chi2OverlapDomainMaterial>,
    opts: &Chi2OverlapOptions,
) -> Result<Chi2OverlapReport, String> {
    if opts.length_m <= 0.0 || !opts.length_m.is_finite() {
        return Err(format!("chi2_overlap length_m must be positive and finite (got {})", opts.length_m));
    }
    if opts.pump_power_w < 0.0 || !opts.pump_power_w.is_finite() {
        return Err(format!("chi2_overlap pump_power_w must be finite and >= 0 (got {})", opts.pump_power_w));
    }
    let mixed = discretise_mixed(mesh).map_err(|e| e.to_string())?;
    let sol_1 = res_1.solutions.get(opts.fundamental_solution).ok_or_else(|| {
        format!(
            "fundamental solution index {} out of bounds ({} mode(s))",
            opts.fundamental_solution,
            res_1.solutions.len()
        )
    })?;
    let sol_2 = res_2.solutions.get(opts.harmonic_solution).ok_or_else(|| {
        format!("harmonic solution index {} out of bounds ({} mode(s))", opts.harmonic_solution, res_2.solutions.len())
    })?;

    let freq_1_hz = opts
        .freq_1_hz
        .filter(|f| f.is_finite() && *f > 0.0)
        .or_else(|| read_mode_freq_hz(res_1))
        .ok_or("chi2_overlap could not determine fundamental frequency f_1 (pass params.freq_1_hz)")?;
    let freq_2_hz = opts
        .freq_2_hz
        .filter(|f| f.is_finite() && *f > 0.0)
        .or_else(|| read_mode_freq_hz(res_2))
        .unwrap_or(2.0 * freq_1_hz);
    let omega_2 = 2.0 * PI * freq_2_hz;
    let wavelength_1_m = C0 / freq_1_hz;
    let wavelength_2_m = C0 / freq_2_hz;
    let k0_1 = 2.0 * PI / wavelength_1_m;
    let k0_2 = 2.0 * PI / wavelength_2_m;

    let neff_1 = solution_neff_c(res_1, opts.fundamental_solution)?;
    let neff_2 = solution_neff_c(res_2, opts.harmonic_solution)?;

    let eps1_map: BTreeMap<i32, [[f64; 3]; 3]> = domain_mats.iter().map(|(&d, m)| (d, m.eps_r_1)).collect();
    let eps2_map: BTreeMap<i32, [[f64; 3]; 3]> = domain_mats.iter().map(|(&d, m)| (d, m.eps_r_2)).collect();
    let (p1, int_e1_sq, _) = eval_cell_poynting_and_energy(&mixed, sol_1, neff_1.re, &eps1_map, res_1.order)?;
    let (p2, int_e2_sq, _) = eval_cell_poynting_and_energy(&mixed, sol_2, neff_2.re, &eps2_map, res_2.order)?;

    let e1_cf = find_complex_e_cell_fields(sol_1)?;
    let e2_cf = find_complex_e_cell_fields(sol_2)?;
    let s1 = cell_field_lagrange_space(e1_cf.x.sample_order.unwrap_or(res_1.order), e1_cf.x.nloc);
    let s2 = cell_field_lagrange_space(e2_cf.x.sample_order.unwrap_or(res_2.order), e2_cf.x.nloc);

    let mut nv_1 = Vec::new();
    let mut nv_2 = Vec::new();
    let mut dxi = Vec::new();
    let mut jac_n = Vec::new();
    let mut jac_dn = Vec::new();
    let mut int_nl_vec = c(0.0, 0.0);
    let mut int_nl_qpm_vec = c(0.0, 0.0);
    let mut int_scalar_overlap = 0.0_f64;
    let mut domain_qpm_order = None;
    let mut domain_qpm_duty = None;
    let mut domain_qpm_period = None;

    for ci in 0..mixed.n_cells() {
        let dom = mixed.cell_labels[ci];
        let Some(dm) = domain_mats.get(&dom) else { continue };
        let max_d = dm.d_global_rank3.iter().flatten().flatten().fold(0.0_f64, |a, &v| a.max(v.abs()));
        if max_d <= 0.0 {
            continue;
        }
        let m_ord = opts.qpm_order.unwrap_or(dm.qpm_order).max(1);
        let duty = opts.qpm_duty_cycle.unwrap_or(dm.qpm_duty_cycle).clamp(1e-6, 1.0 - 1e-6);
        let fourier_dom = (2.0 * (PI * (m_ord as f64) * duty).sin()) / (PI * (m_ord as f64));
        if domain_qpm_order.is_none() {
            domain_qpm_order = Some(m_ord);
            domain_qpm_duty = Some(duty);
            domain_qpm_period = dm.qpm_period_m;
        }

        let iso = IsoparametricCell::from_mesh(&mixed, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let l1 = lagrange_nloc(iso.cell_type, s1);
        let l2 = lagrange_nloc(iso.cell_type, s2);
        let b1 = ci * e1_cf.x.nloc;
        let b2 = ci * e2_cf.x.nloc;
        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut jac_n, &mut jac_dn);
            let wq = w_ref * jac.det.abs();
            lagrange_shape_into(iso.cell_type, s1, xi, &mut nv_1, &mut dxi);
            lagrange_shape_into(iso.cell_type, s2, xi, &mut nv_2, &mut dxi);
            let ev1 = eval_cvec3_at_quad(&e1_cf, b1, &nv_1[..l1]);
            let ev2 = eval_cvec3_at_quad(&e2_cf, b2, &nv_2[..l2]);
            let e1_mag2 = ev1[0].norm_sqr() + ev1[1].norm_sqr() + ev1[2].norm_sqr();
            let e2_mag = (ev2[0].norm_sqr() + ev2[1].norm_sqr() + ev2[2].norm_sqr()).sqrt();
            int_scalar_overlap += e2_mag * e1_mag2 * wq;

            let mut loc_contr = c(0.0, 0.0);
            for i in 0..3 {
                let mut pol_i = c(0.0, 0.0);
                for j in 0..3 {
                    for k in 0..3 {
                        pol_i += ev1[j] * ev1[k] * dm.d_global_rank3[i][j][k];
                    }
                }
                loc_contr += ev2[i].conj() * pol_i;
            }
            int_nl_vec += loc_contr * wq;
            int_nl_qpm_vec += loc_contr * (fourier_dom * wq);
        }
    }

    let qpm_order = opts.qpm_order.or(domain_qpm_order).unwrap_or(1).max(1);
    let qpm_duty_cycle = opts.qpm_duty_cycle.or(domain_qpm_duty).unwrap_or(0.5).clamp(1e-6, 1.0 - 1e-6);
    let qpm_fourier_factor = (2.0 * (PI * (qpm_order as f64) * qpm_duty_cycle).sin()) / (PI * (qpm_order as f64));

    let norm_denom = (p2.sqrt() * p1).max(1e-300);
    // Coupled-mode SHG coupling coefficient: dA2/dy = -j kappa A1^2 exp(j Delta_beta y), kappa = (omega_2 * eps0 / 4) * int E2* . (d : E1 E1) / (sqrt(P2) * P1)
    let kappa_unpoled = (0.25 * omega_2 * EPS0) * (int_nl_vec.norm() / norm_denom);
    let kappa_qpm = (0.25 * omega_2 * EPS0) * (int_nl_qpm_vec.norm() / norm_denom);
    let eta_unpoled_per_w_m2 = kappa_unpoled * kappa_unpoled;
    let eta_qpm_per_w_m2 = kappa_qpm * kappa_qpm;

    let d_eff_m_per_v = if int_scalar_overlap > 1e-300 { int_nl_vec.norm() / int_scalar_overlap } else { 0.0 };
    let d_eff_qpm_m_per_v = if int_scalar_overlap > 1e-300 { int_nl_qpm_vec.norm() / int_scalar_overlap } else { 0.0 };
    let a_eff_m2 = if int_scalar_overlap > 1e-300 {
        (int_e1_sq * int_e1_sq * int_e2_sq) / (int_scalar_overlap * int_scalar_overlap)
    } else {
        f64::INFINITY
    };

    let delta_beta = 2.0 * (neff_1.re * k0_1) - (neff_2.re * k0_2);
    let coherence_length_m = if delta_beta.abs() > 1e-30 { PI / delta_beta.abs() } else { f64::INFINITY };
    let qpm_period_ideal_m = 2.0 * coherence_length_m;
    let qpm_period_used_m = opts.qpm_period_m.or(domain_qpm_period).unwrap_or(qpm_period_ideal_m);
    let delta_k_effective = if qpm_period_used_m.is_finite() && qpm_period_used_m > 0.0 {
        let sign = if delta_beta >= 0.0 { 1.0 } else { -1.0 };
        delta_beta - sign * 2.0 * PI * (qpm_order as f64) / qpm_period_used_m
    } else {
        delta_beta
    };

    let arg = 0.5 * delta_k_effective * opts.length_m;
    let sinc = if arg.abs() < 1e-12 { 1.0 - arg * arg / 6.0 } else { arg.sin() / arg };
    let sinc2_acceptance = sinc * sinc;
    let bandwidth_delta_k_fwhm_rad_per_m = (4.0 * 1.391_557_378_251_500_3) / opts.length_m;

    let n_g_1 = read_group_index(res_1, opts.fundamental_solution);
    let n_g_2 = read_group_index(res_2, opts.harmonic_solution);
    let gvm_s_per_m = match (n_g_1, n_g_2) {
        (Some(ng1), Some(ng2)) => Some((ng2 - ng1) / C0),
        _ => None,
    };
    let (bandwidth_fwhm_hz, bandwidth_fwhm_nm) = match gvm_s_per_m {
        Some(gvm) if gvm.abs() > 1e-30 => {
            // sinc^2(GVM * delta_omega_1 * L) = 0.5 at |GVM * delta_omega_1 * L| = 1.391557378 -> FWHM in omega_1 is 2*1.391557378/(|GVM|*L)
            let dw1_fwhm = (2.0 * 1.391_557_378_251_500_3) / (gvm.abs() * opts.length_m);
            let df1_fwhm = dw1_fwhm / (2.0 * PI);
            let dlam1_m = df1_fwhm * (wavelength_1_m * wavelength_1_m) / C0;
            (Some(df1_fwhm), Some(dlam1_m * 1e9))
        }
        _ => (None, None),
    };

    let gl_ideal = (eta_qpm_per_w_m2 * opts.pump_power_w).sqrt() * opts.length_m;
    let shg_conversion_small_signal =
        eta_qpm_per_w_m2 * opts.pump_power_w * (opts.length_m * opts.length_m) * sinc2_acceptance;
    let shg_conversion_depleted = if delta_k_effective.abs() <= 1e-3 * (2.0 * PI / opts.length_m) {
        gl_ideal.tanh().powi(2)
    } else {
        shg_conversion_small_signal.min(1.0)
    };

    Ok(Chi2OverlapReport {
        freq_1_hz,
        freq_2_hz,
        wavelength_1_m,
        wavelength_2_m,
        fundamental_mode: opts.fundamental_solution + 1,
        harmonic_mode: opts.harmonic_solution + 1,
        fundamental_class: read_mode_class(res_1, opts.fundamental_solution),
        harmonic_class: read_mode_class(res_2, opts.harmonic_solution),
        neff_1_re: neff_1.re,
        neff_2_re: neff_2.re,
        n_g_1,
        n_g_2,
        d_eff_m_per_v,
        d_eff_pm_per_v: d_eff_m_per_v * 1e12,
        d_eff_qpm_m_per_v,
        d_eff_qpm_pm_per_v: d_eff_qpm_m_per_v * 1e12,
        a_eff_m2,
        a_eff_um2: a_eff_m2 * 1e12,
        eta_unpoled_per_w_m2,
        eta_unpoled_pct_per_w_cm2: eta_unpoled_per_w_m2 * 1e-2,
        eta_qpm_per_w_m2,
        eta_qpm_pct_per_w_cm2: eta_qpm_per_w_m2 * 1e-2,
        delta_beta_rad_per_m: delta_beta,
        delta_k_effective_rad_per_m: delta_k_effective,
        coherence_length_m,
        qpm_period_ideal_m,
        qpm_period_used_m,
        qpm_order,
        qpm_duty_cycle,
        qpm_fourier_factor,
        gvm_s_per_m,
        gvm_fs_per_mm: gvm_s_per_m.map(|g| g * 1e12),
        length_m: opts.length_m,
        pump_power_w: opts.pump_power_w,
        sinc2_acceptance,
        bandwidth_delta_k_fwhm_rad_per_m,
        bandwidth_fwhm_hz,
        bandwidth_fwhm_nm,
        shg_conversion_small_signal,
        shg_conversion_depleted,
    })
}

/// Per-domain optical permittivity and rotated Pockels EO tensor for [`compute_eo_vpi`] (`FR-E2-5`).
#[derive(Clone, Debug)]
pub struct EoVpiDomainMaterial {
    /// Linear relative permittivity tensor at optical frequency in global wafer coordinates.
    pub eps_r: [[f64; 3]; 3],
    /// Optional rotated $6 \times 3$ textbook-Voigt linear electro-optic Pockels tensor ($\text{m/V}$) in wafer coordinates.
    pub r_global_tb: Option<[[f64; 3]; 6]>,
}

/// Configuration options for [`compute_eo_vpi`] (`FR-E2-5`).
#[derive(Clone, Debug, Default)]
pub struct EoVpiOptions {
    /// 0-based mode index in the `ems::modes` `SolveResult` (default `0`).
    pub mode_solution: usize,
    /// 0-based solution index in the `dfs::electrostatic` `SolveResult` (default `0`).
    pub dc_solution: usize,
    /// Optional optical frequency (Hz) if not stored on the optical `SolveResult`.
    pub freq_hz: Option<f64>,
    /// Applied DC bias voltage across the active electrodes (V). If `None`, inferred as `max(V) - min(V)` from `dc_result` (fallback `1.0`).
    pub voltage_v: Option<f64>,
    /// Optional electrode gap $g$ (m) to also report gap-normalized textbook EO overlap $\Gamma_{\text{gap}}$.
    pub gap_m: Option<f64>,
    /// Optional active modulator length $L$ (m) to report absolute $V_\pi$ (V).
    pub length_m: Option<f64>,
}

/// Electro-optic phase-modulator report (`analyse(analysis="eo_vpi")`, `FR-E2-5`).
#[derive(Clone, Debug, Serialize)]
pub struct EoVpiReport {
    pub freq_hz: f64,
    pub wavelength_m: f64,
    pub mode: usize,
    pub mode_class: WaveguideModeClass,
    pub neff_re: f64,
    pub neff_im: f64,
    pub v_bias_v: f64,
    pub delta_neff: f64,
    pub dn_eff_d_v_per_v: f64,
    pub v_pi_l_single_v_m: f64,
    pub v_pi_l_single_v_cm: f64,
    pub v_pi_l_push_pull_v_m: f64,
    pub v_pi_l_push_pull_v_cm: f64,
    pub v_pi_single_v: Option<f64>,
    pub v_pi_push_pull_v: Option<f64>,
    pub eo_overlap_gamma: f64,
    pub confinement_eo_domains: f64,
    /// Optional gap-normalized textbook EO overlap $\Gamma_{\text{gap}}$ when `gap_m` is provided.
    pub eo_gap_overlap_gamma: Option<f64>,
    /// Indexing convention used by `mode` / `mode_solution` inputs (`1_based` for `mode`, `0_based` for `mode_solution`).
    pub mode_index_convention: &'static str,
    /// Definition distinguishing peak-normalized `eo_overlap_gamma` from textbook `eo_gap_overlap_gamma`.
    pub eo_overlap_gamma_definition: &'static str,
}

/// Extracts per-domain [`EoVpiDomainMaterial`] definitions from an assembled optical [`Problem`].
pub fn eo_domains_from_problem(mesh: &Mesh, problem: &Problem) -> Result<BTreeMap<i32, EoVpiDomainMaterial>, String> {
    let mut doms = BTreeSet::new();
    match mesh {
        Mesh::D2(s) => {
            for &l in &s.label {
                doms.insert(l);
            }
        }
        Mesh::D3(_) => return Err("eo_vpi requires a 2D waveguide cross-section mesh".into()),
    }
    let eo_pe = problem.domain_eo_pe_global();
    let mut out = BTreeMap::new();
    for dom in doms {
        let eps_r = materials_eps_tensor(&problem.materials, dom);
        let r_global_tb = eo_pe.get(&dom).and_then(|(r, _)| *r);
        out.insert(dom, EoVpiDomainMaterial { eps_r, r_global_tb });
    }
    Ok(out)
}

/// Extracts per-domain [`EoVpiDomainMaterial`] definitions from an engine optical [`ProblemSpec`].
pub fn eo_domains_from_problem_spec(
    mesh: &Mesh,
    spec: &ProblemSpec,
    library: Option<&std::sync::Arc<Library>>,
    resolver: &dyn LabelResolver,
    freq_hz: f64,
) -> Result<BTreeMap<i32, EoVpiDomainMaterial>, String> {
    let props = crate::Ems.properties();
    let mut ctx = Ctx::new(resolver);
    ctx.library = library.cloned();
    ctx.frequency = Some(freq_hz);
    ctx.wavelength = Some(C0 / freq_hz);
    let mats = nyx_physics::decode::materials_by_label(spec, &ctx, &props).map_err(|e| e.to_string())?;
    let mut p = Problem::new(Study::Modes { freq: freq_hz, n_target: 1.0, evanescent: false, n_modes: 1 }, 1);
    p.materials = mats;
    eo_domains_from_problem(mesh, &p)
}

enum DcFieldReader<'a> {
    CellVec {
        ex: &'a nyx_physics::CellField,
        ez: &'a nyx_physics::CellField,
        ey: Option<&'a nyx_physics::CellField>,
        space: LagrangeSpace,
    },
    CellPotential {
        v: &'a nyx_physics::CellField,
        space: LagrangeSpace,
    },
    NodalVec {
        ex: Vec<f64>,
        ez: Vec<f64>,
        ey: Option<Vec<f64>>,
    },
    NodalPotential {
        v: &'a [f64],
    },
}

fn infer_v_bias(dc_sol: &Solution) -> f64 {
    if let Some(vf) = dc_sol.field("V") {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in &vf.values {
            if v.is_finite() {
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        if lo.is_finite() && hi.is_finite() && (hi - lo) > 1e-12 {
            return hi - lo;
        }
    }
    if let Some(vc) = dc_sol.cell_fields.iter().find(|f| f.name == "V") {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        for &v in &vc.re {
            if v.is_finite() {
                lo = lo.min(v);
                hi = hi.max(v);
            }
        }
        if lo.is_finite() && hi.is_finite() && (hi - lo) > 1e-12 {
            return hi - lo;
        }
    }
    1.0
}

fn build_dc_field_reader<'a>(
    mixed: &femcore::mesh::mixed::MixedDiscretisation,
    dc_sol: &'a Solution,
    dc_order: u8,
) -> Result<DcFieldReader<'a>, String> {
    let nc = mixed.n_cells();
    if let (Some(ex), Some(ez)) =
        (dc_sol.cell_fields.iter().find(|f| f.name == "Ex"), dc_sol.cell_fields.iter().find(|f| f.name == "Ez"))
    {
        if ex.re.len() >= nc * ex.nloc && ez.re.len() >= nc * ez.nloc {
            let space = cell_field_lagrange_space(ex.sample_order.unwrap_or(dc_order), ex.nloc);
            let ey = dc_sol.cell_fields.iter().find(|f| f.name == "Ey").filter(|f| f.re.len() >= nc * ex.nloc);
            return Ok(DcFieldReader::CellVec { ex, ez, ey, space });
        }
    }
    if let Some(vc) = dc_sol.cell_fields.iter().find(|f| f.name == "V") {
        if vc.re.len() >= nc * vc.nloc {
            let space = cell_field_lagrange_space(vc.sample_order.unwrap_or(dc_order), vc.nloc);
            return Ok(DcFieldReader::CellPotential { v: vc, space });
        }
    }
    let np = mixed.n_points();
    if let (Some(ex), Some(ez)) = (dc_sol.flat("Ex"), dc_sol.flat("Ez")) {
        if ex.len() >= np && ez.len() >= np {
            let ey = dc_sol.flat("Ey").filter(|f| f.len() >= np);
            return Ok(DcFieldReader::NodalVec { ex, ez, ey });
        }
    }
    if let Some(vf) = dc_sol.field("V") {
        if vf.values.len() >= np {
            return Ok(DcFieldReader::NodalPotential { v: &vf.values });
        }
    }
    Err("eo_vpi requires `dfs` electrostatic `cell_fields` ('V' or 'Ex'/'Ez') or nodal `fields` ('E' or 'V')".into())
}

/// Computes electro-optic half-wave voltage-length product $V_\pi L$, differential modulation slope
/// $\mathrm{d}n_{\text{eff}}/\mathrm{d}V$, and dimensionless optical-RF overlap factor $\Gamma$
/// from a 2D `dfs::electrostatic` solution and an `ems::modes` eigenmode (`FR-E2-5`).
pub fn compute_eo_vpi(
    mesh: &Mesh,
    dc_result: &SolveResult,
    opt_result: &SolveResult,
    domain_eo: &BTreeMap<i32, EoVpiDomainMaterial>,
    opts: &EoVpiOptions,
) -> Result<EoVpiReport, String> {
    let mixed = discretise_mixed(mesh).map_err(|e| e.to_string())?;
    let dc_sol = dc_result.solutions.get(opts.dc_solution).ok_or_else(|| {
        format!(
            "DC electrostatic solution {} out of bounds ({} solution(s))",
            opts.dc_solution,
            dc_result.solutions.len()
        )
    })?;
    let opt_sol = opt_result.solutions.get(opts.mode_solution).ok_or_else(|| {
        format!("optical mode solution {} out of bounds ({} mode(s))", opts.mode_solution, opt_result.solutions.len())
    })?;
    if let Some(g) = opts.gap_m {
        if g <= 0.0 || !g.is_finite() {
            return Err(format!("eo_vpi gap_m must be positive and finite (got {g})"));
        }
    }
    if let Some(l) = opts.length_m {
        if l <= 0.0 || !l.is_finite() {
            return Err(format!("eo_vpi length_m must be positive and finite (got {l})"));
        }
    }
    let freq_hz = opts
        .freq_hz
        .filter(|f| f.is_finite() && *f > 0.0)
        .or_else(|| read_mode_freq_hz(opt_result))
        .ok_or("eo_vpi could not determine optical frequency (pass params.freq_hz or solve with `freq (Hz)`)")?;
    let wavelength_m = C0 / freq_hz;
    let neff = solution_neff_c(opt_result, opts.mode_solution)?;
    let v_bias_v = opts.voltage_v.filter(|v| v.is_finite() && v.abs() > 1e-15).unwrap_or_else(|| infer_v_bias(dc_sol));

    let dc_reader = build_dc_field_reader(&mixed, dc_sol, dc_result.order)?;
    let opt_ef = find_complex_e_cell_fields(opt_sol)?;
    let opt_hf = find_complex_h_cell_fields(opt_sol);
    let space_opt = cell_field_lagrange_space(opt_ef.x.sample_order.unwrap_or(opt_result.order), opt_ef.x.nloc);
    let space_h =
        opt_hf.as_ref().map(|h| cell_field_lagrange_space(h.x.sample_order.unwrap_or(opt_result.order), h.x.nloc));
    if opt_ef.x.re.len() < mixed.n_cells() * opt_ef.x.nloc {
        return Err("optical cell_fields length does not match 2D mesh cell count".into());
    }

    let mut nv_opt = Vec::new();
    let mut nv_h = Vec::new();
    let mut nv_dc = Vec::new();
    let mut dxi_dc = Vec::new();
    let mut jac_n = Vec::new();
    let mut jac_dn = Vec::new();

    let mut num_delta_eps = 0.0_f64;
    let mut eo_dom_energy = 0.0_f64;
    let mut tot_e_eps_e = 0.0_f64;
    let mut poynting_y = 0.0_f64;
    let mut peak_rel_d_eps = 0.0_f64;

    for ci in 0..mixed.n_cells() {
        let dom = mixed.cell_labels[ci];
        let dm = domain_eo.get(&dom);
        let er = dm.map_or([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]], |m| m.eps_r);
        let r_tb = dm.and_then(|m| m.r_global_tb.as_ref());
        let eps_avg = ((er[0][0] + er[1][1] + er[2][2]) / 3.0).abs().max(1.0);

        let iso = IsoparametricCell::from_mesh(&mixed, ci);
        let rule = quad_rule_mixed(iso.cell_type, 6);
        let le = lagrange_nloc(iso.cell_type, space_opt);
        let base_e = ci * opt_ef.x.nloc;

        for (xi, &w_ref) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_into(xi, &mut jac_n, &mut jac_dn);
            let wq = w_ref * jac.det.abs();
            lagrange_shape_into(iso.cell_type, space_opt, xi, &mut nv_opt, &mut dxi_dc);
            let e_opt = eval_cvec3_at_quad(&opt_ef, base_e, &nv_opt[..le]);

            let mut e_eps_e = 0.0_f64;
            for a in 0..3 {
                for b in 0..3 {
                    e_eps_e += er[a][b] * (e_opt[a].conj() * e_opt[b]).re;
                }
            }
            tot_e_eps_e += e_eps_e * wq;

            if let (Some(hf), Some(sh)) = (&opt_hf, space_h) {
                let lh = lagrange_nloc(iso.cell_type, sh);
                lagrange_shape_into(iso.cell_type, sh, xi, &mut nv_h, &mut dxi_dc);
                let h = eval_cvec3_at_quad(hf, ci * hf.x.nloc, &nv_h[..lh]);
                poynting_y += 0.5 * (e_opt[2].conj() * h[0] - e_opt[0].conj() * h[2]).re * wq;
            }

            let Some(r_glob) = r_tb else { continue };
            eo_dom_energy += e_eps_e * wq;

            let e_dc = match &dc_reader {
                DcFieldReader::CellVec { ex, ez, ey, space } => {
                    let ldc = lagrange_nloc(iso.cell_type, *space);
                    lagrange_shape_into(iso.cell_type, *space, xi, &mut nv_dc, &mut dxi_dc);
                    let base = ci * ex.nloc;
                    let (mut dx, mut dy, mut dz) = (0.0_f64, 0.0_f64, 0.0_f64);
                    for a in 0..ldc {
                        let na = nv_dc[a];
                        dx += na * ex.re[base + a];
                        dz += na * ez.re[base + a];
                        if let Some(eyf) = ey {
                            dy += na * eyf.re[base + a];
                        }
                    }
                    [dx, dy, dz]
                }
                DcFieldReader::CellPotential { v, space } => {
                    let ldc = lagrange_nloc(iso.cell_type, *space);
                    lagrange_shape_into(iso.cell_type, *space, xi, &mut nv_dc, &mut dxi_dc);
                    let base = ci * v.nloc;
                    let (mut gx, mut gz) = (0.0_f64, 0.0_f64);
                    for a in 0..ldc {
                        let va = v.re[base + a];
                        let g3 = jac.map_grad(dxi_dc[a]);
                        gx += va * g3[0];
                        gz += va * g3[1];
                    }
                    [-gx, 0.0, -gz]
                }
                DcFieldReader::NodalVec { ex, ez, ey } => {
                    let ldc = lagrange_nloc(iso.cell_type, LagrangeSpace::Order1);
                    lagrange_shape_into(iso.cell_type, LagrangeSpace::Order1, xi, &mut nv_dc, &mut dxi_dc);
                    let cvs = mixed.cell(ci);
                    let (mut dx, mut dy, mut dz) = (0.0_f64, 0.0_f64, 0.0_f64);
                    for a in 0..ldc.min(cvs.len()) {
                        let vi = cvs[a] as usize;
                        let na = nv_dc[a];
                        dx += na * ex[vi];
                        dz += na * ez[vi];
                        if let Some(eyv) = ey {
                            dy += na * eyv[vi];
                        }
                    }
                    [dx, dy, dz]
                }
                DcFieldReader::NodalPotential { v } => {
                    let ldc = lagrange_nloc(iso.cell_type, LagrangeSpace::Order1);
                    lagrange_shape_into(iso.cell_type, LagrangeSpace::Order1, xi, &mut nv_dc, &mut dxi_dc);
                    let cvs = mixed.cell(ci);
                    let (mut gx, mut gz) = (0.0_f64, 0.0_f64);
                    for a in 0..ldc.min(cvs.len()) {
                        let va = v[cvs[a] as usize];
                        let g3 = jac.map_grad(dxi_dc[a]);
                        gx += va * g3[0];
                        gz += va * g3[1];
                    }
                    [-gx, 0.0, -gz]
                }
            };

            let d_eps = femcore::material::coupled::delta_eps_eo_pe(&er, Some(r_glob), None, Some(&e_dc), None);
            let mut d_eps_spec = 0.0_f64;
            for a in 0..3 {
                for b in 0..3 {
                    num_delta_eps += d_eps[a][b] * (e_opt[a].conj() * e_opt[b]).re * wq;
                    d_eps_spec = d_eps_spec.max(d_eps[a][b].abs() / eps_avg);
                }
            }
            peak_rel_d_eps = peak_rel_d_eps.max(d_eps_spec);
        }
    }

    // Variational fixed-omega perturbation: delta_neff = c0 * eps0 * (int E* . d_eps . E dA) / (4 * P_y)
    let delta_neff = if opt_hf.is_some() && poynting_y.abs() > 1e-300 {
        (C0 * EPS0 * num_delta_eps) / (4.0 * poynting_y.abs())
    } else if tot_e_eps_e > 1e-300 {
        let ng_eff = read_group_index(opt_result, opts.mode_solution).unwrap_or(neff.re.abs().max(1.0));
        0.5 * ng_eff * (num_delta_eps / tot_e_eps_e)
    } else {
        0.0
    };

    let dn_eff_d_v_per_v = delta_neff / v_bias_v;
    let abs_slope = dn_eff_d_v_per_v.abs();
    let v_pi_l_single_v_m = if abs_slope > 1e-30 { wavelength_m / (2.0 * abs_slope) } else { f64::INFINITY };
    let v_pi_l_push_pull_v_m = 0.5 * v_pi_l_single_v_m;
    let confinement_eo_domains = if tot_e_eps_e > 0.0 { (eo_dom_energy / tot_e_eps_e).clamp(0.0, 1.0) } else { 0.0 };
    let eo_overlap_gamma = if tot_e_eps_e > 0.0 && peak_rel_d_eps > 1e-30 {
        (num_delta_eps.abs() / (peak_rel_d_eps * tot_e_eps_e)).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let eo_gap_overlap_gamma = opts.gap_m.map(|gap| {
        let r_max = domain_eo
            .values()
            .filter_map(|m| m.r_global_tb.as_ref())
            .flat_map(|r| r.iter().flatten())
            .fold(0.0_f64, |a, &v| a.max(v.abs()));
        let n_dom_max = domain_eo
            .values()
            .filter(|m| m.r_global_tb.is_some())
            .flat_map(|m| [m.eps_r[0][0], m.eps_r[1][1], m.eps_r[2][2]])
            .fold(1.0_f64, |a, v| a.max(v.abs()))
            .sqrt();
        if r_max > 0.0 && n_dom_max > 0.0 {
            ((2.0 * abs_slope * gap) / (n_dom_max.powi(3) * r_max)).clamp(0.0, 2.0)
        } else {
            0.0
        }
    });

    Ok(EoVpiReport {
        freq_hz,
        wavelength_m,
        mode: opts.mode_solution + 1,
        mode_class: read_mode_class(opt_result, opts.mode_solution),
        neff_re: neff.re,
        neff_im: neff.im,
        v_bias_v,
        delta_neff,
        dn_eff_d_v_per_v,
        v_pi_l_single_v_m,
        v_pi_l_single_v_cm: v_pi_l_single_v_m * 100.0,
        v_pi_l_push_pull_v_m,
        v_pi_l_push_pull_v_cm: v_pi_l_push_pull_v_m * 100.0,
        v_pi_single_v: opts.length_m.map(|l| v_pi_l_single_v_m / l),
        v_pi_push_pull_v: opts.length_m.map(|l| v_pi_l_push_pull_v_m / l),
        eo_overlap_gamma,
        confinement_eo_domains,
        eo_gap_overlap_gamma,
        mode_index_convention: "1_based (pass mode_solution for 0-based)",
        eo_overlap_gamma_definition:
            "peak_normalized_int_d_eps_e2_over_max_d_eps_int_eps_e2 (pass gap_m for textbook eo_gap_overlap_gamma)",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compensated_linear_residual_beats_naive_matvec_on_high_contrast_csr() {
        // Row 0 checks error-free product accumulation across terms whose exact products exceed
        // 53 bits: (2^27 + 1)*(2^27 + 3) - (2^27 + 2)*(2^27 + 2) = -1, while naive f64 rounds
        // both products to 2^54 + 4*2^27 + 4 and cancels to 0.
        // Row 1 checks order-independent absorption on a high-contrast row (1e7 * 2^27 ~ 1.34e15
        // with ulp = 0.25) where naive f64 loses an O(1e-2) interior term entirely.
        let k = 134_217_728.0_f64;
        let triplets = vec![
            (0, 0, c(k + 1.0, 0.0)),
            (0, 1, c(-(k + 2.0), 0.0)),
            (0, 2, c(0.0, 3.0)),
            (1, 2, c(1.0e7, -1.0e7)),
            (1, 3, c(0.04, -0.05)),
            (1, 4, c(1.0e7, -1.0e7)),
        ];
        let a_lin = CCsr::from_triplets(2, 5, &triplets).unwrap();
        let y = vec![c(k + 3.0, k + 1.0), c(k + 2.0, k + 3.0), c(k, 0.0), c(1.0, 0.0), c(-k, 0.0)];
        let rhs = vec![c(-1.0, -5.0), c(0.03, -0.07)];
        let exact_res = [c(0.0, 0.0), c(0.01, 0.02)];

        let mut res_comp = vec![0.0; 4];
        eval_linear_residual_compensated(&a_lin, &y, &rhs, &mut res_comp);

        let ay_naive = a_lin.matvec(&y);
        let err_comp =
            (0..2).map(|r| (c(res_comp[2 * r], res_comp[2 * r + 1]) - exact_res[r]).norm_sqr()).sum::<f64>().sqrt();
        let err_naive = (0..2).map(|r| ((ay_naive[r] - rhs[r]) - exact_res[r]).norm_sqr()).sum::<f64>().sqrt();
        let rhs_norm = rhs.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();

        assert!(
            err_comp < 1e-13 * rhs_norm,
            "compensated residual error {err_comp:e} exceeded tolerance for rhs_norm {rhs_norm:e}"
        );
        assert!(
            err_comp * 1e12 < err_naive,
            "expected compensated residual ({err_comp:e}) to dramatically beat naive matvec ({err_naive:e})"
        );
    }
}
