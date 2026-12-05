//! **NLEIGS** (Güttel, Van Beeumen, Meerbergen & Michiels 2014): a rational Krylov method for the nonlinear
//! eigenproblem `T(λ) x = 0`, `T(λ) = Σ_t f_t(λ) A_t`, in a region `Σ` of the complex plane (port item N2, the
//! robust method after [`crate::linalg::nep`]'s Beyn contour integral and residual inverse iteration).
//!
//! # Idea
//! 1. **Rational interpolation.** Each scalar function `f_t` is interpolated on `Σ` by a rational function in a
//!    *Newton basis* with nodes `σ_k` in `Σ` and poles `ξ_k` near the singularities of the `f_t` (branch points,
//!    poles): `b_0 = 1`, `b_{k+1}(z) = b_k(z)(z − σ_k) / (β_{k+1}(1 − z/ξ_{k+1}))`, `f_t ≈ Σ_{k=0}^{d} c_{t,k} b_k`. Nodes
//!    and poles are chosen by the **Leja–Bagby** greedy rule on discretisations of `Σ` and of the singularity set
//!    `Ξ` (so the interpolant converges geometrically on `Σ` even for `√z`-type functions), the last pole is
//!    `∞`. `T` becomes `T̃(λ) = Σ_k b_k(λ) D_k`, `D_k = Σ_t c_{t,k} A_t`.
//! 2. **Linearisation & TOAR compression.** `T̃(λ)x = 0` is equivalent to the linear pencil `(λ𝐀 − 𝐁) y = 0` of size
//!    `d·n` with `y = [b_0 x; …; b_{d−1} x]`. Instead of storing full `ncv · d · n` vectors, the Krylov basis is
//!    represented in **Two-level Orthogonal Arnoldi (TOAR)** compact form `V_k = (I_d ⊗ Q_r) U_k` where `Q_r ∈ ℂ^{n×r}`
//!    holds a single shared orthonormal spatial basis (`O((ncv + d) · n)` memory) and `U_k ∈ ℂ^{(d·r)×k}` stores the
//!    block expansion coefficients, compressed via SVD on every thick restart.
//! 3. **Curl-curl nullspace deflation.** Electromagnetic cavity/resonator problems exhibit a large zero-frequency
//!    gradient nullspace `E = ∇φ`. [`NullspaceDeflation`] projects iterates out of `range(G)` for homogeneous/constant
//!    permittivity, while [`curl_curl_saddle_point_nep`] augments dispersive Maxwell problems with exact Gauss's-law
//!    multipliers `Gᴴ M(λ) x = 0` so `λ = 0` gradient modes are completely removed from the spectrum.
//!
//! # Usage notes
//! * `region` is the ellipse `Σ`; give the singularities of the `f_t` that lie *outside* `Σ` in `singularities`
//!   (discretise a branch cut, e.g. with [`ray_samples`]); leave it empty for entire functions (then the rational
//!   interpolant degenerates to a Newton polynomial interpolant).
//! * The shift is the centre of `Σ` unless given. Eigenvalues converge fastest near the shift.
//! * The reported `interpolation_error` is the maximum relative deviation of the interpolants from the `f_t` on a
//!   set of test points of `Σ`; the achievable eigenvalue accuracy is of that order (polishing removes it).

use crate::linalg::basis::Basis;
use crate::linalg::contour::Ellipse;
use crate::linalg::csr::Csr;
use crate::linalg::dense::{reorder, schur, triangular_eigenvector, Dense};
use crate::linalg::direct::{Definiteness, ShiftedFactorization, ShiftedSolver};
use crate::linalg::eps::Which;
use crate::linalg::faer_glue::{generalized_eig_c64, thin_svd_uv_c64};
use crate::linalg::linop::LinearOperator;
use crate::linalg::nep::{
    residual_inverse_iteration, NepError, NepTerm, NonlinearEigenProblem, RiiOptions,
};
use crate::linalg::rng::random_vector;
use crate::linalg::scalar::{Scalar, C64};
use crate::linalg::vecops::{axpy, norm2, norm2_sq, scale_real};

/// Points `from + direction·r_k` with `r_k` growing geometrically from `r_min` to `r_max` (and `from` itself):
/// a discretisation of a branch cut `from + direction·[0, ∞)`. `direction` need not be normalised.
pub fn ray_samples(from: C64, direction: C64, r_min: f64, r_max: f64, count: usize) -> Vec<C64> {
    let dir = direction / direction.norm();
    let mut v = vec![from];
    for k in 0..count {
        let t = if count > 1 {
            k as f64 / (count - 1) as f64
        } else {
            0.0
        };
        v.push(from + dir.scale(r_min * (r_max / r_min).powf(t)));
    }
    v
}

/// Optional nullspace deflation for curl-curl Maxwell linearisations whose kernel is spanned by
/// the discrete gradient matrix `G ∈ ℂ^{n × n_g}`.
#[derive(Debug, Clone)]
pub enum NullspaceDeflation {
    /// Projects every spatial Krylov vector `z_0` onto the `M_ref`-orthogonal complement of `range(G)`:
    /// `z_0 ← z_0 − G (Gᴴ M_ref G)⁻¹ Gᴴ M_ref z_0`.
    Projector {
        g: Csr<C64>,
        g_h: Csr<C64>,
        m_ref: Csr<C64>,
    },
}

impl NullspaceDeflation {
    /// Constructs [`NullspaceDeflation::Projector`] from `(G, M_ref)`, computing `Gᴴ` automatically.
    pub fn projector(g: Csr<C64>, m_ref: Csr<C64>) -> Result<Self, NepError> {
        if g.nrows() != m_ref.nrows() || m_ref.nrows() != m_ref.ncols() {
            return Err(NepError::InvalidArgument(
                "nullspace projector dimensions do not match",
            ));
        }
        let g_h = csr_conj_transpose(&g);
        Ok(Self::Projector { g, g_h, m_ref })
    }
}

/// Mass-block term of [`curl_curl_saddle_point_nep`]: contributes `f_mass(λ) M_t` to the `(0, 0)`
/// Maxwell block and `f_div(λ) · scale_k0_sq · Gᴴ M_t` to the `(1, 0)` Gauss's-law constraint block.
pub struct SaddleMassTerm {
    pub matrix: Csr<C64>,
    pub f_mass: Box<dyn Fn(C64) -> C64>,
    pub f_div: Box<dyn Fn(C64) -> C64>,
}

/// Builds a split-term Kikuchi / SPD-augmented saddle-point nonlinear eigenproblem of dimension
/// `n + n_g`:
/// ```text
///   [  Σ_k f_k(λ) K_k  +  Σ_m f_mass,m(λ) M_m      α · M_spd G  ] [ x ]   [ 0 ]
///   [            α · Σ_m f_div,m(λ) Gᴴ M_m                  0     ] [ p ] = [ 0 ]
/// ```
/// where `α = scale_k0_sq`. Because `Gᴴ K_k = 0` and `Gᴴ M_spd G` is strictly positive definite,
/// every finite eigenpair away from zeros of `Gᴴ M(λ) G` satisfies `p = 0` and `Gᴴ M(λ) x = 0`,
/// completely eliminating the zero-frequency curl-curl nullspace even across inhomogeneous
/// Drude/Lorentz media (`Re(ε) < 0`) and rational PMLs.
pub fn curl_curl_saddle_point_nep(
    k_terms: Vec<NepTerm>,
    m_terms: Vec<SaddleMassTerm>,
    g: &Csr<C64>,
    g_h: &Csr<C64>,
    m_spd: &Csr<C64>,
    scale_k0_sq: f64,
) -> Result<NonlinearEigenProblem, NepError> {
    let n = m_spd.nrows();
    if m_spd.ncols() != n || g.nrows() != n || g_h.ncols() != n || g_h.nrows() != g.ncols() {
        return Err(NepError::InvalidArgument(
            "saddle-point NEP dimensions do not match",
        ));
    }
    let ng = g.ncols();
    for t in &k_terms {
        if t.matrix.nrows() != n || t.matrix.ncols() != n {
            return Err(NepError::InvalidArgument(
                "saddle-point K term dimension mismatch",
            ));
        }
    }
    for t in &m_terms {
        if t.matrix.nrows() != n || t.matrix.ncols() != n {
            return Err(NepError::InvalidArgument(
                "saddle-point M term dimension mismatch",
            ));
        }
    }
    if ng == 0 {
        let mut terms = Vec::with_capacity(k_terms.len() + m_terms.len());
        terms.extend(k_terms);
        for m in m_terms {
            terms.push(NepTerm {
                matrix: m.matrix,
                f: m.f_mass,
            });
        }
        return NonlinearEigenProblem::new(terms);
    }

    let ntot = n + ng;
    let alpha = C64::new(scale_k0_sq, 0.0);
    let mut terms = Vec::with_capacity(k_terms.len() + 2 * m_terms.len() + 1);
    for kt in k_terms {
        terms.push(NepTerm {
            matrix: csr_embed(&kt.matrix, ntot, ntot, 0, 0, C64::ONE),
            f: kt.f,
        });
    }
    let m_spd_g = csr_mul_c64(m_spd, g);
    terms.push(NepTerm {
        matrix: csr_embed(&m_spd_g, ntot, ntot, 0, n, alpha),
        f: Box::new(|_| C64::ONE),
    });
    for mt in m_terms {
        let gh_m = csr_mul_c64(g_h, &mt.matrix);
        terms.push(NepTerm {
            matrix: csr_embed(&mt.matrix, ntot, ntot, 0, 0, C64::ONE),
            f: mt.f_mass,
        });
        terms.push(NepTerm {
            matrix: csr_embed(&gh_m, ntot, ntot, n, 0, alpha),
            f: mt.f_div,
        });
    }
    NonlinearEigenProblem::new(terms)
}

#[derive(Debug, Clone)]
pub struct NleigsOptions {
    /// The region in which eigenvalues are wanted.
    pub region: Ellipse,
    /// Discretisation of the singularity set of the `f_t` (outside `region`); empty = entire functions.
    pub singularities: Vec<C64>,
    /// Number of eigenpairs requested from the Krylov solver (those closest to the shift); the result lists the
    /// converged ones that lie in the region.
    pub nev: usize,
    /// Shift of the spectral transformation (default: the centre of the region).
    pub shift: Option<C64>,
    /// Target accuracy of the rational interpolation; the degree is increased until it is met.
    pub interpolation_tol: f64,
    /// Largest interpolation degree `d` tried.
    pub max_degree: usize,
    /// Krylov–Schur tolerance (on the linearised problem).
    pub tol: f64,
    pub ncv: Option<usize>,
    pub max_restarts: usize,
    /// Boundary points of `region` used to discretise `Σ` for the Leja–Bagby choice (default 400).
    pub boundary_samples: usize,
    /// Polish accepted eigenpairs by residual inverse iteration on the nonlinear problem (one factorisation each).
    pub polish: bool,
    pub seed: u64,
    /// Optional curl-curl gradient nullspace deflation projector applied inside TOAR steps.
    pub nullspace_deflation: Option<NullspaceDeflation>,
    /// Optional lower magnitude filter skipping spurious zero-frequency modes with `|λ| < min`.
    pub min_abs_lambda: Option<f64>,
}

impl NleigsOptions {
    pub fn new(region: Ellipse, nev: usize) -> Self {
        Self {
            region,
            singularities: Vec::new(),
            nev,
            shift: None,
            interpolation_tol: 1e-11,
            max_degree: 80,
            tol: 1e-10,
            ncv: None,
            max_restarts: 300,
            boundary_samples: 400,
            polish: true,
            seed: 0x4E4C,
            nullspace_deflation: None,
            min_abs_lambda: None,
        }
    }
}

#[derive(Debug, Clone)]
pub struct NleigsResult {
    /// Eigenvalues inside the region, ordered by distance to the shift.
    pub values: Vec<C64>,
    /// Unit-norm eigenvectors of the nonlinear problem.
    pub vectors: Vec<Vec<C64>>,
    /// `‖T(λ)x‖ / Σ_t |f_t(λ)|‖A_t x‖` (after polishing, if enabled).
    pub residuals: Vec<f64>,
    /// Degree `d` of the rational interpolant.
    pub degree: usize,
    pub interpolation_error: f64,
    /// Converged Krylov pairs, including those outside the region.
    pub converged_total: usize,
    pub matvecs: usize,
    pub restarts: usize,
    /// Peak column count `r` of the compact spatial TOAR basis `Q ∈ ℂ^{n×r}` (`O((ncv + d)·n)`).
    pub basis_rank: usize,
    /// True when the compact TOAR Krylov–Schur recurrence was used (false on tiny dense fallback).
    pub toar_compressed: bool,
}

/// The rational Newton interpolants of the scalar functions of a [`NonlinearEigenProblem`].
#[derive(Debug, Clone)]
pub struct RationalInterpolant {
    /// All nodes, poles and arguments are measured from this point (the centre of the region), so that a singularity
    /// at the origin of the original variable is representable (the basis divides by `1 − z/ξ`).
    pub center: C64,
    /// Nodes `σ_0 … σ_d` (relative to `center`).
    pub sigma: Vec<C64>,
    /// `1/ξ_k` for `k = 1..=d` (index 0 unused, relative to `center`); zero for a pole at infinity.
    pub inv_xi: Vec<C64>,
    /// Scalings `β_k` for `k = 1..=d` (index 0 unused).
    pub beta: Vec<f64>,
    /// `coef[t][k]`: the `k`-th rational divided difference of `f_t`.
    pub coef: Vec<Vec<C64>>,
}

impl RationalInterpolant {
    pub fn degree(&self) -> usize {
        self.sigma.len() - 1
    }

    /// `b_0(z), …, b_d(z)`.
    pub fn basis(&self, z: C64) -> Vec<C64> {
        let z = z - self.center;
        let d = self.degree();
        let mut b = Vec::with_capacity(d + 1);
        b.push(C64::ONE);
        for k in 0..d {
            let den = (C64::ONE - z * self.inv_xi[k + 1]).scale(self.beta[k + 1]);
            let prev = b[k];
            b.push(prev * (z - self.sigma[k]) / den);
        }
        b
    }

    /// The interpolant of term `t` at `z`.
    pub fn eval(&self, t: usize, z: C64) -> C64 {
        self.basis(z)
            .iter()
            .zip(&self.coef[t])
            .fold(C64::ZERO, |s, (b, c)| s + *b * *c)
    }
}

/// Leja–Bagby nodes/poles and divided differences for degree `d`.
fn leja_bagby(
    center: C64,
    sigma_hat: &[C64],
    xi_hat: &[C64],
    d: usize,
    funcs: &[&dyn Fn(C64) -> C64],
) -> Option<RationalInterpolant> {
    let sigma_hat: Vec<C64> = sigma_hat.iter().map(|z| *z - center).collect();
    let xi_hat: Vec<C64> = xi_hat.iter().map(|z| *z - center).collect();
    let mut b_s = vec![C64::ONE; sigma_hat.len()];
    let mut b_x = vec![C64::ONE; xi_hat.len()];
    let argmax = |v: &[C64]| {
        v.iter()
            .enumerate()
            .fold(
                (0, -1.0f64),
                |m, (i, x)| if x.norm() > m.1 { (i, x.norm()) } else { m },
            )
            .0
    };
    let mut sigma = vec![sigma_hat[0]];
    let mut inv_xi = vec![C64::ZERO];
    let mut beta = vec![1.0];
    for j in 0..d {
        let inv = if j + 1 == d || xi_hat.is_empty() {
            C64::ZERO
        } else {
            let k = b_x
                .iter()
                .enumerate()
                .fold((0, f64::INFINITY), |m, (i, x)| {
                    if x.norm() < m.1 {
                        (i, x.norm())
                    } else {
                        m
                    }
                })
                .0;
            C64::ONE / xi_hat[k]
        };
        let ratio = |z: C64| (z - sigma[j]) / (C64::ONE - z * inv);
        let r_s: Vec<C64> = sigma_hat
            .iter()
            .zip(&b_s)
            .map(|(z, b)| *b * ratio(*z))
            .collect();
        let bt = r_s.iter().map(|x| x.norm()).fold(0.0, f64::max);
        if !(bt.is_finite() && bt > 0.0) {
            return None;
        }
        b_s = r_s.into_iter().map(|x| x.scale(1.0 / bt)).collect();
        for (z, b) in xi_hat.iter().zip(b_x.iter_mut()) {
            let den = C64::ONE - *z * inv;
            *b = if den.norm() < 1e-300 {
                C64::new(f64::INFINITY, 0.0)
            } else {
                (*b * (*z - sigma[j]) / den).scale(1.0 / bt)
            };
        }
        inv_xi.push(inv);
        beta.push(bt);
        sigma.push(sigma_hat[argmax(&b_s)]);
    }
    let mut it = RationalInterpolant {
        center,
        sigma,
        inv_xi,
        beta,
        coef: Vec::new(),
    };
    // lower-triangular system  f(σ_i) = Σ_{k ≤ i} c_k b_k(σ_i)
    let basis_at_nodes: Vec<Vec<C64>> = it.sigma.iter().map(|s| it.basis(*s + it.center)).collect();
    for f in funcs {
        let mut c = vec![C64::ZERO; d + 1];
        for i in 0..=d {
            let mut r = f(it.sigma[i] + it.center);
            for k in 0..i {
                r -= c[k] * basis_at_nodes[i][k];
            }
            let diag = basis_at_nodes[i][i];
            if diag.norm() == 0.0 {
                return None;
            }
            c[i] = r / diag;
        }
        if !c.iter().all(|x| x.is_finite()) {
            return None;
        }
        it.coef.push(c);
    }
    Some(it)
}

/// Builds the interpolant, raising the degree until the test error is below `tol`; returns it with that error.
pub fn build_interpolant(
    p: &NonlinearEigenProblem,
    region: &Ellipse,
    singularities: &[C64],
    tol: f64,
    max_degree: usize,
    boundary_samples: usize,
) -> Result<(RationalInterpolant, f64), NepError> {
    let m = boundary_samples.max(32);
    let sigma_hat: Vec<C64> = (0..m)
        .map(|j| {
            let th = 2.0 * std::f64::consts::PI * j as f64 / m as f64;
            region.center + C64::new(region.a * th.cos(), region.b * th.sin())
        })
        .collect();
    // test points: boundary points between the nodes of the discretisation, and interior points
    let mut tests: Vec<C64> = (0..m)
        .map(|j| {
            let th = 2.0 * std::f64::consts::PI * (j as f64 + 0.5) / m as f64;
            region.center + C64::new(region.a * th.cos(), region.b * th.sin())
        })
        .collect();
    for (r, k) in [(0.0, 1usize), (0.5, 16), (0.85, 24)] {
        for q in 0..k {
            let th = 2.0 * std::f64::consts::PI * (q as f64 + 0.3) / k as f64;
            tests.push(region.center + C64::new(r * region.a * th.cos(), r * region.b * th.sin()));
        }
    }
    let funcs: Vec<&dyn Fn(C64) -> C64> = p
        .terms
        .iter()
        .map(|t| &*t.f as &dyn Fn(C64) -> C64)
        .collect();
    let scale: Vec<f64> = funcs
        .iter()
        .map(|f| {
            tests
                .iter()
                .map(|z| f(*z).norm())
                .fold(0.0, f64::max)
                .max(1e-300)
        })
        .collect();
    let mut degrees: Vec<usize> = [4usize, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128]
        .into_iter()
        .filter(|&d| d < max_degree)
        .collect();
    degrees.push(max_degree.max(3));
    let mut best: Option<(RationalInterpolant, f64)> = None;
    for d in degrees {
        let Some(it) = leja_bagby(region.center, &sigma_hat, singularities, d, &funcs) else {
            continue;
        };
        let err = funcs
            .iter()
            .enumerate()
            .map(|(t, f)| {
                tests
                    .iter()
                    .map(|z| (it.eval(t, *z) - f(*z)).norm())
                    .fold(0.0, f64::max)
                    / scale[t]
            })
            .fold(0.0, f64::max);
        let better = best.as_ref().is_none_or(|b| err < b.1);
        if better {
            best = Some((it, err));
        }
        if err <= tol {
            break;
        }
    }
    best.ok_or(NepError::InvalidArgument(
        "rational interpolation failed (degenerate nodes)",
    ))
}

/// The operator `(𝐁 − s𝐀)⁻¹ 𝐀` of the NLEIGS linearisation, applied through one factorisation of `T̃(s)`.
pub struct NleigsOperator<'a> {
    p: &'a NonlinearEigenProblem,
    it: RationalInterpolant,
    /// The shift relative to the interpolant's centre.
    s: C64,
    n: usize,
    d: usize,
    /// `b_j(s)`.
    bs: Vec<C64>,
    fac: ShiftedFactorization<C64>,
}

impl<'a> NleigsOperator<'a> {
    pub fn new(
        p: &'a NonlinearEigenProblem,
        it: RationalInterpolant,
        s: C64,
    ) -> Result<Self, NepError> {
        let d = it.degree();
        if d < 2 {
            return Err(NepError::InvalidArgument(
                "interpolation degree must be at least 2",
            ));
        }
        let bs = it.basis(s);
        // T̃(s) = Σ_t (Σ_k b_k(s) c_{t,k}) A_t
        let mut acc: Option<Csr<C64>> = None;
        for (t, term) in p.terms.iter().enumerate() {
            let ft = bs
                .iter()
                .zip(&it.coef[t])
                .fold(C64::ZERO, |a, (b, c)| a + *b * *c);
            acc = Some(match acc {
                None => Csr::axpby(C64::ZERO, &term.matrix, ft, &term.matrix),
                Some(a) => Csr::axpby(C64::ONE, &a, ft, &term.matrix),
            });
        }
        let ts = acc.expect("at least one term");
        let mut fac = ShiftedFactorization::new(&ts, None, Definiteness::General)?;
        fac.set_shift(C64::ZERO)?;
        let s = s - it.center;
        Ok(Self {
            p,
            it,
            s,
            n: p.dim(),
            d,
            bs,
            fac,
        })
    }

    pub fn interpolant(&self) -> &RationalInterpolant {
        &self.it
    }

    /// The dense pencil `(𝐀, 𝐁)` of size `d·n` — for tests and small problems only.
    pub fn dense_pencil(&self) -> (Dense<C64>, Dense<C64>) {
        let (n, d) = (self.n, self.d);
        let it = &self.it;
        let dk = |k: usize| -> Dense<C64> {
            let mut m = Dense::<C64>::zeros(n, n);
            for (t, term) in self.p.terms.iter().enumerate() {
                let dense = term.matrix.to_dense();
                for i in 0..n {
                    for j in 0..n {
                        m[(i, j)] += it.coef[t][k] * dense[i * n + j];
                    }
                }
            }
            m
        };
        let mut a = Dense::<C64>::zeros(d * n, d * n);
        let mut b = Dense::<C64>::zeros(d * n, d * n);
        let put = |m: &mut Dense<C64>, bi: usize, bj: usize, blk: &Dense<C64>, f: C64| {
            for i in 0..n {
                for j in 0..n {
                    m[(bi * n + i, bj * n + j)] += f * blk[(i, j)];
                }
            }
        };
        let eye = Dense::<C64>::identity(n);
        let dd = dk(d);
        put(&mut a, 0, d - 1, &dd, C64::new(1.0 / it.beta[d], 0.0));
        for j in 0..d - 1 {
            put(&mut b, 0, j, &dk(j), -C64::ONE);
        }
        put(&mut b, 0, d - 1, &dk(d - 1), -C64::ONE);
        put(
            &mut b,
            0,
            d - 1,
            &dd,
            it.sigma[d - 1].scale(1.0 / it.beta[d]),
        );
        for j in 0..d - 1 {
            put(&mut a, j + 1, j, &eye, C64::ONE);
            put(
                &mut a,
                j + 1,
                j + 1,
                &eye,
                it.inv_xi[j + 1].scale(it.beta[j + 1]),
            );
            put(&mut b, j + 1, j, &eye, it.sigma[j]);
            put(&mut b, j + 1, j + 1, &eye, C64::new(it.beta[j + 1], 0.0));
        }
        (a, b)
    }
}

impl NleigsOperator<'_> {
    fn try_apply_single(&self, v: &[C64], y: &mut [C64]) -> Result<(), String> {
        let (n, d, s) = (self.n, self.d, self.s);
        let it = &self.it;
        let nt = self.p.terms.len();
        fn blk_of(x: &[C64], j: usize, n: usize) -> &[C64] {
            &x[j * n..(j + 1) * n]
        }
        // w = 𝐀 v
        let mut w = vec![C64::ZERO; d * n];
        {
            // w_0 = (1/β_d) Σ_t c_{t,d} A_t v_{d−1}
            let mut tmp = vec![C64::ZERO; n];
            for t in 0..nt {
                self.p.terms[t].matrix.spmv(blk_of(v, d - 1, n), &mut tmp);
                axpy(it.coef[t][d].scale(1.0 / it.beta[d]), &tmp, &mut w[..n]);
            }
        }
        for j in 0..d - 1 {
            let f = it.inv_xi[j + 1].scale(it.beta[j + 1]);
            let wj1 = &mut w[(j + 1) * n..(j + 2) * n];
            wj1.copy_from_slice(blk_of(v, j, n));
            axpy(f, blk_of(v, j + 1, n), wj1);
        }
        // c_0 = 0,  c_{j+1} = (w_{j+1} − (σ_j − s) c_j) / (β_{j+1}(1 − s/ξ_{j+1}))
        let mut c = vec![C64::ZERO; d * n];
        for j in 0..d - 1 {
            let den = (C64::ONE - s * it.inv_xi[j + 1]).scale(it.beta[j + 1]);
            let (prev, next) = c.split_at_mut((j + 1) * n);
            let cj = &prev[j * n..];
            let cn = &mut next[..n];
            let g = (it.sigma[j] - s) / den;
            for i in 0..n {
                cn[i] = w[(j + 1) * n + i] / den - g * cj[i];
            }
        }
        // rhs = −w_0 − Σ_t A_t u_t,  u_t = Σ_{j≤d−2} c_{t,j} c_j + (c_{t,d−1} + c_{t,d}(s−σ_{d−1})/β_d) c_{d−1}
        let mut rhs: Vec<C64> = w[..n].iter().map(|x| -*x).collect();
        let mut u = vec![C64::ZERO; n];
        let mut tmp = vec![C64::ZERO; n];
        for t in 0..nt {
            u.fill(C64::ZERO);
            for j in 1..d - 1 {
                axpy(it.coef[t][j], blk_of(&c, j, n), &mut u);
            }
            let last =
                it.coef[t][d - 1] + it.coef[t][d] * (s - it.sigma[d - 1]).scale(1.0 / it.beta[d]);
            axpy(last, blk_of(&c, d - 1, n), &mut u);
            self.p.terms[t].matrix.spmv(&u, &mut tmp);
            axpy(-C64::ONE, &tmp, &mut rhs);
        }
        self.fac
            .solve_block_in_place(&mut rhs, 1)
            .map_err(|e| format!("NLEIGS operator solve failed: {e}"))?;
        // z_j = b_j(s) z_0 + c_j
        for j in 0..d {
            let yj = &mut y[j * n..(j + 1) * n];
            for i in 0..n {
                yj[i] = self.bs[j] * rhs[i] + c[j * n + i];
            }
        }
        Ok(())
    }
}

impl LinearOperator<C64> for NleigsOperator<'_> {
    fn dim(&self) -> usize {
        self.d * self.n
    }

    fn apply(&self, v: &[C64], y: &mut [C64]) {
        if let Err(e) = self.try_apply_single(v, y) {
            panic!("{e}");
        }
    }

    fn try_apply_block(&self, x: &[C64], y: &mut [C64], nrhs: usize) -> Result<(), String> {
        let m = self.dim();
        for c in 0..nrhs {
            self.try_apply_single(&x[c * m..(c + 1) * m], &mut y[c * m..(c + 1) * m])?;
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// Sparse helpers for nullspace projection & saddle-point embedding
// ---------------------------------------------------------------------------------------------

fn csr_conj_transpose(a: &Csr<C64>) -> Csr<C64> {
    let t = a.transpose();
    let vals: Vec<C64> = t.values().iter().map(|v| v.conj()).collect();
    Csr::try_new(
        t.nrows(),
        t.ncols(),
        t.indptr().to_vec(),
        t.indices().to_vec(),
        vals,
    )
    .expect("conjugate transpose preserves CSR invariants")
}

fn csr_mul_c64(a: &Csr<C64>, b: &Csr<C64>) -> Csr<C64> {
    assert_eq!(a.ncols(), b.nrows(), "CSR product dimension mismatch");
    let nrows = a.nrows();
    let ncols = b.ncols();
    let mut indptr = Vec::with_capacity(nrows + 1);
    let mut indices = Vec::new();
    let mut values = Vec::new();
    indptr.push(0);
    let mut acc = vec![C64::ZERO; ncols];
    let mut stamp = vec![0usize; ncols];
    let mut seen = Vec::<u32>::new();
    for i in 0..nrows {
        seen.clear();
        let tag = i + 1;
        let (cols_a, vals_a) = a.row(i);
        for (&ka, &va) in cols_a.iter().zip(vals_a) {
            if va == C64::ZERO {
                continue;
            }
            let (cols_b, vals_b) = b.row(ka as usize);
            for (&cb, &vb) in cols_b.iter().zip(vals_b) {
                let cu = cb as usize;
                if stamp[cu] != tag {
                    stamp[cu] = tag;
                    acc[cu] = va * vb;
                    seen.push(cb);
                } else {
                    acc[cu] += va * vb;
                }
            }
        }
        seen.sort_unstable();
        for &c in &seen {
            let v = acc[c as usize];
            if v != C64::ZERO {
                indices.push(c);
                values.push(v);
            }
        }
        indptr.push(indices.len());
    }
    Csr::try_new(nrows, ncols, indptr, indices, values).expect("valid sparse product CSR")
}

fn csr_embed(
    a: &Csr<C64>,
    nrows: usize,
    ncols: usize,
    row_off: usize,
    col_off: usize,
    scale: C64,
) -> Csr<C64> {
    assert!(row_off + a.nrows() <= nrows && col_off + a.ncols() <= ncols);
    let mut indptr = Vec::with_capacity(nrows + 1);
    let mut indices = Vec::with_capacity(a.nnz());
    let mut values = Vec::with_capacity(a.nnz());
    indptr.push(0);
    let col_off_u32 = u32::try_from(col_off).expect("col offset fits u32");
    for r in 0..nrows {
        if r >= row_off && r < row_off + a.nrows() {
            let (cols, vals) = a.row(r - row_off);
            for (&c, &v) in cols.iter().zip(vals) {
                indices.push(col_off_u32 + c);
                values.push(v * scale);
            }
        }
        indptr.push(indices.len());
    }
    Csr::try_new(nrows, ncols, indptr, indices, values).expect("valid embedded CSR")
}

struct PreparedDeflation<'a> {
    g: &'a Csr<C64>,
    g_h: &'a Csr<C64>,
    m_ref: &'a Csr<C64>,
    fac: ShiftedFactorization<C64>,
    tmp: Vec<C64>,
    rhs: Vec<C64>,
    corr: Vec<C64>,
}

impl<'a> PreparedDeflation<'a> {
    fn new(defl: &'a NullspaceDeflation) -> Result<Option<Self>, NepError> {
        match defl {
            NullspaceDeflation::Projector { g, g_h, m_ref } => {
                if g.ncols() == 0 {
                    return Ok(None);
                }
                let s_mat = csr_mul_c64(g_h, &csr_mul_c64(m_ref, g));
                let mut fac = ShiftedFactorization::new(&s_mat, None, Definiteness::General)?;
                fac.set_shift(C64::ZERO)?;
                let n = g.nrows();
                let ng = g.ncols();
                Ok(Some(Self {
                    g,
                    g_h,
                    m_ref,
                    fac,
                    tmp: vec![C64::ZERO; n],
                    rhs: vec![C64::ZERO; ng],
                    corr: vec![C64::ZERO; n],
                }))
            }
        }
    }

    fn project(&mut self, x: &mut [C64]) -> Result<(), NepError> {
        for _ in 0..2 {
            self.m_ref.spmv(x, &mut self.tmp);
            self.g_h.spmv(&self.tmp, &mut self.rhs);
            self.fac.solve_block_in_place(&mut self.rhs, 1)?;
            self.g.spmv(&self.rhs, &mut self.corr);
            axpy(-C64::ONE, &self.corr, x);
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// Two-level Orthogonal Arnoldi (TOAR) Thick-Restart Krylov–Schur
// ---------------------------------------------------------------------------------------------

struct ToarBasis {
    n: usize,
    d: usize,
    r: usize,
    q_cap: usize,
    peak_r: usize,
    q: Basis<C64>,
    u: Vec<C64>,
    max_cols: usize,
    h_buf: Vec<C64>,
    h2_buf: Vec<C64>,
}

impl ToarBasis {
    fn new(n: usize, d: usize, max_cols: usize, q_cap: usize) -> Self {
        let q_cap = q_cap.max(1);
        Self {
            n,
            d,
            r: 0,
            q_cap,
            peak_r: 0,
            q: Basis::<C64>::new(n, q_cap),
            u: vec![C64::ZERO; max_cols * d * q_cap],
            max_cols,
            h_buf: vec![C64::ZERO; q_cap],
            h2_buf: vec![C64::ZERO; q_cap],
        }
    }

    fn ensure_extra_q(&mut self, cur_cols: usize) {
        if self.r < self.q_cap {
            return;
        }
        let new_cap = (self.q_cap * 2).min(self.n).max(self.r + 1);
        let mut new_q = Basis::<C64>::new(self.n, new_cap);
        if self.r > 0 {
            new_q
                .cols_mut(0, self.r)
                .copy_from_slice(self.q.cols(0, self.r));
        }
        let mut new_u = vec![C64::ZERO; self.max_cols * self.d * new_cap];
        for c in 0..cur_cols.min(self.max_cols) {
            for j in 0..self.d {
                let src =
                    &self.u[(c * self.d + j) * self.q_cap..(c * self.d + j) * self.q_cap + self.r];
                new_u[(c * self.d + j) * new_cap..(c * self.d + j) * new_cap + self.r]
                    .copy_from_slice(src);
            }
        }
        self.q = new_q;
        self.u = new_u;
        self.q_cap = new_cap;
        self.h_buf.resize(new_cap, C64::ZERO);
        self.h2_buf.resize(new_cap, C64::ZERO);
    }

    #[inline]
    fn blk(&self, col: usize, j: usize) -> &[C64] {
        let off = (col * self.d + j) * self.q_cap;
        &self.u[off..off + self.r]
    }

    #[inline]
    fn blk_mut(&mut self, col: usize, j: usize) -> &mut [C64] {
        let off = (col * self.d + j) * self.q_cap;
        &mut self.u[off..off + self.r]
    }

    fn reconstruct_blk(&self, col: usize, j: usize, out: &mut [C64]) {
        out.fill(C64::ZERO);
        if self.r > 0 {
            self.q.view().add_combination(self.r, self.blk(col, j), out);
        }
    }

    fn clear_col(&mut self, col: usize) {
        let base = col * self.d * self.q_cap;
        self.u[base..base + self.d * self.q_cap].fill(C64::ZERO);
    }

    fn copy_col(&mut self, from: usize, to: usize) {
        if from == to {
            return;
        }
        let stride = self.d * self.q_cap;
        let src_off = from * stride;
        let dst_off = to * stride;
        self.u.copy_within(src_off..src_off + stride, dst_off);
    }

    fn expand_q(&mut self, q_unit: &[C64], cur_cols: usize) -> usize {
        self.ensure_extra_q(cur_cols);
        let idx = self.r;
        self.q.col_mut(idx).copy_from_slice(q_unit);
        for c in 0..cur_cols.min(self.max_cols) {
            for j in 0..self.d {
                self.u[(c * self.d + j) * self.q_cap + idx] = C64::ZERO;
            }
        }
        self.r += 1;
        self.peak_r = self.peak_r.max(self.r);
        idx
    }

    /// Level-1 DGKS orthogonalisation of `z0` against `Q[:, 0..r]`; expands `Q` when independent.
    /// Returns `(h_q, expanded_alpha)`.
    fn orth_lvl1(&mut self, z0: &mut [C64], cur_cols: usize) -> (Vec<C64>, Option<f64>) {
        if self.r == 0 {
            let nr = norm2(z0);
            if nr > 0.0 {
                scale_real(1.0 / nr, z0);
                self.expand_q(z0, cur_cols);
                return (Vec::new(), Some(nr));
            }
            return (Vec::new(), None);
        }
        let r_old = self.r;
        let norm_in = norm2(z0);
        let qv = self.q.view();
        let h = &mut self.h_buf[..r_old];
        let h2 = &mut self.h2_buf[..r_old];
        let mut nrm0 = [0.0f64];
        let mut nrm1 = [0.0f64];
        qv.dots_block(r_old, z0, 1, h, Some(&mut nrm0));
        qv.sub_block_then_dots(r_old, h, z0, 1, h2, &mut nrm1);
        if nrm1[0] < 0.5 * nrm0[0] {
            qv.sub_combination(r_old, h2, z0);
            for i in 0..r_old {
                h[i] += h2[i];
            }
            nrm1[0] = norm2_sq(z0);
        }
        let h_out = h.to_vec();
        let alpha = nrm1[0].sqrt();
        if self.r < self.n && alpha > 1e-13 * norm_in.max(1e-300) {
            scale_real(1.0 / alpha, z0);
            self.expand_q(z0, cur_cols);
            (h_out, Some(alpha))
        } else {
            (h_out, None)
        }
    }

    fn dot_u(&self, col: usize, w: &[C64]) -> C64 {
        let mut acc = C64::ZERO;
        for j in 0..self.d {
            let b = self.blk(col, j);
            let wj = &w[j * self.r..(j + 1) * self.r];
            for i in 0..self.r {
                acc += b[i].conj() * wj[i];
            }
        }
        acc
    }

    fn sub_u(&self, col: usize, coeff: C64, w: &mut [C64]) {
        if coeff == C64::ZERO {
            return;
        }
        for j in 0..self.d {
            let b = self.blk(col, j);
            let wj = &mut w[j * self.r..(j + 1) * self.r];
            for i in 0..self.r {
                wj[i] -= coeff * b[i];
            }
        }
    }

    /// Level-2 DGKS orthogonalisation of `w` (`d · r`) against `U[:, 0..k]`.
    fn orth_lvl2_only(&self, w: &mut [C64], k: usize, h_out: &mut [C64]) -> (f64, f64) {
        let n0 = w.iter().map(|v| v.norm_sqr()).sum::<f64>();
        for c in 0..k {
            h_out[c] = self.dot_u(c, w);
        }
        for c in 0..k {
            self.sub_u(c, h_out[c], w);
        }
        let mut n1 = w.iter().map(|v| v.norm_sqr()).sum::<f64>();
        if n1 < 0.5 * n0 {
            for c in 0..k {
                let dh = self.dot_u(c, w);
                self.sub_u(c, dh, w);
                h_out[c] += dh;
            }
            n1 = w.iter().map(|v| v.norm_sqr()).sum::<f64>();
        }
        (n0.sqrt(), n1.sqrt())
    }

    /// Orthogonalises `w` (`d · r`) against `U[:, 0..k]` with breakdown replacement and writes `U[:, target_col]`.
    #[allow(clippy::too_many_arguments)]
    fn orth_lvl2_store(
        &mut self,
        w: &mut [C64],
        k: usize,
        target_col: usize,
        h_col: &mut [C64],
        bs: &[C64],
        mut defl: Option<&mut PreparedDeflation<'_>>,
        seed: u64,
    ) -> Result<C64, NepError> {
        let (norm_in, mut beta) = self.orth_lvl2_only(w, k, &mut h_col[..k]);
        if beta > 1e-13 * norm_in.max(1e-300) {
            for v in w.iter_mut() {
                *v = v.scale(1.0 / beta);
            }
            self.store_u(target_col, w);
            return Ok(C64::new(beta, 0.0));
        }

        // Breakdown replacement: draw a deterministic spatial vector orthogonal to Q (or in span(Q)),
        // lift to TOAR blocks and orthogonalise against U[:, 0..k], setting H[k, j0] = 0.
        let mut scratch_h = vec![C64::ZERO; k];
        for attempt in 0..8u64 {
            let mut z_rand =
                random_vector::<C64>(self.n, seed.wrapping_add(attempt * 0x9E37_79B9_7F4A_7C15));
            if let Some(ref mut d) = defl {
                d.project(&mut z_rand)?;
            }
            if norm2(&z_rand) == 0.0 {
                continue;
            }
            let r_before = self.r;
            let (hq, alpha) = self.orth_lvl1(&mut z_rand, target_col);
            let mut w_alt = vec![C64::ZERO; self.d * self.r];
            for j in 0..self.d {
                let bj = bs[j] * C64::new(1.0 + 0.1 * (attempt as f64) + 0.01 * (j as f64), 0.0);
                let dst = &mut w_alt[j * self.r..(j + 1) * self.r];
                for i in 0..r_before {
                    dst[i] = bj * hq[i];
                }
                if let Some(a) = alpha {
                    dst[r_before] = bj.scale(a);
                }
            }
            let (n0_alt, n1_alt) = self.orth_lvl2_only(&mut w_alt, k, &mut scratch_h);
            beta = n1_alt;
            if beta > 1e-13 * n0_alt.max(1e-300) {
                for v in &mut w_alt {
                    *v = v.scale(1.0 / beta);
                }
                self.store_u(target_col, &w_alt);
                return Ok(C64::ZERO);
            }
        }
        self.clear_col(target_col);
        Ok(C64::ZERO)
    }

    fn store_u(&mut self, col: usize, w: &[C64]) {
        self.clear_col(col);
        let r = self.r;
        for j in 0..self.d {
            self.blk_mut(col, j).copy_from_slice(&w[j * r..(j + 1) * r]);
        }
    }

    /// Restart `U[:, nconv..nconv+cols] ← U[:, nconv..nv] · Q_sel`, move `U[:, nv]` to `U[:, new_kept]`,
    /// and compress `Q_r` via thin SVD of the unfolded block-coefficient matrix `[U_0 … U_{d−1}]`.
    fn restart_and_compress(
        &mut self,
        nconv: usize,
        nv: usize,
        cols: usize,
        q_sel: &[C64],
    ) -> Result<(), NepError> {
        let m = nv - nconv;
        let new_kept = nconv + cols;
        if cols > 0 {
            let mut tmp = vec![C64::ZERO; cols];
            for j in 0..self.d {
                for i in 0..self.r {
                    for c in 0..cols {
                        let mut sum = C64::ZERO;
                        for p in 0..m {
                            sum += self.blk(nconv + p, j)[i] * q_sel[c * m + p];
                        }
                        tmp[c] = sum;
                    }
                    for c in 0..cols {
                        self.blk_mut(nconv + c, j)[i] = tmp[c];
                    }
                }
            }
        }
        self.copy_col(nv, new_kept);
        for c in (new_kept + 1)..=nv {
            self.clear_col(c);
        }

        if self.r <= 1 {
            return Ok(());
        }

        let ncols_u = new_kept + 1;
        let mc = self.d * ncols_u;
        let r = self.r;
        let (r_new, z_trunc): (usize, Vec<C64>) = if mc >= r {
            let mut mu_h = vec![C64::ZERO; mc * r];
            for col in 0..ncols_u {
                for j in 0..self.d {
                    let c_idx = col * self.d + j;
                    let b = self.blk(col, j);
                    for i in 0..r {
                        mu_h[i * mc + c_idx] = b[i].conj();
                    }
                }
            }
            let (sv, _u, v) = thin_svd_uv_c64(&mu_h, mc, r)?;
            let keep = if sv[0] > 0.0 {
                sv.iter().take_while(|&&s| s > 1e-14 * sv[0]).count().max(1)
            } else {
                1
            };
            if keep == r {
                return Ok(());
            }
            (keep, v[..r * keep].to_vec())
        } else {
            let mut mu = vec![C64::ZERO; r * mc];
            for col in 0..ncols_u {
                for j in 0..self.d {
                    let c_idx = col * self.d + j;
                    let b = self.blk(col, j);
                    for i in 0..r {
                        mu[c_idx * r + i] = b[i];
                    }
                }
            }
            let (sv, u_s, _v) = thin_svd_uv_c64(&mu, r, mc)?;
            let keep = if sv[0] > 0.0 {
                sv.iter().take_while(|&&s| s > 1e-14 * sv[0]).count().max(1)
            } else {
                1
            };
            (keep, u_s[..r * keep].to_vec())
        };

        self.q.mult_in_place(0, r, r_new, &z_trunc, r);
        let mut w_new = vec![C64::ZERO; r_new];
        for col in 0..=new_kept {
            for j in 0..self.d {
                let b = self.blk_mut(col, j);
                for p in 0..r_new {
                    let mut sum = C64::ZERO;
                    for i in 0..r {
                        sum += z_trunc[p * r + i].conj() * b[i];
                    }
                    w_new[p] = sum;
                }
                b[..r_new].copy_from_slice(&w_new);
                let base = (col * self.d + j) * self.q_cap;
                self.u[base + r_new..base + self.q_cap].fill(C64::ZERO);
            }
        }
        self.r = r_new;
        Ok(())
    }
}

struct ProjectedRitz {
    theta: Vec<C64>,
    rho: Vec<f64>,
    q: Dense<C64>,
    s: Dense<C64>,
}

fn solve_projected_general(
    t: &Dense<C64>,
    nconv: usize,
    nv: usize,
) -> Result<ProjectedRitz, NepError> {
    let m = nv - nconv;
    let tact = Dense::<C64>::from_fn(m, m, |i, j| t[(nconv + i, nconv + j)]);
    let (mut s, mut z) = schur(&tact)?;
    reorder(&mut s, &mut z, m, |c| Which::LargestMagnitude.key(c));
    let fz = Dense::<C64>::from_fn(1, m, |_r, c| {
        (0..m).fold(C64::ZERO, |a, i| a + t[(nv, nconv + i)] * z[(i, c)])
    });
    let mut rho = vec![0.0; m];
    for (p, rho_p) in rho.iter_mut().enumerate() {
        let y = triangular_eigenvector(&s, m, p);
        let ynorm = y.iter().map(|c| c.norm_sqr()).sum::<f64>().sqrt();
        let val = (0..=p).fold(C64::ZERO, |a, i| a + fz[(0, i)] * y[i]);
        *rho_p = if ynorm > 0.0 {
            val.norm() / ynorm
        } else {
            f64::MAX
        };
    }
    let theta = (0..m).map(|p| s[(p, p)]).collect();
    Ok(ProjectedRitz {
        theta,
        rho,
        q: z,
        s,
    })
}

struct KrylovOutputs {
    values: Vec<C64>,
    vectors: Vec<Vec<C64>>,
    nconv: usize,
    matvecs: usize,
    restarts: usize,
    basis_rank: usize,
    toar_compressed: bool,
}

fn solve_small_dense_fallback(
    op: &NleigsOperator<'_>,
    s: C64,
    defl: Option<&NullspaceDeflation>,
) -> Result<KrylovOutputs, NepError> {
    let (a, b) = op.dense_pencil();
    let (vals, vecs) = generalized_eig_c64(&b, &a)?;
    let n = op.n;
    let mut defl_prep = match defl {
        Some(d) => PreparedDeflation::new(d)?,
        None => None,
    };
    let mut values = Vec::new();
    let mut vectors = Vec::new();
    for (k, &lam_rel) in vals.iter().enumerate() {
        if !lam_rel.is_finite() {
            continue;
        }
        let lambda = lam_rel + op.it.center;
        let theta = lambda - s;
        if theta.norm() == 0.0 {
            continue;
        }
        let mut x: Vec<C64> = (0..n).map(|i| vecs[(i, k)]).collect();
        if let Some(ref mut dp) = defl_prep {
            dp.project(&mut x)?;
        }
        let nx = norm2(&x);
        if nx > 0.0 {
            scale_real(1.0 / nx, &mut x);
            values.push(C64::ONE / theta);
            vectors.push(x);
        }
    }
    let nconv = values.len();
    Ok(KrylovOutputs {
        values,
        vectors,
        nconv,
        matvecs: 0,
        restarts: 0,
        basis_rank: n,
        toar_compressed: false,
    })
}

fn toar_krylov_schur(
    op: &NleigsOperator<'_>,
    opts: &NleigsOptions,
) -> Result<KrylovOutputs, NepError> {
    let n = op.n;
    let d = op.d;
    let big = d * n;
    let nev = opts.nev.min(big.saturating_sub(1)).max(1);
    let ncv = opts
        .ncv
        .map_or_else(|| (2 * nev).max(nev + 15), |c| c.max(nev + 2))
        .min(big.saturating_sub(1));
    if ncv < nev + 1 || big <= 3 {
        let s = opts.shift.unwrap_or(opts.region.center);
        return solve_small_dense_fallback(op, s, opts.nullspace_deflation.as_ref());
    }

    let mut defl = match opts.nullspace_deflation.as_ref() {
        Some(df) => PreparedDeflation::new(df)?,
        None => None,
    };

    let q_cap = (ncv + d + 4).min(n.max(1));
    let mut basis = ToarBasis::new(n, d, ncv + 1, q_cap);
    let mut h = Dense::<C64>::zeros(ncv + 1, ncv);
    let mut lam = vec![C64::ZERO; ncv];

    // Initialise start vector in block 0: V[:, 0] = [q_0; 0; ...; 0].
    let mut q0 = random_vector::<C64>(n, opts.seed);
    if let Some(ref mut dp) = defl {
        dp.project(&mut q0)?;
    }
    let nq0 = norm2(&q0);
    if !nq0.is_finite() || nq0 == 0.0 {
        return Err(NepError::InvalidArgument(
            "NLEIGS start vector vanishes after nullspace projection",
        ));
    }
    scale_real(1.0 / nq0, &mut q0);
    basis.expand_q(&q0, 0);
    basis.blk_mut(0, 0)[0] = C64::ONE;

    // Reusable scratch buffers (outside inner Krylov loop).
    let nt = op.p.terms.len();
    let mut v_last = vec![C64::ZERO; n];
    let mut w0 = vec![C64::ZERO; n];
    let mut tmp = vec![C64::ZERO; n];
    let mut u_t = vec![C64::ZERO; n];
    let mut rhs = vec![C64::ZERO; n];
    let mut u_tilde = Vec::new();
    let mut c_hat: Vec<Vec<C64>> = vec![Vec::new(); d];
    let mut u_hat_t = Vec::new();
    let mut h_col_work = vec![C64::ZERO; ncv];

    let mut nconv = 0usize;
    let mut kept = 0usize;
    let mut its = 0usize;
    let mut matvecs = 0usize;
    let s = op.s;
    let it = &op.it;

    loop {
        if crate::progress::check().is_err() {
            return Err(NepError::InvalidArgument(crate::progress::CANCELLED));
        }
        its += 1;

        for j0 in kept..ncv {
            let k = j0 + 1;
            let r_old = basis.r;

            // 1. w_0 = (1/β_d) Σ_t c_{t,d} A_t (Q_r u_{d-1})
            basis.reconstruct_blk(j0, d - 1, &mut v_last);
            w0.fill(C64::ZERO);
            for t in 0..nt {
                op.p.terms[t].matrix.spmv(&v_last, &mut tmp);
                axpy(it.coef[t][d].scale(1.0 / it.beta[d]), &tmp, &mut w0);
            }

            // 2. Small r_old-space recurrence c_hat[0] = 0,
            //    c_hat[j+1] = (w_hat_{j+1} - (σ_j - s) c_hat[j]) / (β_{j+1}(1 - s/ξ_{j+1}))
            for cj in &mut c_hat {
                cj.clear();
                cj.resize(r_old, C64::ZERO);
            }
            for j in 0..(d - 1) {
                let u_j = basis.blk(j0, j);
                let u_jp1 = basis.blk(j0, j + 1);
                let f = it.inv_xi[j + 1].scale(it.beta[j + 1]);
                let den = (C64::ONE - s * it.inv_xi[j + 1]).scale(it.beta[j + 1]);
                let g = (it.sigma[j] - s) / den;
                let (prev, next) = c_hat.split_at_mut(j + 1);
                let c_prev = &prev[j];
                let c_next = &mut next[0];
                for i in 0..r_old {
                    let w_hat = u_j[i] + f * u_jp1[i];
                    c_next[i] = w_hat / den - g * c_prev[i];
                }
            }

            // 3. rhs = -w_0 - Σ_t A_t (Q_r u_hat_t)
            for i in 0..n {
                rhs[i] = -w0[i];
            }
            u_hat_t.resize(r_old, C64::ZERO);
            for t in 0..nt {
                u_hat_t.fill(C64::ZERO);
                for j in 1..(d - 1) {
                    let c_tj = it.coef[t][j];
                    for (uh, &ch) in u_hat_t.iter_mut().zip(&c_hat[j]) {
                        *uh += c_tj * ch;
                    }
                }
                let last = it.coef[t][d - 1]
                    + it.coef[t][d] * (s - it.sigma[d - 1]).scale(1.0 / it.beta[d]);
                for (uh, &ch) in u_hat_t.iter_mut().zip(&c_hat[d - 1]) {
                    *uh += last * ch;
                }
                u_t.fill(C64::ZERO);
                if r_old > 0 {
                    basis.q.view().add_combination(r_old, &u_hat_t, &mut u_t);
                }
                op.p.terms[t].matrix.spmv(&u_t, &mut tmp);
                axpy(-C64::ONE, &tmp, &mut rhs);
            }

            // 4. Direct solve T̃(s) z_0 = rhs and optional nullspace projection
            op.fac.solve_block_in_place(&mut rhs, 1)?;
            if let Some(ref mut dp) = defl {
                dp.project(&mut rhs)?;
            }
            matvecs += 1;

            // 5. Level-1 orthogonalisation against Q
            let (hq, alpha_new) = basis.orth_lvl1(&mut rhs, k);
            let r_now = basis.r;

            // 6. Assemble u_tilde[j] = b_j(s) h_q (+ alpha * e_{r_old}) + c_hat[j]
            u_tilde.resize(d * r_now, C64::ZERO);
            for j in 0..d {
                let bsj = op.bs[j];
                let dst = &mut u_tilde[j * r_now..(j + 1) * r_now];
                for i in 0..r_old {
                    dst[i] = bsj * hq[i] + c_hat[j][i];
                }
                if let Some(alpha) = alpha_new {
                    dst[r_old] = bsj.scale(alpha);
                }
            }

            // 7. Level-2 orthogonalisation against U[:, 0..k]
            let subdiag = basis.orth_lvl2_store(
                &mut u_tilde,
                k,
                k,
                &mut h_col_work,
                &op.bs,
                defl.as_mut(),
                opts.seed ^ (0x517C_C1B7_2722_0A95 + matvecs as u64),
            )?;
            for row in 0..ncv {
                h[(row, j0)] = C64::ZERO;
            }
            for row in 0..k {
                h[(row, j0)] = h_col_work[row];
            }
            h[(k, j0)] = subdiag;
        }

        let nv = ncv;
        let m = nv - nconv;
        let ritz = solve_projected_general(&h, nconv, nv)?;
        let mut k = nconv;
        let mut run = true;
        for p in 0..m {
            let (theta, rho) = (ritz.theta[p], ritz.rho[p]);
            let err = if rho == 0.0 {
                0.0
            } else if theta.norm() > 0.0 {
                rho / theta.norm()
            } else {
                f64::MAX
            };
            lam[nconv + p] = theta;
            if run && err < opts.tol {
                k += 1;
            } else {
                run = false;
            }
        }

        let stop = if k >= nev || its >= opts.max_restarts {
            Some(())
        } else {
            None
        };
        let l = if stop.is_some() || k == nv {
            0
        } else {
            1.max(((nv - k) as f64 * 0.5) as usize).min(ncv - k - 1)
        };
        let cols = k - nconv + l;
        let new_kept = nconv + cols;
        let q_sel = &ritz.q.as_slice()[..m * cols];

        // Compute restart couplings from H before overwriting it.
        let mut fq = Vec::with_capacity(cols);
        for c in 0..cols {
            let mut sum = C64::ZERO;
            for i in 0..m {
                sum += h[(nv, nconv + i)] * q_sel[c * m + i];
            }
            fq.push(sum);
        }
        let mut locked_coupling = Dense::<C64>::zeros(nconv, cols);
        for c in 0..cols {
            for r in 0..nconv {
                let mut sum = C64::ZERO;
                for i in 0..m {
                    sum += h[(r, nconv + i)] * q_sel[c * m + i];
                }
                locked_coupling[(r, c)] = sum;
            }
        }

        // Update TOAR U & compress Q
        basis.restart_and_compress(nconv, nv, cols, q_sel)?;

        for c in nconv..ncv {
            h.col_mut(c).fill(C64::ZERO);
        }
        for c in 0..cols {
            for r in 0..=c {
                h[(nconv + r, nconv + c)] = ritz.s[(r, c)];
            }
            for r in 0..nconv {
                h[(r, nconv + c)] = locked_coupling[(r, c)];
            }
            if nconv + c >= k {
                h[(new_kept, nconv + c)] = fq[c];
            }
        }
        lam[nconv..nconv + cols].copy_from_slice(&ritz.theta[..cols]);
        nconv = k;

        if stop.is_some() {
            break;
        }
        kept = new_kept;
    }

    // Reconstruct block-0 spatial eigenvectors x_p = Q_r (U_0 Y)[:, p]
    let mut vectors = Vec::with_capacity(nconv);
    if nconv > 0 {
        let tc = Dense::<C64>::from_fn(
            nconv,
            nconv,
            |i, j| if i <= j { h[(i, j)] } else { C64::ZERO },
        );
        let r = basis.r;
        let mut u0_p = vec![C64::ZERO; r];
        for p in 0..nconv {
            let y = triangular_eigenvector(&tc, nconv, p);
            u0_p.fill(C64::ZERO);
            for (c, &yc) in y.iter().enumerate() {
                let b0 = basis.blk(c, 0);
                for i in 0..r {
                    u0_p[i] += yc * b0[i];
                }
            }
            let mut x = vec![C64::ZERO; n];
            if r > 0 {
                basis.q.view().add_combination(r, &u0_p, &mut x);
            }
            let nx = norm2(&x);
            if nx > 0.0 {
                scale_real(1.0 / nx, &mut x);
            }
            vectors.push(x);
        }
    }

    let values = lam[..nconv].to_vec();
    Ok(KrylovOutputs {
        values,
        vectors,
        nconv,
        matvecs,
        restarts: its,
        basis_rank: basis.peak_r,
        toar_compressed: true,
    })
}

/// Eigenvalues of `p` inside `opts.region` (see the module documentation).
pub fn nleigs(p: &NonlinearEigenProblem, opts: &NleigsOptions) -> Result<NleigsResult, NepError> {
    let (it, interp_err) = build_interpolant(
        p,
        &opts.region,
        &opts.singularities,
        opts.interpolation_tol,
        opts.max_degree,
        opts.boundary_samples,
    )?;
    let d = it.degree();
    let s = opts.shift.unwrap_or(opts.region.center);
    let op = NleigsOperator::new(p, it, s)?;
    let res = toar_krylov_schur(&op, opts)?;
    let mut found: Vec<(C64, Vec<C64>, f64)> = Vec::new();
    for (i, theta) in res
        .values
        .iter()
        .enumerate()
        .take(res.nconv.min(res.values.len()))
    {
        if theta.norm() == 0.0 {
            continue;
        }
        let lambda = s + C64::ONE / *theta;
        if !opts.region.contains(lambda) {
            continue;
        }
        if let Some(min_abs) = opts.min_abs_lambda {
            if lambda.norm() < min_abs {
                continue;
            }
        }
        let mut x = res.vectors[i].clone();
        let nx = norm2(&x);
        if nx == 0.0 {
            continue;
        }
        scale_real(1.0 / nx, &mut x);
        let mut r = p.relative_residual(lambda, &x);
        let (mut lam, mut xv) = (lambda, x);
        if opts.polish {
            let ropts = RiiOptions {
                tol: 1e-13,
                max_it: 30,
                lambda0: Some(lam),
                ..Default::default()
            };
            let polished = residual_inverse_iteration(p, lam, Some(&xv), &ropts)
                .ok()
                .filter(|pol| {
                    pol.residual < r
                        && opts.region.contains(pol.value)
                        && opts.min_abs_lambda.is_none_or(|m| pol.value.norm() >= m)
                        && (pol.value - lam).norm() < 1e-3 * (1.0 + lam.norm())
                });
            if let Some(pol) = polished {
                lam = pol.value;
                xv = pol.vector;
                r = pol.residual;
            }
        }
        found.push((lam, xv, r));
    }
    found.sort_by(|a, b| (a.0 - s).norm().total_cmp(&(b.0 - s).norm()));
    Ok(NleigsResult {
        values: found.iter().map(|f| f.0).collect(),
        residuals: found.iter().map(|f| f.2).collect(),
        vectors: found.into_iter().map(|f| f.1).collect(),
        degree: d,
        interpolation_error: interp_err,
        converged_total: res.nconv,
        matvecs: res.matvecs,
        restarts: res.restarts,
        basis_rank: res.basis_rank,
        toar_compressed: res.toar_compressed,
    })
}
