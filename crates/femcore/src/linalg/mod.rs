//! # solvers
//!
//! Solver building blocks for finite-element eigenproblems and linear/nonlinear systems, written once for real and
//! complex scalars. Ported from the staging crate `femsolve` of the inspired-rust-port repository (BSD-2-Clause; where
//! each module comes from is in `docs/ports/solvers/PROVENANCE.md`, the notices in `docs/ports/NOTICES.md`).
//!
//! * eigen: thick-restart block Krylov-Schur (`eps`), Jacobi-Davidson (`jd`), LOBPCG (`lobpcg`),
//!   nonlinear problems (`nep`, `contour::Ellipse`, `nleigs`; with `extra-solvers`: `chebfsi`, `contour::contour_eigs`), eigenvalue
//!   derivatives and mode tracking (`sens`); shift-and-invert with symbolic factorisation reuse (`direct`, `problem`)
//! * linear: Krylov methods (`ksp`: CG, COCG, GMRES, FGMRES, GCRO-DR; with `extra-solvers`: MINRES, BiCGStab, COCR, IDR(s), QMR),
//!   preconditioners & mixed-precision (`pc`, `ilu`, `amg`, `ams`, `mixed`; with `extra-solvers`: `schwarz`, `ads`), block low-rank
//!   (`blr`, `ordering`), low-rank tools (`lowrank`; with `extra-solvers`: `lowrank::Hodlr`, `bsr`)
//! * time, nonlinear, optimisation: `snes`, `opt`, `expm` (and `ts` with `extra-solvers`)
//! * plumbing: `csr` (interchange matrix), `linop` (operator and preconditioner traits), `scalar`, `kernels`, `vecops`,
//!   `basis`, `par` (deterministic chunking on the shared nyx pool)
//!
//! These modules are independent of the older modules of `femcore` (`eigen`, `lobpcg`, `amg`, ...), which still run the
//! physics; the new solvers are reached through `femcore::linalg::...`. `docs/ports/solvers/NYX_INTEGRATION.md` is the
//! author's plan for swapping them in one by one; `docs/ports/solvers/STATUS.md` says what was measured. All parallel
//! kernels run on the pool of `crate::par` (`NYX_THREADS`) and give the same bits for any thread count.

pub mod aaa;
#[cfg(feature = "extra-solvers")]
pub mod ads;
pub mod amg;
pub mod amg_elastic;
pub mod ams;
pub mod arnoldi_real;
pub mod basis;
pub mod blr;
#[cfg(feature = "extra-solvers")]
pub mod bsr;
#[cfg(feature = "extra-solvers")]
pub mod chebfsi;
pub mod contour;
pub mod csr;
pub mod dense;
#[cfg(feature = "gpu-linalg")]
pub mod device;
pub mod direct;
pub mod driver;
pub mod eps;
pub mod equilibrate;
pub mod expm;
pub mod faer_glue;
pub mod fft2d;
pub mod gpu;
pub mod gpu_ctx;
#[cfg(feature = "gpu-linalg")]
pub mod gpu_linalg;
pub mod hmat2d;
pub mod ilu;
pub mod jd;
pub mod kernels;
pub mod ksp;
pub mod linop;
pub mod lobpcg;
pub mod lowrank;
pub mod matfree;
#[doc(hidden)]
pub mod maxwell;
pub mod mixed;
pub mod nep;
pub mod nleigs;
pub mod opt;
pub mod ordering;
pub mod par;
pub mod pc;
pub mod problem;
pub mod prom;
pub mod rng;
pub mod scalar;
#[cfg(feature = "extra-solvers")]
pub mod schwarz;
pub mod sens;
pub mod snes;
pub mod ts;
pub mod vecops;

pub use amg::{Amg, AmgF32, AmgOptions, AmgStats, SmootherKind, CHEBYSHEV_AUTO_THRESHOLD};
pub use ams::{
    assemble_shifted_curl_curl, solve_ams_fgmres_many, solve_ams_p2_fgmres_many, Ams, AmsF32,
    AmsFgmresOptions, AmsFgmresSolver, AmsFgmresStats, AmsOptions, AmsP2, AmsP2Options,
    AmsP2Topology,
};
pub use csr::Csr;
pub use linop::{FnOperator, Identity, LinearOperator, Preconditioner};
pub use scalar::{Scalar, C64};
