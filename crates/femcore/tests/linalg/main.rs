// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Tests of the ported solver library (`femcore::linalg`), one test binary for all of them.
mod common;
#[cfg(feature = "extra-solvers")]
mod ads;
mod amg;
mod ams;
mod blr;
#[cfg(feature = "extra-solvers")]
mod chebfsi;
#[cfg(feature = "extra-solvers")]
mod contour;
mod determinism;
mod eps;
mod expm;
mod fr16;
#[cfg(feature = "extra-solvers")]
mod gcrodr;
mod ilu;
mod jd;
mod ksp;
mod lobpcg;
#[cfg(feature = "extra-solvers")]
mod lowrank;
mod matfree;
#[cfg(feature = "extra-solvers")]
mod mixed;
mod nep;
#[cfg(feature = "extra-solvers")]
mod nleigs;
mod opt;
mod ordering;
#[cfg(feature = "extra-solvers")]
mod qmr;
#[cfg(feature = "extra-solvers")]
mod schwarz;
mod sens;
mod shift_invert;
mod snes;
#[cfg(feature = "extra-solvers")]
mod ts;
