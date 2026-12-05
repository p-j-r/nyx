// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `nyx-dfs`.

#[path = "../common/mod.rs"]
mod common;

mod ac_loss_electro;
mod capacitance_qubit;
mod conduction_adjoint;
mod determinism;
mod farfield_electro;
mod finite_guard;
mod fr38_thermal;
mod fr40_sensitivity;
mod golden;
mod heat_bdf2_order;
mod meshing;
mod moved;
mod open_boundaries_ie;
mod pr1_dfs_fixes;
mod pr2_dfs_capabilities;
mod qcap_solvers;
mod scalar;
mod stages;
mod vvuq_closed_forms;
mod vvuq_conservation_invariance;
mod vvuq_golden;
mod vvuq_mms_convergence;
mod vvuq_solver_diagnostics;
