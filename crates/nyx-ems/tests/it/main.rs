// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `nyx-ems`.

#[path = "../common/mod.rs"]
mod common;

mod aniso_optics;
mod axisym;
mod axisym_pml;
mod backward_modes;
mod bloch3d;
mod bragg_stack;
mod closed_forms;
mod coax_tem_waveport;
mod conservation_invariance;
mod convergence;
mod curved;
mod degenerate_subgradient;
mod determinism;
mod dispersive_qnm;
mod driven_prom;
mod emw2d;
mod emw3d;
mod fdtd_adjoint;
mod finite_guard;
mod fr36_scattering;
mod fr37_eme;
mod fr39_eo_pe;
mod fr40_sensitivity;
mod fr41_nonlinear;
mod fr42_dgtd;
mod fr42_fdtd;
mod fr43_td_gpu;
mod golden;
mod group_index_and_scalars;
mod gyrotropic;
mod huygens_interior_port;
mod kicq_cpw_bcs;
mod lumped_branch_pi_sparam;
mod maxwell_estimator;
mod meshing;
mod mms_maxwell;
mod moved;
mod multiphysics_wiring;
mod nonlinear_adjoints;
mod photonics;
mod physics_meshing;
mod planar_ie;
mod pml;
mod pml_mixed_curvilinear;
mod pr2_ems_capabilities;
mod sheet2d_graphene;
mod vvuq_solver_diagnostics;
