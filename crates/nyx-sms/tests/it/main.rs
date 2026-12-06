// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `nyx-sms`.

#[path = "../common/mod.rs"]
mod common;

mod amg_solve;
mod anisotropic;
mod axisym_axis;
mod axisym_closed_form;
mod axisym_mode_scalars;
mod axisym_pml;
mod axisym_study;
mod cancel_and_log;
mod damping_and_thermal_parity;
mod degenerate_subgradient;
mod determinism;
mod finite_guard;
mod fr39_piezo_submesh;
mod fr40_sensitivity;
mod frame;
mod frame_roundtrip;
mod geom_meshes;
mod golden;
mod mixed_pml_and_ie;
mod piezo;
mod piezo_adjoints;
mod piezo_axisym;
mod piezo_driven;
mod piezo_waveguide;
mod pml_floquet;
mod pr1_sms_fixes;
mod pr2_sms_capabilities;
mod prestressed_modal;
mod ring_frame;
mod solid;
mod solid_pml;
mod split;
mod stages;
mod vvuq_closed_forms;
mod vvuq_conservation_invariance;
mod vvuq_golden;
mod vvuq_mms_convergence;
mod vvuq_solver_diagnostics;
mod waveguide_modes;
