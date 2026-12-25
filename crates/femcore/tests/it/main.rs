// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `femcore`.

#[path = "../common/mod.rs"]
mod common;

mod adapt3d;
mod adversarial_mesh3d;
mod anisotropic;
mod bl3d_curve3;
mod curved;
mod electro_amr;
mod expr_grammar;
mod face_size;
mod frame;
mod fuzz_import_plc;
mod g2a1_circular_face_mesh;
mod geom_meshes;
mod hp_phase1_gate;
mod hp_phase2_curved_gate;
mod linalg_contract;
mod material_bcs;
mod material_contract;
mod material_extends;
mod material_import;
mod material_library;
mod material_range_and_uncertainty;
mod materials;
mod mesh3d;
mod mesh3d_features;
mod mesher2d_regressions;
mod meshers;
mod meshing;
mod mis_parallel_3d;
mod nonlinear_material;
mod option15_joint_acceptance;
mod periodic_mesh3d;
mod pml_curvilinear;
mod portable_kernels;
mod ring_frame;
mod rt_equilibration;
mod sheet2d_qp_and_quad;
mod sheet3d_curved_arcs;
mod sheet3d_qcap;
mod sheet_mesh3d;
mod singularity_qp;
mod topology_filter;
mod vvuq_props;
mod warm;
