// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Consolidated integration tests for `nyx-engine`.

#[path = "../common/mod.rs"]
mod common;

mod accuracy_features_e2e;
mod admission;
mod api_docs;
mod bench_pr1_regression;
mod bl3d_cavity_e2e;
mod brillouin_e2e;
mod brillouin_thermal_coupled;
mod cad_primitives_v3;
mod commandlist;
mod convergence_extrapolate;
mod convergence_sizes;
mod cqed_qcap_e2e;
mod cqed_validated;
mod cross_mesh;
mod curved;
mod dwr_amr;
mod engine;
mod examples;
mod export_interop;
mod figure;
mod figure3d;
mod format;
mod fr25_33_e2e;
mod fr37_heat_eme;
mod fr38_coupled_thermal;
mod fr39_cross_mesh_eoom;
mod fr40_optimize;
mod fuzz_path_and_archive;
mod geomdesc;
#[cfg(feature = "hdf5")]
mod h5;
mod hp_phase3_mechanics_gate;
mod hp_phase4_optics_gate;
mod import_gds;
mod import_plc;
mod jobs;
mod latency;
mod lint;
mod make_examples;
mod materials;
mod mixed_tet_prism;
mod multiphysics_composability;
mod option15_e2e_benchmarks;
mod path_guard;
mod periodic_photonics_e2e;
mod phase1_integration;
mod phase2_integration;
mod phase3_integration;
mod phase4_integration;
mod phase4_macromodel_pce;
mod piezo_driven_network;
mod planar_v3_phase1;
mod planar_v3_phase2;
mod planar_v3_phase3;
mod pr1_engine_fixes;
mod pr2_capabilities_regression;
mod pr2_engine_ext;
mod pr_b_sos;
mod pr_d_sos;
mod preview;
mod queue;
mod reduce;
mod registry;
mod shared_queue;
mod squadds_engine_smoke;
mod squadds_fr_e2e;
mod stale;
mod store_v2;
mod sweep;
mod swept_cell;
mod validated;
mod validation_cqed_cross_code;
mod validation_cqed_experiment;
mod validation_cqed_tls_scqubits;
mod validation_mems_piezo;
mod validation_photonics;
mod validation_thermal_nafems;
mod vvuq_phase3;
mod vvuq_phase4_materials;
mod vvuq_phase4_uq;
#[cfg(feature = "hdf5")]
mod vvuq_phase5_determinism;
#[cfg(feature = "hdf5")]
mod vvuq_phase5_provenance;
mod vvuq_phase5_report;
mod w1_interface_bcs;
mod warm_sweep;
mod worker;
mod worker_crash;
mod workflows;
mod ws5_flux_taper;
