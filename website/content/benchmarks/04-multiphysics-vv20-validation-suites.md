+++
title = "ASME V&V 20 Multiphysics Validation Suites & Target Registry"
date = 2026-11-30
weight = 4
slug = "multiphysics-vv20-suites"
description = "Cross-domain ASME V&V 20 validation across photonics, superconducting circuits, MEMS/piezo, and NAFEMS thermal benchmarks, live CI solver logs, and automated v0.3 release checks."

[extra]
kicker = "BENCHMARK 04 · MULTIPHYSICS V&V 20 REGISTRY"
suite_tag = "6 Suites · 34 Versioned Targets · Automated v0.3 CI"
baseline = "benchmarks/validation/*.json + v0.2+ live CI"
tags = "Photonics · cQED · MEMS/Piezo · NAFEMS Thermal · Target Registry"
math = true
show_registry = true
+++

Beyond SQuADDS superconducting circuits, `nyx` verifies every physics solver against external published benchmarks across photonics, solid mechanics, piezoelectrics, and thermal transport. Each benchmark dataset lives under `benchmarks/validation/*.json` and runs inside repeatable Rust tests (`crates/nyx-engine/tests/validation_*.rs`).

## 1. The ASME V&V 20 Explicit `AND` Rule

Every validation target pairs a published measurement or reference-solver value $D$ with three uncertainty terms: input parameter uncertainty $u\_{\text{input}}$, reference uncertainty $u\_D$, and numerical discretisation uncertainty $u\_{\text{num}}$ measured from two- or three-grid Roache Grid Convergence Index (`GCI`) mesh refinement. A check passes only when both conditions hold together:

$$|S - D| \le \mathrm{tol}\_{\mathrm{rel}} |D| + \mathrm{tol}\_{\mathrm{abs}} \qquad \text{AND} \qquad |S - D| \le k \sqrt{u\_{\text{num}}^2 + u\_{\text{input}}^2 + u\_D^2}$$

Here $k$ is the coverage factor (typically $k = 2.0$ for ~95% coverage). When `nyx` computes deterministic Prager–Synge complementary capacitance bounds $[S\_{\text{low}}, S\_{\text{up}}]$, it never folds the interval half-width $\delta\_{\text{ep}} = \frac{1}{2}(S\_{\text{up}} - S\_{\text{low}})$ into Gaussian variance. Instead, `verify_epistemic_vv20` checks $|S\_{\text{mid}} - D| \le \delta\_{\text{ep}} + k \sqrt{u\_{\text{input}}^2 + u\_D^2}$ and verifies strict enclosure $S\_{\text{low}} \le D \le S\_{\text{up}}$.

## 2. Six Versioned Validation Suites

- **`photonics_benchmarks.json` (`validation_photonics`):** Checks `500×220 nm` silicon-on-insulator wire dispersion against Lumerical/MPB, Bragg stacks, 3D subwavelength-grating Floquet–Bloch modes, leaky grating couplers, and the optical and mechanical band gaps of the optomechanical nanobeam cell of Chan et al. (2012).
- **`cqed_palace_q3d_squadds.json` (`validation_cqed_cross_code`):** Checks spherical and coaxial capacitance, closed-cavity TE101 frequency and $Q\_0$, `3D` pocket FEM vs. `planar_bem` capacitance brackets, and Q3D Eq. (17) charging energy $E\_C$.
- **`cqed_park2026.json` (`validation_cqed_experiment`):** Compares thin-film Mattis–Bardeen kinetic-inductance CPW resonators against published cryogenic measurements.
- **`cqed_scqubits_tls.json` (`validation_cqed_tls_scqubits`):** Cross-checks Craig–Bampton circuit quantisation against frozen `scqubits` Transmon and Fluxonium spectra alongside oxide Two-Level System (`TLS`) surface participation limits.
- **`solid_mems_piezo_benchmarks.json` (`validation_mems_piezo`):** Tests MEMS disk anchor loss (`PML`) against Bindel & Govindjee / COMSOL, Akhiezer viscoelastic damping $Q\_m$, and AlN thin-film bulk acoustic resonator (`FBAR`) coupling.
- **`thermal_nafems_benchmarks.json` (`validation_thermal_nafems`):** Verifies steady-state, radiation, transient, and convection heat benchmarks (`NAFEMS T1–T4`) plus Timoshenko (1925) coupled `Si/Al` bimorph thermomechanical bending.

## 3. Live CI Verification & Automated `v0.3` Re-Runs

When `v0.3` (or any subsequent `v*` release tag) is pushed or published on GitHub, `.github/workflows/release-benchmarks-tutorials.yml` automatically executes `tools/verify_tutorials_and_benchmarks.py` to re-run every tutorial script, regenerate showcase figures, execute all six `validation_*` suites, and run the SQuADDS regression & calibration checks shown below:

{% <solver_log cmd="python3 tools/verify_tutorials_and_benchmarks.py --mode all --out runs/release-verify"> %}
squadds_smoke (nyx-analysis): 4 passed; 0 failed (30.24 s)
  bug1_fr11_metal_thickness_on_finite_die_fails ......................... ok
  dissipator_dc_squid_craig_bampton_vs_rom_port_flux_sweep_smoke ........ ok
  muninn_3d_tls_participation_nine_param_oxide_and_purcell_smoke ........ ok
  transmon_cross_3net_mode_g2_far_field_and_i_edge_thickness_smoke ...... ok

squadds_engine_smoke (nyx-engine): 8 passed; 0 failed (74.62 s)
  airbridge_hole_post_and_deck_sheet_facet_preservation_smoke ........... ok
  bug2_cavity_refined_lumped_port_stalls ................................ ok
  bug3_sheet3d_z_coarsen_cap_collapse_and_distortion .................... ok
  bug4_sheet3d_narrow_gap_steiner_locking ............................... ok
  bug5_ems_thread_determinism_drift ..................................... ok
  clt_quarter_wave_qep_vs_driven_taubin_fit_smoke ....................... ok
  nyx_threads_1_vs_8_determinism_smoke .................................. ok
  unified_qubit_cavity_m1_m2_m3_equivalence_smoke ....................... ok

fr25_33_e2e (nyx-engine): 3 passed; 0 failed (1.93 s)
  fr30_perturbative_bcs_ibc_cavity_through_engine_call .................. ok
  fr32_hybrid_quasi_electrostatic_modal_tls_through_engine_call ......... ok
  fr33_driven_blr_ams_fgmres_and_backend_memory_calibration ............. ok

validation_cqed_cross_code (nyx-engine): 3 passed; 0 failed (45.60 s)
  cavity_te101_freq:  S=6.246127e9 Hz  D=6.245676e9 Hz  E=+0.0072%  ok
  cavity_te101_q0:    S=1.052194e4     D=1.080604e4     E=-2.6291%  ok
  coax_c_exact:       S=5.907764e-14 F D=5.924750e-14 F E=-0.2867%  ok
  pocket_ec_bem_fem:  S=1.003357e9 Hz  D=1.006045e9 Hz  E=-0.2672%  ok
  pocket_cab_bem_fem: S=7.727211e-15 F D=7.692129e-15 F E=+0.4561%  ok
  squadds_0554_ec:    S=1.103047e8 Hz  D=1.103053e8 Hz  E=-0.0006%  ok

squadds_bench bug-checks (v0.2.0): 3/3 ok (0 failed / reproduced)
  bug1_tls_fr11_finite_die: status=ok (0.21 s, 52 perimeter segments)
  bug2_cavity_refined_lumped_port: status=ok (0.87 s, 0 spurious modes < 1 GHz)
  bug3_sheet3d_z_coarsen: status=ok (1.42 s, 130,548 -> 70,004 cells, delta=0.738%)
{% </solver_log> %}
