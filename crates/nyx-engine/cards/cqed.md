Superconducting qubits & cQED: GDS/sheet geometry, `dfs` C/L, `ems` cavity/driven EPR, `nyx.analyse`, and `circuit_*` quantization.

Geometry & meshing (`project_new(dim=3)` chips, `dim=2` CPW)
- GDSII: `nyx.import_gds(path, layers, z=0.0, split_islands=True, pin_layer, simplify_tol=2e-7, layer_bbox=True)` -> `Polygons` + `Sheet` (`sheets`, `bbox`, `pins`).
- Stack (`add_sheet` + `add_overlay`): build volumes (`VacBot`, `Si`, `VacTop`), add sheets (`add_sheet(name, input, z=0.0)`), list in `add_overlay`.
- Mesh & Exec: `set_mesh(h, gap_cells=2.5, z_coarsen=True, max_cells=500000, dz_min, max_z_slabs=16, z_growth_ratio=1.35, strict_mesh=False)`. `solve_run`/`queue_submit`/`sweep_run` accept `save_fields=False`, `post_analyses=[...]`, `memory_wait_timeout_s`.

Electrostatics, magnetostatics & convergence (`dfs`)
- `terminal`/`ground`/`open` BCs: `add_condition(physics="dfs", on, kind="terminal", params={"name":...})` solves `N` terminals in 1 factorization; `kind="open"` on outer faces for $1/r$ Robin far-field.
- Studies: `electrostatic` (`"volumetric_fem"` + `"quarter_point"` or `"planar_bem"` + `richardson`), `set_physics_params("dfs", {"solver":"auto", "amg_line_smooth":True, "tol":1e-10})`; `magnetostatic` (`"auto"` w/ `london_sheet`, `current_terminal`, `flux_loop`, `analyse("inductance_matrix")`).
- `convergence_check(physics="dfs", factor=1/1.5, scale_sizes=True, quantities=[...], extrapolate="richardson_log_spd", tolerance=0.05)`.

Cavity & driven EM (`ems`)
- `cavity`: `lumped_jj` (`squid_asymmetry`), `lumped_port` (`z0_ohm`, `mode="single"|"cpw_even"`, `complex_damping`), `lumped_element` (`r_ohm`/`l_h`/`c_f` or `R`/`L`/`C`, `topology="parallel"|"series"`), `radiation` (`"abc"` alias), `surface_impedance` (`lossless=True`, `[thickness/film_model]` auto-loaded from TOML).
- `driven`: `freqs_hz` (or `freq_grid="harmonic"|"log"|"linear"`), `seed_freqs_hz`, `max_hdm_solves`, `strict_prom_tol`, `waveport` (`n_eff_guess`, `tem`, `z0_ohm`), `lumped_port` (also on vertical plane-pair `interface(pp, sub) & plane(...)` with `direction=[0,0,1]`, optional `excitation: {v_source, v_source_phase_deg, z_source}`), `radiation`, `active_reflection` for Floquet arrays, `loss_tangent`/`eps_r_im`.

Post-solve & Lumped Circuit Quantization
- `analyse`: `capacitance_matrix` (`ground`, `eliminate`, `qubits`, `resonators`, `metal_thickness_m`/`edge_cutoff_m`); `epr` & `hamiltonian` (`basis`, `fock_trunc`, `sweep_port`, `flux_sweep`, `squid_asymmetry`, `squid_flux_sweep`, `ej_hz_sweep` -> `f01_Hz`, `alpha_Hz`, `chi_matrix_Hz`, `t1_purcell_s`); `network` (`qep_modes`, ROM `Z`/`Y`/`S`, `bbq_modes`, `s21_fit`, `touchstone_version="2.0"`, `z_ref_ohm`, `mixed_mode`, `quality="p370"`, `include_dc`, `deembed`); `farfield` (3D cavities + driven PML results: `box`, `radius_m`, `symmetry`, `use_port_power`, `realized_gain`, `cut`); `tls_participation` (auto-loads TOML `[interfaces.{ma,ms,sa}]`, `trench_depth_m`).
- Generic circuits: `circuit_quantize(branches, loop_flux_phi0, offset_charges, basis, ...)` performs 3-stage unimodular transform, HO/`SincDvr`/charge basis or Hierarchical Diagonalization, and Lowdin `h_eff` (accepts `c_fF`, `l_nH`, `e_j_GHz`, `e_c_GHz`); `circuit_inspect(handle, query="levels"|"effective_hamiltonian"|"basis"|"matrix_element"|"derivative")`; `circuit_sweep(axis_a, axis_b?, with_derivative?, wait=True)` on `JobRunner`; `circuit_export(handle, path, format="json"|"csv")`.
