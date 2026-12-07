Superconducting qubits & cQED: GDS/sheet geometry, `dfs` C/L, `ems` cavity/driven EPR, `nyx.analyse`, and `circuit_*` quantization.

Geometry & meshing (`project_new(dim=3)` chips, `dim=2` CPW)
- GDSII: `nyx.import_gds(path, layers, z=0.0, split_islands=True, pin_layer, simplify_tol=2e-7, layer_bbox=True)` -> `Polygons` + `Sheet` (`sheets`, `bbox`, `pins`).
- 2D CPW & contours: `nyx.add_cpw(w, s, t=0.0, layers, air_height, half_width, ground="outer"|"planes")` builds substrates, sheets/pockets, `add_size(box=...)`, and `dfs::electrostatic` BCs for `transmission_line`; `add_contour` builds Line/Arc/EllArc loops with `<contour>.<role>`.
- Stack: volumes (`VacBot`, `Si`, `VacTop`) + `add_sheet(name, input, z=0.0)` listed in `add_overlay`.
- Mesh & exec: `set_mesh(h, gap_cells=2.5, z_coarsen=True, max_cells=500000, dz_min, max_z_slabs=16, z_growth_ratio=1.35, strict_mesh=False)`. `solve_run`/`queue_submit`/`sweep_run`: `save_fields=False`, `post_analyses`, `memory_wait_timeout_s`.

Electrostatics, magnetostatics & convergence (`dfs`)
- BCs: `add_condition(physics="dfs", on, kind="terminal"|"ground"|"open", params={"name":...})` solves `N` terminals in 1 factorization; `open` gives 1/r Robin far-field.
- Studies: `electrostatic` (`"volumetric_fem"`+`"quarter_point"` or `"planar_bem"`+`richardson`, `amg_line_smooth=True`, `tol=1e-10`); `magnetostatic` (`london_sheet`, `current_terminal`, `flux_loop`, `analyse("inductance_matrix")`); `magnetodynamic` / `axisymmetric_magnetodynamic` (`freq` > 0 Hz AC skin/proximity & eddy currents with `coil` (`stranded=False|True`), `current_terminal`, `magnetic_field`, `voltage`/`current_density`, emitting `Q_joule` and complex `impedance_matrix_Ohm` via `analyse("inductance_matrix")`).
- `convergence_check(physics="dfs", factor=1/1.5, scale_sizes=True, quantities=[...], extrapolate="richardson_log_spd", tolerance=0.05)`.

Cavity & driven EM (`ems`)
- `cavity`: `lumped_jj` (`squid_asymmetry`), `lumped_port` (`z0_ohm`, `mode="single"|"cpw_even"`, `complex_damping`), `lumped_element` (`r_ohm`/`l_h`/`c_f` or `R`/`L`/`C`, `topology="parallel"|"series"`), `radiation` (`"abc"`), `surface_impedance` (`lossless`, `sigma`/`mu_r`, TOML `[thickness/film_model]`), `pmc`.
- `driven`: `freqs_hz`/`freq_grid` (`"harmonic"|"log"|"linear"`), `seed_freqs_hz`, `max_hdm_solves`, `strict_prom_tol`, `waveport` (`n_eff_guess`, `tem`, `z0_ohm`), `lumped_port` (incl. `interface(pp,sub)&plane(...)`, `direction`, `excitation`), `radiation`, `active_reflection`, `loss_tangent`/`eps_r_im`.

Post-solve & Lumped Circuit Quantization
- `analyse`: `capacitance_matrix` (`ground`, `eliminate`, `qubits`, `resonators`, `metal_thickness_m`/`edge_cutoff_m`); `epr`/`hamiltonian` (`basis`, `fock_trunc`, `sweep_port`, `flux_sweep`, `squid_asymmetry`, `squid_flux_sweep`, `ej_hz_sweep` -> `f01_Hz`, `alpha_Hz`, `chi_matrix_Hz`, `t1_purcell_s`); `network` (`qep_modes`, ROM `Z`/`Y`/`S`, `bbq_modes`, `s21_fit`, `touchstone_version="2.0"`, `z_ref_ohm`, `mixed_mode`, `quality="p370"`, `include_dc`, `deembed`); `farfield` (`box`, `radius_m`, `symmetry`, `use_port_power`, `realized_gain`, `cut`); `cavity_metrics` (`r_s_ohm`, `seams`, `companion_slot`, `exclude_boundaries` -> `g_ohm`, `q0`, `q_wall`, `q_seam`, `q_total`, `k_cc`, `equipartition_err` > 2% warning); `tls_participation` (TOML `[interfaces.{ma,ms,sa}]`, `trench_depth_m`, `distance_profile`).
- Generic circuits: `circuit_quantize(branches, loop_flux_phi0, offset_charges, basis, ...)` (HO/`SincDvr`/charge/HD, Lowdin `h_eff`, units `c_fF`/`l_nH`/`e_j_GHz`/`e_c_GHz`); `circuit_inspect(handle, query="levels"|"effective_hamiltonian"|"basis"|"matrix_element"|"derivative")`; `circuit_sweep(axis_a, axis_b?, with_derivative?, wait=True)`; `circuit_export(handle, path, format="json"|"csv")`.
