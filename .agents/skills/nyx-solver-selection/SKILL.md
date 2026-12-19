---
name: nyx-solver-selection
description: >-
  Authoritative solver, study, mesh, boundary-condition, and post-solve analysis selection guide for nyx (v0.8.1).
  Use whenever designing, setting up, debugging, or verifying a nyx simulation across superconducting qubits and cQED
  (capacitance, inductance, EPR, Craig-Bampton quantization, S21/BBQ, TLS, UQ), integrated and free-space photonics
  (2D waveguides, WGM rings/disks, 2D bloch_bands, 3D Bloch/photonic crystals, EME tapers/DBRs, driven multi-port/scattering, chi(2)/chi(3)
  nonlinear optics, DGTD, FDTD), optomechanics and Brillouin scattering (FSBS/BSBS, WGM, 3D OMC), solid mechanics/MEMS/piezoelectrics
  (static, PML anchor loss, Akhiezer Q_m, SAW/Lamb, driven mBVD), thermal/conduction, multiphysics loops, or discrete adjoint
  shape/material/topology optimization.
---

# `nyx` Solver & Workflow Selection Guide (`nyx 0.8.1`)

Use this guide **before** writing a `.nys` script or calling MCP `script_run` to pick the exact `physics`, `study`, `order`, `set_mesh`, boundary conditions (`bc_kinds`), and `analyse` pipeline verified in `nyx 0.8.1`.

**Universal conventions:**
- **Strict SI units everywhere:** metres (`m`), hertz (`Hz`), kelvin (`K`), watts (`W`), farads (`F`), henries (`H`), ohms (`Ohm`), pascals (`Pa`), coulombs (`C`). Never pass unscaled `um`, `nm`, `GHz`, or `THz`.
- **Wafer coordinate frame:** `x` lateral, **`+y` propagation** (`exp(-j beta y)`), `z` wafer surface normal. 2D cross-sections lie in `(x, z)` (or `(r, z)` with `x = r >= 0` for axisymmetric studies; `in_box` accepts `[x0, z0], [x1, z1]` or `[x0, 0, z0], [x1, 0, z1]`). Solid mechanics uses Voigt order `(x, z, y)`. Use `add_contour` (`<contour>.<role>` roles), `add_cpw` (2D CPW cross-sections), and `add_size(box=...)` (local box refinement without splitting regions).
- **Three compiled-in physics codes:** `dfs` (diffusion: electrostatics, conduction, stationary/transient/harmonic heat, magnetostatics & magnetodynamics), `ems` (electromagnetic waves), `sms` (solid mechanics & piezoelectrics).

---

## 1. Application-to-Solver Routing Matrix

### 1.1 Superconducting Qubits & cQED
| Task / Observable | Physics & Study | Key Settings & `bc_kinds` | Post-Solve `analyse(...)` |
|---|---|---|---|
| High-accuracy planar pad/coupler $C_{ij}$, $E_C$ (zero-thickness) | `dfs::electrostatic` (`order=2`) | `formulation="volumetric_fem"`, `singular_edges="quarter_point"`, `corner_grading=True`, `gap_cells=1.05`, `z_coarsen=False`; `terminal` + `far_field(order=2)` | `capacitance_matrix`, `uq_cqed` |
| Finite-metal-thickness `FR-11` ($C_{ij}$) or 3D zero-thickness TLS | `dfs::electrostatic` (`order=2`) | **No QP** (`singular_edges="none"`), `save_fields=True`, `far_field(order=2)`; OR conformal `add_sheet(thickness=..., etch_depth=...)` | `capacitance_matrix(metal_thickness_m=...)`, `tls_participation` |
| Certified dual capacitance bounds $[C_{\text{low}}, C_{\text{up}}]$ | `dfs::electrostatic` (`order=2`) | **No QP**, `adapt_passes=3`, `adapt_estimator="flux_jump_goal"`, `flux_bounds="midpoint"` | `capacitance_matrix` (`E_C_low_Hz`, `E_C_up_Hz`) |
| Narrow-gap ($< 3\,\mu\text{m}$) filleted IDC / fast screening | `dfs::electrostatic` (`order=1`) | `formulation="planar_bem"`, `richardson=True`; optional `freq > 0` + `tan_delta` for AC loss | `capacitance_matrix` |
| AC quasi-static dielectric loss $G_{ij}(\omega), Q_{\text{diel}}$ | `dfs::electrostatic` (`order=2`) | `study_params={"freq": f_hz}` on lossy substrate (e.g. `silicon` at `13 GHz`) | `capacitance_matrix` |
| Geometric & kinetic inductance $L_{ij}$ or CPW $Z_0, \varepsilon_{\text{eff}}$ | `dfs::magnetostatic` / `dfs::electrostatic` (`order=2`) | `add_cpw` + `transmission_line(vacuum_solve=True)` for 2D CPW; `formulation="auto"` + `london_sheet`, `current_terminal`, `flux_loop`, `far_field` / `infinite_element` for $L_{ij}$ | `inductance_matrix`, `transmission_line` |
| AC skin/proximity losses, $R_{\text{ac}}/R_{\text{dc}}$, & complex $\mathbf{Z}(f)$ | `dfs::magnetodynamic` / `dfs::axisymmetric_magnetodynamic` (`order=2` in 2D, `order=1` in 3D `av_3d`) | `freq > 0` Hz, `formulation="auto"\|"cross_section"\|"axisymmetric"\|"av_3d"`; massive/stranded `coil`, `current_terminal`, `magnetic_field`, `voltage`/`current_density`, `ground` (exports `dfs.Q_joule`, imports `dfs.T`) | `inductance_matrix` (`impedance_matrix_Ohm`) |
| 3D / axisym cavity & qubit eigenmodes, EPR, Hamiltonian, SRF $Q_0$, Purcell $T_1$ | `ems::cavity` (`order=1` planar cQED) or `ems::axisymmetric_modes` (`order=2` SRF) | Sheet-stack + `lumped_jj` + `lumped_port(complex_damping=False)` + `surface_impedance(lossless=True\|sigma/mu_r)` + `pmc` iris symmetry; `z_coarsen=False`, no `gap_cells`, $\ge 30\,\mu\text{m}$ port exclusion, `dz_min` pinned | `epr`, `hamiltonian` (`craig_bampton` / `normal_fock`), `network`, `wall_loss`, `cavity_metrics` (`seams`, `companion_slot`, `k_cc`, `equipartition_err`), `tls_participation` (`distance_profile` `origin`/`region`/`boundary`), `uq_cqed` |
| Microwave $S_{21}(f)$, Taubin resonator fit, BBQ modes, Touchstone | `ems::driven` (`order=1`) | `prom_tol=1e-3`, `max_hdm_solves=16`, `solver="auto"|"blr"|"ams_fgmres"`; `waveport` / `lumped_port` | `network` (`bbq_modes`, `s21_fit`, `touchstone_snp`) |

**cQED hybrid tip:** On planar chips, `dfs::electrostatic` (`P2` QP) extracts narrow-gap coupling capacitances to $\sim 0.6\text{–}1.5\%$ vs Ansys Q3D, while `ems::cavity` (`P1` PEC/BCS) extracts resonator frequencies ($1.3\%$ RMSRE vs mK hardware) and `CircuitRom` QEP $\kappa$. Pass `electrostatic_physics="dfs"` into `analyse("tls_participation")` and `analyse("uq_cqed")` for hybrid modal TLS and ASME V&V 20 epistemic/aleatoric UQ.

### 1.2 Integrated & Free-Space Photonics
| Task / Observable | Physics & Study | Key Settings & `bc_kinds` | Post-Solve `analyse(...)` |
|---|---|---|---|
| 2D waveguide modes ($n_{\text{eff}}$, TE/TM, loss, graphene, gyrotropy) | `ems::modes` (`order=2`, `dim=2`) | `freq`, `n_target`, `n_modes`, `curved=True` for circular cores, optional `symmetry`; `pml` (`add_pml` + `add_pml_conditions`) for leaky/lossy, `sheet_2d` for graphene | `polarization`, `thermo_optic`, `mode_volume`, `overlap_beam` |
| 2D photonic-crystal TE/TM band structure $\omega(\mathbf{k})$ | `ems::bloch_bands` (`order=2`, `dim=2`) | `polarization="tm"\|"te"`, `kx`, `kz`, optional out-of-plane `ky`, `k_path` sweep, `curved=True`, `periodic` BCs | — (`v_g` group velocity, bandgap map) |
| Whispering-gallery microdisk / microring modes | `ems::axisymmetric_modes` (`order=2`, `dim=2`) | `(r, z)` half-plane `x = r`; `f_search`, `azimuthal_order` $m$, `curved=True`; cylindrical `pml` | `polarization` (`axisymmetric_class`), `mode_volume`, `optomechanics` |
| 3D periodic SWG waveguide or leaky grating ($n_B, \alpha, n_g$) | `ems::bloch` (`order=2`, `dim=3`) | Fixed `freq`, `n_target`, `brillouin_zone`; `periodic` along `+y` + cladding `pml` (`oxide >= 2 um, PML >= 1 um, layers >= 6`) | — (`share in <region>`, `n_g` scalars) |
| 3D photonic crystal cavity / Mie resonator / $k$-point band sweep | `ems::cavity` (`order=2`, `dim=3`) | `sweep_axis="Z"` conformal prisms + `curved=True`, `exclude_static=True`; `periodic` (`phase` expr) / `pml` / `pmc` / `symmetry` | `mode_volume`, `farfield` (`Q_rad_flux`), `tls_participation` |
| Long $+y$ tapers, directional couplers, bends, $O(\log N)$ DBRs | `ems::eme` (`order=2`, `dim=3`) | `grid_kind="uniform"|"explicit"|"periodic_subgrid"|"json"`, `num_reps`, `bend_radius`; post-solve `eme_sweep` | `network` |
| 3D multi-port S-params, diffraction gratings, beam/dipole scattering | `ems::driven` (`order=1..2`, `dim=3`) | `waveport`, `diffraction_port`, `plane_wave`, `gaussian_beam`, `astigmatic_gaussian_beam`, `thin_lens_beam`, `dipole`, `pml` | `network`, `farfield`, `overlap_beam` |
| 2D nonlinear waveguide $\gamma, A_{\text{eff}}, n_{\text{eff}}(P)$ | `ems::nonlinear_modes` (`order=2`, `dim=2`) | Format-2 `[nonlinear]` TOML; `power_w` / `powers_w`, `mode_index` | — |
| 3D $\chi^{(2)}$ QPM SHG/SFG/DFG/OPA & $\chi^{(3)}$ Kerr bistability | `ems::nonlinear_driven` (`order=2`, `dim=3`) | `process="shg"|"sfg"|"dfg"|"opa"|"chi3"|"chi3_xpm"`, `coupling="depleted"`, `continuation="power_ramp"|"arclength"` | — |
| Multiscale nanogaps, curved scatterers, 2D sheets, transient pulses | `ems::dgtd` (`order=2`, `dim=2|3`) | `time_stepper="lts"`, `max_lts_tiers=6`, `flux="upwind"|"central"`, `curved=True`, `backend="auto"|"cpu"|"gpu"`, `nonlinear=True` opt-in | — |
| Broadband spectra, large 3D volumes, Prony cavity `ResonanceFinder` | `ems::fdtd` (`dim=2|3`) | `wavelength_min`, `min_steps_per_wave=16`, `subpixel="polarized"`, `conformal_pec=True`, `config_json`, `backend="auto"|"cpu"|"gpu"` | `farfield`, `overlap_beam`, `network` |

**Exact photonics analysis IDs:** Use `"farfield"` (not `"far_field"`) and `"overlap_beam"` (not `"beam_overlap"`) in `nyx.analyse(analysis=..., physics="ems")`.

### 1.3 Optomechanics & Brillouin Scattering (SBS)
| System | Optical Solve (`ems`) | Mechanical Solve (`sms`) | `analyse("optomechanics", ...)` Setup |
|---|---|---|---|
| 2D waveguide FSBS ($q \approx 0$) | `ems::modes` (`n_target > 0`) | `sms::modes` (`wavevector=0`, `set_mesh(physics="sms", active_domains=["Si"])`) | `scattering="forward"`, `optical_physics="ems"`, `mechanical_physics="sms"` |
| 2D waveguide BSBS ($q = \beta_p - \beta_s = \beta_p + |\beta_s| \approx 2\beta$ with $\beta_s < 0$) | `ems::modes` (`n_target > 0`; if non-reciprocal/tilted also solve `n_target < 0` + `stash_result(physics="ems", name="stokes")`) | `sms::modes` (`wavevector=q`, `active_domains=["Si"]`) | `scattering="backward"` (+ `stokes_slot="stokes"` when stashed; checks `q_expected_rad_per_m` via `phase_matched`) |
| 2D axisymmetric WGM Brillouin ($m_p - m_s = M$) | `ems::axisymmetric_modes` (`azimuthal_order=m_p`; optional `m_s` stashed as `stokes`) | `sms::axisymmetric_eigenfrequency` (`azimuthal_order=M`, `active_domains=["Disk"]`) | `axisymmetric=True`, `check_phase_matching=True` ($2\pi r$ weighting) |
| 3D OMC crystal cavity | `ems::cavity` (`sweep_axis="Z"`, `curved=True`) | `sms::eigenfrequency` (`sweep_axis="Z"`, `active_domains=["Si"]`, `min_freq_hz`, `symmetry` BC, `solver="amg_lobpcg"\|"mixed_fp32"`) | Cross-mesh automatic; solved cavity frequency auto-used (ADR 148 / BUG-OMC-2) |

### 1.4 Solid Mechanics, MEMS & Piezoelectrics
| Task / Observable | Physics & Study | Key Settings & `bc_kinds` | Post-Solve `analyse(...)` |
|---|---|---|---|
| Static stress, deflection, thermomechanical warp, static piezo | `sms::static` (`order=2`) | `plane="strain"|"stress"`, `thermal="imported"`, `piezoelectric="auto"`; `fixed`, `load`, `infinite_element`, `potential`/`ground`/`conductor` | — |
| 3D resonator modes, PML anchor loss, Akhiezer $Q_m$ & Zener $Q_{\text{TED}}$ | `sms::eigenfrequency` (`order=2`) | `pml(auto_scale=True, clamp_outer=True)`, `low_reflecting`, `periodic`, `symmetry`, `fixed`, `ground`/`floating_potential`, `prestress`, `damping`, `min_freq_hz`, `solver="auto"\|"amg_lobpcg"\|"mixed_fp32"` | `thermoelastic_q` ($Q_{\text{TED}}, \Delta f/f$), `dissipation` (signed $Q = \operatorname{Re}f / (2\operatorname{Im}f)$) |
| Axisymmetric disk/ring anchor loss, $Q_{\text{TED}}$ & `6mm` piezo | `sms::axisymmetric_eigenfrequency` (`order=2`, `dim=2`) | `(r, z)` half-plane `x = r`; `azimuthal_order`; cylindrical `pml` | `thermoelastic_q`, `optomechanics` (`layer fraction N`, shares) |
| 2.5D SAW / Lamb / elastic waveguide dispersion | `sms::modes` (`order=2`, `dim=2`) | `wavevector` $q$ along `+y`; substrate `pml`, `fixed`, `ground` | `thermoelastic_q`, `optomechanics` |
| Driven multi-port piezo $Y/Z/S$ & mBVD circuit | `sms::driven` (`order=2`, `dim=2|3`) | `piezoelectric="on"`, `prom_tol=1e-3`, `u_domains=["Piezo", ...]` when embedded in air; `terminal` / `conductor(role="terminal")` + `ground` | `piezo_resonator` (6-param mBVD, $k_t^2, k_{\text{eff}}^2, Q_s, Q_p$), `network` |

### 1.5 Thermal, Conduction, Multiphysics Loops & Adjoint Optimization
| Task / Workflow | Physics / Command | Key Settings & Field Couplings |
|---|---|---|
| Stationary heat transfer ($k(T)$, convection, radiation, open domain) | `dfs::heat_stationary` (`order=2`) | `temperature`, `flux`, `convection`, `radiation`, `far_field(t_inf=...)`, `infinite_element`; exports `dfs.T` |
| Transient heat transfer (BDF2) | `dfs::heat_transient` (`order=2`) | `t_end`, `n_out`, `t0`; unstretched graded diffusion padding (no `infinite_element` / `far_field`) |
| Frequency-domain harmonic thermal waves | `dfs::heat_harmonic` / `dfs::axisymmetric_heat_harmonic` (`order=2`) | `freq > 0` Hz, `heat_source` + `heat_source_im` (`Q`, `Q_im`); `temperature`, `flux`, `convection` |
| Steady DC conduction & Joule heating | `dfs::conduction` (`order=2`) | `voltage`, `ground`, `current_density`; exports `dfs.Q_joule` (`heat_source`), imports `dfs.T` for $\sigma(T)$ |
| Two-way Anderson self-consistent thermal loops | `set_coupled_loop(enabled=True, anderson_m=5, rtol=1e-6, max_iters=25)` | Electrothermal: `dfs::conduction` or `dfs::magnetodynamic` / `axisymmetric_magnetodynamic` via `auxiliary={...}` $\leftrightarrow$ `dfs::heat_stationary` / `axisymmetric_heat_stationary` (`Q_joule -> T -> sigma(T)`). Photothermal: `ems::driven` (`ems.Q_opt`) $\leftrightarrow$ `dfs::heat_stationary` (`dfs.T`) with `source_scale=P_in_W` |
| One-way multiphysics chains | Automatic in `solve_run` dependency order (uses active study's `study_exports`) | `dfs.T -> ems.temperature` (thermo-optic `modes`/`eme`, even when solved standalone), `dfs.V -> ems.potential` (gated graphene), `dfs.E -> ems.electric_field` (EO), `sms.S -> ems.strain` (`static`/`driven`), `sms.E -> ems.electric_field` (piezo-EO), `dfs.T -> sms.temperature` (`thermal="imported"`) |
| Adjoint sensitivities & inverse design | `sensitivity_run` / `optimize_run` | Params: `param_var`, `material_scalar`, `eme_segment_length`, `topology_density` (Helmholtz `filter_radius`, SIMP/RAMP). Composite objectives (`weighted_sum`, `smooth_min`) & central-FD `fd_check`. Optimizers: `lbfgs` / `ncg` / `mma` + `volume_fraction` |

---

## 2. Key Decision Rules ("Choose A vs B")

### 2.1 `dfs::electrostatic`: `volumetric_fem` QP vs No-QP vs `planar_bem` vs AMR
- **Default precision capacitance (`S1.1–S1.3` transmons/couplers):** Choose `volumetric_fem` (`order=2`) + `singular_edges="quarter_point"` + `corner_grading=True` + `far_field(order=2)` ($\sim 0.6\text{–}1.5\%$ median error vs Ansys Q3D in one solve, bitwise thread-deterministic AMG with `amg_line_smooth=True`).
- **Need `FR-11` (`metal_thickness_m`) or 3D `tls_participation`:** Choose `volumetric_fem` (`order=2`) with **`singular_edges="none"`** and `save_fields=True` (or model finite thickness directly with conformal `add_sheet(thickness > 0, etch_depth=...)`).
- **Need certified error brackets without a second grid:** Choose `volumetric_fem` (`order=2`) with **`singular_edges="none"`**, `adapt_passes=3`, `adapt_estimator="flux_jump_goal"`, and `flux_bounds="midpoint"` (Prager–Synge dual $[C_{\text{low}}, C_{\text{up}}]$ brackets $98.6\%$ of Q3D references).
- **Narrow-gap ($< 3\,\mu\text{m}$) filleted IDCs or 75x faster screening:** Choose `formulation="planar_bem"` (`order=1`, `richardson=True`). It eliminates 3D PSLG Steiner locking on tiny fillet chords and supports `freq > 0` + `tan_delta`. Note: `planar_bem` models an infinite lateral dielectric stack, so compare signal self/mutual terms rather than finite-die `ground_to_ground`.

### 2.2 3D EM Solver: `cavity` vs `driven` vs `eme` vs `dgtd` vs `fdtd`
- **`ems::cavity`:** Best for closed/high-$Q$ resonators, photonic/OMC crystals, and superconducting qubits (`CircuitRom` QEP matches 2-port `ems::driven` Taubin to $< 0.3\%$ on $\kappa$ at $\sim 10\times$ lower RAM).
- **`ems::driven`:** Best for narrowband multi-port S/Z/Y sweeps (Hermite/Galerkin PROM), diffraction gratings (`diffraction_port`), scattered-field beams/dipoles, `farfield`, and photothermal `ems.Q_opt`. Keep P1 3D complex LU meshes $\le 200\text{k}$ tets or select `solver="blr"|"ams_fgmres"`.
- **`ems::eme`:** Best for long ($> 10\lambda$) devices propagating along `+y` (adiabatic tapers, directional couplers, MMIs, bends, $N$-period DBRs in $O(\log N)$ Redheffer star products) with instant `eme_sweep(mode="length"|"periodicity"|"modes")`.
- **`ems::dgtd`:** Best for time-domain unstructured curved/mixed-cell geometries with multiscale nanogaps (power-of-two LTS `time_stepper="lts"`), sharp metallic corners, or penetrable `sheet_2d` graphene jumps; opt-in `nonlinear=True` and CPU/GPU backends.
- **`ems::fdtd`:** Best for broadband multi-frequency transmission/reflection sweeps in one run, large 3D volumes, Farjadpour polarized subpixel / Dey-Mittra conformal PEC, and Prony cavity `ResonanceFinder`; opt-in `nonlinear=True` and CPU/GPU backends.

### 2.3 cQED Quantization: `craig_bampton` vs `normal_fock`
- **Choose `craig_bampton` (recommended default):** Separates nonlinear junction ports from interior cavity modes in a bare $E_L\text{–}E_C$ or charge-periodic rotor basis. Handles Fluxonium at $\Phi_{\text{ext}} = 0.5\Phi_0$ (where linearized $\omega_p^2 < 0$), DC-SQUID flux sweeps (`squid_flux_sweep`, 100 pts in milliseconds), and strongly anharmonic circuits.
- **Choose `normal_fock`:** Only for quick cross-checks on weakly anharmonic transmon–cavity systems where all linearized modes are strictly positive-definite.

### 2.4 Shared Mesh vs Per-Physics `set_mesh(physics=..., active_domains=[...])`
- **Shared mesh:** Use when every physics occupies the exact same domains and length scales (e.g., electrothermal heater inside one solid stack).
- **Per-physics `active_domains`:** Always use `set_mesh(physics="sms", active_domains=["Si"])` when coupling optical `ems` (core + air cladding) with mechanical `sms` (solid core only). Cross-mesh field transfer pairs regions by name automatically while eliminating singular air DOFs in `sms`.
- **Air-embedded piezoelectrics (`u_domains`):** Keep air in the `sms` mesh so electric fringe fields solve, and pass `set_physics_params(physics="sms", params={"u_domains": ["Piezo", "Sub"]})` so only solid domains carry displacement `u`.

### 2.5 3D Wafer Slabs: `sweep_axis="Z"` vs `"Y"` vs `mesh_geom_3d`
- **Planar `(x, y)` patterned wafer slabs (photonic/phononic/OMC crystals, etched membranes):** Use **`set_mesh(sweep=[...], sweep_axis="Z")`** to extrude conformal prisms directly from exact 2D CDT edges. This preserves thin acute ($< 80\,\text{nm}$) concave notches where non-swept `mesh_geom_3d` softens mechanical frequencies by $\sim 15\%$.
- **Waveguide cross-sections in `(x, z)` extruded along propagation axis `+y`:** Keep default **`sweep_axis="Y"`**.

### 2.6 `dfs::magnetostatic` vs `dfs::magnetodynamic` (`O8-2`)
- **Choose `dfs::magnetostatic` (`DC` / London superconducting):** Use when conductors are lossless superconductors modeled by surface `london_sheet`, `flux_loop`, `current_terminal`, or DC/quasi-static magnetic bias $\mathbf{B}_0$ with zero bulk eddy currents ($\sigma = 0$ outside thin superconducting sheets). Produces real symmetric $L_{ij}$ via `analyse("inductance_matrix")`.
- **Choose `dfs::magnetodynamic` / `dfs::axisymmetric_magnetodynamic` (`AC`, `freq > 0` Hz):** Use whenever finite electrical conductivity $\sigma > 0$, skin effect ($\delta = \sqrt{2 / (\omega\mu\sigma)}$), proximity losses across multi-turn foil/wire windings (Dowell), volumetric `Q_joule`, or frequency-dependent complex impedance $\mathbf{Z}(\omega) = \mathbf{R}_{\text{ac}}(\omega) + j\omega \mathbf{L}(\omega)$ are present (supports `coil` with `stranded=False|True`, `current_terminal`, `magnetic_field`, `voltage`/`current_density`, `ground`, `analyse("inductance_matrix")` `impedance_matrix_Ohm`, and two-way electrothermal `coupled_loop`).

### 2.7 Exact `bc_kinds` & `analyse` Catalog Quick Reference (`nyx 0.8.1`)
- **`dfs` `bc_kinds` (18):** `potential`, `voltage`, `ground`, `surface_charge`, `current_density`, `terminal`, `open`, `far_field`, `infinite_element`, `temperature`, `flux`, `convection`, `radiation`, `london_sheet`, `current_terminal`, `flux_loop`, `coil`, `magnetic_field`.
- **`ems` `bc_kinds` (16):** `pml`, `periodic`, `pmc`, `pec`, `symmetry`, `surface_impedance`, `lumped_jj`, `lumped_port`, `waveport`, `sheet_2d`, `diffraction_port`, `plane_wave`, `gaussian_beam`, `astigmatic_gaussian_beam`, `thin_lens_beam`, `dipole`.
- **`sms` `bc_kinds` (14):** `fixed`, `pinned`, `load`, `low_reflecting`, `pml`, `infinite_element`, `periodic`, `symmetry`, `ground`, `potential`, `surface_charge`, `floating_potential`, `terminal`, `conductor` (plus `roller` alias on `symmetry` supporting explicit `normal` or averaged outward facet normals on oblique boundaries, and `prestress` via internal static equilibrium + `residual_stress`).
- **All 19 `analyse` IDs:** `polarization`, `capacitance_matrix`, `inductance_matrix`, `epr`, `hamiltonian`, `tls_participation`, `network`, `piezo_resonator`, `uq_cqed`, `farfield`, `overlap_beam`, `thermo_optic`, `mode_volume`, `optomechanics`, `transmission_line`, `wall_loss`, `cavity_metrics`, `dissipation`, `thermoelastic_q`.
- **Photonic crystal convenience, complex prelude & sweep helpers:** Use `add_lattice` (hexagonal/square/rectangular with `omit`/`shift`), `add_contour`, `add_cpw`, `add_size(box=...)`, `set_condition` (replace-by-key or index), parameter expressions on `periodic.phase` / `kx` / `kz`, `nyx-script` prelude `cplx*` helpers (`cplx`, `cplx_re`, `cplx_im`, `cplx_add`, `cplx_sub`, `cplx_mul`, `cplx_div`, `cplx_abs`, `cplx_arg`, `cplx_conj`, `cplx_exp`, `cplx_sqrt`), `result_info` (`time_convention`, `Q`, `n_g`, `multiplicity`, `degeneracy_groups`, `ports.s21_db`), and `mesh_build` (`estimated_dofs` warning above `100_000` DOFs).

---

## 3. Hard Incompatibilities & Verified Guardrails

1. **`set_mesh` range validation (Rule 1, `accuracy_features_e2e.rs`):** `quarter_point_xi` must be in `[0.25, 0.50]`, `singular_edges` in `{"none", "quarter_point", null}`, `adapt_grade > 0`, `adapt_max_cells >= 1` (`Error::Invalid` otherwise).
2. **Thick sheets auto-skip QP (Rule 2):** `singular_edges="quarter_point"` is automatically skipped on `add_sheet(thickness > 0)` because conformal thick slabs have resolved 90° corners (`has_qp() == false`).
3. **Prager–Synge exclusions (Rule 3):** `flux_bounds != "none"` is **forbidden** with `singular_edges="quarter_point"` OR non-zero `rho_v` (`Error::Invalid`).
4. **QP + curved ordering (Rule 4):** `curved=True` + `singular_edges="quarter_point"` composes cleanly on zero-thickness circular/elliptical sheets without Jacobian inversion.
5. **`planar_bem` boundaries (Rule 5):** Supports `freq` + `tan_delta`, but **rejects** `thickness > 0`, `flux_bounds != "none"`, `far_field`, and `FR-11` `metal_thickness_m` (`Error::Unsupported` / `Error::Invalid`).
6. **No QP on `FR-11` or 3D `tls_participation`:** Quarter-point singular rim Jacobians distort the $I_{\text{edge}}$ volume-collar integral; always set `singular_edges="none"` (and `save_fields=True`) for `FR-11` or 3D zero-thickness TLS.
7. **Transient heat open-boundary guard (`open_boundaries_ie.rs`):** `dfs::heat_transient` **rejects** `infinite_element` and `far_field` because coordinate stretching distorts $\rho c_p \det J$. Pad the domain with unstretched geometrically graded diffusion layers of depth $d = \sqrt{4 D_{\max} t_{\text{end}} \ln(1/R_0)}$.
8. **Planar 3D cQED `ems::cavity` meshing discipline:** Keep **`z_coarsen=False`**, **omit `gap_cells`**, enforce a **$\ge 30\,\mu\text{m}$ unrefined exclusion box** around `rank1` `lumped_port`/`lumped_jj` sheets (prevents `krylov_schur` stall), and pin **`dz_min`** (`dz_pin` $\sim 3\text{–}5\,\mu\text{m}$), `max_z_slabs`, and `max_cells`.
9. **cQED `chi_matrix_Hz` factor-of-2 convention:** Both `epr` and `hamiltonian` report the **FULL** dispersive shift $\chi_{mn} = (E_{11} - E_0) - f_{01,m} - f_{01,n}$ (equal to $2\chi_{\text{half}}$ in papers writing $\hat{H}/\hbar = \chi_{\text{half}} \hat{a}^\dagger \hat{a} \hat{\sigma}_z$).
10. **Optical mode & Brillouin guards:**
    - Lossy materials in `ems::modes` require `add_pml` + `add_pml_conditions` (real solver refuses lossy media); for radiating gratings or low-$Q$ QNMs size oxide padding $\ge 2\,\mu\text{m}$ and PML $\ge 1\,\mu\text{m}$ with $\ge 6$ layers (`check_project` warns if a PML is within $0.8\lambda_0$).
    - `overlap_beam` `P_field_w` is $\tfrac{1}{2}\operatorname{Re}\int (\mathbf{E}\times\mathbf{H}^*)\cdot\hat{n}\,\mathrm{d}A$ for a $1\,\text{W}$ waveport (`eta * P_field_w` is total coupling efficiency).
    - `analyse("optomechanics")` `optical_mode`/`stokes_mode`/`mechanical_mode` are **1-based** (`0` is rejected), whereas `*_mode_index` are **0-based**. Rigid-body modes ($\le 1\,\text{kHz}$) are filtered automatically (or use `sms` `min_freq_hz`).
    - Anisotropic tensor permittivity crystals refuse `confinement(weight="eps_r")`; use `integrate` with the explicit `Re(E* . eps E)` contraction.
    - Non-reciprocal/gyrotropic or tilted-crystal BSBS refuses single-solve `scattering="backward"`; solve backward Stokes with `n_target < 0`, call `stash_result`, and pass `stokes_slot`.
11. **Curved geometry & 3D memory discipline:** `set_mesh(curved=True)` applies quadratic geometry to 2D curved arcs (`ems`, `dfs`, `sms`), 2D-to-3D swept cross-sections (`ems::cavity`), and 3D `ems::cavity`, `dfs`, and `sheet3d`. For 3D `sms::eigenfrequency`, direct shift-invert uses $\sim 80\,\text{kB/DOF}$ — use mirror `symmetry` BCs (`"even"`/`"odd"`) or switch `solver="amg_lobpcg"` / `"mixed_fp32"`.
12. **Windows CLI & sandbox guardrails:** `nyx.exe` is a Windows GUI-subsystem binary (ADR 123) — invoke via Python `subprocess.run(..., capture_output=True)` instead of shell `>` piping; `path_guard` restricts all script file I/O inside the active workspace directory. Pass `--param KEY=VALUE` / `--params JSON` on `nyx run FILE.nys`.
13. **Convergence discipline:** Inspect `mesh_build()` `cost` and `estimated_dofs` before solving, run `convergence_check(physics=..., dry_run=True)` first (an adaptive 2D mesh at `factor=0.6` grows $6\text{–}8\times$), and keep `scale_sizes=True` (default) when validating with `convergence_check(tolerance=...)`.

---

## 4. Structured Resources & Workflow Discipline

- **Machine-readable single source of truth (agents & future visual selector UI):** Load [resources/solver_matrix.json](resources/solver_matrix.json) for the interactive `decision_tree` DAG, all **28 structured recipes** (covering all `nyx` studies, thermoelastic damping, magnetodynamics, and flagship multiphysics/optimization workflows), all **14 structured `incompatibilities`**, and the complete directed **`couplings`** table.
- **Verified `.nys` starter skeletons (`nyx check` passing):** Start from [references/recipes.md](references/recipes.md) for copy-paste-ready `.nys` templates covering cQED P2 QP electrostatics, no-QP `FR-11`/3D TLS, planar 3D `ems::cavity` + `craig_bampton`, 2D SOI waveguide + PML + `polarization`, 2D BSBS `optomechanics`, and two-way Anderson electrothermal coupling.
- **Verification before quoting:**
  1. Run `script_check` / `nyx check` on every new script before launching solves.
  2. Never quote `stale: true` results or `noise` imaginary parts on lossless tilted crystals.
  3. Confirm physical mode class via `analyse("polarization")`, `layer fraction N`, or `share in <region> N`.
  4. Always report geometry, materials, mesh size, frequency/wavelength, and convergence status (`validated` tier / GCI / Prager–Synge bracket) alongside quoted numbers.

---

## 5. Choosing `.nys` / `nyx-mcp` vs External Python (`nyx.Session`)

Route workflows to the lightest interface that keeps geometry, materials, and solvers warm in memory:

- **Use `nyx-mcp` (`script_run` / `script_check` / `.nys`) when:**
  - Operating inside an interactive AI-agent session, desktop workflow dashboard, or standalone `.nys` CLI run (`nyx check` / `nyx run`).
  - Only `nyx`'s built-in reductions, analyses, and mode figures (`figure`) are needed — no external Python libraries (`numpy`, `scipy`, `torch`) required.
- **Use External Python (`nyx.Session` over `nyx-mcp --rpc` or `nyx rpc`, from `python/` / `nyx-photonics`) when:**
  - Coupling `nyx` with external Python packages (`numpy`, `scipy`, `torch`, `jax`, `gdsfactory`), Jupyter notebooks, or custom outer optimization/ML loops.
  - Extracting dense spatial fields without writing temporary HDF5 files: pass `slice_grid` in `post_analyses` or call `slice_grid_array`, `field_array`, and `mesh_points` directly over the stdio binary-array stream.
  - Running multi-iteration sweeps or optimizations: always hold one `with nyx.Session(...) as s:` (with `s.ephemeral_loop()` for scratch sweeps) so the host engine AND its persistent `--worker-loop` child worker keep materials, cached meshes, and `femcore` symbolic factorizations warm across calls — **never** shell out `nyx --batch` inside a loop.
  - Pass `wait=False` on `solve_run`, `sensitivity_run`, `optimize_run`, `mesh_build`, or `convergence_check` and monitor/abort cleanly with `job_status`, `job_wait`, or `job_cancel`; regenerate IDE stubs anytime via `nyx api stubs --client`.
