Optical modes of a 2D cross-section (x-z plane; the mode travels along y) with physics ems, study "modes".

- Study parameters: freq (Hz; c / wavelength), n_target (put just below the highest core index, ~2.8-3.0 for Si/SiO2), n_modes (keep small; cladding modes are slow), evanescent.
- Materials load at c / freq: set_material {physics:"ems", region:"Si", material:"silicon"}. Lossy/gyrotropic/tilted crystals use add_pml or complex mode solver.
- Outer boundary is PEC unless add_pml is present; keep cladding >= 1 um from core.
- Mesh: h ~ 0.1 um, adapt_scale 0.4 resolves a 500 x 300 nm Si wire; set_mesh {physics_sizing:true} sizes by wavelength in each material.
- result_info: eigenvalue [re, im] = effective index; loss (dB/cm) = 8.686 * k0 * Im(neff) / 100. `time_convention` exp(+j omega t) (Im > 0 decays), `Q`, `n_g`, `multiplicity`, `degeneracy_groups`, `ports.s21_db`.
- analyse {analysis:"polarization", physics:"ems"}: quasi-TE/TM/hybrid, `te_fraction`, `dop`, degenerate `groups`, `axisymmetric_class`.
- Photon/nonlinear/isolator analyses: `thermo_optic` (`dn_eff_dT_per_k`, `n_g`), `mode_volume` (`v_eff_m3`, `a_eff_m2`), `farfield` (`Q_rad_flux`), `overlap_beam` (eff `eta * P_field_w`), `chi2_overlap` (`fundamental_slot`, `harmonic_slot`, QPM `eta_qpm_pct_per_w_cm2`, `gvm_fs_per_mm`), `eo_vpi` (`mode_slot`, `dc_slot`/`dc_physics`, `v_pi_l_push_pull_v_cm`), `nrps` (`fwd_slot`, `bwd_slot`, `delta_beta_rad_per_m`, `l_pi_half_m`, `isolation_push_pull_db`).
- EME & stashing: `eme_sweep` sweeps `length`/`periodicity`/`modes` on cached EME data (`compute_peaks`, `include_s_matrix: false`). Use `stash_result` to save modal solves (`` `slot:field` `` / `` `slot:sol:field` `` in formulas and `material("slot:eps_r")` work in `integrate`, `field_op`, `probe`).
- 2D bands: `bloch_bands` (TM/TE, `kx`, `kz`, `ky`, `k_path`, `v_g`); `cavity` `exclude_static=true` drops static modes; `curved=true` enables quadratic boundary cells.
- Reference (500 x 300 nm Si/SiO2, 1550 nm): TE0 ~ 2.67, TM0 ~ 2.33; target narrow n_target bands with n_modes 1-2 on rib/slab guides.
- Tensor permittivity: integrate Re(E* . eps E) explicitly with `eps_r_xx`..`eps_r_zz` rather than scalar `"eps_r"`.
