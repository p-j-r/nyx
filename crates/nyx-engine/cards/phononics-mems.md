Phononics, solid mechanics, MEMS, piezoelectric resonators & thermal coupling (`sms` and `dfs`).

Studies in `sms` (wafer frame: 2D is x-z cross-section, y out of plane; `plane="strain"` or `"stress"` with `thickness`)
- `static`: displacement `u`, `von Mises`, principal stress/strain (`fixed`, `load`, `thermal="uniform"|"imported"`, `infinite_element` for far-field 3D/2D).
- `eigenfrequency` (`n_modes`, `f_search`, `min_freq_hz`, `prestress=False`, `damping="auto"|"perturbative"|"full"|"off"`, `solver="auto"|"amg_lobpcg"|"mixed_fp32"`): complex `Q = Re(f)/(2 Im(f))`. Set `damping="off"` to skip `[viscoelastic]` loss (`silicon`). `prestress=True` adds Cauchy/`residual_stress` (`silicon_nitride`). Use `symmetry` (`"even"`/`"odd"`) to quarter symmetric OMC beams (3D direct solve uses ~80 kB/DOF).
- `axisymmetric_eigenfrequency`: `(r, z)` half-plane `x = r`, `azimuthal_order = m` (`exp(-j m theta)`), `layer fraction` and shares.
- `modes`: 2D `(x, z)` waveguide `(ux, uz, uy)` with `wavevector = q` along `+y`.
- `driven`: piezoelectric multi-port `Y`/`Z`/`S` sweep (`freqs_hz` or `f_min..f_max`, `prom_tol`, `solver="auto"|"direct"|"lblt"|"blr"`).

Boundary conditions, damping & coupling (`sms`)
- Mechanical: `fixed`, `load` (`traction`), `periodic` (`dest`, `phase`), `symmetry` (`"even"`/`"odd"`), `low_reflecting`, `pml` (`coord`, `profile`, `auto_scale`, `stabilization`). Electrical/Piezo (`piezoelectric="auto"|"on"|"off"`, `u_domains`): `ground`, `potential`, `surface_charge`, `floating_potential`, `terminal`, `conductor`.
- Optomechanics / surface tension: `analyse("optomechanics", ...)` takes 1-based `mechanical_mode` (`>=1`, or 0-based `*_mode_index`), `scan_modes=true`, `domain_materials`, and drops rigid modes `<= 1 kHz`; `m_eff_kg = int rho |u|^2 dV / max|u|^2` normalizes `x_zpf_m` and `g_0_hz`, waveguide `q = beta_p - beta_s` (`beta_s < 0` backward) sets `q_expected_rad_per_m` / `phase_matched`, and `frequency_matched` checks `|f_p - f_s| - f_m` against combined linewidth. Export `sms.S` (`static`/`driven`) into `ems` (`eigenfrequency`/`modes` skip unscaled eigenmode strain).
- Thermal -> structural: solve `dfs` `heat_stationary` (or `heat_transient` with `solver="adaptive"` / `"bdf2"` and optional `rad_emissivity`), then set `sms` `params={"thermal":"imported", "t_ref":293.15}` and wire `inputs={"temperature":"dfs:T"}` (or pass field handle via project coupling).
- Mesh sizing: `set_mesh(physics_sizing=True)` uses elastic wavelength `c_s / f` in `sms` domains; use `order=2` (`P2`/Serendipity) to avoid shear locking in thin beams and disks.
