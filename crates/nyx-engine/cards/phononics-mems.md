Phononics, solid mechanics, MEMS, piezoelectric resonators & thermal coupling (`sms` and `dfs`).

Studies in `sms` (wafer frame: 2D is x-z cross-section, y out of plane; `plane="strain"` or `"stress"` with `thickness`)
- `static`: displacement `u`, `von Mises`, principal stress/strain (`fixed`, `load`, `thermal="uniform"|"imported"`, `infinite_element` for far-field 3D/2D).
- `eigenfrequency` (`n_modes`, `f_search`, `prestress=False`): real modes, or complex `Q = Re(f)/(2 Im(f))` with `pml` / `low_reflecting` / material viscosity `eta`. Set `prestress=True` (with static loads, thermal expansion, or `residual_stress` tensor) to solve $(K + K_\sigma)\phi = \omega^2 M\phi$; compressive buckling reports `buckled_modes` and warning `prestressed_buckling`.
- `axisymmetric_eigenfrequency`: 2D half-plane `(r, z)` with `x = r`, `azimuthal_order = m` (`exp(-j m theta)`), scalar `layer fraction` and energy shares.
- `modes`: 2D `(x, z)` elastic waveguide dispersion (`wavevector = q` along `+y`), 3-component `(ux, uz, uy)` with lateral/vertical/longitudinal shares.
- `driven`: piezoelectric multi-port `Y`/`Z`/`S` sweep (`freqs_hz` or `f_min..f_max`, `prom_tol`, `solver="auto"|"direct"|"lblt"|"blr"`).

Boundary conditions & open domains (`sms`)
- Mechanical: `fixed` (`ux`, `uy`, `uz`), `load` (`traction=[fx,fy,fz]`), `periodic` (`dest`, `phase`), `low_reflecting` (dynamic radiation).
- PML (`eigenfrequency`/`axisymmetric_eigenfrequency`/`modes`): `add_condition(physics="sms", on=..., kind="pml", params={"coord":"cartesian"|"cylindrical"|"spherical", "profile":"kappa_polynomial"|"rational", "auto_scale":True, "stabilization":"auto"|"mpml"|"adiabatic"})`. `stabilization="auto"` activates M-PML when Christoffel check detects backward Lamb/anisotropic waves.
- Electrical / Piezo (`piezoelectric="auto"|"on"|"off"`, `u_domains` for air gaps): `ground`, `potential`, `surface_charge`, `floating_potential`, `terminal` (`name`, `Z_0`), domain `conductor` (`role="floating"|"ground"|"fixed"|"terminal"`).

Damping, quality factor & thermal-structural coupling
- Structural damping: scalar `eta` (`Pa*s`), anisotropic `[viscoelastic]` tensor, `pml` anchor loss (check `layer fraction N` < 0.05 to distinguish core modes from spurious PML modes), and `low_reflecting`.
- Optomechanics / surface tension: export `sms.u` / `sms.S` into `ems` (`photoelastic` moving-boundary & stress-optical overlap).
- Thermal -> structural: solve `dfs` `heat_stationary` (or `heat_transient` with `solver="adaptive"` / `"bdf2"` and optional `rad_emissivity`), then set `sms` `params={"thermal":"imported", "t_ref":293.15}` and wire `inputs={"temperature":"dfs:T"}` (or pass field handle via project coupling).
- Mesh sizing: `set_mesh(physics_sizing=True)` uses elastic wavelength `c_s / f` in `sms` domains; use `order=2` (`P2`/Serendipity) to avoid shear locking in thin beams and disks.
