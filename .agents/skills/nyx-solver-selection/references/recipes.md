# `nyx 0.5.0` Verified `.nys` Starter Recipes

Every code block below is verified against `nyx.exe check` (`exit 0`), uses strict SI units (`m`, `Hz`, `K`, `W`, `F`, `H`, `Ohm`), and encodes the solver-selection guardrails from `SKILL.md` and `resources/solver_matrix.json`.

---

## Recipe 1: Planar cQED Electrostatics (`P2` Quarter-Point + `far_field`)

High-accuracy single-grid Maxwell capacitance matrix ($C_{ij}$) and qubit charging energy ($E_C$) on a 3D planar chip stack (`volumetric_fem`, `order=2`, `singular_edges="quarter_point"`, `corner_grading=True`, `far_field(order=2)`). Do **not** combine `quarter_point` with `FR-11` `metal_thickness_m`, 3D `tls_participation`, or `flux_bounds`.

```python
nyx.project_new(dim=3, title="cQED Planar P2 QP Electrostatics")

nyx.add_polygons(
    name="pad1_poly",
    polygons=[[[-60e-6, -35e-6], [-10e-6, -35e-6], [-10e-6, 35e-6], [-60e-6, 35e-6]]],
)
nyx.add_polygons(
    name="pad2_poly",
    polygons=[[[10e-6, -35e-6], [60e-6, -35e-6], [60e-6, 35e-6], [10e-6, 35e-6]]],
)
nyx.add_sheet(name="pad1", input="pad1_poly", z=0.0)
nyx.add_sheet(name="pad2", input="pad2_poly", z=0.0)
nyx.add_chip_stack(
    lateral_pad=120e-6,
    t_sub=150e-6,
    h_vac_top=150e-6,
    h_vac_bot=0.0,
)

nyx.add_size(sel="pad1:edge", h=8e-6)
nyx.add_size(sel="pad2:edge", h=8e-6)
nyx.set_mesh(
    h=36e-6,
    singular_edges="quarter_point",
    quarter_point_xi=0.25,
    corner_grading=True,
    gap_cells=1.05,
    z_coarsen=False,
)

nyx.add_physics(
    physics="dfs",
    study="electrostatic",
    order=2,
    study_params={"formulation": "volumetric_fem", "singular_edges": "quarter_point"},
)
nyx.set_physics_params(physics="dfs", params={"solver": "auto", "amg_line_smooth": True, "tol": 1e-10})
nyx.set_material(physics="dfs", region="Si", material={"eps_r": 11.45})
nyx.set_material(physics="dfs", region="VacTop", material={"eps_r": 1.0})

nyx.add_condition(physics="dfs", on="pad1", kind="terminal", params={"name": "c1"})
nyx.add_condition(physics="dfs", on="pad2", kind="terminal", params={"name": "c2"})
nyx.add_condition(physics="dfs", on="outer", kind="far_field", params={"order": 2})

cost = nyx.mesh_build()
nyx.solve_run(physics="dfs")
cap = nyx.analyse(
    analysis="capacitance_matrix",
    physics="dfs",
    params={"qubits": [{"name": "Q1", "pads": ["c1", "c2"], "E_J_Hz": 15e9}]},
)
print("mesh_cost:", cost, "cap:", cap)
```

---

## Recipe 2: Planar cQED Finite-Thickness `FR-11` + 3D TLS Participation (No QP)

Computes matched-asymptotic finite-metal-thickness capacitance (`metal_thickness_m`) and 3D `MA`/`MS`/`SA` dielectric TLS loss participation (`tls_participation`). Keeps **`singular_edges="none"`** and **`save_fields=True`** so the $I_{\text{edge}}$ volume collar is strictly undistorted.

```python
nyx.project_new(dim=3, title="cQED FR-11 Thickness and 3D TLS (No QP)")

nyx.add_polygons(
    name="gnd_poly",
    polygons=[[[-160e-6, -160e-6], [160e-6, -160e-6], [160e-6, 160e-6], [-160e-6, 160e-6]]],
    holes=[[[-110e-6, -80e-6], [110e-6, -80e-6], [110e-6, 80e-6], [-110e-6, 80e-6]]],
)
nyx.add_polygons(
    name="q1_poly",
    polygons=[[[-85e-6, -45e-6], [-12e-6, -45e-6], [-12e-6, 45e-6], [-85e-6, 45e-6]]],
)
nyx.add_polygons(
    name="q2_poly",
    polygons=[[[12e-6, -45e-6], [85e-6, -45e-6], [85e-6, 45e-6], [12e-6, 45e-6]]],
)
nyx.add_sheet(name="gnd", input="gnd_poly", z=0.0)
nyx.add_sheet(name="q1", input="q1_poly", z=0.0)
nyx.add_sheet(name="q2", input="q2_poly", z=0.0)
nyx.add_chip_stack(
    bbox=[-180e-6, -180e-6, 180e-6, 180e-6],
    t_sub=120e-6,
    h_vac_top=120e-6,
    h_vac_bot=0.0,
)

nyx.add_size(sel="q1:edge", h=10e-6)
nyx.add_size(sel="q2:edge", h=10e-6)
nyx.set_mesh(
    h=38e-6,
    singular_edges="none",
    gap_cells=1.05,
    z_coarsen=False,
)

nyx.add_physics(
    physics="dfs",
    study="electrostatic",
    order=2,
    study_params={"formulation": "volumetric_fem", "singular_edges": "none"},
)
nyx.set_material(physics="dfs", region="Si", material="silicon_4k")
nyx.set_material(physics="dfs", region="VacTop", material={"eps_r": 1.0})

nyx.add_condition(physics="dfs", on="gnd", kind="terminal", params={"name": "gnd"})
nyx.add_condition(physics="dfs", on="q1", kind="terminal", params={"name": "q1"})
nyx.add_condition(physics="dfs", on="q2", kind="terminal", params={"name": "q2"})
nyx.add_condition(physics="dfs", on="outer", kind="far_field", params={"order": 2})

nyx.solve_run(physics="dfs", save_fields=True)
cap_fr11 = nyx.analyse(
    analysis="capacitance_matrix",
    physics="dfs",
    params={
        "ground": "gnd",
        "metal_thickness_m": 200e-9,
        "qubits": [{"name": "Q", "pads": ["q1", "q2"], "E_J_Hz": 16e9}],
    },
)
tls = nyx.analyse(
    analysis="tls_participation",
    physics="dfs",
    params={"trench_depth_m": 0.0},
)
print("cap_fr11:", cap_fr11, "tls:", tls)
```

---

## Recipe 3: Planar 3D cQED `ems::cavity` + `lumped_jj` + `craig_bampton`

Full-wave 3D superconducting transmon + readout port eigenmode solve with `lumped_jj`, passive `lumped_port` (`complex_damping=False` for real eigensolve + QEP damping in `network`), `surface_impedance` (`lossless=True`), `z_coarsen=False`, no `gap_cells`, unrefined port/JJ exclusion, and `craig_bampton` quantization. Remember `chi_matrix_Hz` is the **full** dispersive shift ($2\chi_{\text{half}}$).

```python
nyx.project_new(dim=3, title="Planar 3D cQED Cavity + Craig-Bampton")

nyx.add_polygons(
    name="gnd_poly",
    polygons=[[[-400e-6, -400e-6], [400e-6, -400e-6], [400e-6, 400e-6], [-400e-6, 400e-6]]],
    holes=[[[-220e-6, -180e-6], [220e-6, -180e-6], [220e-6, 180e-6], [-220e-6, 180e-6]]],
)
nyx.add_polygons(
    name="pad_l_poly",
    polygons=[[[-150e-6, -80e-6], [-15e-6, -80e-6], [-15e-6, 80e-6], [-150e-6, 80e-6]]],
)
nyx.add_polygons(
    name="pad_r_poly",
    polygons=[[[15e-6, -80e-6], [150e-6, -80e-6], [150e-6, 80e-6], [15e-6, 80e-6]]],
)
nyx.add_polygons(
    name="jj_poly",
    polygons=[[[-15e-6, -10e-6], [15e-6, -10e-6], [15e-6, 10e-6], [-15e-6, 10e-6]]],
)
nyx.add_polygons(
    name="port_poly",
    polygons=[[[150e-6, -10e-6], [220e-6, -10e-6], [220e-6, 10e-6], [150e-6, 10e-6]]],
)

nyx.add_sheet(name="gnd", input="gnd_poly", z=0.0)
nyx.add_sheet(name="pad_l", input="pad_l_poly", z=0.0)
nyx.add_sheet(name="pad_r", input="pad_r_poly", z=0.0)
nyx.add_sheet(name="jj", input="jj_poly", z=0.0)
nyx.add_sheet(name="port_out", input="port_poly", z=0.0)
nyx.add_chip_stack(
    bbox=[-450e-6, -450e-6, 450e-6, 450e-6],
    t_sub=350e-6,
    h_vac_top=450e-6,
    h_vac_bot=0.0,
)

# Planar cQED EM discipline: NO gap_cells, z_coarsen=False, pin dz_min & max_z_slabs,
# and do NOT place add_size rules within 30 um of rank1 lumped_jj / lumped_port sheets.
nyx.set_mesh(
    h=65e-6,
    z_coarsen=False,
    dz_min=4e-6,
    z_growth_ratio=2.35,
    max_z_slabs=12,
    max_cells=450000,
)

nyx.add_physics(
    physics="ems",
    study="cavity",
    order=1,
    study_params={"f_search": 5.0e9, "n_modes": 4},
)
nyx.set_material(physics="ems", region="Si", material={"eps_r": 11.45})
nyx.set_material(physics="ems", region="VacTop", material={"eps_r": 1.0})

nyx.add_condition(physics="ems", on="gnd", kind="pec")
nyx.add_condition(
    physics="ems",
    on="pad_l",
    kind="surface_impedance",
    params={"material": "aluminium_sc_emft", "thickness": 100e-9, "lossless": True},
)
nyx.add_condition(
    physics="ems",
    on="pad_r",
    kind="surface_impedance",
    params={"material": "aluminium_sc_emft", "thickness": 100e-9, "lossless": True},
)
nyx.add_condition(
    physics="ems",
    on="jj",
    kind="lumped_jj",
    params={"name": "Q1", "E_j_Hz": 15e9, "C_j": 2e-15, "direction": [1.0, 0.0, 0.0]},
)
nyx.add_condition(
    physics="ems",
    on="port_out",
    kind="lumped_port",
    params={"name": "P1", "Z_0": 50.0, "complex_damping": False, "direction": [1.0, 0.0, 0.0]},
)

nyx.solve_run(physics="ems")
epr = nyx.analyse(analysis="epr", physics="ems")
ham = nyx.analyse(
    analysis="hamiltonian",
    physics="ems",
    params={"basis": "craig_bampton", "fock_trunc": 6},
)
net = nyx.analyse(analysis="network", physics="ems")
print("epr:", epr, "ham:", ham, "net:", net)
```

---

## Recipe 4: 2D SOI Waveguide Mode + Structured PML + `polarization`

Canonical 2D `(x, z)` cross-section guided-mode solve at $\lambda_0 = 1550\,\text{nm}$ ($f = 193.4\,\text{THz}$) with structured PML, `physics_sizing`, `polarization` classification, and a `dry_run=True` mesh convergence preview before full verification.

```python
nyx.project_new(dim=2, title="2D SOI Wire + PML + Polarization")
nyx.set_param(name="w", value=500e-9)
nyx.set_param(name="h_core", value=220e-9)

nyx.add_rect(name="clad", min=[-2.0e-6, -2.0e-6], max=[2.0e-6, 2.0e-6])
nyx.add_rect(name="box", min=[-2.0e-6, -2.0e-6], max=[2.0e-6, 0.0])
nyx.add_rect(name="core", min=["-w/2", 0.0], max=["w/2", "h_core"])
nyx.add_rect(name="win", min=[-1.5e-6, -1.5e-6], max=[1.5e-6, 1.5e-6])
nyx.add_overlay(
    regions=[
        {"name": "Air", "input": "clad"},
        {"name": "BOX", "input": "box"},
        {"name": "Si", "input": "core"},
    ]
)
nyx.add_pml(window="win", thickness=0.5e-6, layers=6)

nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={"freq": 193.4e12, "n_target": 2.6, "n_modes": 4},
)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="BOX*", material="silica")
nyx.set_material(physics="ems", region="Air*", material={"eps_r": 1.0})
nyx.add_pml_conditions(physics="ems", auto_scale=True)

nyx.set_mesh(h=2.0e-7, adapt_scale=0.6, physics_sizing=True, points_per_wavelength=6, pml_mode="auto")
cost = nyx.mesh_build()
nyx.solve_run(physics="ems")

pol = nyx.analyse(analysis="polarization", physics="ems")
preview = nyx.convergence_check(physics="ems", factor=0.7, scale_sizes=True, dry_run=True)
print("cost:", cost, "polarization:", pol, "conv_preview:", preview)
```

---

## Recipe 5: 2D Waveguide Backward Brillouin Scattering (BSBS) with Cross-Mesh `sms`

Pairs `ems::modes` (full core + air cladding; forward pump + explicit backward Stokes via `n_target < 0` and `stash_result`) with `sms::modes` restricted solely to the solid silicon core via per-physics `set_mesh(physics="sms", active_domains=["Si"])` and acoustic wavevector $q = \beta_p - \beta_s \approx 2\beta_p$, then evaluates `analyse("optomechanics")`.

```python
nyx.project_new(dim=2, title="2D Suspended Si Waveguide BSBS")
f_opt = 193.4e12
c0 = 299792458.0
k0 = 2.0 * 3.141592653589793 * f_opt / c0

nyx.add_rect(name="air_box", min=[-1.5e-6, -1.5e-6], max=[1.5e-6, 1.5e-6])
nyx.add_rect(name="si_core", min=[-225e-9, -110e-9], max=[225e-9, 110e-9])
nyx.add_overlay(
    regions=[
        {"name": "Air", "input": "air_box"},
        {"name": "Si", "input": "si_core"},
    ]
)

# 1. Optical forward pump (ems::modes, full core + air mesh)
nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={"freq": f_opt, "n_target": 2.5, "n_modes": 2},
)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="Air", material={"eps_r": 1.0})
nyx.set_mesh(h=1.2e-7, adapt_scale=0.6, physics_sizing=True)
nyx.solve_run(physics="ems")
n_pump = nyx.result_info(physics="ems")[0]["solutions"][0]["eigenvalue"][0]
nyx.stash_result(physics="ems", name="pump")

# 2. Optical backward Stokes (n_target < 0, works even for non-reciprocal / tilted crystals)
nyx.set_study(
    physics="ems",
    kind="modes",
    order=2,
    params={"freq": f_opt, "n_target": -abs(n_pump), "n_modes": 2},
)
nyx.solve_run(physics="ems")
nyx.stash_result(physics="ems", name="stokes")

# 3. Mechanical acoustic mode on solid core ONLY (cross-mesh active_domains=["Si"])
q_bsbs = 2.0 * k0 * abs(n_pump)
nyx.add_physics(
    physics="sms",
    study="modes",
    order=2,
    study_params={"wavevector": q_bsbs, "f_search": 12e9, "n_modes": 6},
)
nyx.set_material(physics="sms", region="Si", material="silicon")
nyx.set_mesh(physics="sms", h=4.0e-8, active_domains=["Si"])
nyx.solve_run(physics="sms")

# 4. Photoelastic + moving-boundary BSBS gain extraction
sbs = nyx.analyse(
    analysis="optomechanics",
    physics="ems",
    params={
        "optical_physics": "ems",
        "mechanical_physics": "sms",
        "optical_slot": "pump",
        "stokes_slot": "stokes",
        "optical_mode_index": 0,
        "stokes_mode_index": 0,
        "mechanical_mode_index": 0,
        "scattering": "backward",
        "q_mech": 1000.0,
    },
)
print("BSBS_report:", sbs)
```

---

## Recipe 6: Two-Way Anderson Electrothermal Loop (`conduction <-> heat_stationary`)

Self-consistent electrothermal heater where DC Ohmic conduction (`dfs::conduction`, configured via `set_coupled_loop(auxiliary=...)`) exports conservative `Q_joule` (`heat_source`) to `dfs::heat_stationary`, which feeds temperature `dfs.T` back into $\sigma(T)$ until $\|T^{k+1} - T^k\|_\infty / \max(1, \|T^k\|_\infty) \le 10^{-6}$.

```python
nyx.project_new(dim=2, title="Electrothermal Anderson Coupled Loop")

nyx.add_rect(name="sub", min=[-10e-6, -5e-6], max=[10e-6, 0.0])
nyx.add_rect(name="heater", min=[-4e-6, 0.0], max=[4e-6, 1e-6])
nyx.add_overlay(
    regions=[
        {"name": "Sub", "input": "sub"},
        {"name": "Heater", "input": "heater"},
    ]
)

nyx.add_physics(physics="dfs", study="heat_stationary", order=2)
nyx.set_material(physics="dfs", region="Sub", material={"k": 1.4})
nyx.set_material(physics="dfs", region="Heater", material={"k": 20.0, "sigma": 1.0e6})
nyx.add_condition(physics="dfs", on="sub.bottom", kind="temperature", params={"value": 293.15})
nyx.add_condition(physics="dfs", on="heater.top", kind="convection", params={"h": 25.0, "t_ext": 293.15})

# Auxiliary dfs::conduction problem for intra-physics V <-> T Anderson coupling
aux_conduction = {
    "format": 1,
    "physics": "dfs",
    "order": 2,
    "study": {"kind": "conduction", "params": {}},
    "materials": [
        {"region": "Sub", "material": {"sigma": 1.0e-6}},
        {"region": "Heater", "material": {"sigma": 1.0e6}},
    ],
    "bcs": [
        {"on": "heater.left", "kind": "voltage", "params": {"value": 1.5}},
        {"on": "heater.right", "kind": "ground", "params": {}},
    ],
    "params": {"solver": "auto", "tol": 1e-10},
}
nyx.set_coupled_loop(
    enabled=True,
    anderson_m=5,
    max_iters=25,
    rtol=1e-6,
    source_scale=1.0,
    auxiliary=aux_conduction,
)

nyx.set_mesh(h=0.5e-6)
nyx.solve_run(physics="dfs")
t_peak = nyx.extremum(physics="dfs", expr="T", op="max")
print("peak_T_K:", t_peak)
```
