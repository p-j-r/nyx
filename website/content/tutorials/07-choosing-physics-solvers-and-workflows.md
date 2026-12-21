+++
title = "Choosing Physics, Solvers, Meshes, and Post-Solve Analyses"
weight = 7
slug = "choosing-physics-solvers-and-workflows"
description = "A complete human-readable guide to picking the right physics, study, mesh profile, boundary conditions, and analysis across photonics, cQED, optomechanics, MEMS/piezoelectrics, thermal coupling, and adjoint optimization in nyx 0.3.1."

[extra]
kicker = "TUTORIAL 07 · SOLVER & WORKFLOW SELECTION"
tabs = "Geometry · Mesh · Physics · Study · Analysis"
commands = "add_physics · set_mesh · add_condition · set_coupled_loop · analyse"
math = true
+++

Tutorials 01 through 06 showed you how to draw a device, build a mesh, run a solve, and inspect fields. When you start a **new** simulation in `nyx`, however, the first design choice is rarely about clicking a button—it is picking the right `physics`, `study`, element order, mesh profile, boundary conditions (`bc_kinds`), and post-solve `analyse(...)` pipeline.

> **Version note (`v0.8.1`):** The worked plates below were captured on `nyx 0.3.1`; `v0.8.1` expands the catalog to **28 post-solve analyses** (`docs/api/analyse.md`) and adds `magnetodynamic`, `heat_harmonic`, and `planar_ie` studies (`nyx api list`).

This guide gives you a clear, human-readable map across all **20 core studies**, **12 core post-solve analyses** (expanded to 28 in `v0.8.1`), and flagship multiphysics and adjoint workflows in `nyx`. Every worked script and result plate below comes directly from live `nyx 0.3.1` solves, and every guardrail mirrors the machine-readable catalog used by `nyx` AI agents.

---

## 1. Three Questions First: Domain, Dimension, and Regime

Before writing a script or setting up the **Physics** and **Study** tabs, answer three quick questions about your device:

1. **What physical domain governs the observable?** `nyx 0.3.1` compiles three physics engines:
   - **`dfs` (Diffusion & Quasi-Statics):** electrostatics (`electrostatic`), steady DC conduction (`conduction`), stationary and transient heat transfer (`heat_stationary`, `heat_transient`), and magnetostatics (`magnetostatic`).
   - **`ems` (Electromagnetic Waves):** waveguide modes, axisymmetric whispering-gallery modes, 3D Bloch crystals, 3D cavities, eigenmode expansion (EME), driven frequency-domain scattering, nonlinear $\chi^{(2)}/\chi^{(3)}$ optics, and time-domain DGTD/FDTD.
   - **`sms` (Solid Mechanics & Piezoelectrics):** static elasticity, 3D/2D eigenfrequencies with anchor loss, axisymmetric vibrations, 2.5D elastic waveguides (SAW/Lamb), and driven piezoelectric resonators.
2. **What is the lowest accurate dimension?** Whenever a structure is uniform along its propagation axis (`+y`) or rotationally symmetric around an axis (`r = 0`), drop from 3D to a 2D cross-section (`dim=2`). You gain orders of magnitude in speed and mesh resolution with zero loss of physics.
3. **Which regime fits the question?** Ask whether you need a **discrete eigenmode** (resonant frequency, $n\_{\text{eff}}$, $Q$-factor), a **narrowband driven response** ($S$-parameters, admittance $Y(f)$), a **long propagation device** (EME), a **broadband pulse** (DGTD/FDTD), or a **coupled multiphysics / inverse-design loop**.

Two universal conventions hold across every command in `nyx`:

- **Strict SI units everywhere:** Pass metres (`m`), hertz (`Hz`), kelvin (`K`), watts (`W`), farads (`F`), henries (`H`), ohms (`Ohm`), pascals (`Pa`), and coulombs (`C`). Never pass unscaled `um`, `nm`, `GHz`, or `THz` numbers to the engine.
- **Wafer coordinate frame:** `x` is the lateral in-plane axis, **`+y` is the propagation axis** ($\exp(-j \beta y)$), and `z` is the wafer surface normal. All 2D cross-sections lie in the `(x, z)` plane—or `(r, z)` with `x = r >= 0` for axisymmetric studies—and solid mechanics stores strain/stress tensors in Voigt order `(x, z, y)`.

### 5-Domain Quick Decision Table

| Application Domain | Typical Physical Question | Primary `physics::study` | Default `order` | Post-Solve `analyse(...)` |
|---|---|---|---|---|
| **Integrated & Free-Space Photonics** | Guided modes, WGM disks, Bloch gratings, 3D cavities, long tapers/DBRs, multi-port S-params, nonlinear $\chi^{(2)}/\chi^{(3)}$, pulses | `ems::modes`, `axisymmetric_modes`, `bloch`, `cavity`, `eme`, `driven`, `nonlinear_modes`, `nonlinear_driven`, `dgtd`, `fdtd` | `2` (`1–2` for 3D `driven`) | `polarization`, `network`, `farfield`, `overlap_beam` |
| **Superconducting Qubits & cQED** | Pad capacitance $C\_{ij}$ & $E\_C$, kinetic inductance $L\_{ij}$, 3D cavity EPR, Craig-Bampton Hamiltonian, microwave $S\_{21}$/BBQ, TLS loss, UQ | `dfs::electrostatic`, `dfs::magnetostatic`, `ems::cavity`, `ems::driven` | `2` (`dfs`); `1` (planar 3D cQED `ems`) | `capacitance_matrix`, `inductance_matrix`, `epr`, `hamiltonian`, `network`, `tls_participation`, `uq_cqed` |
| **Optomechanics & Brillouin (SBS)** | Forward/backward SBS gain $G\_B$ in waveguides, WGM Brillouin ($m\_p - m\_s = M$), 3D OMC vacuum coupling $g\_0$ | `ems::modes` / `axisymmetric_modes` / `cavity` + `sms::modes` / `axisymmetric_eigenfrequency` / `eigenfrequency` | `2` | `optomechanics`, `polarization` |
| **Solid Mechanics, MEMS & Piezo** | Static warp/stress, PML anchor-loss $Q\_{\text{anchor}}$, Akhiezer $Q\_m$, SAW/Lamb dispersion, driven piezo mBVD circuit | `sms::static`, `eigenfrequency`, `axisymmetric_eigenfrequency`, `modes`, `driven` | `2` | `piezo_resonator`, `network` |
| **Thermal, Conduction, Multiphysics & Adjoint** | Steady/transient $T(x)$, Joule heating, two-way Anderson electrothermal/photothermal loops, one-way chains, shape/topology inverse design | `dfs::heat_stationary`, `heat_transient`, `conduction` + `set_coupled_loop` / `sensitivity_run` / `optimize_run` | `2` | `integrate`, `extremum`, `line_cut` (native reductions) |

---

## 2. Integrated & Free-Space Photonics (`ems`)

The electromagnetic wave engine (`ems`) offers **10 distinct studies** so you never have to force a 2D cross-section problem or a millimetre-long taper into a brute-force 3D tetrahedral solve:

- **`ems::modes` (`dim=2`, `order=2`):** Your starting point for any uniform waveguide cross-section in `(x, z)`—SOI silicon wires, SiN strips, etched ribs, slot guides, graphene `sheet_2d` modulators, or gyrotropic isolators. Provide `freq`, `n_target`, and `n_modes`. Add structured `add_pml` + `add_condition(kind="pml")` whenever you need bending/radiation loss or have lossy materials (`tan_delta > 0`). Pair with `analyse("polarization")` to classify quasi-TE vs quasi-TM modes and `analyse("overlap_beam")` for fibre coupling.
- **`ems::axisymmetric_modes` (`dim=2`, `order=2`):** Models circular microdisks, microrings, and bottle resonators on the 2D `(r, z)` half-plane (`x = r >= 0`). You specify the integer `azimuthal_order` $m$ and search frequency `f_search`, attach outward PML along `+r` and `±z`, and obtain complex whispering-gallery frequencies $f = f\_r + i f\_i$ and radiation $Q\_{\text{rad}} = f\_r / (2 f\_i)$ in seconds.
- **`ems::bloch` (`dim=3`, `order=2`):** Computes complex Bloch propagation constants ($n\_B$, loss $\alpha$, group index $n\_g$) at a fixed frequency on one 3D periodic unit cell (sub-wavelength gratings, leaky grating couplers) using `periodic` walls along `+y` and cladding `pml`.
- **`ems::cavity` (`dim=3`, `order=2`):** Finds resonant eigenmodes and $k$-point band diagrams of 3D photonic crystal cavities, optomechanical crystal (OMC) slabs, and Mie resonators. For planar `(x, y)` patterned wafer slabs, combine `set_mesh(sweep=[...], sweep_axis="Z")` conformal prisms with `curved=True` so circular holes and thin slots stay accurate.
- **`ems::eme` (`dim=3`, `order=2`):** FEM-native Eigenmode Expansion for long ($> 10\lambda$) devices propagating primarily along `+y`—adiabatic tapers, directional couplers, MMIs, waveguide bends (`bend_radius`), and $N$-period Bragg reflectors (`grid_kind="periodic_subgrid"`, `num_reps`) solved in $O(\log N)$ Redheffer star products. After one solve, `eme_sweep` scans segment lengths, period counts, or mode counts analytically in milliseconds.
- **`ems::driven` (`dim=3`, `order=1..2`):** General frequency-domain scattering for multi-port $S/Z/Y$ sweeps (accelerated by Hermite/Galerkin `PROM`), periodic diffraction gratings (`diffraction_port`), and scattered-field excitations (`plane_wave`, `gaussian_beam`, `astigmatic_gaussian_beam`, `thin_lens_beam`, `dipole`) with `farfield` radiation patterns and `overlap_beam`.
- **`ems::nonlinear_modes` (`dim=2`, `order=2`) & `ems::nonlinear_driven` (`dim=3`, `order=2`):** Uses Format-2 `[nonlinear]` material TOML blocks. Pick `nonlinear_modes` for 2D waveguide Kerr $\gamma$, $A\_{\text{eff}}$, two-photon absorption (TPA) figure of merit, and power-dependent $n\_{\text{eff}}(P)$. Pick `nonlinear_driven` for 3D $\chi^{(2)}$ quasi-phase-matched (QPM) SHG/SFG/DFG/OPA (`coupling="depleted"`) or $\chi^{(3)}$ Kerr optical bistability (`continuation="arclength"`).
- **`ems::dgtd` (`dim=2|3`, `order=2`):** Unstructured high-order Discontinuous Galerkin Time-Domain solver with power-of-two Local Time-Stepping (`time_stepper="lts"`, `max_lts_tiers=6`), Rankine-Hugoniot upwind flux, curved cells (`curved=True`), penetrable `sheet_2d` graphene jumps, opt-in `nonlinear=True`, and CPU/GPU backends. Ideal when tiny nanogaps sit inside a much larger curved structure.
- **`ems::fdtd` (`dim=2|3`):** Structured Cartesian Yee Finite-Difference Time-Domain solver with Farjadpour polarized subpixel averaging (`subpixel="polarized"`), Dey-Mittra conformal PEC (`conformal_pec=True`), FEM-seeded mode ports, Prony cavity `ResonanceFinder`, opt-in `nonlinear=True`, and CPU/GPU backends. Ideal for broadband spectra across many wavelengths in one run or large 3D volumes.

{% <callout title="Choosing a 3D EM Solver: cavity vs driven vs eme vs dgtd vs fdtd" kind="note"> %}
- Pick **`ems::cavity`** for closed or high-$Q$ resonators, photonic/OMC crystals, and superconducting qubits (it matches 2-port driven linewidth $\kappa$ to $< 0.3\%$ at roughly $10\times$ lower memory).
- Pick **`ems::driven`** for compact 3D multi-port circuits, diffraction gratings, beam/dipole scattering, `farfield`, and photothermal `ems.Q_opt`. Keep 3D P1 complex direct LU meshes at or below $200\text{k}$ tetrahedra, or select `solver="blr"` or `"ams_fgmres"`.
- Pick **`ems::eme`** whenever light propagates mostly along `+y` over more than $10\lambda$ (tapers, couplers, bends, $N$-period DBRs).
- Pick **`ems::dgtd`** for transient pulses on curved, unstructured meshes with multiscale nanogaps or 2D sheets (where LTS avoids global tiny time steps).
- Pick **`ems::fdtd`** for broadband multi-wavelength transmission/reflection sweeps in one run or large 3D Cartesian volumes.

**Exact analysis IDs:** Always pass `analysis="farfield"` (not `"far_field"`) and `analysis="overlap_beam"` (not `"beam_overlap"`) to `nyx.analyse(...)`.
{% </callout> %}

The script below reproduces **PLATE S1(a)**—a standard $500 \times 220\text{ nm}$ silicon-on-insulator (SOI) wire waveguide at $\lambda\_0 = 1550\text{ nm}$ ($f = 193.414\text{ THz}$) using `ems::modes` (`order=2`), automatic physics-aware meshing, Stokes `polarization` classification, and a native `nyx.figure` gallery render.

{% <gui_code id="t07-photonics" title="2D SOI Wire Waveguide (ems::modes + polarization + figure)" cli="nyx run soi_wire.nys --workspace ."> %}
1. Start a **2D** project in **Geometry**, add the cladding (`Air`), buried oxide (`BOX`), and `500 x 220 nm` silicon core (`Si`) rectangles, and combine them with an **Overlay** (last region wins).
2. In **Mesh**, add a local size rule `h = 35 nm` on `region(Si)` and turn on **Physics sizing** (`h = 180 nm`, `adapt_scale = 0.6`, `points_per_wavelength = 8`).
3. In **Physics** and **Study**, add `ems` with study **`modes`** (`order = 2`), set `freq = 193.414e12`, `n_target = 2.6`, and `n_modes = 2`, and assign `silicon`, `silica`, and air (`eps_r = 1.0`).
4. Click **Compute**, then open **Analysis -> Polarization** to verify the `TE0` and `TM0` mode classes and confinement shares.
---CODE---
nyx.project_new(dim=2, title="2D SOI Silicon Wire (500 x 220 nm)")
nyx.set_param(name="w", value=500e-9)
nyx.set_param(name="h_core", value=220e-9)

nyx.add_rect(name="clad", min=[-2.0e-6, -1.5e-6], max=[2.0e-6, 1.5e-6])
nyx.add_rect(name="box", min=[-2.0e-6, -1.5e-6], max=[2.0e-6, 0.0])
nyx.add_rect(name="core", min=["-w/2", 0.0], max=["w/2", "h_core"])
nyx.add_overlay(
    regions=[
        {"name": "Air", "input": "clad"},
        {"name": "BOX", "input": "box"},
        {"name": "Si", "input": "core"},
    ]
)

nyx.add_size(sel="region(Si)", h=35e-9)
nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={"freq": 193.414e12, "n_target": 2.6, "n_modes": 2},
)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="BOX", material="silica")
nyx.set_material(physics="ems", region="Air", material={"eps_r": 1.0})

nyx.set_mesh(h=1.8e-7, adapt_scale=0.6, physics_sizing=True, points_per_wavelength=8)
cost = nyx.mesh_build()
nyx.solve_run(physics="ems")
pol = nyx.analyse(analysis="polarization", physics="ems")
print("mesh_cost:", cost, "polarization:", pol)

nyx.figure(
    path="soi_modes.png",
    physics="ems",
    kind="gallery",
    columns=2,
    modes=[1, 2],
    window=[-0.65e-6, 0.65e-6, -0.45e-6, 0.67e-6],
    scale=3,
    panel_width=280,
)
{% </gui_code> %}

{{ <plate src="figures/tut07_photonics_solves.png" number="PLATE S1" alt="Live nyx 0.3.1 photonics solves: 2D SOI wire waveguide modes and 2D axisymmetric silicon microdisk WGM" caption="**(a)** `ems::modes` (`P2`, 4,862 triangles, 9,889 DOFs) on a `500 x 220 nm` SOI wire at `1550 nm`: quasi-TE₀ has `n_eff = 2.384053` (`TE = 97.9%`, `Si = 94.3%`, `n_g = 4.365`) and quasi-TM₀ has `n_eff = 1.581006` (`TM = 92.1%`, `Si = 54.9%`, `n_g = 3.484`). **(b)** `ems::axisymmetric_modes` (`P2`, `m = 30`, 10,272 cells with 840 outward PML quads, 76,517 DOFs) on an `R = 5 um`, `h = 220 nm` silicon microdisk: fundamental rim-confined `TM_{30,1}` sits at `199.276 THz` with radiation `Q_rad = 2.52e7`, `Disk = 77.8%`, and `PML = 3.3e-7`." meta="Photonics · ems::modes & ems::axisymmetric_modes" /> }}

---

## 3. Superconducting Qubits & cQED (`dfs` + `ems`)

Superconducting circuit design spans quasi-static capacitance/inductance extraction and full-wave 3D microwave quantization. On planar chips, the strongest workflow in `nyx 0.3.1` pairs **P2 electrostatics (`dfs::electrostatic`)** for narrow-gap pad and coupler capacitances with **3D full-wave `ems::cavity` or `ems::driven`** for resonator frequencies, external coupling $\kappa$, and circuit quantization.

### Picking the Right `dfs::electrostatic` Formulation

`dfs::electrostatic` supports four specialized modes—pick the one that matches your observable:

1. **Single-grid high-accuracy capacitance (`volumetric_fem`, `order=2`, `quarter_point`):** Turn on `singular_edges="quarter_point"` (`quarter_point_xi=0.25`), `corner_grading=True`, `gap_cells=1.05`, `z_coarsen=False`, and open-domain `far_field(order=2)` with `amg_line_smooth=True`. Moving mid-edge nodes to the quarter-point reproduces the exact $r^{-1/2}$ knife-edge charge singularity on zero-thickness superconducting pads, achieving $\sim 0.6\text{–}1.5\%$ median agreement with Ansys Q3D in a single solve.
2. **Finite metal thickness (`FR-11`) or 3D zero-thickness TLS (`singular_edges="none"`):** Whenever you pass `metal_thickness_m` into `capacitance_matrix` or run 3D `tls_participation`, **turn quarter-point shifting off (`singular_edges="none"`)** and pass `save_fields=True` to `solve_run`. Quarter-point Jacobians distort the edge-collar volume integral $I\_{\text{edge}}$. Alternatively, model thick metal and substrate trenches explicitly with conformal `add_sheet(thickness=..., etch_depth=...)`.
3. **Certified dual error bounds (`flux_bounds="midpoint"`):** When you need guaranteed mathematical brackets $[C\_{\text{low}}, C\_{\text{up}}]$ without manually running a second mesh, set `singular_edges="none"`, `adapt_passes=3`, `adapt_estimator="flux_jump_goal"`, and `flux_bounds="midpoint"`. This Prager–Synge complementary-energy estimator brackets $98.6\%$ of Q3D reference capacitances and outputs `E_C_low_Hz` and `E_C_up_Hz` directly.
4. **Narrow-gap ($< 3\,\mu\text{m}$) filleted IDCs or rapid screening (`planar_bem`, `order=1`):** Switch to `formulation="planar_bem"` with `richardson=True`. Because it discretizes only the 2D metal sheets inside an analytical layered Green's function, it avoids 3D Steiner locking on tiny fillet chords, runs up to $\sim 75\times$ faster for layout screening, and supports AC loss via `freq > 0` + `tan_delta`.

For AC quasi-static dielectric loss ($G\_{ij}(\omega)$ and $Q\_{\text{diel}}$) on lossy substrates, pass `study_params={"freq": f_hz}` to `dfs::electrostatic`. For geometric and thin-film kinetic inductance matrices ($L\_{ij}$), use **`dfs::magnetostatic` (`order=2`, `formulation="auto"`)** with `london_sheet`, `current_terminal`, `flux_loop`, and `far_field` or `infinite_element` open boundaries, followed by `analyse("inductance_matrix")`.

### 3D Full-Wave Quantization (`ems::cavity`, `ems::driven`, and `uq_cqed`)

- **`ems::cavity` (`order=1` on planar cQED stacks, `order=2` on smooth 3D enclosures):** Add `lumped_jj` for Josephson junctions, passive `lumped_port(complex_damping=False)` so the eigensolver stays real while `analyse("network")` computes exact `CircuitRom` QEP linewidth $\kappa$ and Purcell $T\_1$, and `surface_impedance(lossless=True)` for BCS superconducting films. Follow the planar cQED meshing discipline in Section 6 (`z_coarsen=False`, no `gap_cells`, $\ge 30\,\mu\text{m}$ unrefined exclusion around rank-1 ports/JJs, pinned `dz_min`).
- **Quantizing the circuit — `craig_bampton` vs `normal_fock`:** After `analyse("epr")`, call `analyse("hamiltonian", params={"basis": "craig_bampton"})` as your default. Craig-Bampton separates nonlinear junction ports from interior linear cavity modes in a bare $E\_L\text{–}E\_C$ or charge-periodic rotor basis, so it stays exact for Fluxonium at $\Phi\_{\text{ext}} = 0.5\Phi\_0$ (where linearized $\omega\_p^2 < 0$), DC-SQUID `squid_flux_sweep` curves (100 bias points in milliseconds), and strongly anharmonic circuits. Use `normal_fock` only as a fast cross-check on weakly anharmonic transmon–cavity systems.
- **Driven microwave sweeps (`ems::driven`, `order=1`):** Use `prom_tol=1e-3`, `max_hdm_solves=16`, and `waveport` or `lumped_port` to compute $S\_{21}(f)$, then call `analyse("network")` for Taubin resonator circle fits (`s21_fit`), Black-Box Quantization (`bbq_modes`), and Touchstone `.sNp` export.
- **Hybrid TLS and zero-solve UQ:** Pass `electrostatic_physics="dfs"` into `analyse("tls_participation")` for hybrid modal TLS loss, and call `analyse("uq_cqed")` for zero-solve ASME V&V 20 epistemic + aleatoric uncertainty propagation.

{% <gui_code id="t07-cqed" title="3D Planar Transmon Electrostatics (P2 Quarter-Point + far_field)" cli="nyx run cqed_es.nys --workspace ."> %}
1. Create a **3D** project in **Geometry**, define two `50 x 70 um` pads separated by a `20 um` gap with `add_polygons` + `add_sheet(z=0)`, and wrap them in a `150 um` silicon substrate + `150 um` vacuum top using **Chip Stack** (`lateral_pad = 120 um`).
2. In **Mesh**, refine both pad edges (`h = 10 um`) and enable **Quarter-point singular edges** (`xi = 0.25`), **Corner grading**, `gap_cells = 1.05`, and `z_coarsen = False` (`h = 42 um`).
3. In **Physics** and **Study**, add `dfs::electrostatic` (`order = 2`, `formulation = "volumetric_fem"`, `singular_edges = "quarter_point"`), assign `silicon_4k` and `VacTop` (`eps_r = 1.0`), attach `terminal` BCs (`c1`, `c2`) to the pads, and attach `far_field(order = 2)` to `outer`.
4. Click **Compute** (`save_fields = True`), then run **Analysis -> Capacitance Matrix** with qubit parameters (`E_J_Hz = 15e9`) to extract $C\_{ij}$, $C\_\Sigma$, $E\_C$, and $f\_{01}$.
---CODE---
nyx.project_new(dim=3, title="3D Planar Transmon Electrostatics (P2 Quarter-Point)")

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

nyx.add_size(sel="pad1:edge", h=10e-6)
nyx.add_size(sel="pad2:edge", h=10e-6)
nyx.set_mesh(
    h=42e-6,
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
nyx.set_material(physics="dfs", region="Si", material="silicon_4k")
nyx.set_material(physics="dfs", region="VacTop", material={"eps_r": 1.0})

nyx.add_condition(physics="dfs", on="pad1", kind="terminal", params={"name": "c1"})
nyx.add_condition(physics="dfs", on="pad2", kind="terminal", params={"name": "c2"})
nyx.add_condition(physics="dfs", on="outer", kind="far_field", params={"order": 2})

cost = nyx.mesh_build()
nyx.solve_run(physics="dfs", save_fields=True)
cap = nyx.analyse(
    analysis="capacitance_matrix",
    physics="dfs",
    params={"qubits": [{"name": "Q1", "pads": ["c1", "c2"], "E_J_Hz": 15.0e9}]},
)
print("mesh_cost:", cost, "cap:", cap)

nyx.figure(
    path="cqed_es_logE.png",
    physics="dfs",
    kind="slice3d",
    family="E",
    modes=[1],
    plane={"axis": "z", "at": 0.2e-6},
    expr="log10(abs(E))",
    window=[-110e-6, 110e-6, -90e-6, 90e-6],
    scale=3,
    panel_width=320,
)
{% </gui_code> %}

{{ <plate src="figures/tut07_cqed_solves.png" number="PLATE S2" alt="Live nyx 0.3.1 cQED solves: 3D planar transmon P2 quarter-point electrostatics and 3D rectangular PEC microwave cavity" caption="**(a)** `dfs::electrostatic` (`P2` `quarter_point` + `far_field(order=2)`, 129,600 tets, 177,775 DOFs) on dual `50 x 70 um` transmon pads (`20 um` gap, `silicon_4k`): `C_11 = 17.285 fF`, `C_m = 5.602 fF`, `C_Sigma = 11.441 fF`, `E_C = 1.6931 GHz` (`f_01 = 12.561 GHz` at `E_J = 15 GHz`), direct-Cholesky residual `res = 8.19e-20`. **(b)** `ems::cavity` (`P2` Nédélec, 5,952 tets, 41,714 DOFs, `5.69 s`) on a `30 x 22 x 10 mm` air-filled PEC box: `TE101 = 8.449199 GHz` (`+1.69 ppm` vs exact `8.449185 GHz`), `TE201 = 12.094923 GHz` (`+7.45 ppm`), and `TE102 = 14.514277 GHz` (`+13.31 ppm`)." meta="cQED & Microwave · dfs::electrostatic & ems::cavity" /> }}

---

## 4. Optomechanics, Brillouin Scattering & MEMS / Piezoelectrics (`sms` + `ems`)

Solid mechanics (`sms`) solves elastic and piezoelectric fields both standalone (MEMS resonators, SAW/Lamb waveguides, static stress) and paired with optical `ems` solves for radiation-pressure and Brillouin optomechanics.

### All Five `sms` Studies at a Glance

- **`sms::static` (`dim=2|3`, `order=2`):** Static deflection, stress, thermomechanical warping (`thermal="imported"` from `dfs::heat_stationary`), and static piezoelectric actuation (`piezoelectric="auto"`). Set `plane="strain"` or `"stress"` in 2D; attach `fixed`, `load`, `infinite_element`, and electrical `potential`/`ground`/`conductor` BCs.
- **`sms::eigenfrequency` (`dim=2|3`, `order=2`):** Structural and MEMS vibration modes in 2D or 3D. Attach structured curvilinear `pml` layers (`auto_scale=True`, `clamp_outer=True`) to extract anchor radiation loss via the signed complex quality factor $Q = \operatorname{Re} f / (2 \operatorname{Im} f)$, or enable viscoelastic material damping for Akhiezer $Q\_m$. Always inspect `layer_fraction` to confirm the mode is localized in the resonator rather than the PML.
- **`sms::axisymmetric_eigenfrequency` (`dim=2`, `order=2`):** Axisymmetric disk and ring vibration modes on the `(r, z)` half-plane (`x = r >= 0`) with integer `azimuthal_order` $M$, cylindrical PML anchor loss, and `6mm` piezoelectricity.
- **`sms::modes` (`dim=2`, `order=2`):** 2.5D elastic and piezoelectric waveguide modes on an `(x, z)` cross-section propagating along `+y` with prescribed acoustic wavevector `wavevector` $q$ ($\exp(-j q y)$). Use for surface acoustic waves (SAW), Lamb waves, and waveguide Brillouin acoustics.
- **`sms::driven` (`dim=2|3`, `order=2`):** Driven multi-port piezoelectric frequency sweeps (`piezoelectric="on"`, Hermite/Galerkin `prom_tol=1e-3`, `terminal` / `conductor(role="terminal")` + `ground`) outputting $Y/Z/S$ matrices. Pass the result to `analyse("piezo_resonator")` to fit the 6-parameter modified Butterworth–Van Dyke (mBVD) circuit ($k\_t^2$, $k\_{\text{eff}}^2$, $Q\_s$, $Q\_p$).

### Optomechanics & Brillouin Scattering Pipelines

Pair an optical solve (`ems`) and a mechanical solve (`sms`), then call `analyse("optomechanics", physics="ems", ...)` to integrate both the bulk photoelastic ($g\_{\text{PE}}$) and interface moving-boundary ($g\_{\text{MB}}$) couplings in Rust:

1. **2D waveguide FSBS & BSBS:** Run `ems::modes` (`n_target > 0`) for the optical pump, then `sms::modes` at $q \approx 0$ (`scattering="forward"`) or $q = \beta\_p - \beta\_s \approx 2\beta\_p$ (`scattering="backward"`). If your waveguide uses non-reciprocal/gyrotropic media or a tilted crystal axis where reciprocity breaks, also solve the backward Stokes mode explicitly with `n_target < 0`, call `stash_result(physics="ems", name="stokes")`, and pass `stokes_slot="stokes"`.
2. **2D axisymmetric WGM Brillouin:** Pair `ems::axisymmetric_modes` (`azimuthal_order=m_p`, optional stashed `m_s`) with `sms::axisymmetric_eigenfrequency` (`azimuthal_order=M` satisfying $m\_p - m\_s = M$) and pass `axisymmetric=True, check_phase_matching=True` for exact $2\pi r$ revolution weighting.
3. **3D optomechanical crystal (OMC) cavities:** Pair `ems::cavity` (`curved=True`) with `sms::eigenfrequency` on **`sweep_axis="Z"`** conformal prisms. Why `sweep_axis="Z"`? On planar wafer slabs with thin acute ($< 80\text{ nm}$) concave slots or snowflake notches, non-swept tetrahedral meshing rounds corners and softens mechanical frequencies by $\sim 15\%$, whereas Z-extruded prisms preserve the exact 2D CDT slot walls.

### Critical Distinction: `active_domains` vs `u_domains`

Never leave unmeshed-physics air or vacuum inside a solid-mechanics stiffness matrix, or the solver hits singular zero-frequency air modes:

- **Solid + air optical/Brillouin solves (`active_domains`):** Build one shared geometry containing both `Air` and `Si`, let `ems` mesh the full geometry, and give `sms` its own solid-only mesh via **`nyx.set_mesh(physics="sms", active_domains=["Si"], h=...)`**. `analyse("optomechanics")` transfers fields across the two meshes automatically by region name.
- **Air-embedded piezoelectrics (`u_domains`):** When electric fringe fields must solve in the surrounding air while only solid regions deform mechanically, keep `Air` in the `sms` mesh and set **`nyx.set_physics_params(physics="sms", params={"u_domains": ["Piezo", "Sub"]})`** so displacement `u` lives strictly on the solid subdomains.

{% <gui_code id="t07-bsbs" title="2D Suspended Silicon Nanowire Backward SBS (Cross-Mesh active_domains)" cli="nyx run bsbs_nanowire.nys --workspace ."> %}
1. Create a **2D** project in **Geometry** with a `3 x 3 um` air box (`Air`) overlaid by a `450 x 230 nm` silicon core (`Si`).
2. Add `ems::modes` (`order = 2`, `freq = 193.414e12`, `n_target = 2.3`, `n_modes = 2`) on the full `Air + Si` mesh (`h = 140 nm`, `region(Si)` refined to `30 nm`), and solve for the fundamental `TE0` pump mode (`n_eff = 2.278801`).
3. Add `sms::modes` (`order = 2`, `wavevector = 2 * (2*pi/lam0) * n_eff`, `f_search = 14e9`, `n_modes = 12`) and assign a **per-physics mesh** with `active_domains = ["Si"]` and `h = 20 nm` so air carries zero mechanical DOFs.
4. Solve `sms` and run **Analysis -> Optomechanics** (`scattering = "backward"`, `q_mech = 1000`) to extract `g_PE`, `g_MB`, `g_0`, and `G_B`.
---CODE---
import math

nyx.project_new(dim=2, title="2D Suspended Si Nanowire Backward SBS")

w_core = 450e-9
h_core = 230e-9
f_opt = 193.414e12
lam0 = 1550e-9

nyx.add_rect(name="air_box", min=[-1.5e-6, -1.5e-6], max=[1.5e-6, 1.5e-6])
nyx.add_rect(name="si_core", min=[-0.5 * w_core, -0.5 * h_core], max=[0.5 * w_core, 0.5 * h_core])
nyx.add_overlay(
    regions=[
        {"name": "Air", "input": "air_box"},
        {"name": "Si", "input": "si_core"},
    ]
)

# 1. Optical forward pump on full Air + Si mesh
nyx.add_size(sel="region(Si)", h=3.0e-8)
nyx.set_mesh(h=1.4e-7, adapt_scale=0.65, physics_sizing=True)
nyx.add_physics(
    physics="ems",
    study="modes",
    order=2,
    study_params={"freq": f_opt, "n_target": 2.3, "n_modes": 2},
)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="Air", material={"eps_r": 1.0})
nyx.solve_run(physics="ems")

n_eff = nyx.result_info(physics="ems")[0]["solutions"][0]["eigenvalue"][0]
q_bsbs = 2.0 * (2.0 * math.pi / lam0) * n_eff

# 2. Cross-mesh solid-only mechanical solve (active_domains=["Si"])
nyx.add_physics(
    physics="sms",
    study="modes",
    order=2,
    study_params={"wavevector": q_bsbs, "f_search": 14.0e9, "n_modes": 12},
)
nyx.set_material(physics="sms", region="Si", material="silicon")
nyx.set_mesh(physics="sms", active_domains=["Si"], h=2.0e-8)
nyx.solve_run(physics="sms")

# 3. Cross-mesh photoelastic + moving-boundary BSBS gain extraction
sbs = nyx.analyse(
    analysis="optomechanics",
    physics="ems",
    params={
        "optical_physics": "ems",
        "mechanical_physics": "sms",
        "optical_mode": 1,
        "mechanical_mode": 6,
        "scattering": "backward",
        "q_mech": 1000.0,
        "length_y_m": 1.0,
    },
)
print("BSBS_mode_6:", sbs)
{% </gui_code> %}

{{ <plate src="figures/tut07_optomech_mems_solves.png" number="PLATE S3" alt="Live nyx 0.3.1 optomechanics and MEMS solves: suspended Si nanowire backward SBS and silicon cantilever PML anchor loss" caption="**(a, b)** Cross-mesh backward SBS on a `450 x 230 nm` suspended Si nanowire at `1550 nm`: `ems::modes` (`4,109` Air+Si cells) gives `TE0 n_eff = 2.278801` (`95.3%` in Si, `q = 18.475 rad/um`), and solid-only `sms::modes` (`active_domains=['Si']`, `1,553` Si-only cells) finds Mode 6 at `f_m = 16.525 GHz` with constructive `g_PE = 470.37 Hz`, `g_MB = 147.97 Hz`, `g_0 = 618.33 Hz`, and `G_B = 1,094.89 W⁻¹m⁻¹` (`Q_m = 1000`). **(c)** `sms::eigenfrequency` (`P2` plane strain, `1,253` cells including `275` outward PML quads, `0.71 s`) on a `2 x 30 um` Si cantilever: `f_0 = 2.692 MHz`, `Q_anchor = 18,101.5`, `PML frac = 2.07e-7`." meta="Optomechanics & MEMS · sms::modes & sms::eigenfrequency" /> }}

{% <solver_log cmd="nyx run {cqed_es,cqed_cav,bsbs_nanowire,mems_cantilever,electrothermal}.nys" title="VERIFIED LIVE SOLVER SUMMARY (PLATES S2, S3 & S4 — nyx 0.3.1)"> %}
[PLATE S2a · dfs::electrostatic P2 QP]  129,600 tets (177,775 DOFs) | direct_chol res = 8.19e-20
  C_11 = 17.285 fF  C_m = 5.602 fF  C_Sigma = 11.441 fF  E_C = 1.6931 GHz  f_01 = 12.561 GHz

[PLATE S2b · ems::cavity P2 PEC]        5,952 tets (41,714 DOFs)    | solve = 5.69 s, res = 1.82e-09
  TE101 = 8.449199 GHz (+1.69 ppm vs exact 8.449185 GHz) | TE201 = 12.094923 GHz (+7.45 ppm)

[PLATE S3a,b · BSBS cross-mesh]         ems: 4,109 cells (Air+Si)   | sms: 1,553 cells (Si-only)
  TE0 n_eff = 2.278801 (q = 18.475 rad/um) | Mode 6 f_m = 16.525 GHz (sms solve = 1.41 s)
  g_PE = 470.37 Hz  g_MB = 147.97 Hz  g_0 = 618.33 Hz  G_B = 1,094.89 W^-1 m^-1  (Q_m = 1000)

[PLATE S3c · sms::eigenfrequency PML]   1,253 cells (275 PML quads) | solve = 0.71 s, res = 1.90e-12
  Mode 1: f_0 = 2.692 MHz + 74.36i Hz | Q_anchor = 18,101.5 | PML layer_fraction = 2.07e-07

[PLATE S4 · Anderson electrothermal]    3,378 cells (6,943 P2 DOFs) | 9 Anderson iters, 150 ms
  coupled_rel_residual = 3.40e-07 | Newton res = 3.78e-15 | T_max = 660.68 K (Delta T = +367.53 K)
  P_joule = 1,262.69 W/m = P_sink (1,262.42) + P_top (0.26) W/m (rel err = 0.00064%)
{% </solver_log> %}

---

## 5. Thermal, Conduction, Multiphysics Loops & Adjoint Optimization

Thermal and electrical diffusion (`dfs`) both solve standalone engineering problems and feed temperature, potential, or Joule heat into optical and mechanical physics:

- **`dfs::heat_stationary` (`dim=2|3`, `order=2`):** Steady-state heat conduction with Kirchhoff temperature-dependent conductivity $k(T)$, `temperature` sinks, prescribed `flux`, Robin `convection`, Newton-solved Stefan–Boltzmann `radiation`, and open-domain `far_field(t_inf=...)` or native mixed-cell `infinite_element`. Exports `dfs.T`.
- **`dfs::heat_transient` (`dim=2|3`, `order=2`):** Time-dependent thermal diffusion $\rho C\_p \partial T/\partial t = \nabla \cdot (k \nabla T) + Q$ integrated with BDF2 (`t_end`, `n_out`, `t0`). Because coordinate-stretched open boundaries distort $\rho C\_p \det J$, `heat_transient` rejects `infinite_element` and `far_field`—instead, pad the outer region with unstretched geometrically graded diffusion layers of depth $d = \sqrt{4 D\_{\max} t\_{\text{end}} \ln(1/R\_0)}$.
- **`dfs::conduction` (`dim=2|3`, `order=2`):** Steady DC Ohmic conduction ($-\nabla \cdot (\sigma(T) \nabla V) = 0$) with `voltage`, `ground`, and `current_density` BCs. Exports conservative mass-projected volumetric Joule heating `dfs.Q_joule` (`heat_source`) and imports `dfs.T` when $\sigma(T)$ varies with temperature.

### One-Way Chains vs Two-Way Anderson Coupled Loops

- **One-way multiphysics chains run automatically:** When one physics depends on another with no circular feedback, simply add both physics and call `nyx.solve_run()`. `nyx` sorts the dependency graph automatically and transfers fields across separate per-physics meshes by region name across all **6 one-way chains**:
  1. `dfs.T -> ems.temperature` (thermo-optic $dn/dT$ tuning in `modes`, `cavity`, `driven`, `eme`)
  2. `dfs.T -> sms.temperature` (thermomechanical expansion and warping via `thermal="imported"`)
  3. `dfs.V -> ems.potential` (electrostatically gated graphene `sheet_2d`)
  4. `dfs.E -> ems.electric_field` (Pockels electro-optic modulators, e.g., X-cut TFLN)
  5. `sms.S -> ems.strain` (static photoelastic / stress-optic refractive-index shift)
  6. `sms.E -> ems.electric_field` (piezo-induced electric field feeding Pockels modulation)
- **Two-way self-consistent thermal loops (`set_coupled_loop`):** Enable `nyx.set_coupled_loop(enabled=True, anderson_m=5, rtol=1e-6, max_iters=25)` when temperature feeds back strongly into the heat source:
  - **Electrothermal (`dfs::conduction` $\leftrightarrow$ `dfs::heat_stationary`):** Because both studies belong to `dfs`, set `heat_stationary` as the primary `dfs` study and pass the `conduction` problem dictionary via `auxiliary={...}`.
  - **Photothermal (`ems::driven` $\leftrightarrow$ `dfs::heat_stationary`):** Add both `ems::driven` (exporting `ems.Q_opt`) and `dfs::heat_stationary` (exporting `dfs.T`), and set `source_scale=P_in_W` to scale absorbed optical power to the input laser wattage.

### Discrete Adjoint Sensitivities & Inverse Design

When you want exact gradients $\mathrm{d}J/\mathrm{d}p$ in $O(1)$ solves instead of finite-difference parameter sweeps, use **`sensitivity_run`** (to inspect gradient magnitudes and signs first) and **`optimize_run`** across four parameterizations: CAD dimensions (`param_var`), scalar material properties (`material_scalar`), analytical Redheffer EME lengths (`eme_segment_length`), and unstructured Helmholtz-filtered topology densities (`topology_density` with `filter_radius` and SIMP/RAMP interpolation). Choose **`lbfgs`** or **`ncg`** for unconstrained shape/EME design, and choose **`mma`** with `volume_fraction` constraints and a multi-stage Heaviside `beta` `continuation_schedule` for crisp binary topology optimization.

{% <gui_code id="t07-thermal" title="Two-Way Anderson Electrothermal Microheater (conduction ↔ heat_stationary)" cli="nyx run electrothermal.nys --workspace ."> %}
1. Create a **2D** project in **Geometry** with a `24 x 6 um` SiO₂ substrate (`Sub`) topped by a `10 x 1.5 um` heater stripe (`Heater`).
2. Add a Format-2 material (`tcr_microheater`) carrying tabulated nonlinear thermal conductivity $k(T)$ and negative-TCR electrical conductivity $\sigma(T)$.
3. Add `dfs::heat_stationary` (`order = 2`) with a `293.15 K` bottom heat sink and top `convection` (`h = 50 W/(m²·K)`) plus Stefan–Boltzmann `radiation` (`emissivity = 0.75`).
4. Configure **Coupled Loop** (`set_coupled_loop`, `anderson_m = 5`, `rtol = 1e-6`, `max_iters = 25`) with the auxiliary `dfs::conduction` problem (`0.30 V` left pad, `ground` right pad), click **Compute**, and inspect `T_max`, `Q_joule`, and power balance via `extremum`, `integrate`, and `line_cut`.
---CODE---
nyx.project_new(dim=2, title="2D Electrothermal Microheater (Anderson Coupled)")

nyx.add_rect(name="sub_box", min=[-12e-6, -6e-6], max=[12e-6, 0.0])
nyx.add_rect(name="heater_box", min=[-5e-6, 0.0], max=[5e-6, 1.5e-6])
nyx.add_overlay(
    regions=[
        {"name": "Sub", "input": "sub_box"},
        {"name": "Heater", "input": "heater_box"},
    ]
)

heater_toml = """
format = 2
name = "tcr_microheater"
kind = "metal"
reference_temperature = "293.15 K"
density = "5400 kg/m^3"

[thermal]
conductivity = { form = "tabulated_T", T = [250.0, 400.0, 600.0, 900.0], values = [32.0, 26.0, 21.0, 18.0], unit = "W/(m*K)" }
specific_heat = "600 J/(kg*K)"

[electrical]
conductivity = { form = "tabulated_T", T = [250.0, 400.0, 600.0, 900.0], values = [2.4e5, 1.6e5, 1.0e5, 0.65e5], unit = "S/m" }
"""
nyx.add_material(name="tcr_microheater", toml=heater_toml)

nyx.add_physics(physics="dfs", study="heat_stationary", order=2)
nyx.set_material(physics="dfs", region="Sub", material={"k": 1.4})
nyx.set_material(physics="dfs", region="Heater", material="tcr_microheater")
nyx.add_condition(physics="dfs", on="outer & plane(z = -6e-6)", kind="temperature", params={"value": 293.15})
nyx.add_condition(physics="dfs", on="outer & plane(z = 1.5e-6)", kind="convection", params={"h": 50.0, "t_ext": 293.15})
nyx.add_condition(
    physics="dfs",
    on="outer & plane(z = 1.5e-6)",
    kind="radiation",
    params={"emissivity": 0.75, "t_ambient": 293.15, "view_factor": 1.0},
)

aux_conduction = {
    "format": 1,
    "physics": "dfs",
    "order": 2,
    "study": {"kind": "conduction", "params": {}},
    "materials": {
        "Sub": {"sigma": 1.0e-6},
        "Heater": "tcr_microheater",
    },
    "bcs": [
        {"on": "outer & plane(x = -5e-6)", "kind": "voltage", "params": {"value": 0.30}},
        {"on": "outer & plane(x = 5e-6)", "kind": "ground", "params": {}},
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

nyx.add_size(sel="region(Heater)", h=0.14e-6)
nyx.set_mesh(h=0.55e-6)
nyx.mesh_build()
nyx.solve_run(physics="dfs")

t_max = nyx.extremum(physics="dfs", expr="T", op="max")
p_joule = nyx.integrate(physics="dfs", expr="Q_joule")
p_bot = nyx.integrate(physics="dfs", boundary="outer & plane(z = -6e-6)", expr="-qz")
print("T_max_K:", t_max, "P_joule_W_per_m:", p_joule, "P_sink_W_per_m:", p_bot)
{% </gui_code> %}

{{ <plate src="figures/tut07_thermal_coupled_solves.png" number="PLATE S4" alt="Live nyx 0.3.1 two-way Anderson electrothermal microheater solve showing 2D temperature map, heat flux vectors, and line cuts" caption="**(a)** Self-consistent `dfs::heat_stationary ↔ dfs::conduction` (`P2`, 3,378 cells, 6,943 DOFs) converges in `9 Anderson iters` (`coupled_rel_residual = 3.40e-7`, `150 ms`) to `T_max = 660.68 K` (`Delta T = +367.53 K`) with global power balance `P_joule = 1,262.69 W/m` = `P_sink (1,262.42 W/m)` + `P_top (0.26 W/m)` (`0.00064%` error). **(b)** Live `nyx.line_cut` vertical profile through the SiO₂ BOX and horizontal midplane cut (`z = 0.75 um`) showing the negative-TCR `sigma(T)` feedback raising center `Q_joule` by `+1.4%` (`84.58` vs `83.42 TW/m³`)." meta="Multiphysics · Two-Way Anderson Electrothermal Loop" /> }}

---

## 6. Essential Mesh, Boundary, and Compatibility Guardrails

`nyx 0.3.1` enforces strict mathematical invariants so inaccurate or contradictory setups fail early with clear diagnostics rather than producing silent bias. Keep these verified guardrails in mind:

| Guardrail | Combination to Avoid | Required Safe Practice |
|---|---|---|
| **Quarter-point exclusions** | `singular_edges="quarter_point"` with `FR-11` (`metal_thickness_m`), 3D `tls_participation`, `flux_bounds != "none"`, or `quarter_point_xi` outside `[0.25, 0.50]` | Set `singular_edges="none"` (with `save_fields=True` for `FR-11`/3D TLS or `adapt_passes=3` for Prager–Synge bounds). Thick sheets (`add_sheet(thickness > 0)`) auto-skip QP cleanly. |
| **`planar_bem` scope** | `formulation="planar_bem"` with `thickness > 0`, `flux_bounds`, `far_field`, or `FR-11` `metal_thickness_m` | Use `planar_bem` for zero-thickness narrow-gap IDCs and `freq > 0` + `tan_delta` loss; switch to `volumetric_fem` when 3D fields, thick metal, or dual bounds are needed. |
| **Transient heat open boundaries** | `dfs::heat_transient` with `infinite_element` or `far_field` | Pad the outer boundary with unstretched geometrically graded diffusion layers of depth $d = \sqrt{4 D\_{\max} t\_{\text{end}} \ln(1/R\_0)}$ so $\rho C\_p \det J$ stays undistorted. |
| **Planar 3D cQED `ems::cavity`** | `z_coarsen=True`, `gap_cells`, or local `add_size` within $30\,\mu\text{m}$ of rank-1 `lumped_port`/`lumped_jj` sheets | Keep `z_coarsen=False`, omit `gap_cells`, keep a $\ge 30\,\mu\text{m}$ unrefined exclusion box around rank-1 ports/JJs (prevents `krylov_schur` stall), and pin `dz_min`, `max_z_slabs`, and `max_cells`. |
| **cQED `chi_matrix_Hz` factor of 2** | Comparing `nyx` `chi_matrix_Hz` directly against papers defining $\hat{H}/\hbar = \chi\_{\text{half}} \hat{a}^\dagger \hat{a} \hat{\sigma}\_z$ | Both `epr` and `hamiltonian` report the **full** dispersive shift $\chi\_{mn} = (E\_{11} - E\_0) - f\_{01,m} - f\_{01,n} = 2\chi\_{\text{half}}$. |
| **Lossy & anisotropic `ems::modes`** | Lossy materials (`tan_delta > 0`) without PML; or `confinement(weight="eps_r")` on tensor permittivity crystals | Add `add_pml` + `add_condition(kind="pml")` for lossy guides; use `integrate` with the explicit $\operatorname{Re}(\mathbf{E}^\* \cdot \boldsymbol{\varepsilon}\mathbf{E})$ contraction for anisotropic tensors. |
| **Non-reciprocal / tilted BSBS** | Single-solve `analyse("optomechanics", scattering="backward")` when $\boldsymbol{\varepsilon} \neq \boldsymbol{\varepsilon}^T$ or off-diagonal $\varepsilon\_{xy}, \varepsilon\_{zy} \neq 0$ | Solve the backward Stokes mode explicitly with `n_target < 0`, call `stash_result(physics="ems", name="stokes")`, and pass `stokes_slot="stokes"`. |
| **Air domains & thin wafer slots in `sms`** | Leaving air in `sms` without exclusion; or non-swept `mesh_geom_3d` on acute ($< 80\text{ nm}$) wafer notches | Use per-physics `set_mesh(physics="sms", active_domains=["Si"])` (or `u_domains` for air-embedded piezo) and `sweep_axis="Z"` conformal prisms on patterned slabs. Note `curved=True` applies to `ems::cavity`, `dfs`, and `sheet3d`. |
| **Convergence & Windows CLI safety** | Blindly refining adaptive 2D grids without checking cost; or shell `>` piping on Windows `nyx.exe` | Check `mesh_build()` `cost`, run `convergence_check(dry_run=True)` first (adaptive 2D at `factor=0.6` grows $6\text{–}8\times$), and keep `scale_sizes=True`. On Windows, invoke `nyx.exe` via Python `subprocess.run(..., capture_output=True)` and keep script I/O inside the active workspace (`path_guard`). |

---

## 7. Complete Post-Solve Analysis Reference & Machine-Readable Catalog

Every compiled-in post-processing reduction in `nyx 0.3.1` is invoked through `nyx.analyse(analysis="<id>", physics="...", params={...})` (or the desktop **Analysis** tab). Use the exact analysis IDs below:

| Exact `analyse(...)` ID | Typical `physics` | What It Computes |
|---|---|---|
| **`polarization`** | `ems` | Phase-invariant Stokes parameters on the Poincaré sphere, quasi-TE / quasi-TM fractions, ellipticity, and longitudinal share (`modes`, `axisymmetric_modes`). |
| **`capacitance_matrix`** | `dfs` | Maxwell and mutual capacitance matrices $C\_{ij}$, charging energy $E\_C$, $f\_{01}$, optional `FR-11` finite-thickness shift (`metal_thickness_m`), AC loss $G\_{ij}/Q\_{\text{diel}}$, and Prager–Synge `[C_low, C_up]` brackets. |
| **`inductance_matrix`** | `dfs` | Multi-terminal geometric and thin-film London kinetic inductance matrix $L\_{ij}$ (`magnetostatic`). |
| **`epr`** | `ems` | Energy Participation Ratios ($p\_{mj}$), linearized junction/cavity frequencies, anharmonicities, and full dispersive shifts `chi_matrix_Hz` (`cavity`). |
| **`hamiltonian`** | `ems` | Full quantum circuit diagonalization via `craig_bampton` (recommended default; supports Fluxonium at $0.5\Phi\_0$ and `squid_flux_sweep`) or `normal_fock`. |
| **`tls_participation`** | `dfs` / `ems` | `MA`, `MS`, `SA`, and bulk dielectric TLS loss participation and $Q\_{\text{TLS}}$ (standalone 2D/3D `dfs` with `singular_edges="none"`, or hybrid modal with `electrostatic_physics="dfs"`). |
| **`network`** | `ems` / `sms` | Multi-port $S/Z/Y$ synthesis, `CircuitRom` QEP external $\kappa$ & Purcell $T\_1$, Taubin `s21_fit`, `bbq_modes`, and Touchstone `.sNp` export. |
| **`piezo_resonator`** | `sms` | 6-parameter modified Butterworth–Van Dyke (mBVD) circuit fit, series/parallel $Q\_s, Q\_p$, and electromechanical coupling $k\_t^2, k\_{\text{eff}}^2$ (`driven`). |
| **`uq_cqed`** | `ems` / `dfs` | Zero-solve ASME V&V 20 epistemic + aleatoric uncertainty propagation for qubit frequencies, anharmonicities, and dispersive shifts. |
| **`farfield`** | `ems` | Near-to-far-field radiation patterns, directivity, and radiated power (`driven`, `fdtd`). |
| **`overlap_beam`** | `ems` | Mode-to-Gaussian / fibre beam power coupling overlap efficiency (`modes`, `driven`, `fdtd`). |
| **`optomechanics`** | `ems` + `sms` | Cross-mesh photoelastic ($g\_{\text{PE}}$) + moving-boundary ($g\_{\text{MB}}$) vacuum coupling $g\_0$, PE/MB phase angle, and forward/backward SBS gain $G\_B$ (2D waveguides, axisymmetric WGM, 3D OMC). |

For quick boundary-condition reference, `nyx 0.3.1` exposes **16 `dfs` `bc_kinds`** (`potential`, `voltage`, `ground`, `surface_charge`, `current_density`, `terminal`, `open`, `far_field`, `infinite_element`, `temperature`, `flux`, `convection`, `radiation`, `london_sheet`, `current_terminal`, `flux_loop`), **15 `ems` `bc_kinds`** (`pml`, `periodic`, `pmc`, `pec`, `surface_impedance`, `lumped_jj`, `lumped_port`, `waveport`, `sheet_2d`, `diffraction_port`, `plane_wave`, `gaussian_beam`, `astigmatic_gaussian_beam`, `thin_lens_beam`, `dipole`), and **12 `sms` `bc_kinds`** (`fixed`, `load`, `low_reflecting`, `pml`, `infinite_element`, `periodic`, `ground`, `potential`, `surface_charge`, `floating_potential`, `terminal`, `conductor`).

{% <callout title="Machine-Readable Catalog for AI Agents & Interactive UI Selectors" kind="note"> %}
Every decision rule, recipe, incompatibility check, and cross-physics field coupling in this tutorial is also published as a structured JSON schema in the repository skill at **`.agents/skills/nyx-solver-selection/resources/solver_matrix.json`** (containing the 5-domain `decision_tree` DAG, all 24 recipes across every `nyx 0.3.1` study, all 14 verified `incompatibilities`, and all 12 directed `couplings`), paired with `nyx check`-verified starter scripts in `references/recipes.md`. AI coding agents read this catalog automatically before generating `.nys` scripts, and the same schema is structured to drive an interactive graphical workflow selector directly for human users.
{% </callout> %}
