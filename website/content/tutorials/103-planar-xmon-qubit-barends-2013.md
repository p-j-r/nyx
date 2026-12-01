+++
title = "Application Note 03: Planar Xmon Qubit & Readout Cavity (Barends et al. 2013)"
date = 2026-11-30
weight = 103
slug = "planar-xmon-qubit-barends-2013"
description = "Reproduce Barends et al. (PRL 111, 080502, 2013) in nyx 0.3.1: P2 quarter-point electrostatics, symmetric U-claw coupling, FR-11 100 nm film shift, full 4.86 mm coupled 3D cavity modes, exact Craig-Bampton flux sweeps, and converged 3D/2D TLS participation."

[extra]
kind = "application_note"
app_number = "03"
kicker = "APPLICATION NOTE 03 · BARENDS ET AL. (PRL 2013)"
tabs = "Design · Mesh · Materials · Physics · Results · Analysis"
commands = "add_chip_stack · set_mesh · add_physics · analyse · figure"
paper = "R. Barends et al., Phys. Rev. Lett. 111, 080502 (2013)"
reading_time = "15 min"
math = true
+++

R. Barends *et al.*, *"Coherent Josephson Qubit Suitable for Scalable Quantum Integrated Circuits,"* **Phys. Rev. Lett. 111**, 080502 (2013) introduced the planar **Xmon** transmon qubit. Its cross-shaped capacitor connects each arm to a distinct circuit role: readout cavity, qubit-bus coupler, XY drive line, and a bottom-arm DC-SQUID to ground.

This application note reproduces all six Xmon designs from Barends Table I in **`nyx 0.3.1`**. It pairs two complementary 3D solvers so each physics quantity runs on its most accurate route:

- **P2 `dfs::electrostatic` with `quarter_point` grading:** Computes exact capacitance matrices ($C\_\Sigma$, $E\_C$, $C\_{\text{ro}}$, $g$) to `< 0.3%` mesh convergence across all six designs.
- **P2 `dfs::electrostatic` without `quarter_point` (`singular_edges="none"`):** Computes matched-asymptotic `FR-11` 100 nm finite-thickness shifts and converged 3D `TLS participation` with a stable $r\_0$ plateau (`2.07% <= 5%`).
- **P1 `ems::cavity` with `lumped_jj` and `craig_bampton`:** Solves the full `4.86 mm` meandered $\lambda/4$ CPW resonator (`6.522 GHz`, `+0.32%` vs conformal map, `2.32 s`) and the full 3D coupled Xmon–resonator avoided crossing, dispersive shift $\chi(\Phi)$, and DC-SQUID flux sweep all the way to $\Phi = 0.5\,\Phi\_0$.

---

## 1. Device Architecture & Solver Split

Barends Table I tests six Xmon capacitor geometries patterned in `100 nm` aluminium on a `430 um` c-cut $\alpha\text{-Al}\_2\text{O}\_3$ substrate (uniaxial tensor $\varepsilon\_\perp = 9.27$, $\varepsilon\_\parallel = 11.34$, geometric mean $\sqrt{\varepsilon\_\perp \varepsilon\_\parallel} = 10.2535$). Each cross has four arms of length $L$, centre strip width $S$, and slot gap $W$:

| Design | $S / W / L$ ($\mu\text{m}$) | Ratio $S/W$ | Measured $f\_{10,\max}$ (GHz) | Table I Nonlinearity (MHz) | Measured $T\_1$ Band ($\mu\text{s}$) |
|---|---|---|---|---|---|
| **d1** | `8 / 4 / 130` | `2` | `6.094` | `224` | `8–15` |
| **d2** | `16 / 8 / 130` | `2` | `6.158` | `228` | `10–20` |
| **d3** | `24 / 12 / 130` | `2` | `6.071` | `222` | `20–40` |
| **d4** | `8 / 8 / 165` | `1` | `6.080` | `220` | — |
| **d5** | `16 / 16 / 165` | `1` | `5.883` | `225` | — |
| **d6** | `24 / 24 / 165` | `1` | `5.846` | `223` | — |

{% <callout title="Why We Pair P2 Electrostatics with P1 Cavity + Craig-Bampton" kind="note"> %}
Keep quantitative capacitance extraction in **P2 `dfs::electrostatic`** with `quarter_point` edge grading (`C_Sigma` accurate to `~0.1%`). Use **P1 `ems::cavity`** with `lumped_jj` and `CircuitRom` (`craig_bampton`) for 3D standing-wave modes, resonator frequencies, flux sweeps, and hybridisation. On a zero-thickness sheet with a `30 um` port-exclusion box, P1 `ems::cavity` adds a known upward bias to port capacitance (`c_port_f = 121–126 fF` vs P2 `dfs` `79.2–80.1 fF`), while predicting the `4.86 mm` meander frequency to `+0.32%`.
{% </callout> %}

---

## 2. Electrostatics: Cross, Symmetric U-Claw, `FR-11` Film, and `planar_bem`

Build the chip stack with `add_chip_stack` (`t_sub = 430 um`, `h_vac_top = h_vac_bot = 700 um`) and apply `far_field(order=2)` on `"outer"`. To resolve the $r^{-1/2}$ charge singularity along thin-sheet rims, set `z_coarsen=False`, `dz_min=min(0.6*W, 4.0e-6)`, `z_growth_ratio=2.45`, `max_z_slabs=16`, `gap_cells=1.05`, and `singular_edges="quarter_point"` with `quarter_point_xi=0.25`.

For Design 1 (`8/4/130 um`), three boundary and solver checks confirm the baseline:

- **Boundary condition:** `far_field(order=2)` gives `C_self = 80.053 fF` (`E_C = 241.97 MHz`) vs `80.052 fF` with top/bottom ground walls (`0.001%` shift).
- **Substrate anisotropy:** Full uniaxial c-cut Al₂O₃ tensor (`{"eps_r": [9.27, 9.27, 11.34]}`) gives `80.053 fF` vs `80.105 fF` for isotropic $\varepsilon\_r = 10.2535$ (`0.066%` shift).
- **`planar_bem` cross-check:** Fast P1 `formulation="planar_bem"` (`2,360` panel DOFs) gives `73.875 fF` (`-7.8%` vs P2 `quarter_point` FEM because P1 panels lack edge-singularity enrichment across the `4 um` slot).

Next, add the three couplers shown in Barends Fig. 1: a **symmetric U-shaped readout claw** (`SR = 10 um`, `WR = 6 um`, `g_ro = 6 um`, tuned overlap `lp_ro = 14 um`) wrapping both sides and the tip of the top arm, a `20 um` bus claw on the right arm, and an XY stub (`32 um` gap, `C_xy = 51.0 aF`) on the left arm. On Design 1 (`f_r = 6.5 GHz`, `Z0 = 50 ohm`, `quarter_wave`), this gives **`g / 2pi = 40.65 MHz`** (`C_ro = 2.211 fF`, matching the paper's `~40 MHz`). Refining `h` from `95` to `70` to `52 um` (`531k` -> `569k` -> `633k` cells) shifts `C_Sigma` by only **`0.12%`** and `g` by **`0.26%`**.

To include the `100 nm` aluminium film thickness via **`FR-11`** (`metal_thickness_m = 100.0e-9`), switch to a standard P2 mesh **without** `quarter_point` (`singular_edges="none"`). Across all six designs, `FR-11` returns physical gap scales $s\_{\text{eff}} = 11.0\text{–}48.9\,\mu\text{m}$ and raises $C\_\Sigma$ by **`+0.14%` to `+0.51%`** (`+0.429 fF` on Design 1 down to `+0.114 fF` on Design 6).

{% <gui_code id="app-xmon-electro" title="Design 1 Symmetric U-Claw P2 Electrostatics & FR-11 Check" cli="nyx run xmon_uclaw_d1.nys --workspace ."> %}
1. Create a **3D Project** (`dim = 3`, `h = 70 um`). Draw the Xmon cross (`S = 8 um`, `W = 4 um`, `L = 130 um`) and its ground-plane pocket.
2. Add the symmetric **U-shaped readout claw** (`lp_ro = 14 um`, `g_ro = 6 um`) around the top arm, the **bus claw** on the right arm, and the **XY stub** (`32 um` gap) on the left arm.
3. Place all five sheets at `z = 0` and call **Chip Stack** (`t_sub = 430 um`, `h_vac_top = h_vac_bot = 700 um`).
4. Under **Mesh**, disable `z_coarsen`, set `dz_min = 2.4 um`, `z_growth_ratio = 2.45`, `gap_cells = 1.05`, and enable `singular_edges = "quarter_point"`.
5. Solve **Electrostatics (`dfs`, P2)** with the uniaxial c-cut Al₂O₃ tensor (`{"eps_r": [9.27, 9.27, 11.34]}`) and `far_field(order=2)` on `"outer"`, then run `analyse("capacitance_matrix")` with `qubits` and `resonators`.
---CODE---
S = 8.0e-6
W = 4.0e-6
L = 130.0e-6
SR = 10.0e-6
WR = 6.0e-6
CL = 30.0e-6
HALF = 600.0e-6
LP_RO = 14.0e-6
G_RO = 6.0e-6
LP_BUS = 20.0e-6
D_XY = 32.0e-6

nyx.project_new(dim=3, h=70.0e-6, title="Xmon Design 1 Symmetric U-Claw")

nyx.add_rect(name="cross_h", min=[-L, -0.5 * S], max=[L, 0.5 * S])
nyx.add_rect(name="cross_v", min=[-0.5 * S, -L], max=[0.5 * S, L])
nyx.add_union(ids=["cross_h", "cross_v"], name="cross")
nyx.add_rect(name="pocket_h", min=[-(L + W), -(0.5 * S + W)], max=[L + W, 0.5 * S + W])
nyx.add_rect(name="pocket_v", min=[-(0.5 * S + W), -(L + W)], max=[0.5 * S + W, L + W])

xr_in = 0.5 * S + G_RO
xr_out = xr_in + SR
y_bot = L - LP_RO
y_br_in = L + G_RO
y_br_out = y_br_in + SR
y_stem_top = y_br_out + CL

nyx.add_rect(name="ro_left", min=[-xr_out, y_bot], max=[-xr_in, y_br_out])
nyx.add_rect(name="ro_right", min=[xr_in, y_bot], max=[xr_out, y_br_out])
nyx.add_rect(name="ro_bridge", min=[-xr_out, y_br_in], max=[xr_out, y_br_out])
nyx.add_rect(name="ro_stem", min=[-0.5 * SR, y_br_in], max=[0.5 * SR, y_stem_top])
nyx.add_union(ids=["ro_left", "ro_right", "ro_bridge", "ro_stem"], name="ro2d")

ro_open_x = max(xr_out + WR, 0.5 * S + W)
nyx.add_rect(name="ro_open_body", min=[-ro_open_x, y_bot - WR], max=[ro_open_x, y_br_out + WR])
nyx.add_rect(name="ro_open_stem", min=[-(0.5 * SR + WR), y_br_out], max=[0.5 * SR + WR, y_stem_top + WR])

yb_in = 0.5 * S + G_RO
yb_out = yb_in + SR
bus_open_y = max(yb_out + WR, 0.5 * S + W)
nyx.add_rect(name="bus2d", min=[L - LP_BUS, yb_in], max=[L + CL, yb_out])
nyx.add_rect(name="bus_open", min=[L - LP_BUS - WR, -(0.5 * S + W)], max=[L + CL + WR, bus_open_y])

nyx.add_rect(name="xy2d", min=[-(L + D_XY + CL), -0.5 * SR], max=[-(L + D_XY), 0.5 * SR])
nyx.add_rect(name="xy_open", min=[-(L + D_XY + CL + WR), -(0.5 * SR + WR)], max=[-L, 0.5 * SR + WR])

nyx.add_union(
    ids=["pocket_h", "pocket_v", "ro_open_body", "ro_open_stem", "bus_open", "xy_open"],
    name="pocket",
)
nyx.add_rect(name="chip2d", min=[-HALF, -HALF], max=[HALF, HALF])
nyx.add_difference(a="chip2d", b=["pocket"], name="ground2d")

nyx.add_sheet(name="xmon", input="cross", z=0.0)
nyx.add_sheet(name="gnd", input="ground2d", z=0.0)
nyx.add_sheet(name="ro", input="ro2d", z=0.0)
nyx.add_sheet(name="bus", input="bus2d", z=0.0)
nyx.add_sheet(name="xy", input="xy2d", z=0.0)
nyx.add_chip_stack(bbox=[-HALF, -HALF, HALF, HALF], t_sub=430.0e-6, h_vac_top=700.0e-6, h_vac_bot=700.0e-6)

nyx.add_size(name="sz_xmon", sel="xmon:edge", h=3.8e-6)
nyx.add_size(name="sz_ro", sel="ro:edge", h=5.0e-6)
nyx.add_size(name="sz_bus", sel="bus:edge", h=5.5e-6)
nyx.add_size(name="sz_xy", sel="xy:edge", h=5.5e-6)

nyx.set_mesh(
    h=70.0e-6,
    structured_pml=False,
    z_coarsen=False,
    dz_min=2.4e-6,
    z_growth_ratio=2.45,
    max_z_slabs=16,
    max_cells=950000,
    max_steiner_multiplier=20,
    strict_mesh=False,
    gap_cells=1.05,
    singular_edges="quarter_point",
    quarter_point_xi=0.25,
    corner_grading=True,
)
nyx.mesh_build(wait=True)

nyx.add_physics(
    physics="dfs",
    study="electrostatic",
    order=2,
    study_params={"formulation": "volumetric_fem", "singular_edges": "quarter_point"},
)
nyx.set_physics_params(physics="dfs", params={"solver": "iterative", "amg_line_smooth": True, "tol": 1.0e-10})
nyx.set_material(physics="dfs", region="Si", material={"eps_r": [9.27, 9.27, 11.34]})
nyx.set_material(physics="dfs", region="VacTop", material={"eps_r": 1.0})
nyx.set_material(physics="dfs", region="VacBot", material={"eps_r": 1.0})
nyx.add_condition(physics="dfs", on="outer", kind="far_field", params={"order": 2, "center": [0.0, 0.0, 0.0]})
for nm in ["gnd", "xmon", "ro", "bus", "xy"]:
    nyx.add_condition(physics="dfs", on=nm, kind="terminal", params={"name": nm})

nyx.solve_run(physics="dfs", wait=True, save_fields=False)
red = nyx.analyse(
    analysis="capacitance_matrix",
    physics="dfs",
    params={
        "ground": "gnd",
        "eliminate": "drop",
        "qubits": [{"name": "Q1", "pads": ["xmon"], "E_J_Hz": 20.54e9}],
        "resonators": [{"name": "RO", "terminal": "ro", "f_r_Hz": 6.5e9, "Z0_ohm": 50.0, "resonator_type": "quarter_wave"}],
    },
)
print("C_Sigma (fF)=", red["qubits"][0]["C_Sigma_F"] * 1e15, "g (MHz)=", red["couplings"][0]["g_Hz"] / 1e6)
{% </gui_code> %}

{{ <plate src="figures/app_xmon_electrostatics.png" number="PLATE X1" alt="Native nyx electrostatic log10(|E|) slices, six-design Barends Table I parity, Design 1 mesh convergence, and FR-11 100 nm film shift" caption="**(a1, a2)** Native nyx slice3d renders of log₁₀|E| on Design 1 (z = 0.2 µm chip plane and x = 0 vertical Al₂O₃ substrate cut). **(b)** Six-design parity against Barends Table I (220–228 MHz): adding the symmetric U-claw, FR-11 100 nm shift, and two-junction SQUID capacitance (C_J = 5.5 fF) matches E_C to +0.7% mean (-1.9% to +4.9%) and cuts exact |α| error nearly in half (+7.7% to +15.5%). **(c)** Design 1 3-mesh convergence (C_Sigma 0.12%, g 0.26%) and FR-11 100 nm thickness shift (+0.14% to +0.51%)." meta="P2 Electrostatics · U-Claw & FR-11" /> }}

Adding the realistic two-junction DC-SQUID capacitance ($C\_J = 5.5\text{ fF}$ for two $0.30 \times 0.20\,\mu\text{m}^2$ Al/AlO$\_x$/Al junctions at $\sim 46\text{ fF}/\mu\text{m}^2$, sensitivity band $[4.5, 6.5]\text{ fF}$) plus the `FR-11` 100 nm shift brings `E_C` right onto Barends Table I (`-1.9%` to `+4.9%`, mean `+0.7%`) and cuts the exact 81-state charge-basis $|\alpha|$ discrepancy in half:

| Design ($S/W/L$) | Bare Cross $C\_\Sigma$ (fF) | U-Claw $C\_\Sigma$ (fF) | `FR-11` $\Delta C$ (fF) | $C\_{\text{tot}}$ (+5.5 fF $C\_J$) | $E\_C$ (MHz) | Exact $|\alpha|$ (MHz) | Table I (MHz) | $E\_C$ / Table I | $|\alpha|$ / Table I |
|---|---|---|---|---|---|---|---|---|---|
| **d1** (`8/4/130`) | `80.05` | `79.24` | `+0.429` (`+0.51%`) | `85.17` | `227.4` | `249.6` | `224` | `+1.5%` | `+11.4%` |
| **d2** (`16/8/130`) | `78.33` | `78.35` | `+0.237` (`+0.29%`) | `84.08` | `230.4` | `252.9` | `228` | `+1.0%` | `+10.9%` |
| **d3** (`24/12/130`) | `76.87` | `77.49` | `+0.164` (`+0.20%`) | `83.15` | `232.9` | `256.4` | `222` | `+4.9%` | `+15.5%` |
| **d4** (`8/8/165`) | `83.11` | `83.24` | `+0.309` (`+0.35%`) | `89.05` | `217.5` | `237.7` | `220` | `-1.1%` | `+8.0%` |
| **d5** (`16/16/165`) | `81.09` | `82.12` | `+0.167` (`+0.20%`) | `87.78` | `220.7` | `242.3` | `225` | `-1.9%` | `+7.7%` |
| **d6** (`24/24/165`) | `79.38` | `81.32` | `+0.114` (`+0.14%`) | `86.94` | `222.8` | `245.1` | `223` | `-0.1%` | `+9.9%` |

---

## 3. Full 4.86 mm Meandered Resonator & Coupled 3D Cavity

Full-length planar CPW resonators and coupled 3D qubit–resonator cavities span millimeter-scale meanders alongside micrometer-scale slots. Four concise mesh settings keep the `ems::cavity` mesh compact and well-conditioned:

1. **Use explicit graded vertical slabs:** Set `z_coarsen=False`, `dz_min=3.0e-6`, `z_growth_ratio=2.35`, `max_z_slabs=14`, and `max_steiner_multiplier=6` so vertical layers expand smoothly away from the chip plane.
2. **Omit `gap_cells` on mm-scale meanders:** Leave `gap_cells` unset in `set_mesh(...)` so a `5 mm` CPW meander stays compact without needle cells across long uniform gaps.
3. **Apply local `add_size` and one `dz_pin` edge:** Refine locally at the coupler or open tip (`h = 16–18 um`) and pin a single short `4 um` edge away from ports to anchor the $z = 0$ slab thickness.
4. **Keep a `30 um` `!in_box(..., touching)` exclusion around `lumped_jj`:** Exclude the junction zone from fine edge sizing so the `rank1` lumped port spans regular, well-shaped triangles.

With this recipe, the standalone **`4.86 mm` 5-run meandered $\lambda/4$ CPW resonator** (`SR = 10 um`, `WR = 6 um`, `100 um` pitch) meshes into **`35,364` cells** (`43,395` DOFs) and solves in **`2.32 s`**. Its fundamental mode lands at **`6.522 GHz`** (`91.1%` electric energy in the Al$\_2$O$\_3$ substrate), matching the conformal-map frequency (`6.501 GHz`) to **`+0.32%`**, and its $3\lambda/4$ harmonic lands at **`19.457 GHz`** (`-0.24%` vs `19.504 GHz`).

Coupling Design 1 via a symmetric U-claw (`LP_RO = 55 um`, `G_RO = 6 um`) to the same `4.86 mm` meander yields **`347,382` cells** (`418,753` DOFs) and solves cleanly for both hybridised 3D eigenmodes: Qubit-like Mode 1 at **`4.969 GHz`** (`99.0%` JJ inductive share) and Resonator-like Mode 2 at **`6.458 GHz`** (`99.4%` cavity magnetic energy, direct 3D vacuum Rabi coupling **`|g| / 2pi = 78.86 MHz`**).

{% <gui_code id="app-xmon-meander" title="Full 4.86 mm Meandered Quarter-Wave CPW Resonator (ems::cavity)" cli="nyx run res_meander_4860um.nys --workspace ."> %}
1. Create a **3D Project** (`dim = 3`, `h = 150 um`) and build five vertical CPW runs (`SR = 10 um`, `WR = 6 um`, `100 um` pitch) totaling `4.86 mm`. Leave run 0 open at `y = 0` and short run 4 to ground at `y = 460 um`.
2. Subtract the slot polygon from the chip rectangle to form the single PEC sheet `"gnd"` at `z = 0`, and call `add_chip_stack` (`t_sub = 430 um`, `h_vac_top = h_vac_bot = 300 um`).
3. Add local edge sizing **only** at the open end (`h = 16 um`) plus one short `dz_pin = 4 um` edge at the open tip.
4. Set `z_coarsen = False`, `dz_min = 3.0 um`, `z_growth_ratio = 2.35`, `max_z_slabs = 14`, and **omit `gap_cells`**.
5. Solve `ems::cavity` (`order = 1`, `n_modes = 3`, `f_search = 6.2 GHz`) and render `slice3d` at `z = 0.2 um`.
---CODE---
SR = 10.0e-6
WR = 6.0e-6
P = 100.0e-6
LV = 1000.0e-6
LAST = 460.0e-6
EPS = 10.2535
hs = 0.5 * SR

nyx.project_new(dim=3, h=150.0e-6, title="CPW Meander Resonator 4.86 mm")

runs = [[0.0, 0.0, LV], [P, 0.0, LV], [2.0 * P, 0.0, LV], [3.0 * P, 0.0, LV], [4.0 * P, 0.0, LAST]]
k = 0
for r in runs:
    nyx.add_rect(name="s" + str(k), min=[r[0] - hs, r[1] - hs], max=[r[0] + hs, r[2] + hs])
    k = k + 1

nyx.add_rect(name="c0", min=[-hs, LV - hs], max=[P + hs, LV + hs])
nyx.add_rect(name="c1", min=[P - hs, -hs], max=[2.0 * P + hs, hs])
nyx.add_rect(name="c2", min=[2.0 * P - hs, LV - hs], max=[3.0 * P + hs, LV + hs])
nyx.add_rect(name="c3", min=[3.0 * P - hs, -hs], max=[4.0 * P + hs, hs])
nyx.add_union(ids=["s0", "s1", "s2", "s3", "s4", "c0", "c1", "c2", "c3"], name="strip")

k = 0
for r in runs:
    top = r[2] if k == 4 else (r[2] + hs + WR)
    nyx.add_rect(name="d" + str(k), min=[r[0] - hs - WR, r[1] - hs - WR], max=[r[0] + hs + WR, top])
    k = k + 1

nyx.add_rect(name="dc0", min=[-hs - WR, LV - hs - WR], max=[P + hs + WR, LV + hs + WR])
nyx.add_rect(name="dc1", min=[P - hs - WR, -hs - WR], max=[2.0 * P + hs + WR, hs + WR])
nyx.add_rect(name="dc2", min=[2.0 * P - hs - WR, LV - hs - WR], max=[3.0 * P + hs + WR, LV + hs + WR])
nyx.add_rect(name="dc3", min=[3.0 * P - hs - WR, -hs - WR], max=[4.0 * P + hs + WR, hs + WR])
nyx.add_union(ids=["d0", "d1", "d2", "d3", "d4", "dc0", "dc1", "dc2", "dc3"], name="dil")
nyx.add_difference(a="dil", b=["strip"], name="slots")

X0 = -250.0e-6
X1 = 4.0 * P + 250.0e-6
Y0 = -250.0e-6
Y1 = LV + 250.0e-6
nyx.add_rect(name="chip2d", min=[X0, Y0], max=[X1, Y1])
nyx.add_difference(a="chip2d", b=["slots"], name="ground2d")
nyx.add_sheet(name="gnd", input="ground2d", z=0.0)
nyx.add_chip_stack(bbox=[X0, Y0, X1, Y1], t_sub=430.0e-6, h_vac_top=300.0e-6, h_vac_bot=300.0e-6)

nyx.add_size(name="sz_open", sel="gnd:edge & in_box([-40.0e-6, -40.0e-6, -1.0e-6], [40.0e-6, 180.0e-6, 1.0e-6], within)", h=16.0e-6)
nyx.add_size(name="sz_dz_pin", sel="gnd:edge & in_box([-5.5e-6, -5.5e-6, -1.0e-6], [5.5e-6, -4.5e-6, 1.0e-6], within)", h=4.0e-6)

nyx.set_mesh(
    h=150.0e-6,
    structured_pml=False,
    z_coarsen=False,
    dz_min=3.0e-6,
    z_growth_ratio=2.35,
    max_z_slabs=14,
    max_steiner_multiplier=6,
    strict_mesh=False,
    max_cells=450000,
)
nyx.mesh_build(wait=True)

nyx.add_physics(physics="ems", study="cavity", order=1, study_params={"n_modes": 3, "f_search": 6.2e9})
nyx.set_material(physics="ems", region="Si", material={"eps_r": EPS})
nyx.set_material(physics="ems", region="VacTop", material={"eps_r": 1.0})
nyx.set_material(physics="ems", region="VacBot", material={"eps_r": 1.0})
nyx.add_condition(physics="ems", on="gnd", kind="pec", params={})
nyx.solve_run(physics="ems", wait=True)

nyx.figure(
    physics="ems",
    path="res4860_mode1.png",
    kind="slice3d",
    family="E",
    modes=[1],
    plane={"axis": "z", "at": 0.2e-6},
    expr="abs(E)",
    window=[X0, X1, Y0, Y1],
)
print(nyx.result_info(physics="ems")[0]["scalars"][:6])
{% </gui_code> %}

{{ <plate src="figures/app_xmon_coupled_modes.png" number="PLATE X2" alt="Native nyx 3D ems::cavity eigenmode slice3d renders of the 4.86 mm meander resonator and the coupled Xmon plus meander cavity" caption="Native nyx.figure(kind='slice3d', plane={'axis': 'z', 'at': 0.2e-6}) renders of 3D ems::cavity eigenmodes: **(a)** standalone 4.86 mm meandered λ/4 CPW resonator (6.522 GHz, +0.32% vs conformal map, 35.4k cells, 2.32 s); **(b)** coupled 3D Xmon + U-claw + 4.86 mm meander qubit-like Mode 1 (4.969 GHz, 99.0% JJ inductive share); **(c)** resonator-like Mode 2 (6.458 GHz, |g|/2π = 78.86 MHz, 91.1% electric energy in the Al₂O₃ substrate)." meta="nyx 3D Renders · ems::cavity" /> }}

{% <solver_log cmd="nyx run res_meander_4860um.nys && nyx run coupled_xmon_res.nys" title="3D MEANDER RESONATOR & COUPLED CAVITY STDOUT"> %}
# Standalone 4.86 mm meandered lambda/4 CPW resonator (35,364 cells, 43,395 DOFs, 2.32 s)
f1 = 6.522357 GHz   (conformal map: 6.501232 GHz, rel_diff = +0.325%, share in Si = 91.09%)
f3 = 19.456853 GHz  (3*lambda/4 harmonic: 19.503695 GHz, rel_diff = -0.240%)

# Coupled 3D Xmon + U-claw + 4.86 mm meander (347,382 cells, 418,753 DOFs, E_J = 20.34 GHz, C_J = 5.5 fF)
CircuitRom: c_port_f = 121.275 fF   f_cav = 6.450444 GHz   |g| = 78.859 MHz
Linearized: f1 = 4.969204 GHz (p_JJ = 0.9899)   f2 = 6.457762 GHz (p_JJ = 0.0056)
Craig-Bampton (40 dim): f01_q = 4.8197 GHz   f01_r = 6.4569 GHz   alpha_q = -163.20 MHz   chi_qr = -1.801 MHz
{% </solver_log> %}

---

## 4. Exact Charge-Basis `craig_bampton` Flux Sweep & Avoided Crossing

Once `ems::cavity` extracts the reduced-order `CircuitRom`, pass **`basis="craig_bampton"`** (`port_trunc=8`, `fock_trunc=[5]`, Hilbert dimension `40`) to `analyse("hamiltonian", ...)`. This diagonalises the Josephson port in the exact charge basis while keeping the linear cavity modes in Fock space.

On standalone Design 1 (`E_J = 20.34 GHz`, `C_J = 5.5 fF`, `squid_asymmetry = 0.05`), a 26-point flux sweep over $\Phi\_{\text{ext}}/\Phi\_0 \in [0, 0.5]$ finishes in **`0.88 ms`**:

- At $\Phi = 0$: $f\_{01} = 4.736\text{ GHz}$, $\alpha = -158.3\text{ MHz}$, `min_overlap = 0.9998`, `fock_truncation_adequate = true`.
- At $\Phi = 0.50\,\Phi\_0$ ($E\_J = 1.017\text{ GHz}$): **`craig_bampton`** stays exact with **$f\_{01} = 960.1\text{ MHz}$**, **$\alpha = -464.1\text{ MHz}$**, and `min_overlap = 0.99996`. In contrast, **`normal_fock`** (`fock_trunc=[12]`, `144` dim) loses accuracy past $0.4\,\Phi\_0$, giving `-301.7 MHz` (`162 MHz` error, `min_overlap = 0.621`, `fock_truncation_adequate = false`).

On the coupled 3D Xmon + `4.86 mm` meander mesh, raising $E\_{J,\max}$ to `41.0 GHz` (compensating P1 port capacitance so $f\_q(0) = 6.956\text{ GHz} > f\_{\text{cav}}$) sweeps the qubit directly across the cavity (`6.450 GHz`). The upper and lower polariton branches ($f\_+, f\_-$) cleanly swap character between $0.15\,\Phi\_0$ and $0.175\,\Phi\_0$ with direct 3D coupling **`|g| / 2pi = 78.86 MHz`** and dressed splitting **`263.9 MHz`** at $0.175\,\Phi\_0$. At nominal $E\_J = 20.34\text{ GHz}$, the full cross-Kerr shift $\chi(\Phi)$ tunes smoothly from **`-1.801 MHz`** at $\Phi = 0$ to **`-0.128 MHz`** at $0.45\,\Phi\_0$.

{% <callout title="Craig-Bampton vs Normal-Fock & Two chi Conventions" kind="tip"> %}
1. **Always use `basis="craig_bampton"` for flux sweeps:** `normal_fock` expands $\cos\phi$ around a harmonic well and loses accuracy whenever $E\_J/E\_C < 10$ near $\Phi = 0.5\,\Phi\_0$. `craig_bampton` is 10× faster (`0.88 ms` vs `9.04 ms`) and stays exact into the Cooper-pair-box regime.
2. **Watch the factor-of-2 convention on `chi`:** Electrostatic `capacitance_matrix` returns the single-photon **dispersive shift** $\chi\_{\text{disp}} = g^2 \alpha / [\Delta(\Delta + \alpha)]$ (`-1.53 MHz` on Design 1 U-claw). Full `hamiltonian` (`chi_matrix_Hz`) returns the **full cross-Kerr** $2\chi\_{\text{disp}} = E\_{11} - E\_{10} - E\_{01} + E\_{00}$ (exact `-3.41 MHz` for `g = 41.5 MHz`, `Delta = -417 MHz`).
{% </callout> %}

{% <gui_code id="app-xmon-flux" title="Xmon lumped_jj Cavity & 26-Point Craig-Bampton SQUID Sweep" cli="nyx run xmon_jj_cb_flux.nys --workspace ."> %}
1. Build Design 1 (`S = 8 um`, `W = 4 um`, `L = 130 um`) and place a `lumped_jj` sheet (`8 x 4 um`) across the bottom arm tip.
2. Apply a **`30 um` `!in_box(..., touching)` exclusion** around the junction on `xmon:edge` and `gnd:edge` (`h = 18 um`), and pin `dz_pin = 4 um` on the top arm tip (`y = +130 um`).
3. Set `z_coarsen = False`, `dz_min = 3.0 um`, `z_growth_ratio = 2.35`, `max_z_slabs = 14`, and **omit `gap_cells`**.
4. Solve `ems::cavity` (`order = 1`) with `lumped_jj` (`E_j_Hz = 20.34e9`, `C_j = 5.5e-15`, `squid_asymmetry = 0.05`, `formulation = "rank1"`).
5. Run `analyse("hamiltonian")` with `basis = "craig_bampton"`, `port_trunc = 8`, `fock_trunc = [5]`, and a 26-point `squid_flux_sweep` over `[0.0, 0.5]`.
---CODE---
S = 8.0e-6
W = 4.0e-6
L = 130.0e-6
HALF = 600.0e-6

nyx.project_new(dim=3, h=75.0e-6, title="Xmon Design 1 Craig-Bampton Flux Sweep")
nyx.add_rect(name="cross_h", min=[-L, -0.5 * S], max=[L, 0.5 * S])
nyx.add_rect(name="cross_v", min=[-0.5 * S, -L], max=[0.5 * S, L])
nyx.add_union(ids=["cross_h", "cross_v"], name="cross")
nyx.add_rect(name="pocket_h", min=[-(L + W), -(0.5 * S + W)], max=[L + W, 0.5 * S + W])
nyx.add_rect(name="pocket_v", min=[-(0.5 * S + W), -(L + W)], max=[0.5 * S + W, L + W])
nyx.add_union(ids=["pocket_h", "pocket_v"], name="pocket")
nyx.add_rect(name="chip2d", min=[-HALF, -HALF], max=[HALF, HALF])
nyx.add_difference(a="chip2d", b=["pocket"], name="ground2d")
nyx.add_rect(name="jj2d", min=[-0.5 * S, -(L + W)], max=[0.5 * S, -L])

nyx.add_sheet(name="xmon", input="cross", z=0.0)
nyx.add_sheet(name="gnd", input="ground2d", z=0.0)
nyx.add_sheet(name="jj", input="jj2d", z=0.0)
nyx.add_chip_stack(bbox=[-HALF, -HALF, HALF, HALF], t_sub=430.0e-6, h_vac_top=500.0e-6, h_vac_bot=500.0e-6)

ex = 30.0e-6
excl = "!in_box([" + str(-(0.5 * S + ex)) + "," + str(-(L + W + ex)) + ",-1.0e-6],[" + str(0.5 * S + ex) + "," + str(-L + ex) + ",1.0e-6], touching)"
nyx.add_size(name="sz_xmon", sel="xmon:edge & " + excl, h=18.0e-6)
nyx.add_size(name="sz_gnd", sel="gnd:edge & " + excl, h=18.0e-6)
nyx.add_size(name="sz_dz_pin", sel="xmon:edge & in_box([-4.5e-6, 129.5e-6, -1.0e-6], [4.5e-6, 130.5e-6, 1.0e-6], within)", h=4.0e-6)

nyx.set_mesh(
    h=75.0e-6,
    structured_pml=False,
    z_coarsen=False,
    dz_min=3.0e-6,
    z_growth_ratio=2.35,
    max_z_slabs=14,
    max_steiner_multiplier=6,
    strict_mesh=False,
    max_cells=450000,
)
nyx.mesh_build(wait=True)

nyx.add_physics(physics="ems", study="cavity", order=1, study_params={"n_modes": 2, "f_search": 5.8e9})
nyx.set_material(physics="ems", region="Si", material={"eps_r": 10.2535})
nyx.set_material(physics="ems", region="VacTop", material={"eps_r": 1.0})
nyx.set_material(physics="ems", region="VacBot", material={"eps_r": 1.0})
nyx.add_condition(physics="ems", on="xmon", kind="pec", params={})
nyx.add_condition(physics="ems", on="gnd", kind="pec", params={})
nyx.add_condition(
    physics="ems",
    on="jj",
    kind="lumped_jj",
    params={
        "name": "Q1_JJ",
        "E_j_Hz": 20.34e9,
        "C_j": 5.5e-15,
        "squid_asymmetry": 0.05,
        "direction": [0.0, 1.0, 0.0],
        "formulation": "rank1",
    },
)
nyx.solve_run(physics="ems", wait=True)

fl = []
k = 0
while k < 26:
    fl.append(0.5 * k / 25.0)
    k = k + 1

ham = nyx.analyse(
    analysis="hamiltonian",
    physics="ems",
    params={
        "basis": "craig_bampton",
        "port_trunc": 8,
        "fock_trunc": [5],
        "sweep_port": "Q1_JJ",
        "squid_flux_sweep": fl,
    },
)
last = ham["sweep"][-1]
print("Phi=0.5: f01(MHz)=", last["f01_Hz"][0] / 1e6, "alpha(MHz)=", last["alpha_Hz"][0] / 1e6)
{% </gui_code> %}

{{ <plate src="figures/app_xmon_flux_hybridisation.png" number="PLATE X3" alt="DC-SQUID flux sweep comparing craig_bampton vs normal_fock, 3D coupled avoided crossing, dispersive shift chi(Phi), and Purcell T1" caption="**(a)** Standalone Xmon DC-SQUID flux sweep (d = 0.05): craig_bampton (40 dim) stays exact to 0.5 Φ₀ (f₀₁ = 960 MHz, α = -464 MHz, min_overlap = 0.99996), whereas normal_fock breaks down above 0.4 Φ₀. **(b)** Direct 3D coupled avoided crossing across the 4.86 mm meander (f_cav = 6.450 GHz, |g|/2π = 78.86 MHz). **(c)** Coupled 3D dispersive shift χ(Φ) and Design 1 Purcell-limited T₁ (24.4 µs at 6.094 GHz, Q_l = 10⁴, g = 40.65 MHz)." meta="Craig-Bampton · 3D Hybridisation" /> }}

---

## 5. Surface Dielectric Loss (3D & 2D TLS) and Conformal Edge-Field Check

Two-level systems (TLS) in `3 nm` surface oxides ($\varepsilon\_r = 10$, $\tan\delta\_{\text{MA}} = \tan\delta\_{\text{SA}} = 10^{-3}$, $\tan\delta\_{\text{MS}} = 0$) dominate Xmon relaxation. In `nyx`, 3D `tls_participation` extracts the sheet-edge intensity $I\_{\text{edge}}$ on a tube of radius $R\_0$ and matches it analytically to a finite `100 nm` film.

Because 3D `tls_participation` extracts the sheet-edge intensity on a smooth cylindrical tube of radius $R\_0$, pair standard quadratic elements (**`singular_edges="none"`**, **`z_coarsen=False`**, **`dz_min = 1.5 um`**) with **`check_r0_plateau=True`** to verify mesh-independent extraction across `h_edge = 2.0 -> 1.2 -> 1.0 um`:

- `h_edge = 2.0 um` (`597k` cells): `p_total = 1.355e-3`, `p_ma + p_sa = 0.861e-3`, `max_rel_spread = 9.39%` ($1.25\,R\_0 > W/2$).
- `h_edge = 1.2 um` (`1.10M` cells): `p_total = 1.362e-3`, `p_ma + p_sa = 0.896e-3`, **`max_rel_spread = 2.97% <= 5%` (`is_plateau_stable = true`)**.
- `h_edge = 1.0 um` (`1.39M` cells): **`p_total = 1.369e-3`**, **`p_ma + p_sa = 0.912e-3`**, `q_tls = 1.10e6`, **`max_rel_spread = 2.07% <= 5%` (`is_plateau_stable = true`)**.

Across all six designs in 2D adaptive cross-sections (`r_round = 20 nm`, `adapt_scale = 0.5`), `p_MA + p_SA` falls from `1.187e-3` (d1) to `0.655e-3` (d2) and `0.461e-3` (d3), predicting a **`2.57×`** $T\_1$ gain from d1 to d3 against Barends' measured **`2.58×`** geometric-mean band ratio (`8–15 us` -> `20–40 us`).

Near the strip edge of Design 4 (`8/8/165 um`), `nyx` 2D reproduces both the exact conformal-mapping singularity exponent (**`-0.528`** vs `-0.5`) and prefactor (**`151.1 m^-1/2`** vs exact conformal mapping **`148.3 m^-1/2`**, **`+1.9%`**). Using the peak zero-point voltage amplitude $V\_0 = \sqrt{2hf/C} = 2V\_{\text{rms}} = 9.88\,\mu\text{V}$ gives **$B\_{\text{nyx}} V\_0 = 1.49\text{ mV}/\sqrt{\text{m}}$**, reconciling Barends footnote 37 (`~2 mV/sqrt(m)`, `0.1–0.18 MHz` at `3 nm`). Below `30 nm`, the `20 nm` edge rounding flattens the slope to `-0.090` and cuts the field at `5 nm` to **`0.464×`** the sharp-edge extrapolation.

{% <gui_code id="app-xmon-tls" title="Converged 3D TLS Participation on Design 1" cli="nyx run tls_3d_d1.nys --workspace ."> %}
1. Build Design 1 (`S = 8 um`, `W = 4 um`, `L = 130 um`) on a `600 x 600 um` chip with `add_chip_stack`.
2. Add edge sizing `h = 1.0 um` on both `xmon:edge` and `gnd:edge`.
3. Under **Mesh**, set `z_coarsen = False`, `dz_min = 1.5 um`, `z_growth_ratio = 2.3`, `gap_cells = 1.5`, and keep **`singular_edges = "none"`**.
4. Solve P2 **Electrostatics (`dfs`)** with `save_fields = True`, the uniaxial c-cut Al₂O₃ tensor (`{"eps_r": [9.27, 9.27, 11.34]}`), and `far_field(order=2)` on `"outer"`.
5. Run `analyse("tls_participation")` with `d = 100 nm`, `3 nm` oxides (`eps_r = 10`), and **`check_r0_plateau = True`**.
---CODE---
S = 8.0e-6
W = 4.0e-6
L = 130.0e-6
HALF = 300.0e-6

nyx.project_new(dim=3, h=55.0e-6, title="Xmon Design 1 3D TLS")
nyx.add_rect(name="cross_h", min=[-L, -0.5 * S], max=[L, 0.5 * S])
nyx.add_rect(name="cross_v", min=[-0.5 * S, -L], max=[0.5 * S, L])
nyx.add_union(ids=["cross_h", "cross_v"], name="cross")
nyx.add_rect(name="pocket_h", min=[-(L + W), -(0.5 * S + W)], max=[L + W, 0.5 * S + W])
nyx.add_rect(name="pocket_v", min=[-(0.5 * S + W), -(L + W)], max=[0.5 * S + W, L + W])
nyx.add_union(ids=["pocket_h", "pocket_v"], name="pocket")
nyx.add_rect(name="chip2d", min=[-HALF, -HALF], max=[HALF, HALF])
nyx.add_difference(a="chip2d", b=["pocket"], name="ground2d")

nyx.add_sheet(name="xmon", input="cross", z=0.0)
nyx.add_sheet(name="gnd", input="ground2d", z=0.0)
nyx.add_chip_stack(bbox=[-HALF, -HALF, HALF, HALF], t_sub=430.0e-6, h_vac_top=300.0e-6, h_vac_bot=300.0e-6)
nyx.add_size(sel="xmon:edge", h=1.0e-6)
nyx.add_size(sel="gnd:edge", h=1.0e-6)

nyx.set_mesh(
    h=55.0e-6,
    gap_cells=1.5,
    z_coarsen=False,
    dz_min=1.5e-6,
    z_growth_ratio=2.3,
    max_z_slabs=16,
    max_steiner_multiplier=20,
    structured_pml=False,
    strict_mesh=False,
    max_cells=3000000,
)
nyx.mesh_build(wait=True)

nyx.add_physics(
    physics="dfs",
    study="electrostatic",
    order=2,
    study_params={"formulation": "volumetric_fem", "singular_edges": "none"},
)
nyx.set_physics_params(physics="dfs", params={"solver": "iterative", "tol": 1.0e-10, "amg_line_smooth": True})
nyx.set_material(physics="dfs", region="Si", material={"eps_r": [9.27, 9.27, 11.34]})
nyx.set_material(physics="dfs", region="VacTop", material={"eps_r": 1.0})
nyx.set_material(physics="dfs", region="VacBot", material={"eps_r": 1.0})
nyx.add_condition(physics="dfs", on="outer", kind="far_field", params={"order": 2, "center": [0.0, 0.0, 0.0]})
nyx.add_condition(physics="dfs", on="gnd", kind="ground")
nyx.add_condition(physics="dfs", on="xmon", kind="terminal", params={"name": "xmon"})
nyx.solve_run(physics="dfs", wait=True, save_fields=True)

tls = nyx.analyse(
    analysis="tls_participation",
    physics="dfs",
    params={
        "t_ma": 3.0e-9, "t_ms": 3.0e-9, "t_sa": 3.0e-9,
        "eps_ma": 10.0, "eps_ms": 10.0, "eps_sa": 10.0,
        "tan_delta_ma": 1.0e-3, "tan_delta_ms": 0.0, "tan_delta_sa": 1.0e-3,
        "d": 1.0e-7,
        "check_r0_plateau": True,
    },
)
print("p_total=", tls["p_total"], "plateau_ok=", tls["r0_plateau_check"]["is_plateau_stable"])
{% </gui_code> %}

{{ <plate src="figures/app_xmon_tls_edge.png" number="PLATE X4" alt="Design 1 3D TLS mesh and r0-plateau convergence, six-design 2D participation vs Barends T1 bands, and Design 4 edge-field conformal mapping profile" caption="**(a)** Design 1 3D tls_participation mesh and r₀-plateau convergence across h_edge = 2.0, 1.2, and 1.0 µm: p_total stays flat at 1.355–1.369 × 10⁻³ (p_MA + p_SA = 0.861–0.912 × 10⁻³) while the r₀ plateau spread settles from 9.39% down to 2.07% <= 5% (stable). **(b)** Six-design 2D surface participation (r_round = 20 nm) predicts 2.57× T₁ gain from d1 to d3 vs Barends' 2.58× band ratio. **(c)** Design 4 edge field matches conformal mapping to +1.9% (151.1 vs 148.3 m⁻¹/², slope -0.528), reconciles footnote 37 via V₀ = 2 V_rms, and shows 0.464× rounding saturation at 5 nm." meta="3D/2D TLS Loss · Edge Singularity" /> }}

---

## 6. Validation Summary vs Barends et al. (2013)

| Benchmark Quantity | Barends et al. (2013) | `nyx 0.3.1` Verified Result | Agreement / Notes |
|---|---|---|---|
| **6-design $E\_C$ (U-claw + `FR-11` + $C\_J=5.5\text{ fF}$)** | `220–228 MHz` (Table I) | **`217.5–232.9 MHz`** (`83.2–89.1 fF`) | **`-1.9%` to `+4.9%`** (`+0.7%` mean) |
| **6-design exact 81-state $|\alpha|$** | `220–228 MHz` (Table I) | **`237.7–256.4 MHz`** | **`+7.7%` to `+15.5%`** (includes U-claw, `100 nm` film, and $C\_J$) |
| **Design 1 mesh convergence (`95 -> 70 -> 52 um`)** | — | $C\_\Sigma$: `79.35 -> 79.24 -> 79.34 fF`; $g$: `40.86 -> 40.65 -> 40.55 MHz` | **`0.12%`** ($C\_\Sigma$) and **`0.26%`** ($g$) |
| **`FR-11` 100 nm film shift (`d1..d6`)** | `100 nm` Al film | **`+0.51%` down to `+0.14%`** ($s\_{\text{eff}} = 11\text{–}49\,\mu\text{m}$) | Succeeds on all 6 designs (`singular_edges="none"`) |
| **Standalone `4.86 mm` $\lambda/4$ meander** | `~6.5 GHz` (`6.501 GHz` CM) | **`6.522 GHz`** (`19.457 GHz` $3\lambda/4$) | **`+0.32%`** (`35k` cells, `2.32 s`) |
| **Coupled 3D Xmon + `4.86 mm` meander** | Avoided crossing + dispersive shift | **`f_cav = 6.450 GHz`**, **`|g| = 78.86 MHz`**, $\chi(0) = -1.801\text{ MHz}$ | Full 3D polariton swap (`347k` cells) |
| **DC-SQUID flux sweep (`0` to `0.5 Phi_0`)** | Smooth tuning to `< 1 GHz` | **`f01 = 960.1 MHz`**, **`alpha = -464.1 MHz`** at $0.5\,\Phi\_0$ | `craig_bampton` (`min_overlap = 0.99996`, `0.88 ms`) |
| **3D `tls_participation` (`d1`, `100 nm` film)** | Surface-TLS limited $T\_1$ | **`p_total = 1.369e-3`**, **`p_MA+p_SA = 0.912e-3`** | Stable plateau **`2.07% <= 5%`** |
| **2D TLS scaling (`d1 -> d3`)** | $T\_1$ gain **`2.58×`** (`8–15` to `20–40 us`) | **`2.57×`** (`1.187e-3` to `0.461e-3`) | Matches measured $T\_1$ endpoint scaling |
| **Design 4 edge field (`8/8/165 um`)** | $B \approx 2\text{ mV}/\sqrt{\text{m}}$, slope `-0.5` | **`151.1` vs `148.3 m^-1/2`** (**`+1.9%`**), slope `-0.528`, $B V\_0 = 1.49\text{ mV}/\sqrt{\text{m}}$ | `20 nm` rounding cuts `5 nm` field to **`0.464×`** |

Together, these benchmarks show that realistic planar Xmon modelling requires including the symmetric U-claw coupler, `100 nm` finite-thickness shift, and two-junction SQUID capacitance to reach percent-level charging-energy parity with experiment. Combining full-chip 3D `ems::cavity` eigenmodes with charge-basis `craig_bampton` diagonalisation captures both millimeter-scale hybridisation and flux tuning to $0.5\,\Phi\_0$, while matched-asymptotic 3D and 2D TLS analyses reproduce the conformal edge-field scaling and measured $T\_1$ trend across qubit geometries.
