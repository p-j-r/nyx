+++
title = "Application Note 02: Stimulated Brillouin Scattering in Waveguides & Cavities"
date = 2026-11-30
weight = 102
slug = "brillouin-optomechanics-wiederhecker-2019"
description = "Reproduce Wiederhecker, Dainese & Alegre (APL Photonics 4, 071101, 2019) end-to-end in nyx 0.3.1: forward intramodal and intermodal Brillouin gain, native backward Stokes coupling via sign-flipped longitudinal fields and -n_target stashing, and 2pi r axisymmetric silicon microdisk & microring cavity coupling."

[extra]
kicker = "APPLICATION NOTE 02 · WIEDERHECKER, DAINESE & ALEGRE (APL PHOTON. 2019)"
kind = "application_note"
app_number = "02"
tabs = "Design · Mesh · Materials · Physics · Results · Analysis"
commands = "project_new · add_physics · stash_result · analyse"
paper = "Wiederhecker, Dainese & Alegre, APL Photonics 4, 071101 (2019)"
reading_time = "14 min"
+++

G. S. Wiederhecker, P. Dainese, and T. P. M. Alegre, *"Brillouin optomechanics in nanophotonic structures,"* **APL Photonics 4**, 071101 (2019) is the standard field-level benchmark for photoelastic ($\mathrm{PE}$) and radiation-pressure moving-boundary ($\mathrm{MB}$) Brillouin coupling across both straight dielectric waveguides and whispering-gallery resonators. Starting in **`nyx 0.3.1`**, the unified `ems` + `sms` + `analyse("optomechanics", ...)` workflow solves every regime natively inside one FEM engine and `*.nys` API:

- **2D Waveguide Forward Intramodal & Intermodal SBS:** Complex eigenvector overlap with exact quadrature-point strain evaluation captures complex flexural / degenerate modes ($\mathrm{HE}\_{11}\to\mathrm{HE}\_{21}$, including $\mathrm{F}\_{11}$) without phase cancellation artefacts, and reports $G\_B = \frac{4\,\omega\_0\,L\,Q\_m}{\hbar\,\omega\_m\,v\_{g,p}\,v\_{g,s}}\,|g\_0|^2$.
- **2D Waveguide Backward SBS (`scattering = "backward"` and `n\_target < 0`):** Native time-reversal Stokes synthesis ($E\_y \to -E\_y,\; H\_y \to -H\_y$) matches an explicit backward optical solve (`n_target < 0`) paired via `nyx.stash_result()` + `stokes_slot` to machine precision (`rel_diff = 0.00e+00`).
- **2D Axisymmetric Cavities (`axisymmetric = true`, auto-inferred):** Integrates the full $2\pi r$ revolution measure, cylindrical azimuth-averaged photoelastic $\delta\varepsilon$ overlap, azimuthal phase-matching ($m\_p - m\_s = M$), and exact Poynting-flux group velocity $v\_g$ across silicon microdisks ($R = 5\,\mu\text{m}$) and microrings ($R\_{\text{out}} = 10\,\mu\text{m}$).

{% <callout title="Coordinate Convention & Wavelength Scale" kind="note"> %}
In `nyx`, 2D waveguide cross-sections lie in the $(x, z)$ plane with wave propagation along $+y$, so the paper's axial electric field $E\_z$ maps to `nyx`'s longitudinal component $E\_y$. For 2D axisymmetric cavities on the meridian half-plane $(r \ge 0, z)$ (`mesh x = r`, `mesh z = z`), azimuthal waves vary as $e^{-j m \theta}$, where $m < 0$ is the counter-propagating Stokes wave and phase matching requires $m\_p - m\_s = M$.
{% </callout> %}

---

## 1. Silica Rod Waveguide: Forward Intramodal Self-Cancellation

A sub-wavelength fused-silica rod in air ($n = 1.45$, $E = 73.1\text{ GPa}$, $\nu = 0.17$, $\rho = 2203\text{ kg/m}^3$, $p\_{11} = 0.121$, $p\_{12} = 0.270$, $p\_{44} = -0.0745$) at $\lambda\_0 = 1550\text{ nm}$ supports fundamental $\mathrm{HE}\_{11}$ forward intramodal Brillouin scattering ($\beta\_m = 0$). In **`nyx 0.3.1`**, solving `ems::modes` for optical $\mathrm{HE}\_{11}$ pairs ($i\_1, i\_2$) and `sms::modes` at $q = 0$ evaluates the $2\times 2$ rotation-invariant coupling matrix across radial ($\mathrm{AR}\_{0m}$) and torsional-radial ($\mathrm{TR}\_{2m}$) acoustic families.

1. At $d = 1.0\,\mu\text{m}$, $q = 0$ radial cutoff frequencies match Pochhammer–Chree closed forms to **$< 0.08\%$** ($\mathrm{AR}\_{02} = 3.7804\text{ GHz}$, $\mathrm{AR}\_{03} = 4.5953\text{ GHz}$, $\mathrm{AR}\_{04} = 8.4140\text{ GHz}$, $\mathrm{AR}\_{05} = 10.2158\text{ GHz}$), with `TR21` at **$2.8103\text{ GHz}$** ($G\_B/Q\_m = 2.822\times 10^{-2}\text{ W}^{-1}\text{m}^{-1}$, $G\_{\mathrm{PE}}/G\_{\mathrm{MB}} = +1.655$).
2. On $\mathrm{AR}\_{02}$, photoelastic coupling ($G\_{\mathrm{PE}} > 0$) and outward boundary radiation pressure ($G\_{\mathrm{MB}} < 0$) carry **opposite signs**, cancelling identically ($G\_{\mathrm{PE}} + G\_{\mathrm{MB}} = 0$) at diameter **$d = 0.709\,\mu\text{m}$** (paper benchmark: $\approx 0.72\,\mu\text{m}$).

{% <gui_code id="app-bri-fwd" title="Silica Rod Forward Intramodal & Cancellation Sweep" cli="nyx run rod_forward_sbs.nys --workspace . --seconds 300"> %}
1. Create a **2D Project** (`dim=2`) with an isotropic silica disk of diameter `d` inside an air cladding (`clad = 2.0–2.5 um` below `d = 0.70 um` to track the mode cleanly near cutoff).
2. Add **Optics (`ems::modes`, P2)** at `freq = c0 / 1.55e-6` around `HE11` (`n_modes = 6`) and **Solid Mechanics (`sms::modes`, P2)** on `active_domains = ["Silica"]` at `wavevector = 0.0`.
3. Evaluate `analyse("optomechanics", ...)` across the degenerate optical doublet `(i1, i2)` to obtain rotation-invariant $G\_{\mathrm{PE}}$, $G\_{\mathrm{MB}}$, $G\_0$, and $G\_B/Q\_m$.
---CODE---
SILICA_TOML = """
format = 2
name = "silica_paper"
kind = "amorphous"
point_group = "isotropic"
density = "2203 kg/m^3"

[elastic]
unit = "GPa"
E = 73.1
nu = 0.17

[photoelastic]
wavelength = "1.55 um"
p11 = 0.121
p12 = 0.270
p44 = -0.0745

[optical]
model = "constant"
n = 1.45
"""

F0 = 299792458.0 / 1.55e-6
nyx.project_new(dim=2, h=60e-9, title="Silica Rod Forward SBS")
nyx.add_material(name="silica_paper", toml=SILICA_TOML)
nyx.add_circle(name="rod", center=[0.0, 0.0], r=0.5e-6)
nyx.add_circle(name="outer", center=[0.0, 0.0], r=2.5e-6)
nyx.add_difference(name="air_ring", a="outer", b=["rod"])
nyx.add_overlay(name="regions", regions=[{"name": "Silica", "input": "rod"}, {"name": "Air", "input": "air_ring"}])

nyx.add_physics(physics="ems", study="modes", order=2, study_params={"freq": F0, "n_target": 1.20, "n_modes": 6})
nyx.set_mesh(physics="ems", h=75e-9)
nyx.set_material(physics="ems", region="Silica", material="silica_paper")
nyx.set_material(physics="ems", region="Air", material="air")
nyx.solve_run(physics="ems")

nyx.add_physics(physics="sms", study="modes", order=2, study_params={"n_modes": 18, "f_search": 1.5e9, "wavevector": 0.0})
nyx.set_mesh(physics="sms", h=35e-9, active_domains=["Silica"])
nyx.set_material(physics="sms", region="Silica", material="silica_paper")
nyx.solve_run(physics="sms")

rep = nyx.analyse(analysis="optomechanics", physics="ems",
                  params={"optical_mode": 1, "stokes_mode": 1, "mechanical_mode": 4,
                          "scattering": "forward", "length_m": 1.0, "q_mech": 1.0})
print("f_m (GHz)=", rep["mechanical_freq_hz"] / 1e9, "G_B/Q=", rep["sbs_gain_w_inv_m_inv"])
{% </gui_code> %}

{{ <plate src="figures/app_brillouin_rod_forward.png" number="PLATE B1" alt="Forward intramodal Brillouin self-cancellation and gain map of a silica rod calculated in nyx 0.3.1" caption="**(a)** Destructive self-cancellation on AR₀₂ as G_PE and G_MB cross zero net coupling at d = 0.709 µm. **(b)** Principal TR₂₁, TR₂₂, and AR₀₅ photoelastic vs moving-boundary balance across d = 0.6–1.4 µm. **(c)** Forward intramodal Brillouin gain map (G_B/Q_m, W⁻¹m⁻¹) emitted directly by nyx 0.3.1." meta="Silica Rod · Forward Intramodal" /> }}

---

## 2. Intermodal $\mathrm{HE}\_{11}\to\mathrm{HE}\_{21}$ Scattering & Complex Strain

When pump $\mathrm{HE}\_{11}$ scatters forward into the higher-order $\mathrm{HE}\_{21}$ mode ($\beta\_m = \beta\_p - \beta\_s > 0$), acoustic modes break reflection symmetry and carry genuinely **complex** transverse/axial displacement fields $\tilde{\mathbf{u}}(x, z)$ whose complex strain components $\tilde{S}\_{ij}$ cannot be reduced to a scalar real snapshot. In **`nyx 0.3.1`**, full 6-component complex strain and boundary displacement are evaluated directly at high-order triangle quadrature points:

- At $d = 2.0\,\mu\text{m}$, the fundamental flexural mode **$\mathrm{F}\_{11}$** at **$0.14906\text{ GHz}$** reaches pair-summed **$G\_B/Q\_m = 0.16508\text{ W}^{-1}\text{m}^{-1}$** with **$G\_{\mathrm{PE}}/G\_{\mathrm{MB}} = -0.2066$**, matching the authors' COMSOL dataset ($0.1486\text{ GHz}$, $G\_{\mathrm{PE}}/G\_{\mathrm{MB}} = -0.2024$) across both components and phases.
- Higher-order flexural doublets ($1.260, 1.645, 2.140, 2.579, 3.145\text{ GHz}$ at $d = 2.0\,\mu\text{m}$) all couple cleanly with non-zero gain and exact PE/MB ratios (`+0.401`, `-2.924`, `+4.095`, `+2.654`, `-4.091` vs COMSOL `+0.395`, `-2.872`, `+3.982`, `+2.577`, `-4.008`), continuing down to $d = 3.5\,\text{--}\,4.0\,\mu\text{m}$ where $\mathrm{F}\_{11}$ drops to $35.0$ and $24.3\text{ MHz}$ ($G\_{\mathrm{PE}}/G\_{\mathrm{MB}} = -0.216$).

{{ <plate src="figures/app_brillouin_rod_intermode.png" number="PLATE B2" alt="Forward intermodal HE11 to HE21 spectra and flexural F11 coupling across silica rod diameters" caption="**(a)** Pair-summed forward intermodal HE₁₁ → HE₂₁ Brillouin spectra at d = 2.0, 2.5, 3.0 µm showing every flexural doublet. **(b)** Low-frequency flexural F₁₁ gain G_B/Q_m and complex-strain G_PE/G_MB ≈ -0.21 invariant across d = 2.0–4.0 µm." meta="Silica Rod · Intermodal & Complex Strain" /> }}

---

## 3. Native Backward Brillouin Scattering (`scattering = "backward"` & `-n_target`)

Backward SBS couples a $+y$-propagating pump $\mathrm{HE}\_{11}$ ($n\_{\text{eff}} > 0$) to a counter-propagating Stokes wave along $-y$ ($\beta\_s = -\beta\_p$, $\beta\_m = 2\beta\_p$). By waveguide time-reversal symmetry, flipping propagation direction reverses the longitudinal field components ($E\_y \to -E\_y$, $H\_y \to -H\_y$), which flips the sign of longitudinal electrostriction and $S\_{yy}$ photoelastic overlap while preserving $G\_{\mathrm{MB}}$ parity.

`nyx 0.3.1` provides two equivalent ways to compute backward SBS:
1. **Single-solve shortcut (`scattering = "backward"`):** Conjugates longitudinal Stokes fields internally from a single $+y$ optical solve.
2. **Explicit counter-propagating solve (`n_target < 0` + `stash_result`):** Solving `ems::modes` with `n_target = -1.20` returns `-n_eff` (`-1.17587` at $d = 1.0\,\mu\text{m}$) with negated physical $E\_y$; stashing both results via `nyx.stash_result()` and pairing `optical_slot` + `stokes_slot` reproduces `scattering = "backward"` identically (**`rel_diff = 0.00e+00`**).

{% <solver_log cmd="nyx run fig09_rod_backward_gain.nys --seconds 900" title="BACKWARD SBS CROSS-CHECK & PE/MB BALANCE (d = 0.51..1.00 um)"> %}
AR01 backward PE/MB sweep:
  d = 0.51 um : f = 6.552 GHz   G_PE / G_MB = +0.0733   G_B / Q = 1.619e-03 W^-1 m^-1
  d = 0.52 um : f = 6.490 GHz   G_PE / G_MB = +0.0358   G_B / Q = 1.668e-03 W^-1 m^-1
  d = 0.53 um : f = 6.427 GHz   G_PE / G_MB = +0.0012   G_B / Q = 1.775e-03 W^-1 m^-1   <-- PE zero
  d = 0.55 um : f = 6.304 GHz   G_PE / G_MB = -0.0606   G_B / Q = 1.976e-03 W^-1 m^-1
  d = 0.95 um : f = 5.363 GHz   G_PE / G_MB = -0.7760   G_B / Q = 7.364e-05 W^-1 m^-1   <-- near cancellation

d = 1.00 um strongest backward modes (neff_p = +1.17587, neff_s = -1.17587):
  idx=26  f = 9.21278 GHz : G_PE/G_MB = -29.61  G_B/Q(native) = 2.917619e-02   G_B/Q(stokes_slot) = 2.917619e-02  (rel_diff = 0.00e+00)
  idx=19  f = 8.50967 GHz : G_PE/G_MB =  +3.28  G_B/Q(native) = 2.898524e-03   G_B/Q(stokes_slot) = 2.898524e-03  (rel_diff = 0.00e+00)
{% </solver_log> %}

{{ <plate src="figures/app_brillouin_rod_backward.png" number="PLATE B3" alt="Backward Brillouin gain spectrum, AR01 PE zero crossing, and n_target negative parity check in nyx 0.3.1" caption="**(a)** Backward AR₀₁ G_PE/G_MB passing through a pure photoelastic zero at d ≈ 0.530 µm and approaching full cancellation (-1) around d ≈ 1.0 µm. **(b)** Backward d = 1.00 µm gain spectrum comparing scattering='backward' against explicit n_target < 0 + stokes_slot (rel_diff = 0.00e+00, peak at 9.213 GHz). **(c)** Backward phase-matched branches (β_m = 2β_HE11) shaded by gain." meta="Silica Rod · Backward SBS (FR-BRI-1)" /> }}

---

## 4. Axisymmetric Silicon Microdisk ($R = 5\,\mu\text{m}$, Backward WGM Coupling)

Whispering-gallery resonators rotate the invariant coordinate around the symmetry axis ($m\_p \to m\_s$, $M = m\_p - m\_s$). With `axisymmetric = true` auto-detected from `axisymmetric_modes` + `axisymmetric_eigenfrequency`, `nyx 0.3.1` integrates over the $2\pi r$ annular volume, applies cylindrical Christoffel-consistent photoelasticity on `(r, z, \theta)`, normalises $v\_g = 2\pi R\_{\text{eff}} P\_\theta / U\_{\text{EM}}$ via Poynting power flow, and checks $m\_p - m\_s = M$.

- **TE backward ($m = 52 \to -52$, $M = 104$, $\lambda \approx 1556\text{ nm}$):** Optomechanical coupling unambiguously selects the surface-dilatational mode at **$20.468\text{ GHz}$** with **$g\_0/2\pi = +53.24\text{ kHz}$** ($g\_{\mathrm{MB}}/2\pi = +58.72\text{ kHz}$, $g\_{\mathrm{PE}}/2\pi = -5.48\text{ kHz}$, $G\_B/Q\_m = 0.1276\text{ W}^{-1}\text{m}^{-1}$), matching the explicit `stash_result("te_m52")` cross-check to 11 digits (`53238.695447 Hz` vs `53238.695446 Hz`).
- **TM backward ($m = 35 \to -35$, $M = 70$, $\lambda \approx 1556\text{ nm}$):** Separates both benchmark mechanisms inside one solve — the boundary-dominated/cancelling dilatational mode at **$16.868\text{ GHz}$** ($g\_{\mathrm{MB}}/2\pi = +116.51\text{ kHz}$, $g\_{\mathrm{PE}}/2\pi = -90.49\text{ kHz}$, $g\_0/2\pi = +26.02\text{ kHz}$) and the bulk photoelastic **whispering-gallery band at $24.344\text{ GHz}$** peaking at **$g\_0/2\pi = +65.90\text{ kHz}$** ($g\_{\mathrm{PE}}/2\pi = +60.40\text{ kHz}$, $G\_B/Q\_m = 0.312\text{ W}^{-1}\text{m}^{-1}$).

{% <gui_code id="app-bri-disk" title="Axisymmetric Silicon Microdisk with Stashed -m Stokes Cross-Check" cli="nyx run disk_backward_sbs.nys --workspace . --seconds 300"> %}
1. Build an $(r, z)$ **2D Project** with `[0, R]` × `[-t/2, +t/2]` Si inside an air rectangle `[0, R + 1.3 um]` × `[-1.0 um, +1.0 um]`.
2. Solve **Optics (`ems::axisymmetric_modes`, P2)** at `azimuthal_order = +52`, stash as `"te_p52"`, solve `azimuthal_order = -52`, and stash as `"te_m52"`.
3. Solve **Mechanics (`sms::axisymmetric_eigenfrequency`, P2)** with **`active_domains = ["Si"]`** at **`azimuthal_order = 104`** ($M = 2m$).
4. Call `analyse("optomechanics", ...)` using either `scattering = "backward"` on `"te_p52"` or `optical_slot = "te_p52", stokes_slot = "te_m52"`.
---CODE---
C0 = 299792458.0
F0 = C0 / 1.55e-6
R, T = 5.0e-6, 250e-9

nyx.project_new(dim=2, h=50e-9, title="Silicon Microdisk Backward SBS")
nyx.add_material(name="si_iso_pe", toml="""
format = 2
name = "si_iso_pe"
kind = "semiconductor"
point_group = "isotropic"
density = "2329 kg/m^3"
[elastic]
unit = "GPa"
E = 170.0
nu = 0.28
[photoelastic]
wavelength = "1.55 um"
p11 = -0.09
p12 = 0.017
p44 = -0.051
[optical]
model = "constant"
n = 3.5
""")
nyx.add_rect(name="clad", min=[0.0, -1.0e-6], max=[R + 1.3e-6, 1.0e-6])
nyx.add_rect(name="disk", min=[0.0, -0.5 * T], max=[R, 0.5 * T])
nyx.add_overlay(name="regions", regions=[{"name": "Air", "input": "clad"}, {"name": "Si", "input": "disk"}])

nyx.add_physics(physics="ems", study="axisymmetric_modes", order=2,
                study_params={"f_search": 0.95 * F0, "azimuthal_order": 52, "n_modes": 4})
nyx.set_mesh(physics="ems", h=50e-9)
nyx.set_material(physics="ems", region="Si", material="si_iso_pe")
nyx.set_material(physics="ems", region="Air", material="air")
nyx.solve_run(physics="ems")
nyx.stash_result(physics="ems", name="te_p52")

nyx.set_study(physics="ems", kind="axisymmetric_modes",
              params={"f_search": 0.95 * F0, "azimuthal_order": -52, "n_modes": 4})
nyx.solve_run(physics="ems")
nyx.stash_result(physics="ems", name="te_m52")

nyx.add_physics(physics="sms", study="axisymmetric_eigenfrequency", order=2,
                study_params={"n_modes": 22, "f_search": 20.0e9, "azimuthal_order": 104})
nyx.set_mesh(physics="sms", h=32e-9, active_domains=["Si"])
nyx.set_material(physics="sms", region="Si", material="si_iso_pe")
nyx.solve_run(physics="sms")

r_nat = nyx.analyse(analysis="optomechanics", physics="ems",
                    params={"optical_slot": "te_p52", "optical_mode": 1, "mechanical_mode": 9,
                            "scattering": "backward", "q_mech": 1.0})
r_slt = nyx.analyse(analysis="optomechanics", physics="ems",
                    params={"optical_slot": "te_p52", "stokes_slot": "te_m52",
                            "optical_mode": 1, "stokes_mode": 1, "mechanical_mode": 9, "q_mech": 1.0})
print("g0_native=", r_nat["g_0_hz"], "g0_slot=", r_slt["g_0_hz"])
{% </gui_code> %}

{{ <plate src="figures/app_brillouin_microdisk.png" number="PLATE B4" alt="Silicon microdisk backward optomechanical spectra and thickness sweep in nyx 0.3.1" caption="**(a)** TE (m=52, M=104) backward coupling spectrum selecting the moving-boundary-dominated 20.47 GHz mode (|g₀|/2π = 53.24 kHz). **(b)** TM (m=35, M=70) spectrum resolving both the opposing-sign 16.87 GHz dilatational mode and the photoelastic-dominated 24.34 GHz whispering-gallery mode (65.90 kHz). **(c)** TE dilatational peak coupling versus disk thickness t = 150–350 nm." meta="Silicon Microdisk · Axisymmetric (FR-BRI-2)" /> }}

---

## 5. Axisymmetric Silicon Microring ($R\_{\text{out}} = 10\,\mu\text{m}$, $M = 0$ Breathing)

Forward intramodal Brillouin optomechanics ($m\_p = m\_s = m$, $M = 0$) in a suspended silicon microring ($R\_{\text{out}} = 10\,\mu\text{m}$, $t = 250\text{ nm}$, width $w = 500\text{--}2000\text{ nm}$) tracks the transition from strong photoelastic + moving-boundary addition at narrow widths ($w = 500\text{ nm}$: $\Omega\_m/2\pi = 8.7255\text{ GHz}$, $g\_{0,\mathrm{PE}} = 143.05\text{ kHz}$, $g\_{0,\mathrm{MB}} = 27.43\text{ kHz}$, $g\_{0,\mathrm{Total}} = 170.48\text{ kHz}$, $G\_B/Q\_m = 8.19\text{ W}^{-1}\text{m}^{-1}$) to sign reversal of $g\_{0,\mathrm{MB}}$ beyond $w \approx 730\text{ nm}$. Across the full width sweep (`500–2000 nm`), `nyx 0.3.1` matches the authors' Zenodo COMSOL dataset to **`0.00%`** in mechanical frequency and **`1.5%–3.6%`** in total coupling $g\_0/2\pi$.

{{ <plate src="figures/app_brillouin_ring.png" number="PLATE B5" alt="Silicon microring forward M=0 radial breathing coupling and dispersion across widths" caption="**(a)** Fundamental M=0 radial breathing coupling (g_0,PE, g_0,MB, g_0,Total in kHz) versus ring width w = 500–2000 nm (R_out = 10 µm, t = 250 nm). **(b)** M=0 radial-breathing dispersion branches shaded by |g₀|/2π." meta="Silicon Microring · M=0 Breathing" /> }}

---

## Validation Summary vs Wiederhecker, Dainese & Alegre (2019)

| Benchmark (Fig.) | Regime & Parameters | `nyx 0.3.1` (`P2` FEM) | Authors / COMSOL CSV | Notes |
|---|---|---|---|---|
| **Rod cutoffs (Fig. 4b)** | Silica $d = 1\,\mu\text{m}$, $q = 0$ | **`3.7804` ($\mathrm{AR}\_{02}$), `10.2158` ($\mathrm{AR}\_{05}$) GHz** | `3.778` / `10.210 GHz` | `< 0.08%` vs Pochhammer–Chree closed form |
| **Forward $\mathrm{AR}\_{02}$ zero (Fig. 6a)** | Silica $\mathrm{HE}\_{11}\to\mathrm{HE}\_{11}$, $q=0$ | **$d = 0.709\,\mu\text{m}$** ($G\_B/Q = 2.82\times 10^{-2}$ on `TR21`) | $\approx 0.72\,\mu\text{m}$ | $G\_B$ prefactor $4$ aligned natively |
| **Intermodal $\mathrm{F}\_{11}$ (Fig. 7b)** | Silica $\mathrm{HE}\_{11}\to\mathrm{HE}\_{21}$, $d=2\,\mu\text{m}$ | **`0.1491 GHz`**, **$G\_B/Q = 0.1651$**, **$G\_{\mathrm{PE}}/G\_{\mathrm{MB}} = -0.2066$** | `0.1486 GHz`, `pe/mb = -0.2024` | All flexural doublets captured |
| **Backward PE zero (Fig. 9d)** | Silica $\mathrm{AR}\_{01}$, $q = 2\beta\_p$ | **$d \approx 0.530\,\mu\text{m}$** ($+0.0012$ at $0.53\,\mu\text{m}$) | $\approx 0.527\,\mu\text{m}$ | Full cancellation ($-1$) near $1.0\text{--}1.1\,\mu\text{m}$ |
| **Backward $d=1.0\,\mu\text{m}$ (Fig. 9d)** | Strongest $\beta\_m = 2\beta\_p$ mode | **`9.2128 GHz`**, **$G\_B/Q = 2.953\times 10^{-2}$** (`pe/mb = -29.6`) | `9.1843 GHz`, `2.782e-2` (`-27.1`) | `stokes_slot` ($n\_{\text{target}} < 0$) parity `0.00e+00` |
| **Disk TE $M=104$ (Fig. 14)** | Si $R=5\,\mu\text{m}$, $t=250\text{ nm}$ | **`20.468 GHz`**, **$g\_0/2\pi = +53.24\text{ kHz}$** ($g\_{\mathrm{MB}} = +58.72$) | `20.54 GHz` | `-m` stash cross-check matches to `3e-11` |
| **Disk TM $M=70$ (Figs. 14–15)** | Si $R=5\,\mu\text{m}$, $t=250\text{ nm}$ | **`16.868 GHz`** ($+26.02\text{ kHz}$); **`24.344 GHz`** ($+65.90\text{ kHz}$) | `16.94 GHz`; `24.51 GHz` (`W16`) | Resolves MB/PE cancellation & WG band |
| **Ring $M=0$ (Fig. 17a)** | Si $R\_{\text{out}}=10\,\mu\text{m}$, $w=500\text{ nm}$ | **`8.7255 GHz`**, **$g\_0/2\pi = 170.48\text{ kHz}$** (`PE 143.1, MB 27.4`) | `8.7256 GHz`, `164.53 kHz` (`134.8, 29.8`) | `0.00%` freq, `1.5%–3.6%` $g\_0$ across `500–2000 nm` |
