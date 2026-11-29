+++
title = "Simultaneous Phononic–Photonic Bandgaps and Optomechanical Coupling in a Snowflake Crystal Slab"
date = 2026-11-29
weight = 101
slug = "optomechanical-crystal-safavi-naeini-2010"
description = "Reproducing Safavi-Naeini & Painter (Opt. Express 18, 14926, 2010) in nyx v0.2.0: cross vs snowflake bandgaps, W1 waveguide radius tuning, and full-3D cross-mesh moving-boundary + photoelastic coupling."

[extra]
kind = "application_note"
app_number = "01"
kicker = "APPLICATION NOTE 01 · OPTOMECHANICAL CRYSTALS"
tabs = "Geometry · Mesh · Physics · Solve · Results"
commands = "add_polygon · add_extrude · add_periodic · sms · ems::cavity · analyse"
paper = "Safavi-Naeini & Painter, Opt. Express 18, 14926 (2010)"
reading_time = "18 min"
+++

Designing a planar silicon-on-insulator optomechanical crystal requires opening **both** an optical TE-like photonic bandgap around $195\text{–}205\text{ THz}$ ($\lambda \approx 1.5\text{ }\mu\text{m}$) and an elastic phononic bandgap near $5\text{–}10\text{ GHz}$ on the **same** $220\text{ nm}$ silicon membrane, then introducing a linear defect waveguide whose opposite tuning slopes co-localise light and sound.

In this application note we reproduce the core architectures, dispersion diagrams, and coupling mechanisms of **A. H. Safavi-Naeini and O. Painter (2010)** using `nyx v0.2.0` (`ems::cavity`, `sms::eigenfrequency`, and cross-mesh `analyse(analysis="optomechanics")`), pairing **Desktop GUI** steps with the exact standalone **`*.nys`** Monty scripts executed in this benchmark.

{{ <interactive_figure src="figures/interactive/omc_snowflake_cavity.html" number="FIG A2" title="Interactive Colorfigure: Cross, Snowflake, and W1 Optomechanical Crystal Architectures" meta="Colorfigures · 3D Orbit" caption="Switch **Architecture** between the square Cross crystal, Hexagonal Snowflake lattice, and W1 defect waveguide; toggle **See-through** or **Excite mode** to inspect the internal optical and mechanical fields." height="580" /> }}

---

## Benchmark Reference & Geometry Conventions

All simulations below model a free-standing silicon membrane of thickness $d = 220\text{ nm}$ and lattice pitch $a = 500\text{ nm}$, matching Section 2 and Section 3 of the paper:

- **Optical silicon parameters:** $n = 3.4$ ($\varepsilon\_r = 11.56$) at $\lambda \approx 1.5\text{ }\mu\text{m}$ for bare dispersion comparisons, and the built-in `"silicon"` preset (Li 1980 permittivity with anisotropic Hopcroft *et al.* 2010 stiffness tensor and photoelastic coefficients $p\_{11} = -0.094$, $p\_{12} = 0.017$, $p\_{44} = -0.051$) when computing full 3D optomechanical coupling.
- **Mechanical silicon comparison:** Both the paper's **isotropic silicon** ($E = 170\text{ GPa}$, $\nu = 0.28$, $\rho = 2329\text{ kg/m}^3$) and `nyx`'s **cubic `[100]` `"silicon"`** preset are evaluated across the full Brillouin zone to quantify crystalline anisotropy.

{% <callout title="Cross Crystal (d, h, w, a) Notation & Swept Periodic Meshing" kind="note"> %}
In Safavi-Naeini & Painter (2010), Fig. 1 labels the quasi-1D chain with half-arm $h = 200\text{ nm}$ (connectors $a - 2h$), whereas the 2D cross crystal in Figs. 3(c) and 4 uses $h/a = 0.8$ ($h\_{\text{full}} = 400\text{ nm}$, $w = 100\text{ nm}$) so neighbouring square drumheads are joined by thin **$a - h\_{\text{full}} = 100\text{ nm}$ bridges**.

Because `dim=2` extrusions split a periodic edge whenever an internal cutout touches $x = 0$ or $x = a$, complex unit cells whose snowflake cuts straddle unit-cell boundaries are built cleanly in `nyx v0.2.0` as **`dim=3` planar sketches extruded along `Y` with `set_mesh(sweep=[...])`**, matching opposite periodic boundary faces automatically while retaining the $(x, z)$ slab orientation.
{% </callout> %}

---

## Square Cross Crystal: Large Phononic Gap, No Photonic Gap

The cross crystal acts like a lumped spring–mass lattice in 2D: narrow $100\text{ nm}$ connectors lower the stiffness between massive square silicon drumheads, pulling acoustic branches down while keeping internal drumhead resonances around $7\text{–}8\text{ GHz}$. Mechanically this opens a $22.8\%$ full bandgap, yet optically the continuous crossed dielectric ribs support leaky and guided TE-like modes across the entire band.

{% <gui_code id="app-omc-cross" title="Cross Crystal Phononic Brillouin-Zone Sweep" cli="nyx run cross_phononic.nys --workspace ."> %}
1. Create a **2D swept project** (**Setup → Dimensions = 2**, target `h = 45 nm`). Add parameters `a = 500e-9`, `h_arm = 400e-9`, `w_arm = 100e-9`.
2. Draw `cell` (`[0, 0] → [a, a]`), the two orthogonal arms `arm_x` and `arm_z`, combine them with **Union (`cross`)**, and map **Overlay**: background `Si` (`cell`) + void `Air` (`cross`).
3. Define **Periodic Pairs** on `name(cell.left) ↔ name(cell.right)` and `name(cell.bottom) ↔ name(cell.top)`.
4. Under **Mesh**, assign a 3-layer **Sweep** (`thickness = 220 nm`, `n = 3`) with `active_domains = ["Si"]` on **Physics (`sms`, order = 2, n_modes = 14, f_search = 4.2 GHz)**.
5. Sweep `(px, pz)` along $\Gamma \to X \to M \to \Gamma$, then render `cutaway3d` (`repeat_periodic = 2`) at $X$.
---CODE---
```python
import math

a = 500e-9
d = 220e-9
h_arm = 400e-9
w_arm = 100e-9

nyx.project_new(dim=2, h=45e-9, title="Cross Crystal Phononic Bands (d=220nm, a=500nm)")
nyx.set_param(name="a", value=a)
nyx.set_param(name="h_arm", value=h_arm)
nyx.set_param(name="w_arm", value=w_arm)

nyx.add_rect(name="cell", min=[0.0, 0.0], max=["a", "a"])
nyx.add_rect(name="arm_x", min=["(a - h_arm)/2", "(a - w_arm)/2"], max=["(a + h_arm)/2", "(a + w_arm)/2"])
nyx.add_rect(name="arm_z", min=["(a - w_arm)/2", "(a - h_arm)/2"], max=["(a + w_arm)/2", "(a + h_arm)/2"])
nyx.add_union(name="cross", ids=["arm_x", "arm_z"])
nyx.add_overlay(
    name="regions",
    regions=[{"name": "Si", "input": "cell"}, {"name": "Air", "input": "cross"}],
)
nyx.add_periodic(name="px", sel_a="name(cell.left)", sel_b="name(cell.right)", translation=["a", 0.0, 0.0])
nyx.add_periodic(name="pz", sel_a="name(cell.bottom)", sel_b="name(cell.top)", translation=[0.0, 0.0, "a"])

nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 14, "f_search": 4.2e9})
nyx.set_mesh(h=45e-9, sweep=[{"thickness": d, "n": 3}])
nyx.set_mesh(physics="sms", h=45e-9, active_domains=["Si"], sweep=[{"thickness": d, "n": 3}])

mat_iso = {"E": 1.7e11, "nu": 0.28, "rho": 2329.0}

# Brillouin zone path: Gamma(0,0) -> X(pi,0) -> M(pi,pi) -> Gamma(0,0)
n_leg = 5
kpts = []
for i in range(n_leg):
    t = i / n_leg
    kpts.append([t, t * math.pi, 0.0])
for i in range(n_leg):
    t = i / n_leg
    kpts.append([1.0 + t, math.pi, t * math.pi])
for i in range(n_leg + 1):
    t = i / n_leg
    kpts.append([2.0 + t * math.sqrt(2.0), math.pi * (1.0 - t), math.pi * (1.0 - t)])

for s, px, pz in kpts:
    nyx.set_problem(
        physics="sms",
        problem={
            "physics": "sms",
            "order": 2,
            "study": {"kind": "eigenfrequency", "params": {"n_modes": 14, "f_search": 4.2e9}},
            "materials": {"Si": mat_iso},
            "bcs": [
                {"kind": "periodic", "on": "name(cell.left)", "params": {"dest": "name(cell.right)", "phase": px}},
                {"kind": "periodic", "on": "name(cell.bottom)", "params": {"dest": "name(cell.top)", "phase": pz}},
            ],
        },
    )
    nyx.solve_run(physics="sms", force=True)
    info = nyx.result_info(physics="sms")[0]
    ghz = [round(sol["value"] / 1e9, 4) for sol in info["solutions"] if sol["value"] is not None]
    print("KPT", round(s, 3), "DOFS", info["dofs"], "SEC", round(info["seconds"], 2), "GHZ", ghz[:10])
    if abs(px - math.pi) < 1e-4 and abs(pz) < 1e-4:
        nyx.figure(
            physics="sms", kind="cutaway3d", modes=[8],
            path="cross_mech_x_mode8.png", cmap="inferno",
            scale=2.0, repeat_periodic=2, show_edges="regions",
        )
        nyx.project_save(path="cross_phononic_x.nyx.json")
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_cross_bands.png" number="PLATE A1" alt="Cross crystal TE-like optical dispersion and isotropic vs cubic phononic dispersion" caption="**(a)** Guided TE-like modes (`Ey_share < 25%`) and above-light-line slab resonances (`Si > 50%`) confirm that no TE photonic gap opens in the cross crystal. **(b)** Full 3D elastic bands show a 5.44–6.84 GHz (22.8%) gap for isotropic silicon and a narrowed 5.93–6.51 GHz (9.3%) gap under cubic `[100]` silicon anisotropy." meta="Cross Crystal · Optical & Phononic" /> }}

{{ <plate src="figures/app_omc_cross_mech.png" number="PLATE A2" alt="Genuine nyx 3D cutaway render of cross crystal mode 8 at X (8.156 GHz)" caption="Native `nyx.figure(kind='cutaway3d', repeat_periodic=2)` render of the cross crystal upper drumhead resonance (8.156 GHz at X, 13,272 quadratic DOFs), illustrating displacement concentration inside the square pads relative to the 100 nm connectors." meta="nyx 3D Render · sms::eigenfrequency" /> }}

{% <solver_log cmd="nyx run cross_phononic.nys --workspace ws" title="CROSS CRYSTAL PHONONIC SWEEP STDOUT (13,272 P2 DOFs)"> %}
KPT 0.0 DOFS 13272 SEC 1.2 GHZ [0.0, 0.0, 0.0, 4.2178, 4.219, 5.3229, 5.4431, 6.8422, 8.2365, 8.3479]
...
KPT 1.0 DOFS 13272 SEC 1.09 GHZ [1.8493, 1.9, 2.2016, 3.6095, 4.0716, 4.6049, 5.176, 8.1562, 8.3383, 8.6978]
...
KPT 2.0 DOFS 13272 SEC 1.1 GHZ [1.2104, 2.4222, 2.4315, 3.2007, 4.9104, 4.9117, 4.9352, 8.2776, 8.3876, 8.403]
64 engine commands in 21.25 s
{% </solver_log> %}

---

## Hexagonal Snowflake Crystal: Simultaneous Photonic & Phononic Gaps

Replacing square holes with six-arm **snowflake slots** ($r = 200\text{ nm}$, arm width $w = 75\text{ nm}$, pitch $a = 500\text{ nm}$) partitions the silicon slab into triangular islands joined by narrow links. Dielectric connectivity remains favourable for TE-like in-plane electric fields while isolating the triangular drumheads mechanically.

We construct a rectangular two-site **orthorhombic supercell** of width $L\_x = a = 500\text{ nm}$ and height $L\_z = \sqrt{3}\,a = 866.0254\text{ nm}$ containing one central snowflake and two split half-snowflakes along $x = 0, a$. Mapping the hexagonal irreducible Brillouin zone path $\Gamma \to M \to K \to \Gamma$ onto rectangular Bloch phases yields:

- $\Gamma = (0, 0)$, $M = (\pi, \pi)$ with path length $2\pi / (\sqrt{3}a)$, and $K = (4\pi/3, 0)$ with light-line frequency $f\_{\text{light}}(K) = \frac{2c}{3a} = 399.7\text{ THz}$ and $f\_{\text{light}}(M) = \frac{c}{\sqrt{3}a} = 346.2\text{ THz}$.
- For **TE-like even optical bands**, half the vertical slab ($y \in [0, 110\text{ nm}]$) plus $600\text{ nm}$ air cladding is solved with a `pmc` symmetry condition on `ymin`.

{% <gui_code id="app-omc-snowflake" title="Hexagonal Snowflake Supercell: Optical TE & Phononic Solves" cli="nyx run snowflake_photonic.nys --workspace . --seconds 600"> %}
1. Set **Dimensions = 3** (`h = 55 nm`) and add the 2D supercell rectangle `[0, 0] → [a, sqrt(3)*a]` minus the central polygon and two edge-clamped half-polygons.
2. **Extrude (`axis="Y"`)** `si2d` across `[0, d/2]` (half-slab optical) inside an air box `[0, d/2 + 600 nm]`, then overlay `Air` and `Si`.
3. Define orthogonal periodic pairs along `plane(x = 0) ↔ plane(x = 5e-7)` and `plane(z = 0) ↔ plane(z = 8.660254e-7)`.
4. Add a graded 3-zone vertical **Sweep** (`110 nm / 1`, `200 nm / 1`, `400 nm / 2`) so fine vertical resolution stays concentrated inside the slab.
5. Solve `ems::cavity` (`pmc` on `ymin`) across $\Gamma \to M \to K \to \Gamma$, and run full-slab `sms::eigenfrequency` (`active_domains=["Si"]` without air box) for isotropic and cubic `[100]` silicon.
---CODE---
```python
import math

def snowflake_pts(cx, cz, r, w):
    pts = []
    for m in range(6):
        th = math.radians(60.0 * m)
        ux, uz = math.cos(th), math.sin(th)
        vx, vz = -math.sin(th), math.cos(th)
        pts.append([cx + r * ux - 0.5 * w * vx, cz + r * uz - 0.5 * w * vz])
        pts.append([cx + r * ux + 0.5 * w * vx, cz + r * uz + 0.5 * w * vz])
        al = math.radians(60.0 * m + 30.0)
        pts.append([cx + w * math.cos(al), cz + w * math.sin(al)])
    return pts

a = 500e-9
lz = math.sqrt(3.0) * a
d_half = 110e-9
h_air = 600e-9
r, w = 200e-9, 75e-9

p_mid = snowflake_pts(0.5 * a, 0.25 * lz, r, w)
fl = snowflake_pts(0.0, 0.75 * lz, r, w)
fr = snowflake_pts(a, 0.75 * lz, r, w)
fl[14][0] = fl[5][0] = 0.0
fr[5][0] = fr[14][0] = a
p_left = [fl[14], fl[15], fl[16], fl[17], fl[0], fl[1], fl[2], fl[3], fl[4], fl[5]]
p_right = [fr[5], fr[6], fr[7], fr[8], fr[9], fr[10], fr[11], fr[12], fr[13], fr[14]]

nyx.project_new(dim=3, h=55e-9, title="Snowflake Crystal Photonic TE-like Bands (n=3.4)")
nyx.add_rect(name="cell2d", min=[0.0, 0.0], max=[a, lz])
nyx.add_polygon(name="sf_mid2d", pts=p_mid)
nyx.add_polygon(name="sf_left2d", pts=p_left)
nyx.add_polygon(name="sf_right2d", pts=p_right)
nyx.add_difference(name="si2d", a="cell2d", b=["sf_mid2d", "sf_left2d", "sf_right2d"])

nyx.add_box(name="air_box", min=[0.0, 0.0, 0.0], max=[a, d_half + h_air, lz])
nyx.add_extrude(name="si_half", profile="si2d", axis="Y", **{"from": 0.0, "to": d_half})
nyx.add_overlay(name="regions", regions=[{"name": "Air", "input": "air_box"}, {"name": "Si", "input": "si_half"}])
nyx.add_periodic(name="px", sel_a="outer & plane(x = 0)", sel_b="outer & plane(x = 5e-7)", translation=[a, 0.0, 0.0])
nyx.add_periodic(name="pz", sel_a="outer & plane(z = 0)", sel_b="outer & plane(z = 8.660254037844387e-7)", translation=[0.0, 0.0, lz])

nyx.add_physics(physics="ems", study="cavity", order=2, study_params={"n_modes": 14, "f_search": 2.0e14})
nyx.set_mesh(h=55e-9, sweep=[{"thickness": d_half, "n": 1}, {"thickness": 200e-9, "n": 1}, {"thickness": 400e-9, "n": 2}])
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_snowflake_bands.png" number="PLATE A3" alt="Snowflake crystal TE-like optical bandgap and complete 0 to 10.8 GHz phononic bandgap" caption="**(a)** Simultaneous **TE photonic bandgap from 184.51 to 232.04 THz (22.8%)** bounded below the supercell light cone (346.2 THz at M, 399.7 THz at K). **(b)** Complete 0–10.8 GHz phononic dispersion combining low-band and gap sweeps: **7.80–10.01 GHz (24.7%)** in isotropic Si and **7.46–9.63 GHz (25.4%)** in cubic `[100]` Si." meta="Hexagonal Snowflake · Dual Bandgap" /> }}

Notice the effect of silicon crystal anisotropy in Plate A3(b): switching from isotropic $E = 170\text{ GPa}$ to cubic `[100]` silicon softens shear compliance along $\langle 100 \rangle$, shifting the full phononic gap downward by roughly $0.35\text{ GHz}$ while slightly widening its relative gap-to-midgap ratio from $24.7\%$ to $25.4\%$.

---

## $W1$-Like Snowflake Waveguide & Opposing Radius Tuning

Removing one horizontal row of snowflakes and drawing the two half-lattices inward by $W = 200\text{ nm}$ (with waveguide snowflake radius $r = 210\text{ nm}$) creates a solid line-defect channel. Sweeping $k\_x a / \pi \in [0, 1]$ pulls guided optical and mechanical defect branches into their respective bulk bandgaps:

- **Optical waveguide ($63{,}890$ DOFs, $2.5\text{–}3.8\text{ s}$ per $k\_x$ point):** At the zone edge $X$, the guided even (`E`) and odd (`O`, diamond-shaped intensity profile) TE modes sit cleanly below the light line at **$189.47\text{ THz}$** ($E\_y = 1.0\%$, $\text{Si} = 80.8\%$) and **$210.62\text{ THz}$** ($E\_y = 1.7\%$, $\text{Si} = 67.7\%$).
- **Mechanical waveguide ($41{,}505$ DOFs, $3.3\text{–}3.9\text{ s}$ per $k\_x$ point):** Tightly bound breathing modes form nearly dispersionless bands across $9.11\text{–}9.28\text{ GHz}$.
- **Why a gentle radius taper confines a cavity:** Sweeping $r \in \{200, 210, 220\}\text{ nm}$ moves the optical $X$-point `O` mode **upward** by $+10.2\text{ THz}$ ($205.49 \to 210.62 \to 215.70\text{ THz}$) because enlarging the air cutouts lowers the effective index, whereas the guided mechanical breathing frequency shifts **downward** ($9.221 \to 9.214 \to 9.103\text{ GHz}$) because thinner inter-snowflake struts soften the breathing spring. Decreasing $r$ slowly toward the centre of a $W1$ waveguide therefore traps **both** $205\text{ THz}$ photons and $9.3\text{ GHz}$ phonons in the same defect region.

{% <gui_code id="app-omc-wg" title="W1 Waveguide Dispersion & Opposing Radius-Tuning Sweep" cli="nyx run w1_waveguide_bands.nys --workspace ."> %}
1. Parameterise a 7-row supercell spanning `z in [-z_max, +z_max]` (`z_max = 2*sqrt(3)*a - W`, `W = 200 nm`), placing three symmetric rows (`±z1, ±z2, ±z3`) around the solid waveguide core.
2. Add a single **Periodic Pair** along the propagation direction `x = 0 ↔ x = a` and sweep `px = ka * pi` across `ka in [0, 0.25, 0.50, 0.65, 0.78, 0.90, 1.0]`.
3. Solve `sms::eigenfrequency` on `active_domains=["Si"]` (`h = 52 nm`), then switch to `ems::cavity` on the half-slab cladding mesh (`h = 70 nm`, `pmc` on `ymin`) to inspect `Ey share` and `share in Si`.
4. Loop `r in [200e-9, 210e-9, 220e-9]` at `X` (optical) and `Gamma` (mechanical) to verify opposing tuning slopes.
---CODE---
```python
import math

def snowflake_pts(cx, cz, r, w):
    pts = []
    for m in range(6):
        th = math.radians(60.0 * m)
        ux, uz = math.cos(th), math.sin(th)
        vx, vz = -math.sin(th), math.cos(th)
        pts.append([cx + r * ux - 0.5 * w * vx, cz + r * uz - 0.5 * w * vz])
        pts.append([cx + r * ux + 0.5 * w * vx, cz + r * uz + 0.5 * w * vz])
        al = math.radians(60.0 * m + 30.0)
        pts.append([cx + w * math.cos(al), cz + w * math.sin(al)])
    return pts

a, d, r, w, W = 500e-9, 220e-9, 210e-9, 75e-9, 200e-9
s3 = math.sqrt(3.0)
z_max = 2.0 * s3 * a - W
z1, z2, z3 = 0.5 * s3 * a - W, s3 * a - W, 1.5 * s3 * a - W

nyx.project_new(dim=3, h=52e-9, title="W1 Snowflake Waveguide Dispersion")
nyx.add_rect(name="cell2d", min=[0.0, -z_max], max=[a, z_max])
holes = []
for sgn, tag in [(1.0, "p"), (-1.0, "m")]:
    for idx, zc in [(1, sgn * z1), (3, sgn * z3)]:
        nm = f"sf{idx}_{tag}"
        nyx.add_polygon(name=nm, pts=snowflake_pts(0.5 * a, zc, r, w))
        holes.append(nm)
    fl = snowflake_pts(0.0, sgn * z2, r, w); fl[14][0] = fl[5][0] = 0.0
    fr = snowflake_pts(a, sgn * z2, r, w); fr[5][0] = fr[14][0] = a
    nyx.add_polygon(name="sf2l_" + tag, pts=[fl[14], fl[15], fl[16], fl[17], fl[0], fl[1], fl[2], fl[3], fl[4], fl[5]])
    nyx.add_polygon(name="sf2r_" + tag, pts=[fr[5], fr[6], fr[7], fr[8], fr[9], fr[10], fr[11], fr[12], fr[13], fr[14]])
    holes.extend(["sf2l_" + tag, "sf2r_" + tag])
nyx.add_difference(name="si2d", a="cell2d", b=holes)
nyx.add_box(name="air_slab", min=[0.0, 0.0, -z_max], max=[a, d, z_max])
nyx.add_extrude(name="si_slab", profile="si2d", axis="Y", **{"from": 0.0, "to": d})
nyx.add_overlay(name="regions", regions=[{"name": "Air", "input": "air_slab"}, {"name": "Si", "input": "si_slab"}])
nyx.add_periodic(name="px", sel_a="outer & plane(x = 0)", sel_b="outer & plane(x = 5e-7)", translation=[a, 0.0, 0.0])
nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 18, "f_search": 8.4e9})
nyx.set_mesh(physics="sms", h=52e-9, active_domains=["Si"], sweep=[{"thickness": d, "n": 2}])
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_wg_bands_tuning.png" number="PLATE A4" alt="W1 waveguide optical and mechanical dispersion, opposing radius tuning slopes, and optomechanical coupling breakdown" caption="**(a)** W1 optical (189.5 and 210.6 THz at X) and mechanical (~9.2–9.3 GHz) defect bands inside the bulk bandgaps (light grey marks the optical light cone). **(b)** Opposing radius slopes across r = 200–220 nm enable simultaneous dual-mode confinement. **(c)** Per-unit-cell cross-mesh optomechanical coupling g0/2π = g_MB/2π + g_PE/2π between the full-slab X-point O optical mode (206.9 THz) and Gamma-point mechanical modes m3–m8." meta="W1 Waveguide · Tuning & Coupling" /> }}

---

## Cross-Mesh Optomechanical Coupling ($g\_{\mathrm{MB}} + g\_{\mathrm{PE}}$)

To evaluate moving-boundary ($g\_{\mathrm{MB}}$) and anisotropic photoelastic ($g\_{\mathrm{PE}}$) coupling without distorting modal normalisation by a symmetry plane, both physics live on the **same full symmetric silicon membrane** ($y \in [-110\text{ nm}, +110\text{ nm}]$):

1. `ems::cavity` ($p\_x = \pi$, $80{,}762$ P2 Nédélec DOFs on Si + air cladding, $14.9\text{ s}$) isolates the $X$-point `O` optical mode at **$206.921\text{ THz}$** ($E\_y = 1.7\%$, $\text{Si} = 68.1\%$).
2. `sms::eigenfrequency` ($p\_x = 0$, $38{,}775$ P2 solid DOFs on `active_domains=["Si"]`, $2.3\text{ s}$) solves `"silicon"` with Hopcroft cubic elasticity around $9.1\text{ GHz}$.
3. `nyx.analyse(analysis="optomechanics", ...)` transfers fields across the independent optical and mechanical tetrahedral meshes and integrates both the Johnson moving-boundary surface integral and the anisotropic $\delta\varepsilon\_{ij} = -\varepsilon\_0 n^4 p\_{ijkl} S\_{kl}$ photoelastic volume overlap.

{% <gui_code id="app-omc-coupling" title="Full-Slab Cross-Mesh Optomechanical Analysis" cli="nyx run w1_optomechanics.nys --workspace . --seconds 300"> %}
1. Build the **full symmetric slab** `[-d/2, +d/2]` centred inside a symmetric air cladding `[-d/2 - 450 nm, +d/2 + 450 nm]` using a 3-zone vertical `sweep` (`450 nm / 1`, `220 nm / 2`, `450 nm / 1`).
2. Add **both** physics in one project: `ems::cavity` (`px = pi`) on `"silicon"` + `Air`, and `sms::eigenfrequency` (`px = 0`, `active_domains=["Si"]`) on `"silicon"`.
3. Click **Solve All** (`nyx.solve_run()`), then open **Results → Analysis → Optomechanics** and pair the $X$-point `O` optical mode (`OPT m4`) with the $\Gamma$-point mechanical breathing modes (`m3..m8`).
4. Export $y = 0$ midplane slices (`kind="slice3d"`, `repeat_periodic=4`) for side-by-side field verification.
---CODE---
```python
# Continuing from the full-slab W1 geometry and Regions ["Air", "Si"] ...
sweep_layers = [{"thickness": 450e-9, "n": 1}, {"thickness": 220e-9, "n": 2}, {"thickness": 450e-9, "n": 1}]

nyx.add_physics(physics="ems", study="cavity", order=2, study_params={"n_modes": 8, "f_search": 2.0e14})
nyx.set_mesh(h=72e-9, sweep=sweep_layers)
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="Air", material={"eps_r": 1.0})
nyx.add_condition(physics="ems", on="outer & plane(x = 0)", kind="periodic", params={"dest": "outer & plane(x = 5e-7)", "phase": math.pi})

nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 12, "f_search": 9.1e9})
nyx.set_mesh(physics="sms", h=55e-9, active_domains=["Si"], sweep=sweep_layers)
nyx.set_material(physics="sms", region="Si", material="silicon")
nyx.add_condition(physics="sms", on="outer & plane(x = 0)", kind="periodic", params={"dest": "outer & plane(x = 5e-7)", "phase": 0.0})

nyx.check_project()
nyx.solve_run()

rep = nyx.analyse(
    analysis="optomechanics",
    physics="ems",
    params={"optical_physics": "ems", "mechanical_physics": "sms", "optical_mode": 4, "mechanical_mode": 3},
)
print("m_eff (fg)=", rep["m_eff_kg"] * 1e18, "g_mb (kHz)=", rep["g_mb_hz"] / 1e3, "g_pe (kHz)=", rep["g_pe_hz"] / 1e3, "g_0 (kHz)=", rep["g_0_hz"] / 1e3)
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_wg_optical.png" number="PLATE A5" alt="Genuine nyx 3D slice render of the W1 X-point O-symmetry optical mode at 206.921 THz" caption="Native `nyx.figure(kind='slice3d', plane='y', at=0.0, repeat_periodic=4)` render of the full-slab `ems::cavity` X-point O optical mode at **206.921 THz** (68% in Si, 80,762 P2 Nédélec DOFs, 4x periodic tiling)." meta="nyx 3D Render · ems::cavity" /> }}

{{ <plate src="figures/app_omc_wg_mech.png" number="PLATE A6" alt="Genuine nyx 3D slice render of the W1 Gamma-point core-localised mechanical mode m3 at 9.312 GHz" caption="Native `nyx.figure(kind='slice3d', plane='y', at=0.0, repeat_periodic=4)` render of `sms::eigenfrequency` mode `m3` at **9.312 GHz** (38,775 P2 solid DOFs), co-localised in the exact central four-diamond waveguide lobes as Plate A5 (`g_MB/2π = -229.2 kHz`, `g_0/2π = -222.1 kHz`)." meta="nyx 3D Render · sms::eigenfrequency" /> }}

{% <solver_log cmd="nyx run w1_optomechanics.nys --workspace ws --seconds 300" title="CROSS-MESH OPTOMECHANICS OUTPUT (OPT m4 @ 206.921 THz)"> %}
OPT_DOFS= 80762 SEC= 14.9
  OPT m3: 186.327 THz (Ey=0.010, Si=0.811)
  OPT m4: 206.921 THz (Ey=0.017, Si=0.681)
MECH_DOFS= 38775 SEC= 2.3
  MECH m3: 9.3118 GHz -> m_eff = 2.84 fg, x_zpf = 17.81 fm, g_MB = -229.2 kHz, g_PE = +7.1 kHz, g_0 = -222.1 kHz
  MECH m6: 9.3659 GHz -> m_eff = 4.66 fg, x_zpf = 13.87 fm, g_MB = -121.1 kHz, g_PE = -64.1 kHz, g_0 = -185.2 kHz
  MECH m8: 9.4268 GHz -> m_eff = 5.79 fg, x_zpf = 12.40 fm, g_MB = -184.2 kHz, g_PE = -93.2 kHz, g_0 = -277.4 kHz
38 engine commands in 140.31 s
{% </solver_log> %}

Notice two complementary mechanisms revealed in Plate A4(c):

- **`MECH m3` ($9.312\text{ GHz}$):** Pureest waveguide-core pinching motion (Plate A6), maximising boundary-motion overlap at **$g\_{\mathrm{MB}}/2\pi = -229.2\text{ kHz}$** ($m\_{\text{eff}} = 2.84\text{ fg}$) with a minor $3\%$ photoelastic cancellation ($g\_{\mathrm{PE}}/2\pi = +7.1\text{ kHz}$).
- **`MECH m8` ($9.427\text{ GHz}$):** Hybridised triangle-vertex breathing places high shear and normal strain inside the optical field maximum, so both terms add **constructively** ($g\_{\mathrm{MB}}/2\pi = -184.2\text{ kHz}$ + $g\_{\mathrm{PE}}/2\pi = -93.2\text{ kHz}$), reaching **$|g\_0|/2\pi = 277.4\text{ kHz}$** per $500\text{ nm}$ unit cell.

---

## Quantitative Summary vs Safavi-Naeini & Painter (2010)

| Quantity | Geometry & Material | `nyx v0.2.0` (`P2` 3D FEM) | Paper Benchmark (2010) | Notes |
|---|---|---|---|---|
| **Cross phononic gap** | `(d,h_full,w,a) = (220,400,100,500) nm`, Iso Si | **`5.44 – 6.84 GHz`** (`22.8%`) | `5.3 – 6.8 GHz` | `13,272` DOFs, `1.1–1.2 s/pt` |
| **Cross phononic gap** | Same geometry, Cubic `[100]` Si | **`5.93 – 6.51 GHz`** (`9.3%`) | — | Hopcroft 2010 stiffness tensor |
| **Cross optical TE** | Same geometry, $n = 3.4$ | **No full TE gap** | No full TE gap | Leaky slab bands down to `188.6 THz` |
| **Snowflake phononic gap** | `(220, 200, 75, 500) nm`, Iso Si | **`7.80 – 10.01 GHz`** (`24.7%`) | `7.7 – 9.8 GHz` | `12,750` DOFs, `1.0–2.1 s/pt` |
| **Snowflake phononic gap** | Same geometry, Cubic `[100]` Si | **`7.46 – 9.63 GHz`** (`25.4%`) | — | Softened $\langle 100 \rangle$ shear |
| **Snowflake optical TE gap** | Same geometry, $n = 3.4$ (`pmc`) | **`184.5 – 232.0 THz`** (`22.8%`) | `~183 – 231 THz` | `38,402` DOFs, below $\sqrt{3}a$ light line |
| **W1 guided `E` / `O` opt. ($X$)** | `r = 210 nm, W = 200 nm`, half-slab | **`189.47 / 210.62 THz`** | `~209 THz` (`O`) | Full-slab `O` = **`206.921 THz`** |
| **W1 guided mech. ($\Gamma$)** | Same W1 unit cell, Iso Si | **`9.11 – 9.28 GHz`** | `~9.1 – 9.3 GHz` | Flat breathing defect bands |
| **Opposing radius tuning** | $r = 200 \to 220\text{ nm}$ | Opt `O`: `+10.2 THz`; Mech: `-0.12 GHz` | Opposing slopes | Enables taper cavity |
| **Coupling $g\_0/2\pi$ (unit cell)** | W1 full slab, Cubic `[100]` Si | **`-222.1 kHz`** (`m3`), **`-277.4 kHz`** (`m8`) | `292 kHz` ($g\_{\mathrm{MB}}$ cavity) / `382 kHz` (opt.) | Periodic $a = 500\text{ nm}$ cell vs tapered 3D cavity |

{% <callout title="Current nyx v0.2.0 Workflow Notes" kind="limit"> %}
1. **Unit-cell vs finite tapered cavity:** The coupling calculation in Section 5 evaluates a single $a = 500\text{ nm}$ periodic unit cell (`m_eff = 2.84–5.79 fg`) rather than a multi-period tapered cavity supercell (`m_eff = 3.85 fg` in the paper); extending the same cross-mesh workflow to a finite 11-cell taper scales only the supercell length while keeping the identical `ems + sms + analyse("optomechanics")` pipeline.
2. **Sweeping & band plotting:** Every FEM solve, field slice, and coupling integral above ran inside native `*.nys` scripts via `nyx run`, while the 2D $k$-path dispersion curves (`PLATE A1, A3, A4`) were plotted externally from `nyx.result_info()` outputs because `nyx.figure` currently focuses on 2D/3D field views rather than 1D $E(k)$ band diagrams.
{% </callout> %}
