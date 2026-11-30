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

{% <callout title="Cross Crystal (d, h, w, a) Notation & Swept Wafer-Frame Meshing" kind="note"> %}
In Safavi-Naeini & Painter (2010), Fig. 1 labels the quasi-1D chain with half-arm $h = 200\text{ nm}$ (connectors $a - 2h$), whereas the 2D cross crystal in Figs. 3(c) and 4 uses $h/a = 0.8$ ($h\_{\text{full}} = 400\text{ nm}$, $w = 100\text{ nm}$) so neighbouring square drumheads are joined by thin **$a - h\_{\text{full}} = 100\text{ nm}$ bridges**.

To guarantee identical periodic boundary discretisation even when internal cutouts split the outer unit-cell walls at $x = 0$ and $x = a$, every crystal slab in this benchmark is modelled in the **true $(x, y)$ wafer frame** (`dim=3`, 2D cross-section extruded via `add_extrude(..., axis="Z")`) and meshed with **`set_mesh(..., sweep=[...], sweep_axis="Z")`**. This extrudes conformal 2D triangles cleanly along the $z$ thickness while pairing opposite periodic walls automatically.
{% </callout> %}

---

## Square Cross Crystal: Large Phononic Gap, No Photonic Gap

The cross crystal acts like a lumped spring–mass lattice in 2D: narrow $100\text{ nm}$ connectors lower the stiffness between massive square silicon drumheads, pulling acoustic branches down while keeping internal drumhead resonances around $7\text{–}8\text{ GHz}$. Mechanically this opens a $22.8\%$ full bandgap, yet optically the continuous crossed dielectric ribs support leaky and guided TE-like modes across the entire band.

{% <gui_code id="app-omc-cross" title="Cross Crystal Phononic Brillouin-Zone Sweep" cli="nyx run cross_phononic_z.nys --workspace ."> %}
1. Create a **3D project** (**Setup → Dimensions = 3**, target `h = 45 nm`). Add `a = 500e-9`, `d = 220e-9`, `h_arm = 400e-9`, `w_arm = 100e-9`.
2. Draw the 2D square `cell2d` (`[0, 0] → [a, a]`) and orthogonal arms `arm_x`, `arm_y`, combine via **Union (`cross2d`)**, subtract with **Difference (`si2d`)**, and **Extrude (`axis="Z"`, `[0, d]`)** into `si_slab` mapped to region `Si`.
3. Define **Periodic Pairs** on `outer & plane(x = 0) ↔ outer & plane(x = 5e-7)` and `outer & plane(y = 0) ↔ outer & plane(y = 5e-7)`.
4. Under **Mesh**, assign a 3-layer **Sweep** (`thickness = 220 nm`, `n = 3`) with **`sweep_axis = "Z"`** on **Physics (`sms`, order = 2, n_modes = 14, f_search = 4.2 GHz)**.
5. Sweep `(px, py)` along $\Gamma \to X \to M \to \Gamma$ for isotropic and cubic `[100]` silicon, then render `cutaway3d` (`repeat_periodic = 2`) at $X$.
---CODE---
```python
import math

a = 500e-9
d = 220e-9
h_arm = 400e-9
w_arm = 100e-9

nyx.project_new(dim=3, h=45e-9, title="Cross Crystal Phononic Bands (Wafer XY, sweep_axis=Z)")
nyx.add_rect(name="cell2d", min=[0.0, 0.0], max=[a, a])
nyx.add_rect(name="arm_x", min=[0.5 * (a - h_arm), 0.5 * (a - w_arm)], max=[0.5 * (a + h_arm), 0.5 * (a + w_arm)])
nyx.add_rect(name="arm_y", min=[0.5 * (a - w_arm), 0.5 * (a - h_arm)], max=[0.5 * (a + w_arm), 0.5 * (a + h_arm)])
nyx.add_union(name="cross2d", ids=["arm_x", "arm_y"])
nyx.add_difference(name="si2d", a="cell2d", b=["cross2d"])
nyx.add_extrude(name="si_slab", profile="si2d", axis="Z", **{"from": 0.0, "to": d})
nyx.add_overlay(name="regions", regions=[{"name": "Si", "input": "si_slab"}])
nyx.add_periodic(name="px", sel_a="outer & plane(x = 0)", sel_b="outer & plane(x = 5e-7)", translation=[a, 0.0, 0.0])
nyx.add_periodic(name="py", sel_a="outer & plane(y = 0)", sel_b="outer & plane(y = 5e-7)", translation=[0.0, a, 0.0])

nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 14, "f_search": 4.2e9})
nyx.set_mesh(h=45e-9, sweep=[{"thickness": d, "n": 3}], sweep_axis="Z")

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

def run_mat(tag, mat_spec):
    rows = []
    for s, px, py in kpts:
        nyx.set_problem(
            physics="sms",
            problem={
                "physics": "sms",
                "order": 2,
                "study": {"kind": "eigenfrequency", "params": {"n_modes": 14, "f_search": 4.2e9}},
                "materials": {"Si": mat_spec},
                "bcs": [
                    {"kind": "periodic", "on": "outer & plane(x = 0)", "params": {"dest": "outer & plane(x = 5e-7)", "phase": px}},
                    {"kind": "periodic", "on": "outer & plane(y = 0)", "params": {"dest": "outer & plane(y = 5e-7)", "phase": py}},
                ],
            },
        )
        nyx.solve_run(physics="sms", force=True)
        info = nyx.result_info(physics="sms")[0]
        freqs = [sol["value"] for sol in info["solutions"] if sol["value"] is not None]
        rows.append({"s": s, "px": px, "py": py, "dofs": info["dofs"], "seconds": info["seconds"], "freqs": freqs})
        if tag == "iso" and abs(px - math.pi) < 1e-4 and abs(py) < 1e-4:
            nyx.figure(
                physics="sms", kind="cutaway3d", modes=[8],
                path="cross_mech_x_mode8.png", cmap="inferno",
                scale=2.0, repeat_periodic=2, show_edges="regions",
            )
            nyx.project_save(path="cross_phononic_z_x.nyx.json")
    print("CROSS_Z_" + tag.upper() + "=" + repr(rows))

run_mat("iso", {"E": 1.7e11, "nu": 0.28, "rho": 2329.0})
run_mat("cubic", "silicon")
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_cross_bands.png" number="PLATE A1" alt="Cross crystal TE-like optical dispersion and isotropic vs cubic phononic dispersion" caption="**(a)** Guided TE-like modes (`Ez_share < 25%`) and above-light-line slab resonances (`Si > 50%`) confirm that no TE photonic gap opens in the cross crystal. **(b)** Full 3D elastic bands show a 5.44–6.84 GHz (22.8%) gap for isotropic silicon and a narrowed 5.93–6.51 GHz (9.3%) gap under cubic `[100]` silicon anisotropy." meta="Cross Crystal · Optical & Phononic" /> }}

{{ <plate src="figures/app_omc_cross_mech.png" number="PLATE A2" alt="Genuine nyx 3D cutaway render of cross crystal mode 8 at X (8.156 GHz)" caption="Native `nyx.figure(kind='cutaway3d', repeat_periodic=2)` render of the cross crystal upper drumhead resonance (mode 8, 8.156 GHz at X, 13,272 quadratic DOFs in the `(x, y, z)` wafer frame), illustrating displacement `|u|` concentration inside the square pads relative to the 100 nm connectors." meta="nyx 3D Render · sms::eigenfrequency" /> }}

{% <solver_log cmd="nyx run cross_phononic_z.nys --workspace ws_cross" title="CROSS CRYSTAL PHONONIC SWEEP STDOUT (13,272 P2 DOFs)"> %}
CROSS_Z_ISO=[{'s': 0.0, 'px': 0.0, 'py': 0.0, 'dofs': 13272, 'seconds': 3.42, 'freqs': [0.0, 0.0, 2215.9, 4.218e9, 4.219e9, 5.323e9, 5.443e9, 6.842e9, 8.237e9, ...]},
             ..., {'s': 1.0, 'px': 3.1416, 'py': 0.0, 'dofs': 13272, 'seconds': 2.37, 'freqs': [1.849e9, ..., 5.176e9, 8.156e9, 8.338e9, ...]}, ...]
CROSS_Z_CUBIC=[{'s': 0.0, 'px': 0.0, 'py': 0.0, 'dofs': 13272, 'seconds': 2.35, 'freqs': [0.0, 1329.0, 2227.9, 4.347e9, ..., 5.931e9, 6.508e9, ...]}, ...]
110 engine commands in 89.07 s
{% </solver_log> %}

---

## Hexagonal Snowflake Crystal: Simultaneous Photonic & Phononic Gaps

Replacing square holes with six-arm **snowflake slots** ($r = 200\text{ nm}$, arm width $w = 75\text{ nm}$, pitch $a = 500\text{ nm}$) partitions the silicon slab into triangular islands joined by narrow links. Dielectric connectivity remains favourable for TE-like in-plane electric fields while isolating the triangular drumheads mechanically.

We construct a rectangular two-site **orthorhombic supercell** of width $L\_x = a = 500\text{ nm}$ and height $L\_y = \sqrt{3}\,a = 866.0254\text{ nm}$ in the $(x, y)$ wafer plane, containing one central snowflake and two split half-snowflakes along $x = 0, a$. Mapping the hexagonal irreducible Brillouin zone path $\Gamma \to M \to K \to \Gamma$ onto rectangular Bloch phases yields:

- $\Gamma = (0, 0)$, $M = (\pi, \pi)$ with path length $2\pi / (\sqrt{3}a)$, and $K = (4\pi/3, 0)$ with light-line frequency $f\_{\text{light}}(K) = \frac{2c}{3a} = 399.7\text{ THz}$ and $f\_{\text{light}}(M) = \frac{c}{\sqrt{3}a} = 346.2\text{ THz}$.
- For **TE-like even optical bands**, half the vertical slab ($z \in [0, 110\text{ nm}]$) plus $600\text{ nm}$ air cladding is solved with a `pmc` symmetry condition on `zmin`.

{% <gui_code id="app-omc-snowflake" title="Hexagonal Snowflake Supercell: Optical TE & Phononic Solves" cli="nyx run snowflake_photonic_z.nys --workspace . --seconds 600"> %}
1. Set **Dimensions = 3** (`h = 55 nm`) and add the 2D supercell rectangle `[0, 0] → [a, sqrt(3)*a]` minus the central polygon and two edge-clamped half-polygons.
2. **Extrude (`axis="Z"`)** `si2d` across `[0, d/2]` (half-slab optical) inside an air box `[0, d/2 + 600 nm]`, then overlay `Air` and `Si`.
3. Define orthogonal periodic pairs along `outer & plane(x = 0) ↔ outer & plane(x = 5e-7)` and `outer & plane(y = 0) ↔ outer & plane(y = 8.660254037844387e-7)`.
4. Add a graded 3-zone vertical **Sweep** (`110 nm / 1`, `200 nm / 1`, `400 nm / 2`) with **`sweep_axis = "Z"`** so fine vertical resolution stays concentrated inside the slab.
5. Solve `ems::cavity` (`pmc` on `zmin`) across $\Gamma \to M \to K \to \Gamma$, and run full-slab `sms::eigenfrequency` (`si_slab` extruded along `"Z"` across `[0, 220 nm]`) for isotropic and cubic `[100]` silicon.
---CODE---
```python
import math

def snowflake_pts(cx, cy, r, w):
    pts = []
    for m in range(6):
        th = math.radians(60.0 * m)
        ux, uy = math.cos(th), math.sin(th)
        vx, vy = -math.sin(th), math.cos(th)
        pts.append([cx + r * ux - 0.5 * w * vx, cy + r * uy - 0.5 * w * vy])
        pts.append([cx + r * ux + 0.5 * w * vx, cy + r * uy + 0.5 * w * vy])
        al = math.radians(60.0 * m + 30.0)
        pts.append([cx + w * math.cos(al), cy + w * math.sin(al)])
    return pts

a = 500e-9
ly = math.sqrt(3.0) * a
d_half = 110e-9
h_air = 600e-9
r, w = 200e-9, 75e-9

p_mid = snowflake_pts(0.5 * a, 0.25 * ly, r, w)
fl = snowflake_pts(0.0, 0.75 * ly, r, w)
fr = snowflake_pts(a, 0.75 * ly, r, w)
fl[14][0] = fl[5][0] = 0.0
fr[5][0] = fr[14][0] = a
p_left = [fl[14], fl[15], fl[16], fl[17], fl[0], fl[1], fl[2], fl[3], fl[4], fl[5]]
p_right = [fr[5], fr[6], fr[7], fr[8], fr[9], fr[10], fr[11], fr[12], fr[13], fr[14]]

nyx.project_new(dim=3, h=55e-9, title="Snowflake Crystal Photonic TE-like Bands (Wafer Z, n=3.4)")
nyx.add_rect(name="cell2d", min=[0.0, 0.0], max=[a, ly])
nyx.add_polygon(name="sf_mid2d", pts=p_mid)
nyx.add_polygon(name="sf_left2d", pts=p_left)
nyx.add_polygon(name="sf_right2d", pts=p_right)
nyx.add_difference(name="si2d", a="cell2d", b=["sf_mid2d", "sf_left2d", "sf_right2d"])

nyx.add_box(name="air_box", min=[0.0, 0.0, 0.0], max=[a, ly, d_half + h_air])
nyx.add_extrude(name="si_half", profile="si2d", axis="Z", **{"from": 0.0, "to": d_half})
nyx.add_overlay(name="regions", regions=[{"name": "Air", "input": "air_box"}, {"name": "Si", "input": "si_half"}])
nyx.add_periodic(name="px", sel_a="outer & plane(x = 0)", sel_b="outer & plane(x = 5e-7)", translation=[a, 0.0, 0.0])
nyx.add_periodic(name="py", sel_a="outer & plane(y = 0)", sel_b="outer & plane(y = 8.660254037844387e-7)", translation=[0.0, ly, 0.0])

nyx.add_physics(physics="ems", study="cavity", order=2, study_params={"n_modes": 14, "f_search": 2.0e14})
nyx.set_mesh(
    h=55e-9,
    sweep=[{"thickness": d_half, "n": 1}, {"thickness": 200e-9, "n": 1}, {"thickness": 400e-9, "n": 2}],
    sweep_axis="Z",
)
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_snowflake_bands.png" number="PLATE A3" alt="Snowflake crystal TE-like optical bandgap and complete 0 to 10.8 GHz phononic bandgap" caption="**(a)** Simultaneous **TE photonic bandgap from 184.51 to 232.04 THz (22.8%)** bounded below the supercell light cone (346.2 THz at M, 399.7 THz at K), filtering `Ez_share < 25%`. **(b)** Complete 0–10.8 GHz phononic dispersion combining low-band and gap sweeps: **7.80–10.01 GHz (24.7%)** in isotropic Si and **7.46–9.63 GHz (25.4%)** in cubic `[100]` Si." meta="Hexagonal Snowflake · Dual Bandgap" /> }}

{{ <plate src="figures/app_omc_snowflake_mech.png" number="PLATE A4" alt="Genuine nyx 3D cutaway render of hexagonal snowflake mode 16 at Gamma (7.803 GHz)" caption="Native `nyx.figure(kind='cutaway3d', repeat_periodic=2)` render of the hexagonal snowflake lower phononic bandgap edge mode (mode 16, **7.803 GHz** at Γ, 12,750 quadratic DOFs, `sweep_axis='Z'`), illustrating displacement `|u|` localised on the narrow silicon links around the 75 nm snowflake slots while leaving the triangular drumhead islands stationary." meta="nyx 3D Render · sms::eigenfrequency" /> }}

Notice both the elastic physics in Plate A4 and silicon crystal anisotropy in Plate A3(b): switching from isotropic $E = 170\text{ GPa}$ to cubic `[100]` silicon softens shear compliance along $\langle 100 \rangle$, shifting the full phononic gap downward by roughly $0.35\text{ GHz}$ while slightly widening its relative gap-to-midgap ratio from $24.7\%$ to $25.4\%$.

---

## $W1$-Like Snowflake Waveguide & Opposing Radius Tuning

Removing one horizontal row of snowflakes and drawing the two half-lattices inward by $W = 200\text{ nm}$ (with waveguide snowflake radius $r = 210\text{ nm}$) creates a solid line-defect channel. Sweeping $k\_x a / \pi \in [0, 1]$ pulls guided optical and mechanical defect branches into their respective bulk bandgaps:

- **Optical waveguide ($63{,}890$ DOFs, $3.2\text{–}10.2\text{ s}$ per $k\_x$ point):** At the zone edge $X$, the guided even (`E`) and odd (`O`, diamond-shaped intensity profile) TE modes sit cleanly below the light line at **$189.47\text{ THz}$** ($E\_z = 1.0\%$, $\text{Si} = 80.8\%$) and **$210.62\text{ THz}$** ($E\_z = 1.7\%$, $\text{Si} = 67.7\%$).
- **Mechanical waveguide ($41{,}505$ DOFs, $3.6\text{–}4.2\text{ s}$ per $k\_x$ point):** Tightly bound breathing modes form nearly dispersionless bands across $9.11\text{–}9.28\text{ GHz}$.
- **Why a gentle radius taper confines a cavity:** Sweeping $r \in \{200, 210, 220\}\text{ nm}$ moves the optical $X$-point `O` mode **upward** by $+10.2\text{ THz}$ ($205.49 \to 210.62 \to 215.70\text{ THz}$) because enlarging the air cutouts lowers the effective index, whereas the guided mechanical breathing frequency shifts **downward** ($9.221 \to 9.214 \to 9.103\text{ GHz}$) because thinner inter-snowflake struts soften the breathing spring. Decreasing $r$ slowly toward the centre of a $W1$ waveguide therefore traps **both** $205\text{ THz}$ photons and $9.3\text{ GHz}$ phonons in the same defect region.

{% <gui_code id="app-omc-wg" title="W1 Waveguide Dispersion & Opposing Radius-Tuning Sweep" cli="nyx run w1_waveguide_bands_z.nys --workspace ."> %}
1. Parameterise a 7-row supercell spanning `y in [-y_max, +y_max]` (`y_max = 2*sqrt(3)*a - W`, `W = 200 nm`), placing three symmetric rows (`±y1, ±y2, ±y3`) around the solid waveguide core.
2. Add a single **Periodic Pair** along the propagation direction `outer & plane(x = 0) ↔ outer & plane(x = 5e-7)` and sweep `px = ka * pi` across `ka in [0, 0.25, 0.50, 0.65, 0.78, 0.90, 1.0]`.
3. Solve `sms::eigenfrequency` on `active_domains=["Si"]` (`h = 52 nm`, `sweep_axis = "Z"`), then switch to `ems::cavity` on the half-slab cladding mesh (`h = 70 nm`, `sweep_axis = "Z"`, `pmc` on `zmin`) to inspect `Ez share` and `share in Si`.
4. Loop `r in [200e-9, 210e-9, 220e-9]` at `X` (optical) and `Gamma` (mechanical) to verify opposing tuning slopes.
---CODE---
```python
import math

def snowflake_pts(cx, cy, r, w):
    pts = []
    for m in range(6):
        th = math.radians(60.0 * m)
        ux, uy = math.cos(th), math.sin(th)
        vx, vy = -math.sin(th), math.cos(th)
        pts.append([cx + r * ux - 0.5 * w * vx, cy + r * uy - 0.5 * w * vy])
        pts.append([cx + r * ux + 0.5 * w * vx, cy + r * uy + 0.5 * w * vy])
        al = math.radians(60.0 * m + 30.0)
        pts.append([cx + w * math.cos(al), cy + w * math.sin(al)])
    return pts

a, d, r, w, W = 500e-9, 220e-9, 210e-9, 75e-9, 200e-9
s3 = math.sqrt(3.0)
y_max = 2.0 * s3 * a - W
y1, y2, y3 = 0.5 * s3 * a - W, s3 * a - W, 1.5 * s3 * a - W

nyx.project_new(dim=3, h=52e-9, title="W1 Snowflake Waveguide Mechanical Bands (Wafer Z)")
nyx.add_rect(name="cell2d", min=[0.0, -y_max], max=[a, y_max])
holes = []
for sgn, tag in [(1.0, "p"), (-1.0, "m")]:
    for idx, yc in [(1, sgn * y1), (3, sgn * y3)]:
        nm = f"sf{idx}_{tag}"
        nyx.add_polygon(name=nm, pts=snowflake_pts(0.5 * a, yc, r, w))
        holes.append(nm)
    fl = snowflake_pts(0.0, sgn * y2, r, w); fl[14][0] = fl[5][0] = 0.0
    fr = snowflake_pts(a, sgn * y2, r, w); fr[5][0] = fr[14][0] = a
    nyx.add_polygon(name="sf2l_" + tag, pts=[fl[14], fl[15], fl[16], fl[17], fl[0], fl[1], fl[2], fl[3], fl[4], fl[5]])
    nyx.add_polygon(name="sf2r_" + tag, pts=[fr[5], fr[6], fr[7], fr[8], fr[9], fr[10], fr[11], fr[12], fr[13], fr[14]])
    holes.extend(["sf2l_" + tag, "sf2r_" + tag])
nyx.add_difference(name="si2d", a="cell2d", b=holes)
nyx.add_box(name="air_slab", min=[0.0, -y_max, 0.0], max=[a, y_max, d])
nyx.add_extrude(name="si_slab", profile="si2d", axis="Z", **{"from": 0.0, "to": d})
nyx.add_overlay(name="regions", regions=[{"name": "Air", "input": "air_slab"}, {"name": "Si", "input": "si_slab"}])
nyx.add_periodic(name="px", sel_a="outer & plane(x = 0)", sel_b="outer & plane(x = 5e-7)", translation=[a, 0.0, 0.0])
nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 18, "f_search": 8.4e9})
nyx.set_mesh(h=52e-9, active_domains=["Si"], sweep=[{"thickness": d, "n": 2}], sweep_axis="Z")
nyx.set_mesh(physics="sms", h=52e-9, active_domains=["Si"], sweep=[{"thickness": d, "n": 2}], sweep_axis="Z")
```
{% </gui_code> %}

{{ <plate src="figures/app_omc_wg_bands_tuning.png" number="PLATE A5" alt="W1 waveguide optical and mechanical dispersion, opposing radius tuning slopes, and optomechanical coupling breakdown" caption="**(a)** W1 optical (189.5 and 210.6 THz at X) and mechanical (~9.2–9.3 GHz) defect bands inside the bulk bandgaps (light grey marks the optical light cone). **(b)** Opposing radius slopes across r = 200–220 nm enable simultaneous dual-mode confinement. **(c)** Per-unit-cell cross-mesh optomechanical coupling g_0/2π = g_MB/2π + g_PE/2π between the full-slab X-point O optical mode (206.9 THz) and Gamma-point mechanical modes m3–m8." meta="W1 Waveguide · Tuning & Coupling" /> }}

---

## Cross-Mesh Optomechanical Coupling ($g\_{\mathrm{MB}} + g\_{\mathrm{PE}}$)

To evaluate moving-boundary ($g\_{\mathrm{MB}}$) and anisotropic photoelastic ($g\_{\mathrm{PE}}$) coupling without distorting modal normalisation by a symmetry plane, both physics live on the **same full symmetric silicon membrane** ($z \in [-110\text{ nm}, +110\text{ nm}]$):

1. `ems::cavity` ($p\_x = \pi$, $80{,}762$ P2 Nédélec DOFs on Si + air cladding, $23.7\text{ s}$) isolates the $X$-point `O` optical mode at **$206.921\text{ THz}$** ($E\_z = 1.7\%$, $\text{Si} = 68.1\%$).
2. `sms::eigenfrequency` ($p\_x = 0$, $38{,}775$ P2 solid DOFs on `active_domains=["Si"]`, $4.38\text{ s}$) solves `"silicon"` with Hopcroft cubic elasticity around $9.1\text{ GHz}$.
3. `nyx.analyse(analysis="optomechanics", ...)` transfers fields across the independent optical and mechanical tetrahedral meshes and integrates both the Johnson moving-boundary surface integral and the anisotropic $\delta\varepsilon\_{ij} = -\varepsilon\_0 n^4 p\_{ijkl} S\_{kl}$ photoelastic volume overlap using the converged cavity eigenfrequency directly.

{% <gui_code id="app-omc-coupling" title="Full-Slab Cross-Mesh Optomechanical Analysis" cli="nyx run w1_optomechanics_z.nys --workspace . --seconds 300"> %}
1. Build the **full symmetric slab** `[-d/2, +d/2]` centred inside a symmetric air cladding `[-d/2 - 450 nm, +d/2 + 450 nm]` along `z` using a 3-zone vertical `sweep` (`450 nm / 1`, `220 nm / 2`, `450 nm / 1`) with **`sweep_axis = "Z"`**.
2. Add **both** physics in one project: `ems::cavity` (`px = pi`) on `"silicon"` + `Air`, and `sms::eigenfrequency` (`px = 0`, `active_domains=["Si"]`) on `"silicon"`.
3. Click **Solve All** (`nyx.solve_run()`), then open **Results → Analysis → Optomechanics** and pair the $X$-point `O` optical mode (`OPT m4`) with the $\Gamma$-point mechanical breathing modes (`m3..m8`).
4. Export $z = 0$ midplane slices (`kind="slice3d"`, `plane="z"`, `at=0.0`, `repeat_periodic=4`) for side-by-side field verification.
---CODE---
```python
# Continuing from the full-slab W1 geometry and Regions ["Air", "Si"] ...
sweep_layers = [{"thickness": 450e-9, "n": 1}, {"thickness": 220e-9, "n": 2}, {"thickness": 450e-9, "n": 1}]

nyx.add_physics(physics="ems", study="cavity", order=2, study_params={"n_modes": 8, "f_search": 2.0e14})
nyx.set_mesh(h=72e-9, sweep=sweep_layers, sweep_axis="Z")
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.set_material(physics="ems", region="Air", material={"eps_r": 1.0})
nyx.add_condition(physics="ems", on="outer & plane(x = 0)", kind="periodic", params={"dest": "outer & plane(x = 5e-7)", "phase": math.pi})

nyx.add_physics(physics="sms", study="eigenfrequency", order=2, study_params={"n_modes": 12, "f_search": 9.1e9})
nyx.set_mesh(physics="sms", h=55e-9, active_domains=["Si"], sweep=sweep_layers, sweep_axis="Z")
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

{{ <plate src="figures/app_omc_wg_optical.png" number="PLATE A6" alt="Genuine nyx 3D slice render of the W1 X-point O-symmetry optical mode at 206.921 THz" caption="Native `nyx.figure(kind='slice3d', plane='z', at=0.0, repeat_periodic=4)` `(x, y)` midplane slice (`z = 0`) of the full-slab `ems::cavity` X-point O optical mode at **206.921 THz** (`Ey 69%` in-plane transverse polarisation, `share in Si 68%`, `share in Air 32%`, 80,762 P2 Nédélec DOFs, 4x periodic tiling)." meta="nyx 3D Render · ems::cavity" /> }}

{{ <plate src="figures/app_omc_wg_mech.png" number="PLATE A7" alt="Genuine nyx 3D slice render of the W1 Gamma-point core-localised mechanical mode m3 at 9.312 GHz" caption="Native `nyx.figure(kind='slice3d', plane='z', at=0.0, repeat_periodic=4)` `(x, y)` midplane slice (`z = 0`) of `sms::eigenfrequency` mode `m3` at **9.312 GHz** (38,775 P2 solid DOFs), co-localised in the exact central four-diamond waveguide lobes as Plate A6 (`g_MB/2π = -237.4 kHz`, `g_0/2π = -230.1 kHz`)." meta="nyx 3D Render · sms::eigenfrequency" /> }}

{% <solver_log cmd="nyx run w1_optomechanics_z.nys --workspace ws_w1 --seconds 300" title="CROSS-MESH OPTOMECHANICS OUTPUT (OPT m4 @ 206.921 THz)"> %}
OPT_DOFS= 80762 SEC= 23.7
  OPT m1: 182.938 THz (Ez=0.006, Si=0.860)
  OPT m2: 183.087 THz (Ez=0.005, Si=0.870)
  OPT m3: 186.327 THz (Ez=0.010, Si=0.811)
  OPT m4: 206.921 THz (Ez=0.017, Si=0.681)
MECH_DOFS= 38775 SEC= 4.38
  MECH m3: 9.3118 GHz
  MECH m6: 9.3659 GHz
  MECH m7: 9.3725 GHz
  MECH m8: 9.4268 GHz
BUG_OMC_2_CHECK opt_m=4 mech_m=3: rep_optical_freq_hz=206921351204669.718750 opt_hz=206921351204669.718750 rel_diff=0.000e+00
OM_COUPLINGS:
  m3 (9.3118 GHz): m_eff = 2.84 fg, x_zpf = 17.81 fm, g_MB = -237.4 kHz, g_PE = +7.3 kHz, g_0 = -230.1 kHz
  m6 (9.3659 GHz): m_eff = 4.66 fg, x_zpf = 13.87 fm, g_MB = -125.4 kHz, g_PE = -66.5 kHz, g_0 = -192.0 kHz
  m7 (9.3725 GHz): m_eff = 4.45 fg, x_zpf = 14.19 fm, g_MB = -77.0 kHz, g_PE = -40.8 kHz, g_0 = -117.7 kHz
  m8 (9.4268 GHz): m_eff = 5.79 fg, x_zpf = 12.40 fm, g_MB = -190.8 kHz, g_PE = -96.8 kHz, g_0 = -287.6 kHz
38 engine commands in 162.82 s
{% </solver_log> %}

Notice two complementary mechanisms revealed in Plate A5(c):

- **`MECH m3` ($9.312\text{ GHz}$):** Purest waveguide-core pinching motion (Plate A7), maximising boundary-motion overlap at **$g\_{\mathrm{MB}}/2\pi = -237.4\text{ kHz}$** ($m\_{\text{eff}} = 2.84\text{ fg}$) with a minor $3\%$ photoelastic cancellation ($g\_{\mathrm{PE}}/2\pi = +7.3\text{ kHz}$, net $g\_0/2\pi = -230.1\text{ kHz}$).
- **`MECH m8` ($9.427\text{ GHz}$):** Hybridised triangle-vertex breathing places high shear and normal strain inside the optical field maximum, so both terms add **constructively** ($g\_{\mathrm{MB}}/2\pi = -190.8\text{ kHz}$ + $g\_{\mathrm{PE}}/2\pi = -96.8\text{ kHz}$), reaching **$|g\_0|/2\pi = 287.6\text{ kHz}$** per $500\text{ nm}$ unit cell.

---

## Quantitative Summary vs Safavi-Naeini & Painter (2010)

| Quantity | Geometry & Material | `nyx v0.2.0` (`P2` 3D FEM) | Paper Benchmark (2010) | Notes |
|---|---|---|---|---|
| **Cross phononic gap** | `(d,h_full,w,a) = (220,400,100,500) nm`, Iso Si | **`5.44 – 6.84 GHz`** (`22.8%`) | `5.3 – 6.8 GHz` | `13,272` DOFs, `1.7–4.4 s/pt` |
| **Cross phononic gap** | Same geometry, Cubic `[100]` Si | **`5.93 – 6.51 GHz`** (`9.3%`) | — | Hopcroft 2010 stiffness tensor (`1.8–2.6 s/pt`) |
| **Cross optical TE** | Same geometry, $n = 3.4$ | **No full TE gap** | No full TE gap | `18,746` DOFs; guided/leaky bands span gap |
| **Snowflake phononic gap** | `(220, 200, 75, 500) nm`, Iso Si | **`7.80 – 10.01 GHz`** (`24.7%`) | `7.7 – 9.8 GHz` | `12,750` DOFs, `0.9–3.5 s/pt` |
| **Snowflake phononic gap** | Same geometry, Cubic `[100]` Si | **`7.46 – 9.63 GHz`** (`25.4%`) | — | Softened $\langle 100 \rangle$ shear (`0.9–4.1 s/pt`) |
| **Snowflake optical TE gap** | Same geometry, $n = 3.4$ (`pmc` on `zmin`) | **`184.5 – 232.0 THz`** (`22.8%`) | `~183 – 231 THz` | `38,402` DOFs, below $\sqrt{3}a$ light line |
| **W1 guided `E` / `O` opt. ($X$)** | `r = 210 nm, W = 200 nm`, half-slab | **`189.47 / 210.62 THz`** | `~209 THz` (`O`) | Full-slab `O` = **`206.921 THz`** (`63,890` / `80,762` DOFs) |
| **W1 guided mech. ($\Gamma$)** | Same W1 unit cell, Iso Si | **`9.11 – 9.28 GHz`** | `~9.1 – 9.3 GHz` | Flat breathing defect bands (`41,505` DOFs) |
| **Opposing radius tuning** | $r = 200 \to 220\text{ nm}$ | Opt `O`: `+10.2 THz`; Mech: `-0.12 GHz` | Opposing slopes | Enables taper cavity |
| **Coupling $g\_0/2\pi$ (unit cell)** | W1 full slab, Cubic `[100]` Si | **`-230.1 kHz`** (`m3`), **`-287.6 kHz`** (`m8`) | `292 kHz` ($g\_{\mathrm{MB}}$ cavity) / `382 kHz` (opt.) | Periodic $a = 500\text{ nm}$ cell vs tapered 3D cavity |

{% <callout title="Current nyx v0.2.0 Workflow Notes" kind="limit"> %}
1. **Unit-cell vs finite tapered cavity:** The coupling calculation in Section 5 evaluates a single $a = 500\text{ nm}$ periodic unit cell (`m_eff = 2.84–5.79 fg`) rather than a multi-period tapered cavity supercell (`m_eff = 3.85 fg` in the paper); extending the same cross-mesh workflow to a finite 11-cell taper scales only the supercell length while keeping the identical `ems + sms + analyse("optomechanics")` pipeline.
2. **Sweeping & band plotting:** Every FEM solve, field slice, and coupling integral above ran inside native `*.nys` scripts via `nyx run`, while the 2D $k$-path dispersion curves (`PLATE A1, A3, A5`) were plotted externally from `nyx.result_info()` outputs because `nyx.figure` currently focuses on 2D/3D field views rather than 1D $E(k)$ band diagrams.
{% </callout> %}
