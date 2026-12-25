+++
title = "Avoiding Spurious Waveguide Modes in Mixed Nédélec Elements"
date = 2026-11-23
description = "Why scalar nodal waveguide solvers create fake unphysical modes at silicon interfaces, how mixed Nédélec(2)+P2 elements eliminate them in the wafer frame, and how cylindrical PML rings preserve clean Q-factors."

[extra]
note_number = "02"
crates = "nyx-ems::modes · nyx-analysis::polarization"
reading_time = "7 min"
+++

Solve a high-index silicon waveguide with ordinary nodal elements and fake "spurious" modes appear right beside the real optical modes, oscillating wildly near sharp waveguide corners.

Maxwell's equations explain why. Across a silicon-to-oxide step ($n\_{\mathrm{Si}} \approx 3.48$, $n\_{\mathrm{SiO}\_2} \approx 1.44$), tangential electric fields stay continuous while the normal component $E\_\perp$ jumps by $\varepsilon\_1 / \varepsilon\_2 \approx 5.8$. Nodal Lagrange elements force every vector component to be continuous across element borders, so they either smear out real boundary peaks or invent unphysical gradient fields $\mathbf{E} = \nabla\psi$ that violate $\nabla \cdot (\varepsilon\mathbf{E}) = 0$.

Instead of filtering fake modes after solving, `nyx-ems::modes` removes them structurally in the choice of basis functions.

## Mixed Curl-Curl Eigenmodes in the Wafer Frame

Every waveguide cross-section uses the **wafer frame**: `x` runs across the chip, `z` points perpendicular to the wafer, and waves propagate along `+y` as $\mathbf{E}(x, y, z) = (\mathbf{E}\_t(x, z) + \hat{\mathbf{y}} E\_y(x, z)) e^{-j\beta y}$.{% <sidenote id="sn-wafer" label="1"> %}Crystal permittivity and permeability tensors rotate once inside `femcore::section::local_tensor` so solvers work in consistent local axes while fields export under wafer labels (`Ex`, `Ez` transverse; `Ey` longitudinal).{% </sidenote> %} Rescaling $\phi = E\_y / (j\beta)$ pairs degree-2 tangentially continuous Nédélec edge elements ($e\_t$, `8` DOFs per triangle: `3` Whitney edges, `3` edge-bubble gradients, `2` interiors) with quadratic `P2` Lagrange nodes for $\phi$:

$$
\begin{bmatrix} S - k\_0^2 T\_e & 0 \\\\ 0 & 0 \end{bmatrix} \begin{bmatrix} e\_t \\\\ \phi \end{bmatrix} = -\beta^2 \begin{bmatrix} T\_m & G \\\\ G^T & K\_p - k\_0^2 T\_p \end{bmatrix} \begin{bmatrix} e\_t \\\\ \phi \end{bmatrix}
$$

Here $S$ is the curl-curl stiffness block, $T\_e$ and $T\_m$ are edge mass blocks weighted by $\varepsilon\_r$ and $\mu\_r^{-1}$, and $G$ couples transverse edges to $\nabla\_t \lambda$. By de Rham exactness, every discrete gradient field sits strictly at $\beta^2 = 0$, leaving shift-and-invert Krylov free to converge cleanly near the target effective index $n\_{\mathrm{eff}}$.

## Testing on a Silicon-on-Insulator Wire

Take the standard `500 × 300 nm` silicon strip waveguide (`15_soi_wire`) at `1550 nm` on a lightweight `986`-triangle mesh:

{{ <plate src="figures/soi_wire_modes.png" number="PLATE 01" alt="SOI wire waveguide TE0 and TM0 electric field gallery at 1550 nm" caption="Fundamental TE0 (left, neff = 2.671811, ng = 4.1969, 94.5% of the electric energy in Si; 87.6% Poynting power) and TM0 (right, neff = 2.333849, ng = 4.6294, 85.1% of the electric energy in Si; 83.9% Poynting power) resolved on a 986-triangle P2 mesh." meta="15_soi_wire · 2,015 DOFs · 0.08 s" /> }}

Compared with Lumerical and MPB benchmarks (`2.67179` for `TE0`, `2.33374` for `TM0`), this coarse mesh matches within **`7.9 ppm`** on `TE0` and **`47 ppm`** on `TM0` in **`0.08 s`**:

{% <solver_log cmd="nyx --batch examples/15_soi_wire.nyx.json"> %}
986 cells, 515 points
ems: solved in 0.08 s, 2015 dofs, 2 solution(s)
  neff 1 = 2.671811
  v_g 1 (m/s) = 71431926.58486077
  n_g 1 = 4.19689727455199
  Ex share 1 = 0.8002390961141337
  Ey share 1 = 0.19720412785316194
  Ez share 1 = 0.0025567760327043277
  share in Si 1 = 0.9451175893630006
  neff 2 = 2.333849
  v_g 2 (m/s) = 64758283.71708667
  n_g 2 = 4.629407093457278
  Ex share 2 = 0.011127642624896001
  Ey share 2 = 0.38206400952785785
  Ez share 2 = 0.606808347847246
  share in Si 2 = 0.8510136106501677
  field frame = lateral x, normal z, propagation y, left-handed
what the solver did:
  solving EM waves (mode analysis) on a 2D mesh of 986 cells: 0.08 s
    factorising a sparse general matrix (6819 unknowns, 150676 non-zeros); this cannot be interrupted: 0.04 s
{% </solver_log> %}

One honest trade-off on this `986`-cell mesh: because `n_target = 2.75` sits closer to `TE0` (`2.672`), mode `1` reaches `1.33e-4` residual while `TM0` (`2.334`) finishes at `2.10e-3` after `14` Arnoldi restarts. Setting `n_target` closer to `2.35` or refining the cladding drops both residuals below `1e-12`.

## Polarisation Invariants That Ignore Solver Phase

Eigensolvers scale complex eigenmodes by an arbitrary global phase $e^{i\theta}$, so pointwise real parts of `Ex` and `Ez` vary between runs. `nyx-analysis::polarization` avoids phase dependence by integrating bilinear Stokes parameters across the waveguide cross-section:

$$
S\_0 = |E\_{\mathrm{lat}}|^2 + |E\_{\mathrm{nor}}|^2, \qquad S\_1 = |E\_{\mathrm{lat}}|^2 - |E\_{\mathrm{nor}}|^2, \qquad S\_2 = 2\,\mathrm{Re}(E\_{\mathrm{lat}}^* E\_{\mathrm{nor}}), \qquad S\_3 = -2\,\mathrm{Im}(E\_{\mathrm{lat}}^* E\_{\mathrm{nor}})
$$

Pairing each conjugated field with an unconjugated field cancels global phases identically, making orientation angle, ellipticity, and Poincaré-sphere coordinates repeatable.

## Cylindrical PML Annuli Without Splitting Quads

Curved open resonators like whispering-gallery cylinders radiate small amounts of power outward. Rather than enclosing them in a metallic box or cutting annular quads into skewed triangles, `nyx-ems` extrudes native quadrilateral cylindrical Perfectly Matched Layer (`PML`) shells (`18_wgm_cylindrical_pml`), resolving `5,225` DOFs in **`0.38 s`** down to **`8.7e-14`** residual:

{{ <plate src="figures/wgm_cyl_pml.png" number="PLATE 02" alt="Four whispering-gallery modes inside a dielectric cylinder with outward cylindrical PML" caption="Modes 1–4 of 18_wgm_cylindrical_pml (5,225 DOFs, 0.38 s, max residual 8.716e-14): tightly confined core mode 1 through higher-order leaky modes 2–4." meta="18_wgm_cylindrical_pml · 5,225 DOFs · 0.38 s" /> }}

{% <solver_log cmd="nyx run render_site_figures.nys  # 18_wgm_cylindrical_pml"> %}
ems: modes, order=2, dim=2, dofs=5225, seconds=0.3793
  solver_kind: shift_invert_complex, converged: true, restarts: 64
  max_algebraic_residual: 8.716388532767634e-14
  mode 1: neff = 2.400572 -1.559e-10i   (n_g = 4.9502, core = 0.9900, res = 1.375e-15)
  mode 2: neff = 2.414624 +6.653e-09i   (n_g = 4.9195, core = 0.9899, res = 4.588e-14)
  mode 3: neff = 2.385004 +3.849e-08i   (n_g = 5.0502, core = 0.9932, res = 6.400e-14)
  mode 4: neff = 2.379766 +6.144e-08i   (n_g = 5.0591, core = 0.9932, res = 8.716e-14)
{% </solver_log> %}

Less than `4.2e-10` of each mode's energy lies inside the PML ring, confirming genuine core confinement rather than absorber reflections.
