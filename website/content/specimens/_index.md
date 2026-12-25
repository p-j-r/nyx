+++
title = "Specimens & Field Atlas"
description = "Ready-to-run finite-element examples spanning 2D vector photonics, cylindrical PML resonators, MEMS anchor loss, and 3D open cavities."
template = "specimens.html"
+++

Every figure in this atlas is rendered directly by `nyx.figure(...)` from the unmodified project files in `examples/`. Models use SI metres in the **wafer frame**: `x` and `y` lie on the wafer plane, `z` points perpendicular to the wafer surface, and waveguides propagate along `+y` ($\exp(-j \beta y)$). A 2D waveguide cross-section lies in the `(x, z)` plane, and exported fields (`Ex`, `Ey`, `Ez`, `ux`, `uz`) match wafer coordinates directly.

## 2D Vector Photonics & Cylindrical PML

- **`15_soi_wire` (`ems::modes`, P2):** A `500 nm × 300 nm` silicon waveguide (`w = 5e-7 m`, `t = 3e-7 m`, `slab = 0.0`) inside silica cladding and buried oxide, solved at `lambda = 1550 nm` (`freq = 193.414 THz`) with graded local sizing (`h = 40 nm` in `Si`, `90 nm` in `BOX_near`/`clad_near`, `300 nm` outer). Mixed degree-2 Nédélec edge elements with `P2` longitudinal `phi` yield `neff 1 = 2.671811` (`n_g = 4.1969`, `94.5%` electric energy in `Si`, `87.6%` Poynting power) and `neff 2 = 2.333849` (`n_g = 4.6294`, `85.1%` electric energy in `Si`, `83.9%` Poynting power) in `0.08 s` on `986` triangles (`2,015` DOFs).
- **`18_wgm_cylindrical_pml` (`ems::modes`, P2):** A `1.2 µm` radius dielectric cylinder (`eps_r = 12.0`) inside `2.2 µm` air cladding surrounded by an `800 nm` 5-layer structured quadrilateral cylindrical Perfectly Matched Layer (`kappa_max = 2.0`, `order = 2.0`, `target_reflection = 1e-6`). The complex shift-and-invert eigensolver resolves four whispering-gallery modes (`5,225` DOFs) in `0.38 s` down to `8.716e-14` maximum residual.

## Elastic Anchor Loss & 3D Open Cavities

- **`11_anchor_loss` (`sms::eigenfrequency`, P2 plane strain):** A `20 mm × 300 mm` steel beam (`E = 200 GPa`, `nu = 0.3`, `rho = 7850 kg/m^3`) mounted on a `600 mm × 350 mm` substrate flanked on `-x`, `+x`, and `-z` by 5-layer Cartesian PML wings (`thickness = 0.2 m`, `kappa_max = 2.0`, `strength = 3.0`). Solving `4,832` DOFs (`0.086 s`, max residual `6.255e-12`) separates flexural modes (`183.703 Hz`, illustrative $Q \approx 1.44 \times 10^4$ on the shipped 0.2 m PML—absorber-dependent because the 184 Hz steel shear wavelength ~17 m exceeds the 1 m model, `layer_frac = 2.71e-7`) from leaky substrate radiation modes (`2.286–2.762 kHz`, $Q \approx 1.5\text{–}1.6$, `layer_frac = 0.27–0.52`).
- **`20_cavity_3d_spherical_pml` (`ems::cavity`):** An open `25 mm` air sphere inside a `10 mm` 5-layer spherical PML shell (`r_in = 0.025 m`, `strength = 16.480`). `projected_shift_invert_complex` removes zero-frequency gradient modes and solves `3,622` DOFs in `0.68 s` (max residual `1.054e-8`), recovering the triply-degenerate leaky fundamental mode at `1.642024e9 + 1.700781e9i Hz` ($Q = 0.483$) and the fourth mode at `2.824384e9 + 2.557435e9i Hz` ($Q = 0.552$). Both `cutaway3d` and `slice3d` plot un-averaged 8-subtet `P2` `CellFields` so material interface jumps stay sharp.
