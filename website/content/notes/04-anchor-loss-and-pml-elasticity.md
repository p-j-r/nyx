+++
title = "Measuring MEMS Anchor Loss With Complex Coordinate Stretching"
date = 2026-11-25
description = "How curvilinear Perfectly Matched Layers turn substrate radiation into direct quality-factor eigenvalues, why backward waves destabilise anisotropic absorbers, and how r = 0 regularity works in axisymmetric disks."

[extra]
note_number = "04"
crates = "femcore::pml · nyx-sms::pml · nyx-sms::axisym"
reading_time = "7 min"
+++

Clamp the base of a finite Micro-Electro-Mechanical Systems (`MEMS`) substrate rigidly and every mode looks artificially lossless because waves bounce straight back from the mesh boundary. Swap the clamp for a viscous damper (`lrb`) and oblique waves still reflect, while frequency dependence makes the eigenvalue problem quadratic.

Surround the substrate instead with a curvilinear Perfectly Matched Layer (`PML` in `femcore::pml` and `nyx-sms::pml`) and the system stays a linear generalised eigenproblem $K(\tilde{\mathbf{x}})\mathbf{u} = \omega^2 M(\tilde{\mathbf{x}})\mathbf{u}$. Outgoing waves decay smoothly inside the absorbing collar, giving complex eigenfrequencies $f = f\_{\mathrm{re}} + i f\_{\mathrm{im}}$ that report anchor radiation damping directly as $Q = \mathrm{Re}(f) / (2|\mathrm{Im}(f)|)$.

## Pulling Back Strains Without Complex Conjugation

Under `nyx`'s $e^{+i\omega t}$ convention, outgoing elastic waves decay when real coordinates extend into the fourth complex quadrant along each absorbing normal:

$$
s(t) = \kappa(t) - i \psi(t), \qquad \kappa(t) \ge 1, \quad \psi(t) \ge 0, \quad t \in [0, 1]
$$

At every quadrature point, `pml_jacobian` computes the coordinate Jacobian $J\_s = \partial \tilde{\mathbf{x}} / \partial \mathbf{x}$, its analytical inverse, and $\det J\_s$. Critically, weak-form assembly must use the **non-conjugated complex-symmetric bilinear form**—pulling strains back through $J\_s^{-T}$ and scaling element volumes by $\det J\_s$ rather than conjugating shape derivatives.{% <sidenote id="sn-pml-order" label="1"> %}A quadratic ramp (`order = 2.0`) keeps $s(0) = 1$ at the physical substrate boundary so mesh transitions stay reflectionless, while real stretching $\kappa > 1$ attenuates evanescent near fields faster in compact boxes.{% </sidenote> %}

## Watching Substrate Modes Separate From Beam Modes

In `examples/11_anchor_loss.nyx.json`, a `20 mm × 300 mm` steel beam sits atop a `600 mm × 350 mm` substrate flanked on three sides by 5-layer Cartesian PML wings. Solving `4,832` `P2` DOFs takes **`0.086 s`** and cleanly separates high-$Q$ flexural modes from damped substrate modes:

{{ <plate src="figures/anchor_loss_modes.png" number="PLATE 03" alt="Six elastic-PML eigenmodes of a beam anchored to a PML substrate" caption="First six modes of 11_anchor_loss (4,832 DOFs, 0.086 s): flexural beam resonances (modes 1, 2, and 6; illustrative Q ≈ 1.44e4 down to ~119 on the shipped 0.2 m PML mesh) stand apart from strongly absorbed substrate modes 3–5 (Q ≈ 1.5–1.6)." meta="11_anchor_loss · sms::eigenfrequency · 4,832 DOFs" /> }}

{% <solver_log cmd="nyx run render_site_figures.nys  # 11_anchor_loss"> %}
sms: eigenfrequency, order=2, dim=2, dofs=4832, seconds=0.0858
  solver_kind: shift_invert_complex, converged: true, restarts: 9
  max_algebraic_residual: 6.254677404565312e-12
  mode 1: 183.703 Hz + 6.359e-3i Hz   (illustrative Q ~ 1.44e4, layer_frac = 2.714e-07, P_pml = 553.37 W)
  mode 2: 1132.207 Hz + 0.4566i Hz    (Q =  1239.95, layer_frac = 9.086e-05, P_pml = 251.08 kW)
  mode 3: 2286.157 Hz + 710.22i Hz    (Q =     1.61, layer_frac = 2.715e-01, P_pml = 36.66 GW)
  mode 4: 2410.962 Hz + 827.02i Hz    (Q =     1.46, layer_frac = 3.537e-01, P_pml = 105.59 GW)
  mode 5: 2762.168 Hz + 925.32i Hz    (Q =     1.49, layer_frac = 5.202e-01, P_pml = 87.59 GW)
  mode 6: 3096.439 Hz + 12.979i Hz    (Q =   119.28, layer_frac = 5.753e-03, P_pml = 20.48 MW)
  unstable_modes = 0
{% </solver_log> %}

Notice how `layer_frac`—the fraction of strain energy inside the PML—acts as an automatic filter: genuine cantilever resonances keep `99.4%` to `99.9999%` of their energy in the beam and core substrate, while absorber modes (`3`, `4`, `5`) dump `27%` to `52%` of their energy into the PML with $Q < 2$.

Note that `11_anchor_loss` is an **illustrative** demonstration of mode-type separation on a compact mesh (`Q ≈ 1.44 × 10⁴` for the `0.2 m`, 5-layer PML shipped in the specimen): at `184 Hz`, the shear wavelength in steel is `~17 m`—much larger than the `~1 m` domain and `0.2 m` absorber—so the numerical `Q` varies significantly with substrate size and PML thickness rather than representing an open-space asymptote. For a wavelength-resolved `Q` convergence study (`450 MHz` radial contour mode where $\lambda \ll L_{\text{sub}}$), see `17_disk_anchor_loss`.

## Taming Anisotropic Backward Waves & $r = 0$ Regularity

Single-crystal wafers introduce a subtle hazard: along concave regions of the Christoffel slowness curve, phase and group velocities can point in opposite directions ($\mathbf{v}\_p \cdot \mathbf{v}\_g < 0$). Feed such backward waves into an ordinary complex PML and it acts as an amplifier ($\mathrm{Im}\,f < 0$) instead of an absorber. Before assembly, `nyx-sms::pml` inspects the wafer-rotated stiffness tensor with `backward_wave_mpml_ratio` and turns on multi-axial real stretching stabilisation automatically whenever backward cones cross a PML wall.

For circular disk resonators in cylindrical coordinates (`sms::axisymmetric_eigenfrequency`), azimuthal displacement varies as $e^{-i m \theta}$ and $1/r$ hoop-strain terms demand exact regularity on $r = 0$:

- Breathing and torsional modes ($m = 0$) clamp radial and twist displacement ($u\_r = u\_\theta = 0$).
- Flexural tilt modes ($|m| = 1$) clamp axial lift ($u\_z = 0$).
- Higher whispering-gallery harmonics ($|m| \ge 2$) vanish completely on axis ($u\_r = u\_z = u\_\theta = 0$).

Checked against Bindel & Govindjee (2005) for a polysilicon disk-on-post (`R = 6 µm`, `450.155 MHz`), cylindrical PML anchor loss stays consistent across absorber thickness and damping strength without over-constraining the symmetry axis.
