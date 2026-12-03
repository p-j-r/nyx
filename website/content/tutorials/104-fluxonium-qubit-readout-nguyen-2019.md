+++
title = "Application Note 04: Fluxonium Qubit & Dispersive Readout (Nguyen et al. 2019)"
date = 2026-12-02
weight = 104
slug = "fluxonium-qubit-readout-nguyen-2019"
description = "Reproduce Nguyen et al. (PRX 9, 041041, 2019) and Zhang et al. (PRX Quantum 2, 030306, 2021) end-to-end in nyx 0.3.1: nine-device half-flux spectroscopy, two-mode PO-DVR compression, Hellmann-Feynman flux derivatives, instanton scaling, dispersive shifts, open-system Davies/Redfield dynamics, Floquet MIST, Bode-Fano limits, Krotov control, gyrators, and a live 4.22 mm meandered 7.505 GHz CPW readout cavity."

[extra]
kind = "application_note"
app_number = "04"
kicker = "APPLICATION NOTE 04 · NGUYEN ET AL. (PRX 2019)"
tabs = "Design · Mesh · Physics · Results · Analysis"
commands = "circuit_quantize · circuit_sweep · circuit_inspect · ems::cavity"
paper = "L. B. Nguyen et al., Phys. Rev. X 9, 041041 (2019)"
reading_time = "18 min"
math = true
+++

L. B. Nguyen *et al.*, *"High-Coherence Fluxonium Qubit,"* **Phys. Rev. X 9**, 041041 (2019) mapped out eight fluxonium designs (Devices A–H) spanning strong to moderate inductive shunting, showing that capacitively shunted superinductors push $T\_1$ and $T\_2$ into the hundreds of microseconds at the $\Phi\_{\text{ext}} = 0.5\,\Phi\_0$ sweet spot. Extending to the heavy-fluxonium regime ($\text{Zhang et al., PRX Quantum 2, 030306, 2021}$, $f\_{01} = 14\text{ MHz}$) probes exponentially suppressed tunnelling between double wells.

This application note walks through the complete fluxonium + dispersive-readout toolchain in **`nyx 0.3.1`** (`circuit_quantize`, `circuit_sweep`, 16 of 17 `circuit_inspect` query kinds, plus 3D `ems::cavity` eigenmodes), checking every result against published experiments, closed-form analytical identities, and an independent `numpy`/`scipy` Colbert–Miller DVR and CF4 Floquet monodromy reference:

- **Zero-fit nine-device spectroscopy:** Parameter-for-parameter circuit quantization reproduces $f\_{01}$ within `0.85%` on 8 of 9 published devices (`-0.03%` on Device B; `+2.24%` on rounded-parameter Device H; `13.88` vs `14 MHz` on Zhang 2021) and $f\_{12}/f\_{01}$ within `1.1%` on Devices A–G.
- **Two-mode compression & readout physics:** Potential-optimised DVR (`po_dvr 18×14`, `252` states) matches the dense `sinc 61×30` (`1,830` states) reference to `659 Hz` in eigenlevels (`30 Hz` at `24×20`) and `5 Hz` in $\chi\_{01}$, while tracking pole resonances across $\chi(\Phi)$, Davies/Redfield relaxation (`1.45e-9`), Floquet multiphoton crossings, Bode–Fano bounds (`2.2e-16`), and Krotov optimal pulses.
- **3D 7.505 GHz meandered CPW readout cavity:** Using App Note 03's graded-$z$ slab recipe (explicit `z_growth_ratio` without `gap_cells`), the full `4.22 mm` $\lambda/4$ CPW readout resonator meshes into `33,138` cells (`40,654` DOFs) and solves in `1.56 s` at `7.505 GHz` (`+0.24%` vs conformal map) and `22.387 GHz` (`3λ/4`).

---

## 1. Self-Consistent Circuit Graph & Nine-Device Literature Parity

The core target is **Device B** of Nguyen *et al.* (2019), Table I: $E\_J = 4.86\text{ GHz}$, $E\_C = 0.84\text{ GHz}$, $E\_L = 1.14\text{ GHz}$, measured $f\_{01} = 0.32\text{ GHz}$, $f\_{12}/f\_{01} = 11.1$, dispersive shift $|\chi\_{01}| = 0.57\text{ MHz}$, coupled to a $f\_r = 7.5\text{ GHz}$ readout resonator with charge coupling $g / 2\pi \approx 70\text{ MHz}$ on the Cooper-pair operator $\hat{N}$.

In a lumped two-node graph (`1` = fluxonium, `2` = resonator, `0` = ground), adding the coupling capacitor $C\_c$ loads **both** nodes through series combinations:

```text
C(1-0) || L(1-0) || JJ(1-0)      fluxonium (21.723 fF loaded with Cc, 143.387 nH, E_J = 4.86 GHz)
Cr(2-0) || Lr(2-0)               readout cavity (400.0 fF, 1.122 nH  ->  7.5007 GHz dressed bare)
Cc(1-2) = 1.3416 fF              solved self-consistently so g/2pi = 70.000 MHz and loaded E_C = 0.84 GHz
```

Eight fixed-point iterations converge $C\_1 = 21.7227\text{ fF}$, $C\_c = 1.3416\text{ fF}$, and $L\_r = 1.1222\text{ nH}$ (`Z_res = 52.88 ohm`) so the two-mode capacitance matrix $\mathbf{C}$ preserves both $E\_C = e^2 (C^{-1})\_{11}/(2h) = 0.8400\text{ GHz}$ and $g/2\pi = 70.000\text{ MHz}$ simultaneously.

Across all nine literature devices (`po_dvr 40`, zero adjustable parameters), `circuit_quantize` agrees closely with experiment:

| Device | $E\_J$ (GHz) | $E\_C$ (GHz) | $E\_L$ (GHz) | Published $f\_{01}$ (GHz) | `nyx` $f\_{01}$ (GHz) | $f\_{01}$ Rel. Dev. | Pub. $f\_{12}/f\_{01}$ | `nyx` $f\_{12}/f\_{01}$ | Ratio Dev. |
|---|---|---|---|---|---|---|---|---|---|
| **Nguyen A** | `3.00` | `0.84` | `1.00` | `0.78` | `0.7761` | `-0.50%` | `3.4` | `3.429` | `+0.84%` |
| **Nguyen B** | `4.86` | `0.84` | `1.14` | `0.32` | `0.3199` | **`-0.03%`** | `11.1` | `11.188` | `+0.79%` |
| **Nguyen C** | `2.20` | `0.55` | `0.72` | `0.48` | `0.4765` | `-0.72%` | `3.8` | `3.842` | `+1.10%` |
| **Nguyen D** | `2.20` | `0.83` | `0.52` | `0.56` | `0.5586` | `-0.24%` | `4.1` | `4.097` | `-0.08%` |
| **Nguyen E** | `1.60` | `0.86` | `0.50` | `0.83` | `0.8272` | `-0.33%` | `2.5` | `2.503` | `+0.12%` |
| **Nguyen F** | `3.40` | `0.80` | `0.41` | `0.17` | `0.1686` | `-0.81%` | `18.3` | `18.439` | `+0.76%` |
| **Nguyen G** | `1.65` | `1.14` | `0.19` | `0.55` | `0.5496` | `-0.07%` | `4.1` | `4.090` | `-0.25%` |
| **Nguyen H** | `4.43` | `1.00` | `0.79` | `0.32` | `0.3272` | `+2.24%` | `11.8` | `11.554` | `-2.09%` |
| **Zhang 2021** | `3.395` | `0.479` | `0.132` | `0.014` | `0.01388` | `-0.85%` | — | `212.58` | — |

{% <callout title="Sign Conventions & Handle Cache Window" kind="note"> %}
1. **Sign conventions in `nyx`:** `chi_matrix_hz` ($E\_{11} - E\_{10} - E\_{01} + E\_{00} = -656.26\text{ kHz}$) and `alpha_hz` ($f\_{12} - f\_{01}$) report raw signed level differences, whereas Nguyen *et al.* report positive magnitudes (`0.57 MHz`). Scattering parameters (`open_system`) use the physics $e^{+i\omega t}$ convention (`ktot/2 + i*detuning` in denominators).
2. **In-memory handle LRU cache (`16` entries):** `nyx` retains the 16 most recent `circuit_quantize` handles in RAM. In multi-section scripts (such as a full 409-call sweep), re-quantize via helper functions (`mk_h1()`, `mk_h2()`) whenever earlier handles may have been evicted.
{% </callout> %}

---

## 2. Basis Compression, Kato–Temple Bounds & Flux Derivatives

In a single extended degree of freedom, `po_dvr` diagonalises the full 1-D reference Hamiltonian (kinetic + cosine + inductive) on a fine underlying grid (`101–201` points) and retains the lowest `n_po_dvr` eigenvectors. As a consequence, 1-D `po_dvr` already sits at the `~1 mHz` convergence floor at dimension `6` (`harmonic` needs `40` states for `< 1 kHz` over levels `1–5`; `sinc_dvr` needs `61` for `< 1 kHz` and `101` for `< 1 Hz`; `zak_modular` tracks `sinc_dvr`, hitting `64` for `< 1 kHz` and `100` for `< 1 Hz`).

The genuine compression benchmark is the **two-mode** circuit (fluxonium + 7.5 GHz resonator), referenced to a dense `sinc 61×30` (`1,830`-state, `"eigensolver": "dense"`) solve:

- **`po 12×8` (`96` states):** max level error `264 kHz`, $\chi = -657.04\text{ kHz}$ (`0.77 kHz` error).
- **`po 18×14` (`252` states):** max level error **`659 Hz`**, $\chi = -656.26\text{ kHz}$ (`5 Hz` error vs dense reference).
- **`po 24×20` (`480` states):** max level error **`30 Hz`**, $\chi = -656.27\text{ kHz}$ (`0.3 Hz` error).
- **`sinc 45×21` (`945` states):** max level error `877 kHz`, $\chi = -656.06\text{ kHz}$ — `3.75×` larger state space and still `> 1,300×` less accurate than `po 18×14`.

Running `circuit_sweep(..., with_derivative=True)` computes exact analytic Hellmann–Feynman first derivatives $df\_k/d\Phi$ and sum-over-states curvatures $d^2 f\_k/d\Phi^2$, matching centered finite differences to `1.33%` mid-band while resolving $|df\_{01}/d\Phi| = 4.0\times 10^{-5}\text{ Hz}/\Phi\_0$ at $\Phi = 0$, $4.3\times 10^{-4}\text{ Hz}/\Phi\_0$ at $\Phi = 0.5\,\Phi\_0$, and a curvature peak of **`3,194.7 GHz/Φ₀²`** at the half-flux sweet spot.

{% <gui_code id="app-flux-spectrum" title="Nine-Device Parity, 2-Mode PO-DVR, Kato-Temple Bounds & Flux Derivatives" cli="nyx run app04_spectrum_bounds.nys"> %}
1. Define the Nguyen 2019 Devices A–H and Zhang 2021 `(EJ, EC, EL)` table and quantize each at `flux = 0.5` with `extended_basis = "po_dvr"` (`n_po_dvr = 40`).
2. Solve the self-consistent two-mode Device B circuit (`g / 2pi = 70 MHz`, `f_r = 7.5 GHz`) with both `po_dvr` (`18×14`, `252` states) and coarse `sinc_dvr` (`21` 1-D / `45×21` 2-mode) to compare basis convergence.
3. Inspect `spectral_bounds` (`max_levels = 6`) on both converged and coarse bases, and sweep external flux with `with_derivative = True` around `0.5 Phi0`.
---CODE---
import math

H_P = 6.62607015e-34
E_Q = 1.602176634e-19
PHI0 = H_P / (2.0 * E_Q)
HBAR = H_P / (2.0 * math.pi)

def l_el(el):
    return (PHI0 / (2.0 * math.pi)) ** 2 / (H_P * el * 1.0e9)

def c_ec(ec):
    return E_Q * E_Q / (2.0 * H_P * ec * 1.0e9)

def fl_br(ej, ec, el):
    return [
        {"name": "C", "type": "capacitor", "node_a": "1", "node_b": "0", "c_f": c_ec(ec)},
        {"name": "L", "type": "inductor", "node_a": "1", "node_b": "0", "l_h": l_el(el)},
        {"name": "JJ", "type": "junction", "node_a": "1", "node_b": "0", "e_j_GHz": ej},
    ]

# Self-consistent loaded two-mode Device B circuit (g/2pi = 70 MHz, E_C = 0.84 GHz, f_r = 7.5 GHz)
EJ, EC, EL = 4.86, 0.84, 1.14
C_RES, F_R, G_TGT = 400.0e-15, 7.5e9, 70.0e6
C_TOT = c_ec(EC)
C1, CC, LR = C_TOT, 0.0, 1.0
for _it in range(8):
    c_eff = C_RES + (CC * C1 / (C1 + CC) if CC > 0.0 else 0.0)
    LR = 1.0 / ((2.0 * math.pi * F_R) ** 2 * c_eff)
    Z_R = math.sqrt(LR / c_eff)
    q_zpf = math.sqrt(HBAR / (2.0 * Z_R))
    cinv12 = G_TGT * H_P / (2.0 * E_Q * q_zpf)
    CC = cinv12 * C1 * C_RES / (1.0 - cinv12 * (C1 + C_RES))
    C1 = C_TOT - CC * C_RES / (C_RES + CC)

br2 = fl_br(EJ, EC, EL)
br2[0]["c_f"] = C1
br2 = br2 + [
    {"name": "Cr", "type": "capacitor", "node_a": "2", "node_b": "0", "c_f": C_RES},
    {"name": "Lr", "type": "inductor", "node_a": "2", "node_b": "0", "l_h": LR},
    {"name": "Cc", "type": "capacitor", "node_a": "1", "node_b": "2", "c_f": CC},
]

# Device B & Zhang 2021 check
rB = nyx.circuit_quantize(name="devB", branches=fl_br(EJ, EC, EL), loop_flux_phi0={"L": 0.5},
                          basis={"extended_basis": "po_dvr", "n_po_dvr": 40, "n_evals": 6})
evB = rB["spectrum"]["evals_hz"]
f01_B = (evB[1] - evB[0]) / 1e9
f12_B = (evB[2] - evB[1]) / 1e9
rZ = nyx.circuit_quantize(name="Zhang21", branches=fl_br(3.395, 0.479, 0.132), loop_flux_phi0={"L": 0.5},
                          basis={"extended_basis": "po_dvr", "n_po_dvr": 40, "n_evals": 4})
print("DevB f01(GHz)=", f01_B, "f12/f01=", f12_B / f01_B, "Zhang21 f01(MHz)=", rZ["spectrum"]["f01_hz"][0] / 1e6)

# Spectral bounds on coarse sinc-21 vs po_dvr-14
r21 = nyx.circuit_quantize(name="sinc21", branches=fl_br(EJ, EC, EL), loop_flux_phi0={"L": 0.5},
                           basis={"extended_basis": "sinc_dvr", "n_dvr": 21, "n_evals": 8})
sb21 = nyx.circuit_inspect(handle=r21["handle"], query="spectral_bounds", max_levels=6)
print("sinc21 E5(GHz)=", r21["spectrum"]["evals_rel_hz"][5] / 1e9, "KT_cert=", sb21["n_certified"],
      "W_half(Hz)=", 0.5 * (sb21["levels"][5]["weinstein_upper_hz"] - sb21["levels"][5]["weinstein_lower_hz"]))

# Two-mode po_dvr 18x14 vs sinc 45x21
r2m = nyx.circuit_quantize(name="po2m", branches=br2, loop_flux_phi0={"L": 0.5},
                           basis={"extended_basis": "po_dvr", "n_po_dvr": 18, "n_evals": 8, "mode_cutoffs": {"1": 14}})
print("2-mode po18x14 dim=", r2m["hilbert_dim"], "chi01(kHz)=", r2m["spectrum"]["chi_matrix_hz"][0][1] / 1e3)

# Analytic derivatives around half flux
sw = nyx.circuit_sweep(handle=rB["handle"], axis_a={"param_key": "L", "param_kind": "flux_phi0", "values": [0.45, 0.5]}, with_derivative=True)
pt = sw["points"][1]["derivative"]
print("0.5 Phi0: df01/dPhi(Hz)=", pt["df01_dparam"][0], "d2f01/dPhi2(GHz)=", pt["d2f01_dparam2"][0] / 1e9)
{% </gui_code> %}

{{ <plate src="figures/app_fluxonium_spectrum_convergence.png" number="PLATE F1" alt="Nine-device Nguyen 2019 and Zhang 2021 parity, Device B flux fan and double-well wavefunctions, analytic flux derivatives, and two-mode compression versus solver certificates" caption="**(a)** Zero-fit half-flux spectroscopy across Nguyen *et al.* Devices A–H (`-0.03%` on Device B, within `0.85%` on 8/9 devices; `+2.24%` on rounded Device H) and Zhang *et al.* 2021 (`13.88` vs `14 MHz`), plus `f₁₂/f₀₁` ratio parity. **(b)** Device B spectrum fan (`0..1 Φ₀`, `po_dvr 14`) alongside half-flux double-well wavefunctions (`circuit_inspect` exports eigenvalues only; wavefunctions come from an independent Colbert–Miller DVR agreeing to `131 Hz` across all `101` flux points). **(c)** Exact Hellmann–Feynman `df₀₁/dΦ` and sum-over-states curvature (`3,195 GHz/Φ₀²` at `0.5 Φ₀`). **(d)** Genuine two-mode compression (`po_dvr 18×14` = `252` states gives `659 Hz` level error vs `877 kHz` for `sinc 45×21` = `945` states, referenced to `dense` `sinc 61×30`) contrasted against Weinstein/Kato–Temple brackets, which certify matrix diagonalisation to `~5e-5 Hz` even when coarse `sinc-21` carries `10.5 GHz` truncation error." meta="Literature Parity · Convergence · Certificates" /> }}

{% <callout title="What Spectral Certificates Guarantee — and Solver Defaults" kind="limit"> %}
1. **Matrix certificate vs continuum convergence:** Weinstein (`~5e-5 Hz` half-width) and Kato–Temple (`0.0 Hz`, below `float64` resolution) bounds returned by `spectral_bounds` certify **diagonalisation accuracy of the discrete matrix**, not continuum basis truncation error. Always verify convergence against a larger cutoff (`po 18×14 -> 24×20`, `sinc 301`) rather than relying solely on residual brackets.
2. **Dense eigensolver for medium-large references:** On `sinc 61×30` (`1,830` states), `eigensolver = "auto"` selects matrix-free LOBPCG, which stalls at residual `1.95e-7` (`tol = 1e-11`, `799` iterations); pass `"eigensolver": "dense"` for converged medium-sized references.
3. **Eigenvalues only:** `circuit_inspect` returns eigenvalues, transition matrix elements, and blocks, not grid wavefunctions; continuous $\psi(\phi)$ curves in Plate F1 are plotted from the independent DVR benchmark (`131 Hz` max eigenlevel difference).
{% </callout> %}

---

## 3. Matrix Elements, Coherence & Semiclassical Instantons

Evaluating `matrix_element` (`charge`) across `0..0.5 Φ₀` confirms that $|\langle 0|\hat{N}|1\rangle|$ drops from `0.65` at $\Phi = 0$ to `0.11` Cooper pairs at $\Phi = 0.5\,\Phi\_0$, matching the independent DVR shape to **`3.04e-13`** (with a `nyx` internal angular charge unit ratio of `6.58525e6` relative to Cooper pairs). At exact half flux, the parity selection rule produces an exact checkerboard of zeros across $\langle i|\hat{N}|j\rangle$ and $\langle i|\cos\hat{\phi}\_{\text{JJ}}|j\rangle$.

Coherence queries (`coherence` at `20 mK`, including stimulated-emission factor $\coth(hf\_{01}/2k\_B T) = 2.7$ at `0.32 GHz`) test the alternative loss channels from Nguyen *et al.* Table I (`tan_delta_cap = 1.5e-6` or `Q_ind = 1/2.03e-8`, plus `1/f` flux noise `a_flux_phi0 = 1.8e-6`):

- **Relaxation $T\_1$ at `0.5 Φ₀`:** **`253.4 us`** (capacitive alone) and **`250.2 us`** (inductive alone), matching Nguyen's `250 us` measurement. Note that Table I's loss tangents were originally inferred from that measured $T\_1$, so this benchmark verifies the multi-channel Fermi's Golden Rule implementation rather than an independent first-principles loss prediction.
- **Dephasing $T\_\phi$ and $T\_2$:** `1/f` flux noise yields $T\_\phi = \mathbf{455.5\text{ us}}$ and $T\_2 = \mathbf{239.9\text{ us}}$ vs measured `150 us` (second-order curvature integration captures the `1/f` noise contribution; remaining excess dephasing in the physical device is not modelled here).

Semiclassical `instanton` analysis returns the Euclidean bounce action $S/\hbar$, well plasma frequency, barrier height (`5.19 GHz`), Kramers crossover temperature $T\_c$ (`38.2 mK > 20 mK` bath, confirming quantum tunnelling rather than thermal activation), and 1-loop tunnel splitting across $E\_J \in [2.5, 12.0]\text{ GHz}$ ($E\_C = 0.5$, $E\_L = 0.13\text{ GHz}$). Comparing directly against exact `po_dvr 40` splittings reveals clean asymptotic `1 + 0.93/S` scaling: **`+30.5%`** error on shallow-barrier Device B ($S/\hbar = 4.06$), **`+14.2%`** on Zhang 2021 ($S/\hbar = 6.94$, `15.85` vs `13.88 MHz`), decreasing monotonically to **`+6.9%`** at $S/\hbar = 13.5$.

{% <gui_code id="app-flux-coherence-instanton" title="Charge Matrix Elements, Coherence Channels & Semiclassical Instanton Scaling" cli="nyx run app04_coherence_instanton.nys"> %}
1. Quantize Device B at `0`, `0.3`, and `0.5 Phi0` with `po_dvr 24` and query `coherence` at `20 mK` for capacitive dielectric loss (`tan_delta_cap = 1.5e-6`, `a_flux_phi0 = 1.8e-6`) and inductive loss (`q_ind = 1 / 2.03e-8`).
2. Inspect `matrix_element` (`charge` and `cos_phi`) at half flux to verify the parity checkerboard.
3. Inspect `instanton` (`temperature_k = 0.02`) across Device B (`S/hbar = 4.06`), Zhang 2021 (`S/hbar = 6.94`), and a high-barrier point (`EJ = 12 GHz`, `S/hbar = 13.5`) alongside exact `po_dvr 40` splittings.
---CODE---
import math

H_P = 6.62607015e-34
E_Q = 1.602176634e-19
PHI0 = H_P / (2.0 * E_Q)

def fl_br(ej, ec, el):
    return [
        {"name": "C", "type": "capacitor", "node_a": "1", "node_b": "0", "c_f": E_Q * E_Q / (2.0 * H_P * ec * 1.0e9)},
        {"name": "L", "type": "inductor", "node_a": "1", "node_b": "0", "l_h": (PHI0 / (2.0 * math.pi)) ** 2 / (H_P * el * 1.0e9)},
        {"name": "JJ", "type": "junction", "node_a": "1", "node_b": "0", "e_j_GHz": ej},
    ]

noise_cap = {"state_i": 0, "state_j": 1, "temperature_k": 0.02, "tan_delta_cap": 1.5e-6, "a_flux_phi0": 1.8e-6}
noise_ind = {"state_i": 0, "state_j": 1, "temperature_k": 0.02, "q_ind": 1.0 / 2.03e-8}

r05 = nyx.circuit_quantize(name="coh05", branches=fl_br(4.86, 0.84, 1.14), loop_flux_phi0={"L": 0.5},
                           basis={"extended_basis": "po_dvr", "n_po_dvr": 24, "n_evals": 6})
cc = nyx.circuit_inspect(handle=r05["handle"], query="coherence", noise_params=noise_cap)
ci = nyx.circuit_inspect(handle=r05["handle"], query="coherence", noise_params=noise_ind)
qn = nyx.circuit_inspect(handle=r05["handle"], query="matrix_element", operator="charge", mode=0, n_states=4)
print("0.5 Phi0: T1_cap(us)=", cc["t1_s"] * 1e6, "T1_ind(us)=", ci["t1_s"] * 1e6,
      "Tphi(us)=", cc["t_phi_s"] * 1e6, "T2(us)=", cc["t2_s"] * 1e6, "|N02|(parity)=", abs(qn["imag"][0][2]))

for label, p in [("DeviceB", [4.86, 0.84, 1.14]), ("Zhang21", [3.395, 0.479, 0.132]), ("HighBarrier", [12.0, 0.5, 0.13])]:
    ri = nyx.circuit_quantize(name=label, branches=fl_br(p[0], p[1], p[2]), loop_flux_phi0={"L": 0.5},
                              basis={"extended_basis": "po_dvr", "n_po_dvr": 40, "n_evals": 4})
    ev = ri["spectrum"]["evals_hz"]
    ins = nyx.circuit_inspect(handle=ri["handle"], query="instanton", instanton_params={"temperature_k": 0.02})
    ratio = ins["tunnel_splitting_hz"] / (ev[1] - ev[0])
    print(label, "S/hbar=", ins["euclidean_action_hbar"], "Tc(mK)=", ins["crossover_temp_k"] * 1e3, "inst/exact=", ratio)
{% </gui_code> %}

{{ <plate src="figures/app_fluxonium_coherence_instanton.png" number="PLATE F2" alt="Fluxonium charge matrix element N01 with half-flux parity checkerboard inset, 20 mK coherence times against Nguyen Device B measurements, and 1/S instanton splitting scaling" caption="**(a)** Charge dipole `|⟨0|N|1⟩|` vs external flux compared with the independent DVR (`3.04e-13` shape match) and half-flux parity selection-rule checkerboard inset. **(b)** Capacitive (`tan δ_C = 1.5e-6`, `253.4 µs`), inductive (`tan δ_L = 2.03e-8`, `250.2 µs`), and `1/f` flux-noise (`A = 1.8 µΦ₀`, `T_φ = 455.5 µs`, `T₂ = 239.9 µs`) coherence curves at `20 mK` vs Nguyen Device B benchmarks (`250 / 150 µs`). **(c)** One-loop instanton vs exact `po_dvr 40` tunnel splitting across `S/ħ = 4.1–13.5`, following `1 + 0.93/S` (`+30.5%` at Device B, `+14.2%` at Zhang 2021, `+6.9%` at `S/ħ = 13.5`)." meta="Selection Rules · Coherence · Instantons" /> }}

---

## 4. Dispersive Readout, Block Diagonalisation, Deprit & Open-System Dynamics

Sweeping the two-mode Device B circuit across $\Phi/\Phi\_0 \in [0, 0.5]$ maps every pole where higher fluxonium transitions $f\_{0n}$ cross the `7.5 GHz` resonator (`~0.26 Φ₀` and `~0.41 Φ₀`, peaking at `9–10 MHz`), matching the independent `3,200`-state `numpy` DVR across all test points to **`2.28e-4`** maximum relative difference and reaching **`chi_matrix_hz[0][1] = -656.262 kHz`** at half flux (`-656.267 kHz` in `numpy`, `4.6 Hz` difference; Zhu *et al.* 2nd-order theory `656.60 kHz`; Nguyen Table I quotes `0.57 MHz` using rounded `g` and `f_r`).

Three complementary circuit-inspection tools dissect the coupled and open dynamics:

1. **Exact `block_diagonalize` & `effective_hamiltonian`:** Isolating the qubit manifolds `{|0,0>, |0,1>, |0,2>}` (`q0`) and `{|1,0>, |1,1>}` (`q1`) gives dressed resonator frequencies shifted by **$\chi\_0 = +0.6901\text{ MHz}$** and **$\chi\_1 = +0.0338\text{ MHz}$** relative to $7.5\text{ GHz}$ (2nd-order theory: `+0.6907` and `+0.0342 MHz`), recovering $\chi\_0 - \chi\_1 = 0.6563\text{ MHz}$ with **`7.89e-16` unitarity error** and **`7.63e-6 Hz` isospectrality error**. Inspecting `effective_hamiltonian` reveals the `27.3 MHz` non-resonant $|0,0\rangle\leftrightarrow|1,1\rangle$ and $|0,1\rangle\leftrightarrow|1,0\rangle$ virtual exchanges alongside the `0.66 MHz` dispersive shift.
2. **Deprit Lie normal form (`deprit_normal_form`):** On a half-flux fluxonium, the potential expansion point $\phi = 0$ is a barrier maximum ($\omega^2 = -2.50\times 10^{19}\text{ rad}^2/\text{s}^2$), so `nyx` cleanly refuses harmonic perturbation (`unstable/non-positive normal mode 0`). Tested instead on a single-well Josephson Kerr oscillator ($E\_J = 4.0$, $E\_C = 0.3$, $E\_L = 6.0\text{ GHz}$) coupled to a `7 GHz` resonator across $C\_c = 1\text{–}6\text{ fF}$, order-2 perturbation leaves `12.2–13.2%` error in self- and cross-Kerr while **order 4 + sextic** cuts error twentyfold to **`0.60–0.68%`**.
3. **Davies/Redfield & Gardiner–Collett `open_system`:** Evolving the 6-level fluxonium at `20 mK` (`coupling_hz = 1 MHz`, `port_re_y_s = 0.02 S`), secular Davies and non-secular Bloch–Redfield populations agree to **`1.45e-9`** (`trace drift <= 3.2e-11`, `min_density_eig = 0.0`), thermalising to exact Gibbs weights across `10–100 mK` to **`2.22e-16`**. Two-port scattering matches closed-form input-output theory to **`1.24e-16`**, obeying $|S\_{11}|^2 + |S\_{21}|^2 = 1 \pm 4\times 10^{-16}$ when $\kappa\_{\text{int}} = 0$ and dipping to `0.680` on resonance at $\kappa\_{\text{int}} = 0.5\text{ MHz}$.

{% <gui_code id="app-flux-readout-open" title="Dispersive Block Diagonalisation, Deprit Normal Form & Open-System Scattering" cli="nyx run app04_readout_open.nys"> %}
1. Run `block_diagonalize` and `effective_hamiltonian` on two-mode Device B (`po_dvr 18×14`, `0.5 Phi0`) across `q0` and `q1` manifolds to extract `chi_0`, `chi_1`, unitarity, and isospectrality.
2. Build a single-well Josephson Kerr oscillator (`EJ=4, EC=0.3, EL=6 GHz`) coupled (`Cc = 3 fF`) to a resonator and compare `deprit_normal_form` (`lie_order=2` vs `lie_order=4, include_sextic=True`) against exact `chi`.
3. Run `open_system` (`n_states=6` for secular Davies vs Redfield at `20 mK`, `n_states=4` for lossless and lossy Gardiner–Collett two-port scattering around `f01`).
---CODE---
import math

H_P = 6.62607015e-34
E_Q = 1.602176634e-19
PHI0 = H_P / (2.0 * E_Q)
HBAR = H_P / (2.0 * math.pi)

def l_el(el):
    return (PHI0 / (2.0 * math.pi)) ** 2 / (H_P * el * 1.0e9)

def c_ec(ec):
    return E_Q * E_Q / (2.0 * H_P * ec * 1.0e9)

def fl_br(ej, ec, el):
    return [
        {"name": "C", "type": "capacitor", "node_a": "1", "node_b": "0", "c_f": c_ec(ec)},
        {"name": "L", "type": "inductor", "node_a": "1", "node_b": "0", "l_h": l_el(el)},
        {"name": "JJ", "type": "junction", "node_a": "1", "node_b": "0", "e_j_GHz": ej},
    ]

EJ, EC, EL = 4.86, 0.84, 1.14
C_RES, F_R, G_TGT = 400.0e-15, 7.5e9, 70.0e6
C_TOT = c_ec(EC)
C1, CC, LR = C_TOT, 0.0, 1.0
for _it in range(8):
    c_eff = C_RES + (CC * C1 / (C1 + CC) if CC > 0.0 else 0.0)
    LR = 1.0 / ((2.0 * math.pi * F_R) ** 2 * c_eff)
    Z_R = math.sqrt(LR / c_eff)
    q_zpf = math.sqrt(HBAR / (2.0 * Z_R))
    cinv12 = G_TGT * H_P / (2.0 * E_Q * q_zpf)
    CC = cinv12 * C1 * C_RES / (1.0 - cinv12 * (C1 + C_RES))
    C1 = C_TOT - CC * C_RES / (C_RES + CC)

br2 = fl_br(EJ, EC, EL)
br2[0]["c_f"] = C1
br2 = br2 + [
    {"name": "Cr", "type": "capacitor", "node_a": "2", "node_b": "0", "c_f": C_RES},
    {"name": "Lr", "type": "inductor", "node_a": "2", "node_b": "0", "l_h": LR},
    {"name": "Cc", "type": "capacitor", "node_a": "1", "node_b": "2", "c_f": CC},
]

r2 = nyx.circuit_quantize(name="blk", branches=br2, loop_flux_phi0={"L": 0.5},
                          basis={"extended_basis": "po_dvr", "n_po_dvr": 18, "n_evals": 12, "mode_cutoffs": {"1": 14}})
blk = nyx.circuit_inspect(handle=r2["handle"], query="block_diagonalize", blocks=[
    {"label": "q0", "bare_labels": ["|0,0>", "|0,1>", "|0,2>"]}, {"label": "q1", "bare_labels": ["|1,0>", "|1,1>"]}])
b0, b1 = blk["blocks"][0]["matched_evals_hz"], blk["blocks"][1]["matched_evals_hz"]
print("Block shifts (MHz): chi0=", (b0[1] - b0[0] - F_R) / 1e6, "chi1=", (b1[1] - b1[0] - F_R) / 1e6,
      "unitarity_err=", blk["max_unitarity_err"])

br_kerr = fl_br(4.0, 0.30, 6.0) + [
    {"name": "Cr", "type": "capacitor", "node_a": "2", "node_b": "0", "c_f": 300.0e-15},
    {"name": "Lr", "type": "inductor", "node_a": "2", "node_b": "0", "l_h": 1.7e-9},
    {"name": "Cc", "type": "capacitor", "node_a": "1", "node_b": "2", "c_f": 3.0e-15},
]
rk = nyx.circuit_quantize(name="kerr", branches=br_kerr, loop_flux_phi0={"L": 0.0},
                          basis={"extended_basis": "po_dvr", "n_po_dvr": 24, "n_evals": 10, "mode_cutoffs": {"1": 12}})
d2 = nyx.circuit_inspect(handle=rk["handle"], query="deprit_normal_form", deprit_params={"lie_order": 2})
d4 = nyx.circuit_inspect(handle=rk["handle"], query="deprit_normal_form", deprit_params={"lie_order": 4, "include_sextic": True})
chi_ex = abs(rk["spectrum"]["chi_matrix_hz"][0][1])
print("Kerr cross rel err: ord2(%)=", 100 * abs(abs(d2["cross_kerr_hz"][0][1]) - chi_ex) / chi_ex,
      "ord4+sex(%)=", 100 * abs(abs(d4["cross_kerr_hz"][0][1]) - chi_ex) / chi_ex)

r1 = nyx.circuit_quantize(name="opn", branches=fl_br(EJ, EC, EL), loop_flux_phi0={"L": 0.5},
                          basis={"extended_basis": "po_dvr", "n_po_dvr": 14, "n_evals": 16})
f0 = r1["spectrum"]["f01_hz"][0]
o_sec = nyx.circuit_inspect(handle=r1["handle"], query="open_system", open_system_params={
    "n_states": 6, "temp_k": 0.02, "secular": True, "duration_s": 4.0e-5, "n_time_points": 20, "initial_state": 1, "coupling_hz": 1.0e6, "port_re_y_s": 0.02})
o_sc = nyx.circuit_inspect(handle=r1["handle"], query="open_system", open_system_params={
    "n_states": 4, "temp_k": 0.02, "duration_s": 1.0e-6, "n_time_points": 2, "probe_freqs_hz": [f0], "kappa_in_hz": 1.0e6, "kappa_out_hz": 1.0e6, "kappa_int_hz": 0.5e6})
s0 = o_sc["scattering"][0]
print("Gibbs err=", o_sec["max_gibbs_err"], "lossy |S|^2 at res=", s0["s11_re"]**2 + s0["s11_im"]**2 + s0["s21_re"]**2 + s0["s21_im"]**2)
{% </gui_code> %}

{{ <plate src="figures/app_fluxonium_readout_open.png" number="PLATE F3" alt="Dispersive readout chi vs flux with pole resonances, block diagonalization resonator shifts, Deprit normal form accuracy on a single-well Kerr pair, open-system Davies vs Redfield decay and Gibbs steady state, and Gardiner-Collett S-parameters" caption="**(a)** Two-mode dispersive cross-Kerr `|χ(Φ)|` (`252`-state `nyx` vs `3,200`-state `numpy` DVR to `2.3e-4` rel and Zhu *et al.* 2013 2nd-order) alongside `block_diagonalize` shifts (`χ₀ = +0.6901`, `χ₁ = +0.0338 MHz`). **(b)** `deprit_normal_form` on the single-well Kerr + resonator pair: Lie order 4 + sextic improves self- and cross-Kerr from `12–13%` down to `0.60–0.68%`. **(c)** 6-level Davies secular vs Bloch–Redfield relaxation at `20 mK` (`max pop diff = 1.45e-9`) and exact Gibbs thermalisation across `10–100 mK` (`2.22e-16`). **(d)** Gardiner–Collett two-port scattering matching closed-form input-output theory to `1.24e-16` (`|S₁₁|²+|S₂₁|² = 1 ± 4e-16` lossless, `0.680` dip at `κ_int = 0.5 MHz`)." meta="Dispersive Readout · Deprit · Open System" /> }}

---

## 5. Floquet Readout Drive, Bode–Fano Limits & Krotov Optimal Control

Driving the fluxonium normal-mode charge quadrature $\hat{V} = \hat{N} / N\_{\text{zpf}}$ where $N\_{\text{zpf}} = (E\_L / 32 E\_C)^{1/4} = 0.4538$ connects drive amplitude $A$ directly to equivalent readout photon number $n = (A / 2 g N\_{\text{zpf}})^2 \in [0, 50]$ up to `450 MHz`:

- **Floquet & MIST (`floquet`):** Across `7.5 GHz` and `6.9 GHz` drives (`n_states = 20`, `n_harmonics = 6`), AC-Stark shifts of branches `0–7` match our independent `numpy` CF4 monodromy to **`<= 12.5 kHz`** everywhere (`<= 8.0 kHz` at `7.5 GHz`; higher branches `>= 10` sit on the edge of the 20-state truncation). Escape probabilities for states `0–2` stay below `6.5%` (`mist_threshold_hz` stays `null` below `25%`), while `min_gap_hz` pinpoints exact integer-photon avoided crossings at `A = 105 MHz` (`7.5 GHz`, $E\_{14} - E\_6 = 3.004 f\_d$, `0.027 MHz` gap) and `A = 205 MHz` (`6.9 GHz`, $E\_{12} - E\_3 = 4.004 f\_d$, `0.139 MHz` gap).
- **Bode–Fano limits (`bode_fano`):** Ideal rectangular-band matching bounds $|\Gamma|\_{\min} = \exp(-\pi / (R C \Delta\omega))$ and `max_feasible_bandwidth_hz` match Fano's closed form to **`2.20e-16`** across `0.1–10 pF` and `-10..-40 dB`, while finite Chebyshev networks (`order 1..8`) converge smoothly from `0.549` down to `0.158` against the `0.135` ideal floor (`5 pF`, `1 GHz` band).
- **Krotov optimal control (`krotov_optimize`):** Driving $|0\rangle \to |1\rangle$ on a single charge control achieves **`F = 0.99999978`** in `3` iterations (`100 ns`, `4` levels) and **`0.99999999`** in `5` iterations (`200 ns`, `6` levels), matching independent `numpy` time-stepping to **`1e-13`** with rotating-wave pulse area $\theta/(\pi/2) = 1.0112$. Replaying the `4`-level `100 ns` pulse inside a `20`-level model exposes model-truncation leakage (`F = 0.99999333`), confirming `~1e-6` rather than `1e-7` as the physical infidelity floor; evaluating the single-sided baseband FFT on `[0, f_Nyq = 2.0 GHz]` (`dt = 0.25 ns`) confirms a single clean carrier at $f\_{01} = 0.320\text{ GHz}$ with `<-63 dB` out-of-band energy.
- **Cartan invariants & Chebyshev `time_evolve`:** Free evolution under the `4×4` qubit–resonator $H\_{\text{eff}}$ traces $x/\pi = |\chi| t/2$ (`<= 2.27e-3` deviation once folded via $x \sim 1 - x$), reaching `CNOT/CZ` distance **`0.00416 rad`** at $t\_{\text{CZ}} = 1/(2|\chi|) = 761.9\text{ ns}$. Matrix-free Chebyshev `time_evolve` preserves state norm to **`1.78e-15`** (`2 ns`, order `93`) and **`2.84e-14`** (`1 us`, order `26,796`).

{% <gui_code id="app-flux-floquet-control" title="Floquet MIST Sweep, Bode-Fano Bounds, Krotov Pulse & Cartan CZ Invariants" cli="nyx run app04_floquet_control.nys"> %}
1. Quantize Device B (`po_dvr 60`, `20` levels) and run `floquet` at `7.5 GHz` near `A = 105 MHz` (`m = 3` photon crossing) and `450 MHz`.
2. Evaluate `bode_fano` (`50 Ohm`, `5 pF`, `1 GHz` band) across matching orders `n = 1, 4, 8`.
3. Optimize a `100 ns` `|0> -> |1>` pulse (`n_steps = 400`, `4` levels) with `krotov_optimize`, propagate an undriven superposition with `time_evolve`, and query `gate_invariants` at `t_CZ = 1/(2|chi|)`.
---CODE---
import math

H_P = 6.62607015e-34
E_Q = 1.602176634e-19
PHI0 = H_P / (2.0 * E_Q)
HBAR = H_P / (2.0 * math.pi)

def l_el(el):
    return (PHI0 / (2.0 * math.pi)) ** 2 / (H_P * el * 1.0e9)

def c_ec(ec):
    return E_Q * E_Q / (2.0 * H_P * ec * 1.0e9)

def fl_br(ej, ec, el):
    return [
        {"name": "C", "type": "capacitor", "node_a": "1", "node_b": "0", "c_f": c_ec(ec)},
        {"name": "L", "type": "inductor", "node_a": "1", "node_b": "0", "l_h": l_el(el)},
        {"name": "JJ", "type": "junction", "node_a": "1", "node_b": "0", "e_j_GHz": ej},
    ]

EJ, EC, EL = 4.86, 0.84, 1.14
r20 = nyx.circuit_quantize(name="flq20", branches=fl_br(EJ, EC, EL), loop_flux_phi0={"L": 0.5},
                           basis={"extended_basis": "po_dvr", "n_po_dvr": 60, "n_evals": 20})
flq = nyx.circuit_inspect(handle=r20["handle"], query="floquet", floquet_params={
    "drive_freq_hz": 7.5e9, "drive_amplitudes_hz": [0.0, 105.0e6, 450.0e6],
    "operator": "charge", "mode": 0, "n_harmonics": 6, "n_states": 20, "tracked_states": [0, 1, 2]})
print("Floquet 7.5GHz gap@105MHz(kHz)=", flq["points"][1]["min_gap_hz"] / 1e3,
      "br0 Stark@450MHz(MHz)=", flq["points"][2]["ac_stark_shift_hz"][0] / 1e6)

bf4 = nyx.circuit_inspect(handle=r20["handle"], query="bode_fano", bode_fano_params={
    "load_r_ohm": 50.0, "load_c_f": 5.0e-12, "center_freq_hz": 7.5e9, "bandwidth_hz": 1.0e9,
    "matching_order_n": 4, "target_reflection_db": -20.0, "qubit_freq_hz": r20["spectrum"]["f01_hz"][0], "jpa_target_gain_db": 20.0})
print("Bode-Fano: ideal |G|=", bf4["ideal_min_reflection"], "order-4 |G|=", bf4["finite_order_min_reflection"])

kro = nyx.circuit_inspect(handle=r20["handle"], query="krotov_optimize", krotov_params={
    "duration_s": 1.0e-7, "n_steps": 400, "max_iters": 12, "initial_state": 0, "target_state": 1, "n_states": 4, "step_penalty": 0.01, "target_fidelity": 0.99999})
te = nyx.circuit_inspect(handle=r20["handle"], query="time_evolve", time_evolve_params={
    "duration_s": 1.0e-6, "initial_dressed_amplitudes": [[0.6, 0.0], [0.0, 0.8]], "n_sample_steps": 8})
print("Krotov F=", kro["final_fidelity"], "lie=", kro["controllability"]["lie_algebra_dim"],
      "Cheb order=", te["max_chebyshev_order"], "norm_drift=", te["norm_drift"])

# 2-mode Cartan CZ check
C_RES, F_R, G_TGT = 400.0e-15, 7.5e9, 70.0e6
C_TOT = c_ec(EC)
C1, CC, LR = C_TOT, 0.0, 1.0
for _it in range(8):
    c_eff = C_RES + (CC * C1 / (C1 + CC) if CC > 0.0 else 0.0)
    LR = 1.0 / ((2.0 * math.pi * F_R) ** 2 * c_eff)
    Z_R = math.sqrt(LR / c_eff)
    q_zpf = math.sqrt(HBAR / (2.0 * Z_R))
    cinv12 = G_TGT * H_P / (2.0 * E_Q * q_zpf)
    CC = cinv12 * C1 * C_RES / (1.0 - cinv12 * (C1 + C_RES))
    C1 = C_TOT - CC * C_RES / (C_RES + CC)
br2 = fl_br(EJ, EC, EL)
br2[0]["c_f"] = C1
br2 = br2 + [{"name": "Cr", "type": "capacitor", "node_a": "2", "node_b": "0", "c_f": C_RES},
             {"name": "Lr", "type": "inductor", "node_a": "2", "node_b": "0", "l_h": LR},
             {"name": "Cc", "type": "capacitor", "node_a": "1", "node_b": "2", "c_f": CC}]
r2m = nyx.circuit_quantize(name="cz2m", branches=br2, loop_flux_phi0={"L": 0.5},
                           basis={"extended_basis": "po_dvr", "n_po_dvr": 18, "n_evals": 12, "mode_cutoffs": {"1": 14}})
tcz = 1.0 / (2.0 * abs(r2m["spectrum"]["chi_matrix_hz"][0][1]))
gi = nyx.circuit_inspect(handle=r2m["handle"], query="gate_invariants", gate_time_s=tcz)
print("t_CZ(ns)=", tcz * 1e9, "dist_CZ(rad)=", gi["gate_distances_rad"]["cnot_cz"])
{% </gui_code> %}

{{ <plate src="figures/app_fluxonium_floquet_bode_control.png" number="PLATE F4" alt="Floquet AC-Stark shifts vs numpy CF4 monodromy and 3-photon/4-photon avoided crossings, Bode-Fano matching bounds, Krotov convergence with corrected baseband spectrum and 20-level replay, and Weyl Cartan CZ trajectory plus Chebyshev unitarity" caption="**(a)** Driven fluxonium Floquet AC-Stark shifts (`nyx` vs `numpy` CF4 monodromy `≤ 8 kHz` at `7.5 GHz`) and `m = 3` (`105 MHz`, `7.5 GHz`) / `m = 4` (`205 MHz`, `6.9 GHz`) integer-photon avoided crossings. **(b)** Bode–Fano ideal limits (`2.2e-16` relative deviation) and finite Chebyshev convergence (`n = 1..8`). **(c)** Krotov monotone `|0⟩ → |1⟩` control, single-sided baseband pulse FFT (`f_Nyq = 2.0 GHz`, clean `0.320 GHz` peak), and `20`-level replay (`F = 0.999993` vs `0.9999998` in `4` levels; at `d ≥ 12` `controllability` under-reports rank `2` due to the Hz-scaled tolerance note below while optimisation continues to converge). **(d)** Folded Cartan `x/π` reaching CZ (`0.004 rad` at `762 ns`) and matrix-free Chebyshev `time_evolve` norm drift (`1.8e-15`–`2.8e-14`)." meta="Floquet MIST · Bode-Fano · Krotov" /> }}

{% <callout title="Known nyx 0.3.1 Behaviour: check_controllability Above d = 8" kind="limit"> %}
Because `krotov_optimize` passes `H0` in **Hz** (`||H0|| ~ 5e9..7e10`), `check_controllability` scales its stopping cutoff `eff_tol = tol * max(norm0, 1.0)` up to `0.36–0.73` while normalising candidate commutators to **unit** Frobenius norm (`dynamics.rs:442`). Above `d ~ 10` (`d = 12, 16, 20`), small sparse ladder commutators fall below `eff_tol`, so `is_fully_controllable` spuriously reports `lie_algebra_dim = 2`. The Krotov propagator ignores this report flag and converges to `F >= 0.999999` at every dimension tested; trust the Lie-rank flag for `d <= 8` only in `nyx 0.3.1`.
{% </callout> %}

---

## 6. Non-Reciprocal Gyrators, `adaptive_hd`, and 3D 7.505 GHz CPW Readout Mode

Three additional capabilities bridge circuit quantization and full-wave 3D electromagnetics:

- **Non-reciprocal gyrators (`gyrators`):** Joining two degenerate LC resonators (`200 fF`, `2 nH`, $f\_0 = 7.9577\text{ GHz}$) via a gyrator of conductance $G \in [0, 4]\text{ mS}$ splits the normal modes to $f\_\pm = \sqrt{f\_0^2 + s^2} \pm s$ ($s = G / 4\pi C$), matching the analytical closed form to **`9.15e-16`** relative error with `has_gyrators = true` and symplectic error **`9.93e-16`**.
- **Hierarchical mode compression (`adaptive_hd: True`):** On the coupled Device B circuit, `adaptive_hd` prunes `252` states to **`144`** (`42.9%` reduction) while matching dense eigenvalues within **`0.08 Hz`** ($f\_{01}$) to **`63.6 Hz`** (level `3`) and reproducing $\chi\_{01}$ to **`0.13 Hz`**.
- **Live 3D `ems::cavity` 7.505 GHz CPW readout mode:** Modelling a full-length `4.22 mm` quarter-wave coplanar-waveguide stub (`10 um` strip, `6 um` slots, `430 um` c-cut $\alpha\text{-Al}\_2\text{O}\_3$, $\varepsilon\_r = 10.2535$) in a five-run meander using App Note 03's graded-$z$ slab settings (omitting `gap_cells`, `z_coarsen = False`, `dz_min = 3.0 um`, `z_growth_ratio = 2.35`, `max_z_slabs = 14`, local `h = 16 um` open-end sizing, and a single `4 um` `dz_pin`) produces **`33,138` cells** (`40,654` DOFs) and solves in **`1.56 s`** (`2.20 s` end-to-end):
  - **Fundamental $\lambda/4$ Mode 1:** **`7.5054 GHz`** (`+0.24%` vs `7.4872 GHz` conformal-map target; `91.09%` electric energy in Al₂O₃, `8.91%` in vacuum above).
  - **Harmonic $3\lambda/4$ Mode 3:** **`22.3869 GHz`** (`2.983 × f_1`, `-0.33%` vs `3 f_ana`, `91.12%` in Al₂O₃).

{% <callout title="Why Meandering + Graded z-Slabs Solves the 4.2 mm Line" kind="tip"> %}
Straight `4.2 mm` CPW stubs meshed with `gap_cells >= 2` and uniform `z` layers produce stretched needle elements across the long `6 um` slot and trigger `ParShiftInvert solver must be factored before apply: Singular`. Switching to a compact `5`-run `100 um`-pitch meander, **omitting `gap_cells`**, and setting `z_coarsen = False, dz_min = 3.0e-6, z_growth_ratio = 2.35` eliminates ill-conditioned sliver cells completely (`33k` cells, `1.56 s`). Note that here the 3D CPW stub is solved standalone and is not piped through `from_fem` / `kyp_synthesis` into the lumped circuit Hamiltonian of Sections 1–5.
{% </callout> %}

{% <gui_code id="app-flux-gyrator-cpw" title="Non-Reciprocal Gyrators, adaptive_hd, and 4.22 mm 7.505 GHz CPW Cavity" cli="nyx run app04_gyrator_cpw.nys --workspace ."> %}
1. Verify non-reciprocal splitting across a `2.0 mS` gyrator joining two `200 fF / 2 nH` resonators, and compare `adaptive_hd = True` (`144` states) against dense `po 18×14` (`252` states) on Device B.
2. Create a 3D meandered `4.22 mm` quarter-wave CPW resonator (`SR = 10 um`, `WR = 6 um`, `P = 100 um`, `LV = 860 um`, `LAST = 380 um`) on `430 um` c-cut Al₂O₃ (`eps_r = 10.2535`).
3. Apply local open-end sizing (`h = 16 um`) plus a `4 um` `dz_pin`, omit `gap_cells`, enable graded `z` slabs (`z_growth_ratio = 2.35`), and solve `ems::cavity` (`n_modes = 3`, `f_search = 7.0 GHz`) with `slice3d` at `z = 0.2 um`.
---CODE---
import math

H_P = 6.62607015e-34
E_Q = 1.602176634e-19
PHI0 = H_P / (2.0 * E_Q)
HBAR = H_P / (2.0 * math.pi)

# 1. Gyrator + adaptive_hd circuit checks
cc, ll = 200.0e-15, 2.0e-9
f0 = 1.0 / (2.0 * math.pi * math.sqrt(ll * cc))
br_g = [{"name": "C1", "type": "capacitor", "node_a": "1", "node_b": "0", "c_f": cc},
        {"name": "L1", "type": "inductor", "node_a": "1", "node_b": "0", "l_h": ll},
        {"name": "C2", "type": "capacitor", "node_a": "2", "node_b": "0", "c_f": cc},
        {"name": "L2", "type": "inductor", "node_a": "2", "node_b": "0", "l_h": ll}]
rg = nyx.circuit_quantize(name="gyr2", branches=br_g, gyrators=[{"name": "g", "port1_a": "1", "port1_b": "0", "port2_a": "2", "port2_b": "0", "g_mS": 2.0}],
                          basis={"extended_basis": "harmonic", "n_ho_cut": 8, "n_evals": 6})
sh = 2.0e-3 / (4.0 * math.pi * cc)
fg_cf = [math.sqrt(f0 * f0 + sh * sh) - sh, math.sqrt(f0 * f0 + sh * sh) + sh]
fg_nyx = sorted(rg["transform"]["extended_freqs_hz"])
print("Gyrator 2mS rel dev=", max(abs(fg_nyx[0] - fg_cf[0]) / fg_cf[0], abs(fg_nyx[1] - fg_cf[1]) / fg_cf[1]),
      "symplectic_err=", rg["transform"]["symplectic_err"])

EJ, EC, EL = 4.86, 0.84, 1.14
C_RES, F_R, G_TGT = 400.0e-15, 7.5e9, 70.0e6
C_TOT = E_Q * E_Q / (2.0 * H_P * EC * 1.0e9)
C1, CC, LR = C_TOT, 0.0, 1.0
for _it in range(8):
    c_eff = C_RES + (CC * C1 / (C1 + CC) if CC > 0.0 else 0.0)
    LR = 1.0 / ((2.0 * math.pi * F_R) ** 2 * c_eff)
    q_zpf = math.sqrt(HBAR / (2.0 * math.sqrt(LR / c_eff)))
    cinv12 = G_TGT * H_P / (2.0 * E_Q * q_zpf)
    CC = cinv12 * C1 * C_RES / (1.0 - cinv12 * (C1 + C_RES))
    C1 = C_TOT - CC * C_RES / (C_RES + CC)
br2 = [{"name": "C", "type": "capacitor", "node_a": "1", "node_b": "0", "c_f": C1},
       {"name": "L", "type": "inductor", "node_a": "1", "node_b": "0", "l_h": (PHI0 / (2.0 * math.pi)) ** 2 / (H_P * EL * 1.0e9)},
       {"name": "JJ", "type": "junction", "node_a": "1", "node_b": "0", "e_j_GHz": EJ},
       {"name": "Cr", "type": "capacitor", "node_a": "2", "node_b": "0", "c_f": C_RES},
       {"name": "Lr", "type": "inductor", "node_a": "2", "node_b": "0", "l_h": LR},
       {"name": "Cc", "type": "capacitor", "node_a": "1", "node_b": "2", "c_f": CC}]
rd = nyx.circuit_quantize(name="d_dense", branches=br2, loop_flux_phi0={"L": 0.5}, basis={"extended_basis": "po_dvr", "n_po_dvr": 18, "n_evals": 8, "mode_cutoffs": {"1": 14}})
rh = nyx.circuit_quantize(name="d_ahd", branches=br2, loop_flux_phi0={"L": 0.5}, basis={"extended_basis": "po_dvr", "n_po_dvr": 18, "n_evals": 8, "mode_cutoffs": {"1": 14}, "adaptive_hd": True})
print("adaptive_hd dim=", rh["reduced_dim"], "/", rd["hilbert_dim"], "chi_err(Hz)=", abs(rh["spectrum"]["chi_matrix_hz"][0][1] - rd["spectrum"]["chi_matrix_hz"][0][1]))

# 2. Live 4.22 mm meandered quarter-wave CPW readout resonator (~7.505 GHz)
SR, WR, P, LV, LAST, EPS = 10.0e-6, 6.0e-6, 100.0e-6, 860.0e-6, 380.0e-6, 10.2535
hs = 0.5 * SR
L_TOT = 4.0 * LV + LAST + 4.0 * P

nyx.project_new(dim=3, h=150.0e-6, title="CPW Readout Meander 4.22 mm")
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

X0, X1, Y0, Y1 = -250.0e-6, 4.0 * P + 250.0e-6, -250.0e-6, LV + 250.0e-6
nyx.add_rect(name="chip2d", min=[X0, Y0], max=[X1, Y1])
nyx.add_difference(a="chip2d", b=["slots"], name="ground2d")
nyx.add_sheet(name="gnd", input="ground2d", z=0.0)
nyx.add_chip_stack(bbox=[X0, Y0, X1, Y1], t_sub=430.0e-6, h_vac_top=300.0e-6, h_vac_bot=300.0e-6)
nyx.add_size(name="sz_open", sel="gnd:edge & in_box([-40.0e-6, -40.0e-6, -1.0e-6], [40.0e-6, 180.0e-6, 1.0e-6], within)", h=16.0e-6)
nyx.add_size(name="sz_dz_pin", sel="gnd:edge & in_box([-5.5e-6, -5.5e-6, -1.0e-6], [5.5e-6, -4.5e-6, 1.0e-6], within)", h=4.0e-6)
nyx.set_mesh(h=150.0e-6, structured_pml=False, z_coarsen=False, dz_min=3.0e-6, z_growth_ratio=2.35, max_z_slabs=14, max_steiner_multiplier=6, strict_mesh=False, max_cells=450000)
nyx.mesh_build(wait=True)

nyx.add_physics(physics="ems", study="cavity", order=1, study_params={"n_modes": 3, "f_search": 7.0e9})
nyx.set_material(physics="ems", region="Si", material={"eps_r": EPS})
nyx.set_material(physics="ems", region="VacTop", material={"eps_r": 1.0})
nyx.set_material(physics="ems", region="VacBot", material={"eps_r": 1.0})
nyx.add_condition(physics="ems", on="gnd", kind="pec", params={})
nyx.solve_run(physics="ems", wait=True)
nyx.figure(physics="ems", path="cpw_7p5_mode1.png", kind="slice3d", family="E", modes=[1], plane={"axis": "z", "at": 0.2e-6}, expr="abs(E)", window=[X0, X1, Y0, Y1])
info = nyx.result_info(physics="ems")[0]
f_ana = 299792458.0 / (4.0 * L_TOT * math.sqrt((1.0 + EPS) / 2.0))
print("CPW DOFs=", info["dofs"], "f_ana(GHz)=", f_ana / 1e9, info["scalars"][:8])
{% </gui_code> %}

{{ <plate src="figures/app_fluxonium_gyrator_adaptive_cpw.png" number="PLATE F5" alt="Non-reciprocal gyrator-coupled LC doublet matching closed form to 9e-16, adaptive_hd 144 vs 252 level errors, and native nyx slice3d 3D ems cavity eigenmode renders of the 4.22 mm meandered 7.505 GHz CPW readout resonator" caption="**(a)** Non-reciprocal gyrator-coupled LC doublet (`200 fF`, `2 nH`, `G = 0..4 mS`) matching `sqrt(f₀² + s²) ± s` to `9.15e-16` with symplectic error `9.93e-16`. **(b)** `adaptive_hd` (`144` vs `252` states on Device B) matching dense levels within `0.08–63.6 Hz` (`χ` within `0.13 Hz`). **(c1, c2, d)** Native `nyx.figure(kind='slice3d', plane={'axis': 'z', 'at': '0.2e-6'})` renders of the full `4.22 mm` meandered `λ/4` CPW readout resonator (`33,138` cells, `40,654` DOFs, `1.56 s` solve): Mode 1 at **`7.5054 GHz`** (`+0.24%` vs `7.4872 GHz` conformal map, `91.09%` energy in Al₂O₃), `3λ/4` Mode 3 at **`22.3869 GHz`** (`2.983 × f₁`), and open-end zoom across the `6 µm` slots." meta="Gyrators · adaptive_hd · 7.5 GHz 3D CPW" /> }}

{% <solver_log cmd="nyx run app04_gyrator_cpw.nys --workspace ." title="GYRATOR, ADAPTIVE_HD & 4.22 MM CPW CAVITY STDOUT"> %}
Gyrator 2mS rel dev= 6.507e-16   symplectic_err= 7.022e-16
adaptive_hd dim= 144 / 252       chi_err(Hz)= 0.1310
CPW 4.22 mm (33,138 cells, 40,654 DOFs, 1.56 s):
  f_ana (conformal map, lambda/4) = 7.487200 GHz
  f1 = 7.505392 GHz (+0.243%, share in Si = 91.09%, VacTop = 8.91%)
  f3 = 22.386907 GHz (-0.333% vs 3*f_ana, 2.983 * f1, share in Si = 91.12%)
{% </solver_log> %}

---

## 7. Validation Summary vs Nguyen et al. (2019), Zhang et al. (2021) & Independent Theory

| Benchmark Quantity | Literature / Theory / Independent Reference | `nyx 0.3.1` Verified Result | Agreement / Notes |
|---|---|---|---|
| **9-device half-flux $f\_{01}$** | Nguyen A–H + Zhang 2021 tables (`0.014–0.83 GHz`) | **`-0.03%`** (Dev. B), `<= 0.85%` (8/9), `+2.24%` (H) | Zero free parameters (`po_dvr 40`) |
| **8-device ratio $f\_{12}/f\_{01}$** | Nguyen Table I (`2.5–18.3`) | **`+0.79%`** (Dev. B), `<= 1.1%` (A–G), `-2.09%` (H) | H uses 3-digit rounded $E\_J$ in paper |
| **101-pt flux fan (`0..1 Φ₀`)** | Independent Colbert–Miller `sinc` DVR | **`131 Hz`** max level diff out of `22 GHz` | Analytic $df\_{01}/d\Phi$ matches FD to `1.33%` |
| **Two-mode compression & $\chi\_{01}$** | `dense` `sinc 61×30` + `3,200`-st `numpy` DVR | **`659 Hz`** (`po 18×14`, `252` st), **`30 Hz`** (`po 24×20`) | `χ_nyx = -656.262 kHz` (`4.6 Hz` vs `numpy`; `2.28e-4` rel over flux) |
| **Charge dipole $|\langle 0|\hat{N}|1\rangle|$** | Independent DVR (`0..0.5 Φ₀`) | **`3.04e-13`** max normalized shape dev | Parity zeros exact at `0.5 Φ₀` |
| **Coherence ($T\_1$, $T\_\phi$, $T\_2$ at `20 mK`)** | Nguyen Dev. B (`250 us` $T\_1$, `150 us` $T\_2$) | **`253.4 / 250.2 us`** ($T\_1$), **`239.9 us`** ($T\_2$, $T\_\phi = 455.5\text{ us}$) | Verifies inferred-loss formulas + `1/f` flux noise |
| **1-loop `instanton` splitting** | Exact `po_dvr 40` ($S/\hbar = 4.1\text{–}13.5$) | **`+30.5%`** (Dev. B), **`+14.2%`** (Zhang), **`+6.9%`** (`S=13.5`) | Asymptotic `1 + 0.93/S`; $T\_c = 38.2\text{ mK} > 20\text{ mK}$ |
| **`block_diagonalize` & `deprit`** | Zhu 2013 (`+0.6907/+0.0342 MHz`), Kerr exact | **`+0.6901/+0.0338 MHz`**, order 4+sextic **`0.60–0.68%`** | Unitarity `7.89e-16`, isospectrality `7.63e-6 Hz` |
| **`open_system` Davies & $S$-params** | Gibbs + Gardiner–Collett (`10–100 mK`) | **`2.22e-16`** (Gibbs), **`1.24e-16`** ($S\_{11},S\_{21}$), `1.45e-9` (Davies/BR) | Unitary `1 ± 4e-16` lossless, `0.680` lossy dip |
| **`floquet` MIST & `bode_fano`** | CF4 monodromy (`<= 450 MHz`), Fano 1950 | **`<= 12.5 kHz`** (br `0–7`), **`2.20e-16`** (Bode–Fano) | `m = 3` (`105 MHz`) and `m = 4` (`205 MHz`) resonances |
| **`krotov_optimize`, `time_evolve`, `gate_invariants`** | `numpy` replay (`4` & `20` levels), Cartan CZ | **`F = 0.99999978`** (`4`-lvl) / **`0.9999933`** (`20`-lvl), `0.00416 rad` CZ | Chebyshev drift `1.78e-15`–`2.84e-14`; `4`-lvl replay `1e-13` |
| **Gyrators & `adaptive_hd`** | Closed form $\sqrt{f\_0^2+s^2}\pm s$, dense `252` st | **`9.15e-16`** (gyrator), **`144` st** (`<= 63.6 Hz`, `0.13 Hz` $\chi$) | Symplectic error `9.93e-16` |
| **3D `4.22 mm` CPW `ems::cavity`** | Conformal map $\lambda/4$ (`7.4872 GHz`) | **`7.5054 GHz`** (**`+0.24%`**), **`22.3869 GHz`** ($3\lambda/4$) | `33,138` cells, `40,654` DOFs, `1.56 s` solve |

### Scope & `nyx 0.3.1` Query Notes

- **Queries exercised (`16/17`) vs omitted (`from_fem`, `kyp_synthesis`):** `kyp_synthesis` requires a passive `CircuitRom` passed via `em_slot` (produced by `from_fem`) and cleanly refuses otherwise; the standalone `4.22 mm` CPW eigenmode in Section 6 demonstrates the 3D field solve independently.
- **Model boundaries:** `time_evolve` propagates undriven Hamiltonians (`floquet` and `krotov_optimize` handle driven terms); `open_system` supports `2 <= n_states <= 8` with user-supplied `coupling_hz` / `port_re_y_s` without an `em_slot`; and `gate_invariants` characterizes the dispersive two-mode qubit–resonator CZ interaction rather than a two-qubit gate.
