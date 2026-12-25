# Finite-Difference Time-Domain (`ems::fdtd`) & `config_json` Wire Schema

The `ems` `fdtd` study (`Study::Fdtd`, ADR 145–146) runs a 2D or 3D SIMD-aligned Structure-of-Arrays (SoA) subpixel Yee time-domain simulation with Farjadpour anisotropic dielectric interface smoothing, stabilized Dey–Mittra conformal PEC edges, multi-pole Drude/Lorentz Auxiliary Differential Equations (ADEs), optional $\chi^{(2)}/\chi^{(3)}$ nonlinear polarization, Roden–Gedney Convolutional CFS-PML (`cpml`) / adiabatic `absorber` / Bloch-periodic boundaries, FEM-seeded `mode_source` and `mode_monitor` waveguide ports, broadband running-DFT monitors, and Matrix-Pencil / Prony resonance extraction.

---

## 1. Study Setup, Mesh Rules & Parameter Precedence

Configure an FDTD study via `add_physics` or `set_study`:

```python
import json

nyx.add_physics(
    physics="ems",
    study="fdtd",
    order=1,
    study_params={
        "wavelength_min": 1.55e-6,
        "config_json": json.dumps(fdtd_cfg),
    },
)
```

### Geometry & Mesh Rules
* **Pure-simplex project mesh required:** `ems::fdtd` requires a pure-simplex mesh (`Tri` in 2D, `Tet` in 3D). Do **not** attach structured `Quad`/`Prism`/`Hex` `add_absorbing_layer` shells to the FDTD mesh; configure outer absorbing boundaries through `boundaries.faces` (`"kind": "cpml"` or `"absorber"`) inside `config_json` instead.
* **Exact CSG subpixel geometry:** When the project carries CAD features (`add_rect`, `add_box`, `add_overlay`, etc.), the engine automatically passes the evaluated CSG feature list into `FdtdAssembly`, so Farjadpour subpixel averaging and Dey–Mittra PEC fractions sample exact analytical boundaries independent of the coarse background tetrahedral mesh size `h`.
* **2D vs 3D wafer axes:**
  * **3D (`dim = 3`):** full `(x, y, z)` domain (`0 = x`, `1 = y`, `2 = z`).
  * **2D (`dim = 2`):** wafer `(x, z)` cross-section (`ny = 1`, $\partial/\partial y = 0$), decoupled by `polarization_2d` (`"tm_ey"` for $(E_y, H_x, H_z)$, `"te_hy"` for $(E_x, E_z, H_y)$, or `"full"` for all 6 components).

### `study_params` vs `config_json` Precedence
1. `config_json` (a JSON string deserialized into `FdtdStudyConfig`) is parsed first. When omitted or `""`, `FdtdStudyConfig::default()` is used.
2. Any top-level `study_params` key **explicitly passed** alongside `config_json` overrides the corresponding `config_json` field:
   * `wavelength_min` (m) $\to$ `grid.auto.wavelength_min_m` *(also sets the evaluation wavelength for library `[optical]` materials unless `freqs_hz` is given in `study_params`)*
   * `min_steps_per_wave` $\to$ `grid.auto.min_steps_per_wave`
   * `run_time` (s) $\to$ `run_time_s` *(note: the descriptor key in `study_params` is `run_time`, whereas the JSON key inside `config_json` is `run_time_s`)*
   * `max_steps`, `courant`, `shutoff_energy_ratio`, `polarization_2d`, `subpixel`, `conformal_pec`, `port_z0_ohm`, `backend`, `precision`, `nonlinear` $\to$ same-named fields on `FdtdStudyConfig`
   * `freqs_hz` (in `study_params`) $\to$ appends a full-domain `"domain_dft"` `field_monitor` when `config_json` omits `monitors`
3. Project conditions (`pec`, `pmc`, `periodic`, `pml`, `symmetry`, `waveport`) are inherited automatically on faces not overridden in `config_json`.

---

## 2. Top-Level `FdtdStudyConfig` (`config_json`) Keys

All fields on `FdtdStudyConfig` carry `#[serde(default)]`, so you only need to specify keys that differ from defaults:

| Key | Type | Default | Description |
|---|---|---|---|
| `run_time_s` | `number` (`>= 0`, s) | `0.0` | Physical simulation duration. `0.0` selects automatic `pulse_end_s + 4.5 * max(transit_s, 10 / f_ref)`. |
| `max_steps` | `integer` (`>= 0`) | `0` | Optional cap on leapfrog time steps (`0` = uncapped `ceil(run_time_s / dt)`). |
| `courant` | `number` in `(0, 1)` | `0.95` | CFL stability factor multiplying the 2D/3D grid Courant limit. |
| `shutoff_energy_ratio` | `number` (`>= 0`) | `1e-9` | Early-termination threshold on domain electromagnetic energy relative to peak energy (`0.0` disables early shutoff). |
| `polarization_2d` | `"tm_ey" \| "te_hy" \| "full"` | `"tm_ey"` | Active Maxwell subsystem on 2D `(x, z)` meshes. |
| `subpixel` | `"polarized" \| "volumetric" \| "staircased"` | `"polarized"` | Dielectric interface smoothing: Farjadpour tensor averaging (`"polarized"`), volume average (`"volumetric"`), or midpoint (`"staircased"`). |
| `conformal_pec` | `boolean` | `true` | Stabilized Dey–Mittra fractional edge/face updates on curved/slanted PEC conductors. |
| `dm_min_edge_frac` | `number` in `[0, 0.5)` | `0.05` | Minimum unblocked edge fraction before clamping a Dey–Mittra sliver edge to PEC. |
| `outside_is_pec` | `boolean` | `false` | Treat points outside all geometry/mesh regions as PEC (`false` uses vacuum `eps_r = 1`). |
| `pec_domains` | `array<integer>` | `[]` | 1-based domain labels treated as volumetric PEC conductors. |
| `dispersive_domains` | `object` (`{ "<dom_id>": DispersiveDomainSpec }`) | `{}` | Explicit multi-pole Drude/Lorentz ADE overrides keyed by 1-based domain ID string (format-2 `[optical]` `drude`/`lorentz`/`drude_lorentz` materials convert automatically). |
| `grid` | `GridSpec` | `GridSpec::default()` | Non-uniform wavelength-graded or explicit rectilinear Yee grid specification (Section 3). |
| `boundaries` | `FdtdBoundaries` | 6 × 10-layer `cpml` | Six-face outer boundary conditions `[x_minus, x_plus, y_minus, y_plus, z_minus, z_plus]` (Section 4). |
| `sources` | `array<FdtdSourceSpec>` | `[]` | Time-domain excitations tagged by `"kind"` (Section 5; if empty, a central `point_dipole` smoke source is synthesized). |
| `monitors` | `array<FdtdMonitorSpec>` | `[]` | Running-DFT and time-domain monitors tagged by `"kind"` (Section 6; if no volumetric `field_monitor` is given, one `"domain_dft"` at `f_ref` is synthesized). |
| `port_z0_ohm` | `number` (`>= 0`, $\Omega$) | `0.0` | Reference circuit impedance $Z_0$ for `DrivenPortData` S $\to$ Z/Y conversion (`0.0` uses modal wave impedance). |
| `backend` | `"auto" \| "cpu" \| "gpu"` | `"auto"` | Execution backend (`"gpu"` requires a build with `--features gpu`; `"cpu"` is `0 ULP` thread-count deterministic). |
| `precision` | `"auto" \| "f32" \| "f64"` | `"auto"` | GPU floating-point precision (`"auto"` uses `f64` for nonlinear runs when `SHADER_F64` is available, else scaled `f32`). |
| `nonlinear` | `boolean` | `false` | Opt-in activation of material `[nonlinear]` $\chi^{(2)}/\chi^{(3)}$ Kerr, SHG, QPM, and TPA/FCA terms (`false` skips library `[nonlinear]` blocks). |
| `gpu_min_cells` | `integer` (`>= 1`) | `250000` | Minimum total Yee cell count (`nx * ny * nz`) before `backend = "auto"` offloads to a discrete GPU. |
| `resonance_finder` | `ResonanceFinderConfig` | default | Global Matrix-Pencil / Prony / FDM resonance extraction settings across `field_time_monitor` ringdowns (Section 7). |

---

## 3. `grid` (`GridSpec`)

`grid` controls primal Yee vertex coordinates `(vx, vy, vz)` along axes `0 = x`, `1 = y`, `2 = z`. Region bounding boxes, planar sources, planar monitors, and TFSF box faces automatically snap to primal grid planes.

```json
"grid": {
  "auto": {
    "wavelength_min_m": 1.50e-6,
    "min_steps_per_wave": 20.0,
    "max_grading_ratio": 1.35,
    "dl_min_m": null
  },
  "uniform_dl": [0.05e-6, 0.05e-6, 0.05e-6],
  "explicit_vertices": null,
  "bounds_override": null,
  "layer_refinements": [
    {
      "axis": 2,
      "bounds_m": [0.0, 0.22e-6],
      "max_step_m": 0.025e-6,
      "edge_step_m": 0.012e-6,
      "edge_band_m": 0.04e-6
    }
  ],
  "override_boxes": [
    {
      "lo": [-0.30e-6, 0.50e-6, -0.05e-6],
      "hi": [0.30e-6, 5.50e-6, 0.35e-6],
      "dl": [0.025e-6, null, 0.025e-6]
    }
  ],
  "snap_planes": [[1, 1.0e-6], [1, 4.5e-6]],
  "max_fdtd_cells": null
}
```

* **Per-axis priority:** `explicit_vertices[axis]` (when length $\ge 2$, strictly ascending coordinates in metres) $>$ `uniform_dl[axis]` (when $> 0$; pass `0.0` on an axis to keep `auto` grading on that axis) $>$ `auto` graded sizing ($\Delta \le \lambda_{\min} / (n_{\max}\,\text{min\_steps\_per\_wave})$) refined by `layer_refinements`, `override_boxes`, and `snap_planes`.
* **Cell limit:** `nx * ny * nz` is checked before allocation against `max_fdtd_cells` (or `NYX_MAX_FDTD_CELLS`, default `250_000_000`).

---

## 4. `boundaries` (`FdtdBoundaries` & `FdtdBcFace`)

`boundaries` contains a single `faces` array of **exactly 6** face objects ordered `[x_minus, x_plus, y_minus, y_plus, z_minus, z_plus]`, each tagged with `"kind"` (`snake_case`):

| `"kind"` | Parameters & Defaults | Meaning |
|---|---|---|
| `"cpml"` | `layers: 10`, `order: 3.5`, `kappa_max: 5.0`, `alpha_max: 0.05`, `target_reflection: 1e-8` | Convolutional CFS-PML (`0 < target_reflection < 1`, `kappa_max >= 1`, `order > 0`). Note: CPML strips occupy the outermost `layers` Yee cells inside the grid bounds. |
| `"absorber"` | `layers: 16`, `order: 3.5`, `target_reflection: 1e-8` | Matched polynomial electric/magnetic adiabatic conductivity absorber (useful when grazing/nonlinear stability forbids coordinate stretching). |
| `"pec"` | *(none)* | Perfect electric conductor wall ($\mathbf{E}_{\parallel} = 0$). |
| `"pmc"` | *(none)* | Perfect magnetic conductor / mirror plane ($\mathbf{H}_{\parallel} = 0$). |
| `"periodic"` | `bloch_k: 0.0` | Periodic (`bloch_k = 0`) or Bloch-periodic (`bloch_k` in `rad/m`, activating complex time-domain fields; set `"periodic"` on **both** `-axis` and `+axis` faces). |

Example:
```json
"boundaries": {
  "faces": [
    { "kind": "cpml", "layers": 8 },
    { "kind": "cpml", "layers": 8 },
    { "kind": "cpml", "layers": 8 },
    { "kind": "cpml", "layers": 8 },
    { "kind": "cpml", "layers": 8 },
    { "kind": "cpml", "layers": 8 }
  ]
}
```

---

## 5. `sources` (`FdtdSourceSpec` & `FdtdWaveform`)

Every entry in `sources` is tagged with `"kind"` (`snake_case`) and carries a `waveform` object also tagged with `"kind"`. Coordinate axes use `0 = x`, `1 = y`, `2 = z`.

### `waveform` (`FdtdWaveform`)
* **`"gaussian_pulse"`:**
  ```json
  {
    "kind": "gaussian_pulse",
    "f0_hz": 193.414e12,
    "fwidth_hz": 25.0e12,
    "amplitude": 1.0,
    "phase_rad": 0.0,
    "peak_offset_sigma": 4.5
  }
  ```
  `fwidth_hz` is the $1/e$ spectral half-width ($\sigma_t = 1 / (2\pi\,\text{fwidth\_hz})$). Keep `f0_hz / fwidth_hz >= 3.8` to suppress residual DC spectral content below `1e-3` (otherwise `fdtd_gaussian_dc_content` warns), or use `"ricker"`.
* **`"ricker"`:** zero-DC second-derivative Gaussian wavelet:
  ```json
  { "kind": "ricker", "f0_hz": 10.0e9, "amplitude": 1.0 }
  ```
* **`"continuous_wave"`:** smoothly $\sin^2$-ramped harmonic carrier:
  ```json
  { "kind": "continuous_wave", "freq_hz": 193.414e12, "amplitude": 1.0, "phase_rad": 0.0, "ramp_cycles": 4.0 }
  ```

### Source Kinds (`sources[].kind`)

1. **`"mode_source"`** — Unidirectional waveguide eigenmode injector seeded by `nyx-ems::modes` / `modes_complex` across the transverse plane at `position_m` on `axis`:
   ```json
   {
     "kind": "mode_source",
     "name": "te0_in",
     "axis": 1,
     "position_m": 1.0e-6,
     "direction": 1.0,
     "mode_index": 1,
     "n_eff_guess": null,
     "window_lo": null,
     "window_hi": null,
     "waveform": { "kind": "gaussian_pulse", "f0_hz": 193.414e12, "fwidth_hz": 25.0e12 }
   }
   ```
   * `direction`: `+1.0` injects along `+axis`, `-1.0` along `-axis` (default `1.0`).
   * `mode_index`: **1-based** modal index (`1` = fundamental mode, default `1`). Modal cross-power is normalized to `1 W` at `amplitude = 1.0` (so peak power $P_{\text{peak}}$ uses `amplitude = sqrt(P_peak)`).
   * `window_lo`, `window_hi`: optional 2D transverse `[u_min, v_min]` / `[u_max, v_max]` sub-window in metres restricting the cross-section mode solve when multiple parallel waveguides share a slice.

2. **`"plane_wave"`** — Planar TF/SF sheet source in homogeneous background `(eps_bg, mu_bg)`:
   ```json
   {
     "kind": "plane_wave",
     "name": "pw_z",
     "axis": 2,
     "position_m": -1.0e-6,
     "direction": 1.0,
     "pol_angle_rad": 0.0,
     "eps_bg": 1.0,
     "mu_bg": 1.0,
     "waveform": { "kind": "gaussian_pulse", "f0_hz": 300.0e12, "fwidth_hz": 60.0e12 }
   }
   ```
   `pol_angle_rad` rotates linear polarization in the right-handed transverse `(u, v)` plane (`0` $\to E_u$, $\pi/2 \to E_v$).

3. **`"gaussian_beam"`** — Focused vectorial paraxial/exact-phase Gaussian beam injected across `position_m`:
   ```json
   {
     "kind": "gaussian_beam",
     "name": "beam_in",
     "axis": 2,
     "position_m": 2.0e-6,
     "direction": -1.0,
     "focus": [0.0, 0.0, 0.0],
     "waist_m": 1.2e-6,
     "pol_angle_rad": 0.0,
     "eps_bg": 1.0,
     "mu_bg": 1.0,
     "waveform": { "kind": "gaussian_pulse", "f0_hz": 193.414e12, "fwidth_hz": 30.0e12 }
   }
   ```

4. **`"tfsf"`** — Closed 2D/3D Total-Field / Scattered-Field box `[lo, hi]` backed by a dispersion-matched 1D auxiliary Yee line (leave at least 1 scattered-field Yee cell outside `[lo, hi]` before outer walls/CPML):
   ```json
   {
     "kind": "tfsf",
     "name": "scatter_box",
     "lo": [-0.8e-6, -0.8e-6, -0.8e-6],
     "hi": [0.8e-6, 0.8e-6, 0.8e-6],
     "axis": 2,
     "direction": 1.0,
     "pol_angle_rad": 0.0,
     "eps_bg": 1.0,
     "mu_bg": 1.0,
     "waveform": { "kind": "ricker", "f0_hz": 200.0e12 }
   }
   ```

5. **`"point_dipole"`** — Soft electric (`magnetic: false`) or magnetic (`magnetic: true`) Hertzian point dipole at `position = [x, y, z]` along `component` (`0 = x`, `1 = y`, `2 = z`):
   ```json
   {
     "kind": "point_dipole",
     "name": "dip_ex",
     "position": [0.0, 0.0, 0.15e-6],
     "component": 0,
     "magnetic": false,
     "current_a": null,
     "length_m": null,
     "waveform": { "kind": "ricker", "f0_hz": 193.414e12, "amplitude": 1.0 }
   }
   ```
   Physical dipole moment is volume-independent: `waveform.amplitude * current_a.unwrap_or(1.0) * length_m.unwrap_or(1.0)` in $\text{A}\cdot\text{m}$ (electric) or $\text{V}\cdot\text{m}$ (magnetic).

---

## 6. `monitors` (`FdtdMonitorSpec`)

Every entry in `monitors` is tagged with `"kind"` (`snake_case`):

1. **`"field_monitor"`** — Running complex DFT field monitor at `freqs_hz`:
   * **Volumetric / sub-box (`lo`/`hi` omitted or `lo != hi`):** projects complex $(E_x, E_y, E_z, H_x, H_y, H_z)$ phasors onto `SolveResult::solutions` (one solution per frequency) for `result_field`, `integrate`, `slice_grid`, `figure`, `analyse("farfield")`, and `analyse("overlap_beam")`:
     ```json
     { "kind": "field_monitor", "name": "vol_dft", "lo": null, "hi": null, "freqs_hz": [193.414e12] }
     ```
   * **Exact Yee-grid point probe (`lo == hi == [x, y, z]`):** interpolates all 6 staggered $(E, H)$ phasors directly on the Yee grid via 8-point trilinear stencil without FEM mesh projection, queried via `analyse("fdtd_field_monitor")`:
     ```json
     {
       "kind": "field_monitor",
       "name": "pt_dft",
       "lo": [0.0, 3.0e-6, 0.15e-6],
       "hi": [0.0, 3.0e-6, 0.15e-6],
       "freqs_hz": [190.0e12, 193.414e12, 197.0e12]
     }
     ```

2. **`"flux_monitor"`** — Planar Poynting-flux spectrum $P(\omega) = \frac{1}{2}\operatorname{Re}\int (\hat{\mathbf{E}}\times\hat{\mathbf{H}}^*)\cdot (\text{normal\_sign}\,\hat{\mathbf{e}}_{\text{axis}})\,dS$, recording both `raw_flux_w_s2` ($\text{W}/\text{Hz}^2$) and source-normalized CW-equivalent `flux_normalized` ($\text{W}$):
   ```json
   {
     "kind": "flux_monitor",
     "name": "tx_flux",
     "axis": 1,
     "position_m": 4.8e-6,
     "normal_sign": 1.0,
     "window_lo": null,
     "window_hi": null,
     "freqs_hz": [190.0e12, 193.414e12, 197.0e12]
   }
   ```

3. **`"mode_monitor"`** — Broadband FEM-seeded modal wave decomposition (`a_forward`, `b_backward`, `neff`, `z_mode_ohm`), populating `DrivenPortData` (`result_info["ports"]`, `driven_sparams`, `analyse("network")`):
   ```json
   {
     "kind": "mode_monitor",
     "name": "p2",
     "axis": 1,
     "position_m": 4.8e-6,
     "forward_sign": 1.0,
     "mode_index": 1,
     "n_eff_guess": null,
     "window_lo": null,
     "window_hi": null,
     "freqs_hz": [190.0e12, 193.414e12, 197.0e12]
   }
   ```

4. **`"diffraction_monitor"`** — Planar Rayleigh–Floquet diffraction order decomposition (`|m|, |n| <= max_order`, default `3`) on transversely periodic unit cells:
   ```json
   {
     "kind": "diffraction_monitor",
     "name": "top_orders",
     "axis": 2,
     "position_m": 1.5e-6,
     "normal_sign": 1.0,
     "eps_bg": 1.0,
     "mu_bg": 1.0,
     "max_order": 3,
     "freqs_hz": [300.0e12]
   }
   ```

5. **`"field_time_monitor"`** — Time-domain point probe recording `component` (`0 = Ex`, `1 = Ey`, `2 = Ez`, `3 = Hx`, `4 = Hy`, `5 = Hz`) every `sample_stride` steps (default `1`), with optional per-probe Matrix-Pencil / Prony / FDM resonance fitting:
   ```json
   {
     "kind": "field_time_monitor",
     "name": "probe_1",
     "position": [0.0, 2.0e-6, 0.15e-6],
     "component": 0,
     "sample_stride": 1,
     "prony_freq_range_hz": null,
     "prony_start_time_s": null,
     "prony_end_time_s": null,
     "resonance_finder": null,
     "max_modes": null,
     "order": null,
     "window": null,
     "stability_filter": false,
     "min_amplitude_ratio": null
   }
   ```
   *(Aliases `"start_time_s"` and `"end_time_s"` are also accepted for `"prony_start_time_s"` and `"prony_end_time_s"`.)*

---

## 7. `dispersive_domains` & `resonance_finder`

### `dispersive_domains` (`DispersiveDomainSpec` & `SusceptibilityPole`)
Format-2 library materials with `[optical]` `model = "drude" | "lorentz" | "drude_lorentz"` compile into FDTD ADE poles automatically. To attach or override multi-pole dispersion explicitly by 1-based domain ID (from `geometry_names`), populate `dispersive_domains` under the `exp(+j omega t)` convention:
* **Drude pole (`omega_0 == 0.0`):** $\chi(\omega) = -\dfrac{\text{strength}}{\omega^2 - j\gamma\omega}$
* **Lorentz pole (`omega_0 > 0.0`):** $\chi(\omega) = +\dfrac{\text{strength}}{\omega_0^2 - \omega^2 + j\gamma\omega}$

where `omega_0` and `gamma` are in $\text{rad/s}$ and `strength` $= f_k \omega_p^2$ is in $\text{rad}^2/\text{s}^2$:

```json
"dispersive_domains": {
  "2": {
    "eps_inf": 1.0,
    "poles": [
      { "omega_0": 0.0, "gamma": 1.0e14, "strength": 1.8e32 }
    ]
  }
}
```

### `resonance_finder` (`ResonanceFinderConfig`)
Global cavity ringdown harmonic-inversion controls across `field_time_monitor` traces:
```json
"resonance_finder": {
  "method": "prony",
  "freq_range_hz": [180.0e12, 210.0e12],
  "max_modes": 8,
  "order": 32,
  "start_time_s": null,
  "end_time_s": null,
  "window": "hann",
  "stability_filter": true,
  "stacked": true,
  "min_amplitude_ratio": 0.02
}
```
* `method`: `"prony"` (Matrix-Pencil SVD, default), `"fdm"` (Filter Diagonalization), or `"prony_stacked"`.
* `window`: `"none"` / `"rect"` (default), `"tukey"`, `"hann"`, `"hamming"`, or `"blackman"`.
* `stacked`: when `true`, fits a joint vertically stacked Hankel Matrix-Pencil across all `field_time_monitor` probes (`stacked_resonances`).

---

## 8. Post-Solve Inspection (`analyse`)

* **Time waveform & ringdown resonances (`fdtd_time_monitor` without `freqs_hz`):**
  ```python
  rep = nyx.analyse(analysis="fdtd_time_monitor", physics="ems", params={"name": "probe_1"})
  times_s = rep["monitor"]["times_s"]
  values = rep["monitor"]["values"]
  resonances = rep["monitor"]["resonances"]  # [{freq_hz, q_factor, decay_rate_rad_s, amplitude, phase_rad, rel_error}]
  ```
* **Windowed DFT spectroscopy of a time trace (`fdtd_time_monitor` with `freqs_hz`):**
  ```python
  spec = nyx.analyse(
      analysis="fdtd_time_monitor",
      physics="ems",
      params={
          "name": "probe_1",
          "freqs_hz": [191.0e12, 193.414e12, 196.0e12],
          "normalize": True,
          "start_time_s": None,
          "end_time_s": None,
          "window": "none",
      },
  )
  # spec -> {"name", "component", "freqs_hz", "raw_dft": [[re, im], ...], "normalized": [[re, im], ...], "source_spectrum": [[re, im], ...]}
  ```
* **Point DFT phasors & stacked resonances (`fdtd_field_monitor`):**
  ```python
  pt = nyx.analyse(analysis="fdtd_field_monitor", physics="ems", params={"name": "pt_dft"})
  # Omit "name" to return {"field_monitors": [...], "stacked_resonances": [...]}
  ```
* **Port S-parameters (`mode_monitor`):** read `nyx.driven_sparams(physics="ems")` or `nyx.result_info(physics="ems")["ports"]`.

---

## 9. Complete 3D Silicon Wire Pulse Example (`examples/21_soi_fdtd_pulse.nyx.json`)

The self-contained `.nys` script below builds a `500 nm × 300 nm` 3D silicon wire waveguide embedded in silica (`y in [0, 6 um]`), injects a `1550 nm` fundamental quasi-$\text{TE}_0$ Gaussian pulse at `y = 1.0 um` via `mode_source`, records $E_x(t)$ at `probe_1` (`y = 2.0 um`) and `probe_2` (`y = 4.5 um`), and extracts the pulse group index $n_g = c_0 \Delta t / \Delta y$ (because FDTD evaluates the `"silicon"` and `"silica"` library entries at a single fixed reference wavelength $\lambda = 1.55\ \mu\text{m}$ without chromatic dispersion, grid refinement converges toward the fixed-index waveguide group index $n_g = 4.058$ rather than the dispersive $4.197$; the shipped `dl = 50 nm` mesh gives $\approx 4.20$ due to Yee numerical dispersion partially offsetting the missing material dispersion):

```python
import json

c0 = 299_792_458.0
f0 = c0 / 1.55e-6

nyx.project_new(
    title="3D SOI wire waveguide pulse propagation",
    dim=3,
    h=0.35e-6,
)
nyx.add_box(name="clad", min=[-0.95e-6, 0.0, -0.75e-6], max=[0.95e-6, 6.0e-6, 1.05e-6])
nyx.add_box(name="core", min=[-0.25e-6, 0.0, 0.0], max=[0.25e-6, 6.0e-6, 0.30e-6])
nyx.add_overlay(
    name="regions",
    regions=[
        {"name": "clad", "input": "clad"},
        {"name": "Si", "input": "core"},
    ],
)

cpml = {
    "kind": "cpml",
    "layers": 8,
    "order": 3.5,
    "kappa_max": 4.0,
    "alpha_max": 0.05,
    "target_reflection": 1e-8,
}
fdtd_cfg = {
    "run_time_s": 130.0e-15,
    "courant": 0.95,
    "shutoff_energy_ratio": 0.0,
    "subpixel": "polarized",
    "grid": {
        "auto": {"wavelength_min_m": 1.55e-6, "min_steps_per_wave": 12.0},
        "uniform_dl": [0.05e-6, 0.05e-6, 0.05e-6],
    },
    "boundaries": {"faces": [cpml, cpml, cpml, cpml, cpml, cpml]},
    "sources": [
        {
            "kind": "mode_source",
            "name": "te0_in",
            "axis": 1,
            "position_m": 1.0e-6,
            "direction": 1.0,
            "mode_index": 1,
            "waveform": {
                "kind": "gaussian_pulse",
                "f0_hz": f0,
                "fwidth_hz": 25.0e12,
                "amplitude": 1.0,
                "phase_rad": 0.0,
                "peak_offset_sigma": 4.5,
            },
        }
    ],
    "monitors": [
        {
            "kind": "field_time_monitor",
            "name": "probe_1",
            "position": [0.0, 2.0e-6, 0.15e-6],
            "component": 0,
            "sample_stride": 1,
        },
        {
            "kind": "field_time_monitor",
            "name": "probe_2",
            "position": [0.0, 4.5e-6, 0.15e-6],
            "component": 0,
            "sample_stride": 1,
        },
    ],
}

nyx.add_physics(
    physics="ems",
    study="fdtd",
    order=1,
    study_params={
        "wavelength_min": 1.55e-6,
        "config_json": json.dumps(fdtd_cfg),
    },
)
nyx.set_material(physics="ems", region="clad", material="silica")
nyx.set_material(physics="ems", region="Si", material="silicon")
nyx.solve_run()

p1 = nyx.analyse(analysis="fdtd_time_monitor", physics="ems", params={"name": "probe_1"})["monitor"]
p2 = nyx.analyse(analysis="fdtd_time_monitor", physics="ems", params={"name": "probe_2"})["monitor"]


def centroid_time_s(mon):
    num = 0.0
    den = 0.0
    for t, v in zip(mon["times_s"], mon["values"]):
        w = v * v
        num += t * w
        den += w
    return num / den


t1 = centroid_time_s(p1)
t2 = centroid_time_s(p2)
n_g = c0 * (t2 - t1) / (4.5e-6 - 2.0e-6)
print(f"t1={t1*1e15:.2f} fs, t2={t2*1e15:.2f} fs, n_g={n_g:.3f}")
```

> **Note on fixed-index materials and grid convergence.** In `ems::fdtd`, tabulated and Sellmeier library materials (`"silicon"`, `"silica"`) are evaluated once at the center wavelength (`@ lambda=1.5500 um` in the solver log) unless explicit ADE dispersive poles (`debye`, `lorentz`, `drude`) are configured. Compare FDTD pulse propagation against the fixed-index `ems::modes` benchmark (`n_g = 4.058`, vs `4.197` with full material dispersion); refining the Yee grid shifts the extracted `n_g` monotonically from `4.201` (`50 nm`) -> `4.129` (`35 nm`) -> `4.093` (`25 nm`) toward `4.058`.
