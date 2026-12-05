// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! End-to-end Monty `.nys` script test (`Oracle C`, ADR 148):
//! Runs axisymmetric cavity Brillouin coupling inside a real `nyx-script` worker using `stash_result`,
//! verifying backward `scattering="backward"` parity with stashed `azimuthal_order = -m_p` (< 1e-10)
//! as well as intermodal `m_p != -m_s` with azimuthal selection rule `M = m_p - m_s`.

use std::path::PathBuf;
use std::sync::atomic::{AtomicU32, Ordering};

use nyx_engine::Engine;
use nyx_script::{host, Limits, Options};

fn worker() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_nyx-script-worker"))
}

fn scratch_dir(name: &str) -> PathBuf {
    static N: AtomicU32 = AtomicU32::new(0);
    let d = std::env::temp_dir().join(format!(
        "nyx-script-brillouin-{name}-{}-{}",
        std::process::id(),
        N.fetch_add(1, Ordering::SeqCst)
    ));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn nys_script_axisymmetric_stash_result_backward_and_intermodal_coupling() {
    let root = scratch_dir("axisym");
    let mut eng = Engine::new();
    let script = r#"
import math

SI_TOML = """
format = 2
name = "si_iso"
kind = "semiconductor"
point_group = "isotropic"
density = "2329 kg/m^3"

[elastic]
unit = "GPa"
E = 170.0
nu = 0.28

[photoelastic]
wavelength = "1.55 um"
p11 = -0.094
p12 = 0.017
p44 = -0.051

[optical]
model = "constant"
n = 3.5
"""

C0 = 299792458.0
F0 = C0 / 1.55e-6
R_OUT = 5.0e-6
T = 0.25e-6

nyx.project_new(dim=2, h=0.08e-6, title="Axisym Cavity Script Oracle C")
nyx.add_material(name="si_iso", toml=SI_TOML)
nyx.add_rect(name="clad_r", min=[3.2e-6, -0.5e-6], max=[6.2e-6, 0.5e-6])
nyx.add_rect(name="ring_r", min=[4.2e-6, -0.5 * T], max=[R_OUT, 0.5 * T])
nyx.add_overlay(name="regions", regions=[{"name": "Air", "input": "clad_r"}, {"name": "Si", "input": "ring_r"}])

# 1. Solve pump at m_p = 40 and stash
nyx.add_physics(physics="ems", study="axisymmetric_modes", order=2, study_params={"f_search": F0, "azimuthal_order": 40, "n_modes": 1})
nyx.set_mesh(physics="ems", h=0.07e-6)
nyx.set_material(physics="ems", region="Si", material="si_iso")
nyx.set_material(physics="ems", region="Air", material="air")
nyx.solve_run(physics="ems")
nyx.stash_result(physics="ems", name="pump_40")

# 2. Solve backward Stokes at m_s = -40 and stash
nyx.set_study(physics="ems", kind="axisymmetric_modes", params={"f_search": F0, "azimuthal_order": -40, "n_modes": 1})
nyx.solve_run(physics="ems")
nyx.stash_result(physics="ems", name="stokes_m40")

# 3. Solve another azimuthal order m_s = -38 for intermodal test (M = 40 - (-38) = 78) and stash
nyx.set_study(physics="ems", kind="axisymmetric_modes", params={"f_search": F0, "azimuthal_order": -38, "n_modes": 1})
nyx.solve_run(physics="ems")
nyx.stash_result(physics="ems", name="stokes_m38")

# 4. Solve M = 80 mechanical modes (intramodal backward m_p=40 -> m_s=-40)
nyx.add_physics(physics="sms", study="axisymmetric_eigenfrequency", order=2, study_params={"n_modes": 6, "f_search": 12.0e9, "azimuthal_order": 80})
nyx.set_mesh(physics="sms", h=0.04e-6, active_domains=["Si"])
nyx.set_material(physics="sms", region="Si", material="si_iso")
nyx.solve_run(physics="sms")

best_single = None
best_slot = None
best_g0 = -1.0
for idx in range(1, 7):
    r_s = nyx.analyse(analysis="optomechanics", physics="ems", params={"optical_slot": "pump_40", "optical_mode": 1, "mechanical_mode": idx, "scattering": "backward"})
    if r_s["g_0_abs_hz"] > best_g0:
        best_g0 = r_s["g_0_abs_hz"]
        best_single = r_s
        best_slot = nyx.analyse(analysis="optomechanics", physics="ems", params={"optical_slot": "pump_40", "stokes_slot": "stokes_m40", "optical_mode": 1, "stokes_mode": 1, "mechanical_mode": idx})

# 5. Solve M = 78 mechanical modes for intermodal coupling m_p=40 -> m_s=-38
nyx.set_study(physics="sms", kind="axisymmetric_eigenfrequency", params={"n_modes": 6, "f_search": 12.0e9, "azimuthal_order": 78})
nyx.solve_run(physics="sms")
best_inter = nyx.analyse(analysis="optomechanics", physics="ems", params={"optical_slot": "pump_40", "stokes_slot": "stokes_m38", "optical_mode": 1, "stokes_mode": 1, "mechanical_mode": 1})
for idx in range(2, 7):
    r_i = nyx.analyse(analysis="optomechanics", physics="ems", params={"optical_slot": "pump_40", "stokes_slot": "stokes_m38", "optical_mode": 1, "stokes_mode": 1, "mechanical_mode": idx})
    if r_i["g_0_abs_hz"] > best_inter["g_0_abs_hz"]:
        best_inter = r_i

{"single": best_single, "slot": best_slot, "inter": best_inter}
"#;

    let limits = Limits {
        seconds: 120.0,
        ..Limits::default()
    };
    let opts = Options {
        root: root.clone(),
        worker: Some(worker()),
        on_print: None,
    };
    let out = host::run(&mut eng, "brillouin_oracle_c.nys", script, &limits, &opts)
        .expect("run .nys script");
    let _ = std::fs::remove_dir_all(&root);

    let single = &out.value["single"];
    let slot = &out.value["slot"];
    let inter = &out.value["inter"];

    assert_eq!(single["axisymmetric"], true);
    assert_eq!(single["optical_azimuthal_order"], 40);
    assert_eq!(single["stokes_azimuthal_order"], -40);
    assert_eq!(single["mechanical_azimuthal_order"], 80);

    for k in [
        "g_pe_abs_hz",
        "g_mb_abs_hz",
        "g_0_abs_hz",
        "sbs_gain_w_inv_m_inv",
    ] {
        let a = single[k].as_f64().unwrap();
        let b = slot[k].as_f64().unwrap();
        assert!(a > 0.0, "expected positive {k}, got {a}");
        assert!(
            (a - b).abs() / a < 1e-10,
            "Oracle C {k} mismatch: single={a:e} vs slot={b:e}"
        );
    }

    assert_eq!(inter["optical_azimuthal_order"], 40);
    assert_eq!(inter["stokes_azimuthal_order"], -38);
    assert_eq!(inter["mechanical_azimuthal_order"], 78);
    assert!(inter["g_0_abs_hz"].as_f64().unwrap() > 1.0);
    assert!(inter["sbs_gain_w_inv_m_inv"].as_f64().unwrap() > 0.0);
}
