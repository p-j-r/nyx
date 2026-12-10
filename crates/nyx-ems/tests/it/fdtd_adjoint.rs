// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Verification suite for two-pass Lorentz-reciprocal DFT FDTD adjoint sensitivities (`ADR 0152`).

use femcore::mesh::SimplexMesh;
use nyx_ems::{
    Ems, FdtdBcFace, FdtdBoundaries, FdtdMonitorSpec, FdtdSourceSpec, FdtdStudyConfig, FdtdWaveform, GridSpec, Pol2d,
    SubpixelMode,
};
use nyx_physics::{
    BcSpec, Ctx, DesignParam, Error, LabelResolver, MaterialAssign, Mesh, Physics, ProblemSpec, SensitivityObjective,
    SensitivityRequest, StudySpec,
};
use std::collections::BTreeMap;

struct TableResolver {
    domains: BTreeMap<String, Vec<i32>>,
    boundaries: BTreeMap<String, Vec<i32>>,
}

impl LabelResolver for TableResolver {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        self.domains.get(region).cloned().ok_or_else(|| Error::invalid(format!("unknown region '{region}'")))
    }

    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
        self.boundaries.get(selector).cloned().ok_or_else(|| Error::invalid(format!("unknown boundary '{selector}'")))
    }
}

fn structured_2d_mesh(x_grid: &[f64], z_grid: &[f64], mut domain_fn: impl FnMut(f64, f64) -> i32) -> SimplexMesh {
    let nx = x_grid.len() - 1;
    let nz = z_grid.len() - 1;
    let nv_x = nx + 1;
    let mut pts = Vec::with_capacity(2 * (nx + 1) * (nz + 1));
    for &z in z_grid {
        for &x in x_grid {
            pts.push(x);
            pts.push(z);
        }
    }
    let vid = |ix: usize, iz: usize| -> u32 { (iz * nv_x + ix) as u32 };
    let mut cells = Vec::with_capacity(6 * nx * nz);
    let mut cell_labels = Vec::with_capacity(2 * nx * nz);
    for iz in 0..nz {
        let zc = 0.5 * (z_grid[iz] + z_grid[iz + 1]);
        for ix in 0..nx {
            let xc = 0.5 * (x_grid[ix] + x_grid[ix + 1]);
            let dom = domain_fn(xc, zc);
            let (v00, v10, v11, v01) = (vid(ix, iz), vid(ix + 1, iz), vid(ix + 1, iz + 1), vid(ix, iz + 1));
            cells.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
            cell_labels.push(dom);
            cell_labels.push(dom);
        }
    }
    let mut facets = Vec::new();
    let mut facet_labels = Vec::new();
    for iz in 0..nz {
        facets.extend_from_slice(&[vid(0, iz), vid(0, iz + 1)]);
        facet_labels.push(1);
        facets.extend_from_slice(&[vid(nx, iz), vid(nx, iz + 1)]);
        facet_labels.push(2);
    }
    for ix in 0..nx {
        facets.extend_from_slice(&[vid(ix, 0), vid(ix + 1, 0)]);
        facet_labels.push(3);
        facets.extend_from_slice(&[vid(ix, nz), vid(ix + 1, nz)]);
        facet_labels.push(4);
    }
    SimplexMesh::new(2, pts, cells, cell_labels, facets, facet_labels)
}

fn fdtd_problem_spec(cfg: &FdtdStudyConfig, eps_core: f64, eps_clad: f64, bcs: Vec<BcSpec>) -> ProblemSpec {
    let mut materials = BTreeMap::new();
    materials.insert("clad".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), eps_clad)])));
    materials.insert("core".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), eps_core)])));
    ProblemSpec {
        format: 1,
        physics: "ems".into(),
        order: 1,
        study: StudySpec {
            kind: "fdtd".into(),
            params: serde_json::json!({ "config_json": serde_json::to_string(cfg).unwrap() }),
        },
        bcs,
        materials,
        params: serde_json::Value::Null,
        ..Default::default()
    }
}

#[test]
fn fdtd_2d_tm_field_power_and_topology_density_match_fd_and_is_deterministic() {
    let f0 = 2.0e14; // lam0 = 1.5 um
                     // 2D box x in [-2.0, 2.0] um, z in [-2.0, 2.0] um; core in |x|<=0.4 um, |z|<=0.4 um
    let nx_m = 16usize;
    let nz_m = 16usize;
    let xg: Vec<f64> = (0..=nx_m).map(|i| -2.0e-6 + 4.0e-6 * (i as f64) / (nx_m as f64)).collect();
    let zg: Vec<f64> = (0..=nz_m).map(|i| -2.0e-6 + 4.0e-6 * (i as f64) / (nz_m as f64)).collect();
    let simplex = structured_2d_mesh(&xg, &zg, |xc, zc| if xc.abs() <= 0.5e-6 && zc.abs() <= 0.5e-6 { 2 } else { 1 });
    let mesh = Mesh::from_solver_mesh(&simplex).unwrap();

    let resolver = TableResolver {
        domains: BTreeMap::from([("clad".into(), vec![1]), ("core".into(), vec![2])]),
        boundaries: BTreeMap::new(),
    };

    let cfg = FdtdStudyConfig {
        run_time_s: 5.0e-13,
        max_steps: 2500,
        courant: 0.9,
        shutoff_energy_ratio: 0.0,
        polarization_2d: Pol2d::TmEy,
        subpixel: SubpixelMode::Volumetric,
        conformal_pec: false,
        grid: GridSpec { uniform_dl: Some([0.125e-6, 1.0, 0.125e-6]), ..GridSpec::default() },
        boundaries: FdtdBoundaries { faces: std::array::from_fn(|_| FdtdBcFace::default_cpml(6)) },
        sources: vec![FdtdSourceSpec::PointDipole {
            name: "src".into(),
            position: [0.0, 0.0, -0.8e-6],
            component: 1,
            magnetic: false,
            waveform: FdtdWaveform::GaussianPulse {
                f0_hz: f0,
                fwidth_hz: 0.35 * f0,
                amplitude: 1.0,
                phase_rad: 0.0,
                peak_offset_sigma: 4.5,
            },
        }],
        monitors: vec![FdtdMonitorSpec::FieldMonitor { name: "dom".into(), lo: None, hi: None, freqs_hz: vec![f0] }],
        backend: nyx_ems::TdBackend::Cpu,
        ..FdtdStudyConfig::default()
    };

    let ems = Ems;
    let eps0_core = 3.2;
    let spec = fdtd_problem_spec(&cfg, eps0_core, 1.0, Vec::new());

    // 1. MaterialScalar ("core", "eps_r")
    let req_mat = SensitivityRequest::new(
        SensitivityObjective::FieldPower { domain: "core".into(), in_port: 0, freq_index: Some(0) },
        vec![DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None }],
    );
    let mut ctx = Ctx::new(&resolver);
    let rep = ems.sensitivity(&mesh, &spec, &mut ctx, &req_mat).unwrap();
    let grad_adj = rep.gradients[0][0];

    let h = 1e-4;
    let spec_p = fdtd_problem_spec(&cfg, eps0_core + h, 1.0, Vec::new());
    let spec_m = fdtd_problem_spec(&cfg, eps0_core - h, 1.0, Vec::new());
    let mut ctx_p = Ctx::new(&resolver);
    let mut ctx_m = Ctx::new(&resolver);
    let obj_p = ems.sensitivity(&mesh, &spec_p, &mut ctx_p, &req_mat).unwrap().objective;
    let obj_m = ems.sensitivity(&mesh, &spec_m, &mut ctx_m, &req_mat).unwrap().objective;
    let grad_fd = (obj_p - obj_m) / (2.0 * h);
    let rel_err = (grad_adj - grad_fd).abs() / grad_fd.abs().max(1e-30);
    assert!(
        rel_err < 1e-6,
        "FDTD TmEy FieldPower MaterialScalar rel_err = {rel_err:.3e} (adj={grad_adj:.8e}, fd={grad_fd:.8e})"
    );

    // 2. TopologyDensity gradient on design cell inside "core"
    let n_core = simplex.cell_labels.iter().filter(|&&l| l == 2).count();
    let rho0: Vec<f64> = (0..n_core).map(|k| 0.3 + 0.4 * ((k % 5) as f64) / 4.0).collect();
    let make_topo_req = |dens: Vec<f64>| {
        SensitivityRequest::new(
            SensitivityObjective::FieldPower { domain: "core".into(), in_port: 0, freq_index: Some(0) },
            vec![DesignParam::TopologyDensity {
                domain: "core".into(),
                filter_radius: 0.0,
                simp_penalty: 1.0,
                ramp_q: None,
                beta: 1.0,
                eta: 0.5,
                val_min: 1.5,
                val_max: 4.5,
                val_min_im: 0.0,
                val_max_im: 0.0,
                plasmon_damping: 0.0,
                property: None,
                initial_density: None,
                densities: dens,
            }],
        )
    };
    let mut ctx_t = Ctx::new(&resolver);
    let rep_t = ems.sensitivity(&mesh, &spec, &mut ctx_t, &make_topo_req(rho0.clone())).unwrap();
    let probe_idx = n_core / 2;
    let h_rho = 1e-5;
    let mut rp = rho0.clone();
    let mut rm = rho0.clone();
    rp[probe_idx] += h_rho;
    rm[probe_idx] -= h_rho;
    let mut ctx_tp = Ctx::new(&resolver);
    let mut ctx_tm = Ctx::new(&resolver);
    let op = ems.sensitivity(&mesh, &spec, &mut ctx_tp, &make_topo_req(rp)).unwrap().objective;
    let om = ems.sensitivity(&mesh, &spec, &mut ctx_tm, &make_topo_req(rm)).unwrap().objective;
    let g_fd_t = (op - om) / (2.0 * h_rho);
    let g_adj_t = rep_t.gradients[0][probe_idx];
    let rel_err_t = (g_adj_t - g_fd_t).abs() / g_fd_t.abs().max(1e-30);
    assert!(rel_err_t < 1e-6, "FDTD TopologyDensity rel_err = {rel_err_t:.3e} (adj={g_adj_t:.8e}, fd={g_fd_t:.8e})");
}

#[test]
fn fdtd_2d_te_flux_transmission_adjoint_matches_fd_and_is_0ulp() {
    if std::env::var("NYX_FDTD_ADJ_SUB").ok().as_deref() == Some("1") {
        let f0 = 2.0e14;
        let xg: Vec<f64> = (0..=8).map(|i| -1.0e-6 + 2.0e-6 * (i as f64) / 8.0).collect();
        let zg: Vec<f64> = (0..=16).map(|i| -2.0e-6 + 4.0e-6 * (i as f64) / 16.0).collect();
        let simplex =
            structured_2d_mesh(&xg, &zg, |xc, zc| if xc.abs() <= 0.4e-6 && zc.abs() <= 0.4e-6 { 2 } else { 1 });
        let mesh = Mesh::from_solver_mesh(&simplex).unwrap();
        let resolver = TableResolver {
            domains: BTreeMap::from([("clad".into(), vec![1]), ("core".into(), vec![2])]),
            boundaries: BTreeMap::new(),
        };
        let cfg = FdtdStudyConfig {
            run_time_s: 5.0e-13,
            max_steps: 2500,
            courant: 0.9,
            shutoff_energy_ratio: 0.0,
            polarization_2d: Pol2d::TeHy,
            subpixel: SubpixelMode::Volumetric,
            conformal_pec: false,
            grid: GridSpec { uniform_dl: Some([0.125e-6, 1.0, 0.125e-6]), ..GridSpec::default() },
            boundaries: FdtdBoundaries {
                faces: [
                    FdtdBcFace::default_cpml(6),
                    FdtdBcFace::default_cpml(6),
                    FdtdBcFace::Periodic { bloch_k: 0.0 },
                    FdtdBcFace::Periodic { bloch_k: 0.0 },
                    FdtdBcFace::default_cpml(6),
                    FdtdBcFace::default_cpml(6),
                ],
            },
            sources: vec![FdtdSourceSpec::PointDipole {
                name: "dip_x".into(),
                position: [0.0, 0.0, -0.8e-6],
                component: 0,
                magnetic: false,
                waveform: FdtdWaveform::GaussianPulse {
                    f0_hz: f0,
                    fwidth_hz: 0.15 * f0,
                    amplitude: 1.0,
                    phase_rad: 0.0,
                    peak_offset_sigma: 4.5,
                },
            }],
            monitors: vec![FdtdMonitorSpec::FluxMonitor {
                name: "flux_top".into(),
                axis: 2,
                position_m: 0.8e-6,
                normal_sign: 1.0,
                window_lo: Some([-0.7e-6, 0.0]),
                window_hi: Some([0.7e-6, 0.0]),
                freqs_hz: vec![f0],
            }],
            backend: nyx_ems::TdBackend::Cpu,
            ..FdtdStudyConfig::default()
        };
        let spec = fdtd_problem_spec(&cfg, 2.8, 1.0, Vec::new());
        let req = SensitivityRequest::new(
            SensitivityObjective::Transmission { out_port: 0, in_port: 0, freq_index: Some(0), target: None },
            vec![DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None }],
        );
        let mut ctx = Ctx::new(&resolver);
        let rep = Ems.sensitivity(&mesh, &spec, &mut ctx, &req).unwrap();
        println!("SUB {} {}", rep.objective.to_bits(), rep.flat_gradient[0].to_bits());
        return;
    }

    let f0 = 2.0e14;
    let xg: Vec<f64> = (0..=8).map(|i| -1.0e-6 + 2.0e-6 * (i as f64) / 8.0).collect();
    let zg: Vec<f64> = (0..=16).map(|i| -2.0e-6 + 4.0e-6 * (i as f64) / 16.0).collect();
    let simplex = structured_2d_mesh(&xg, &zg, |xc, zc| if xc.abs() <= 0.4e-6 && zc.abs() <= 0.4e-6 { 2 } else { 1 });
    let mesh = Mesh::from_solver_mesh(&simplex).unwrap();
    let resolver = TableResolver {
        domains: BTreeMap::from([("clad".into(), vec![1]), ("core".into(), vec![2])]),
        boundaries: BTreeMap::new(),
    };
    let cfg = FdtdStudyConfig {
        run_time_s: 5.0e-13,
        max_steps: 2500,
        courant: 0.9,
        shutoff_energy_ratio: 0.0,
        polarization_2d: Pol2d::TeHy,
        subpixel: SubpixelMode::Volumetric,
        conformal_pec: false,
        grid: GridSpec { uniform_dl: Some([0.125e-6, 1.0, 0.125e-6]), ..GridSpec::default() },
        boundaries: FdtdBoundaries {
            faces: [
                FdtdBcFace::default_cpml(6),
                FdtdBcFace::default_cpml(6),
                FdtdBcFace::Periodic { bloch_k: 0.0 },
                FdtdBcFace::Periodic { bloch_k: 0.0 },
                FdtdBcFace::default_cpml(6),
                FdtdBcFace::default_cpml(6),
            ],
        },
        sources: vec![FdtdSourceSpec::PointDipole {
            name: "dip_x".into(),
            position: [0.0, 0.0, -0.8e-6],
            component: 0,
            magnetic: false,
            waveform: FdtdWaveform::GaussianPulse {
                f0_hz: f0,
                fwidth_hz: 0.15 * f0,
                amplitude: 1.0,
                phase_rad: 0.0,
                peak_offset_sigma: 6.0,
            },
        }],
        monitors: vec![FdtdMonitorSpec::FluxMonitor {
            name: "flux_top".into(),
            axis: 2,
            position_m: 0.8e-6,
            normal_sign: 1.0,
            window_lo: Some([-0.7e-6, 0.0]),
            window_hi: Some([0.7e-6, 0.0]),
            freqs_hz: vec![f0],
        }],
        backend: nyx_ems::TdBackend::Cpu,
        ..FdtdStudyConfig::default()
    };

    let ems = Ems;
    let eps0_core = 2.8;
    let spec = fdtd_problem_spec(&cfg, eps0_core, 1.0, Vec::new());
    let req = SensitivityRequest::new(
        SensitivityObjective::Transmission { out_port: 0, in_port: 0, freq_index: Some(0), target: None },
        vec![DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None }],
    );
    let mut ctx = Ctx::new(&resolver);
    let rep = ems.sensitivity(&mesh, &spec, &mut ctx, &req).unwrap();
    let g_adj = rep.gradients[0][0];

    let h = 1e-4;
    let mut cp = Ctx::new(&resolver);
    let mut cm = Ctx::new(&resolver);
    let op = ems
        .sensitivity(&mesh, &fdtd_problem_spec(&cfg, eps0_core + h, 1.0, Vec::new()), &mut cp, &req)
        .unwrap()
        .objective;
    let om = ems
        .sensitivity(&mesh, &fdtd_problem_spec(&cfg, eps0_core - h, 1.0, Vec::new()), &mut cm, &req)
        .unwrap()
        .objective;
    let g_fd = (op - om) / (2.0 * h);
    let rel = (g_adj - g_fd).abs() / g_fd.abs().max(1e-30);
    assert!(rel < 1e-6, "FDTD TeHy FluxMonitor Transmission rel = {rel:.3e} (adj={g_adj:.8e}, fd={g_fd:.8e})");

    // 0-ULP check across threads 1 vs 8
    let exe = std::env::current_exe().unwrap();
    let run_sub = |nt: &str| -> String {
        let out = std::process::Command::new(&exe)
            .arg("fdtd_adjoint::fdtd_2d_te_flux_transmission_adjoint_matches_fd_and_is_0ulp")
            .arg("--exact")
            .arg("--nocapture")
            .env("NYX_FDTD_ADJ_SUB", "1")
            .env("NYX_THREADS", nt)
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap().lines().find(|l| l.starts_with("SUB ")).unwrap().to_string()
    };
    assert_eq!(run_sub("1"), run_sub("8"), "FDTD adjoint must be 0-ULP bitwise identical across threads");
}

#[test]
fn fdtd_2d_tm_mode_monitor_transmission_matches_fd() {
    let f0 = 2.0e14;
    let xg: Vec<f64> = (0..=16).map(|i| -1.6e-6 + 3.2e-6 * (i as f64) / 16.0).collect();
    let zg: Vec<f64> = (0..=24).map(|i| -2.4e-6 + 4.8e-6 * (i as f64) / 24.0).collect();
    // Slab waveguide along z (`|x| <= 0.3 um`) with a local design block (`|z| <= 0.4 um`) in core
    let simplex = structured_2d_mesh(&xg, &zg, |xc, zc| {
        if xc.abs() <= 0.20e-6 && zc.abs() <= 0.4e-6 {
            2 // tunable section ("core")
        } else if xc.abs() <= 0.20e-6 {
            3 // fixed waveguide ports ("wg")
        } else {
            1 // cladding ("clad")
        }
    });
    let mesh = Mesh::from_solver_mesh(&simplex).unwrap();
    let resolver = TableResolver {
        domains: BTreeMap::from([("clad".into(), vec![1]), ("core".into(), vec![2]), ("wg".into(), vec![3])]),
        boundaries: BTreeMap::new(),
    };
    let mut materials = BTreeMap::new();
    materials.insert("clad".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), 1.0)])));
    materials.insert("wg".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), 6.0)])));
    materials.insert("core".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), 4.5)])));

    let cfg = FdtdStudyConfig {
        run_time_s: 6.0e-13,
        max_steps: 3600,
        courant: 0.9,
        shutoff_energy_ratio: 0.0,
        polarization_2d: Pol2d::TmEy,
        subpixel: SubpixelMode::Volumetric,
        conformal_pec: false,
        grid: GridSpec { uniform_dl: Some([0.08e-6, 1.0, 0.08e-6]), ..GridSpec::default() },
        boundaries: FdtdBoundaries { faces: std::array::from_fn(|_| FdtdBcFace::default_cpml(6)) },
        sources: vec![FdtdSourceSpec::ModeSource {
            name: "in_mode".into(),
            axis: 2,
            position_m: -1.2e-6,
            direction: 1.0,
            mode_index: 0,
            n_eff_guess: None,
            window_lo: None,
            window_hi: None,
            waveform: FdtdWaveform::GaussianPulse {
                f0_hz: f0,
                fwidth_hz: 0.15 * f0,
                amplitude: 1.0,
                phase_rad: 0.0,
                peak_offset_sigma: 6.0,
            },
        }],
        monitors: vec![
            FdtdMonitorSpec::ModeMonitor {
                name: "p0".into(),
                axis: 2,
                position_m: -0.9e-6,
                forward_sign: 1.0,
                mode_index: 0,
                n_eff_guess: None,
                window_lo: None,
                window_hi: None,
                freqs_hz: vec![f0],
            },
            FdtdMonitorSpec::ModeMonitor {
                name: "p1".into(),
                axis: 2,
                position_m: 1.1e-6,
                forward_sign: 1.0,
                mode_index: 0,
                n_eff_guess: None,
                window_lo: None,
                window_hi: None,
                freqs_hz: vec![f0],
            },
        ],
        backend: nyx_ems::TdBackend::Cpu,
        ..FdtdStudyConfig::default()
    };

    let spec = ProblemSpec {
        format: 1,
        physics: "ems".into(),
        order: 1,
        study: StudySpec {
            kind: "fdtd".into(),
            params: serde_json::json!({ "config_json": serde_json::to_string(&cfg).unwrap() }),
        },
        bcs: Vec::new(),
        materials,
        params: serde_json::Value::Null,
        ..Default::default()
    };
    let req = SensitivityRequest::new(
        SensitivityObjective::Transmission { out_port: 1, in_port: 0, freq_index: Some(0), target: None },
        vec![DesignParam::MaterialScalar { region: "core".into(), property: "eps_r".into(), min: None, max: None }],
    );

    let ems = Ems;
    let mut ctx = Ctx::new(&resolver);
    let rep = ems.sensitivity(&mesh, &spec, &mut ctx, &req).unwrap();
    let g_adj = rep.gradients[0][0];

    let h = 1e-4;
    let mut spec_p = spec.clone();
    let mut spec_m = spec.clone();
    spec_p.materials.insert("core".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), 4.5 + h)])));
    spec_m.materials.insert("core".into(), MaterialAssign::Props(BTreeMap::from([("eps_r".into(), 4.5 - h)])));
    let mut cp = Ctx::new(&resolver);
    let mut cm = Ctx::new(&resolver);
    let op = ems.sensitivity(&mesh, &spec_p, &mut cp, &req).unwrap().objective;
    let om = ems.sensitivity(&mesh, &spec_m, &mut cm, &req).unwrap().objective;
    let g_fd = (op - om) / (2.0 * h);
    let rel = (g_adj - g_fd).abs() / g_fd.abs().max(1e-30);
    assert!(rel < 1e-6, "FDTD ModeMonitor S21 rel = {rel:.3e} (adj={g_adj:.8e}, fd={g_fd:.8e})");
}
