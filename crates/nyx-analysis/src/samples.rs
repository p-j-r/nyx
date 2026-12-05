// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The modes of a `SolveResult` as weighted samples of the field, which is what the polarization analysis integrates.
//!
//! A mode study of `ems` states its frame (`nyx_physics::FieldFrame`: the lateral, normal and propagation axes, the handedness, the absorbing
//! domains to leave out) and gives, per mode, the complex electric field at the nodes of every cell as the cell fields `Ex`, `Ey`, `Ez`
//! (wafer axes). This module reads them back:
//!
//! * a **cross-section** (2D) is sampled at the 24 points of `femcore::optical::fine_rule` of every cell outside the absorbing domains, with
//!   the field interpolated from the nodes (P1 or P2 shape functions); the weight is the rule weight times the cell area. The mode fields are
//!   piecewise quadratic, so the interpolation is exact and the Stokes sums are those of the solver's own field;
//! * a **3D mode or cavity** is sampled at the degree-4 tetrahedral quadrature rule (`quad_rule(3, 4)`) of every cell outside the absorbing
//!   domains, interpolated over all P1 (4) or P2 (10) nodes of the tetrahedron.

use crate::modes::{AnalysisOptions, ModeInput};
use crate::polarization::{Cx, Sample, TimeConvention};
use femcore::fem_mixed::{lagrange_nloc, lagrange_shape, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell};
use femcore::mesh::cells::CellType;
use femcore::optical::fine_rule;
use nyx_physics::{CellField, Error, FieldFrame, Mesh, Solution, SolveResult};

/// The modes of a result, ready for `analyze_modes`, and the options that go with them.
pub struct PolarizationInput {
    pub modes: Vec<ModeInput>,
    pub options: AnalysisOptions,
}

/// Whether a result has what the polarization analysis needs: a stated frame and, in every solution, the three complex field components as
/// cell fields.
pub fn applies(result: &SolveResult) -> bool {
    let Some(frame) = FieldFrame::of(result) else {
        return false;
    };
    !result.solutions.is_empty()
        && result
            .solutions
            .iter()
            .all(|s| frame.names().iter().all(|a| s.cell_fields.iter().any(|f| f.name == format!("E{a}"))))
}

/// Reads the modes of `result` (solved on `mesh`) as weighted samples.
pub fn polarization_input(mesh: &Mesh, result: &SolveResult) -> Result<PolarizationInput, Error> {
    let frame = FieldFrame::of(result).ok_or_else(|| {
        Error::invalid("the result states no field frame (scalar \"field frame\"): it has no modes to analyse")
    })?;
    let mixed = crate::resolve_result_mixed(mesh, result)?;
    let dim = mixed.dim;
    if dim != result.dim as usize {
        return Err(Error::invalid(format!("the result is {}D but the mesh is {dim}D", result.dim)));
    }
    let skipped: Vec<bool> = (0..mixed.n_cells()).map(|c| frame.outside.contains(&mixed.cell_labels[c])).collect();
    let cavity = matches!(result.study.as_str(), "cavity" | "eigenfrequency" | "axisymmetric_eigenfrequency");
    let mut modes = vec![];
    for (j, sol) in result.solutions.iter().enumerate() {
        let comp = |axis: usize| -> Result<&CellField, Error> {
            let name = format!("E{}", ["x", "y", "z"][axis]);
            sol.cell_fields.iter().find(|f| f.name == name).ok_or_else(|| {
                let have: Vec<&str> = sol.cell_fields.iter().map(|f| f.name.as_str()).collect();
                Error::invalid(format!(
                    "mode {} ('{}') has no cell field '{name}'; it has: {}",
                    j + 1,
                    sol.label,
                    have.join(", ")
                ))
            })
        };
        let (lat, nor, prop) = (comp(frame.lateral)?, comp(frame.normal)?, comp(frame.propagation)?);
        let nloc = lat.nloc;
        if nor.nloc != nloc || prop.nloc != nloc || nloc == 0 {
            return Err(Error::invalid(format!(
                "the field components of mode {} have different numbers of nodes per cell",
                j + 1
            )));
        }
        let ncell = mixed.n_cells();
        for f in [lat, nor, prop] {
            if f.re.len() != ncell * nloc || (!f.im.is_empty() && f.im.len() != ncell * nloc) {
                return Err(Error::invalid(format!(
                    "cell field '{}' of mode {} has {} values for {ncell} cells of {nloc} nodes (is the result from this mesh?)",
                    f.name,
                    j + 1,
                    f.re.len()
                )));
            }
        }
        let space = crate::infer_cell_field_space(&mixed, nloc)?;
        let at = |f: &CellField, base: usize, n: &[f64]| -> Cx {
            let mut v = [0.0, 0.0];
            for (a, na) in n.iter().enumerate() {
                v[0] += na * f.re[base + a];
                if !f.im.is_empty() {
                    v[1] += na * f.im[base + a];
                }
            }
            v
        };
        let mut samples = vec![];
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        if dim == 3 {
            let rules = quad_rules_mixed_table(4);
            let shapes: [Vec<Vec<f64>>; 5] = [
                Vec::new(),
                Vec::new(),
                rules[2].pts.iter().map(|p| lagrange_shape(CellType::Tet, space, p).0).collect(),
                rules[3].pts.iter().map(|p| lagrange_shape(CellType::Prism, space, p).0).collect(),
                rules[4].pts.iter().map(|p| lagrange_shape(CellType::Hex, space, p).0).collect(),
            ];
            for c in (0..ncell).filter(|&c| !skipped[c]) {
                let ct = mixed.cell_type(c);
                let cloc = lagrange_nloc(ct, space);
                let base = c * nloc;
                let iso = IsoparametricCell::from_mesh(&mixed, c);
                let rule = &rules[ct.code() as usize];
                let ct_shapes = &shapes[ct.code() as usize];
                for ((p, &w), n) in rule.pts.iter().zip(&rule.w).zip(ct_shapes) {
                    let jac = iso.eval_into(p, &mut sn, &mut sdn);
                    samples.push(Sample {
                        lat: at(lat, base, &n[..cloc]),
                        nor: at(nor, base, &n[..cloc]),
                        prop: at(prop, base, &n[..cloc]),
                        w: w * jac.det.abs(),
                    });
                }
            }
        } else {
            let (tri_pts, tri_wts) = fine_rule();
            let tri_ref: Vec<[f64; 3]> = tri_pts.iter().map(|p| [p[1], p[2], 0.0]).collect();
            let tri_shapes: Vec<Vec<f64>> = tri_ref.iter().map(|p| lagrange_shape(CellType::Tri, space, p).0).collect();
            let quad_rule_2d = quad_rule_mixed(CellType::Quad, 6);
            let quad_shapes: Vec<Vec<f64>> =
                quad_rule_2d.pts.iter().map(|p| lagrange_shape(CellType::Quad, space, p).0).collect();
            for c in (0..ncell).filter(|&c| !skipped[c]) {
                let ct = mixed.cell_type(c);
                let cloc = lagrange_nloc(ct, space);
                let base = c * nloc;
                let iso = IsoparametricCell::from_mesh(&mixed, c);
                match ct {
                    CellType::Tri => {
                        for ((p, &w), n) in tri_ref.iter().zip(&tri_wts).zip(&tri_shapes) {
                            let jac = iso.eval_into(p, &mut sn, &mut sdn);
                            samples.push(Sample {
                                lat: at(lat, base, &n[..cloc]),
                                nor: at(nor, base, &n[..cloc]),
                                prop: at(prop, base, &n[..cloc]),
                                w: w * 0.5 * jac.det.abs(),
                            });
                        }
                    }
                    CellType::Quad => {
                        for ((p, &w), n) in quad_rule_2d.pts.iter().zip(&quad_rule_2d.w).zip(&quad_shapes) {
                            let jac = iso.eval_into(p, &mut sn, &mut sdn);
                            samples.push(Sample {
                                lat: at(lat, base, &n[..cloc]),
                                nor: at(nor, base, &n[..cloc]),
                                prop: at(prop, base, &n[..cloc]),
                                w: w * jac.det.abs(),
                            });
                        }
                    }
                    _ => {
                        return Err(Error::invalid(format!("unexpected 3D cell type {ct:?} in 2D mesh")));
                    }
                }
            }
        }
        modes.push(ModeInput { label: format!("mode {}", j + 1), neff: eigenvalue_of(sol, cavity)?, samples });
    }
    const AXES: [char; 3] = ['x', 'y', 'z'];
    let mut options = AnalysisOptions {
        frame_axes: [AXES[frame.lateral], AXES[frame.normal], AXES[frame.propagation]],
        ..Default::default()
    };
    if frame.left_handed {
        options.class.time = TimeConvention::MinusI;
    }
    if cavity {
        let fmax = modes.iter().map(|m| m.neff.0.abs()).fold(0.0, f64::max);
        options.value_label = "f (THz)".into();
        options.degeneracy_tol = 1e-6 * fmax;
    }
    Ok(PolarizationInput { modes, options })
}

/// The number shown beside a mode: the effective index of a waveguide mode, the frequency in THz of a cavity mode.
fn eigenvalue_of(sol: &Solution, cavity: bool) -> Result<(f64, f64), Error> {
    if cavity {
        let [re, im] = sol
            .eigenvalue
            .or_else(|| sol.value.map(|v| [v, 0.0]))
            .ok_or_else(|| Error::invalid("a cavity mode has no frequency"))?;
        Ok((re / 1e12, im / 1e12))
    } else {
        let [re, im] = sol.eigenvalue.ok_or_else(|| Error::invalid("a mode has no effective index"))?;
        Ok((re, im))
    }
}

/// Spherical/cylindrical mode classification (`TE`/`TM`/`hybrid`, `m`, radial order `n_r`, axial order `n_z`,
/// and estimated angular order `l_est`) for axisymmetric 2D resonators (`P2-3`).
#[derive(Clone, Debug, PartialEq)]
pub struct AxisymmetricModeClass {
    pub pol: String,
    pub m: i64,
    pub n_r: usize,
    pub n_z: usize,
    pub l_est: usize,
    pub radial_e_fraction: f64,
    pub azimuthal_fraction: f64,
    pub label: String,
}

fn count_profile_peaks(bins: &[f64]) -> usize {
    let max_val = bins.iter().copied().fold(0.0_f64, f64::max);
    if max_val <= 0.0 {
        return 1;
    }
    let thresh = 0.05 * max_val;
    let nz: Vec<f64> = bins.iter().copied().filter(|&v| v > 0.0).collect();
    if nz.len() < 3 {
        return 1;
    }
    let mut peaks = 0usize;
    for i in 0..nz.len() {
        let left_ok = i == 0 || nz[i] > nz[i - 1];
        let right_ok = i + 1 == nz.len() || nz[i] >= nz[i + 1];
        if left_ok && right_ok && nz[i] >= thresh {
            peaks += 1;
        }
    }
    peaks.max(1)
}

/// Classifies every mode of an `axisymmetric_modes` result as `TE`/`TM`/`hybrid` with `(m, n_r, n_z, l_est)` (`P2-3`).
pub fn classify_axisymmetric_modes(mesh: &Mesh, result: &SolveResult) -> Result<Vec<AxisymmetricModeClass>, Error> {
    let disc = crate::resolve_result_mixed(mesh, result)?;
    if disc.dim != 2 {
        return Err(Error::invalid("axisymmetric classification requires a 2D (r, z) mesh"));
    }
    let frame = FieldFrame::of(result).ok_or_else(|| Error::invalid("missing 'field frame' scalar"))?;
    let outside = frame.outside;
    let m_az = result
        .scalars
        .iter()
        .find(|(k, _)| k == "azimuthal_order")
        .and_then(|(_, v)| match v {
            nyx_physics::Scalar::Num(x) => Some(x.round() as i64),
            _ => None,
        })
        .unwrap_or(0);

    let mut out = Vec::with_capacity(result.solutions.len());
    for sol in &result.solutions {
        let e = crate::mode_volume::find_e_fields(sol, "")?;
        let nloc = e[0].nloc;
        let space = crate::infer_cell_field_space(&disc, nloc)?;

        #[derive(Clone, Copy)]
        struct AxisymSample {
            r: f64,
            z: f64,
            er: [f64; 2],
            ez: [f64; 2],
            e2: f64,
            wt: f64,
        }

        let mut pts: Vec<AxisymSample> = Vec::new();
        let mut tot_w = 0.0_f64;
        let mut z_num = 0.0_f64;
        let mut e_theta_tot = 0.0_f64;
        let mut z_min = f64::INFINITY;
        let mut z_max = f64::NEG_INFINITY;

        crate::mode_volume::for_each_vol_quad_point(&disc, space, true, |ci, sh, wt, pt| {
            let dom = disc.cell_labels[ci];
            if outside.contains(&dom) {
                return;
            }
            let base = ci * nloc;
            let (err, eri) = crate::mode_volume::eval_cfield_at(e[frame.lateral], base, sh);
            let (ezr, ezi) = crate::mode_volume::eval_cfield_at(e[frame.normal], base, sh);
            let (etr, eti) = crate::mode_volume::eval_cfield_at(e[frame.propagation], base, sh);
            let er2 = err * err + eri * eri;
            let ez2 = ezr * ezr + ezi * ezi;
            let et2 = etr * etr + eti * eti;
            let e2 = er2 + ez2 + et2;
            let r = pt[0].max(0.0);
            let z = pt[1];
            z_min = z_min.min(z);
            z_max = z_max.max(z);
            tot_w += wt * e2;
            z_num += wt * e2 * z;
            e_theta_tot += wt * et2;
            pts.push(AxisymSample { r, z, er: [err, eri], ez: [ezr, ezi], e2, wt });
        })?;

        if tot_w <= 0.0 {
            out.push(AxisymmetricModeClass {
                pol: "unknown".into(),
                m: m_az,
                n_r: 1,
                n_z: 1,
                l_est: m_az.unsigned_abs() as usize,
                radial_e_fraction: 0.0,
                azimuthal_fraction: 0.0,
                label: format!("unknown m={m_az}"),
            });
            continue;
        }
        let z_c = z_num / tot_w;
        let mut e_sph_r_tot = 0.0_f64;
        let mut r_sph_max = 0.0_f64;
        for s in &pts {
            let dz = s.z - z_c;
            let rsph = s.r.hypot(dz);
            r_sph_max = r_sph_max.max(rsph);
            if rsph > 0.0 {
                let re_rad = (s.r * s.er[0] + dz * s.ez[0]) / rsph;
                let im_rad = (s.r * s.er[1] + dz * s.ez[1]) / rsph;
                e_sph_r_tot += s.wt * (re_rad * re_rad + im_rad * im_rad);
            }
        }
        let f_sph_r = (e_sph_r_tot / tot_w).clamp(0.0, 1.0);
        let f_theta = (e_theta_tot / tot_w).clamp(0.0, 1.0);
        let pol = if f_sph_r < 0.12 {
            "TE"
        } else if f_theta < 0.5 || f_sph_r >= 0.25 {
            "TM"
        } else {
            "hybrid"
        };

        const NB: usize = 16;
        let mut r_bins = [0.0_f64; NB];
        let mut r_wt = [0.0_f64; NB];
        let mut z_bins = [0.0_f64; NB];
        let mut z_wt = [0.0_f64; NB];
        let mut th_bins = [0.0_f64; NB];
        let mut th_wt = [0.0_f64; NB];
        let dz_span = (z_max - z_min).max(1e-30);
        let r_span = r_sph_max.max(1e-30);
        for s in &pts {
            let rsph = s.r.hypot(s.z - z_c);
            let ir = ((rsph / r_span) * (NB as f64)).min((NB - 1) as f64) as usize;
            let iz = (((s.z - z_min) / dz_span) * (NB as f64)).min((NB - 1) as f64) as usize;
            let th = s.r.atan2(s.z - z_c) / std::f64::consts::PI;
            let it = ((th * (NB as f64)).floor().max(0.0)).min((NB - 1) as f64) as usize;
            r_bins[ir] += s.wt * s.e2;
            r_wt[ir] += s.wt;
            z_bins[iz] += s.wt * s.e2;
            z_wt[iz] += s.wt;
            th_bins[it] += s.wt * s.e2;
            th_wt[it] += s.wt;
        }
        for b in 0..NB {
            if r_wt[b] > 0.0 {
                r_bins[b] /= r_wt[b];
            }
            if z_wt[b] > 0.0 {
                z_bins[b] /= z_wt[b];
            }
            if th_wt[b] > 0.0 {
                th_bins[b] /= th_wt[b];
            }
        }
        let n_r = count_profile_peaks(&r_bins);
        let n_z = count_profile_peaks(&z_bins);
        let n_th = count_profile_peaks(&th_bins);
        let l_est = m_az.unsigned_abs() as usize + n_th.saturating_sub(1);
        let label = format!("{pol} (m={m_az}, n_r={n_r}, n_z={n_z}, l~{l_est})");
        out.push(AxisymmetricModeClass {
            pol: pol.into(),
            m: m_az,
            n_r,
            n_z,
            l_est,
            radial_e_fraction: f_sph_r,
            azimuthal_fraction: f_theta,
            label,
        });
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::SimplexMesh;
    use nyx_physics::{FieldFrame, Scalar};

    #[test]
    fn curved_tet_samples_use_curved_jacobian_weight() {
        let mut sm = SimplexMesh::new(
            3,
            vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
            vec![0, 1, 2, 3],
            vec![1],
            vec![0, 1, 2],
            vec![1],
        );
        // Bow edge (1, 2) outward into +x,+y,+z to inflate curved tet volume above straight 1/6.
        sm.set_edge_nodes(&[([1, 2], [0.7, 0.7, 0.2])]);
        let mesh = Mesh::from_solver_mesh(&sm).unwrap();
        let frame = FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![] };
        let res = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 3,
            order: 1,
            solutions: vec![Solution {
                label: "m1".into(),
                eigenvalue: Some([1.5, 0.0]),
                cell_fields: ["Ex", "Ey", "Ez"]
                    .into_iter()
                    .map(|n| CellField {
                        name: n.into(),
                        unit: "V/m".into(),
                        nloc: 4,
                        re: vec![1.0; 4],
                        im: vec![],
                        sample_order: Some(1),
                    })
                    .collect(),
                ..Default::default()
            }],
            scalars: vec![("field frame".into(), Scalar::Text(frame.to_text()))],
            ..Default::default()
        };
        let pin = polarization_input(&mesh, &res).unwrap();
        let w_sum: f64 = pin.modes[0].samples.iter().map(|s| s.w).sum();
        assert!(w_sum > (1.0 / 6.0) + 0.01, "expected curved volume > 1/6, got {w_sum}");
    }

    #[test]
    fn mixed_2d_and_3d_meshes_reproduce_analytic_integrals_without_splitting_or_padding_leak() {
        use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
        use femcore::mesh::cells::CellMesh;
        use femcore::mesh::mixed::MixedDiscretisation;

        // 2D Tri + Quad (`Order2Serendipity` -> stride = 8, poison slots 6..8 on Tri)
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]];
        cm2.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm2.push_cell(CellType::Quad, &[1, 3, 4, 5], 1);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let dm2 = MixedLagrangeDofMap::new(&md2, LagrangeSpace::Order2Serendipity);
        let co2 = dm2.dof_coordinates(&md2);
        let stride2 = md2.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        assert_eq!(stride2, 8);
        let mut ex2 = vec![1e99; 2 * stride2];
        let mut ey2 = vec![1e99; 2 * stride2];
        let mut ez2 = vec![1e99; 2 * stride2];
        for c in 0..2 {
            for (a, &d) in dm2.cell_dofs(c).iter().enumerate() {
                let x = co2[d * 2];
                ex2[c * stride2 + a] = 2.0 + x;
                ey2[c * stride2 + a] = 0.0;
                ez2[c * stride2 + a] = -1.0;
            }
        }
        let frame2 = FieldFrame { lateral: 0, normal: 1, propagation: 2, left_handed: false, outside: vec![] };
        let res2 = SolveResult {
            physics: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 2,
            solutions: vec![Solution {
                label: "m1".into(),
                eigenvalue: Some([2.1, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: ex2,
                        im: vec![],
                        sample_order: Some(2),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: ey2,
                        im: vec![],
                        sample_order: Some(2),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride2,
                        re: ez2,
                        im: vec![],
                        sample_order: Some(2),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![("field frame".into(), Scalar::Text(frame2.to_text()))],
            ..Default::default()
        };
        let pin2 = polarization_input(&Mesh::D2(cm2), &res2).unwrap();
        let area: f64 = pin2.modes[0].samples.iter().map(|s| s.w).sum();
        assert!((area - 1.5).abs() < 1e-12, "expected 2D mixed area 1.5, got {area}");
        // int_{Tri} (2+x)^2 + int_{Quad} (2+x)^2:
        // Tri [0..1]: \int_0^1 (1-x)(2+x)^2 dx = 71/12? No: (4 + 4x + x^2)(1-x) = 4 - 3x^2 - x^3 => 4 - 1 - 1/4 = 2.75
        // Quad [1..2]x[0..1]: [(2+x)^3/3]_1^2 = (64 - 27)/3 = 37/3
        let energy_ex: f64 =
            pin2.modes[0].samples.iter().map(|s| s.w * (s.lat[0] * s.lat[0] + s.nor[0] * s.nor[0])).sum();
        let expected_ex = 2.75 + 37.0 / 3.0;
        assert!((energy_ex - expected_ex).abs() < 1e-11, "2D mixed energy {energy_ex} vs {expected_ex}");

        // 3D Hex + Prism + Tet (`Order2Serendipity` -> stride = 20, poison unused slots on Prism/Tet)
        let mut cm3 = CellMesh::<3>::new();
        cm3.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
            [1.3, 0.3, 2.0],
        ];
        cm3.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm3.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 1);
        cm3.push_cell(CellType::Tet, &[5, 9, 6, 10], 1);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        let dm3 = MixedLagrangeDofMap::new(&md3, LagrangeSpace::Order2Serendipity);
        let co3 = dm3.dof_coordinates(&md3);
        let stride3 = md3.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        assert_eq!(stride3, 20);
        let mut ex3 = vec![1e99; 3 * stride3];
        let mut ey3 = vec![1e99; 3 * stride3];
        let mut ez3 = vec![1e99; 3 * stride3];
        for c in 0..3 {
            for (a, &d) in dm3.cell_dofs(c).iter().enumerate() {
                ex3[c * stride3 + a] = 1.0 + 0.5 * co3[d * 3 + 2];
                ey3[c * stride3 + a] = 0.0;
                ez3[c * stride3 + a] = 2.0;
            }
        }
        let frame3 = FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![] };
        let res3 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            dim: 3,
            order: 2,
            solutions: vec![Solution {
                label: "c1".into(),
                eigenvalue: Some([1e12, 0.0]),
                cell_fields: vec![
                    CellField {
                        name: "Ex".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: ex3,
                        im: vec![],
                        sample_order: Some(2),
                    },
                    CellField {
                        name: "Ey".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: ey3,
                        im: vec![],
                        sample_order: Some(2),
                    },
                    CellField {
                        name: "Ez".into(),
                        unit: "V/m".into(),
                        nloc: stride3,
                        re: ez3,
                        im: vec![],
                        sample_order: Some(2),
                    },
                ],
                ..Default::default()
            }],
            scalars: vec![("field frame".into(), Scalar::Text(frame3.to_text()))],
            ..Default::default()
        };
        let pin3 = polarization_input(&Mesh::D3(cm3), &res3).unwrap();
        // Hex vol = 1.0, Prism (base tri 0.5 * height 1) = 0.5, Tet (base tri 0.5 * height 1 / 3) = 1/6 => total = 5/3
        let vol: f64 = pin3.modes[0].samples.iter().map(|s| s.w).sum();
        assert!((vol - 5.0 / 3.0).abs() < 1e-12, "expected 3D mixed vol 5/3, got {vol}");
        // Ez = 2.0 everywhere -> int |Ez|^2 dV = 4 * 5/3 = 20/3
        let ez_energy: f64 = pin3.modes[0].samples.iter().map(|s| s.w * s.nor[0] * s.nor[0]).sum();
        assert!((ez_energy - 20.0 / 3.0).abs() < 1e-11, "3D Ez energy {ez_energy}");
    }

    #[test]
    fn axisymmetric_te_and_tm_fields_are_classified_with_radial_and_axial_orders() {
        use femcore::fem_mixed::LagrangeSpace;
        use femcore::mesh::cells::CellMesh;
        use femcore::mesh::mixed::MixedDiscretisation;

        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, -1.0], [1.0, -1.0], [1.0, 1.0], [0.0, 1.0]];
        cm.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let stride = md.max_lagrange_nloc(LagrangeSpace::Order1);
        let mut ex_tm = vec![0.0; stride];
        let mut ez_tm = vec![0.0; stride];
        for (a, &vi) in md.cell(0).iter().enumerate() {
            let p = md.point(vi as usize);
            ex_tm[a] = p[0];
            ez_tm[a] = p[1];
        }
        let frame = FieldFrame { lateral: 0, normal: 2, propagation: 1, left_handed: false, outside: vec![] };
        let res = SolveResult {
            physics: "ems".into(),
            study: "axisymmetric_modes".into(),
            dim: 2,
            order: 1,
            solutions: vec![
                // Mode 0: pure azimuthal E_theta = E_y -> spherical TE (radial E = 0)
                Solution {
                    label: "te".into(),
                    value: Some(1.0e14),
                    eigenvalue: Some([1.0e14, 0.0]),
                    cell_fields: vec![
                        CellField {
                            name: "Ex".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: vec![0.0; stride],
                            im: vec![],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "Ey".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: vec![1.0; stride],
                            im: vec![],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "Ez".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: vec![0.0; stride],
                            im: vec![],
                            sample_order: Some(1),
                        },
                    ],
                    ..Default::default()
                },
                // Mode 1: purely radial E = (r, 0, z) -> spherical TM (radial_e_fraction ~ 1)
                Solution {
                    label: "tm".into(),
                    value: Some(1.2e14),
                    eigenvalue: Some([1.2e14, 0.0]),
                    cell_fields: vec![
                        CellField {
                            name: "Ex".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: ex_tm,
                            im: vec![],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "Ey".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: vec![0.0; stride],
                            im: vec![],
                            sample_order: Some(1),
                        },
                        CellField {
                            name: "Ez".into(),
                            unit: "V/m".into(),
                            nloc: stride,
                            re: ez_tm,
                            im: vec![],
                            sample_order: Some(1),
                        },
                    ],
                    ..Default::default()
                },
            ],
            scalars: vec![
                ("field frame".into(), Scalar::Text(frame.to_text())),
                ("azimuthal_order".into(), Scalar::Num(1.0)),
            ],
            ..Default::default()
        };
        let cls = classify_axisymmetric_modes(&Mesh::D2(cm), &res).unwrap();
        assert_eq!(cls[0].pol, "TE");
        assert_eq!(cls[0].m, 1);
        assert!(cls[0].n_r >= 1 && cls[0].n_z >= 1 && cls[0].l_est >= 1);
        assert_eq!(cls[1].pol, "TM");
        assert!(cls[1].radial_e_fraction > 0.9);
    }
}
