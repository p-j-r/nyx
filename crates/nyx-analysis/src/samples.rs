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
use femcore::fem::CurvedTet;
use femcore::fem_mixed::{lagrange_nloc, lagrange_shape, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell};
use femcore::mesh::cells::CellType;
use femcore::optical::fine_rule;
use nyx_physics::{CellField, Discretisation, Error, FieldFrame, Mesh, Solution, SolveResult};

/// Returns the [`CurvedTet`] geometry of cell `c` when any edge of cell `c` carries a curved mid-edge node.
pub(crate) fn tet_curved_ct(disc: &Discretisation, c: usize) -> Option<CurvedTet> {
    disc.cell_is_curved(c).then(|| CurvedTet::new(disc.cell_geometry_nodes(c)))
}

/// Returns the 6-node 2D quadratic triangle control points `[v0, v1, v2, m01, m02, m12]` if cell `c` has any curved edge.
pub(crate) fn curved_tri_nodes(disc: &Discretisation, c: usize) -> Option<[[f64; 2]; 6]> {
    if disc.dim != 2 || !disc.has_curved() {
        return None;
    }
    let ids = disc.cell_edge_ids(c);
    let e_mids = [disc.edge_node(ids[0] as usize), disc.edge_node(ids[1] as usize), disc.edge_node(ids[2] as usize)];
    if e_mids.iter().all(Option::is_none) {
        return None;
    }
    let v = disc.cell(c);
    let p2 = |i: usize| -> [f64; 2] {
        let vi = v[i] as usize;
        [disc.points[vi * 2], disc.points[vi * 2 + 1]]
    };
    let (v0, v1, v2) = (p2(0), p2(1), p2(2));
    let mid = |opt: Option<[f64; 3]>, a: [f64; 2], b: [f64; 2]| -> [f64; 2] {
        opt.map_or([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])], |m| [m[0], m[1]])
    };
    Some([v0, v1, v2, mid(e_mids[0], v0, v1), mid(e_mids[1], v0, v2), mid(e_mids[2], v1, v2)])
}

/// Evaluates `0.5 * |det J_2d(lam)|` for a 6-node quadratic triangle (so reference quadrature weights sum to curved area).
pub(crate) fn curved_tri_area_at(p: &[[f64; 2]; 6], lam: &[f64; 3]) -> f64 {
    let mut d = [[0.0; 2]; 3];
    for a in 0..3 {
        let s = 4.0 * lam[a] - 1.0;
        d[a][0] += s * p[a][0];
        d[a][1] += s * p[a][1];
    }
    for (e, &(i, j)) in [(0usize, 1usize), (0, 2), (1, 2)].iter().enumerate() {
        for k in 0..2 {
            d[i][k] += 4.0 * lam[j] * p[3 + e][k];
            d[j][k] += 4.0 * lam[i] * p[3 + e][k];
        }
    }
    let j11 = d[1][0] - d[0][0];
    let j21 = d[1][1] - d[0][1];
    let j12 = d[2][0] - d[0][0];
    let j22 = d[2][1] - d[0][1];
    0.5 * (j11 * j22 - j12 * j21).abs()
}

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
}
