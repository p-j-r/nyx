// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D linear solid mechanics eigenfrequency kernel backed by
//! `femcore::hp` hierarchical `H¹` basis functions, keeping order `<= 2` solver paths untouched.

use crate::problem::{BcKind, CompiledTraction, Plane, Problem, Study, ThermalSource};
use femcore::fem_mixed::{
    cell_corner_ref_coords, facet_lagrange_shape, facet_vertices_to_cell_ref, lagrange_ref_nodes, lagrange_shape_into,
    IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::hp::assemble::{assemble_h1_elastic_3d, assemble_h1_scalar_mass, free_dofs};
use femcore::hp::condense::{
    collect_cell_interior_blocks_from_free, collect_cell_interior_blocks_from_reduction, CondensedShiftedSolver,
};
use femcore::hp::dofmap::{hp_periodic_relations, hp_periodic_vkey, HpDofMap};
use femcore::hp::h1::eval_h1_into;
use femcore::hp::pmg::{ElasticPMultigrid, ShiftedElasticOp};
use femcore::hp::quad::hp_quad_rule;
use femcore::hp::{h1_entity_counts, CellOrders, CellOrientation, HpOrderSpec, HpSpace};
use femcore::linalg::arnoldi_real::EigPairs;
use femcore::linalg::csr::{c, RCsr as Csr, C};
use femcore::linalg::direct::{Definiteness, ShiftedSolver};
use femcore::linalg::driver::{
    backward_residual_many, catching_cancel, eigs_near, eigs_near_mixed, eigs_near_with_solver, eigs_sym,
    eigs_sym_indefinite_mixed, eigs_sym_with_solver, CEigPairs, DirectSolver, EigOpts, EigenOptions,
};
use femcore::linalg::linop::{LinearOperator, Preconditioner};
use femcore::linalg::lobpcg::{lobpcg, LobpcgError, LobpcgOptions, LobpcgReason};
use femcore::linalg::problem::Symmetry;
use femcore::material::{M3, M6};
use femcore::mesh::cells::{canonical_quad_face, CellType};
use femcore::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, sorted_tri_face, FacetType, MixedDiscretisation,
};
use femcore::periodic::Reduction;
use femcore::props::{LinearSolver, TensorKind};
use nyx_physics::{
    CellField, Field, HpFieldSpace, HpModalData, HpModalSolution, Mesh, ModeScalarMeta, Scalar, Solution,
    SolveExtensions, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::f64::consts::PI;
use std::time::Instant;

/// Maximum polynomial order supported by the high-order 3D `sms` eigenfrequency kernel.
pub const MAX_SMS_HP_ORDER: u8 = 8;

/// Returns `true` when `order` is handled by the hierarchical `femcore::hp` 3D solid kernel.
#[inline]
pub fn is_supported_hp_order(order: u8) -> bool {
    (3..=MAX_SMS_HP_ORDER).contains(&order)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) struct OrientKey {
    ct: CellType,
    edge_signs: [i8; 12],
    tri_perms: [u8; 4],
    quad_dihedrals: [u8; 6],
}

impl OrientKey {
    pub(crate) fn new(ct: CellType, orient: &CellOrientation) -> Self {
        let ne = cell_local_edges(ct).len();
        let ntf = cell_local_tri_faces(ct).len();
        let nqf = cell_local_quad_faces(ct).len();
        let mut edge_signs = [1i8; 12];
        let mut tri_perms = [0u8; 4];
        let mut quad_dihedrals = [0u8; 6];
        edge_signs[..ne].copy_from_slice(&orient.edge_signs[..ne]);
        tri_perms[..ntf].copy_from_slice(&orient.tri_perms[..ntf]);
        quad_dihedrals[..nqf].copy_from_slice(&orient.quad_dihedrals[..nqf]);
        Self { ct, edge_signs, tri_perms, quad_dihedrals }
    }

    pub(crate) fn orientation(&self) -> CellOrientation {
        CellOrientation { edge_signs: self.edge_signs, tri_perms: self.tri_perms, quad_dihedrals: self.quad_dihedrals }
    }
}

pub(crate) struct P2EvalTable {
    pub(crate) n_p2: usize,
    pub(crate) nloc_hp: usize,
    /// Row-major `[p2_node * nloc_hp + hp_local_dof]`.
    pub(crate) vals: Vec<f64>,
    /// Row-major `[p2_node * nloc_hp + hp_local_dof]`, populated only when requested for statics.
    pub(crate) grads: Vec<[f64; 3]>,
}

pub(crate) struct P2PlotSampler {
    pub(crate) cell_slots: Vec<usize>,
    pub(crate) tables: Vec<P2EvalTable>,
    pub(crate) p2_dm: MixedLagrangeDofMap,
    pub(crate) stride: usize,
    pub(crate) active_cell: Vec<bool>,
}

impl P2PlotSampler {
    pub(crate) fn new(mixed: &MixedDiscretisation, hp_dm: &HpDofMap, order: u8, inactive: &[i32]) -> Self {
        Self::new_inner(mixed, hp_dm, order, inactive, false)
    }

    pub(crate) fn new_with_grads(mixed: &MixedDiscretisation, hp_dm: &HpDofMap, order: u8, inactive: &[i32]) -> Self {
        Self::new_inner(mixed, hp_dm, order, inactive, true)
    }

    fn new_inner(mixed: &MixedDiscretisation, hp_dm: &HpDofMap, order: u8, inactive: &[i32], with_grads: bool) -> Self {
        let p2_dm = MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Serendipity);
        let stride = mixed.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        let ord = CellOrders::uniform(order);
        let nc = mixed.n_cells();
        let mut map: HashMap<OrientKey, usize> = HashMap::new();
        let mut tables = Vec::new();
        let mut cell_slots = Vec::with_capacity(nc);
        let mut active_cell = Vec::with_capacity(nc);
        let mut ref_nodes_cache: HashMap<CellType, Vec<[f64; 3]>> = HashMap::new();

        for c in 0..nc {
            let ct = mixed.cell_type(c);
            let key = OrientKey::new(ct, hp_dm.cell_orientation(c));
            let slot = *map.entry(key).or_insert_with(|| {
                let ref_nodes = ref_nodes_cache
                    .entry(ct)
                    .or_insert_with(|| lagrange_ref_nodes(ct, LagrangeSpace::Order2Serendipity));
                let n_p2 = ref_nodes.len();
                let nloc_hp = h1_entity_counts(ct, &ord).total;
                let orient = key.orientation();
                let mut vals = vec![0.0; n_p2 * nloc_hp];
                let mut grads = if with_grads { vec![[0.0; 3]; n_p2 * nloc_hp] } else { Vec::new() };
                let mut grad_scratch = if with_grads { Vec::new() } else { vec![[0.0; 3]; nloc_hp] };
                for (q, &xi) in ref_nodes.iter().enumerate() {
                    let s = q * nloc_hp;
                    if with_grads {
                        eval_h1_into(ct, &ord, &orient, xi, &mut vals[s..s + nloc_hp], &mut grads[s..s + nloc_hp]);
                    } else {
                        eval_h1_into(ct, &ord, &orient, xi, &mut vals[s..s + nloc_hp], &mut grad_scratch);
                    }
                }
                let id = tables.len();
                tables.push(P2EvalTable { n_p2, nloc_hp, vals, grads });
                id
            });
            cell_slots.push(slot);
            active_cell.push(!inactive.contains(&mixed.cell_labels[c]));
        }

        Self { cell_slots, tables, p2_dm, stride, active_cell }
    }

    pub(crate) fn avg_to_p2_nodal(&self, cell_arr: &[f64]) -> Vec<f64> {
        let p2_n1 = self.p2_dm.n_dofs;
        let nc = self.cell_slots.len();
        let mut sum_act = vec![0.0; p2_n1];
        let mut cnt_act = vec![0usize; p2_n1];
        let mut sum_all = vec![0.0; p2_n1];
        let mut cnt_all = vec![0usize; p2_n1];
        for c in 0..nc {
            let base = c * self.stride;
            let cdofs = self.p2_dm.cell_dofs(c);
            let is_act = self.active_cell[c];
            for (a, &gd) in cdofs.iter().enumerate() {
                let v = cell_arr[base + a];
                sum_all[gd] += v;
                cnt_all[gd] += 1;
                if is_act {
                    sum_act[gd] += v;
                    cnt_act[gd] += 1;
                }
            }
        }
        (0..p2_n1)
            .map(|gd| {
                if cnt_act[gd] > 0 {
                    sum_act[gd] / cnt_act[gd] as f64
                } else if cnt_all[gd] > 0 {
                    sum_all[gd] / cnt_all[gd] as f64
                } else {
                    0.0
                }
            })
            .collect()
    }

    fn sample_real(&self, hp_dm: &HpDofMap, u_hp: &mut [f64], with_cell_fields: bool) -> (Vec<Field>, Vec<CellField>) {
        let nc = self.cell_slots.len();
        let stride = self.stride;
        let mut raw_re = [vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride]];
        let mut mx_active = 0.0_f64;
        let mut mx_all = 0.0_f64;
        let any_active = self.active_cell.iter().any(|&a| a);

        for c in 0..nc {
            let tbl = &self.tables[self.cell_slots[c]];
            let s_dofs = hp_dm.cell_dofs(c);
            debug_assert_eq!(s_dofs.len(), tbl.nloc_hp);
            let base = c * stride;
            let is_act = self.active_cell[c];
            for a in 0..tbl.n_p2 {
                let row = &tbl.vals[a * tbl.nloc_hp..(a + 1) * tbl.nloc_hp];
                let mut acc = [0.0_f64; 3];
                for (b, &d_s) in s_dofs.iter().enumerate() {
                    let phi = row[b];
                    let off = 3 * d_s;
                    acc[0] += phi * u_hp[off];
                    acc[1] += phi * u_hp[off + 1];
                    acc[2] += phi * u_hp[off + 2];
                }
                for comp in 0..3 {
                    raw_re[comp][base + a] = acc[comp];
                    let av = acc[comp].abs();
                    mx_all = mx_all.max(av);
                    if is_act {
                        mx_active = mx_active.max(av);
                    }
                }
            }
        }

        let mx = if any_active { mx_active } else { mx_all };
        let scale = if mx > 0.0 { 1.0 / mx } else { 1.0 };
        if scale != 1.0 {
            for v in u_hp.iter_mut() {
                *v *= scale;
            }
            for comp in 0..3 {
                for c in 0..nc {
                    let n_p2 = self.tables[self.cell_slots[c]].n_p2;
                    let base = c * stride;
                    for a in 0..n_p2 {
                        raw_re[comp][base + a] *= scale;
                    }
                }
            }
        }

        let comps =
            [self.avg_to_p2_nodal(&raw_re[0]), self.avg_to_p2_nodal(&raw_re[1]), self.avg_to_p2_nodal(&raw_re[2])];
        let fields = vec![Field::vector("u", "a.u.", &["x", "y", "z"], &comps).with_sample_order(2)];
        let cell_fields = if with_cell_fields {
            let [rx, ry, rz] = raw_re;
            vec![
                CellField {
                    name: "ux".into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: rx,
                    im: Vec::new(),
                    sample_order: Some(2),
                },
                CellField {
                    name: "uy".into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: ry,
                    im: Vec::new(),
                    sample_order: Some(2),
                },
                CellField {
                    name: "uz".into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: rz,
                    im: Vec::new(),
                    sample_order: Some(2),
                },
            ]
        } else {
            Vec::new()
        };
        (fields, cell_fields)
    }

    fn sample_complex(&self, hp_dm: &HpDofMap, u_hp: &mut [C], with_cell_fields: bool) -> (Vec<Field>, Vec<CellField>) {
        let nc = self.cell_slots.len();
        let stride = self.stride;
        let mut raw_re = [vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride]];
        let mut raw_im = [vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride]];
        let mut big_active = c(0.0, 0.0);
        let mut big_all = c(0.0, 0.0);
        let any_active = self.active_cell.iter().any(|&a| a);

        for c_idx in 0..nc {
            let tbl = &self.tables[self.cell_slots[c_idx]];
            let s_dofs = hp_dm.cell_dofs(c_idx);
            debug_assert_eq!(s_dofs.len(), tbl.nloc_hp);
            let base = c_idx * stride;
            let is_act = self.active_cell[c_idx];
            for a in 0..tbl.n_p2 {
                let row = &tbl.vals[a * tbl.nloc_hp..(a + 1) * tbl.nloc_hp];
                let mut acc = [c(0.0, 0.0); 3];
                for (b, &d_s) in s_dofs.iter().enumerate() {
                    let phi = row[b];
                    let off = 3 * d_s;
                    acc[0] += u_hp[off] * phi;
                    acc[1] += u_hp[off + 1] * phi;
                    acc[2] += u_hp[off + 2] * phi;
                }
                for comp in 0..3 {
                    let z = acc[comp];
                    raw_re[comp][base + a] = z.re;
                    raw_im[comp][base + a] = z.im;
                    if z.norm() > big_all.norm() {
                        big_all = z;
                    }
                    if is_act && z.norm() > big_active.norm() {
                        big_active = z;
                    }
                }
            }
        }

        let big = if any_active { big_active } else { big_all };
        let big_norm = big.norm();
        let rot = if big_norm > 0.0 { big.conj() / big_norm } else { c(1.0, 0.0) };
        let scale = 1.0 / big_norm.max(1e-300);
        let factor = rot * scale;

        for z in u_hp.iter_mut() {
            *z *= factor;
        }
        for comp in 0..3 {
            for c_idx in 0..nc {
                let n_p2 = self.tables[self.cell_slots[c_idx]].n_p2;
                let base = c_idx * stride;
                for a in 0..n_p2 {
                    let z = c(raw_re[comp][base + a], raw_im[comp][base + a]) * factor;
                    raw_re[comp][base + a] = z.re;
                    raw_im[comp][base + a] = z.im;
                }
            }
        }

        let re_x = self.avg_to_p2_nodal(&raw_re[0]);
        let re_y = self.avg_to_p2_nodal(&raw_re[1]);
        let re_z = self.avg_to_p2_nodal(&raw_re[2]);
        let im_x = self.avg_to_p2_nodal(&raw_im[0]);
        let im_y = self.avg_to_p2_nodal(&raw_im[1]);
        let im_z = self.avg_to_p2_nodal(&raw_im[2]);
        let mag: Vec<f64> = (0..self.p2_dm.n_dofs)
            .map(|a| {
                (re_x[a] * re_x[a]
                    + im_x[a] * im_x[a]
                    + re_y[a] * re_y[a]
                    + im_y[a] * im_y[a]
                    + re_z[a] * re_z[a]
                    + im_z[a] * im_z[a])
                    .sqrt()
            })
            .collect();

        let fields = vec![
            Field::scalar("|u|", "a.u.", mag).with_sample_order(2),
            Field::scalar("Re ux", "a.u.", re_x).with_sample_order(2),
            Field::scalar("Re uy", "a.u.", re_y).with_sample_order(2),
            Field::scalar("Re uz", "a.u.", re_z).with_sample_order(2),
        ];
        let cell_fields = if with_cell_fields {
            let [rx, ry, rz] = raw_re;
            let [ix, iy, iz] = raw_im;
            vec![
                CellField {
                    name: "ux".into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: rx,
                    im: ix,
                    sample_order: Some(2),
                },
                CellField {
                    name: "uy".into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: ry,
                    im: iy,
                    sample_order: Some(2),
                },
                CellField {
                    name: "uz".into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: rz,
                    im: iz,
                    sample_order: Some(2),
                },
            ]
        } else {
            Vec::new()
        };
        (fields, cell_fields)
    }

    fn sample_static_with_stress(
        &self,
        mixed: &MixedDiscretisation,
        hp_dm: &HpDofMap,
        u_hp: &[f64],
        c_voigt: &[M6],
        thermal: Option<&HpThermal>,
        with_cell_fields: bool,
    ) -> (Vec<Field>, Vec<CellField>) {
        let nc = self.cell_slots.len();
        let stride = self.stride;
        let mut raw_u = [vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride], vec![f64::NAN; nc * stride]];
        let mut vm_raw = vec![f64::NAN; nc * stride];
        let mut sig_raw: [Vec<f64>; 6] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
        let mut eps_raw: [Vec<f64>; 6] = std::array::from_fn(|_| vec![f64::NAN; nc * stride]);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();

        for c_idx in 0..nc {
            let tbl = &self.tables[self.cell_slots[c_idx]];
            debug_assert_eq!(tbl.grads.len(), tbl.n_p2 * tbl.nloc_hp);
            let s_dofs = hp_dm.cell_dofs(c_idx);
            debug_assert_eq!(s_dofs.len(), tbl.nloc_hp);
            let base = c_idx * stride;
            let is_act = self.active_cell[c_idx];

            if !is_act {
                for a in 0..tbl.n_p2 {
                    for comp in 0..3 {
                        raw_u[comp][base + a] = 0.0;
                    }
                    vm_raw[base + a] = 0.0;
                    for k in 0..6 {
                        sig_raw[k][base + a] = 0.0;
                        eps_raw[k][base + a] = 0.0;
                    }
                }
                continue;
            }

            let ct = mixed.cell_type(c_idx);
            let ref_nodes = lagrange_ref_nodes(ct, LagrangeSpace::Order2Serendipity);
            let iso = IsoparametricCell::from_mesh(mixed, c_idx);
            let cv = &c_voigt[c_idx];

            for (a, xi) in ref_nodes.iter().enumerate() {
                let row = a * tbl.nloc_hp;
                let v_row = &tbl.vals[row..row + tbl.nloc_hp];
                let g_row = &tbl.grads[row..row + tbl.nloc_hp];
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);

                let mut u_acc = [0.0_f64; 3];
                let mut g_phys = [[0.0_f64; 3]; 3];
                for (b, &d_s) in s_dofs.iter().enumerate() {
                    let phi = v_row[b];
                    let gp = jg.map_grad(g_row[b]);
                    let off = 3 * d_s;
                    let ux = u_hp[off];
                    let uy = u_hp[off + 1];
                    let uz = u_hp[off + 2];
                    u_acc[0] += phi * ux;
                    u_acc[1] += phi * uy;
                    u_acc[2] += phi * uz;
                    for k in 0..3 {
                        g_phys[0][k] += ux * gp[k];
                        g_phys[1][k] += uy * gp[k];
                        g_phys[2][k] += uz * gp[k];
                    }
                }
                for comp in 0..3 {
                    raw_u[comp][base + a] = u_acc[comp];
                }

                let mut e = [
                    g_phys[0][0],
                    g_phys[1][1],
                    g_phys[2][2],
                    g_phys[0][1] + g_phys[1][0],
                    g_phys[1][2] + g_phys[2][1],
                    g_phys[0][2] + g_phys[2][0],
                ];
                if let Some(th) = thermal {
                    let tq = match &th.field {
                        HpTempField::Uniform(tv) => *tv,
                        HpTempField::PerCell(tc) => tc[c_idx],
                        HpTempField::NodalHp(tn) => s_dofs.iter().enumerate().map(|(b, &d_s)| v_row[b] * tn[d_s]).sum(),
                        HpTempField::NodalP2 { values, p2_dm } => values[p2_dm.cell_dofs(c_idx)[a]],
                    };
                    let eth = crate::solid::thermal_strain(&th.alpha[c_idx], tq - th.t_ref);
                    for k in 0..6 {
                        e[k] -= eth[k];
                    }
                }

                let mut sig = [0.0_f64; 6];
                for i in 0..6 {
                    let mut acc = 0.0_f64;
                    for j in 0..6 {
                        acc += cv[i][j] * e[j];
                    }
                    sig[i] = acc;
                    sig_raw[i][base + a] = acc;
                    eps_raw[i][base + a] = e[i];
                }
                vm_raw[base + a] = crate::solid::von_mises(&sig);
            }
        }

        let u_comps =
            [self.avg_to_p2_nodal(&raw_u[0]), self.avg_to_p2_nodal(&raw_u[1]), self.avg_to_p2_nodal(&raw_u[2])];
        let vm_nodal = self.avg_to_p2_nodal(&vm_raw);
        let mut fields = vec![
            Field::vector("u", "m", &["x", "y", "z"], &u_comps).with_sample_order(2),
            Field::scalar("von Mises", "Pa", vm_nodal).with_sample_order(2),
        ];
        let mut cell_fields = Vec::new();
        if with_cell_fields {
            cell_fields.push(CellField {
                name: "von Mises".into(),
                unit: "Pa".into(),
                nloc: stride,
                re: vm_raw,
                im: Vec::new(),
                sample_order: Some(2),
            });
            for (comp, ax) in ["x", "y", "z"].iter().enumerate() {
                cell_fields.push(CellField {
                    name: format!("u{ax}"),
                    unit: "m".into(),
                    nloc: stride,
                    re: std::mem::take(&mut raw_u[comp]),
                    im: Vec::new(),
                    sample_order: Some(2),
                });
            }
        }

        for (idx, sig_comp) in sig_raw.into_iter().enumerate() {
            let sname = femcore::section::stress_name(3, idx);
            let nodal = self.avg_to_p2_nodal(&sig_comp);
            fields.push(Field::scalar(sname, "Pa", nodal).with_sample_order(2));
            if with_cell_fields {
                cell_fields.push(CellField {
                    name: sname.into(),
                    unit: "Pa".into(),
                    nloc: stride,
                    re: sig_comp,
                    im: Vec::new(),
                    sample_order: Some(2),
                });
            }
        }
        let strain_nodal: Vec<Vec<f64>> = eps_raw.iter().map(|comp| self.avg_to_p2_nodal(comp)).collect();
        fields
            .push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal).with_sample_order(2));

        (fields, cell_fields)
    }
}

pub(crate) fn push_interleaved_shares_real(
    m1_l2: &Csr,
    n1: usize,
    u_hp: &[f64],
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
) {
    let mut comp_vec = vec![0.0; n1];
    let mut mv = vec![0.0; n1];
    let mut raw = [0.0; 3];
    for comp in 0..3 {
        for d in 0..n1 {
            comp_vec[d] = u_hp[3 * d + comp];
        }
        m1_l2.spmv(&comp_vec, &mut mv);
        raw[comp] = comp_vec.iter().zip(&mv).map(|(a, b)| a * b).sum::<f64>().max(0.0);
    }
    crate::solid::emit_directional_shares(scalars, mode_scalars, mode_index, raw);
}

fn push_interleaved_shares_complex(
    m1_l2: &Csr,
    n1: usize,
    u_hp: &[C],
    scalars: &mut Vec<(String, Scalar)>,
    mode_scalars: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
) {
    let mut re_vec = vec![0.0; n1];
    let mut im_vec = vec![0.0; n1];
    let mut mv_re = vec![0.0; n1];
    let mut mv_im = vec![0.0; n1];
    let mut raw = [0.0; 3];
    for comp in 0..3 {
        for d in 0..n1 {
            let z = u_hp[3 * d + comp];
            re_vec[d] = z.re;
            im_vec[d] = z.im;
        }
        m1_l2.spmv(&re_vec, &mut mv_re);
        m1_l2.spmv(&im_vec, &mut mv_im);
        let q_re: f64 = re_vec.iter().zip(&mv_re).map(|(a, b)| a * b).sum();
        let q_im: f64 = im_vec.iter().zip(&mv_im).map(|(a, b)| a * b).sum();
        raw[comp] = (q_re + q_im).max(0.0);
    }
    crate::solid::emit_directional_shares(scalars, mode_scalars, mode_index, raw);
}

fn collect_fixed_dofs_interleaved(mixed: &MixedDiscretisation, dof_map: &HpDofMap, spec: &Problem) -> Vec<usize> {
    let n1 = dof_map.n_dofs;
    let mut fixed_set = BTreeSet::new();

    let mut touched = vec![false; n1];
    for c in 0..mixed.n_cells() {
        if !spec.inactive.contains(&mixed.cell_labels[c]) {
            for &d_s in dof_map.cell_dofs(c) {
                touched[d_s] = true;
            }
        }
    }
    for (d_s, &is_touched) in touched.iter().enumerate() {
        if !is_touched {
            fixed_set.insert(3 * d_s);
            fixed_set.insert(3 * d_s + 1);
            fixed_set.insert(3 * d_s + 2);
        }
    }

    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed: fx, .. } = &bc.kind {
            for &d_s in &dof_map.boundary_dofs(mixed, &bc.labels) {
                for comp in 0..3 {
                    if fx[comp] {
                        fixed_set.insert(3 * d_s + comp);
                    }
                }
            }
        }
    }

    fixed_set.into_iter().collect()
}

/// Collects fixed interleaved DOFs and prescribed values for hierarchical `H¹` Dirichlet BCs.
///
/// For any constant prescribed component value `v` on a boundary, vertex hat functions form a
/// partition of unity on every facet while all integrated Legendre/Jacobi edge and face bubbles
/// vanish at vertices, so setting vertex DOFs (`d_s < dof_map.n_vertices`) to `v` and bubble DOFs
/// (`d_s >= dof_map.n_vertices`) to `0.0` reproduces `u_comp = v` identically across the boundary.
fn collect_fixed_dofs_and_values_interleaved(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    spec: &Problem,
) -> (Vec<usize>, Vec<f64>, bool) {
    let n1 = dof_map.n_dofs;
    let nv = dof_map.n_vertices;
    let mut seen = BTreeMap::<usize, f64>::new();

    let mut touched = vec![false; n1];
    for c in 0..mixed.n_cells() {
        if !spec.inactive.contains(&mixed.cell_labels[c]) {
            for &d_s in dof_map.cell_dofs(c) {
                touched[d_s] = true;
            }
        }
    }
    for (d_s, &is_touched) in touched.iter().enumerate() {
        if !is_touched {
            seen.insert(3 * d_s, 0.0);
            seen.insert(3 * d_s + 1, 0.0);
            seen.insert(3 * d_s + 2, 0.0);
        }
    }

    let mut has_bc_fixed = false;
    for bc in &spec.bcs {
        if let BcKind::Fixed { fixed: fx, values } = &bc.kind {
            for &d_s in &dof_map.boundary_dofs(mixed, &bc.labels) {
                for comp in 0..3 {
                    if fx[comp] {
                        has_bc_fixed = true;
                        let val = if d_s < nv { values[comp] } else { 0.0 };
                        seen.entry(3 * d_s + comp).or_insert(val);
                    }
                }
            }
        }
    }

    let fixed: Vec<usize> = seen.keys().copied().collect();
    let fixed_vals: Vec<f64> = seen.values().copied().collect();
    (fixed, fixed_vals, has_bc_fixed)
}

pub(crate) enum HpTempField {
    Uniform(f64),
    PerCell(Vec<f64>),
    NodalHp(Vec<f64>),
    NodalP2 { values: Vec<f64>, p2_dm: MixedLagrangeDofMap },
}

pub(crate) struct HpThermal {
    pub(crate) alpha: Vec<M3>,
    pub(crate) field: HpTempField,
    pub(crate) t_ref: f64,
}

fn resolve_hp_thermal(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    spec: &Problem,
) -> Result<Option<HpThermal>, String> {
    resolve_hp_thermal_with_inactive(mixed, dof_map, spec, &spec.inactive)
}

pub(crate) fn resolve_hp_thermal_with_inactive(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    spec: &Problem,
    inactive: &[i32],
) -> Result<Option<HpThermal>, String> {
    let Some(th) = &spec.thermal else {
        return Ok(None);
    };
    let alpha: Vec<M3> =
        spec.materials.cell_tensor_skipping_labels(&mixed.cell_labels, TensorKind::Expansion, Some(0.0), inactive)?;
    let nc = mixed.n_cells();
    let nv = mixed.n_points();
    let field = match &th.source {
        ThermalSource::Uniform(tv) => {
            if let Some(tc) = spec.temperature_cells.as_ref().filter(|v| v.len() == nc) {
                if tc.iter().any(|&v| v != *tv) {
                    HpTempField::PerCell(tc.clone())
                } else {
                    HpTempField::Uniform(*tv)
                }
            } else {
                HpTempField::Uniform(*tv)
            }
        }
        ThermalSource::Imported(vals) => {
            if vals.iter().any(|v| !v.is_finite()) {
                return Err("imported temperature field contains NaN or infinity".into());
            }
            if vals.len() == dof_map.n_dofs {
                HpTempField::NodalHp(vals.clone())
            } else if vals.len() == nv {
                let mut lifted = vec![0.0; dof_map.n_dofs];
                lifted[..nv].copy_from_slice(vals);
                HpTempField::NodalHp(lifted)
            } else if vals.len() == nc {
                HpTempField::PerCell(vals.clone())
            } else {
                let p2_dm = MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Serendipity);
                if vals.len() == p2_dm.n_dofs {
                    HpTempField::NodalP2 { values: vals.clone(), p2_dm }
                } else if let Some(tc) = spec.temperature_cells.as_ref().filter(|v| v.len() == nc) {
                    HpTempField::PerCell(tc.clone())
                } else {
                    return Err(
                        "no heat-transfer result on this mesh and element order; solve Heat transfer first".into()
                    );
                }
            }
        }
    };
    Ok(Some(HpThermal { alpha, field, t_ref: th.t_ref }))
}

pub(crate) fn build_facet_parent_cell_map(
    mixed: &MixedDiscretisation,
    inactive: &[i32],
) -> (HashMap<[u32; 3], usize>, HashMap<[u32; 4], usize>) {
    let mut tri_map = HashMap::new();
    let mut quad_map = HashMap::new();
    for c in 0..mixed.n_cells() {
        if inactive.contains(&mixed.cell_labels[c]) {
            continue;
        }
        let ct = mixed.cell_type(c);
        let vs = mixed.cell(c);
        for lf in cell_local_tri_faces(ct) {
            tri_map.entry(sorted_tri_face([vs[lf[0]], vs[lf[1]], vs[lf[2]]])).or_insert(c);
        }
        for lq in cell_local_quad_faces(ct) {
            quad_map.entry(canonical_quad_face([vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]])).or_insert(c);
        }
    }
    (tri_map, quad_map)
}

pub(crate) fn facet_ref_point_and_tangents(
    mixed: &MixedDiscretisation,
    parent_c: usize,
    ft: FacetType,
    fv: &[u32],
    uv: [f64; 2],
) -> Option<([f64; 3], [f64; 3], [f64; 3])> {
    let cell_vs = mixed.cell(parent_c);
    let corners = cell_corner_ref_coords(mixed.cell_type(parent_c));
    let mut fc_ref = [[0.0; 3]; 4];
    for (k, &v) in fv.iter().enumerate() {
        let pos = cell_vs.iter().position(|&cv| cv == v)?;
        fc_ref[k] = corners[pos];
    }
    let xi = facet_vertices_to_cell_ref(mixed, parent_c, fv, uv)?;
    let (dxi_du, dxi_dv) = match ft {
        FacetType::Edge2 => return None,
        FacetType::Tri3 => (
            [fc_ref[1][0] - fc_ref[0][0], fc_ref[1][1] - fc_ref[0][1], fc_ref[1][2] - fc_ref[0][2]],
            [fc_ref[2][0] - fc_ref[0][0], fc_ref[2][1] - fc_ref[0][1], fc_ref[2][2] - fc_ref[0][2]],
        ),
        FacetType::Quad4 => {
            let (_, dshape) = facet_lagrange_shape(FacetType::Quad4, LagrangeSpace::Order1, &uv);
            let mut du = [0.0; 3];
            let mut dv = [0.0; 3];
            for k in 0..4 {
                for a in 0..3 {
                    du[a] += dshape[k][0] * fc_ref[k][a];
                    dv[a] += dshape[k][1] * fc_ref[k][a];
                }
            }
            (du, dv)
        }
    };
    Some((xi, dxi_du, dxi_dv))
}

#[inline]
fn eval_traction_3d(comps: &[CompiledTraction; 3], x3: &[f64; 3]) -> Result<[f64; 3], String> {
    let r = x3[0].hypot(x3[1]);
    let mut out = [0.0; 3];
    for comp in 0..3 {
        if !comps[comp].is_zero() {
            out[comp] = comps[comp].eval(x3[0], x3[1], x3[2], r)?;
        }
    }
    Ok(out)
}

fn add_load_bcs_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    spec: &Problem,
    f: &mut [f64],
) -> Result<(), String> {
    add_load_bcs_hp_with_inactive(mixed, dof_map, order, spec, &spec.inactive, f)
}

pub(crate) fn add_load_bcs_hp_with_inactive(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    spec: &Problem,
    inactive: &[i32],
    f: &mut [f64],
) -> Result<(), String> {
    if !spec.bcs.iter().any(|b| b.kind.is_load()) {
        return Ok(());
    }
    let (tri_map, quad_map) = build_facet_parent_cell_map(mixed, inactive);
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut vals = Vec::new();
    let mut grads = Vec::new();

    for bc in &spec.bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        let has_expr = comps.iter().any(CompiledTraction::is_expr);
        let const_tr = if has_expr { [0.0; 3] } else { eval_traction_3d(&comps, &[0.0; 3])? };
        if !has_expr && const_tr == [0.0; 3] {
            continue;
        }

        for fc in 0..mixed.n_facets() {
            if !bc.labels.contains(&mixed.facet_labels[fc]) {
                continue;
            }
            let ft = mixed.facet_type(fc);
            let fv = mixed.facet(fc);
            let parent_c = match ft {
                FacetType::Edge2 => continue,
                FacetType::Tri3 => tri_map.get(&sorted_tri_face([fv[0], fv[1], fv[2]])).copied(),
                FacetType::Quad4 => quad_map.get(&canonical_quad_face([fv[0], fv[1], fv[2], fv[3]])).copied(),
            };
            let Some(parent_c) = parent_c else { continue };
            let ct_parent = mixed.cell_type(parent_c);
            let iso = IsoparametricCell::from_mesh(mixed, parent_c);
            let ord = dof_map.cell_orders(mixed, parent_c);
            let orient = dof_map.cell_orientation(parent_c);
            let s_dofs = dof_map.cell_dofs(parent_c);
            let nloc = s_dofs.len();
            vals.resize(nloc, 0.0);
            grads.resize(nloc, [0.0; 3]);

            let g_extra = iso.geom_order().min(4);
            let deg = if iso.curved {
                (2 * order as usize + if has_expr { 10 } else { 8 } + g_extra).max(16)
            } else {
                (2 * order as usize + if has_expr { 4 } else { 2 } + g_extra).max(6)
            };
            let rule_ct = match ft {
                FacetType::Tri3 => CellType::Tri,
                FacetType::Quad4 => CellType::Quad,
                FacetType::Edge2 => unreachable!(),
            };
            let rule = hp_quad_rule(rule_ct, deg);

            for (uv_pt, &wq) in rule.pts.iter().zip(&rule.w) {
                let uv = [uv_pt[0], uv_pt[1]];
                let (xi, dxi_du, dxi_dv) = facet_ref_point_and_tangents(mixed, parent_c, ft, fv, uv)
                    .ok_or_else(|| format!("facet {fc} corners do not match parent cell {parent_c}"))?;
                let jg = iso.eval_into(&xi, &mut sn, &mut sdn);
                let mut t0 = [0.0; 3];
                let mut t1 = [0.0; 3];
                for r in 0..3 {
                    t0[r] = jg.j[r][0] * dxi_du[0] + jg.j[r][1] * dxi_du[1] + jg.j[r][2] * dxi_du[2];
                    t1[r] = jg.j[r][0] * dxi_dv[0] + jg.j[r][1] * dxi_dv[1] + jg.j[r][2] * dxi_dv[2];
                }
                let cx = [t0[1] * t1[2] - t0[2] * t1[1], t0[2] * t1[0] - t0[0] * t1[2], t0[0] * t1[1] - t0[1] * t1[0]];
                let ds = (cx[0] * cx[0] + cx[1] * cx[1] + cx[2] * cx[2]).sqrt();
                if ds <= 0.0 {
                    continue;
                }
                let tr = if has_expr { eval_traction_3d(&comps, &jg.x)? } else { const_tr };
                eval_h1_into(ct_parent, &ord, orient, xi, &mut vals, &mut grads);
                let w_ds = wq * ds;
                for (b, &d_s) in s_dofs.iter().enumerate() {
                    let phi = vals[b];
                    if phi == 0.0 {
                        continue;
                    }
                    let wa = w_ds * phi;
                    let off = 3 * d_s;
                    f[off] += wa * tr[0];
                    f[off + 1] += wa * tr[1];
                    f[off + 2] += wa * tr[2];
                }
            }
        }
    }
    Ok(())
}

struct ThermalQuadEval {
    nloc: usize,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    vals: Vec<f64>,
    grads: Vec<[f64; 3]>,
}

pub(crate) fn add_thermal_load_hp(
    mixed: &MixedDiscretisation,
    dof_map: &HpDofMap,
    order: u8,
    c_voigt: &[M6],
    thermal: &HpThermal,
    inactive: &[i32],
    f: &mut [f64],
) {
    let ord = CellOrders::uniform(order);
    let mut cache: HashMap<(OrientKey, usize), ThermalQuadEval> = HashMap::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut p2_vals = Vec::new();
    let mut p2_dxi = Vec::new();

    for c in 0..mixed.n_cells() {
        if inactive.contains(&mixed.cell_labels[c]) {
            continue;
        }
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let g_ord = iso.geom_order();
        let deg = if g_ord <= 1 { 2 * order as usize + 2 } else { 2 * order as usize + g_ord.min(4) + 2 };
        let key = (OrientKey::new(ct, dof_map.cell_orientation(c)), deg);
        let qe = cache.entry(key).or_insert_with(|| {
            let nloc = h1_entity_counts(ct, &ord).total;
            let orient = key.0.orientation();
            let rule = hp_quad_rule(ct, deg);
            let nq = rule.pts.len();
            let mut vals = vec![0.0; nq * nloc];
            let mut grads = vec![[0.0; 3]; nq * nloc];
            for (q, &xi) in rule.pts.iter().enumerate() {
                let s = q * nloc;
                eval_h1_into(ct, &ord, &orient, xi, &mut vals[s..s + nloc], &mut grads[s..s + nloc]);
            }
            ThermalQuadEval { nloc, pts: rule.pts, w: rule.w, vals, grads }
        });

        let s_dofs = dof_map.cell_dofs(c);
        let cv = &c_voigt[c];
        let alpha_c = &thermal.alpha[c];
        for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
            let base = q * qe.nloc;
            let v_q = &qe.vals[base..base + qe.nloc];
            let g_q = &qe.grads[base..base + qe.nloc];
            let t_q = match &thermal.field {
                HpTempField::Uniform(tv) => *tv,
                HpTempField::PerCell(tc) => tc[c],
                HpTempField::NodalHp(tn) => s_dofs.iter().enumerate().map(|(b, &d_s)| v_q[b] * tn[d_s]).sum(),
                HpTempField::NodalP2 { values, p2_dm } => {
                    lagrange_shape_into(ct, LagrangeSpace::Order2Serendipity, xi, &mut p2_vals, &mut p2_dxi);
                    p2_dm.cell_dofs(c).iter().enumerate().map(|(a, &gd)| p2_vals[a] * values[gd]).sum()
                }
            };
            let dt = t_q - thermal.t_ref;
            if dt == 0.0 {
                continue;
            }
            let eth = crate::solid::thermal_strain(alpha_c, dt);
            let mut sig = [0.0_f64; 6];
            for i in 0..6 {
                let mut acc = 0.0_f64;
                for j in 0..6 {
                    acc += cv[i][j] * eth[j];
                }
                sig[i] = acc;
            }
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let w_eff = wq * jg.det.abs();
            for (b, &d_s) in s_dofs.iter().enumerate() {
                let g = jg.map_grad(g_q[b]);
                let off = 3 * d_s;
                f[off] += w_eff * (g[0] * sig[0] + g[1] * sig[3] + g[2] * sig[5]);
                f[off + 1] += w_eff * (g[1] * sig[1] + g[0] * sig[3] + g[2] * sig[4]);
                f[off + 2] += w_eff * (g[2] * sig[2] + g[1] * sig[4] + g[0] * sig[5]);
            }
        }
    }
}

fn filter_modes_real_periodic(
    values: &[f64],
    rg_res: &[f64],
    n_modes: usize,
    sigma: f64,
    min_freq_hz: f64,
) -> Result<Vec<(usize, f64)>, String> {
    let mut kept: Vec<(f64, usize, f64)> = values
        .iter()
        .enumerate()
        .filter(|(i, _)| rg_res.get(*i).is_none_or(|&r| r < 1e-6))
        .map(|(i, &lam)| (lam, i, lam.max(0.0).sqrt() / (2.0 * PI)))
        .filter(|&(_, _, f)| min_freq_hz <= 0.0 || f >= min_freq_hz)
        .collect();
    if kept.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    if kept.len() > n_modes {
        kept.sort_by(|a, b| (a.0 - sigma).abs().total_cmp(&(b.0 - sigma).abs()));
        kept.truncate(n_modes);
    }
    kept.sort_by(|a, b| a.2.total_cmp(&b.2));
    Ok(kept.into_iter().map(|(_, i, f)| (i, f)).collect())
}

fn filter_modes_complex_periodic(
    values: &[C],
    rg_res: &[f64],
    n_modes: usize,
    sigma: f64,
    min_freq_hz: f64,
) -> Result<Vec<(usize, f64)>, String> {
    let sig = c(sigma, 0.0);
    let mut kept: Vec<(C, usize, f64)> = values
        .iter()
        .enumerate()
        .filter(|(i, _)| rg_res.get(*i).is_none_or(|&r| r < 1e-6))
        .map(|(i, &lam)| (lam, i, lam.re.max(0.0).sqrt() / (2.0 * PI)))
        .filter(|&(_, _, f)| min_freq_hz <= 0.0 || f >= min_freq_hz)
        .collect();
    if kept.is_empty() {
        return Err("no eigenfrequencies converged near the shift".into());
    }
    if kept.len() > n_modes {
        kept.sort_by(|a, b| (a.0 - sig).norm().total_cmp(&(b.0 - sig).norm()));
        kept.truncate(n_modes);
    }
    kept.sort_by(|a, b| a.2.total_cmp(&b.2));
    Ok(kept.into_iter().map(|(_, i, f)| (i, f)).collect())
}

struct CancellableElasticOp<'a>(&'a ShiftedElasticOp<'a>);

impl LinearOperator<f64> for CancellableElasticOp<'_> {
    fn dim(&self) -> usize {
        self.0.dim()
    }

    fn apply(&self, x: &[f64], y: &mut [f64]) {
        femcore::linalg::driver::cancel_point();
        self.0.apply(x, y);
    }
}

struct CancellableElasticPc<'a>(&'a ElasticPMultigrid<'a>);

impl Preconditioner<f64> for CancellableElasticPc<'_> {
    fn apply(&self, r: &[f64], z: &mut [f64]) {
        femcore::linalg::driver::cancel_point();
        self.0.apply(r, z);
    }
}

/// Solves a 3D linear elastic eigenfrequency problem at polynomial order `3..=8` using
/// `femcore::hp` hierarchical `H¹` elements, storing full modal vectors in
/// [`HpModalData`] and P2-sampled plot fields on [`SolveResult::solutions`].
pub(crate) fn solve_solid_hp_eigenfrequency(
    _raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let mut tl = t0;

    if mixed.dim != 3 {
        return Err(format!("unsupported: solid hp eigenfrequency requires a 3D mesh, got {}D", mixed.dim));
    }
    let Study::Eigenfrequency { n_modes, f_search } = spec.study else {
        return Err(format!(
            "unsupported: solid hp solver supports only the eigenfrequency study, not '{}'",
            spec.study.kind()
        ));
    };
    if spec.plane == Plane::Generalized {
        return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
    }
    let order = u8::try_from(spec.order).ok().filter(|&o| is_supported_hp_order(o)).ok_or_else(|| {
        format!("unsupported: sms hp eigenfrequency supports orders 3..={MAX_SMS_HP_ORDER}, not {}", spec.order)
    })?;
    if spec.materials.has_pml() {
        return Err("unsupported: PML is not supported at order > 2 yet".into());
    }
    if spec.uses_piezoelectric() {
        return Err("unsupported: piezoelectric coupling is not supported at order > 2 yet".into());
    }
    if spec.prestress {
        return Err("unsupported: linearized prestress is not supported at order > 2 yet".into());
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::LowReflecting | BcKind::Pinned)) {
        return Err(
            "unsupported: low-reflecting and pinned boundary conditions are not supported at order > 2 yet".into()
        );
    }
    let eta_s = crate::solid::problem_cell_loss_factors(spec, &mixed.cell_labels);
    if crate::solid::has_any_loss(&eta_s) {
        return Err("unsupported: structural loss factors are not supported at order > 2 yet".into());
    }
    let eta6_raw = crate::solid::problem_cell_viscosity(spec, &mixed.cell_labels)?;
    if crate::solid::has_any_viscosity(&eta6_raw) {
        return Err("unsupported: viscoelastic viscosity damping is not supported at order > 2 yet".into());
    }

    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Roller)) {
        return Err("unsupported: oblique roller constraints are not supported at order > 2 yet".into());
    }

    let matched = if !spec.periodic.is_empty() {
        let mut out = Vec::with_capacity(spec.periodic.len());
        for p in &spec.periodic {
            out.push(crate::floquet::match_mixed_periodic_vertices(mixed, p)?);
        }
        out
    } else {
        Vec::new()
    };
    let dof_map = if !matched.is_empty() {
        let vmap_refs: Vec<&HashMap<u32, u32>> = matched.iter().map(|(_, m)| m).collect();
        let vkey = hp_periodic_vkey(mixed.n_points(), &vmap_refs);
        HpDofMap::with_vkey(mixed, HpSpace::H1, HpOrderSpec::uniform(mixed, order), vkey)
    } else {
        HpDofMap::uniform(mixed, HpSpace::H1, order)
    };
    let n1 = dof_map.n_dofs;
    let n = 3 * n1;
    let c_voigt = crate::solid::problem_cell_stiffness(spec, &mixed.cell_labels)?;
    let rho = crate::solid::mixed_cell_rho(&spec.materials, mixed, &spec.inactive)?;
    let fixed = collect_fixed_dofs_interleaved(mixed, &dof_map, spec);
    crate::solid::lap(&mut tl, "setup (materials, constraints)");

    let (k, m) = assemble_h1_elastic_3d(mixed, &dof_map, &c_voigt, &rho);
    crate::solid::lap(&mut tl, "stiffness & mass assembly");

    let es = spec.eigen_solver.as_str();
    let use_condense = (order >= 7 || (order >= 5 && !mixed.is_pure_simplex()))
        && es != "mixed_fp32"
        && std::env::var_os("NYX_NO_CONDENSE").is_none();
    let mut eig_note: Option<String> = None;
    if matches!(es, "amg_lobpcg" | "iterative") {
        if !spec.periodic.is_empty() {
            eig_note =
                Some(format!("solver '{es}' requires non-periodic SPD lowest modes; using shift-invert factorisation"));
        } else if f_search > 0.0 {
            eig_note = Some(format!(
                "solver '{es}' requires f_search = 0 (SPD lowest modes); using shift-invert factorisation near {f_search:.3e} Hz"
            ));
        }
    }

    let mut solutions = Vec::new();
    let mut hp_solutions = Vec::new();
    let mut scalars = Vec::new();
    let mut mode_scalars = Vec::new();
    let mut log = Vec::new();

    let diag = if spec.periodic.is_empty() {
        let free = free_dofs(n, &fixed);
        crate::diag::check_mode_count_for_dofs(n_modes, free.len(), "free dofs")?;
        let nm_ask = if spec.min_freq_hz > 0.0 {
            let cap = if free.len() <= crate::diag::SMALL_DENSE_EIG_MAX_N {
                free.len()
            } else {
                free.len().saturating_sub(1)
            };
            (n_modes + 6).min(cap).max(n_modes)
        } else {
            n_modes
        };
        let (pairs, solver_kind, condense_log) = {
            let (kff, mff) = if fixed.is_empty() {
                (k, m)
            } else {
                let kf = k.submatrix(&free, &free);
                drop(k);
                let mf = m.submatrix(&free, &free);
                drop(m);
                (kf, mf)
            };
            let is_spd = (0..3).all(|comp| fixed.iter().filter(|&&dof| dof % 3 == comp).take(2).count() >= 2)
                && crate::diag::estimate_omega2_scale(&kff, &mff) >= 1e4;
            let sigma = if f_search > 0.0 {
                (2.0 * PI * f_search).powi(2)
            } else if !is_spd {
                crate::diag::zero_search_shift(&kff, &mff)
            } else {
                -1.0
            };
            let use_dense = crate::diag::use_small_dense_gep(free.len(), nm_ask);
            let force_pmg = matches!(es, "amg_lobpcg" | "iterative") || spec.solver == LinearSolver::Iterative;
            let want_pmg = f_search <= 0.0
                && es != "mixed_fp32"
                && es != "direct"
                && spec.solver != LinearSolver::Direct
                && (force_pmg || (es == "auto" && free.len() >= femcore::fem::LOBPCG_MIN_FREE.max(80_000)));

            let pmg_pair = if want_pmg && !use_dense {
                if 3 * nm_ask >= free.len() {
                    eig_note = Some(format!(
                        "LOBPCG requires 3*nev < free dofs ({} >= {}); using shift-invert factorisation",
                        3 * nm_ask,
                        free.len()
                    ));
                    None
                } else {
                    let neg_sigma = if is_spd { 0.0 } else { -crate::diag::zero_search_shift(&kff, &mff).min(-1.0) };
                    let m_shift = (neg_sigma > 0.0).then_some(&mff);
                    let pmg = ElasticPMultigrid::new(mixed, &dof_map, &kff, m_shift, neg_sigma, &free, &fixed)?;
                    let op = ShiftedElasticOp { k: &kff, m: m_shift, neg_sigma };
                    let cop = CancellableElasticOp(&op);
                    let cpc = CancellableElasticPc(&pmg);
                    let block = (nm_ask + nm_ask.div_ceil(4).max(2))
                        .min(free.len().saturating_sub(1).max(nm_ask))
                        .min((free.len().saturating_sub(1) / 3).max(nm_ask));
                    let lob_opts = LobpcgOptions {
                        nev: nm_ask,
                        block,
                        tol: 1e-8,
                        max_it: 400,
                        stall_window: if !force_pmg { 25 } else { 400 },
                        stall_gain: if !force_pmg { 0.05 } else { 0.01 },
                        ..LobpcgOptions::new(nm_ask)
                    };
                    let _stage = femcore::progress::stage(format!(
                        "LOBPCG with p-multigrid + elastic AMG ({nm_ask} modes, {} unknowns)",
                        free.len()
                    ));
                    let t_solve = Instant::now();
                    let lob_res = catching_cancel(|| lobpcg(&cop, Some(&mff), Some(&cpc), None, &[], &lob_opts))?
                        .map_err(|e| match e {
                            LobpcgError::Solver(femcore::linalg::direct::SolverError::Cancelled) => {
                                femcore::progress::CANCELLED.to_string()
                            }
                            other => format!("LOBPCG p-multigrid eigensolver failed: {other}"),
                        })?;
                    let solve_s = t_solve.elapsed().as_secs_f64();
                    let converged = lob_res.reason == LobpcgReason::Converged;
                    if converged || force_pmg || free.len() > 250_000 {
                        let pairs = EigPairs {
                            values: lob_res.values.into_iter().map(|v| v - neg_sigma).collect(),
                            vectors: lob_res.vectors,
                            residuals: lob_res.residuals,
                            dim: lob_opts.block,
                            restarts: lob_res.iterations,
                            matvecs: lob_res.matvecs,
                            converged,
                            complex_found: false,
                        };
                        eig_note = Some(format!(
                            "LOBPCG with p-multigrid + elastic AMG: p-levels {:?}, AMG {:?}, {} iterations, setup {:.2} s, solve {:.2} s{}",
                            pmg.sizes(),
                            pmg.amg_sizes(),
                            lob_res.iterations,
                            pmg.setup_seconds(),
                            solve_s,
                            if converged { "" } else { " (not fully converged)" }
                        ));
                        Some((pairs, "lobpcg_pmg"))
                    } else {
                        let why = match lob_res.reason {
                            LobpcgReason::Stalled => "stalled",
                            LobpcgReason::MaxIterations => "did not converge",
                            LobpcgReason::Converged => unreachable!(),
                        };
                        eig_note = Some(format!(
                            "LOBPCG with p-multigrid + elastic AMG {why} after {} iterations (setup {:.2} s, solve {:.2} s); used shift-invert factorisation instead",
                            lob_res.iterations,
                            pmg.setup_seconds(),
                            solve_s
                        ));
                        None
                    }
                }
            } else {
                None
            };

            if let Some((p, kind)) = pmg_pair {
                (p, kind, None)
            } else if use_dense {
                (crate::diag::dense_gep_real_spd(&kff, &mff, sigma, nm_ask)?, "dense_gen_eigh", None)
            } else if es == "mixed_fp32" {
                (
                    eigs_sym_indefinite_mixed(&kff, &mff, sigma, nm_ask, &EigOpts::default(), None)?,
                    "mixed_fp32_real",
                    None,
                )
            } else if use_condense {
                let blocks = collect_cell_interior_blocks_from_free(&dof_map, 3, &free);
                if !blocks.is_empty() {
                    let mut cond =
                        CondensedShiftedSolver::new(&kff, Some(&mff), blocks, Definiteness::PositiveDefinite)
                            .map_err(|e| format!("static condensation failed: {e}"))?;
                    let p = eigs_sym_with_solver(
                        &kff,
                        &mff,
                        sigma,
                        nm_ask,
                        Symmetry::Hermitian,
                        &EigOpts::default(),
                        None,
                        &mut cond,
                    )?;
                    let note = (cond.n_eliminated() > 0 && cond.stats().factor_nnz > 0).then(|| {
                        format!(
                            "static condensation: eliminated {} cell-interior dofs ({} -> {}), condensed factor_nnz={}",
                            cond.n_eliminated(),
                            free.len(),
                            cond.n_interface(),
                            cond.stats().factor_nnz
                        )
                    });
                    (p, "shift_invert_lanczos", note)
                } else {
                    (eigs_sym(&kff, &mff, sigma, nm_ask, &EigOpts::default(), None)?, "shift_invert_lanczos", None)
                }
            } else {
                (eigs_sym(&kff, &mff, sigma, nm_ask, &EigOpts::default(), None)?, "shift_invert_lanczos", None)
            }
        };
        crate::solid::lap(&mut tl, "eigensolve");

        let order_idx =
            crate::solid::filter_real_modes_by_min_freq(&pairs.values, n_modes, spec.min_freq_hz, f_search)?;
        let unit_mask: Vec<f64> =
            mixed.cell_labels.iter().map(|lbl| if spec.inactive.contains(lbl) { 0.0 } else { 1.0 }).collect();
        let m1_l2 = assemble_h1_scalar_mass(mixed, &dof_map, &unit_mask);
        let sampler = P2PlotSampler::new(mixed, &dof_map, order, &spec.inactive);

        for (j, &i) in order_idx.iter().enumerate() {
            let freq = pairs.values[i].max(0.0).sqrt() / (2.0 * PI);
            let mut u_hp = vec![0.0; n];
            for (a, &dof) in free.iter().enumerate() {
                u_hp[dof] = pairs.vectors[i][a];
            }
            push_interleaved_shares_real(&m1_l2, n1, &u_hp, &mut scalars, &mut mode_scalars, j);
            let (fields, cell_fields) = sampler.sample_real(&dof_map, &mut u_hp, spec.compute_cell_fields);
            solutions.push(Solution {
                label: format!("mode {}: {:.6} Hz", j + 1, freq),
                fields,
                cell_fields,
                value: Some(freq),
                eigenvalue: Some([freq, 0.0]),
            });
            hp_solutions.push(HpModalSolution {
                names: vec!["ux".into(), "uy".into(), "uz".into()],
                unit: "a.u.".into(),
                re: u_hp,
                im: Vec::new(),
            });
            nyx_physics::push_mode_scalar(
                &mut scalars,
                &mut mode_scalars,
                j,
                "f",
                "Hz",
                format!("f{} (Hz)", j + 1),
                Scalar::Num(freq),
            );
        }
        crate::solid::lap(&mut tl, "postprocess (fields, shares)");

        if pairs.dim > 0 {
            log.push(format!(
                "hierarchical hp order {order}: {n} dofs, {} free; Krylov dimension {}{}",
                free.len(),
                pairs.dim,
                if pairs.converged { "" } else { " (not fully converged)" }
            ));
        }
        log.extend(condense_log);
        log.extend(eig_note);
        if fixed.is_empty() {
            log.push("no fixed boundary: the first six (3D) modes are rigid-body motions at ~0 Hz".into());
        }
        crate::diag::SmsDiag::from_eig_pairs(solver_kind, &pairs)
    } else {
        let mut vec_rels = Vec::new();
        for (p, (src_facets, vmap)) in spec.periodic.iter().zip(&matched) {
            let s_rels = hp_periodic_relations(mixed, &dof_map, src_facets, vmap, p.phase)?;
            for (dst_s, src_s, factor) in s_rels {
                for comp in 0..3 {
                    vec_rels.push((3 * dst_s + comp, 3 * src_s + comp, factor));
                }
            }
        }
        let use_real = spec.periodic.iter().all(|p| p.phase.sin().abs() < 1e-12);
        if use_real {
            for rel in &mut vec_rels {
                if rel.2.im.abs() < 1e-12 {
                    rel.2.im = 0.0;
                }
            }
        }
        let red = Reduction::build(n, &vec_rels, &fixed);
        let nred = red.n_reduced();
        crate::diag::check_mode_count_for_dofs(n_modes, nred, "free dofs")?;
        let use_dense = crate::diag::use_small_dense_gep(nred, n_modes);

        let unit_mask: Vec<f64> =
            mixed.cell_labels.iter().map(|lbl| if spec.inactive.contains(lbl) { 0.0 } else { 1.0 }).collect();

        if use_real {
            let kr = red.congruence_real(&k)?;
            drop(k);
            let mr = red.congruence_real(&m)?;
            drop(m);
            let sigma =
                if f_search > 0.0 { (2.0 * PI * f_search).powi(2) } else { crate::diag::zero_search_shift(&kr, &mr) };
            let (pairs, solver_kind, condense_log) = if use_dense {
                (crate::diag::dense_gep_real_spd(&kr, &mr, sigma, n_modes)?, "dense_gen_eigh", None)
            } else if es == "mixed_fp32" {
                (
                    eigs_sym_indefinite_mixed(&kr, &mr, sigma, n_modes, &EigOpts::default(), None)?,
                    "mixed_fp32_real",
                    None,
                )
            } else if use_condense {
                let blocks = collect_cell_interior_blocks_from_reduction(&dof_map, 3, &red);
                if !blocks.is_empty() {
                    let mut cond = CondensedShiftedSolver::new(&kr, Some(&mr), blocks, Definiteness::PositiveDefinite)
                        .map_err(|e| format!("static condensation failed: {e}"))?;
                    let p = eigs_sym_with_solver(
                        &kr,
                        &mr,
                        sigma,
                        n_modes,
                        Symmetry::Hermitian,
                        &EigOpts::default(),
                        None,
                        &mut cond,
                    )?;
                    let note = (cond.n_eliminated() > 0 && cond.stats().factor_nnz > 0).then(|| {
                        format!(
                            "static condensation: eliminated {} cell-interior dofs ({} -> {}), condensed factor_nnz={}",
                            cond.n_eliminated(),
                            nred,
                            cond.n_interface(),
                            cond.stats().factor_nnz
                        )
                    });
                    (p, "shift_invert_lanczos", note)
                } else {
                    (eigs_sym(&kr, &mr, sigma, n_modes, &EigOpts::default(), None)?, "shift_invert_lanczos", None)
                }
            } else {
                (eigs_sym(&kr, &mr, sigma, n_modes, &EigOpts::default(), None)?, "shift_invert_lanczos", None)
            };
            crate::solid::lap(&mut tl, "eigensolve");

            let rg_res = crate::diag::rigal_gaches_real_residuals(&kr, &mr, &pairs.values, &pairs.vectors);
            drop((kr, mr));
            let kept = filter_modes_real_periodic(&pairs.values, &rg_res, n_modes, sigma, spec.min_freq_hz)?;
            let m1_l2 = assemble_h1_scalar_mass(mixed, &dof_map, &unit_mask);
            let sampler = P2PlotSampler::new(mixed, &dof_map, order, &spec.inactive);

            for (j, &(i, freq)) in kept.iter().enumerate() {
                let v_c: Vec<C> = pairs.vectors[i].iter().map(|&x| c(x, 0.0)).collect();
                let u_c = red.expand(&v_c);
                let mut u_hp: Vec<f64> = u_c.iter().map(|z| z.re).collect();
                push_interleaved_shares_real(&m1_l2, n1, &u_hp, &mut scalars, &mut mode_scalars, j);
                let (fields, cell_fields) = sampler.sample_real(&dof_map, &mut u_hp, spec.compute_cell_fields);
                solutions.push(Solution {
                    label: format!("mode {}: {:.6} Hz", j + 1, freq),
                    fields,
                    cell_fields,
                    value: Some(freq),
                    eigenvalue: Some([freq, 0.0]),
                });
                hp_solutions.push(HpModalSolution {
                    names: vec!["ux".into(), "uy".into(), "uz".into()],
                    unit: "a.u.".into(),
                    re: u_hp,
                    im: Vec::new(),
                });
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "f",
                    "Hz",
                    format!("f{} (Hz)", j + 1),
                    Scalar::Num(freq),
                );
            }
            crate::solid::lap(&mut tl, "postprocess (fields, shares)");

            let residuals: Vec<f64> = kept.iter().map(|&(i, _)| rg_res.get(i).copied().unwrap_or(0.0)).collect();
            let converged = crate::solid::effective_converged(pairs.converged, &residuals, n_modes);
            log.push(format!(
                "hierarchical hp order {order}, {} Floquet-periodic pair(s): {n} dofs, {nred} after constraints; real symmetric eigenproblem, Krylov dimension {}{}",
                spec.periodic.len(),
                pairs.dim,
                if converged {
                    ""
                } else {
                    " (not every pair converged; those are omitted)"
                }
            ));
            log.extend(condense_log);
            log.extend(eig_note);
            let mut d = crate::diag::SmsDiag::new(solver_kind);
            d.record_mode_residuals(solver_kind, residuals, converged, Some(pairs.restarts));
            d
        } else {
            let kc = red.congruence_fast(&k.to_complex());
            drop(k);
            let mc = red.congruence_fast(&m.to_complex());
            drop(m);
            let sigma =
                if f_search > 0.0 { (2.0 * PI * f_search).powi(2) } else { crate::diag::zero_search_shift(&kc, &mc) };
            let par_solve_min_n =
                std::env::var("NYX_PAR_SOLVE_MIN_N").ok().and_then(|v| v.trim().parse::<usize>().ok()).unwrap_or(5000);
            let c_opts = EigenOptions { tol: 1e-10, par_solve_min_n, ..EigenOptions::default() };
            let (pairs, solver_kind, condense_log) = if use_dense {
                (
                    crate::diag::dense_gep_complex(&kc, &mc, c(sigma, 0.0), n_modes, f_search <= 0.0)?,
                    "dense_gevd_complex",
                    None,
                )
            } else {
                let (p, kind, c_note) = if es == "mixed_fp32" {
                    (
                        eigs_near_mixed(&kc, &mc, c(sigma, 0.0), n_modes, Symmetry::Hermitian, &c_opts, None)?,
                        "mixed_fp32_complex",
                        None,
                    )
                } else if use_condense {
                    let blocks = collect_cell_interior_blocks_from_reduction(&dof_map, 3, &red);
                    if !blocks.is_empty() {
                        let mut cond = CondensedShiftedSolver::new(&kc, Some(&mc), blocks, Definiteness::General)
                            .map_err(|e| format!("static condensation failed: {e}"))?;
                        let p = eigs_near_with_solver(
                            &kc,
                            &mc,
                            c(sigma, 0.0),
                            n_modes,
                            Symmetry::Hermitian,
                            &c_opts,
                            None,
                            None,
                            &mut cond,
                        )?;
                        let note = (cond.n_eliminated() > 0 && cond.stats().factor_nnz > 0).then(|| {
                            format!(
                                "static condensation: eliminated {} cell-interior dofs ({} -> {}), condensed factor_nnz={}",
                                cond.n_eliminated(),
                                nred,
                                cond.n_interface(),
                                cond.stats().factor_nnz
                            )
                        });
                        (p, "shift_invert_hermitian", note)
                    } else {
                        (
                            eigs_near(
                                &kc,
                                &mc,
                                c(sigma, 0.0),
                                n_modes,
                                Symmetry::Hermitian,
                                Definiteness::General,
                                &c_opts,
                                None,
                            )?,
                            "shift_invert_hermitian",
                            None,
                        )
                    }
                } else {
                    (
                        eigs_near(
                            &kc,
                            &mc,
                            c(sigma, 0.0),
                            n_modes,
                            Symmetry::Hermitian,
                            Definiteness::General,
                            &c_opts,
                            None,
                        )?,
                        "shift_invert_hermitian",
                        None,
                    )
                };
                (
                    CEigPairs {
                        values: p.values,
                        vectors: p.vectors,
                        residuals: p.residuals,
                        dim: p.dim,
                        restarts: p.restarts,
                        matvecs: p.matvecs,
                        converged: p.converged,
                    },
                    kind,
                    c_note,
                )
            };
            crate::solid::lap(&mut tl, "eigensolve");

            let rg_res = crate::diag::rigal_gaches_complex_residuals(&kc, &mc, &pairs.values, &pairs.vectors);
            drop((kc, mc));
            let kept = filter_modes_complex_periodic(&pairs.values, &rg_res, n_modes, sigma, spec.min_freq_hz)?;
            let m1_l2 = assemble_h1_scalar_mass(mixed, &dof_map, &unit_mask);
            let sampler = P2PlotSampler::new(mixed, &dof_map, order, &spec.inactive);

            for (j, &(i, freq)) in kept.iter().enumerate() {
                let mut u_hp = red.expand(&pairs.vectors[i]);
                push_interleaved_shares_complex(&m1_l2, n1, &u_hp, &mut scalars, &mut mode_scalars, j);
                let (fields, cell_fields) = sampler.sample_complex(&dof_map, &mut u_hp, spec.compute_cell_fields);
                solutions.push(Solution {
                    label: format!("mode {}: {:.6} Hz", j + 1, freq),
                    fields,
                    cell_fields,
                    value: Some(freq),
                    eigenvalue: Some([freq, 0.0]),
                });
                hp_solutions.push(HpModalSolution {
                    names: vec!["ux".into(), "uy".into(), "uz".into()],
                    unit: "a.u.".into(),
                    re: u_hp.iter().map(|z| z.re).collect(),
                    im: u_hp.iter().map(|z| z.im).collect(),
                });
                nyx_physics::push_mode_scalar(
                    &mut scalars,
                    &mut mode_scalars,
                    j,
                    "f",
                    "Hz",
                    format!("f{} (Hz)", j + 1),
                    Scalar::Num(freq),
                );
            }
            crate::solid::lap(&mut tl, "postprocess (fields, shares)");

            let residuals: Vec<f64> = kept.iter().map(|&(i, _)| rg_res.get(i).copied().unwrap_or(0.0)).collect();
            let converged = crate::solid::effective_converged(pairs.converged, &residuals, n_modes);
            log.push(format!(
                "hierarchical hp order {order}, {} Floquet-periodic pair(s): {n} dofs, {nred} after constraints; complex Hermitian eigenproblem, Krylov dimension {}{}",
                spec.periodic.len(),
                pairs.dim,
                if converged {
                    ""
                } else {
                    " (not every pair converged; those are omitted)"
                }
            ));
            log.extend(condense_log);
            log.extend(eig_note);
            let mut d = crate::diag::SmsDiag::new(solver_kind);
            d.record_mode_residuals(solver_kind, residuals, converged, Some(pairs.restarts));
            d
        }
    };

    scalars.push(crate::pml::sms_field_frame(3, Vec::new()).scalar());
    let (diagnostics, error_budget) = diag.finish();
    let hp_data = HpModalData {
        space: HpFieldSpace::H1,
        order,
        n_comp: 3,
        cell_orders: Vec::new(),
        vkey: if spec.periodic.is_empty() { Vec::new() } else { dof_map.vkey.clone() },
        solutions: hp_solutions,
    };

    Ok(SolveResult {
        physics: "sms".into(),
        study: "eigenfrequency".into(),
        order,
        dim: 3,
        solutions,
        scalars,
        mode_scalars,
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
    })
}

/// Solves a 3D linear elastic static problem at polynomial order `3..=8` using
/// `femcore::hp` hierarchical `H¹` elements, storing physical displacements (in metres) in
/// [`HpModalData`] and un-normalized P2-sampled displacement/stress/strain fields on
/// [`SolveResult::solutions`].
pub(crate) fn solve_solid_hp_static(
    _raw_mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let mut tl = t0;

    if mixed.dim != 3 {
        return Err(format!("unsupported: solid hp static requires a 3D mesh, got {}D", mixed.dim));
    }
    if !matches!(spec.study, Study::Static) {
        return Err(format!(
            "unsupported: solve_solid_hp_static supports only the static study, not '{}'",
            spec.study.kind()
        ));
    }
    if spec.plane == Plane::Generalized {
        return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
    }
    let order = u8::try_from(spec.order).ok().filter(|&o| is_supported_hp_order(o)).ok_or_else(|| {
        format!("unsupported: sms hp static supports orders 3..={MAX_SMS_HP_ORDER}, not {}", spec.order)
    })?;
    if spec.materials.has_pml() {
        return Err("unsupported: PML is not supported at order > 2 yet".into());
    }
    if spec.uses_piezoelectric() {
        return Err("unsupported: piezoelectric coupling is not supported at order > 2 yet".into());
    }
    if spec.prestress {
        return Err("unsupported: linearized prestress is not supported at order > 2 yet".into());
    }
    if spec.has_infinite_elements() {
        return Err("unsupported: infinite_element domains are not supported at order > 2 yet".into());
    }
    if spec.rigid_body_removal {
        return Err("unsupported: rigid_body_removal is not supported at order > 2 yet".into());
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::LowReflecting | BcKind::Pinned)) {
        return Err(
            "unsupported: low-reflecting and pinned boundary conditions are not supported at order > 2 yet".into()
        );
    }

    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Roller)) {
        return Err("unsupported: oblique roller constraints are not supported at order > 2 yet".into());
    }

    let matched = if !spec.periodic.is_empty() {
        if spec.periodic.iter().any(|p| p.phase.sin().abs() >= 1e-12) {
            return Err(
                "unsupported: non-zero Floquet phase is not supported on static studies at order > 2 yet".into()
            );
        }
        let mut out = Vec::with_capacity(spec.periodic.len());
        for p in &spec.periodic {
            out.push(crate::floquet::match_mixed_periodic_vertices(mixed, p)?);
        }
        out
    } else {
        Vec::new()
    };

    let dof_map = if !matched.is_empty() {
        let vmap_refs: Vec<&HashMap<u32, u32>> = matched.iter().map(|(_, m)| m).collect();
        let vkey = hp_periodic_vkey(mixed.n_points(), &vmap_refs);
        HpDofMap::with_vkey(mixed, HpSpace::H1, HpOrderSpec::uniform(mixed, order), vkey)
    } else {
        HpDofMap::uniform(mixed, HpSpace::H1, order)
    };
    let n1 = dof_map.n_dofs;
    let n = 3 * n1;
    let c_voigt = crate::solid::problem_cell_stiffness(spec, &mixed.cell_labels)?;
    let (fixed, fixed_vals, has_bc_fixed) = collect_fixed_dofs_and_values_interleaved(mixed, &dof_map, spec);
    if !has_bc_fixed {
        return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
    }
    let thermal = resolve_hp_thermal(mixed, &dof_map, spec)?;
    crate::solid::lap(&mut tl, "setup (materials, constraints)");

    let rho_zero = vec![0.0; mixed.n_cells()];
    let (k, _) = assemble_h1_elastic_3d(mixed, &dof_map, &c_voigt, &rho_zero);
    crate::solid::lap(&mut tl, "stiffness assembly");

    let mut f = vec![0.0; n];
    add_load_bcs_hp(mixed, &dof_map, order, spec, &mut f)?;
    if let Some(ref th) = thermal {
        add_thermal_load_hp(mixed, &dof_map, order, &c_voigt, th, &spec.inactive, &mut f);
    }
    crate::solid::lap(&mut tl, "loads");

    let mut log = Vec::new();
    let (u_hp, diag) = if spec.periodic.is_empty() {
        let free = free_dofs(n, &fixed);
        let n_free = free.len();
        let has_nonzero_fixed = fixed_vals.iter().any(|&v| v != 0.0);
        let rhs: Vec<f64> = if fixed.is_empty() || !has_nonzero_fixed {
            free.iter().map(|&i| f[i]).collect()
        } else {
            let kfx = k.submatrix(&free, &fixed);
            let kx = kfx.matvec(&fixed_vals);
            free.iter().enumerate().map(|(a, &i)| f[i] - kx[a]).collect()
        };
        let kff = if fixed.is_empty() {
            k
        } else {
            let kf = k.submatrix(&free, &free);
            drop(k);
            kf
        };

        let solve_direct =
            |kff: &Csr, rhs: &[f64], warn_msg: Option<String>| -> Result<(Vec<f64>, crate::diag::SmsDiag), String> {
                let mut u = vec![0.0; n];
                for (&dof, &val) in fixed.iter().zip(&fixed_vals) {
                    u[dof] = val;
                }
                let mut diag = crate::diag::SmsDiag::new("direct_chol");
                if n_free > 0 {
                    let solver = DirectSolver::new(kff, true)?;
                    let (uf, chk) = solver.try_solve_checked(kff, rhs)?;
                    diag.absorb_direct(&chk);
                    for (a, &dof) in free.iter().enumerate() {
                        u[dof] = uf[a];
                    }
                }
                if let Some(msg) = warn_msg {
                    diag.push_warning("pmg_fallback_to_direct", nyx_physics::DiagnosticSeverity::Warning, &msg);
                }
                Ok((u, diag))
            };

        let want_pmg = match spec.solver {
            LinearSolver::Direct => false,
            LinearSolver::Iterative => true,
            LinearSolver::Auto => n_free >= 80_000,
        };
        if !want_pmg || n_free == 0 {
            let (u, d) = solve_direct(&kff, &rhs, None)?;
            log.push(format!("hierarchical hp order {order}: {n} dofs, {n_free} free; direct Cholesky static solve"));
            (u, d)
        } else {
            let t_setup = Instant::now();
            match ElasticPMultigrid::new(mixed, &dof_map, &kff, None, 0.0, &free, &fixed) {
                Ok(pmg) => {
                    let setup_s = t_setup.elapsed().as_secs_f64();
                    let t_solve = Instant::now();
                    match pmg.solve_pcg(&rhs, 1e-11, 600) {
                        Ok(res) if res.relative_residual.is_finite() && res.relative_residual <= 1e-7 => {
                            let solve_s = t_solve.elapsed().as_secs_f64();
                            let bw_rel = backward_residual_many(&kff, &[rhs], std::slice::from_ref(&res.x));
                            let mut u = vec![0.0; n];
                            for (&dof, &val) in fixed.iter().zip(&fixed_vals) {
                                u[dof] = val;
                            }
                            for (a, &dof) in free.iter().enumerate() {
                                u[dof] = res.x[a];
                            }
                            let mut d = crate::diag::SmsDiag::new("pmg_pcg");
                            d.iterations = Some(res.iterations);
                            d.max_algebraic_residual = res.relative_residual.max(bw_rel);
                            log.push(format!(
                                "p-MG-CG: p-levels {:?}, AMG {:?}, {} iterations, residual {:.1e} (setup {:.2} s, solve {:.2} s)",
                                pmg.sizes(),
                                pmg.amg_sizes(),
                                res.iterations,
                                res.relative_residual,
                                setup_s,
                                solve_s
                            ));
                            (u, d)
                        }
                        Ok(res) if spec.solver == LinearSolver::Auto => {
                            let msg = format!(
                                "p-multigrid PCG did not converge ({} iterations, residual {:.1e}); used direct Cholesky",
                                res.iterations, res.relative_residual
                            );
                            log.push(msg.clone());
                            solve_direct(&kff, &rhs, Some(msg))?
                        }
                        Ok(res) => {
                            return Err(format!(
                                "the iterative solver did not converge ({} iterations, residual {:.2e}); choose the direct solver",
                                res.iterations, res.relative_residual
                            ));
                        }
                        Err(e) if spec.solver == LinearSolver::Auto => {
                            let msg = format!("p-multigrid PCG failed ({e}); used direct Cholesky");
                            log.push(msg.clone());
                            solve_direct(&kff, &rhs, Some(msg))?
                        }
                        Err(e) => return Err(e),
                    }
                }
                Err(_) if spec.solver == LinearSolver::Auto => {
                    let (u, d) = solve_direct(&kff, &rhs, None)?;
                    log.push(format!(
                        "hierarchical hp order {order}: {n} dofs, {n_free} free; direct Cholesky static solve"
                    ));
                    (u, d)
                }
                Err(e) => return Err(e),
            }
        }
    } else {
        let mut real_rels = Vec::new();
        for (p, (src_facets, vmap)) in spec.periodic.iter().zip(&matched) {
            let s_rels = hp_periodic_relations(mixed, &dof_map, src_facets, vmap, p.phase)?;
            for (dst_s, src_s, factor) in s_rels {
                for comp in 0..3 {
                    real_rels.push((3 * dst_s + comp, 3 * src_s + comp, factor.re));
                }
            }
        }
        let fixed_pairs: Vec<(usize, f64)> = fixed.iter().zip(&fixed_vals).map(|(&i, &v)| (i, v)).collect();
        let (red, g) = Reduction::try_build_real_with_values(n, &real_rels, &fixed_pairs)?;
        let nred = red.n_reduced();
        let rhs_r = red.lift_rhs(&k, &f, &g);
        let kr = red.congruence_real(&k)?;
        drop(k);
        let mut d = crate::diag::SmsDiag::new("direct_chol");
        let u_hp = if nred == 0 {
            g
        } else {
            let solver = DirectSolver::new(&kr, true)?;
            let (ur, chk) = solver.try_solve_checked(&kr, &rhs_r)?;
            d.absorb_direct(&chk);
            red.expand_with(&ur, &g)
        };
        if spec.solver == LinearSolver::Iterative {
            log.push("periodic static hp solve uses direct Cholesky factorisation".into());
        } else {
            log.push(format!(
                "hierarchical hp order {order}, {} periodic pair(s): {n} dofs, {nred} after constraints; direct Cholesky static solve",
                spec.periodic.len()
            ));
        }
        (u_hp, d)
    };
    crate::solid::lap(&mut tl, "linear solve");

    let sampler = P2PlotSampler::new_with_grads(mixed, &dof_map, order, &spec.inactive);
    let (fields, cell_fields) =
        sampler.sample_static_with_stress(mixed, &dof_map, &u_hp, &c_voigt, thermal.as_ref(), spec.compute_cell_fields);
    crate::solid::lap(&mut tl, "fields (gradients, stress)");

    let u_field = fields.iter().find(|f| f.name == "u").unwrap();
    let n_p2 = sampler.p2_dm.n_dofs;
    let umax = (0..n_p2)
        .map(|a| {
            let ux = u_field.values[a * 3];
            let uy = u_field.values[a * 3 + 1];
            let uz = u_field.values[a * 3 + 2];
            (ux * ux + uy * uy + uz * uz).sqrt()
        })
        .fold(0.0_f64, f64::max);
    let vmax = fields.iter().find(|f| f.name == "von Mises").unwrap().values.iter().cloned().fold(0.0_f64, f64::max);
    let scalars = vec![("max |u| (m)".into(), Scalar::Num(umax)), ("max von Mises (Pa)".into(), Scalar::Num(vmax))];
    let (diagnostics, error_budget) = diag.finish();
    let hp_data = HpModalData {
        space: HpFieldSpace::H1,
        order,
        n_comp: 3,
        cell_orders: Vec::new(),
        vkey: if spec.periodic.is_empty() { Vec::new() } else { dof_map.vkey.clone() },
        solutions: vec![HpModalSolution {
            names: vec!["ux".into(), "uy".into(), "uz".into()],
            unit: "m".into(),
            re: u_hp,
            im: Vec::new(),
        }],
    };

    Ok(SolveResult {
        physics: "sms".into(),
        study: "static".into(),
        order,
        dim: 3,
        solutions: vec![Solution { label: "static".into(), fields, cell_fields, value: None, eigenvalue: None }],
        scalars,
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
    })
}

// ---------------------------------------------------------------------------
// Sensitivity assembly helper (reused by `nyx-sms::sensitivity`)
// ---------------------------------------------------------------------------

pub(crate) struct SolidHpAssembly {
    pub dof_map: HpDofMap,
    pub k: Csr,
    pub m: Option<Csr>,
    pub f: Vec<f64>,
    pub fixed: Vec<usize>,
    pub fixed_vals: Vec<f64>,
    pub red: Option<(Reduction, Vec<f64>)>,
    pub base_c6: Vec<M6>,
    pub base_rho: Vec<f64>,
}

pub(crate) fn assemble_solid_hp_for_sens(
    mixed: &MixedDiscretisation,
    spec: &Problem,
    need_mass: bool,
    k_scales: Option<&[(usize, f64)]>,
    m_scales: Option<&[(usize, f64)]>,
) -> Result<SolidHpAssembly, String> {
    if mixed.dim != 3 {
        return Err(format!("unsupported: solid hp sensitivity requires a 3D mesh, got {}D", mixed.dim));
    }
    if spec.plane == Plane::Generalized {
        return Err("unsupported: plane = 'generalized' is only supported on 2D meshes".into());
    }
    let order = u8::try_from(spec.order).ok().filter(|&o| is_supported_hp_order(o)).ok_or_else(|| {
        format!("unsupported: sms hp sensitivity supports orders 3..={MAX_SMS_HP_ORDER}, not {}", spec.order)
    })?;
    if spec.materials.has_pml() {
        return Err("unsupported: PML is not supported at order > 2 yet".into());
    }
    if spec.uses_piezoelectric() {
        return Err("unsupported: piezoelectric coupling must use the piezo hp sensitivity path".into());
    }
    if spec.prestress {
        return Err("unsupported: linearized prestress is not supported at order > 2 yet".into());
    }
    if spec.has_infinite_elements() {
        return Err("unsupported: infinite_element domains are not supported at order > 2 yet".into());
    }
    if spec.rigid_body_removal {
        return Err("unsupported: rigid_body_removal is not supported at order > 2 yet".into());
    }
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::LowReflecting | BcKind::Pinned)) {
        return Err(
            "unsupported: low-reflecting and pinned boundary conditions are not supported at order > 2 yet".into()
        );
    }
    if need_mass {
        let eta_s = crate::solid::problem_cell_loss_factors(spec, &mixed.cell_labels);
        if crate::solid::has_any_loss(&eta_s) {
            return Err("unsupported: structural loss factors are not supported at order > 2 yet".into());
        }
        let eta6_raw = crate::solid::problem_cell_viscosity(spec, &mixed.cell_labels)?;
        if crate::solid::has_any_viscosity(&eta6_raw) {
            return Err("unsupported: viscoelastic viscosity damping is not supported at order > 2 yet".into());
        }
        if !spec.periodic.is_empty() {
            return Err(
                "unsupported: 3D solid hp eigenfrequency sensitivity with periodic BCs is not supported yet".into()
            );
        }
    }

    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    if spec.bcs.iter().any(|b| matches!(b.kind, BcKind::Roller)) {
        return Err("unsupported: oblique roller constraints are not supported at order > 2 yet".into());
    }

    let matched = if !spec.periodic.is_empty() {
        if spec.periodic.iter().any(|p| p.phase.sin().abs() >= 1e-12) {
            return Err(
                "unsupported: non-zero Floquet phase is not supported on static studies at order > 2 yet".into()
            );
        }
        let mut out = Vec::with_capacity(spec.periodic.len());
        for p in &spec.periodic {
            out.push(crate::floquet::match_mixed_periodic_vertices(mixed, p)?);
        }
        out
    } else {
        Vec::new()
    };

    let dof_map = if !matched.is_empty() {
        let vmap_refs: Vec<&HashMap<u32, u32>> = matched.iter().map(|(_, m)| m).collect();
        let vkey = hp_periodic_vkey(mixed.n_points(), &vmap_refs);
        HpDofMap::with_vkey(mixed, HpSpace::H1, HpOrderSpec::uniform(mixed, order), vkey)
    } else {
        HpDofMap::uniform(mixed, HpSpace::H1, order)
    };
    let n1 = dof_map.n_dofs;
    let n = 3 * n1;
    let base_c6 = crate::solid::problem_cell_stiffness(spec, &mixed.cell_labels)?;
    let mut c_voigt = base_c6.clone();
    if let Some(ks) = k_scales {
        for &(c_idx, sc) in ks {
            let mut m = [[0.0; 6]; 6];
            for r in 0..6 {
                for col in 0..6 {
                    m[r][col] = sc * base_c6[c_idx][r][col];
                }
            }
            c_voigt[c_idx] = m;
        }
    }
    let base_rho = if need_mass {
        crate::solid::mixed_cell_rho(&spec.materials, mixed, &spec.inactive)?
    } else {
        vec![0.0; mixed.n_cells()]
    };
    let mut rho = base_rho.clone();
    if need_mass {
        if let Some(ms) = m_scales {
            for &(c_idx, sc) in ms {
                rho[c_idx] = sc * base_rho[c_idx];
            }
        }
    }

    let (fixed, fixed_vals, has_bc_fixed) = if need_mass {
        (collect_fixed_dofs_interleaved(mixed, &dof_map, spec), Vec::new(), true)
    } else {
        collect_fixed_dofs_and_values_interleaved(mixed, &dof_map, spec)
    };
    if !need_mass && !has_bc_fixed {
        return Err("a static solid problem needs a fixed boundary (otherwise it floats freely)".into());
    }

    let (k, m_mat) = assemble_h1_elastic_3d(mixed, &dof_map, &c_voigt, &rho);
    let mut f = vec![0.0; n];
    if !need_mass {
        let thermal = resolve_hp_thermal(mixed, &dof_map, spec)?;
        add_load_bcs_hp(mixed, &dof_map, order, spec, &mut f)?;
        if let Some(ref th) = thermal {
            add_thermal_load_hp(mixed, &dof_map, order, &c_voigt, th, &spec.inactive, &mut f);
        }
    }

    let red = if !need_mass && !spec.periodic.is_empty() {
        let mut real_rels = Vec::new();
        for (p, (src_facets, vmap)) in spec.periodic.iter().zip(&matched) {
            let s_rels = hp_periodic_relations(mixed, &dof_map, src_facets, vmap, p.phase)?;
            for (dst_s, src_s, factor) in s_rels {
                for comp in 0..3 {
                    real_rels.push((3 * dst_s + comp, 3 * src_s + comp, factor.re));
                }
            }
        }
        let fixed_pairs: Vec<(usize, f64)> = fixed.iter().zip(&fixed_vals).map(|(&i, &v)| (i, v)).collect();
        Some(Reduction::try_build_real_with_values(n, &real_rels, &fixed_pairs)?)
    } else {
        None
    };

    Ok(SolidHpAssembly { dof_map, k, m: need_mass.then_some(m_mat), f, fixed, fixed_vals, red, base_c6, base_rho })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::problem::{Bc, BcKind, Plane, Problem, Study};
    use crate::{run_prepared, Sms};
    use femcore::material::{Anisotropy, Stiffness};
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;
    use femcore::progress::Progress;
    use femcore::props::{Materials, Periodic, Pml, PmlDir};
    use nyx_physics::{Error, Physics, PreparedMesh, ProblemSpec, StudySpec};

    /// Builds a conforming `nx x ny x nz` hex box `[0, lx] x [0, ly] x [0, lz]` with face labels
    /// `1: -x, 2: +x, 3: -y, 4: +y, 5: -z, 6: +z` and cell domain label `domain_fn(ix, iy, iz)`.
    fn hex_box_mesh(
        nx: usize,
        ny: usize,
        nz: usize,
        lx: f64,
        ly: f64,
        lz: f64,
        domain_fn: impl Fn(usize, usize, usize) -> i32,
    ) -> Mesh {
        let mut cm = CellMesh::<3>::new();
        let idx = |i: usize, j: usize, k: usize| -> u32 { ((k * (ny + 1) + j) * (nx + 1) + i) as u32 };
        for k in 0..=nz {
            for j in 0..=ny {
                for i in 0..=nx {
                    cm.points.push([
                        lx * (i as f64 / nx as f64),
                        ly * (j as f64 / ny as f64),
                        lz * (k as f64 / nz as f64),
                    ]);
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let dom = domain_fn(i, j, k);
                    cm.push_cell(
                        CellType::Hex,
                        &[
                            idx(i, j, k),
                            idx(i + 1, j, k),
                            idx(i + 1, j + 1, k),
                            idx(i, j + 1, k),
                            idx(i, j, k + 1),
                            idx(i + 1, j, k + 1),
                            idx(i + 1, j + 1, k + 1),
                            idx(i, j + 1, k + 1),
                        ],
                        dom,
                    );
                }
            }
        }
        for k in 0..nz {
            for j in 0..ny {
                cm.push_facet(&[idx(0, j, k), idx(0, j, k + 1), idx(0, j + 1, k + 1), idx(0, j + 1, k)], 1);
                cm.push_facet(&[idx(nx, j, k), idx(nx, j + 1, k), idx(nx, j + 1, k + 1), idx(nx, j, k + 1)], 2);
            }
        }
        for k in 0..nz {
            for i in 0..nx {
                cm.push_facet(&[idx(i, 0, k), idx(i + 1, 0, k), idx(i + 1, 0, k + 1), idx(i, 0, k + 1)], 3);
                cm.push_facet(&[idx(i, ny, k), idx(i, ny, k + 1), idx(i + 1, ny, k + 1), idx(i + 1, ny, k)], 4);
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                cm.push_facet(&[idx(i, j, 0), idx(i, j + 1, 0), idx(i + 1, j + 1, 0), idx(i + 1, j, 0)], 5);
                cm.push_facet(&[idx(i, j, nz), idx(i + 1, j, nz), idx(i + 1, j + 1, nz), idx(i, j + 1, nz)], 6);
            }
        }
        Mesh::D3(cm)
    }

    fn iso_materials(e: f64, nu: f64, rho: f64) -> Materials {
        let mut mat = Materials::default();
        mat.set(1, "E", e);
        mat.set(1, "nu", nu);
        mat.set(1, "rho", rho);
        mat
    }

    fn si_cubic_materials() -> Materials {
        let mut mat = Materials::default();
        mat.set(1, "rho", 2329.0);
        mat.aniso.insert(
            1,
            Anisotropy {
                stiffness: Some(Stiffness::Cubic { c11: 165.7e9, c12: 63.9e9, c44: 79.6e9 }),
                ..Default::default()
            },
        );
        mat
    }

    fn exact_box_modes(lx: f64, ly: f64, lz: f64, e_pa: f64, nu: f64, rho: f64, count: usize) -> Vec<f64> {
        let mu = e_pa / (2.0 * (1.0 + nu));
        let lam = e_pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        let c_l = ((lam + 2.0 * mu) / rho).sqrt();
        let c_t = (mu / rho).sqrt();
        let mut freqs = Vec::new();
        for nx in 0..=4usize {
            for ny in 0..=4usize {
                for nz in 0..=4usize {
                    let active = usize::from(nx > 0) + usize::from(ny > 0) + usize::from(nz > 0);
                    if active == 0 {
                        continue;
                    }
                    let k_over_pi =
                        ((nx as f64 / lx).powi(2) + (ny as f64 / ly).powi(2) + (nz as f64 / lz).powi(2)).sqrt();
                    freqs.push(0.5 * c_l * k_over_pi);
                    for _ in 0..(active - 1) {
                        freqs.push(0.5 * c_t * k_over_pi);
                    }
                }
            }
        }
        freqs.sort_by(f64::total_cmp);
        freqs.truncate(count);
        freqs
    }

    fn assert_p2_consistency(res: &SolveResult, mixed: &MixedDiscretisation, is_complex: bool) {
        let p2_dm = MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Serendipity);
        let stride = mixed.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        for sol in &res.solutions {
            for f in &sol.fields {
                assert_eq!(f.sample_order, Some(2));
            }
            assert_eq!(sol.cell_fields.len(), 3);
            for (comp, ax) in ["x", "y", "z"].iter().enumerate() {
                let cf = &sol.cell_fields[comp];
                assert_eq!(cf.name, format!("u{ax}"));
                assert_eq!(cf.sample_order, Some(2));
                assert_eq!(cf.nloc, stride);
                assert_eq!(cf.re.len(), mixed.n_cells() * stride);
                if is_complex {
                    assert_eq!(cf.im.len(), mixed.n_cells() * stride);
                    let re_f = sol.fields.iter().find(|f| f.name == format!("Re u{ax}")).unwrap();
                    for c_idx in 0..mixed.n_cells() {
                        for (a, &gd) in p2_dm.cell_dofs(c_idx).iter().enumerate() {
                            let cv = cf.re[c_idx * stride + a];
                            assert!(
                                (cv - re_f.values[gd]).abs() < 1e-11,
                                "complex cell/nodal mismatch at cell {c_idx} node {a}: {cv} vs {}",
                                re_f.values[gd]
                            );
                        }
                    }
                } else {
                    assert!(cf.im.is_empty());
                    let u_f = sol.fields.iter().find(|f| f.name == "u").unwrap();
                    for c_idx in 0..mixed.n_cells() {
                        for (a, &gd) in p2_dm.cell_dofs(c_idx).iter().enumerate() {
                            let cv = cf.re[c_idx * stride + a];
                            let nv = u_f.values[gd * 3 + comp];
                            assert!(
                                (cv - nv).abs() < 1e-11,
                                "real cell/nodal mismatch at cell {c_idx} node {a} comp {comp}: {cv} vs {nv}"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn order4_box_matches_order2_and_exact_isotropic_and_anisotropic() {
        let (lx, ly, lz) = (1.0e-6, 0.85e-6, 0.70e-6);
        let (e_pa, nu, rho) = (169.0e9, 0.28, 2329.0);
        let mesh = hex_box_mesh(2, 2, 2, lx, ly, lz, |_, _, _| 1);
        let prepared = PreparedMesh::from_mesh(mesh);
        let mixed = prepared.check_and_mixed().unwrap();
        let exact = exact_box_modes(lx, ly, lz, e_pa, nu, rho, 5);

        let sym_bcs = vec![Bc {
            labels: vec![1, 2, 3, 4, 5, 6],
            kind: BcKind::Symmetry { parity: crate::problem::SymmetryParity::Even },
        }];

        let mut p2 = Problem::new(Study::Eigenfrequency { n_modes: 5, f_search: 0.0 }, 2);
        p2.materials = iso_materials(e_pa, nu, rho);
        p2.bcs = sym_bcs.clone();
        let r2 = run_prepared(&prepared, &p2, &Progress::new()).unwrap();

        let mut p4 = p2.clone();
        p4.order = 4;
        let r4 = run_prepared(&prepared, &p4, &Progress::new()).unwrap();
        assert_eq!(r4.order, 4);
        assert_eq!(r4.dim, 3);
        assert_eq!(r4.solutions.len(), 5);

        for (j, &f_ex) in exact.iter().enumerate() {
            let f2 = r2.solutions[j].value.unwrap();
            let f4 = r4.solutions[j].value.unwrap();
            let err2 = (f2 - f_ex).abs() / f_ex;
            let err4 = (f4 - f_ex).abs() / f_ex;
            assert!(err4 < 1e-4, "mode {} p4 err={err4:e} (f4={f4}, f_ex={f_ex})", j + 1);
            assert!(err4 <= err2 + 1e-12, "mode {} expected p4 ({err4:e}) <= p2 ({err2:e})", j + 1);
            let sum_share = r4.scalar(&format!("x share {}", j + 1)).unwrap()
                + r4.scalar(&format!("y share {}", j + 1)).unwrap()
                + r4.scalar(&format!("z share {}", j + 1)).unwrap();
            assert!((sum_share - 1.0).abs() < 1e-10, "share sum = {sum_share}");
        }

        let hp = HpModalData::of(&r4).expect("hp_modes payload present");
        assert_eq!(hp.space, HpFieldSpace::H1);
        assert_eq!(hp.order, 4);
        assert_eq!(hp.n_comp, 3);
        assert!(hp.vkey.is_empty());
        let dm = hp.reconstruct_dof_map(&mixed);
        assert_eq!(r4.dofs, 3 * dm.n_dofs);
        assert_eq!(hp.solutions.len(), 5);
        for sol in &hp.solutions {
            assert_eq!(sol.re.len(), 3 * dm.n_dofs);
            assert!(sol.im.is_empty());
        }
        assert_p2_consistency(&r4, &mixed, false);

        // Anisotropic silicon cantilever (fixed -x face) at order 2 vs order 4.
        let mut a2 = Problem::new(Study::Eigenfrequency { n_modes: 3, f_search: 0.0 }, 2);
        a2.materials = si_cubic_materials();
        a2.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
        let ra2 = run_prepared(&prepared, &a2, &Progress::new()).unwrap();
        let mut a4 = a2.clone();
        a4.order = 4;
        let ra4 = run_prepared(&prepared, &a4, &Progress::new()).unwrap();
        for j in 0..3 {
            let f2 = ra2.solutions[j].value.unwrap();
            let f4 = ra4.solutions[j].value.unwrap();
            let rel = (f4 - f2).abs() / f2;
            assert!(rel < 0.03, "aniso mode {} f2={f2} f4={f4} rel={rel}", j + 1);
            assert!(f4 <= f2 * (1.0 + 1e-10), "variational bound violated: f4={f4} > f2={f2}");
        }
        assert_p2_consistency(&ra4, &mixed, false);
    }

    #[test]
    fn order4_periodic_bloch_phase_matches_order2_and_exact_wave() {
        let (lx, ly, lz) = (1.0e-6, 0.4e-6, 0.4e-6);
        let (e_pa, nu, rho) = (169.0e9, 0.28, 2329.0);
        let phase = 0.6;
        let mesh = hex_box_mesh(2, 1, 1, lx, ly, lz, |_, _, _| 1);
        let prepared = PreparedMesh::from_mesh(mesh);
        let mixed = prepared.check_and_mixed().unwrap();

        let make_spec = |order: usize| {
            let mut p = Problem::new(Study::Eigenfrequency { n_modes: 3, f_search: 0.0 }, order);
            p.materials = iso_materials(e_pa, nu, rho);
            p.bcs = vec![Bc {
                labels: vec![3, 4, 5, 6],
                kind: BcKind::Symmetry { parity: crate::problem::SymmetryParity::Even },
            }];
            p.periodic = vec![Periodic { source: vec![1], dest: vec![2], phase }];
            p
        };

        let r2 = run_prepared(&prepared, &make_spec(2), &Progress::new()).unwrap();
        let r4 = run_prepared(&prepared, &make_spec(4), &Progress::new()).unwrap();
        assert_eq!(r4.order, 4);
        assert_eq!(r4.solutions.len(), 3);

        // With Even symmetry (u_n = 0) on ±y and ±z, the lowest mode is the exact pure
        // longitudinal Bloch wave at k_x = phase / lx, and the next two modes are exact
        // divergence-free duct transverse waves with (k_x, pi/ly, 0) and (k_x, 0, pi/lz).
        let mu = e_pa / (2.0 * (1.0 + nu));
        let lam = e_pa * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
        let c_t = (mu / rho).sqrt();
        let c_l = ((lam + 2.0 * mu) / rho).sqrt();
        let k_x = phase / lx;
        let f_l_ex = c_l * k_x / (2.0 * PI);
        let f_t_duct = c_t * (k_x * k_x + (PI / ly).powi(2)).sqrt() / (2.0 * PI);
        let exact = [f_l_ex, f_t_duct, f_t_duct];

        let f4_0 = r4.solutions[0].value.unwrap();
        assert!((f4_0 - f_l_ex).abs() / f_l_ex < 1e-6, "mode 1 f4={f4_0} vs exact f_l={f_l_ex}");
        assert!(r4.scalar("x share 1").unwrap() > 0.999);
        assert!((f4_0 - r2.solutions[0].value.unwrap()).abs() / f_l_ex < 1e-4);
        for (j, &f_ex) in exact.iter().enumerate() {
            let f2 = r2.solutions[j].value.unwrap();
            let f4 = r4.solutions[j].value.unwrap();
            let err2 = (f2 - f_ex).abs() / f_ex;
            let err4 = (f4 - f_ex).abs() / f_ex;
            assert!(err4 < 1e-3, "bloch mode {} f4={f4} f_ex={f_ex} err4={err4:e}", j + 1);
            assert!(err4 <= err2 + 1e-12, "bloch mode {} expected err4 ({err4:e}) <= err2 ({err2:e})", j + 1);
            assert!(f4 <= f2 * (1.0 + 1e-10), "bloch mode {} variational f4={f4} > f2={f2}", j + 1);
            let sum_share = r4.scalar(&format!("x share {}", j + 1)).unwrap()
                + r4.scalar(&format!("y share {}", j + 1)).unwrap()
                + r4.scalar(&format!("z share {}", j + 1)).unwrap();
            assert!((sum_share - 1.0).abs() < 1e-10);
        }

        let hp = HpModalData::of(&r4).expect("hp_modes payload present");
        assert!(!hp.vkey.is_empty());
        let dm = hp.reconstruct_dof_map(&mixed);
        assert_eq!(r4.dofs, 3 * dm.n_dofs);
        for sol in &hp.solutions {
            assert_eq!(sol.re.len(), 3 * dm.n_dofs);
            assert_eq!(sol.im.len(), 3 * dm.n_dofs);
            assert!(sol.im.iter().any(|v| v.abs() > 1e-6));
        }
        assert_p2_consistency(&r4, &mixed, true);
    }

    #[test]
    fn order4_inactive_domain_skips_inactive_cells() {
        let mesh = hex_box_mesh(2, 1, 1, 2.0e-6, 0.5e-6, 0.5e-6, |ix, _, _| if ix == 0 { 1 } else { 2 });
        let prepared = PreparedMesh::from_mesh(mesh);
        let mixed = prepared.check_and_mixed().unwrap();
        let mut p = Problem::new(Study::Eigenfrequency { n_modes: 2, f_search: 0.0 }, 4);
        p.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p.inactive = vec![2];
        p.bcs = vec![Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } }];
        let res = run_prepared(&prepared, &p, &Progress::new()).unwrap();
        assert_eq!(res.solutions.len(), 2);
        let hp = HpModalData::of(&res).unwrap();
        let dm = hp.reconstruct_dof_map(&mixed);
        let mut touched = vec![false; dm.n_dofs];
        for c_idx in 0..mixed.n_cells() {
            if mixed.cell_labels[c_idx] == 1 {
                for &d_s in dm.cell_dofs(c_idx) {
                    touched[d_s] = true;
                }
            }
        }
        for (d_s, &is_t) in touched.iter().enumerate() {
            if !is_t {
                for comp in 0..3 {
                    assert_eq!(hp.solutions[0].re[3 * d_s + comp], 0.0);
                }
            }
        }
    }

    #[test]
    fn rejects_unsupported_hp_studies_and_features() {
        let mesh3 = hex_box_mesh(1, 1, 1, 1.0e-6, 1.0e-6, 1.0e-6, |_, _, _| 1);
        let prep3 = PreparedMesh::from_mesh(mesh3);

        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        cm2.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
        let prep2 = PreparedMesh::from_mesh(Mesh::D2(cm2));

        let make_spec = |order: u8, study: &str| ProblemSpec {
            physics: "sms".into(),
            study: StudySpec { kind: study.into(), params: serde_json::Value::Null },
            order,
            ..Default::default()
        };

        // 2D sms at order 4
        assert!(matches!(Sms.validate_prepared(&make_spec(4, "eigenfrequency"), &prep2), Err(Error::Unsupported(_))));
        // 3D static at order 4 passes validate_prepared; driven remains unsupported
        assert!(Sms.validate_prepared(&make_spec(4, "static"), &prep3).is_ok());
        assert!(matches!(Sms.validate_prepared(&make_spec(4, "driven"), &prep3), Err(Error::Unsupported(_))));
        // order 9 on 3D eigenfrequency
        assert!(matches!(Sms.validate_prepared(&make_spec(9, "eigenfrequency"), &prep3), Err(Error::Unsupported(_))));
        // valid order 4 3D eigenfrequency passes validate_prepared
        assert!(Sms.validate_prepared(&make_spec(4, "eigenfrequency"), &prep3).is_ok());

        // prestress at order 4 rejected in run_prepared
        let mut p_pre = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 4);
        p_pre.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p_pre.prestress = true;
        assert!(matches!(run_prepared(&prep3, &p_pre, &Progress::new()), Err(Error::Unsupported(_))));

        // pml at order 4 rejected in run_prepared
        let mut p_pml = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 4);
        p_pml.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p_pml.materials.pml.insert(1, Pml::auto_cartesian(PmlDir::Off, PmlDir::Off, PmlDir::Plus));
        assert!(matches!(run_prepared(&prep3, &p_pml, &Progress::new()), Err(Error::Unsupported(_))));

        // pinned, low-reflecting, and structural loss at order 4 rejected in run_prepared
        let mut p_pin = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 4);
        p_pin.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p_pin.bcs = vec![Bc { labels: vec![1], kind: BcKind::Pinned }];
        assert!(matches!(run_prepared(&prep3, &p_pin, &Progress::new()), Err(Error::Unsupported(_))));

        let mut p_lrb = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 1.0e9 }, 4);
        p_lrb.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p_lrb.bcs = vec![Bc { labels: vec![1], kind: BcKind::LowReflecting }];
        assert!(matches!(run_prepared(&prep3, &p_lrb, &Progress::new()), Err(Error::Unsupported(_))));

        let mut p_loss = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 4);
        p_loss.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p_loss.materials.set(1, "eta_s", 1e-3);
        assert!(matches!(run_prepared(&prep3, &p_loss, &Progress::new()), Err(Error::Unsupported(_))));

        // static at order 4 with unsupported options returns Unsupported; missing fixed BC returns an error
        let mut p_stat = Problem::new(Study::Static, 4);
        p_stat.materials = iso_materials(169.0e9, 0.28, 2329.0);
        let err_nofix = run_prepared(&prep3, &p_stat, &Progress::new()).expect_err("missing fixed BC must fail");
        assert!(err_nofix.to_string().contains("needs a fixed boundary"), "unexpected error: {err_nofix}");
        let mut p_stat_rbr = p_stat.clone();
        p_stat_rbr.rigid_body_removal = true;
        assert!(matches!(run_prepared(&prep3, &p_stat_rbr, &Progress::new()), Err(Error::Unsupported(_))));
        let mut p_stat_pml = p_stat.clone();
        p_stat_pml.materials.pml.insert(1, Pml::auto_cartesian(PmlDir::Off, PmlDir::Off, PmlDir::Plus));
        assert!(matches!(run_prepared(&prep3, &p_stat_pml, &Progress::new()), Err(Error::Unsupported(_))));
        let mut p_stat_ie = p_stat.clone();
        p_stat_ie.infinite_elements.insert(
            1,
            crate::problem::InfiniteElement {
                pml: Pml::auto_cartesian(PmlDir::Plus, PmlDir::Off, PmlDir::Off),
                ..Default::default()
            },
        );
        assert!(matches!(run_prepared(&prep3, &p_stat_ie, &Progress::new()), Err(Error::Unsupported(_))));
        let mut p_stat_pin = p_stat.clone();
        p_stat_pin.bcs = vec![Bc { labels: vec![1], kind: BcKind::Pinned }];
        assert!(matches!(run_prepared(&prep3, &p_stat_pin, &Progress::new()), Err(Error::Unsupported(_))));
        let mut p_stat_lrb = p_stat.clone();
        p_stat_lrb.bcs = vec![Bc { labels: vec![1], kind: BcKind::LowReflecting }];
        assert!(matches!(run_prepared(&prep3, &p_stat_lrb, &Progress::new()), Err(Error::Unsupported(_))));
        let mut p_stat_phase = p_stat.clone();
        p_stat_phase.periodic = vec![Periodic { source: vec![1], dest: vec![2], phase: 0.5 }];
        assert!(matches!(run_prepared(&prep3, &p_stat_phase, &Progress::new()), Err(Error::Unsupported(_))));

        // check generalized plane rejected at order 4
        let mut p_gen = Problem::new(Study::Eigenfrequency { n_modes: 1, f_search: 0.0 }, 4);
        p_gen.materials = iso_materials(169.0e9, 0.28, 2329.0);
        p_gen.plane = Plane::Generalized;
        assert!(matches!(run_prepared(&prep3, &p_gen, &Progress::new()), Err(Error::Unsupported(_))));

        // driven via run_prepared returns Unsupported
        let mut p_drv = Problem::new(
            Study::Driven {
                f_min: 1.0e9,
                f_max: 2.0e9,
                n_points: 2,
                freqs_hz: Some(vec![1.0e9, 2.0e9]),
                prom_tol: None,
                max_hdm_solves: 10,
                strict_prom_tol: false,
                seed_freqs_hz: Vec::new(),
                solver: "auto".into(),
                blr_tol: 1e-8,
                sweep_mode: "auto".into(),
                aaa_tol: 1e-6,
            },
            4,
        );
        p_drv.materials = iso_materials(169.0e9, 0.28, 2329.0);
        assert!(matches!(run_prepared(&prep3, &p_drv, &Progress::new()), Err(Error::Unsupported(_))));
    }

    #[test]
    fn facet_traction_integration_exact_on_tet_prism_hex_straight_and_curved() {
        use crate::problem::{Bc, TractionComp};
        use femcore::fem_mixed::eval_facet_jacobian;
        use femcore::mesh::cells::CellMesh;

        let check_cell_faces = |name: &str, cm: CellMesh<3>, curved: bool| {
            let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
            let order = 4u8;
            let dof_map = HpDofMap::uniform(&mixed, HpSpace::H1, order);
            let n = 3 * dof_map.n_dofs;
            let exprs = [
                ("1", TractionComp::Const(1.0)),
                ("x", TractionComp::Expr("x".into())),
                ("x2", TractionComp::Expr("x*x + 0.5*y*z".into())),
            ];
            for fc in 0..mixed.n_facets() {
                let lbl = mixed.facet_labels[fc];
                let ft = mixed.facet_type(fc);
                let ref_deg = if curved { 24 } else { 14 };
                let ref_ct = match ft {
                    FacetType::Tri3 => CellType::Tri,
                    FacetType::Quad4 => CellType::Quad,
                    FacetType::Edge2 => unreachable!(),
                };
                let ref_rule = hp_quad_rule(ref_ct, ref_deg);
                for (ename, tcomp) in &exprs {
                    let mut p = Problem::new(Study::Static, order as usize);
                    p.bcs = vec![Bc {
                        labels: vec![lbl],
                        kind: BcKind::LoadExpr([tcomp.clone(), TractionComp::Const(0.0), TractionComp::Const(0.0)]),
                    }];
                    let mut f = vec![0.0; n];
                    add_load_bcs_hp(&mixed, &dof_map, order, &p, &mut f).unwrap();
                    // Vertex hat functions form a partition of unity on every facet, so the vertex force
                    // sum equals the exact integrated traction regardless of bubble contributions.
                    let sum_vertex_fx: f64 = (0..mixed.n_points()).map(|v| f[3 * v]).sum();
                    // Verify no traction leaks onto non-facet DOFs.
                    let face_dofs: BTreeSet<usize> = dof_map.facet_dofs(&mixed, fc).into_iter().collect();
                    for d in 0..dof_map.n_dofs {
                        if !face_dofs.contains(&d) {
                            assert!(
                                f[3 * d].abs() < 1e-13,
                                "{name} face {lbl} expr {ename}: leaked force {} onto non-face dof {d}",
                                f[3 * d]
                            );
                        }
                        assert_eq!(f[3 * d + 1], 0.0);
                        assert_eq!(f[3 * d + 2], 0.0);
                    }
                    // Reference integral via `eval_facet_jacobian` (total traction and every basis DOF).
                    let fv = mixed.facet(fc);
                    let parent_c = (0..mixed.n_cells())
                        .find(|&c| {
                            let cv = mixed.cell(c);
                            fv.iter().all(|v| cv.contains(v))
                        })
                        .unwrap();
                    let ct_parent = mixed.cell_type(parent_c);
                    let ord = dof_map.cell_orders(&mixed, parent_c);
                    let orient = dof_map.cell_orientation(parent_c);
                    let s_dofs = dof_map.cell_dofs(parent_c);
                    let mut ref_vals = vec![0.0; s_dofs.len()];
                    let mut ref_grads = vec![[0.0; 3]; s_dofs.len()];
                    let mut f_ref = vec![0.0; n];
                    let mut exact = 0.0_f64;
                    for (uv, &w) in ref_rule.pts.iter().zip(&ref_rule.w) {
                        let (x3, ds, _) = eval_facet_jacobian(&mixed, fc, &[uv[0], uv[1]]);
                        let val = match *ename {
                            "1" => 1.0,
                            "x" => x3[0],
                            "x2" => x3[0] * x3[0] + 0.5 * x3[1] * x3[2],
                            _ => unreachable!(),
                        };
                        exact += w * ds * val;
                        let xi = facet_vertices_to_cell_ref(&mixed, parent_c, fv, [uv[0], uv[1]]).unwrap();
                        eval_h1_into(ct_parent, &ord, orient, xi, &mut ref_vals, &mut ref_grads);
                        for (b, &d_s) in s_dofs.iter().enumerate() {
                            f_ref[3 * d_s] += w * ds * val * ref_vals[b];
                        }
                    }
                    let tol_base = if curved { 1e-11 } else { 1e-12 };
                    let tol = tol_base * exact.abs().max(1.0);
                    assert!(
                        (sum_vertex_fx - exact).abs() < tol,
                        "{name} face {lbl} expr {ename}: sum_vertex_fx={sum_vertex_fx:.15e} vs exact={exact:.15e}"
                    );
                    for &d_s in &face_dofs {
                        let dtol = tol_base * f_ref[3 * d_s].abs().max(1.0);
                        assert!(
                            (f[3 * d_s] - f_ref[3 * d_s]).abs() < dtol,
                            "{name} face {lbl} expr {ename} dof {d_s}: got={:.15e} vs ref={:.15e}",
                            f[3 * d_s],
                            f_ref[3 * d_s]
                        );
                    }
                }
            }
        };

        // Single Tet (straight)
        let mut tet = CellMesh::<3>::new();
        tet.points = vec![[0.0, 0.0, 0.0], [1.2, 0.1, 0.0], [0.2, 1.1, 0.0], [0.1, 0.2, 1.3]];
        tet.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        for (i, lf) in femcore::mesh::mixed::TET_TRI_FACES.iter().enumerate() {
            tet.push_facet(&[lf[0] as u32, lf[1] as u32, lf[2] as u32], (i + 1) as i32);
        }
        check_cell_faces("tet_straight", tet, false);

        // Single Prism (straight, tilted)
        let mut prism = CellMesh::<3>::new();
        prism.points =
            vec![[0.0, 0.0, 0.0], [1.1, 0.1, 0.0], [0.1, 0.9, 0.1], [0.1, 0.0, 1.4], [1.2, 0.2, 1.3], [0.2, 1.0, 1.5]];
        prism.push_cell(CellType::Prism, &[0, 1, 2, 3, 4, 5], 1);
        let mut lbl = 1i32;
        for lf in femcore::mesh::mixed::PRISM_TRI_FACES {
            prism.push_facet(&[lf[0] as u32, lf[1] as u32, lf[2] as u32], lbl);
            lbl += 1;
        }
        for lq in femcore::mesh::mixed::PRISM_QUAD_FACES {
            prism.push_facet(&[lq[0] as u32, lq[1] as u32, lq[2] as u32, lq[3] as u32], lbl);
            lbl += 1;
        }
        check_cell_faces("prism_straight", prism, false);

        // Single Hex (straight)
        let mut hex = CellMesh::<3>::new();
        hex.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.1, 0.9, 0.0],
            [0.0, 1.0, 0.0],
            [0.1, 0.0, 1.2],
            [1.1, 0.1, 1.1],
            [1.2, 1.0, 1.3],
            [0.1, 1.1, 1.2],
        ];
        hex.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        for (i, lq) in femcore::mesh::mixed::HEX_QUAD_FACES.iter().enumerate() {
            hex.push_facet(&[lq[0] as u32, lq[1] as u32, lq[2] as u32, lq[3] as u32], (i + 1) as i32);
        }
        check_cell_faces("hex_straight", hex.clone(), false);

        // Curved Hex (bowed mid-edge nodes on face +z and +x, sorted by vertex pair)
        hex.edge_nodes.push(([1, 5], [1.18, 0.05, 0.55]));
        hex.edge_nodes.push(([4, 5], [0.6, 0.05, 1.30]));
        hex.edge_nodes.push(([5, 6], [1.22, 0.55, 1.35]));
        check_cell_faces("hex_curved", hex, true);

        // Curved Tet (bowed slanted face edge)
        let mut tet_c = CellMesh::<3>::new();
        tet_c.points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        tet_c.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        for (i, lf) in femcore::mesh::mixed::TET_TRI_FACES.iter().enumerate() {
            tet_c.push_facet(&[lf[0] as u32, lf[1] as u32, lf[2] as u32], (i + 1) as i32);
        }
        tet_c.edge_nodes.push(([1, 2], [0.62, 0.62, 0.0]));
        tet_c.edge_nodes.push(([2, 3], [0.0, 0.58, 0.58]));
        check_cell_faces("tet_curved", tet_c, true);
    }

    #[test]
    fn static_prescribed_fixed_and_thermal_expansion_and_pmg_parity() {
        let (lx, ly, lz) = (1.0e-6, 0.5e-6, 0.4e-6);
        let (e_pa, nu, rho) = (169.0e9, 0.28, 2329.0);
        let alpha = 2.6e-6;
        let mesh = hex_box_mesh(2, 2, 1, lx, ly, lz, |_, _, _| 1);
        let prep = PreparedMesh::from_mesh(mesh);
        let mixed = prep.check_and_mixed().unwrap();

        // 1. Non-zero prescribed Fixed displacement (uniaxial stretch, roller/even symmetry sides).
        let delta = 1.5e-9;
        let mut p_disp = Problem::new(Study::Static, 3);
        p_disp.materials = iso_materials(e_pa, nu, rho);
        p_disp.bcs = vec![
            Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true, false, false], values: [0.0; 3] } },
            Bc { labels: vec![3], kind: BcKind::Fixed { fixed: [false, true, false], values: [0.0; 3] } },
            Bc { labels: vec![5], kind: BcKind::Fixed { fixed: [false, false, true], values: [0.0; 3] } },
            Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [true, false, false], values: [delta, 0.0, 0.0] } },
        ];
        let r_disp = run_prepared(&prep, &p_disp, &Progress::new()).unwrap();
        assert_eq!(r_disp.order, 3);
        assert_eq!(r_disp.study, "static");
        assert_eq!(r_disp.solutions[0].label, "static");
        let eps_xx = delta / lx;
        let sig_ex = e_pa * eps_xx;
        let umax_ex = (delta * delta + (nu * eps_xx * ly).powi(2) + (nu * eps_xx * lz).powi(2)).sqrt();
        assert!((r_disp.scalar("max |u| (m)").unwrap() - umax_ex).abs() / umax_ex < 1e-12);
        assert!((r_disp.scalar("max von Mises (Pa)").unwrap() - sig_ex).abs() / sig_ex < 1e-12);

        // Verify exact constant prescribed rigid translation produces zero stress.
        let mut p_rig = Problem::new(Study::Static, 4);
        p_rig.materials = iso_materials(e_pa, nu, rho);
        let shift = [2.0e-9, -1.0e-9, 0.5e-9];
        p_rig.bcs = vec![
            Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: shift } },
            Bc { labels: vec![2], kind: BcKind::Fixed { fixed: [true; 3], values: shift } },
        ];
        let r_rig = run_prepared(&prep, &p_rig, &Progress::new()).unwrap();
        assert!(r_rig.scalar("max von Mises (Pa)").unwrap() < 1e-3);
        let shift_norm = (shift[0] * shift[0] + shift[1] * shift[1] + shift[2] * shift[2]).sqrt();
        assert!((r_rig.scalar("max |u| (m)").unwrap() - shift_norm).abs() / shift_norm < 1e-12);

        // 2. Uniform thermal expansion: zero stress and exact dL = alpha * L * dT.
        let dt = 100.0;
        let mut p_th = Problem::new(Study::Static, 3);
        p_th.materials = iso_materials(e_pa, nu, rho);
        p_th.materials.set(1, "alpha", alpha);
        p_th.thermal = Some(crate::problem::ThermalExpansion {
            source: crate::problem::ThermalSource::Uniform(293.15 + dt),
            t_ref: 293.15,
        });
        p_th.bcs =
            vec![Bc { labels: vec![1, 3, 5], kind: BcKind::Symmetry { parity: crate::problem::SymmetryParity::Even } }];
        let r_th = run_prepared(&prep, &p_th, &Progress::new()).unwrap();
        let umax_th = alpha * dt * (lx * lx + ly * ly + lz * lz).sqrt();
        assert!((r_th.scalar("max |u| (m)").unwrap() - umax_th).abs() / umax_th < 1e-12);
        assert!(r_th.scalar("max von Mises (Pa)").unwrap() < 1e-3);

        // Imported vertex-nodal and hp-nodal uniform temperature match exactly.
        let mut p_imp_v = p_th.clone();
        p_imp_v.thermal = Some(crate::problem::ThermalExpansion {
            source: crate::problem::ThermalSource::Imported(vec![293.15 + dt; mixed.n_points()]),
            t_ref: 293.15,
        });
        let r_imp_v = run_prepared(&prep, &p_imp_v, &Progress::new()).unwrap();
        assert!((r_imp_v.scalar("max |u| (m)").unwrap() - umax_th).abs() / umax_th < 1e-12);
        assert!(r_imp_v.scalar("max von Mises (Pa)").unwrap() < 1e-3);

        // 3. p-MG PCG vs Direct Cholesky static parity at p = 4.
        let mut p_dir = Problem::new(Study::Static, 4);
        p_dir.materials = iso_materials(e_pa, nu, rho);
        p_dir.solver = LinearSolver::Direct;
        p_dir.bcs = vec![
            Bc { labels: vec![1], kind: BcKind::Fixed { fixed: [true; 3], values: [0.0; 3] } },
            Bc { labels: vec![2], kind: BcKind::Load([0.0, 0.0, -1.0e6]) },
        ];
        let mut p_it = p_dir.clone();
        p_it.solver = LinearSolver::Iterative;

        let r_dir = run_prepared(&prep, &p_dir, &Progress::new()).unwrap();
        let r_it = run_prepared(&prep, &p_it, &Progress::new()).unwrap();
        assert_eq!(r_it.diagnostics.as_ref().unwrap().solver_kind, "pmg_pcg");
        let u_dir = &HpModalData::of(&r_dir).unwrap().solutions[0].re;
        let u_it = &HpModalData::of(&r_it).unwrap().solutions[0].re;
        let norm_dir = u_dir.iter().map(|v| v * v).sum::<f64>().sqrt();
        let diff = u_dir.iter().zip(u_it).map(|(a, b)| (a - b) * (a - b)).sum::<f64>().sqrt();
        assert!(diff / norm_dir < 1e-9, "p-MG vs direct rel_err={:e}", diff / norm_dir);
    }
}
