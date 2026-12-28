// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order (`p = 3..=8`) 3D linear solid mechanics eigenfrequency kernel backed by
//! `femcore::hp` hierarchical `H¹` basis functions, keeping order `<= 2` solver paths untouched.

use crate::problem::{BcKind, Plane, Problem, Study};
use femcore::fem_mixed::{lagrange_ref_nodes, LagrangeSpace, MixedLagrangeDofMap};
use femcore::hp::assemble::{assemble_h1_elastic_3d, assemble_h1_scalar_mass, free_dofs};
use femcore::hp::condense::{
    collect_cell_interior_blocks_from_free, collect_cell_interior_blocks_from_reduction, CondensedShiftedSolver,
};
use femcore::hp::dofmap::{hp_periodic_relations, hp_periodic_vkey, HpDofMap};
use femcore::hp::h1::eval_h1_into;
use femcore::hp::pmg::{ElasticPMultigrid, ShiftedElasticOp};
use femcore::hp::{h1_entity_counts, CellOrders, CellOrientation, HpOrderSpec, HpSpace};
use femcore::linalg::arnoldi_real::EigPairs;
use femcore::linalg::csr::{c, RCsr as Csr, C};
use femcore::linalg::direct::{Definiteness, ShiftedSolver};
use femcore::linalg::driver::{
    catching_cancel, eigs_near, eigs_near_mixed, eigs_near_with_solver, eigs_sym, eigs_sym_indefinite_mixed,
    eigs_sym_with_solver, CEigPairs, EigOpts, EigenOptions,
};
use femcore::linalg::linop::{LinearOperator, Preconditioner};
use femcore::linalg::lobpcg::{lobpcg, LobpcgError, LobpcgOptions, LobpcgReason};
use femcore::linalg::problem::Symmetry;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, MixedDiscretisation};
use femcore::periodic::Reduction;
use femcore::props::LinearSolver;
use nyx_physics::{
    CellField, Field, HpFieldSpace, HpModalData, HpModalSolution, Mesh, ModeScalarMeta, Scalar, Solution,
    SolveExtensions, SolveResult,
};
use std::collections::{BTreeSet, HashMap};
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
struct OrientKey {
    ct: CellType,
    edge_signs: [i8; 12],
    tri_perms: [u8; 4],
    quad_dihedrals: [u8; 6],
}

impl OrientKey {
    fn new(ct: CellType, orient: &CellOrientation) -> Self {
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

    fn orientation(&self) -> CellOrientation {
        CellOrientation { edge_signs: self.edge_signs, tri_perms: self.tri_perms, quad_dihedrals: self.quad_dihedrals }
    }
}

struct P2EvalTable {
    n_p2: usize,
    nloc_hp: usize,
    /// Row-major `[p2_node * nloc_hp + hp_local_dof]`.
    vals: Vec<f64>,
}

struct P2PlotSampler {
    cell_slots: Vec<usize>,
    tables: Vec<P2EvalTable>,
    p2_dm: MixedLagrangeDofMap,
    stride: usize,
    active_cell: Vec<bool>,
}

impl P2PlotSampler {
    fn new(mixed: &MixedDiscretisation, hp_dm: &HpDofMap, order: u8, inactive: &[i32]) -> Self {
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
                let mut grad_scratch = vec![[0.0; 3]; nloc_hp];
                for (q, &xi) in ref_nodes.iter().enumerate() {
                    let s = q * nloc_hp;
                    eval_h1_into(ct, &ord, &orient, xi, &mut vals[s..s + nloc_hp], &mut grad_scratch);
                }
                let id = tables.len();
                tables.push(P2EvalTable { n_p2, nloc_hp, vals });
                id
            });
            cell_slots.push(slot);
            active_cell.push(!inactive.contains(&mixed.cell_labels[c]));
        }

        Self { cell_slots, tables, p2_dm, stride, active_cell }
    }

    fn avg_to_p2_nodal(&self, cell_arr: &[f64]) -> Vec<f64> {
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
}

fn push_interleaved_shares_real(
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
        // 3D static and driven at order 4
        assert!(matches!(Sms.validate_prepared(&make_spec(4, "static"), &prep3), Err(Error::Unsupported(_))));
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

        // driven and static via run_prepared return Unsupported
        let mut p_stat = Problem::new(Study::Static, 4);
        p_stat.materials = iso_materials(169.0e9, 0.28, 2329.0);
        assert!(matches!(run_prepared(&prep3, &p_stat, &Progress::new()), Err(Error::Unsupported(_))));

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
}
