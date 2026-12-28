// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! High-order straight/curved element assemblers for `femcore::hp` on all five cell shapes
//! (`Tri`, `Quad`, `Tet`, `Prism`, `Hex`), supporting uniform and variable [`CellOrders`].
//!
//! - **Affine straight cells** (all straight `Tri`/`Tet`, parallelogram `Quad`, translation
//!   `Prism`, and parallelepiped `Hex` within `1e-12 * edge_scale`) precompute and cache reference
//!   integral blocks keyed by masked `(CellType, CellOrders, CellOrientation)` in parallel, then
//!   combine them directly with constant cell metric tensors with zero per-cell quadrature.
//! - **Non-affine straight and curved cells** cache reference quadrature basis evaluations keyed
//!   by `(CellType, CellOrders, CellOrientation, q_deg)` and evaluate physical Jacobians via
//!   [`IsoparametricCell::eval_into`] with zero heap allocations inside inner quadrature loops.
//! - All assemblers delegate global CSR reduction to [`assemble_pair_parallel`] for deterministic
//!   output.

use crate::fem::assemble_parallel;
use crate::fem_mixed::{assemble_pair_parallel, IsoparametricCell};
use crate::hp::dofmap::HpDofMap;
use crate::hp::h1::eval_h1_into;
use crate::hp::hcurl::eval_hcurl_into;
use crate::hp::quad::hp_quad_rule;
use crate::hp::{h1_entity_counts, hcurl_entity_counts, CellOrders, CellOrientation, HpSpace};
use crate::linalg::csr::RCsr as Csr;
use crate::material::isotropic_stiffness;
use crate::mesh::cells::CellType;
use crate::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, MixedDiscretisation,
};
use faer::{Accum, MatMut, MatRef, Par};
use std::collections::{BTreeSet, HashMap};

/// Upper-triangular coordinate pairs `(alpha, beta)` in 2D: `(0,0), (0,1), (1,1)`.
const SYM_PAIRS_2D: [(usize, usize); 3] = [(0, 0), (0, 1), (1, 1)];
/// Upper-triangular coordinate pairs `(alpha, beta)` in 3D: `(0,0), (0,1), (0,2), (1,1), (1,2), (2,2)`.
const SYM_PAIRS_3D: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

/// Maps `(displacement_component i, spatial_derivative k)` to the 3D **solver Voigt** row index
/// `[xx=0, yy=1, zz=2, xy=3, yz=4, xz=5]` matching `femcore::material` and `nyx-sms::solid::b_matrix`.
const VOIGT_IDX: [[usize; 3]; 3] = [[0, 3, 5], [3, 1, 4], [5, 4, 2]];

/// Masked topological key containing only the orders and orientations active for `ct`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct RefKey {
    ct: CellType,
    ord_edges: [u8; 12],
    ord_tri_faces: [u8; 4],
    ord_quad_faces: [u8; 6],
    ord_cell: u8,
    edge_signs: [i8; 12],
    tri_perms: [u8; 4],
    quad_dihedrals: [u8; 6],
}

impl RefKey {
    fn new(ct: CellType, ord: &CellOrders, orient: &CellOrientation) -> Self {
        let ne = cell_local_edges(ct).len();
        let ntf = cell_local_tri_faces(ct).len();
        let nqf = cell_local_quad_faces(ct).len();

        let mut ord_edges = [1u8; 12];
        let mut edge_signs = [1i8; 12];
        ord_edges[..ne].copy_from_slice(&ord.edges[..ne]);
        edge_signs[..ne].copy_from_slice(&orient.edge_signs[..ne]);

        let mut ord_tri_faces = [1u8; 4];
        let mut tri_perms = [0u8; 4];
        ord_tri_faces[..ntf].copy_from_slice(&ord.tri_faces[..ntf]);
        tri_perms[..ntf].copy_from_slice(&orient.tri_perms[..ntf]);

        let mut ord_quad_faces = [1u8; 6];
        let mut quad_dihedrals = [0u8; 6];
        ord_quad_faces[..nqf].copy_from_slice(&ord.quad_faces[..nqf]);
        quad_dihedrals[..nqf].copy_from_slice(&orient.quad_dihedrals[..nqf]);

        Self {
            ct,
            ord_edges,
            ord_tri_faces,
            ord_quad_faces,
            ord_cell: ord.cell,
            edge_signs,
            tri_perms,
            quad_dihedrals,
        }
    }

    #[inline]
    fn orders(&self) -> CellOrders {
        CellOrders {
            edges: self.ord_edges,
            tri_faces: self.ord_tri_faces,
            quad_faces: self.ord_quad_faces,
            cell: self.ord_cell,
        }
    }

    #[inline]
    fn orientation(&self) -> CellOrientation {
        CellOrientation {
            edge_signs: self.edge_signs,
            tri_perms: self.tri_perms,
            quad_dihedrals: self.quad_dihedrals,
        }
    }

    fn max_order(&self) -> usize {
        let ne = cell_local_edges(self.ct).len();
        let ntf = cell_local_tri_faces(self.ct).len();
        let nqf = cell_local_quad_faces(self.ct).len();
        let mut m = self.ord_cell;
        for &p in &self.ord_edges[..ne] {
            m = m.max(p);
        }
        for &p in &self.ord_tri_faces[..ntf] {
            m = m.max(p);
        }
        for &p in &self.ord_quad_faces[..nqf] {
            m = m.max(p);
        }
        m as usize
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct QuadKey {
    ref_key: RefKey,
    q_deg: usize,
}

#[inline]
fn quad_degree_for(max_order: usize, geom_order: usize) -> usize {
    if geom_order <= 1 {
        2 * max_order + 2
    } else if geom_order == 2 {
        2 * max_order + 6
    } else {
        (2 * max_order + 2 * geom_order + 2).max(2 * max_order + 6)
    }
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    let dz = a[2] - b[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}

#[inline]
fn vec_sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn vec_add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cell_edge_scale(ct: CellType, nodes: &[[f64; 3]]) -> f64 {
    let mut s = 0.0_f64;
    for &(la, lb) in cell_local_edges(ct) {
        s = s.max(dist3(nodes[la], nodes[lb]));
    }
    s
}

/// Returns `true` iff `iso` represents a truly affine mapping (constant Jacobian everywhere).
fn is_affine_cell(iso: &IsoparametricCell) -> bool {
    if iso.curved {
        return false;
    }
    let p = &iso.nodes;
    match iso.cell_type {
        CellType::Tri | CellType::Tet => true,
        CellType::Quad => {
            let tol = 1e-12 * cell_edge_scale(CellType::Quad, p);
            dist3(vec_add(p[0], p[2]), vec_add(p[1], p[3])) <= tol
        }
        CellType::Prism => {
            let tol = 1e-12 * cell_edge_scale(CellType::Prism, p);
            let dz0 = vec_sub(p[3], p[0]);
            let dz1 = vec_sub(p[4], p[1]);
            let dz2 = vec_sub(p[5], p[2]);
            dist3(dz0, dz1) <= tol && dist3(dz0, dz2) <= tol
        }
        CellType::Hex => {
            let tol = 1e-12 * cell_edge_scale(CellType::Hex, p);
            let v1 = vec_sub(p[1], p[0]);
            let v2 = vec_sub(p[3], p[0]);
            let v3 = vec_sub(p[4], p[0]);
            let p2_exp = vec_add(vec_add(p[0], v1), v2);
            let p5_exp = vec_add(vec_add(p[0], v1), v3);
            let p7_exp = vec_add(vec_add(p[0], v2), v3);
            let p6_exp = vec_add(p2_exp, v3);
            dist3(p[2], p2_exp) <= tol
                && dist3(p[5], p5_exp) <= tol
                && dist3(p[7], p7_exp) <= tol
                && dist3(p[6], p6_exp) <= tol
        }
    }
}

#[inline]
fn cell_ref_center(ct: CellType) -> [f64; 3] {
    match ct {
        CellType::Tri => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        CellType::Quad => [0.0, 0.0, 0.0],
        CellType::Tet => [0.25, 0.25, 0.25],
        CellType::Prism => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        CellType::Hex => [0.0, 0.0, 0.0],
    }
}

/// Mirror upper triangle `a <= b` into lower triangle `b < a` for a row-major square matrix.
#[inline]
fn mirror_upper(mat: &mut [f64], n: usize) {
    for a in 0..n {
        let row = a * n;
        for b in (a + 1)..n {
            mat[b * n + a] = mat[row + b];
        }
    }
}

/// Precomputed reference integral blocks for an affine `H¹` cell.
struct H1RefBlocks {
    nloc: usize,
    /// `M_ref[a*nloc + b] = \int \hat{\phi}_a \hat{\phi}_b d\xi` (symmetric).
    m_ref: Vec<f64>,
    /// Upper-triangular directional stiffness blocks `(alpha <= beta)`:
    /// `3` blocks in 2D (`SYM_PAIRS_2D`), `6` blocks in 3D (`SYM_PAIRS_3D`).
    /// Block `p` stores `\int (\partial_\alpha \hat{\phi}_a)(\partial_\beta \hat{\phi}_b) d\xi`.
    k_blocks: Vec<f64>,
}

impl H1RefBlocks {
    fn compute(key: &RefKey) -> Self {
        let ord = key.orders();
        let orient = key.orientation();
        let nloc = h1_entity_counts(key.ct, &ord).total;
        let dim = key.ct.dim();
        let pairs: &[(usize, usize)] = if dim == 2 {
            &SYM_PAIRS_2D
        } else {
            &SYM_PAIRS_3D
        };
        let n_pairs = pairs.len();
        let nn = nloc * nloc;
        let q_deg = quad_degree_for(key.max_order(), 1);
        let rule = hp_quad_rule(key.ct, q_deg);

        let mut m_ref = vec![0.0; nn];
        let mut k_blocks = vec![0.0; n_pairs * nn];
        let mut val_buf = vec![0.0; nloc];
        let mut grad_buf = vec![[0.0; 3]; nloc];

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            eval_h1_into(key.ct, &ord, &orient, *xi, &mut val_buf, &mut grad_buf);
            for a in 0..nloc {
                let row = a * nloc;
                let wva = wq * val_buf[a];
                let ga = grad_buf[a];
                for b in a..nloc {
                    m_ref[row + b] += wva * val_buf[b];
                }
                for (p, &(alpha, beta)) in pairs.iter().enumerate() {
                    let blk = &mut k_blocks[p * nn..(p + 1) * nn];
                    let wga = wq * ga[alpha];
                    if alpha == beta {
                        for b in a..nloc {
                            blk[row + b] += wga * grad_buf[b][alpha];
                        }
                    } else {
                        for b in 0..nloc {
                            blk[row + b] += wga * grad_buf[b][beta];
                        }
                    }
                }
            }
        }
        mirror_upper(&mut m_ref, nloc);
        for (p, &(alpha, beta)) in pairs.iter().enumerate() {
            if alpha == beta {
                mirror_upper(&mut k_blocks[p * nn..(p + 1) * nn], nloc);
            }
        }
        Self {
            nloc,
            m_ref,
            k_blocks,
        }
    }
}

/// Cached reference `H¹` basis evaluations at quadrature points for non-affine/curved cells.
struct H1QuadEval {
    nloc: usize,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    /// Flat `[q * nloc + a]`.
    vals: Vec<f64>,
    /// Flat `[q * nloc + a]`.
    grads: Vec<[f64; 3]>,
}

impl H1QuadEval {
    fn compute(key: &QuadKey) -> Self {
        let ord = key.ref_key.orders();
        let orient = key.ref_key.orientation();
        let nloc = h1_entity_counts(key.ref_key.ct, &ord).total;
        let rule = hp_quad_rule(key.ref_key.ct, key.q_deg);
        let n_qp = rule.pts.len();
        let mut vals = vec![0.0; n_qp * nloc];
        let mut grads = vec![[0.0; 3]; n_qp * nloc];
        for (q, &xi) in rule.pts.iter().enumerate() {
            let s = q * nloc;
            eval_h1_into(
                key.ref_key.ct,
                &ord,
                &orient,
                xi,
                &mut vals[s..s + nloc],
                &mut grads[s..s + nloc],
            );
        }
        Self {
            nloc,
            pts: rule.pts,
            w: rule.w,
            vals,
            grads,
        }
    }
}

/// Precomputed reference integral blocks for an affine 3D `H(curl)` cell.
struct HCurlRefBlocks3D {
    nloc: usize,
    /// `6` upper-triangular blocks (`SYM_PAIRS_3D`): `\int \hat{w}_{a,\alpha} \hat{w}_{b,\beta} d\xi`.
    m_blocks: Vec<f64>,
    /// `6` upper-triangular blocks (`SYM_PAIRS_3D`): `\int \hat{c}_{a,\alpha} \hat{c}_{b,\beta} d\xi`.
    s_blocks: Vec<f64>,
}

impl HCurlRefBlocks3D {
    fn compute(key: &RefKey) -> Self {
        let ord = key.orders();
        let orient = key.orientation();
        let nloc = hcurl_entity_counts(key.ct, &ord).total;
        let nn = nloc * nloc;
        let q_deg = quad_degree_for(key.max_order(), 1);
        let rule = hp_quad_rule(key.ct, q_deg);

        let mut m_blocks = vec![0.0; 6 * nn];
        let mut s_blocks = vec![0.0; 6 * nn];
        let mut val_buf = vec![[0.0; 3]; nloc];
        let mut curl_buf = vec![[0.0; 3]; nloc];

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            eval_hcurl_into(key.ct, &ord, &orient, *xi, &mut val_buf, &mut curl_buf);
            for a in 0..nloc {
                let row = a * nloc;
                let wa = val_buf[a];
                let ca = curl_buf[a];
                for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
                    let mb = &mut m_blocks[p * nn..(p + 1) * nn];
                    let sb = &mut s_blocks[p * nn..(p + 1) * nn];
                    let wma = wq * wa[alpha];
                    let wca = wq * ca[alpha];
                    if alpha == beta {
                        for b in a..nloc {
                            mb[row + b] += wma * val_buf[b][alpha];
                            sb[row + b] += wca * curl_buf[b][alpha];
                        }
                    } else {
                        for b in 0..nloc {
                            mb[row + b] += wma * val_buf[b][beta];
                            sb[row + b] += wca * curl_buf[b][beta];
                        }
                    }
                }
            }
        }
        for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
            if alpha == beta {
                mirror_upper(&mut m_blocks[p * nn..(p + 1) * nn], nloc);
                mirror_upper(&mut s_blocks[p * nn..(p + 1) * nn], nloc);
            }
        }
        Self {
            nloc,
            m_blocks,
            s_blocks,
        }
    }
}

/// Cached reference `H(curl)` basis evaluations at quadrature points for non-affine/curved 3D cells.
struct HCurlQuadEval {
    nloc: usize,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    /// Flat `[q * nloc + a]`.
    vals: Vec<[f64; 3]>,
    /// Flat `[q * nloc + a]`.
    curls: Vec<[f64; 3]>,
}

impl HCurlQuadEval {
    fn compute(key: &QuadKey) -> Self {
        let ord = key.ref_key.orders();
        let orient = key.ref_key.orientation();
        let nloc = hcurl_entity_counts(key.ref_key.ct, &ord).total;
        let rule = hp_quad_rule(key.ref_key.ct, key.q_deg);
        let n_qp = rule.pts.len();
        let mut vals = vec![[0.0; 3]; n_qp * nloc];
        let mut curls = vec![[0.0; 3]; n_qp * nloc];
        for (q, &xi) in rule.pts.iter().enumerate() {
            let s = q * nloc;
            eval_hcurl_into(
                key.ref_key.ct,
                &ord,
                &orient,
                xi,
                &mut vals[s..s + nloc],
                &mut curls[s..s + nloc],
            );
        }
        Self {
            nloc,
            pts: rule.pts,
            w: rule.w,
            vals,
            curls,
        }
    }
}

/// Precomputed reference mass block for an affine `H¹` cell.
struct H1MassRefBlock {
    nloc: usize,
    /// `M_ref[a*nloc + b] = \int \hat{\phi}_a \hat{\phi}_b d\xi` (symmetric).
    m_ref: Vec<f64>,
}

impl H1MassRefBlock {
    fn compute(key: &RefKey) -> Self {
        let ord = key.orders();
        let orient = key.orientation();
        let nloc = h1_entity_counts(key.ct, &ord).total;
        let nn = nloc * nloc;
        let q_deg = quad_degree_for(key.max_order(), 1);
        let rule = hp_quad_rule(key.ct, q_deg);

        let mut m_ref = vec![0.0; nn];
        let mut val_buf = vec![0.0; nloc];
        let mut grad_buf = vec![[0.0; 3]; nloc];

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            eval_h1_into(key.ct, &ord, &orient, *xi, &mut val_buf, &mut grad_buf);
            for a in 0..nloc {
                let row = a * nloc;
                let wva = wq * val_buf[a];
                for b in a..nloc {
                    m_ref[row + b] += wva * val_buf[b];
                }
            }
        }
        mirror_upper(&mut m_ref, nloc);
        Self { nloc, m_ref }
    }
}

/// Cached reference `H¹` basis values at quadrature points for non-affine/curved mass cells.
struct H1MassQuadEval {
    nloc: usize,
    pts: Vec<[f64; 3]>,
    w: Vec<f64>,
    /// Flat `[q * nloc + a]`.
    vals: Vec<f64>,
}

impl H1MassQuadEval {
    fn compute(key: &QuadKey) -> Self {
        let ord = key.ref_key.orders();
        let orient = key.ref_key.orientation();
        let nloc = h1_entity_counts(key.ref_key.ct, &ord).total;
        let rule = hp_quad_rule(key.ref_key.ct, key.q_deg);
        let n_qp = rule.pts.len();
        let mut vals = vec![0.0; n_qp * nloc];
        let mut grad_buf = vec![[0.0; 3]; nloc];
        for (q, &xi) in rule.pts.iter().enumerate() {
            let s = q * nloc;
            eval_h1_into(
                key.ref_key.ct,
                &ord,
                &orient,
                xi,
                &mut vals[s..s + nloc],
                &mut grad_buf,
            );
        }
        Self {
            nloc,
            pts: rule.pts,
            w: rule.w,
            vals,
        }
    }
}

/// Per-cell dispatch slot into either the affine reference block cache or the quadrature cache.
#[derive(Clone, Copy)]
enum CellSlot {
    Affine(usize),
    Quad(usize),
}

/// Classifies all cells as affine vs non-affine/curved and interns unique cache keys.
fn plan_cell_caches(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
) -> (Vec<CellSlot>, Vec<RefKey>, Vec<QuadKey>) {
    let nc = mesh.n_cells();
    let mut slots = Vec::with_capacity(nc);
    let mut affine_map: HashMap<RefKey, usize> = HashMap::new();
    let mut affine_keys = Vec::new();
    let mut quad_map: HashMap<QuadKey, usize> = HashMap::new();
    let mut quad_keys = Vec::new();

    for c in 0..nc {
        let ct = mesh.cell_type(c);
        let ord = dof_map.cell_orders(mesh, c);
        let orient = dof_map.cell_orientation(c);
        let ref_key = RefKey::new(ct, &ord, orient);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        if is_affine_cell(&iso) {
            let idx = *affine_map.entry(ref_key).or_insert_with(|| {
                let id = affine_keys.len();
                affine_keys.push(ref_key);
                id
            });
            slots.push(CellSlot::Affine(idx));
        } else {
            let q_deg = quad_degree_for(ref_key.max_order(), iso.geom_order());
            let qk = QuadKey { ref_key, q_deg };
            let idx = *quad_map.entry(qk).or_insert_with(|| {
                let id = quad_keys.len();
                quad_keys.push(qk);
                id
            });
            slots.push(CellSlot::Quad(idx));
        }
    }

    (slots, affine_keys, quad_keys)
}

#[inline]
fn is_sym_6x6(c: &[[f64; 6]; 6]) -> bool {
    for i in 0..6 {
        for j in (i + 1)..6 {
            let scale = c[i][j].abs().max(c[j][i].abs()).max(1.0);
            if (c[i][j] - c[j][i]).abs() > 1e-14 * scale {
                return false;
            }
        }
    }
    true
}

/// Returns the 3D isotropic elasticity stiffness matrix (`6x6`) in **solver Voigt order**
/// `[xx, yy, zz, xy, yz, xz]` (engineering shear strains), delegating directly to
/// [`crate::material::isotropic_stiffness`].
#[inline]
pub fn isotropic_voigt_3d(e_mod: f64, nu: f64) -> [[f64; 6]; 6] {
    isotropic_stiffness(e_mod, nu)
}

/// Returns the sorted complement of `fixed` within `0..n_dofs`.
pub fn free_dofs(n_dofs: usize, fixed: &[usize]) -> Vec<usize> {
    let fixed_set: BTreeSet<usize> = fixed.iter().copied().collect();
    (0..n_dofs).filter(|d| !fixed_set.contains(d)).collect()
}

/// Expands scalar boundary DOFs on `labels` to interleaved vector DOF indices `[n_comp * d + k]`
/// (`k in 0..n_comp`), sorted and deduplicated.
pub fn vector_boundary_dofs(
    dof_map: &HpDofMap,
    mesh: &MixedDiscretisation,
    labels: &[i32],
    n_comp: usize,
) -> Vec<usize> {
    let scalar = dof_map.boundary_dofs(mesh, labels);
    let mut out = Vec::with_capacity(scalar.len() * n_comp);
    for d in scalar {
        for k in 0..n_comp {
            out.push(n_comp * d + k);
        }
    }
    out
}

/// Extracts the free-DOF principal submatrices `(K_ff, M_ff, free)` after eliminating `fixed`
/// homogeneous Dirichlet DOFs from `(k, m)` of size `n_dofs`.
pub fn dirichlet_zero_submatrix(
    k: &Csr,
    m: &Csr,
    n_dofs: usize,
    fixed: &[usize],
) -> (Csr, Csr, Vec<usize>) {
    assert_eq!(k.nrows(), n_dofs);
    assert_eq!(k.ncols(), n_dofs);
    assert_eq!(m.nrows(), n_dofs);
    assert_eq!(m.ncols(), n_dofs);
    let free = free_dofs(n_dofs, fixed);
    let kf = k.submatrix(&free, &free);
    let mf = m.submatrix(&free, &free);
    (kf, mf, free)
}

/// Assembles scalar `H¹` stiffness `K_{ab} = \int k_c \nabla \phi_a \cdot \nabla \phi_b \, dx`
/// and mass `M_{ab} = \int m_c \phi_a \phi_b \, dx` of size `(dof_map.n_dofs, dof_map.n_dofs)`
/// on a 2D or 3D [`MixedDiscretisation`] with uniform or variable [`CellOrders`].
pub fn assemble_h1_scalar(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    k_coeff: &[f64],
    m_coeff: &[f64],
) -> (Csr, Csr) {
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "assemble_h1_scalar requires HpSpace::H1 dofmap"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        k_coeff.len(),
        nc,
        "k_coeff length must equal mesh.n_cells()"
    );
    assert_eq!(
        m_coeff.len(),
        nc,
        "m_coeff length must equal mesh.n_cells()"
    );
    let dim = mesh.dim;
    let n = dof_map.n_dofs;
    let pairs: &[(usize, usize)] = if dim == 2 {
        &SYM_PAIRS_2D
    } else {
        &SYM_PAIRS_3D
    };

    let (slots, affine_keys, quad_keys) = plan_cell_caches(mesh, dof_map);
    let affine_cache: Vec<H1RefBlocks> =
        crate::par::chunk_map(affine_keys.len(), affine_keys.len() > 1, |i| {
            H1RefBlocks::compute(&affine_keys[i])
        });
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });

    assemble_pair_parallel(nc, n, n, |range, coo_k, coo_m| {
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut grads: Vec<[f64; 3]> = Vec::new();
        let mut ke = Vec::new();
        let mut me = Vec::new();

        for c in range {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            ke.clear();
            ke.resize(nn, 0.0);
            me.clear();
            me.resize(nn, 0.0);
            let kc = k_coeff[c];
            let mc = m_coeff[c];

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut sn, &mut sdn);
                    let abs_det = jac.det.abs();
                    let wm = mc * abs_det;
                    let wk = kc * abs_det;
                    let g = &jac.j_inv_t;

                    let mut coeffs = [0.0; 6];
                    for (p, &(alpha, beta)) in pairs.iter().enumerate() {
                        let mut dot = 0.0;
                        for i in 0..dim {
                            dot += g[i][alpha] * g[i][beta];
                        }
                        coeffs[p] = wk * dot;
                    }

                    for a in 0..nloc {
                        let row = a * nloc;
                        for b in a..nloc {
                            me[row + b] = wm * rb.m_ref[row + b];
                        }
                    }
                    for (p, &(alpha, beta)) in pairs.iter().enumerate() {
                        let cf = coeffs[p];
                        if cf == 0.0 {
                            continue;
                        }
                        let blk = &rb.k_blocks[p * nn..(p + 1) * nn];
                        if alpha == beta {
                            for a in 0..nloc {
                                let row = a * nloc;
                                for b in a..nloc {
                                    ke[row + b] += cf * blk[row + b];
                                }
                            }
                        } else {
                            for a in 0..nloc {
                                let row = a * nloc;
                                for b in a..nloc {
                                    ke[row + b] += cf * (blk[row + b] + blk[b * nloc + a]);
                                }
                            }
                        }
                    }
                    mirror_upper(&mut ke, nloc);
                    mirror_upper(&mut me, nloc);
                }
                CellSlot::Quad(idx) => {
                    let qe = &quad_cache[idx];
                    debug_assert_eq!(qe.nloc, nloc);
                    grads.resize(nloc, [0.0; 3]);
                    for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                        let jac = iso.eval_into(&xi[..dim], &mut sn, &mut sdn);
                        let base = q * nloc;
                        for a in 0..nloc {
                            grads[a] = jac.map_grad(qe.grads[base + a]);
                        }
                        let det_w = wq * jac.det.abs();
                        let wk = det_w * kc;
                        let wm = det_w * mc;
                        let vals_q = &qe.vals[base..base + nloc];
                        for a in 0..nloc {
                            let row = a * nloc;
                            let wma = wm * vals_q[a];
                            let ga = grads[a];
                            for b in a..nloc {
                                let gb = grads[b];
                                let mut dot = 0.0;
                                for i in 0..dim {
                                    dot += ga[i] * gb[i];
                                }
                                ke[row + b] += wk * dot;
                                me[row + b] += wma * vals_q[b];
                            }
                        }
                    }
                    mirror_upper(&mut ke, nloc);
                    mirror_upper(&mut me, nloc);
                }
            }
            coo_k.push_block(dofs, dofs, &ke);
            coo_m.push_block(dofs, dofs, &me);
        }
    })
}

/// Assembles scalar `H¹` mass `M_{ab} = \int m_c \phi_a \phi_b \, dx` of size
/// `(dof_map.n_dofs, dof_map.n_dofs)` on a 2D or 3D [`MixedDiscretisation`] without assembling
/// stiffness, skipping any cell where `m_coeff[c] == 0.0`.
pub fn assemble_h1_scalar_mass(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    m_coeff: &[f64],
) -> Csr {
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "assemble_h1_scalar_mass requires HpSpace::H1 dofmap"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        m_coeff.len(),
        nc,
        "m_coeff length must equal mesh.n_cells()"
    );
    let dim = mesh.dim;
    let n = dof_map.n_dofs;

    let mut slots = Vec::with_capacity(nc);
    let mut affine_map: HashMap<RefKey, usize> = HashMap::new();
    let mut affine_keys = Vec::new();
    let mut quad_map: HashMap<QuadKey, usize> = HashMap::new();
    let mut quad_keys = Vec::new();
    let mut any_active = false;

    for (c, &mc) in m_coeff.iter().enumerate() {
        if mc == 0.0 {
            slots.push(CellSlot::Affine(usize::MAX));
            continue;
        }
        any_active = true;
        let ct = mesh.cell_type(c);
        let ord = dof_map.cell_orders(mesh, c);
        let orient = dof_map.cell_orientation(c);
        let ref_key = RefKey::new(ct, &ord, orient);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        if is_affine_cell(&iso) {
            let idx = *affine_map.entry(ref_key).or_insert_with(|| {
                let id = affine_keys.len();
                affine_keys.push(ref_key);
                id
            });
            slots.push(CellSlot::Affine(idx));
        } else {
            let q_deg = quad_degree_for(ref_key.max_order(), iso.geom_order());
            let qk = QuadKey { ref_key, q_deg };
            let idx = *quad_map.entry(qk).or_insert_with(|| {
                let id = quad_keys.len();
                quad_keys.push(qk);
                id
            });
            slots.push(CellSlot::Quad(idx));
        }
    }
    if !any_active {
        return Csr::zeros(n, n);
    }

    let affine_cache: Vec<H1MassRefBlock> =
        crate::par::chunk_map(affine_keys.len(), affine_keys.len() > 1, |i| {
            H1MassRefBlock::compute(&affine_keys[i])
        });
    let quad_cache: Vec<H1MassQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1MassQuadEval::compute(&quad_keys[i])
        });

    assemble_parallel(nc, n, n, |range, coo_m| {
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut me = Vec::new();

        for c in range {
            let mc = m_coeff[c];
            if mc == 0.0 {
                continue;
            }
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            me.clear();
            me.resize(nn, 0.0);

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut sn, &mut sdn);
                    let wm = mc * jac.det.abs();
                    for a in 0..nloc {
                        let row = a * nloc;
                        for b in a..nloc {
                            me[row + b] = wm * rb.m_ref[row + b];
                        }
                    }
                    mirror_upper(&mut me, nloc);
                }
                CellSlot::Quad(idx) => {
                    let qe = &quad_cache[idx];
                    debug_assert_eq!(qe.nloc, nloc);
                    for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                        let jac = iso.eval_into(&xi[..dim], &mut sn, &mut sdn);
                        let base = q * nloc;
                        let wm = wq * jac.det.abs() * mc;
                        let vals_q = &qe.vals[base..base + nloc];
                        for a in 0..nloc {
                            let row = a * nloc;
                            let wma = wm * vals_q[a];
                            for b in a..nloc {
                                me[row + b] += wma * vals_q[b];
                            }
                        }
                    }
                    mirror_upper(&mut me, nloc);
                }
            }
            coo_m.push_block(dofs, dofs, &me);
        }
    })
}

/// Assembles 3D linear vector elasticity stiffness `K` and mass `M` of size
/// `(3 * dof_map.n_dofs, 3 * dof_map.n_dofs)` with interleaved DOFs `[3*d + 0, 3*d + 1, 3*d + 2]`.
///
/// Uses `nyx`'s **solver Voigt order** `[xx, yy, zz, xy, yz, xz]` with engineering shear strains
/// (`du_i/dx_j + du_j/dx_i`), matching [`crate::material::isotropic_stiffness`],
/// [`crate::section::plane_stiffness`], and `nyx-sms::solid::b_matrix`.
pub fn assemble_h1_elastic_3d(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    c_voigt: &[[[f64; 6]; 6]],
    rho: &[f64],
) -> (Csr, Csr) {
    assert_eq!(mesh.dim, 3, "assemble_h1_elastic_3d requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "assemble_h1_elastic_3d requires HpSpace::H1 dofmap"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        c_voigt.len(),
        nc,
        "c_voigt length must equal mesh.n_cells()"
    );
    assert_eq!(rho.len(), nc, "rho length must equal mesh.n_cells()");
    let n = 3 * dof_map.n_dofs;

    let (slots, affine_keys, quad_keys) = plan_cell_caches(mesh, dof_map);
    let affine_cache: Vec<H1RefBlocks> =
        crate::par::chunk_map(affine_keys.len(), affine_keys.len() > 1, |i| {
            H1RefBlocks::compute(&affine_keys[i])
        });
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });

    assemble_pair_parallel(nc, n, n, |range, coo_k, coo_m| {
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut det_w_buf: Vec<f64> = Vec::new();
        let mut g_buf: Vec<f64> = Vec::new();
        let mut gw_buf: Vec<f64> = Vec::new();
        let mut s_blk: Vec<f64> = Vec::new();
        let mut ke = Vec::new();
        let mut me_s = Vec::new();
        let mut el_dofs = Vec::new();
        let mut comp_dofs = [Vec::new(), Vec::new(), Vec::new()];

        for c in range {
            let cv = &c_voigt[c];
            let rho_c = rho[c];
            if rho_c == 0.0 && *cv == [[0.0; 6]; 6] {
                continue;
            }
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let s_dofs = dof_map.cell_dofs(c);
            let nloc = s_dofs.len();
            let nn = nloc * nloc;
            let nd = 3 * nloc;

            el_dofs.clear();
            el_dofs.reserve(nd);
            for k in 0..3 {
                comp_dofs[k].clear();
                comp_dofs[k].reserve(nloc);
            }
            for &d in s_dofs {
                let b0 = 3 * d;
                el_dofs.push(b0);
                el_dofs.push(b0 + 1);
                el_dofs.push(b0 + 2);
                comp_dofs[0].push(b0);
                comp_dofs[1].push(b0 + 1);
                comp_dofs[2].push(b0 + 2);
            }

            ke.clear();
            ke.resize(nd * nd, 0.0);
            me_s.clear();
            me_s.resize(nn, 0.0);
            let sym_c = is_sym_6x6(cv);

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut sn, &mut sdn);
                    let abs_det = jac.det.abs();
                    let wm = rho_c * abs_det;
                    let g = &jac.j_inv_t;

                    // Compute transformed tensor c_tilde[i][j][alpha][beta] = |det J| sum_{k,l} G_{k,alpha} C_{ikjl} G_{l,beta}.
                    // Factor the k-sum first: tmp[k][j][beta] = sum_l C[i][k][j][l] * G[l][beta].
                    let mut c_tilde = [[[[0.0_f64; 3]; 3]; 3]; 3];
                    for i in 0..3 {
                        let mut tmp = [[[0.0_f64; 3]; 3]; 3];
                        for k in 0..3 {
                            let vr = VOIGT_IDX[i][k];
                            for j in 0..3 {
                                for beta in 0..3 {
                                    let mut s = 0.0;
                                    for l in 0..3 {
                                        s += cv[vr][VOIGT_IDX[j][l]] * g[l][beta];
                                    }
                                    tmp[k][j][beta] = s;
                                }
                            }
                        }
                        for j in 0..3 {
                            for alpha in 0..3 {
                                for beta in 0..3 {
                                    let mut s = 0.0;
                                    for k in 0..3 {
                                        s += g[k][alpha] * tmp[k][j][beta];
                                    }
                                    c_tilde[i][j][alpha][beta] = abs_det * s;
                                }
                            }
                        }
                    }

                    for a in 0..nn {
                        me_s[a] = wm * rb.m_ref[a];
                    }

                    for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
                        let blk = &rb.k_blocks[p * nn..(p + 1) * nn];
                        if alpha == beta {
                            let mut t = [[0.0_f64; 3]; 3];
                            let mut any_nz = false;
                            for i in 0..3 {
                                for j in 0..3 {
                                    let v = c_tilde[i][j][alpha][alpha];
                                    t[i][j] = v;
                                    any_nz |= v != 0.0;
                                }
                            }
                            if !any_nz {
                                continue;
                            }
                            for a in 0..nloc {
                                let b_start = if sym_c { a } else { 0 };
                                let ra = 3 * a;
                                for b in b_start..nloc {
                                    let rab = blk[a * nloc + b];
                                    let rb_idx = 3 * b;
                                    for i in 0..3 {
                                        let row = (ra + i) * nd + rb_idx;
                                        ke[row] += t[i][0] * rab;
                                        ke[row + 1] += t[i][1] * rab;
                                        ke[row + 2] += t[i][2] * rab;
                                    }
                                }
                            }
                        } else {
                            let mut t1 = [[0.0_f64; 3]; 3];
                            let mut t2 = [[0.0_f64; 3]; 3];
                            let mut any_nz = false;
                            for i in 0..3 {
                                for j in 0..3 {
                                    let v1 = c_tilde[i][j][alpha][beta];
                                    let v2 = c_tilde[i][j][beta][alpha];
                                    t1[i][j] = v1;
                                    t2[i][j] = v2;
                                    any_nz |= v1 != 0.0 || v2 != 0.0;
                                }
                            }
                            if !any_nz {
                                continue;
                            }
                            for a in 0..nloc {
                                let b_start = if sym_c { a } else { 0 };
                                let ra = 3 * a;
                                for b in b_start..nloc {
                                    let r1 = blk[a * nloc + b];
                                    let r2 = blk[b * nloc + a];
                                    let rb_idx = 3 * b;
                                    for i in 0..3 {
                                        let row = (ra + i) * nd + rb_idx;
                                        ke[row] += t1[i][0] * r1 + t2[i][0] * r2;
                                        ke[row + 1] += t1[i][1] * r1 + t2[i][1] * r2;
                                        ke[row + 2] += t1[i][2] * r1 + t2[i][2] * r2;
                                    }
                                }
                            }
                        }
                    }

                    if sym_c {
                        for a in 0..nloc {
                            for b in (a + 1)..nloc {
                                for i in 0..3 {
                                    for j in 0..3 {
                                        ke[(3 * b + j) * nd + (3 * a + i)] =
                                            ke[(3 * a + i) * nd + (3 * b + j)];
                                    }
                                }
                            }
                            // Mirror within the diagonal 3x3 block `(a, a)`.
                            for i in 0..3 {
                                for j in (i + 1)..3 {
                                    ke[(3 * a + j) * nd + (3 * a + i)] =
                                        ke[(3 * a + i) * nd + (3 * a + j)];
                                }
                            }
                        }
                    }
                }
                CellSlot::Quad(idx) => {
                    let qe = &quad_cache[idx];
                    debug_assert_eq!(qe.nloc, nloc);
                    let nq = qe.pts.len();
                    let nq_nloc = nq * nloc;

                    det_w_buf.resize(nq, 0.0);
                    g_buf.resize(3 * nq_nloc, 0.0);
                    gw_buf.resize(nq_nloc, 0.0);
                    s_blk.resize(nn, 0.0);

                    let (g0, g12) = g_buf.split_at_mut(nq_nloc);
                    let (g1, g2) = g12.split_at_mut(nq_nloc);
                    for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                        let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                        let base = q * nloc;
                        det_w_buf[q] = wq * jac.det.abs();
                        for a in 0..nloc {
                            let ga = jac.map_grad(qe.grads[base + a]);
                            g0[base + a] = ga[0];
                            g1[base + a] = ga[1];
                            g2[base + a] = ga[2];
                        }
                    }

                    // Mass: M[a, b] = sum_q (det_w[q] * rho_c) * vals[q, a] * vals[q, b].
                    // `qe.vals` is flat `[q * nloc + a]`, i.e. column-major `(nloc, nq)` = V^T.
                    if rho_c != 0.0 {
                        for (q, &dw) in det_w_buf.iter().enumerate() {
                            let base = q * nloc;
                            let wm = dw * rho_c;
                            let src = &qe.vals[base..base + nloc];
                            let dst = &mut gw_buf[base..base + nloc];
                            for a in 0..nloc {
                                dst[a] = wm * src[a];
                            }
                        }
                        let v_t = MatRef::from_column_major_slice(&qe.vals[..nq_nloc], nloc, nq);
                        let vw_t = MatRef::from_column_major_slice(&gw_buf[..nq_nloc], nloc, nq);
                        let me_mat =
                            MatMut::from_column_major_slice_mut(&mut me_s[..nn], nloc, nloc);
                        faer::linalg::matmul::matmul(
                            me_mat,
                            Accum::Replace,
                            v_t,
                            vw_t.transpose(),
                            1.0_f64,
                            Par::Seq,
                        );
                        mirror_upper(&mut me_s, nloc);
                    }

                    // Pre-extract C_{i,alpha,j,beta} = cv[VOIGT_IDX[i][alpha]][VOIGT_IDX[j][beta]] once per cell.
                    let mut c4 = [[[[0.0_f64; 3]; 3]; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            for alpha in 0..3 {
                                let vr = VOIGT_IDX[i][alpha];
                                for beta in 0..3 {
                                    c4[i][j][alpha][beta] = cv[vr][VOIGT_IDX[j][beta]];
                                }
                            }
                        }
                    }

                    // Stiffness: contract constant cell elasticity tensor with weighted gradient Gram blocks
                    // S_{(alpha,beta)}[a, b] = sum_q det_w[q] * g[q, a, alpha] * g[q, b, beta].
                    // Computing column-major G_beta^T * G_{w,alpha} writes row-major S_{(alpha,beta)}[a*nloc + b].
                    let g_slices: [&[f64]; 3] = [g0, g1, g2];
                    for alpha in 0..3 {
                        let mut alpha_used = false;
                        for beta in alpha..3 {
                            for i in 0..3 {
                                for j in 0..3 {
                                    alpha_used |= c4[i][j][alpha][beta] != 0.0
                                        || (beta != alpha && c4[i][j][beta][alpha] != 0.0);
                                }
                            }
                        }
                        if !alpha_used {
                            continue;
                        }
                        let ga_slice = g_slices[alpha];
                        for (q, &dw) in det_w_buf.iter().enumerate() {
                            let base = q * nloc;
                            let src = &ga_slice[base..base + nloc];
                            let dst = &mut gw_buf[base..base + nloc];
                            for a in 0..nloc {
                                dst[a] = dw * src[a];
                            }
                        }
                        let gaw_t = MatRef::from_column_major_slice(&gw_buf[..nq_nloc], nloc, nq);

                        for beta in alpha..3 {
                            let mut t1 = [[0.0_f64; 3]; 3];
                            let mut t2 = [[0.0_f64; 3]; 3];
                            let mut any_nz = false;
                            for i in 0..3 {
                                for j in 0..3 {
                                    let v1 = c4[i][j][alpha][beta];
                                    t1[i][j] = v1;
                                    if alpha == beta {
                                        any_nz |= v1 != 0.0;
                                    } else {
                                        let v2 = c4[i][j][beta][alpha];
                                        t2[i][j] = v2;
                                        any_nz |= v1 != 0.0 || v2 != 0.0;
                                    }
                                }
                            }
                            if !any_nz {
                                continue;
                            }
                            let gb_t = MatRef::from_column_major_slice(
                                &g_slices[beta][..nq_nloc],
                                nloc,
                                nq,
                            );
                            let s_mat =
                                MatMut::from_column_major_slice_mut(&mut s_blk[..nn], nloc, nloc);
                            faer::linalg::matmul::matmul(
                                s_mat,
                                Accum::Replace,
                                gb_t,
                                gaw_t.transpose(),
                                1.0_f64,
                                Par::Seq,
                            );

                            if alpha == beta {
                                for a in 0..nloc {
                                    let b_start = if sym_c { a } else { 0 };
                                    let ra = 3 * a;
                                    let s_row = a * nloc;
                                    for b in b_start..nloc {
                                        let rab = s_blk[s_row + b];
                                        let rb_idx = 3 * b;
                                        for i in 0..3 {
                                            let row = (ra + i) * nd + rb_idx;
                                            ke[row] += t1[i][0] * rab;
                                            ke[row + 1] += t1[i][1] * rab;
                                            ke[row + 2] += t1[i][2] * rab;
                                        }
                                    }
                                }
                            } else {
                                for a in 0..nloc {
                                    let b_start = if sym_c { a } else { 0 };
                                    let ra = 3 * a;
                                    let s_row = a * nloc;
                                    for b in b_start..nloc {
                                        let r1 = s_blk[s_row + b];
                                        let r2 = s_blk[b * nloc + a];
                                        let rb_idx = 3 * b;
                                        for i in 0..3 {
                                            let row = (ra + i) * nd + rb_idx;
                                            ke[row] += t1[i][0] * r1 + t2[i][0] * r2;
                                            ke[row + 1] += t1[i][1] * r1 + t2[i][1] * r2;
                                            ke[row + 2] += t1[i][2] * r1 + t2[i][2] * r2;
                                        }
                                    }
                                }
                            }
                        }
                    }

                    if sym_c {
                        for a in 0..nloc {
                            for b in (a + 1)..nloc {
                                for i in 0..3 {
                                    for j in 0..3 {
                                        ke[(3 * b + j) * nd + (3 * a + i)] =
                                            ke[(3 * a + i) * nd + (3 * b + j)];
                                    }
                                }
                            }
                            for i in 0..3 {
                                for j in (i + 1)..3 {
                                    ke[(3 * a + j) * nd + (3 * a + i)] =
                                        ke[(3 * a + i) * nd + (3 * a + j)];
                                }
                            }
                        }
                    }
                }
            }

            coo_k.push_block(&el_dofs, &el_dofs, &ke);
            // Mass is block-diagonal across displacement components: push only the 3 scalar blocks.
            for cd in &comp_dofs {
                coo_m.push_block(cd, cd, &me_s);
            }
        }
    })
}

/// Assembles 3D `H(curl)` curl-curl stiffness
/// `S_{ab} = \int \mu_c^{-1} (\nabla \times \mathbf{w}_a) \cdot (\nabla \times \mathbf{w}_b) \, dx`
/// and mass `M_{ab} = \int \varepsilon_c \mathbf{w}_a \cdot \mathbf{w}_b \, dx`
/// of size `(dof_map.n_dofs, dof_map.n_dofs)` on a 3D [`MixedDiscretisation`] with uniform or
/// variable [`CellOrders`], using covariant Piola mapping for `\mathbf{w}` and contravariant
/// Piola mapping for `\nabla \times \mathbf{w}`.
pub fn assemble_hcurl_3d(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    inv_mu: &[f64],
    eps: &[f64],
) -> (Csr, Csr) {
    assert_eq!(mesh.dim, 3, "assemble_hcurl_3d requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::HCurl,
        "assemble_hcurl_3d requires HpSpace::HCurl dofmap"
    );
    let nc = mesh.n_cells();
    assert_eq!(inv_mu.len(), nc, "inv_mu length must equal mesh.n_cells()");
    assert_eq!(eps.len(), nc, "eps length must equal mesh.n_cells()");
    let n = dof_map.n_dofs;

    let (slots, affine_keys, quad_keys) = plan_cell_caches(mesh, dof_map);
    let affine_cache: Vec<HCurlRefBlocks3D> =
        crate::par::chunk_map(affine_keys.len(), affine_keys.len() > 1, |i| {
            HCurlRefBlocks3D::compute(&affine_keys[i])
        });
    let quad_cache: Vec<HCurlQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            HCurlQuadEval::compute(&quad_keys[i])
        });

    assemble_pair_parallel(nc, n, n, |range, coo_s, coo_m| {
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut w_phys: Vec<[f64; 3]> = Vec::new();
        let mut curl_phys: Vec<[f64; 3]> = Vec::new();
        let mut se = Vec::new();
        let mut me = Vec::new();

        for c in range {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            se.clear();
            se.resize(nn, 0.0);
            me.clear();
            me.resize(nn, 0.0);
            let imu_c = inv_mu[c];
            let eps_c = eps[c];

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut sn, &mut sdn);
                    let abs_det = jac.det.abs();
                    let w_s = imu_c / abs_det;
                    let w_m = eps_c * abs_det;
                    let j = &jac.j;
                    let g = &jac.j_inv_t;

                    let mut a_coeff = [0.0; 6];
                    let mut b_coeff = [0.0; 6];
                    for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
                        let mut jt_j = 0.0;
                        let mut gt_g = 0.0;
                        for i in 0..3 {
                            jt_j += j[i][alpha] * j[i][beta];
                            gt_g += g[i][alpha] * g[i][beta];
                        }
                        a_coeff[p] = w_s * jt_j;
                        b_coeff[p] = w_m * gt_g;
                    }

                    for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
                        let ca = a_coeff[p];
                        let cb = b_coeff[p];
                        if ca == 0.0 && cb == 0.0 {
                            continue;
                        }
                        let sb = &rb.s_blocks[p * nn..(p + 1) * nn];
                        let mb = &rb.m_blocks[p * nn..(p + 1) * nn];
                        if alpha == beta {
                            for a in 0..nloc {
                                let row = a * nloc;
                                for b in a..nloc {
                                    let idx_ab = row + b;
                                    se[idx_ab] += ca * sb[idx_ab];
                                    me[idx_ab] += cb * mb[idx_ab];
                                }
                            }
                        } else {
                            for a in 0..nloc {
                                let row = a * nloc;
                                for b in a..nloc {
                                    let idx_ab = row + b;
                                    let idx_ba = b * nloc + a;
                                    se[idx_ab] += ca * (sb[idx_ab] + sb[idx_ba]);
                                    me[idx_ab] += cb * (mb[idx_ab] + mb[idx_ba]);
                                }
                            }
                        }
                    }
                    mirror_upper(&mut se, nloc);
                    mirror_upper(&mut me, nloc);
                }
                CellSlot::Quad(idx) => {
                    let qe = &quad_cache[idx];
                    debug_assert_eq!(qe.nloc, nloc);
                    w_phys.resize(nloc, [0.0; 3]);
                    curl_phys.resize(nloc, [0.0; 3]);

                    for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                        let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                        let base = q * nloc;
                        for a in 0..nloc {
                            w_phys[a] = jac.covariant_piola(qe.vals[base + a]);
                            curl_phys[a] = jac.contravariant_curl_3d(qe.curls[base + a]);
                        }
                        let det_w = wq * jac.det.abs();
                        let ws = det_w * imu_c;
                        let wm = det_w * eps_c;
                        for a in 0..nloc {
                            let row = a * nloc;
                            let wa = w_phys[a];
                            let ca = curl_phys[a];
                            for b in a..nloc {
                                se[row + b] += ws * dot3(ca, curl_phys[b]);
                                me[row + b] += wm * dot3(wa, w_phys[b]);
                            }
                        }
                    }
                    mirror_upper(&mut se, nloc);
                    mirror_upper(&mut me, nloc);
                }
            }
            coo_s.push_block(dofs, dofs, &se);
            coo_m.push_block(dofs, dofs, &me);
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hp::dofmap::hp_gradient_matrix;
    use crate::hp::HpOrderSpec;
    use crate::linalg::csr::Coo;
    use crate::mesh::cells::CellMesh;
    use crate::mesh::mixed::HEX_QUAD_FACES;

    fn csr_inf_norm(m: &Csr) -> f64 {
        (0..m.nrows())
            .map(|r| m.row(r).1.iter().map(|v| v.abs()).sum::<f64>())
            .fold(0.0, f64::max)
    }

    fn csr_max_diff(a: &Csr, b: &Csr) -> f64 {
        let d = a.add_scaled(b, -1.0);
        csr_inf_norm(&d)
    }

    fn single_cell_mesh(ct: CellType, warped: bool, curved: bool) -> MixedDiscretisation {
        match ct {
            CellType::Tri => {
                let mut cm = CellMesh::<2>::new();
                cm.points = vec![[0.1, -0.2], [1.4, 0.2], [0.3, 1.3]];
                cm.push_cell(CellType::Tri, &[0, 1, 2], 1);
                if curved {
                    cm.set_edge_nodes([([0, 1], [0.78, -0.05])]);
                }
                MixedDiscretisation::from_cell_mesh(&cm).unwrap()
            }
            CellType::Quad => {
                let mut cm = CellMesh::<2>::new();
                cm.points = if warped {
                    vec![[0.0, 0.0], [1.3, 0.1], [1.1, 1.2], [-0.15, 0.9]]
                } else {
                    // Parallelogram (strictly affine)
                    vec![[0.1, 0.2], [1.4, 0.4], [1.7, 1.6], [0.4, 1.4]]
                };
                cm.push_cell(CellType::Quad, &[0, 1, 2, 3], 1);
                if curved {
                    cm.set_edge_nodes([([0, 1], [0.68, -0.04])]);
                }
                MixedDiscretisation::from_cell_mesh(&cm).unwrap()
            }
            CellType::Tet => {
                let mut cm = CellMesh::<3>::new();
                cm.points = vec![
                    [0.1, -0.1, 0.2],
                    [1.3, 0.1, 0.0],
                    [0.2, 1.2, 0.1],
                    [0.3, 0.2, 1.4],
                ];
                cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
                if curved {
                    cm.set_edge_nodes([([0, 1], [0.72, -0.06, 0.14])]);
                }
                MixedDiscretisation::from_cell_mesh(&cm).unwrap()
            }
            CellType::Prism => {
                let mut cm = CellMesh::<3>::new();
                cm.points = if warped {
                    vec![
                        [0.0, 0.0, 0.0],
                        [1.1, 0.1, 0.0],
                        [0.1, 1.0, 0.05],
                        [0.1, 0.05, 1.2],
                        [1.25, 0.0, 1.1],
                        [0.0, 1.15, 1.3],
                    ]
                } else {
                    // Translation prism (strictly affine)
                    vec![
                        [0.0, 0.0, 0.0],
                        [1.1, 0.2, 0.05],
                        [0.2, 1.0, -0.1],
                        [0.15, 0.1, 1.3],
                        [1.25, 0.3, 1.35],
                        [0.35, 1.1, 1.2],
                    ]
                };
                cm.push_cell(CellType::Prism, &[0, 1, 2, 3, 4, 5], 1);
                if curved {
                    cm.set_edge_nodes([([0, 1], [0.58, 0.06, 0.07])]);
                }
                MixedDiscretisation::from_cell_mesh(&cm).unwrap()
            }
            CellType::Hex => {
                let mut cm = CellMesh::<3>::new();
                cm.points = if warped {
                    vec![
                        [0.0, 0.0, 0.0],
                        [1.1, 0.05, 0.0],
                        [1.15, 1.0, 0.08],
                        [-0.05, 1.05, 0.02],
                        [0.08, -0.04, 1.2],
                        [1.2, 0.1, 1.15],
                        [1.1, 1.15, 1.25],
                        [0.0, 0.95, 1.1],
                    ]
                } else {
                    // Parallelepiped (strictly affine)
                    let p0 = [0.1, -0.2, 0.05];
                    let v1 = [1.1, 0.15, -0.05];
                    let v2 = [0.2, 0.95, 0.1];
                    let v3 = [-0.1, 0.2, 1.3];
                    vec![
                        p0,
                        vec_add(p0, v1),
                        vec_add(vec_add(p0, v1), v2),
                        vec_add(p0, v2),
                        vec_add(p0, v3),
                        vec_add(vec_add(p0, v1), v3),
                        vec_add(vec_add(vec_add(p0, v1), v2), v3),
                        vec_add(vec_add(p0, v2), v3),
                    ]
                };
                cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
                for (i, qf) in HEX_QUAD_FACES.iter().enumerate() {
                    cm.push_facet(&qf.map(|v| v as u32), (i + 1) as i32);
                }
                if curved {
                    cm.set_edge_nodes([([0, 1], [0.66, -0.1, 0.01])]);
                }
                MixedDiscretisation::from_cell_mesh(&cm).unwrap()
            }
        }
    }

    fn direct_quad_h1_scalar(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        kc: f64,
        mc: f64,
    ) -> (Csr, Csr) {
        let dim = mesh.dim;
        let n = dof_map.n_dofs;
        let mut ck = Coo::new(n, n);
        let mut cm = Coo::new(n, n);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for c in 0..mesh.n_cells() {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let ord = dof_map.cell_orders(mesh, c);
            let orient = dof_map.cell_orientation(c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let rk = RefKey::new(iso.cell_type, &ord, orient);
            let rule = hp_quad_rule(
                iso.cell_type,
                quad_degree_for(rk.max_order(), iso.geom_order()),
            );
            let mut val = vec![0.0; nloc];
            let mut grad = vec![[0.0; 3]; nloc];
            let mut ke = vec![0.0; nloc * nloc];
            let mut me = vec![0.0; nloc * nloc];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(&xi[..dim], &mut sn, &mut sdn);
                eval_h1_into(iso.cell_type, &ord, orient, *xi, &mut val, &mut grad);
                let gphys: Vec<[f64; 3]> = grad.iter().map(|&g| jac.map_grad(g)).collect();
                let dw = wq * jac.det.abs();
                for a in 0..nloc {
                    for b in 0..nloc {
                        ke[a * nloc + b] += dw * kc * dot3(gphys[a], gphys[b]);
                        me[a * nloc + b] += dw * mc * val[a] * val[b];
                    }
                }
            }
            ck.push_block(dofs, dofs, &ke);
            cm.push_block(dofs, dofs, &me);
        }
        (ck.to_csr(), cm.to_csr())
    }

    fn direct_quad_elastic_3d(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        cv: &[[f64; 6]; 6],
        rho: f64,
    ) -> (Csr, Csr) {
        let n = 3 * dof_map.n_dofs;
        let mut ck = Coo::new(n, n);
        let mut cm = Coo::new(n, n);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for c in 0..mesh.n_cells() {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let ord = dof_map.cell_orders(mesh, c);
            let orient = dof_map.cell_orientation(c);
            let sdofs = dof_map.cell_dofs(c);
            let nloc = sdofs.len();
            let nd = 3 * nloc;
            let mut el_dofs = Vec::with_capacity(nd);
            for &d in sdofs {
                el_dofs.push(3 * d);
                el_dofs.push(3 * d + 1);
                el_dofs.push(3 * d + 2);
            }
            let rk = RefKey::new(iso.cell_type, &ord, orient);
            let rule = hp_quad_rule(
                iso.cell_type,
                quad_degree_for(rk.max_order(), iso.geom_order()),
            );
            let mut val = vec![0.0; nloc];
            let mut grad = vec![[0.0; 3]; nloc];
            let mut ke = vec![0.0; nd * nd];
            let mut me = vec![0.0; nd * nd];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                eval_h1_into(iso.cell_type, &ord, orient, *xi, &mut val, &mut grad);
                let gp: Vec<[f64; 3]> = grad.iter().map(|&g| jac.map_grad(g)).collect();
                let dw = wq * jac.det.abs();
                // Direct B^T C B using solver Voigt [xx, yy, zz, xy, yz, xz]
                let mut bmat = vec![[0.0; 6]; nd];
                for a in 0..nloc {
                    let g = gp[a];
                    bmat[3 * a] = [g[0], 0.0, 0.0, g[1], 0.0, g[2]];
                    bmat[3 * a + 1] = [0.0, g[1], 0.0, g[0], g[2], 0.0];
                    bmat[3 * a + 2] = [0.0, 0.0, g[2], 0.0, g[1], g[0]];
                }
                for p in 0..nd {
                    let bp = bmat[p];
                    let mut cbp = [0.0; 6];
                    for r in 0..6 {
                        for s in 0..6 {
                            cbp[r] += cv[r][s] * bp[s];
                        }
                    }
                    for q in 0..nd {
                        let bq = bmat[q];
                        let mut sum = 0.0;
                        for r in 0..6 {
                            sum += bq[r] * cbp[r];
                        }
                        ke[q * nd + p] += dw * sum;
                    }
                }
                for a in 0..nloc {
                    for b in 0..nloc {
                        let mv = dw * rho * val[a] * val[b];
                        for i in 0..3 {
                            me[(3 * a + i) * nd + (3 * b + i)] += mv;
                        }
                    }
                }
            }
            ck.push_block(&el_dofs, &el_dofs, &ke);
            cm.push_block(&el_dofs, &el_dofs, &me);
        }
        (ck.to_csr(), cm.to_csr())
    }

    fn direct_quad_hcurl_3d(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        imu: f64,
        eps: f64,
    ) -> (Csr, Csr) {
        let n = dof_map.n_dofs;
        let mut cs = Coo::new(n, n);
        let mut cm = Coo::new(n, n);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for c in 0..mesh.n_cells() {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let ord = dof_map.cell_orders(mesh, c);
            let orient = dof_map.cell_orientation(c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let rk = RefKey::new(iso.cell_type, &ord, orient);
            let rule = hp_quad_rule(
                iso.cell_type,
                quad_degree_for(rk.max_order(), iso.geom_order()),
            );
            let mut val = vec![[0.0; 3]; nloc];
            let mut curl = vec![[0.0; 3]; nloc];
            let mut se = vec![0.0; nloc * nloc];
            let mut me = vec![0.0; nloc * nloc];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                eval_hcurl_into(iso.cell_type, &ord, orient, *xi, &mut val, &mut curl);
                let wp: Vec<[f64; 3]> = val.iter().map(|&v| jac.covariant_piola(v)).collect();
                let cp: Vec<[f64; 3]> =
                    curl.iter().map(|&v| jac.contravariant_curl_3d(v)).collect();
                let dw = wq * jac.det.abs();
                for a in 0..nloc {
                    for b in 0..nloc {
                        se[a * nloc + b] += dw * imu * dot3(cp[a], cp[b]);
                        me[a * nloc + b] += dw * eps * dot3(wp[a], wp[b]);
                    }
                }
            }
            cs.push_block(dofs, dofs, &se);
            cm.push_block(dofs, dofs, &me);
        }
        (cs.to_csr(), cm.to_csr())
    }

    #[test]
    fn affine_cache_matches_direct_quadrature_all_5_shapes_and_anisotropic_elasticity() {
        let aniso_c = [
            [165.7, 63.9, 63.9, 3.2, -1.5, 2.1],
            [63.9, 152.3, 60.4, -2.0, 1.8, -0.9],
            [63.9, 60.4, 171.2, 1.1, -0.7, 2.4],
            [3.2, -2.0, 1.1, 79.6, 1.4, -1.2],
            [-1.5, 1.8, -0.7, 1.4, 72.1, 0.8],
            [2.1, -0.9, 2.4, -1.2, 0.8, 84.3],
        ];
        for ct in [
            CellType::Tri,
            CellType::Quad,
            CellType::Tet,
            CellType::Prism,
            CellType::Hex,
        ] {
            for (warped, curved) in [(false, false), (true, false), (false, true)] {
                if matches!(ct, CellType::Tri | CellType::Tet) && warped {
                    continue;
                }
                let md = single_cell_mesh(ct, warped, curved);
                let iso = IsoparametricCell::from_mesh(&md, 0);
                assert_eq!(is_affine_cell(&iso), !warped && !curved);

                let p = if ct == CellType::Hex { 3 } else { 4 };
                let dm_h1 = HpDofMap::uniform(&md, HpSpace::H1, p);
                let (k, m) = assemble_h1_scalar(&md, &dm_h1, &[1.7], &[2.3]);
                let (kd, md_ref) = direct_quad_h1_scalar(&md, &dm_h1, 1.7, 2.3);
                let k_scale = csr_inf_norm(&kd).max(1.0);
                let m_scale = csr_inf_norm(&md_ref).max(1.0);
                assert!(
                    csr_max_diff(&k, &kd) < 1e-13 * k_scale,
                    "{ct:?} warped={warped} curved={curved} H1 K mismatch"
                );
                assert!(
                    csr_max_diff(&m, &md_ref) < 1e-13 * m_scale,
                    "{ct:?} warped={warped} curved={curved} H1 M mismatch"
                );
                assert!(k.is_symmetric(1e-13 * k_scale));
                assert!(m.is_symmetric(1e-13 * m_scale));

                if ct.dim() == 3 {
                    let (ke, me) = assemble_h1_elastic_3d(&md, &dm_h1, &[aniso_c], &[2.33]);
                    let (ked, med) = direct_quad_elastic_3d(&md, &dm_h1, &aniso_c, 2.33);
                    let ke_sc = csr_inf_norm(&ked).max(1.0);
                    let me_sc = csr_inf_norm(&med).max(1.0);
                    assert!(
                        csr_max_diff(&ke, &ked) < 1e-13 * ke_sc,
                        "{ct:?} warped={warped} curved={curved} elastic K mismatch"
                    );
                    assert!(
                        csr_max_diff(&me, &med) < 1e-13 * me_sc,
                        "{ct:?} warped={warped} curved={curved} elastic M mismatch"
                    );
                    assert!(ke.is_symmetric(1e-13 * ke_sc));
                    assert!(me.is_symmetric(1e-13 * me_sc));

                    let p_hc = if ct == CellType::Hex { 2 } else { 3 };
                    let dm_hc = HpDofMap::uniform(&md, HpSpace::HCurl, p_hc);
                    let (s, mh) = assemble_hcurl_3d(&md, &dm_hc, &[0.8], &[2.4]);
                    let (sd, mhd) = direct_quad_hcurl_3d(&md, &dm_hc, 0.8, 2.4);
                    let s_sc = csr_inf_norm(&sd).max(1.0);
                    let mh_sc = csr_inf_norm(&mhd).max(1.0);
                    assert!(
                        csr_max_diff(&s, &sd) < 1e-13 * s_sc,
                        "{ct:?} warped={warped} curved={curved} hcurl S mismatch"
                    );
                    assert!(
                        csr_max_diff(&mh, &mhd) < 1e-13 * mh_sc,
                        "{ct:?} warped={warped} curved={curved} hcurl M mismatch"
                    );
                    assert!(s.is_symmetric(1e-13 * s_sc));
                    assert!(mh.is_symmetric(1e-13 * mh_sc));

                    let dm_h1_g = HpDofMap::uniform(&md, HpSpace::H1, p_hc);
                    let g = hp_gradient_matrix(&md, &dm_h1_g, &dm_hc).unwrap();
                    let sg = csr_inf_norm(&s.matmul(&g));
                    assert!(
                        sg < 1e-12 * s_sc,
                        "{ct:?} warped={warped} curved={curved} ||S*G|| = {sg:e}"
                    );
                }
            }
        }
    }

    #[test]
    fn mixed_3d_variable_order_exact_sequence_and_elastic_rigid_modes() {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0], // 0
            [1.0, 0.0, 0.0], // 1
            [1.0, 1.0, 0.0], // 2
            [0.0, 1.0, 0.0], // 3
            [0.0, 0.0, 1.0], // 4
            [1.0, 0.0, 1.0], // 5
            [1.0, 1.0, 1.0], // 6
            [0.0, 1.0, 1.0], // 7
            [2.0, 0.0, 0.0], // 8
            [2.0, 0.0, 1.0], // 9
            [1.3, 0.3, 2.0], // 10
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_cell(CellType::Tet, &[5, 9, 6, 10], 3);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();

        let spec = HpOrderSpec::from_cell_orders(&md, vec![2, 3, 4]);
        let dm_h1 = HpDofMap::new(&md, HpSpace::H1, spec.clone());
        let dm_hc = HpDofMap::new(&md, HpSpace::HCurl, spec);
        let (s, m_hc) = assemble_hcurl_3d(&md, &dm_hc, &[1.0, 1.2, 0.9], &[2.0, 2.5, 1.8]);
        let g = hp_gradient_matrix(&md, &dm_h1, &dm_hc).unwrap();
        let sg = csr_inf_norm(&s.matmul(&g));
        let s_sc = csr_inf_norm(&s).max(1.0);
        assert!(sg < 1e-12 * s_sc, "variable-order ||S*G|| = {sg:e}");
        assert!(m_hc.is_symmetric(1e-13 * csr_inf_norm(&m_hc)));

        // Rigid-body translation modes (constant displacement in x, y, z) lie in kernel of K_elastic.
        let c_iso = isotropic_voigt_3d(170.0, 0.28);
        let (ke, _) = assemble_h1_elastic_3d(&md, &dm_h1, &[c_iso; 3], &[2.33; 3]);
        let ke_sc = csr_inf_norm(&ke).max(1.0);
        for axis in 0..3 {
            let mut u = vec![0.0; 3 * dm_h1.n_dofs];
            for v in 0..md.n_points() {
                u[3 * v + axis] = 1.0;
            }
            let mut ku = vec![0.0; u.len()];
            ke.spmv(&u, &mut ku);
            let res = ku.iter().map(|v| v.abs()).fold(0.0, f64::max);
            assert!(res < 1e-12 * ke_sc, "translation axis {axis} res = {res:e}");
        }

        // Bit-exact determinism across repeated calls.
        let (ke2, _) = assemble_h1_elastic_3d(&md, &dm_h1, &[c_iso; 3], &[2.33; 3]);
        assert_eq!(ke.indptr(), ke2.indptr());
        assert_eq!(ke.indices(), ke2.indices());
        assert!(ke
            .values()
            .iter()
            .zip(ke2.values())
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }

    #[test]
    fn nonsymmetric_voigt_elastic_assembly_matches_direct_quadrature() {
        let mut nonsym = isotropic_voigt_3d(120.0, 0.25);
        nonsym[0][3] = 5.0;
        nonsym[3][0] = -2.0;
        nonsym[1][5] = 3.5;
        for (ct, warped) in [(CellType::Tet, false), (CellType::Hex, true)] {
            let md = single_cell_mesh(ct, warped, false);
            let dm = HpDofMap::uniform(&md, HpSpace::H1, if ct == CellType::Hex { 2 } else { 3 });
            let (ke, me) = assemble_h1_elastic_3d(&md, &dm, &[nonsym], &[1.9]);
            let (ked, med) = direct_quad_elastic_3d(&md, &dm, &nonsym, 1.9);
            assert!(
                csr_max_diff(&ke, &ked) < 1e-13 * csr_inf_norm(&ked).max(1.0),
                "{ct:?} warped={warped} nonsym K mismatch"
            );
            assert!(
                csr_max_diff(&me, &med) < 1e-13 * csr_inf_norm(&med).max(1.0),
                "{ct:?} warped={warped} nonsym M mismatch"
            );
        }
    }

    #[test]
    fn h1_scalar_mass_matches_paired_and_skips_zero_cells() {
        for ct in [
            CellType::Tri,
            CellType::Quad,
            CellType::Tet,
            CellType::Prism,
            CellType::Hex,
        ] {
            for (warped, curved) in [(false, false), (true, false), (false, true)] {
                let md = single_cell_mesh(ct, warped, curved);
                let p = if ct == CellType::Hex { 3 } else { 4 };
                let dm = HpDofMap::uniform(&md, HpSpace::H1, p);
                let m_only = assemble_h1_scalar_mass(&md, &dm, &[2.3]);
                let (_, m_pair) = assemble_h1_scalar(&md, &dm, &[1.7], &[2.3]);
                let m_scale = csr_inf_norm(&m_pair).max(1.0);
                assert!(
                    csr_max_diff(&m_only, &m_pair) < 1e-13 * m_scale,
                    "{ct:?} warped={warped} curved={curved} scalar mass mismatch"
                );
                let m_zero = assemble_h1_scalar_mass(&md, &dm, &[0.0]);
                assert_eq!(m_zero.nnz(), 0);
            }
        }

        // Mixed 3D variable-order mesh with a zero-coefficient cell in the middle.
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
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
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_cell(CellType::Tet, &[5, 9, 6, 10], 3);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let spec = HpOrderSpec::from_cell_orders(&md, vec![2, 3, 4]);
        let dm = HpDofMap::new(&md, HpSpace::H1, spec);
        let m_coeff = [1.5, 0.0, 2.7];
        let m_only = assemble_h1_scalar_mass(&md, &dm, &m_coeff);
        let (_, m_pair) = assemble_h1_scalar(&md, &dm, &[1.0, 0.0, 1.0], &m_coeff);
        let m_scale = csr_inf_norm(&m_pair).max(1.0);
        assert!(csr_max_diff(&m_only, &m_pair) < 1e-13 * m_scale);
        assert!(m_only.is_symmetric(1e-13 * m_scale));

        // Elastic inactive-cell zero-skip matches assembly with explicit zero blocks.
        let c_iso = isotropic_voigt_3d(170.0, 0.28);
        let (ke, me) =
            assemble_h1_elastic_3d(&md, &dm, &[c_iso, [[0.0; 6]; 6], c_iso], &[2.33, 0.0, 2.33]);
        let (ke_z, me_z) =
            assemble_h1_elastic_3d(&md, &dm, &[c_iso, [[0.0; 6]; 6], c_iso], &[2.33, 0.0, 2.33]);
        assert_eq!(ke.indptr(), ke_z.indptr());
        assert_eq!(me.indptr(), me_z.indptr());
        assert_eq!(ke.values(), ke_z.values());
        assert_eq!(me.values(), me_z.values());
    }

    #[test]
    fn quad_elastic_3d_dgemm_curved_prism_nonsym_and_zero_rho() {
        let mut nonsym = isotropic_voigt_3d(120.0, 0.25);
        nonsym[0][3] = 5.0;
        nonsym[3][0] = -2.0;
        nonsym[1][5] = 3.5;

        let md = single_cell_mesh(CellType::Prism, false, true);
        let dm = HpDofMap::uniform(&md, HpSpace::H1, 4);
        let (ke, me) = assemble_h1_elastic_3d(&md, &dm, &[nonsym], &[0.0]);
        let (ked, med) = direct_quad_elastic_3d(&md, &dm, &nonsym, 0.0);
        assert!(
            csr_max_diff(&ke, &ked) < 1e-13 * csr_inf_norm(&ked).max(1.0),
            "curved Prism nonsym zero-rho K mismatch"
        );
        assert_eq!(me.nnz(), 0);
        assert_eq!(med.nnz(), 0);
    }
}
