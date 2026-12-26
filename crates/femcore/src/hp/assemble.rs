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
use crate::linalg::csr::{c, CCoo, CCsr, Coo, RCsr as Csr, C};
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
    } else {
        2 * max_order + geom_order.min(4) + 2
    }
}

#[inline]
fn hp_assembly_nparts(nc: usize, work_hint: usize) -> usize {
    if work_hint >= 200_000 {
        nc.div_ceil(16).clamp(1, 16)
    } else if nc >= 2000 {
        nc.div_ceil(2048).min(16)
    } else {
        1
    }
}

fn hp_work_hint(slots: &[CellSlot], dof_map: &HpDofMap, scale: usize) -> usize {
    let nc = slots.len();
    let mut max_nloc = 0usize;
    for c in 0..nc {
        max_nloc = max_nloc.max(dof_map.cell_dofs(c).len().saturating_mul(scale));
    }
    nc.saturating_mul(max_nloc.saturating_mul(max_nloc))
}

/// Deterministic, thread-count-independent sub-flush cell batch size bounding transient
/// COO triplet memory on high-order cells (preserving ADR-11 0-ULP determinism).
#[inline]
fn hp_sub_batch(c0: usize, c1: usize, work_hint: usize, nc: usize) -> usize {
    let est_work_per_cell = (work_hint / nc.max(1)).max(1);
    (2_000_000 / est_work_per_cell)
        .clamp(64, 1024)
        .min((c1 - c0).max(1))
}

/// Deterministic work-aware parallel dual-matrix assembler for high-order real CSR outputs.
/// Partition count depends purely on `(nc, work_hint)` (never on thread count) so ADR-11
/// 0-ULP determinism across `NYX_THREADS` is preserved.
fn assemble_pair_parallel_hp<F>(
    nc: usize,
    work_hint: usize,
    nrows: usize,
    ncols: usize,
    f: F,
) -> (Csr, Csr)
where
    F: Fn(std::ops::Range<usize>, &mut Coo, &mut Coo) + Sync,
{
    let nt = crate::par::threads_up_to(16);
    let nparts = hp_assembly_nparts(nc, work_hint);
    let chunk = nc.div_ceil(nparts).max(1);
    let _stage = crate::progress::stage(format!(
        "assembling paired hp element matrices ({nc} cells, {nparts} parts, {nt} threads)"
    ));
    let mut tl = std::time::Instant::now();
    let build_part = |t: usize| -> (Csr, Csr) {
        let (c0, c1) = ((t * chunk).min(nc), ((t + 1) * chunk).min(nc));
        if c0 >= c1 {
            return (Csr::zeros(nrows, ncols), Csr::zeros(nrows, ncols));
        }
        let sub = hp_sub_batch(c0, c1, work_hint, nc);
        let mut acc: Option<(Csr, Csr)> = None;
        let mut s0 = c0;
        loop {
            let s1 = (s0 + sub).min(c1);
            let mut coo_a = Coo::new(nrows, ncols);
            let mut coo_b = Coo::new(nrows, ncols);
            f(s0..s1, &mut coo_a, &mut coo_b);
            let part_a = coo_a.to_csr();
            drop(coo_a);
            let part_b = coo_b.to_csr();
            drop(coo_b);
            acc = Some(match acc {
                None => (part_a, part_b),
                Some((aa, bb)) => (aa.add_scaled(&part_a, 1.0), bb.add_scaled(&part_b, 1.0)),
            });
            if s1 >= c1 {
                break;
            }
            s0 = s1;
        }
        acc.unwrap()
    };
    let parts: Vec<(Csr, Csr)> = crate::par::chunk_map(nparts, nt > 1 && nparts > 1, build_part);
    crate::progress::lap_since(
        &mut tl,
        "    assembly: fused hp element loops and per-thread CSR",
    );
    let mut parts_a = Vec::with_capacity(parts.len());
    let mut parts_b = Vec::with_capacity(parts.len());
    for (pa, pb) in parts {
        parts_a.push(pa);
        parts_b.push(pb);
    }
    let out = (Csr::sum_all(parts_a), Csr::sum_all(parts_b));
    crate::progress::lap_since(&mut tl, "    assembly: merge");
    out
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

enum H1StiffCoeff<'a> {
    Scalar(&'a [f64]),
    Tensor(&'a [[[f64; 3]; 3]]),
}

#[inline]
fn is_sym_3x3(k: &[[f64; 3]; 3], dim: usize) -> bool {
    let mut max_entry = 0.0_f64;
    for row in k.iter().take(dim) {
        for &v in row.iter().take(dim) {
            max_entry = max_entry.max(v.abs());
        }
    }
    let tol = 1e-12 * max_entry.max(1e-300);
    for i in 0..dim {
        for j in (i + 1)..dim {
            if (k[i][j] - k[j][i]).abs() > tol {
                return false;
            }
        }
    }
    true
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
    assemble_h1_scalar_inner(mesh, dof_map, H1StiffCoeff::Scalar(k_coeff), m_coeff)
}

/// Assembles anisotropic scalar `H¹` stiffness
/// `K_{ab} = \int (\nabla \phi_a)^T k_c (\nabla \phi_b) \, dx` (for symmetric `k_tensor[c]`)
/// and mass `M_{ab} = \int m_c \phi_a \phi_b \, dx` of size `(dof_map.n_dofs, dof_map.n_dofs)`
/// on a 2D or 3D [`MixedDiscretisation`] with uniform or variable [`CellOrders`].
pub fn assemble_h1_scalar_aniso(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    k_tensor: &[[[f64; 3]; 3]],
    m_coeff: &[f64],
) -> (Csr, Csr) {
    assemble_h1_scalar_inner(mesh, dof_map, H1StiffCoeff::Tensor(k_tensor), m_coeff)
}

fn assemble_h1_scalar_inner(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    stiff: H1StiffCoeff<'_>,
    m_coeff: &[f64],
) -> (Csr, Csr) {
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "assemble_h1_scalar requires HpSpace::H1 dofmap"
    );
    let nc = mesh.n_cells();
    let dim = mesh.dim;
    match stiff {
        H1StiffCoeff::Scalar(k_coeff) => assert_eq!(
            k_coeff.len(),
            nc,
            "k_coeff length must equal mesh.n_cells()"
        ),
        H1StiffCoeff::Tensor(k_tensor) => {
            assert_eq!(
                k_tensor.len(),
                nc,
                "k_tensor length must equal mesh.n_cells()"
            );
            for (c, kt) in k_tensor.iter().enumerate() {
                assert!(
                    is_sym_3x3(kt, dim),
                    "assemble_h1_scalar_aniso requires symmetric k_tensor[{c}]"
                );
            }
        }
    }
    assert_eq!(
        m_coeff.len(),
        nc,
        "m_coeff length must equal mesh.n_cells()"
    );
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
            let mc = m_coeff[c];

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut sn, &mut sdn);
                    let abs_det = jac.det.abs();
                    let wm = mc * abs_det;
                    let g = &jac.j_inv_t;

                    let mut coeffs = [0.0; 6];
                    match stiff {
                        H1StiffCoeff::Scalar(k_coeff) => {
                            let wk = k_coeff[c] * abs_det;
                            for (p, &(alpha, beta)) in pairs.iter().enumerate() {
                                let mut dot = 0.0;
                                for i in 0..dim {
                                    dot += g[i][alpha] * g[i][beta];
                                }
                                coeffs[p] = wk * dot;
                            }
                        }
                        H1StiffCoeff::Tensor(k_tensor) => {
                            let kt = &k_tensor[c];
                            for (p, &(alpha, beta)) in pairs.iter().enumerate() {
                                let mut acc = 0.0;
                                for i in 0..dim {
                                    let ga = g[i][alpha];
                                    let mut row = 0.0;
                                    for j in 0..dim {
                                        row += kt[i][j] * g[j][beta];
                                    }
                                    acc += ga * row;
                                }
                                coeffs[p] = abs_det * acc;
                            }
                        }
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
                        let wm = det_w * mc;
                        let vals_q = &qe.vals[base..base + nloc];
                        match stiff {
                            H1StiffCoeff::Scalar(k_coeff) => {
                                let wk = det_w * k_coeff[c];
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
                            H1StiffCoeff::Tensor(k_tensor) => {
                                let kt = &k_tensor[c];
                                for a in 0..nloc {
                                    let row = a * nloc;
                                    let wma = wm * vals_q[a];
                                    let ga = grads[a];
                                    let mut kga = [0.0; 3];
                                    for i in 0..dim {
                                        let mut s = 0.0;
                                        for j in 0..dim {
                                            s += kt[i][j] * ga[j];
                                        }
                                        kga[i] = s;
                                    }
                                    for b in a..nloc {
                                        let gb = grads[b];
                                        let mut dot = 0.0;
                                        for i in 0..dim {
                                            dot += kga[i] * gb[i];
                                        }
                                        ke[row + b] += det_w * dot;
                                        me[row + b] += wma * vals_q[b];
                                    }
                                }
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
    let work_hint = hp_work_hint(&slots, dof_map, 3);
    assemble_pair_parallel_hp(nc, work_hint, n, n, |range, coo_k, coo_m| {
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

/// Coupled 3D linear piezoelectric finite-element matrices returned by [`assemble_h1_piezo_3d`].
///
/// Displacement DOFs are interleaved `[3 * d + comp]` (`comp in 0..3`, size `3 * dof_map.n_dofs`),
/// matching [`assemble_h1_elastic_3d`]; electric-potential DOFs use scalar order `d` (size
/// `dof_map.n_dofs`). Sign convention matches `nyx-sms::piezo_asm`:
/// - `k_uu = +\int B_u^T C^E B_u \, dV` (symmetric positive semi-definite on `mech_active` cells),
/// - `k_up = +\int B_u^T e^T (\nabla \phi) \, dV` (rectangular `(3 * n1) x n1`, on `mech_active && elec_active` cells),
/// - `k_pp = +\int (\nabla N_a)^T \varepsilon^S (\nabla N_b) \, dV` (positive semi-definite on `elec_active` cells;
///   negated when forming the monolithic saddle-point matrix `[[K_uu, K_up], [K_up^T, -K_pp]]`),
/// - `m_uu = +\int \rho N_a N_b \, dV` (block-diagonal across components, on `mech_active` cells).
pub struct H1PiezoMats3D {
    pub k_uu: Csr,
    pub k_up: Csr,
    pub k_pp: Csr,
    pub m_uu: Csr,
}

/// Deterministic work-aware parallel 4-matrix assembler for 3D high-order piezoelectric CSR outputs.
/// Partition count depends purely on `(nc, work_hint)` (never on thread count) so ADR-11 0-ULP
/// determinism across `NYX_THREADS` is preserved.
fn assemble_piezo_parallel_hp<F>(
    nc: usize,
    work_hint: usize,
    n_u: usize,
    n_p: usize,
    f: F,
) -> H1PiezoMats3D
where
    F: Fn(std::ops::Range<usize>, &mut Coo, &mut Coo, &mut Coo, &mut Coo) + Sync,
{
    let nt = crate::par::threads_up_to(16);
    let nparts = hp_assembly_nparts(nc, work_hint);
    let chunk = nc.div_ceil(nparts).max(1);
    let _stage = crate::progress::stage(format!(
        "assembling coupled hp piezo element matrices ({nc} cells, {nparts} parts, {nt} threads)"
    ));
    let mut tl = std::time::Instant::now();
    let build_part = |t: usize| -> (Csr, Csr, Csr, Csr) {
        let (c0, c1) = ((t * chunk).min(nc), ((t + 1) * chunk).min(nc));
        if c0 >= c1 {
            return (
                Csr::zeros(n_u, n_u),
                Csr::zeros(n_u, n_p),
                Csr::zeros(n_p, n_p),
                Csr::zeros(n_u, n_u),
            );
        }
        let sub = hp_sub_batch(c0, c1, work_hint, nc);
        let mut acc: Option<(Csr, Csr, Csr, Csr)> = None;
        let mut s0 = c0;
        loop {
            let s1 = (s0 + sub).min(c1);
            let mut coo_uu = Coo::new(n_u, n_u);
            let mut coo_up = Coo::new(n_u, n_p);
            let mut coo_pp = Coo::new(n_p, n_p);
            let mut coo_m = Coo::new(n_u, n_u);
            f(s0..s1, &mut coo_uu, &mut coo_up, &mut coo_pp, &mut coo_m);
            let p_uu = coo_uu.to_csr();
            drop(coo_uu);
            let p_up = coo_up.to_csr();
            drop(coo_up);
            let p_pp = coo_pp.to_csr();
            drop(coo_pp);
            let p_m = coo_m.to_csr();
            drop(coo_m);
            acc = Some(match acc {
                None => (p_uu, p_up, p_pp, p_m),
                Some((auu, aup, app, am)) => (
                    auu.add_scaled(&p_uu, 1.0),
                    aup.add_scaled(&p_up, 1.0),
                    app.add_scaled(&p_pp, 1.0),
                    am.add_scaled(&p_m, 1.0),
                ),
            });
            if s1 >= c1 {
                break;
            }
            s0 = s1;
        }
        acc.unwrap()
    };
    let parts: Vec<(Csr, Csr, Csr, Csr)> =
        crate::par::chunk_map(nparts, nt > 1 && nparts > 1, build_part);
    crate::progress::lap_since(
        &mut tl,
        "    assembly: fused hp piezo element loops and per-thread CSR",
    );
    let mut p_uu = Vec::with_capacity(parts.len());
    let mut p_up = Vec::with_capacity(parts.len());
    let mut p_pp = Vec::with_capacity(parts.len());
    let mut p_m = Vec::with_capacity(parts.len());
    for (uu, up, pp, m) in parts {
        p_uu.push(uu);
        p_up.push(up);
        p_pp.push(pp);
        p_m.push(m);
    }
    let out = H1PiezoMats3D {
        k_uu: Csr::sum_all(p_uu),
        k_up: Csr::sum_all(p_up),
        k_pp: Csr::sum_all(p_pp),
        m_uu: Csr::sum_all(p_m),
    };
    crate::progress::lap_since(&mut tl, "    assembly: merge");
    out
}

/// Assembles coupled 3D linear piezoelectric finite-element matrices `(k_uu, k_up, k_pp, m_uu)`
/// on a 3D [`MixedDiscretisation`] with uniform or variable [`CellOrders`].
///
/// Uses `nyx`'s **solver Voigt order** `[xx, yy, zz, xy, yz, xz]` with engineering shear strains.
#[allow(clippy::too_many_arguments)]
pub fn assemble_h1_piezo_3d(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    c_voigt: &[[[f64; 6]; 6]],
    e_mat: &[[[f64; 6]; 3]],
    eps_s: &[[[f64; 3]; 3]],
    rho: &[f64],
    mech_active: &[bool],
    elec_active: &[bool],
) -> H1PiezoMats3D {
    assert_eq!(mesh.dim, 3, "assemble_h1_piezo_3d requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "assemble_h1_piezo_3d requires HpSpace::H1 dofmap"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        c_voigt.len(),
        nc,
        "c_voigt length must equal mesh.n_cells()"
    );
    assert_eq!(e_mat.len(), nc, "e_mat length must equal mesh.n_cells()");
    assert_eq!(eps_s.len(), nc, "eps_s length must equal mesh.n_cells()");
    assert_eq!(rho.len(), nc, "rho length must equal mesh.n_cells()");
    assert_eq!(
        mech_active.len(),
        nc,
        "mech_active length must equal mesh.n_cells()"
    );
    assert_eq!(
        elec_active.len(),
        nc,
        "elec_active length must equal mesh.n_cells()"
    );
    for c in 0..nc {
        if elec_active[c] {
            assert!(
                is_sym_3x3(&eps_s[c], 3),
                "assemble_h1_piezo_3d requires symmetric eps_s[{c}]"
            );
        }
    }

    let n_p = dof_map.n_dofs;
    let n_u = 3 * n_p;

    let (slots, affine_keys, quad_keys) = plan_cell_caches(mesh, dof_map);
    let affine_cache: Vec<H1RefBlocks> =
        crate::par::chunk_map(affine_keys.len(), affine_keys.len() > 1, |i| {
            H1RefBlocks::compute(&affine_keys[i])
        });
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });
    let work_hint = hp_work_hint(&slots, dof_map, 4);

    assemble_piezo_parallel_hp(
        nc,
        work_hint,
        n_u,
        n_p,
        |range, coo_uu, coo_up, coo_pp, coo_m| {
            let mut sn = Vec::new();
            let mut sdn = Vec::new();
            let mut det_w_buf: Vec<f64> = Vec::new();
            let mut g_buf: Vec<f64> = Vec::new();
            let mut gw_buf: Vec<f64> = Vec::new();
            let mut s_blk: Vec<f64> = Vec::new();
            let mut ke_uu = Vec::new();
            let mut ke_up = Vec::new();
            let mut ke_pp = Vec::new();
            let mut me_s = Vec::new();
            let mut el_dofs = Vec::new();
            let mut comp_dofs = [Vec::new(), Vec::new(), Vec::new()];

            for c in range {
                let m_act = mech_active[c];
                let e_act = elec_active[c];
                if !m_act && !e_act {
                    continue;
                }
                let cv = &c_voigt[c];
                let ev = &e_mat[c];
                let eps = &eps_s[c];
                let rho_c = rho[c];
                let has_e = m_act && e_act && ev.iter().flatten().any(|&v| v != 0.0);
                let has_k_uu = m_act && *cv != [[0.0; 6]; 6];
                let has_m_uu = m_act && rho_c != 0.0;
                let has_k_pp = e_act && !is_zero_3x3(eps);
                if !has_k_uu && !has_m_uu && !has_e && !has_k_pp {
                    continue;
                }

                let iso = IsoparametricCell::from_mesh(mesh, c);
                let s_dofs = dof_map.cell_dofs(c);
                let nloc = s_dofs.len();
                let nn = nloc * nloc;
                let nd = 3 * nloc;

                if has_k_uu || has_m_uu || has_e {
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
                }
                if has_k_uu {
                    ke_uu.clear();
                    ke_uu.resize(nd * nd, 0.0);
                }
                if has_e {
                    ke_up.clear();
                    ke_up.resize(nd * nloc, 0.0);
                }
                if has_k_pp {
                    ke_pp.clear();
                    ke_pp.resize(nn, 0.0);
                }
                if has_m_uu {
                    me_s.clear();
                    me_s.resize(nn, 0.0);
                }
                let sym_c = is_sym_6x6(cv);

                match slots[c] {
                    CellSlot::Affine(idx) => {
                        let rb = &affine_cache[idx];
                        debug_assert_eq!(rb.nloc, nloc);
                        let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut sn, &mut sdn);
                        let abs_det = jac.det.abs();
                        let g = &jac.j_inv_t;

                        if has_m_uu {
                            let wm = rho_c * abs_det;
                            for a in 0..nn {
                                me_s[a] = wm * rb.m_ref[a];
                            }
                        }

                        if has_k_uu {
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
                                                ke_uu[row] += t[i][0] * rab;
                                                ke_uu[row + 1] += t[i][1] * rab;
                                                ke_uu[row + 2] += t[i][2] * rab;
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
                                                ke_uu[row] += t1[i][0] * r1 + t2[i][0] * r2;
                                                ke_uu[row + 1] += t1[i][1] * r1 + t2[i][1] * r2;
                                                ke_uu[row + 2] += t1[i][2] * r1 + t2[i][2] * r2;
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
                                                ke_uu[(3 * b + j) * nd + (3 * a + i)] =
                                                    ke_uu[(3 * a + i) * nd + (3 * b + j)];
                                            }
                                        }
                                    }
                                    for i in 0..3 {
                                        for j in (i + 1)..3 {
                                            ke_uu[(3 * a + j) * nd + (3 * a + i)] =
                                                ke_uu[(3 * a + i) * nd + (3 * a + j)];
                                        }
                                    }
                                }
                            }
                        }

                        if has_e {
                            // e_tilde[i][alpha][beta] = |det J| sum_{k, p} G[k][alpha] e[p][VOIGT[i][k]] G[p][beta]
                            let mut e_tilde = [[[0.0_f64; 3]; 3]; 3];
                            for i in 0..3 {
                                let mut tmp = [[0.0_f64; 3]; 3];
                                for k in 0..3 {
                                    let vr = VOIGT_IDX[i][k];
                                    for beta in 0..3 {
                                        let mut s = 0.0;
                                        for p_dir in 0..3 {
                                            s += ev[p_dir][vr] * g[p_dir][beta];
                                        }
                                        tmp[k][beta] = s;
                                    }
                                }
                                for alpha in 0..3 {
                                    for beta in 0..3 {
                                        let mut s = 0.0;
                                        for k in 0..3 {
                                            s += g[k][alpha] * tmp[k][beta];
                                        }
                                        e_tilde[i][alpha][beta] = abs_det * s;
                                    }
                                }
                            }
                            for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
                                let blk = &rb.k_blocks[p * nn..(p + 1) * nn];
                                if alpha == beta {
                                    let v = [
                                        e_tilde[0][alpha][alpha],
                                        e_tilde[1][alpha][alpha],
                                        e_tilde[2][alpha][alpha],
                                    ];
                                    if v == [0.0; 3] {
                                        continue;
                                    }
                                    for a in 0..nloc {
                                        let s_row = a * nloc;
                                        let r0 = (3 * a) * nloc;
                                        let r1 = r0 + nloc;
                                        let r2 = r1 + nloc;
                                        for b in 0..nloc {
                                            let rab = blk[s_row + b];
                                            ke_up[r0 + b] += v[0] * rab;
                                            ke_up[r1 + b] += v[1] * rab;
                                            ke_up[r2 + b] += v[2] * rab;
                                        }
                                    }
                                } else {
                                    let v1 = [
                                        e_tilde[0][alpha][beta],
                                        e_tilde[1][alpha][beta],
                                        e_tilde[2][alpha][beta],
                                    ];
                                    let v2 = [
                                        e_tilde[0][beta][alpha],
                                        e_tilde[1][beta][alpha],
                                        e_tilde[2][beta][alpha],
                                    ];
                                    if v1 == [0.0; 3] && v2 == [0.0; 3] {
                                        continue;
                                    }
                                    for a in 0..nloc {
                                        let s_row = a * nloc;
                                        let r0 = (3 * a) * nloc;
                                        let r1 = r0 + nloc;
                                        let r2 = r1 + nloc;
                                        for b in 0..nloc {
                                            let rab = blk[s_row + b];
                                            let rba = blk[b * nloc + a];
                                            ke_up[r0 + b] += v1[0] * rab + v2[0] * rba;
                                            ke_up[r1 + b] += v1[1] * rab + v2[1] * rba;
                                            ke_up[r2 + b] += v1[2] * rab + v2[2] * rba;
                                        }
                                    }
                                }
                            }
                        }

                        if has_k_pp {
                            for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
                                let mut acc = 0.0;
                                for i in 0..3 {
                                    let ga = g[i][alpha];
                                    let mut row = 0.0;
                                    for j in 0..3 {
                                        row += eps[i][j] * g[j][beta];
                                    }
                                    acc += ga * row;
                                }
                                let cf = abs_det * acc;
                                if cf == 0.0 {
                                    continue;
                                }
                                let blk = &rb.k_blocks[p * nn..(p + 1) * nn];
                                if alpha == beta {
                                    for a in 0..nloc {
                                        let row = a * nloc;
                                        for b in a..nloc {
                                            ke_pp[row + b] += cf * blk[row + b];
                                        }
                                    }
                                } else {
                                    for a in 0..nloc {
                                        let row = a * nloc;
                                        for b in a..nloc {
                                            ke_pp[row + b] +=
                                                cf * (blk[row + b] + blk[b * nloc + a]);
                                        }
                                    }
                                }
                            }
                            mirror_upper(&mut ke_pp, nloc);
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

                        if has_m_uu {
                            for (q, &dw) in det_w_buf.iter().enumerate() {
                                let base = q * nloc;
                                let wm = dw * rho_c;
                                let src = &qe.vals[base..base + nloc];
                                let dst = &mut gw_buf[base..base + nloc];
                                for a in 0..nloc {
                                    dst[a] = wm * src[a];
                                }
                            }
                            let v_t =
                                MatRef::from_column_major_slice(&qe.vals[..nq_nloc], nloc, nq);
                            let vw_t =
                                MatRef::from_column_major_slice(&gw_buf[..nq_nloc], nloc, nq);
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

                        let mut c4 = [[[[0.0_f64; 3]; 3]; 3]; 3];
                        if has_k_uu {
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
                        }
                        let mut e4 = [[[0.0_f64; 3]; 3]; 3];
                        if has_e {
                            for i in 0..3 {
                                for alpha in 0..3 {
                                    let vr = VOIGT_IDX[i][alpha];
                                    for beta in 0..3 {
                                        e4[i][alpha][beta] = ev[beta][vr];
                                    }
                                }
                            }
                        }

                        let g_slices: [&[f64]; 3] = [g0, g1, g2];
                        for alpha in 0..3 {
                            let mut alpha_used = false;
                            for beta in alpha..3 {
                                if has_k_uu {
                                    for i in 0..3 {
                                        for j in 0..3 {
                                            alpha_used |= c4[i][j][alpha][beta] != 0.0
                                                || (beta != alpha && c4[i][j][beta][alpha] != 0.0);
                                        }
                                    }
                                }
                                if has_e {
                                    for i in 0..3 {
                                        alpha_used |= e4[i][alpha][beta] != 0.0
                                            || (beta != alpha && e4[i][beta][alpha] != 0.0);
                                    }
                                }
                                if has_k_pp {
                                    alpha_used |= eps[alpha][beta] != 0.0;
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
                            let gaw_t =
                                MatRef::from_column_major_slice(&gw_buf[..nq_nloc], nloc, nq);

                            for beta in alpha..3 {
                                let mut t1 = [[0.0_f64; 3]; 3];
                                let mut t2 = [[0.0_f64; 3]; 3];
                                let mut need_uu = false;
                                if has_k_uu {
                                    for i in 0..3 {
                                        for j in 0..3 {
                                            let v1 = c4[i][j][alpha][beta];
                                            t1[i][j] = v1;
                                            if alpha == beta {
                                                need_uu |= v1 != 0.0;
                                            } else {
                                                let v2 = c4[i][j][beta][alpha];
                                                t2[i][j] = v2;
                                                need_uu |= v1 != 0.0 || v2 != 0.0;
                                            }
                                        }
                                    }
                                }
                                let e1 =
                                    [e4[0][alpha][beta], e4[1][alpha][beta], e4[2][alpha][beta]];
                                let e2 =
                                    [e4[0][beta][alpha], e4[1][beta][alpha], e4[2][beta][alpha]];
                                let need_up =
                                    has_e && (e1 != [0.0; 3] || (alpha != beta && e2 != [0.0; 3]));
                                let need_pp = has_k_pp && eps[alpha][beta] != 0.0;
                                if !need_uu && !need_up && !need_pp {
                                    continue;
                                }

                                let gb_t = MatRef::from_column_major_slice(
                                    &g_slices[beta][..nq_nloc],
                                    nloc,
                                    nq,
                                );
                                let s_mat = MatMut::from_column_major_slice_mut(
                                    &mut s_blk[..nn],
                                    nloc,
                                    nloc,
                                );
                                faer::linalg::matmul::matmul(
                                    s_mat,
                                    Accum::Replace,
                                    gb_t,
                                    gaw_t.transpose(),
                                    1.0_f64,
                                    Par::Seq,
                                );

                                if need_uu {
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
                                                    ke_uu[row] += t1[i][0] * rab;
                                                    ke_uu[row + 1] += t1[i][1] * rab;
                                                    ke_uu[row + 2] += t1[i][2] * rab;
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
                                                    ke_uu[row] += t1[i][0] * r1 + t2[i][0] * r2;
                                                    ke_uu[row + 1] += t1[i][1] * r1 + t2[i][1] * r2;
                                                    ke_uu[row + 2] += t1[i][2] * r1 + t2[i][2] * r2;
                                                }
                                            }
                                        }
                                    }
                                }

                                if need_up {
                                    if alpha == beta {
                                        for a in 0..nloc {
                                            let s_row = a * nloc;
                                            let r0 = (3 * a) * nloc;
                                            let r1 = r0 + nloc;
                                            let r2 = r1 + nloc;
                                            for b in 0..nloc {
                                                let rab = s_blk[s_row + b];
                                                ke_up[r0 + b] += e1[0] * rab;
                                                ke_up[r1 + b] += e1[1] * rab;
                                                ke_up[r2 + b] += e1[2] * rab;
                                            }
                                        }
                                    } else {
                                        for a in 0..nloc {
                                            let s_row = a * nloc;
                                            let r0 = (3 * a) * nloc;
                                            let r1 = r0 + nloc;
                                            let r2 = r1 + nloc;
                                            for b in 0..nloc {
                                                let r1v = s_blk[s_row + b];
                                                let r2v = s_blk[b * nloc + a];
                                                ke_up[r0 + b] += e1[0] * r1v + e2[0] * r2v;
                                                ke_up[r1 + b] += e1[1] * r1v + e2[1] * r2v;
                                                ke_up[r2 + b] += e1[2] * r1v + e2[2] * r2v;
                                            }
                                        }
                                    }
                                }

                                if need_pp {
                                    let cf = eps[alpha][beta];
                                    if alpha == beta {
                                        for a in 0..nloc {
                                            let row = a * nloc;
                                            for b in a..nloc {
                                                ke_pp[row + b] += cf * s_blk[row + b];
                                            }
                                        }
                                    } else {
                                        for a in 0..nloc {
                                            let row = a * nloc;
                                            for b in a..nloc {
                                                ke_pp[row + b] +=
                                                    cf * (s_blk[row + b] + s_blk[b * nloc + a]);
                                            }
                                        }
                                    }
                                }
                            }
                        }

                        if has_k_uu && sym_c {
                            for a in 0..nloc {
                                for b in (a + 1)..nloc {
                                    for i in 0..3 {
                                        for j in 0..3 {
                                            ke_uu[(3 * b + j) * nd + (3 * a + i)] =
                                                ke_uu[(3 * a + i) * nd + (3 * b + j)];
                                        }
                                    }
                                }
                                for i in 0..3 {
                                    for j in (i + 1)..3 {
                                        ke_uu[(3 * a + j) * nd + (3 * a + i)] =
                                            ke_uu[(3 * a + i) * nd + (3 * a + j)];
                                    }
                                }
                            }
                        }
                        if has_k_pp {
                            mirror_upper(&mut ke_pp, nloc);
                        }
                    }
                }

                if has_k_uu {
                    coo_uu.push_block(&el_dofs, &el_dofs, &ke_uu);
                }
                if has_e {
                    coo_up.push_block(&el_dofs, s_dofs, &ke_up);
                }
                if has_k_pp {
                    coo_pp.push_block(s_dofs, s_dofs, &ke_pp);
                }
                if has_m_uu {
                    for cd in &comp_dofs {
                        coo_m.push_block(cd, cd, &me_s);
                    }
                }
            }
        },
    )
}

/// Caps per-thread `(nloc, 3 * q_block)` vector buffer size at ~4 MiB (8 MiB for `v_buf + vw_buf`)
/// so peak scratch memory stays flat at `p = 6, 8`.
const MAX_HCURL_VBUF_LEN: usize = 512 * 1024;

#[inline]
fn is_sym_3x3_exact(m: &[[f64; 3]; 3]) -> bool {
    m[0][1] == m[1][0] && m[0][2] == m[2][0] && m[1][2] == m[2][1]
}

#[inline]
fn is_zero_3x3(m: &[[f64; 3]; 3]) -> bool {
    m.iter().flatten().all(|&v| v == 0.0)
}

#[inline]
fn split_c3(m: &[[C; 3]; 3]) -> ([[f64; 3]; 3], [[f64; 3]; 3]) {
    let mut re = [[0.0; 3]; 3];
    let mut im = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            re[i][j] = m[i][j].re;
            im[i][j] = m[i][j].im;
        }
    }
    (re, im)
}

/// Computes `scale * A^T * T * A` for a 3x3 Jacobian/Piola matrix `A` and tensor `T`.
#[inline]
fn pullback_3x3(a: &[[f64; 3]; 3], t: &[[f64; 3]; 3], scale: f64) -> [[f64; 3]; 3] {
    let mut ta = [[0.0; 3]; 3];
    for i in 0..3 {
        for beta in 0..3 {
            ta[i][beta] = t[i][0] * a[0][beta] + t[i][1] * a[1][beta] + t[i][2] * a[2][beta];
        }
    }
    let mut out = [[0.0; 3]; 3];
    for alpha in 0..3 {
        for beta in 0..3 {
            out[alpha][beta] = scale
                * (a[0][alpha] * ta[0][beta]
                    + a[1][alpha] * ta[1][beta]
                    + a[2][alpha] * ta[2][beta]);
        }
    }
    out
}

/// Contracts a 3x3 reference metric tensor `coeff` against precomputed `HCurlRefBlocks3D` blocks
/// (supporting both symmetric and non-symmetric tensors).
fn contract_hcurl_ref_blocks(
    blocks: &[f64],
    nloc: usize,
    coeff: &[[f64; 3]; 3],
    sym: bool,
    out: &mut Vec<f64>,
) {
    let nn = nloc * nloc;
    out.clear();
    out.resize(nn, 0.0);
    for (p, &(alpha, beta)) in SYM_PAIRS_3D.iter().enumerate() {
        let blk = &blocks[p * nn..(p + 1) * nn];
        if alpha == beta {
            let ca = coeff[alpha][alpha];
            if ca == 0.0 {
                continue;
            }
            if sym {
                for a in 0..nloc {
                    let row = a * nloc;
                    for b in a..nloc {
                        out[row + b] += ca * blk[row + b];
                    }
                }
            } else {
                for idx in 0..nn {
                    out[idx] += ca * blk[idx];
                }
            }
        } else if sym {
            let ca = 0.5 * (coeff[alpha][beta] + coeff[beta][alpha]);
            if ca == 0.0 {
                continue;
            }
            for a in 0..nloc {
                let row = a * nloc;
                for b in a..nloc {
                    out[row + b] += ca * (blk[row + b] + blk[b * nloc + a]);
                }
            }
        } else {
            let c_ab = coeff[alpha][beta];
            let c_ba = coeff[beta][alpha];
            if c_ab == 0.0 && c_ba == 0.0 {
                continue;
            }
            for a in 0..nloc {
                let row = a * nloc;
                for b in 0..nloc {
                    out[row + b] += c_ab * blk[row + b] + c_ba * blk[b * nloc + a];
                }
            }
        }
    }
    if sym {
        mirror_upper(out, nloc);
    }
}

/// Fills column-major `(nloc, 3 * q_len)` buffer `out_v` with physical contravariant curls
/// `(1 / det J) * J * curl_ref` for quadrature points `q_start..q_start + q_len`.
fn fill_hcurl_curl_buf(
    qe: &HCurlQuadEval,
    q_start: usize,
    nloc: usize,
    j_buf: &[[[f64; 3]; 3]],
    det_buf: &[f64],
    out_v: &mut [f64],
) {
    for (ql, (j, &det)) in j_buf.iter().zip(det_buf).enumerate() {
        let inv_det = 1.0 / det;
        let q = q_start + ql;
        let src = &qe.curls[q * nloc..(q + 1) * nloc];
        let off = ql * 3 * nloc;
        let (d0, d12) = out_v[off..off + 3 * nloc].split_at_mut(nloc);
        let (d1, d2) = d12.split_at_mut(nloc);
        let (j00, j01, j02) = (inv_det * j[0][0], inv_det * j[0][1], inv_det * j[0][2]);
        let (j10, j11, j12) = (inv_det * j[1][0], inv_det * j[1][1], inv_det * j[1][2]);
        let (j20, j21, j22) = (inv_det * j[2][0], inv_det * j[2][1], inv_det * j[2][2]);
        for a in 0..nloc {
            let cr = src[a];
            d0[a] = j00 * cr[0] + j01 * cr[1] + j02 * cr[2];
            d1[a] = j10 * cr[0] + j11 * cr[1] + j12 * cr[2];
            d2[a] = j20 * cr[0] + j21 * cr[1] + j22 * cr[2];
        }
    }
}

/// Fills column-major `(nloc, 3 * q_len)` buffer `out_v` with physical covariant Piola values
/// `J^{-T} * w_ref` for quadrature points `q_start..q_start + q_len`.
fn fill_hcurl_val_buf(
    qe: &HCurlQuadEval,
    q_start: usize,
    nloc: usize,
    jit_buf: &[[[f64; 3]; 3]],
    out_v: &mut [f64],
) {
    for (ql, m) in jit_buf.iter().enumerate() {
        let q = q_start + ql;
        let src = &qe.vals[q * nloc..(q + 1) * nloc];
        let off = ql * 3 * nloc;
        let (d0, d12) = out_v[off..off + 3 * nloc].split_at_mut(nloc);
        let (d1, d2) = d12.split_at_mut(nloc);
        let (m00, m01, m02) = (m[0][0], m[0][1], m[0][2]);
        let (m10, m11, m12) = (m[1][0], m[1][1], m[1][2]);
        let (m20, m21, m22) = (m[2][0], m[2][1], m[2][2]);
        for a in 0..nloc {
            let wr = src[a];
            d0[a] = m00 * wr[0] + m01 * wr[1] + m02 * wr[2];
            d1[a] = m10 * wr[0] + m11 * wr[1] + m12 * wr[2];
            d2[a] = m20 * wr[0] + m21 * wr[1] + m22 * wr[2];
        }
    }
}

fn apply_const_scalar_to_vec_buf(
    v_buf: &[f64],
    nloc: usize,
    det_w: &[f64],
    coeff: f64,
    vw_buf: &mut [f64],
) {
    let stride = 3 * nloc;
    for (ql, &dw) in det_w.iter().enumerate() {
        let w = dw * coeff;
        let off = ql * stride;
        let src = &v_buf[off..off + stride];
        let dst = &mut vw_buf[off..off + stride];
        for i in 0..stride {
            dst[i] = w * src[i];
        }
    }
}

fn apply_const_tensor_to_vec_buf(
    v_buf: &[f64],
    nloc: usize,
    det_w: &[f64],
    t: &[[f64; 3]; 3],
    vw_buf: &mut [f64],
) {
    let stride = 3 * nloc;
    for (ql, &dw) in det_w.iter().enumerate() {
        let off = ql * stride;
        let (v0, v12) = v_buf[off..off + stride].split_at(nloc);
        let (v1, v2) = v12.split_at(nloc);
        let (w0, w12) = vw_buf[off..off + stride].split_at_mut(nloc);
        let (w1, w2) = w12.split_at_mut(nloc);
        let (t00, t01, t02) = (dw * t[0][0], dw * t[0][1], dw * t[0][2]);
        let (t10, t11, t12) = (dw * t[1][0], dw * t[1][1], dw * t[1][2]);
        let (t20, t21, t22) = (dw * t[2][0], dw * t[2][1], dw * t[2][2]);
        for a in 0..nloc {
            let (x0, x1, x2) = (v0[a], v1[a], v2[a]);
            w0[a] = t00 * x0 + t01 * x1 + t02 * x2;
            w1[a] = t10 * x0 + t11 * x1 + t12 * x2;
            w2[a] = t20 * x0 + t21 * x1 + t22 * x2;
        }
    }
}

fn apply_qp_tensor_to_vec_buf(
    v_buf: &[f64],
    nloc: usize,
    det_w: &[f64],
    tensors: &[[[f64; 3]; 3]],
    vw_buf: &mut [f64],
) {
    let stride = 3 * nloc;
    for (ql, (&dw, t)) in det_w.iter().zip(tensors).enumerate() {
        let off = ql * stride;
        let (v0, v12) = v_buf[off..off + stride].split_at(nloc);
        let (v1, v2) = v12.split_at(nloc);
        let (w0, w12) = vw_buf[off..off + stride].split_at_mut(nloc);
        let (w1, w2) = w12.split_at_mut(nloc);
        let (t00, t01, t02) = (dw * t[0][0], dw * t[0][1], dw * t[0][2]);
        let (t10, t11, t12) = (dw * t[1][0], dw * t[1][1], dw * t[1][2]);
        let (t20, t21, t22) = (dw * t[2][0], dw * t[2][1], dw * t[2][2]);
        for a in 0..nloc {
            let (x0, x1, x2) = (v0[a], v1[a], v2[a]);
            w0[a] = t00 * x0 + t01 * x1 + t02 * x2;
            w1[a] = t10 * x0 + t11 * x1 + t12 * x2;
            w2[a] = t20 * x0 + t21 * x1 + t22 * x2;
        }
    }
}

/// Computes `out[a * nloc + b] (+)= sum_q det_w[q] * v_a(q)^T * T(q) * v_b(q)` via a single
/// zero-copy column-major `faer` DGEMM `out_mat = vw_mat * v_mat^T` (where `out_mat[(b, a)]`
/// maps directly to row-major slice index `a * nloc + b`).
#[inline]
fn dgemm_hcurl_block(
    v_buf: &[f64],
    vw_buf: &[f64],
    nloc: usize,
    n_cols: usize,
    accum: Accum,
    out: &mut [f64],
) {
    let nn = nloc * nloc;
    let len = nloc * n_cols;
    let v_mat = MatRef::from_column_major_slice(&v_buf[..len], nloc, n_cols);
    let vw_mat = MatRef::from_column_major_slice(&vw_buf[..len], nloc, n_cols);
    let out_mat = MatMut::from_column_major_slice_mut(&mut out[..nn], nloc, nloc);
    faer::linalg::matmul::matmul(out_mat, accum, vw_mat, v_mat.transpose(), 1.0_f64, Par::Seq);
}

/// Scaled variant of [`dgemm_hcurl_block`], computing
/// `out[a * nloc + b] (+)= alpha * sum_q det_w[q] * v_a(q)^T * T(q) * v_b(q)`.
#[inline]
fn dgemm_hcurl_block_scaled(
    v_buf: &[f64],
    vw_buf: &[f64],
    nloc: usize,
    n_cols: usize,
    alpha: f64,
    accum: Accum,
    out: &mut [f64],
) {
    let nn = nloc * nloc;
    let len = nloc * n_cols;
    let v_mat = MatRef::from_column_major_slice(&v_buf[..len], nloc, n_cols);
    let vw_mat = MatRef::from_column_major_slice(&vw_buf[..len], nloc, n_cols);
    let out_mat = MatMut::from_column_major_slice_mut(&mut out[..nn], nloc, nloc);
    faer::linalg::matmul::matmul(out_mat, accum, vw_mat, v_mat.transpose(), alpha, Par::Seq);
}

/// Fills column-major `(nloc, 3 * q_len)` buffer `out_u` with `y_hat x w_a = [w_a[2], 0, -w_a[0]]`
/// from physical vector buffer `w_buf`.
#[inline]
fn fill_hcurl_y_cross_buf(w_buf: &[f64], nloc: usize, q_len: usize, out_u: &mut [f64]) {
    let stride = 3 * nloc;
    for ql in 0..q_len {
        let off = ql * stride;
        let (w0, w12) = w_buf[off..off + stride].split_at(nloc);
        let (_, w2) = w12.split_at(nloc);
        let (u0, u12) = out_u[off..off + stride].split_at_mut(nloc);
        let (u1, u2) = u12.split_at_mut(nloc);
        for a in 0..nloc {
            u0[a] = w2[a];
            u1[a] = 0.0;
            u2[a] = -w0[a];
        }
    }
}

fn push_complex_block(
    coo: &mut CCoo,
    dofs: &[usize],
    re_opt: Option<&[f64]>,
    im_opt: Option<&[f64]>,
) {
    if re_opt.is_none() && im_opt.is_none() {
        return;
    }
    let nloc = dofs.len();
    for (a, &r) in dofs.iter().enumerate() {
        let row = a * nloc;
        for (b, &col) in dofs.iter().enumerate() {
            let vr = re_opt.map_or(0.0, |s| s[row + b]);
            let vi = im_opt.map_or(0.0, |s| s[row + b]);
            if vr != 0.0 || vi != 0.0 {
                coo.push(r, col, c(vr, vi));
            }
        }
    }
}

/// Deterministic work-aware parallel dual-matrix assembler for complex CSR outputs, matching
/// [`assemble_pair_parallel_hp`]'s fixed-partition and sub-range reduction order.
fn assemble_pair_parallel_complex<F>(
    nc: usize,
    work_hint: usize,
    nrows: usize,
    ncols: usize,
    f: F,
) -> (CCsr, CCsr)
where
    F: Fn(std::ops::Range<usize>, &mut CCoo, &mut CCoo) + Sync,
{
    let nt = crate::par::threads_up_to(16);
    let nparts = hp_assembly_nparts(nc, work_hint);
    let chunk = nc.div_ceil(nparts).max(1);
    let _stage = crate::progress::stage(format!(
        "assembling paired complex element matrices ({nc} cells, {nt} threads)"
    ));
    let mut tl = std::time::Instant::now();
    let build_part = |t: usize| -> (CCsr, CCsr) {
        let (c0, c1) = ((t * chunk).min(nc), ((t + 1) * chunk).min(nc));
        if c0 >= c1 {
            return (CCsr::zeros(nrows, ncols), CCsr::zeros(nrows, ncols));
        }
        let sub = hp_sub_batch(c0, c1, work_hint, nc);
        let mut acc: Option<(CCsr, CCsr)> = None;
        let mut s0 = c0;
        loop {
            let s1 = (s0 + sub).min(c1);
            let mut coo_a = CCoo::new(nrows, ncols);
            let mut coo_b = CCoo::new(nrows, ncols);
            f(s0..s1, &mut coo_a, &mut coo_b);
            let part_a = coo_a.to_csr();
            drop(coo_a);
            let part_b = coo_b.to_csr();
            drop(coo_b);
            acc = Some(match acc {
                None => (part_a, part_b),
                Some((aa, bb)) => (
                    aa.add_scaled(&part_a, c(1.0, 0.0)),
                    bb.add_scaled(&part_b, c(1.0, 0.0)),
                ),
            });
            if s1 >= c1 {
                break;
            }
            s0 = s1;
        }
        acc.unwrap()
    };
    let parts: Vec<(CCsr, CCsr)> = crate::par::chunk_map(nparts, nt > 1 && nparts > 1, build_part);
    crate::progress::lap_since(
        &mut tl,
        "    assembly: fused complex element loops and per-thread CSR",
    );
    let mut parts_a = Vec::with_capacity(parts.len());
    let mut parts_b = Vec::with_capacity(parts.len());
    for (pa, pb) in parts {
        parts_a.push(pa);
        parts_b.push(pb);
    }
    let out = (CCsr::sum_all(parts_a), CCsr::sum_all(parts_b));
    crate::progress::lap_since(&mut tl, "    assembly: merge");
    out
}

/// Deterministic work-aware parallel triple-matrix assembler for complex CSR outputs, matching
/// [`assemble_pair_parallel_complex`]'s fixed-partition and sub-range reduction order.
fn assemble_triple_parallel_complex<F>(
    nc: usize,
    work_hint: usize,
    nrows: usize,
    ncols: usize,
    f: F,
) -> (CCsr, CCsr, CCsr)
where
    F: Fn(std::ops::Range<usize>, &mut CCoo, &mut CCoo, &mut CCoo) + Sync,
{
    let nt = crate::par::threads_up_to(16);
    let nparts = hp_assembly_nparts(nc, work_hint);
    let chunk = nc.div_ceil(nparts).max(1);
    let _stage = crate::progress::stage(format!(
        "assembling triple complex element matrices ({nc} cells, {nt} threads)"
    ));
    let mut tl = std::time::Instant::now();
    let build_part = |t: usize| -> (CCsr, CCsr, CCsr) {
        let (c0, c1) = ((t * chunk).min(nc), ((t + 1) * chunk).min(nc));
        if c0 >= c1 {
            return (
                CCsr::zeros(nrows, ncols),
                CCsr::zeros(nrows, ncols),
                CCsr::zeros(nrows, ncols),
            );
        }
        let sub = hp_sub_batch(c0, c1, work_hint, nc);
        let mut acc: Option<(CCsr, CCsr, CCsr)> = None;
        let mut s0 = c0;
        loop {
            let s1 = (s0 + sub).min(c1);
            let mut coo_a = CCoo::new(nrows, ncols);
            let mut coo_b = CCoo::new(nrows, ncols);
            let mut coo_c = CCoo::new(nrows, ncols);
            f(s0..s1, &mut coo_a, &mut coo_b, &mut coo_c);
            let part_a = coo_a.to_csr();
            drop(coo_a);
            let part_b = coo_b.to_csr();
            drop(coo_b);
            let part_c = coo_c.to_csr();
            drop(coo_c);
            acc = Some(match acc {
                None => (part_a, part_b, part_c),
                Some((aa, bb, cc)) => (
                    aa.add_scaled(&part_a, c(1.0, 0.0)),
                    bb.add_scaled(&part_b, c(1.0, 0.0)),
                    cc.add_scaled(&part_c, c(1.0, 0.0)),
                ),
            });
            if s1 >= c1 {
                break;
            }
            s0 = s1;
        }
        acc.unwrap()
    };
    let parts: Vec<(CCsr, CCsr, CCsr)> =
        crate::par::chunk_map(nparts, nt > 1 && nparts > 1, build_part);
    crate::progress::lap_since(
        &mut tl,
        "    assembly: fused triple complex element loops and per-thread CSR",
    );
    let mut parts_a = Vec::with_capacity(parts.len());
    let mut parts_b = Vec::with_capacity(parts.len());
    let mut parts_c = Vec::with_capacity(parts.len());
    for (pa, pb, pc) in parts {
        parts_a.push(pa);
        parts_b.push(pb);
        parts_c.push(pc);
    }
    let out = (
        CCsr::sum_all(parts_a),
        CCsr::sum_all(parts_b),
        CCsr::sum_all(parts_c),
    );
    crate::progress::lap_since(&mut tl, "    assembly: merge");
    out
}

/// Classifies cells for complex Maxwell assembly, forcing quadrature integration with
/// `(quad_degree_for(max_order, geom_order) + extra_pml_quad_deg).min(24)` on PML cells, and
/// skipping cells where `cell_mask` is `Some(mask)` with `!mask[c]`.
fn plan_cell_caches_with_pml_masked(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    cell_mask: Option<&[bool]>,
    is_pml_cell: &[bool],
    extra_pml_quad_deg: usize,
) -> (Vec<CellSlot>, Vec<RefKey>, Vec<QuadKey>) {
    let nc = mesh.n_cells();
    let mut slots = Vec::with_capacity(nc);
    let mut affine_map: HashMap<RefKey, usize> = HashMap::new();
    let mut affine_keys = Vec::new();
    let mut quad_map: HashMap<QuadKey, usize> = HashMap::new();
    let mut quad_keys = Vec::new();

    for (c, &is_pml) in is_pml_cell.iter().enumerate() {
        if cell_mask.is_some_and(|m| !m[c]) {
            slots.push(CellSlot::Affine(usize::MAX));
            continue;
        }
        let ct = mesh.cell_type(c);
        let ord = dof_map.cell_orders(mesh, c);
        let orient = dof_map.cell_orientation(c);
        let ref_key = RefKey::new(ct, &ord, orient);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        if !is_pml && is_affine_cell(&iso) {
            let idx = *affine_map.entry(ref_key).or_insert_with(|| {
                let id = affine_keys.len();
                affine_keys.push(ref_key);
                id
            });
            slots.push(CellSlot::Affine(idx));
        } else {
            let base = quad_degree_for(ref_key.max_order(), iso.geom_order());
            let q_deg = if is_pml {
                base.saturating_add(extra_pml_quad_deg).min(24)
            } else {
                base
            };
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

fn hp_work_hint_masked(
    slots: &[CellSlot],
    dof_map: &HpDofMap,
    cell_mask: Option<&[bool]>,
    scale: usize,
) -> usize {
    let Some(mask) = cell_mask else {
        return hp_work_hint(slots, dof_map, scale);
    };
    let mut active = 0usize;
    let mut max_nloc = 0usize;
    for (c, &on) in mask.iter().enumerate() {
        if on {
            active += 1;
            max_nloc = max_nloc.max(dof_map.cell_dofs(c).len().saturating_mul(scale));
        }
    }
    active.saturating_mul(max_nloc.saturating_mul(max_nloc))
}

/// Reusable per-thread scratch storage for chunked `H(curl)` quadrature DGEMM assembly.
#[derive(Default)]
struct HCurlQuadScratch {
    sn: Vec<f64>,
    sdn: Vec<[f64; 3]>,
    det_buf: Vec<f64>,
    det_w_buf: Vec<f64>,
    j_buf: Vec<[[f64; 3]; 3]>,
    jit_buf: Vec<[[f64; 3]; 3]>,
    v_buf: Vec<f64>,
    vw_buf: Vec<f64>,
}

impl HCurlQuadScratch {
    fn eval_chunk(
        &mut self,
        iso: &IsoparametricCell,
        qe: &HCurlQuadEval,
        q_start: usize,
        q_len: usize,
    ) {
        self.det_buf.resize(q_len, 0.0);
        self.det_w_buf.resize(q_len, 0.0);
        self.j_buf.resize(q_len, [[0.0; 3]; 3]);
        self.jit_buf.resize(q_len, [[0.0; 3]; 3]);
        for ql in 0..q_len {
            let q = q_start + ql;
            let jac = iso.eval_into(&qe.pts[q], &mut self.sn, &mut self.sdn);
            self.det_buf[ql] = jac.det;
            self.det_w_buf[ql] = qe.w[q] * jac.det.abs();
            self.j_buf[ql] = jac.j;
            self.jit_buf[ql] = jac.j_inv_t;
        }
    }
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

    let work_hint = hp_work_hint(&slots, dof_map, 1);
    assemble_pair_parallel_hp(nc, work_hint, n, n, |range, coo_s, coo_m| {
        let mut qs = HCurlQuadScratch::default();
        let mut se = Vec::new();
        let mut me = Vec::new();

        for c in range {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            let imu_c = inv_mu[c];
            let eps_c = eps[c];
            if imu_c == 0.0 && eps_c == 0.0 {
                continue;
            }
            se.clear();
            se.resize(nn, 0.0);
            me.clear();
            me.resize(nn, 0.0);

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac =
                        iso.eval_into(&cell_ref_center(iso.cell_type), &mut qs.sn, &mut qs.sdn);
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
                    let nq = qe.pts.len();
                    let q_block = (MAX_HCURL_VBUF_LEN / (3 * nloc).max(1)).clamp(1, nq.max(1));
                    let v_cap = q_block * 3 * nloc;
                    qs.v_buf.resize(v_cap, 0.0);
                    qs.vw_buf.resize(v_cap, 0.0);

                    let mut has_s = false;
                    let mut has_m = false;
                    let mut q_start = 0;
                    while q_start < nq {
                        let q_len = (nq - q_start).min(q_block);
                        let n_cols = 3 * q_len;
                        qs.eval_chunk(&iso, qe, q_start, q_len);
                        if imu_c != 0.0 {
                            fill_hcurl_curl_buf(
                                qe,
                                q_start,
                                nloc,
                                &qs.j_buf[..q_len],
                                &qs.det_buf[..q_len],
                                &mut qs.v_buf,
                            );
                            apply_const_scalar_to_vec_buf(
                                &qs.v_buf,
                                nloc,
                                &qs.det_w_buf[..q_len],
                                imu_c,
                                &mut qs.vw_buf,
                            );
                            let acc = if has_s { Accum::Add } else { Accum::Replace };
                            dgemm_hcurl_block(&qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut se);
                            has_s = true;
                        }
                        if eps_c != 0.0 {
                            fill_hcurl_val_buf(
                                qe,
                                q_start,
                                nloc,
                                &qs.jit_buf[..q_len],
                                &mut qs.v_buf,
                            );
                            apply_const_scalar_to_vec_buf(
                                &qs.v_buf,
                                nloc,
                                &qs.det_w_buf[..q_len],
                                eps_c,
                                &mut qs.vw_buf,
                            );
                            let acc = if has_m { Accum::Add } else { Accum::Replace };
                            dgemm_hcurl_block(&qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut me);
                            has_m = true;
                        }
                        q_start += q_len;
                    }
                    if has_s {
                        mirror_upper(&mut se, nloc);
                    }
                    if has_m {
                        mirror_upper(&mut me, nloc);
                    }
                }
            }
            if imu_c != 0.0 {
                coo_s.push_block(dofs, dofs, &se);
            }
            if eps_c != 0.0 {
                coo_m.push_block(dofs, dofs, &me);
            }
        }
    })
}

/// Assembles 3D `H(curl)` curl-curl stiffness
/// `S_{ab} = \int (\nabla \times \mathbf{w}_a)^T \mu_c^{-1} (\nabla \times \mathbf{w}_b) \, dx`
/// and mass `M_{ab} = \int \mathbf{w}_a^T \varepsilon_c \mathbf{w}_b \, dx`
/// with full real 3x3 (symmetric or non-symmetric) cell-constant material tensors.
pub fn assemble_hcurl_3d_real_aniso(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    inv_mu: &[[[f64; 3]; 3]],
    eps: &[[[f64; 3]; 3]],
) -> (Csr, Csr) {
    assert_eq!(
        mesh.dim, 3,
        "assemble_hcurl_3d_real_aniso requires a 3D mesh"
    );
    assert_eq!(
        dof_map.space,
        HpSpace::HCurl,
        "assemble_hcurl_3d_real_aniso requires HpSpace::HCurl dofmap"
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

    let work_hint = hp_work_hint(&slots, dof_map, 1);
    assemble_pair_parallel_hp(nc, work_hint, n, n, |range, coo_s, coo_m| {
        let mut qs = HCurlQuadScratch::default();
        let mut se = Vec::new();
        let mut me = Vec::new();

        for c in range {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            let imu_c = &inv_mu[c];
            let eps_c = &eps[c];
            let s_nz = !is_zero_3x3(imu_c);
            let m_nz = !is_zero_3x3(eps_c);
            if !s_nz && !m_nz {
                continue;
            }
            let sym_s = is_sym_3x3_exact(imu_c);
            let sym_m = is_sym_3x3_exact(eps_c);

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac =
                        iso.eval_into(&cell_ref_center(iso.cell_type), &mut qs.sn, &mut qs.sdn);
                    let abs_det = jac.det.abs();
                    if s_nz {
                        let a_tilde = pullback_3x3(&jac.j, imu_c, 1.0 / abs_det);
                        contract_hcurl_ref_blocks(&rb.s_blocks, nloc, &a_tilde, sym_s, &mut se);
                    }
                    if m_nz {
                        let b_tilde = pullback_3x3(&jac.j_inv_t, eps_c, abs_det);
                        contract_hcurl_ref_blocks(&rb.m_blocks, nloc, &b_tilde, sym_m, &mut me);
                    }
                }
                CellSlot::Quad(idx) => {
                    let qe = &quad_cache[idx];
                    debug_assert_eq!(qe.nloc, nloc);
                    let nq = qe.pts.len();
                    let q_block = (MAX_HCURL_VBUF_LEN / (3 * nloc).max(1)).clamp(1, nq.max(1));
                    let v_cap = q_block * 3 * nloc;
                    qs.v_buf.resize(v_cap, 0.0);
                    qs.vw_buf.resize(v_cap, 0.0);
                    if s_nz {
                        se.clear();
                        se.resize(nn, 0.0);
                    }
                    if m_nz {
                        me.clear();
                        me.resize(nn, 0.0);
                    }

                    let mut has_s = false;
                    let mut has_m = false;
                    let mut q_start = 0;
                    while q_start < nq {
                        let q_len = (nq - q_start).min(q_block);
                        let n_cols = 3 * q_len;
                        qs.eval_chunk(&iso, qe, q_start, q_len);
                        if s_nz {
                            fill_hcurl_curl_buf(
                                qe,
                                q_start,
                                nloc,
                                &qs.j_buf[..q_len],
                                &qs.det_buf[..q_len],
                                &mut qs.v_buf,
                            );
                            apply_const_tensor_to_vec_buf(
                                &qs.v_buf,
                                nloc,
                                &qs.det_w_buf[..q_len],
                                imu_c,
                                &mut qs.vw_buf,
                            );
                            let acc = if has_s { Accum::Add } else { Accum::Replace };
                            dgemm_hcurl_block(&qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut se);
                            has_s = true;
                        }
                        if m_nz {
                            fill_hcurl_val_buf(
                                qe,
                                q_start,
                                nloc,
                                &qs.jit_buf[..q_len],
                                &mut qs.v_buf,
                            );
                            apply_const_tensor_to_vec_buf(
                                &qs.v_buf,
                                nloc,
                                &qs.det_w_buf[..q_len],
                                eps_c,
                                &mut qs.vw_buf,
                            );
                            let acc = if has_m { Accum::Add } else { Accum::Replace };
                            dgemm_hcurl_block(&qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut me);
                            has_m = true;
                        }
                        q_start += q_len;
                    }
                    if has_s && sym_s {
                        mirror_upper(&mut se, nloc);
                    }
                    if has_m && sym_m {
                        mirror_upper(&mut me, nloc);
                    }
                }
            }
            if s_nz {
                coo_s.push_block(dofs, dofs, &se);
            }
            if m_nz {
                coo_m.push_block(dofs, dofs, &me);
            }
        }
    })
}

/// Assembles 3D `H(curl)` complex curl-curl stiffness
/// `S_{ab} = \int (\nabla \times \mathbf{w}_a)^T \mu^{-1} (\nabla \times \mathbf{w}_b) \, dx`
/// and mass `M_{ab} = \int \mathbf{w}_a^T \varepsilon \mathbf{w}_b \, dx`
/// with real basis functions (no conjugation), supporting full complex 3x3 (symmetric or
/// non-symmetric) anisotropic tensors and spatially varying PML cells.
///
/// - For non-PML affine cells, `eval_mats(cell, world_cell_center)` is evaluated once and
///   contracted against cached [`HCurlRefBlocks3D`] blocks.
/// - For non-PML curved/warped cells, `quad_degree_for(max_order, geom_order)` is used.
/// - For PML cells (`is_pml_cell[c] == true`), quadrature is forced with degree
///   `(quad_degree_for(max_order, geom_order) + extra_pml_quad_deg).min(24)`, evaluating
///   `eval_mats(cell, jac.x)` at every quadrature point and accumulating real/imaginary blocks
///   via factored real `faer` DGEMMs.
pub fn assemble_hcurl_3d_complex<F>(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    is_pml_cell: &[bool],
    extra_pml_quad_deg: usize,
    eval_mats: F,
) -> (CCsr, CCsr)
where
    F: Fn(usize, [f64; 3]) -> ([[C; 3]; 3], [[C; 3]; 3]) + Sync,
{
    assemble_hcurl_3d_complex_masked(
        mesh,
        dof_map,
        None,
        is_pml_cell,
        extra_pml_quad_deg,
        eval_mats,
    )
}

/// Masked variant of [`assemble_hcurl_3d_complex`] skipping cells where `cell_mask` is
/// `Some(mask)` with `!mask[c]`, avoiding cache generation, callback calls, and zero CSR entries
/// for inactive cells.
pub fn assemble_hcurl_3d_complex_masked<F>(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    cell_mask: Option<&[bool]>,
    is_pml_cell: &[bool],
    extra_pml_quad_deg: usize,
    eval_mats: F,
) -> (CCsr, CCsr)
where
    F: Fn(usize, [f64; 3]) -> ([[C; 3]; 3], [[C; 3]; 3]) + Sync,
{
    assert_eq!(mesh.dim, 3, "assemble_hcurl_3d_complex requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::HCurl,
        "assemble_hcurl_3d_complex requires HpSpace::HCurl dofmap"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        is_pml_cell.len(),
        nc,
        "is_pml_cell length must equal mesh.n_cells()"
    );
    if let Some(mask) = cell_mask {
        assert_eq!(mask.len(), nc, "cell_mask length must equal mesh.n_cells()");
    }
    let n = dof_map.n_dofs;
    if cell_mask.is_some_and(|m| !m.iter().any(|&on| on)) {
        return (CCsr::zeros(n, n), CCsr::zeros(n, n));
    }

    let (slots, affine_keys, quad_keys) =
        plan_cell_caches_with_pml_masked(mesh, dof_map, cell_mask, is_pml_cell, extra_pml_quad_deg);
    let affine_cache: Vec<HCurlRefBlocks3D> =
        crate::par::chunk_map(affine_keys.len(), affine_keys.len() > 1, |i| {
            HCurlRefBlocks3D::compute(&affine_keys[i])
        });
    let quad_cache: Vec<HCurlQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            HCurlQuadEval::compute(&quad_keys[i])
        });

    let work_hint = hp_work_hint_masked(&slots, dof_map, cell_mask, 1);
    assemble_pair_parallel_complex(nc, work_hint, n, n, |range, coo_s, coo_m| {
        let mut qs = HCurlQuadScratch::default();
        let mut imu_re_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut imu_im_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut eps_re_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut eps_im_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut se_re = Vec::new();
        let mut se_im = Vec::new();
        let mut me_re = Vec::new();
        let mut me_im = Vec::new();

        for c in range {
            if cell_mask.is_some_and(|m| !m[c]) {
                continue;
            }
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            let mut has_s_re = false;
            let mut has_s_im = false;
            let mut has_m_re = false;
            let mut has_m_im = false;

            match slots[c] {
                CellSlot::Affine(idx) => {
                    let rb = &affine_cache[idx];
                    debug_assert_eq!(rb.nloc, nloc);
                    let jac =
                        iso.eval_into(&cell_ref_center(iso.cell_type), &mut qs.sn, &mut qs.sdn);
                    let abs_det = jac.det.abs();
                    let (imu_c, eps_c) = eval_mats(c, jac.x);
                    let (imu_re, imu_im) = split_c3(&imu_c);
                    let (eps_re, eps_im) = split_c3(&eps_c);

                    if !is_zero_3x3(&imu_re) {
                        let a_re = pullback_3x3(&jac.j, &imu_re, 1.0 / abs_det);
                        contract_hcurl_ref_blocks(
                            &rb.s_blocks,
                            nloc,
                            &a_re,
                            is_sym_3x3_exact(&imu_re),
                            &mut se_re,
                        );
                        has_s_re = true;
                    }
                    if !is_zero_3x3(&imu_im) {
                        let a_im = pullback_3x3(&jac.j, &imu_im, 1.0 / abs_det);
                        contract_hcurl_ref_blocks(
                            &rb.s_blocks,
                            nloc,
                            &a_im,
                            is_sym_3x3_exact(&imu_im),
                            &mut se_im,
                        );
                        has_s_im = true;
                    }
                    if !is_zero_3x3(&eps_re) {
                        let b_re = pullback_3x3(&jac.j_inv_t, &eps_re, abs_det);
                        contract_hcurl_ref_blocks(
                            &rb.m_blocks,
                            nloc,
                            &b_re,
                            is_sym_3x3_exact(&eps_re),
                            &mut me_re,
                        );
                        has_m_re = true;
                    }
                    if !is_zero_3x3(&eps_im) {
                        let b_im = pullback_3x3(&jac.j_inv_t, &eps_im, abs_det);
                        contract_hcurl_ref_blocks(
                            &rb.m_blocks,
                            nloc,
                            &b_im,
                            is_sym_3x3_exact(&eps_im),
                            &mut me_im,
                        );
                        has_m_im = true;
                    }
                }
                CellSlot::Quad(idx) => {
                    let qe = &quad_cache[idx];
                    debug_assert_eq!(qe.nloc, nloc);
                    let nq = qe.pts.len();
                    let q_block = (MAX_HCURL_VBUF_LEN / (3 * nloc).max(1)).clamp(1, nq.max(1));
                    let v_cap = q_block * 3 * nloc;
                    qs.v_buf.resize(v_cap, 0.0);
                    qs.vw_buf.resize(v_cap, 0.0);
                    qs.det_buf.resize(q_block, 0.0);
                    qs.det_w_buf.resize(q_block, 0.0);
                    qs.j_buf.resize(q_block, [[0.0; 3]; 3]);
                    qs.jit_buf.resize(q_block, [[0.0; 3]; 3]);
                    imu_re_buf.resize(q_block, [[0.0; 3]; 3]);
                    imu_im_buf.resize(q_block, [[0.0; 3]; 3]);
                    eps_re_buf.resize(q_block, [[0.0; 3]; 3]);
                    eps_im_buf.resize(q_block, [[0.0; 3]; 3]);

                    let mut sym_s_re = true;
                    let mut sym_s_im = true;
                    let mut sym_m_re = true;
                    let mut sym_m_im = true;

                    let mut q_start = 0;
                    while q_start < nq {
                        let q_len = (nq - q_start).min(q_block);
                        let n_cols = 3 * q_len;
                        let mut any_s_re = false;
                        let mut any_s_im = false;
                        let mut any_m_re = false;
                        let mut any_m_im = false;

                        for ql in 0..q_len {
                            let q = q_start + ql;
                            let jac = iso.eval_into(&qe.pts[q], &mut qs.sn, &mut qs.sdn);
                            qs.det_buf[ql] = jac.det;
                            qs.det_w_buf[ql] = qe.w[q] * jac.det.abs();
                            qs.j_buf[ql] = jac.j;
                            qs.jit_buf[ql] = jac.j_inv_t;
                            let (imu_q, eps_q) = eval_mats(c, jac.x);
                            let (sr, si) = split_c3(&imu_q);
                            let (mr, mi) = split_c3(&eps_q);
                            imu_re_buf[ql] = sr;
                            imu_im_buf[ql] = si;
                            eps_re_buf[ql] = mr;
                            eps_im_buf[ql] = mi;
                            if !is_zero_3x3(&sr) {
                                any_s_re = true;
                                sym_s_re &= is_sym_3x3_exact(&sr);
                            }
                            if !is_zero_3x3(&si) {
                                any_s_im = true;
                                sym_s_im &= is_sym_3x3_exact(&si);
                            }
                            if !is_zero_3x3(&mr) {
                                any_m_re = true;
                                sym_m_re &= is_sym_3x3_exact(&mr);
                            }
                            if !is_zero_3x3(&mi) {
                                any_m_im = true;
                                sym_m_im &= is_sym_3x3_exact(&mi);
                            }
                        }

                        if any_s_re || any_s_im {
                            fill_hcurl_curl_buf(
                                qe,
                                q_start,
                                nloc,
                                &qs.j_buf[..q_len],
                                &qs.det_buf[..q_len],
                                &mut qs.v_buf,
                            );
                            if any_s_re {
                                if !has_s_re {
                                    se_re.clear();
                                    se_re.resize(nn, 0.0);
                                }
                                apply_qp_tensor_to_vec_buf(
                                    &qs.v_buf,
                                    nloc,
                                    &qs.det_w_buf[..q_len],
                                    &imu_re_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                                let acc = if has_s_re { Accum::Add } else { Accum::Replace };
                                dgemm_hcurl_block(
                                    &qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut se_re,
                                );
                                has_s_re = true;
                            }
                            if any_s_im {
                                if !has_s_im {
                                    se_im.clear();
                                    se_im.resize(nn, 0.0);
                                }
                                apply_qp_tensor_to_vec_buf(
                                    &qs.v_buf,
                                    nloc,
                                    &qs.det_w_buf[..q_len],
                                    &imu_im_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                                let acc = if has_s_im { Accum::Add } else { Accum::Replace };
                                dgemm_hcurl_block(
                                    &qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut se_im,
                                );
                                has_s_im = true;
                            }
                        }

                        if any_m_re || any_m_im {
                            fill_hcurl_val_buf(
                                qe,
                                q_start,
                                nloc,
                                &qs.jit_buf[..q_len],
                                &mut qs.v_buf,
                            );
                            if any_m_re {
                                if !has_m_re {
                                    me_re.clear();
                                    me_re.resize(nn, 0.0);
                                }
                                apply_qp_tensor_to_vec_buf(
                                    &qs.v_buf,
                                    nloc,
                                    &qs.det_w_buf[..q_len],
                                    &eps_re_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                                let acc = if has_m_re { Accum::Add } else { Accum::Replace };
                                dgemm_hcurl_block(
                                    &qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut me_re,
                                );
                                has_m_re = true;
                            }
                            if any_m_im {
                                if !has_m_im {
                                    me_im.clear();
                                    me_im.resize(nn, 0.0);
                                }
                                apply_qp_tensor_to_vec_buf(
                                    &qs.v_buf,
                                    nloc,
                                    &qs.det_w_buf[..q_len],
                                    &eps_im_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                                let acc = if has_m_im { Accum::Add } else { Accum::Replace };
                                dgemm_hcurl_block(
                                    &qs.v_buf, &qs.vw_buf, nloc, n_cols, acc, &mut me_im,
                                );
                                has_m_im = true;
                            }
                        }
                        q_start += q_len;
                    }

                    if has_s_re && sym_s_re {
                        mirror_upper(&mut se_re, nloc);
                    }
                    if has_s_im && sym_s_im {
                        mirror_upper(&mut se_im, nloc);
                    }
                    if has_m_re && sym_m_re {
                        mirror_upper(&mut me_re, nloc);
                    }
                    if has_m_im && sym_m_im {
                        mirror_upper(&mut me_im, nloc);
                    }
                }
            }

            push_complex_block(
                coo_s,
                dofs,
                has_s_re.then_some(se_re.as_slice()),
                has_s_im.then_some(se_im.as_slice()),
            );
            push_complex_block(
                coo_m,
                dofs,
                has_m_re.then_some(me_re.as_slice()),
                has_m_im.then_some(me_im.as_slice()),
            );
        }
    })
}

/// Assembles 3D `H(curl)` complex Floquet-Bloch quadratic pencil matrices `(A0, A1, A2)` for
/// propagation along `+y` with physical field `E(x, y, z) = w(x, y, z) exp(-i k_y y)` and
/// dimensionless eigenvalue `nu = k_y / k0 = n_B` solving `(A0 + nu A1 + nu^2 A2) u = 0`.
///
/// Defining `u_a = y_hat x w_a = [w_a[2], 0.0, -w_a[0]]` and `c_a = curl w_a`, the bilinear forms
/// (with real basis functions, no conjugation) match `nyx_ems::mixed_ops::add_bloch_point_c3`:
/// - `A0_{ab} = \int [ c_a^T (mu^{-1} / k0^2) c_b - w_a^T eps w_b ] dV`
/// - `A1_{ab} = \int (i / k0) [ u_a^T mu^{-1} c_b - c_a^T mu^{-1} u_b ] dV`
/// - `A2_{ab} = \int u_a^T mu^{-1} u_b dV`
///
/// **`eval_mats` contract (matching [`assemble_hcurl_3d_complex`]):**
/// `eval_mats(cell, world_point)` returns `(mu_inv, eps)` as complex `3x3` tensors
/// `([[C; 3]; 3], [[C; 3]; 3])`.
///
/// - On non-PML affine cells, `eval_mats(cell, world_cell_center)` and the cell Jacobian are
///   evaluated once per cell and integrated with quadrature degree `2 * max_order + 2`.
/// - On curved/warped non-PML cells, quadrature degree `quad_degree_for(max_order, geom_order)`
///   is used with per-point Jacobians and `eval_mats`.
/// - On PML cells (`is_pml_cell[c] == true`), quadrature degree
///   `(quad_degree_for(max_order, geom_order) + extra_pml_quad_deg).min(24)` is used.
pub fn assemble_hcurl_3d_bloch<F>(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    k0: f64,
    is_pml_cell: &[bool],
    extra_pml_quad_deg: usize,
    eval_mats: F,
) -> (CCsr, CCsr, CCsr)
where
    F: Fn(usize, [f64; 3]) -> ([[C; 3]; 3], [[C; 3]; 3]) + Sync,
{
    assert_eq!(mesh.dim, 3, "assemble_hcurl_3d_bloch requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::HCurl,
        "assemble_hcurl_3d_bloch requires HpSpace::HCurl dofmap"
    );
    assert!(
        k0 > 0.0 && k0.is_finite(),
        "assemble_hcurl_3d_bloch requires positive finite k0"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        is_pml_cell.len(),
        nc,
        "is_pml_cell length must equal mesh.n_cells()"
    );
    let n = dof_map.n_dofs;
    let inv_k0 = 1.0 / k0;
    let inv_k0_2 = inv_k0 * inv_k0;

    let mut quad_slots = Vec::with_capacity(nc);
    let mut is_const_cell = Vec::with_capacity(nc);
    let mut quad_map: HashMap<QuadKey, usize> = HashMap::new();
    let mut quad_keys = Vec::new();
    let mut max_nloc = 0usize;
    for (c, &is_pml) in is_pml_cell.iter().enumerate() {
        let ct = mesh.cell_type(c);
        let ord = dof_map.cell_orders(mesh, c);
        let orient = dof_map.cell_orientation(c);
        let ref_key = RefKey::new(ct, &ord, orient);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        let is_const = !is_pml && is_affine_cell(&iso);
        let base = quad_degree_for(ref_key.max_order(), iso.geom_order());
        let q_deg = if is_pml {
            base.saturating_add(extra_pml_quad_deg).min(24)
        } else {
            base
        };
        let qk = QuadKey { ref_key, q_deg };
        let idx = *quad_map.entry(qk).or_insert_with(|| {
            let id = quad_keys.len();
            quad_keys.push(qk);
            id
        });
        quad_slots.push(idx);
        is_const_cell.push(is_const);
        max_nloc = max_nloc.max(dof_map.cell_dofs(c).len());
    }
    let quad_cache: Vec<HCurlQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            HCurlQuadEval::compute(&quad_keys[i])
        });
    let work_hint = nc.saturating_mul(max_nloc.saturating_mul(max_nloc));

    #[inline]
    fn acc_flag(has: &mut bool, buf: &mut Vec<f64>, nn: usize) -> Accum {
        if *has {
            Accum::Add
        } else {
            buf.clear();
            buf.resize(nn, 0.0);
            *has = true;
            Accum::Replace
        }
    }

    assemble_triple_parallel_complex(nc, work_hint, n, n, |range, coo_a0, coo_a1, coo_a2| {
        let mut qs = HCurlQuadScratch::default();
        let mut c_buf: Vec<f64> = Vec::new();
        let mut u_buf: Vec<f64> = Vec::new();
        let mut t_buf: Vec<f64> = Vec::new();
        let mut imu_re_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut imu_im_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut eps_re_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut eps_im_buf: Vec<[[f64; 3]; 3]> = Vec::new();
        let mut a0_re = Vec::new();
        let mut a0_im = Vec::new();
        let mut a1_re = Vec::new();
        let mut a1_im = Vec::new();
        let mut a2_re = Vec::new();
        let mut a2_im = Vec::new();

        for c in range {
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let nn = nloc * nloc;
            let qe = &quad_cache[quad_slots[c]];
            debug_assert_eq!(qe.nloc, nloc);
            let nq = qe.pts.len();
            let q_block = (MAX_HCURL_VBUF_LEN / (3 * nloc).max(1)).clamp(1, nq.max(1));
            let v_cap = q_block * 3 * nloc;

            qs.v_buf.resize(v_cap, 0.0);
            qs.vw_buf.resize(v_cap, 0.0);
            c_buf.resize(v_cap, 0.0);
            u_buf.resize(v_cap, 0.0);
            qs.det_buf.resize(q_block, 0.0);
            qs.det_w_buf.resize(q_block, 0.0);
            qs.j_buf.resize(q_block, [[0.0; 3]; 3]);
            qs.jit_buf.resize(q_block, [[0.0; 3]; 3]);
            imu_re_buf.resize(q_block, [[0.0; 3]; 3]);
            imu_im_buf.resize(q_block, [[0.0; 3]; 3]);
            eps_re_buf.resize(q_block, [[0.0; 3]; 3]);
            eps_im_buf.resize(q_block, [[0.0; 3]; 3]);

            let mut has_a0_re = false;
            let mut has_a0_im = false;
            let mut has_a1_re = false;
            let mut has_a1_im = false;
            let mut has_a2_re = false;
            let mut has_a2_im = false;
            let mut sym_m_re = true;
            let mut sym_m_im = true;
            let mut sym_e_re = true;
            let mut sym_e_im = true;

            let is_const = is_const_cell[c];
            let mut const_abs_det = 0.0_f64;
            let mut const_mr = [[0.0; 3]; 3];
            let mut const_mi = [[0.0; 3]; 3];
            let mut const_er = [[0.0; 3]; 3];
            let mut const_ei = [[0.0; 3]; 3];
            let mut const_any_mr = false;
            let mut const_any_mi = false;
            let mut const_any_er = false;
            let mut const_any_ei = false;
            let mut const_sym_mr = true;
            let mut const_sym_mi = true;

            if is_const {
                let jac = iso.eval_into(&cell_ref_center(iso.cell_type), &mut qs.sn, &mut qs.sdn);
                const_abs_det = jac.det.abs();
                let (imu_q, eps_q) = eval_mats(c, jac.x);
                (const_mr, const_mi) = split_c3(&imu_q);
                (const_er, const_ei) = split_c3(&eps_q);
                const_any_mr = !is_zero_3x3(&const_mr);
                const_any_mi = !is_zero_3x3(&const_mi);
                const_any_er = !is_zero_3x3(&const_er);
                const_any_ei = !is_zero_3x3(&const_ei);
                if !const_any_mr && !const_any_mi && !const_any_er && !const_any_ei {
                    continue;
                }
                const_sym_mr = is_sym_3x3_exact(&const_mr);
                const_sym_mi = is_sym_3x3_exact(&const_mi);
                if const_any_mr {
                    sym_m_re = const_sym_mr;
                }
                if const_any_mi {
                    sym_m_im = const_sym_mi;
                }
                if const_any_er {
                    sym_e_re = is_sym_3x3_exact(&const_er);
                }
                if const_any_ei {
                    sym_e_im = is_sym_3x3_exact(&const_ei);
                }
                qs.det_buf[..q_block].fill(jac.det);
                qs.j_buf[..q_block].fill(jac.j);
                qs.jit_buf[..q_block].fill(jac.j_inv_t);
            }

            let mut q_start = 0;
            while q_start < nq {
                let q_len = (nq - q_start).min(q_block);
                let n_cols = 3 * q_len;
                let (any_mr, any_mi, any_er, any_ei, chunk_sym_mr, chunk_sym_mi) = if is_const {
                    for ql in 0..q_len {
                        qs.det_w_buf[ql] = qe.w[q_start + ql] * const_abs_det;
                    }
                    (
                        const_any_mr,
                        const_any_mi,
                        const_any_er,
                        const_any_ei,
                        const_sym_mr,
                        const_sym_mi,
                    )
                } else {
                    let mut amr = false;
                    let mut ami = false;
                    let mut aer = false;
                    let mut aei = false;
                    let mut smr = true;
                    let mut smi = true;
                    for ql in 0..q_len {
                        let q = q_start + ql;
                        let jac = iso.eval_into(&qe.pts[q], &mut qs.sn, &mut qs.sdn);
                        qs.det_buf[ql] = jac.det;
                        qs.det_w_buf[ql] = qe.w[q] * jac.det.abs();
                        qs.j_buf[ql] = jac.j;
                        qs.jit_buf[ql] = jac.j_inv_t;
                        let (imu_q, eps_q) = eval_mats(c, jac.x);
                        let (mr, mi) = split_c3(&imu_q);
                        let (er, ei) = split_c3(&eps_q);
                        imu_re_buf[ql] = mr;
                        imu_im_buf[ql] = mi;
                        eps_re_buf[ql] = er;
                        eps_im_buf[ql] = ei;
                        if !is_zero_3x3(&mr) {
                            amr = true;
                            let s = is_sym_3x3_exact(&mr);
                            smr &= s;
                            sym_m_re &= s;
                        }
                        if !is_zero_3x3(&mi) {
                            ami = true;
                            let s = is_sym_3x3_exact(&mi);
                            smi &= s;
                            sym_m_im &= s;
                        }
                        if !is_zero_3x3(&er) {
                            aer = true;
                            sym_e_re &= is_sym_3x3_exact(&er);
                        }
                        if !is_zero_3x3(&ei) {
                            aei = true;
                            sym_e_im &= is_sym_3x3_exact(&ei);
                        }
                    }
                    (amr, ami, aer, aei, smr, smi)
                };

                if any_mr || any_mi || any_er || any_ei {
                    fill_hcurl_val_buf(qe, q_start, nloc, &qs.jit_buf[..q_len], &mut qs.v_buf);
                }
                if any_mr || any_mi {
                    fill_hcurl_curl_buf(
                        qe,
                        q_start,
                        nloc,
                        &qs.j_buf[..q_len],
                        &qs.det_buf[..q_len],
                        &mut c_buf,
                    );
                    fill_hcurl_y_cross_buf(&qs.v_buf, nloc, q_len, &mut u_buf);
                    let dw = &qs.det_w_buf[..q_len];

                    if any_mr {
                        if is_const {
                            apply_const_tensor_to_vec_buf(
                                &c_buf,
                                nloc,
                                dw,
                                &const_mr,
                                &mut qs.vw_buf,
                            );
                        } else {
                            apply_qp_tensor_to_vec_buf(
                                &c_buf,
                                nloc,
                                dw,
                                &imu_re_buf[..q_len],
                                &mut qs.vw_buf,
                            );
                        }
                        let acc0 = acc_flag(&mut has_a0_re, &mut a0_re, nn);
                        dgemm_hcurl_block_scaled(
                            &c_buf, &qs.vw_buf, nloc, n_cols, inv_k0_2, acc0, &mut a0_re,
                        );
                        t_buf.resize(nn, 0.0);
                        dgemm_hcurl_block_scaled(
                            &u_buf,
                            &qs.vw_buf,
                            nloc,
                            n_cols,
                            inv_k0,
                            Accum::Replace,
                            &mut t_buf,
                        );
                        if !has_a1_im {
                            a1_im.clear();
                            a1_im.resize(nn, 0.0);
                            has_a1_im = true;
                        }
                        if chunk_sym_mr {
                            for a in 0..nloc {
                                let row = a * nloc;
                                for b in 0..nloc {
                                    a1_im[row + b] += t_buf[row + b] - t_buf[b * nloc + a];
                                }
                            }
                            if is_const {
                                apply_const_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &const_mr,
                                    &mut qs.vw_buf,
                                );
                            } else {
                                apply_qp_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &imu_re_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                            }
                        } else {
                            for i in 0..nn {
                                a1_im[i] += t_buf[i];
                            }
                            if is_const {
                                apply_const_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &const_mr,
                                    &mut qs.vw_buf,
                                );
                            } else {
                                apply_qp_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &imu_re_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                            }
                            dgemm_hcurl_block_scaled(
                                &c_buf,
                                &qs.vw_buf,
                                nloc,
                                n_cols,
                                -inv_k0,
                                Accum::Add,
                                &mut a1_im,
                            );
                        }
                        let acc2 = acc_flag(&mut has_a2_re, &mut a2_re, nn);
                        dgemm_hcurl_block_scaled(
                            &u_buf, &qs.vw_buf, nloc, n_cols, 1.0, acc2, &mut a2_re,
                        );
                    }

                    if any_mi {
                        if is_const {
                            apply_const_tensor_to_vec_buf(
                                &c_buf,
                                nloc,
                                dw,
                                &const_mi,
                                &mut qs.vw_buf,
                            );
                        } else {
                            apply_qp_tensor_to_vec_buf(
                                &c_buf,
                                nloc,
                                dw,
                                &imu_im_buf[..q_len],
                                &mut qs.vw_buf,
                            );
                        }
                        let acc0 = acc_flag(&mut has_a0_im, &mut a0_im, nn);
                        dgemm_hcurl_block_scaled(
                            &c_buf, &qs.vw_buf, nloc, n_cols, inv_k0_2, acc0, &mut a0_im,
                        );
                        t_buf.resize(nn, 0.0);
                        dgemm_hcurl_block_scaled(
                            &u_buf,
                            &qs.vw_buf,
                            nloc,
                            n_cols,
                            -inv_k0,
                            Accum::Replace,
                            &mut t_buf,
                        );
                        if !has_a1_re {
                            a1_re.clear();
                            a1_re.resize(nn, 0.0);
                            has_a1_re = true;
                        }
                        if chunk_sym_mi {
                            for a in 0..nloc {
                                let row = a * nloc;
                                for b in 0..nloc {
                                    a1_re[row + b] += t_buf[row + b] - t_buf[b * nloc + a];
                                }
                            }
                            if is_const {
                                apply_const_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &const_mi,
                                    &mut qs.vw_buf,
                                );
                            } else {
                                apply_qp_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &imu_im_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                            }
                        } else {
                            for i in 0..nn {
                                a1_re[i] += t_buf[i];
                            }
                            if is_const {
                                apply_const_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &const_mi,
                                    &mut qs.vw_buf,
                                );
                            } else {
                                apply_qp_tensor_to_vec_buf(
                                    &u_buf,
                                    nloc,
                                    dw,
                                    &imu_im_buf[..q_len],
                                    &mut qs.vw_buf,
                                );
                            }
                            dgemm_hcurl_block_scaled(
                                &c_buf,
                                &qs.vw_buf,
                                nloc,
                                n_cols,
                                inv_k0,
                                Accum::Add,
                                &mut a1_re,
                            );
                        }
                        let acc2 = acc_flag(&mut has_a2_im, &mut a2_im, nn);
                        dgemm_hcurl_block_scaled(
                            &u_buf, &qs.vw_buf, nloc, n_cols, 1.0, acc2, &mut a2_im,
                        );
                    }
                }

                let dw = &qs.det_w_buf[..q_len];
                if any_er {
                    if is_const {
                        apply_const_tensor_to_vec_buf(
                            &qs.v_buf,
                            nloc,
                            dw,
                            &const_er,
                            &mut qs.vw_buf,
                        );
                    } else {
                        apply_qp_tensor_to_vec_buf(
                            &qs.v_buf,
                            nloc,
                            dw,
                            &eps_re_buf[..q_len],
                            &mut qs.vw_buf,
                        );
                    }
                    let acc0 = acc_flag(&mut has_a0_re, &mut a0_re, nn);
                    dgemm_hcurl_block_scaled(
                        &qs.v_buf, &qs.vw_buf, nloc, n_cols, -1.0, acc0, &mut a0_re,
                    );
                }
                if any_ei {
                    if is_const {
                        apply_const_tensor_to_vec_buf(
                            &qs.v_buf,
                            nloc,
                            dw,
                            &const_ei,
                            &mut qs.vw_buf,
                        );
                    } else {
                        apply_qp_tensor_to_vec_buf(
                            &qs.v_buf,
                            nloc,
                            dw,
                            &eps_im_buf[..q_len],
                            &mut qs.vw_buf,
                        );
                    }
                    let acc0 = acc_flag(&mut has_a0_im, &mut a0_im, nn);
                    dgemm_hcurl_block_scaled(
                        &qs.v_buf, &qs.vw_buf, nloc, n_cols, -1.0, acc0, &mut a0_im,
                    );
                }

                q_start += q_len;
            }

            if has_a0_re && sym_m_re && sym_e_re {
                mirror_upper(&mut a0_re, nloc);
            }
            if has_a0_im && sym_m_im && sym_e_im {
                mirror_upper(&mut a0_im, nloc);
            }
            if has_a2_re && sym_m_re {
                mirror_upper(&mut a2_re, nloc);
            }
            if has_a2_im && sym_m_im {
                mirror_upper(&mut a2_im, nloc);
            }

            push_complex_block(
                coo_a0,
                dofs,
                has_a0_re.then_some(a0_re.as_slice()),
                has_a0_im.then_some(a0_im.as_slice()),
            );
            push_complex_block(
                coo_a1,
                dofs,
                has_a1_re.then_some(a1_re.as_slice()),
                has_a1_im.then_some(a1_im.as_slice()),
            );
            push_complex_block(
                coo_a2,
                dofs,
                has_a2_re.then_some(a2_re.as_slice()),
                has_a2_im.then_some(a2_im.as_slice()),
            );
        }
    })
}

// ---------------------------------------------------------------------------
// Elementwise bilinear contraction helpers (adjoint & topology sensitivities)
// ---------------------------------------------------------------------------

/// Builds per-cell quadrature slots keyed by masked `(RefKey, q_deg)` for `cells`.
fn plan_subset_quad_cache(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    cells: &[usize],
) -> (Vec<usize>, Vec<QuadKey>) {
    let mut slots = Vec::with_capacity(cells.len());
    let mut quad_map: HashMap<QuadKey, usize> = HashMap::new();
    let mut quad_keys = Vec::new();
    for &c in cells {
        let ct = mesh.cell_type(c);
        let ord = dof_map.cell_orders(mesh, c);
        let orient = dof_map.cell_orientation(c);
        let ref_key = RefKey::new(ct, &ord, orient);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        let q_deg = quad_degree_for(ref_key.max_order(), iso.geom_order());
        let qk = QuadKey { ref_key, q_deg };
        let idx = *quad_map.entry(qk).or_insert_with(|| {
            let id = quad_keys.len();
            quad_keys.push(qk);
            id
        });
        slots.push(idx);
    }
    (slots, quad_keys)
}

/// Evaluates elementwise scalar gradient contractions `\int_{\Omega_c} (\nabla u) \cdot (\nabla v) \, dV`
/// for each cell `c` in `cells`, supporting mixed cell shapes, straight/curved geometries, and
/// uniform or variable [`CellOrders`].
pub fn hp_cell_scalar_grad_dots(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    u: &[f64],
    v: &[f64],
    cells: &[usize],
) -> Vec<f64> {
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "hp_cell_scalar_grad_dots requires H1 dofmap"
    );
    assert_eq!(u.len(), dof_map.n_dofs);
    assert_eq!(v.len(), dof_map.n_dofs);
    let dim = mesh.dim;
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c = cells[pos];
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let mut acc = 0.0;
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(&xi[..dim], &mut sn, &mut sdn);
                let base = q * nloc;
                let mut gu_ref = [0.0; 3];
                let mut gv_ref = [0.0; 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let ua = u[gd];
                    let va = v[gd];
                    let ga = qe.grads[base + a];
                    for k in 0..dim {
                        gu_ref[k] += ua * ga[k];
                        gv_ref[k] += va * ga[k];
                    }
                }
                let gu = jac.map_grad(gu_ref);
                let gv = jac.map_grad(gv_ref);
                let mut dot = 0.0;
                for k in 0..dim {
                    dot += gu[k] * gv[k];
                }
                acc += wq * jac.det.abs() * dot;
            }
            out.push(acc);
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Evaluates elementwise scalar integrals `\int_{\Omega_c} u \, dV` for each cell `c` in `cells`.
pub fn hp_cell_scalar_int(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    u: &[f64],
    cells: &[usize],
) -> Vec<f64> {
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "hp_cell_scalar_int requires H1 dofmap"
    );
    assert_eq!(u.len(), dof_map.n_dofs);
    let dim = mesh.dim;
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c = cells[pos];
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let mut acc = 0.0;
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(&xi[..dim], &mut sn, &mut sdn);
                let vals_q = &qe.vals[q * nloc..(q + 1) * nloc];
                let mut uq = 0.0;
                for (a, &gd) in dofs.iter().enumerate() {
                    uq += u[gd] * vals_q[a];
                }
                acc += wq * jac.det.abs() * uq;
            }
            out.push(acc);
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Evaluates elementwise 3D elastic strain-energy contractions
/// `\int_{\Omega_c} \varepsilon(u)^T C_c \varepsilon(v) \, dV` for interleaved displacement
/// vectors `u`, `v` (length `3 * dof_map.n_dofs`), matching [`assemble_h1_elastic_3d`].
pub fn hp_cell_elastic_strain_dots(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    c_voigt: &[[[f64; 6]; 6]],
    u: &[f64],
    v: &[f64],
    cells: &[usize],
) -> Vec<f64> {
    assert_eq!(
        mesh.dim, 3,
        "hp_cell_elastic_strain_dots requires a 3D mesh"
    );
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "hp_cell_elastic_strain_dots requires H1 dofmap"
    );
    assert_eq!(c_voigt.len(), mesh.n_cells());
    assert_eq!(u.len(), 3 * dof_map.n_dofs);
    assert_eq!(v.len(), 3 * dof_map.n_dofs);
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c = cells[pos];
            let cv = &c_voigt[c];
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let mut acc = 0.0;
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                let base = q * nloc;
                let mut du = [[0.0; 3]; 3];
                let mut dv = [[0.0; 3]; 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let ga = jac.map_grad(qe.grads[base + a]);
                    let b0 = 3 * gd;
                    for i in 0..3 {
                        let ui = u[b0 + i];
                        let vi = v[b0 + i];
                        for k in 0..3 {
                            du[i][k] += ui * ga[k];
                            dv[i][k] += vi * ga[k];
                        }
                    }
                }
                let eu = [
                    du[0][0],
                    du[1][1],
                    du[2][2],
                    du[0][1] + du[1][0],
                    du[1][2] + du[2][1],
                    du[0][2] + du[2][0],
                ];
                let ev = [
                    dv[0][0],
                    dv[1][1],
                    dv[2][2],
                    dv[0][1] + dv[1][0],
                    dv[1][2] + dv[2][1],
                    dv[0][2] + dv[2][0],
                ];
                let mut dot_q = 0.0;
                for s in 0..6 {
                    let mut row = 0.0;
                    for t in 0..6 {
                        row += cv[s][t] * ev[t];
                    }
                    dot_q += eu[s] * row;
                }
                acc += wq * jac.det.abs() * dot_q;
            }
            out.push(acc);
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Evaluates elementwise 3D vector mass contractions `\int_{\Omega_c} \rho_c (u \cdot v) \, dV`
/// for interleaved displacement vectors `u`, `v` (length `3 * dof_map.n_dofs`).
pub fn hp_cell_vector_mass_dots(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    rho: &[f64],
    u: &[f64],
    v: &[f64],
    cells: &[usize],
) -> Vec<f64> {
    assert_eq!(mesh.dim, 3, "hp_cell_vector_mass_dots requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "hp_cell_vector_mass_dots requires H1 dofmap"
    );
    assert_eq!(rho.len(), mesh.n_cells());
    assert_eq!(u.len(), 3 * dof_map.n_dofs);
    assert_eq!(v.len(), 3 * dof_map.n_dofs);
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<H1MassQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1MassQuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c = cells[pos];
            let rc = rho[c];
            if rc == 0.0 {
                out.push(0.0);
                continue;
            }
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            let mut acc = 0.0;
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                let vals_q = &qe.vals[q * nloc..(q + 1) * nloc];
                let mut uq = [0.0; 3];
                let mut vq = [0.0; 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let na = vals_q[a];
                    let b0 = 3 * gd;
                    for i in 0..3 {
                        uq[i] += na * u[b0 + i];
                        vq[i] += na * v[b0 + i];
                    }
                }
                acc += wq * jac.det.abs() * (uq[0] * vq[0] + uq[1] * vq[1] + uq[2] * vq[2]);
            }
            out.push(rc * acc);
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Evaluates elementwise complex 3D elastic strain and mass contractions
/// `(\int_{\Omega_c} \varepsilon(y)^H C_c \varepsilon(x) \, dV, \int_{\Omega_c} \rho_c (y^H x) \, dV)`
/// for interleaved complex displacement vectors `y`, `x` (length `3 * dof_map.n_dofs`).
pub fn hp_cell_elastic_complex_dots(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    c_voigt: &[[[f64; 6]; 6]],
    rho: &[f64],
    y: &[C],
    x: &[C],
    cells: &[usize],
) -> Vec<(C, C)> {
    assert_eq!(
        mesh.dim, 3,
        "hp_cell_elastic_complex_dots requires a 3D mesh"
    );
    assert_eq!(
        dof_map.space,
        HpSpace::H1,
        "hp_cell_elastic_complex_dots requires H1 dofmap"
    );
    assert_eq!(c_voigt.len(), mesh.n_cells());
    assert_eq!(rho.len(), mesh.n_cells());
    assert_eq!(y.len(), 3 * dof_map.n_dofs);
    assert_eq!(x.len(), 3 * dof_map.n_dofs);
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<H1QuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            H1QuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c_idx = cells[pos];
            let cv = &c_voigt[c_idx];
            let rc = rho[c_idx];
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c_idx);
            let dofs = dof_map.cell_dofs(c_idx);
            let nloc = dofs.len();
            let mut k_acc = c(0.0, 0.0);
            let mut m_acc = c(0.0, 0.0);
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                let det_w = wq * jac.det.abs();
                let base = q * nloc;
                let vals_q = &qe.vals[base..base + nloc];
                let mut dy = [[c(0.0, 0.0); 3]; 3];
                let mut dx = [[c(0.0, 0.0); 3]; 3];
                let mut yq = [c(0.0, 0.0); 3];
                let mut xq = [c(0.0, 0.0); 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let ga = jac.map_grad(qe.grads[base + a]);
                    let na = vals_q[a];
                    let b0 = 3 * gd;
                    for i in 0..3 {
                        let yi = y[b0 + i];
                        let xi_v = x[b0 + i];
                        yq[i] += yi * na;
                        xq[i] += xi_v * na;
                        for k in 0..3 {
                            dy[i][k] += yi * ga[k];
                            dx[i][k] += xi_v * ga[k];
                        }
                    }
                }
                let ey = [
                    dy[0][0],
                    dy[1][1],
                    dy[2][2],
                    dy[0][1] + dy[1][0],
                    dy[1][2] + dy[2][1],
                    dy[0][2] + dy[2][0],
                ];
                let ex = [
                    dx[0][0],
                    dx[1][1],
                    dx[2][2],
                    dx[0][1] + dx[1][0],
                    dx[1][2] + dx[2][1],
                    dx[0][2] + dx[2][0],
                ];
                let mut kq = c(0.0, 0.0);
                for s in 0..6 {
                    let mut row = c(0.0, 0.0);
                    for t in 0..6 {
                        row += ex[t] * cv[s][t];
                    }
                    kq += ey[s].conj() * row;
                }
                k_acc += kq * det_w;
                let mq = yq[0].conj() * xq[0] + yq[1].conj() * xq[1] + yq[2].conj() * xq[2];
                m_acc += mq * det_w;
            }
            out.push((k_acc, m_acc * rc));
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Evaluates elementwise 3D `H(curl)` curl-curl contractions
/// `\int_{\Omega_c} (\nabla \times y)^* \cdot (\nabla \times x) \, dV` when `conj_first` is `true`,
/// or the unconjugated bilinear form `\int_{\Omega_c} (\nabla \times y) \cdot (\nabla \times x) \, dV`
/// when `conj_first` is `false`.
pub fn hp_cell_hcurl_curl_dots(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    y: &[C],
    x: &[C],
    conj_first: bool,
    cells: &[usize],
) -> Vec<C> {
    assert_eq!(mesh.dim, 3, "hp_cell_hcurl_curl_dots requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::HCurl,
        "hp_cell_hcurl_curl_dots requires HCurl dofmap"
    );
    assert_eq!(y.len(), dof_map.n_dofs);
    assert_eq!(x.len(), dof_map.n_dofs);
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<HCurlQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            HCurlQuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c_idx = cells[pos];
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c_idx);
            let dofs = dof_map.cell_dofs(c_idx);
            let nloc = dofs.len();
            let mut acc = c(0.0, 0.0);
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                let inv_det = 1.0 / jac.det;
                let base = q * nloc;
                let mut cy_ref = [c(0.0, 0.0); 3];
                let mut cx_ref = [c(0.0, 0.0); 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let ya = y[gd];
                    let xa = x[gd];
                    let cr = qe.curls[base + a];
                    for k in 0..3 {
                        cy_ref[k] += ya * cr[k];
                        cx_ref[k] += xa * cr[k];
                    }
                }
                let mut cy = [c(0.0, 0.0); 3];
                let mut cx = [c(0.0, 0.0); 3];
                for r in 0..3 {
                    let mut sy = c(0.0, 0.0);
                    let mut sx = c(0.0, 0.0);
                    for k in 0..3 {
                        let jr = jac.j[r][k] * inv_det;
                        sy += cy_ref[k] * jr;
                        sx += cx_ref[k] * jr;
                    }
                    cy[r] = sy;
                    cx[r] = sx;
                }
                let dot = if conj_first {
                    cy[0].conj() * cx[0] + cy[1].conj() * cx[1] + cy[2].conj() * cx[2]
                } else {
                    cy[0] * cx[0] + cy[1] * cx[1] + cy[2] * cx[2]
                };
                acc += dot * (wq * jac.det.abs());
            }
            out.push(acc);
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

/// Evaluates elementwise 3D `H(curl)` mass contractions
/// `\int_{\Omega_c} y^* \cdot x \, dV` when `conj_first` is `true`, or the unconjugated bilinear
/// form `\int_{\Omega_c} y \cdot x \, dV` when `conj_first` is `false`.
pub fn hp_cell_hcurl_mass_dots(
    mesh: &MixedDiscretisation,
    dof_map: &HpDofMap,
    y: &[C],
    x: &[C],
    conj_first: bool,
    cells: &[usize],
) -> Vec<C> {
    assert_eq!(mesh.dim, 3, "hp_cell_hcurl_mass_dots requires a 3D mesh");
    assert_eq!(
        dof_map.space,
        HpSpace::HCurl,
        "hp_cell_hcurl_mass_dots requires HCurl dofmap"
    );
    assert_eq!(y.len(), dof_map.n_dofs);
    assert_eq!(x.len(), dof_map.n_dofs);
    let (slots, quad_keys) = plan_subset_quad_cache(mesh, dof_map, cells);
    let quad_cache: Vec<HCurlQuadEval> =
        crate::par::chunk_map(quad_keys.len(), quad_keys.len() > 1, |i| {
            HCurlQuadEval::compute(&quad_keys[i])
        });
    let indices: Vec<usize> = (0..cells.len()).collect();
    const CHUNK: usize = 256;
    crate::par::map_chunks(&indices, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for &pos in slice {
            let c_idx = cells[pos];
            let qe = &quad_cache[slots[pos]];
            let iso = IsoparametricCell::from_mesh(mesh, c_idx);
            let dofs = dof_map.cell_dofs(c_idx);
            let nloc = dofs.len();
            let mut acc = c(0.0, 0.0);
            for (q, (xi, &wq)) in qe.pts.iter().zip(&qe.w).enumerate() {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                let base = q * nloc;
                let mut ey_ref = [c(0.0, 0.0); 3];
                let mut ex_ref = [c(0.0, 0.0); 3];
                for (a, &gd) in dofs.iter().enumerate() {
                    let ya = y[gd];
                    let xa = x[gd];
                    let wr = qe.vals[base + a];
                    for k in 0..3 {
                        ey_ref[k] += ya * wr[k];
                        ex_ref[k] += xa * wr[k];
                    }
                }
                let mut ey = [c(0.0, 0.0); 3];
                let mut ex = [c(0.0, 0.0); 3];
                for r in 0..3 {
                    let mut sy = c(0.0, 0.0);
                    let mut sx = c(0.0, 0.0);
                    for k in 0..3 {
                        let m = jac.j_inv_t[r][k];
                        sy += ey_ref[k] * m;
                        sx += ex_ref[k] * m;
                    }
                    ey[r] = sy;
                    ex[r] = sx;
                }
                let dot = if conj_first {
                    ey[0].conj() * ex[0] + ey[1].conj() * ex[1] + ey[2].conj() * ex[2]
                } else {
                    ey[0] * ex[0] + ey[1] * ex[1] + ey[2] * ex[2]
                };
                acc += dot * (wq * jac.det.abs());
            }
            out.push(acc);
        }
        out
    })
    .into_iter()
    .flatten()
    .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hp::dofmap::hp_gradient_matrix;
    use crate::hp::HpOrderSpec;
    use crate::linalg::csr::Coo;
    use crate::mesh::cells::CellMesh;
    use crate::mesh::mixed::HEX_QUAD_FACES;

    #[inline]
    fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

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

    fn ccsr_inf_norm(m: &CCsr) -> f64 {
        (0..m.nrows())
            .map(|r| m.row(r).1.iter().map(|v| v.norm()).sum::<f64>())
            .fold(0.0, f64::max)
    }

    fn ccsr_max_diff(a: &CCsr, b: &CCsr) -> f64 {
        let d = a.add_scaled(b, c(-1.0, 0.0));
        ccsr_inf_norm(&d)
    }

    fn direct_quad_hcurl_3d_complex<F>(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        is_pml_cell: &[bool],
        extra_pml_quad_deg: usize,
        eval_mats: F,
    ) -> (CCsr, CCsr)
    where
        F: Fn(usize, [f64; 3]) -> ([[C; 3]; 3], [[C; 3]; 3]),
    {
        let n = dof_map.n_dofs;
        let mut cs = CCoo::new(n, n);
        let mut cm = CCoo::new(n, n);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for (c_idx, &is_pml) in is_pml_cell.iter().enumerate() {
            let iso = IsoparametricCell::from_mesh(mesh, c_idx);
            let ord = dof_map.cell_orders(mesh, c_idx);
            let orient = dof_map.cell_orientation(c_idx);
            let dofs = dof_map.cell_dofs(c_idx);
            let nloc = dofs.len();
            let rk = RefKey::new(iso.cell_type, &ord, orient);
            let base = quad_degree_for(rk.max_order(), iso.geom_order());
            let q_deg = if is_pml {
                base.saturating_add(extra_pml_quad_deg).min(24)
            } else {
                base
            };
            let rule = hp_quad_rule(iso.cell_type, q_deg);
            let mut val = vec![[0.0; 3]; nloc];
            let mut curl = vec![[0.0; 3]; nloc];
            let mut se = vec![c(0.0, 0.0); nloc * nloc];
            let mut me = vec![c(0.0, 0.0); nloc * nloc];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                eval_hcurl_into(iso.cell_type, &ord, orient, *xi, &mut val, &mut curl);
                let wp: Vec<[f64; 3]> = val.iter().map(|&v| jac.covariant_piola(v)).collect();
                let cp: Vec<[f64; 3]> =
                    curl.iter().map(|&v| jac.contravariant_curl_3d(v)).collect();
                let (imu_q, eps_q) = eval_mats(c_idx, jac.x);
                let dw = wq * jac.det.abs();
                let mu_cp: Vec<[C; 3]> = cp
                    .iter()
                    .map(|&vb| {
                        [
                            imu_q[0][0] * vb[0] + imu_q[0][1] * vb[1] + imu_q[0][2] * vb[2],
                            imu_q[1][0] * vb[0] + imu_q[1][1] * vb[1] + imu_q[1][2] * vb[2],
                            imu_q[2][0] * vb[0] + imu_q[2][1] * vb[1] + imu_q[2][2] * vb[2],
                        ]
                    })
                    .collect();
                let ep_wp: Vec<[C; 3]> = wp
                    .iter()
                    .map(|&vb| {
                        [
                            eps_q[0][0] * vb[0] + eps_q[0][1] * vb[1] + eps_q[0][2] * vb[2],
                            eps_q[1][0] * vb[0] + eps_q[1][1] * vb[1] + eps_q[1][2] * vb[2],
                            eps_q[2][0] * vb[0] + eps_q[2][1] * vb[1] + eps_q[2][2] * vb[2],
                        ]
                    })
                    .collect();
                for a in 0..nloc {
                    let ca = cp[a];
                    let wa = wp[a];
                    let row = a * nloc;
                    for b in 0..nloc {
                        let mb = mu_cp[b];
                        let eb = ep_wp[b];
                        se[row + b] += (mb[0] * ca[0] + mb[1] * ca[1] + mb[2] * ca[2]) * dw;
                        me[row + b] += (eb[0] * wa[0] + eb[1] * wa[1] + eb[2] * wa[2]) * dw;
                    }
                }
            }
            cs.push_block(dofs, dofs, &se);
            cm.push_block(dofs, dofs, &me);
        }
        (cs.to_csr(), cm.to_csr())
    }

    fn direct_quad_hcurl_3d_real_aniso(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        imu: [[f64; 3]; 3],
        eps: [[f64; 3]; 3],
    ) -> (Csr, Csr) {
        let imu_c = imu.map(|r| r.map(|v| c(v, 0.0)));
        let eps_c = eps.map(|r| r.map(|v| c(v, 0.0)));
        let (sc, mc) =
            direct_quad_hcurl_3d_complex(mesh, dof_map, &[false], 0, |_, _| (imu_c, eps_c));
        let to_real = |m: &CCsr| m.map(|v| v.re);
        (to_real(&sc), to_real(&mc))
    }

    #[test]
    fn hcurl_3d_dgemm_real_aniso_and_complex_pml_match_direct_quadrature() {
        use std::sync::atomic::{AtomicUsize, Ordering};

        let imu_sym = [[1.3, 0.2, -0.1], [0.2, 0.9, 0.15], [-0.1, 0.15, 1.1]];
        let eps_nonsym = [[2.4, 0.35, -0.2], [-0.15, 3.1, 0.25], [0.4, -0.3, 2.7]];
        // Complex anisotropic non-symmetric tensors (e.g. gyrotropic + lossy PML-like).
        let imu_cplx_const = [
            [c(1.1, -0.2), c(0.15, 0.3), c(-0.08, 0.05)],
            [c(-0.05, -0.25), c(0.95, -0.18), c(0.12, -0.09)],
            [c(0.11, 0.04), c(-0.07, 0.14), c(1.25, -0.22)],
        ];
        let eps_cplx_const = [
            [c(2.6, -0.4), c(0.2, 0.55), c(-0.1, 0.12)],
            [c(-0.18, -0.45), c(3.2, -0.35), c(0.22, -0.15)],
            [c(0.09, -0.08), c(-0.14, 0.21), c(2.9, -0.5)],
        ];
        let spatial_eval = |_cell: usize, x: [f64; 3]| -> ([[C; 3]; 3], [[C; 3]; 3]) {
            let fx = 1.0 + 0.35 * x[0] - 0.2 * x[1] + 0.15 * x[2] * x[2];
            let fy = 1.0 - 0.25 * x[0] * x[1] + 0.3 * x[2];
            let imu = [
                [
                    c(1.1 * fx, -0.2 * fy),
                    c(0.15 * fy, 0.3 * fx),
                    c(-0.08, 0.05 * x[0]),
                ],
                [
                    c(-0.05 * x[1], -0.25 * fy),
                    c(0.95 * fy, -0.18 * fx),
                    c(0.12, -0.09),
                ],
                [
                    c(0.11 * x[2], 0.04),
                    c(-0.07, 0.14 * fx),
                    c(1.25 * fx, -0.22 * fy),
                ],
            ];
            let eps = [
                [
                    c(2.6 * fy, -0.4 * fx),
                    c(0.2 * x[0], 0.55 * fy),
                    c(-0.1, 0.12 * x[2]),
                ],
                [
                    c(-0.18, -0.45 * fx),
                    c(3.2 * fx, -0.35 * fy),
                    c(0.22 * x[1], -0.15),
                ],
                [
                    c(0.09 * x[0], -0.08 * fy),
                    c(-0.14, 0.21 * x[2]),
                    c(2.9 * fy, -0.5 * fx),
                ],
            ];
            (imu, eps)
        };

        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            for curved in [false, true] {
                let md = single_cell_mesh(ct, false, curved);
                for p in [3u8, 4] {
                    let dm = HpDofMap::uniform(&md, HpSpace::HCurl, p);

                    // 1. Isotropic DGEMM path (curved cells hit CellSlot::Quad DGEMM).
                    let (s_iso, m_iso) = assemble_hcurl_3d(&md, &dm, &[0.85], &[2.35]);
                    let (s_iso_d, m_iso_d) = direct_quad_hcurl_3d(&md, &dm, 0.85, 2.35);
                    let s_sc = csr_inf_norm(&s_iso_d).max(1.0);
                    let m_sc = csr_inf_norm(&m_iso_d).max(1.0);
                    assert!(
                        csr_max_diff(&s_iso, &s_iso_d) < 1e-13 * s_sc,
                        "{ct:?} curved={curved} p={p} iso S mismatch"
                    );
                    assert!(
                        csr_max_diff(&m_iso, &m_iso_d) < 1e-13 * m_sc,
                        "{ct:?} curved={curved} p={p} iso M mismatch"
                    );
                    assert!(s_iso.is_symmetric(0.0));
                    assert!(m_iso.is_symmetric(0.0));

                    // 2. Real anisotropic (symmetric inv_mu, non-symmetric eps).
                    let (s_a, m_a) =
                        assemble_hcurl_3d_real_aniso(&md, &dm, &[imu_sym], &[eps_nonsym]);
                    let (s_ad, m_ad) =
                        direct_quad_hcurl_3d_real_aniso(&md, &dm, imu_sym, eps_nonsym);
                    assert!(
                        csr_max_diff(&s_a, &s_ad) < 1e-13 * csr_inf_norm(&s_ad).max(1.0),
                        "{ct:?} curved={curved} p={p} real_aniso S mismatch"
                    );
                    assert!(
                        csr_max_diff(&m_a, &m_ad) < 1e-13 * csr_inf_norm(&m_ad).max(1.0),
                        "{ct:?} curved={curved} p={p} real_aniso M mismatch"
                    );
                    assert!(s_a.is_symmetric(0.0));
                    assert!(!m_a.is_symmetric(1e-3));

                    // 3. Complex cell-constant (affine non-PML evaluates eval_mats ONCE).
                    let calls = AtomicUsize::new(0);
                    let (sc_c, mc_c) = assemble_hcurl_3d_complex(&md, &dm, &[false], 0, |_, _| {
                        calls.fetch_add(1, Ordering::Relaxed);
                        (imu_cplx_const, eps_cplx_const)
                    });
                    if !curved {
                        assert_eq!(
                            calls.load(Ordering::Relaxed),
                            1,
                            "{ct:?} affine non-PML p={p} must evaluate eval_mats once"
                        );
                    }
                    let (sc_cd, mc_cd) =
                        direct_quad_hcurl_3d_complex(&md, &dm, &[false], 0, |_, _| {
                            (imu_cplx_const, eps_cplx_const)
                        });
                    assert!(
                        ccsr_max_diff(&sc_c, &sc_cd) < 1e-13 * ccsr_inf_norm(&sc_cd).max(1.0),
                        "{ct:?} curved={curved} p={p} cplx const S mismatch"
                    );
                    assert!(
                        ccsr_max_diff(&mc_c, &mc_cd) < 1e-13 * ccsr_inf_norm(&mc_cd).max(1.0),
                        "{ct:?} curved={curved} p={p} cplx const M mismatch"
                    );

                    // 4. Complex spatially varying PML cell with extra_pml_quad_deg = 4.
                    let pml_calls = AtomicUsize::new(0);
                    let (sc_p, mc_p) = assemble_hcurl_3d_complex(&md, &dm, &[true], 4, |ci, x| {
                        pml_calls.fetch_add(1, Ordering::Relaxed);
                        spatial_eval(ci, x)
                    });
                    let iso = IsoparametricCell::from_mesh(&md, 0);
                    let expected_q = hp_quad_rule(
                        ct,
                        (quad_degree_for(p as usize, iso.geom_order()) + 4).min(24),
                    )
                    .pts
                    .len();
                    assert_eq!(pml_calls.load(Ordering::Relaxed), expected_q);
                    let (sc_pd, mc_pd) =
                        direct_quad_hcurl_3d_complex(&md, &dm, &[true], 4, spatial_eval);
                    assert!(
                        ccsr_max_diff(&sc_p, &sc_pd) < 1e-13 * ccsr_inf_norm(&sc_pd).max(1.0),
                        "{ct:?} curved={curved} p={p} cplx PML S mismatch"
                    );
                    assert!(
                        ccsr_max_diff(&mc_p, &mc_pd) < 1e-13 * ccsr_inf_norm(&mc_pd).max(1.0),
                        "{ct:?} curved={curved} p={p} cplx PML M mismatch"
                    );
                }
            }
        }

        // Verify zero-skip and high extra_pml_quad_deg clamp at 24.
        let md = single_cell_mesh(CellType::Tet, false, false);
        let dm = HpDofMap::uniform(&md, HpSpace::HCurl, 3);
        let (sz, mz) = assemble_hcurl_3d_real_aniso(&md, &dm, &[[[0.0; 3]; 3]], &[[[0.0; 3]; 3]]);
        assert_eq!(sz.nnz(), 0);
        assert_eq!(mz.nnz(), 0);
        let (scz, mcz) = assemble_hcurl_3d_complex(&md, &dm, &[true], 100, |_, _| {
            ([[c(0.0, 0.0); 3]; 3], [[c(0.0, 0.0); 3]; 3])
        });
        assert_eq!(scz.nnz(), 0);
        assert_eq!(mcz.nnz(), 0);
    }

    #[test]
    fn assemble_hcurl_3d_complex_masked_matches_full_and_skips_inactive() {
        use std::sync::atomic::{AtomicUsize, Ordering};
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
            [2.0, 1.0, 0.0],
            [2.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Hex, &[1, 8, 9, 2, 5, 10, 11, 6], 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let dm = HpDofMap::uniform(&md, HpSpace::HCurl, 3);
        let is_pml = [false, true];
        let eval_mats = |ci: usize, x: [f64; 3]| {
            let f = if ci == 0 {
                c(1.0, -0.1)
            } else {
                c(1.0 + 0.2 * x[0], -0.3)
            };
            let z = c(0.0, 0.0);
            (
                [[f, z, z], [z, f, z], [z, z, f]],
                [
                    [f.scale(2.0), z, z],
                    [z, f.scale(2.0), z],
                    [z, z, f.scale(2.0)],
                ],
            )
        };

        let (s_full, m_full) = assemble_hcurl_3d_complex(&md, &dm, &is_pml, 2, eval_mats);
        let (s_none, m_none) =
            assemble_hcurl_3d_complex_masked(&md, &dm, None, &is_pml, 2, eval_mats);
        assert_eq!(ccsr_max_diff(&s_full, &s_none), 0.0);
        assert_eq!(ccsr_max_diff(&m_full, &m_none), 0.0);

        let (s_empty, m_empty) = assemble_hcurl_3d_complex_masked(
            &md,
            &dm,
            Some(&[false, false]),
            &is_pml,
            2,
            |_, _| panic!("inactive cells must not invoke eval_mats"),
        );
        assert_eq!(s_empty.nnz(), 0);
        assert_eq!(m_empty.nnz(), 0);

        let calls0 = AtomicUsize::new(0);
        let (s0, m0) = assemble_hcurl_3d_complex_masked(
            &md,
            &dm,
            Some(&[true, false]),
            &is_pml,
            2,
            |ci, x| {
                assert_eq!(ci, 0);
                calls0.fetch_add(1, Ordering::Relaxed);
                eval_mats(ci, x)
            },
        );
        assert_eq!(calls0.load(Ordering::Relaxed), 1);

        let (s1, m1) = assemble_hcurl_3d_complex_masked(
            &md,
            &dm,
            Some(&[false, true]),
            &is_pml,
            2,
            |ci, x| {
                assert_eq!(ci, 1);
                eval_mats(ci, x)
            },
        );
        let s_sum = s0.add_scaled(&s1, c(1.0, 0.0));
        let m_sum = m0.add_scaled(&m1, c(1.0, 0.0));
        assert!(ccsr_max_diff(&s_full, &s_sum) < 1e-13 * ccsr_inf_norm(&s_full).max(1.0));
        assert!(ccsr_max_diff(&m_full, &m_sum) < 1e-13 * ccsr_inf_norm(&m_full).max(1.0));
    }

    #[test]
    fn h1_scalar_aniso_matches_isotropic_and_converges_3d_mms() {
        // 1. Isotropic equivalence across Tet, Prism, Hex (affine, warped, curved) at p = 3, 4.
        let kc = 2.75_f64;
        let mc = 1.4_f64;
        let k_iso = [[kc, 0.0, 0.0], [0.0, kc, 0.0], [0.0, 0.0, kc]];
        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            for (warped, curved) in [(false, false), (true, false), (false, true)] {
                if ct == CellType::Tet && warped {
                    continue;
                }
                let md = single_cell_mesh(ct, warped, curved);
                for p in [3u8, 4u8] {
                    let dm = HpDofMap::uniform(&md, HpSpace::H1, p);
                    let (k_s, m_s) = assemble_h1_scalar(&md, &dm, &[kc], &[mc]);
                    let (k_a, m_a) = assemble_h1_scalar_aniso(&md, &dm, &[k_iso], &[mc]);
                    let k_rel = csr_max_diff(&k_s, &k_a) / csr_inf_norm(&k_s).max(1.0);
                    let m_rel = csr_max_diff(&m_s, &m_a) / csr_inf_norm(&m_s).max(1.0);
                    assert!(
                        k_rel < 1e-14,
                        "{ct:?} warped={warped} curved={curved} p={p}: K rel diff={k_rel:.3e}"
                    );
                    assert!(
                        m_rel < 1e-14,
                        "{ct:?} warped={warped} curved={curved} p={p}: M rel diff={m_rel:.3e}"
                    );
                    assert!(k_a.is_symmetric(1e-14 * csr_inf_norm(&k_a).max(1.0)));
                }
            }
        }

        // 2. Rotated full anisotropic SPD tensor 3D MMS on [0, 1]^3 Hex mesh at p = 3, 4.
        // K = R * diag(3.0, 1.2, 0.6) * R^T with non-zero off-diagonals in all 3 planes.
        let r = crate::material::rotation([27.0, 41.0, -19.0]);
        let d_eig = [3.0_f64, 1.2, 0.6];
        let mut kt = [[0.0_f64; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                for l in 0..3 {
                    kt[i][j] += r[i][l] * d_eig[l] * r[j][l];
                }
            }
        }
        assert!(kt[0][1].abs() > 0.1 && kt[0][2].abs() > 0.1 && kt[1][2].abs() > 0.1);

        let n_seg = 2usize;
        let mut cm = CellMesh::<3>::new();
        let idx = |i: usize, j: usize, k: usize| -> u32 {
            ((k * (n_seg + 1) + j) * (n_seg + 1) + i) as u32
        };
        for k in 0..=n_seg {
            for j in 0..=n_seg {
                for i in 0..=n_seg {
                    cm.points.push([
                        i as f64 / n_seg as f64,
                        j as f64 / n_seg as f64,
                        k as f64 / n_seg as f64,
                    ]);
                }
            }
        }
        for k in 0..n_seg {
            for j in 0..n_seg {
                for i in 0..n_seg {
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
                        1,
                    );
                }
            }
        }
        for k in 0..n_seg {
            for j in 0..n_seg {
                cm.push_facet(
                    &[
                        idx(0, j, k),
                        idx(0, j, k + 1),
                        idx(0, j + 1, k + 1),
                        idx(0, j + 1, k),
                    ],
                    1,
                );
                cm.push_facet(
                    &[
                        idx(n_seg, j, k),
                        idx(n_seg, j + 1, k),
                        idx(n_seg, j + 1, k + 1),
                        idx(n_seg, j, k + 1),
                    ],
                    1,
                );
            }
        }
        for k in 0..n_seg {
            for i in 0..n_seg {
                cm.push_facet(
                    &[
                        idx(i, 0, k),
                        idx(i + 1, 0, k),
                        idx(i + 1, 0, k + 1),
                        idx(i, 0, k + 1),
                    ],
                    1,
                );
                cm.push_facet(
                    &[
                        idx(i, n_seg, k),
                        idx(i, n_seg, k + 1),
                        idx(i + 1, n_seg, k + 1),
                        idx(i + 1, n_seg, k),
                    ],
                    1,
                );
            }
        }
        for j in 0..n_seg {
            for i in 0..n_seg {
                cm.push_facet(
                    &[
                        idx(i, j, 0),
                        idx(i, j + 1, 0),
                        idx(i + 1, j + 1, 0),
                        idx(i + 1, j, 0),
                    ],
                    1,
                );
                cm.push_facet(
                    &[
                        idx(i, j, n_seg),
                        idx(i + 1, j, n_seg),
                        idx(i + 1, j + 1, n_seg),
                        idx(i, j + 1, n_seg),
                    ],
                    1,
                );
            }
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let nc = md.n_cells();
        let kt_cells = vec![kt; nc];
        let zeros = vec![0.0; nc];

        let pi = std::f64::consts::PI;
        let u_exact =
            |x: [f64; 3]| -> f64 { (pi * x[0]).sin() * (pi * x[1]).sin() * (pi * x[2]).sin() };
        let f_exact = |x: [f64; 3]| -> f64 {
            let (sx, cx) = (pi * x[0]).sin_cos();
            let (sy, cy) = (pi * x[1]).sin_cos();
            let (sz, cz) = (pi * x[2]).sin_cos();
            let d2xx = -pi * pi * sx * sy * sz;
            let d2yy = d2xx;
            let d2zz = d2xx;
            let d2xy = pi * pi * cx * cy * sz;
            let d2xz = pi * pi * cx * sy * cz;
            let d2yz = pi * pi * sx * cy * cz;
            -(kt[0][0] * d2xx
                + kt[1][1] * d2yy
                + kt[2][2] * d2zz
                + 2.0 * kt[0][1] * d2xy
                + 2.0 * kt[0][2] * d2xz
                + 2.0 * kt[1][2] * d2yz)
        };

        let mut errs = Vec::new();
        for p in [3u8, 4u8] {
            let dm = HpDofMap::uniform(&md, HpSpace::H1, p);
            let (k_mat, _) = assemble_h1_scalar_aniso(&md, &dm, &kt_cells, &zeros);
            let mut rhs = vec![0.0; dm.n_dofs];
            let mut sn = Vec::new();
            let mut sdn = Vec::new();
            let mut vals = Vec::new();
            let mut grads = Vec::new();
            for c in 0..nc {
                let iso = IsoparametricCell::from_mesh(&md, c);
                let ord = dm.cell_orders(&md, c);
                let orient = dm.cell_orientation(c);
                let dofs = dm.cell_dofs(c);
                vals.resize(dofs.len(), 0.0);
                grads.resize(dofs.len(), [0.0; 3]);
                let rule = hp_quad_rule(CellType::Hex, 2 * p as usize + 6);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                    eval_h1_into(CellType::Hex, &ord, orient, *xi, &mut vals, &mut grads);
                    let w = wq * jac.det.abs() * f_exact(jac.x);
                    for (a, &gd) in dofs.iter().enumerate() {
                        rhs[gd] += w * vals[a];
                    }
                }
            }
            let fixed = dm.boundary_dofs(&md, &[1]);
            let free = free_dofs(dm.n_dofs, &fixed);
            let kff = k_mat.submatrix(&free, &free);
            let rf: Vec<f64> = free.iter().map(|&i| rhs[i]).collect();
            let solver = crate::linalg::driver::DirectSolver::new(&kff, true).unwrap();
            let (uf, _) = solver.try_solve_checked(&kff, &rf).unwrap();
            let mut u = vec![0.0; dm.n_dofs];
            for (a, &i) in free.iter().enumerate() {
                u[i] = uf[a];
            }
            let mut err2 = 0.0_f64;
            let mut ref2 = 0.0_f64;
            for c in 0..nc {
                let iso = IsoparametricCell::from_mesh(&md, c);
                let ord = dm.cell_orders(&md, c);
                let orient = dm.cell_orientation(c);
                let dofs = dm.cell_dofs(c);
                vals.resize(dofs.len(), 0.0);
                grads.resize(dofs.len(), [0.0; 3]);
                let rule = hp_quad_rule(CellType::Hex, 2 * p as usize + 6);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                    eval_h1_into(CellType::Hex, &ord, orient, *xi, &mut vals, &mut grads);
                    let uh: f64 = dofs
                        .iter()
                        .enumerate()
                        .map(|(a, &gd)| vals[a] * u[gd])
                        .sum();
                    let ue = u_exact(jac.x);
                    let dw = wq * jac.det.abs();
                    err2 += dw * (uh - ue) * (uh - ue);
                    ref2 += dw * ue * ue;
                }
            }
            errs.push((err2 / ref2).sqrt());
        }
        assert!(
            errs[0] < 5e-3 && errs[1] < 5e-4 && errs[1] < errs[0] * 0.2,
            "expected rapid anisotropic 3D MMS p-convergence for p=3,4, got {errs:?}"
        );
    }

    fn direct_quad_hcurl_3d_bloch<F>(
        mesh: &MixedDiscretisation,
        dof_map: &HpDofMap,
        k0: f64,
        is_pml_cell: &[bool],
        extra_pml_quad_deg: usize,
        eval_mats: F,
    ) -> (CCsr, CCsr, CCsr)
    where
        F: Fn(usize, [f64; 3]) -> ([[C; 3]; 3], [[C; 3]; 3]),
    {
        let n = dof_map.n_dofs;
        let inv_k0 = 1.0 / k0;
        let inv_k0_2 = inv_k0 * inv_k0;
        let mut ca0 = CCoo::new(n, n);
        let mut ca1 = CCoo::new(n, n);
        let mut ca2 = CCoo::new(n, n);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let dot_m = |m: &[[C; 3]; 3], u: [f64; 3], v: [f64; 3]| -> C {
            let mut acc = c(0.0, 0.0);
            for a in 0..3 {
                for b in 0..3 {
                    acc += m[a][b] * (u[a] * v[b]);
                }
            }
            acc
        };
        for (c_idx, &is_pml) in is_pml_cell.iter().enumerate() {
            let iso = IsoparametricCell::from_mesh(mesh, c_idx);
            let ord = dof_map.cell_orders(mesh, c_idx);
            let orient = dof_map.cell_orientation(c_idx);
            let dofs = dof_map.cell_dofs(c_idx);
            let nloc = dofs.len();
            let rk = RefKey::new(iso.cell_type, &ord, orient);
            let base = quad_degree_for(rk.max_order(), iso.geom_order());
            let q_deg = if is_pml {
                base.saturating_add(extra_pml_quad_deg).min(24)
            } else {
                base
            };
            let rule = hp_quad_rule(iso.cell_type, q_deg);
            let mut val = vec![[0.0; 3]; nloc];
            let mut curl = vec![[0.0; 3]; nloc];
            let mut e0 = vec![c(0.0, 0.0); nloc * nloc];
            let mut e1 = vec![c(0.0, 0.0); nloc * nloc];
            let mut e2 = vec![c(0.0, 0.0); nloc * nloc];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                eval_hcurl_into(iso.cell_type, &ord, orient, *xi, &mut val, &mut curl);
                let wp: Vec<[f64; 3]> = val.iter().map(|&v| jac.covariant_piola(v)).collect();
                let cp: Vec<[f64; 3]> =
                    curl.iter().map(|&v| jac.contravariant_curl_3d(v)).collect();
                let (imu_q, eps_q) = eval_mats(c_idx, jac.x);
                let dw = wq * jac.det.abs();
                let pref1 = c(0.0, inv_k0 * dw);
                for a in 0..nloc {
                    let ua = [wp[a][2], 0.0, -wp[a][0]];
                    let ca = cp[a];
                    let wa = wp[a];
                    let row = a * nloc;
                    for b in 0..nloc {
                        let ub = [wp[b][2], 0.0, -wp[b][0]];
                        let cb = cp[b];
                        let wb = wp[b];
                        e0[row + b] +=
                            (dot_m(&imu_q, ca, cb) * inv_k0_2 - dot_m(&eps_q, wa, wb)) * dw;
                        e1[row + b] += pref1 * (dot_m(&imu_q, ua, cb) - dot_m(&imu_q, ca, ub));
                        e2[row + b] += dot_m(&imu_q, ua, ub) * dw;
                    }
                }
            }
            ca0.push_block(dofs, dofs, &e0);
            ca1.push_block(dofs, dofs, &e1);
            ca2.push_block(dofs, dofs, &e2);
        }
        (ca0.to_csr(), ca1.to_csr(), ca2.to_csr())
    }

    #[test]
    fn hcurl_3d_bloch_matches_direct_quadrature_and_symmetries() {
        use std::sync::atomic::{AtomicUsize, Ordering};

        let k0 = 3.7_f64;
        let imu_iso = [
            [c(0.8, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(0.8, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(0.0, 0.0), c(0.8, 0.0)],
        ];
        let eps_iso = [
            [c(2.25, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(2.25, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(0.0, 0.0), c(2.25, 0.0)],
        ];
        let spatial_eval = |_cell: usize, x: [f64; 3]| -> ([[C; 3]; 3], [[C; 3]; 3]) {
            let fx = 1.0 + 0.3 * x[0] - 0.15 * x[1] + 0.2 * x[2] * x[2];
            let fy = 1.0 - 0.2 * x[0] * x[1] + 0.25 * x[2];
            let imu = [
                [
                    c(1.1 * fx, -0.2 * fy),
                    c(0.12 * fy, 0.25 * fx),
                    c(-0.07, 0.05 * x[0]),
                ],
                [
                    c(-0.04 * x[1], -0.18 * fy),
                    c(0.9 * fy, -0.15 * fx),
                    c(0.1, -0.08),
                ],
                [
                    c(0.09 * x[2], 0.03),
                    c(-0.06, 0.11 * fx),
                    c(1.2 * fx, -0.19 * fy),
                ],
            ];
            let eps = [
                [
                    c(2.5 * fy, -0.35 * fx),
                    c(0.18 * x[0], 0.45 * fy),
                    c(-0.09, 0.1 * x[2]),
                ],
                [
                    c(-0.15, -0.4 * fx),
                    c(3.1 * fx, -0.3 * fy),
                    c(0.2 * x[1], -0.12),
                ],
                [
                    c(0.08 * x[0], -0.07 * fy),
                    c(-0.12, 0.19 * x[2]),
                    c(2.8 * fy, -0.45 * fx),
                ],
            ];
            (imu, eps)
        };

        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            for curved in [false, true] {
                let md = single_cell_mesh(ct, false, curved);
                for p in [3u8, 4] {
                    let dm = HpDofMap::uniform(&md, HpSpace::HCurl, p);

                    // 1. Lossless real isotropic: A0 = A0^T, A1 = A1^H (pure imaginary skew), A2 = A2^T.
                    let calls = AtomicUsize::new(0);
                    let (a0, a1, a2) =
                        assemble_hcurl_3d_bloch(&md, &dm, k0, &[false], 0, |_, _| {
                            calls.fetch_add(1, Ordering::Relaxed);
                            (imu_iso, eps_iso)
                        });
                    if !curved {
                        assert_eq!(
                            calls.load(Ordering::Relaxed),
                            1,
                            "{ct:?} affine non-PML p={p} must evaluate eval_mats once"
                        );
                    }
                    let (d0, d1, d2) =
                        direct_quad_hcurl_3d_bloch(&md, &dm, k0, &[false], 0, |_, _| {
                            (imu_iso, eps_iso)
                        });
                    assert!(ccsr_max_diff(&a0, &d0) < 1e-13 * ccsr_inf_norm(&d0).max(1.0));
                    assert!(ccsr_max_diff(&a1, &d1) < 1e-13 * ccsr_inf_norm(&d1).max(1.0));
                    assert!(ccsr_max_diff(&a2, &d2) < 1e-13 * ccsr_inf_norm(&d2).max(1.0));
                    assert!(a0
                        .transpose()
                        .add_scaled(&a0, c(-1.0, 0.0))
                        .values()
                        .iter()
                        .all(|v| v.norm() == 0.0));
                    assert!(a2
                        .transpose()
                        .add_scaled(&a2, c(-1.0, 0.0))
                        .values()
                        .iter()
                        .all(|v| v.norm() == 0.0));
                    // A1 is Hermitian (conj(A1^T) == A1) and purely imaginary.
                    let a1_h_diff = ccsr_inf_norm(
                        &a1.transpose()
                            .map(|v| v.conj())
                            .add_scaled(&a1, c(-1.0, 0.0)),
                    );
                    assert!(
                        a1_h_diff == 0.0,
                        "{ct:?} p={p} A1 not exact Hermitian: {a1_h_diff:e}"
                    );
                    assert!(a1.values().iter().all(|v| v.re == 0.0));

                    // 2. Spatially varying complex non-symmetric PML cell with extra_pml_quad_deg = 4.
                    let (p0, p1, p2) =
                        assemble_hcurl_3d_bloch(&md, &dm, k0, &[true], 4, spatial_eval);
                    let (dp0, dp1, dp2) =
                        direct_quad_hcurl_3d_bloch(&md, &dm, k0, &[true], 4, spatial_eval);
                    assert!(ccsr_max_diff(&p0, &dp0) < 1e-13 * ccsr_inf_norm(&dp0).max(1.0));
                    assert!(ccsr_max_diff(&p1, &dp1) < 1e-13 * ccsr_inf_norm(&dp1).max(1.0));
                    assert!(ccsr_max_diff(&p2, &dp2) < 1e-13 * ccsr_inf_norm(&dp2).max(1.0));
                }
            }
        }

        // Zero-skip + determinism check.
        let md = single_cell_mesh(CellType::Tet, false, false);
        let dm = HpDofMap::uniform(&md, HpSpace::HCurl, 3);
        let (z0, z1, z2) = assemble_hcurl_3d_bloch(&md, &dm, k0, &[false], 0, |_, _| {
            ([[c(0.0, 0.0); 3]; 3], [[c(0.0, 0.0); 3]; 3])
        });
        assert_eq!(z0.nnz(), 0);
        assert_eq!(z1.nnz(), 0);
        assert_eq!(z2.nnz(), 0);
    }

    #[test]
    fn assemble_h1_piezo_3d_matches_elastic_scalar_aniso_and_direct_quad() {
        let c_hex = crate::material::stiffness_global(
            &crate::material::Stiffness::Hexagonal {
                c11: 410e9,
                c12: 149e9,
                c13: 99e9,
                c33: 389e9,
                c44: 125e9,
            },
            [17.0, -23.0, 31.0],
        );
        let e_aln = [
            [0.0, 0.0, 0.0, 0.0, -0.48, 0.0],
            [0.0, 0.0, 0.0, -0.48, 0.0, 0.0],
            [-0.58, -0.58, 1.55, 0.0, 0.0, 0.0],
        ];
        let e_rot = crate::material::piezo_e_global(&e_aln, [17.0, -23.0, 31.0]);
        let eps_r = crate::material::tensor_global(
            &crate::material::Tensor::Diagonal {
                x: 9.0,
                y: 9.5,
                z: 10.7,
            },
            [17.0, -23.0, 31.0],
        );
        let eps0 = crate::material::coupled::EPSILON_0;
        let mut eps_abs = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                eps_abs[i][j] = eps0 * eps_r[i][j];
            }
        }
        let rho = 3260.0;

        for ct in [CellType::Tet, CellType::Prism, CellType::Hex] {
            for curved in [false, true] {
                let md = single_cell_mesh(ct, false, curved);
                for p in [3u8, 4] {
                    let dm = HpDofMap::uniform(&md, HpSpace::H1, p);
                    let pm = assemble_h1_piezo_3d(
                        &md,
                        &dm,
                        &[c_hex],
                        &[e_rot],
                        &[eps_abs],
                        &[rho],
                        &[true],
                        &[true],
                    );
                    let (k_el, m_el) = assemble_h1_elastic_3d(&md, &dm, &[c_hex], &[rho]);
                    let (k_sc, _) = assemble_h1_scalar_aniso(&md, &dm, &[eps_abs], &[0.0]);

                    let uu_rel = csr_max_diff(&pm.k_uu, &k_el) / csr_inf_norm(&k_el).max(1.0);
                    let m_rel = csr_max_diff(&pm.m_uu, &m_el) / csr_inf_norm(&m_el).max(1.0);
                    let pp_rel = csr_max_diff(&pm.k_pp, &k_sc) / csr_inf_norm(&k_sc).max(1.0);
                    assert!(
                        uu_rel < 1e-13,
                        "{ct:?} curved={curved} p={p} k_uu rel diff {uu_rel:e}"
                    );
                    assert!(
                        m_rel < 1e-13,
                        "{ct:?} curved={curved} p={p} m_uu rel diff {m_rel:e}"
                    );
                    assert!(
                        pp_rel < 1e-13,
                        "{ct:?} curved={curved} p={p} k_pp rel diff {pp_rel:e}"
                    );

                    // Direct quadrature reference for K_up = \int B_u^T e^T (\nabla N_b) dV.
                    let iso = IsoparametricCell::from_mesh(&md, 0);
                    let ord = dm.cell_orders(&md, 0);
                    let orient = dm.cell_orientation(0);
                    let q_deg = quad_degree_for(p as usize, iso.geom_order());
                    let rule = hp_quad_rule(ct, q_deg);
                    let s_dofs = dm.cell_dofs(0);
                    let nloc = s_dofs.len();
                    let mut vals = vec![0.0; nloc];
                    let mut grads = vec![[0.0; 3]; nloc];
                    let mut sn = Vec::new();
                    let mut sdn = Vec::new();
                    let mut ref_up = vec![0.0; 3 * nloc * nloc];
                    for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                        let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                        eval_h1_into(ct, &ord, orient, *xi, &mut vals, &mut grads);
                        let dw = wq * jac.det.abs();
                        let pg: Vec<[f64; 3]> = grads.iter().map(|&g| jac.map_grad(g)).collect();
                        for a in 0..nloc {
                            for i in 0..3 {
                                for p_dir in 0..3 {
                                    let be_ip = (0..3)
                                        .map(|k| pg[a][k] * e_rot[p_dir][VOIGT_IDX[i][k]])
                                        .sum::<f64>();
                                    for b in 0..nloc {
                                        ref_up[(3 * a + i) * nloc + b] += dw * be_ip * pg[b][p_dir];
                                    }
                                }
                            }
                        }
                    }
                    let mut coo_ref = Coo::new(3 * dm.n_dofs, dm.n_dofs);
                    let el_dofs: Vec<usize> = s_dofs
                        .iter()
                        .flat_map(|&d| [3 * d, 3 * d + 1, 3 * d + 2])
                        .collect();
                    coo_ref.push_block(&el_dofs, s_dofs, &ref_up);
                    let up_ref = coo_ref.to_csr();
                    let up_rel = csr_max_diff(&pm.k_up, &up_ref) / csr_inf_norm(&up_ref).max(1.0);
                    assert!(
                        up_rel < 1e-13,
                        "{ct:?} curved={curved} p={p} k_up rel diff {up_rel:e}"
                    );

                    // Verify K_pu == K_up^T strictly.
                    let k_pu = pm.k_up.transpose();
                    let k_pu_t = k_pu.transpose();
                    assert!(
                        csr_max_diff(&pm.k_up, &k_pu_t) < 1e-14 * csr_inf_norm(&pm.k_up).max(1.0)
                    );
                }
            }
        }

        // Verify mech_active / elec_active masking.
        let md = single_cell_mesh(CellType::Hex, false, false);
        let dm = HpDofMap::uniform(&md, HpSpace::H1, 3);
        let diel = assemble_h1_piezo_3d(
            &md,
            &dm,
            &[c_hex],
            &[e_rot],
            &[eps_abs],
            &[rho],
            &[false],
            &[true],
        );
        assert_eq!(diel.k_uu.nnz(), 0);
        assert_eq!(diel.k_up.nnz(), 0);
        assert_eq!(diel.m_uu.nnz(), 0);
        assert!(diel.k_pp.nnz() > 0);
        let cond = assemble_h1_piezo_3d(
            &md,
            &dm,
            &[c_hex],
            &[e_rot],
            &[eps_abs],
            &[rho],
            &[true],
            &[false],
        );
        assert!(cond.k_uu.nnz() > 0);
        assert!(cond.m_uu.nnz() > 0);
        assert_eq!(cond.k_up.nnz(), 0);
        assert_eq!(cond.k_pp.nnz(), 0);
    }

    #[test]
    fn cell_contraction_helpers_match_assembled_quadforms() {
        let mut cm = crate::mesh::cells::CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.1, 0.1, 0.0],
            [2.0, 0.0, 1.1],
            [1.4, 0.4, 2.0],
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_cell(CellType::Tet, &[5, 9, 6, 10], 3);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let nc = md.n_cells();
        let all_cells: Vec<usize> = (0..nc).collect();

        // Scalar H1 grad dot & scalar integral
        for p in [3u8, 4] {
            let dm = HpDofMap::uniform(&md, HpSpace::H1, p);
            let n = dm.n_dofs;
            let k_val = [1.3, 2.7, 0.8];
            let k_ten: Vec<[[f64; 3]; 3]> = k_val
                .iter()
                .map(|&v| [[v, 0.0, 0.0], [0.0, v, 0.0], [0.0, 0.0, v]])
                .collect();
            let (k_sc, m_sc) = assemble_h1_scalar_aniso(&md, &dm, &k_ten, &[1.0; 3]);
            let u: Vec<f64> = (0..n).map(|i| ((i * 7 + 3) as f64 * 0.17).sin()).collect();
            let v: Vec<f64> = (0..n).map(|i| ((i * 11 + 5) as f64 * 0.13).cos()).collect();
            // In hierarchical H1, the constant function 1 has 1.0 on vertex DOFs and 0.0 on bubbles.
            let mut ones = vec![0.0; n];
            ones[..dm.n_vertices].fill(1.0);

            let kv = k_sc.matvec(&v);
            let ref_ukv: f64 = u.iter().zip(&kv).map(|(a, b)| a * b).sum();
            let dots = hp_cell_scalar_grad_dots(&md, &dm, &u, &v, &all_cells);
            let got_ukv: f64 = dots.iter().zip(&k_val).map(|(d, k)| d * k).sum();
            let rel_s = (got_ukv - ref_ukv).abs() / ref_ukv.abs().max(1.0);
            assert!(rel_s < 1e-13, "p={p} scalar grad rel={rel_s:e}");

            let mo = m_sc.matvec(&ones);
            let ref_int: f64 = u.iter().zip(&mo).map(|(a, b)| a * b).sum();
            let got_int: f64 = hp_cell_scalar_int(&md, &dm, &u, &all_cells).iter().sum();
            let rel_i = (got_int - ref_int).abs() / ref_int.abs().max(1.0);
            assert!(rel_i < 1e-13, "p={p} scalar int rel={rel_i:e}");

            // Elastic 3D real & complex strain/mass
            let c_voigt: Vec<[[f64; 6]; 6]> = [
                isotropic_voigt_3d(70e9, 0.33),
                isotropic_voigt_3d(130e9, 0.28),
                isotropic_voigt_3d(200e9, 0.25),
            ]
            .to_vec();
            let rho = [2700.0, 2330.0, 7800.0];
            let (k_el, m_el) = assemble_h1_elastic_3d(&md, &dm, &c_voigt, &rho);
            let nu = 3 * n;
            let uu: Vec<f64> = (0..nu).map(|i| ((i * 5 + 1) as f64 * 0.11).sin()).collect();
            let vv: Vec<f64> = (0..nu)
                .map(|i| ((i * 13 + 2) as f64 * 0.09).cos())
                .collect();
            let ref_el_k: f64 = uu.iter().zip(k_el.matvec(&vv)).map(|(a, b)| a * b).sum();
            let got_el_k: f64 =
                hp_cell_elastic_strain_dots(&md, &dm, &c_voigt, &uu, &vv, &all_cells)
                    .iter()
                    .sum();
            let rel_ek = (got_el_k - ref_el_k).abs() / ref_el_k.abs().max(1.0);
            assert!(rel_ek < 1e-13, "p={p} elastic K rel={rel_ek:e}");

            let ref_el_m: f64 = uu.iter().zip(m_el.matvec(&vv)).map(|(a, b)| a * b).sum();
            let got_el_m: f64 = hp_cell_vector_mass_dots(&md, &dm, &rho, &uu, &vv, &all_cells)
                .iter()
                .sum();
            let rel_em = (got_el_m - ref_el_m).abs() / ref_el_m.abs().max(1.0);
            assert!(rel_em < 1e-13, "p={p} elastic M rel={rel_em:e}");

            let yc: Vec<C> = (0..nu)
                .map(|i| c((i as f64 * 0.19).sin(), (i as f64 * 0.07).cos()))
                .collect();
            let xc: Vec<C> = (0..nu)
                .map(|i| c((i as f64 * 0.23).cos(), -(i as f64 * 0.13).sin()))
                .collect();
            let ref_ck: C = yc
                .iter()
                .zip(k_el.to_complex().matvec(&xc))
                .map(|(&a, b)| a.conj() * b)
                .sum();
            let ref_cm: C = yc
                .iter()
                .zip(m_el.to_complex().matvec(&xc))
                .map(|(&a, b)| a.conj() * b)
                .sum();
            let cdots =
                hp_cell_elastic_complex_dots(&md, &dm, &c_voigt, &rho, &yc, &xc, &all_cells);
            let got_ck: C = cdots.iter().map(|z| z.0).sum();
            let got_cm: C = cdots.iter().map(|z| z.1).sum();
            assert!((got_ck - ref_ck).norm() / ref_ck.norm().max(1.0) < 1e-13);
            assert!((got_cm - ref_cm).norm() / ref_cm.norm().max(1.0) < 1e-13);

            // H(curl) complex curl-curl & mass (conjugated & unconjugated)
            let hdm = HpDofMap::uniform(&md, HpSpace::HCurl, p);
            let nh = hdm.n_dofs;
            let one_c = [
                [c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
                [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
                [c(0.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)],
            ];
            let (s_hc, m_hc) =
                assemble_hcurl_3d_complex(&md, &hdm, &[false; 3], 0, |_, _| (one_c, one_c));
            let hy: Vec<C> = (0..nh)
                .map(|i| c((i as f64 * 0.21).sin(), (i as f64 * 0.31).cos()))
                .collect();
            let hx: Vec<C> = (0..nh)
                .map(|i| c((i as f64 * 0.17).cos(), (i as f64 * 0.29).sin()))
                .collect();
            let sx = s_hc.matvec(&hx);
            let mx = m_hc.matvec(&hx);
            let ref_sh: C = hy.iter().zip(&sx).map(|(&a, &b)| a.conj() * b).sum();
            let ref_su: C = hy.iter().zip(&sx).map(|(&a, &b)| a * b).sum();
            let ref_mh: C = hy.iter().zip(&mx).map(|(&a, &b)| a.conj() * b).sum();
            let ref_mu: C = hy.iter().zip(&mx).map(|(&a, &b)| a * b).sum();

            let got_sh: C = hp_cell_hcurl_curl_dots(&md, &hdm, &hy, &hx, true, &all_cells)
                .into_iter()
                .sum();
            let got_su: C = hp_cell_hcurl_curl_dots(&md, &hdm, &hy, &hx, false, &all_cells)
                .into_iter()
                .sum();
            let got_mh: C = hp_cell_hcurl_mass_dots(&md, &hdm, &hy, &hx, true, &all_cells)
                .into_iter()
                .sum();
            let got_mu: C = hp_cell_hcurl_mass_dots(&md, &hdm, &hy, &hx, false, &all_cells)
                .into_iter()
                .sum();
            assert!((got_sh - ref_sh).norm() / ref_sh.norm().max(1.0) < 1e-13);
            assert!((got_su - ref_su).norm() / ref_su.norm().max(1.0) < 1e-13);
            assert!((got_mh - ref_mh).norm() / ref_mh.norm().max(1.0) < 1e-13);
            assert!((got_mu - ref_mu).norm() / ref_mu.norm().max(1.0) < 1e-13);
        }

        // Curved single-cell Tet check
        let md_c = single_cell_mesh(CellType::Tet, false, true);
        let hdm_c = HpDofMap::uniform(&md_c, HpSpace::HCurl, 3);
        let nh_c = hdm_c.n_dofs;
        let one_c = [
            [c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)],
        ];
        let (sc, mc) = assemble_hcurl_3d_complex(&md_c, &hdm_c, &[false], 0, |_, _| (one_c, one_c));
        let hy: Vec<C> = (0..nh_c)
            .map(|i| c((i as f64 * 0.27).sin(), -(i as f64 * 0.14).cos()))
            .collect();
        let hx: Vec<C> = (0..nh_c)
            .map(|i| c((i as f64 * 0.11).cos(), (i as f64 * 0.23).sin()))
            .collect();
        let ref_sh: C = hy
            .iter()
            .zip(sc.matvec(&hx))
            .map(|(&a, b)| a.conj() * b)
            .sum();
        let ref_mh: C = hy
            .iter()
            .zip(mc.matvec(&hx))
            .map(|(&a, b)| a.conj() * b)
            .sum();
        let got_sh: C = hp_cell_hcurl_curl_dots(&md_c, &hdm_c, &hy, &hx, true, &[0])[0];
        let got_mh: C = hp_cell_hcurl_mass_dots(&md_c, &hdm_c, &hy, &hx, true, &[0])[0];
        assert!((got_sh - ref_sh).norm() / ref_sh.norm().max(1.0) < 1e-13);
        assert!((got_mh - ref_mh).norm() / ref_mh.norm().max(1.0) < 1e-13);
    }
}
