// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Floquet-periodic boundary conditions: the dofs on a `dest` boundary equal the dofs on a `source`
//! boundary (translated by the vector between the two) times `exp(-i phase)`. The two boundaries must
//! carry the same mesh up to the translation.
//!
//! Constraints are collected as relations `x_dest = f * x_source` between dofs, merged into classes
//! with a weighted union-find (so edges and corners shared by several periodic pairs resolve to one
//! free dof per class), and applied as a reduction `x = P x_red`: the reduced matrices are `P^H A P`.

use crate::linalg::csr::{c, CCoo, CCsr, Csr, RCsr, C};
use crate::linalg::par as lpar;
use crate::linalg::scalar::Scalar;
use crate::mesh::SimplexMesh;
use crate::props::Periodic;
use std::collections::{BTreeSet, HashMap};

/// The Floquet factor `exp(-i phase)`.
pub fn phase_factor(phase: f64) -> C {
    c(phase.cos(), -phase.sin())
}

/// Vertex correspondence of a periodic pair.
pub struct Match {
    /// source vertex -> destination vertex
    pub map: HashMap<u32, u32>,
    /// facets of the source boundary
    pub src_facets: Vec<usize>,
    /// translation from the source to the destination
    pub shift: Vec<f64>,
}

fn group_vertices(mesh: &SimplexMesh, labels: &[i32]) -> (Vec<usize>, Vec<u32>) {
    let mut facets = vec![];
    let mut verts = BTreeSet::new();
    for f in 0..mesh.n_facets() {
        if labels.contains(&mesh.facet_labels[f]) {
            facets.push(f);
            for &v in mesh.facet(f) {
                verts.insert(v);
            }
        }
    }
    (facets, verts.into_iter().collect())
}

/// Returns the declared CAD periodic translation vector for `p` when `(p.source, p.dest)` matches
/// an evaluated `Op::Periodic` pair on `ev` (negated if `source` and `dest` are reversed).
pub fn cad_periodic_translation(
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    p: &Periodic,
) -> Option<Vec<f64>> {
    let dim = ev.list.dim as usize;
    let src_set: BTreeSet<i32> = p.source.iter().copied().collect();
    let dst_set: BTreeSet<i32> = p.dest.iter().copied().collect();
    if src_set.is_empty() || dst_set.is_empty() {
        return None;
    }
    let labels_of_entities = |ids: &[u32]| -> BTreeSet<i32> {
        ids.iter()
            .filter_map(|&e| labels.label_of_edge(e))
            .collect()
    };
    let proj = |t: [f64; 3], sign: f64| -> Vec<f64> {
        if dim == 2 {
            vec![sign * t[0], sign * t[2]]
        } else {
            vec![sign * t[0], sign * t[1], sign * t[2]]
        }
    };
    for pp in ev.periodic_pairs() {
        let pp_a = labels_of_entities(&pp.a.ids);
        let pp_b = labels_of_entities(&pp.b.ids);
        if pp_a == src_set && pp_b == dst_set {
            return Some(proj(pp.translation, 1.0));
        }
        if pp_b == src_set && pp_a == dst_set {
            return Some(proj(pp.translation, -1.0));
        }
        if src_set.is_subset(&pp_a) && dst_set.is_subset(&pp_b) {
            return Some(proj(pp.translation, 1.0));
        }
        if src_set.is_subset(&pp_b) && dst_set.is_subset(&pp_a) {
            return Some(proj(pp.translation, -1.0));
        }
    }
    None
}

/// Matches periodic boundary vertices using the declared CAD `PeriodicPair::translation` on `ev`
/// when available, falling back to [`match_vertices`] otherwise.
pub fn match_vertices_for_eval(
    mesh: &SimplexMesh,
    p: &Periodic,
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
) -> Result<Match, String> {
    let cad_t = cad_periodic_translation(ev, labels, p);
    match_vertices_with_translation(mesh, p, cad_t.as_deref())
}

/// Matches the vertices of the source boundaries to those of the destination boundaries.
pub fn match_vertices(mesh: &SimplexMesh, p: &Periodic) -> Result<Match, String> {
    match_vertices_with_translation(mesh, p, None)
}

fn collect_local_edge_spacings(mesh: &SimplexMesh, facets: &[usize], verts: &[u32]) -> Vec<f64> {
    let d = mesh.dim;
    let mut spacings = vec![f64::INFINITY; verts.len()];
    for &fc in facets {
        let fv = mesh.facet(fc);
        for i in 0..fv.len() {
            for j in (i + 1)..fv.len() {
                let (a, b) = (fv[i], fv[j]);
                let pa = mesh.point(a as usize);
                let pb = mesh.point(b as usize);
                let len = (0..d)
                    .map(|k| {
                        let dk = pb[k] - pa[k];
                        dk * dk
                    })
                    .sum::<f64>()
                    .sqrt();
                if len > 0.0 && len.is_finite() {
                    if let Ok(ia) = verts.binary_search(&a) {
                        spacings[ia] = spacings[ia].min(len);
                    }
                    if let Ok(ib) = verts.binary_search(&b) {
                        spacings[ib] = spacings[ib].min(len);
                    }
                }
            }
        }
    }
    spacings
}

struct DestBvhNode {
    lo: [f64; 3],
    hi: [f64; 3],
    left: usize,
    right: usize,
    start: usize,
    end: usize,
}

struct DestBvh {
    items: Vec<([f64; 3], u32)>,
    nodes: Vec<DestBvhNode>,
}

impl DestBvh {
    fn build(mesh: &SimplexMesh, dv: &[u32]) -> Self {
        let d = mesh.dim.min(3);
        let mut items: Vec<([f64; 3], u32)> = dv
            .iter()
            .map(|&v| {
                let p = mesh.point(v as usize);
                let mut pt = [0.0; 3];
                pt[..d].copy_from_slice(&p[..d]);
                (pt, v)
            })
            .collect();
        let mut nodes = Vec::with_capacity(items.len().saturating_mul(2).max(1));
        if !items.is_empty() {
            let n = items.len();
            Self::build_node(&mut items, &mut nodes, 0, n);
        }
        Self { items, nodes }
    }

    fn build_node(
        items: &mut [([f64; 3], u32)],
        nodes: &mut Vec<DestBvhNode>,
        start: usize,
        end: usize,
    ) -> usize {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (p, _) in &items[start..end] {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let idx = nodes.len();
        nodes.push(DestBvhNode {
            lo,
            hi,
            left: usize::MAX,
            right: usize::MAX,
            start,
            end,
        });
        if end - start <= 8 {
            return idx;
        }
        let mut axis = 0usize;
        let mut best_span = hi[0] - lo[0];
        for k in 1..3 {
            let sp = hi[k] - lo[k];
            if sp > best_span {
                best_span = sp;
                axis = k;
            }
        }
        let mid = start + (end - start) / 2;
        items[start..end].select_nth_unstable_by(mid - start, |a, b| {
            a.0[axis].total_cmp(&b.0[axis]).then(a.1.cmp(&b.1))
        });
        let left = Self::build_node(items, nodes, start, mid);
        let right = Self::build_node(items, nodes, mid, end);
        nodes[idx].left = left;
        nodes[idx].right = right;
        idx
    }

    fn query_box(&self, qlo: [f64; 3], qhi: [f64; 3], out: &mut Vec<u32>) {
        if self.nodes.is_empty() {
            return;
        }
        let mut stack = Vec::with_capacity(32);
        stack.push(0usize);
        while let Some(ni) = stack.pop() {
            let node = &self.nodes[ni];
            if node.hi[0] < qlo[0]
                || node.lo[0] > qhi[0]
                || node.hi[1] < qlo[1]
                || node.lo[1] > qhi[1]
                || node.hi[2] < qlo[2]
                || node.lo[2] > qhi[2]
            {
                continue;
            }
            if node.left == usize::MAX {
                for &(_, v) in &self.items[node.start..node.end] {
                    out.push(v);
                }
            } else {
                stack.push(node.left);
                stack.push(node.right);
            }
        }
    }
}

/// Matches the vertices of the source boundaries to those of the destination boundaries, using an
/// explicit CAD `translation` vector when supplied rather than inferring `shift` solely from vertex centroids.
pub fn match_vertices_with_translation(
    mesh: &SimplexMesh,
    p: &Periodic,
    translation: Option<&[f64]>,
) -> Result<Match, String> {
    let d = mesh.dim;
    let (src_facets, sv) = group_vertices(mesh, &p.source);
    let (_, dv) = group_vertices(mesh, &p.dest);
    if sv.is_empty() || dv.is_empty() {
        return Err(
            "a periodic condition needs boundary numbers on both sides that exist in the mesh"
                .into(),
        );
    }
    if sv.len() != dv.len() {
        return Err(format!("the periodic boundaries have different numbers of vertices ({} and {}): their meshes must match", sv.len(), dv.len()));
    }
    let (lo, hi) = mesh.bbox();
    let extent = (0..d)
        .map(|k| hi[k] - lo[k])
        .fold(0.0, f64::max)
        .max(1e-300);
    let shift: Vec<f64> =
        if let Some(tr) = translation.filter(|t| t.len() == d && t.iter().all(|x| x.is_finite())) {
            tr.to_vec()
        } else {
            let centroid = |vs: &[u32]| -> Vec<f64> {
                let mut c0 = vec![0.0; d];
                for &v in vs {
                    for k in 0..d {
                        c0[k] += mesh.point(v as usize)[k] / vs.len() as f64;
                    }
                }
                c0
            };
            let bounds_of = |vs: &[u32]| -> (Vec<f64>, Vec<f64>) {
                let mut blo = vec![f64::INFINITY; d];
                let mut bhi = vec![f64::NEG_INFINITY; d];
                for &v in vs {
                    let pt = mesh.point(v as usize);
                    for k in 0..d {
                        blo[k] = blo[k].min(pt[k]);
                        bhi[k] = bhi[k].max(pt[k]);
                    }
                }
                (blo, bhi)
            };
            let (cs, cd) = (centroid(&sv), centroid(&dv));
            let ((los, his), (lod, hid)) = (bounds_of(&sv), bounds_of(&dv));
            (0..d)
                .map(|k| {
                    let c_shift = cd[k] - cs[k];
                    let lo_shift = lod[k] - los[k];
                    let hi_shift = hid[k] - his[k];
                    let box_shift = 0.5 * (lo_shift + hi_shift);
                    if (hi_shift - lo_shift).abs() <= 1e-12 * extent
                        && (box_shift - c_shift).abs() <= 1e-9 * extent
                    {
                        box_shift
                    } else {
                        c_shift
                    }
                })
                .collect()
        };
    let local_spacings = collect_local_edge_spacings(mesh, &src_facets, &sv);
    let bvh = DestBvh::build(mesh, &dv);
    let mut map = HashMap::new();
    let mut used_dest = BTreeSet::new();
    let mut query_hits: Vec<u32> = Vec::new();
    for (si, &s) in sv.iter().enumerate() {
        let h_loc = if local_spacings[si].is_finite() {
            local_spacings[si]
        } else {
            extent
        };
        let tol = (1e-5 * h_loc).max(1e-12 * extent).min(0.25 * h_loc);
        let target: Vec<f64> = (0..d)
            .map(|k| mesh.point(s as usize)[k] + shift[k])
            .collect();
        let mut qlo = [0.0; 3];
        let mut qhi = [0.0; 3];
        for k in 0..d.min(3) {
            qlo[k] = target[k] - tol;
            qhi[k] = target[k] + tol;
        }
        query_hits.clear();
        bvh.query_box(qlo, qhi, &mut query_hits);
        let mut candidates: Vec<(f64, u32)> = Vec::new();
        for &t in &query_hits {
            let pt = mesh.point(t as usize);
            if (0..d).all(|k| (pt[k] - target[k]).abs() <= tol) {
                let d2 = (0..d).map(|k| (pt[k] - target[k]).powi(2)).sum::<f64>();
                candidates.push((d2, t));
            }
        }
        if candidates.is_empty() {
            return Err(format!(
                "no vertex on the destination boundary matches source vertex {s} shifted by the translation: the meshes of the periodic boundaries must be identical"
            ));
        }
        candidates.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        candidates.dedup_by_key(|c| c.1);
        if candidates.len() > 1 {
            return Err(format!(
                "ambiguous periodic vertex match for source vertex {s}: {} destination vertices lie within tolerance {:.3e}",
                candidates.len(),
                tol
            ));
        }
        let t = candidates[0].1;
        if !used_dest.insert(t) {
            return Err(format!(
                "non-bijective periodic vertex mapping: multiple source vertices map to destination vertex {t}"
            ));
        }
        map.insert(s, t);
    }
    if map.len() != sv.len() || used_dest.len() != dv.len() {
        return Err("periodic vertex matching failed bijectivity check across boundaries".into());
    }
    Ok(Match {
        map,
        src_facets,
        shift,
    })
}

fn try_edge(mesh: &SimplexMesh, a: u32, b: u32) -> Option<usize> {
    mesh.edges().binary_search(&(a.min(b), a.max(b))).ok()
}

/// Relations for nodal fields of `ncomp` component blocks (dof layout: component blocks of
/// `n_dofs(order)`): vertex dofs and, for order 2, the midside dofs of the boundary edges.
pub fn nodal_relations(
    mesh: &SimplexMesh,
    order: usize,
    ncomp: usize,
    m: &Match,
    phase: f64,
) -> Result<Vec<(usize, usize, C)>, String> {
    let f = phase_factor(phase);
    let n1 = mesh.n_dofs(order);
    let nv = mesh.n_points();
    let mut out = vec![];
    let mut pairs: Vec<(u32, u32)> = m.map.iter().map(|(&s, &t)| (s, t)).collect();
    pairs.sort_unstable();
    for (s, t) in pairs {
        for k in 0..ncomp {
            out.push((t as usize + k * n1, s as usize + k * n1, f));
        }
    }
    if order == 2 {
        let mut done = BTreeSet::new();
        for &fc in &m.src_facets {
            let v = mesh.facet(fc);
            let nvf = v.len();
            for i in 0..nvf {
                for j in i + 1..nvf {
                    let (a, b) = (v[i], v[j]);
                    let key = (a.min(b), a.max(b));
                    if !done.insert(key) {
                        continue;
                    }
                    let (lo, hi) = key;
                    let es = mesh.edge_index(a, b);
                    let et = try_edge(mesh, m.map[&a], m.map[&b]).ok_or_else(|| {
                        format!(
                            "periodic face triangles differ between source and destination boundary: vertices matched, edge ({lo}, {hi}) has no mapped counterpart; surface triangulations are not congruent"
                        )
                    })?;
                    for k in 0..ncomp {
                        out.push((nv + et + k * n1, nv + es + k * n1, f));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Weighted union-find: `x_i = ratio_i * x_parent_i`.
struct Dsu {
    parent: Vec<usize>,
    ratio: Vec<C>,
}

impl Dsu {
    fn find(&mut self, i: usize) -> (usize, C) {
        let mut path = vec![];
        let mut cur = i;
        while self.parent[cur] != cur {
            path.push(cur);
            cur = self.parent[cur];
        }
        let root = cur;
        let mut acc = c(1.0, 0.0);
        for &node in path.iter().rev() {
            acc = self.ratio[node] * acc;
            self.ratio[node] = acc;
            self.parent[node] = root;
        }
        (
            root,
            if path.is_empty() {
                c(1.0, 0.0)
            } else {
                self.ratio[i]
            },
        )
    }
    /// Enforces `x_dest = f * x_src`, returning `true` when an inconsistent cycle or zero ratio
    /// algebraically forces the constraint class to zero (`(kd - f * ks) * x_root = 0` with `kd != f * ks`).
    fn union_detecting_conflict(&mut self, dest: usize, src: usize, f: C) -> bool {
        let (rd, kd) = self.find(dest);
        let (rs, ks) = self.find(src);
        if rd == rs {
            let rhs = f * ks;
            let tol = 1e-9 * kd.norm().max(rhs.norm()).max(1.0);
            return (kd - rhs).norm() > tol;
        }
        if kd.norm() <= 1e-30 {
            return true;
        }
        self.parent[rd] = rs;
        self.ratio[rd] = f * ks / kd;
        false
    }

    /// Enforces `x_dest = f * x_src`, returning an error on inconsistent cycles.
    fn try_union(&mut self, dest: usize, src: usize, f: C) -> Result<(), String> {
        let (rd, kd) = self.find(dest);
        let (rs, ks) = self.find(src);
        if rd == rs {
            let rhs = f * ks;
            let tol = 1e-9 * kd.norm().max(rhs.norm()).max(1.0);
            if (kd - rhs).norm() > tol {
                return Err(format!(
                    "inconsistent constraint cycle between dof {dest} and dof {src}: existing ratio {} vs {}",
                    kd / ks,
                    f
                ));
            }
            return Ok(());
        }
        if kd.norm() <= 1e-30 {
            return Err(format!("degenerate zero constraint ratio on dof {dest}"));
        }
        self.parent[rd] = rs;
        self.ratio[rd] = f * ks / kd;
        Ok(())
    }
}

/// `x_full = P x_red`: the reduced dofs are the roots of the constraint classes that contain no
/// fixed dof; dofs of fixed classes are zero (or lifted inhomogeneous Dirichlet values `g`).
#[derive(Clone, Debug)]
pub struct Reduction {
    pub n: usize,
    /// full dof of every reduced dof
    pub roots: Vec<usize>,
    /// reduced index of every full dof, or `usize::MAX` if it is zero
    pub index_of: Vec<usize>,
    /// `x_i = ratio_i x_root`
    pub ratio: Vec<C>,
}

const CONG_CHUNK: usize = 2048;

impl Reduction {
    pub fn build(n: usize, relations: &[(usize, usize, C)], fixed: &[usize]) -> Reduction {
        let mut dsu = Dsu {
            parent: (0..n).collect(),
            ratio: vec![c(1.0, 0.0); n],
        };
        let mut conflict_fixed = Vec::new();
        for &(d, s, f) in relations {
            if dsu.union_detecting_conflict(d, s, f) {
                conflict_fixed.push(d);
            }
        }
        let mut dead_root = vec![false; n];
        for &i in fixed.iter().chain(conflict_fixed.iter()) {
            let (r, _) = dsu.find(i);
            dead_root[r] = true;
        }
        Self::finish_from_dsu(n, &mut dsu, &dead_root)
    }

    /// Builds a `Reduction` while rejecting inconsistent periodic/equipotential constraint cycles.
    pub fn try_build(
        n: usize,
        relations: &[(usize, usize, C)],
        fixed: &[usize],
    ) -> Result<Reduction, String> {
        let mut dsu = Dsu {
            parent: (0..n).collect(),
            ratio: vec![c(1.0, 0.0); n],
        };
        for &(d, s, f) in relations {
            dsu.try_union(d, s, f)?;
        }
        let mut dead_root = vec![false; n];
        for &i in fixed {
            let (r, _) = dsu.find(i);
            dead_root[r] = true;
        }
        Ok(Self::finish_from_dsu(n, &mut dsu, &dead_root))
    }

    /// Builds a `Reduction` and inhomogeneous Dirichlet lifting vector `g` (`x = P x_red + g`),
    /// detecting both constraint-cycle conflicts and conflicting fixed Dirichlet values within any class.
    pub fn try_build_with_values(
        n: usize,
        relations: &[(usize, usize, C)],
        fixed_vals: &[(usize, C)],
    ) -> Result<(Reduction, Vec<C>), String> {
        let mut dsu = Dsu {
            parent: (0..n).collect(),
            ratio: vec![c(1.0, 0.0); n],
        };
        for &(d, s, f) in relations {
            dsu.try_union(d, s, f)?;
        }
        let mut root_val: Vec<Option<C>> = vec![None; n];
        for &(i, val) in fixed_vals {
            let (r, k) = dsu.find(i);
            if k.norm() <= 1e-30 {
                return Err(format!("degenerate zero constraint ratio on fixed dof {i}"));
            }
            let v_root = val / k;
            match root_val[r] {
                None => root_val[r] = Some(v_root),
                Some(prev) => {
                    let implied = k * prev;
                    let tol = 1e-9 * val.norm().max(implied.norm()).max(1e-15);
                    if (implied - val).norm() > tol {
                        return Err(format!(
                            "conflicting Dirichlet values on constraint class containing dof {i}: {implied} vs {val}"
                        ));
                    }
                }
            }
        }
        let dead_root: Vec<bool> = root_val.iter().map(Option::is_some).collect();
        let red = Self::finish_from_dsu(n, &mut dsu, &dead_root);
        let mut g = vec![c(0.0, 0.0); n];
        for i in 0..n {
            let (r, _) = dsu.find(i);
            if let Some(vr) = root_val[r] {
                g[i] = red.ratio[i] * vr;
            }
        }
        Ok((red, g))
    }

    /// Real-valued convenience wrapper around [`Self::try_build_with_values`].
    pub fn try_build_real_with_values(
        n: usize,
        relations: &[(usize, usize, f64)],
        fixed_vals: &[(usize, f64)],
    ) -> Result<(Reduction, Vec<f64>), String> {
        let rel_c: Vec<(usize, usize, C)> = relations
            .iter()
            .map(|&(d, s, f)| (d, s, c(f, 0.0)))
            .collect();
        let fix_c: Vec<(usize, C)> = fixed_vals.iter().map(|&(i, v)| (i, c(v, 0.0))).collect();
        let (red, g_c) = Self::try_build_with_values(n, &rel_c, &fix_c)?;
        Ok((red, g_c.into_iter().map(|z| z.re).collect()))
    }

    fn finish_from_dsu(n: usize, dsu: &mut Dsu, dead_root: &[bool]) -> Reduction {
        let mut index_of = vec![usize::MAX; n];
        let mut roots = vec![];
        let mut ratio = vec![c(1.0, 0.0); n];
        let mut root_index = vec![usize::MAX; n];
        for i in 0..n {
            let (r, k) = dsu.find(i);
            ratio[i] = k;
            if dead_root[r] {
                continue;
            }
            if root_index[r] == usize::MAX {
                root_index[r] = roots.len();
                roots.push(r);
            }
            index_of[i] = root_index[r];
        }
        Reduction {
            n,
            roots,
            index_of,
            ratio,
        }
    }

    pub fn n_reduced(&self) -> usize {
        self.roots.len()
    }

    /// The prolongation `P` (`n x n_reduced`).
    pub fn prolong(&self) -> CCsr {
        let (mut indptr, mut indices, mut data) = (vec![0usize], vec![], vec![]);
        for i in 0..self.n {
            if self.index_of[i] != usize::MAX {
                indices.push(self.index_of[i]);
                data.push(self.ratio[i]);
            }
            indptr.push(indices.len());
        }
        CCsr::from_raw(self.n, self.n_reduced(), indptr, indices, data)
    }

    /// The real prolongation `P` (`n x n_reduced`); errors if any active class carries a non-real ratio.
    pub fn prolong_real(&self) -> Result<RCsr, String> {
        let (mut indptr, mut indices, mut data) = (vec![0usize], vec![], vec![]);
        for i in 0..self.n {
            if self.index_of[i] != usize::MAX {
                if self.ratio[i].im.abs() > 1e-12 {
                    return Err(format!(
                        "complex periodic ratio {} on dof {i} cannot be represented as RCsr",
                        self.ratio[i]
                    ));
                }
                indices.push(self.index_of[i]);
                data.push(self.ratio[i].re);
            }
            indptr.push(indices.len());
        }
        Ok(RCsr::from_raw(
            self.n,
            self.n_reduced(),
            indptr,
            indices,
            data,
        ))
    }

    fn ratio_scalars<T: Scalar>(&self) -> Result<Vec<T>, String> {
        let mut out = Vec::with_capacity(self.n);
        for (i, &r) in self.ratio.iter().enumerate() {
            if !T::IS_COMPLEX && self.index_of[i] != usize::MAX && r.im.abs() > 1e-12 {
                return Err(format!(
                    "complex constraint ratio {} on dof {i} requires complex arithmetic",
                    r
                ));
            }
            out.push(T::from_parts(r.re, r.im));
        }
        Ok(out)
    }

    fn build_groups(&self) -> (Vec<usize>, Vec<usize>) {
        let nr = self.n_reduced();
        let mut count = vec![0usize; nr + 1];
        for &idx in &self.index_of {
            if idx != usize::MAX {
                count[idx + 1] += 1;
            }
        }
        for p in 0..nr {
            count[p + 1] += count[p];
        }
        let mut next = count.clone();
        let mut members = vec![0usize; count[nr]];
        for (i, &idx) in self.index_of.iter().enumerate() {
            if idx != usize::MAX {
                members[next[idx]] = i;
                next[idx] += 1;
            }
        }
        (count, members)
    }

    fn congruence_fast_impl<T: Scalar>(&self, a: &Csr<T>, ratio_t: &[T]) -> Csr<T> {
        assert_eq!(a.nrows(), self.n);
        assert_eq!(a.ncols(), self.n);
        let nr = self.n_reduced();
        if nr == 0 {
            return Csr::zeros(0, 0);
        }
        let (grp_ptr, members) = self.build_groups();
        let nchunks = nr.div_ceil(CONG_CHUNK);
        let parallel = lpar::worth_parallel(a.nnz());
        let index_of = &self.index_of;

        type ChunkBlock<T> = (Vec<usize>, Vec<u32>, Vec<T>);
        let blocks: Vec<ChunkBlock<T>> = lpar::chunk_map(nchunks, parallel, |chunk_idx| {
            let p0 = chunk_idx * CONG_CHUNK;
            let p1 = ((chunk_idx + 1) * CONG_CHUNK).min(nr);
            let mut marker = vec![usize::MAX; nr];
            let mut acc = vec![T::ZERO; nr];
            let mut touched: Vec<u32> = Vec::new();
            let mut counts = Vec::with_capacity(p1 - p0);
            let mut out_idx = Vec::new();
            let mut out_val = Vec::new();
            for p in p0..p1 {
                touched.clear();
                for &i in &members[grp_ptr[p]..grp_ptr[p + 1]] {
                    let ri_conj = ratio_t[i].conj();
                    let (cols, vals) = a.row(i);
                    for (&j_u32, &a_ij) in cols.iter().zip(vals) {
                        let j = j_u32 as usize;
                        let q = index_of[j];
                        if q == usize::MAX {
                            continue;
                        }
                        let contrib = ri_conj * a_ij * ratio_t[j];
                        if marker[q] != p {
                            marker[q] = p;
                            acc[q] = contrib;
                            touched.push(q as u32);
                        } else {
                            acc[q] += contrib;
                        }
                    }
                }
                touched.sort_unstable();
                for &q in &touched {
                    out_idx.push(q);
                    out_val.push(acc[q as usize]);
                }
                counts.push(touched.len());
            }
            (counts, out_idx, out_val)
        });

        let total_nnz: usize = blocks.iter().map(|b| b.1.len()).sum();
        let mut indptr = Vec::with_capacity(nr + 1);
        indptr.push(0);
        let mut indices = Vec::with_capacity(total_nnz);
        let mut values = Vec::with_capacity(total_nnz);
        for (counts, idx, val) in blocks {
            for cnt in counts {
                indptr.push(*indptr.last().unwrap() + cnt);
            }
            indices.extend(idx);
            values.extend(val);
        }
        Csr::try_new(nr, nr, indptr, indices, values).expect("valid congruence CSR")
    }

    /// Single-pass `O(nnz)` Galerkin congruence `P^H A P` for complex matrices.
    pub fn congruence_fast(&self, a: &CCsr) -> CCsr {
        self.congruence_fast_impl(a, &self.ratio)
    }

    /// Single-pass `O(nnz)` Galerkin congruence `P^T A P` for real matrices; errors if any active ratio is complex.
    pub fn congruence_real(&self, a: &RCsr) -> Result<RCsr, String> {
        let rt: Vec<f64> = self.ratio_scalars()?;
        Ok(self.congruence_fast_impl(a, &rt))
    }

    /// Restricts a full RHS vector `f` via `f_red = P^H f`.
    pub fn restrict_rhs<T: Scalar>(&self, f: &[T]) -> Vec<T> {
        assert_eq!(f.len(), self.n);
        let nr = self.n_reduced();
        let mut out = vec![T::ZERO; nr];
        for i in 0..self.n {
            let p = self.index_of[i];
            if p != usize::MAX {
                let rc = T::from_parts(self.ratio[i].re, -self.ratio[i].im);
                out[p] += rc * f[i];
            }
        }
        out
    }

    /// Computes the reduced RHS with inhomogeneous Dirichlet lifting `f_red = P^H (f - A g)`.
    pub fn lift_rhs<T: Scalar>(&self, a: &Csr<T>, f: &[T], g: &[T]) -> Vec<T> {
        assert_eq!(a.nrows(), self.n);
        assert_eq!(a.ncols(), self.n);
        assert_eq!(f.len(), self.n);
        assert_eq!(g.len(), self.n);
        if g.iter().all(|&x| x == T::ZERO) {
            return self.restrict_rhs(f);
        }
        let ag = a.matvec(g);
        let eff: Vec<T> = f.iter().zip(&ag).map(|(&fi, &agi)| fi - agi).collect();
        self.restrict_rhs(&eff)
    }

    pub fn expand(&self, xr: &[C]) -> Vec<C> {
        (0..self.n)
            .map(|i| {
                if self.index_of[i] == usize::MAX {
                    c(0.0, 0.0)
                } else {
                    self.ratio[i] * xr[self.index_of[i]]
                }
            })
            .collect()
    }

    /// Expands a reduced solution `xr` back to the full vector `x = P x_red + g`.
    pub fn expand_with<T: Scalar>(&self, xr: &[T], g: &[T]) -> Vec<T> {
        assert_eq!(xr.len(), self.n_reduced());
        assert_eq!(g.len(), self.n);
        (0..self.n)
            .map(|i| {
                let p = self.index_of[i];
                if p == usize::MAX {
                    g[i]
                } else {
                    T::from_parts(self.ratio[i].re, self.ratio[i].im) * xr[p]
                }
            })
            .collect()
    }
}

/// Single-pass `O(nnz)` congruence `P^H A P` from a `Reduction`.
pub fn congruence_fast(red: &Reduction, a: &CCsr) -> CCsr {
    red.congruence_fast(a)
}

/// Single-pass `O(nnz)` real congruence `P^T A P` from a `Reduction`.
pub fn congruence_real(red: &Reduction, a: &RCsr) -> Result<RCsr, String> {
    red.congruence_real(a)
}

/// Restricts a full RHS vector `f` via `P^H f`.
pub fn restrict_rhs<T: Scalar>(red: &Reduction, f: &[T]) -> Vec<T> {
    red.restrict_rhs(f)
}

/// Sparse complex product.
pub fn ccsr_mul(a: &CCsr, b: &CCsr) -> CCsr {
    assert_eq!(a.ncols(), b.nrows());
    let (mut indptr, mut indices, mut data) = (vec![0usize], vec![], vec![]);
    let mut mark = vec![usize::MAX; b.ncols()];
    let mut acc = vec![c(0.0, 0.0); b.ncols()];
    let mut touched: Vec<usize> = vec![];
    for i in 0..a.nrows() {
        touched.clear();
        for ka in a.indptr()[i]..a.indptr()[i + 1] {
            let (k, av) = (a.indices()[ka] as usize, a.values()[ka]);
            for kb in b.indptr()[k]..b.indptr()[k + 1] {
                let j = b.indices()[kb] as usize;
                if mark[j] != i {
                    mark[j] = i;
                    acc[j] = c(0.0, 0.0);
                    touched.push(j);
                }
                acc[j] += av * b.values()[kb];
            }
        }
        touched.sort_unstable();
        for &j in &touched {
            indices.push(j);
            data.push(acc[j]);
        }
        indptr.push(indices.len());
    }
    CCsr::from_raw(a.nrows(), b.ncols(), indptr, indices, data)
}

/// Conjugate transpose.
pub fn ccsr_adjoint(a: &CCsr) -> CCsr {
    let t = a.transpose();
    t.conj()
}

/// `P^H A P`.
pub fn congruence(p: &CCsr, a: &CCsr) -> CCsr {
    ccsr_mul(&ccsr_adjoint(p), &ccsr_mul(a, p))
}

#[allow(dead_code)]
fn _unused(_: &CCoo) {}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linalg::driver::DirectSolver;

    #[test]
    fn congruence_fast_matches_two_matmul_and_real_lifting_solves_exactly() {
        let a = RCsr::from_triplets(
            5,
            5,
            &[
                (0, 0, 4.0),
                (0, 1, -1.0),
                (1, 0, -1.0),
                (1, 1, 5.0),
                (1, 2, -2.0),
                (2, 1, -2.0),
                (2, 2, 6.0),
                (2, 3, -1.5),
                (3, 2, -1.5),
                (3, 3, 7.0),
                (3, 4, -0.5),
                (4, 3, -0.5),
                (4, 4, 3.0),
            ],
        )
        .unwrap();
        // Complex periodic relation + real equipotential relation
        let ph = phase_factor(0.7);
        let red_c = Reduction::try_build(5, &[(4, 1, ph), (3, 2, c(1.0, 0.0))], &[0]).unwrap();
        let ac = a.to_complex();
        let expected = congruence(&red_c.prolong(), &ac);
        let fast = congruence_fast(&red_c, &ac);
        assert_eq!(fast.nrows(), expected.nrows());
        for i in 0..fast.nrows() {
            for j in 0..fast.ncols() {
                assert!((fast.get(i, j) - expected.get(i, j)).norm() < 1e-13);
            }
        }

        // Real inhomogeneous lifting: x[0] = 2.5, x[3] = x[2] (equipotential), x[4] = 1.0 * x[1]
        let (red_r, g) =
            Reduction::try_build_real_with_values(5, &[(3, 2, 1.0), (4, 1, 1.0)], &[(0, 2.5)])
                .unwrap();
        let a_red = congruence_real(&red_r, &a).unwrap();
        let p_real = red_r.prolong_real().unwrap();
        assert_eq!(p_real.ncols(), red_r.n_reduced());
        let f = vec![1.0, -2.0, 3.0, 0.5, -1.5];
        let rhs_red = red_r.lift_rhs(&a, &f, &g);
        let x_red = DirectSolver::new(&a_red, false).unwrap().solve(&rhs_red);
        let x_full = red_r.expand_with(&x_red, &g);
        assert!((x_full[0] - 2.5).abs() < 1e-13);
        assert!((x_full[3] - x_full[2]).abs() < 1e-13);
        assert!((x_full[4] - x_full[1]).abs() < 1e-13);
        let ax = a.matvec(&x_full);
        // Check P^T (A x - f) == 0
        let residual_proj = red_r.restrict_rhs(&(0..5).map(|i| ax[i] - f[i]).collect::<Vec<_>>());
        assert!(
            residual_proj.iter().all(|v| v.abs() < 1e-12),
            "residual {residual_proj:?}"
        );
    }

    #[test]
    fn dsu_detects_cycle_and_fixed_dirichlet_collisions() {
        // Conflicting cycle: x1 = x0, x2 = x1, x2 = -x0
        let err_cyc = Reduction::try_build(
            3,
            &[
                (1, 0, c(1.0, 0.0)),
                (2, 1, c(1.0, 0.0)),
                (2, 0, c(-1.0, 0.0)),
            ],
            &[],
        )
        .unwrap_err();
        assert!(err_cyc.contains("cycle"), "{err_cyc}");

        // Consistent cycle passes
        assert!(Reduction::try_build(
            3,
            &[
                (1, 0, c(1.0, 0.0)),
                (2, 1, c(1.0, 0.0)),
                (2, 0, c(1.0, 0.0))
            ],
            &[],
        )
        .is_ok());

        // Short circuit: x1 = x0, x0 = 0 V, x1 = 1 V
        let err_fix =
            Reduction::try_build_real_with_values(2, &[(1, 0, 1.0)], &[(0, 0.0), (1, 1.0)])
                .unwrap_err();
        assert!(err_fix.contains("conflicting Dirichlet"), "{err_fix}");
    }

    #[test]
    fn match_vertices_rejects_non_bijective_and_handles_multiscale() {
        let p = Periodic {
            source: vec![10],
            dest: vec![20],
            phase: 0.0,
        };

        // Case 0: Multi-scale 100 nm feature inside a 10 mm unit cell (and 1e-8 inside 1.0)
        // must match cleanly without false ambiguity (translation-invariant).
        for offset in [[0.0, 0.0], [123.45, -67.89]] {
            let pts_ms = vec![
                offset[0],
                offset[1],
                offset[0],
                offset[1] + 1e-7,
                offset[0],
                offset[1] + 1e-2,
                offset[0] + 1e-2,
                offset[1],
                offset[0] + 1e-2,
                offset[1] + 1e-7,
                offset[0] + 1e-2,
                offset[1] + 1e-2,
            ];
            let mesh_ms = SimplexMesh::new(
                2,
                pts_ms,
                vec![0, 2, 3],
                vec![1],
                vec![0, 1, 1, 2, 3, 4, 4, 5],
                vec![10, 10, 20, 20],
            );
            let m = match_vertices_with_translation(&mesh_ms, &p, Some(&[1e-2, 0.0]))
                .expect("100 nm periodic feature in 10 mm cell must match cleanly");
            assert_eq!(m.map.get(&0), Some(&3));
            assert_eq!(m.map.get(&1), Some(&4));
            assert_eq!(m.map.get(&2), Some(&5));
        }

        // Case 1: Ambiguous match (two destination vertices within local tol ~ 5e-6 on a 0.5 edge).
        let pts_amb = vec![0.0, 0.0, 0.0, 0.5, 0.0, 1.0, 1.0, 0.0, 1.0, 1e-9, 1.0, 1.0];
        let mesh_amb = SimplexMesh::new(
            2,
            pts_amb,
            vec![0, 2, 3],
            vec![1],
            vec![0, 1, 1, 2, 3, 5, 4, 5],
            vec![10, 10, 20, 20],
        );
        let Err(err_amb) = match_vertices_with_translation(&mesh_amb, &p, Some(&[1.0, 0.0])) else {
            panic!("expected ambiguous periodic match to fail");
        };
        assert!(err_amb.contains("ambiguous"), "unexpected error: {err_amb}");

        // Case 2: Non-bijective collision (two source vertices on coarse edges both uniquely pick dest vertex 3).
        let pts_col = vec![
            0.0,
            0.0,
            0.0,
            1e-9,
            0.0,
            1.0,
            1.0,
            5e-10,
            1.0,
            0.5,
            1.0,
            0.5 + 5e-10,
        ];
        let mesh_col = SimplexMesh::new(
            2,
            pts_col,
            vec![0, 2, 3],
            vec![1],
            vec![0, 2, 1, 2, 3, 4, 4, 5],
            vec![10, 10, 20, 20],
        );
        let Err(err_col) = match_vertices_with_translation(&mesh_col, &p, Some(&[1.0, 0.0])) else {
            panic!("expected non-bijective periodic match to fail");
        };
        assert!(
            err_col.contains("non-bijective"),
            "unexpected error: {err_col}"
        );
    }

    #[test]
    fn reduction_build_zeros_inconsistent_cycle_while_preserving_consistent_cycle() {
        // Floating conductor equipotential (x_1 = x_0, x_2 = x_0) crossing a non-zero-phase
        // periodic boundary (x_2 = i * x_1) implies x_0 = x_1 = x_2 = 0, leaving independent
        // interior node x_3 free.
        let ph = phase_factor(std::f64::consts::FRAC_PI_2);
        let rels_conflict = [(2, 1, ph), (1, 0, c(1.0, 0.0)), (2, 0, c(1.0, 0.0))];
        let red_conflict = Reduction::build(4, &rels_conflict, &[]);
        assert_eq!(red_conflict.roots, vec![3]);
        let x_full = red_conflict.expand(&[c(2.0, -1.0)]);
        assert_eq!(
            x_full,
            vec![c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0), c(2.0, -1.0)]
        );

        // Zero-phase periodic boundary (f = 1) has a consistent cycle and keeps the conductor class free.
        let rels_ok = [
            (2, 1, c(1.0, 0.0)),
            (1, 0, c(1.0, 0.0)),
            (2, 0, c(1.0, 0.0)),
        ];
        let red_ok = Reduction::build(4, &rels_ok, &[]);
        assert_eq!(red_ok.n_reduced(), 2);

        // `try_build` continues to report an explicit error on inconsistent cycles.
        assert!(Reduction::try_build(4, &rels_conflict, &[]).is_err());
    }

    #[test]
    fn nodal_and_mixed_periodic_report_non_congruent_face_triangulation_when_vertices_match() {
        use crate::edge_mixed::{
            ned_mixed_periodic_prolongation, ned_mixed_periodic_relations, NedMixed,
        };
        use crate::mesh::cells::{CellMesh, CellType};
        use crate::mesh::mixed::MixedDiscretisation;

        // Unit cube [0, 1]^3 decomposed into 5 tetrahedra whose opposite x = 0 and x = 1 faces
        // share matching 4 corner vertices yet carry opposite surface diagonals:
        // x = 0 has diagonal (0, 3) [(0,0,0)-(0,1,1)], while x = 1 has diagonal (5, 6) [(1,1,0)-(1,0,1)].
        let pts = [
            [0.0, 0.0, 0.0], // 0
            [0.0, 1.0, 0.0], // 1
            [0.0, 0.0, 1.0], // 2
            [0.0, 1.0, 1.0], // 3
            [1.0, 0.0, 0.0], // 4
            [1.0, 1.0, 0.0], // 5
            [1.0, 0.0, 1.0], // 6
            [1.0, 1.0, 1.0], // 7
        ];
        let tets = [
            [0u32, 1, 3, 5],
            [0, 2, 3, 6],
            [0, 4, 5, 6],
            [3, 5, 6, 7],
            [0, 3, 5, 6],
        ];
        let mut cm = CellMesh::<3>::new();
        cm.points = pts.to_vec();
        for t in &tets {
            cm.push_cell(CellType::Tet, t, 1);
        }
        // x = 0 boundary facets (label 10): diagonal (0, 3)
        cm.push_facet(&[0, 3, 1], 10);
        cm.push_facet(&[0, 2, 3], 10);
        // x = 1 boundary facets (label 20): diagonal (5, 6)
        cm.push_facet(&[4, 5, 6], 20);
        cm.push_facet(&[5, 7, 6], 20);

        let sm = SimplexMesh::from_cells(&cm).unwrap();
        let p = Periodic {
            source: vec![10],
            dest: vec![20],
            phase: 0.4,
        };
        let mt = match_vertices(&sm, &p).expect("all 4 wall vertices must match 1-to-1");
        let err_nodal = nodal_relations(&sm, 2, 1, &mt, p.phase).unwrap_err();
        assert!(
            err_nodal.contains("periodic face triangles differ between source and destination boundary: vertices matched, edge (0, 3) has no mapped counterpart; surface triangulations are not congruent"),
            "unexpected nodal_relations error: {err_nodal}"
        );

        let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let ned = NedMixed::new(&mixed, 1);
        let err_ned =
            ned_mixed_periodic_relations(&mixed, &ned, &[0, 1], &mt.map, p.phase).unwrap_err();
        assert!(
            err_ned.contains("periodic face triangles differ between source and destination boundary: vertices matched, edge (0, 3) has no mapped counterpart; surface triangulations are not congruent"),
            "unexpected ned_mixed_periodic_relations error: {err_ned}"
        );
        let err_prol =
            ned_mixed_periodic_prolongation(&mixed, &ned, &[(&[0, 1], &mt.map, p.phase)], &[])
                .unwrap_err();
        assert!(
            err_prol.contains("periodic face triangles differ between source and destination boundary: vertices matched, edge (0, 3) has no mapped counterpart; surface triangulations are not congruent"),
            "unexpected ned_mixed_periodic_prolongation error: {err_prol}"
        );
    }
}
