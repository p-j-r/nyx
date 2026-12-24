//! The triangulation core shared by the geom path (`geomdrive`): chains of boundary points become a constrained Delaunay triangulation with
//! Ruppert refinement (via the `spade` crate), cells labelled by a domain function; and the sweep of a section along y into layered
//! tetrahedra (`extrude_y`).

use crate::mesh::SimplexMesh;
use serde::{Deserialize, Serialize};
use spade::{
    AngleLimit, ConstrainedDelaunayTriangulation, Point2, RefinementParameters, Triangulation,
};
use std::collections::{HashMap, HashSet, VecDeque};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Layer {
    pub thickness: f64,
    pub n: usize,
    /// added to the domain numbers of this layer's cells
    pub domain_offset: i32,
    /// when set, every cell of the layer takes this domain number whatever its 2D region (a layer of cladding above and below a patterned
    /// slab: the pattern's regions are all the cladding there); the offset is then not added
    #[serde(default)]
    pub fill: Option<i32>,
}

/// One closed polyline edge chain: sample points and the boundary label of every segment.
pub(crate) struct Chain {
    pub pts: Vec<[f64; 2]>,
    pub label: i32,
    /// ties between chains on the same segment go to the larger `part`
    pub part: usize,
}

pub(crate) fn dist_point_segment(p: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    let (ab, ap) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
    let l2 = ab[0] * ab[0] + ab[1] * ab[1];
    let t = if l2 > 0.0 {
        ((ap[0] * ab[0] + ap[1] * ab[1]) / l2).clamp(0.0, 1.0)
    } else {
        0.0
    };
    ((a[0] + t * ab[0] - p[0]).powi(2) + (a[1] + t * ab[1] - p[1]).powi(2)).sqrt()
}

/// One lattice fill: a region that wants elements of size `h` (finer than the global size) inside the box `lo..hi`; `owner` says whether a point is
/// painted by this region.
pub(crate) struct Fill<'a> {
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    pub h: f64,
    pub owner: Box<dyn Fn([f64; 2]) -> bool + 'a>,
}

/// 2D periodic chain-part pair `(src_part, dst_part, shift)` (`p_dst = p_src + shift`) mirrored
/// deterministically after Spade Ruppert refinement (`G7-2`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct PeriodicEdge2 {
    pub src_part: usize,
    pub dst_part: usize,
    pub shift: [f64; 2],
}

pub(crate) struct MeshParams {
    /// global element size (the area limit of the refinement)
    pub h: f64,
    /// the smallest size asked for anywhere (base spacing of the octave lattice grid)
    pub h_fine_min: f64,
    pub min_angle_deg: f64,
    /// bounding box of the chains
    pub lo: [f64; 2],
    pub hi: [f64; 2],
    /// cap on additional Steiner vertices as a multiple of initial vertices (`None`: area-scaled default, see
    /// `default_steiner_budget`)
    pub max_steiner_multiplier: Option<usize>,
    /// fail with `Err` if Ruppert refinement stops before completion or leaves unhealed interior slivers
    pub strict_mesh: bool,
    /// optional upper cap on 2D cell / additional vertex budget
    pub max_cells: Option<usize>,
    /// paired 2D periodic boundary chain parts mirrored after Ruppert refinement
    pub periodic_edges: Vec<PeriodicEdge2>,
    /// boundary labels corresponding to embedded zero-thickness 2D `Op::Sheet` chains whose interior
    /// constrained edges (`edge_count == 2`) should also be emitted into `facets` / `facet_labels`
    pub sheet_labels: HashSet<i32>,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct MeshChainsReport {
    #[cfg_attr(not(test), allow(dead_code))]
    pub n_init: usize,
    #[cfg_attr(not(test), allow(dead_code))]
    pub added_vertices: usize,
    #[cfg_attr(not(test), allow(dead_code))]
    pub refinement_complete: bool,
    #[cfg_attr(not(test), allow(dead_code))]
    pub healed_caps: usize,
    #[cfg_attr(not(test), allow(dead_code))]
    pub dropped_slivers: usize,
    pub warnings: Vec<String>,
}

/// Optional 3D sheet-stack extras passed by `sheet3d`: deterministic gap-centerline seeds,
/// per-chain terminal ownership IDs for cross-terminal bridging audits, dielectric gap domain IDs,
/// and a fixed interior reference frame for outer-box meshing invariance (`FR-28`, `FR-31`).
pub(crate) struct SheetChainExtras<'a> {
    pub gap_seeds: &'a [([f64; 2], f64)],
    pub chain_owner: &'a [u32],
    pub dielectric_domains: &'a HashSet<i32>,
    pub ref_frame: Option<([f64; 2], [f64; 2])>,
}

#[derive(Clone, Copy)]
struct SegEntry {
    a: [f64; 2],
    b: [f64; 2],
    part: usize,
    label: i32,
    owner: u32,
    orig_idx: usize,
    bbox: [f64; 4],
}

enum SegBvhKind {
    Leaf { start: usize, end: usize },
    Branch { left: usize, right: usize },
}

struct SegBvhNode {
    bbox: [f64; 4],
    kind: SegBvhKind,
}

/// Flat `Vec`-backed 2D AABB BVH over chain segments for $O(\log N)$ boundary proximity and facet labelling.
struct SegBvh2 {
    segs: Vec<SegEntry>,
    nodes: Vec<SegBvhNode>,
}

impl SegBvh2 {
    fn build(chains: &[Chain], chain_owner: &[u32]) -> Self {
        let mut segs = Vec::new();
        for (ci, ch) in chains.iter().enumerate() {
            let owner = chain_owner.get(ci).copied().unwrap_or(0);
            for w in ch.pts.windows(2) {
                let orig_idx = segs.len();
                let bbox = [
                    w[0][0].min(w[1][0]),
                    w[0][1].min(w[1][1]),
                    w[0][0].max(w[1][0]),
                    w[0][1].max(w[1][1]),
                ];
                segs.push(SegEntry {
                    a: w[0],
                    b: w[1],
                    part: ch.part,
                    label: ch.label,
                    owner,
                    orig_idx,
                    bbox,
                });
            }
        }
        let mut nodes = Vec::with_capacity(segs.len().saturating_mul(2));
        if !segs.is_empty() {
            let n = segs.len();
            Self::build_rec(&mut segs, 0, n, &mut nodes);
        }
        Self { segs, nodes }
    }

    fn build_rec(
        segs: &mut [SegEntry],
        start: usize,
        end: usize,
        nodes: &mut Vec<SegBvhNode>,
    ) -> usize {
        let mut bbox = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        let mut cbox = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for s in &segs[start..end] {
            bbox[0] = bbox[0].min(s.bbox[0]);
            bbox[1] = bbox[1].min(s.bbox[1]);
            bbox[2] = bbox[2].max(s.bbox[2]);
            bbox[3] = bbox[3].max(s.bbox[3]);
            let cx = 0.5 * (s.bbox[0] + s.bbox[2]);
            let cy = 0.5 * (s.bbox[1] + s.bbox[3]);
            cbox[0] = cbox[0].min(cx);
            cbox[1] = cbox[1].min(cy);
            cbox[2] = cbox[2].max(cx);
            cbox[3] = cbox[3].max(cy);
        }
        let idx = nodes.len();
        nodes.push(SegBvhNode {
            bbox,
            kind: SegBvhKind::Leaf { start, end },
        });
        if end - start <= 8 {
            return idx;
        }
        let axis = usize::from(cbox[3] - cbox[1] > cbox[2] - cbox[0]);
        let mid = start + (end - start) / 2;
        segs[start..end].select_nth_unstable_by(mid - start, |x, y| {
            let cx = 0.5 * (x.bbox[axis] + x.bbox[axis + 2]);
            let cy = 0.5 * (y.bbox[axis] + y.bbox[axis + 2]);
            cx.total_cmp(&cy).then_with(|| x.orig_idx.cmp(&y.orig_idx))
        });
        let left = Self::build_rec(segs, start, mid, nodes);
        let right = Self::build_rec(segs, mid, end, nodes);
        nodes[idx].kind = SegBvhKind::Branch { left, right };
        idx
    }

    #[inline]
    fn box_dist_sq(b: &[f64; 4], p: [f64; 2]) -> f64 {
        let dx = (b[0] - p[0]).max(p[0] - b[2]).max(0.0);
        let dy = (b[1] - p[1]).max(p[1] - b[3]).max(0.0);
        dx * dx + dy * dy
    }

    fn any_within(&self, p: [f64; 2], r: f64) -> bool {
        if self.nodes.is_empty() {
            return false;
        }
        let r2 = r * r;
        let mut stack = [0usize; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp]];
            if Self::box_dist_sq(&node.bbox, p) >= r2 {
                continue;
            }
            match node.kind {
                SegBvhKind::Leaf { start, end } => {
                    for s in &self.segs[start..end] {
                        if Self::box_dist_sq(&s.bbox, p) < r2 && dist_point_segment(p, s.a, s.b) < r
                        {
                            return true;
                        }
                    }
                }
                SegBvhKind::Branch { left, right } => {
                    stack[sp] = right;
                    stack[sp + 1] = left;
                    sp += 2;
                }
            }
        }
        false
    }

    fn candidates_within(&self, p: [f64; 2], r: f64, out: &mut Vec<usize>) {
        out.clear();
        if self.nodes.is_empty() {
            return;
        }
        let r2 = r * r;
        let mut stack = [0usize; 64];
        let mut sp = 1usize;
        while sp > 0 {
            sp -= 1;
            let node = &self.nodes[stack[sp]];
            if Self::box_dist_sq(&node.bbox, p) >= r2 {
                continue;
            }
            match node.kind {
                SegBvhKind::Leaf { start, end } => {
                    for (i, s) in self.segs[start..end].iter().enumerate() {
                        if Self::box_dist_sq(&s.bbox, p) < r2 {
                            out.push(start + i);
                        }
                    }
                }
                SegBvhKind::Branch { left, right } => {
                    stack[sp] = right;
                    stack[sp + 1] = left;
                    sp += 2;
                }
            }
        }
        out.sort_unstable_by_key(|&idx| self.segs[idx].orig_idx);
    }
}

struct OctaveLevel {
    cell_size: f64,
    pts: HashMap<(i64, i64), Vec<[f64; 2]>>,
    has_finer: HashSet<(i64, i64)>,
}

/// Hierarchical octave-bucketed hash grid (`l_k = 2^k * 0.6 * h_fine_min`) bounding proximity probes to $\le 5 \times 5$
/// per active octave while preserving exact distance rejection `< 0.6 * h` across arbitrary size ratios.
struct OctaveFillGrid {
    l0: f64,
    h_fine_min: f64,
    levels: Vec<OctaveLevel>,
}

impl OctaveFillGrid {
    fn new(l0: f64, h_fine_min: f64, fills: &[Fill], extra_hs: impl Iterator<Item = f64>) -> Self {
        let mut k_max = 0usize;
        for f in fills {
            let k = Self::octave_of_static(f.h, h_fine_min);
            k_max = k_max.max(k);
        }
        for h in extra_hs {
            let k = Self::octave_of_static(h, h_fine_min);
            k_max = k_max.max(k);
        }
        let levels = (0..=k_max)
            .map(|m| OctaveLevel {
                cell_size: l0 * ((1u64 << m) as f64),
                pts: HashMap::new(),
                has_finer: HashSet::new(),
            })
            .collect();
        Self {
            l0,
            h_fine_min,
            levels,
        }
    }

    #[inline]
    fn octave_of_static(h: f64, h_fine_min: f64) -> usize {
        let ratio = (h / (h_fine_min * (1.0 + 1e-11))).max(1.0);
        (ratio.log2().floor() as usize).min(30)
    }

    #[inline]
    fn octave_of(&self, h: f64) -> usize {
        Self::octave_of_static(h, self.h_fine_min).min(self.levels.len().saturating_sub(1))
    }

    #[inline]
    fn base_cell(&self, x: f64) -> i64 {
        (x / self.l0).floor() as i64
    }

    fn insert(&mut self, p: [f64; 2], h: f64) {
        let k = self.octave_of(h);
        let cx0 = self.base_cell(p[0]);
        let cy0 = self.base_cell(p[1]);
        self.levels[k]
            .pts
            .entry((cx0 >> k, cy0 >> k))
            .or_default()
            .push(p);
        for m in (k + 1)..self.levels.len() {
            self.levels[m].has_finer.insert((cx0 >> m, cy0 >> m));
        }
    }

    fn near_any(&self, p: [f64; 2], r: f64, h: f64) -> bool {
        let k = self.octave_of(h);
        let r_pad = r * (1.0 + 1e-12);
        let bx_lo = self.base_cell(p[0] - r_pad);
        let bx_hi = self.base_cell(p[0] + r_pad);
        let by_lo = self.base_cell(p[1] - r_pad);
        let by_hi = self.base_cell(p[1] + r_pad);

        // 1. Active octaves `m >= k`: window `(cx_lo..=cx_hi) x (cy_lo..=cy_hi)` spans <= 6x6 cells (exact power-of-two `h` with `r_pad`)
        for m in k..self.levels.len() {
            let lvl = &self.levels[m];
            if lvl.pts.is_empty() {
                continue;
            }
            let (cx_lo, cx_hi) = (bx_lo >> m, bx_hi >> m);
            let (cy_lo, cy_hi) = (by_lo >> m, by_hi >> m);
            debug_assert!(cx_hi - cx_lo <= 5 && cy_hi - cy_lo <= 5);
            for cx in cx_lo..=cx_hi {
                for cy in cy_lo..=cy_hi {
                    if let Some(bucket) = lvl.pts.get(&(cx, cy)) {
                        if bucket.iter().any(|q| (q[0] - p[0]).hypot(q[1] - p[1]) < r) {
                            return true;
                        }
                    }
                }
            }
        }

        // 2. Finer octaves `m < k`: prune empty / distant / wholly-contained coarse cells via `has_finer`
        if k > 0 && !self.levels[k].has_finer.is_empty() {
            let mut stack: Vec<(usize, i64, i64)> = Vec::with_capacity(32);
            let (cx_lo, cx_hi) = (bx_lo >> k, bx_hi >> k);
            let (cy_lo, cy_hi) = (by_lo >> k, by_hi >> k);
            for cx in cx_lo..=cx_hi {
                for cy in cy_lo..=cy_hi {
                    if self.levels[k].has_finer.contains(&(cx, cy)) {
                        stack.push((k, cx, cy));
                    }
                }
            }
            while let Some((m, cx, cy)) = stack.pop() {
                let lm = self.levels[m].cell_size;
                let (x0, x1) = (cx as f64 * lm, (cx + 1) as f64 * lm);
                let (y0, y1) = (cy as f64 * lm, (cy + 1) as f64 * lm);
                let pad = 1e-11 * x0.abs().max(x1.abs()).max(y0.abs()).max(y1.abs()).max(lm);
                let dx_min = (x0 - pad - p[0]).max(p[0] - (x1 + pad)).max(0.0);
                let dy_min = (y0 - pad - p[1]).max(p[1] - (y1 + pad)).max(0.0);
                if dx_min.hypot(dy_min) >= r {
                    continue;
                }
                let dx_max = (p[0] - (x0 - pad)).abs().max((p[0] - (x1 + pad)).abs());
                let dy_max = (p[1] - (y0 - pad)).abs().max((p[1] - (y1 + pad)).abs());
                if dx_max.hypot(dy_max) < r {
                    return true;
                }
                let child_m = m - 1;
                let child_lvl = &self.levels[child_m];
                for dcx in 0..=1 {
                    for dcy in 0..=1 {
                        let (ccx, ccy) = ((cx << 1) + dcx, (cy << 1) + dcy);
                        if let Some(bucket) = child_lvl.pts.get(&(ccx, ccy)) {
                            if bucket.iter().any(|q| (q[0] - p[0]).hypot(q[1] - p[1]) < r) {
                                return true;
                            }
                        }
                        if child_m > 0 && child_lvl.has_finer.contains(&(ccx, ccy)) {
                            stack.push((child_m, ccx, ccy));
                        }
                    }
                }
            }
        }
        false
    }
}

/// Ceiling on the default (area-scaled) Ruppert Steiner budget when neither `max_steiner_multiplier` nor `max_cells` is
/// given, so a refinement that cannot reach its angle bound still terminates.
pub(crate) const DEFAULT_STEINER_CEILING: usize = 20_000_000;

/// Area of everything the refinement works on: the inner faces of the triangulation (its convex hull, since
/// the refinement runs without `exclude_outer_faces`), in the triangulation's normalised coordinates.
fn triangulated_area(cdt: &ConstrainedDelaunayTriangulation<Point2<f64>>) -> f64 {
    cdt.inner_faces()
        .map(|f| {
            let [a, b, c] = f.positions();
            0.5 * ((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)).abs()
        })
        .sum()
}

/// Default cap on the Steiner vertices Ruppert refinement may add (`max_steiner_multiplier` unset): the old
/// `max(20 * n_init, 100_000)`, raised to 8 times the number of largest admissible triangles (area limit
/// `h^2 / 2`) that tile the refined area. A uniform 25 degree mesh places about 2 vertices per such
/// triangle (V3: a 2.6 um square at 10 nm needs ~290k vertices for ~135k area-limit triangles), so valid fine
/// meshes and thin curved walls whose hull is mostly outside the shapes (LA4) complete, while a refinement
/// that cannot terminate is still stopped (at most [`DEFAULT_STEINER_CEILING`], and `max_cells` when set).
fn default_steiner_budget(n_init: usize, hull_area: f64, h_rel: f64) -> usize {
    let area_limit = 0.5 * h_rel * h_rel;
    let n_tri = if area_limit > 0.0 && hull_area.is_finite() {
        (hull_area / area_limit).min(DEFAULT_STEINER_CEILING as f64)
    } else {
        0.0
    };
    let by_area = (8.0 * n_tri).ceil().min(DEFAULT_STEINER_CEILING as f64) as usize;
    n_init
        .saturating_mul(20)
        .max(100_000)
        .max(by_area)
        .min(DEFAULT_STEINER_CEILING.max(n_init.saturating_mul(20)))
}

/// The shared tail of the meshers: constrained Delaunay triangulation of the chains (conforming, labelled), lattice points, Ruppert refinement,
/// cells labelled by `domain_at` (None: no cell) and boundary facets labelled by the chain they lie on.
pub(crate) fn mesh_chains(
    chains: &[Chain],
    fills: &[Fill],
    mp: &MeshParams,
    domain_at: &dyn Fn([f64; 2]) -> Option<i32>,
) -> Result<(SimplexMesh, MeshChainsReport), String> {
    mesh_chains_with_seeds(chains, fills, mp, domain_at, None)
}

/// Extended entry point for `sheet3d` supporting deterministic gap-centerline seeds, cross-terminal
/// bridging triangle audits with localized angle-fallback refinement, and fixed interior reference frames.
pub(crate) fn mesh_chains_with_seeds(
    chains: &[Chain],
    fills: &[Fill],
    mp: &MeshParams,
    domain_at: &dyn Fn([f64; 2]) -> Option<i32>,
    extras: Option<&SheetChainExtras<'_>>,
) -> Result<(SimplexMesh, MeshChainsReport), String> {
    let (lo, hi, h_global) = (mp.lo, mp.hi, mp.h);
    let (ref_lo, ref_hi) = extras.and_then(|e| e.ref_frame).unwrap_or((lo, hi));
    let scale = (ref_hi[0] - ref_lo[0])
        .max(ref_hi[1] - ref_lo[1])
        .max(1e-300);
    // triangulate in coordinates centred on the shapes and scaled to about one, so rounding errors are
    // relative to the size of the model whatever its units or position (nanometre structures
    // sit at 1e-6 offsets and would otherwise get slivers)
    let c0 = [0.5 * (ref_lo[0] + ref_hi[0]), 0.5 * (ref_lo[1] + ref_hi[1])];
    let nrm = |p: [f64; 2]| [(p[0] - c0[0]) / scale, (p[1] - c0[1]) / scale];
    let den = |p: [f64; 2]| [p[0] * scale + c0[0], p[1] * scale + c0[1]];
    let mut cdt: ConstrainedDelaunayTriangulation<Point2<f64>> =
        ConstrainedDelaunayTriangulation::new();
    for ch in chains {
        let mut prev = None;
        for p in &ch.pts {
            let pn = nrm(*p);
            let v = cdt
                .insert(Point2::new(pn[0], pn[1]))
                .map_err(|e| format!("meshing failed: {e:?}"))?;
            if let Some(q) = prev {
                if q != v {
                    cdt.add_constraint_and_split(q, v, |p| p);
                }
            }
            prev = Some(v);
        }
    }
    let n_chain_verts = cdt.num_vertices();
    // interior lattice points where a shape asks for a finer size than the global one. A point is
    // inserted only where this shape is the one that paints the cell (later shapes override), so
    // overlapping shapes do not interleave two lattices, and never close to a boundary sample or to
    // an earlier lattice point (which would give needle triangles)
    let h_fine_min = mp.h_fine_min.max(1e-300);
    let lcell = (0.6 * h_fine_min).max(1e-9 * scale);
    let chain_owner = extras.map_or(&[][..], |e| e.chain_owner);
    let gap_seeds = extras.map_or(&[][..], |e| e.gap_seeds);
    let seg_bvh = SegBvh2::build(chains, chain_owner);
    let fill_vert_cap = mp.max_cells.map(|mc| n_chain_verts.saturating_add(mc));
    if !fills.is_empty() || !gap_seeds.is_empty() {
        let mut octave_grid =
            OctaveFillGrid::new(lcell, h_fine_min, fills, gap_seeds.iter().map(|&(_, d)| d));
        // Deterministic gap-centerline seed vertices first so direct cross-gap triangles cannot form
        for &(p_mid, d_gap) in gap_seeds {
            if fill_vert_cap.is_some_and(|cap| cdt.num_vertices() >= cap) {
                break;
            }
            if d_gap > 0.0
                && domain_at(p_mid).is_some()
                && !seg_bvh.any_within(p_mid, 0.25 * d_gap)
                && !octave_grid.near_any(p_mid, 0.45 * d_gap, d_gap)
            {
                let pn = nrm(p_mid);
                let _ = cdt.insert(Point2::new(pn[0], pn[1]));
                octave_grid.insert(p_mid, d_gap);
            }
        }
        'fill_loop: for fill in fills {
            let (h, blo, bhi) = (fill.h, fill.lo, fill.hi);
            let dy = h * 3f64.sqrt() / 2.0;
            let mut row = 0;
            let mut y = blo[1] + dy;
            while y < bhi[1] {
                let mut x = blo[0] + if row % 2 == 0 { 0.5 * h } else { h };
                while x < bhi[0] {
                    if fill_vert_cap.is_some_and(|cap| cdt.num_vertices() >= cap) {
                        break 'fill_loop;
                    }
                    if (fill.owner)([x, y]) {
                        let near_boundary = seg_bvh.any_within([x, y], 0.4 * h);
                        if !near_boundary && !octave_grid.near_any([x, y], 0.6 * h, h) {
                            let pn = nrm([x, y]);
                            let _ = cdt.insert(Point2::new(pn[0], pn[1]));
                            octave_grid.insert([x, y], h);
                        }
                    }
                    x += h;
                }
                y += dy;
                row += 1;
            }
        }
    }
    // Protect slanted/polygonal boundary chains from convex-hull micro-sliver cascades in Ruppert refinement:
    // on a subdivided slanted straight edge, IEEE-754 rounding (~0.5 ULP) places some interior vertices
    // slightly inward from neighboring chords, leaving unconstrained convex-hull edges bridging those ~1e-16
    // exterior pockets (`keep_constraint_edges` does not lock convex-hull edges). Locking flat exterior
    // hull bridges (`area2 < 1e-6 * longest2` outside all domains) prevents sub-nanometre sliver cascades.
    for _hull_pass in 0..4 {
        let mut hull_locks = Vec::new();
        for e in cdt.undirected_edges() {
            if !e.is_part_of_convex_hull() || e.is_constraint_edge() {
                continue;
            }
            let [va, vb] = e.vertices();
            let de = e.as_directed();
            let adj_face = de.face().as_inner().or_else(|| de.rev().face().as_inner());
            let Some(f) = adj_face else { continue };
            let [fa, fb, fc] = f.vertices();
            let (pa, pb, pc) = (fa.position(), fb.position(), fc.position());
            let area2 = ((pb.x - pa.x) * (pc.y - pa.y) - (pc.x - pa.x) * (pb.y - pa.y)).abs();
            let l2 = [
                (pa.x - pb.x).powi(2) + (pa.y - pb.y).powi(2),
                (pb.x - pc.x).powi(2) + (pb.y - pc.y).powi(2),
                (pc.x - pa.x).powi(2) + (pc.y - pa.y).powi(2),
            ];
            let longest2 = l2[0].max(l2[1]).max(l2[2]);
            if area2 < 1e-8 * longest2 {
                hull_locks.push((va.fix(), vb.fix()));
            }
        }
        if hull_locks.is_empty() {
            break;
        }
        for (a, b) in hull_locks {
            if cdt.can_add_constraint(a, b) {
                cdt.add_constraint(a, b);
            }
        }
    }
    let n_init = cdt.num_vertices();
    let max_add = match mp.max_steiner_multiplier {
        Some(mult) => n_init.saturating_mul(mult),
        None => default_steiner_budget(n_init, triangulated_area(&cdt), h_global / scale),
    };
    let max_add = match mp.max_cells {
        Some(mc) => max_add.min(mc),
        None => max_add,
    };
    let make_ref_params = |angle_deg: f64, budget: usize| {
        RefinementParameters::<f64>::new()
            // no exclude_outer_faces: it decides inside/outside by constraint parity, which nested or
            // overlapping shapes break; unwanted cells are dropped by the shape test below instead
            .keep_constraint_edges()
            .with_angle_limit(AngleLimit::from_deg(angle_deg.clamp(0.0, 33.0)))
            .with_max_allowed_area(0.5 * (h_global / scale) * (h_global / scale))
            .with_min_required_area(1e-14)
            .with_max_additional_vertices(budget)
    };
    let mut ref_res = cdt.refine(make_ref_params(mp.min_angle_deg, max_add));

    // FR-28: Cross-terminal bridging triangle audit & deterministic edge splitting + localized quality fallback
    let mut bridging_splits_total = 0usize;
    let audit_and_split_bridging = |cdt: &mut ConstrainedDelaunayTriangulation<Point2<f64>>,
                                    dielectric_domains: &HashSet<i32>|
     -> usize {
        if chain_owner.is_empty() || dielectric_domains.is_empty() {
            return 0;
        }
        let owner_tol = (1e-6 * scale).max(1e-12);
        let mut total_inserted = 0usize;
        let mut cand_idxs: Vec<usize> = Vec::new();
        for _pass in 0..3 {
            let nv = cdt.num_vertices();
            let mut on_constraint = vec![false; nv];
            for e in cdt.undirected_edges() {
                if e.is_constraint_edge() {
                    let [va, vb] = e.vertices();
                    on_constraint[va.fix().index()] = true;
                    on_constraint[vb.fix().index()] = true;
                }
            }
            let mut v_owners: Vec<Vec<u32>> = vec![Vec::new(); nv];
            for vi in 0..nv {
                if !on_constraint[vi] {
                    continue;
                }
                let vp = cdt
                    .vertex(spade::handles::FixedVertexHandle::from_index(vi))
                    .position();
                let p_phys = den([vp.x, vp.y]);
                seg_bvh.candidates_within(p_phys, owner_tol, &mut cand_idxs);
                for &si in &cand_idxs {
                    let s = &seg_bvh.segs[si];
                    if s.owner > 0
                        && dist_point_segment(p_phys, s.a, s.b) <= owner_tol
                        && !v_owners[vi].contains(&s.owner)
                    {
                        v_owners[vi].push(s.owner);
                    }
                }
            }
            let owners_disjoint = |a: &[u32], b: &[u32]| -> bool {
                !a.is_empty() && !b.is_empty() && a.iter().all(|oa| !b.contains(oa))
            };
            let mut bridging_edges: Vec<(u64, usize, usize, [f64; 2], f64)> = Vec::new();
            let mut seen_edges: HashSet<(usize, usize)> = HashSet::new();
            for f in cdt.inner_faces() {
                let [va, vb, vc] = f.vertices();
                let (pa, pb, pc) = (va.position(), vb.position(), vc.position());
                let cen = den([(pa.x + pb.x + pc.x) / 3.0, (pa.y + pb.y + pc.y) / 3.0]);
                if !domain_at(cen).is_some_and(|dom| dielectric_domains.contains(&dom)) {
                    continue;
                }
                // Audit every unconstrained edge of a dielectric gap triangle that directly connects
                // two distinct non-outer sheet terminals across the gap (prevents both 0-interior-vertex
                // bridging triangles AND direct terminal-to-terminal diagonal edges across narrow gaps).
                for de in f.adjacent_edges() {
                    if de.is_constraint_edge() {
                        continue;
                    }
                    let u = de.from().fix().index();
                    let v = de.to().fix().index();
                    if !owners_disjoint(&v_owners[u], &v_owners[v]) {
                        continue;
                    }
                    let (lo_v, hi_v) = (u.min(v), u.max(v));
                    if !seen_edges.insert((lo_v, hi_v)) {
                        continue;
                    }
                    let pu = den([de.from().position().x, de.from().position().y]);
                    let pv = den([de.to().position().x, de.to().position().y]);
                    let len = (pv[0] - pu[0]).hypot(pv[1] - pu[1]);
                    let mid = [0.5 * (pu[0] + pv[0]), 0.5 * (pu[1] + pv[1])];
                    bridging_edges.push((len.to_bits(), lo_v, hi_v, mid, len));
                }
            }
            if bridging_edges.is_empty() {
                break;
            }
            bridging_edges.sort_by(|a, b| b.0.cmp(&a.0).then(a.1.cmp(&b.1)).then(a.2.cmp(&b.2)));
            let mut inserted_this_pass = 0usize;
            for &(_, _, _, mid, len) in &bridging_edges {
                if domain_at(mid).is_some() && !seg_bvh.any_within(mid, 0.12 * len) {
                    let pn = nrm(mid);
                    if cdt.insert(Point2::new(pn[0], pn[1])).is_ok() {
                        inserted_this_pass += 1;
                        total_inserted += 1;
                    }
                }
            }
            if inserted_this_pass == 0 {
                break;
            }
        }
        total_inserted
    };

    if let Some(ex) = extras {
        bridging_splits_total += audit_and_split_bridging(&mut cdt, ex.dielectric_domains);
    }

    let allow_quality_fallback = if mp.max_steiner_multiplier.is_some() {
        bridging_splits_total > 0 && !mp.strict_mesh
    } else {
        bridging_splits_total > 0
            || (!ref_res.refinement_complete
                && extras.is_some_and(|ex| !ex.chain_owner.is_empty())
                && !mp.strict_mesh)
    };
    if allow_quality_fallback {
        let used_add = cdt.num_vertices().saturating_sub(n_init);
        let fallback_budget = match mp.max_cells {
            Some(mc) => {
                let rem = mc.saturating_sub(used_add);
                if bridging_splits_total > 0 {
                    rem.max(bridging_splits_total.saturating_mul(2).min(mc / 4 + 256))
                } else {
                    rem
                }
            }
            None => {
                if mp.max_steiner_multiplier.is_some() {
                    max_add
                        .saturating_sub(used_add)
                        .max(bridging_splits_total.saturating_mul(2))
                } else {
                    (max_add / 2).max(2048)
                }
            }
        };
        if fallback_budget > 0 {
            let mut angles: Vec<f64> = Vec::new();
            if bridging_splits_total > 0 && ref_res.refinement_complete {
                angles.push(mp.min_angle_deg);
            }
            for &deg in &[20.0_f64, 15.0_f64] {
                if (deg < mp.min_angle_deg - 1e-6 || !ref_res.refinement_complete)
                    && !angles.iter().any(|&a| (a - deg).abs() < 1e-6)
                {
                    angles.push(deg);
                }
            }
            for deg in angles {
                let before = cdt.num_vertices();
                let res_fb = cdt.refine(make_ref_params(deg, fallback_budget));
                if res_fb.refinement_complete {
                    ref_res.refinement_complete = true;
                    break;
                }
                if cdt.num_vertices() == before {
                    continue;
                }
            }
        }
        if let Some(ex) = extras {
            bridging_splits_total += audit_and_split_bridging(&mut cdt, ex.dielectric_domains);
        }
    }
    let added_vertices = cdt.num_vertices().saturating_sub(n_init);
    if bridging_splits_total > 0 {
        crate::progress::note(format!(
            "2D cross-terminal bridging guard split {bridging_splits_total} bridging edge(s)"
        ));
    }

    // G7-2: Deterministically mirror any Ruppert-split vertices along 2D periodic constraint edges
    // onto their paired periodic edge in a convergence loop before extracting the 2D mesh.
    if !mp.periodic_edges.is_empty() {
        let mut active_parts: HashSet<usize> = HashSet::new();
        for pe in &mp.periodic_edges {
            active_parts.insert(pe.src_part);
            active_parts.insert(pe.dst_part);
        }
        let part_tol_phys = (1e-6 * scale).max(1e-15 * scale);
        let pair_tol_nrm = 1e-8_f64;
        let pair_tol_nrm2 = pair_tol_nrm * pair_tol_nrm;
        let seg_tol_nrm = 1e-6_f64;
        let mut cand_segs: Vec<usize> = Vec::new();
        for _mirror_pass in 0..16 {
            let nv = cdt.num_vertices();
            let mut on_constraint = vec![false; nv];
            for e in cdt.undirected_edges() {
                if e.is_constraint_edge() {
                    let [va, vb] = e.vertices();
                    on_constraint[va.fix().index()] = true;
                    on_constraint[vb.fix().index()] = true;
                }
            }
            let mut pts_by_part: HashMap<usize, Vec<[f64; 2]>> = HashMap::new();
            for (vi, &is_c) in on_constraint.iter().enumerate() {
                if !is_c {
                    continue;
                }
                let vp = cdt
                    .vertex(spade::handles::FixedVertexHandle::from_index(vi))
                    .position();
                let pn = [vp.x, vp.y];
                let p_phys = den(pn);
                seg_bvh.candidates_within(p_phys, part_tol_phys, &mut cand_segs);
                for &si in &cand_segs {
                    let s = &seg_bvh.segs[si];
                    if active_parts.contains(&s.part)
                        && dist_point_segment(p_phys, s.a, s.b) <= part_tol_phys
                    {
                        let list = pts_by_part.entry(s.part).or_default();
                        if !list.iter().any(|q| {
                            (q[0] - pn[0]).powi(2) + (q[1] - pn[1]).powi(2) <= pair_tol_nrm2
                        }) {
                            list.push(pn);
                        }
                    }
                }
            }
            let mut missing: Vec<(usize, [f64; 2])> = Vec::new();
            for pe in &mp.periodic_edges {
                let shift_nrm = [pe.shift[0] / scale, pe.shift[1] / scale];
                if let Some(src_pts) = pts_by_part.get(&pe.src_part) {
                    let dst_pts = pts_by_part.get(&pe.dst_part);
                    for &ps in src_pts {
                        let want = [ps[0] + shift_nrm[0], ps[1] + shift_nrm[1]];
                        let exists = dst_pts.is_some_and(|dp| {
                            dp.iter().any(|q| {
                                (q[0] - want[0]).powi(2) + (q[1] - want[1]).powi(2) <= pair_tol_nrm2
                            })
                        });
                        if !exists {
                            let want_phys = den(want);
                            seg_bvh.candidates_within(want_phys, part_tol_phys, &mut cand_segs);
                            if cand_segs.iter().any(|&si| {
                                let s = &seg_bvh.segs[si];
                                s.part == pe.dst_part
                                    && dist_point_segment(want_phys, s.a, s.b) <= part_tol_phys
                            }) {
                                missing.push((pe.dst_part, want));
                            }
                        }
                    }
                }
                if let Some(dst_pts) = pts_by_part.get(&pe.dst_part) {
                    let src_pts = pts_by_part.get(&pe.src_part);
                    for &pd in dst_pts {
                        let want = [pd[0] - shift_nrm[0], pd[1] - shift_nrm[1]];
                        let exists = src_pts.is_some_and(|sp| {
                            sp.iter().any(|q| {
                                (q[0] - want[0]).powi(2) + (q[1] - want[1]).powi(2) <= pair_tol_nrm2
                            })
                        });
                        if !exists {
                            let want_phys = den(want);
                            seg_bvh.candidates_within(want_phys, part_tol_phys, &mut cand_segs);
                            if cand_segs.iter().any(|&si| {
                                let s = &seg_bvh.segs[si];
                                s.part == pe.src_part
                                    && dist_point_segment(want_phys, s.a, s.b) <= part_tol_phys
                            }) {
                                missing.push((pe.src_part, want));
                            }
                        }
                    }
                }
            }
            if missing.is_empty() {
                break;
            }
            missing.sort_by(|a, b| {
                a.1[0]
                    .total_cmp(&b.1[0])
                    .then_with(|| a.1[1].total_cmp(&b.1[1]))
                    .then_with(|| a.0.cmp(&b.0))
            });
            let mut deduped: Vec<[f64; 2]> = Vec::with_capacity(missing.len());
            for &(_, p) in &missing {
                if !deduped
                    .iter()
                    .any(|q| (q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) <= pair_tol_nrm2)
                {
                    deduped.push(p);
                }
            }
            let mut any_inserted = false;
            for want in deduped {
                // Locate the constraint edge containing `want` (if any) and split it cleanly so
                // sub-ULP rounding offsets never trap a micro-sliver alongside an unsplit constraint.
                let mut host_edge = None;
                let mut best_d = seg_tol_nrm;
                for e in cdt.undirected_edges() {
                    if !e.is_constraint_edge() {
                        continue;
                    }
                    let [va, vb] = e.vertices();
                    let (pa, pb) = (va.position(), vb.position());
                    let (a, b) = ([pa.x, pa.y], [pb.x, pb.y]);
                    let da = (want[0] - a[0]).powi(2) + (want[1] - a[1]).powi(2);
                    let db = (want[0] - b[0]).powi(2) + (want[1] - b[1]).powi(2);
                    if da <= pair_tol_nrm2 || db <= pair_tol_nrm2 {
                        host_edge = None;
                        best_d = -1.0;
                        break;
                    }
                    let d = dist_point_segment(want, a, b);
                    if d < best_d {
                        best_d = d;
                        host_edge = Some((e.fix(), va.fix(), vb.fix()));
                    }
                }
                if best_d < 0.0 {
                    continue;
                }
                if let Some((eh, va, vb)) = host_edge {
                    cdt.remove_constraint_edge(eh);
                    if let Ok(vn) = cdt.insert(Point2::new(want[0], want[1])) {
                        if vn != va {
                            cdt.add_constraint_and_split(va, vn, |p| p);
                        }
                        if vn != vb {
                            cdt.add_constraint_and_split(vn, vb, |p| p);
                        }
                        any_inserted = true;
                    } else {
                        cdt.add_constraint_and_split(va, vb, |p| p);
                    }
                } else if cdt.insert(Point2::new(want[0], want[1])).is_ok() {
                    any_inserted = true;
                }
            }
            if !any_inserted {
                break;
            }
        }
    }

    // cells: faces whose centroid is inside some shape (the last containing shape wins)
    let nvert = cdt.num_vertices();
    let weld_tol = 1e-9_f64;
    let weld_tol2 = weld_tol * weld_tol;
    let vpos: Vec<[f64; 2]> = (0..nvert)
        .map(|i| {
            let p = cdt
                .vertex(spade::handles::FixedVertexHandle::from_index(i))
                .position();
            [p.x, p.y]
        })
        .collect();
    let mut order: Vec<usize> = (0..nvert).collect();
    order.sort_by(|&a, &b| vpos[a][0].total_cmp(&vpos[b][0]).then_with(|| a.cmp(&b)));
    let mut canon: Vec<usize> = (0..nvert).collect();
    let find_root = |canon: &mut [usize], mut x: usize| -> usize {
        let mut r = x;
        while canon[r] != r {
            r = canon[r];
        }
        while canon[x] != r {
            let next = canon[x];
            canon[x] = r;
            x = next;
        }
        r
    };
    for ii in 0..nvert {
        let i = order[ii];
        let mut jj = ii;
        while jj > 0 {
            jj -= 1;
            let j = order[jj];
            let dx = vpos[i][0] - vpos[j][0];
            if dx > weld_tol {
                break;
            }
            let dy = vpos[i][1] - vpos[j][1];
            if dx * dx + dy * dy <= weld_tol2 {
                let ri = find_root(&mut canon, i);
                let rj = find_root(&mut canon, j);
                if ri != rj {
                    let (lo, hi) = (ri.min(rj), ri.max(rj));
                    canon[hi] = lo;
                }
            }
        }
    }
    for i in 0..nvert {
        let r = find_root(&mut canon, i);
        canon[i] = r;
    }

    let mut cells: Vec<u32> = vec![];
    let mut cell_labels: Vec<i32> = vec![];
    let mut caps: Vec<(u32, u32, u32)> = vec![];
    // BFS from exterior convex-hull edges crossing only non-constraint edges so exterior triangles
    // outside a curved chord (`[v_arc0, v_arc1, v_ext]` whose centroid falls inside the
    // analytical curve) are never misclassified as interior domain cells (`AX-MECH-1`).
    let mut exterior_face: HashSet<usize> = HashSet::new();
    {
        let mut queue = VecDeque::new();
        for e in cdt.undirected_edges() {
            if !e.is_part_of_convex_hull() || e.is_constraint_edge() {
                continue;
            }
            let de = e.as_directed();
            if let Some(f) = de.face().as_inner().or_else(|| de.rev().face().as_inner()) {
                if exterior_face.insert(f.fix().index()) {
                    queue.push_back(f);
                }
            }
        }
        while let Some(f) = queue.pop_front() {
            for de in f.adjacent_edges() {
                if de.is_constraint_edge() {
                    continue;
                }
                if let Some(nf) = de.rev().face().as_inner() {
                    if exterior_face.insert(nf.fix().index()) {
                        queue.push_back(nf);
                    }
                }
            }
        }
    }
    let max_fi = cdt
        .inner_faces()
        .map(|f| f.fix().index())
        .max()
        .unwrap_or(0);
    let mut face_verts: Vec<Option<[usize; 3]>> = vec![None; max_fi + 1];
    let mut face_area2 = vec![0.0_f64; max_fi + 1];
    let mut face_dom: Vec<Option<i32>> = vec![None; max_fi + 1];
    let mut face_touches_con = vec![false; max_fi + 1];
    let mut face_adj_uncon: Vec<Vec<usize>> = vec![Vec::new(); max_fi + 1];

    let mut kept_without_outer_guard = 0usize;
    let mut skipped_exterior = 0usize;
    for f in cdt.inner_faces() {
        let fi = f.fix().index();
        let [a, b, c] = f.vertices();
        let (ia, ib, ic) = (
            canon[a.fix().index()],
            canon[b.fix().index()],
            canon[c.fix().index()],
        );
        if ia == ib || ib == ic || ia == ic {
            continue;
        }
        let pos = [vpos[ia], vpos[ib], vpos[ic]];
        // a face whose vertices are collinear to rounding is not a cell: Ruppert refinement can split a
        // boundary edge at a point a rounding error off the line, leaving such a sliver outside the shapes
        let area2 = ((pos[1][0] - pos[0][0]) * (pos[2][1] - pos[0][1])
            - (pos[2][0] - pos[0][0]) * (pos[1][1] - pos[0][1]))
            .abs();
        let l2 = [
            (pos[0][0] - pos[1][0]).powi(2) + (pos[0][1] - pos[1][1]).powi(2),
            (pos[1][0] - pos[2][0]).powi(2) + (pos[1][1] - pos[2][1]).powi(2),
            (pos[2][0] - pos[0][0]).powi(2) + (pos[2][1] - pos[0][1]).powi(2),
        ];
        let longest2 = l2[0].max(l2[1]).max(l2[2]);
        if area2 < 1e-8 * longest2 {
            let verts = [ia as u32, ib as u32, ic as u32];
            let k = if l2[0] >= l2[1] && l2[0] >= l2[2] {
                0
            } else if l2[1] >= l2[2] {
                1
            } else {
                2
            };
            caps.push((verts[k], verts[(k + 1) % 3], verts[(k + 2) % 3]));
            continue;
        }
        let cen = den([
            (pos[0][0] + pos[1][0] + pos[2][0]) / 3.0,
            (pos[0][1] + pos[1][1] + pos[2][1]) / 3.0,
        ]);
        let dom = domain_at(cen);
        if dom.is_some() {
            kept_without_outer_guard += 1;
            if exterior_face.contains(&fi) {
                skipped_exterior += 1;
                continue;
            }
        } else if exterior_face.contains(&fi) {
            continue;
        }
        face_verts[fi] = Some([ia, ib, ic]);
        face_area2[fi] = area2;
        face_dom[fi] = dom;
        for de in f.adjacent_edges() {
            if de.is_constraint_edge() {
                face_touches_con[fi] = true;
            } else if let Some(nf) = de.rev().face().as_inner() {
                let nfi = nf.fix().index();
                if nfi <= max_fi && !exterior_face.contains(&nfi) {
                    face_adj_uncon[fi].push(nfi);
                }
            }
        }
    }

    // Harmonize curved-chord boundary slivers whose centroids drifted across an analytical
    // boundary curve while still sitting inside a constraint-bounded connected CDT component (`FR-B-2`).
    let mut visited_comp = vec![false; max_fi + 1];
    for start in 0..=max_fi {
        if visited_comp[start] || face_verts[start].is_none() {
            continue;
        }
        let mut comp = vec![start];
        visited_comp[start] = true;
        let mut head = 0;
        while head < comp.len() {
            let u = comp[head];
            head += 1;
            for &v in &face_adj_uncon[u] {
                if !visited_comp[v] && face_verts[v].is_some() {
                    visited_comp[v] = true;
                    comp.push(v);
                }
            }
        }
        if comp.len() >= 2 {
            let mut votes: Vec<(Option<i32>, f64)> = Vec::new();
            let mut total_a2 = 0.0_f64;
            for &fi in &comp {
                let a = face_area2[fi];
                total_a2 += a;
                let d = face_dom[fi];
                if let Some(entry) = votes.iter_mut().find(|(k, _)| *k == d) {
                    entry.1 += a;
                } else {
                    votes.push((d, a));
                }
            }
            if votes.len() > 1 && total_a2 > 0.0 {
                votes.sort_by(|a, b| b.1.total_cmp(&a.1));
                let (maj_dom, maj_area) = votes[0];
                if maj_area >= 0.90 * total_a2 {
                    for &fi in &comp {
                        if face_dom[fi] != maj_dom && face_touches_con[fi] {
                            face_dom[fi] = maj_dom;
                        }
                    }
                }
            }
        }
    }

    for fi in 0..=max_fi {
        if let (Some([ia, ib, ic]), Some(domain)) = (face_verts[fi], face_dom[fi]) {
            cells.extend_from_slice(&[ia as u32, ib as u32, ic as u32]);
            cell_labels.push(domain);
        }
    }
    if cells.is_empty()
        && kept_without_outer_guard > 0
        && skipped_exterior == kept_without_outer_guard
    {
        // Fallback only for open-chain synthetic unit tests without a closed outer constraint loop.
        for f in cdt.inner_faces() {
            let [a, b, c] = f.vertices();
            let (ia, ib, ic) = (
                canon[a.fix().index()],
                canon[b.fix().index()],
                canon[c.fix().index()],
            );
            if ia == ib || ib == ic || ia == ic {
                continue;
            }
            let pos = [vpos[ia], vpos[ib], vpos[ic]];
            let area2 = ((pos[1][0] - pos[0][0]) * (pos[2][1] - pos[0][1])
                - (pos[2][0] - pos[0][0]) * (pos[1][1] - pos[0][1]))
                .abs();
            let l2 = [
                (pos[0][0] - pos[1][0]).powi(2) + (pos[0][1] - pos[1][1]).powi(2),
                (pos[1][0] - pos[2][0]).powi(2) + (pos[1][1] - pos[2][1]).powi(2),
                (pos[2][0] - pos[0][0]).powi(2) + (pos[2][1] - pos[0][1]).powi(2),
            ];
            let longest2 = l2[0].max(l2[1]).max(l2[2]);
            if area2 < 1e-8 * longest2 {
                continue;
            }
            let cen = den([
                (pos[0][0] + pos[1][0] + pos[2][0]) / 3.0,
                (pos[0][1] + pos[1][1] + pos[2][1]) / 3.0,
            ]);
            if let Some(domain) = domain_at(cen) {
                cells.extend_from_slice(&[ia as u32, ib as u32, ic as u32]);
                cell_labels.push(domain);
            }
        }
    }
    let mut healed_caps = 0usize;
    let mut dropped_slivers = 0usize;
    if !caps.is_empty() {
        let mut cap_healed = vec![false; caps.len()];
        // An interior collinear cap `(u, v, m)` (stopped by `min_required_area`) leaves `(u, m)`, `(m, v)` and `(u, v)`
        // mismatched across `u-v`; split the single kept triangle across `(u, v)` at `m` so no interior crack remains.
        for _pass in 0..2 {
            // Maps undirected edge `(lo, hi)` -> `(incident_count, cell_idx)` for O(1) boundary-cell lookup.
            let mut e_info: HashMap<(u32, u32), (u32, usize)> = HashMap::with_capacity(cells.len());
            for (ci, t) in cells.chunks(3).enumerate() {
                for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    let entry = e_info.entry((a.min(b), a.max(b))).or_insert((0, ci));
                    entry.0 += 1;
                    entry.1 = ci;
                }
            }
            let mut any = false;
            let cap_seg_tol = (1e-6 * scale).max(1e-12);
            let mut cap_cands = Vec::new();
            let on_seg_bvh = |p0: [f64; 2], p1: [f64; 2], cands: &mut Vec<usize>| -> bool {
                let mid = [0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])];
                seg_bvh.candidates_within(mid, cap_seg_tol, cands);
                cands.iter().any(|&si| {
                    let s = &seg_bvh.segs[si];
                    dist_point_segment(mid, s.a, s.b) <= cap_seg_tol
                })
            };
            for (ci_cap, &(u, v, m)) in caps.iter().enumerate() {
                if cap_healed[ci_cap] {
                    continue;
                }
                let e_uv = (u.min(v), u.max(v));
                let e_um = (u.min(m), u.max(m));
                let e_mv = (m.min(v), m.max(v));
                if let Some(&(1, ci)) = e_info.get(&e_uv) {
                    let interior_slit = e_info.get(&e_um).map(|&(cnt, _)| cnt) == Some(1)
                        && e_info.get(&e_mv).map(|&(cnt, _)| cnt) == Some(1);
                    let outer_slit = !interior_slit
                        && !e_info.contains_key(&e_um)
                        && !e_info.contains_key(&e_mv)
                        && {
                            let (pu, pv, pm) = (
                                den(vpos[u as usize]),
                                den(vpos[v as usize]),
                                den(vpos[m as usize]),
                            );
                            let (dx, dy) = (pv[0] - pu[0], pv[1] - pu[1]);
                            let t_num = (pm[0] - pu[0]) * dx + (pm[1] - pu[1]) * dy;
                            let len2 = dx * dx + dy * dy;
                            len2 > 0.0
                                && t_num > 0.0
                                && t_num < len2
                                && on_seg_bvh(pu, pm, &mut cap_cands)
                                && on_seg_bvh(pm, pv, &mut cap_cands)
                        };
                    if interior_slit || outer_slit {
                        let t = [cells[3 * ci], cells[3 * ci + 1], cells[3 * ci + 2]];
                        if t.contains(&m) {
                            continue;
                        }
                        let (d, p, q) = if (t[0].min(t[1]), t[0].max(t[1])) == e_uv {
                            (t[2], t[0], t[1])
                        } else if (t[1].min(t[2]), t[1].max(t[2])) == e_uv {
                            (t[0], t[1], t[2])
                        } else {
                            (t[1], t[2], t[0])
                        };
                        let (pd, pp, pq, pm_n) = (
                            vpos[d as usize],
                            vpos[p as usize],
                            vpos[q as usize],
                            vpos[m as usize],
                        );
                        let c_orig =
                            (pp[0] - pd[0]) * (pq[1] - pd[1]) - (pp[1] - pd[1]) * (pq[0] - pd[0]);
                        let c_left = (pp[0] - pd[0]) * (pm_n[1] - pd[1])
                            - (pp[1] - pd[1]) * (pm_n[0] - pd[0]);
                        let c_right = (pm_n[0] - pd[0]) * (pq[1] - pd[1])
                            - (pm_n[1] - pd[1]) * (pq[0] - pd[0]);
                        if c_orig == 0.0
                            || c_left * c_orig <= 1e-12 * c_orig * c_orig
                            || c_right * c_orig <= 1e-12 * c_orig * c_orig
                        {
                            continue;
                        }
                        let dom = cell_labels[ci];
                        let new_ci = cells.len() / 3;
                        cells[3 * ci..3 * ci + 3].copy_from_slice(&[d, p, m]);
                        cells.extend_from_slice(&[d, m, q]);
                        cell_labels.push(dom);
                        e_info.entry(e_uv).and_modify(|e| e.0 = 0);
                        let e_dq = (d.min(q), d.max(q));
                        if let Some(entry) = e_info.get_mut(&e_dq) {
                            if entry.1 == ci {
                                entry.1 = new_ci;
                            }
                        }
                        let e_pm = (p.min(m), p.max(m));
                        e_info
                            .entry(e_pm)
                            .and_modify(|e| e.0 += 1)
                            .or_insert((1, ci));
                        let e_mq = (m.min(q), m.max(q));
                        e_info
                            .entry(e_mq)
                            .and_modify(|e| e.0 += 1)
                            .or_insert((1, new_ci));
                        let e_dm = (d.min(m), d.max(m));
                        e_info
                            .entry(e_dm)
                            .and_modify(|e| e.0 += 2)
                            .or_insert((2, new_ci));
                        cap_healed[ci_cap] = true;
                        healed_caps += 1;
                        any = true;
                    }
                }
            }
            if !any {
                break;
            }
        }
        if cap_healed.iter().any(|&h| !h) {
            let mut post_e_cnt: HashMap<(u32, u32), u32> = HashMap::new();
            for t in cells.chunks(3) {
                for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    *post_e_cnt.entry((a.min(b), a.max(b))).or_insert(0) += 1;
                }
            }
            for (ci_cap, &(u, v, m)) in caps.iter().enumerate() {
                if cap_healed[ci_cap] {
                    continue;
                }
                let e_uv = (u.min(v), u.max(v));
                let e_um = (u.min(m), u.max(m));
                let e_mv = (m.min(v), m.max(v));
                let c_uv = post_e_cnt.get(&e_uv).copied().unwrap_or(0);
                let c_um = post_e_cnt.get(&e_um).copied().unwrap_or(0);
                let c_mv = post_e_cnt.get(&e_mv).copied().unwrap_or(0);
                if c_uv > 0 {
                    dropped_slivers += 1;
                } else if (c_um > 0 || c_mv > 0) && (c_um < 2 || c_mv < 2) {
                    let (pu, pv) = (den(vpos[u as usize]), den(vpos[v as usize]));
                    let (dx, dy) = (pv[0] - pu[0], pv[1] - pu[1]);
                    let len = dx.hypot(dy);
                    if len > 0.0 {
                        let (nx, ny) = (-dy / len, dx / len);
                        let eps = 1e-5 * len;
                        let (mx, my) = (0.5 * (pu[0] + pv[0]), 0.5 * (pu[1] + pv[1]));
                        if domain_at([mx + eps * nx, my + eps * ny]).is_some()
                            && domain_at([mx - eps * nx, my - eps * ny]).is_some()
                        {
                            dropped_slivers += 1;
                        }
                    }
                }
            }
        }
    }
    crate::progress::note(format!(
        "2D Ruppert refinement: n_init={n_init}, added_vertices={added_vertices}, complete={}, healed_caps={healed_caps}, dropped_slivers={dropped_slivers}",
        ref_res.refinement_complete
    ));
    let mut warnings = Vec::new();
    if !ref_res.refinement_complete {
        warnings.push(format!(
            "2D Ruppert refinement stopped before completion after adding {added_vertices} Steiner vertices (n_init={n_init}, max_additional_vertices={max_add}); increase max_steiner_multiplier, lower min_angle_deg, or increase h"
        ));
    }
    if dropped_slivers > 0 {
        warnings.push(format!(
            "2D triangulation dropped {dropped_slivers} unhealed collinear sliver triangle(s) (healed_caps={healed_caps})"
        ));
    }
    if mp.strict_mesh && (!ref_res.refinement_complete || dropped_slivers > 0) {
        let mut msg = format!(
            "strict_mesh check failed: refinement_complete={}, dropped_slivers={dropped_slivers} (n_init={n_init}, added_vertices={added_vertices}, max_additional_vertices={max_add})",
            ref_res.refinement_complete
        );
        if !ref_res.refinement_complete {
            let cap = match (mp.max_steiner_multiplier, mp.max_cells) {
                (Some(m), _) => format!("max_steiner_multiplier={m}"),
                (None, Some(mc)) if max_add >= mc => format!("max_cells={mc}"),
                (None, _) => "the default area-scaled budget".to_string(),
            };
            if added_vertices >= max_add {
                msg.push_str(&format!(
                    "; 2D Ruppert refinement used its whole Steiner vertex budget (added_vertices == max_additional_vertices = {max_add}, set by {cap})"
                ));
            } else {
                msg.push_str(
                    "; 2D Ruppert refinement stopped before reaching the angle/size bounds",
                );
            }
            msg.push_str(": increase max_steiner_multiplier, lower min_angle_deg, or increase h");
        }
        if dropped_slivers > 0 {
            msg.push_str(&format!(
                "; {dropped_slivers} collinear sliver triangle(s) could not be healed (healed_caps={healed_caps}): adjust h or move nearly-collinear points apart"
            ));
        }
        return Err(msg);
    }
    if cells.is_empty() {
        return Err("the geometry encloses no area".into());
    }
    // compact vertex numbering
    let mut used = vec![u32::MAX; nvert];
    let mut points: Vec<f64> = vec![];
    for v in cells.iter_mut() {
        if used[*v as usize] == u32::MAX {
            let p = cdt
                .vertex(spade::handles::FixedVertexHandle::from_index(*v as usize))
                .position();
            used[*v as usize] = (points.len() / 2) as u32;
            let pd = den([p.x, p.y]);
            points.extend_from_slice(&pd);
        }
        *v = used[*v as usize];
    }
    // boundary facets (edges used by 1 kept cell), interior material-interface facets (2 cells with
    // distinct domain labels, ADR 40), and explicit same-domain interior sheet facets.
    type EdgeOwners = HashMap<(u32, u32), Vec<(i32, u32, u32)>>;
    let mut edge_owners: EdgeOwners = HashMap::new();
    for (ci, t) in cells.chunks(3).enumerate() {
        let dom = cell_labels[ci];
        for (a, b) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
            let k = (a.min(b), a.max(b));
            edge_owners.entry(k).or_default().push((dom, a, b));
        }
    }
    let mut boundary: Vec<(u32, u32)> = edge_owners
        .iter()
        .filter(|(_, owners)| owners.len() == 1)
        .map(|(e, _)| *e)
        .collect();
    boundary.sort_unstable();
    let (mut facets, mut facet_labels) = (vec![], vec![]);
    let tol = 1e-6 * scale;
    let search_r = tol * 10.0 + 1e-12;
    let mut cand_idxs: Vec<usize> = Vec::new();
    for (a, b) in boundary {
        let pa = [points[2 * a as usize], points[2 * a as usize + 1]];
        let pb = [points[2 * b as usize], points[2 * b as usize + 1]];
        let mid = [(pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0];
        // the chain segment closest to the midpoint; the last shape wins ties
        seg_bvh.candidates_within(mid, search_r, &mut cand_idxs);
        let mut best: Option<(f64, usize, i32)> = None;
        for &si in &cand_idxs {
            let s = &seg_bvh.segs[si];
            let d = dist_point_segment(mid, s.a, s.b);
            if d < search_r
                && best.is_none_or(|(bd, bp, _)| d < bd - tol || (d <= bd + tol && s.part >= bp))
            {
                best = Some((d, s.part, s.label));
            }
        }
        let lab = best.map(|b| b.2).ok_or_else(|| {
            let dom_str = edge_owners
                .get(&(a.min(b), a.max(b)))
                .and_then(|o| o.first())
                .map_or_else(|| "?".to_string(), |(d, _, _)| d.to_string());
            let mut near: Option<(f64, i32)> = None;
            for s in &seg_bvh.segs {
                let d = dist_point_segment(mid, s.a, s.b);
                if near.is_none_or(|(bd, _)| d < bd) {
                    near = Some((d, s.label));
                }
            }
            let near_str = near.map_or_else(
                || "none".to_string(),
                |(d, l)| format!("label {l} at dist={d:.3e}"),
            );
            format!(
                "a boundary edge near ({:.4e}, {:.4e}) in domain {dom_str} belongs to no shape edge (search_r={search_r:.3e}, nearest {near_str})",
                mid[0], mid[1]
            )
        })?;
        facets.extend_from_slice(&[a, b]);
        facet_labels.push(lab);
    }
    let mut interior_edges: Vec<(u32, u32)> = edge_owners
        .iter()
        .filter(|(_, owners)| {
            owners.len() == 2 && (owners[0].0 != owners[1].0 || !mp.sheet_labels.is_empty())
        })
        .map(|(e, _)| *e)
        .collect();
    interior_edges.sort_unstable();
    for (a, b) in interior_edges {
        let owners = &edge_owners[&(a, b)];
        let is_iface = owners[0].0 != owners[1].0;
        let pa = [points[2 * a as usize], points[2 * a as usize + 1]];
        let pb = [points[2 * b as usize], points[2 * b as usize + 1]];
        let mid = [(pa[0] + pb[0]) / 2.0, (pa[1] + pb[1]) / 2.0];
        seg_bvh.candidates_within(mid, search_r, &mut cand_idxs);
        let mut best: Option<(f64, usize, i32)> = None;
        for &si in &cand_idxs {
            let s = &seg_bvh.segs[si];
            if !is_iface && !mp.sheet_labels.contains(&s.label) {
                continue;
            }
            let d = dist_point_segment(mid, s.a, s.b);
            if d < search_r
                && dist_point_segment(pa, s.a, s.b) < search_r
                && dist_point_segment(pb, s.a, s.b) < search_r
                && best.is_none_or(|(bd, bp, _)| d < bd - tol || (d <= bd + tol && s.part >= bp))
            {
                best = Some((d, s.part, s.label));
            }
        }
        if let Some((_, _, lab)) = best {
            if is_iface {
                // Orient deterministically outward from min(dom0, dom1) toward max(dom0, dom1).
                let (_, oa, ob) = if owners[0].0 <= owners[1].0 {
                    owners[0]
                } else {
                    owners[1]
                };
                facets.extend_from_slice(&[oa, ob]);
            } else {
                facets.extend_from_slice(&[a, b]);
            }
            facet_labels.push(lab);
        }
    }
    let nc = cell_labels.len();
    debug_assert_eq!(nc * 3, cells.len());
    let report = MeshChainsReport {
        n_init,
        added_vertices,
        refinement_complete: ref_res.refinement_complete,
        healed_caps,
        dropped_slivers,
        warnings,
    };
    let mesh = SimplexMesh::new(2, points, cells, cell_labels, facets, facet_labels);
    if mp.strict_mesh || dropped_slivers == 0 {
        mesh.check()?;
    }
    Ok((mesh, report))
}

/// Default cap on extruded tetrahedra before buffer allocation (`60_000_000`),
/// overridable via `NYX_MAX_EXTRUSION_TETS`.
pub const MAX_EXTRUSION_TETS: usize = 60_000_000;

/// Resolves the effective extrusion tetrahedron cap (honoring `NYX_MAX_EXTRUSION_TETS`, defaulting to [`MAX_EXTRUSION_TETS`]).
pub fn effective_max_extrusion_tets() -> usize {
    std::env::var("NYX_MAX_EXTRUSION_TETS")
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|&n| n >= 1)
        .unwrap_or(MAX_EXTRUSION_TETS)
}

/// Validates extrusion tetrahedron and vertex counts using overflow-safe `u128` arithmetic before allocating buffers.
pub fn checked_extrusion_counts(
    n_tris_2d: usize,
    n_pts_2d: usize,
    n_slabs: usize,
    max_tets: usize,
) -> Result<usize, String> {
    if max_tets < 1 {
        return Err("max_extrusion_tets must be at least 1".into());
    }
    let total_tets = (n_tris_2d as u128)
        .checked_mul(n_slabs as u128)
        .and_then(|v| v.checked_mul(3))
        .ok_or_else(|| "extrusion tet count overflows u128".to_string())?;
    if total_tets > max_tets as u128 {
        return Err(format!(
            "extrusion would generate {total_tets} tetrahedra ({n_tris_2d} 2D triangles x {n_slabs} slabs x 3), exceeding MAX_EXTRUSION_TETS={max_tets}"
        ));
    }
    let total_verts = (n_slabs as u128)
        .checked_add(1)
        .and_then(|v| v.checked_mul(n_pts_2d as u128))
        .ok_or_else(|| "extrusion vertex count overflows u128".to_string())?;
    let _ = u32::try_from(total_verts)
        .map_err(|_| "extrusion vertex count exceeds 32-bit index range".to_string())?;
    let _point_f64s = total_verts
        .checked_mul(3)
        .and_then(|v| usize::try_from(v).ok())
        .ok_or_else(|| "extrusion point buffer size overflows usize".to_string())?;
    usize::try_from(total_tets).map_err(|_| "extrusion tet count exceeds usize".to_string())
}

/// A sweep [`Layer`] paired with an optional domain-label remap `(source_domain -> target_domain)` for that layer.
pub type RemappedLayer = (Layer, std::collections::BTreeMap<i32, i32>);

/// Sweeps the x-z cross-section of the wafer frame (a 2D mesh with the columns `(x, z)`) along the propagation axis y through the given
/// layers: a point `(x, z)` becomes `(x, y, z)`. Each prism is split into three tetrahedra consistently with the vertex numbers, so
/// neighbours always match. The side walls keep the 2D boundary numbers, the end at `y0` is `nb + 1` and the far end `nb + 2`, with `nb` the
/// largest 2D boundary number. The domain offsets of the layers are added to the cells' domain numbers.
pub fn extrude_y(m2: &SimplexMesh, layers: &[Layer], y0: f64) -> Result<SimplexMesh, String> {
    let mapped: Vec<RemappedLayer> = layers
        .iter()
        .cloned()
        .map(|l| (l, std::collections::BTreeMap::new()))
        .collect();
    extrude_y_with_remap(m2, &mapped, y0)
}

/// Like [`extrude_y`], with an optional per-layer domain map `(source_domain -> target_domain)` applied when `l.fill` is `None`.
pub fn extrude_y_with_remap(
    m2: &SimplexMesh,
    layers: &[RemappedLayer],
    y0: f64,
) -> Result<SimplexMesh, String> {
    extrude_axis_with_remap(m2, layers, y0, geom::model::Axis::Y)
}

/// Sweeps a 2D cross-section mesh along `axis` through `layers`, starting at `sweep_start`, with an optional per-layer domain map
/// `(source_domain -> target_domain)` applied when `l.fill` is `None`.
///
/// Maps 2D section coordinates `(u, v)` and sweep-axis coordinate `sweep_coord` into 3D via `geom::scene::axis_perm(axis.index())`.
pub fn extrude_axis_with_remap(
    m2: &SimplexMesh,
    layers: &[RemappedLayer],
    sweep_start: f64,
    axis: geom::model::Axis,
) -> Result<SimplexMesh, String> {
    extrude_axis_with_remap_periodic(m2, layers, sweep_start, axis, None)
}

/// Like [`extrude_axis_with_remap`], synchronizing lifted 3D curved edges across periodic twins when
/// 2D `Evaluated` + `LabelMap` are supplied.
pub fn extrude_axis_with_remap_periodic(
    m2: &SimplexMesh,
    layers: &[RemappedLayer],
    sweep_start: f64,
    axis: geom::model::Axis,
    ev_labels: Option<(&geom::eval::Evaluated, &geom::labels::LabelMap)>,
) -> Result<SimplexMesh, String> {
    let perm = geom::scene::axis_perm(axis.index());
    let place = |p: [f64; 2], sweep_coord: f64| {
        let mut q = [0.0; 3];
        q[perm[0]] = p[0];
        q[perm[1]] = p[1];
        q[perm[2]] = sweep_coord;
        q
    };
    let periodic3: Vec<(Vec<i32>, Vec<i32>, [f64; 3])> = match ev_labels {
        Some((ev, labels)) => crate::meshing::curve2::periodic_pairs_from_eval_2d(ev, labels)
            .into_iter()
            .map(|(src, dst, s2)| {
                let mut s3 = [0.0; 3];
                s3[perm[0]] = s2[0];
                s3[perm[1]] = s2[1];
                (src, dst, s3)
            })
            .collect(),
        None => Vec::new(),
    };
    extrude_with(m2, layers, sweep_start, place, &periodic3)
}

fn extrude_with(
    m2: &SimplexMesh,
    layers: &[RemappedLayer],
    z0: f64,
    place: impl Fn([f64; 2], f64) -> [f64; 3],
    periodic3: &[(Vec<i32>, Vec<i32>, [f64; 3])],
) -> Result<SimplexMesh, String> {
    if m2.dim != 2 {
        return Err("only 2D meshes can be extruded".into());
    }
    if layers.is_empty() || layers.iter().any(|(l, _)| l.thickness <= 0.0 || l.n == 0) {
        return Err("every layer needs a positive thickness and at least one element layer".into());
    }
    let n2 = m2.n_points();
    let max_tets = effective_max_extrusion_tets();
    let total_slabs_u128 = layers
        .iter()
        .try_fold(0u128, |acc, (l, _)| acc.checked_add(l.n as u128))
        .ok_or_else(|| "extrusion slab count overflows u128".to_string())?;
    let total_slabs = usize::try_from(total_slabs_u128)
        .map_err(|_| "extrusion slab count exceeds usize".to_string())?;
    let _ = checked_extrusion_counts(m2.n_cells(), n2, total_slabs, max_tets)?;
    let mut z = Vec::with_capacity(total_slabs + 1);
    z.push(z0);
    let mut layer_of_slab = Vec::with_capacity(total_slabs);
    for (li, (l, _)) in layers.iter().enumerate() {
        for _ in 0..l.n {
            z.push(z.last().unwrap() + l.thickness / l.n as f64);
            layer_of_slab.push(li);
        }
    }
    let nslab = z.len() - 1;
    let mut points = Vec::with_capacity((nslab + 1) * n2 * 3);
    for zk in &z {
        for p in m2.points.chunks(2) {
            points.extend_from_slice(&place([p[0], p[1]], *zk));
        }
    }
    let id = |v: u32, k: usize| (k * n2) as u32 + v;
    let pt3 = |v: u32| -> [f64; 3] {
        let i = v as usize * 3;
        [points[i], points[i + 1], points[i + 2]]
    };
    let det3 = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| -> f64 {
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    let sub3 = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] };
    let slab_dom = |c: usize, k: usize| -> i32 {
        let (l, remap) = &layers[layer_of_slab[k]];
        let base = m2.cell_labels[c];
        l.fill
            .or_else(|| remap.get(&base).copied())
            .unwrap_or(base + l.domain_offset)
    };
    let mut edge_cells_2d: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    let (mut cells, mut cell_labels) = (vec![], vec![]);
    for c in 0..m2.n_cells() {
        let raw_v = m2.cell(c);
        for (a, b) in [
            (raw_v[0], raw_v[1]),
            (raw_v[1], raw_v[2]),
            (raw_v[2], raw_v[0]),
        ] {
            edge_cells_2d
                .entry((a.min(b), a.max(b)))
                .or_default()
                .push(c);
        }
        let mut v = raw_v.to_vec();
        v.sort_unstable();
        for k in 0..nslab {
            let (b0, b1, b2) = (id(v[0], k), id(v[1], k), id(v[2], k));
            let (t0, t1, t2) = (id(v[0], k + 1), id(v[1], k + 1), id(v[2], k + 1));
            let dom = slab_dom(c, k);
            for mut tet in [[b0, b1, b2, t2], [b0, b1, t1, t2], [b0, t0, t1, t2]] {
                let (p0, p1, p2, p3) = (pt3(tet[0]), pt3(tet[1]), pt3(tet[2]), pt3(tet[3]));
                if det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)) < 0.0 {
                    tet.swap(1, 2);
                }
                cells.extend_from_slice(&tet);
                cell_labels.push(dom);
            }
        }
    }
    let nb = m2.facet_labels.iter().copied().max().unwrap_or(0);
    let (mut facets, mut facet_labels) = (vec![], vec![]);
    for c in 0..m2.n_cells() {
        let v = m2.cell(c);
        facets.extend_from_slice(&[id(v[0], 0), id(v[1], 0), id(v[2], 0)]);
        facet_labels.push(nb + 1);
        facets.extend_from_slice(&[id(v[0], nslab), id(v[1], nslab), id(v[2], nslab)]);
        facet_labels.push(nb + 2);
    }
    for f in 0..m2.n_facets() {
        let e = m2.facet(f);
        let (a, b) = (e[0].min(e[1]), e[0].max(e[1]));
        let iface_pair = edge_cells_2d.get(&(a, b)).and_then(|owners| {
            (owners.len() == 2 && m2.cell_labels[owners[0]] != m2.cell_labels[owners[1]])
                .then(|| (owners[0], owners[1]))
        });
        for k in 0..nslab {
            if let Some((c0, c1)) = iface_pair {
                if slab_dom(c0, k) == slab_dom(c1, k) {
                    continue;
                }
            }
            facets.extend_from_slice(&[id(a, k), id(b, k), id(b, k + 1)]);
            facets.extend_from_slice(&[id(a, k), id(b, k + 1), id(a, k + 1)]);
            facet_labels.push(m2.facet_labels[f]);
            facet_labels.push(m2.facet_labels[f]);
        }
    }
    let mut mesh = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
    if m2.has_curved() {
        let en2: Vec<([u32; 2], [f64; 2])> = m2
            .edge_node_list()
            .into_iter()
            .map(|(pr, p)| (pr, [p[0], p[1]]))
            .collect();
        let mut cand = crate::meshing::curve2::lift_2d_edge_nodes_to_swept_3d(
            &en2,
            &z,
            &|v2, k| id(v2, k),
            &place,
        );
        if !cand.is_empty() {
            let cells_arr: Vec<[u32; 4]> = mesh.cells.as_chunks::<4>().0.to_vec();
            let cand_keys: Vec<[u32; 2]> = cand.iter().map(|&(e, _)| e).collect();
            let (_, pmap) =
                crate::meshing::curve3::periodic_edge_parent_map(&mesh, &cand_keys, periodic3);
            crate::meshing::curve3::relax_edge_nodes_periodic_with_qp(
                &|v| {
                    let p = mesh.point(v as usize);
                    [p[0], p[1], p[2]]
                },
                &cells_arr,
                &mut cand,
                &pmap,
                &[],
            );
            mesh.set_edge_nodes(&cand);
        }
    }
    mesh.check()?;
    Ok(mesh)
}

/// Sweeps a 3D `geom` model along the propagation axis `y` through `layers`: delegates to [`sweep_model_3d_axis`] with [`geom::model::Axis::Y`].
#[allow(clippy::too_many_arguments)]
pub fn sweep_model_3d(
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    h_global: f64,
    max_dev: Option<f64>,
    min_angle_deg: f64,
    sizes: &crate::meshing::geomdrive3::Sizes3,
    layers: &[RemappedLayer],
) -> Result<SimplexMesh, String> {
    sweep_model_3d_axis(
        ev,
        labels,
        h_global,
        max_dev,
        min_angle_deg,
        sizes,
        layers,
        geom::model::Axis::Y,
    )
}

/// Sweeps a 3D `geom` model along `axis` (`X`, `Y`, or `Z`) through `layers`: extracts the combined 2D cross-section
/// arrangement across all layer midpoints in the `geom::scene::axis_perm` sweep frame, triangulates it with local `Size` rules and
/// `sort_nodes`, extrudes conformal Dompierre prisms from the model's minimum coordinate along `axis`, assigns cell domain labels from
/// `l.fill` / remap / `Evaluated::classify`, and tags outer, cap, and material-interface facets via `GeomDomain3::boundary_label` so all
/// 3D selectors and periodic pairs work directly.
/// Sweeps a 3D `geom` model along `axis` (`X`, `Y`, or `Z`) through `layers`, delegating to
/// [`sweep_model_3d_axis_with_curved`] with `curved = false`.
#[allow(clippy::too_many_arguments)]
pub fn sweep_model_3d_axis(
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    h_global: f64,
    max_dev: Option<f64>,
    min_angle_deg: f64,
    sizes: &crate::meshing::geomdrive3::Sizes3,
    layers: &[RemappedLayer],
    axis: geom::model::Axis,
) -> Result<SimplexMesh, String> {
    sweep_model_3d_axis_with_curved(
        ev,
        labels,
        h_global,
        max_dev,
        min_angle_deg,
        sizes,
        layers,
        axis,
        false,
    )
}

/// Sweeps a 3D `geom` model along `axis` (`X`, `Y`, or `Z`) through `layers`: extracts the combined 2D cross-section
/// arrangement across all layer midpoints in the `geom::scene::axis_perm` sweep frame, triangulates it with local `Size` rules and
/// `sort_nodes`, extrudes conformal Dompierre prisms from the model's minimum coordinate along `axis`, assigns cell domain labels from
/// `l.fill` / remap / `Evaluated::classify`, and tags outer, cap, and material-interface facets via `GeomDomain3::boundary_label` so all
/// 3D selectors and periodic pairs work directly. When `curved` is true, curves circular/elliptical overlay edges or `Complex3` boundaries
/// and lifts them across swept Dompierre slabs with periodic twin synchronization.
#[allow(clippy::too_many_arguments)]
pub fn sweep_model_3d_axis_with_curved(
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    h_global: f64,
    max_dev: Option<f64>,
    min_angle_deg: f64,
    sizes: &crate::meshing::geomdrive3::Sizes3,
    layers: &[RemappedLayer],
    axis: geom::model::Axis,
    curved: bool,
) -> Result<SimplexMesh, String> {
    use crate::meshing::geomdrive::sort_nodes;
    use crate::meshing::geomdrive3::GeomDomain3;
    use crate::meshing::mesher3d::Domain3;

    if ev.list.dim != 3 {
        return Err("sweep_model_3d needs a 3D model".into());
    }
    if !(h_global > 0.0 && h_global.is_finite()) {
        return Err("the element size must be positive".into());
    }
    if layers.is_empty() || layers.iter().any(|(l, _)| l.thickness <= 0.0 || l.n == 0) {
        return Err("every layer needs a positive thickness and at least one element layer".into());
    }
    let axis_idx = axis.index();
    let perm = geom::scene::axis_perm(axis_idx);
    let (au, av, asw) = (perm[0], perm[1], perm[2]);
    let place = |u: f64, v: f64, sweep_coord: f64| -> [f64; 3] {
        let mut p = [0.0; 3];
        p[au] = u;
        p[av] = v;
        p[asw] = sweep_coord;
        p
    };

    let dom = GeomDomain3::new_with(ev, labels, h_global, sizes)?.with_max_dev(max_dev);
    let nr = ev.regions().len();
    let sweep_start = (0..nr)
        .filter(|&r| dom.is_meshed(r as u32))
        .map(|r| ev.regions()[r].bbox.lo[asw])
        .fold(f64::INFINITY, f64::min);
    let sweep_start = if sweep_start.is_finite() {
        sweep_start
    } else {
        ev.bounds().lo[asw]
    };

    let max_tets = effective_max_extrusion_tets();
    let total_slabs_u128 = layers
        .iter()
        .try_fold(0u128, |acc, (l, _)| acc.checked_add(l.n as u128))
        .ok_or_else(|| "sweep slab count overflows u128".to_string())?;
    let total_slabs = usize::try_from(total_slabs_u128)
        .map_err(|_| "sweep slab count exceeds usize".to_string())?;
    if total_slabs_u128 > max_tets as u128 {
        return Err(format!(
            "sweep slab count {total_slabs_u128} exceeds MAX_EXTRUSION_TETS={max_tets}"
        ));
    }

    let mut sweep_planes = Vec::with_capacity(total_slabs + 1);
    sweep_planes.push(sweep_start);
    let mut layer_of_slab = Vec::with_capacity(total_slabs);
    let mut sample_coords = Vec::new();
    for (li, (l, _)) in layers.iter().enumerate() {
        let layer_start = *sweep_planes.last().unwrap();
        sample_coords.push(layer_start + 0.5 * l.thickness);
        for _ in 0..l.n {
            let next_plane = *sweep_planes.last().unwrap() + l.thickness / l.n as f64;
            sample_coords.push(0.5 * (*sweep_planes.last().unwrap() + next_plane));
            sweep_planes.push(next_plane);
            layer_of_slab.push(li);
        }
    }
    for r in 0..nr {
        if dom.is_meshed(r as u32) {
            let b = ev.regions()[r].bbox;
            if b.hi[asw] > b.lo[asw] {
                sample_coords.push(0.5 * (b.lo[asw] + b.hi[asw]));
            }
        }
    }
    let tol = ev.tol().max(1e-12);
    sample_coords.sort_by(|a, b| a.total_cmp(b));
    sample_coords.dedup_by(|a, b| (*a - *b).abs() <= tol);

    let md = max_dev.unwrap_or(h_global / 50.0);
    let has_any_fill = layers.iter().any(|(l, _)| l.fill.is_some());

    // Lateral periodic translations projected onto the 2D `(au, av)` sweep section (`G7-2`).
    let lateral_shifts: Vec<[f64; 2]> = ev
        .periodic_pairs()
        .iter()
        .filter_map(|pp| {
            if pp.translation[axis_idx].abs() > tol {
                return None;
            }
            let s2 = [pp.translation[au], pp.translation[av]];
            (s2[0].hypot(s2[1]) > tol).then_some(s2)
        })
        .collect();
    let sync_periodic_chains = |chains: &mut [Chain]| -> Vec<PeriodicEdge2> {
        if lateral_shifts.is_empty() {
            return Vec::new();
        }
        let pair_tol = 64.0 * tol;
        let mut pairs: Vec<PeriodicEdge2> = Vec::new();
        let nc = chains.len();
        let mut dst_taken = vec![false; nc];
        for &s2 in &lateral_shifts {
            for si in 0..nc {
                if dst_taken[si] || chains[si].pts.len() < 2 {
                    continue;
                }
                let sa = chains[si].pts[0];
                let sb = *chains[si].pts.last().unwrap();
                let sm = chains[si].pts[chains[si].pts.len() / 2];
                let (ta, tb, tm) = (
                    [sa[0] + s2[0], sa[1] + s2[1]],
                    [sb[0] + s2[0], sb[1] + s2[1]],
                    [sm[0] + s2[0], sm[1] + s2[1]],
                );
                for di in 0..nc {
                    if di == si || dst_taken[di] || chains[di].pts.len() < 2 {
                        continue;
                    }
                    let da = chains[di].pts[0];
                    let db = *chains[di].pts.last().unwrap();
                    let dm = chains[di].pts[chains[di].pts.len() / 2];
                    let fwd = (da[0] - ta[0]).hypot(da[1] - ta[1]) <= pair_tol
                        && (db[0] - tb[0]).hypot(db[1] - tb[1]) <= pair_tol;
                    let rev = (da[0] - tb[0]).hypot(da[1] - tb[1]) <= pair_tol
                        && (db[0] - ta[0]).hypot(db[1] - ta[1]) <= pair_tol;
                    if (fwd || rev)
                        && (dm[0] - tm[0]).hypot(dm[1] - tm[1]) <= 4.0 * h_global.max(pair_tol)
                    {
                        let eh_min = {
                            let ls = (sb[0] - sa[0]).hypot(sb[1] - sa[1]);
                            let ns = (chains[si].pts.len() - 1).max(chains[di].pts.len() - 1);
                            if ns > chains[si].pts.len() - 1 && ls > tol {
                                // Destination asked for finer sampling: adopt destination count on source first
                                let mut rev_pts: Vec<[f64; 2]> = if rev {
                                    chains[di]
                                        .pts
                                        .iter()
                                        .rev()
                                        .map(|p| [p[0] - s2[0], p[1] - s2[1]])
                                        .collect()
                                } else {
                                    chains[di]
                                        .pts
                                        .iter()
                                        .map(|p| [p[0] - s2[0], p[1] - s2[1]])
                                        .collect()
                                };
                                let last_s = rev_pts.len() - 1;
                                rev_pts[0] = sa;
                                rev_pts[last_s] = sb;
                                chains[si].pts = rev_pts;
                            }
                            ls
                        };
                        let _ = eh_min;
                        let mut new_dst: Vec<[f64; 2]> = if rev {
                            chains[si]
                                .pts
                                .iter()
                                .rev()
                                .map(|p| [p[0] + s2[0], p[1] + s2[1]])
                                .collect()
                        } else {
                            chains[si]
                                .pts
                                .iter()
                                .map(|p| [p[0] + s2[0], p[1] + s2[1]])
                                .collect()
                        };
                        let last_d = new_dst.len() - 1;
                        new_dst[0] = da;
                        new_dst[last_d] = db;
                        chains[di].pts = new_dst;
                        dst_taken[di] = true;
                        pairs.push(PeriodicEdge2 {
                            src_part: chains[si].part,
                            dst_part: chains[di].part,
                            shift: s2,
                        });
                        break;
                    }
                }
            }
        }
        pairs
    };

    // Build combined 2D (u, v) cross-section mesh in the internal sweep frame (perm[0], perm[1])
    let m2_raw = if ev.complex().axis == axis_idx && ev.complex().stack.is_some() {
        let st = ev.complex().stack.as_ref().unwrap();
        let ov = &st.overlay;
        let ncell = ov.regions.len();
        let nedge = ov.edges.len();
        let mut cell_h = vec![h_global; ncell];
        let mut cell_active = vec![false; ncell];
        for c in 0..ncell {
            for l in &st.layers {
                if let Some(r) = l.region_of[c] {
                    if dom.is_meshed(r) {
                        cell_active[c] = true;
                        cell_h[c] = cell_h[c].min(dom.region_sizes()[r as usize]);
                    } else if has_any_fill {
                        cell_active[c] = true;
                    }
                }
            }
        }
        let mut ov_bb = geom::math::Aabb::EMPTY;
        for r in &ov.regions {
            ov_bb = ov_bb.union(&r.bbox);
        }
        let ov_ext = (ov_bb.hi[0] - ov_bb.lo[0])
            .hypot(ov_bb.hi[1] - ov_bb.lo[1])
            .max(1e-12);
        let ov_tol = 1e-4 * ov_ext;
        let mut chains = Vec::with_capacity(nedge);
        let mut edge_h_opt: Vec<Option<f64>> = vec![None; nedge];
        for (ei, ed) in ov.edges.iter().enumerate() {
            let active_edge = [ed.left, ed.right]
                .into_iter()
                .flatten()
                .any(|c| cell_active.get(c as usize).copied().unwrap_or(false));
            let eh = [ed.left, ed.right]
                .into_iter()
                .flatten()
                .map(|c| cell_h[c as usize])
                .fold(h_global, f64::min);
            if active_edge {
                edge_h_opt[ei] = Some(eh);
            } else {
                // Keep inactive overlay edges discretizable for completeness, preserving original behavior.
                edge_h_opt[ei] = Some(eh);
            }
        }
        // Build periodic edge pair sets on `st.overlay` from 3D `ev.periodic_pairs()` in the `(au, av)` sweep frame.
        let mut ov_pair_sets: Vec<(Vec<u32>, Vec<u32>, [f64; 2])> = Vec::new();
        let ev_cx = ev.complex();
        for pp in ev.periodic_pairs() {
            if pp.translation[asw].abs() > ov_tol
                || pp.a.kind != geom::select::EntityKind::Faces
                || pp.b.kind != geom::select::EntityKind::Faces
            {
                continue;
            }
            let t2 = [pp.translation[au], pp.translation[av]];
            let on_facet_set = |m2: [f64; 2], fids: &[u32]| -> bool {
                for &sc in &sample_coords {
                    let p3 = place(m2[0], m2[1], sc);
                    for &fid in fids {
                        let q = ev_cx.facet_project(fid, p3);
                        let dx = q[0] - p3[0];
                        let dy = q[1] - p3[1];
                        let dz = q[2] - p3[2];
                        if (dx * dx + dy * dy + dz * dz).sqrt() <= ov_tol {
                            return true;
                        }
                    }
                }
                false
            };
            let mut a_ids = Vec::new();
            let mut b_ids = Vec::new();
            for (ei, ed) in ov.edges.iter().enumerate() {
                let mp = ov.edge_point(ei as u32, 0.5 * (ed.t0 + ed.t1));
                let m2 = [mp[0], mp[1]];
                if on_facet_set(m2, &pp.a.ids) {
                    a_ids.push(ei as u32);
                } else if on_facet_set(m2, &pp.b.ids) {
                    b_ids.push(ei as u32);
                }
            }
            if !a_ids.is_empty() && !b_ids.is_empty() {
                ov_pair_sets.push((a_ids, b_ids, t2));
            }
        }
        let ov_vert2 = |p: [f64; 3]| -> [f64; 2] { [p[0], p[1]] };
        let ov_to2 = |_: &geom::complex::Complex, p: [f64; 3]| -> [f64; 2] { [p[0], p[1]] };
        let ov_from2 = |_: &geom::complex::Complex, q: [f64; 2]| -> [f64; 2] { q };
        let mut ov_chains_pts = crate::meshing::geomdrive::synchronize_periodic_chains_2d(
            ov,
            crate::meshing::geomdrive::PeriodicFrame2d {
                vert_to2: ov_vert2,
                curve_to2: ov_to2,
                from2: ov_from2,
            },
            &ov_pair_sets,
            &mut edge_h_opt,
            md,
            ov_ext,
        )
        .chains;
        let mut edge_h = vec![h_global; nedge];
        for ei in 0..nedge {
            edge_h[ei] = edge_h_opt[ei].unwrap_or(h_global);
            if let Some(pts) = ov_chains_pts[ei].take() {
                chains.push(Chain {
                    pts,
                    label: (ei + 1) as i32,
                    part: ei,
                });
            }
        }
        let fills: Vec<Fill> = (0..ncell)
            .filter(|&c| cell_active[c] && cell_h[c] < h_global * 0.999)
            .map(|c| {
                let bb = ov.regions[c].bbox;
                Fill {
                    lo: [bb.lo[0], bb.lo[1]],
                    hi: [bb.hi[0], bb.hi[1]],
                    h: cell_h[c],
                    owner: Box::new(move |p| ov.locate(p) == Some(c as u32)),
                }
            })
            .collect();
        let periodic_edges = sync_periodic_chains(&mut chains);
        let h_fine_min = cell_h
            .iter()
            .copied()
            .chain(edge_h)
            .fold(h_global, f64::min)
            .max(1e-12 * h_global);
        let ov_periodic: Vec<(Vec<i32>, Vec<i32>, [f64; 2])> = ov_pair_sets
            .iter()
            .map(|(a, b, t2)| {
                (
                    a.iter().map(|&ei| (ei + 1) as i32).collect(),
                    b.iter().map(|&ei| (ei + 1) as i32).collect(),
                    *t2,
                )
            })
            .collect();
        let mut m2_branch = mesh_chains(
            &chains,
            &fills,
            &MeshParams {
                h: h_global,
                h_fine_min,
                min_angle_deg,
                lo: [ov_bb.lo[0], ov_bb.lo[1]],
                hi: [ov_bb.hi[0], ov_bb.hi[1]],
                max_steiner_multiplier: None,
                strict_mesh: true,
                max_cells: None,
                periodic_edges,
                sheet_labels: HashSet::new(),
            },
            &|cen| {
                let c = ov.locate(cen)?;
                cell_active[c as usize].then_some(c as i32 + 1)
            },
        )?
        .0;
        if curved {
            crate::meshing::curve2::project_overlay_edges_2d(ov, &mut m2_branch, &ov_periodic);
        }
        m2_branch
    } else {
        let cx = ev.complex();
        let mut us = Vec::new();
        let mut vs = Vec::new();
        for r in 0..nr {
            if dom.is_meshed(r as u32) || has_any_fill {
                let b = ev.regions()[r].bbox;
                if !b.is_empty() {
                    us.extend_from_slice(&[b.lo[au], b.hi[au]]);
                    vs.extend_from_slice(&[b.lo[av], b.hi[av]]);
                }
            }
        }
        for fi in 0..cx.facet_count() as u32 {
            let b = cx.facet_bbox(fi);
            if !b.is_empty() {
                us.extend_from_slice(&[b.lo[au], b.hi[au]]);
                vs.extend_from_slice(&[b.lo[av], b.hi[av]]);
            }
        }
        for v in ev.vertices() {
            us.push(v.p[au]);
            vs.push(v.p[av]);
        }
        us.retain(|u| u.is_finite());
        vs.retain(|v| v.is_finite());
        us.sort_by(|a, b| a.total_cmp(b));
        us.dedup_by(|a, b| (*a - *b).abs() <= tol);
        vs.sort_by(|a, b| a.total_cmp(b));
        vs.dedup_by(|a, b| (*a - *b).abs() <= tol);
        if us.len() < 2 || vs.len() < 2 {
            let names = ["x", "y", "z"];
            return Err(format!(
                "the 3D model has no ({}, {}) cross-section extent",
                names[au], names[av]
            ));
        }
        let (nu, nv) = (us.len() - 1, vs.len() - 1);
        let mut sig: Vec<Vec<Vec<Option<u32>>>> = vec![vec![Vec::new(); nv]; nu];
        let mut active = vec![vec![false; nv]; nu];
        let mut cell_h = vec![vec![h_global; nv]; nu];
        for iu in 0..nu {
            let cu = 0.5 * (us[iu] + us[iu + 1]);
            for iv in 0..nv {
                let cv = 0.5 * (vs[iv] + vs[iv + 1]);
                let s: Vec<Option<u32>> = sample_coords
                    .iter()
                    .map(|&sample_coord| dom.region_at(place(cu, cv, sample_coord)))
                    .collect();
                let mut act = s.iter().any(|r| r.is_some());
                if !act
                    && has_any_fill
                    && sample_coords
                        .iter()
                        .any(|&sample_coord| ev.classify(place(cu, cv, sample_coord)).is_some())
                {
                    act = true;
                }
                let mut h = h_global;
                for &r in s.iter().flatten() {
                    h = h.min(dom.region_sizes()[r as usize]);
                }
                if dom.asks_size_at() {
                    for &sample_coord in &sample_coords {
                        if let Some(sh) = dom.size_at(place(cu, cv, sample_coord)) {
                            h = h.min(sh);
                        }
                    }
                }
                sig[iu][iv] = s;
                active[iu][iv] = act;
                cell_h[iu][iv] = h;
            }
        }
        let subdiv = |p0: [f64; 2], p1: [f64; 2], h_seg: f64| -> Vec<[f64; 2]> {
            let len = (p1[0] - p0[0]).hypot(p1[1] - p0[1]);
            let n = (len / h_seg.max(1e-15)).ceil().max(1.0) as usize;
            (0..=n)
                .map(|i| {
                    if i == 0 {
                        p0
                    } else if i == n {
                        p1
                    } else {
                        let t = i as f64 / n as f64;
                        [p0[0] + t * (p1[0] - p0[0]), p0[1] + t * (p1[1] - p0[1])]
                    }
                })
                .collect()
        };
        let mut chains = Vec::new();
        for iv in 0..=nv {
            for iu in 0..nu {
                let below = (iv > 0 && active[iu][iv - 1]).then(|| &sig[iu][iv - 1]);
                let above = (iv < nv && active[iu][iv]).then(|| &sig[iu][iv]);
                if below != above {
                    let mut h_seg = h_global;
                    if iv > 0 && active[iu][iv - 1] {
                        h_seg = h_seg.min(cell_h[iu][iv - 1]);
                    }
                    if iv < nv && active[iu][iv] {
                        h_seg = h_seg.min(cell_h[iu][iv]);
                    }
                    let id = chains.len();
                    chains.push(Chain {
                        pts: subdiv([us[iu], vs[iv]], [us[iu + 1], vs[iv]], h_seg),
                        label: (id + 1) as i32,
                        part: id,
                    });
                }
            }
        }
        for iu in 0..=nu {
            for iv in 0..nv {
                let left = (iu > 0 && active[iu - 1][iv]).then(|| &sig[iu - 1][iv]);
                let right = (iu < nu && active[iu][iv]).then(|| &sig[iu][iv]);
                if left != right {
                    let mut h_seg = h_global;
                    if iu > 0 && active[iu - 1][iv] {
                        h_seg = h_seg.min(cell_h[iu - 1][iv]);
                    }
                    if iu < nu && active[iu][iv] {
                        h_seg = h_seg.min(cell_h[iu][iv]);
                    }
                    let id = chains.len();
                    chains.push(Chain {
                        pts: subdiv([us[iu], vs[iv]], [us[iu], vs[iv + 1]], h_seg),
                        label: (id + 1) as i32,
                        part: id,
                    });
                }
            }
        }
        let mut fills = Vec::new();
        let mut h_fine_min = h_global;
        for iu in 0..nu {
            for iv in 0..nv {
                if active[iu][iv] && cell_h[iu][iv] < h_global * 0.999 {
                    let (u0, u1, v0, v1) = (us[iu], us[iu + 1], vs[iv], vs[iv + 1]);
                    let ch = cell_h[iu][iv];
                    h_fine_min = h_fine_min.min(ch);
                    fills.push(Fill {
                        lo: [u0, v0],
                        hi: [u1, v1],
                        h: ch,
                        owner: Box::new(move |p| p[0] > u0 && p[0] < u1 && p[1] > v0 && p[1] < v1),
                    });
                }
            }
        }
        let locate_grid = |p: [f64; 2]| -> Option<i32> {
            let iu = us.partition_point(|&u| u <= p[0]).checked_sub(1)?;
            let iv = vs.partition_point(|&v| v <= p[1]).checked_sub(1)?;
            if iu < nu && iv < nv && active[iu][iv] {
                Some((iv * nu + iu + 1) as i32)
            } else {
                None
            }
        };
        let periodic_edges = sync_periodic_chains(&mut chains);
        mesh_chains(
            &chains,
            &fills,
            &MeshParams {
                h: h_global,
                h_fine_min: h_fine_min.max(1e-12 * h_global),
                min_angle_deg,
                lo: [us[0], vs[0]],
                hi: [*us.last().unwrap(), *vs.last().unwrap()],
                max_steiner_multiplier: None,
                strict_mesh: true,
                max_cells: None,
                periodic_edges,
                sheet_labels: HashSet::new(),
            },
            &locate_grid,
        )?
        .0
    };

    let m2 = sort_nodes(&m2_raw);
    let n2 = m2.n_points();
    let ntri2 = m2.n_cells();
    let nslab = sweep_planes.len() - 1;
    let _ = checked_extrusion_counts(ntri2, n2, nslab, max_tets)?;
    let region_of_dom: HashMap<i32, u32> =
        labels.domains.iter().map(|d| (d.id, d.region)).collect();

    // Determine active prisms (ti, k) -> (dom_id, eff_region_id)
    let mut prism_info: Vec<Option<(i32, u32)>> = vec![None; nslab * ntri2];
    let mut used_v = vec![u32::MAX; (nslab + 1) * n2];
    for k in 0..nslab {
        let slab_mid = 0.5 * (sweep_planes[k] + sweep_planes[k + 1]);
        let (l, remap) = &layers[layer_of_slab[k]];
        for ti in 0..ntri2 {
            let tv = m2.cell(ti);
            let cu = (m2.points[2 * tv[0] as usize]
                + m2.points[2 * tv[1] as usize]
                + m2.points[2 * tv[2] as usize])
                / 3.0;
            let cv = (m2.points[2 * tv[0] as usize + 1]
                + m2.points[2 * tv[1] as usize + 1]
                + m2.points[2 * tv[2] as usize + 1])
                / 3.0;
            let p_mid = place(cu, cv, slab_mid);
            let r_raw = dom.region_at(p_mid);
            let info = if let Some(fdom) = l.fill {
                if r_raw.is_some() || ev.classify(p_mid).is_some() {
                    let reff = region_of_dom.get(&fdom).copied().or(r_raw).unwrap_or(0);
                    Some((fdom, reff))
                } else {
                    None
                }
            } else if let Some(r) = r_raw {
                let base = dom.region_label(r);
                let did = remap.get(&base).copied().unwrap_or(base + l.domain_offset);
                let reff = region_of_dom.get(&did).copied().unwrap_or(r);
                Some((did, reff))
            } else {
                None
            };
            if info.is_some() {
                prism_info[k * ntri2 + ti] = info;
                for &v in tv {
                    used_v[k * n2 + v as usize] = 0;
                    used_v[(k + 1) * n2 + v as usize] = 0;
                }
            }
        }
    }

    let mut points = Vec::new();
    let mut n_pts3 = 0u32;
    for (k, &plane_coord) in sweep_planes.iter().enumerate() {
        for v2 in 0..n2 {
            let slot = &mut used_v[k * n2 + v2];
            if *slot == 0 {
                *slot = n_pts3;
                n_pts3 += 1;
                points.extend_from_slice(&place(
                    m2.points[2 * v2],
                    m2.points[2 * v2 + 1],
                    plane_coord,
                ));
            }
        }
    }
    let vid = |v2: u32, k: usize| -> u32 { used_v[k * n2 + v2 as usize] };
    let pt3 = |v3: u32| -> [f64; 3] {
        let i = 3 * v3 as usize;
        [points[i], points[i + 1], points[i + 2]]
    };
    let det3 = |a: [f64; 3], b: [f64; 3], c: [f64; 3]| -> f64 {
        a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
    };
    let sub3 = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { [a[0] - b[0], a[1] - b[1], a[2] - b[2]] };

    let dompierre_rank: Vec<usize> = {
        let mut rank: Vec<usize> = (0..n2).collect();
        if !lateral_shifts.is_empty() {
            let match_tol = 1e-6 * h_global.max(tol);
            let mut direct_parent: Vec<Option<u32>> = vec![None; n2];
            for &s2 in &lateral_shifts {
                for dv in 0..n2 {
                    let pd = [m2.points[2 * dv], m2.points[2 * dv + 1]];
                    let want = [pd[0] - s2[0], pd[1] - s2[1]];
                    let mut best: Option<(f64, u32)> = None;
                    for sv in 0..n2 {
                        if sv == dv {
                            continue;
                        }
                        let ps = [m2.points[2 * sv], m2.points[2 * sv + 1]];
                        let d = (ps[0] - want[0]).hypot(ps[1] - want[1]);
                        if d <= match_tol && best.is_none_or(|b| d < b.0) {
                            best = Some((d, sv as u32));
                        }
                    }
                    if let Some((_, sv)) = best {
                        direct_parent[dv].get_or_insert(sv);
                    }
                }
            }
            let max_hops = lateral_shifts.len().min(6);
            let mut order: Vec<(u32, u32)> = (0..n2 as u32)
                .map(|v| {
                    let mut cur = v;
                    for _ in 0..max_hops {
                        if let Some(pv) = direct_parent[cur as usize] {
                            if pv == cur {
                                break;
                            }
                            cur = pv;
                        } else {
                            break;
                        }
                    }
                    (cur, v)
                })
                .collect();
            order.sort_unstable();
            for (r, &(_, v)) in order.iter().enumerate() {
                rank[v as usize] = r;
            }
        }
        rank
    };
    let mut cells: Vec<u32> = Vec::new();
    let mut cell_labels: Vec<i32> = Vec::new();
    let mut cell_regions: Vec<u32> = Vec::new();
    for k in 0..nslab {
        for ti in 0..ntri2 {
            let Some((did, reff)) = prism_info[k * ntri2 + ti] else {
                continue;
            };
            let mut v = [m2.cell(ti)[0], m2.cell(ti)[1], m2.cell(ti)[2]];
            v.sort_by_key(|&w| dompierre_rank[w as usize]);
            let (b0, b1, b2) = (vid(v[0], k), vid(v[1], k), vid(v[2], k));
            let (t0, t1, t2) = (vid(v[0], k + 1), vid(v[1], k + 1), vid(v[2], k + 1));
            for mut tet in [[b0, b1, b2, t2], [b0, b1, t1, t2], [b0, t0, t1, t2]] {
                let (p0, p1, p2, p3) = (pt3(tet[0]), pt3(tet[1]), pt3(tet[2]), pt3(tet[3]));
                if det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)) < 0.0 {
                    tet.swap(1, 2);
                }
                cells.extend_from_slice(&tet);
                cell_labels.push(did);
                cell_regions.push(reff);
            }
        }
    }
    if cell_labels.is_empty() {
        return Err("the swept 3D model encloses no volume".into());
    }

    // Extract outer and material-interface facets and tag them via GeomDomain3::boundary_label
    let nc = cell_labels.len();
    let mut keyed: Vec<([u32; 3], u32, u8)> = Vec::with_capacity(nc * 4);
    for c in 0..nc {
        let t = &cells[4 * c..4 * c + 4];
        for skip in 0..4u8 {
            let mut f = [0u32; 3];
            let mut m = 0;
            for (q, &v) in t.iter().enumerate() {
                if q != skip as usize {
                    f[m] = v;
                    m += 1;
                }
            }
            f.sort_unstable();
            keyed.push((f, c as u32, skip));
        }
    }
    keyed.sort_unstable();

    let outward = |&(_, c, skip): &([u32; 3], u32, u8)| -> [u32; 3] {
        let t = &cells[4 * c as usize..4 * c as usize + 4];
        let mut f = [0u32; 3];
        let mut m = 0;
        for (q, &v) in t.iter().enumerate() {
            if q != skip as usize {
                f[m] = v;
                m += 1;
            }
        }
        let (a, b, cc, d) = (pt3(f[0]), pt3(f[1]), pt3(f[2]), pt3(t[skip as usize]));
        if det3(sub3(b, a), sub3(cc, a), sub3(d, a)) > 0.0 {
            f.swap(1, 2);
        }
        f
    };

    let mut facets: Vec<u32> = Vec::new();
    let mut facet_labels: Vec<i32> = Vec::new();
    let mut i = 0;
    while i < keyed.len() {
        let mut j = i + 1;
        while j < keyed.len() && keyed[j].0 == keyed[i].0 {
            j += 1;
        }
        if j - i == 1 {
            let tri = outward(&keyed[i]);
            let r1 = cell_regions[keyed[i].1 as usize];
            let (p0, p1, p2) = (pt3(tri[0]), pt3(tri[1]), pt3(tri[2]));
            let cen = [
                (p0[0] + p1[0] + p2[0]) / 3.0,
                (p0[1] + p1[1] + p2[1]) / 3.0,
                (p0[2] + p1[2] + p2[2]) / 3.0,
            ];
            facets.extend_from_slice(&tri);
            facet_labels.push(dom.boundary_label(cen, Some(r1), None));
        } else if j - i == 2 {
            let (c1, c2) = (keyed[i].1 as usize, keyed[i + 1].1 as usize);
            if cell_labels[c1] != cell_labels[c2] {
                let first = if cell_labels[c1] < cell_labels[c2] {
                    i
                } else {
                    i + 1
                };
                let tri = outward(&keyed[first]);
                let (r1, r2) = (cell_regions[c1], cell_regions[c2]);
                let (p0, p1, p2) = (pt3(tri[0]), pt3(tri[1]), pt3(tri[2]));
                let cen = [
                    (p0[0] + p1[0] + p2[0]) / 3.0,
                    (p0[1] + p1[1] + p2[1]) / 3.0,
                    (p0[2] + p1[2] + p2[2]) / 3.0,
                ];
                let sides = if r1 != r2 {
                    (Some(r1.min(r2)), Some(r1.max(r2)))
                } else {
                    (Some(r1), None)
                };
                facets.extend_from_slice(&tri);
                facet_labels.push(dom.boundary_label(cen, sides.0, sides.1));
            }
        }
        i = j;
    }

    let mut mesh = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
    if curved {
        if m2.has_curved() {
            let en2: Vec<([u32; 2], [f64; 2])> = m2
                .edge_node_list()
                .into_iter()
                .map(|(pr, p)| (pr, [p[0], p[1]]))
                .collect();
            let mut cand = crate::meshing::curve2::lift_2d_edge_nodes_to_swept_3d(
                &en2,
                &sweep_planes,
                &vid,
                &|q2, sc| place(q2[0], q2[1], sc),
            );
            if !cand.is_empty() {
                let cells_arr: Vec<[u32; 4]> = mesh.cells.as_chunks::<4>().0.to_vec();
                let cand_keys: Vec<[u32; 2]> = cand.iter().map(|&(e, _)| e).collect();
                let periodic = crate::meshing::curve3::periodic_pairs_from_eval(ev, labels);
                let (_, pmap) =
                    crate::meshing::curve3::periodic_edge_parent_map(&mesh, &cand_keys, &periodic);
                crate::meshing::curve3::relax_edge_nodes_periodic_with_qp(
                    &|v| {
                        let p = mesh.point(v as usize);
                        [p[0], p[1], p[2]]
                    },
                    &cells_arr,
                    &mut cand,
                    &pmap,
                    &[],
                );
                mesh.set_edge_nodes(&cand);
            }
        } else {
            crate::meshing::curve3::curve_solver_mesh_with_complex3(
                &mut mesh,
                &dom,
                ev.complex3(),
                Some(labels),
            );
        }
    }
    mesh.check()?;
    Ok(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn octave_fill_grid_1000_to_1_size_ratio_under_250ms_and_deterministic() {
        let h_global = 0.25;
        let h_fine = 0.00025; // exact 1000:1 size ratio
        let h_mid = 0.01;

        let subdiv = |a: [f64; 2], b: [f64; 2], n: usize| -> Vec<[f64; 2]> {
            (0..=n)
                .map(|i| {
                    let t = i as f64 / n as f64;
                    [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]
                })
                .collect()
        };
        let mut chains = Vec::new();
        // Outer 1.0 x 1.0 box subdivided into 2,000 boundary segments (500 per side)
        for (i, (a, b)) in [
            ([0.0, 0.0], [1.0, 0.0]),
            ([1.0, 0.0], [1.0, 1.0]),
            ([1.0, 1.0], [0.0, 1.0]),
            ([0.0, 1.0], [0.0, 0.0]),
        ]
        .into_iter()
        .enumerate()
        {
            chains.push(Chain {
                pts: subdiv(a, b, 500),
                label: (i + 1) as i32,
                part: i,
            });
        }
        // Fine inner box [0.499, 0.501]^2
        let (f0, f1) = (0.499, 0.501);
        for (i, (a, b)) in [
            ([f0, f0], [f1, f0]),
            ([f1, f0], [f1, f1]),
            ([f1, f1], [f0, f1]),
            ([f0, f1], [f0, f0]),
        ]
        .into_iter()
        .enumerate()
        {
            chains.push(Chain {
                pts: subdiv(a, b, 8),
                label: 10,
                part: 10 + i,
            });
        }

        let make = || {
            let fills = vec![
                Fill {
                    lo: [f0, f0],
                    hi: [f1, f1],
                    h: h_fine,
                    owner: Box::new(move |p| p[0] > f0 && p[0] < f1 && p[1] > f0 && p[1] < f1),
                },
                Fill {
                    lo: [0.45, 0.45],
                    hi: [0.55, 0.55],
                    h: h_mid,
                    owner: Box::new(move |p| {
                        p[0] > 0.45
                            && p[0] < 0.55
                            && p[1] > 0.45
                            && p[1] < 0.55
                            && !(p[0] >= f0 && p[0] <= f1 && p[1] >= f0 && p[1] <= f1)
                    }),
                },
            ];
            let mp = MeshParams {
                h: h_global,
                h_fine_min: h_fine,
                min_angle_deg: 25.0,
                lo: [0.0, 0.0],
                hi: [1.0, 1.0],
                max_steiner_multiplier: None,
                strict_mesh: true,
                max_cells: None,
                periodic_edges: Vec::new(),
                sheet_labels: HashSet::new(),
            };
            mesh_chains(&chains, &fills, &mp, &|p| {
                if p[0] < 0.0 || p[0] > 1.0 || p[1] < 0.0 || p[1] > 1.0 {
                    None
                } else if p[0] > f0 && p[0] < f1 && p[1] > f0 && p[1] < f1 {
                    Some(2)
                } else {
                    Some(1)
                }
            })
            .unwrap()
        };

        let t0 = std::time::Instant::now();
        let (m1, rep1) = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(make);
        let dt_ms = t0.elapsed().as_secs_f64() * 1000.0;
        assert!(
            dt_ms < 250.0,
            "1000:1 octave fill grid + 2000-segment boundary took {dt_ms:.2} ms (limit 250 ms)"
        );
        assert!(rep1.n_init > 2000 && rep1.added_vertices > 0);
        assert!(
            rep1.refinement_complete,
            "Ruppert must complete on 1000:1 fill grid"
        );
        assert_eq!(
            rep1.dropped_slivers, 0,
            "healed_caps={}, dropped={}",
            rep1.healed_caps, rep1.dropped_slivers
        );
        assert!(rep1.warnings.is_empty());

        let (m8, _) = rayon::ThreadPoolBuilder::new()
            .num_threads(8)
            .build()
            .unwrap()
            .install(make);
        assert_eq!(
            m1.points.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            m8.points.iter().map(|x| x.to_bits()).collect::<Vec<_>>()
        );
        assert_eq!(m1.cells, m8.cells);
        assert_eq!(m1.cell_labels, m8.cell_labels);
        assert_eq!(m1.facets, m8.facets);
        assert_eq!(m1.facet_labels, m8.facet_labels);
    }

    fn cell_centroid(mesh: &SimplexMesh, c: usize) -> [f64; 3] {
        let mut cen = [0.0; 3];
        for &v in mesh.cell(c) {
            let p = mesh.point(v as usize);
            for k in 0..3 {
                cen[k] += 0.25 * p[k];
            }
        }
        cen
    }

    fn assert_bbox(mesh: &SimplexMesh, exp_lo: [f64; 3], exp_hi: [f64; 3]) {
        let (lo, hi) = mesh.bbox();
        for k in 0..3 {
            assert!(
                (lo[k] - exp_lo[k]).abs() < 1e-12,
                "lo[{k}]={} != {}",
                lo[k],
                exp_lo[k]
            );
            assert!(
                (hi[k] - exp_hi[k]).abs() < 1e-12,
                "hi[{k}]={} != {}",
                hi[k],
                exp_hi[k]
            );
        }
    }

    #[test]
    fn extrude_axis_with_remap_supports_x_y_z_and_remaps() {
        let mut pts = Vec::new();
        // 2D rectangle [1.0, 3.0] x [-2.0, 1.0] split into 2 triangles (domain 1)
        for p in [[1.0, -2.0], [3.0, -2.0], [3.0, 1.0], [1.0, 1.0]] {
            pts.extend_from_slice(&p);
        }
        let m2 = SimplexMesh::new(
            2,
            pts,
            vec![0, 1, 2, 0, 2, 3],
            vec![1, 1],
            vec![0, 1, 1, 2, 2, 3, 3, 0],
            vec![1, 2, 3, 4],
        );
        m2.check().unwrap();

        let mut remap0 = std::collections::BTreeMap::new();
        remap0.insert(1, 7);
        let layers = vec![
            (
                Layer {
                    thickness: 0.5,
                    n: 2,
                    domain_offset: 0,
                    fill: None,
                },
                remap0,
            ),
            (
                Layer {
                    thickness: 0.75,
                    n: 1,
                    domain_offset: 10,
                    fill: None,
                },
                std::collections::BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.25,
                    n: 1,
                    domain_offset: 0,
                    fill: Some(99),
                },
                std::collections::BTreeMap::new(),
            ),
        ];

        let sweep_start = -0.5;
        let expected_bounds = [
            ([sweep_start, 1.0, -2.0], [sweep_start + 1.5, 3.0, 1.0]), // X: perm = [1, 2, 0] -> (s, u, v)
            ([1.0, sweep_start, -2.0], [3.0, sweep_start + 1.5, 1.0]), // Y: perm = [0, 2, 1] -> (u, s, v)
            ([1.0, -2.0, sweep_start], [3.0, 1.0, sweep_start + 1.5]), // Z: perm = [0, 1, 2] -> (u, v, s)
        ];

        for (axis, (exp_lo, exp_hi)) in [
            geom::model::Axis::X,
            geom::model::Axis::Y,
            geom::model::Axis::Z,
        ]
        .into_iter()
        .zip(expected_bounds)
        {
            let m3 = extrude_axis_with_remap(&m2, &layers, sweep_start, axis).unwrap();
            m3.check().unwrap();
            assert_bbox(&m3, exp_lo, exp_hi);
            assert_eq!(m3.domain_labels(), vec![7, 11, 99]);
        }

        let my_alias = extrude_y_with_remap(&m2, &layers, sweep_start).unwrap();
        let my_axis =
            extrude_axis_with_remap(&m2, &layers, sweep_start, geom::model::Axis::Y).unwrap();
        assert_eq!(my_alias.points, my_axis.points);
        assert_eq!(my_alias.cells, my_axis.cells);
        assert_eq!(my_alias.cell_labels, my_axis.cell_labels);
        assert_eq!(my_alias.facets, my_axis.facets);
        assert_eq!(my_alias.facet_labels, my_axis.facet_labels);
    }

    #[test]
    fn sweep_model_3d_axis_z_patterned_slab_and_periodic_walls() {
        use std::collections::{BTreeMap, BTreeSet};

        let mut model = geom::model::Model::new_3d();
        let air = model.box_("air", (-0.5, -0.4, -0.3), (0.5, 0.4, 0.5));
        let slab_profile = model.rect("slab_profile", (-0.2, -0.15), (0.2, 0.15));
        let si = model.extrude_along("si", geom::model::Axis::Z, slab_profile, 0.0, 0.2);
        model.overlay(&[("air", air), ("si", si)]);

        let list: geom::model::FeatureList = model.list;
        assert_eq!(list.dim, 3);

        let ev = geom::eval::Evaluator::new()
            .eval(&list, geom::eval::Tier::Complex)
            .unwrap();
        assert_eq!(ev.complex().axis, 2);
        let labels = geom::labels::compile(&ev).unwrap();
        let air_dom = labels.domain("air").unwrap();
        let si_dom = labels.domain("si").unwrap();
        assert_ne!(air_dom, si_dom);

        let sizes = crate::meshing::geomdrive3::Sizes3::default();
        let layers_phys: Vec<RemappedLayer> = vec![
            (
                Layer {
                    thickness: 0.3,
                    n: 2,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.2,
                    n: 2,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.3,
                    n: 2,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
        ];

        let mesh = sweep_model_3d_axis(
            &ev,
            &labels,
            0.2,
            None,
            25.0,
            &sizes,
            &layers_phys,
            geom::model::Axis::Z,
        )
        .unwrap();
        mesh.check().unwrap();
        assert_bbox(&mesh, [-0.5, -0.4, -0.3], [0.5, 0.4, 0.5]);

        // Verify domain labels per Z layer and inside/outside the patterned slab footprint
        let mut counts = (0usize, 0usize, 0usize, 0usize);
        for c in 0..mesh.n_cells() {
            let cen = cell_centroid(&mesh, c);
            let dom = mesh.cell_labels[c];
            if cen[2] < 0.0 {
                assert_eq!(dom, air_dom, "bottom air cell at {cen:?} had label {dom}");
                counts.0 += 1;
            } else if cen[2] < 0.2 {
                if cen[0].abs() < 0.2 && cen[1].abs() < 0.15 {
                    assert_eq!(dom, si_dom, "mid Si cell at {cen:?} had label {dom}");
                    counts.1 += 1;
                } else {
                    assert_eq!(dom, air_dom, "mid cladding cell at {cen:?} had label {dom}");
                    counts.2 += 1;
                }
            } else {
                assert_eq!(dom, air_dom, "top air cell at {cen:?} had label {dom}");
                counts.3 += 1;
            }
        }
        assert!(
            counts.0 > 0 && counts.1 > 0 && counts.2 > 0 && counts.3 > 0,
            "counts={counts:?}"
        );

        // Verify identical shifted 3D boundary vertex sets on opposite x and y walls
        let quant = |x: f64| (x * 1e9).round() as i64;
        let collect_wall = |axis_idx: usize, coord: f64| -> BTreeSet<[i64; 2]> {
            let (u, v) = ((axis_idx + 1) % 3, (axis_idx + 2) % 3);
            let mut set = BTreeSet::new();
            for f in 0..mesh.n_facets() {
                let tri = mesh.facet(f);
                let ps: Vec<&[f64]> = tri.iter().map(|&vi| mesh.point(vi as usize)).collect();
                if ps.iter().all(|p| (p[axis_idx] - coord).abs() < 1e-12) {
                    for p in ps {
                        set.insert([quant(p[u]), quant(p[v])]);
                    }
                }
            }
            set
        };

        let x_lo_verts = collect_wall(0, -0.5);
        let x_hi_verts = collect_wall(0, 0.5);
        assert!(!x_lo_verts.is_empty());
        assert_eq!(
            x_lo_verts, x_hi_verts,
            "x=-0.5 and x=0.5 boundary vertices must match under periodic shift"
        );

        let y_lo_verts = collect_wall(1, -0.4);
        let y_hi_verts = collect_wall(1, 0.4);
        assert!(!y_lo_verts.is_empty());
        assert_eq!(
            y_lo_verts, y_hi_verts,
            "y=-0.4 and y=0.4 boundary vertices must match under periodic shift"
        );

        // Also check RemappedLayer (fill + remap + domain_offset) across the 3 Z layers
        let mut mid_remap = BTreeMap::new();
        mid_remap.insert(si_dom, 20);
        let layers_remapped: Vec<RemappedLayer> = vec![
            (
                Layer {
                    thickness: 0.3,
                    n: 1,
                    domain_offset: 0,
                    fill: Some(10),
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.2,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                mid_remap,
            ),
            (
                Layer {
                    thickness: 0.3,
                    n: 1,
                    domain_offset: 30,
                    fill: None,
                },
                BTreeMap::new(),
            ),
        ];
        let mesh_remapped = sweep_model_3d_axis(
            &ev,
            &labels,
            0.2,
            None,
            25.0,
            &sizes,
            &layers_remapped,
            geom::model::Axis::Z,
        )
        .unwrap();
        mesh_remapped.check().unwrap();
        for c in 0..mesh_remapped.n_cells() {
            let cen = cell_centroid(&mesh_remapped, c);
            let dom = mesh_remapped.cell_labels[c];
            if cen[2] < 0.0 {
                assert_eq!(dom, 10);
            } else if cen[2] < 0.2 {
                let expected = if cen[0].abs() < 0.2 && cen[1].abs() < 0.15 {
                    20
                } else {
                    air_dom
                };
                assert_eq!(dom, expected);
            } else {
                assert_eq!(dom, air_dom + 30);
            }
        }
    }

    #[test]
    fn sweep_model_3d_delegates_to_axis_y_and_fallback_grid_works() {
        use std::collections::BTreeMap;

        let mut model = geom::model::Model::new_3d();
        let air = model.box_("air", (-0.4, -0.3, -0.2), (0.4, 0.3, 0.2));
        let core = model.box_("core", (-0.15, -0.1, -0.1), (0.15, 0.1, 0.1));
        model.overlay(&[("air", air), ("core", core)]);

        let ev = geom::eval::Evaluator::new()
            .eval(&model.list, geom::eval::Tier::Complex)
            .unwrap();
        let labels = geom::labels::compile(&ev).unwrap();
        let sizes = crate::meshing::geomdrive3::Sizes3::default();

        // Box-only model has ev.complex().axis == 2, so sweeping along Y exercises the fallback grid branch
        let layers_y = vec![
            (
                Layer {
                    thickness: 0.2,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.2,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.2,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
        ];
        let m_y = sweep_model_3d(&ev, &labels, 0.2, None, 25.0, &sizes, &layers_y).unwrap();
        let m_axis_y = sweep_model_3d_axis(
            &ev,
            &labels,
            0.2,
            None,
            25.0,
            &sizes,
            &layers_y,
            geom::model::Axis::Y,
        )
        .unwrap();
        m_y.check().unwrap();
        assert_eq!(m_y.points, m_axis_y.points);
        assert_eq!(m_y.cells, m_axis_y.cells);
        assert_eq!(m_y.cell_labels, m_axis_y.cell_labels);
        assert_bbox(&m_y, [-0.4, -0.3, -0.2], [0.4, 0.3, 0.2]);
        assert_eq!(
            m_y.domain_labels(),
            vec![
                labels.domain("air").unwrap(),
                labels.domain("core").unwrap()
            ]
        );

        // Sweeping along X also exercises the fallback grid branch for Axis::X
        let layers_x = vec![
            (
                Layer {
                    thickness: 0.25,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.3,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
            (
                Layer {
                    thickness: 0.25,
                    n: 1,
                    domain_offset: 0,
                    fill: None,
                },
                BTreeMap::new(),
            ),
        ];
        let m_x = sweep_model_3d_axis(
            &ev,
            &labels,
            0.2,
            None,
            25.0,
            &sizes,
            &layers_x,
            geom::model::Axis::X,
        )
        .unwrap();
        m_x.check().unwrap();
        assert_bbox(&m_x, [-0.4, -0.3, -0.2], [0.4, 0.3, 0.2]);
        assert_eq!(
            m_x.domain_labels(),
            vec![
                labels.domain("air").unwrap(),
                labels.domain("core").unwrap()
            ]
        );
    }

    #[test]
    fn sec22_extrusion_budget_rejects_overflow_and_cap() {
        assert_eq!(MAX_EXTRUSION_TETS, 60_000_000);
        assert_eq!(
            checked_extrusion_counts(100, 60, 10, MAX_EXTRUSION_TETS).unwrap(),
            3000
        );

        let err_cap =
            checked_extrusion_counts(2_000_000, 1_000_000, 11, MAX_EXTRUSION_TETS).unwrap_err();
        assert!(err_cap.contains("MAX_EXTRUSION_TETS"), "got: {err_cap}");

        // 64-bit wrapping values like usize::MAX / 2 must be caught via u128/checked_mul before allocating.
        let err_wrap =
            checked_extrusion_counts(usize::MAX / 2, 10, 4, MAX_EXTRUSION_TETS).unwrap_err();
        assert!(
            err_wrap.contains("overflow") || err_wrap.contains("exceed"),
            "got: {err_wrap}"
        );
    }

    #[test]
    fn sweep_model_3d_curved_periodic_rod_preserves_curved_edges_and_twins() {
        use std::collections::BTreeMap;
        let mut m = geom::model::Model::new_3d();
        let a = 1.0;
        let bx = m.box_("air", (0.0, -0.2, 0.0), (a, 0.2, a));
        let rod_profile = m.circle("rod_profile", (0.5 * a, 0.5 * a), 0.25);
        let cyl = m.extrude_along("rod", geom::model::Axis::Y, rod_profile, -0.2, 0.2);
        m.overlay(&[("air", bx), ("rod", cyl)]);
        m.periodic(
            "px",
            geom::select::Selector::parse("plane(x = 0)").unwrap(),
            geom::select::Selector::parse("plane(x = 1)").unwrap(),
            (a, 0.0, 0.0),
        );
        m.periodic(
            "pz",
            geom::select::Selector::parse("plane(z = 0)").unwrap(),
            geom::select::Selector::parse("plane(z = 1)").unwrap(),
            (0.0, 0.0, a),
        );

        let ev = geom::eval::Evaluator::new()
            .eval(&m.list, geom::eval::Tier::Complex)
            .unwrap();
        let labels = geom::labels::compile(&ev).unwrap();
        let sizes = crate::meshing::geomdrive3::Sizes3::default();
        let layers = vec![(
            Layer {
                thickness: 0.4,
                n: 2,
                domain_offset: 0,
                fill: None,
            },
            BTreeMap::new(),
        )];
        let mesh = sweep_model_3d_axis_with_curved(
            &ev,
            &labels,
            0.16,
            None,
            25.0,
            &sizes,
            &layers,
            geom::model::Axis::Y,
            true,
        )
        .unwrap();
        assert!(
            mesh.has_curved(),
            "expected curved mid-edge nodes on swept curved rod"
        );
        let cs = crate::meshing::request::CurvedSummary::from_mesh(&mesh)
            .expect("CurvedSummary present on swept curved rod");
        assert!(cs.edges > 0 && cs.cells > 0);
        assert!(
            cs.min_scaled_jacobian >= crate::meshing::curve3::MIN_SCALED_JACOBIAN,
            "min_scaled_jacobian {} below threshold",
            cs.min_scaled_jacobian
        );
    }

    #[test]
    fn g7_2_mesh_chains_periodic_mirror_convergence_splits_paired_constraint_edges() {
        use crate::periodic::match_vertices;
        use crate::props::Periodic;

        // `part = 0` (`x = 0`) starts unsplit with 2 endpoints, while `part = 1` (`x = 1`) carries
        // 3 interior split vertices; `periodic_edges` mirrors all 3 splits onto `x = 0` and splits
        // its constraint segments so `match_vertices` succeeds with 5 bijective vertex pairs.
        let chains = vec![
            Chain {
                pts: vec![[0.0, 0.0], [0.0, 1.0]],
                label: 1,
                part: 0,
            },
            Chain {
                pts: vec![
                    [1.0, 0.0],
                    [1.0, 0.17],
                    [1.0, 0.43],
                    [1.0, 0.79],
                    [1.0, 1.0],
                ],
                label: 2,
                part: 1,
            },
            Chain {
                pts: vec![[0.0, 0.0], [1.0, 0.0]],
                label: 3,
                part: 2,
            },
            Chain {
                pts: vec![[0.0, 1.0], [1.0, 1.0]],
                label: 4,
                part: 3,
            },
        ];
        let mp = MeshParams {
            h: 0.5,
            h_fine_min: 0.5,
            min_angle_deg: 25.0,
            lo: [0.0, 0.0],
            hi: [1.0, 1.0],
            max_steiner_multiplier: None,
            strict_mesh: true,
            max_cells: None,
            periodic_edges: vec![PeriodicEdge2 {
                src_part: 0,
                dst_part: 1,
                shift: [1.0, 0.0],
            }],
            sheet_labels: HashSet::new(),
        };
        let (m, rep) = mesh_chains(&chains, &[], &mp, &|p| {
            (p[0] > 0.0 && p[0] < 1.0 && p[1] > 0.0 && p[1] < 1.0).then_some(1)
        })
        .unwrap();
        assert!(rep.warnings.is_empty(), "{:?}", rep.warnings);
        m.check().unwrap();
        let matched = match_vertices(
            &m,
            &Periodic {
                source: vec![1],
                dest: vec![2],
                phase: 0.0,
            },
        )
        .unwrap();
        assert_eq!(
            matched.map.len(),
            5,
            "all 3 split vertices must mirror onto x = 0"
        );
    }
}
