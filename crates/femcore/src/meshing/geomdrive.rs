//! From a `geom` model to a mesh and to the integers the solvers take, in the wafer frame throughout: x lateral, y the direction of
//! propagation, z the surface normal. A 2D model is the x-z cross-section and its mesh has the columns `(x, z)`; a 3D model is
//! meshed in the same axes. Nothing is converted on the way.
//!
//! The geometry is exact (lines, circles, ellipses); the mesh is made from it:
//!
//! * every `geom` edge is cut into chords once (by chord deviation and by the local element size) and both neighbouring regions use the
//!   same points, so the triangulation conforms without any repair step;
//! * the element size of a region is the global size, lowered by the `Size` rules of the model and, in an absorbing layer, by its number
//!   of layers; an edge takes the finer of its two neighbours;
//! * cells and boundary facets carry the integers of the model's `LabelMap` (domain = region in overlay order, boundary = one per edge or
//!   the pinned integer), so names, selectors and the solver see the same labels.
//!
//! Problems are written with names: `MeshedGeom::domains("sapphire*")` is the region and its absorbing pieces, `boundary("rib|air")` the
//! labels of an interface, `pml_materials` the stretching of every absorbing piece from the data of the `Pml` feature.

use crate::mesh::{Mesh, SimplexMesh};
use crate::meshing::mesher::{mesh_chains, Chain, Fill, MeshParams, PeriodicEdge2};
use crate::props::{Pml, PmlCoord, PmlDir};
use geom::eval::{Evaluated, Tier};
use geom::labels::LabelMap;
use geom::model::{FeatureList, PmlCoordKind, PmlGrowMode, PmlRole, RegionKind};
use geom::query::DiscretizeOpts;
use geom::select::{EntityKind, Selector};
use std::collections::BTreeMap;

/// Sizes of a mesh made from a model.
#[derive(Clone, Debug, PartialEq)]
pub struct GeomMeshOpts {
    /// global element size
    pub h: f64,
    /// largest distance of a chord from its curve (default `h / 50`)
    pub max_dev: Option<f64>,
    pub min_angle_deg: f64,
    /// 3D: give the cells on a curved surface quadratic (isoparametric) geometry (ADR 82). Off by default: straight-sided cells (ADR 18).
    pub curved: bool,
    /// Optional high-order geometric polynomial order (`p >= 3` up to `MAX_HP_ORDER = 8`); `None` or `<= 2` uses legacy quadratic curving when `curved = true`.
    pub geom_order: Option<u8>,
    /// 3D sheet mesher: automatic coplanar gap proximity sizing (`d_gap / gap_cells`); off by default (`None`).
    pub gap_cells: Option<f64>,
    /// 3D sheet mesher: conforming pure-tetrahedral vertical coarsening away from sheet planes; off by default (`false`).
    pub z_coarsen: bool,
    /// Maximum number of cells allowed before aborting meshing; off by default (`None`).
    pub max_cells: Option<usize>,
    /// 3D sheet mesher: floor on initial vertical z-slab thickness near sheet planes (m); off by default (`None`).
    pub dz_min: Option<f64>,
    /// 3D sheet mesher: maximum total number of horizontal z-slabs across active stack layers; off by default (`None`).
    pub max_z_slabs: Option<usize>,
    /// 3D sheet mesher: geometric growth ratio for z-slab thickness away from sheet planes (default `1.35` when `None`).
    pub z_growth_ratio: Option<f64>,
    /// 2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial vertices; off by default (`None`).
    pub max_steiner_multiplier: Option<usize>,
    /// Fail meshing if 2D Ruppert refinement terminates early or drops unhealed collinear sliver triangles; on by default (`true`).
    pub strict_mesh: bool,
    /// 3D sheet mesher: edge singularity enrichment (`"none"` or `"quarter_point"`); off by default (`None`).
    pub singular_edges: Option<String>,
    /// 3D sheet mesher: Barsoum quarter-point mid-edge parameter `xi_QP` in `[0.25, 0.50]`; default `0.25` when `None`.
    pub quarter_point_xi: Option<f64>,
    /// 3D sheet mesher: Morrison-Lewis / Babuska radical corner grading at sharp sheet corners; off by default (`false`).
    pub corner_grading: bool,
    /// 3D boundary-layer prism inflation: number of layers (>= 1) on exterior walls; off by default (`None`).
    pub boundary_layers: Option<usize>,
    /// 3D boundary-layer prism inflation: first layer thickness in metres (> 0); off by default (`None`).
    pub first_layer: Option<f64>,
    /// 3D boundary-layer prism inflation: geometric growth ratio (>= 1.0, default `1.2`); off by default (`None`).
    pub growth_ratio: Option<f64>,
}

impl GeomMeshOpts {
    pub fn new(h: f64) -> Self {
        GeomMeshOpts {
            h,
            max_dev: None,
            min_angle_deg: 25.0,
            curved: false,
            geom_order: None,
            gap_cells: None,
            z_coarsen: false,
            max_cells: None,
            dz_min: None,
            max_z_slabs: None,
            z_growth_ratio: None,
            max_steiner_multiplier: None,
            strict_mesh: true,
            singular_edges: None,
            quarter_point_xi: None,
            corner_grading: false,
            boundary_layers: None,
            first_layer: None,
            growth_ratio: None,
        }
    }
}

/// A meshed model: the mesh, the uncut mixed-cell exchange mesh (when present), the compiled names,
/// and the evaluation they came from.
#[derive(Clone)]
pub struct MeshedGeom {
    pub mesh: SimplexMesh,
    /// Uncut mixed-cell `Mesh` (`CellMesh<2>` or `CellMesh<3>`) preserving `Quad`, `Prism`, and `Hex`
    /// absorbing-layer elements without eager simplex splitting.
    pub cells: Option<Mesh>,
    pub labels: LabelMap,
    /// shared, so that a cached mesh can be handed out many times without copying the evaluation
    pub eval: std::sync::Arc<Evaluated>,
    /// diagnostics and non-fatal warnings emitted during meshing (e.g. Ruppert vertex cap or sliver audit)
    pub warnings: Vec<String>,
}

impl MeshedGeom {
    /// Returns the uncut mixed-cell exchange [`Mesh`] (`CellMesh<2>` or `CellMesh<3>`) when available,
    /// falling back to [`Mesh::from_solver_mesh`] on `self.mesh` otherwise.
    pub fn into_exchange_mesh(&self) -> Result<Mesh, String> {
        match &self.cells {
            Some(m) => Ok(m.clone()),
            None => Mesh::from_solver_mesh(&self.mesh),
        }
    }

    /// The native mixed discretisation view of this meshed model (without splitting any non-simplex cells).
    pub fn discretise_mixed(&self) -> Result<crate::mesh::MixedDiscretisation, String> {
        match &self.cells {
            Some(m) => m.discretise_mixed(),
            None => crate::mesh::MixedDiscretisation::from_simplex_mesh(&self.mesh),
        }
    }

    /// The domain label of a region.
    pub fn domain(&self, region: &str) -> Option<i32> {
        self.labels.domain(region)
    }

    /// Domain labels of regions by name. A list is comma separated; `"sapphire*"` is `sapphire` and every region whose name starts with
    /// `sapphire.` (its absorbing pieces). Unknown names give nothing.
    pub fn domains(&self, pattern: &str) -> Vec<i32> {
        let mut v: Vec<i32> = vec![];
        for item in pattern.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            match item.strip_suffix('*') {
                Some(base) => v.extend(
                    self.labels
                        .domains
                        .iter()
                        .filter(|d| {
                            d.name == base
                                || d.name
                                    .strip_prefix(base)
                                    .is_some_and(|r| r.starts_with('.'))
                        })
                        .map(|d| d.id),
                ),
                None => v.extend(self.labels.domain(item)),
            }
        }
        v.sort_unstable();
        v.dedup();
        v
    }

    /// Boundary labels by name (`"rib.top"`, `"air|rib"`; a face split into pieces has several) or tag/group.
    pub fn boundary(&self, name: &str) -> Vec<i32> {
        self.labels.boundary(name)
    }

    /// Boundary labels of whatever a selector text picks (`"outer & plane(z = -3e-6)"`).
    pub fn select(&self, selector: &str) -> Result<Vec<i32>, String> {
        select_labels(&self.eval, &self.labels, selector)
    }

    /// The absorbing layers of the model as solver stretching, keyed by domain: `strength` is the imaginary stretch at the outer edge, the
    /// `grading` of the `Pml` feature is strictly the order of the polynomial profile (decoupled from geometric `layer_grading`), and
    /// `coord` / `bounds` carry exact `Cartesian`, `Cylindrical`, or `Spherical` geometry in wafer coordinates.
    pub fn pml_materials(&self, strength: f64) -> BTreeMap<i32, Pml> {
        let dir = |s: i8| match s {
            0 => PmlDir::Off,
            s if s < 0 => PmlDir::Minus,
            _ => PmlDir::Plus,
        };
        self.eval
            .pml_regions()
            .iter()
            .map(|p| {
                let d = self.labels.domains[p.region as usize].id;
                // a 2D mesh is the x-z plane: the layers are written along x and z (y is out of the plane)
                let (x, y, z) = if self.mesh.dim == 2 {
                    (dir(p.sides[0]), PmlDir::Off, dir(p.sides[2]))
                } else {
                    (dir(p.sides[0]), dir(p.sides[1]), dir(p.sides[2]))
                };
                let (coord, bounds) = match p.coord {
                    PmlCoordKind::Spherical => (
                        PmlCoord::Spherical {
                            center: p.center,
                            r_in: p.r_in,
                            thickness: p.thickness,
                        },
                        None,
                    ),
                    PmlCoordKind::Cylindrical if p.r_in > 0.0 => {
                        let ax_len =
                            (p.axis[0] * p.axis[0] + p.axis[1] * p.axis[1] + p.axis[2] * p.axis[2])
                                .sqrt();
                        let a_hat = if ax_len > 1e-30 {
                            [p.axis[0] / ax_len, p.axis[1] / ax_len, p.axis[2] / ax_len]
                        } else if self.mesh.dim == 2 {
                            [0.0, 1.0, 0.0]
                        } else {
                            [0.0, 0.0, 1.0]
                        };
                        let c_dot_a = p.center[0] * a_hat[0]
                            + p.center[1] * a_hat[1]
                            + p.center[2] * a_hat[2];
                        let s_dot = p.sides[0] as f64 * a_hat[0]
                            + p.sides[1] as f64 * a_hat[1]
                            + p.sides[2] as f64 * a_hat[2];
                        let radial_on =
                            matches!(p.role, PmlRole::RadialShell | PmlRole::CornerAnnulus);
                        let axial = if matches!(p.role, PmlRole::EndCap | PmlRole::CornerAnnulus) {
                            if s_dot < -0.5 {
                                PmlDir::Minus
                            } else if s_dot > 0.5 {
                                PmlDir::Plus
                            } else {
                                PmlDir::Off
                            }
                        } else {
                            PmlDir::Off
                        };
                        let z_in = match axial {
                            PmlDir::Plus => p.z_range[1] - c_dot_a,
                            PmlDir::Minus => p.z_range[0] - c_dot_a,
                            PmlDir::Off => 0.0,
                        };
                        let r_thickness = if radial_on { p.thickness } else { 0.0 };
                        let z_thickness = if axial != PmlDir::Off {
                            p.thickness
                        } else {
                            0.0
                        };
                        (
                            PmlCoord::Cylindrical {
                                center: p.center,
                                axis: a_hat,
                                r_in: p.r_in,
                                r_thickness,
                                radial_on,
                                axial,
                                z_in,
                                z_thickness,
                            },
                            None,
                        )
                    }
                    _ => {
                        let reg_bb = self.eval.regions()[p.region as usize].bbox;
                        let mut lo = reg_bb.lo;
                        let mut hi = reg_bb.hi;
                        for a in 0..3 {
                            if p.sides[a] < 0
                                && (p.mode == PmlGrowMode::Outward
                                    || ((reg_bb.hi[a] - reg_bb.lo[a]) - p.thickness).abs()
                                        <= 1e-5 * p.thickness)
                            {
                                lo[a] = p.window.lo[a] - p.thickness;
                                hi[a] = p.window.lo[a];
                            } else if p.sides[a] > 0
                                && (p.mode == PmlGrowMode::Outward
                                    || ((reg_bb.hi[a] - reg_bb.lo[a]) - p.thickness).abs()
                                        <= 1e-5 * p.thickness)
                            {
                                lo[a] = p.window.hi[a];
                                hi[a] = p.window.hi[a] + p.thickness;
                            }
                        }
                        (PmlCoord::Cartesian, Some((lo, hi)))
                    }
                };
                (
                    d,
                    Pml {
                        x,
                        y,
                        z,
                        strength,
                        order: p.grading,
                        re: 1.0,
                        coord,
                        bounds,
                        ..Default::default()
                    },
                )
            })
            .collect()
    }
}

/// Evaluates a feature list to the tier the mesher needs.
pub fn evaluate(list: &FeatureList) -> Result<Evaluated, String> {
    let empty = BTreeMap::new();
    evaluate_with_assets(list, &empty)
}

/// Evaluates a feature list to `Tier::Complex`, resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn evaluate_with_assets(
    list: &FeatureList,
    plc_assets: &BTreeMap<String, geom::surface3::TaggedPlc>,
) -> Result<Evaluated, String> {
    geom::eval::Evaluator::new()
        .eval_with_assets(list, Tier::Complex, plc_assets)
        .map_err(|e| e.to_string())
}

/// The element sizes a model asks for: per region (the global size, the `Size` rules on regions, and thickness / layers in an absorbing
/// piece) and per edge (a `Size` rule on edges). Shared by the simple mesher and by the adaptive one, which starts from the same sizes.
pub(crate) struct SizeMap {
    pub region_h: Vec<f64>,
    pub edge_rule: Vec<Option<f64>>,
}

pub(crate) fn size_map_with_skip(ev: &Evaluated, h: f64, skip: &[bool]) -> SizeMap {
    let mut region_h = vec![h; ev.regions().len()];
    for p in ev.pml_regions() {
        if !skip.get(p.region as usize).copied().unwrap_or(false) {
            region_h[p.region as usize] = region_h[p.region as usize].min(p.thickness / p.layers);
        }
    }
    let two_d = ev.complex().dim == 2;
    let mut edge_rule: Vec<Option<f64>> = vec![None; ev.edges().len()];
    for rule in ev.size_rules() {
        if rule.region_box.is_some() {
            continue;
        }
        match rule.entities.kind {
            EntityKind::Regions => {
                for &r in &rule.entities.ids {
                    let ri = r as usize;
                    if let Some(rh) = rule.h {
                        region_h[ri] = region_h[ri].min(rh);
                    }
                    if two_d {
                        if let Some(ml) = rule.min_layers.filter(|&m| m.is_finite() && m >= 1.0) {
                            let reg = &ev.regions()[ri];
                            // 2D cross-sections lie in (x, z); never use y span (`hi[1] - lo[1] == 0`).
                            let dx = (reg.bbox.hi[0] - reg.bbox.lo[0]).abs();
                            let dz = (reg.bbox.hi[2] - reg.bbox.lo[2]).abs();
                            let t_box = dx.min(dz);
                            let perim: f64 = reg
                                .loops
                                .iter()
                                .flat_map(|&li| &ev.complex().loops[li as usize].edges)
                                .map(|&(ei, _)| ev.edges()[ei as usize].length)
                                .sum();
                            let t_hyd = if perim > 0.0 && reg.measure > 0.0 {
                                2.0 * reg.measure / perim
                            } else {
                                0.0
                            };
                            let thickness = if t_hyd > 0.0 && t_box > 0.0 {
                                t_hyd.min(t_box)
                            } else {
                                t_box.max(t_hyd)
                            };
                            if thickness.is_finite() && thickness > 0.0 {
                                region_h[ri] = region_h[ri].min(thickness / ml);
                            }
                        }
                    }
                }
            }
            EntityKind::Edges => {
                if let Some(rh) = rule.h {
                    for &e in &rule.entities.ids {
                        edge_rule[e as usize] =
                            Some(edge_rule[e as usize].map_or(rh, |x| x.min(rh)));
                    }
                }
            }
            _ => {}
        }
    }
    SizeMap {
        region_h,
        edge_rule,
    }
}

/// Meshes a 2D model (the x-z cross-section) with triangles.
pub fn mesh_geom_2d(ev: Evaluated, opts: &GeomMeshOpts) -> Result<MeshedGeom, String> {
    mesh_geom_2d_with_skip(ev, opts, &[])
}

/// Maximum circular arc angle per curved element when `curved && geom_order >= 3` (45° = 8 cells per circle).
pub(crate) const CURVED_HO_MAX_ARC_RAD: f64 = std::f64::consts::FRAC_PI_4;

/// True when high-order curving (`curved && geom_order >= 3`) is active.
#[inline]
pub(crate) fn is_curved_ho(opts: &GeomMeshOpts) -> bool {
    opts.curved && opts.geom_order.is_some_and(|g| g >= 3)
}

/// Chord length upper bound corresponding to a 45° arc (`2 * R * sin(pi / 8)`).
#[inline]
pub(crate) fn curved_ho_chord_cap(r: f64) -> f64 {
    2.0 * r * (std::f64::consts::PI / 8.0).sin()
}

/// Discretizes parameter interval `[t0, t1]` of `c` with chord length `<= max_len` and curve deviation `<= max_dev`,
/// returning points in 2D via `to2`. When `curved_45deg` is true, circular arcs use at least 1 segment per 45°.
fn discretize_curve_interval_2d(
    c: &geom::curve::Curve,
    t0: f64,
    t1: f64,
    max_len: f64,
    max_dev: f64,
    curved_45deg: bool,
    mut to2: impl FnMut([f64; 3]) -> [f64; 2],
) -> Vec<[f64; 2]> {
    let sweep = t1 - t0;
    let len_est = match c {
        geom::curve::Curve::Line { .. } => {
            let p0 = c.eval(t0);
            let p1 = c.eval(t1);
            (p1[0] - p0[0]).hypot(p1[1] - p0[1])
        }
        geom::curve::Curve::Circle { r, .. } => r * sweep.abs(),
        _ => {
            let mut acc = 0.0;
            let mut prev = c.eval(t0);
            for k in 1..=8 {
                let cur = c.eval(t0 + sweep * (k as f64) / 8.0);
                acc += (cur[0] - prev[0]).hypot(cur[1] - prev[1]);
                prev = cur;
            }
            acc
        }
    };
    let mut n = (len_est / max_len.max(1e-30)).ceil().max(1.0) as usize;
    match c {
        geom::curve::Curve::Line { .. } => {}
        geom::curve::Curve::Circle { r, .. } => {
            let half = (1.0 - max_dev / r.max(1e-30)).clamp(-1.0, 1.0).acos();
            let arc_cap = if curved_45deg {
                CURVED_HO_MAX_ARC_RAD
            } else {
                std::f64::consts::FRAC_PI_2
            };
            n = n
                .max((sweep.abs() / (2.0 * half).max(1e-3)).ceil() as usize)
                .max((sweep.abs() / arc_cap).ceil() as usize);
        }
        geom::curve::Curve::Ellipse { .. } => {
            n = n.max((sweep.abs() / (std::f64::consts::PI / 8.0)).ceil() as usize)
        }
        geom::curve::Curve::QuadraticBezier { .. } | geom::curve::Curve::CubicBezier { .. } => {
            n = n.max(8)
        }
    }
    let mut ts: Vec<f64> = (0..=n).map(|k| t0 + sweep * k as f64 / n as f64).collect();
    if matches!(
        c,
        geom::curve::Curve::Ellipse { .. }
            | geom::curve::Curve::QuadraticBezier { .. }
            | geom::curve::Curve::CubicBezier { .. }
    ) {
        let mut k = 0;
        while k + 1 < ts.len() && ts.len() < 100_000 {
            let ta = ts[k];
            let tb = ts[k + 1];
            let pa = c.eval(ta);
            let pb = c.eval(tb);
            let pm = c.eval(0.5 * (ta + tb));
            let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
            let dev = (pm[0] - mid[0]).hypot(pm[1] - mid[1]);
            let chord = (pb[0] - pa[0]).hypot(pb[1] - pa[1]);
            if dev > max_dev || chord > max_len {
                ts.insert(k + 1, 0.5 * (ta + tb));
            } else {
                k += 1;
            }
        }
    }
    let last = ts.len() - 1;
    ts.iter()
        .enumerate()
        .map(|(k, &t)| {
            let p = c.eval(if k == last { t1 } else { t });
            to2([p[0], p[1], 0.0])
        })
        .collect()
}

pub(crate) struct PeriodicFrame2d {
    pub vert_to2: fn([f64; 3]) -> [f64; 2],
    pub curve_to2: fn(&geom::complex::Complex, [f64; 3]) -> [f64; 2],
    pub from2: fn(&geom::complex::Complex, [f64; 2]) -> [f64; 2],
}

/// Synchronizes edge sizes, corner positions, and sample points across periodic edge pairs (both
/// symmetric 1-to-1 split walls and asymmetrically split congruent walls) for any 2D `geom::complex::Complex`.
pub(crate) struct SynchronizedPeriodicChains2d {
    pub(crate) chains: Vec<Option<Vec<[f64; 2]>>>,
    pub(crate) periodic_copy: Vec<Option<(usize, [f64; 2])>>,
}

pub(crate) fn synchronize_periodic_chains_2d(
    cx: &geom::complex::Complex,
    frame: PeriodicFrame2d,
    pair_sets: &[(Vec<u32>, Vec<u32>, [f64; 2])],
    edge_h: &mut [Option<f64>],
    max_dev: f64,
    b_extent: f64,
    curved_45deg: bool,
) -> SynchronizedPeriodicChains2d {
    let PeriodicFrame2d {
        vert_to2,
        curve_to2,
        from2,
    } = frame;
    let ne = cx.edges.len();
    let nv = cx.vertices.len();
    let match_tol = 1e-4 * b_extent.max(f64::MIN_POSITIVE);
    let dist2 = |a: [f64; 2], b: [f64; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);

    let orig_vert_pos: Vec<[f64; 2]> = cx.vertices.iter().map(|v| vert_to2(v.p)).collect();
    let mid2 = |ei: u32| -> [f64; 2] {
        let ed = &cx.edges[ei as usize];
        curve_to2(cx, cx.edge_point(ei, 0.5 * (ed.t0 + ed.t1)))
    };

    // Pass 1: Bijective 1-to-1 matching by world-frame midpoint AND endpoints (fixes `BUG-OMC-1` z-zeroing + duplicate matches).
    let mut periodic_copy: Vec<Option<(usize, [f64; 2])>> = vec![None; ne];
    let mut pair_matched_a: Vec<Vec<bool>> = vec![Vec::new(); pair_sets.len()];
    for (pi, (a_ids, b_ids, t2_ref)) in pair_sets.iter().enumerate() {
        let t2 = *t2_ref;
        let mut used_a = vec![false; ne];
        for &eb in b_ids {
            let eb_u = eb as usize;
            if eb_u >= ne || edge_h[eb_u].is_none() || periodic_copy[eb_u].is_some() {
                continue;
            }
            let ed_b = &cx.edges[eb_u];
            let pb0 = orig_vert_pos[ed_b.v0 as usize];
            let pb1 = orig_vert_pos[ed_b.v1 as usize];
            let mb = mid2(eb);
            let mut best: Option<(f64, usize)> = None;
            for &ea in a_ids {
                let ea_u = ea as usize;
                if ea_u >= ne || edge_h[ea_u].is_none() || ea_u == eb_u || used_a[ea_u] {
                    continue;
                }
                let ed_a = &cx.edges[ea_u];
                let pa0 = orig_vert_pos[ed_a.v0 as usize];
                let pa1 = orig_vert_pos[ed_a.v1 as usize];
                let ma = mid2(ea);
                let d_mid = dist2(mb, [ma[0] + t2[0], ma[1] + t2[1]]);
                if d_mid > match_tol {
                    continue;
                }
                let d_fwd = dist2(pb0, [pa0[0] + t2[0], pa0[1] + t2[1]])
                    .max(dist2(pb1, [pa1[0] + t2[0], pa1[1] + t2[1]]));
                let d_rev = dist2(pb0, [pa1[0] + t2[0], pa1[1] + t2[1]])
                    .max(dist2(pb1, [pa0[0] + t2[0], pa0[1] + t2[1]]));
                let d_end = d_fwd.min(d_rev);
                if d_end <= 2.0 * match_tol {
                    let score = d_mid + d_end;
                    if best.is_none_or(|(bs, be)| {
                        score.total_cmp(&bs).then_with(|| ea_u.cmp(&be)) == std::cmp::Ordering::Less
                    }) {
                        best = Some((score, ea_u));
                    }
                }
            }
            if let Some((_, ea_u)) = best {
                periodic_copy[eb_u] = Some((ea_u, t2));
                used_a[ea_u] = true;
            }
        }
        pair_matched_a[pi] = used_a;
    }

    // Detect any periodic pairs with unmatched active edges (asymmetrically split periodic walls).
    let mut is_asym_edge = vec![false; ne];
    let mut asym_pairs: Vec<usize> = Vec::new();
    for (pi, (a_ids, b_ids, _)) in pair_sets.iter().enumerate() {
        let has_unmatched_b = b_ids.iter().any(|&eb| {
            (eb as usize) < ne
                && edge_h[eb as usize].is_some()
                && periodic_copy[eb as usize].is_none()
        });
        let has_unmatched_a = a_ids.iter().any(|&ea| {
            (ea as usize) < ne && edge_h[ea as usize].is_some() && !pair_matched_a[pi][ea as usize]
        });
        if has_unmatched_b || has_unmatched_a {
            asym_pairs.push(pi);
            for &e in a_ids.iter().chain(b_ids.iter()) {
                let eu = e as usize;
                if eu < ne && edge_h[eu].is_some() {
                    is_asym_edge[eu] = true;
                    // Handle the whole pair symmetrically via Pass 2 so sub-intervals agree everywhere.
                    periodic_copy[eu] = None;
                }
            }
        }
    }

    // Resolve transitive periodic edge chains for 1-to-1 pairs and synchronize `edge_h`.
    for i in 0..ne {
        if periodic_copy[i].is_none() {
            continue;
        }
        let mut root = i;
        let mut acc = [0.0f64; 2];
        let mut hops = 0usize;
        while let Some((src, sh)) = periodic_copy[root] {
            if src == i || hops > ne {
                periodic_copy[i] = None;
                root = i;
                break;
            }
            acc[0] += sh[0];
            acc[1] += sh[1];
            root = src;
            hops += 1;
        }
        if root != i {
            periodic_copy[i] = Some((root, acc));
            if let (Some(hr), Some(hi)) = (edge_h[root], edge_h[i]) {
                let h_sync = hr.min(hi);
                edge_h[root] = Some(h_sync);
                edge_h[i] = Some(h_sync);
            }
        }
    }
    for i in 0..ne {
        if let Some((root, _)) = periodic_copy[i] {
            edge_h[i] = edge_h[root];
        }
    }

    // Synchronize `edge_h` across overlapping segments of asymmetric periodic pairs.
    let point_on_edge = |ei: u32, q2: [f64; 2]| -> Option<(f64, [f64; 2])> {
        let (t, qc_cx) = cx.edge_closest(ei, from2(cx, q2));
        let qc = curve_to2(cx, [qc_cx[0], qc_cx[1], 0.0]);
        if dist2(qc, q2) <= match_tol {
            Some((t, qc))
        } else {
            None
        }
    };
    for &pi in &asym_pairs {
        let (a_ids, b_ids, t2) = &pair_sets[pi];
        let t2 = *t2;
        for &ea in a_ids {
            let ea_u = ea as usize;
            let Some(ha) = edge_h[ea_u] else { continue };
            let ma = mid2(ea);
            let ma_shifted = [ma[0] + t2[0], ma[1] + t2[1]];
            for &eb in b_ids {
                let eb_u = eb as usize;
                let Some(hb) = edge_h[eb_u] else { continue };
                let mb = mid2(eb);
                let mb_back = [mb[0] - t2[0], mb[1] - t2[1]];
                if point_on_edge(eb, ma_shifted).is_some() || point_on_edge(ea, mb_back).is_some() {
                    let hs = ha.min(hb);
                    edge_h[ea_u] = Some(hs);
                    edge_h[eb_u] = Some(hs);
                }
            }
        }
    }

    // Canonicalize periodic corner vertex positions (`BUG-OMC-1`).
    let mut vert_pos = orig_vert_pos.clone();
    let has_any_periodic = periodic_copy.iter().any(|x| x.is_some()) || !asym_pairs.is_empty();
    if has_any_periodic {
        let mut adj: Vec<Vec<(usize, [f64; 2])>> = vec![Vec::new(); nv];
        let mut is_child_vert = vec![false; nv];
        for (i, ed) in cx.edges.iter().enumerate() {
            let Some((src_e, t2)) = periodic_copy[i] else {
                continue;
            };
            let src_ed = &cx.edges[src_e];
            let (a0, a1) = (src_ed.v0 as usize, src_ed.v1 as usize);
            let (b0, b1) = (ed.v0 as usize, ed.v1 as usize);
            let (pa0, pa1) = (orig_vert_pos[a0], orig_vert_pos[a1]);
            let (pb0, pb1) = (orig_vert_pos[b0], orig_vert_pos[b1]);
            let d_fwd = dist2(pb0, [pa0[0] + t2[0], pa0[1] + t2[1]])
                + dist2(pb1, [pa1[0] + t2[0], pa1[1] + t2[1]]);
            let d_rev = dist2(pb0, [pa1[0] + t2[0], pa1[1] + t2[1]])
                + dist2(pb1, [pa0[0] + t2[0], pa0[1] + t2[1]]);
            let pairs = if d_rev < d_fwd {
                [(a1, b0), (a0, b1)]
            } else {
                [(a0, b0), (a1, b1)]
            };
            for (av, bv) in pairs {
                if av != bv {
                    let pa = orig_vert_pos[av];
                    let pb = orig_vert_pos[bv];
                    if dist2(pb, [pa[0] + t2[0], pa[1] + t2[1]]) <= match_tol {
                        adj[av].push((bv, t2));
                        adj[bv].push((av, [-t2[0], -t2[1]]));
                        is_child_vert[bv] = true;
                    }
                }
            }
        }
        // Also link endpoint pairs from asymmetric periodic walls.
        for &pi in &asym_pairs {
            let (a_ids, b_ids, t2) = &pair_sets[pi];
            let t2 = *t2;
            let mut a_verts = Vec::new();
            for &ea in a_ids {
                if let Some(ed) = cx.edges.get(ea as usize) {
                    if edge_h[ea as usize].is_some() {
                        a_verts.push(ed.v0 as usize);
                        a_verts.push(ed.v1 as usize);
                    }
                }
            }
            let mut b_verts = Vec::new();
            for &eb in b_ids {
                if let Some(ed) = cx.edges.get(eb as usize) {
                    if edge_h[eb as usize].is_some() {
                        b_verts.push(ed.v0 as usize);
                        b_verts.push(ed.v1 as usize);
                    }
                }
            }
            a_verts.sort_unstable();
            a_verts.dedup();
            b_verts.sort_unstable();
            b_verts.dedup();
            for &av in &a_verts {
                let pa = orig_vert_pos[av];
                let shifted = [pa[0] + t2[0], pa[1] + t2[1]];
                for &bv in &b_verts {
                    if av != bv && dist2(orig_vert_pos[bv], shifted) <= match_tol {
                        adj[av].push((bv, t2));
                        adj[bv].push((av, [-t2[0], -t2[1]]));
                        is_child_vert[bv] = true;
                    }
                }
            }
        }
        for list in &mut adj {
            list.sort_by_key(|&(v, _)| v);
            list.dedup_by_key(|&mut (v, _)| v);
        }
        let mut visited = vec![false; nv];
        for start in 0..nv {
            if visited[start] || adj[start].is_empty() {
                continue;
            }
            let mut comp = vec![start];
            visited[start] = true;
            let mut head = 0;
            while head < comp.len() {
                let u = comp[head];
                head += 1;
                for &(w, _) in &adj[u] {
                    if !visited[w] {
                        visited[w] = true;
                        comp.push(w);
                    }
                }
            }
            comp.sort_unstable();
            let root = comp
                .iter()
                .copied()
                .find(|&v| !is_child_vert[v])
                .unwrap_or(comp[0]);
            let mut dist_done = vec![false; nv];
            let mut acc_shift = vec![[0.0f64; 2]; nv];
            let mut queue = std::collections::VecDeque::new();
            dist_done[root] = true;
            queue.push_back(root);
            while let Some(u) = queue.pop_front() {
                let su = acc_shift[u];
                for &(w, sh) in &adj[u] {
                    if !dist_done[w] {
                        dist_done[w] = true;
                        let sw = [su[0] + sh[0], su[1] + sh[1]];
                        acc_shift[w] = sw;
                        vert_pos[w] = [
                            orig_vert_pos[root][0] + sw[0],
                            orig_vert_pos[root][1] + sw[1],
                        ];
                        queue.push_back(w);
                    }
                }
            }
        }
    }

    let arc_cap = if curved_45deg {
        CURVED_HO_MAX_ARC_RAD
    } else {
        std::f64::consts::FRAC_PI_2
    };
    let mut chain_pts_by_edge: Vec<Option<Vec<[f64; 2]>>> = vec![None; ne];
    for (i, ed) in cx.edges.iter().enumerate() {
        if periodic_copy[i].is_some() || is_asym_edge[i] {
            continue;
        }
        let Some(h) = edge_h[i] else { continue };
        let mut pts: Vec<[f64; 2]> = cx
            .discretize_edge_with_max_arc(
                i as u32,
                DiscretizeOpts {
                    max_dev,
                    max_len: h,
                },
                arc_cap,
            )
            .into_iter()
            .map(|(_, p)| curve_to2(cx, p))
            .collect();
        let last = pts.len() - 1;
        pts[0] = vert_pos[ed.v0 as usize];
        pts[last] = vert_pos[ed.v1 as usize];
        chain_pts_by_edge[i] = Some(pts);
    }

    // Discretize asymmetrically split periodic pairs by partitioning both sides at the union of all projected vertices.
    for &pi in &asym_pairs {
        let (a_ids, b_ids, t2) = &pair_sets[pi];
        let t2 = *t2;
        let collect_splits =
            |target_edges: &[u32], opp_edges: &[u32], shift_to_target: [f64; 2]| {
                let mut opp_pts: Vec<[f64; 2]> = Vec::new();
                for &oe in opp_edges {
                    let oeu = oe as usize;
                    if oeu < ne && edge_h[oeu].is_some() {
                        let ed = &cx.edges[oeu];
                        for v in [ed.v0 as usize, ed.v1 as usize] {
                            let pv = vert_pos[v];
                            opp_pts.push([pv[0] + shift_to_target[0], pv[1] + shift_to_target[1]]);
                        }
                    }
                }
                let mut map: BTreeMap<usize, Vec<f64>> = BTreeMap::new();
                for &te in target_edges {
                    let teu = te as usize;
                    if teu >= ne || edge_h[teu].is_none() {
                        continue;
                    }
                    let ed = &cx.edges[teu];
                    let p0 = vert_pos[ed.v0 as usize];
                    let p1 = vert_pos[ed.v1 as usize];
                    let mut ts = vec![ed.t0, ed.t1];
                    for &q in &opp_pts {
                        if let Some((t, qc)) = point_on_edge(te, q) {
                            if t > ed.t0.min(ed.t1)
                                && t < ed.t0.max(ed.t1)
                                && dist2(qc, p0) > match_tol
                                && dist2(qc, p1) > match_tol
                            {
                                ts.push(t);
                            }
                        }
                    }
                    ts.sort_by(|a, b| a.total_cmp(b));
                    let dt_tol = (ed.t1 - ed.t0).abs() * 1e-9 + 1e-12;
                    ts.dedup_by(|a, b| (*a - *b).abs() <= dt_tol);
                    map.insert(teu, ts);
                }
                map
            };
        let splits_a = collect_splits(a_ids, b_ids, [-t2[0], -t2[1]]);
        let splits_b = collect_splits(b_ids, a_ids, t2);

        struct SubPiece {
            mid: [f64; 2],
            pts: Vec<[f64; 2]>,
        }
        let mut a_pieces: Vec<SubPiece> = Vec::new();
        for &ea in a_ids {
            let ea_u = ea as usize;
            let Some(ts) = splits_a.get(&ea_u) else {
                continue;
            };
            let ed = &cx.edges[ea_u];
            let (curve, _, _) = cx.curve_of(ea);
            let h_base = edge_h[ea_u].unwrap_or(max_dev * 50.0);
            let mut full_pts: Vec<[f64; 2]> = Vec::new();
            for w in ts.windows(2) {
                let (ta, tb) = (w[0], w[1]);
                let p_mid = {
                    let pm = curve.eval(0.5 * (ta + tb));
                    curve_to2(cx, [pm[0], pm[1], 0.0])
                };
                // Use the synced h across whichever B edge overlaps this sub-piece's midpoint.
                let mut h_piece = h_base;
                let pm_shift = [p_mid[0] + t2[0], p_mid[1] + t2[1]];
                for &eb in b_ids {
                    let eb_u = eb as usize;
                    if let Some(hb) = edge_h.get(eb_u).and_then(|&x| x) {
                        if point_on_edge(eb, pm_shift).is_some() {
                            h_piece = h_piece.min(hb);
                        }
                    }
                }
                let sub = discretize_curve_interval_2d(
                    curve,
                    ta,
                    tb,
                    h_piece,
                    max_dev,
                    curved_45deg,
                    |p| curve_to2(cx, p),
                );
                if full_pts.is_empty() {
                    full_pts.extend(sub.iter().copied());
                } else {
                    full_pts.extend(sub.iter().skip(1).copied());
                }
                a_pieces.push(SubPiece {
                    mid: p_mid,
                    pts: sub,
                });
            }
            if let Some(first) = full_pts.first_mut() {
                *first = vert_pos[ed.v0 as usize];
            }
            if let Some(last) = full_pts.last_mut() {
                *last = vert_pos[ed.v1 as usize];
            }
            chain_pts_by_edge[ea_u] = Some(full_pts);
        }

        for &eb in b_ids {
            let eb_u = eb as usize;
            let Some(ts) = splits_b.get(&eb_u) else {
                continue;
            };
            let ed = &cx.edges[eb_u];
            let (curve, _, _) = cx.curve_of(eb);
            let mut full_pts: Vec<[f64; 2]> = Vec::new();
            for w in ts.windows(2) {
                let (ta, tb) = (w[0], w[1]);
                let pm_b = {
                    let pm = curve.eval(0.5 * (ta + tb));
                    curve_to2(cx, [pm[0], pm[1], 0.0])
                };
                let p_ta = {
                    let p = curve.eval(ta);
                    curve_to2(cx, [p[0], p[1], 0.0])
                };
                let p_tb = {
                    let p = curve.eval(tb);
                    curve_to2(cx, [p[0], p[1], 0.0])
                };
                let best_piece = a_pieces.iter().min_by(|pa, pb| {
                    let da = dist2(pm_b, [pa.mid[0] + t2[0], pa.mid[1] + t2[1]]);
                    let db = dist2(pm_b, [pb.mid[0] + t2[0], pb.mid[1] + t2[1]]);
                    da.total_cmp(&db)
                });
                let sub: Vec<[f64; 2]> = if let Some(sp) = best_piece.filter(|sp| {
                    dist2(pm_b, [sp.mid[0] + t2[0], sp.mid[1] + t2[1]]) <= 2.0 * match_tol
                }) {
                    let s0 = [sp.pts[0][0] + t2[0], sp.pts[0][1] + t2[1]];
                    let sl = sp.pts[sp.pts.len() - 1];
                    let s1 = [sl[0] + t2[0], sl[1] + t2[1]];
                    let rev = dist2(p_ta, s1) + dist2(p_tb, s0) < dist2(p_ta, s0) + dist2(p_tb, s1);
                    if rev {
                        sp.pts
                            .iter()
                            .rev()
                            .map(|p| [p[0] + t2[0], p[1] + t2[1]])
                            .collect()
                    } else {
                        sp.pts
                            .iter()
                            .map(|p| [p[0] + t2[0], p[1] + t2[1]])
                            .collect()
                    }
                } else {
                    let hb = edge_h[eb_u].unwrap_or(max_dev * 50.0);
                    discretize_curve_interval_2d(curve, ta, tb, hb, max_dev, curved_45deg, |p| {
                        curve_to2(cx, p)
                    })
                };
                if full_pts.is_empty() {
                    full_pts.extend(sub);
                } else {
                    full_pts.extend(sub.into_iter().skip(1));
                }
            }
            if let Some(first) = full_pts.first_mut() {
                *first = vert_pos[ed.v0 as usize];
            }
            if let Some(last) = full_pts.last_mut() {
                *last = vert_pos[ed.v1 as usize];
            }
            chain_pts_by_edge[eb_u] = Some(full_pts);
        }
    }

    for (i, ed) in cx.edges.iter().enumerate() {
        let Some((src_e, t2)) = periodic_copy[i] else {
            continue;
        };
        let Some(src_pts) = chain_pts_by_edge[src_e].as_ref() else {
            continue;
        };
        let p0 = vert_pos[ed.v0 as usize];
        let p1 = vert_pos[ed.v1 as usize];
        let s0 = [src_pts[0][0] + t2[0], src_pts[0][1] + t2[1]];
        let s1 = [
            src_pts[src_pts.len() - 1][0] + t2[0],
            src_pts[src_pts.len() - 1][1] + t2[1],
        ];
        let rev = dist2(p0, s1) + dist2(p1, s0) < dist2(p0, s0) + dist2(p1, s1);
        let mut pts: Vec<[f64; 2]> = if rev {
            src_pts
                .iter()
                .rev()
                .map(|p| [p[0] + t2[0], p[1] + t2[1]])
                .collect()
        } else {
            src_pts
                .iter()
                .map(|p| [p[0] + t2[0], p[1] + t2[1]])
                .collect()
        };
        let last = pts.len() - 1;
        pts[0] = p0;
        pts[last] = p1;
        chain_pts_by_edge[i] = Some(pts);
    }

    SynchronizedPeriodicChains2d {
        chains: chain_pts_by_edge,
        periodic_copy,
    }
}

/// Meshes a 2D model (the x-z cross-section) with triangles, leaving out any regions marked in `skip`
/// (e.g. `Inward` PML domains when structured `Quad` layers will be built around the physical window).
pub fn mesh_geom_2d_with_skip(
    ev: Evaluated,
    opts: &GeomMeshOpts,
    skip: &[bool],
) -> Result<MeshedGeom, String> {
    if ev.list.dim != 2 {
        return Err("mesh_geom_2d needs a 2D model".into());
    }
    if !(opts.h > 0.0 && opts.h.is_finite()) {
        return Err("the element size must be positive".into());
    }
    if let Some(mc) = opts.max_cells {
        if mc < 1 {
            return Err("max_cells must be at least 1".into());
        }
    }
    let labels = ev.label_map().map_err(|e| e.to_string())?;
    let mut eff_h = opts.h;
    let mut period_warnings: Vec<String> = Vec::new();
    for pp in ev.periodic_pairs() {
        if pp.a.kind == EntityKind::Edges && pp.b.kind == EntityKind::Edges {
            let period = pp.translation[0].hypot(pp.translation[2]);
            if period > 0.0 && eff_h > 0.5 * period * (1.0 + 1e-12) {
                let capped = 0.49 * period;
                let fname = ev
                    .list
                    .features
                    .iter()
                    .find(|f| f.id == pp.feature)
                    .map_or("<periodic>", |f| f.name.as_str());
                period_warnings.push(format!(
                    "periodic pair '{fname}' has period {period:.3e} m < 2 * h ({eff_h:.3e} m); capping effective h to {capped:.3e} m (h <= period / 2)"
                ));
                eff_h = capped;
            }
        }
    }
    let max_dev = opts.max_dev.unwrap_or(eff_h / 50.0);

    let SizeMap {
        region_h,
        edge_rule,
    } = size_map_with_skip(&ev, eff_h, skip);
    let skipped = |r: usize| skip.get(r).copied().unwrap_or(false);
    let meshable: Vec<bool> = labels
        .domains
        .iter()
        .map(|d| {
            !skipped(d.region as usize) && !matches!(d.kind, RegionKind::Hole | RegionKind::Void)
        })
        .collect();
    let has_skip = skip.iter().any(|&s| s);

    // chains: one per active edge, with the end points of the vertices so that neighbours share them exactly;
    // periodic twin edges share the finer target size and exact translated sample points so both walls match
    // vertex for vertex even on split, slanted, or reversed boundary parameterisations (`BUG-OMC-1`).
    let mut edge_h: Vec<Option<f64>> = vec![None; ev.edges().len()];
    for (i, ed) in ev.edges().iter().enumerate() {
        if has_skip
            && ![ed.left, ed.right]
                .into_iter()
                .flatten()
                .any(|r| meshable.get(r as usize).copied().unwrap_or(false))
        {
            continue;
        }
        let mut h = [ed.left, ed.right]
            .iter()
            .flatten()
            .filter(|&&r| meshable.get(r as usize).copied().unwrap_or(false))
            .map(|&r| region_h[r as usize])
            .fold(eff_h, f64::min);
        if let Some(x) = edge_rule[i] {
            h = h.min(x);
        }
        edge_h[i] = Some(h);
    }
    let b_extent = {
        let b = ev.bounds();
        (b.hi[0] - b.lo[0])
            .hypot(b.hi[2] - b.lo[2])
            .max(f64::MIN_POSITIVE)
    };
    let pair_sets: Vec<(Vec<u32>, Vec<u32>, [f64; 2])> = ev
        .periodic_pairs()
        .iter()
        .filter(|pp| pp.a.kind == EntityKind::Edges && pp.b.kind == EntityKind::Edges)
        .map(|pp| {
            (
                pp.a.ids.clone(),
                pp.b.ids.clone(),
                [pp.translation[0], pp.translation[2]],
            )
        })
        .collect();
    let vert2_world = |p: [f64; 3]| -> [f64; 2] { [p[0], p[2]] };
    let to2_world = |cx: &geom::complex::Complex, p: [f64; 3]| -> [f64; 2] {
        let w = cx.wv(p);
        [w[0], w[2]]
    };
    let from2_world = |cx: &geom::complex::Complex, q: [f64; 2]| -> [f64; 2] {
        let iv = cx.iv([q[0], 0.0, q[1]]);
        [iv[0], iv[1]]
    };
    // PCB-A-3: Detect narrow 2D gaps between non-adjacent `Op::Sheet` edges; refine under `opts.gap_cells`
    // or warn when ungraded gap separation `< 0.5 * h`.
    {
        let sheet_pts: Vec<(usize, u32, u32, Vec<[f64; 2]>)> = ev
            .edges()
            .iter()
            .enumerate()
            .filter(|&(i, ed)| ed.is_sheet() && edge_h[i].is_some())
            .map(|(i, ed)| {
                let pts: Vec<[f64; 2]> = ev
                    .complex()
                    .discretize_edge(
                        i as u32,
                        DiscretizeOpts {
                            max_dev,
                            max_len: edge_h[i].unwrap_or(eff_h),
                        },
                    )
                    .into_iter()
                    .map(|(_, p)| to2_world(ev.complex(), p))
                    .collect();
                (i, ed.v0, ed.v1, pts)
            })
            .collect();
        let seg_dist = |a0: [f64; 2], a1: [f64; 2], b0: [f64; 2], b1: [f64; 2]| -> f64 {
            let pt_seg = |p: [f64; 2], s0: [f64; 2], s1: [f64; 2]| -> f64 {
                let (dx, dy) = (s1[0] - s0[0], s1[1] - s0[1]);
                let l2 = dx * dx + dy * dy;
                let t = if l2 > 0.0 {
                    (((p[0] - s0[0]) * dx + (p[1] - s0[1]) * dy) / l2).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                (p[0] - (s0[0] + t * dx)).hypot(p[1] - (s0[1] + t * dy))
            };
            pt_seg(a0, b0, b1)
                .min(pt_seg(a1, b0, b1))
                .min(pt_seg(b0, a0, a1))
                .min(pt_seg(b1, a0, a1))
        };
        let mut min_sheet_gap_2d: Option<f64> = None;
        for ai in 0..sheet_pts.len() {
            let (ea, va0, va1, ref pa) = sheet_pts[ai];
            for &(eb, vb0, vb1, ref pb) in &sheet_pts[(ai + 1)..] {
                if va0 == vb0 || va0 == vb1 || va1 == vb0 || va1 == vb1 {
                    continue;
                }
                let mut d_pair = f64::INFINITY;
                for sa in pa.windows(2) {
                    for sb in pb.windows(2) {
                        d_pair = d_pair.min(seg_dist(sa[0], sa[1], sb[0], sb[1]));
                    }
                }
                if !(d_pair > 1e-12 * b_extent && d_pair < 0.5 * eff_h * (1.0 - 1e-9)) {
                    continue;
                }
                if let Some(gc) = opts.gap_cells.filter(|&g| g > 0.0 && g.is_finite()) {
                    let h_gap = d_pair / gc;
                    if let Some(slot) = edge_h[ea].as_mut() {
                        *slot = slot.min(h_gap);
                    }
                    if let Some(slot) = edge_h[eb].as_mut() {
                        *slot = slot.min(h_gap);
                    }
                } else {
                    let h_pair = edge_h[ea].unwrap_or(eff_h).min(edge_h[eb].unwrap_or(eff_h));
                    if d_pair < 0.5 * h_pair * (1.0 - 1e-9) {
                        min_sheet_gap_2d =
                            Some(min_sheet_gap_2d.map_or(d_pair, |prev| prev.min(d_pair)));
                    }
                }
            }
        }
        if let Some(dg) = min_sheet_gap_2d {
            period_warnings.push(format!(
                "narrow 2D gap ({dg:.3e} m < 0.5 * h = {:.3e} m) between Op::Sheet edges; add Size rules on sheet edges or set gap_cells for accurate capacitance/coupling",
                0.5 * eff_h
            ));
        }
    }
    let curved_45deg = is_curved_ho(opts);
    let crate::meshing::geomdrive::SynchronizedPeriodicChains2d {
        chains: mut chain_pts_by_edge,
        periodic_copy,
    } = synchronize_periodic_chains_2d(
        ev.complex(),
        PeriodicFrame2d {
            vert_to2: vert2_world,
            curve_to2: to2_world,
            from2: from2_world,
        },
        &pair_sets,
        &mut edge_h,
        max_dev,
        b_extent,
        curved_45deg,
    );
    let box_dist2 = |p: [f64; 2], blo: [f64; 2], bhi: [f64; 2]| -> f64 {
        let dx = (blo[0] - p[0]).max(p[0] - bhi[0]).max(0.0);
        let dy = (blo[1] - p[1]).max(p[1] - bhi[1]).max(0.0);
        dx.hypot(dy)
    };
    type BoxRule2 = ([f64; 2], [f64; 2], Option<Vec<u32>>, Option<Vec<u32>>, f64);
    let box_rules: Vec<BoxRule2> = ev
        .size_rules()
        .iter()
        .filter_map(|rule| {
            let [b_lo, b_hi] = rule.region_box?;
            let rh = rule.h?;
            let lo2 = [b_lo[0].min(b_hi[0]), b_lo[2].min(b_hi[2])];
            let hi2 = [b_lo[0].max(b_hi[0]), b_lo[2].max(b_hi[2])];
            let (rf, ef) = match rule.entities.kind {
                EntityKind::Regions => (Some(rule.entities.ids.clone()), None),
                EntityKind::Edges => (None, Some(rule.entities.ids.clone())),
                _ => (None, None),
            };
            Some((lo2, hi2, rf, ef, rh))
        })
        .collect();
    let is_periodic_edge: Vec<bool> = (0..ev.edges().len())
        .map(|i| {
            periodic_copy[i].is_some()
                || periodic_copy
                    .iter()
                    .any(|opt| opt.is_some_and(|(src, _)| src == i))
        })
        .collect();
    let mut chains = Vec::with_capacity(ev.edges().len());
    let mut sheet_labels = std::collections::HashSet::new();
    for (i, ed) in ev.edges().iter().enumerate() {
        let Some(mut pts) = chain_pts_by_edge[i].take() else {
            continue;
        };
        if !box_rules.is_empty() && !is_periodic_edge[i] && pts.len() >= 2 {
            let cx = ev.complex();
            let edge_local_h = |mid: [f64; 2]| -> Option<f64> {
                let mut best = f64::INFINITY;
                for (lo2, hi2, rf, ef, rh) in &box_rules {
                    let applies = match (rf, ef) {
                        (Some(rids), _) => [ed.left, ed.right]
                            .into_iter()
                            .flatten()
                            .any(|r| rids.contains(&r)),
                        (None, Some(eids)) => eids.contains(&(i as u32)),
                        (None, None) => true,
                    };
                    if applies {
                        let d = box_dist2(mid, *lo2, *hi2);
                        let loc = rh + 0.3 * d;
                        if loc < opts.h {
                            best = best.min(loc);
                        }
                    }
                }
                (best < opts.h).then_some(best)
            };
            let curve = &cx.curves[ed.curve as usize];
            let mut refined = Vec::with_capacity(pts.len());
            refined.push(pts[0]);
            for w in pts.windows(2) {
                let (a, b) = (w[0], w[1]);
                let len = (b[0] - a[0]).hypot(b[1] - a[1]);
                let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                if let Some(target) = edge_local_h(mid) {
                    if len > 1.25 * target {
                        let n = ((len / target).ceil() as usize).clamp(2, 256);
                        for k in 1..n {
                            let t = (k as f64) / (n as f64);
                            let q_lin = [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
                            let q_curve = if matches!(curve, geom::curve::Curve::Line { .. }) {
                                q_lin
                            } else {
                                let iv = cx.iv([q_lin[0], 0.0, q_lin[1]]);
                                let (_, on_c) = curve.closest([iv[0], iv[1]]);
                                let w3 = cx.wv([on_c[0], on_c[1], 0.0]);
                                [w3[0], w3[2]]
                            };
                            refined.push(q_curve);
                        }
                    }
                }
                refined.push(b);
            }
            pts = refined;
        }
        let label = labels
            .label_of_edge(i as u32)
            .ok_or_else(|| format!("edge '{}' has no boundary label", ed.name))?;
        if ed.is_sheet() || (ed.is_imprint() && ed.left == ed.right && ed.left.is_some()) {
            sheet_labels.insert(label);
        }
        chains.push(Chain {
            pts,
            label,
            part: i,
        });
    }

    // domain of a region; holes, voids, and skipped PML regions have none
    let domain_of: Vec<Option<i32>> = labels
        .domains
        .iter()
        .map(|d| meshable[d.region as usize].then_some(d.id))
        .collect();
    let (lo, hi) = if has_skip {
        let mut bb = geom::math::Aabb::EMPTY;
        for (r, &m) in meshable.iter().enumerate() {
            if m {
                bb = bb.union(&ev.regions()[r].bbox);
            }
        }
        if bb.is_empty() {
            let b = ev.bounds();
            ([b.lo[0], b.lo[2]], [b.hi[0], b.hi[2]])
        } else {
            ([bb.lo[0], bb.lo[2]], [bb.hi[0], bb.hi[2]])
        }
    } else {
        let b = ev.bounds();
        ([b.lo[0], b.lo[2]], [b.hi[0], b.hi[2]])
    };

    // finer regions get a lattice of interior points
    let mut fills: Vec<Fill> = (0..ev.regions().len())
        .filter(|&r| domain_of[r].is_some() && region_h[r] < eff_h * 0.999)
        .map(|r| {
            let bb = ev.regions()[r].bbox;
            let ev = &ev;
            Fill {
                lo: [bb.lo[0], bb.lo[2]],
                hi: [bb.hi[0], bb.hi[2]],
                h: region_h[r],
                owner: Box::new(move |p| ev.classify([p[0], 0.0, p[1]]) == Some(r as u32)),
            }
        })
        .collect();
    let mut h_fine_min = (0..ev.regions().len())
        .filter(|&r| domain_of[r].is_some())
        .map(|r| region_h[r])
        .fold(eff_h, f64::min);
    for (lo2, hi2, rf, _ef, rh) in &box_rules {
        if *rh >= eff_h * 0.999 {
            continue;
        }
        for r in 0..ev.regions().len() {
            if domain_of[r].is_none() {
                continue;
            }
            if let Some(rids) = rf {
                if !rids.contains(&(r as u32)) {
                    continue;
                }
            }
            let bb = ev.regions()[r].bbox;
            let clip_lo = [lo2[0].max(bb.lo[0]), lo2[1].max(bb.lo[2])];
            let clip_hi = [hi2[0].min(bb.hi[0]), hi2[1].min(bb.hi[2])];
            if clip_lo[0] < clip_hi[0] && clip_lo[1] < clip_hi[1] {
                let (b_lo, b_hi) = (*lo2, *hi2);
                let ev = &ev;
                fills.push(Fill {
                    lo: clip_lo,
                    hi: clip_hi,
                    h: *rh,
                    owner: Box::new(move |p| {
                        p[0] >= b_lo[0]
                            && p[0] <= b_hi[0]
                            && p[1] >= b_lo[1]
                            && p[1] <= b_hi[1]
                            && ev.classify([p[0], 0.0, p[1]]) == Some(r as u32)
                    }),
                });
                h_fine_min = h_fine_min.min(*rh);
            }
        }
    }
    let periodic_edges: Vec<PeriodicEdge2> = periodic_copy
        .iter()
        .enumerate()
        .filter_map(|(dst_e, opt)| {
            let (src_e, shift) = (*opt)?;
            if edge_h[src_e].is_some() && edge_h[dst_e].is_some() {
                Some(PeriodicEdge2 {
                    src_part: src_e,
                    dst_part: dst_e,
                    shift,
                })
            } else {
                None
            }
        })
        .collect();
    let domain_at = |c: [f64; 2]| {
        ev.classify([c[0], 0.0, c[1]])
            .and_then(|r| domain_of[r as usize])
    };
    let (mesh, mut mc_rep) = mesh_chains(
        &chains,
        &fills,
        &MeshParams {
            h: eff_h,
            h_fine_min,
            min_angle_deg: opts.min_angle_deg,
            lo,
            hi,
            max_steiner_multiplier: opts.max_steiner_multiplier,
            strict_mesh: opts.strict_mesh,
            max_cells: opts.max_cells,
            periodic_edges,
            sheet_labels,
        },
        &domain_at,
    )?;
    drop(fills);
    if let Some(mc) = opts.max_cells {
        if mesh.n_cells() > mc {
            return Err(format!(
                "2D mesh exceeds max_cells limit: cells={} > max_cells={mc}",
                mesh.n_cells()
            ));
        }
    }
    let cells = Mesh::from_solver_mesh(&mesh)?;
    let mut all_warnings = period_warnings;
    all_warnings.append(&mut mc_rep.warnings);
    Ok(MeshedGeom {
        mesh,
        cells: Some(cells),
        labels,
        eval: std::sync::Arc::new(ev),
        warnings: all_warnings,
    })
}

/// Labels of whatever a selector text picks in an evaluated model: boundary labels for edges, domain labels for regions.
pub fn select_labels(
    ev: &Evaluated,
    labels: &LabelMap,
    selector: &str,
) -> Result<Vec<i32>, String> {
    let sel = Selector::parse(selector).map_err(|e| e.to_string())?;
    let r = ev.resolve(&sel).map_err(|e| e.to_string())?;
    match r.set.kind {
        EntityKind::Regions => Ok(r
            .set
            .ids
            .iter()
            .map(|&i| labels.domains[i as usize].id)
            .collect()),
        EntityKind::Vertices => Err(format!(
            "'{selector}' selects vertices, which have no label"
        )),
        _ => {
            let mut v: Vec<i32> = r
                .set
                .ids
                .iter()
                .filter_map(|&e| labels.label_of_edge(e))
                .collect();
            v.sort_unstable();
            v.dedup();
            Ok(v)
        }
    }
}

/// A rectangle `[0, lx] x [0, lz]` of the x-z plane as one domain, meshed with element size `h`, with the boundary labels of its four sides
/// (`xmin`, `xmax`, `zmin` = bottom, `zmax` = top): the quick problem for tests, benchmarks and studies that need no named geometry.
pub struct Plate {
    pub mesh: SimplexMesh,
    pub domain: i32,
    pub xmin: Vec<i32>,
    pub xmax: Vec<i32>,
    pub zmin: Vec<i32>,
    pub zmax: Vec<i32>,
}

pub fn plate(lx: f64, lz: f64, h: f64) -> Result<Plate, String> {
    let mut m = geom::model::Model::new_2d();
    let r = m.rect("plate", (0.0, 0.0), (lx, lz));
    m.overlay(&[("plate", r)]);
    let g = mesh_geom_2d(evaluate(&m.list)?, &GeomMeshOpts::new(h))?;
    let side = |sel: &str| g.select(sel);
    let (xmin, xmax, zmin, zmax) = (
        side("plane(x = 0)")?,
        side(&format!("plane(x = {lx:e})"))?,
        side("plane(z = 0)")?,
        side(&format!("plane(z = {lz:e})"))?,
    );
    let domain = g.domain("plate").ok_or("the plate has no domain")?;
    Ok(Plate {
        mesh: g.mesh,
        domain,
        xmin,
        xmax,
        zmin,
        zmax,
    })
}

/// A box `[0, lx] x [0, ly] x [0, lz]`: the plate swept along y through `ny` layers (`extrude_y`). The vertices of the section are put in coordinate order first (`sort_nodes`), so that opposite side walls can be paired by a Floquet condition. The side walls keep the labels of the
/// plate's sides; the ends are `ymin` (y = 0) and `ymax`.
pub struct Block {
    pub mesh: SimplexMesh,
    pub domain: i32,
    pub xmin: Vec<i32>,
    pub xmax: Vec<i32>,
    pub zmin: Vec<i32>,
    pub zmax: Vec<i32>,
    pub ymin: Vec<i32>,
    pub ymax: Vec<i32>,
}

pub fn block(lx: f64, ly: f64, lz: f64, h: f64, ny: usize) -> Result<Block, String> {
    let p = plate(lx, lz, h)?;
    let nb = p.mesh.facet_labels.iter().copied().max().unwrap_or(0);
    let mesh = crate::meshing::mesher::extrude_y(
        &sort_nodes(&p.mesh),
        &[crate::meshing::mesher::Layer {
            thickness: ly,
            n: ny,
            domain_offset: 0,
            fill: None,
        }],
        0.0,
    )?;
    Ok(Block {
        mesh,
        domain: p.domain,
        xmin: p.xmin,
        xmax: p.xmax,
        zmin: p.zmin,
        zmax: p.zmax,
        ymin: vec![nb + 1],
        ymax: vec![nb + 2],
    })
}

/// The mesh with its vertices renumbered in the order of their coordinates (x first, then the second axis, equal to a tolerance of
/// `1e-9` of the extent). Cells and facets are unchanged. Opposite sides of a section then list their vertices in the same order, so a
/// sweep along y (`extrude_y`, whose tetrahedra follow the vertex numbers) cuts opposite side walls the same way and the two can be paired
/// by a Floquet condition.
pub fn sort_nodes(m: &SimplexMesh) -> SimplexMesh {
    let n = m.n_points();
    let d = m.dim;
    let (mut lo, mut hi) = (vec![f64::MAX; d], vec![f64::MIN; d]);
    for p in m.points.chunks(d) {
        for k in 0..d {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let q = |i: usize, k: usize| {
        ((m.points[i * d + k] - lo[k]) / ((hi[k] - lo[k]).max(1e-300) * 1e-9)).round() as i64
    };
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by_key(|&i| (0..d).map(|k| q(i, k)).collect::<Vec<_>>());
    let mut new_of = vec![0u32; n];
    for (new, &old) in order.iter().enumerate() {
        new_of[old] = new as u32;
    }
    let points: Vec<f64> = order
        .iter()
        .flat_map(|&i| m.points[i * d..(i + 1) * d].iter().copied())
        .collect();
    let map = |v: &[u32]| v.iter().map(|&i| new_of[i as usize]).collect::<Vec<u32>>();
    let mut out = SimplexMesh::new(
        d,
        points,
        map(&m.cells),
        m.cell_labels.clone(),
        map(&m.facets),
        m.facet_labels.clone(),
    );
    if m.has_curved() {
        let remapped_en: Vec<([u32; 2], [f64; 3])> = m
            .edge_node_list()
            .into_iter()
            .map(|([a, b], p)| {
                let (na, nb) = (new_of[a as usize], new_of[b as usize]);
                ([na.min(nb), na.max(nb)], p)
            })
            .collect();
        out.set_edge_nodes(&remapped_en);
    }
    if m.has_qp() {
        let remapped_qp: Vec<[u32; 2]> = m
            .qp_edge_list()
            .into_iter()
            .map(|[a, b]| {
                let (na, nb) = (new_of[a as usize], new_of[b as usize]);
                [na.min(nb), na.max(nb)]
            })
            .collect();
        out.set_qp_edges(&remapped_qp);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn periodic_2d_corners_and_boundaries_stay_exact_across_both_axes() {
        let mut m = geom::model::Model::new_2d();
        let lx = 1.0;
        let lz = 0.7;
        let cell = m.rect("cell", (0.0, 0.0), (lx, lz));
        let hole = m.circle("hole", (0.5 * lx, 0.5 * lz), 0.15);
        m.overlay_full(
            &[
                ("cell", cell, RegionKind::Material, None),
                ("hole", hole, RegionKind::Hole, None),
            ],
            &[],
        );
        m.periodic(
            "px",
            Selector::parse("plane(x = 0)").unwrap(),
            Selector::parse("plane(x = 1)").unwrap(),
            (lx, 0.0, 0.0),
        );
        m.periodic(
            "pz",
            Selector::parse("plane(z = 0)").unwrap(),
            Selector::parse("plane(z = 0.7)").unwrap(),
            (0.0, 0.0, lz),
        );
        // Asymmetric size rule on only one side of the x-periodic pair must synchronize to its partner.
        m.size(
            "fine_right",
            Selector::parse("plane(x = 1)").unwrap(),
            Some(0.08.into()),
            None,
            None,
        );

        let ev = evaluate(&m.list).expect("eval 2D doubly-periodic cell");
        let g = mesh_geom_2d(ev, &GeomMeshOpts::new(0.2)).expect("mesh 2D doubly-periodic cell");
        g.mesh.check().expect("mesh integrity");

        let collect_pts = |sel: &str| -> Vec<[f64; 2]> {
            let labs = g.select(sel).unwrap();
            let mut vs: std::collections::BTreeSet<u32> = std::collections::BTreeSet::new();
            for f in 0..g.mesh.n_facets() {
                if labs.contains(&g.mesh.facet_labels[f]) {
                    for &v in g.mesh.facet(f) {
                        vs.insert(v);
                    }
                }
            }
            vs.into_iter()
                .map(|v| {
                    [
                        g.mesh.points[2 * v as usize],
                        g.mesh.points[2 * v as usize + 1],
                    ]
                })
                .collect()
        };

        let left = collect_pts("plane(x = 0)");
        let right = collect_pts("plane(x = 1)");
        assert!(
            left.len() >= 4,
            "synchronized periodic edge refinement should refine both sides"
        );
        assert_eq!(
            left.len(),
            right.len(),
            "periodic x-pair vertex counts must match"
        );
        for p in &left {
            let target = [p[0] + lx, p[1]];
            let min_d = right
                .iter()
                .map(|q| (q[0] - target[0]).hypot(q[1] - target[1]))
                .fold(f64::INFINITY, f64::min);
            assert!(
                min_d <= 1e-12,
                "x-periodic corner/vertex drifted by {min_d:e} for {p:?}"
            );
        }

        let bot = collect_pts("plane(z = 0)");
        let top = collect_pts("plane(z = 0.7)");
        assert_eq!(
            bot.len(),
            top.len(),
            "periodic z-pair vertex counts must match"
        );
        for p in &bot {
            let target = [p[0], p[1] + lz];
            let min_d = top
                .iter()
                .map(|q| (q[0] - target[0]).hypot(q[1] - target[1]))
                .fold(f64::INFINITY, f64::min);
            assert!(
                min_d <= 1e-12,
                "z-periodic corner/vertex drifted by {min_d:e} for {p:?}"
            );
        }
    }

    #[test]
    fn periodic_2d_bug_omc_1_split_walls_and_z_axis_match_vertex_for_vertex() {
        let mut m = geom::model::Model::new_2d();
        let a = 500e-9;
        let lz = 866.0254e-9;
        let cell = m.rect("cell", (0.0, 0.0), (a, lz));
        let hole_l = m.circle("hole_l", (0.0, 0.5 * lz), 120e-9);
        let hole_r = m.circle("hole_r", (a, 0.5 * lz), 120e-9);
        let holes = m.union("holes", &[hole_l, hole_r]);
        m.overlay_full(
            &[
                ("cell", cell, RegionKind::Material, None),
                ("holes", holes, RegionKind::Hole, None),
            ],
            &[],
        );
        m.periodic(
            "px",
            Selector::parse("name(cell.left)").unwrap(),
            Selector::parse("name(cell.right)").unwrap(),
            (a, 0.0, 0.0),
        );
        m.periodic(
            "pz",
            Selector::parse("name(cell.bottom)").unwrap(),
            Selector::parse("name(cell.top)").unwrap(),
            (0.0, 0.0, lz),
        );
        // Asymmetric size rules on one wall of BOTH x and z periodic pairs.
        m.size(
            "fine_right",
            Selector::parse("name(cell.right)").unwrap(),
            Some(22e-9.into()),
            None,
            None,
        );
        m.size(
            "fine_top",
            Selector::parse("name(cell.top)").unwrap(),
            Some(22e-9.into()),
            None,
            None,
        );

        let ev = evaluate(&m.list).expect("eval BUG-OMC-1 split-wall cell");
        let g =
            mesh_geom_2d(ev, &GeomMeshOpts::new(45e-9)).expect("mesh BUG-OMC-1 split-wall cell");
        g.mesh.check().expect("2D mesh check");

        let swept = crate::meshing::mesher::extrude_y(
            &sort_nodes(&g.mesh),
            &[crate::meshing::mesher::Layer {
                thickness: 220e-9,
                n: 2,
                domain_offset: 0,
                fill: None,
            }],
            0.0,
        )
        .expect("extrude_y BUG-OMC-1");

        let collect_pts_3d = |sel: &str| -> Vec<[f64; 3]> {
            let labs = g.select(sel).unwrap();
            let mut vs = std::collections::BTreeSet::new();
            for f in 0..swept.n_facets() {
                if labs.contains(&swept.facet_labels[f]) {
                    for &v in swept.facet(f) {
                        vs.insert(v);
                    }
                }
            }
            vs.into_iter()
                .map(|v| {
                    [
                        swept.points[3 * v as usize],
                        swept.points[3 * v as usize + 1],
                        swept.points[3 * v as usize + 2],
                    ]
                })
                .collect()
        };

        let left = collect_pts_3d("name(cell.left)");
        let right = collect_pts_3d("name(cell.right)");
        assert_eq!(
            left.len(),
            right.len(),
            "x split-wall 3D vertex counts must match"
        );
        assert!(left.len() >= 18);
        for p in &left {
            let target = [p[0] + a, p[1], p[2]];
            let min_d = right
                .iter()
                .map(|q| {
                    ((q[0] - target[0]).powi(2)
                        + (q[1] - target[1]).powi(2)
                        + (q[2] - target[2]).powi(2))
                    .sqrt()
                })
                .fold(f64::INFINITY, f64::min);
            assert!(min_d <= 1e-14, "x split-wall drifted by {min_d:e}");
        }

        let bot = collect_pts_3d("name(cell.bottom)");
        let top = collect_pts_3d("name(cell.top)");
        assert_eq!(
            bot.len(),
            top.len(),
            "z periodic 3D vertex counts must match"
        );
        assert!(bot.len() >= 18);
        for p in &bot {
            let target = [p[0], p[1], p[2] + lz];
            let min_d = top
                .iter()
                .map(|q| {
                    ((q[0] - target[0]).powi(2)
                        + (q[1] - target[1]).powi(2)
                        + (q[2] - target[2]).powi(2))
                    .sqrt()
                })
                .fold(f64::INFINITY, f64::min);
            assert!(min_d <= 1e-14, "z periodic drifted by {min_d:e}");
        }
    }

    #[test]
    fn periodic_2d_asymmetrically_split_wall_matches_via_projection() {
        let mut m = geom::model::Model::new_2d();
        let cell = m.rect("cell", (0.0, 0.0), (1.0, 1.0));
        // An interior corner notch on ONLY the left wall splits `x = 0` into two edges while `x = 1` stays whole.
        let stub = m.rect("stub", (0.0, 0.0), (0.35, 0.4));
        m.overlay_full(
            &[
                ("cell", cell, RegionKind::Material, None),
                ("stub", stub, RegionKind::Material, None),
            ],
            &[],
        );
        m.periodic(
            "px",
            Selector::parse("plane(x = 0)").unwrap(),
            Selector::parse("plane(x = 1)").unwrap(),
            (1.0, 0.0, 0.0),
        );
        let ev = evaluate(&m.list).expect("eval asymmetric periodic cell");
        let g = mesh_geom_2d(ev, &GeomMeshOpts::new(0.2)).expect("mesh asymmetric periodic cell");
        g.mesh.check().expect("mesh check");

        let collect_pts = |sel: &str| -> Vec<[f64; 2]> {
            let labs = g.select(sel).unwrap();
            let mut vs = std::collections::BTreeSet::new();
            for f in 0..g.mesh.n_facets() {
                if labs.contains(&g.mesh.facet_labels[f]) {
                    for &v in g.mesh.facet(f) {
                        vs.insert(v);
                    }
                }
            }
            vs.into_iter()
                .map(|v| {
                    [
                        g.mesh.points[2 * v as usize],
                        g.mesh.points[2 * v as usize + 1],
                    ]
                })
                .collect()
        };
        let left = collect_pts("plane(x = 0)");
        let right = collect_pts("plane(x = 1)");
        assert_eq!(
            left.len(),
            right.len(),
            "asymmetric periodic vertex counts must match"
        );
        assert!(left.iter().any(|p| (p[1] - 0.4).abs() < 1e-12));
        for p in &left {
            let min_d = right
                .iter()
                .map(|q| (q[0] - (p[0] + 1.0)).hypot(q[1] - p[1]))
                .fold(f64::INFINITY, f64::min);
            assert!(
                min_d <= 1e-12,
                "asymmetric periodic drifted by {min_d:e} for {p:?}"
            );
        }
    }

    #[test]
    fn curved_ho_enforces_45deg_arc_floor_without_changing_order2() {
        let c = geom::curve::Curve::Circle {
            c: [0.0, 0.0],
            r: 1.0,
        };
        let pts_p2 =
            discretize_curve_interval_2d(&c, 0.0, std::f64::consts::TAU, 10.0, 10.0, false, |p| {
                [p[0], p[1]]
            });
        assert_eq!(
            pts_p2.len() - 1,
            4,
            "legacy order <= 2 stays at 90 deg (4 chords)"
        );

        let pts_p4 =
            discretize_curve_interval_2d(&c, 0.0, std::f64::consts::TAU, 10.0, 10.0, true, |p| {
                [p[0], p[1]]
            });
        assert_eq!(
            pts_p4.len() - 1,
            8,
            "curved && geom_order >= 3 enforces 45 deg (8 chords)"
        );
        let chord_cap = curved_ho_chord_cap(1.0);
        for w in pts_p4.windows(2) {
            let chord = (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]);
            assert!(
                chord <= chord_cap * (1.0 + 1e-12),
                "chord {chord} exceeded 45-deg cap {chord_cap}"
            );
        }
    }
}
