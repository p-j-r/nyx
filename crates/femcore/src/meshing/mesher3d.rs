//! Tetrahedral meshes of 3D models: a lattice fill that is fitted to the exact geometry of any model that can say which region a point is in.
//!
//! The geometry is reached through the small trait [`Domain3`] (`region_at`, region boxes, labels, a projection onto the boundary). The geom
//! adapter (`meshing::geomdrive3`) implements it with `Evaluated::classify` and `Complex::facet_project`, so the mesher never meets a
//! primitive: the same code meshes a sphere in a box, a torus, a layer stack or whatever geom can evaluate.
//!
//! The method is isosurface stuffing (Labelle and Shewchuk 2007, with the vertex warping and marching-tetrahedra cuts of Quartet): the
//! model is filled with the tetrahedra of a body-centred cubic lattice, which have good shape; a lattice vertex that lies within `alpha`
//! of an edge length of a region boundary is moved onto it, and the few tetrahedra that a boundary still crosses are cut along it. Every
//! step is local and independent, so the vertices are classified in parallel, tetrahedra are generated in parallel blocks, only the thin layer
//! next to the boundaries needs any bookkeeping, and cut points are identified by the pair of lattice vertices of their edge, so no search
//! structure is needed.
//!
//! The lattice is aligned with the bounding box of the meshed regions, so a face of the model that lies on the box is reproduced exactly;
//! curved surfaces are piecewise linear with a geometric error of order h^2 (ADR 18: no curved elements). Sharp creases that do not lie on a
//! lattice plane are *not* fitted in this version (the vertices near them are warped onto one face and the other face cuts the rest), so
//! the error there is of order `alpha h`.
//!
//! What the geometry has to provide is only the region at a point: the surfaces that are fitted are the boundaries of the regions
//! (membership, found by bisection on a lattice edge), and the solid, the union of the regions. Where two surfaces coincide (an interface
//! is the boundary of both of its regions) the points on it are classed as lying on both, from the two ends of the bisection bracket.
//!
//! Labels: a cell takes the domain number of its region (`Domain3::region_label`); the boundary facets are the faces of cells that have
//! the void on the other side and the faces between cells of different regions, and take the label of the geom face (`boundary_label`)
//! they lie on. Both are 1-based (ADR 32).

use crate::mesh::cells::{CellMesh, CellType};
use std::collections::{HashMap, HashSet};

/// One axis-aligned periodic face pair of a 3D domain (`lo` is the parent plane, `hi` the child plane along `axis` in `0..3`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PeriodicAxis3 {
    pub axis: usize,
    pub lo: f64,
    pub hi: f64,
}

/// The geometry the mesher fits to. Regions are numbered `0..n_regions()`; a point outside every region is in the void.
pub trait Domain3: Sync {
    /// Region at `p` (`None`: the void, which includes holes).
    fn region_at(&self, p: [f64; 3]) -> Option<u32>;
    fn n_regions(&self) -> usize;
    /// Axis-aligned box of a region (lower and upper corner).
    fn region_box(&self, r: u32) -> ([f64; 3], [f64; 3]);
    /// Element size the region asks for (finer than the global one means local refinement); `None`: the global size.
    fn region_size(&self, r: u32) -> Option<f64>;
    /// Domain number (1-based) of the cells of a region.
    fn region_label(&self, r: u32) -> i32;
    /// Boundary number (1-based) of the model face that a mesh facet with centroid `p` lies on, between the regions `a` and `b`
    /// (`None`: the void).
    fn boundary_label(&self, p: [f64; 3], a: Option<u32>, b: Option<u32>) -> i32;
    /// Boundary number of the model face that the mesh facet `tri` lies on, between the regions `a` and `b`. Unlike
    /// [`Domain3::boundary_label`] it may use the orientation of the facet, so that a facet never takes the label of a planar face it
    /// is not parallel to (a floor facet next to a wall, C5). Default: `boundary_label` at the centroid.
    fn boundary_label_tri(&self, tri: [[f64; 3]; 3], a: Option<u32>, b: Option<u32>) -> i32 {
        let cen = [
            (tri[0][0] + tri[1][0] + tri[2][0]) / 3.0,
            (tri[0][1] + tri[1][1] + tri[2][1]) / 3.0,
            (tri[0][2] + tri[1][2] + tri[2][2]) / 3.0,
        ];
        self.boundary_label(cen, a, b)
    }
    /// The position of a new vertex on the mesh edge `pa`-`pb`, both of which lie on a model face, moved onto that face (`None` when the
    /// two ends lie on no common face).
    fn project_edge(&self, mid: [f64; 3], pa: [f64; 3], pb: [f64; 3]) -> Option<[f64; 3]>;
    /// Projects an interior point `p` of a boundary/interface triangle `(v0, v1, v2)` onto the
    /// exact common model face (`None` when no common face exists or projection fails).
    fn project_face_point(
        &self,
        _p: [f64; 3],
        _v0: [f64; 3],
        _v1: [f64; 3],
        _v2: [f64; 3],
    ) -> Option<[f64; 3]> {
        None
    }
    /// Whether the edge `pa`-`pb` lies along a crease: both ends lie on two different model faces that are not both flat. Such an edge is
    /// left straight by `curve3` (ADR 82); the default says no.
    fn edge_on_crease(&self, _pa: [f64; 3], _pb: [f64; 3]) -> bool {
        false
    }
    /// Classifies crease status and projects midpoint `mid` of `pa`-`pb` in a single domain query (`None` if on a non-curved crease or
    /// no common model face).
    fn classify_and_project_edge(
        &self,
        mid: [f64; 3],
        pa: [f64; 3],
        pb: [f64; 3],
    ) -> Option<[f64; 3]> {
        if self.edge_on_crease(pa, pb) {
            return None;
        }
        self.project_edge(mid, pa, pb)
    }
    /// The element size a model face asks for around `p` (`None`: no face asks, the sizes of the regions apply). ADR 83.
    fn size_at(&self, _p: [f64; 3]) -> Option<f64> {
        None
    }
    /// Whether any face asks for a size (`size_at` can answer `Some`); the local refinement then runs even where no region is finer.
    fn asks_size_at(&self) -> bool {
        false
    }
    /// Axis-aligned periodic boundary planes of the domain (`lo` parent -> `hi` child). Empty by default.
    fn periodic_axes(&self) -> Vec<PeriodicAxis3> {
        Vec::new()
    }
    /// General periodic translation face pairs `(src_labels, dst_labels, translation)`. Empty by default.
    fn periodic_pairs_3d(&self) -> Vec<(Vec<i32>, Vec<i32>, [f64; 3])> {
        Vec::new()
    }
}

/// Default cap on untrimmed lattice tetrahedra before cutting (`60_000_000`).
pub const DEFAULT_MAX_LATTICE_TETS: u128 = 60_000_000;

/// Computes padded lattice dimensions `n`, adjusted spacings `hh`, and `n_corners` using overflow-safe
/// `u128` arithmetic so giant / sub-nanometer element requests cannot wrap 64-bit multiplication past `max_tets`.
pub fn checked_lattice_dims(
    extents: [f64; 3],
    h_axis: [f64; 3],
    min_cells: [f64; 3],
    max_tets: u128,
) -> Result<([usize; 3], [f64; 3], usize), String> {
    let mut n_u128 = [0u128; 3];
    let mut n = [0usize; 3];
    let mut hh = [0.0f64; 3];
    for k in 0..3 {
        let ext = extents[k];
        if ext.is_nan() || ext <= 0.0 || !ext.is_finite() {
            return Err("the model has no extent in some direction".into());
        }
        if !(h_axis[k] > 0.0 && h_axis[k].is_finite()) {
            return Err("the element size must be positive".into());
        }
        let cells_f = (ext / h_axis[k]).round().max(min_cells[k]);
        let max_axis_cells = (max_tets as f64).min((u32::MAX / 2) as f64);
        if !cells_f.is_finite() || cells_f > max_axis_cells {
            return Err(format!(
                "lattice cell count along axis {k} exceeds limit ({} million tetrahedra maximum)",
                max_tets.div_ceil(1_000_000)
            ));
        }
        let cells_u128 = cells_f as u128;
        let pad_u128 = cells_u128 + 2; // one padding cell on each side keeps the lattice boundary outside the solid
        n_u128[k] = pad_u128;
        n[k] =
            usize::try_from(pad_u128).map_err(|_| "lattice dimension exceeds usize".to_string())?;
        hh[k] = ext / (cells_u128 as f64);
    }
    let total_cells = n_u128[0]
        .checked_mul(n_u128[1])
        .and_then(|v| v.checked_mul(n_u128[2]));
    let est_tets = total_cells.and_then(|v| v.checked_mul(12));
    if est_tets.is_none_or(|t| t > max_tets) {
        let approx_m = est_tets.map_or(u128::MAX / 1_000_000, |t| t / 1_000_000);
        return Err(format!(
            "that would be about {approx_m} million tetrahedra; choose a larger element size (limit {} million)",
            max_tets / 1_000_000
        ));
    }
    let n_corners_u128 = (n_u128[0] + 1)
        .checked_mul(n_u128[1] + 1)
        .and_then(|v| v.checked_mul(n_u128[2] + 1))
        .ok_or_else(|| "lattice corner count overflows u128".to_string())?;
    let total_verts_u128 = total_cells
        .and_then(|tc| tc.checked_add(n_corners_u128))
        .ok_or_else(|| "lattice vertex count overflows u128".to_string())?;
    let _ = u32::try_from(total_verts_u128)
        .map_err(|_| "lattice vertex count exceeds 32-bit index range".to_string())?;
    let n_corners = usize::try_from(n_corners_u128)
        .map_err(|_| "lattice corner count exceeds usize".to_string())?;
    Ok((n, hh, n_corners))
}

/// Settings of the 3D mesher.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Spec3d {
    /// target element (lattice) size
    pub h: f64,
    /// a lattice vertex within this fraction of an edge length of a boundary is moved onto it (0.3 gives dihedral angles of at least about
    /// 10 degrees on smooth surfaces)
    pub alpha: f64,
    /// a region thinner than this many elements along an axis gets a finer lattice along that axis (at most 4 times finer than `h`), so
    /// that it holds at least this many layers; 0 turns it off
    pub min_layers: f64,
    /// Optional explicit cap on final / refined tetrahedra (defaults to `60_000_000 / 12` during refinement when `None`).
    pub max_cells: Option<usize>,
}

impl Spec3d {
    pub fn new(h: f64) -> Self {
        Spec3d {
            h,
            alpha: 0.3,
            min_layers: 2.0,
            max_cells: None,
        }
    }

    pub fn with_max_cells(mut self, max_cells: usize) -> Self {
        self.max_cells = Some(max_cells);
        self
    }
}

/// A report of how the mesh was made.
#[derive(Clone, Debug, Default)]
pub struct Report3d {
    pub lattice_vertices: usize,
    pub warped: usize,
    pub cut_points: usize,
    pub cells: usize,
    /// edges split by local refinement
    pub refined: usize,
    /// what the curving of the edges did (ADR 82); `None` when the mesh is straight-sided
    pub curve: Option<crate::meshing::curve3::CurveReport>,
}

const TAG: u64 = 1 << 63;

/// Inline stack capacity for per-vertex surface classifications before spilling dynamically to the heap.
pub const INLINE_SURFACES: usize = 64;

/// Per-vertex surface classifications (`-1` inside, `0` on, `+1` outside): stored inline on the stack
/// up to [`INLINE_SURFACES`] surfaces and spilled dynamically to a heap `Vec<i8>` for larger multi-region models.
#[derive(Clone, Debug)]
enum SurfaceSigns {
    Inline([i8; INLINE_SURFACES]),
    Heap(Vec<i8>),
}

impl SurfaceSigns {
    #[inline]
    fn zeros(ns: usize) -> Self {
        if ns <= INLINE_SURFACES {
            SurfaceSigns::Inline([0i8; INLINE_SURFACES])
        } else {
            SurfaceSigns::Heap(vec![0i8; ns])
        }
    }

    #[inline]
    fn as_mut_slice(&mut self, ns: usize) -> &mut [i8] {
        match self {
            SurfaceSigns::Inline(arr) => &mut arr[..ns],
            SurfaceSigns::Heap(v) => &mut v[..ns],
        }
    }

    #[inline]
    fn get(&self, s: usize) -> i8 {
        match self {
            SurfaceSigns::Inline(arr) => arr[s],
            SurfaceSigns::Heap(v) => v[s],
        }
    }

    #[inline]
    fn set(&mut self, s: usize, val: i8) {
        match self {
            SurfaceSigns::Inline(arr) => arr[s] = val,
            SurfaceSigns::Heap(v) => v[s] = val,
        }
    }
}

/// A vertex of a piece during cutting: its id (lattice number, or a tagged hash for a cut point), its canonical periodic tie-break id
/// (`canon_id == id` except on child periodic planes where it equals the parent-plane counterpart's id), its periodic plane bitmask
/// (bits `0..3`: child planes, bits `3..6`: parent planes), its position, its class with respect to every cutting surface
/// (-1 inside, 0 on, +1 outside) and the region it certainly lies in (`-2`: on a surface, not known).
#[derive(Clone, Debug)]
struct V {
    id: u64,
    canon_id: u64,
    plane_mask: u8,
    p: [f64; 3],
    p_canon: [f64; 3],
    cl: SurfaceSigns,
    reg: i32,
}

fn len3(a: [f64; 3]) -> f64 {
    (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
}

fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn det3(a: [f64; 3], b: [f64; 3], d: [f64; 3]) -> f64 {
    a[0] * (b[1] * d[2] - b[2] * d[1]) - a[1] * (b[0] * d[2] - b[2] * d[0])
        + a[2] * (b[0] * d[1] - b[1] * d[0])
}

fn mix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E3779B97F4A7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D049BB133111EB);
    x ^ (x >> 31)
}

/// Identity of the cut point on the segment between vertices `a` and `b` for cutting surface `s`.
fn cut_id(a: u64, b: u64, s: usize) -> u64 {
    let (lo, hi) = (a.min(b), a.max(b));
    TAG | (mix64(lo ^ mix64(hi ^ mix64(s as u64 + 1))) >> 1)
}

/// Splits a prism (triangles `v[0..3]` and `v[3..6]`, vertical edges v[i]-v[i+3]) into three tetrahedra by coning from its
/// lowest-numbered vertex; quadrilateral faces are cut along the diagonal from their lowest-numbered vertex so neighbours
/// (and periodic parent/child twin faces) agree.
fn split_prism(v: [V; 6], out: &mut Vec<[V; 4]>) {
    const QUADS: [[usize; 4]; 3] = [[0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]];
    let m = (0..6).min_by_key(|&i| (v[i].canon_id, v[i].id)).unwrap();
    for q in QUADS {
        if q.contains(&m) {
            continue;
        }
        let k = (0..4)
            .min_by_key(|&i| (v[q[i]].canon_id, v[q[i]].id))
            .unwrap();
        let c = |j: usize| v[q[(k + j) % 4]].clone();
        out.push([v[m].clone(), c(0), c(1), c(2)]);
        out.push([v[m].clone(), c(0), c(2), c(3)]);
    }
    for tri in [[0usize, 1, 2], [3, 4, 5]] {
        if !tri.contains(&m) {
            out.push([
                v[m].clone(),
                v[tri[0]].clone(),
                v[tri[1]].clone(),
                v[tri[2]].clone(),
            ]);
        }
    }
}

/// The two triangles of a quadrilateral (cyclic order) along the diagonal from its lowest `(canon_id, id)`.
fn quad_tris(q: [V; 4], out: &mut Vec<[V; 3]>) {
    let k = (0..4).min_by_key(|&i| (q[i].canon_id, q[i].id)).unwrap();
    let c = |j: usize| q[(k + j) % 4].clone();
    out.push([c(0), c(1), c(2)]);
    out.push([c(0), c(2), c(3)]);
}

struct Lattice {
    n: [usize; 3],
    origin: [f64; 3],
    h: [f64; 3],
    n_corners: usize,
    per_axis: [Option<(f64, f64)>; 3],
}

impl Lattice {
    fn corner(&self, i: usize, j: usize, k: usize) -> u32 {
        ((k * (self.n[1] + 1) + j) * (self.n[0] + 1) + i) as u32
    }
    fn center(&self, i: usize, j: usize, k: usize) -> u32 {
        (self.n_corners + (k * self.n[1] + j) * self.n[0] + i) as u32
    }
    fn n_vertices(&self) -> usize {
        self.n_corners + self.n[0] * self.n[1] * self.n[2]
    }
    fn corner_ijk(&self, v: u32) -> Option<[usize; 3]> {
        let vi = v as usize;
        if vi < self.n_corners {
            let (nx, ny) = (self.n[0] + 1, self.n[1] + 1);
            Some([vi % nx, (vi / nx) % ny, vi / (nx * ny)])
        } else {
            None
        }
    }
    fn center_ijk(&self, v: u32) -> Option<[usize; 3]> {
        let vi = v as usize;
        if vi >= self.n_corners {
            let c = vi - self.n_corners;
            Some([
                c % self.n[0],
                (c / self.n[0]) % self.n[1],
                c / (self.n[0] * self.n[1]),
            ])
        } else {
            None
        }
    }
    fn pos(&self, v: u32) -> [f64; 3] {
        if let Some(ijk) = self.corner_ijk(v) {
            let mut p = [0.0; 3];
            for a in 0..3 {
                p[a] = match self.per_axis[a] {
                    Some((plo, _)) if ijk[a] == 1 => plo,
                    Some((_, phi)) if ijk[a] + 1 == self.n[a] => phi,
                    _ => self.origin[a] + ijk[a] as f64 * self.h[a],
                };
            }
            p
        } else {
            let [i, j, k] = self.center_ijk(v).unwrap();
            [
                self.origin[0] + (i as f64 + 0.5) * self.h[0],
                self.origin[1] + (j as f64 + 0.5) * self.h[1],
                self.origin[2] + (k as f64 + 0.5) * self.h[2],
            ]
        }
    }
    /// Bitmask of periodic planes a lattice vertex lies on: bits `0..3` for child planes (`idx[a] == n[a] - 1`),
    /// bits `3..6` for parent planes (`idx[a] == 1`).
    fn plane_mask(&self, v: u32) -> u8 {
        let Some(ijk) = self.corner_ijk(v) else {
            return 0;
        };
        let mut mask = 0u8;
        for a in 0..3 {
            if self.per_axis[a].is_some() {
                if ijk[a] == 1 {
                    mask |= 1 << (a + 3);
                } else if ijk[a] + 1 == self.n[a] {
                    mask |= 1 << a;
                }
            }
        }
        mask
    }
    /// Maps a child-plane corner (`idx[a] == n[a] - 1`) to its canonical parent-plane corner (`idx[a] = 1`) and returns the translation shift.
    fn parent_corner(&self, v: u32) -> (u32, [f64; 3]) {
        let Some(mut ijk) = self.corner_ijk(v) else {
            return (v, [0.0; 3]);
        };
        let mut shift = [0.0; 3];
        for a in 0..3 {
            if let Some((plo, phi)) = self.per_axis[a] {
                if ijk[a] + 1 == self.n[a] {
                    ijk[a] = 1;
                    shift[a] = phi - plo;
                }
            }
        }
        (self.corner(ijk[0], ijk[1], ijk[2]), shift)
    }
    /// If `a` and `b` are the two cell centers straddling a periodic plane `axis` (either parent `0..1` or child `n[axis]-2..n[axis]-1`),
    /// returns `(axis, is_child, parent_c0, parent_c1, shift)`.
    fn dual_crossing_periodic(&self, a: u32, b: u32) -> Option<(usize, bool, u32, u32, [f64; 3])> {
        let (ia, ib) = (self.center_ijk(a)?, self.center_ijk(b)?);
        let axis = (0..3)
            .find(|&k| ia[k].abs_diff(ib[k]) == 1 && (0..3).all(|m| m == k || ia[m] == ib[m]))?;
        let (plo, phi) = self.per_axis[axis]?;
        let lo_idx = ia[axis].min(ib[axis]);
        let mut p0 = ia;
        let mut p1 = ia;
        p0[axis] = 0;
        p1[axis] = 1;
        let (c0, c1) = (
            self.center(p0[0], p0[1], p0[2]),
            self.center(p1[0], p1[1], p1[2]),
        );
        if lo_idx == 0 {
            Some((axis, false, c0, c1, [0.0; 3]))
        } else if lo_idx + 2 == self.n[axis] {
            let mut shift = [0.0; 3];
            shift[axis] = phi - plo;
            Some((axis, true, c0, c1, shift))
        } else {
            None
        }
    }
    /// The (up to 14) lattice neighbours of a vertex.
    fn neighbours(&self, v: u32, out: &mut Vec<u32>) {
        out.clear();
        let vi = v as usize;
        let n = self.n;
        if vi < self.n_corners {
            let (nx, ny) = (n[0] + 1, n[1] + 1);
            let (i, j, k) = (
                (vi % nx) as i64,
                ((vi / nx) % ny) as i64,
                (vi / (nx * ny)) as i64,
            );
            for (di, dj, dk) in [
                (-1i64, 0i64, 0i64),
                (1, 0, 0),
                (0, -1, 0),
                (0, 1, 0),
                (0, 0, -1),
                (0, 0, 1),
            ] {
                let (a, b, c) = (i + di, j + dj, k + dk);
                if a >= 0
                    && b >= 0
                    && c >= 0
                    && a <= n[0] as i64
                    && b <= n[1] as i64
                    && c <= n[2] as i64
                {
                    out.push(self.corner(a as usize, b as usize, c as usize));
                }
            }
            for (di, dj, dk) in [
                (-1i64, -1i64, -1i64),
                (0, -1, -1),
                (-1, 0, -1),
                (0, 0, -1),
                (-1, -1, 0),
                (0, -1, 0),
                (-1, 0, 0),
                (0, 0, 0),
            ] {
                let (a, b, c) = (i + di, j + dj, k + dk);
                if a >= 0
                    && b >= 0
                    && c >= 0
                    && a < n[0] as i64
                    && b < n[1] as i64
                    && c < n[2] as i64
                {
                    out.push(self.center(a as usize, b as usize, c as usize));
                }
            }
        } else {
            let c = vi - self.n_corners;
            let (i, j, k) = (
                (c % n[0]) as i64,
                ((c / n[0]) % n[1]) as i64,
                (c / (n[0] * n[1])) as i64,
            );
            for (di, dj, dk) in [
                (-1i64, 0i64, 0i64),
                (1, 0, 0),
                (0, -1, 0),
                (0, 1, 0),
                (0, 0, -1),
                (0, 0, 1),
            ] {
                let (a, b, cc) = (i + di, j + dj, k + dk);
                if a >= 0
                    && b >= 0
                    && cc >= 0
                    && a < n[0] as i64
                    && b < n[1] as i64
                    && cc < n[2] as i64
                {
                    out.push(self.center(a as usize, b as usize, cc as usize));
                }
            }
            for (di, dj, dk) in [
                (0i64, 0i64, 0i64),
                (1, 0, 0),
                (0, 1, 0),
                (1, 1, 0),
                (0, 0, 1),
                (1, 0, 1),
                (0, 1, 1),
                (1, 1, 1),
            ] {
                out.push(self.corner((i + di) as usize, (j + dj) as usize, (k + dk) as usize));
            }
        }
    }
}

/// Runs `f(range)` on fixed-size blocks of `0..n` in parallel and returns the results in order.
fn par_blocks<T: Send, F: Fn(std::ops::Range<usize>) -> T + Sync>(
    n: usize,
    min_block: usize,
    f: F,
) -> Vec<T> {
    if n == 0 {
        return Vec::new();
    }
    let chunk = min_block.max(1);
    let nchunks = n.div_ceil(chunk);
    let par = nchunks > 1 && crate::par::threads() > 1;
    crate::par::chunk_map(nchunks, par, |ci| {
        let start = ci * chunk;
        f(start..(start + chunk).min(n))
    })
}

/// The cutting surfaces: 0 is the boundary of the solid (the union of the regions); surface `1 + r` is the boundary of region `r` (only
/// when there are several regions). A point is inside a surface (-1) or outside it (+1), decided by the region at the point alone.
struct Surfaces<'a> {
    dom: &'a dyn Domain3,
    ns: usize,
    hmin: f64,
}

/// A point found by bisection on a segment: the middle of the final bracket, and the two ends of the bracket (on either side).
struct Cut {
    t: f64,
    p: [f64; 3],
    inside: [f64; 3],
    outside: [f64; 3],
}

const STENCIL26: [[f64; 3]; 26] = [
    [-1.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.0, -1.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, -1.0],
    [0.0, 0.0, 1.0],
    [-1.0, -1.0, 0.0],
    [-1.0, 1.0, 0.0],
    [1.0, -1.0, 0.0],
    [1.0, 1.0, 0.0],
    [-1.0, 0.0, -1.0],
    [-1.0, 0.0, 1.0],
    [1.0, 0.0, -1.0],
    [1.0, 0.0, 1.0],
    [0.0, -1.0, -1.0],
    [0.0, -1.0, 1.0],
    [0.0, 1.0, -1.0],
    [0.0, 1.0, 1.0],
    [-1.0, -1.0, -1.0],
    [-1.0, -1.0, 1.0],
    [-1.0, 1.0, -1.0],
    [-1.0, 1.0, 1.0],
    [1.0, -1.0, -1.0],
    [1.0, -1.0, 1.0],
    [1.0, 1.0, -1.0],
    [1.0, 1.0, 1.0],
];

impl Surfaces<'_> {
    fn sign(&self, s: usize, region: i32) -> i8 {
        if s == 0 {
            if region >= 0 {
                -1
            } else {
                1
            }
        } else if region == (s - 1) as i32 {
            -1
        } else {
            1
        }
    }
    fn region(&self, p: [f64; 3]) -> i32 {
        if let Some(r) = self.dom.region_at(p) {
            return r as i32;
        }
        // A point landing bit-exactly on a shared plane between two touching primitives can have
        // `sdf3 == 0` in both and return `None` from strict-interior `classify`. Probe a tiny
        // skew-symmetric pair `p +- eps * d`: on an internal interface both probes lie in solid
        // regions, whereas in exterior void or on the outer solid boundary at least one is `None`.
        let eps = 1e-11 * self.hmin;
        let d = [
            0.3292927799690708 * eps,
            0.5488212999484513 * eps,
            0.7683498199278318 * eps,
        ];
        if let Some(r_plus) = self.dom.region_at([p[0] + d[0], p[1] + d[1], p[2] + d[2]]) {
            if self
                .dom
                .region_at([p[0] - d[0], p[1] - d[1], p[2] - d[2]])
                .is_some()
            {
                return r_plus as i32;
            }
        }
        -1
    }
    fn class(&self, s: usize, p: [f64; 3]) -> i8 {
        self.sign(s, self.region(p))
    }
    /// Point on the segment `p0`-`p1` where the side of surface `s` changes (bisection); `inside` is the end of the final bracket on the
    /// side of `p0`. When `s > 0` and `(p0, p1)` lies on the outer solid boundary (`region < 0` on the unnudged boundary), bisects along a
    /// canonical inward-nudged parallel segment determined solely by `(p0, p1)` while placing `Cut::p` on `[p0, p1]`.
    fn bisect(&self, s: usize, p0: [f64; 3], p1: [f64; 3]) -> Cut {
        let mut nudge = [0.0f64; 3];
        if s > 0
            && (self.region(p0) < 0
                || self.region(p1) < 0
                || self.class(s, p0) == self.class(s, p1))
        {
            let eps = 1e-9 * self.hmin;
            let mut sum = [0.0f64; 3];
            let mut found_opp = None;
            for &d in &STENCIL26 {
                let q0 = [p0[0] + eps * d[0], p0[1] + eps * d[1], p0[2] + eps * d[2]];
                let q1 = [p1[0] + eps * d[0], p1[1] + eps * d[1], p1[2] + eps * d[2]];
                let (r0, r1) = (self.region(q0), self.region(q1));
                if r0 >= 0 && r1 >= 0 {
                    sum[0] += d[0];
                    sum[1] += d[1];
                    sum[2] += d[2];
                    if found_opp.is_none() && self.sign(s, r0) != self.sign(s, r1) {
                        found_opp = Some([eps * d[0], eps * d[1], eps * d[2]]);
                    }
                }
            }
            let sl = len3(sum);
            if sl > 0.0 {
                let cand = [eps * sum[0] / sl, eps * sum[1] / sl, eps * sum[2] / sl];
                let q0 = [p0[0] + cand[0], p0[1] + cand[1], p0[2] + cand[2]];
                let q1 = [p1[0] + cand[0], p1[1] + cand[1], p1[2] + cand[2]];
                if self.class(s, q0) != self.class(s, q1) {
                    nudge = cand;
                } else if let Some(opp) = found_opp {
                    nudge = opp;
                }
            } else if let Some(opp) = found_opp {
                nudge = opp;
            }
        }
        let q0 = [p0[0] + nudge[0], p0[1] + nudge[1], p0[2] + nudge[2]];
        let q1 = [p1[0] + nudge[0], p1[1] + nudge[1], p1[2] + nudge[2]];
        let c0 = self.class(s, q0);
        let (mut lo, mut hi) = (0.0f64, 1.0f64);
        let at_q = |t: f64| {
            [
                q0[0] + t * (q1[0] - q0[0]),
                q0[1] + t * (q1[1] - q0[1]),
                q0[2] + t * (q1[2] - q0[2]),
            ]
        };
        let at_p = |t: f64| {
            [
                p0[0] + t * (p1[0] - p0[0]),
                p0[1] + t * (p1[1] - p0[1]),
                p0[2] + t * (p1[2] - p0[2]),
            ]
        };
        for _ in 0..44 {
            let mid = 0.5 * (lo + hi);
            if self.class(s, at_q(mid)) == c0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = 0.5 * (lo + hi);
        Cut {
            t,
            p: at_p(t),
            inside: at_q(lo),
            outside: at_q(hi),
        }
    }
    /// Classes of a point found on a bracket: zero for every surface whose side changes across it (the surface it was found on, and any
    /// other that coincides there, such as the second boundary of an interface), the side for the others. On the outer solid boundary
    /// (`ra < 0` vs `rb >= 0`), interior region surfaces `s >= 1` take the sign of the adjacent solid region unless another solid region
    /// meets at a triple curve within `1e-8 * hmin` of `c.p`.
    fn cut_classes(&self, c: &Cut) -> SurfaceSigns {
        let (ra, rb) = (self.region(c.inside), self.region(c.outside));
        let mut cl = SurfaceSigns::zeros(self.ns);
        if self.ns > 1 && ((ra < 0) != (rb < 0)) {
            let r_solid = ra.max(rb);
            cl.set(0, 0);
            let eps = 1e-8 * self.hmin;
            let mut touch_other = false;
            for s in 1..self.ns {
                cl.set(s, self.sign(s, r_solid));
            }
            for &d in &STENCIL26 {
                let q = [
                    c.p[0] + eps * d[0],
                    c.p[1] + eps * d[1],
                    c.p[2] + eps * d[2],
                ];
                let rq = self.region(q);
                if rq >= 0 && rq != r_solid {
                    touch_other = true;
                    if 1 + (rq as usize) < self.ns {
                        cl.set(1 + rq as usize, 0);
                    }
                }
            }
            if touch_other && 1 + (r_solid as usize) < self.ns {
                cl.set(1 + r_solid as usize, 0);
            }
            return cl;
        }
        for (s, slot) in cl.as_mut_slice(self.ns).iter_mut().enumerate() {
            let (a, b) = (self.sign(s, ra), self.sign(s, rb));
            *slot = if a == b { a } else { 0 };
        }
        cl
    }
}

/// Meshes the model with tetrahedra. Cells carry `region_label`, boundary facets (outer faces and faces between regions) carry
/// `boundary_label`.
pub fn mesh_3d(dom: &dyn Domain3, spec: &Spec3d) -> Result<(CellMesh<3>, Report3d), String> {
    if !(spec.h > 0.0 && spec.h.is_finite()) {
        return Err("the element size must be positive".into());
    }
    if !(0.05..=0.45).contains(&spec.alpha) {
        return Err("alpha must be between 0.05 and 0.45".into());
    }
    let nreg = dom.n_regions();
    if nreg == 0 {
        return Err("the model has no region to mesh".into());
    }
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for r in 0..nreg as u32 {
        let (l, h) = dom.region_box(r);
        for k in 0..3 {
            lo[k] = lo[k].min(l[k]);
            hi[k] = hi[k].max(h[k]);
        }
    }
    let periodic_axes = dom.periodic_axes();
    let mut per_axis: [Option<(f64, f64)>; 3] = [None; 3];
    for pa in &periodic_axes {
        if pa.axis < 3 && pa.hi > pa.lo {
            per_axis[pa.axis] = Some((pa.lo, pa.hi));
            lo[pa.axis] = pa.lo;
            hi[pa.axis] = pa.hi;
        }
    }
    // lattice spacing per axis: a thin region gets a finer lattice across its thickness
    let mut h_axis = [spec.h; 3];
    if spec.min_layers > 0.0 {
        for r in 0..nreg as u32 {
            let (l, h) = dom.region_box(r);
            for k in 0..3 {
                let t = h[k] - l[k];
                if t > 0.0 && t < spec.min_layers * spec.h {
                    h_axis[k] = h_axis[k].min(t / spec.min_layers).max(0.25 * spec.h);
                }
            }
        }
    }
    let max_lattice_tets = DEFAULT_MAX_LATTICE_TETS.max(spec.max_cells.unwrap_or(0) as u128);
    let extents = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
    let min_cells = [0, 1, 2].map(|k| if per_axis[k].is_some() { 2.0 } else { 1.0 });
    let (n, hh, n_corners) = checked_lattice_dims(extents, h_axis, min_cells, max_lattice_tets)?;
    let lat = Lattice {
        n,
        origin: [lo[0] - hh[0], lo[1] - hh[1], lo[2] - hh[2]],
        h: hh,
        n_corners,
        per_axis,
    };
    let has_periodic = per_axis.iter().any(|x| x.is_some());
    let nv = lat.n_vertices();
    let ns = if nreg >= 2 { 1 + nreg } else { 1 };
    let hmin = hh[0].min(hh[1]).min(hh[2]);
    let sf = Surfaces { dom, ns, hmin };
    let alpha = spec.alpha;
    let mut tl = std::time::Instant::now();
    let mut lap = |what: &str| {
        crate::progress::lap(what, tl.elapsed().as_secs_f64());
        tl = std::time::Instant::now();
    };

    // 1. the region at every lattice vertex, and from it the class for every cutting surface: -1 inside, +1 outside
    let mut reg_lat: Vec<i32> = par_blocks(nv, 512, |r| {
        r.map(|v| sf.region(lat.pos(v as u32)))
            .collect::<Vec<i32>>()
    })
    .into_iter()
    .flatten()
    .collect();
    if has_periodic {
        for v in 0..lat.n_corners as u32 {
            let (p, _) = lat.parent_corner(v);
            if p != v {
                reg_lat[v as usize] = reg_lat[p as usize];
            }
        }
    }
    let mut cls: Vec<Vec<i8>> = (0..ns)
        .map(|s| reg_lat.iter().map(|&r| sf.sign(s, r)).collect())
        .collect();
    lap("  mesh3d: classify vertices");
    crate::progress::check()?;

    // 2. warp vertices that are within alpha of an edge length of a surface onto it
    let warps = par_blocks(nv, 512, |r| {
        let mut out: Vec<(u32, [f64; 3], SurfaceSigns)> = vec![];
        let mut nb = Vec::with_capacity(14);
        for v in r {
            let vu = v as u32;
            if has_periodic {
                if lat.parent_corner(vu).0 != vu {
                    continue;
                }
                if let Some(cijk) = lat.center_ijk(vu) {
                    if (0..3)
                        .any(|a| per_axis[a].is_some() && (cijk[a] == 0 || cijk[a] + 1 == n[a]))
                    {
                        continue;
                    }
                }
            }
            let pmask = if has_periodic {
                (lat.plane_mask(vu) >> 3) & 0b111
            } else {
                0
            };
            let pv = lat.pos(vu);
            if pmask != 0 {
                let mut pv_in = pv;
                for a in 0..3 {
                    if (pmask & (1 << a)) != 0 {
                        pv_in[a] = per_axis[a].unwrap().0 + 1e-11 * hh[a];
                    }
                }
                let r_in = sf.region(pv_in);
                lat.neighbours(vu, &mut nb);
                nb.retain(|&w| {
                    let Some(w_ijk) = lat.corner_ijk(w) else {
                        return false;
                    };
                    (0..3).all(|a| (pmask & (1 << a)) == 0 || w_ijk[a] == 1)
                });
                if r_in >= 0 {
                    let mut best: Option<(f64, Cut)> = None;
                    if ns > 1 {
                        let s_own = 1 + r_in as usize;
                        for &w in &nb {
                            let mut pw_in = lat.pos(w);
                            for a in 0..3 {
                                if (pmask & (1 << a)) != 0 {
                                    pw_in[a] = per_axis[a].unwrap().0 + 1e-11 * hh[a];
                                }
                            }
                            let rw = sf.region(pw_in);
                            if rw == r_in {
                                continue;
                            }
                            let elen = len3(sub3(pw_in, pv_in));
                            let pa = [
                                pv_in[0] + alpha * (pw_in[0] - pv_in[0]),
                                pv_in[1] + alpha * (pw_in[1] - pv_in[1]),
                                pv_in[2] + alpha * (pw_in[2] - pv_in[2]),
                            ];
                            if sf.class(s_own, pa) != -1 {
                                let c = sf.bisect(s_own, pv_in, pw_in);
                                if c.t < alpha {
                                    let d = c.t * elen;
                                    if best.as_ref().is_none_or(|(bd, _)| d < *bd) {
                                        best = Some((d, c));
                                    }
                                }
                            }
                        }
                    }
                    if let Some((_, mut c)) = best {
                        let mut cl = sf.cut_classes(&c);
                        cl.set(0, 0);
                        for a in 0..3 {
                            if (pmask & (1 << a)) != 0 {
                                c.p[a] = per_axis[a].unwrap().0;
                            }
                        }
                        out.push((vu, c.p, cl));
                    } else {
                        let mut cl = SurfaceSigns::zeros(ns);
                        cl.set(0, 0);
                        for (s, slot) in cl.as_mut_slice(ns).iter_mut().enumerate().skip(1) {
                            *slot = sf.sign(s, r_in);
                        }
                        out.push((vu, pv, cl));
                    }
                } else {
                    let mut best: Option<(f64, Cut)> = None;
                    for &w in &nb {
                        let mut pw_in = lat.pos(w);
                        for a in 0..3 {
                            if (pmask & (1 << a)) != 0 {
                                pw_in[a] = per_axis[a].unwrap().0 + 1e-11 * hh[a];
                            }
                        }
                        if sf.region(pw_in) < 0 {
                            continue;
                        }
                        let elen = len3(sub3(pw_in, pv_in));
                        let pa = [
                            pv_in[0] + alpha * (pw_in[0] - pv_in[0]),
                            pv_in[1] + alpha * (pw_in[1] - pv_in[1]),
                            pv_in[2] + alpha * (pw_in[2] - pv_in[2]),
                        ];
                        if sf.class(0, pa) != 1 {
                            let c = sf.bisect(0, pv_in, pw_in);
                            if c.t < alpha {
                                let d = c.t * elen;
                                if best.as_ref().is_none_or(|(bd, _)| d < *bd) {
                                    best = Some((d, c));
                                }
                            }
                        }
                    }
                    if let Some((_, mut c)) = best {
                        let mut cl = sf.cut_classes(&c);
                        cl.set(0, 0);
                        for a in 0..3 {
                            if (pmask & (1 << a)) != 0 {
                                c.p[a] = per_axis[a].unwrap().0;
                            }
                        }
                        out.push((vu, c.p, cl));
                    }
                }
                continue;
            }
            lat.neighbours(vu, &mut nb);
            // nearest cut point on an edge to an opposite-side vertex, over all surfaces
            let mut best: Option<(f64, Cut)> = None;
            for &w in &nb {
                let cw_all = |s: usize| cls[s][w as usize];
                if (0..ns).all(|s| cw_all(s) == cls[s][v]) {
                    continue;
                }
                let pw = lat.pos(w);
                let elen = len3(sub3(pw, pv));
                for s in 0..ns {
                    let (cv, cw) = (cls[s][v], cw_all(s));
                    if cw != cv {
                        let pa = [
                            pv[0] + alpha * (pw[0] - pv[0]),
                            pv[1] + alpha * (pw[1] - pv[1]),
                            pv[2] + alpha * (pw[2] - pv[2]),
                        ];
                        if sf.class(s, pa) != cv {
                            let c = sf.bisect(s, pv, pw);
                            if c.t < alpha {
                                let d = c.t * elen;
                                if best.as_ref().is_none_or(|(bd, _)| d < *bd) {
                                    best = Some((d, c));
                                }
                            }
                        }
                    }
                }
            }
            if let Some((_, c)) = best {
                out.push((vu, c.p, sf.cut_classes(&c)));
            }
        }
        out
    });
    let mut warped: HashMap<u32, [f64; 3]> = HashMap::new();
    for w in warps {
        for (v, c, cl) in w {
            warped.insert(v, c);
            for (s, col) in cls.iter_mut().enumerate() {
                col[v as usize] = cl.get(s);
            }
        }
    }
    if has_periodic {
        for v in 0..lat.n_corners as u32 {
            let (p, shift) = lat.parent_corner(v);
            if p != v {
                if let Some(&wp) = warped.get(&p) {
                    let mut wc = [wp[0] + shift[0], wp[1] + shift[1], wp[2] + shift[2]];
                    let mask = lat.plane_mask(v);
                    for a in 0..3 {
                        if let Some((plo, phi)) = per_axis[a] {
                            if (mask & (1 << a)) != 0 {
                                wc[a] = phi;
                            } else if (mask & (1 << (a + 3))) != 0 {
                                wc[a] = plo;
                            }
                        }
                    }
                    warped.insert(v, wc);
                }
                for col in cls.iter_mut() {
                    col[v as usize] = col[p as usize];
                }
            }
        }
    }
    // a warp that puts all four vertices of a lattice tetrahedron on one surface would leave a flat tetrahedron: undo the largest of the
    // warps in it, and repeat
    for _round in 0..6 {
        let flat = par_blocks(n[0] * n[1] * n[2], 256, |range| {
            let mut undo: Vec<u32> = vec![];
            for c in range {
                let (i, j, k) = (c % n[0], (c / n[0]) % n[1], c / (n[0] * n[1]));
                let a = lat.center(i, j, k);
                for axis in 0..3 {
                    let (b, corners): (u32, [u32; 4]) = match axis {
                        0 if i + 1 < n[0] => (
                            lat.center(i + 1, j, k),
                            [
                                lat.corner(i + 1, j, k),
                                lat.corner(i + 1, j + 1, k),
                                lat.corner(i + 1, j + 1, k + 1),
                                lat.corner(i + 1, j, k + 1),
                            ],
                        ),
                        1 if j + 1 < n[1] => (
                            lat.center(i, j + 1, k),
                            [
                                lat.corner(i, j + 1, k),
                                lat.corner(i + 1, j + 1, k),
                                lat.corner(i + 1, j + 1, k + 1),
                                lat.corner(i, j + 1, k + 1),
                            ],
                        ),
                        2 if k + 1 < n[2] => (
                            lat.center(i, j, k + 1),
                            [
                                lat.corner(i, j, k + 1),
                                lat.corner(i + 1, j, k + 1),
                                lat.corner(i + 1, j + 1, k + 1),
                                lat.corner(i, j + 1, k + 1),
                            ],
                        ),
                        _ => continue,
                    };
                    for e in 0..4 {
                        let v = [a, b, corners[e], corners[(e + 1) % 4]];
                        if !v.iter().any(|w| warped.contains_key(w)) {
                            continue;
                        }
                        let pp: Vec<[f64; 3]> = v
                            .iter()
                            .map(|&w| warped.get(&w).copied().unwrap_or_else(|| lat.pos(w)))
                            .collect();
                        let vol = det3(sub3(pp[1], pp[0]), sub3(pp[2], pp[0]), sub3(pp[3], pp[0]))
                            .abs()
                            / 6.0;
                        if vol < 2e-3 * hmin * hmin * hmin {
                            // the warped vertex that moved furthest
                            let mut best: Option<(f64, u32)> = None;
                            for &w in &v {
                                if let Some(p) = warped.get(&w) {
                                    let d = len3(sub3(*p, lat.pos(w)));
                                    if best.is_none_or(|(bd, _)| d > bd) {
                                        best = Some((d, w));
                                    }
                                }
                            }
                            if let Some((_, w)) = best {
                                undo.push(w);
                            }
                        }
                    }
                }
            }
            undo
        });
        let mut undo: Vec<u32> = flat.into_iter().flatten().collect();
        undo.sort_unstable();
        undo.dedup();
        if undo.is_empty() {
            break;
        }
        if has_periodic {
            let undo_parents: HashSet<u32> = undo
                .iter()
                .filter(|&&w| (w as usize) < lat.n_corners && lat.plane_mask(w) != 0)
                .map(|&w| lat.parent_corner(w).0)
                .collect();
            if !undo_parents.is_empty() {
                for v in 0..lat.n_corners as u32 {
                    if lat.plane_mask(v) != 0 && undo_parents.contains(&lat.parent_corner(v).0) {
                        undo.push(v);
                    }
                }
            }
            let extra_centers: Vec<u32> = undo
                .iter()
                .filter_map(|&w| {
                    let ijk = lat.center_ijk(w)?;
                    let mut twins = Vec::new();
                    for a in 0..3 {
                        if per_axis[a].is_some() {
                            let mut t = ijk;
                            if ijk[a] == 0 {
                                t[a] = n[a] - 1;
                                twins.push(lat.center(t[0], t[1], t[2]));
                            } else if ijk[a] + 1 == n[a] {
                                t[a] = 0;
                                twins.push(lat.center(t[0], t[1], t[2]));
                            } else if ijk[a] == 1 {
                                t[a] = n[a] - 2;
                                twins.push(lat.center(t[0], t[1], t[2]));
                            } else if ijk[a] + 2 == n[a] {
                                t[a] = 1;
                                twins.push(lat.center(t[0], t[1], t[2]));
                            }
                        }
                    }
                    Some(twins)
                })
                .flatten()
                .collect();
            undo.extend(extra_centers);
            undo.sort_unstable();
            undo.dedup();
        }
        for w in undo {
            warped.remove(&w);
            for (s, col) in cls.iter_mut().enumerate() {
                col[w as usize] = sf.sign(s, reg_lat[w as usize]);
            }
        }
    }
    if has_periodic {
        for a in 0..3 {
            if per_axis[a].is_none() {
                continue;
            }
            for c in 0..(n[0] * n[1] * n[2]) {
                let ijk = [c % n[0], (c / n[0]) % n[1], c / (n[0] * n[1])];
                let mate_idx = if ijk[a] == 0 {
                    Some(n[a] - 1)
                } else if ijk[a] == 1 {
                    Some(n[a] - 2)
                } else {
                    None
                };
                let Some(ma) = mate_idx else {
                    continue;
                };
                let mut t = ijk;
                t[a] = ma;
                let (c_lo, c_hi) = (
                    lat.center(ijk[0], ijk[1], ijk[2]),
                    lat.center(t[0], t[1], t[2]),
                );
                if (0..ns).any(|s| cls[s][c_lo as usize] != cls[s][c_hi as usize]) {
                    for w in [c_lo, c_hi] {
                        warped.remove(&w);
                        for (s, col) in cls.iter_mut().enumerate() {
                            col[w as usize] = sf.sign(s, reg_lat[w as usize]);
                        }
                    }
                }
            }
        }
    }
    let n_warped = warped.len();
    lap("  mesh3d: warp");
    crate::progress::check()?;
    let pos_of = |v: u32| -> [f64; 3] { warped.get(&v).copied().unwrap_or_else(|| lat.pos(v)) };
    // a lattice vertex that was not moved lies strictly inside the region it was classified in
    let known_region = |v: u32| -> i32 {
        if warped.contains_key(&v) {
            -2
        } else {
            reg_lat[v as usize]
        }
    };

    // 3. generate tetrahedra: whole ones in the interior, cut pieces next to the surfaces
    struct Part {
        inner: Vec<([u32; 4], i32)>,
        surf: Vec<([u64; 4], i32)>,
        /// cut points made here: (id, position, canon_id, plane_mask)
        cuts: Vec<(u64, [f64; 3], u64, u8)>,
    }
    let make_v = |v: u32| -> V {
        let mut cl = SurfaceSigns::zeros(ns);
        for (s, slot) in cl.as_mut_slice(ns).iter_mut().enumerate() {
            *slot = cls[s][v as usize];
        }
        let pmask = if has_periodic { lat.plane_mask(v) } else { 0 };
        let (canon_id, p_canon) = if pmask != 0 {
            let (vp, _) = lat.parent_corner(v);
            (vp as u64, pos_of(vp))
        } else {
            (v as u64, pos_of(v))
        };
        V {
            id: v as u64,
            canon_id,
            plane_mask: pmask,
            p: pos_of(v),
            p_canon,
            cl,
            reg: known_region(v),
        }
    };
    let parts = par_blocks(n[0] * n[1] * n[2], 256, |range| {
        let mut part = Part {
            inner: vec![],
            surf: vec![],
            cuts: vec![],
        };
        let mut pieces: Vec<[V; 4]> = vec![];
        let mut next: Vec<[V; 4]> = vec![];
        for c in range {
            let (i, j, k) = (c % n[0], (c / n[0]) % n[1], c / (n[0] * n[1]));
            let a = lat.center(i, j, k);
            for axis in 0..3 {
                let (b, corners): (u32, [u32; 4]) = match axis {
                    0 if i + 1 < n[0] => (
                        lat.center(i + 1, j, k),
                        [
                            lat.corner(i + 1, j, k),
                            lat.corner(i + 1, j + 1, k),
                            lat.corner(i + 1, j + 1, k + 1),
                            lat.corner(i + 1, j, k + 1),
                        ],
                    ),
                    1 if j + 1 < n[1] => (
                        lat.center(i, j + 1, k),
                        [
                            lat.corner(i, j + 1, k),
                            lat.corner(i + 1, j + 1, k),
                            lat.corner(i + 1, j + 1, k + 1),
                            lat.corner(i, j + 1, k + 1),
                        ],
                    ),
                    2 if k + 1 < n[2] => (
                        lat.center(i, j, k + 1),
                        [
                            lat.corner(i, j, k + 1),
                            lat.corner(i + 1, j, k + 1),
                            lat.corner(i + 1, j + 1, k + 1),
                            lat.corner(i, j + 1, k + 1),
                        ],
                    ),
                    _ => continue,
                };
                for e in 0..4 {
                    let v = [a, b, corners[e], corners[(e + 1) % 4]];
                    // the solid: nothing inside, nothing to cut, or cut
                    let c0 = [
                        cls[0][v[0] as usize],
                        cls[0][v[1] as usize],
                        cls[0][v[2] as usize],
                        cls[0][v[3] as usize],
                    ];
                    if c0.iter().all(|&x| x >= 0) {
                        continue;
                    }
                    // does any surface cross this tetrahedron?
                    let mut straddles = c0.iter().any(|&x| x > 0);
                    for s in 1..ns {
                        let (mut ni, mut no) = (0, 0);
                        for &w in &v {
                            match cls[s][w as usize] {
                                -1 => ni += 1,
                                1 => no += 1,
                                _ => {}
                            }
                        }
                        if ni > 0 && no > 0 {
                            straddles = true;
                        }
                    }
                    if !straddles {
                        let region = v
                            .iter()
                            .map(|&w| known_region(w))
                            .find(|&r| r >= 0)
                            .unwrap_or(-1);
                        part.inner.push((v, region));
                        continue;
                    }
                    pieces.clear();
                    pieces.push([make_v(v[0]), make_v(v[1]), make_v(v[2]), make_v(v[3])]);
                    for s in 0..ns {
                        if s > 0 {
                            let (mut has_neg, mut has_pos, mut has_zero) = (false, false, false);
                            for t in pieces.iter() {
                                for k in 0..4 {
                                    match t[k].cl.get(s) {
                                        -1 => has_neg = true,
                                        1 => has_pos = true,
                                        _ => has_zero = true,
                                    }
                                }
                            }
                            if (!has_neg && !has_zero) || (!has_pos && !has_zero) {
                                continue;
                            }
                        }
                        next.clear();
                        for t in pieces.iter() {
                            let sides: &[i8] = if s == 0 { &[-1] } else { &[-1, 1] };
                            for &side in sides {
                                clip_piece(&sf, &lat, s, side, t, &mut part.cuts, &mut next);
                            }
                        }
                        std::mem::swap(&mut pieces, &mut next);
                        if pieces.is_empty() {
                            break;
                        }
                    }
                    for t in &pieces {
                        let region = t.iter().map(|w| w.reg).find(|&r| r >= 0).unwrap_or(-1);
                        if t.iter().all(|w| w.id & TAG == 0) {
                            part.inner.push((
                                [
                                    t[0].id as u32,
                                    t[1].id as u32,
                                    t[2].id as u32,
                                    t[3].id as u32,
                                ],
                                region,
                            ));
                        } else {
                            part.surf
                                .push(([t[0].id, t[1].id, t[2].id, t[3].id], region));
                        }
                    }
                }
            }
        }
        part
    });
    lap("  mesh3d: tetrahedra");
    crate::progress::check()?;

    // 4. number the vertices: used lattice vertices, then the cut points
    let mut used = vec![false; nv];
    let mut cut_list: Vec<(u64, [f64; 3], u64, u8)> = vec![];
    for p in &parts {
        for (t, _) in &p.inner {
            for &v in t {
                used[v as usize] = true;
            }
        }
        for (t, _) in &p.surf {
            for &k in t {
                if k & TAG == 0 {
                    used[k as usize] = true;
                }
            }
        }
        cut_list.extend(p.cuts.iter().copied());
    }
    // the same cut point made by two blocks may differ in the last bits (bisected from either end): keep the smallest, so that the choice does
    // not depend on how the lattice was divided into blocks, that is on the number of threads (ADR 11)
    cut_list.sort_unstable_by(|a, b| {
        a.0.cmp(&b.0).then_with(|| {
            a.1[0]
                .total_cmp(&b.1[0])
                .then_with(|| a.1[1].total_cmp(&b.1[1]))
                .then_with(|| a.1[2].total_cmp(&b.1[2]))
        })
    });
    cut_list.dedup_by_key(|c| c.0);
    if has_periodic {
        let mut parent_cut_pos: HashMap<u64, [f64; 3]> = HashMap::new();
        for &(_, p, ckey, pmask) in &cut_list {
            if pmask != 0 && (pmask & 0b111) == 0 {
                parent_cut_pos.insert(ckey, p);
            }
        }
        for entry in &mut cut_list {
            let pmask = entry.3;
            if (pmask & 0b111) != 0 {
                if let Some(&pp) = parent_cut_pos.get(&entry.2) {
                    let mut p = pp;
                    for a in 0..3 {
                        if let Some((plo, phi)) = per_axis[a] {
                            if (pmask & (1 << a)) != 0 {
                                p[a] = phi;
                            } else if (pmask & (1 << (a + 3))) != 0 {
                                p[a] = plo;
                            }
                        }
                    }
                    entry.1 = p;
                }
            }
        }
    }
    let n_cuts = cut_list.len();
    let mut remap = vec![u32::MAX; nv];
    let mut points: Vec<[f64; 3]> = Vec::new();
    // a vertex may lie on a boundary or an interface: a lattice vertex that was moved or whose classes include a zero, and every cut point
    let mut vflag: Vec<bool> = vec![];
    let mut v_plane_mask: Vec<u8> = vec![];
    let mut v_canon_key: Vec<u64> = vec![];
    let mut next_id = 0u32;
    for v in 0..nv {
        if used[v] {
            remap[v] = next_id;
            next_id += 1;
            points.push(pos_of(v as u32));
            vflag.push((0..ns).any(|s| cls[s][v] == 0));
            let pmask = if has_periodic {
                lat.plane_mask(v as u32)
            } else {
                0
            };
            v_plane_mask.push(pmask);
            v_canon_key.push(if pmask != 0 {
                lat.parent_corner(v as u32).0 as u64
            } else {
                v as u64
            });
        }
    }
    let n_lattice_used = next_id as usize;
    for &(_, p, ckey, pmask) in &cut_list {
        points.push(p);
        vflag.push(true);
        v_plane_mask.push(pmask);
        v_canon_key.push(ckey);
    }
    let vid = |k: u64| -> u32 {
        if k & TAG != 0 {
            n_lattice_used as u32
                + cut_list
                    .binary_search_by_key(&k, |c| c.0)
                    .expect("cut point present") as u32
        } else {
            remap[k as usize]
        }
    };
    lap("  mesh3d: numbering, cut points");
    crate::progress::check()?;

    // 5. cells (oriented) with their regions
    let mut raw: Vec<([u32; 4], i32)> =
        Vec::with_capacity(parts.iter().map(|p| p.inner.len() + p.surf.len()).sum());
    // all whole tetrahedra, then all cut ones, each in lattice order: the order must not depend on how the lattice was divided into blocks
    // (that is, on the number of threads), or the numbering of cells would (ADR 11)
    for p in &parts {
        for (t, r) in &p.inner {
            raw.push((
                [
                    remap[t[0] as usize],
                    remap[t[1] as usize],
                    remap[t[2] as usize],
                    remap[t[3] as usize],
                ],
                *r,
            ));
        }
    }
    for p in &parts {
        for (t, r) in &p.surf {
            raw.push(([vid(t[0]), vid(t[1]), vid(t[2]), vid(t[3])], *r));
        }
    }
    drop(parts);
    let pts = &points;
    let blocks = par_blocks(raw.len(), 512, |range| {
        let mut out: Vec<([u32; 4], i32)> = Vec::with_capacity(range.len());
        for c in range {
            let (mut t, mut region) = raw[c];
            let q = t.map(|v| pts[v as usize]);
            if det3(sub3(q[1], q[0]), sub3(q[2], q[0]), sub3(q[3], q[0])) < 0.0 {
                t.swap(1, 2);
            }
            if region < 0 {
                region = resolve_region(dom, &q);
            }
            if region >= 0 {
                out.push((t, region));
            }
        }
        out
    });
    let mut cells: Vec<([u32; 4], i32)> = blocks.into_iter().flatten().collect();
    drop(raw);

    // 5b. weld vertices that coincide to rounding. A surface of the model that lies on a lattice plane (a layer interface, a face of
    // the window of an absorbing layer) warps the lattice vertices onto it and also cuts the edges next to them, so a cut point can be
    // a few ulp away from a warped vertex; the cells between the two are slivers of zero volume. Welding the ends of every edge that is
    // shorter than `eps` removes them without touching a cell of ordinary size (ADR 52).
    let eps2 = (1e-8 * hmin).powi(2);
    let close: Vec<Vec<(u32, u32)>> = par_blocks(cells.len(), 512, |r| {
        let mut out = vec![];
        for c in r {
            let t = cells[c].0;
            for i in 0..4 {
                for j in i + 1..4 {
                    let (a, b) = (points[t[i] as usize], points[t[j] as usize]);
                    if (a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2) < eps2
                    {
                        out.push((t[i].min(t[j]), t[i].max(t[j])));
                    }
                }
            }
        }
        out
    });
    if close.iter().any(|b| !b.is_empty()) {
        let mut weld_pairs: Vec<(u32, u32)> = close.into_iter().flatten().collect();
        if has_periodic {
            let mut by_canon: HashMap<u64, Vec<u32>> = HashMap::new();
            for u in 0..points.len() as u32 {
                if v_plane_mask[u as usize] != 0 {
                    by_canon.entry(v_canon_key[u as usize]).or_default().push(u);
                }
            }
            // Propagate welds across `v_canon_key` equivalence classes so periodic twin edges never collapse asymmetrically,
            // including multi-periodic corner-to-face pairs where child-bit masks differ (`(ma & mb) != 0` + proximity).
            let mut extra_pairs: Vec<(u32, u32)> = Vec::new();
            let twin_eps2 = 16.0 * eps2;
            for &(a, b) in &weld_pairs {
                let (ma, mb) = (v_plane_mask[a as usize], v_plane_mask[b as usize]);
                if (ma & mb) == 0 {
                    continue;
                }
                let (ca, cb) = (v_canon_key[a as usize], v_canon_key[b as usize]);
                let (Some(ta), Some(tb)) = (by_canon.get(&ca), by_canon.get(&cb)) else {
                    continue;
                };
                for &ua in ta {
                    for &ub in tb {
                        if ua == ub || (v_plane_mask[ua as usize] & v_plane_mask[ub as usize]) == 0
                        {
                            continue;
                        }
                        let (pa, pb) = (points[ua as usize], points[ub as usize]);
                        let d2 = (pa[0] - pb[0]).powi(2)
                            + (pa[1] - pb[1]).powi(2)
                            + (pa[2] - pb[2]).powi(2);
                        if d2 < twin_eps2
                            || (v_plane_mask[ua as usize] & 0b111)
                                == (v_plane_mask[ub as usize] & 0b111)
                        {
                            extra_pairs.push((ua.min(ub), ua.max(ub)));
                        }
                    }
                }
            }
            weld_pairs.extend(extra_pairs);
            weld_pairs.sort_unstable();
            weld_pairs.dedup();
        }
        let plane_rank = |u: u32| -> u8 {
            let m = v_plane_mask[u as usize];
            ((m | (m >> 3)) & 0b111).count_ones() as u8
        };
        // Return true if `a` should be the surviving representative over `b`.
        let prefers = |a: u32, b: u32| -> bool {
            let (ra, rb) = (plane_rank(a), plane_rank(b));
            if ra != rb {
                ra > rb
            } else {
                (v_canon_key[a as usize], a) < (v_canon_key[b as usize], b)
            }
        };
        let orig_points = points.clone();
        let orig_vflag = vflag.clone();
        let find = |rep: &mut Vec<u32>, mut x: u32| {
            while rep[x as usize] != x {
                rep[x as usize] = rep[rep[x as usize] as usize];
                x = rep[x as usize];
            }
            x
        };
        let mut active_pairs = weld_pairs;
        let final_kept = loop {
            let mut trial_points = orig_points.clone();
            let mut trial_vflag = orig_vflag.clone();
            let mut rep: Vec<u32> = (0..trial_points.len() as u32).collect();
            for &(a, b) in &active_pairs {
                let (ra, rb) = (find(&mut rep, a), find(&mut rep, b));
                if ra != rb {
                    if prefers(ra, rb) {
                        rep[rb as usize] = ra;
                    } else {
                        rep[ra as usize] = rb;
                    }
                }
            }
            for v in 0..trial_points.len() as u32 {
                let r = find(&mut rep, v);
                if r != v && trial_vflag[v as usize] {
                    trial_vflag[r as usize] = true;
                }
            }
            if has_periodic {
                let mut parent_rep_pos: HashMap<u64, [f64; 3]> = HashMap::new();
                for u in 0..trial_points.len() as u32 {
                    if find(&mut rep, u) == u
                        && v_plane_mask[u as usize] != 0
                        && (v_plane_mask[u as usize] & 0b111) == 0
                    {
                        parent_rep_pos.insert(v_canon_key[u as usize], trial_points[u as usize]);
                    }
                }
                for u in 0..trial_points.len() as u32 {
                    let mask = v_plane_mask[u as usize];
                    if find(&mut rep, u) == u && (mask & 0b111) != 0 {
                        if let Some(&pp) = parent_rep_pos.get(&v_canon_key[u as usize]) {
                            let mut p = pp;
                            for a in 0..3 {
                                if let Some((plo, phi)) = per_axis[a] {
                                    if (mask & (1 << a)) != 0 {
                                        p[a] = phi;
                                    } else if (mask & (1 << (a + 3))) != 0 {
                                        p[a] = plo;
                                    }
                                }
                            }
                            trial_points[u as usize] = p;
                        }
                    }
                }
            }
            let mut blocked_roots: HashSet<u32> = HashSet::new();
            let mut blocked_canon: HashSet<u64> = HashSet::new();
            let mut kept = Vec::with_capacity(cells.len());
            for &(t_orig, r) in &cells {
                let t = t_orig.map(|v| find(&mut rep, v));
                if (0..4).all(|i| (i + 1..4).all(|j| t[i] != t[j])) {
                    let q = t.map(|v| trial_points[v as usize]);
                    let det = det3(sub3(q[1], q[0]), sub3(q[2], q[0]), sub3(q[3], q[0]));
                    let q0 = t_orig.map(|v| orig_points[v as usize]);
                    let det0 = det3(sub3(q0[1], q0[0]), sub3(q0[2], q0[0]), sub3(q0[3], q0[0]));
                    // Roll back welds whose surviving non-degenerate tetrahedron becomes zero-volume or inverted (`det <= 0.0`).
                    if !(det > 0.0) && (det0 > 0.0 || t != t_orig) {
                        for &v in &t {
                            blocked_roots.insert(v);
                            if has_periodic && v_plane_mask[v as usize] != 0 {
                                blocked_canon.insert(v_canon_key[v as usize]);
                            }
                        }
                        for &v in &t_orig {
                            let rv = find(&mut rep, v);
                            blocked_roots.insert(rv);
                            if has_periodic && v_plane_mask[v as usize] != 0 {
                                blocked_canon.insert(v_canon_key[v as usize]);
                            }
                        }
                    } else {
                        kept.push((t, r));
                    }
                }
            }
            if blocked_roots.is_empty() || active_pairs.is_empty() {
                points = trial_points;
                vflag = trial_vflag;
                break kept;
            }
            let prev_len = active_pairs.len();
            active_pairs.retain(|&(a, b)| {
                let ra = find(&mut rep, a);
                let rb = find(&mut rep, b);
                !blocked_roots.contains(&ra)
                    && !blocked_roots.contains(&rb)
                    && (!has_periodic
                        || (!blocked_canon.contains(&v_canon_key[a as usize])
                            && !blocked_canon.contains(&v_canon_key[b as usize])))
            });
            if active_pairs.len() == prev_len {
                points = orig_points;
                vflag = orig_vflag;
                break cells.clone();
            }
        };
        cells = final_kept;
    }

    // 6. boundary facets: faces of cells with the void on the other side, and faces between cells of different regions. Such a face has
    // all three vertices on a surface.
    let mut keyed: Vec<([u32; 3], u32, u8)> = vec![];
    for (c, (t, _)) in cells.iter().enumerate() {
        if t.iter().filter(|&&v| vflag[v as usize]).count() < 3 {
            continue;
        }
        for skip in 0..4 {
            let f = [(skip + 1) & 3, (skip + 2) & 3, (skip + 3) & 3].map(|i| t[i]);
            if f.iter().all(|&v| vflag[v as usize]) {
                let mut k = f;
                k.sort_unstable();
                keyed.push((k, c as u32, skip as u8));
            }
        }
    }
    keyed.sort_unstable();
    // (outward triple of the first cell, regions on its two sides)
    let mut facets: Vec<([u32; 3], Option<u32>, Option<u32>)> = vec![];
    let mut i = 0;
    while i < keyed.len() {
        let mut j = i + 1;
        while j < keyed.len() && keyed[j].0 == keyed[i].0 {
            j += 1;
        }
        let outward = |&(_, c, skip): &([u32; 3], u32, u8)| -> [u32; 3] {
            let t = cells[c as usize].0;
            let mut f = [0u32; 3];
            let mut m = 0;
            for (q, &v) in t.iter().enumerate() {
                if q != skip as usize {
                    f[m] = v;
                    m += 1;
                }
            }
            let (a, b, cc, d) = (
                points[f[0] as usize],
                points[f[1] as usize],
                points[f[2] as usize],
                points[t[skip as usize] as usize],
            );
            // the normal (b - a) x (c - a) must point away from the opposite vertex
            if det3(sub3(b, a), sub3(cc, a), sub3(d, a)) > 0.0 {
                f.swap(1, 2);
            }
            f
        };
        if j - i == 1 {
            let r = cells[keyed[i].1 as usize].1;
            facets.push((outward(&keyed[i]), Some(r as u32), None));
        } else if j - i == 2 {
            let (r1, r2) = (
                cells[keyed[i].1 as usize].1,
                cells[keyed[i + 1].1 as usize].1,
            );
            if r1 != r2 {
                let first = if r1 < r2 { i } else { i + 1 };
                facets.push((
                    outward(&keyed[first]),
                    Some(r1.min(r2) as u32),
                    Some(r1.max(r2) as u32),
                ));
            }
        }
        i = j;
    }
    drop(keyed);
    let flabels: Vec<i32> = par_blocks(facets.len(), 512, |r| {
        r.map(|f| {
            let (tri, a, b) = &facets[f];
            dom.boundary_label_tri(
                [
                    points[tri[0] as usize],
                    points[tri[1] as usize],
                    points[tri[2] as usize],
                ],
                *a,
                *b,
            )
        })
        .collect::<Vec<i32>>()
    })
    .into_iter()
    .flatten()
    .collect();
    lap("  mesh3d: cells, labels, facets");
    crate::progress::check()?;

    // 7. the native mesh; vertices that no cell uses (cells dropped for having no region) are left out
    let mut new_id = vec![u32::MAX; points.len()];
    let mut mesh = CellMesh::<3>::new();
    for (t, _) in &cells {
        for &v in t {
            if new_id[v as usize] == u32::MAX {
                new_id[v as usize] = 0;
            }
        }
    }
    for (v, slot) in new_id.iter_mut().enumerate() {
        if *slot == 0 {
            *slot = mesh.points.len() as u32;
            mesh.points.push(points[v]);
        }
    }
    for (t, r) in &cells {
        mesh.push_cell(
            CellType::Tet,
            &t.map(|v| new_id[v as usize]),
            dom.region_label(*r as u32),
        );
    }
    for ((tri, _, _), &l) in facets.iter().zip(&flabels) {
        mesh.push_facet(&tri.map(|v| new_id[v as usize]), l);
    }
    let mut report = Report3d {
        lattice_vertices: nv,
        warped: n_warped,
        cut_points: n_cuts,
        cells: mesh.n_cells(),
        refined: 0,
        curve: None,
    };

    // 8. local refinement inside regions that ask for a finer element size
    let local: Vec<(u32, f64)> = (0..nreg as u32)
        .filter_map(|r| {
            dom.region_size(r)
                .filter(|&hb| hb > 0.0 && hb < 0.999 * spec.h)
                .map(|hb| (r, hb))
        })
        .collect();
    let faces = dom.asks_size_at();
    if local.is_empty() && !faces {
        crate::mesh::SimplexMesh::from_cells(&mesh)?.check()?;
        return Ok((mesh, report));
    }
    let size = |p: [f64; 3]| -> f64 {
        let s = match dom.region_at(p) {
            Some(r) => local.iter().find(|l| l.0 == r).map_or(spec.h, |l| l.1),
            None => spec.h,
        };
        // the sizes of faces (ADR 83): graded away from the face
        if faces {
            dom.size_at(p).map_or(s, |f| s.min(f))
        } else {
            s
        }
    };
    let project =
        |mid: [f64; 3], pa: [f64; 3], pb: [f64; 3], _kind: super::refine3d::EdgeKind| -> [f64; 3] {
            let len = len3(sub3(pb, pa));
            match dom.project_edge(mid, pa, pb) {
                Some(q) if len3(sub3(q, mid)) <= 0.5 * len => q,
                _ => mid,
            }
        };
    let refine_cap = spec.max_cells.unwrap_or(60_000_000 / 12);
    let (mesh, rr) = super::refine3d::refine_to_size_periodic(
        &mesh,
        &size,
        &project,
        1.3,
        refine_cap,
        &periodic_axes,
    )?;
    if let Some(mc) = spec.max_cells {
        if mesh.n_cells() > mc {
            return Err(format!(
                "3D mesh exceeds max_cells limit: cells={} > max_cells={mc}",
                mesh.n_cells()
            ));
        }
    }
    report.cells = rr.cells_after;
    report.refined = rr.bisections;
    lap("  mesh3d: local refinement");
    crate::progress::check()?;
    crate::mesh::SimplexMesh::from_cells(&mesh)?.check()?;
    Ok((mesh, report))
}

/// The region of a piece none of whose vertices is known to lie in one: the region at the centroid, else at points between the centroid
/// and the corners. `-1` if all of them are in the void (a sliver outside the model).
fn resolve_region(dom: &dyn Domain3, q: &[[f64; 3]; 4]) -> i32 {
    let cen = [
        (q[0][0] + q[1][0] + q[2][0] + q[3][0]) / 4.0,
        (q[0][1] + q[1][1] + q[2][1] + q[3][1]) / 4.0,
        (q[0][2] + q[1][2] + q[2][2] + q[3][2]) / 4.0,
    ];
    if let Some(r) = dom.region_at(cen) {
        return r as i32;
    }
    for f in [0.25, 0.5, 0.75] {
        for p in q {
            let x = [
                cen[0] + f * (p[0] - cen[0]),
                cen[1] + f * (p[1] - cen[1]),
                cen[2] + f * (p[2] - cen[2]),
            ];
            if let Some(r) = dom.region_at(x) {
                return r as i32;
            }
        }
    }
    -1
}

/// Cuts a tetrahedron (given as four vertices) along surface `s` and keeps the part on `side` (-1: inside the surface, +1: outside);
/// vertices on the surface count for both sides.
fn clip_piece(
    sf: &Surfaces,
    lat: &Lattice,
    s: usize,
    side: i8,
    t: &[V; 4],
    cuts: &mut Vec<(u64, [f64; 3], u64, u8)>,
    out: &mut Vec<[V; 4]>,
) {
    let (mut ins, mut outs, mut ons): (Vec<V>, Vec<V>, Vec<V>) = (vec![], vec![], vec![]);
    for k in 0..4 {
        let c = t[k].cl.get(s);
        if c == side {
            ins.push(t[k].clone());
        } else if c == -side {
            outs.push(t[k].clone());
        } else {
            ons.push(t[k].clone());
        }
    }
    if ins.is_empty() && outs.is_empty() {
        let vol6 = det3(
            sub3(t[1].p, t[0].p),
            sub3(t[2].p, t[0].p),
            sub3(t[3].p, t[0].p),
        )
        .abs();
        let h_min = lat.h[0].min(lat.h[1]).min(lat.h[2]);
        if vol6 > 1e-6 * h_min * h_min * h_min {
            let cen = [
                0.25 * (t[0].p[0] + t[1].p[0] + t[2].p[0] + t[3].p[0]),
                0.25 * (t[0].p[1] + t[1].p[1] + t[2].p[1] + t[3].p[1]),
                0.25 * (t[0].p[2] + t[1].p[2] + t[2].p[2] + t[3].p[2]),
            ];
            if sf.class(s, cen) == side {
                out.push(t.clone());
            }
        }
        return;
    }
    if ins.is_empty() {
        return;
    }
    if outs.is_empty() {
        out.push(t.clone());
        return;
    }
    let mut cut = |a: &V, b: &V| -> V {
        if s == 0 && (a.id & TAG == 0) && (b.id & TAG == 0) {
            if let Some((axis, is_child, c0, c1, shift)) =
                lat.dual_crossing_periodic(a.id as u32, b.id as u32)
            {
                let mut cp = sf.bisect(0, lat.pos(c0), lat.pos(c1));
                if (cp.t - 0.5).abs() <= 1e-5 {
                    let (plo, phi) = lat.per_axis[axis].unwrap();
                    cp.p[axis] = plo;
                    let p_canon = cp.p;
                    let cl = sf.cut_classes(&cp);
                    let canon_id = cut_id(c0 as u64, c1 as u64, 0);
                    let id = cut_id(a.id, b.id, 0);
                    let (p, pmask) = if is_child {
                        let mut q = [
                            p_canon[0] + shift[0],
                            p_canon[1] + shift[1],
                            p_canon[2] + shift[2],
                        ];
                        q[axis] = phi;
                        (q, 1u8 << axis)
                    } else {
                        (p_canon, 1u8 << (axis + 3))
                    };
                    cuts.push((id, p, canon_id, pmask));
                    return V {
                        id,
                        canon_id,
                        plane_mask: pmask,
                        p,
                        p_canon,
                        cl,
                        reg: -2,
                    };
                }
            }
        }
        let shared_planes = a.plane_mask & b.plane_mask;
        let shared_child = shared_planes & 0b111;
        let (lo, hi) = if (a.canon_id, a.id) < (b.canon_id, b.id) {
            (a, b)
        } else {
            (b, a)
        };
        let id = cut_id(lo.id, hi.id, s);
        let canon_id = if shared_planes != 0 && lo.canon_id != hi.canon_id {
            cut_id(lo.canon_id, hi.canon_id, s)
        } else {
            id
        };
        if shared_planes != 0 {
            // Bisect strictly once in canonical parent-plane coordinates (`lo.p_canon`..`hi.p_canon`),
            // then derive child periodic coordinates via `p_child = p_parent + exact_shift` (`p[axis] = phi`).
            let mut p0 = lo.p_canon;
            let mut p1 = hi.p_canon;
            let active_axes = (shared_planes | (shared_planes >> 3)) & 0b111;
            for k in 0..3 {
                if (active_axes & (1 << k)) != 0 {
                    if let Some((plo, _)) = lat.per_axis[k] {
                        p0[k] = plo + 1e-11 * lat.h[k];
                        p1[k] = plo + 1e-11 * lat.h[k];
                    }
                }
            }
            let mut c = sf.bisect(s, p0, p1);
            let mut cl = sf.cut_classes(&c);
            for (s2, slot) in cl.as_mut_slice(sf.ns).iter_mut().enumerate() {
                if lo.cl.get(s2) == 0 && hi.cl.get(s2) == 0 {
                    *slot = 0;
                }
            }
            for k in 0..3 {
                if (active_axes & (1 << k)) != 0 {
                    if let Some((plo, _)) = lat.per_axis[k] {
                        c.p[k] = plo;
                    }
                }
            }
            let p_canon = c.p;
            let mut p = p_canon;
            if shared_child != 0 {
                for k in 0..3 {
                    if let Some((plo, phi)) = lat.per_axis[k] {
                        if (shared_child & (1 << k)) != 0 {
                            p[k] = phi;
                        } else if (shared_planes & (1 << (k + 3))) != 0 {
                            p[k] = plo;
                        }
                    }
                }
            }
            cuts.push((id, p, canon_id, shared_planes));
            V {
                id,
                canon_id,
                plane_mask: shared_planes,
                p,
                p_canon,
                cl,
                reg: -2,
            }
        } else {
            let c = sf.bisect(s, lo.p, hi.p);
            let mut cl = sf.cut_classes(&c);
            for (s2, slot) in cl.as_mut_slice(sf.ns).iter_mut().enumerate() {
                if lo.cl.get(s2) == 0 && hi.cl.get(s2) == 0 {
                    *slot = 0;
                }
            }
            cuts.push((id, c.p, canon_id, shared_planes));
            V {
                id,
                canon_id,
                plane_mask: shared_planes,
                p: c.p,
                p_canon: c.p,
                cl,
                reg: -2,
            }
        }
    };
    let mut tmp: Vec<[V; 4]> = vec![];
    match (ins.len(), outs.len()) {
        (1, 1) => {
            let c = cut(&ins[0], &outs[0]);
            tmp.push([ins[0].clone(), c, ons[0].clone(), ons[1].clone()]);
        }
        (1, 2) => {
            let (c1, c2) = (cut(&ins[0], &outs[0]), cut(&ins[0], &outs[1]));
            tmp.push([ins[0].clone(), c1, c2, ons[0].clone()]);
        }
        (1, 3) => {
            let (c1, c2, c3) = (
                cut(&ins[0], &outs[0]),
                cut(&ins[0], &outs[1]),
                cut(&ins[0], &outs[2]),
            );
            tmp.push([ins[0].clone(), c1, c2, c3]);
        }
        (2, 1) => {
            let (c1, c2) = (cut(&ins[0], &outs[0]), cut(&ins[1], &outs[0]));
            let mut qt = vec![];
            quad_tris([ins[0].clone(), ins[1].clone(), c2, c1], &mut qt);
            for q in qt {
                tmp.push([ons[0].clone(), q[0].clone(), q[1].clone(), q[2].clone()]);
            }
        }
        (2, 2) => {
            let (c11, c12, c21, c22) = (
                cut(&ins[0], &outs[0]),
                cut(&ins[0], &outs[1]),
                cut(&ins[1], &outs[0]),
                cut(&ins[1], &outs[1]),
            );
            split_prism(
                [ins[0].clone(), c11, c12, ins[1].clone(), c21, c22],
                &mut tmp,
            );
        }
        (3, 1) => {
            let (c1, c2, c3) = (
                cut(&ins[0], &outs[0]),
                cut(&ins[1], &outs[0]),
                cut(&ins[2], &outs[0]),
            );
            split_prism(
                [ins[0].clone(), ins[1].clone(), ins[2].clone(), c1, c2, c3],
                &mut tmp,
            );
        }
        _ => unreachable!(),
    }
    out.extend(tmp);
}

#[cfg(test)]
mod sec22_tests {
    use super::*;

    #[test]
    fn sec22_lattice_dims_rejects_64bit_wrap_and_60m_cap() {
        assert_eq!(DEFAULT_MAX_LATTICE_TETS, 60_000_000);
        // Valid coarse lattice
        let (n, _hh, _nc) = checked_lattice_dims(
            [1.0, 1.0, 1.0],
            [0.25, 0.25, 0.25],
            [1.0; 3],
            DEFAULT_MAX_LATTICE_TETS,
        )
        .unwrap();
        assert_eq!(n, [6, 6, 6]);

        // Over 60M tet cap: 200^3 * 12 = 96M > 60M
        let err_cap = checked_lattice_dims(
            [1.0, 1.0, 1.0],
            [0.005, 0.005, 0.005],
            [1.0; 3],
            DEFAULT_MAX_LATTICE_TETS,
        )
        .unwrap_err();
        assert!(err_cap.contains("60 million"), "got: {err_cap}");

        // Huge axis ratio that would wrap u64 multiplication `(2^22)^3 = 2^66` or float->usize saturation
        let err_wrap = checked_lattice_dims(
            [1.0, 1.0, 1.0],
            [1e-12, 1e-12, 1e-12],
            [1.0; 3],
            DEFAULT_MAX_LATTICE_TETS,
        )
        .unwrap_err();
        assert!(
            err_wrap.contains("exceed") || err_wrap.contains("million"),
            "got: {err_wrap}"
        );

        let err_mul = checked_lattice_dims(
            [1000.0, 1000.0, 1000.0],
            [1e-4, 1e-4, 1e-4],
            [1.0; 3],
            DEFAULT_MAX_LATTICE_TETS,
        )
        .unwrap_err();
        assert!(
            err_mul.contains("million") || err_mul.contains("overflow"),
            "got: {err_mul}"
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    /// Axis-aligned 3D grid of `nx * ny * nz` distinct unit-cube regions for testing >64 surfaces (`F0.1`).
    struct GridRegionsDomain {
        nx: usize,
        ny: usize,
        nz: usize,
    }

    impl Domain3 for GridRegionsDomain {
        fn region_at(&self, p: [f64; 3]) -> Option<u32> {
            if p[0] < 0.0
                || p[0] > self.nx as f64
                || p[1] < 0.0
                || p[1] > self.ny as f64
                || p[2] < 0.0
                || p[2] > self.nz as f64
            {
                return None;
            }
            let ix = (p[0].floor() as isize).clamp(0, self.nx as isize - 1) as usize;
            let iy = (p[1].floor() as isize).clamp(0, self.ny as isize - 1) as usize;
            let iz = (p[2].floor() as isize).clamp(0, self.nz as isize - 1) as usize;
            Some((ix + self.nx * (iy + self.ny * iz)) as u32)
        }

        fn n_regions(&self) -> usize {
            self.nx * self.ny * self.nz
        }

        fn region_box(&self, r: u32) -> ([f64; 3], [f64; 3]) {
            let ru = r as usize;
            let ix = ru % self.nx;
            let iy = (ru / self.nx) % self.ny;
            let iz = ru / (self.nx * self.ny);
            (
                [ix as f64, iy as f64, iz as f64],
                [(ix + 1) as f64, (iy + 1) as f64, (iz + 1) as f64],
            )
        }

        fn region_size(&self, _r: u32) -> Option<f64> {
            None
        }

        fn region_label(&self, r: u32) -> i32 {
            r as i32 + 1
        }

        fn boundary_label(&self, _p: [f64; 3], a: Option<u32>, b: Option<u32>) -> i32 {
            match (a, b) {
                (Some(ra), Some(rb)) => 1000 + (ra.min(rb) as i32) * 200 + (ra.max(rb) as i32) + 1,
                (Some(ra), None) | (None, Some(ra)) => ra as i32 + 1,
                (None, None) => 1,
            }
        }

        fn project_edge(&self, _mid: [f64; 3], _pa: [f64; 3], _pb: [f64; 3]) -> Option<[f64; 3]> {
            None
        }
    }

    #[test]
    fn meshes_110_distinct_regions_without_surface_cap_truncation() {
        // 11 x 10 x 1 = 110 distinct regions (111 cutting surfaces > 64 inline cap).
        let dom = GridRegionsDomain {
            nx: 11,
            ny: 10,
            nz: 1,
        };
        let spec = Spec3d {
            h: 1.0,
            alpha: 0.3,
            min_layers: 0.0,
            max_cells: None,
        };
        let (mesh, report) = mesh_3d(&dom, &spec).expect("meshing 110 regions must succeed");
        assert!(report.cells > 0);
        assert_eq!(mesh.n_cells(), report.cells);

        let sm = crate::mesh::SimplexMesh::from_cells(&mesh).expect("convert to SimplexMesh");
        sm.check()
            .expect("110-region mesh must pass integrity checks");

        let labels: BTreeSet<i32> = mesh.label.iter().copied().collect();
        assert_eq!(
            labels.len(),
            110,
            "expected all 110 distinct regions present in mesh"
        );
        for r in 1..=110i32 {
            assert!(labels.contains(&r), "missing region label {r}");
        }

        // Verify total volume matches 11 * 10 * 1 = 110.0
        let mut total_vol = 0.0;
        for c in 0..mesh.n_cells() {
            let vs = mesh.cell(c);
            let p0 = mesh.points[vs[0] as usize];
            let p1 = mesh.points[vs[1] as usize];
            let p2 = mesh.points[vs[2] as usize];
            let p3 = mesh.points[vs[3] as usize];
            total_vol += det3(sub3(p1, p0), sub3(p2, p0), sub3(p3, p0)) / 6.0;
        }
        assert!(
            (total_vol - 110.0).abs() < 1e-6,
            "volume mismatch: {total_vol}"
        );
    }
}
