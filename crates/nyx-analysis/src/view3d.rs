// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust 3D P2 slicer (`Slice3d`), convex-box cutaway (`Cutaway3d`), marching-tetrahedra isosurfaces (`Isosurface3d`), region mesh view
//! (`Mesh3d`), and zero-copy Bloch tiler for `nyx-analysis::figure`.
//!
//! Every 10-node P2 tetrahedron (`v0..v3, e01, e02, e03, e12, e13, e23`) is subdivided into eight conformal positive-volume linear sub-tetrahedra
//! ([`P2_SUBTETS`]) and evaluated directly on per-cell un-averaged `CellField` entries (`cf.re[c * nloc + a]`, `cf.im[c * nloc + a]`) without
//! cross-cell vertex welding, preserving sharp normal-field discontinuities across material interfaces.

use crate::canvas::{Anchor, Canvas, Item, Rgba, INK, MUTED};
use crate::figure::{
    bytes, clip, compute_cell_heatmap, draw_heatmap_footer, draw_marker_canvas, draw_ticks, draw_ticks_phys,
    draw_wrapped_legend, fit_aspect, format_z_scale_note, heatmap_footer_size, layout_legend, length_unit, mode_lines,
    si, validate_z_scale, CellHeatmap, Cmap, Figure, FigureFocus, FigureOptions, Frame, Kind, LegendSwatch, ModeNote,
    OverlayKind, OverlayStyle, OverlayTag, IMPRINT_COLOR, MUTED_REGION_COLOR, NEUTRAL_CELL_COLOR, OUTLINE, PANEL_BG,
    SHEET_COLOR,
};
use crate::raster::{raster_field, raster_field_3d, text_width, ColouredTri, Tri3d};
use femcore::fem_mixed::{
    cell_corner_ref_coords, lagrange_nloc, lagrange_shape_into, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fieldexpr::{Fun, Op, Tree};
use femcore::formula::{self, Named, Names};
use femcore::linalg::csr::C;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{
    cell_local_quad_faces, cell_local_tri_faces, FacetType, MixedDiscretisation, HEX_QUAD_FACES,
};
use geom::curve3::CreaseGeom;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::RegionKind;
use nyx_physics::{Error, FieldFrame, Scalar, Solution, SolveResult};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Exact 8-subtet P2 split in nyx local node order (`v0..v3, e01, e02, e03, e12, e13, e23`).
/// Every sub-tetrahedron has `+1/8` the signed volume of the parent straight tetrahedron.
pub const P2_SUBTETS: [[usize; 4]; 8] =
    [[0, 4, 5, 6], [4, 1, 7, 8], [5, 7, 2, 9], [6, 8, 9, 3], [4, 5, 6, 9], [4, 6, 8, 9], [4, 8, 7, 9], [4, 7, 5, 9]];

const P1_SUBTETS: [[usize; 4]; 1] = [[0, 1, 2, 3]];

/// Local edges of a 4-node linear sub-tetrahedron.
const SUBTET_EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

/// Faces of a parent tetrahedron `(v_a, v_b, v_c, opp_v)` and their three P2 edge-midpoint indices `(e_ab, e_ac, e_bc)`.
const TET_FACES: [([usize; 3], usize, [usize; 3]); 4] =
    [([1, 2, 3], 0, [7, 8, 9]), ([0, 2, 3], 1, [5, 6, 9]), ([0, 1, 3], 2, [4, 6, 8]), ([0, 1, 2], 3, [4, 5, 7])];

/// Slice plane specification for `Kind::Slice3d`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PlaneSpec {
    Axis { axis: char, at: f64 },
    General { origin: [f64; 3], normal: [f64; 3] },
}

/// Optional axis-aligned cutaway bounds in metres; unset bounds stay open.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ClipBox {
    pub xmin: Option<f64>,
    pub xmax: Option<f64>,
    pub ymin: Option<f64>,
    pub ymax: Option<f64>,
    pub zmin: Option<f64>,
    pub zmax: Option<f64>,
}

/// Edge overlay mode for 3D figures.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EdgeMode {
    None,
    #[default]
    Regions,
    Mesh,
}

impl EdgeMode {
    pub fn parse(s: &str) -> Option<EdgeMode> {
        match s.to_ascii_lowercase().as_str() {
            "none" => Some(EdgeMode::None),
            "regions" => Some(EdgeMode::Regions),
            "mesh" => Some(EdgeMode::Mesh),
            _ => None,
        }
    }
}

/// Orthographic 3D turntable camera in the wafer frame (`z` up).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Camera3d {
    pub azimuth_deg: f64,
    pub elevation_deg: f64,
}

impl Default for Camera3d {
    fn default() -> Self {
        Camera3d { azimuth_deg: -52.0, elevation_deg: 24.0 }
    }
}

impl Camera3d {
    /// Orthonormal `(right, up, view_dir)` basis where `view_dir` points from the camera into the scene (larger `dot(p, view_dir)` is farther).
    pub fn basis(&self) -> ([f64; 3], [f64; 3], [f64; 3]) {
        let az = self.azimuth_deg.to_radians();
        let el = self.elevation_deg.to_radians();
        let (sa, ca) = az.sin_cos();
        let (se, ce) = el.sin_cos();
        let right = [-sa, ca, 0.0];
        let up = [-ca * se, -sa * se, ce];
        let view_dir = [-ca * ce, -sa * ce, -se];
        (right, up, view_dir)
    }
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn add3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
fn scale3(a: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
fn lerp3(a: [f64; 3], b: [f64; 3], t: f64) -> [f64; 3] {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

#[inline]
fn normalize3(a: [f64; 3]) -> [f64; 3] {
    let n = norm3(a);
    if n > 1e-30 {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        [0.0, 0.0, 1.0]
    }
}

/// Signed volume `det([b - a, c - a, d - a]) / 6` of a linear tetrahedron `[a, b, c, d]`.
pub fn tet_signed_volume(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    dot3(sub3(b, a), cross3(sub3(c, a), sub3(d, a))) / 6.0
}

/// Decodes a PNG byte slice into canonical 4-byte-per-pixel RGBA8 `(width, height, rgba_bytes)`.
pub fn decode_png(bytes: &[u8]) -> Result<(u32, u32, Vec<u8>), String> {
    let mut decoder = png::Decoder::new(std::io::Cursor::new(bytes));
    decoder.set_transformations(png::Transformations::normalize_to_color8() | png::Transformations::ALPHA);
    let mut reader = decoder.read_info().map_err(|e| format!("PNG header: {e}"))?;
    let size = reader.output_buffer_size().ok_or_else(|| "PNG buffer size overflow".to_string())?;
    let mut buf = vec![0u8; size];
    let info = reader.next_frame(&mut buf).map_err(|e| format!("PNG frame: {e}"))?;
    buf.truncate(info.buffer_size());
    let rgba = match info.color_type {
        png::ColorType::Rgba => buf,
        png::ColorType::Rgb => {
            let mut out = Vec::with_capacity((buf.len() / 3) * 4);
            for c in buf.as_chunks::<3>().0 {
                out.extend_from_slice(&[c[0], c[1], c[2], 255]);
            }
            out
        }
        png::ColorType::GrayscaleAlpha => {
            let mut out = Vec::with_capacity(buf.len() * 2);
            for c in buf.as_chunks::<2>().0 {
                out.extend_from_slice(&[c[0], c[0], c[0], c[1]]);
            }
            out
        }
        png::ColorType::Grayscale => {
            let mut out = Vec::with_capacity(buf.len() * 4);
            for &g in &buf {
                out.extend_from_slice(&[g, g, g, 255]);
            }
            out
        }
        png::ColorType::Indexed => {
            return Err("PNG: unexpected unexpanded Indexed frame".to_string());
        }
    };
    Ok((info.width, info.height, rgba))
}

// ---------------------------------------------------------------------------------------------------------- 3D mesh topology

#[derive(Clone, Copy)]
struct FeatureSeg {
    cell: u32,
    la: u8,
    lb: u8,
    lm: u8,
}

const TET_LOCAL_EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

struct Mesh3dTopo {
    lo: [f64; 3],
    hi: [f64; 3],
    has_curved: bool,
    is_pure_tet: bool,
    orig_cell_count: usize,
    domain_labels: Vec<i32>,
    cell_labels: Vec<i32>,
    parent_cells: Vec<usize>,
    sub_ref10: Vec<[[f64; 3]; 10]>,
    geom10: Vec<[[f64; 3]; 10]>,
    /// For `c * 4 + f`, `u32::MAX` if exterior face, else neighbour render-tet index `c2`.
    face_neighbor: Vec<u32>,
    /// Exterior feature edges (sharp dihedral, domain border, or facet-label border) on the unclipped surface.
    ext_feature_edges: Vec<FeatureSeg>,
}

impl Mesh3dTopo {
    fn n_tets(&self) -> usize {
        self.geom10.len()
    }

    fn tet_geom_only(mesh: &MixedDiscretisation, c: usize, curved: bool) -> [[f64; 3]; 10] {
        let v = mesh.cell(c);
        let corners = [
            mesh.point3(v[0] as usize),
            mesh.point3(v[1] as usize),
            mesh.point3(v[2] as usize),
            mesh.point3(v[3] as usize),
        ];
        let mut mids = [[0.0; 3]; 6];
        let eids = curved.then(|| mesh.cell_edge_ids(c));
        for (k, _) in TET_LOCAL_EDGES.iter().enumerate() {
            let (i, j) = TET_LOCAL_EDGES[k];
            let (a, b) = (corners[i], corners[j]);
            mids[k] = eids.and_then(|ids| mesh.edge_node(ids[k] as usize)).unwrap_or([
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ]);
        }
        [corners[0], corners[1], corners[2], corners[3], mids[0], mids[1], mids[2], mids[3], mids[4], mids[5]]
    }

    fn build(mesh: &MixedDiscretisation) -> Mesh3dTopo {
        let orig_nc = mesh.n_cells();
        let (lo, hi) = mesh.bbox();
        let curved = mesh.has_curved();
        let is_pure_tet = mesh.is_pure_simplex();
        let domain_labels = mesh.domain_labels();

        type View3dTetGeometry = (Vec<i32>, Vec<usize>, Vec<[[f64; 3]; 10]>, Vec<[[f64; 3]; 10]>, Vec<[u32; 4]>);
        let (cell_labels, parent_cells, sub_ref10, geom10, tet_vert_ids): View3dTetGeometry = if is_pure_tet {
            let cell_ids: Vec<usize> = (0..orig_nc).collect();
            let geom_chunks = femcore::par::map_chunks(&cell_ids, 512, |chunk| {
                chunk.iter().map(|&c| Self::tet_geom_only(mesh, c, curved)).collect::<Vec<_>>()
            });
            let mut geom10 = Vec::with_capacity(orig_nc);
            for g in geom_chunks {
                geom10.extend_from_slice(&g);
            }
            let tv: Vec<[u32; 4]> = (0..orig_nc)
                .map(|c| {
                    let v = mesh.cell(c);
                    [v[0], v[1], v[2], v[3]]
                })
                .collect();
            (mesh.cell_labels.clone(), Vec::new(), Vec::new(), geom10, tv)
        } else {
            let nv = mesh.n_points() as u32;
            let tet_corners_ref = cell_corner_ref_coords(CellType::Tet);
            let prism_corners_ref = cell_corner_ref_coords(CellType::Prism);
            let hex_corners_ref = cell_corner_ref_coords(CellType::Hex);
            let mut cell_labels = Vec::with_capacity(orig_nc * 6);
            let mut parent_cells = Vec::with_capacity(orig_nc * 6);
            let mut sub_ref10 = Vec::with_capacity(orig_nc * 6);
            let mut geom10 = Vec::with_capacity(orig_nc * 6);
            let mut tet_vert_ids = Vec::with_capacity(orig_nc * 6);
            let (mut sn, mut sdn) = (Vec::new(), Vec::new());

            let mid3 = |a: [f64; 3], b: [f64; 3]| [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1]), 0.5 * (a[2] + b[2])];
            let mut push_subtet =
                |mc: usize, lbl: i32, iso: &IsoparametricCell, mut vids: [u32; 4], mut cref: [[f64; 3]; 4]| {
                    let mut g = [[0.0; 3]; 10];
                    for a in 0..4 {
                        g[a] = iso.eval_into(&cref[a], &mut sn, &mut sdn).x;
                    }
                    let signed_v = dot3(sub3(g[1], g[0]), cross3(sub3(g[2], g[0]), sub3(g[3], g[0])));
                    if signed_v < 0.0 {
                        vids.swap(1, 2);
                        cref.swap(1, 2);
                        g.swap(1, 2);
                    }
                    let mut r10 = [[0.0; 3]; 10];
                    r10[..4].copy_from_slice(&cref);
                    for (k, &(i, j)) in TET_LOCAL_EDGES.iter().enumerate() {
                        let rm = mid3(cref[i], cref[j]);
                        r10[4 + k] = rm;
                        g[4 + k] = iso.eval_into(&rm, &mut sn, &mut sdn).x;
                    }
                    cell_labels.push(lbl);
                    parent_cells.push(mc);
                    sub_ref10.push(r10);
                    geom10.push(g);
                    tet_vert_ids.push(vids);
                };

            for c in 0..orig_nc {
                let ct = mesh.cell_type(c);
                let v = mesh.cell(c);
                let lbl = mesh.cell_labels[c];
                let iso = IsoparametricCell::from_mesh(mesh, c);
                match ct {
                    CellType::Tet => {
                        let vids = [v[0], v[1], v[2], v[3]];
                        let cref = [tet_corners_ref[0], tet_corners_ref[1], tet_corners_ref[2], tet_corners_ref[3]];
                        push_subtet(c, lbl, &iso, vids, cref);
                    }
                    CellType::Prism => {
                        let p_min = (0..6).min_by_key(|&i| v[i]).unwrap();
                        let perm = if p_min < 3 {
                            let r = p_min;
                            [r, (r + 1) % 3, (r + 2) % 3, 3 + r, 3 + (r + 1) % 3, 3 + (r + 2) % 3]
                        } else {
                            let r = p_min - 3;
                            [3 + r, 3 + (r + 2) % 3, 3 + (r + 1) % 3, r, (r + 2) % 3, (r + 1) % 3]
                        };
                        let m15 = v[perm[1]].min(v[perm[5]]);
                        let m24 = v[perm[2]].min(v[perm[4]]);
                        let tets: [[usize; 4]; 3] = if m15 < m24 {
                            [[0, 1, 2, 5], [0, 1, 5, 4], [0, 4, 5, 3]]
                        } else {
                            [[0, 1, 2, 4], [0, 4, 2, 5], [0, 4, 5, 3]]
                        };
                        for t in tets {
                            let vids = [v[perm[t[0]]], v[perm[t[1]]], v[perm[t[2]]], v[perm[t[3]]]];
                            let cref = [
                                prism_corners_ref[perm[t[0]]],
                                prism_corners_ref[perm[t[1]]],
                                prism_corners_ref[perm[t[2]]],
                                prism_corners_ref[perm[t[3]]],
                            ];
                            push_subtet(c, lbl, &iso, vids, cref);
                        }
                    }
                    CellType::Hex => {
                        let v_center = nv + c as u32;
                        let r_center = [0.0, 0.0, 0.0];
                        for &qf in &HEX_QUAD_FACES {
                            let q_min = (0..4).min_by_key(|&i| v[qf[i]]).unwrap();
                            let q = [qf[q_min], qf[(q_min + 1) % 4], qf[(q_min + 2) % 4], qf[(q_min + 3) % 4]];
                            for tri in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
                                let vids = [v[tri[0]], v[tri[1]], v[tri[2]], v_center];
                                let cref = [
                                    hex_corners_ref[tri[0]],
                                    hex_corners_ref[tri[1]],
                                    hex_corners_ref[tri[2]],
                                    r_center,
                                ];
                                push_subtet(c, lbl, &iso, vids, cref);
                            }
                        }
                    }
                    other => panic!("unexpected 2D cell {other:?} in 3D view3d"),
                }
            }
            (cell_labels, parent_cells, sub_ref10, geom10, tet_vert_ids)
        };

        let nc = geom10.len();
        let sort3 = |mut k: [u32; 3]| -> [u32; 3] {
            if k[0] > k[1] {
                k.swap(0, 1);
            }
            if k[1] > k[2] {
                k.swap(1, 2);
            }
            if k[0] > k[1] {
                k.swap(0, 1);
            }
            k
        };

        let mut half_faces: Vec<([u32; 3], u32)> = Vec::with_capacity(nc * 4);
        for (c, &v) in tet_vert_ids.iter().enumerate().take(nc) {
            for (f, &(fv, _, _)) in TET_FACES.iter().enumerate() {
                half_faces.push((sort3([v[fv[0]], v[fv[1]], v[fv[2]]]), (c * 4 + f) as u32));
            }
        }
        half_faces.sort_unstable_by_key(|x| x.0);

        let mut face_neighbor = vec![u32::MAX; nc * 4];
        let mut i = 0;
        while i < half_faces.len() {
            if i + 1 < half_faces.len() && half_faces[i].0 == half_faces[i + 1].0 {
                let (cf0, cf1) = (half_faces[i].1 as usize, half_faces[i + 1].1 as usize);
                face_neighbor[cf0] = (cf1 / 4) as u32;
                face_neighbor[cf1] = (cf0 / 4) as u32;
                i += 2;
            } else {
                i += 1;
            }
        }

        // Collect exterior half-edges to find sharp exterior creases / region borders
        struct ExtHalfEdge {
            key: (u32, u32),
            cell: u32,
            la: u8,
            lb: u8,
            lm: u8,
            dom: i32,
            normal: [f64; 3],
        }
        let mut ext_edges: Vec<ExtHalfEdge> = Vec::new();
        for c in 0..nc {
            let v = tet_vert_ids[c];
            let dom = cell_labels[c];
            let g = &geom10[c];
            for (f, &(fv, opp, mids)) in TET_FACES.iter().enumerate() {
                if face_neighbor[c * 4 + f] != u32::MAX {
                    continue;
                }
                let mut n = cross3(sub3(g[fv[1]], g[fv[0]]), sub3(g[fv[2]], g[fv[0]]));
                if dot3(n, sub3(g[opp], g[fv[0]])) > 0.0 {
                    n = scale3(n, -1.0);
                }
                let n = normalize3(n);
                for &(ea, eb, em) in &[(fv[0], fv[1], mids[0]), (fv[0], fv[2], mids[1]), (fv[1], fv[2], mids[2])] {
                    let (va, vb) = (v[ea], v[eb]);
                    ext_edges.push(ExtHalfEdge {
                        key: (va.min(vb), va.max(vb)),
                        cell: c as u32,
                        la: ea as u8,
                        lb: eb as u8,
                        lm: em as u8,
                        dom,
                        normal: n,
                    });
                }
            }
        }
        ext_edges.sort_unstable_by_key(|e| e.key);
        let mut ext_feature_edges = Vec::new();
        let mut j = 0;
        while j < ext_edges.len() {
            let mut k = j + 1;
            while k < ext_edges.len() && ext_edges[k].key == ext_edges[j].key {
                k += 1;
            }
            let e0 = &ext_edges[j];
            let sharp = if k - j != 2 {
                true
            } else {
                let e1 = &ext_edges[j + 1];
                e0.dom != e1.dom || dot3(e0.normal, e1.normal) < 0.906
            };
            if sharp {
                ext_feature_edges.push(FeatureSeg { cell: e0.cell, la: e0.la, lb: e0.lb, lm: e0.lm });
            }
            j = k;
        }

        Mesh3dTopo {
            lo,
            hi,
            has_curved: curved,
            is_pure_tet,
            orig_cell_count: orig_nc,
            domain_labels,
            cell_labels,
            parent_cells,
            sub_ref10,
            geom10,
            face_neighbor,
            ext_feature_edges,
        }
    }
}

// ----------------------------------------------------------------------------------------------- mode phase alignment & formula

#[derive(Clone)]
struct Fam3d {
    prefix: String,
    axes: Vec<char>,
    fields: Vec<usize>,
}

fn families_3d(sol: &Solution) -> Vec<Fam3d> {
    let mut out: Vec<Fam3d> = Vec::new();
    for (i, f) in sol.cell_fields.iter().enumerate() {
        let mut ch = f.name.chars();
        let (Some(axis), prefix) = (ch.next_back(), ch.as_str()) else { continue };
        if !matches!(axis, 'x' | 'y' | 'z') || prefix.is_empty() {
            continue;
        }
        match out.iter_mut().find(|v| v.prefix == prefix) {
            Some(v) => {
                v.axes.push(axis);
                v.fields.push(i);
            }
            None => out.push(Fam3d { prefix: prefix.to_string(), axes: vec![axis], fields: vec![i] }),
        }
    }
    out
}

enum FieldBacking<'a> {
    Borrowed(&'a [f64], &'a [f64]),
    Owned(usize),
}

struct FieldSlot<'a> {
    backing: FieldBacking<'a>,
    mult: C,
}

/// Prepared field evaluator for one solution: keeps zero-copy references to pure-simplex `Solution::cell_fields`
/// or render-sampled owned sub-tet buffers together with the mode's phase rotation `rot` and normalization factor `scale`.
struct EvalMode<'a> {
    note: ModeNote,
    nloc: usize,
    order: usize,
    tree: Tree,
    expr_label: String,
    field_slots: Vec<FieldSlot<'a>>,
    owned_fields: Vec<(Vec<f64>, Vec<f64>)>,
    periodic_phase: f64,
    vmin: f64,
    vmax: f64,
    signed: bool,
    abs_max: f64,
}

struct FormulaBinder<'a> {
    sol: &'a Solution,
    fams: &'a [Fam3d],
    field_map: HashMap<String, usize>,
    slots: Vec<usize>,
}

impl<'a> FormulaBinder<'a> {
    fn new(sol: &'a Solution, fams: &'a [Fam3d]) -> Self {
        let mut field_map = HashMap::new();
        for (i, cf) in sol.cell_fields.iter().enumerate() {
            field_map.insert(cf.name.clone(), i);
        }
        Self { sol, fams, field_map, slots: Vec::new() }
    }

    fn leaf_for_cf(&mut self, cf_idx: usize) -> Tree {
        if let Some(pos) = self.slots.iter().position(|&x| x == cf_idx) {
            Tree::Leaf(3 + pos)
        } else {
            let pos = self.slots.len();
            self.slots.push(cf_idx);
            Tree::Leaf(3 + pos)
        }
    }
}

impl Names for FormulaBinder<'_> {
    fn name(&mut self, name: &str) -> Result<Option<Named>, String> {
        match name {
            "x" => return Ok(Some(Named::Scalar(Tree::Leaf(0)))),
            "y" => return Ok(Some(Named::Scalar(Tree::Leaf(1)))),
            "z" => return Ok(Some(Named::Scalar(Tree::Leaf(2)))),
            _ => {}
        }
        if let Some(&cf_idx) = self.field_map.get(name) {
            return Ok(Some(Named::Scalar(self.leaf_for_cf(cf_idx))));
        }
        // Vector family name (`E`, `H`, `u`, ...): bind present components and zero-fill missing Cartesian axes when a family is partial
        if let Some(fam) = self.fams.iter().find(|f| f.prefix == name) {
            let mut comps = Vec::with_capacity(3);
            for (axis_i, axis_ch) in ['x', 'y', 'z'].iter().enumerate() {
                if let Some(p) = fam.axes.iter().position(|a| a == axis_ch) {
                    let cf_idx = fam.fields[p];
                    comps.push((axis_i, self.leaf_for_cf(cf_idx)));
                } else {
                    comps.push((axis_i, Tree::num(0.0)));
                }
            }
            return Ok(Some(Named::Vector(comps)));
        }
        // Component of a present family whose orthogonal axis was omitted from a synthetic solution (e.g. `Ey` when `Ex` exists)
        if name.len() >= 2 {
            let mut ch = name.chars();
            if let Some(axis) = ch.next_back() {
                let prefix = ch.as_str();
                if matches!(axis, 'x' | 'y' | 'z') && self.fams.iter().any(|f| f.prefix == prefix) {
                    return Ok(Some(Named::Scalar(Tree::num(0.0))));
                }
            }
        }
        Ok(None)
    }

    fn material(&mut self, name: &str) -> Result<Tree, String> {
        Err(format!("material('{name}') is not available in figure expressions"))
    }

    fn region(&mut self, name: &str) -> Result<Tree, String> {
        Err(format!("region('{name}') is not available in figure expressions"))
    }

    fn known(&self) -> String {
        let mut k = vec!["x".to_string(), "y".to_string(), "z".to_string()];
        for cf in &self.sol.cell_fields {
            k.push(cf.name.clone());
        }
        for f in self.fams {
            k.push(f.prefix.clone());
        }
        k.join(", ")
    }
}

/// Rewrites `abs(<vec>)` -> `norm(<vec>)` and `abs2(<vec>)` -> `norm2(<vec>)` when `<vec>` evaluates to a vector in `formula::parse`.
fn rewrite_vector_abs(text: &str, sol: &Solution, fams: &[Fam3d]) -> String {
    let bytes = text.as_bytes();
    let mut out = String::with_capacity(text.len() + 8);
    let mut i = 0;
    while i < bytes.len() {
        let prev_ident = i > 0 && (bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_');
        if !prev_ident && (bytes[i..].starts_with(b"abs2") || bytes[i..].starts_with(b"abs")) {
            let fn_len = if bytes[i..].starts_with(b"abs2")
                && !bytes.get(i + 4).is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_')
            {
                4
            } else if bytes[i..].starts_with(b"abs")
                && !bytes.get(i + 3).is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_')
            {
                3
            } else {
                0
            };
            if fn_len > 0 {
                let mut p = i + fn_len;
                while p < bytes.len() && (bytes[p] as char).is_whitespace() {
                    p += 1;
                }
                if p < bytes.len() && bytes[p] == b'(' {
                    // Find matching ')'
                    let mut depth = 1usize;
                    let mut q = p + 1;
                    let mut in_quote: Option<u8> = None;
                    while q < bytes.len() && depth > 0 {
                        let ch = bytes[q];
                        if let Some(qt) = in_quote {
                            if ch == qt {
                                in_quote = None;
                            }
                        } else if ch == b'"' || ch == b'\'' || ch == b'`' {
                            in_quote = Some(ch);
                        } else if ch == b'(' {
                            depth += 1;
                        } else if ch == b')' {
                            depth -= 1;
                        }
                        q += 1;
                    }
                    if depth == 0 {
                        let inner_raw = &text[p + 1..q - 1];
                        let inner = rewrite_vector_abs(inner_raw, sol, fams);
                        let mut probe = FormulaBinder::new(sol, fams);
                        let is_vec = match formula::parse(&inner, &mut probe) {
                            Err(msg) => msg.contains("is a vector"),
                            Ok(_) => false,
                        };
                        if is_vec {
                            out.push_str(if fn_len == 4 { "norm2(" } else { "norm(" });
                        } else {
                            out.push_str(&text[i..i + fn_len]);
                            out.push('(');
                        }
                        out.push_str(&inner);
                        out.push(')');
                        i = q;
                        continue;
                    }
                }
            }
        }
        let ch = text[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

#[allow(clippy::too_many_arguments)]
fn prepare_mode<'a>(
    mesh: &MixedDiscretisation,
    topo: &Mesh3dTopo,
    result: &'a SolveResult,
    k: usize,
    o: &FigureOptions,
    shift: [f64; 3],
    repeat: usize,
    mode_periodic_phase: f64,
) -> Result<EvalMode<'a>, Error> {
    let sol = &result.solutions[k];
    let orig_nc = mesh.n_cells();
    let ntets = topo.n_tets();
    let empty_slice: &[f64] = &[];

    let (cf_space, cf_stride, order, nloc) = if let Some(cf) = sol.cell_fields.first() {
        let sp = crate::infer_cell_field_space(mesh, cf.nloc)?;
        let ord = if matches!(sp, LagrangeSpace::Order1) { 1 } else { 2 };
        let tet_nloc = if ord == 2 { 10 } else { 4 };
        (sp, cf.nloc, ord, tet_nloc)
    } else {
        let ord = if result.field_sample_order() == 2 { 2 } else { 1 };
        let sp = if ord == 2 { LagrangeSpace::Order2Serendipity } else { LagrangeSpace::Order1 };
        let tet_nloc = if ord == 2 { 10 } else { 4 };
        (sp, mesh.max_lagrange_nloc(sp), ord, tet_nloc)
    };

    // Validate cell_field lengths
    for cf in &sol.cell_fields {
        if cf.nloc != cf_stride
            || cf.re.len() < orig_nc * cf_stride
            || (!cf.im.is_empty() && cf.im.len() < orig_nc * cf_stride)
        {
            return Err(Error::invalid(format!(
                "cell field '{}' has {} entries for {orig_nc} cells of stride {cf_stride}",
                cf.name,
                cf.re.len()
            )));
        }
    }

    // Optional fallback when a scalar 3D solve (e.g. dfs V/T) stores nodal `fields` without `cell_fields`
    let mut owned_fields: Vec<(Vec<f64>, Vec<f64>)> = Vec::new();
    let mut fallback_names: Vec<String> = Vec::new();
    if sol.cell_fields.is_empty() {
        let dm = MixedLagrangeDofMap::new(mesh, cf_space);
        let flat = sol.flat_fields();
        let (mut nbuf, mut dxi_buf) = (Vec::new(), Vec::new());
        for (fname, _, vals) in flat {
            if vals.len() == dm.n_dofs {
                let mut cell_vals = Vec::with_capacity(ntets * nloc);
                if topo.is_pure_tet {
                    for c in 0..orig_nc {
                        for &d in &dm.cell_dofs(c)[..nloc] {
                            cell_vals.push(vals[d]);
                        }
                    }
                } else {
                    for st in 0..ntets {
                        let mc = topo.parent_cells[st];
                        let ct = mesh.cell_type(mc);
                        let dofs = dm.cell_dofs(mc);
                        for a in 0..nloc {
                            lagrange_shape_into(ct, cf_space, &topo.sub_ref10[st][a], &mut nbuf, &mut dxi_buf);
                            cell_vals
                                .push(nbuf[..dofs.len()].iter().zip(dofs).map(|(&w, &d)| w * vals[d]).sum::<f64>());
                        }
                    }
                }
                fallback_names.push(fname);
                owned_fields.push((cell_vals, Vec::new()));
            }
        }
    }

    let fams = families_3d(sol);
    let frame = FieldFrame::of(result);
    let prop_axis = frame.as_ref().map(|f| ['x', 'y', 'z'][f.propagation]).unwrap_or('y');

    // Core masks on native cells (for intrinsic phase/sign/peak/quadrature) and on render sub-tets (for range scan)
    let make_core_mask = |labels: &[i32]| -> Result<Vec<bool>, Error> {
        let mut mask = vec![false; labels.len()];
        if let Some(core_doms) = &o.core {
            for (c, slot) in mask.iter_mut().enumerate() {
                *slot = core_doms.contains(&labels[c]);
            }
            if !mask.iter().any(|&b| b) {
                return Err(Error::invalid("no cell of the 3D mesh carries the domains named as the core of the mode"));
            }
        } else {
            let outside = frame.as_ref().map(|f| f.outside.as_slice()).unwrap_or(&[]);
            for (c, slot) in mask.iter_mut().enumerate() {
                *slot = !outside.contains(&labels[c]);
            }
            if !mask.iter().any(|&b| b) {
                mask.fill(true);
            }
        }
        Ok(mask)
    };
    let orig_core_cell = make_core_mask(&mesh.cell_labels)?;
    let core_cell = if topo.is_pure_tet { orig_core_cell.clone() } else { make_core_mask(&topo.cell_labels)? };

    let (field_name, theta, flipped, peak, quadrature, complex, fam_peaks): (
        String,
        f64,
        bool,
        f64,
        Option<f64>,
        bool,
        HashMap<usize, f64>,
    ) = if !fams.is_empty() {
        let primary = match &o.family {
            Some(p) => fams
                .iter()
                .find(|f| &f.prefix == p)
                .ok_or_else(|| Error::invalid(format!("the solution ('{}') has no vector family '{p}'", sol.label)))?,
            None => &fams[0],
        };
        let complex = primary.fields.iter().any(|&fi| !sol.cell_fields[fi].im.is_empty());
        let along = if primary.axes.len() >= 2 { primary.axes.iter().position(|&a| a == prop_axis) } else { None };
        let in_plane: Vec<usize> = (0..primary.fields.len()).filter(|&i| Some(i) != along).collect();

        // 1. Phase alignment over un-averaged native core cell active nodes (skipping padding slots)
        let mut theta = 0.0f64;
        if complex {
            let (mut sr, mut si_acc) = (0.0f64, 0.0f64);
            for c in (0..orig_nc).filter(|&c| orig_core_cell[c]) {
                let cloc = lagrange_nloc(mesh.cell_type(c), cf_space);
                let base = c * cf_stride;
                for a in 0..cloc {
                    let idx = base + a;
                    for &ci in &in_plane {
                        let cf = &sol.cell_fields[primary.fields[ci]];
                        let re = cf.re[idx];
                        let im = if cf.im.is_empty() { 0.0 } else { cf.im[idx] };
                        sr += re * re - im * im;
                        si_acc += 2.0 * re * im;
                    }
                }
            }
            if sr.hypot(si_acc) > 1e-300 {
                theta = -0.5 * si_acc.atan2(sr);
            }
        }
        let (mut ct, mut st) = (theta.cos(), theta.sin());

        // 2. Sign alignment: largest in-plane component at node of largest in-plane amplitude is positive
        let mut best_amp = -1.0f64;
        let mut best_idx = 0usize;
        for c in (0..orig_nc).filter(|&c| orig_core_cell[c]) {
            let cloc = lagrange_nloc(mesh.cell_type(c), cf_space);
            let base = c * cf_stride;
            for a in 0..cloc {
                let idx = base + a;
                let mut amp = 0.0f64;
                for &ci in &in_plane {
                    let cf = &sol.cell_fields[primary.fields[ci]];
                    let re = cf.re[idx];
                    let im = if cf.im.is_empty() { 0.0 } else { cf.im[idx] };
                    amp += re * re + im * im;
                }
                if amp > best_amp {
                    best_amp = amp;
                    best_idx = idx;
                }
            }
        }
        let mut lead_re = 0.0f64;
        let mut lead_abs = -1.0f64;
        for &ci in &in_plane {
            let cf = &sol.cell_fields[primary.fields[ci]];
            let re = cf.re[best_idx];
            let im = if cf.im.is_empty() { 0.0 } else { cf.im[best_idx] };
            let r_rot = re * ct - im * st;
            if r_rot.abs() > lead_abs {
                lead_abs = r_rot.abs();
                lead_re = r_rot;
            }
        }
        let mut flipped = false;
        if lead_re < 0.0 {
            flipped = true;
            theta += if theta > 0.0 { -std::f64::consts::PI } else { std::f64::consts::PI };
            ct = -ct;
            st = -st;
        }

        // 3. Peak per vector family over native core cells & quadrature of primary
        let mut fam_peaks = HashMap::new();
        let mut primary_peak = 0.0f64;
        for fam in &fams {
            let mut pk2 = 0.0f64;
            for c in (0..orig_nc).filter(|&c| orig_core_cell[c]) {
                let cloc = lagrange_nloc(mesh.cell_type(c), cf_space);
                let base = c * cf_stride;
                for a in 0..cloc {
                    let idx = base + a;
                    let mut m2 = 0.0f64;
                    for &fi in &fam.fields {
                        let cf = &sol.cell_fields[fi];
                        let re = cf.re[idx];
                        let im = if cf.im.is_empty() { 0.0 } else { cf.im[idx] };
                        m2 += re * re + im * im;
                    }
                    if m2 > pk2 {
                        pk2 = m2;
                    }
                }
            }
            let pk = pk2.sqrt();
            if fam.prefix == primary.prefix {
                primary_peak = pk;
            }
            for &fi in &fam.fields {
                fam_peaks.insert(fi, pk);
            }
        }

        let quadrature = along.filter(|_| complex).and_then(|ci| {
            let cf = &sol.cell_fields[primary.fields[ci]];
            let (mut er, mut ei) = (0.0f64, 0.0f64);
            for c in (0..orig_nc).filter(|&c| orig_core_cell[c]) {
                let cloc = lagrange_nloc(mesh.cell_type(c), cf_space);
                let base = c * cf_stride;
                for a in 0..cloc {
                    let idx = base + a;
                    let re = cf.re[idx];
                    let im = if cf.im.is_empty() { 0.0 } else { cf.im[idx] };
                    let r_rot = re * ct - im * st;
                    let i_rot = re * st + im * ct;
                    er += r_rot * r_rot;
                    ei += i_rot * i_rot;
                }
            }
            (er + ei > 0.0).then_some(er / (er + ei))
        });

        (primary.prefix.clone(), theta, flipped, primary_peak, quadrature, complex, fam_peaks)
    } else if !sol.cell_fields.is_empty() {
        let cf = &sol.cell_fields[0];
        let complex = !cf.im.is_empty();
        let mut pk2 = 0.0f64;
        for c in (0..orig_nc).filter(|&c| orig_core_cell[c]) {
            let cloc = lagrange_nloc(mesh.cell_type(c), cf_space);
            for a in 0..cloc {
                let idx = c * cf_stride + a;
                let re = cf.re[idx];
                let im = if complex { cf.im[idx] } else { 0.0 };
                pk2 = pk2.max(re * re + im * im);
            }
        }
        let pk = pk2.sqrt();
        let mut fp = HashMap::new();
        for i in 0..sol.cell_fields.len() {
            fp.insert(i, pk);
        }
        (cf.name.clone(), 0.0, false, pk, None, complex, fp)
    } else if !owned_fields.is_empty() {
        let pk = owned_fields[0].0.iter().fold(0.0f64, |m, x| m.max(x.abs()));
        (fallback_names[0].clone(), 0.0, false, pk, None, false, HashMap::new())
    } else {
        return Err(Error::invalid(format!("the solution ('{}') has no fields to draw", sol.label)));
    };

    // Build expression Tree
    let (tree, expr_label, field_slots) = if !sol.cell_fields.is_empty() {
        let mut binder = FormulaBinder::new(sol, &fams);
        let (tree, label) = match &o.expr {
            Some(raw) => {
                let norm_expr = rewrite_vector_abs(raw, sol, &fams);
                let t = formula::parse(&norm_expr, &mut binder)
                    .map_err(|e| Error::invalid(format!("the formula '{raw}' does not read: {e}")))?;
                (t, raw.clone())
            }
            None => {
                if let Some(primary) = fams.iter().find(|f| f.prefix == field_name) {
                    let mut terms =
                        primary.fields.iter().map(|&fi| Tree::Call(Fun::Abs2, Box::new(binder.leaf_for_cf(fi))));
                    let first = terms.next().expect("at least one component");
                    let sum = terms.fold(first, |acc, t| Tree::Bin(Op::Add, Box::new(acc), Box::new(t)));
                    (Tree::Call(Fun::RealSqrt, Box::new(sum)), format!("|{field_name}|"))
                } else {
                    let leaf = binder.leaf_for_cf(0);
                    (leaf, field_name.clone())
                }
            }
        };
        let bloch_complex = repeat > 1 && mode_periodic_phase != 0.0;
        let mut leaf_complex = vec![false, false, false];
        let mut slots = Vec::with_capacity(binder.slots.len());
        let (ct, st) = if complex {
            (theta.cos(), theta.sin())
        } else if flipped {
            (-1.0, 0.0)
        } else {
            (1.0, 0.0)
        };
        let (mut nbuf, mut dxi_buf) = (Vec::new(), Vec::new());
        for &fi in &binder.slots {
            let cf = &sol.cell_fields[fi];
            let pk = fam_peaks.get(&fi).copied().unwrap_or(1.0);
            let inv_pk = if pk > 0.0 { 1.0 / pk } else { 1.0 };
            let mult = C::new(ct * inv_pk, st * inv_pk);
            let is_c = !cf.im.is_empty() || bloch_complex;
            leaf_complex.push(is_c);
            let backing = if topo.is_pure_tet {
                let im_ref: &[f64] = if cf.im.is_empty() { empty_slice } else { &cf.im };
                FieldBacking::Borrowed(cf.re.as_slice(), im_ref)
            } else {
                let mut s_re = vec![0.0; ntets * nloc];
                let mut s_im = if cf.im.is_empty() { Vec::new() } else { vec![0.0; ntets * nloc] };
                for st in 0..ntets {
                    let mc = topo.parent_cells[st];
                    let cell_t = mesh.cell_type(mc);
                    let cloc = lagrange_nloc(cell_t, cf_space);
                    let in_base = mc * cf_stride;
                    let out_base = st * nloc;
                    for a in 0..nloc {
                        lagrange_shape_into(cell_t, cf_space, &topo.sub_ref10[st][a], &mut nbuf, &mut dxi_buf);
                        let (mut vr, mut vi) = (0.0, 0.0);
                        for (k, &w) in nbuf.iter().enumerate().take(cloc) {
                            vr += w * cf.re[in_base + k];
                            if !s_im.is_empty() {
                                vi += w * cf.im[in_base + k];
                            }
                        }
                        s_re[out_base + a] = vr;
                        if !s_im.is_empty() {
                            s_im[out_base + a] = vi;
                        }
                    }
                }
                let idx = owned_fields.len();
                owned_fields.push((s_re, s_im));
                FieldBacking::Owned(idx)
            };
            slots.push(FieldSlot { backing, mult });
        }
        tree.check(&leaf_complex).map_err(|m| Error::invalid(format!("the formula '{label}': {m}")))?;
        if !tree.is_real_valued(&leaf_complex) {
            return Err(Error::invalid(format!(
                "the formula '{label}' is complex-valued; wrap it in re(...), im(...), abs(...) or abs2(...)"
            )));
        }
        (tree, label, slots)
    } else {
        // Fallback scalar nodal field
        let label = o.expr.clone().unwrap_or_else(|| fallback_names[0].clone());
        let idx = fallback_names.iter().position(|n| n == &label).unwrap_or(0);
        let inv_pk = if peak > 0.0 { 1.0 / peak } else { 1.0 };
        let slots = vec![FieldSlot { backing: FieldBacking::Owned(idx), mult: C::new(inv_pk, 0.0) }];
        (Tree::Leaf(3), label, slots)
    };

    let mut em = EvalMode {
        note: ModeNote {
            mode: k + 1,
            field: field_name,
            phase_deg: theta.to_degrees(),
            flipped,
            peak,
            quadrature,
            complex,
        },
        nloc,
        order,
        tree,
        expr_label,
        field_slots,
        owned_fields,
        periodic_phase: mode_periodic_phase,
        vmin: 0.0,
        vmax: 1.0,
        signed: false,
        abs_max: 1.0,
    };

    // Parallel range scan across core sub-tets & periodic copies
    let bloch_rots: Vec<C> = (0..repeat)
        .map(|m| {
            let ph = -(m as f64) * mode_periodic_phase;
            C::new(ph.cos(), ph.sin())
        })
        .collect();
    let cell_ids: Vec<usize> = (0..ntets).collect();
    let ranges = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
        let mut lo_v = f64::INFINITY;
        let mut hi_v = f64::NEG_INFINITY;
        let mut vals = [0.0f64; 10];
        for &c in chunk {
            if !core_cell[c] {
                continue;
            }
            for (m, &brot) in bloch_rots.iter().enumerate() {
                let sh = scale3(shift, m as f64);
                em.eval_cell(c, &topo.geom10[c], sh, brot, &mut vals);
                for &v in &vals[..nloc] {
                    if v.is_finite() {
                        lo_v = lo_v.min(v);
                        hi_v = hi_v.max(v);
                    }
                }
            }
        }
        (lo_v, hi_v)
    });
    let (mut vmin, mut vmax) = (f64::INFINITY, f64::NEG_INFINITY);
    for (a, b) in ranges {
        vmin = vmin.min(a);
        vmax = vmax.max(b);
    }
    if !(vmin <= vmax && vmin.is_finite() && vmax.is_finite()) {
        vmin = 0.0;
        vmax = 1.0;
    }
    let abs_max = vmin.abs().max(vmax.abs()).max(1e-30);
    // Signed Coolwarm symmetric around 0 when expr evaluates both negative and positive values (ignore sub-1e-12 rounding dust on abs/abs2)
    let signed = vmin < -1e-12 * abs_max && vmax > 1e-12 * abs_max;
    em.vmin = vmin;
    em.vmax = vmax;
    em.signed = signed;
    em.abs_max = abs_max;
    Ok(em)
}

impl EvalMode<'_> {
    #[inline]
    fn eval_cell_curved(
        &self,
        cell: usize,
        geom: &[[f64; 3]; 10],
        shift: [f64; 3],
        bloch_rot: C,
        curved: bool,
        out: &mut [f64; 10],
    ) {
        self.eval_cell(cell, geom, shift, bloch_rot, out);
        if curved && self.nloc == 4 {
            const EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
            for (k, (a, b)) in EDGES.into_iter().enumerate() {
                out[4 + k] = 0.5 * (out[a] + out[b]);
            }
        }
    }

    #[inline]
    fn eval_slot(&self, slot: &FieldSlot<'_>, idx: usize, bloch_rot: C) -> C {
        let (re_s, im_s): (&[f64], &[f64]) = match &slot.backing {
            FieldBacking::Borrowed(re, im) => (re, im),
            FieldBacking::Owned(i) => {
                let (re, im) = &self.owned_fields[*i];
                (re.as_slice(), im.as_slice())
            }
        };
        let r0 = re_s[idx];
        let i0 = if im_s.is_empty() { 0.0 } else { im_s[idx] };
        let mult = slot.mult;
        let z0 = C::new(r0 * mult.re - i0 * mult.im, r0 * mult.im + i0 * mult.re);
        C::new(z0.re * bloch_rot.re - z0.im * bloch_rot.im, z0.re * bloch_rot.im + z0.im * bloch_rot.re)
    }

    #[inline]
    fn eval_cell(&self, cell: usize, geom: &[[f64; 3]; 10], shift: [f64; 3], bloch_rot: C, out: &mut [f64; 10]) {
        let nloc = self.nloc;
        let base = cell * nloc;
        let mut stack_leaf = [C::new(0.0, 0.0); 16];
        let total_leaves = 3 + self.field_slots.len();
        if total_leaves <= 16 {
            for a in 0..nloc {
                let p = add3(geom[a], shift);
                stack_leaf[0] = C::new(p[0], 0.0);
                stack_leaf[1] = C::new(p[1], 0.0);
                stack_leaf[2] = C::new(p[2], 0.0);
                let idx = base + a;
                for (s, slot) in self.field_slots.iter().enumerate() {
                    stack_leaf[3 + s] = self.eval_slot(slot, idx, bloch_rot);
                }
                out[a] = self.tree.eval(&stack_leaf[..total_leaves]).re;
            }
        } else {
            let mut heap_leaf = vec![C::new(0.0, 0.0); total_leaves];
            for a in 0..nloc {
                let p = add3(geom[a], shift);
                heap_leaf[0] = C::new(p[0], 0.0);
                heap_leaf[1] = C::new(p[1], 0.0);
                heap_leaf[2] = C::new(p[2], 0.0);
                let idx = base + a;
                for (s, slot) in self.field_slots.iter().enumerate() {
                    heap_leaf[3 + s] = self.eval_slot(slot, idx, bloch_rot);
                }
                out[a] = self.tree.eval(&heap_leaf).re;
            }
        }
    }

    #[inline]
    fn colour(&self, v: f64, base_cmap: Cmap) -> [f32; 3] {
        if self.signed {
            Cmap::Coolwarm.at(0.5 + 0.5 * (v / self.abs_max))
        } else if self.vmax > 0.0 {
            base_cmap.at(v / self.vmax)
        } else if self.vmax > self.vmin {
            base_cmap.at((v - self.vmin) / (self.vmax - self.vmin))
        } else {
            base_cmap.at(0.0)
        }
    }
}

// ----------------------------------------------------------------------------------------- sub-tet slicing & clipping primitives

#[derive(Clone, Copy)]
struct PV {
    p: [f64; 3],
    v: f64,
}

#[inline]
fn interp_pv(a: PV, b: PV, da: f64, db: f64) -> PV {
    let denom = da - db;
    let t = if denom.abs() > 1e-300 { (da / denom).clamp(0.0, 1.0) } else { 0.5 };
    PV { p: lerp3(a.p, b.p, t), v: a.v + (b.v - a.v) * t }
}

/// Slices a single linear tetrahedron `tet` at `d == 0` (with Simulation-of-Simplicity `eps > 0` so `d == 0` never stalls),
/// appending 0, 1, or 2 triangles oriented with `plane_normal` into `out`.
fn slice_subtet(tet: [PV; 4], mut d: [f64; 4], eps: f64, plane_normal: [f64; 3], out: &mut Vec<[PV; 3]>) {
    for di in &mut d {
        if di.abs() <= eps {
            *di = eps;
        }
    }
    let mask =
        ((d[0] > 0.0) as u8) | (((d[1] > 0.0) as u8) << 1) | (((d[2] > 0.0) as u8) << 2) | (((d[3] > 0.0) as u8) << 3);
    if mask == 0 || mask == 15 {
        return;
    }
    let mut pts = [PV { p: [0.0; 3], v: 0.0 }; 4];
    let mut n = 0usize;
    for &(i, j) in &SUBTET_EDGES {
        if (d[i] > 0.0) != (d[j] > 0.0) {
            pts[n] = interp_pv(tet[i], tet[j], d[i], d[j]);
            n += 1;
        }
    }
    let orient = |mut tri: [PV; 3]| -> [PV; 3] {
        let nrm = cross3(sub3(tri[1].p, tri[0].p), sub3(tri[2].p, tri[0].p));
        if dot3(nrm, plane_normal) < 0.0 {
            tri.swap(1, 2);
        }
        tri
    };
    if n == 3 {
        out.push(orient([pts[0], pts[1], pts[2]]));
    } else if n == 4 {
        // Order the 4 quad vertices cyclically around their centroid in the plane orthogonal to `plane_normal`
        let cen = scale3(add3(add3(pts[0].p, pts[1].p), add3(pts[2].p, pts[3].p)), 0.25);
        let u_ax = normalize3(sub3(pts[0].p, cen));
        let v_ax = cross3(plane_normal, u_ax);
        let mut angs: [(f64, PV); 4] = std::array::from_fn(|i| {
            let r = sub3(pts[i].p, cen);
            (dot3(r, v_ax).atan2(dot3(r, u_ax)), pts[i])
        });
        angs.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.push(orient([angs[0].1, angs[1].1, angs[2].1]));
        out.push(orient([angs[0].1, angs[2].1, angs[3].1]));
    }
}

/// Active half-space `{ p : sign * p[axis] >= sign * bound }` (`sign = +1.0` for `min`, `-1.0` for `max`).
#[derive(Clone, Copy)]
struct HalfSpace {
    axis: usize,
    sign: f64,
    bound: f64,
    /// Outward normal of the exposed cut face (`-sign` along `axis`).
    out_normal: [f64; 3],
}

impl HalfSpace {
    #[inline]
    fn signed_inside(&self, p: [f64; 3]) -> f64 {
        self.sign * (p[self.axis] - self.bound)
    }
}

fn active_half_spaces(cb: &ClipBox, tot_lo: [f64; 3], tot_hi: [f64; 3]) -> (Vec<HalfSpace>, bool) {
    let span = (0..3).map(|a| tot_hi[a] - tot_lo[a]).fold(0.0f64, f64::max).max(1e-30);
    let tol = 1e-9 * span;
    let nudge = 1e-11 * span;
    let mut planes = Vec::new();
    let pairs = [(0, cb.xmin, cb.xmax), (1, cb.ymin, cb.ymax), (2, cb.zmin, cb.zmax)];
    for (axis, lo_opt, hi_opt) in pairs {
        if let (Some(a), Some(b)) = (lo_opt, hi_opt) {
            if a >= b {
                return (Vec::new(), true);
            }
        }
        if let Some(lo_v) = lo_opt {
            if lo_v >= tot_hi[axis] - tol {
                return (Vec::new(), true);
            }
            if lo_v > tot_lo[axis] + tol {
                let mut n = [0.0; 3];
                n[axis] = -1.0;
                planes.push(HalfSpace { axis, sign: 1.0, bound: lo_v + nudge, out_normal: n });
            }
        }
        if let Some(hi_v) = hi_opt {
            if hi_v <= tot_lo[axis] + tol {
                return (Vec::new(), true);
            }
            if hi_v < tot_hi[axis] - tol {
                let mut n = [0.0; 3];
                n[axis] = 1.0;
                planes.push(HalfSpace { axis, sign: -1.0, bound: hi_v - nudge, out_normal: n });
            }
        }
    }
    (planes, false)
}

/// Sutherland-Hodgman clip of a 3D triangle against `planes` (skipping `skip_idx` when clipping a cut face on plane `skip_idx`).
fn clip_poly_against_planes(tri: [PV; 3], planes: &[HalfSpace], skip_idx: Option<usize>, out: &mut Vec<[PV; 3]>) {
    let mut poly: Vec<PV> = vec![tri[0], tri[1], tri[2]];
    let mut next: Vec<PV> = Vec::with_capacity(8);
    for (pi, pl) in planes.iter().enumerate() {
        if Some(pi) == skip_idx {
            continue;
        }
        next.clear();
        let m = poly.len();
        if m < 3 {
            return;
        }
        for i in 0..m {
            let cur = poly[i];
            let prv = poly[(i + m - 1) % m];
            let dc = pl.signed_inside(cur.p);
            let dp = pl.signed_inside(prv.p);
            let cur_in = dc >= 0.0;
            let prv_in = dp >= 0.0;
            if cur_in != prv_in {
                next.push(interp_pv(prv, cur, dp, dc));
            }
            if cur_in {
                next.push(cur);
            }
        }
        std::mem::swap(&mut poly, &mut next);
    }
    if poly.len() >= 3 {
        for i in 1..poly.len() - 1 {
            out.push([poly[0], poly[i], poly[i + 1]]);
        }
    }
}

/// Clips a 3D line segment `[a, b]` against `planes`.
fn clip_seg3d(mut a: [f64; 3], mut b: [f64; 3], planes: &[HalfSpace]) -> Option<([f64; 3], [f64; 3])> {
    for pl in planes {
        let da = pl.signed_inside(a);
        let db = pl.signed_inside(b);
        if da < 0.0 && db < 0.0 {
            return None;
        }
        if (da < 0.0) != (db < 0.0) {
            let t = (da / (da - db)).clamp(0.0, 1.0);
            let p = lerp3(a, b, t);
            if da < 0.0 {
                a = p;
            } else {
                b = p;
            }
        }
    }
    Some((a, b))
}

// ----------------------------------------------------------------------------------------------- plane frame for Slice3d

struct SliceFrame {
    origin: [f64; 3],
    normal: [f64; 3],
    e_u: [f64; 3],
    e_v: [f64; 3],
    at: Option<f64>,
    subtitle: String,
}

impl SliceFrame {
    fn from_options(o: &FigureOptions, tot_lo: [f64; 3], tot_hi: [f64; 3]) -> Result<SliceFrame, Error> {
        let spec =
            o.plane.unwrap_or_else(|| PlaneSpec::Axis { axis: 'z', at: o.at.unwrap_or(0.5 * (tot_lo[2] + tot_hi[2])) });
        match spec {
            PlaneSpec::Axis { axis, at } => {
                if !at.is_finite() {
                    return Err(Error::invalid("plane `at` coordinate must be finite"));
                }
                match axis.to_ascii_lowercase() {
                    'x' => Ok(SliceFrame {
                        origin: [at, 0.0, 0.0],
                        normal: [1.0, 0.0, 0.0],
                        e_u: [0.0, 1.0, 0.0],
                        e_v: [0.0, 0.0, 1.0],
                        at: Some(at),
                        subtitle: format!("slice x = {} (axes y, z)", si(at, "m")),
                    }),
                    'y' => Ok(SliceFrame {
                        origin: [0.0, at, 0.0],
                        normal: [0.0, 1.0, 0.0],
                        e_u: [1.0, 0.0, 0.0],
                        e_v: [0.0, 0.0, 1.0],
                        at: Some(at),
                        subtitle: format!("slice y = {} (axes x, z)", si(at, "m")),
                    }),
                    'z' => Ok(SliceFrame {
                        origin: [0.0, 0.0, at],
                        normal: [0.0, 0.0, 1.0],
                        e_u: [1.0, 0.0, 0.0],
                        e_v: [0.0, 1.0, 0.0],
                        at: Some(at),
                        subtitle: format!("slice z = {} (axes x, y)", si(at, "m")),
                    }),
                    other => Err(Error::invalid(format!("plane axis must be 'x', 'y' or 'z', not '{other}'"))),
                }
            }
            PlaneSpec::General { origin, normal } => {
                if origin.iter().chain(normal.iter()).any(|x| !x.is_finite()) {
                    return Err(Error::invalid("plane `origin` and `normal` must be finite"));
                }
                let nlen = norm3(normal);
                if nlen <= 1e-30 {
                    return Err(Error::invalid("plane `normal` must be non-zero"));
                }
                let n = scale3(normal, 1.0 / nlen);
                let up_ref = if n[2].abs() < 0.99 { [0.0, 0.0, 1.0] } else { [0.0, 1.0, 0.0] };
                let e_v = normalize3(sub3(up_ref, scale3(n, dot3(up_ref, n))));
                let e_u = normalize3(cross3(e_v, n));
                Ok(SliceFrame {
                    origin,
                    normal: n,
                    e_u,
                    e_v,
                    at: None,
                    subtitle: format!("slice n = ({:.2}, {:.2}, {:.2})", n[0], n[1], n[2]),
                })
            }
        }
    }

    #[inline]
    fn dist(&self, p: [f64; 3]) -> f64 {
        dot3(sub3(p, self.origin), self.normal)
    }

    #[inline]
    fn project_2d(&self, p: [f64; 3]) -> [f64; 2] {
        let r = sub3(p, self.origin);
        [dot3(r, self.e_u), dot3(r, self.e_v)]
    }
}

// ----------------------------------------------------------------------------------------- main 3D figure entry point

fn mode_bloch_phase(
    result: &SolveResult,
    k: usize,
    lambda: f64,
    fallback_phase: f64,
    base_phase_1: Option<f64>,
) -> f64 {
    let exact_scalar = |name: &str| -> Option<f64> {
        result
            .scalars
            .iter()
            .find(|(n, _)| n == name)
            .and_then(|(_, v)| if let Scalar::Num(x) = v { Some(*x) } else { None })
    };
    let mode_phase_of = |m_1based: usize| -> Option<f64> {
        exact_scalar(&format!("phase {m_1based} (rad)"))
            .or_else(|| exact_scalar(&format!("k_y re {m_1based} (rad/m)")).map(|ky| ky * lambda))
    };
    // If fallback_phase was explicitly set by caller to something different from mode 1's scalar phase, honour caller's override
    if fallback_phase != 0.0 && base_phase_1.is_none_or(|p1| (fallback_phase - p1).abs() > 1e-12) {
        return fallback_phase;
    }
    mode_phase_of(k + 1).unwrap_or(fallback_phase)
}

/// Renders `Slice3d`, `Cutaway3d`, `Isosurface3d`, `Mesh3d`, or `Quad` on a 3D [`MixedDiscretisation`].
pub fn figure_3d_on(mesh: &MixedDiscretisation, result: &SolveResult, o: &FigureOptions) -> Result<Figure, Error> {
    if mesh.dim != 3 {
        return Err(Error::invalid(format!("`{}` requires a 3D mesh (this mesh is {}D)", o.kind.as_str(), mesh.dim)));
    }
    if matches!(o.kind, Kind::Mesh3d | Kind::Quad) {
        if let Some(m) = &o.modes {
            if let Some(&bad) = m.iter().find(|&&k| k >= result.solutions.len()) {
                return Err(Error::invalid(format!(
                    "mode {} is not in the result, which has {}",
                    bad + 1,
                    result.solutions.len()
                )));
            }
        }
        let title = format!("{}: 3D mesh", result.physics);
        return mesh_figure_3d_on(mesh, None, o, Some(&title), &[]);
    }

    let repeat = o.repeat_periodic.max(1);
    let topo = Mesh3dTopo::build(mesh);
    let shift = if repeat > 1 { o.periodic_shift.unwrap_or([0.0, topo.hi[1] - topo.lo[1], 0.0]) } else { [0.0; 3] };
    let lambda = norm3(shift);

    // Tiled bounding box
    let mut tot_lo = topo.lo;
    let mut tot_hi = topo.hi;
    let max_shift = scale3(shift, (repeat - 1) as f64);
    for a in 0..3 {
        tot_lo[a] = tot_lo[a].min(topo.lo[a] + max_shift[a]);
        tot_hi[a] = tot_hi[a].max(topo.hi[a] + max_shift[a]);
    }

    if result.solutions.is_empty() {
        return Err(Error::invalid("the result has no solutions to draw"));
    }
    let picks: Vec<usize> = match &o.modes {
        Some(m) => m.clone(),
        None => (0..result.solutions.len().min(o.max_modes.max(1))).collect(),
    };
    if picks.is_empty() {
        return Err(Error::invalid("`modes` selects no modes to draw"));
    }
    if let Some(&bad) = picks.iter().find(|&&k| k >= result.solutions.len()) {
        return Err(Error::invalid(format!(
            "mode {} is not in the result, which has {}",
            bad + 1,
            result.solutions.len()
        )));
    }

    let base_phase_1 = {
        let p1 = result
            .scalars
            .iter()
            .find(|(n, _)| n == "phase 1 (rad)")
            .and_then(|(_, v)| if let Scalar::Num(x) = v { Some(*x) } else { None })
            .or_else(|| {
                result.scalars.iter().find(|(n, _)| n == "k_y re 1 (rad/m)").and_then(|(_, v)| {
                    if let Scalar::Num(x) = v {
                        Some(*x * lambda)
                    } else {
                        None
                    }
                })
            });
        p1
    };

    let mut modes = Vec::with_capacity(picks.len());
    for &k in &picks {
        let m_phase = mode_bloch_phase(result, k, lambda, o.periodic_phase, base_phase_1);
        modes.push((k, prepare_mode(mesh, &topo, result, k, o, shift, repeat, m_phase)?));
    }

    match o.kind {
        Kind::Slice3d => render_slice_3d(&topo, result, o, &modes, shift, repeat, tot_lo, tot_hi),
        Kind::Cutaway3d => render_cutaway_3d(&topo, result, o, &modes, shift, repeat, tot_lo, tot_hi),
        Kind::Isosurface3d => render_isosurface_3d(&topo, result, o, &modes, shift, repeat, tot_lo, tot_hi),
        _ => unreachable!(),
    }
}

// ----------------------------------------------------------------------------------------- 1. Slice3d implementation

#[allow(clippy::too_many_arguments)]
fn render_slice_3d(
    topo: &Mesh3dTopo,
    result: &SolveResult,
    o: &FigureOptions,
    modes: &[(usize, EvalMode<'_>)],
    shift: [f64; 3],
    repeat: usize,
    tot_lo: [f64; 3],
    tot_hi: [f64; 3],
) -> Result<Figure, Error> {
    let mut sf = SliceFrame::from_options(o, tot_lo, tot_hi)?;

    // Check distance range of tiled mesh corners against slice plane; nudge inward by 1e-11 * span if sitting right on an outer mesh face
    let mut d_min = f64::INFINITY;
    let mut d_max = f64::NEG_INFINITY;
    for ix in 0..2 {
        for iy in 0..2 {
            for iz in 0..2 {
                let p = [
                    if ix == 0 { tot_lo[0] } else { tot_hi[0] },
                    if iy == 0 { tot_lo[1] } else { tot_hi[1] },
                    if iz == 0 { tot_lo[2] } else { tot_hi[2] },
                ];
                let d = sf.dist(p);
                d_min = d_min.min(d);
                d_max = d_max.max(d);
            }
        }
    }
    let span = (0..3).map(|a| tot_hi[a] - tot_lo[a]).fold(0.0f64, f64::max).max(1e-30);
    let eps = 1e-13 * span;
    if d_min > 1e-7 * span || d_max < -1e-7 * span {
        return Err(Error::invalid("the slice plane does not intersect the 3D mesh"));
    }
    if d_min >= -1e-10 * span && d_max > 1e-9 * span {
        sf.origin = add3(sf.origin, scale3(sf.normal, 1e-11 * span));
    } else if d_max <= 1e-10 * span && d_min < -1e-9 * span {
        sf.origin = add3(sf.origin, scale3(sf.normal, -1e-11 * span));
    }

    // Extract crisp 2D region/exterior vector outline segments on the slice plane once
    let nc = topo.n_tets();
    let cell_ids: Vec<usize> = (0..nc).collect();
    let curved = topo.has_curved;
    let outline_segs: Vec<[[f64; 2]; 2]> = if o.show_edges == EdgeMode::Regions {
        let seg_chunks = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
            let mut segs = Vec::new();
            for &c in chunk {
                let dom_c = topo.cell_labels[c];
                let g0 = &topo.geom10[c];
                for m in 0..repeat {
                    let sh = scale3(shift, m as f64);
                    for (f, &(fv, _, mids)) in TET_FACES.iter().enumerate() {
                        let nb = topo.face_neighbor[c * 4 + f];
                        let draw_face = if nb == u32::MAX {
                            true
                        } else {
                            let c2 = nb as usize;
                            // Emit interior inter-region interface once (from lower cell index)
                            c < c2 && dom_c != topo.cell_labels[c2]
                        };
                        if !draw_face {
                            continue;
                        }
                        let sub_tris: &[[usize; 3]] = if result.field_sample_order() == 2 || curved {
                            &[
                                [fv[0], mids[0], mids[1]],
                                [mids[0], fv[1], mids[2]],
                                [mids[1], mids[2], fv[2]],
                                [mids[0], mids[2], mids[1]],
                            ]
                        } else {
                            &[[fv[0], fv[1], fv[2]]]
                        };
                        for st in sub_tris {
                            let p = [add3(g0[st[0]], sh), add3(g0[st[1]], sh), add3(g0[st[2]], sh)];
                            let mut d = [sf.dist(p[0]), sf.dist(p[1]), sf.dist(p[2])];
                            for di in &mut d {
                                if di.abs() <= eps {
                                    *di = eps;
                                }
                            }
                            let mut cross_pts = [[0.0; 2]; 3];
                            let mut np = 0usize;
                            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                                if (d[a] > 0.0) != (d[b] > 0.0) && np < 3 {
                                    let t = (d[a] / (d[a] - d[b])).clamp(0.0, 1.0);
                                    cross_pts[np] = sf.project_2d(lerp3(p[a], p[b], t));
                                    np += 1;
                                }
                            }
                            if np == 2 {
                                segs.push([cross_pts[0], cross_pts[1]]);
                            }
                        }
                    }
                }
            }
            segs
        });
        seg_chunks.into_iter().flatten().collect()
    } else {
        Vec::new()
    };

    // Extract sliced 2D field triangles per mode in parallel
    type ModeSlice = (Vec<ColouredTri>, [f64; 4]);
    let mut mode_slices: Vec<ModeSlice> = Vec::with_capacity(modes.len());
    for (_, em) in modes {
        let bloch_rots: Vec<C> = (0..repeat)
            .map(|m| {
                let ph = -(m as f64) * em.periodic_phase;
                C::new(ph.cos(), ph.sin())
            })
            .collect();
        let subtets: &[[usize; 4]] = if em.order == 2 || curved { &P2_SUBTETS } else { &P1_SUBTETS };
        let tri_chunks = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
            let mut tris: Vec<ColouredTri> = Vec::new();
            let mut bb = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
            let mut vals = [0.0f64; 10];
            let mut p_sh = [[0.0; 3]; 10];
            let mut d10 = [0.0f64; 10];
            let mut cut_buf = Vec::with_capacity(4);

            for &c in chunk {
                let g0 = &topo.geom10[c];
                for (m, &brot) in bloch_rots.iter().enumerate() {
                    let sh = scale3(shift, m as f64);
                    // Fast reject on the 4 vertices (or 10 nodes if curved)
                    let n_check = if curved { 10 } else { 4 };
                    let (mut c_dmin, mut c_dmax) = (f64::INFINITY, f64::NEG_INFINITY);
                    for a in 0..n_check {
                        let pa = add3(g0[a], sh);
                        p_sh[a] = pa;
                        let da = sf.dist(pa);
                        d10[a] = da;
                        c_dmin = c_dmin.min(da);
                        c_dmax = c_dmax.max(da);
                    }
                    if c_dmin > eps * 4.0 || c_dmax < -eps * 4.0 {
                        continue;
                    }
                    let n_fill = if em.order == 2 || curved { 10 } else { em.nloc };
                    for a in n_check..n_fill {
                        let pa = add3(g0[a], sh);
                        p_sh[a] = pa;
                        d10[a] = sf.dist(pa);
                    }
                    em.eval_cell_curved(c, g0, sh, brot, curved, &mut vals);
                    for st in subtets {
                        let tet = [
                            PV { p: p_sh[st[0]], v: vals[st[0]] },
                            PV { p: p_sh[st[1]], v: vals[st[1]] },
                            PV { p: p_sh[st[2]], v: vals[st[2]] },
                            PV { p: p_sh[st[3]], v: vals[st[3]] },
                        ];
                        let dt = [d10[st[0]], d10[st[1]], d10[st[2]], d10[st[3]]];
                        cut_buf.clear();
                        slice_subtet(tet, dt, eps, sf.normal, &mut cut_buf);
                        for tri in &cut_buf {
                            let q = [sf.project_2d(tri[0].p), sf.project_2d(tri[1].p), sf.project_2d(tri[2].p)];
                            for qi in &q {
                                bb[0] = bb[0].min(qi[0]);
                                bb[1] = bb[1].max(qi[0]);
                                bb[2] = bb[2].min(qi[1]);
                                bb[3] = bb[3].max(qi[1]);
                            }
                            let cols =
                                [em.colour(tri[0].v, o.cmap), em.colour(tri[1].v, o.cmap), em.colour(tri[2].v, o.cmap)];
                            tris.push((q, cols));
                        }
                    }
                }
            }
            (tris, bb)
        });
        let mut all_tris = Vec::new();
        let mut bb = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for (t, b) in tri_chunks {
            all_tris.extend(t);
            bb[0] = bb[0].min(b[0]);
            bb[1] = bb[1].max(b[1]);
            bb[2] = bb[2].min(b[2]);
            bb[3] = bb[3].max(b[3]);
        }
        mode_slices.push((all_tris, bb));
    }

    if mode_slices.iter().all(|(t, _)| t.is_empty()) {
        return Err(Error::invalid("the slice plane intersected no cells of the 3D mesh"));
    }

    // Window & layout
    let win = match o.window {
        Some(w) => w,
        None => {
            let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
            for (_, mb) in &mode_slices {
                b[0] = b[0].min(mb[0]);
                b[1] = b[1].max(mb[1]);
                b[2] = b[2].min(mb[2]);
                b[3] = b[3].max(mb[3]);
            }
            let pad = 0.04 * (b[1] - b[0]).max(b[3] - b[2]).max(1e-12);
            [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
        }
    };
    if !(win[1] > win[0] && win[3] > win[2]) {
        return Err(Error::invalid("the window of the figure is empty"));
    }
    let aspect = ((win[3] - win[2]) / (win[1] - win[0])).clamp(0.25, 1.6);
    let (pw, ph) = (o.panel_width, o.panel_width * aspect);
    let win = fit_aspect(win, aspect);

    let n_panels = modes.len();
    let ncols = o.columns.clamp(1, 8).min(n_panels);
    let nrows = n_panels.div_ceil(ncols);
    let (left, lab, gap, head_h, top_title, foot) = (14.0, 42.0, 14.0, 46.0, 54.0, 68.0);
    let stride = lab + pw + gap;
    let (_, uname) = length_unit(win[1] - win[0]);
    let key_note = format!(
        "{} (un-averaged P2 slice, axes in {uname}{})",
        modes[0].1.expr_label,
        if repeat > 1 { format!(", tiled {repeat}x") } else { String::new() }
    );
    let width =
        (left + ncols as f64 * stride + 6.0).max(left + lab + 180.0 + 12.0 + text_width(&key_note, 11.0) + 16.0);
    let row_h = head_h + ph + 30.0;
    let height = top_title + nrows as f64 * row_h + foot;
    let mut cv = Canvas::new(width, height);
    cv.bold(left, 30.0, &format!("{}: {} ({})", result.physics, result.study, sf.subtitle), 18.0, INK, Anchor::Start);
    let (unit, _) = length_unit(win[1] - win[0]);

    for (idx, ((k, em), (tris, _))) in modes.iter().zip(mode_slices.iter()).enumerate() {
        let (r, c0) = (idx / ncols, idx % ncols);
        let x = left + lab + c0 as f64 * stride;
        let y = top_title + r as f64 * row_h + head_h;
        let fr = Frame { x, y, w: pw, h: ph, win };
        cv.push(Item::Rect { x, y, w: pw, h: ph, fill: Some(PANEL_BG), stroke: None });

        let (iw, ih) = ((pw * 2.0).ceil() as u32, (ph * 2.0).ceil() as u32);
        let to_img = |q: [f64; 2]| -> [f64; 2] {
            let f = fr.map(q);
            [(f[0] - x) * 2.0, (f[1] - y) * 2.0]
        };
        let img_tris: Vec<ColouredTri> =
            tris.iter().map(|(q, col)| ([to_img(q[0]), to_img(q[1]), to_img(q[2])], *col)).collect();
        cv.push(Item::Image { x, y, w: pw, h: ph, px: iw, py: ih, rgba: raster_field(iw, ih, &img_tris) });

        if o.show_edges == EdgeMode::Mesh {
            for (q, _) in tris {
                for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                    if let Some(pts) = clip(fr.map(q[a]), fr.map(q[b]), [x, y, x + pw, y + ph]) {
                        cv.push(Item::Line { pts: pts.to_vec(), color: [148, 163, 184, 110], width: 0.5 });
                    }
                }
            }
        } else if o.show_edges == EdgeMode::Regions {
            for seg in &outline_segs {
                if let Some(pts) = clip(fr.map(seg[0]), fr.map(seg[1]), [x, y, x + pw, y + ph]) {
                    cv.push(Item::Line { pts: pts.to_vec(), color: OUTLINE, width: 1.0 });
                }
            }
        }

        cv.push(Item::Rect { x, y, w: pw, h: ph, fill: None, stroke: Some(([71, 85, 105, 255], 0.8)) });
        draw_ticks(&mut cv, &fr, unit);
        if em.signed {
            cv.text(x + pw - 4.0, y + 12.0, &format!("+-{:.2}", em.abs_max), 10.5, WHITE_INK, Anchor::End);
        }

        let (head, sub) = mode_lines(result, *k);
        let hy = top_title + r as f64 * row_h;
        cv.bold(x, hy + 16.0, &head, 14.0, INK, Anchor::Start);
        if !sub.is_empty() {
            cv.text(x, hy + 31.0, &sub, 11.0, MUTED, Anchor::Start);
        }
    }

    draw_colorbar(
        &mut cv,
        left + lab,
        top_title + nrows as f64 * row_h + 14.0,
        if modes[0].1.signed { Cmap::Coolwarm } else { o.cmap },
        modes[0].1.signed,
        modes[0].1.abs_max,
        modes[0].1.vmax,
        &key_note,
    );

    let notes = modes.iter().map(|(_, m)| m.note.clone()).collect();
    Ok(Figure {
        canvas: cv,
        modes: notes,
        window: win,
        at: sf.at,
        regions_shown: Vec::new(),
        bbox: Some([tot_lo, tot_hi]),
        discrete_palette: false,
        warnings: Vec::new(),
    })
}

const WHITE_INK: Rgba = [241, 245, 249, 240];

// ------------------------------------------------------------------------------- 3D camera projection & shared helpers

struct Proj3d {
    center: [f64; 3],
    right: [f64; 3],
    up: [f64; 3],
    view_dir: [f64; 3],
    radius: f64,
    win: [f64; 4],
}

impl Proj3d {
    fn new(
        cam: Camera3d,
        lo: [f64; 3],
        hi: [f64; 3],
        user_win: Option<[f64; 4]>,
        aspect_clamp: (f64, f64),
    ) -> (Proj3d, f64) {
        let (right, up, view_dir) = cam.basis();
        let center = [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1]), 0.5 * (lo[2] + hi[2])];
        let diag = norm3(sub3(hi, lo)).max(1e-30);
        let radius = 0.5 * diag;
        let mut bb = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        for ix in 0..2 {
            for iy in 0..2 {
                for iz in 0..2 {
                    let p = [
                        if ix == 0 { lo[0] } else { hi[0] },
                        if iy == 0 { lo[1] } else { hi[1] },
                        if iz == 0 { lo[2] } else { hi[2] },
                    ];
                    let r = sub3(p, center);
                    let u = dot3(r, right);
                    let v = dot3(r, up);
                    bb[0] = bb[0].min(u);
                    bb[1] = bb[1].max(u);
                    bb[2] = bb[2].min(v);
                    bb[3] = bb[3].max(v);
                }
            }
        }
        let raw_win = user_win.unwrap_or_else(|| {
            let pad = 0.08 * (bb[1] - bb[0]).max(bb[3] - bb[2]).max(1e-12);
            [bb[0] - pad, bb[1] + pad, bb[2] - pad, bb[3] + pad]
        });
        let aspect =
            ((raw_win[3] - raw_win[2]) / (raw_win[1] - raw_win[0]).max(1e-30)).clamp(aspect_clamp.0, aspect_clamp.1);
        let win = fit_aspect(raw_win, aspect);
        (Proj3d { center, right, up, view_dir, radius, win }, aspect)
    }

    /// Maps world 3D point `p` into image pixel coordinates `(px, py)` of an `iw x ih` image plus normalized depth `z` in `[0.05, 0.95]`.
    #[inline]
    fn map_px(&self, p: [f64; 3], iw: f64, ih: f64) -> [f64; 3] {
        let r = sub3(p, self.center);
        let u = dot3(r, self.right);
        let v = dot3(r, self.up);
        let d = dot3(r, self.view_dir);
        let px = (u - self.win[0]) / (self.win[1] - self.win[0]) * iw;
        let py = (self.win[3] - v) / (self.win[3] - self.win[2]) * ih;
        let z = 0.5 + 0.45 * (d / self.radius.max(1e-30));
        [px, py, z]
    }
}

fn draw_triad(cv: &mut Canvas, cam: Camera3d, ox: f64, oy: f64, len: f64) {
    let (right, up, _) = cam.basis();
    let axes = [
        ([1.0, 0.0, 0.0], "x", [248, 113, 113, 240]),
        ([0.0, 1.0, 0.0], "y", [74, 222, 128, 240]),
        ([0.0, 0.0, 1.0], "z", [96, 165, 250, 240]),
    ];
    for (ax, name, col) in axes {
        let dx = dot3(ax, right) * len;
        let dy = -dot3(ax, up) * len;
        let end = [ox + dx, oy + dy];
        cv.push(Item::Line { pts: vec![[ox, oy], end], color: col, width: 1.5 });
        cv.text(ox + dx * 1.32, oy + dy * 1.32 + 3.5, name, 9.5, col, Anchor::Middle);
    }
}

#[allow(clippy::too_many_arguments)]
fn draw_colorbar(cv: &mut Canvas, x0: f64, ky: f64, cmap: Cmap, signed: bool, abs_max: f64, vmax: f64, label: &str) {
    let kw = 180.0;
    let steps = 40;
    for i in 0..steps {
        let t = i as f64 / (steps - 1) as f64;
        cv.push(Item::Rect {
            x: x0 + i as f64 * kw / steps as f64,
            y: ky,
            w: kw / steps as f64 + 0.6,
            h: 10.0,
            fill: Some(bytes(cmap.at(t))),
            stroke: None,
        });
    }
    let (l_txt, r_txt) = if signed {
        (format!("-{abs_max:.2}"), format!("+{abs_max:.2}"))
    } else {
        ("0".to_string(), format!("{:.2}", if vmax > 0.0 { vmax } else { 1.0 }))
    };
    cv.text(x0, ky + 24.0, &l_txt, 10.5, MUTED, Anchor::Start);
    cv.text(x0 + kw, ky + 24.0, &r_txt, 10.5, MUTED, Anchor::End);
    cv.text(x0 + kw + 12.0, ky + 9.0, label, 11.0, MUTED, Anchor::Start);
}

// ------------------------------------------------------------------------------- marching-tets smooth isosurface extraction

type QuantEdge = ([i64; 3], [i64; 3], [f64; 3], [f64; 3]);

struct IsoTriRaw {
    p: [[f64; 3]; 3],
    shell: u16,
    dom: i32,
}

#[allow(clippy::too_many_arguments)]
fn extract_isosurface_tris(
    topo: &Mesh3dTopo,
    em: &EvalMode<'_>,
    levels: &[f64],
    planes: &[HalfSpace],
    shift: [f64; 3],
    repeat: usize,
    base_cmap: Cmap,
    proj: &Proj3d,
    iw: f64,
    ih: f64,
    alpha: f32,
) -> Vec<Tri3d> {
    if levels.is_empty() {
        return Vec::new();
    }
    let nc = topo.n_tets();
    let span = norm3(sub3(topo.hi, topo.lo)).max(1e-30);
    let val_eps = 1e-12 * em.abs_max.max(1e-30);
    let bloch_rots: Vec<C> = (0..repeat)
        .map(|m| {
            let ph = -(m as f64) * em.periodic_phase;
            C::new(ph.cos(), ph.sin())
        })
        .collect();
    let curved = topo.has_curved;
    let subtets: &[[usize; 4]] = if em.order == 2 || curved { &P2_SUBTETS } else { &P1_SUBTETS };
    let n_nodes_eval = if em.order == 2 || curved { 10 } else { em.nloc };
    let cell_ids: Vec<usize> = (0..nc).collect();

    let raw_chunks = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
        let mut out: Vec<IsoTriRaw> = Vec::new();
        let mut vals = [0.0f64; 10];
        let mut p_sh = [[0.0; 3]; 10];
        let mut slice_buf = Vec::with_capacity(4);
        let mut clip_buf = Vec::with_capacity(6);

        for &c in chunk {
            let dom = topo.cell_labels[c];
            let g0 = &topo.geom10[c];
            for (m, &brot) in bloch_rots.iter().enumerate() {
                let sh = scale3(shift, m as f64);
                // Optional ClipBox reject
                if !planes.is_empty() {
                    let mut outside = false;
                    for pl in planes {
                        if (0..4).all(|vi| pl.signed_inside(add3(g0[vi], sh)) < 0.0) && !curved {
                            outside = true;
                            break;
                        }
                    }
                    if outside {
                        continue;
                    }
                }
                em.eval_cell_curved(c, g0, sh, brot, curved, &mut vals);
                let (mut vmin_c, mut vmax_c) = (f64::INFINITY, f64::NEG_INFINITY);
                for &v in &vals[..n_nodes_eval] {
                    vmin_c = vmin_c.min(v);
                    vmax_c = vmax_c.max(v);
                }
                if !levels.iter().any(|&lv| lv >= vmin_c - val_eps && lv <= vmax_c + val_eps) {
                    continue;
                }
                for a in 0..n_nodes_eval {
                    p_sh[a] = add3(g0[a], sh);
                }
                for (si, &lv) in levels.iter().enumerate() {
                    if lv < vmin_c - val_eps || lv > vmax_c + val_eps {
                        continue;
                    }
                    for st in subtets {
                        let d = [vals[st[0]] - lv, vals[st[1]] - lv, vals[st[2]] - lv, vals[st[3]] - lv];
                        // Estimate scalar gradient direction in sub-tet so normals point consistently along -grad(v) (outward from high-|v| lobe)
                        let tet = [
                            PV { p: p_sh[st[0]], v: lv },
                            PV { p: p_sh[st[1]], v: lv },
                            PV { p: p_sh[st[2]], v: lv },
                            PV { p: p_sh[st[3]], v: lv },
                        ];
                        let sign_lv = if lv < 0.0 { 1.0 } else { -1.0 };
                        let grad_approx = add3(
                            add3(
                                scale3(sub3(tet[1].p, tet[0].p), d[1] - d[0]),
                                scale3(sub3(tet[2].p, tet[0].p), d[2] - d[0]),
                            ),
                            scale3(sub3(tet[3].p, tet[0].p), d[3] - d[0]),
                        );
                        let out_dir = normalize3(scale3(grad_approx, sign_lv));
                        slice_buf.clear();
                        slice_subtet(tet, d, val_eps, out_dir, &mut slice_buf);
                        if planes.is_empty() {
                            for tri in &slice_buf {
                                out.push(IsoTriRaw { p: [tri[0].p, tri[1].p, tri[2].p], shell: si as u16, dom });
                            }
                        } else {
                            for tri in &slice_buf {
                                clip_buf.clear();
                                clip_poly_against_planes(*tri, planes, None, &mut clip_buf);
                                for ct in &clip_buf {
                                    out.push(IsoTriRaw { p: [ct[0].p, ct[1].p, ct[2].p], shell: si as u16, dom });
                                }
                            }
                        }
                    }
                }
            }
        }
        out
    });

    let raw: Vec<IsoTriRaw> = raw_chunks.into_iter().flatten().collect();
    if raw.is_empty() {
        return Vec::new();
    }

    // Smooth vertex normals per (shell, domain_label) without welding field values across domains
    let inv_q = 1e6 / span;
    let qkey = |shell: u16, dom: i32, p: [f64; 3]| -> (u16, i32, i64, i64, i64) {
        (shell, dom, (p[0] * inv_q).round() as i64, (p[1] * inv_q).round() as i64, (p[2] * inv_q).round() as i64)
    };
    let mut n_acc: HashMap<(u16, i32, i64, i64, i64), [f64; 3]> = HashMap::with_capacity(raw.len() * 2);
    for t in &raw {
        let fnrm = cross3(sub3(t.p[1], t.p[0]), sub3(t.p[2], t.p[0]));
        for k in 0..3 {
            let e = n_acc.entry(qkey(t.shell, t.dom, t.p[k])).or_insert([0.0; 3]);
            e[0] += fnrm[0];
            e[1] += fnrm[1];
            e[2] += fnrm[2];
        }
    }

    // Key light from upper-left of camera + headlight fill
    let key_light =
        normalize3(add3(add3(scale3(proj.right, -0.35), scale3(proj.up, 0.55)), scale3(proj.view_dir, -0.75)));
    let head_light = scale3(proj.view_dir, -1.0);

    let shell_cols: Vec<[f32; 3]> = levels.iter().map(|&lv| em.colour(lv, base_cmap)).collect();
    raw.iter()
        .map(|t| {
            let base = shell_cols[t.shell as usize];
            let mut c = [[0.0f32; 3]; 3];
            let mut p2d = [[0.0f64; 3]; 3];
            let fallback_n = normalize3(cross3(sub3(t.p[1], t.p[0]), sub3(t.p[2], t.p[0])));
            for k in 0..3 {
                p2d[k] = proj.map_px(t.p[k], iw, ih);
                let vn = n_acc.get(&qkey(t.shell, t.dom, t.p[k])).copied().map(normalize3).unwrap_or(fallback_n);
                let ndl = dot3(vn, key_light).abs();
                let ndh = dot3(vn, head_light).abs();
                let spec = ndl.powi(12) * 0.18;
                let shade = (0.34 + 0.52 * ndl + 0.14 * ndh) as f32;
                c[k] = [
                    (base[0] * shade + spec as f32).clamp(0.0, 1.0),
                    (base[1] * shade + spec as f32).clamp(0.0, 1.0),
                    (base[2] * shade + spec as f32).clamp(0.0, 1.0),
                ];
            }
            Tri3d { p: p2d, c, alpha }
        })
        .collect()
}

// ------------------------------------------------------------------------------- 2. Cutaway3d implementation

#[allow(clippy::too_many_arguments)]
fn render_cutaway_3d(
    topo: &Mesh3dTopo,
    result: &SolveResult,
    o: &FigureOptions,
    modes: &[(usize, EvalMode<'_>)],
    shift: [f64; 3],
    repeat: usize,
    tot_lo: [f64; 3],
    tot_hi: [f64; 3],
) -> Result<Figure, Error> {
    let default_cb = ClipBox { zmax: Some(0.5 * (tot_lo[2] + tot_hi[2])), ..Default::default() };
    let cb = o.clip.as_ref().unwrap_or(&default_cb);
    let (planes, empty_clip) = active_half_spaces(cb, tot_lo, tot_hi);
    if empty_clip {
        return Err(Error::invalid("the `clip` box excludes the entire 3D mesh"));
    }

    let (proj, aspect) = Proj3d::new(o.camera, tot_lo, tot_hi, o.window, (0.35, 1.4));
    let (pw, ph) = (o.panel_width, o.panel_width * aspect);
    let (iw, ih) = ((pw * 2.0).ceil() as u32, (ph * 2.0).ceil() as u32);
    let (iw_f, ih_f) = (f64::from(iw), f64::from(ih));

    let nc = topo.n_tets();
    let curved = topo.has_curved;
    let span = norm3(sub3(tot_hi, tot_lo)).max(1e-30);
    let cut_eps = 1e-13 * span;
    let inv_q = 1e6 / span;
    let qpt = |p: [f64; 3]| -> [i64; 3] {
        [(p[0] * inv_q).round() as i64, (p[1] * inv_q).round() as i64, (p[2] * inv_q).round() as i64]
    };

    // Precompute 3D feature/region edges (clipped to `planes`) when `show_edges == EdgeMode::Regions`
    let region_edges_3d: Vec<([f64; 3], [f64; 3], Rgba, f64)> = if o.show_edges == EdgeMode::Regions {
        let mut segs: Vec<([f64; 3], [f64; 3], Rgba, f64)> = Vec::new();
        let stroke: Rgba = [203, 213, 225, 215];
        // 1. Clipped exterior sharp/region feature edges
        for fe in &topo.ext_feature_edges {
            let g0 = &topo.geom10[fe.cell as usize];
            let parts: &[(usize, usize)] = if curved {
                &[(fe.la as usize, fe.lm as usize), (fe.lm as usize, fe.lb as usize)]
            } else {
                &[(fe.la as usize, fe.lb as usize)]
            };
            for m in 0..repeat {
                let sh = scale3(shift, m as f64);
                for &(ia, ib) in parts {
                    if let Some((pa, pb)) = clip_seg3d(add3(g0[ia], sh), add3(g0[ib], sh), &planes) {
                        segs.push((proj.map_px(pa, iw_f, ih_f), proj.map_px(pb, iw_f, ih_f), stroke, 1.4));
                    }
                }
            }
        }
        // 2. Cut-plane interface & rim edges (exterior + inter-region faces intersected with each active clip plane)
        if !planes.is_empty() {
            let cell_ids: Vec<usize> = (0..nc).collect();
            let cut_edge_chunks = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
                let mut local = Vec::new();
                for &c in chunk {
                    let dom_c = topo.cell_labels[c];
                    let g0 = &topo.geom10[c];
                    for m in 0..repeat {
                        let sh = scale3(shift, m as f64);
                        for (f, &(fv, _, mids)) in TET_FACES.iter().enumerate() {
                            let nb = topo.face_neighbor[c * 4 + f];
                            let keep_face = if nb == u32::MAX {
                                true
                            } else {
                                let c2 = nb as usize;
                                c < c2 && dom_c != topo.cell_labels[c2]
                            };
                            if !keep_face {
                                continue;
                            }
                            let sub_tris: &[[usize; 3]] = if result.field_sample_order() == 2 || curved {
                                &[
                                    [fv[0], mids[0], mids[1]],
                                    [mids[0], fv[1], mids[2]],
                                    [mids[1], mids[2], fv[2]],
                                    [mids[0], mids[2], mids[1]],
                                ]
                            } else {
                                &[[fv[0], fv[1], fv[2]]]
                            };
                            for (pi, pl) in planes.iter().enumerate() {
                                for st in sub_tris {
                                    let p = [add3(g0[st[0]], sh), add3(g0[st[1]], sh), add3(g0[st[2]], sh)];
                                    let mut d =
                                        [pl.signed_inside(p[0]), pl.signed_inside(p[1]), pl.signed_inside(p[2])];
                                    for di in &mut d {
                                        if di.abs() <= cut_eps {
                                            *di = cut_eps;
                                        }
                                    }
                                    let mut cp = [[0.0; 3]; 3];
                                    let mut np = 0usize;
                                    for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                                        if (d[a] > 0.0) != (d[b] > 0.0) && np < 3 {
                                            let t = (d[a] / (d[a] - d[b])).clamp(0.0, 1.0);
                                            cp[np] = lerp3(p[a], p[b], t);
                                            np += 1;
                                        }
                                    }
                                    if np == 2 {
                                        let other_planes: Vec<HalfSpace> = planes
                                            .iter()
                                            .enumerate()
                                            .filter(|&(j, _)| j != pi)
                                            .map(|(_, &x)| x)
                                            .collect();
                                        if let Some((pa, pb)) = clip_seg3d(cp[0], cp[1], &other_planes) {
                                            local.push((
                                                proj.map_px(pa, iw_f, ih_f),
                                                proj.map_px(pb, iw_f, ih_f),
                                                stroke,
                                                1.5,
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                local
            });
            for ch in cut_edge_chunks {
                segs.extend(ch);
            }
        }
        segs
    } else {
        Vec::new()
    };

    let n_panels = modes.len();
    let ncols = o.columns.clamp(1, 8).min(n_panels);
    let nrows = n_panels.div_ceil(ncols);
    let (left, gap, head_h, top_title, foot) = (18.0, 16.0, 46.0, 54.0, 68.0);
    let stride = pw + gap;
    let key_note = format!(
        "{} (3D cutaway{}{})",
        modes[0].1.expr_label,
        if o.isosurfaces.is_some() { " + isosurfaces" } else { "" },
        if repeat > 1 { format!(", tiled {repeat}x") } else { String::new() }
    );
    let width = (left + ncols as f64 * stride + 6.0).max(left + 180.0 + 12.0 + text_width(&key_note, 11.0) + 16.0);
    let row_h = head_h + ph + 20.0;
    let height = top_title + nrows as f64 * row_h + foot;
    let mut cv = Canvas::new(width, height);
    cv.bold(left, 30.0, &format!("{}: {} (3D cutaway)", result.physics, result.study), 18.0, INK, Anchor::Start);

    let cell_ids: Vec<usize> = (0..nc).collect();
    for (idx, (k, em)) in modes.iter().enumerate() {
        let bloch_rots: Vec<C> = (0..repeat)
            .map(|m| {
                let ph = -(m as f64) * em.periodic_phase;
                C::new(ph.cos(), ph.sin())
            })
            .collect();
        let subtets: &[[usize; 4]] = if em.order == 2 || curved { &P2_SUBTETS } else { &P1_SUBTETS };
        let collect_mesh_edges = o.show_edges == EdgeMode::Mesh;

        let chunks = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
            let mut opaque: Vec<Tri3d> = Vec::new();
            let mut raw_edges: Vec<QuantEdge> = Vec::new();
            let mut vals = [0.0f64; 10];
            let mut p_sh = [[0.0; 3]; 10];
            let mut clip_buf = Vec::with_capacity(8);
            let mut cut_buf = Vec::with_capacity(4);

            for &c in chunk {
                let g0 = &topo.geom10[c];
                let has_ext = (0..4).any(|f| topo.face_neighbor[c * 4 + f] == u32::MAX);

                for (m, &brot) in bloch_rots.iter().enumerate() {
                    let sh = scale3(shift, m as f64);
                    // Classify cell against `planes`
                    let n_chk = if curved { 10 } else { 4 };
                    for a in 0..n_chk {
                        p_sh[a] = add3(g0[a], sh);
                    }
                    let mut outside = false;
                    let mut straddles = false;
                    for pl in &planes {
                        let (mut any_in, mut any_out) = (false, false);
                        for &pt in p_sh.iter().take(n_chk) {
                            if pl.signed_inside(pt) >= 0.0 {
                                any_in = true;
                            } else {
                                any_out = true;
                            }
                        }
                        if !any_in {
                            outside = true;
                            break;
                        }
                        if any_out {
                            straddles = true;
                        }
                    }
                    if outside || (!has_ext && !straddles) {
                        continue;
                    }
                    let n_fill = if em.order == 2 || curved { 10 } else { em.nloc };
                    for a in n_chk..n_fill {
                        p_sh[a] = add3(g0[a], sh);
                    }
                    em.eval_cell_curved(c, g0, sh, brot, curved, &mut vals);

                    let mut emit_tri = |tri: [PV; 3]| {
                        let p2 = [
                            proj.map_px(tri[0].p, iw_f, ih_f),
                            proj.map_px(tri[1].p, iw_f, ih_f),
                            proj.map_px(tri[2].p, iw_f, ih_f),
                        ];
                        let cols =
                            [em.colour(tri[0].v, o.cmap), em.colour(tri[1].v, o.cmap), em.colour(tri[2].v, o.cmap)];
                        opaque.push(Tri3d { p: p2, c: cols, alpha: 1.0 });
                        if collect_mesh_edges {
                            for (ia, ib) in [(0, 1), (1, 2), (2, 0)] {
                                let (qa, qb) = (qpt(tri[ia].p), qpt(tri[ib].p));
                                if qa <= qb {
                                    raw_edges.push((qa, qb, p2[ia], p2[ib]));
                                } else {
                                    raw_edges.push((qb, qa, p2[ib], p2[ia]));
                                }
                            }
                        }
                    };

                    // 1. Exterior mesh faces (unclipped if fully inside, else Sutherland-Hodgman clipped)
                    if has_ext {
                        for (f, &(fv, _, mids)) in TET_FACES.iter().enumerate() {
                            if topo.face_neighbor[c * 4 + f] != u32::MAX {
                                continue;
                            }
                            let sub_tris: &[[usize; 3]] = if em.order == 2 || curved {
                                &[
                                    [fv[0], mids[0], mids[1]],
                                    [mids[0], fv[1], mids[2]],
                                    [mids[1], mids[2], fv[2]],
                                    [mids[0], mids[2], mids[1]],
                                ]
                            } else {
                                &[[fv[0], fv[1], fv[2]]]
                            };
                            for st in sub_tris {
                                let base_tri = [
                                    PV { p: p_sh[st[0]], v: vals[st[0]] },
                                    PV { p: p_sh[st[1]], v: vals[st[1]] },
                                    PV { p: p_sh[st[2]], v: vals[st[2]] },
                                ];
                                if !straddles {
                                    emit_tri(base_tri);
                                } else {
                                    clip_buf.clear();
                                    clip_poly_against_planes(base_tri, &planes, None, &mut clip_buf);
                                    for ct in &clip_buf {
                                        emit_tri(*ct);
                                    }
                                }
                            }
                        }
                    }

                    // 2. Exposed interior cut faces on each straddled ClipBox plane
                    if straddles {
                        for (pi, pl) in planes.iter().enumerate() {
                            for st in subtets {
                                let tet = [
                                    PV { p: p_sh[st[0]], v: vals[st[0]] },
                                    PV { p: p_sh[st[1]], v: vals[st[1]] },
                                    PV { p: p_sh[st[2]], v: vals[st[2]] },
                                    PV { p: p_sh[st[3]], v: vals[st[3]] },
                                ];
                                let dt = [
                                    pl.signed_inside(tet[0].p),
                                    pl.signed_inside(tet[1].p),
                                    pl.signed_inside(tet[2].p),
                                    pl.signed_inside(tet[3].p),
                                ];
                                cut_buf.clear();
                                slice_subtet(tet, dt, cut_eps, pl.out_normal, &mut cut_buf);
                                for ct_tri in &cut_buf {
                                    if planes.len() == 1 {
                                        emit_tri(*ct_tri);
                                    } else {
                                        clip_buf.clear();
                                        clip_poly_against_planes(*ct_tri, &planes, Some(pi), &mut clip_buf);
                                        for clipped in &clip_buf {
                                            emit_tri(*clipped);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            (opaque, raw_edges)
        });

        let mut opaque = Vec::new();
        let mut mesh_edge_raw = Vec::new();
        for (op, ed) in chunks {
            opaque.extend(op);
            mesh_edge_raw.extend(ed);
        }

        let edges_3d: Vec<([f64; 3], [f64; 3], Rgba, f64)> = match o.show_edges {
            EdgeMode::None => Vec::new(),
            EdgeMode::Regions => region_edges_3d.clone(),
            EdgeMode::Mesh => {
                mesh_edge_raw.sort_unstable_by_key(|e| (e.0, e.1));
                mesh_edge_raw.dedup_by_key(|e| (e.0, e.1));
                let stroke: Rgba = [148, 163, 184, 150];
                mesh_edge_raw.into_iter().map(|(_, _, a, b)| (a, b, stroke, 1.0)).collect()
            }
        };

        let translucent = if let Some(levels) = &o.isosurfaces {
            extract_isosurface_tris(topo, em, levels, &planes, shift, repeat, o.cmap, &proj, iw_f, ih_f, 0.52)
        } else {
            Vec::new()
        };

        let rgba = raster_field_3d(iw, ih, &opaque, &translucent, &edges_3d);
        let (r, c0) = (idx / ncols, idx % ncols);
        let x = left + c0 as f64 * stride;
        let y = top_title + r as f64 * row_h + head_h;
        cv.push(Item::Rect { x, y, w: pw, h: ph, fill: Some(PANEL_BG), stroke: None });
        cv.push(Item::Image { x, y, w: pw, h: ph, px: iw, py: ih, rgba });
        draw_triad(&mut cv, o.camera, x + 26.0, y + ph - 24.0, 15.0);
        cv.push(Item::Rect { x, y, w: pw, h: ph, fill: None, stroke: Some(([71, 85, 105, 255], 0.8)) });
        if em.signed {
            cv.text(x + pw - 6.0, y + 14.0, &format!("+-{:.2}", em.abs_max), 10.5, WHITE_INK, Anchor::End);
        }

        let (head, sub) = mode_lines(result, *k);
        let hy = top_title + r as f64 * row_h;
        cv.bold(x, hy + 16.0, &head, 14.0, INK, Anchor::Start);
        if !sub.is_empty() {
            cv.text(x, hy + 31.0, &sub, 11.0, MUTED, Anchor::Start);
        }
    }

    draw_colorbar(
        &mut cv,
        left,
        top_title + nrows as f64 * row_h + 10.0,
        if modes[0].1.signed { Cmap::Coolwarm } else { o.cmap },
        modes[0].1.signed,
        modes[0].1.abs_max,
        modes[0].1.vmax,
        &key_note,
    );

    let notes = modes.iter().map(|(_, m)| m.note.clone()).collect();
    Ok(Figure {
        canvas: cv,
        modes: notes,
        window: proj.win,
        at: None,
        regions_shown: Vec::new(),
        bbox: Some([tot_lo, tot_hi]),
        discrete_palette: false,
        warnings: Vec::new(),
    })
}

// ------------------------------------------------------------------------------- 3. Isosurface3d implementation

#[allow(clippy::too_many_arguments)]
fn render_isosurface_3d(
    topo: &Mesh3dTopo,
    result: &SolveResult,
    o: &FigureOptions,
    modes: &[(usize, EvalMode<'_>)],
    shift: [f64; 3],
    repeat: usize,
    tot_lo: [f64; 3],
    tot_hi: [f64; 3],
) -> Result<Figure, Error> {
    let (planes, empty_clip) = match &o.clip {
        Some(cb) => active_half_spaces(cb, tot_lo, tot_hi),
        None => (Vec::new(), false),
    };
    if empty_clip {
        return Err(Error::invalid("the `clip` box excludes the entire 3D mesh"));
    }

    let (proj, aspect) = Proj3d::new(o.camera, tot_lo, tot_hi, o.window, (0.35, 1.4));
    let (pw, ph) = (o.panel_width, o.panel_width * aspect);
    let (iw, ih) = ((pw * 2.0).ceil() as u32, (ph * 2.0).ceil() as u32);
    let (iw_f, ih_f) = (f64::from(iw), f64::from(ih));

    let wire_edges: Vec<([f64; 3], [f64; 3], Rgba, f64)> = match o.show_edges {
        EdgeMode::None => Vec::new(),
        EdgeMode::Regions | EdgeMode::Mesh => {
            let mut segs = Vec::new();
            let stroke: Rgba = [148, 163, 184, 130];
            for fe in &topo.ext_feature_edges {
                let g0 = &topo.geom10[fe.cell as usize];
                let parts: &[(usize, usize)] = if topo.has_curved {
                    &[(fe.la as usize, fe.lm as usize), (fe.lm as usize, fe.lb as usize)]
                } else {
                    &[(fe.la as usize, fe.lb as usize)]
                };
                for m in 0..repeat {
                    let sh = scale3(shift, m as f64);
                    for &(ia, ib) in parts {
                        if let Some((pa, pb)) = clip_seg3d(add3(g0[ia], sh), add3(g0[ib], sh), &planes) {
                            segs.push((proj.map_px(pa, iw_f, ih_f), proj.map_px(pb, iw_f, ih_f), stroke, 1.1));
                        }
                    }
                }
            }
            segs
        }
    };

    let n_panels = modes.len();
    let ncols = o.columns.clamp(1, 8).min(n_panels);
    let nrows = n_panels.div_ceil(ncols);
    let (left, gap, head_h, top_title, foot) = (18.0, 16.0, 46.0, 54.0, 68.0);
    let stride = pw + gap;

    let first_levels = o.isosurfaces.clone().unwrap_or_else(|| {
        if modes[0].1.signed {
            vec![-0.5 * modes[0].1.abs_max, 0.5 * modes[0].1.abs_max]
        } else {
            let sc = if modes[0].1.vmax > 0.0 { modes[0].1.vmax } else { modes[0].1.abs_max };
            vec![0.35 * sc, 0.65 * sc]
        }
    });
    let lvl_txt: Vec<String> = first_levels.iter().map(|v| format!("{v:.2}")).collect();
    let key_note = format!(
        "{} isosurfaces at [{}]{}",
        modes[0].1.expr_label,
        lvl_txt.join(", "),
        if repeat > 1 { format!(" (tiled {repeat}x)") } else { String::new() }
    );
    let width = (left + ncols as f64 * stride + 6.0).max(left + 180.0 + 12.0 + text_width(&key_note, 11.0) + 16.0);
    let row_h = head_h + ph + 20.0;
    let height = top_title + nrows as f64 * row_h + foot;
    let mut cv = Canvas::new(width, height);
    cv.bold(left, 30.0, &format!("{}: {} (3D P2 isosurfaces)", result.physics, result.study), 18.0, INK, Anchor::Start);

    for (idx, (k, em)) in modes.iter().enumerate() {
        let levels = o.isosurfaces.clone().unwrap_or_else(|| {
            if em.signed {
                vec![-0.5 * em.abs_max, 0.5 * em.abs_max]
            } else {
                let sc = if em.vmax > 0.0 { em.vmax } else { em.abs_max };
                vec![0.35 * sc, 0.65 * sc]
            }
        });
        let translucent =
            extract_isosurface_tris(topo, em, &levels, &planes, shift, repeat, o.cmap, &proj, iw_f, ih_f, 0.58);
        let rgba = raster_field_3d(iw, ih, &[], &translucent, &wire_edges);

        let (r, c0) = (idx / ncols, idx % ncols);
        let x = left + c0 as f64 * stride;
        let y = top_title + r as f64 * row_h + head_h;
        cv.push(Item::Rect { x, y, w: pw, h: ph, fill: Some(PANEL_BG), stroke: None });
        cv.push(Item::Image { x, y, w: pw, h: ph, px: iw, py: ih, rgba });
        draw_triad(&mut cv, o.camera, x + 26.0, y + ph - 24.0, 15.0);
        cv.push(Item::Rect { x, y, w: pw, h: ph, fill: None, stroke: Some(([71, 85, 105, 255], 0.8)) });

        let (head, sub) = mode_lines(result, *k);
        let hy = top_title + r as f64 * row_h;
        cv.bold(x, hy + 16.0, &head, 14.0, INK, Anchor::Start);
        if !sub.is_empty() {
            cv.text(x, hy + 31.0, &sub, 11.0, MUTED, Anchor::Start);
        }
    }

    draw_colorbar(
        &mut cv,
        left,
        top_title + nrows as f64 * row_h + 10.0,
        if modes[0].1.signed { Cmap::Coolwarm } else { o.cmap },
        modes[0].1.signed,
        modes[0].1.abs_max,
        modes[0].1.vmax,
        &key_note,
    );

    let notes = modes.iter().map(|(_, m)| m.note.clone()).collect();
    Ok(Figure {
        canvas: cv,
        modes: notes,
        window: proj.win,
        at: None,
        regions_shown: Vec::new(),
        bbox: Some([tot_lo, tot_hi]),
        discrete_palette: false,
        warnings: Vec::new(),
    })
}

// ------------------------------------------------------------------------------- 4. Mesh3d / Quad / Geometry3d implementation

#[derive(Clone, Copy)]
struct SurfaceTri3d {
    p: [[f64; 3]; 3],
    color: [f32; 3],
    alpha: f32,
}

#[derive(Clone, Copy)]
struct SurfaceEdge3d {
    a: [f64; 3],
    b: [f64; 3],
    color: Rgba,
    width: f64,
}

struct SurfaceScene3d {
    tris: Vec<SurfaceTri3d>,
    edges: Vec<SurfaceEdge3d>,
    phys_lo: [f64; 3],
    phys_hi: [f64; 3],
    focus_box: Option<([f64; 3], [f64; 3])>,
    legend: Vec<LegendSwatch>,
    regions_shown: Vec<String>,
    summary: String,
    window_fallback: [f64; 4],
    heatmap: Option<CellHeatmap>,
}

#[inline]
fn sort3_u32(mut f: [u32; 3]) -> [u32; 3] {
    if f[0] > f[1] {
        f.swap(0, 1);
    }
    if f[1] > f[2] {
        f.swap(1, 2);
    }
    if f[0] > f[1] {
        f.swap(0, 1);
    }
    f
}

fn grow_bbox(lo: &mut [f64; 3], hi: &mut [f64; 3], p: [f64; 3]) {
    for k in 0..3 {
        lo[k] = lo[k].min(p[k]);
        hi[k] = hi[k].max(p[k]);
    }
}

fn pad_bbox3(lo: [f64; 3], hi: [f64; 3], frac: f64) -> Option<([f64; 3], [f64; 3])> {
    if !(lo[0] <= hi[0] && lo[1] <= hi[1] && lo[2] <= hi[2]) {
        return None;
    }
    let span = norm3(sub3(hi, lo)).max(1e-12);
    let pad = frac * span;
    Some(([lo[0] - pad, lo[1] - pad, lo[2] - pad], [hi[0] + pad, hi[1] + pad, hi[2] + pad]))
}

fn focus_bounds_3d(focus: &FigureFocus) -> Option<([f64; 3], [f64; 3])> {
    let b = focus.bounds?;
    let lo = [b[0].min(b[1]), b[2].min(b[3]), b[4].min(b[5])];
    let hi = [b[0].max(b[1]), b[2].max(b[3]), b[4].max(b[5])];
    ((hi[0] > lo[0]) || (hi[1] > lo[1]) || (hi[2] > lo[2])).then_some((lo, hi))
}

#[allow(clippy::too_many_arguments)]
fn draw_3d_panel(
    cv: &mut Canvas,
    tris: &[SurfaceTri3d],
    edges: &[SurfaceEdge3d],
    frame_lo: [f64; 3],
    frame_hi: [f64; 3],
    cam: Camera3d,
    user_win: Option<[f64; 4]>,
    aspect_clamp: (f64, f64),
    panel_x: f64,
    panel_y: f64,
    pw: f64,
    ph: f64,
    ortho_axes: Option<(char, char)>,
    z_mid: f64,
    z_scale: f64,
    markers: &[([f64; 3], &str)],
) -> [f64; 4] {
    let (proj, _) = Proj3d::new(cam, frame_lo, frame_hi, user_win, aspect_clamp);
    let (iw, ih) = ((pw * 2.0).ceil() as u32, (ph * 2.0).ceil() as u32);
    let (iw_f, ih_f) = (f64::from(iw), f64::from(ih));
    let key_light =
        normalize3(add3(add3(scale3(proj.right, -0.35), scale3(proj.up, 0.55)), scale3(proj.view_dir, -0.75)));

    let mut opaque = Vec::with_capacity(tris.len());
    let mut translucent = Vec::new();
    for t in tris {
        let fnrm = normalize3(cross3(sub3(t.p[1], t.p[0]), sub3(t.p[2], t.p[0])));
        let shade = (0.50 + 0.50 * dot3(fnrm, key_light).abs()) as f32;
        let col = [
            (t.color[0] * shade).clamp(0.0, 1.0),
            (t.color[1] * shade).clamp(0.0, 1.0),
            (t.color[2] * shade).clamp(0.0, 1.0),
        ];
        let p2 = [proj.map_px(t.p[0], iw_f, ih_f), proj.map_px(t.p[1], iw_f, ih_f), proj.map_px(t.p[2], iw_f, ih_f)];
        let tri3d = Tri3d { p: p2, c: [col; 3], alpha: t.alpha };
        if t.alpha >= 1.0 - 1e-6 {
            opaque.push(tri3d);
        } else {
            translucent.push(tri3d);
        }
    }

    let proj_edges: Vec<([f64; 3], [f64; 3], Rgba, f64)> =
        edges.iter().map(|e| (proj.map_px(e.a, iw_f, ih_f), proj.map_px(e.b, iw_f, ih_f), e.color, e.width)).collect();

    let rgba = raster_field_3d(iw, ih, &opaque, &translucent, &proj_edges);
    cv.push(Item::Rect { x: panel_x, y: panel_y, w: pw, h: ph, fill: Some(PANEL_BG), stroke: None });
    cv.push(Item::Image { x: panel_x, y: panel_y, w: pw, h: ph, px: iw, py: ih, rgba });
    cv.push(Item::Rect { x: panel_x, y: panel_y, w: pw, h: ph, fill: None, stroke: Some(([71, 85, 105, 255], 0.8)) });

    if let Some((ax_u, ax_v)) = ortho_axes {
        let u0 = dot3(proj.center, proj.right) + proj.win[0];
        let u1 = dot3(proj.center, proj.right) + proj.win[1];
        let v0_s = dot3(proj.center, proj.up) + proj.win[2];
        let v1_s = dot3(proj.center, proj.up) + proj.win[3];
        let (v0, v1) = if ax_v == 'z' {
            (z_mid + (v0_s - z_mid) / z_scale, z_mid + (v1_s - z_mid) / z_scale)
        } else {
            (v0_s, v1_s)
        };
        let (unit, uname) = length_unit((u1 - u0).max(v1 - v0));
        draw_ticks_phys(cv, panel_x, panel_y, pw, ph, [u0, u1, v0, v1], unit);
        cv.text(panel_x + pw, panel_y + ph + 15.0, &format!("{ax_u} ({uname})"), 9.5, MUTED, Anchor::End);
        cv.text(panel_x - 6.0, panel_y - 6.0, ax_v.to_string().as_str(), 9.5, MUTED, Anchor::End);
    } else {
        draw_triad(cv, cam, panel_x + 26.0, panel_y + ph - 24.0, 15.0);
    }

    for &(mp, label) in markers {
        let q = proj.map_px(mp, iw_f, ih_f);
        let cx = panel_x + q[0] * (pw / iw_f);
        let cy = panel_y + q[1] * (ph / ih_f);
        if cx >= panel_x + 3.0 && cx <= panel_x + pw - 3.0 && cy >= panel_y + 3.0 && cy <= panel_y + ph - 3.0 {
            draw_marker_canvas(cv, cx, cy, label);
        }
    }
    proj.win
}

fn render_surface_scene_3d(scene: SurfaceScene3d, o: &FigureOptions, title_prefix: &str) -> Result<Figure, Error> {
    let z_scale = validate_z_scale(o.z_scale)?;
    let z_mid = 0.5 * (scene.phys_lo[2] + scene.phys_hi[2]);
    let scale_p = |p: [f64; 3]| [p[0], p[1], z_mid + (p[2] - z_mid) * z_scale];

    let scaled_tris: Vec<SurfaceTri3d> = if (z_scale - 1.0).abs() > 1e-6 {
        scene
            .tris
            .iter()
            .map(|t| SurfaceTri3d {
                p: [scale_p(t.p[0]), scale_p(t.p[1]), scale_p(t.p[2])],
                color: t.color,
                alpha: t.alpha,
            })
            .collect()
    } else {
        scene.tris
    };
    let scaled_edges: Vec<SurfaceEdge3d> = if (z_scale - 1.0).abs() > 1e-6 {
        scene
            .edges
            .iter()
            .map(|e| SurfaceEdge3d { a: scale_p(e.a), b: scale_p(e.b), color: e.color, width: e.width })
            .collect()
    } else {
        scene.edges
    };

    let (frame_lo, frame_hi) = scene.focus_box.unwrap_or((scene.phys_lo, scene.phys_hi));
    let scaled_lo = scale_p(frame_lo);
    let scaled_hi = scale_p(frame_hi);
    let markers_scaled: Vec<([f64; 3], &str)> = o
        .focus
        .as_ref()
        .map(|f| f.markers.iter().map(|(p, lbl)| (scale_p(*p), lbl.as_str())).collect())
        .unwrap_or_default();

    let z_note = format_z_scale_note(z_scale);
    let head = format!("{title_prefix} ({}{z_note})", scene.summary);

    if o.kind == Kind::Quad {
        let dx = (scaled_hi[0] - scaled_lo[0]).max(1e-30);
        let dy = (scaled_hi[1] - scaled_lo[1]).max(1e-30);
        let dz = (scaled_hi[2] - scaled_lo[2]).max(1e-30);
        let panel_aspect = (dz / dx.max(dy)).max(dy / dx).clamp(0.58, 1.15);
        let pw = o.panel_width.max(120.0);
        let ph = pw * panel_aspect;
        let (left, lab, col_gap, row_gap, head_h, top_title, foot_pad) = (14.0, 44.0, 18.0, 28.0, 22.0, 46.0, 28.0);
        let stride_x = lab + pw + col_gap;
        let stride_y = head_h + ph + row_gap;
        let grid_w = left + 2.0 * stride_x;
        let (hm_req_w, leg_h) = if let Some(hm) = scene.heatmap.as_ref() {
            heatmap_footer_size(hm, (grid_w - left - lab - 18.0).max(320.0))
        } else {
            let (_, lh) = layout_legend(&scene.legend, grid_w - left - lab - 18.0);
            (0.0, lh)
        };
        let width = grid_w.max(left + text_width(&head, 16.0) + 18.0).max(left + lab + hm_req_w + 18.0);
        let height = top_title + 2.0 * stride_y + foot_pad + leg_h + 12.0;

        let mut cv = Canvas::new(width, height);
        cv.bold(left, 28.0, &head, 16.0, INK, Anchor::Start);

        let views = [
            (0usize, 0usize, "Front (XZ)", Camera3d { azimuth_deg: -90.0, elevation_deg: 0.0 }, Some(('x', 'z'))),
            (0usize, 1usize, "Right (YZ)", Camera3d { azimuth_deg: 0.0, elevation_deg: 0.0 }, Some(('y', 'z'))),
            (1usize, 0usize, "Top (XY)", Camera3d { azimuth_deg: -90.0, elevation_deg: 90.0 }, Some(('x', 'y'))),
            (1usize, 1usize, "Iso", o.camera, None),
        ];

        let mut iso_win = scene.window_fallback;
        for (r, c, vtitle, cam, ortho_axes) in views {
            let px = left + lab + c as f64 * stride_x;
            let py = top_title + r as f64 * stride_y + head_h;
            let label_txt = if r == 1 && c == 1 {
                format!("Iso ({:.0}\u{b0}, {:.0}\u{b0})", o.camera.azimuth_deg, o.camera.elevation_deg)
            } else {
                vtitle.to_string()
            };
            cv.bold(px, top_title + r as f64 * stride_y + 13.0, &label_txt, 12.0, INK, Anchor::Start);
            let w = draw_3d_panel(
                &mut cv,
                &scaled_tris,
                &scaled_edges,
                scaled_lo,
                scaled_hi,
                cam,
                None,
                (panel_aspect, panel_aspect),
                px,
                py,
                pw,
                ph,
                ortho_axes,
                z_mid,
                z_scale,
                &markers_scaled,
            );
            if r == 1 && c == 1 {
                iso_win = w;
            }
        }
        let leg_y = top_title + 2.0 * stride_y + 8.0;
        let warnings = if let Some(hm) = scene.heatmap.as_ref() {
            draw_heatmap_footer(&mut cv, hm, left + lab, leg_y, width - left - lab - 18.0);
            hm.warnings.clone()
        } else {
            draw_wrapped_legend(&mut cv, &scene.legend, left + lab, leg_y, width - left - lab - 18.0);
            Vec::new()
        };
        return Ok(Figure {
            canvas: cv,
            modes: Vec::new(),
            window: iso_win,
            at: None,
            regions_shown: scene.regions_shown,
            bbox: Some([scene.phys_lo, scene.phys_hi]),
            discrete_palette: scene.heatmap.is_none(),
            warnings,
        });
    }

    // Single 3D view (`Mesh3d` or `Cutaway3d`)
    let user_win = if scene.focus_box.is_none() { o.window } else { None };
    let (_, aspect) = Proj3d::new(o.camera, scaled_lo, scaled_hi, user_win, (0.35, 1.4));
    let pw = o.panel_width.max(120.0);
    let ph = pw * aspect;
    let (left, head_h, top_title, foot_pad) = (18.0, 24.0, 44.0, 18.0);
    let (hm_req_w, leg_h) = if let Some(hm) = scene.heatmap.as_ref() {
        heatmap_footer_size(hm, pw.max(320.0))
    } else {
        let (_, lh) = layout_legend(&scene.legend, pw);
        (0.0, lh)
    };
    let width = (left + pw + 18.0).max(left + text_width(&head, 16.0) + 18.0).max(left + hm_req_w + 18.0);
    let height = top_title + head_h + ph + foot_pad + leg_h + 12.0;

    let mut cv = Canvas::new(width, height);
    cv.bold(left, 28.0, &head, 16.0, INK, Anchor::Start);
    let py = top_title + head_h;
    let win = draw_3d_panel(
        &mut cv,
        &scaled_tris,
        &scaled_edges,
        scaled_lo,
        scaled_hi,
        o.camera,
        user_win,
        (0.35, 1.4),
        left,
        py,
        pw,
        ph,
        None,
        z_mid,
        z_scale,
        &markers_scaled,
    );
    let warnings = if let Some(hm) = scene.heatmap.as_ref() {
        draw_heatmap_footer(&mut cv, hm, left, py + ph + foot_pad, width - 2.0 * left);
        hm.warnings.clone()
    } else {
        draw_wrapped_legend(&mut cv, &scene.legend, left, py + ph + foot_pad, width - 2.0 * left);
        Vec::new()
    };

    Ok(Figure {
        canvas: cv,
        modes: Vec::new(),
        window: win,
        at: None,
        regions_shown: scene.regions_shown,
        bbox: Some([scene.phys_lo, scene.phys_hi]),
        discrete_palette: scene.heatmap.is_none(),
        warnings,
    })
}

/// Fast boundary/interface-only 3D mesh surface extraction & rendering (`o.clip.is_none()`)
/// or full cutaway mesh extraction (`o.clip.is_some()`).
pub(crate) fn mesh_figure_3d_on(
    mesh: &MixedDiscretisation,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    title: Option<&str>,
    overlay_tags: &[OverlayTag],
) -> Result<Figure, Error> {
    if mesh.dim != 3 {
        return Err(Error::invalid(format!("`{}` requires a 3D mesh (this mesh is {}D)", o.kind.as_str(), mesh.dim)));
    }
    let _ = validate_z_scale(o.z_scale)?;
    let heatmap = compute_cell_heatmap(mesh, o)?;
    let doms = mesh.domain_labels();
    let bnds = mesh.boundary_labels();
    let style = OverlayStyle::build(o.overlay, &doms, labels, &BTreeMap::new(), &bnds, overlay_tags);

    let (base_lo, base_hi) = mesh.bbox();
    let repeat = o.repeat_periodic.max(1);
    let shift = if repeat > 1 { o.periodic_shift.unwrap_or([0.0, base_hi[1] - base_lo[1], 0.0]) } else { [0.0; 3] };
    let mut tot_lo = base_lo;
    let mut tot_hi = base_hi;
    let max_shift = scale3(shift, (repeat - 1) as f64);
    for a in 0..3 {
        tot_lo[a] = tot_lo[a].min(base_lo[a] + max_shift[a]);
        tot_hi[a] = tot_hi[a].max(base_hi[a] + max_shift[a]);
    }

    let focus_box = focus_bounds_3d_for_mesh(mesh, labels, o, &style, overlay_tags, shift, repeat);
    let title_prefix = title.unwrap_or("3D mesh");

    if o.clip.is_none() && matches!(o.kind, Kind::Mesh3d | Kind::Quad) {
        let scene = build_fast_mesh_surface_scene(mesh, &style, heatmap, o, shift, repeat, tot_lo, tot_hi, focus_box);
        return render_surface_scene_3d(scene, o, title_prefix);
    }

    let scene = build_clipped_mesh_surface_scene(mesh, &style, heatmap, o, shift, repeat, tot_lo, tot_hi, focus_box)?;
    render_surface_scene_3d(scene, o, title_prefix)
}

fn focus_bounds_3d_for_mesh(
    mesh: &MixedDiscretisation,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    style: &OverlayStyle,
    overlay_tags: &[OverlayTag],
    shift: [f64; 3],
    repeat: usize,
) -> Option<([f64; 3], [f64; 3])> {
    let foc = o.focus.as_ref()?;
    if let Some(b) = focus_bounds_3d(foc) {
        return Some(b);
    }
    let target = foc.target.as_deref()?;
    let t_low = target.to_ascii_lowercase();
    let dom_matches: BTreeSet<i32> = style
        .domain_names
        .iter()
        .filter(|(_, nm)| nm.eq_ignore_ascii_case(target) || nm.to_ascii_lowercase().contains(&t_low))
        .map(|(&id, _)| id)
        .collect();
    let mut bnd_matches = BTreeSet::new();
    for t in overlay_tags {
        if !t.is_domain && (t.name.eq_ignore_ascii_case(target) || t.name.to_ascii_lowercase().contains(&t_low)) {
            bnd_matches.extend(&t.labels);
        }
    }
    if let Some(lm) = labels {
        bnd_matches.extend(lm.boundary(target));
    }

    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    if !dom_matches.is_empty() {
        for c in 0..mesh.n_cells() {
            if dom_matches.contains(&mesh.cell_labels[c]) {
                for &v in mesh.cell(c) {
                    let p0 = mesh.point3(v as usize);
                    for m in 0..repeat {
                        grow_bbox(&mut lo, &mut hi, add3(p0, scale3(shift, m as f64)));
                    }
                }
            }
        }
    }
    if !bnd_matches.is_empty() {
        for f in 0..mesh.n_facets() {
            if bnd_matches.contains(&mesh.facet_labels[f]) {
                for &v in mesh.facet(f) {
                    let p0 = mesh.point3(v as usize);
                    for m in 0..repeat {
                        grow_bbox(&mut lo, &mut hi, add3(p0, scale3(shift, m as f64)));
                    }
                }
            }
        }
    }
    pad_bbox3(lo, hi, 0.2)
}

#[allow(clippy::too_many_arguments)]
fn build_fast_mesh_surface_scene(
    mesh: &MixedDiscretisation,
    style: &OverlayStyle,
    heatmap: Option<CellHeatmap>,
    o: &FigureOptions,
    shift: [f64; 3],
    repeat: usize,
    tot_lo: [f64; 3],
    tot_hi: [f64; 3],
    focus_box: Option<([f64; 3], [f64; 3])>,
) -> SurfaceScene3d {
    let nc = mesh.n_cells();
    let ntf = mesh.n_tri_faces();
    let nqf = mesh.n_quad_faces();

    let mut tri_count = vec![0u8; ntf];
    let mut tri_c0 = vec![0u32; ntf];
    let mut tri_lf0 = vec![0u8; ntf];
    let mut tri_c1 = vec![u32::MAX; ntf];
    let mut quad_count = vec![0u8; nqf];
    let mut quad_c0 = vec![0u32; nqf];
    let mut quad_lf0 = vec![0u8; nqf];
    let mut quad_c1 = vec![u32::MAX; nqf];

    for c in 0..nc {
        for (lf, &tf_id) in mesh.cell_tri_face_ids(c).iter().enumerate() {
            let id = tf_id as usize;
            if tri_count[id] == 0 {
                tri_c0[id] = c as u32;
                tri_lf0[id] = lf as u8;
            } else if tri_count[id] == 1 {
                tri_c1[id] = c as u32;
            }
            tri_count[id] = tri_count[id].saturating_add(1);
        }
        for (lf, &qf_id) in mesh.cell_quad_face_ids(c).iter().enumerate() {
            let id = qf_id as usize;
            if quad_count[id] == 0 {
                quad_c0[id] = c as u32;
                quad_lf0[id] = lf as u8;
            } else if quad_count[id] == 1 {
                quad_c1[id] = c as u32;
            }
            quad_count[id] = quad_count[id].saturating_add(1);
        }
    }

    let mut tri_flab: Vec<Option<i32>> = vec![None; ntf];
    let mut quad_flab: Vec<Option<i32>> = vec![None; nqf];
    for f in 0..mesh.n_facets() {
        let vs = mesh.facet(f);
        let lbl = mesh.facet_labels[f];
        match mesh.facet_type(f) {
            FacetType::Tri3 => {
                if let Some(tf_id) = mesh.tri_face_index([vs[0], vs[1], vs[2]]) {
                    tri_flab[tf_id] = Some(lbl);
                }
            }
            FacetType::Quad4 => {
                if let Some(qf_id) = mesh.quad_face_index([vs[0], vs[1], vs[2], vs[3]]) {
                    quad_flab[qf_id] = Some(lbl);
                }
            }
            FacetType::Edge2 => {}
        }
    }

    let has_interior_highlighted_facet = (0..ntf)
        .any(|id| tri_count[id] >= 2 && tri_flab[id].is_some_and(|l| style.boundary_colors.contains_key(&l)))
        || (0..nqf)
            .any(|id| quad_count[id] >= 2 && quad_flab[id].is_some_and(|l| style.boundary_colors.contains_key(&l)));
    let has_interior_heatmap_iface = heatmap.as_ref().is_some_and(|hm| {
        hm.has_active_subset
            && ((0..ntf).any(|id| {
                tri_count[id] >= 2 && tri_c1[id] != u32::MAX && {
                    let c0 = tri_c0[id] as usize;
                    let c1 = tri_c1[id] as usize;
                    mesh.cell_labels[c0] != mesh.cell_labels[c1]
                        && (hm.color_for_cell(c0).is_some() || hm.color_for_cell(c1).is_some())
                }
            }) || (0..nqf).any(|id| {
                quad_count[id] >= 2 && quad_c1[id] != u32::MAX && {
                    let c0 = quad_c0[id] as usize;
                    let c1 = quad_c1[id] as usize;
                    mesh.cell_labels[c0] != mesh.cell_labels[c1]
                        && (hm.color_for_cell(c0).is_some() || hm.color_for_cell(c1).is_some())
                }
            }))
    });
    let include_interior_domain_interfaces =
        o.focus.as_ref().and_then(|f| f.target.as_ref()).is_some() || o.overlay == OverlayKind::Pml;

    let face_style_for =
        |c0: usize, c1_opt: Option<usize>, dom0: i32, dom1: Option<i32>, flab: Option<i32>| -> ([f32; 3], f32, i32) {
            if let Some(hm) = heatmap.as_ref() {
                if let Some(col0) = hm.color_for_cell(c0) {
                    return (col0, 1.0, dom0);
                }
                if let Some(col1) = c1_opt.and_then(|c1| hm.color_for_cell(c1)) {
                    return (col1, 1.0, dom1.unwrap_or(dom0));
                }
                let alpha = if has_interior_heatmap_iface { 0.25 } else { 1.0 };
                return (NEUTRAL_CELL_COLOR, alpha, dom0);
            }
            if let Some(col) = flab.and_then(|l| style.boundary_colors.get(&l).copied()) {
                return (col, 1.0, dom0);
            }
            let chosen_dom = if let Some(d1) = dom1 {
                if style.domain_highlighted.contains(&d1) && !style.domain_highlighted.contains(&dom0) {
                    d1
                } else {
                    dom0
                }
            } else {
                dom0
            };
            let col = style.domain_color(chosen_dom);
            let alpha = if has_interior_highlighted_facet { 0.25 } else { 1.0 };
            (col, alpha, chosen_dom)
        };

    let curved = mesh.has_curved();
    let collect_mesh_edges = o.show_edges == EdgeMode::Mesh;
    let collect_region_edges = o.show_edges == EdgeMode::Regions;

    struct RawBoundaryEdge {
        key: (u32, u32),
        pa: [f64; 3],
        pb: [f64; 3],
        pm: Option<[f64; 3]>,
        dom: i32,
        flab: Option<i32>,
        normal: [f64; 3],
    }

    type Edge3dDedup = BTreeMap<(u32, u32), ([f64; 3], [f64; 3], Option<[f64; 3]>)>;

    let mut tris = Vec::new();
    let mut bnd_edges = Vec::new();
    let mut mesh_edges_dedup: Edge3dDedup = BTreeMap::new();

    let cell_centroid = |c: usize| -> [f64; 3] {
        let vs = mesh.cell(c);
        let mut sum = [0.0; 3];
        for &v in vs {
            let p = mesh.point3(v as usize);
            sum[0] += p[0];
            sum[1] += p[1];
            sum[2] += p[2];
        }
        scale3(sum, 1.0 / (vs.len().max(1) as f64))
    };

    let mut push_edge_records = |va: u32,
                                 vb: u32,
                                 pa: [f64; 3],
                                 pb: [f64; 3],
                                 pm: Option<[f64; 3]>,
                                 dom: i32,
                                 flab: Option<i32>,
                                 normal: [f64; 3]| {
        let key = (va.min(vb), va.max(vb));
        if collect_mesh_edges {
            mesh_edges_dedup.entry(key).or_insert((pa, pb, pm));
        }
        if collect_region_edges {
            bnd_edges.push(RawBoundaryEdge { key, pa, pb, pm, dom, flab, normal });
        }
    };

    for tf_id in 0..ntf {
        let cnt = tri_count[tf_id];
        if cnt == 0 {
            continue;
        }
        let flab = tri_flab[tf_id];
        let is_ext = cnt == 1;
        let is_hl_facet = flab.is_some_and(|l| style.boundary_colors.contains_key(&l));
        let c0 = tri_c0[tf_id] as usize;
        let dom0 = mesh.cell_labels[c0];
        let c1_opt = (cnt >= 2 && tri_c1[tf_id] != u32::MAX).then_some(tri_c1[tf_id] as usize);
        let dom1 = c1_opt.map(|c1| mesh.cell_labels[c1]);
        let is_heatmap_iface = heatmap.as_ref().is_some_and(|hm| {
            hm.has_active_subset
                && c1_opt.is_some_and(|c1| {
                    dom1.is_some_and(|d1| d1 != dom0)
                        && (hm.color_for_cell(c0).is_some() || hm.color_for_cell(c1).is_some())
                })
        });
        let is_dom_iface = dom1.is_some_and(|d1| d1 != dom0)
            && (include_interior_domain_interfaces
                || dom1.is_some_and(|d1| style.domain_highlighted.contains(&d1))
                || style.domain_highlighted.contains(&dom0));
        if !(is_ext || is_hl_facet || is_heatmap_iface || (is_dom_iface && !has_interior_highlighted_facet)) {
            continue;
        }

        let ct = mesh.cell_type(c0);
        let cv = mesh.cell(c0);
        let lf = cell_local_tri_faces(ct)[tri_lf0[tf_id] as usize];
        let mut gv = [cv[lf[0]], cv[lf[1]], cv[lf[2]]];
        let mut pts = [mesh.point3(gv[0] as usize), mesh.point3(gv[1] as usize), mesh.point3(gv[2] as usize)];
        let fcen = scale3(add3(add3(pts[0], pts[1]), pts[2]), 1.0 / 3.0);
        let ccen = cell_centroid(c0);
        if dot3(cross3(sub3(pts[1], pts[0]), sub3(pts[2], pts[0])), sub3(fcen, ccen)) < 0.0 {
            gv.swap(1, 2);
            pts.swap(1, 2);
        }
        let fnrm = normalize3(cross3(sub3(pts[1], pts[0]), sub3(pts[2], pts[0])));
        let (col, alpha, used_dom) = face_style_for(c0, c1_opt, dom0, dom1, flab);

        let mid = |a: u32, b: u32| -> Option<[f64; 3]> {
            if !curved {
                return None;
            }
            mesh.edge_index(a, b).and_then(|eid| mesh.edge_node(eid))
        };
        let (m01, m12, m20) = (mid(gv[0], gv[1]), mid(gv[1], gv[2]), mid(gv[2], gv[0]));
        let sub_tris: Vec<[[f64; 3]; 3]> = if m01.is_some() || m12.is_some() || m20.is_some() {
            let p01 = m01.unwrap_or_else(|| lerp3(pts[0], pts[1], 0.5));
            let p12 = m12.unwrap_or_else(|| lerp3(pts[1], pts[2], 0.5));
            let p20 = m20.unwrap_or_else(|| lerp3(pts[2], pts[0], 0.5));
            vec![[pts[0], p01, p20], [p01, pts[1], p12], [p20, p12, pts[2]], [p01, p12, p20]]
        } else {
            vec![pts]
        };

        for m in 0..repeat {
            let sh = scale3(shift, m as f64);
            for st in &sub_tris {
                tris.push(SurfaceTri3d { p: [add3(st[0], sh), add3(st[1], sh), add3(st[2], sh)], color: col, alpha });
            }
        }
        if is_ext || is_hl_facet || is_dom_iface {
            push_edge_records(gv[0], gv[1], pts[0], pts[1], m01, used_dom, flab, fnrm);
            push_edge_records(gv[1], gv[2], pts[1], pts[2], m12, used_dom, flab, fnrm);
            push_edge_records(gv[2], gv[0], pts[2], pts[0], m20, used_dom, flab, fnrm);
        }
    }

    for qf_id in 0..nqf {
        let cnt = quad_count[qf_id];
        if cnt == 0 {
            continue;
        }
        let flab = quad_flab[qf_id];
        let is_ext = cnt == 1;
        let is_hl_facet = flab.is_some_and(|l| style.boundary_colors.contains_key(&l));
        let c0 = quad_c0[qf_id] as usize;
        let dom0 = mesh.cell_labels[c0];
        let c1_opt = (cnt >= 2 && quad_c1[qf_id] != u32::MAX).then_some(quad_c1[qf_id] as usize);
        let dom1 = c1_opt.map(|c1| mesh.cell_labels[c1]);
        let is_heatmap_iface = heatmap.as_ref().is_some_and(|hm| {
            hm.has_active_subset
                && c1_opt.is_some_and(|c1| {
                    dom1.is_some_and(|d1| d1 != dom0)
                        && (hm.color_for_cell(c0).is_some() || hm.color_for_cell(c1).is_some())
                })
        });
        let is_dom_iface = dom1.is_some_and(|d1| d1 != dom0)
            && (include_interior_domain_interfaces
                || dom1.is_some_and(|d1| style.domain_highlighted.contains(&d1))
                || style.domain_highlighted.contains(&dom0));
        if !(is_ext || is_hl_facet || is_heatmap_iface || (is_dom_iface && !has_interior_highlighted_facet)) {
            continue;
        }

        let ct = mesh.cell_type(c0);
        let cv = mesh.cell(c0);
        let lf = cell_local_quad_faces(ct)[quad_lf0[qf_id] as usize];
        let mut gv = [cv[lf[0]], cv[lf[1]], cv[lf[2]], cv[lf[3]]];
        let mut pts = [
            mesh.point3(gv[0] as usize),
            mesh.point3(gv[1] as usize),
            mesh.point3(gv[2] as usize),
            mesh.point3(gv[3] as usize),
        ];
        let fcen = scale3(add3(add3(pts[0], pts[1]), add3(pts[2], pts[3])), 0.25);
        let ccen = cell_centroid(c0);
        if dot3(cross3(sub3(pts[1], pts[0]), sub3(pts[2], pts[0])), sub3(fcen, ccen)) < 0.0 {
            gv = [gv[0], gv[3], gv[2], gv[1]];
            pts = [pts[0], pts[3], pts[2], pts[1]];
        }
        let fnrm = normalize3(cross3(sub3(pts[1], pts[0]), sub3(pts[2], pts[0])));
        let (col, alpha, used_dom) = face_style_for(c0, c1_opt, dom0, dom1, flab);

        let mid = |a: u32, b: u32| -> Option<[f64; 3]> {
            if !curved {
                return None;
            }
            mesh.edge_index(a, b).and_then(|eid| mesh.edge_node(eid))
        };
        let (m01, m12, m23, m30) = (mid(gv[0], gv[1]), mid(gv[1], gv[2]), mid(gv[2], gv[3]), mid(gv[3], gv[0]));
        let qcenter = if curved { mesh.quad_face_node(qf_id) } else { None };
        let sub_tris: Vec<[[f64; 3]; 3]> =
            if qcenter.is_some() || m01.is_some() || m12.is_some() || m23.is_some() || m30.is_some() {
                let p01 = m01.unwrap_or_else(|| lerp3(pts[0], pts[1], 0.5));
                let p12 = m12.unwrap_or_else(|| lerp3(pts[1], pts[2], 0.5));
                let p23 = m23.unwrap_or_else(|| lerp3(pts[2], pts[3], 0.5));
                let p30 = m30.unwrap_or_else(|| lerp3(pts[3], pts[0], 0.5));
                let pc = qcenter.unwrap_or(fcen);
                let ring = [pts[0], p01, pts[1], p12, pts[2], p23, pts[3], p30];
                (0..8).map(|k| [pc, ring[k], ring[(k + 1) % 8]]).collect()
            } else {
                vec![[pts[0], pts[1], pts[2]], [pts[0], pts[2], pts[3]]]
            };

        for m in 0..repeat {
            let sh = scale3(shift, m as f64);
            for st in &sub_tris {
                tris.push(SurfaceTri3d { p: [add3(st[0], sh), add3(st[1], sh), add3(st[2], sh)], color: col, alpha });
            }
        }
        if is_ext || is_hl_facet || is_dom_iface {
            push_edge_records(gv[0], gv[1], pts[0], pts[1], m01, used_dom, flab, fnrm);
            push_edge_records(gv[1], gv[2], pts[1], pts[2], m12, used_dom, flab, fnrm);
            push_edge_records(gv[2], gv[3], pts[2], pts[3], m23, used_dom, flab, fnrm);
            push_edge_records(gv[3], gv[0], pts[3], pts[0], m30, used_dom, flab, fnrm);
        }
    }

    let mut edges = Vec::new();
    if collect_mesh_edges {
        let stroke: Rgba = [15, 23, 42, 200];
        for (pa, pb, pm) in mesh_edges_dedup.into_values() {
            for m in 0..repeat {
                let sh = scale3(shift, m as f64);
                if let Some(mid_p) = pm {
                    edges.push(SurfaceEdge3d { a: add3(pa, sh), b: add3(mid_p, sh), color: stroke, width: 1.1 });
                    edges.push(SurfaceEdge3d { a: add3(mid_p, sh), b: add3(pb, sh), color: stroke, width: 1.1 });
                } else {
                    edges.push(SurfaceEdge3d { a: add3(pa, sh), b: add3(pb, sh), color: stroke, width: 1.1 });
                }
            }
        }
    } else if collect_region_edges {
        bnd_edges.sort_unstable_by_key(|e| e.key);
        let stroke: Rgba = [15, 23, 42, 220];
        let mut j = 0;
        while j < bnd_edges.len() {
            let mut k = j + 1;
            while k < bnd_edges.len() && bnd_edges[k].key == bnd_edges[j].key {
                k += 1;
            }
            let e0 = &bnd_edges[j];
            let sharp = if k - j != 2 {
                true
            } else {
                let e1 = &bnd_edges[j + 1];
                e0.dom != e1.dom || e0.flab != e1.flab || dot3(e0.normal, e1.normal) < 0.906
            };
            if sharp {
                for m in 0..repeat {
                    let sh = scale3(shift, m as f64);
                    if let Some(mid_p) = e0.pm {
                        edges.push(SurfaceEdge3d { a: add3(e0.pa, sh), b: add3(mid_p, sh), color: stroke, width: 1.4 });
                        edges.push(SurfaceEdge3d { a: add3(mid_p, sh), b: add3(e0.pb, sh), color: stroke, width: 1.4 });
                    } else {
                        edges.push(SurfaceEdge3d { a: add3(e0.pa, sh), b: add3(e0.pb, sh), color: stroke, width: 1.4 });
                    }
                }
            }
            j = k;
        }
    }

    let doms_len = mesh.domain_labels().len();
    let rep_note = if repeat > 1 { format!(", {repeat}x periodic") } else { String::new() };
    let unit_word = if mesh.is_pure_simplex() { "tets" } else { "cells" };
    let summary = format!("{} {unit_word}, {doms_len} domains{rep_note}", nc * repeat);

    SurfaceScene3d {
        tris,
        edges,
        phys_lo: tot_lo,
        phys_hi: tot_hi,
        focus_box,
        legend: style.legend.clone(),
        regions_shown: style.regions_shown.clone(),
        summary,
        window_fallback: [-1.0, 1.0, -1.0, 1.0],
        heatmap,
    }
}

#[allow(clippy::too_many_arguments)]
fn build_clipped_mesh_surface_scene(
    mesh: &MixedDiscretisation,
    style: &OverlayStyle,
    heatmap: Option<CellHeatmap>,
    o: &FigureOptions,
    shift: [f64; 3],
    repeat: usize,
    tot_lo: [f64; 3],
    tot_hi: [f64; 3],
    focus_box: Option<([f64; 3], [f64; 3])>,
) -> Result<SurfaceScene3d, Error> {
    let topo = Mesh3dTopo::build(mesh);
    let (planes, empty_clip) = match &o.clip {
        Some(cb) => active_half_spaces(cb, tot_lo, tot_hi),
        None => (Vec::new(), false),
    };
    if empty_clip {
        return Err(Error::invalid("the `clip` box excludes the entire 3D mesh"));
    }

    // Map mesh.facets() onto sorted vertex triples so exterior and interior BC/Port facets match cleanly.
    let mut facet_tri_map: BTreeMap<[u32; 3], i32> = BTreeMap::new();
    let mut interior_hl_facets: Vec<([u32; 3], i32)> = Vec::new();
    if !style.boundary_colors.is_empty() {
        for f in 0..mesh.n_facets() {
            let lbl = mesh.facet_labels[f];
            let fv = mesh.facet(f);
            match mesh.facet_type(f) {
                FacetType::Tri3 => {
                    let key = sort3_u32([fv[0], fv[1], fv[2]]);
                    facet_tri_map.insert(key, lbl);
                    if !mesh.exterior_facets[f] && style.boundary_colors.contains_key(&lbl) {
                        interior_hl_facets.push(([fv[0], fv[1], fv[2]], lbl));
                    }
                }
                FacetType::Quad4 => {
                    let q_min = (0..4).min_by_key(|&i| fv[i]).unwrap();
                    let q = [fv[q_min], fv[(q_min + 1) % 4], fv[(q_min + 2) % 4], fv[(q_min + 3) % 4]];
                    for tri in [[q[0], q[1], q[2]], [q[0], q[2], q[3]]] {
                        facet_tri_map.insert(sort3_u32(tri), lbl);
                        if !mesh.exterior_facets[f] && style.boundary_colors.contains_key(&lbl) {
                            interior_hl_facets.push((tri, lbl));
                        }
                    }
                }
                FacetType::Edge2 => {}
            }
        }
    }
    let has_interior_hl = !interior_hl_facets.is_empty();

    let nc = topo.n_tets();
    let span = norm3(sub3(tot_hi, tot_lo)).max(1e-30);
    let cut_eps = 1e-13 * span;
    let inv_q = 1e6 / span;
    let qpt = |p: [f64; 3]| -> [i64; 3] {
        [(p[0] * inv_q).round() as i64, (p[1] * inv_q).round() as i64, (p[2] * inv_q).round() as i64]
    };

    let cell_ids: Vec<usize> = (0..nc).collect();
    let collect_mesh_edges = o.show_edges == EdgeMode::Mesh;
    let curved = topo.has_curved;

    type RawClipEdge = ([i64; 3], [i64; 3], [f64; 3], [f64; 3]);

    let hm_ref = heatmap.as_ref();
    let chunks = femcore::par::map_chunks(&cell_ids, 256, |chunk| {
        let mut tris: Vec<SurfaceTri3d> = Vec::new();
        let mut raw_edges: Vec<RawClipEdge> = Vec::new();
        let mut p_sh = [[0.0; 3]; 10];
        let mut clip_buf = Vec::with_capacity(8);
        let mut cut_buf = Vec::with_capacity(4);

        for &c in chunk {
            let dom = topo.cell_labels[c];
            let parent_c = if topo.is_pure_tet { c } else { topo.parent_cells[c] };
            let dom_c = hm_ref.map_or_else(
                || style.domain_color(dom),
                |hm| hm.color_for_cell(parent_c).unwrap_or(NEUTRAL_CELL_COLOR),
            );
            let dom_alpha = if has_interior_hl { 0.25 } else { 1.0 };
            let g0 = &topo.geom10[c];
            let has_ext = (0..4).any(|f| topo.face_neighbor[c * 4 + f] == u32::MAX);
            let orig_v = if topo.is_pure_tet { Some(mesh.cell(c)) } else { None };

            for m in 0..repeat {
                let sh = scale3(shift, m as f64);
                let n_chk = if curved { 10 } else { 4 };
                for a in 0..n_chk {
                    p_sh[a] = add3(g0[a], sh);
                }
                let mut outside = false;
                let mut straddles = false;
                for pl in &planes {
                    let (mut any_in, mut any_out) = (false, false);
                    for &pt in p_sh.iter().take(n_chk) {
                        if pl.signed_inside(pt) >= 0.0 {
                            any_in = true;
                        } else {
                            any_out = true;
                        }
                    }
                    if !any_in {
                        outside = true;
                        break;
                    }
                    if any_out {
                        straddles = true;
                    }
                }
                if outside || (!has_ext && !straddles) {
                    continue;
                }
                for a in n_chk..10 {
                    p_sh[a] = add3(g0[a], sh);
                }

                let mut emit_face = |tri: [PV; 3], col: [f32; 3], alpha: f32| {
                    tris.push(SurfaceTri3d { p: [tri[0].p, tri[1].p, tri[2].p], color: col, alpha });
                    if collect_mesh_edges {
                        for (ia, ib) in [(0, 1), (1, 2), (2, 0)] {
                            let (qa, qb) = (qpt(tri[ia].p), qpt(tri[ib].p));
                            if qa <= qb {
                                raw_edges.push((qa, qb, tri[ia].p, tri[ib].p));
                            } else {
                                raw_edges.push((qb, qa, tri[ib].p, tri[ia].p));
                            }
                        }
                    }
                };

                if has_ext {
                    for (f, &(fv, _, mids)) in TET_FACES.iter().enumerate() {
                        if topo.face_neighbor[c * 4 + f] != u32::MAX {
                            continue;
                        }
                        let (f_col, f_alpha) = if let Some(ov) = orig_v {
                            let key = sort3_u32([ov[fv[0]], ov[fv[1]], ov[fv[2]]]);
                            facet_tri_map
                                .get(&key)
                                .and_then(|l| style.boundary_colors.get(l))
                                .map_or((dom_c, dom_alpha), |&bc| (bc, 1.0))
                        } else {
                            (dom_c, dom_alpha)
                        };
                        let sub_tris: &[[usize; 3]] = if curved {
                            &[
                                [fv[0], mids[0], mids[1]],
                                [mids[0], fv[1], mids[2]],
                                [mids[1], mids[2], fv[2]],
                                [mids[0], mids[2], mids[1]],
                            ]
                        } else {
                            &[[fv[0], fv[1], fv[2]]]
                        };
                        for st in sub_tris {
                            let base_tri = [
                                PV { p: p_sh[st[0]], v: 0.0 },
                                PV { p: p_sh[st[1]], v: 0.0 },
                                PV { p: p_sh[st[2]], v: 0.0 },
                            ];
                            if !straddles {
                                emit_face(base_tri, f_col, f_alpha);
                            } else {
                                clip_buf.clear();
                                clip_poly_against_planes(base_tri, &planes, None, &mut clip_buf);
                                for ct in &clip_buf {
                                    emit_face(*ct, f_col, f_alpha);
                                }
                            }
                        }
                    }
                }

                if straddles {
                    let subtets: &[[usize; 4]] = if curved { &P2_SUBTETS } else { &P1_SUBTETS };
                    for (pi, pl) in planes.iter().enumerate() {
                        for st in subtets {
                            let tet = [
                                PV { p: p_sh[st[0]], v: 0.0 },
                                PV { p: p_sh[st[1]], v: 0.0 },
                                PV { p: p_sh[st[2]], v: 0.0 },
                                PV { p: p_sh[st[3]], v: 0.0 },
                            ];
                            let dt = [
                                pl.signed_inside(tet[0].p),
                                pl.signed_inside(tet[1].p),
                                pl.signed_inside(tet[2].p),
                                pl.signed_inside(tet[3].p),
                            ];
                            cut_buf.clear();
                            slice_subtet(tet, dt, cut_eps, pl.out_normal, &mut cut_buf);
                            for ct_tri in &cut_buf {
                                if planes.len() == 1 {
                                    emit_face(*ct_tri, dom_c, dom_alpha);
                                } else {
                                    clip_buf.clear();
                                    clip_poly_against_planes(*ct_tri, &planes, Some(pi), &mut clip_buf);
                                    for clipped in &clip_buf {
                                        emit_face(*clipped, dom_c, dom_alpha);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        (tris, raw_edges)
    });

    let mut tris = Vec::new();
    let mut mesh_edge_raw = Vec::new();
    for (op, ed) in chunks {
        tris.extend(op);
        mesh_edge_raw.extend(ed);
    }

    for (fv, lbl) in interior_hl_facets {
        if let Some(&col) = style.boundary_colors.get(&lbl) {
            let p0 = [mesh.point3(fv[0] as usize), mesh.point3(fv[1] as usize), mesh.point3(fv[2] as usize)];
            let mut clip_buf = Vec::with_capacity(6);
            for m in 0..repeat {
                let sh = scale3(shift, m as f64);
                let base_tri = [
                    PV { p: add3(p0[0], sh), v: 0.0 },
                    PV { p: add3(p0[1], sh), v: 0.0 },
                    PV { p: add3(p0[2], sh), v: 0.0 },
                ];
                clip_buf.clear();
                clip_poly_against_planes(base_tri, &planes, None, &mut clip_buf);
                for ct in &clip_buf {
                    tris.push(SurfaceTri3d { p: [ct[0].p, ct[1].p, ct[2].p], color: col, alpha: 1.0 });
                }
            }
        }
    }

    let edges: Vec<SurfaceEdge3d> = match o.show_edges {
        EdgeMode::None => Vec::new(),
        EdgeMode::Mesh => {
            mesh_edge_raw.sort_unstable_by_key(|e| (e.0, e.1));
            mesh_edge_raw.dedup_by_key(|e| (e.0, e.1));
            let stroke: Rgba = [15, 23, 42, 200];
            mesh_edge_raw.into_iter().map(|(_, _, a, b)| SurfaceEdge3d { a, b, color: stroke, width: 1.1 }).collect()
        }
        EdgeMode::Regions => {
            let mut segs = Vec::new();
            let stroke: Rgba = [15, 23, 42, 220];
            for fe in &topo.ext_feature_edges {
                let g0 = &topo.geom10[fe.cell as usize];
                for m in 0..repeat {
                    let sh = scale3(shift, m as f64);
                    if let Some((pa, pb)) =
                        clip_seg3d(add3(g0[fe.la as usize], sh), add3(g0[fe.lb as usize], sh), &planes)
                    {
                        segs.push(SurfaceEdge3d { a: pa, b: pb, color: stroke, width: 1.4 });
                    }
                }
            }
            segs
        }
    };

    let rep_note = if repeat > 1 { format!(", {repeat}x periodic") } else { String::new() };
    let dom_count = topo.domain_labels.len();
    let summary = if topo.is_pure_tet {
        format!("{} tets, {dom_count} domains{rep_note}", topo.orig_cell_count * repeat)
    } else {
        format!("{} cells ({} render tets), {dom_count} domains{rep_note}", topo.orig_cell_count * repeat, nc * repeat)
    };

    Ok(SurfaceScene3d {
        tris,
        edges,
        phys_lo: tot_lo,
        phys_hi: tot_hi,
        focus_box,
        legend: style.legend.clone(),
        regions_shown: style.regions_shown.clone(),
        summary,
        window_fallback: [-1.0, 1.0, -1.0, 1.0],
        heatmap,
    })
}

// ------------------------------------------------------------------------------- 3D Geometry rendering & clip caps

fn plane_basis(n: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let ax = if n[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = normalize3(cross3(n, ax));
    let v = normalize3(cross3(n, u));
    (u, v)
}

fn poly_area_2d(pts: &[[f64; 2]]) -> f64 {
    let n = pts.len();
    if n < 3 {
        return 0.0;
    }
    let mut a = 0.0;
    for i in 0..n {
        let p = pts[i];
        let q = pts[(i + 1) % n];
        a += p[0] * q[1] - q[0] * p[1];
    }
    0.5 * a
}

fn point_in_poly_2d(q: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < (b[0] - a[0]) * (q[1] - a[1]) / (b[1] - a[1]) + a[0] {
            inside = !inside;
        }
    }
    inside
}

fn ear_clip_simple_2d(pts: &[[f64; 2]]) -> Vec<[[f64; 2]; 3]> {
    let n0 = pts.len();
    if n0 < 3 {
        return Vec::new();
    }
    let mut idx: Vec<usize> = (0..n0).collect();
    let area = poly_area_2d(pts);
    if area < 0.0 {
        idx.reverse();
    }
    let mut out = Vec::with_capacity(n0 - 2);
    let cross2 = |a: [f64; 2], b: [f64; 2], c: [f64; 2]| (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    let in_tri = |a: [f64; 2], b: [f64; 2], c: [f64; 2], q: [f64; 2]| {
        if (q[0] == a[0] && q[1] == a[1]) || (q[0] == b[0] && q[1] == b[1]) || (q[0] == c[0] && q[1] == c[1]) {
            return false;
        }
        cross2(a, b, q) >= -1e-12 && cross2(b, c, q) >= -1e-12 && cross2(c, a, q) >= -1e-12
    };

    let mut guard = 0usize;
    while idx.len() > 3 && guard < n0 * n0 * 2 {
        guard += 1;
        let m = idx.len();
        let mut clipped = false;
        for k in 0..m {
            let (ia, ib, ic) = (idx[(k + m - 1) % m], idx[k], idx[(k + 1) % m]);
            let (pa, pb, pc) = (pts[ia], pts[ib], pts[ic]);
            if cross2(pa, pb, pc) <= 1e-18 {
                continue;
            }
            let blocked = idx
                .iter()
                .enumerate()
                .any(|(j, &iq)| j != (k + m - 1) % m && j != k && j != (k + 1) % m && in_tri(pa, pb, pc, pts[iq]));
            if !blocked {
                out.push([pa, pb, pc]);
                idx.remove(k);
                clipped = true;
                break;
            }
        }
        if !clipped {
            let mut best_k = 0usize;
            let mut best_c = f64::NEG_INFINITY;
            for k in 0..m {
                let (ia, ib, ic) = (idx[(k + m - 1) % m], idx[k], idx[(k + 1) % m]);
                let cr = cross2(pts[ia], pts[ib], pts[ic]);
                if cr > best_c {
                    best_c = cr;
                    best_k = k;
                }
            }
            let (ia, ib, ic) = (idx[(best_k + m - 1) % m], idx[best_k], idx[(best_k + 1) % m]);
            if best_c > 0.0 {
                out.push([pts[ia], pts[ib], pts[ic]]);
            }
            idx.remove(best_k);
        }
    }
    if idx.len() == 3 {
        let (pa, pb, pc) = (pts[idx[0]], pts[idx[1]], pts[idx[2]]);
        if cross2(pa, pb, pc) > 0.0 {
            out.push([pa, pb, pc]);
        }
    }
    out
}

fn triangulate_2d_loops(segs: &[([f64; 2], [f64; 2])], span: f64) -> Vec<[[f64; 2]; 3]> {
    type QuantSeg2d = ([i64; 2], [i64; 2], [f64; 2], [f64; 2]);
    type OuterPoly2d = (f64, Vec<[f64; 2]>, Vec<Vec<[f64; 2]>>);
    let q_scale = 1e6 / span.max(1e-30);
    let qpt = |p: [f64; 2]| -> [i64; 2] { [(p[0] * q_scale).round() as i64, (p[1] * q_scale).round() as i64] };

    let mut clean_segs: Vec<QuantSeg2d> = Vec::with_capacity(segs.len());
    let mut adj: BTreeMap<[i64; 2], Vec<usize>> = BTreeMap::new();
    for &(a, b) in segs {
        let (qa, qb) = (qpt(a), qpt(b));
        if qa == qb {
            continue;
        }
        let idx = clean_segs.len();
        clean_segs.push((qa, qb, a, b));
        adj.entry(qa).or_default().push(idx);
    }

    let mut used = vec![false; clean_segs.len()];
    let mut loops: Vec<Vec<[f64; 2]>> = Vec::new();
    for start in 0..clean_segs.len() {
        if used[start] {
            continue;
        }
        used[start] = true;
        let start_q = clean_segs[start].0;
        let mut cur_q = clean_segs[start].1;
        let mut pts = vec![clean_segs[start].2];
        let mut closed = cur_q == start_q;
        let mut steps = 0usize;
        while !closed && steps <= clean_segs.len() {
            steps += 1;
            let Some(cands) = adj.get(&cur_q) else { break };
            let Some(&next_idx) = cands.iter().find(|&&i| !used[i]) else { break };
            used[next_idx] = true;
            pts.push(clean_segs[next_idx].2);
            cur_q = clean_segs[next_idx].1;
            if cur_q == start_q {
                closed = true;
            }
        }
        if closed && pts.len() >= 3 {
            loops.push(pts);
        }
    }

    let area_eps = 1e-16 * span * span;
    let mut outers: Vec<OuterPoly2d> = Vec::new();
    let mut holes: Vec<Vec<[f64; 2]>> = Vec::new();
    for lp in loops {
        let a = poly_area_2d(&lp);
        if a > area_eps {
            outers.push((a, lp, Vec::new()));
        } else if a < -area_eps {
            holes.push(lp);
        }
    }
    outers.sort_by(|a, b| a.0.total_cmp(&b.0));

    for h in holes {
        if let Some((_, _, hole_list)) = outers.iter_mut().find(|(_, outer, _)| point_in_poly_2d(h[0], outer)) {
            hole_list.push(h);
        }
    }

    let mut result = Vec::new();
    for (_, mut outer, mut hole_list) in outers {
        hole_list.sort_by(|a, b| {
            let max_x = |h: &Vec<[f64; 2]>| h.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
            max_x(b).total_cmp(&max_x(a))
        });
        for h in hole_list {
            let m = (0..h.len()).max_by(|&a, &b| h[a][0].total_cmp(&h[b][0])).unwrap_or(0);
            let mp = h[m];
            let mut best_ip: Option<usize> = None;
            let mut best_x = f64::INFINITY;
            let on = outer.len();
            for s in 0..on {
                let a = outer[s];
                let b = outer[(s + 1) % on];
                if (a[1] <= mp[1]) != (b[1] <= mp[1]) {
                    let x = a[0] + (mp[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0]);
                    if x >= mp[0] && x < best_x {
                        best_x = x;
                        best_ip = Some(if a[0] > b[0] { s } else { (s + 1) % on });
                    }
                }
            }
            if let Some(ip) = best_ip {
                let mut spliced = Vec::with_capacity(on + h.len() + 2);
                spliced.extend_from_slice(&outer[..=ip]);
                for k in 0..=h.len() {
                    spliced.push(h[(m + k) % h.len()]);
                }
                spliced.extend_from_slice(&outer[ip..]);
                outer = spliced;
            }
        }
        result.extend(ear_clip_simple_2d(&outer));
    }
    result
}

pub(crate) fn geometry_figure_3d(
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    title: Option<&str>,
    overlay_tags: &[OverlayTag],
) -> Result<Figure, Error> {
    let _ = validate_z_scale(o.z_scale)?;
    if o.overlay.is_heatmap() {
        return Err(Error::invalid(format!(
            "`overlay = \"{}\"` requires a mesh (`source = \"mesh\"`), not geometry",
            o.overlay.as_str()
        )));
    }
    let cx = ev.complex();
    if cx.dim != 3 {
        return Err(Error::invalid(format!("expected 3D Evaluated model, got {}D", cx.dim)));
    }
    let b = ev.bounds();
    let phys_lo = b.lo;
    let phys_hi = b.hi;
    let diag = b.diagonal().max(1e-12);
    let dm = ev.tessellate(5e-4 * diag);
    if dm.tris.is_empty() {
        return Err(Error::invalid("the 3D geometry produced no surface triangles"));
    }

    let mut region_dom = Vec::with_capacity(cx.regions.len());
    let mut fallback_domains = BTreeMap::new();
    for (ri, r) in cx.regions.iter().enumerate() {
        let did = labels.and_then(|lm| lm.domains.get(ri).map(|d| d.id)).or(r.pinned_id).unwrap_or(ri as i32 + 1);
        region_dom.push(did);
        fallback_domains.insert(did, (r.name.clone(), r.kind == RegionKind::Pml));
    }
    let mut doms: Vec<i32> = region_dom.clone();
    doms.sort_unstable();
    doms.dedup();

    let mut face_blab: Vec<Option<i32>> = vec![None; cx.faces.len()];
    let mut fallback_bnds: Vec<i32> = Vec::new();
    if let Some(lm) = labels {
        for bl in &lm.boundaries {
            fallback_bnds.push(bl.id);
            for &fi in &bl.entities {
                if let Some(slot) = face_blab.get_mut(fi as usize) {
                    *slot = Some(bl.id);
                }
            }
        }
    } else {
        for (fi, slot) in face_blab.iter_mut().enumerate() {
            let id = fi as i32 + 1;
            *slot = Some(id);
            fallback_bnds.push(id);
        }
    }
    fallback_bnds.sort_unstable();
    fallback_bnds.dedup();

    let mut style = OverlayStyle::build(o.overlay, &doms, labels, &fallback_domains, &fallback_bnds, overlay_tags);
    if cx.has_sheets() && o.overlay == OverlayKind::Regions {
        for sname in cx.sheet_names() {
            let disp = format!("{sname} [sheet]");
            style.legend.push(LegendSwatch { label: disp.clone(), color: SHEET_COLOR });
            style.regions_shown.push(disp);
        }
    }

    let focus_box = o.focus.as_ref().and_then(|foc| {
        if let Some(fb) = focus_bounds_3d(foc) {
            return Some(fb);
        }
        let target = foc.target.as_deref()?;
        let t_low = target.to_ascii_lowercase();
        let reg_matches: BTreeSet<u32> = cx
            .regions
            .iter()
            .enumerate()
            .filter(|(_, r)| r.name.eq_ignore_ascii_case(target) || r.name.to_ascii_lowercase().contains(&t_low))
            .map(|(i, _)| i as u32)
            .collect();
        let mut bnd_matches = BTreeSet::new();
        for t in overlay_tags {
            if !t.is_domain && (t.name.eq_ignore_ascii_case(target) || t.name.to_ascii_lowercase().contains(&t_low)) {
                bnd_matches.extend(&t.labels);
            }
        }
        if let Some(lm) = labels {
            bnd_matches.extend(lm.boundary(target));
        }

        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for (ti, t) in dm.tris.iter().enumerate() {
            let fi = dm.tri_face[ti] as usize;
            let f = &cx.faces[fi];
            let reg_hit =
                f.first.is_some_and(|r| reg_matches.contains(&r)) || f.second.is_some_and(|r| reg_matches.contains(&r));
            let bnd_hit = f.name.eq_ignore_ascii_case(target)
                || f.name.to_ascii_lowercase().contains(&t_low)
                || face_blab.get(fi).and_then(|x| *x).is_some_and(|id| bnd_matches.contains(&id));
            if reg_hit || bnd_hit {
                for &v in t {
                    grow_bbox(&mut lo, &mut hi, dm.points[v as usize]);
                }
            }
        }
        pad_bbox3(lo, hi, 0.2)
    });

    let has_interior_highlight = dm.tris.iter().enumerate().any(|(ti, _)| {
        let fi = dm.tri_face[ti] as usize;
        let f = &cx.faces[fi];
        let is_interior = f.first.is_some() && f.second.is_some();
        let hl_bnd = face_blab.get(fi).and_then(|x| *x).is_some_and(|id| style.boundary_colors.contains_key(&id));
        let hl_sheet = f.is_sheet() || (f.is_imprint() && f.first == f.second);
        let hl_dom = f.first.is_some_and(|r| style.domain_highlighted.contains(&region_dom[r as usize]))
            || f.second.is_some_and(|r| style.domain_highlighted.contains(&region_dom[r as usize]));
        is_interior && (hl_bnd || hl_sheet || hl_dom)
    });

    let (planes, empty_clip) = match &o.clip {
        Some(cb) => active_half_spaces(cb, phys_lo, phys_hi),
        None => (Vec::new(), false),
    };
    if empty_clip {
        return Err(Error::invalid("the `clip` box excludes the entire 3D geometry"));
    }

    let face_visual = |fi: usize| -> Option<([f32; 3], f32)> {
        let f = &cx.faces[fi];
        if let Some(&col) = face_blab.get(fi).and_then(|x| *x).and_then(|l| style.boundary_colors.get(&l)) {
            return Some((col, 1.0));
        }
        if f.is_sheet() {
            if matches!(o.overlay, OverlayKind::Bcs | OverlayKind::Ports) && !style.boundary_colors.is_empty() {
                return Some((MUTED_REGION_COLOR, 0.35));
            }
            return Some((SHEET_COLOR, 1.0));
        }
        if f.is_imprint() && f.first == f.second {
            if matches!(o.overlay, OverlayKind::Bcs | OverlayKind::Ports) && !style.boundary_colors.is_empty() {
                return Some((MUTED_REGION_COLOR, 0.35));
            }
            return Some((IMPRINT_COLOR, 1.0));
        }
        let d0 = f.first.map(|r| region_dom[r as usize]);
        let d1 = f.second.map(|r| region_dom[r as usize]);
        if let (Some(a), Some(b_dom)) = (d0, d1) {
            let hl_a = style.domain_highlighted.contains(&a);
            let hl_b = style.domain_highlighted.contains(&b_dom);
            if hl_a || hl_b {
                return Some((style.domain_color(if hl_a { a } else { b_dom }), 1.0));
            }
            if has_interior_highlight && planes.is_empty() {
                return None;
            }
            return Some((style.domain_color(a), 1.0));
        }
        let dom = d0.or(d1).unwrap_or(1);
        let alpha = if has_interior_highlight && planes.is_empty() { 0.25 } else { 1.0 };
        Some((style.domain_color(dom), alpha))
    };

    type CapSegMap = BTreeMap<(usize, u32), Vec<([f64; 2], [f64; 2])>>;
    let mut tris = Vec::with_capacity(dm.tris.len());
    let mut cap_segs: CapSegMap = BTreeMap::new();
    let mut cap_rim_edges: Vec<([f64; 3], [f64; 3])> = Vec::new();
    let plane_bases: Vec<([f64; 3], [f64; 3])> = planes.iter().map(|pl| plane_basis(pl.out_normal)).collect();
    let cut_eps = 1e-12 * diag;
    let mut clip_buf = Vec::with_capacity(8);

    for (ti, t) in dm.tris.iter().enumerate() {
        let fi = dm.tri_face[ti] as usize;
        let Some((col, alpha)) = face_visual(fi) else { continue };
        let pts = [dm.points[t[0] as usize], dm.points[t[1] as usize], dm.points[t[2] as usize]];
        if planes.is_empty() {
            tris.push(SurfaceTri3d { p: pts, color: col, alpha });
            continue;
        }
        let base_tri = [PV { p: pts[0], v: 0.0 }, PV { p: pts[1], v: 0.0 }, PV { p: pts[2], v: 0.0 }];
        clip_buf.clear();
        clip_poly_against_planes(base_tri, &planes, None, &mut clip_buf);
        for ct in &clip_buf {
            tris.push(SurfaceTri3d { p: [ct[0].p, ct[1].p, ct[2].p], color: col, alpha });
        }

        // Collect straddling segments for clip-plane caps on non-sheet volume boundaries
        let f = &cx.faces[fi];
        if f.is_sheet() || (f.is_imprint() && f.first == f.second) {
            continue;
        }
        let e01 = norm3(sub3(pts[1], pts[0]));
        let e12 = norm3(sub3(pts[2], pts[1]));
        let e20 = norm3(sub3(pts[0], pts[2]));
        let min_edge = e01.min(e12).min(e20);
        if min_edge <= 1e-14 * diag {
            continue;
        }
        let n_raw = normalize3(cross3(sub3(pts[1], pts[0]), sub3(pts[2], pts[0])));
        let cen = scale3(add3(add3(pts[0], pts[1]), pts[2]), 1.0 / 3.0);
        let probe_eps = (1e-5 * diag).min(0.05 * min_edge).max(1e-12 * diag);

        for (pi, pl) in planes.iter().enumerate() {
            let mut d = [pl.signed_inside(pts[0]), pl.signed_inside(pts[1]), pl.signed_inside(pts[2])];
            for di in &mut d {
                if di.abs() <= cut_eps {
                    *di = cut_eps;
                }
            }
            let mut cp = [[0.0; 3]; 3];
            let mut np = 0usize;
            for (ia, ib) in [(0, 1), (1, 2), (2, 0)] {
                if (d[ia] > 0.0) != (d[ib] > 0.0) && np < 3 {
                    let s = (d[ia] / (d[ia] - d[ib])).clamp(0.0, 1.0);
                    cp[np] = lerp3(pts[ia], pts[ib], s);
                    np += 1;
                }
            }
            if np != 2 {
                continue;
            }
            let (seg_a, seg_b) = (cp[0], cp[1]);
            if norm3(sub3(seg_b, seg_a)) <= 1e-13 * diag {
                continue;
            }

            let r_plus = ev.classify(add3(cen, scale3(n_raw, probe_eps)));
            let r_minus = ev.classify(sub3(cen, scale3(n_raw, probe_eps)));
            let (u_ax, v_ax) = plane_bases[pi];

            for (side_r, default_sign) in [(f.first, 1.0), (f.second, -1.0)] {
                let Some(rid) = side_r else { continue };
                let out_n = if r_plus == Some(rid) && r_minus != Some(rid) {
                    scale3(n_raw, -1.0)
                } else if r_minus == Some(rid) && r_plus != Some(rid) {
                    n_raw
                } else {
                    scale3(n_raw, default_sign)
                };
                let t_dir = cross3(pl.out_normal, out_n);
                let (pa, pb) = if dot3(sub3(seg_b, seg_a), t_dir) >= 0.0 { (seg_a, seg_b) } else { (seg_b, seg_a) };
                cap_segs
                    .entry((pi, rid))
                    .or_default()
                    .push(([dot3(pa, u_ax), dot3(pa, v_ax)], [dot3(pb, u_ax), dot3(pb, v_ax)]));
            }
            if planes.len() == 1 {
                cap_rim_edges.push((seg_a, seg_b));
            } else {
                let others: Vec<HalfSpace> =
                    planes.iter().enumerate().filter(|&(j, _)| j != pi).map(|(_, &x)| x).collect();
                if let Some(clipped) = clip_seg3d(seg_a, seg_b, &others) {
                    cap_rim_edges.push(clipped);
                }
            }
        }
    }

    // Generate cap triangles per (plane, region)
    for ((pi, rid), segs) in cap_segs {
        let pl = planes[pi];
        let (u_ax, v_ax) = plane_bases[pi];
        let dom = region_dom.get(rid as usize).copied().unwrap_or(rid as i32 + 1);
        let col = style.domain_color(dom);
        let alpha = if has_interior_highlight && !style.domain_highlighted.contains(&dom) { 0.3 } else { 1.0 };
        let tris2 = triangulate_2d_loops(&segs, diag);
        let lift = |q: [f64; 2]| -> [f64; 3] {
            let mut p = add3(scale3(u_ax, q[0]), scale3(v_ax, q[1]));
            p[pl.axis] = pl.bound;
            p
        };
        for tri2 in tris2 {
            let p3 = [lift(tri2[0]), lift(tri2[1]), lift(tri2[2])];
            if planes.len() == 1 {
                tris.push(SurfaceTri3d { p: p3, color: col, alpha });
            } else {
                let base_tri = [PV { p: p3[0], v: 0.0 }, PV { p: p3[1], v: 0.0 }, PV { p: p3[2], v: 0.0 }];
                clip_buf.clear();
                clip_poly_against_planes(base_tri, &planes, Some(pi), &mut clip_buf);
                for ct in &clip_buf {
                    tris.push(SurfaceTri3d { p: [ct[0].p, ct[1].p, ct[2].p], color: col, alpha });
                }
            }
        }
    }

    // Extract edges
    let mut edges: Vec<SurfaceEdge3d> = Vec::new();
    match o.show_edges {
        EdgeMode::None => {}
        EdgeMode::Mesh => {
            let stroke: Rgba = [15, 23, 42, 160];
            let mut seen = BTreeSet::new();
            for t in &dm.tris {
                for (ia, ib) in [(0, 1), (1, 2), (2, 0)] {
                    let (va, vb) = (t[ia], t[ib]);
                    if seen.insert((va.min(vb), va.max(vb))) {
                        let (pa, pb) = (dm.points[va as usize], dm.points[vb as usize]);
                        if let Some((ca, cb)) = clip_seg3d(pa, pb, &planes) {
                            edges.push(SurfaceEdge3d { a: ca, b: cb, color: stroke, width: 0.9 });
                        }
                    }
                }
            }
        }
        EdgeMode::Regions => {
            let stroke: Rgba = [15, 23, 42, 225];
            if ev.tagged_plc().is_some() {
                for s in &dm.segs {
                    let (pa, pb) = (dm.points[s[0] as usize], dm.points[s[1] as usize]);
                    if let Some((ca, cb)) = clip_seg3d(pa, pb, &planes) {
                        edges.push(SurfaceEdge3d { a: ca, b: cb, color: stroke, width: 1.4 });
                    }
                }
            } else {
                for cr in cx.build_creases3() {
                    match cr {
                        CreaseGeom::Analytic { curve, t0, t1 } => {
                            if curve.kind_name() == "line" {
                                if let Some((ca, cb)) = clip_seg3d(curve.eval(t0), curve.eval(t1), &planes) {
                                    edges.push(SurfaceEdge3d { a: ca, b: cb, color: stroke, width: 1.4 });
                                }
                            } else {
                                let nseg = 32usize;
                                let mut prev = curve.eval(t0);
                                for k in 1..=nseg {
                                    let t = t0 + (t1 - t0) * (k as f64) / (nseg as f64);
                                    let next = curve.eval(t);
                                    if let Some((ca, cb)) = clip_seg3d(prev, next, &planes) {
                                        edges.push(SurfaceEdge3d { a: ca, b: cb, color: stroke, width: 1.4 });
                                    }
                                    prev = next;
                                }
                            }
                        }
                        CreaseGeom::TransversePair { polyline, .. } | CreaseGeom::Polyline(polyline) => {
                            for w in polyline.windows(2) {
                                if let Some((ca, cb)) = clip_seg3d(w[0], w[1], &planes) {
                                    edges.push(SurfaceEdge3d { a: ca, b: cb, color: stroke, width: 1.4 });
                                }
                            }
                        }
                    }
                }
            }
            for (ca, cb) in cap_rim_edges {
                edges.push(SurfaceEdge3d { a: ca, b: cb, color: stroke, width: 1.5 });
            }
        }
    }

    let backend_tag = if ev.tagged_plc().is_some() {
        "plc3"
    } else if !cx.planar.is_empty() {
        "planar"
    } else {
        "stack"
    };
    let summary = format!("{} regions, {} faces, {backend_tag}", cx.regions.len(), cx.faces.len());
    let scene = SurfaceScene3d {
        tris,
        edges,
        phys_lo,
        phys_hi,
        focus_box,
        legend: style.legend,
        regions_shown: style.regions_shown,
        summary,
        window_fallback: [-1.0, 1.0, -1.0, 1.0],
        heatmap: None,
    };
    render_surface_scene_3d(scene, o, title.unwrap_or("3D geometry"))
}
