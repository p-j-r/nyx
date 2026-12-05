// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Clean-room pure-Rust surface PLC importers (`F3.2`) producing [`PlcInput3`] for [`crate::meshing::cdt3d`]:
//!
//! * **Gmsh `.msh` v4.1 ASCII** ([`parse_msh_v4_ascii`])
//! * **Wavefront `.obj`** ([`parse_obj`]: `v`, `f`, `g`, `o`, `usemtl`, polygon fan triangulation)
//! * **Multi-solid ASCII `.stl`** ([`parse_stl_ascii`]: cross-facet & cross-solid vertex welding + shared interface merging)
//!
//! All parsers enforce strict malformed-input and OOM guards via [`ImportPlcOptions`] and maintain
//! `0 ULP` deterministic output ordering (never depending on `HashMap` iteration order).

use crate::meshing::cdt3d::{PlcCorner3, PlcCrease3, PlcInput3, PlcTri3};
use std::collections::BTreeMap;

/// Safety limits and geometric tolerances for PLC surface mesh import.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImportPlcOptions {
    /// Maximum allowed input text size in bytes (default 256 MiB).
    pub max_input_bytes: usize,
    /// Maximum allowed vertex count (default 2,000,000).
    pub max_vertices: usize,
    /// Maximum allowed triangle count (default 4,000,000).
    pub max_triangles: usize,
    /// Vertex welding tolerance for ASCII `.stl` import (absolute coordinate tolerance, default `1e-9`).
    pub weld_tol: f64,
    /// Dihedral angle threshold in degrees for automatic crease extraction on `.obj` / `.stl` (default `30.0`).
    pub crease_angle_deg: f64,
}

impl Default for ImportPlcOptions {
    fn default() -> Self {
        Self {
            max_input_bytes: 256 * 1024 * 1024,
            max_vertices: 2_000_000,
            max_triangles: 4_000_000,
            weld_tol: 1e-9,
            crease_angle_deg: 30.0,
        }
    }
}

fn validate_opts(src: &str, opts: &ImportPlcOptions) -> Result<(), String> {
    if src.len() > opts.max_input_bytes {
        return Err(format!(
            "import_plc: input size {} bytes exceeds limit {}",
            src.len(),
            opts.max_input_bytes
        ));
    }
    if !(opts.weld_tol >= 0.0 && opts.weld_tol.is_finite()) {
        return Err("import_plc: weld_tol must be finite and >= 0".into());
    }
    if !(opts.crease_angle_deg > 0.0
        && opts.crease_angle_deg < 180.0
        && opts.crease_angle_deg.is_finite())
    {
        return Err("import_plc: crease_angle_deg must lie in (0, 180)".into());
    }
    Ok(())
}

#[inline]
fn parse_finite_f64(tok: &str, ctx: &str) -> Result<f64, String> {
    let v: f64 = tok
        .parse()
        .map_err(|_| format!("import_plc: invalid float '{tok}' in {ctx}"))?;
    if !v.is_finite() {
        return Err(format!("import_plc: non-finite float '{tok}' in {ctx}"));
    }
    Ok(v)
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn tri_unit_normal(verts: &[[f64; 3]], v: [u32; 3]) -> Option<[f64; 3]> {
    let a = verts[v[0] as usize];
    let b = verts[v[1] as usize];
    let c = verts[v[2] as usize];
    let n = cross3(sub3(b, a), sub3(c, a));
    let l = dot3(n, n).sqrt();
    (l > 1e-30).then_some([n[0] / l, n[1] / l, n[2] / l])
}

/// Populates crease edges (edges separating different `face_id`s or exceeding `crease_angle_deg`)
/// and corner vertices (vertices incident to >= 3 crease edges) deterministically.
fn populate_creases_and_corners(plc: &mut PlcInput3, crease_angle_deg: f64) {
    let cos_thresh = crease_angle_deg.to_radians().cos();
    let mut edge_tris: BTreeMap<[u32; 2], Vec<usize>> = BTreeMap::new();
    for (ti, t) in plc.tris.iter().enumerate() {
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let ek = [t.v[i].min(t.v[j]), t.v[i].max(t.v[j])];
            edge_tris.entry(ek).or_default().push(ti);
        }
    }
    let mut crease_deg: BTreeMap<u32, usize> = BTreeMap::new();
    let mut next_cid = 0u32;
    for (ek, ts) in edge_tris {
        let is_crease = if ts.len() != 2 {
            true
        } else {
            let t0 = plc.tris[ts[0]];
            let t1 = plc.tris[ts[1]];
            if t0.face_id != t1.face_id {
                true
            } else if let (Some(n0), Some(n1)) = (
                tri_unit_normal(&plc.verts, t0.v),
                tri_unit_normal(&plc.verts, t1.v),
            ) {
                dot3(n0, n1).abs() < cos_thresh
            } else {
                false
            }
        };
        if is_crease {
            plc.creases.push(PlcCrease3 {
                v: ek,
                crease_id: next_cid,
                is_periodic_twin: None,
            });
            next_cid += 1;
            *crease_deg.entry(ek[0]).or_insert(0) += 1;
            *crease_deg.entry(ek[1]).or_insert(0) += 1;
        }
    }
    let mut next_corner = 0u32;
    for (v, deg) in crease_deg {
        if deg >= 3 {
            plc.corners.push(PlcCorner3 {
                v,
                corner_id: next_corner,
                p_exact: plc.verts[v as usize],
            });
            next_corner += 1;
        }
    }
}

// ============================================================================
// 1. Gmsh `.msh` v4.1 ASCII Importer
// ============================================================================

fn next_nonempty<'a>(
    it: &mut std::iter::Enumerate<std::str::Lines<'a>>,
) -> Option<(usize, &'a str)> {
    for (ln, raw) in it.by_ref() {
        let s = raw.trim();
        if !s.is_empty() {
            return Some((ln + 1, s));
        }
    }
    None
}

/// Parses a Gmsh `.msh` v4.1 ASCII surface mesh into [`PlcInput3`].
///
/// Supports `$MeshFormat`, `$PhysicalNames`, `$Entities`, `$Nodes`, and `$Elements` (type `15`
/// corners, type `1` crease segments, and type `2` surface triangles). Maps entity/physical tags
/// to `face_id` / `surface_id` / `crease_id` / `corner_id`.
pub fn parse_msh_v4_ascii(src: &str, opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    validate_opts(src, opts)?;
    let mut lines = src.lines().enumerate();

    let mut seen_format = false;
    let mut seen_nodes = false;
    let mut seen_elements = false;

    // Maps `(entity_dim, entity_tag)` -> first physical tag (if declared in `$Entities`).
    let mut entity_phys: BTreeMap<(u32, i64), u32> = BTreeMap::new();
    // Maps Gmsh node tag -> compact 0-based vertex index.
    let mut node_map: BTreeMap<u64, u32> = BTreeMap::new();
    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut tris: Vec<PlcTri3> = Vec::new();
    let mut creases: Vec<PlcCrease3> = Vec::new();
    let mut corners: Vec<PlcCorner3> = Vec::new();

    while let Some((ln, header)) = next_nonempty(&mut lines) {
        match header {
            "$MeshFormat" => {
                let (fln, fmt_line) = next_nonempty(&mut lines)
                    .ok_or("import_plc(.msh): truncated $MeshFormat section")?;
                let parts: Vec<&str> = fmt_line.split_whitespace().collect();
                if parts.len() < 3 {
                    return Err(format!(
                        "import_plc(.msh): malformed $MeshFormat at line {fln}"
                    ));
                }
                let ver: f64 = parse_finite_f64(parts[0], "$MeshFormat version")?;
                let file_type: i32 = parts[1]
                    .parse()
                    .map_err(|_| format!("import_plc(.msh): invalid file_type at line {fln}"))?;
                let data_size: usize = parts[2]
                    .parse()
                    .map_err(|_| format!("import_plc(.msh): invalid data_size at line {fln}"))?;
                if (ver - 4.1).abs() > 1e-3 {
                    return Err(format!(
                        "import_plc(.msh): unsupported MSH version {ver} (expected 4.1)"
                    ));
                }
                if file_type != 0 {
                    return Err(
                        "import_plc(.msh): only ASCII MSH v4.1 (file_type == 0) is supported"
                            .into(),
                    );
                }
                if data_size != 8 && data_size != 4 {
                    return Err(format!(
                        "import_plc(.msh): unsupported data_size {data_size}"
                    ));
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndMeshFormat")?;
                if end != "$EndMeshFormat" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndMeshFormat, got '{end}'"
                    ));
                }
                seen_format = true;
            }
            "$Entities" => {
                let (eln, counts_line) = next_nonempty(&mut lines)
                    .ok_or("import_plc(.msh): truncated $Entities header")?;
                let cparts: Vec<usize> = counts_line
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<usize>().map_err(|_| {
                            format!("import_plc(.msh): bad $Entities count at line {eln}")
                        })
                    })
                    .collect::<Result<_, _>>()?;
                if cparts.len() < 4 {
                    return Err(format!(
                        "import_plc(.msh): expected 4 entity counts at line {eln}"
                    ));
                }
                let total_ent = cparts[0]
                    .saturating_add(cparts[1])
                    .saturating_add(cparts[2])
                    .saturating_add(cparts[3]);
                if total_ent > opts.max_vertices.saturating_add(opts.max_triangles) {
                    return Err(format!(
                        "import_plc(.msh): excessive $Entities count {total_ent}"
                    ));
                }
                // dim 0: tag x y z numPhys [phys...]
                // dim 1..3: tag minX minY minZ maxX maxY maxZ numPhys [phys...] numBound [bound...]
                for (dim, &cnt) in cparts[..4].iter().enumerate() {
                    let phys_col = if dim == 0 { 4 } else { 7 };
                    for _ in 0..cnt {
                        let (lno, line) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated $Entities body")?;
                        let toks: Vec<&str> = line.split_whitespace().collect();
                        if toks.len() <= phys_col {
                            return Err(format!("import_plc(.msh): malformed entity line {lno}"));
                        }
                        let etag: i64 = toks[0].parse().map_err(|_| {
                            format!("import_plc(.msh): bad entity tag at line {lno}")
                        })?;
                        let nphys: usize = toks[phys_col].parse().map_err(|_| {
                            format!("import_plc(.msh): bad physical tag count at line {lno}")
                        })?;
                        if nphys > 0 && toks.len() > phys_col + 1 {
                            let ptag: i64 = toks[phys_col + 1].parse().map_err(|_| {
                                format!("import_plc(.msh): bad physical tag at line {lno}")
                            })?;
                            if ptag >= 0 {
                                entity_phys.insert((dim as u32, etag), ptag as u32);
                            }
                        }
                    }
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndEntities")?;
                if end != "$EndEntities" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndEntities, got '{end}'"
                    ));
                }
            }
            "$Nodes" => {
                let (nln, hdr) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): truncated $Nodes header")?;
                let hparts: Vec<u64> = hdr
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<u64>().map_err(|_| {
                            format!("import_plc(.msh): bad $Nodes header at line {nln}")
                        })
                    })
                    .collect::<Result<_, _>>()?;
                if hparts.len() < 4 {
                    return Err(format!(
                        "import_plc(.msh): expected 4 integers in $Nodes header at line {nln}"
                    ));
                }
                let num_blocks = hparts[0] as usize;
                let num_nodes = hparts[1] as usize;
                if num_nodes > opts.max_vertices {
                    return Err(format!(
                        "import_plc(.msh): node count {num_nodes} exceeds max_vertices {}",
                        opts.max_vertices
                    ));
                }
                if num_blocks > num_nodes.saturating_add(1024) && num_blocks > opts.max_vertices {
                    return Err(format!(
                        "import_plc(.msh): excessive $Nodes block count {num_blocks}"
                    ));
                }
                verts.reserve(num_nodes.min(65_536));
                for _ in 0..num_blocks {
                    let (bln, bhdr) = next_nonempty(&mut lines)
                        .ok_or("import_plc(.msh): truncated $Nodes block header")?;
                    let btoks: Vec<&str> = bhdr.split_whitespace().collect();
                    if btoks.len() < 4 {
                        return Err(format!(
                            "import_plc(.msh): malformed $Nodes block header at line {bln}"
                        ));
                    }
                    let _parametric: i32 = btoks[2].parse().map_err(|_| {
                        format!("import_plc(.msh): bad parametric flag at line {bln}")
                    })?;
                    let count: usize = btoks[3].parse().map_err(|_| {
                        format!("import_plc(.msh): bad node block count at line {bln}")
                    })?;
                    if verts.len().saturating_add(count) > opts.max_vertices {
                        return Err(format!(
                            "import_plc(.msh): cumulative nodes exceed max_vertices {}",
                            opts.max_vertices
                        ));
                    }
                    let mut tags = Vec::with_capacity(count);
                    for _ in 0..count {
                        let (tln, tline) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated node tags")?;
                        let tag: u64 = tline.parse().map_err(|_| {
                            format!("import_plc(.msh): bad node tag '{tline}' at line {tln}")
                        })?;
                        tags.push(tag);
                    }
                    for tag in tags {
                        let (cln, cline) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated node coordinates")?;
                        let ctoks: Vec<&str> = cline.split_whitespace().collect();
                        if ctoks.len() < 3 {
                            return Err(format!("import_plc(.msh): expected x y z at line {cln}"));
                        }
                        let x = parse_finite_f64(ctoks[0], "$Nodes x")?;
                        let y = parse_finite_f64(ctoks[1], "$Nodes y")?;
                        let z = parse_finite_f64(ctoks[2], "$Nodes z")?;
                        let vid = verts.len() as u32;
                        if node_map.insert(tag, vid).is_some() {
                            return Err(format!(
                                "import_plc(.msh): duplicate node tag {tag} at line {cln}"
                            ));
                        }
                        verts.push([x, y, z]);
                    }
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndNodes")?;
                if end != "$EndNodes" {
                    return Err(format!("import_plc(.msh): expected $EndNodes, got '{end}'"));
                }
                seen_nodes = true;
            }
            "$Elements" => {
                let (eln, hdr) = next_nonempty(&mut lines)
                    .ok_or("import_plc(.msh): truncated $Elements header")?;
                let hparts: Vec<u64> = hdr
                    .split_whitespace()
                    .map(|s| {
                        s.parse::<u64>().map_err(|_| {
                            format!("import_plc(.msh): bad $Elements header at line {eln}")
                        })
                    })
                    .collect::<Result<_, _>>()?;
                if hparts.len() < 4 {
                    return Err(format!(
                        "import_plc(.msh): expected 4 integers in $Elements header at line {eln}"
                    ));
                }
                let num_blocks = hparts[0] as usize;
                let num_elems = hparts[1] as usize;
                let elem_cap = opts.max_triangles.saturating_add(opts.max_vertices);
                if num_elems > elem_cap {
                    return Err(format!(
                        "import_plc(.msh): element count {num_elems} exceeds safety cap {elem_cap}"
                    ));
                }
                let mut seen_elem = 0usize;
                for _ in 0..num_blocks {
                    let (bln, bhdr) = next_nonempty(&mut lines)
                        .ok_or("import_plc(.msh): truncated $Elements block header")?;
                    let btoks: Vec<&str> = bhdr.split_whitespace().collect();
                    if btoks.len() < 4 {
                        return Err(format!(
                            "import_plc(.msh): malformed $Elements block header at line {bln}"
                        ));
                    }
                    let edim: u32 = btoks[0]
                        .parse()
                        .map_err(|_| format!("import_plc(.msh): bad entityDim at line {bln}"))?;
                    let etag: i64 = btoks[1]
                        .parse()
                        .map_err(|_| format!("import_plc(.msh): bad entityTag at line {bln}"))?;
                    let etype: u32 = btoks[2]
                        .parse()
                        .map_err(|_| format!("import_plc(.msh): bad elementType at line {bln}"))?;
                    let count: usize = btoks[3].parse().map_err(|_| {
                        format!("import_plc(.msh): bad element count at line {bln}")
                    })?;
                    seen_elem = seen_elem.saturating_add(count);
                    if seen_elem > elem_cap {
                        return Err(format!(
                            "import_plc(.msh): element count exceeds cap {elem_cap}"
                        ));
                    }
                    let tag_id = entity_phys
                        .get(&(edim, etag))
                        .copied()
                        .unwrap_or_else(|| etag.max(0) as u32);
                    for _ in 0..count {
                        let (rln, rline) = next_nonempty(&mut lines)
                            .ok_or("import_plc(.msh): truncated element line")?;
                        let rtoks: Vec<&str> = rline.split_whitespace().collect();
                        match etype {
                            15 => {
                                // 1-node point -> corner
                                if rtoks.len() < 2 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed point element at line {rln}"
                                    ));
                                }
                                let ntag: u64 = rtoks[1].parse().map_err(|_| {
                                    format!("import_plc(.msh): bad node tag at line {rln}")
                                })?;
                                let &v = node_map.get(&ntag).ok_or_else(|| {
                                    format!(
                                        "import_plc(.msh): unknown node tag {ntag} at line {rln}"
                                    )
                                })?;
                                corners.push(PlcCorner3 {
                                    v,
                                    corner_id: tag_id,
                                    p_exact: verts[v as usize],
                                });
                            }
                            1 => {
                                // 2-node line -> crease edge
                                if rtoks.len() < 3 {
                                    return Err(format!(
                                        "import_plc(.msh): malformed line element at line {rln}"
                                    ));
                                }
                                let mut vs = [0u32; 2];
                                for k in 0..2 {
                                    let ntag: u64 = rtoks[1 + k].parse().map_err(|_| {
                                        format!("import_plc(.msh): bad node tag at line {rln}")
                                    })?;
                                    vs[k] = *node_map.get(&ntag).ok_or_else(|| {
                                        format!("import_plc(.msh): unknown node tag {ntag} at line {rln}")
                                    })?;
                                }
                                if vs[0] != vs[1] {
                                    creases.push(PlcCrease3 {
                                        v: vs,
                                        crease_id: tag_id,
                                        is_periodic_twin: None,
                                    });
                                }
                            }
                            2 => {
                                // 3-node triangle -> PLC surface triangle
                                if rtoks.len() < 4 {
                                    return Err(format!("import_plc(.msh): malformed triangle element at line {rln}"));
                                }
                                if tris.len() >= opts.max_triangles {
                                    return Err(format!(
                                        "import_plc(.msh): triangle count exceeds max_triangles {}",
                                        opts.max_triangles
                                    ));
                                }
                                let mut vs = [0u32; 3];
                                for k in 0..3 {
                                    let ntag: u64 = rtoks[1 + k].parse().map_err(|_| {
                                        format!("import_plc(.msh): bad node tag at line {rln}")
                                    })?;
                                    vs[k] = *node_map.get(&ntag).ok_or_else(|| {
                                        format!("import_plc(.msh): unknown node tag {ntag} at line {rln}")
                                    })?;
                                }
                                if vs[0] == vs[1] || vs[1] == vs[2] || vs[2] == vs[0] {
                                    return Err(format!(
                                        "import_plc(.msh): degenerate triangle at line {rln}"
                                    ));
                                }
                                tris.push(PlcTri3 {
                                    v: vs,
                                    face_id: tag_id,
                                    surface_id: tag_id,
                                    region_pos: None,
                                    region_neg: Some(0),
                                    is_sheet: false,
                                });
                            }
                            _ => {
                                // Skip unsupported/higher-dimensional elements safely.
                            }
                        }
                    }
                }
                let (_, end) =
                    next_nonempty(&mut lines).ok_or("import_plc(.msh): missing $EndElements")?;
                if end != "$EndElements" {
                    return Err(format!(
                        "import_plc(.msh): expected $EndElements, got '{end}'"
                    ));
                }
                seen_elements = true;
            }
            s if s.starts_with('$') => {
                // Unknown optional section (e.g. $PhysicalNames, $NodeData): skip until matching $End...
                let end_marker = format!("$End{}", &s[1..]);
                let mut closed = false;
                for (_, line) in &mut lines {
                    if line.trim() == end_marker {
                        closed = true;
                        break;
                    }
                }
                if !closed {
                    return Err(format!(
                        "import_plc(.msh): unclosed section '{s}' started at line {ln}"
                    ));
                }
            }
            other => {
                return Err(format!(
                    "import_plc(.msh): unexpected token '{other}' at line {ln}"
                ));
            }
        }
    }

    if !seen_format || !seen_nodes || !seen_elements {
        return Err(
            "import_plc(.msh): missing required $MeshFormat, $Nodes, or $Elements section".into(),
        );
    }
    if verts.len() < 4 || tris.is_empty() {
        return Err(
            "import_plc(.msh): imported mesh has fewer than 4 vertices or 0 surface triangles"
                .into(),
        );
    }

    let mut plc = PlcInput3 {
        verts,
        tris,
        creases,
        corners,
        ..Default::default()
    };
    if plc.creases.is_empty() {
        populate_creases_and_corners(&mut plc, opts.crease_angle_deg);
    }
    Ok(plc)
}

// ============================================================================
// 2. Wavefront `.obj` Importer
// ============================================================================

/// Parses a Wavefront `.obj` surface mesh (`v`, `f`, `g`, `o`, `usemtl`) with convex polygon fan
/// triangulation into [`PlcInput3`].
pub fn parse_obj(src: &str, opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    validate_opts(src, opts)?;
    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut tris: Vec<PlcTri3> = Vec::new();
    let mut group_ids: BTreeMap<String, u32> = BTreeMap::new();
    let mut cur_face_id: u32 = 0;

    let mut resolve_group = |name: &str| -> u32 {
        let key = name.trim();
        let key = if key.is_empty() { "default" } else { key };
        let next_id = group_ids.len() as u32;
        *group_ids.entry(key.to_string()).or_insert(next_id)
    };
    resolve_group("default");

    for (ln0, raw) in src.lines().enumerate() {
        let ln = ln0 + 1;
        let line = raw.split('#').next().unwrap_or("").trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(cmd) = parts.next() else { continue };
        match cmd {
            "v" => {
                if verts.len() >= opts.max_vertices {
                    return Err(format!(
                        "import_plc(.obj): vertex count exceeds max_vertices {}",
                        opts.max_vertices
                    ));
                }
                let coords: Vec<&str> = parts.collect();
                if coords.len() < 3 {
                    return Err(format!(
                        "import_plc(.obj): vertex at line {ln} needs 3 coordinates"
                    ));
                }
                let x = parse_finite_f64(coords[0], ".obj vertex x")?;
                let y = parse_finite_f64(coords[1], ".obj vertex y")?;
                let z = parse_finite_f64(coords[2], ".obj vertex z")?;
                verts.push([x, y, z]);
            }
            "g" | "o" | "usemtl" => {
                let name = parts.collect::<Vec<_>>().join(" ");
                cur_face_id = resolve_group(&name);
            }
            "f" => {
                let mut poly: Vec<u32> = Vec::new();
                for tok in parts {
                    let vtok = tok.split('/').next().unwrap_or("");
                    if vtok.is_empty() {
                        return Err(format!(
                            "import_plc(.obj): malformed face token '{tok}' at line {ln}"
                        ));
                    }
                    let idx: i64 = vtok.parse().map_err(|_| {
                        format!("import_plc(.obj): invalid vertex index '{vtok}' at line {ln}")
                    })?;
                    let resolved = if idx > 0 {
                        (idx - 1) as usize
                    } else if idx < 0 {
                        let back = (-idx) as usize;
                        if back > verts.len() {
                            return Err(format!(
                                "import_plc(.obj): negative index {idx} out of bounds at line {ln}"
                            ));
                        }
                        verts.len() - back
                    } else {
                        return Err(format!(
                            "import_plc(.obj): zero vertex index is invalid at line {ln}"
                        ));
                    };
                    if resolved >= verts.len() {
                        return Err(format!(
                            "import_plc(.obj): vertex index {idx} out of bounds ({}) at line {ln}",
                            verts.len()
                        ));
                    }
                    poly.push(resolved as u32);
                }
                if poly.len() < 3 {
                    return Err(format!(
                        "import_plc(.obj): face at line {ln} has fewer than 3 vertices"
                    ));
                }
                // Deterministic fan triangulation `(v0, v[k], v[k+1])`.
                for k in 1..(poly.len() - 1) {
                    if tris.len() >= opts.max_triangles {
                        return Err(format!(
                            "import_plc(.obj): triangle count exceeds max_triangles {}",
                            opts.max_triangles
                        ));
                    }
                    let (a, b, c) = (poly[0], poly[k], poly[k + 1]);
                    if a == b || b == c || c == a {
                        continue;
                    }
                    tris.push(PlcTri3 {
                        v: [a, b, c],
                        face_id: cur_face_id,
                        surface_id: cur_face_id,
                        region_pos: None,
                        region_neg: Some(0),
                        is_sheet: false,
                    });
                }
            }
            _ => {
                // Ignore normals (`vn`), texture coordinates (`vt`), smoothing groups (`s`), material libs (`mtllib`).
            }
        }
    }

    if verts.len() < 4 || tris.is_empty() {
        return Err(
            "import_plc(.obj): imported mesh has fewer than 4 vertices or 0 triangles".into(),
        );
    }
    let mut plc = PlcInput3 {
        verts,
        tris,
        ..Default::default()
    };
    populate_creases_and_corners(&mut plc, opts.crease_angle_deg);
    Ok(plc)
}

// ============================================================================
// 3. Multi-Solid ASCII `.stl` Importer (with Vertex Welding & Interface Merging)
// ============================================================================

/// Parses a single- or multi-solid ASCII `.stl` file into [`PlcInput3`], welding coincident
/// vertices across facets and merging shared opposite-winding interface triangles between solids.
pub fn parse_stl_ascii(src: &str, opts: &ImportPlcOptions) -> Result<PlcInput3, String> {
    validate_opts(src, opts)?;
    let mut raw_solids: Vec<Vec<[[f64; 3]; 3]>> = Vec::new();
    let mut total_tris = 0usize;

    let mut in_solid = false;
    let mut in_facet = false;
    let mut in_loop = false;
    let mut cur_tri: Vec<[f64; 3]> = Vec::with_capacity(3);
    let mut cur_solid_tris: Vec<[[f64; 3]; 3]> = Vec::new();

    for (ln0, raw) in src.lines().enumerate() {
        let ln = ln0 + 1;
        let line = raw.trim();
        if line.is_empty() {
            continue;
        }
        let mut parts = line.split_whitespace();
        let Some(first) = parts.next() else { continue };
        let kw = first.to_ascii_lowercase();
        match kw.as_str() {
            "solid" => {
                if in_solid {
                    return Err(format!("import_plc(.stl): nested 'solid' at line {ln}"));
                }
                in_solid = true;
                cur_solid_tris.clear();
            }
            "endsolid" => {
                if !in_solid || in_facet || in_loop {
                    return Err(format!(
                        "import_plc(.stl): unexpected 'endsolid' at line {ln}"
                    ));
                }
                in_solid = false;
                if !cur_solid_tris.is_empty() {
                    raw_solids.push(std::mem::take(&mut cur_solid_tris));
                }
            }
            "facet" => {
                if !in_solid || in_facet {
                    return Err(format!("import_plc(.stl): unexpected 'facet' at line {ln}"));
                }
                in_facet = true;
                cur_tri.clear();
            }
            "endfacet" => {
                if !in_facet || in_loop {
                    return Err(format!(
                        "import_plc(.stl): unexpected 'endfacet' at line {ln}"
                    ));
                }
                if cur_tri.len() != 3 {
                    return Err(format!(
                        "import_plc(.stl): facet ending at line {ln} had {} vertices (expected 3)",
                        cur_tri.len()
                    ));
                }
                total_tris += 1;
                if total_tris > opts.max_triangles {
                    return Err(format!(
                        "import_plc(.stl): triangle count exceeds max_triangles {}",
                        opts.max_triangles
                    ));
                }
                cur_solid_tris.push([cur_tri[0], cur_tri[1], cur_tri[2]]);
                cur_tri.clear();
                in_facet = false;
            }
            "outer" => {
                let second = parts.next().map(|s| s.to_ascii_lowercase());
                if !in_facet || in_loop || second.as_deref() != Some("loop") {
                    return Err(format!(
                        "import_plc(.stl): malformed 'outer loop' at line {ln}"
                    ));
                }
                in_loop = true;
            }
            "endloop" => {
                if !in_loop {
                    return Err(format!(
                        "import_plc(.stl): unexpected 'endloop' at line {ln}"
                    ));
                }
                in_loop = false;
            }
            "vertex" => {
                if !in_loop {
                    return Err(format!(
                        "import_plc(.stl): 'vertex' outside outer loop at line {ln}"
                    ));
                }
                let coords: Vec<&str> = parts.collect();
                if coords.len() < 3 {
                    return Err(format!(
                        "import_plc(.stl): vertex at line {ln} needs 3 coordinates"
                    ));
                }
                let p = [
                    parse_finite_f64(coords[0], ".stl vertex x")?,
                    parse_finite_f64(coords[1], ".stl vertex y")?,
                    parse_finite_f64(coords[2], ".stl vertex z")?,
                ];
                cur_tri.push(p);
            }
            _ => {
                return Err(format!(
                    "import_plc(.stl): unexpected keyword '{first}' at line {ln}"
                ));
            }
        }
    }

    if in_solid || in_facet || in_loop {
        return Err("import_plc(.stl): truncated STL file (unclosed solid/facet/loop)".into());
    }
    if raw_solids.is_empty() || total_tris == 0 {
        return Err("import_plc(.stl): no triangles found in ASCII STL".into());
    }

    // Deterministic quantized spatial grid vertex welding across all facets and solids.
    let tol = opts.weld_tol;
    let tol2 = tol * tol;
    let cell = tol.max(1e-12);
    let grid_key = |p: [f64; 3]| -> [i64; 3] {
        [
            (p[0] / cell).floor() as i64,
            (p[1] / cell).floor() as i64,
            (p[2] / cell).floor() as i64,
        ]
    };

    let mut verts: Vec<[f64; 3]> = Vec::new();
    let mut grid: BTreeMap<[i64; 3], Vec<u32>> = BTreeMap::new();
    let mut weld_point = |p: [f64; 3]| -> Result<u32, String> {
        let gk = grid_key(p);
        let mut best: Option<(f64, u32)> = None;
        for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    if let Some(bucket) = grid.get(&[gk[0] + dx, gk[1] + dy, gk[2] + dz]) {
                        for &vid in bucket {
                            let q = verts[vid as usize];
                            let d2 = (p[0] - q[0]).powi(2)
                                + (p[1] - q[1]).powi(2)
                                + (p[2] - q[2]).powi(2);
                            if d2 <= tol2
                                && best.is_none_or(|(bd2, bvid)| {
                                    d2.total_cmp(&bd2).then_with(|| vid.cmp(&bvid))
                                        == std::cmp::Ordering::Less
                                })
                            {
                                best = Some((d2, vid));
                            }
                        }
                    }
                }
            }
        }
        if let Some((_, vid)) = best {
            return Ok(vid);
        }
        if verts.len() >= opts.max_vertices {
            return Err(format!(
                "import_plc(.stl): welded vertex count exceeds max_vertices {}",
                opts.max_vertices
            ));
        }
        let vid = verts.len() as u32;
        verts.push(p);
        grid.entry(gk).or_default().push(vid);
        Ok(vid)
    };

    // Merge shared interface triangles between distinct solids into a single two-sided PLC triangle.
    let mut tri_map: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
    for (solid_idx, solid_tris) in raw_solids.into_iter().enumerate() {
        let reg = solid_idx as u32;
        for pts in solid_tris {
            let v0 = weld_point(pts[0])?;
            let v1 = weld_point(pts[1])?;
            let v2 = weld_point(pts[2])?;
            if v0 == v1 || v1 == v2 || v2 == v0 {
                continue;
            }
            let mut key = [v0, v1, v2];
            key.sort_unstable();
            if let Some(existing) = tri_map.get_mut(&key) {
                if existing.region_neg != Some(reg) && existing.region_pos.is_none() {
                    existing.region_pos = Some(reg);
                }
            } else {
                tri_map.insert(
                    key,
                    PlcTri3 {
                        v: [v0, v1, v2],
                        face_id: reg,
                        surface_id: reg,
                        region_pos: None,
                        region_neg: Some(reg),
                        is_sheet: false,
                    },
                );
            }
        }
    }

    let tris: Vec<PlcTri3> = tri_map.into_values().collect();
    if verts.len() < 4 || tris.is_empty() {
        return Err(
            "import_plc(.stl): welded STL has fewer than 4 vertices or 0 non-degenerate triangles"
                .into(),
        );
    }
    let mut plc = PlcInput3 {
        verts,
        tris,
        ..Default::default()
    };
    populate_creases_and_corners(&mut plc, opts.crease_angle_deg);
    Ok(plc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::cdt3d::{tetrahedralize_plc, Cdt3dOptions};

    fn total_volume(out: &crate::meshing::cdt3d::Cdt3dOutput) -> f64 {
        out.tets
            .iter()
            .map(|&t| {
                let a = sub3(out.verts[t[1] as usize], out.verts[t[0] as usize]);
                let b = sub3(out.verts[t[2] as usize], out.verts[t[0] as usize]);
                let c = sub3(out.verts[t[3] as usize], out.verts[t[0] as usize]);
                dot3(a, cross3(b, c)) / 6.0
            })
            .sum()
    }

    #[test]
    fn round_trip_msh_v4_ascii_cube_through_cdt3d() {
        let msh = "\
$MeshFormat
4.1 0 8
$EndMeshFormat
$Nodes
1 8 1 8
2 1 0 8
1
2
3
4
5
6
7
8
0 0 0
1 0 0
1 1 0
0 1 0
0 0 1
1 0 1
1 1 1
0 1 1
$EndNodes
$Elements
6 12 1 12
2 1 2 2
1 1 4 3
2 1 3 2
2 2 2 2
3 5 6 7
4 5 7 8
2 3 2 2
5 1 2 6
6 1 6 5
2 4 2 2
7 4 8 7
8 4 7 3
2 5 2 2
9 1 5 8
10 1 8 4
2 6 2 2
11 2 3 7
12 2 7 6
$EndElements
";
        let plc = parse_msh_v4_ascii(msh, &ImportPlcOptions::default()).expect("parse .msh v4.1");
        assert_eq!(plc.verts.len(), 8);
        assert_eq!(plc.tris.len(), 12);
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on .msh cube");
        out.to_simplex_mesh().expect("SimplexMesh check");
        assert!((total_volume(&out) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn round_trip_obj_quad_cube_with_groups_through_cdt3d() {
        let obj = "\
# Synthetic unit cube with quad faces and face groups
v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 1 0 1
v 1 1 1
v 0 1 1
g bottom
f 1 4 3 2
g top
f 5/1/1 6/2/1 7/3/1 8/4/1
g front
f 1//2 2//2 6//2 5//2
g back
f 4 8 7 3
g left
f 1 5 8 4
g right
f -7 -6 -2 -3
";
        let plc = parse_obj(obj, &ImportPlcOptions::default()).expect("parse .obj cube");
        assert_eq!(plc.verts.len(), 8);
        assert_eq!(plc.tris.len(), 12);
        assert_eq!(plc.corners.len(), 8);
        assert_eq!(plc.creases.len(), 12);
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on .obj cube");
        out.to_simplex_mesh().expect("SimplexMesh check");
        assert!((total_volume(&out) - 1.0).abs() < 1e-10);
    }

    fn stl_box_text(name: &str, lo: [f64; 3], hi: [f64; 3]) -> String {
        let pts = [
            [lo[0], lo[1], lo[2]],
            [hi[0], lo[1], lo[2]],
            [hi[0], hi[1], lo[2]],
            [lo[0], hi[1], lo[2]],
            [lo[0], lo[1], hi[2]],
            [hi[0], lo[1], hi[2]],
            [hi[0], hi[1], hi[2]],
            [lo[0], hi[1], hi[2]],
        ];
        let tris = [
            [0, 3, 2],
            [0, 2, 1],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [3, 7, 6],
            [3, 6, 2],
            [0, 4, 7],
            [0, 7, 3],
            [1, 2, 6],
            [1, 6, 5],
        ];
        let mut s = format!("solid {name}\n");
        for [a, b, c] in tris {
            let p0 = pts[a];
            let p1 = pts[b];
            let p2 = pts[c];
            s.push_str("  facet normal 0 0 0\n    outer loop\n");
            s.push_str(&format!("      vertex {} {} {}\n", p0[0], p0[1], p0[2]));
            s.push_str(&format!("      vertex {} {} {}\n", p1[0], p1[1], p1[2]));
            s.push_str(&format!("      vertex {} {} {}\n", p2[0], p2[1], p2[2]));
            s.push_str("    endloop\n  endfacet\n");
        }
        s.push_str(&format!("endsolid {name}\n"));
        s
    }

    #[test]
    fn round_trip_multi_solid_ascii_stl_welds_vertices_and_meshes_two_regions() {
        let mut stl = stl_box_text("left_box", [0.0, 0.0, 0.0], [1.0, 1.0, 1.0]);
        stl.push_str(&stl_box_text("right_box", [1.0, 0.0, 0.0], [2.0, 1.0, 1.0]));

        let plc =
            parse_stl_ascii(&stl, &ImportPlcOptions::default()).expect("parse multi-solid .stl");
        // Two adjacent cubes share 4 vertices on x=1 -> 12 welded vertices total, 22 unique triangles (2 shared on x=1 merged).
        assert_eq!(plc.verts.len(), 12);
        assert_eq!(plc.tris.len(), 22);

        let out =
            tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("CDT on multi-solid .stl");
        out.to_simplex_mesh().expect("SimplexMesh check");
        assert_eq!(
            out.report.regions, 2,
            "two welded solids must yield 2 volumetric regions"
        );
        assert!((total_volume(&out) - 2.0).abs() < 1e-9);
    }

    #[test]
    fn malformed_and_oom_inputs_are_rejected_cleanly() {
        // 1. Wrong MSH version
        let bad_ver = "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n";
        assert!(parse_msh_v4_ascii(bad_ver, &ImportPlcOptions::default()).is_err());

        // 2. OOM node count guard in MSH
        let oom_msh =
            "$MeshFormat\n4.1 0 8\n$EndMeshFormat\n$Nodes\n1 999999999 1 999999999\n$EndNodes\n";
        assert!(parse_msh_v4_ascii(oom_msh, &ImportPlcOptions::default()).is_err());

        // 3. Non-finite coordinate & out-of-bounds index in OBJ
        let nan_obj = "v 0 0 NaN\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\n";
        assert!(parse_obj(nan_obj, &ImportPlcOptions::default()).is_err());
        let oob_obj = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 99\n";
        assert!(parse_obj(oob_obj, &ImportPlcOptions::default()).is_err());

        // 4. Truncated STL
        let trunc_stl = "solid s\nfacet normal 0 0 1\nouter loop\nvertex 0 0 0\n";
        assert!(parse_stl_ascii(trunc_stl, &ImportPlcOptions::default()).is_err());

        // 5. Input byte limit guard
        let tiny_opts = ImportPlcOptions {
            max_input_bytes: 16,
            ..Default::default()
        };
        assert!(parse_obj("v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\n", &tiny_opts).is_err());
    }
}
