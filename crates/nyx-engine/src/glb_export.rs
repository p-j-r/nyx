// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Clean-room binary glTF 2.0 (`.glb`) exporter for evaluated `geom` models and `femcore`
//! mixed discretisations.
//!
//! Coordinates transform deterministically from Nyx world Z-up `[x, y, z]` (with optional
//! vertical `z_scale` around `z_mid`) into glTF Y-up metres `[x, z, -y]` (`det = +1`),
//! preserving outward counter-clockwise triangle winding.

use std::collections::{BTreeMap, BTreeSet};

use femcore::mesh::cells::{canonical_quad_face, CellMesh, CellType};
use femcore::mesh::mixed::MixedDiscretisation;
use geom::complex::Region;
use geom::eval::Evaluated;
use geom::model::RegionKind;
use geom::scene::axis_perm;
use serde_json::{json, Value};

const TET_FACES: &[[usize; 3]] = &[[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];
const PRISM_FACES: &[&[usize]] = &[&[0, 2, 1], &[3, 4, 5], &[0, 1, 4, 3], &[1, 2, 5, 4], &[2, 0, 3, 5]];
const HEX_FACES: &[[usize; 4]] = &[[0, 3, 2, 1], [4, 5, 6, 7], [0, 1, 5, 4], [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]];

const GLB_MAGIC: u32 = 0x4654_6C67; // "glTF"
const GLB_VERSION: u32 = 2;
const CHUNK_JSON: u32 = 0x4E4F_534A; // "JSON"
const CHUNK_BIN: u32 = 0x004E_4942; // "BIN\0"
const COMPONENT_TYPE_UNSIGNED_INT: u32 = 5125;
const COMPONENT_TYPE_FLOAT: u32 = 5126;
const TARGET_ARRAY_BUFFER: u32 = 34962;
const TARGET_ELEMENT_ARRAY_BUFFER: u32 = 34963;

/// Geometry vs mesh surface source for `.glb` export.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GlbSource {
    #[default]
    Geometry,
    Mesh,
}

/// Options controlling `.glb` generation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GlbExportOptions {
    pub source: GlbSource,
    pub z_scale: f64,
    pub include_void: bool,
}

impl Default for GlbExportOptions {
    fn default() -> Self {
        Self { source: GlbSource::Geometry, z_scale: 1.0, include_void: false }
    }
}

/// Summary returned after building a binary `.glb` asset.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct GlbExportReport {
    pub bytes: Vec<u8>,
    pub nodes: usize,
    pub meshes: usize,
    pub triangles: usize,
    pub region_names: Vec<String>,
}

struct RegionSurface {
    name: String,
    rgba_linear: [f64; 4],
    double_sided: bool,
    positions: Vec<[f32; 3]>,
    normals: Vec<[f32; 3]>,
    indices: Vec<u32>,
}

/// Exports evaluated geometry (`Evaluated::tessellate`) into binary glTF 2.0 (`.glb`).
pub fn export_evaluated_to_glb(ev: &Evaluated, opts: GlbExportOptions) -> Result<GlbExportReport, String> {
    validate_z_scale(opts.z_scale)?;
    let cx = ev.complex();
    let b = ev.bounds();
    let diag = b.diagonal().max(1e-12);
    let dm = ev.tessellate(5e-4 * diag);
    if dm.tris.is_empty() {
        return Err("export_glb: evaluated geometry produced no surface triangles".to_string());
    }
    let z_mid = 0.5 * (b.lo[2] + b.hi[2]);

    let mut groups: BTreeMap<GroupKey, Vec<[usize; 3]>> = BTreeMap::new();
    let mut group_meta: BTreeMap<GroupKey, (String, [f64; 4], bool)> = BTreeMap::new();

    if cx.dim == 2 {
        for (ti, &[a, b_idx, c]) in dm.tris.iter().enumerate() {
            let ri = dm.tri_face[ti] as usize;
            let Some(reg) = cx.regions.get(ri) else {
                continue;
            };
            if !opts.include_void && reg.kind == RegionKind::Void {
                continue;
            }
            let key = GroupKey::Region(ri);
            group_meta
                .entry(key.clone())
                .or_insert_with(|| (region_display_name(ri, reg), palette_rgba(ri, reg.kind), true));
            groups.entry(key).or_default().push([a as usize, b_idx as usize, c as usize]);
        }
    } else {
        for (ti, &[a, b_idx, c]) in dm.tris.iter().enumerate() {
            let fi = dm.tri_face[ti] as usize;
            let Some(face) = cx.faces.get(fi) else {
                continue;
            };
            if face.is_sheet() {
                let sname = if face.name.is_empty() { format!("sheet_{fi}") } else { face.name.clone() };
                let key = GroupKey::Sheet(sname.clone(), fi);
                group_meta.entry(key.clone()).or_insert_with(|| (sname, sheet_rgba(), true));
                groups.entry(key).or_default().push([a as usize, b_idx as usize, c as usize]);
                continue;
            }
            if let Some(ra) = face.first {
                let ria = ra as usize;
                if let Some(reg) = cx.regions.get(ria) {
                    if opts.include_void || reg.kind != RegionKind::Void {
                        let key = GroupKey::Region(ria);
                        group_meta
                            .entry(key.clone())
                            .or_insert_with(|| (region_display_name(ria, reg), palette_rgba(ria, reg.kind), false));
                        groups.entry(key).or_default().push([a as usize, b_idx as usize, c as usize]);
                    }
                }
            }
            if let Some(rb) = face.second {
                let rib = rb as usize;
                if face.first != Some(rb) {
                    if let Some(reg) = cx.regions.get(rib) {
                        if opts.include_void || reg.kind != RegionKind::Void {
                            let key = GroupKey::Region(rib);
                            group_meta
                                .entry(key.clone())
                                .or_insert_with(|| (region_display_name(rib, reg), palette_rgba(rib, reg.kind), false));
                            groups.entry(key).or_default().push([a as usize, c as usize, b_idx as usize]);
                        }
                    }
                }
            }
        }
    }

    if groups.is_empty() {
        return Err("export_glb: no non-void geometry regions to export".to_string());
    }

    let mut surfaces = Vec::with_capacity(groups.len());
    for (key, tris) in groups {
        let (name, rgba_linear, double_sided) =
            group_meta.remove(&key).ok_or_else(|| "internal glb group metadata mismatch".to_string())?;
        surfaces.push(build_surface_from_points(
            name,
            rgba_linear,
            double_sided,
            &dm.points,
            &tris,
            z_mid,
            opts.z_scale,
        )?);
    }
    build_glb_bytes(&surfaces)
}

/// Exports boundary surfaces of a [`MixedDiscretisation`] mesh into binary glTF 2.0 (`.glb`).
pub fn export_mesh_to_glb(
    mesh: &MixedDiscretisation,
    regions: Option<&[Region]>,
    frame_axis_2d: Option<usize>,
    opts: GlbExportOptions,
) -> Result<GlbExportReport, String> {
    validate_z_scale(opts.z_scale)?;
    if mesh.dim != 2 && mesh.dim != 3 {
        return Err(format!("export_glb: unsupported mesh dimension {}", mesh.dim));
    }

    // Resolve world Z bounds across mesh vertices.
    let mut world_points: Vec<[f64; 3]> = Vec::with_capacity(mesh.n_points());
    let mut z_lo = f64::INFINITY;
    let mut z_hi = f64::NEG_INFINITY;
    for v in 0..mesh.n_points() {
        let p = mesh.point3(v);
        let wp = if mesh.dim == 2 {
            if let Some(axis) = frame_axis_2d {
                apply_axis_perm(axis, p)
            } else {
                p
            }
        } else {
            p
        };
        z_lo = z_lo.min(wp[2]);
        z_hi = z_hi.max(wp[2]);
        world_points.push(wp);
    }
    let z_mid = if z_lo.is_finite() && z_hi.is_finite() { 0.5 * (z_lo + z_hi) } else { 0.0 };

    let region_for_label = |label: i32| -> (String, RegionKind, bool) {
        if let Some(regs) = regions {
            if let Some(idx) = usize::try_from(label).ok().and_then(|l| l.checked_sub(1)) {
                if let Some(r) = regs.get(idx) {
                    let keep = opts.include_void || r.kind != RegionKind::Void;
                    return (region_display_name(idx, r), r.kind, keep);
                }
            }
        }
        (format!("domain_{label}"), RegionKind::Material, true)
    };

    let mut label_tris: BTreeMap<i32, Vec<[usize; 3]>> = BTreeMap::new();
    let double_sided = mesh.dim == 2;

    if mesh.dim == 2 {
        for c in 0..mesh.n_cells() {
            let label = mesh.cell_labels[c];
            let (_, _, keep) = region_for_label(label);
            if !keep {
                continue;
            }
            let conn = mesh.cell(c);
            match mesh.cell_types[c] {
                CellType::Tri => {
                    label_tris.entry(label).or_default().push([conn[0] as usize, conn[1] as usize, conn[2] as usize]);
                }
                CellType::Quad => {
                    let list = label_tris.entry(label).or_default();
                    list.push([conn[0] as usize, conn[1] as usize, conn[2] as usize]);
                    list.push([conn[0] as usize, conn[2] as usize, conn[3] as usize]);
                }
                other => {
                    return Err(format!("export_glb: unsupported 2D cell type {other:?}"));
                }
            }
        }
    } else {
        let cm: CellMesh<3> = mesh.to_cell_mesh::<3>()?;
        let mut tri_faces: BTreeMap<[u32; 3], Vec<(i32, [u32; 3])>> = BTreeMap::new();
        let mut quad_faces: BTreeMap<[u32; 4], Vec<(i32, [u32; 4])>> = BTreeMap::new();

        for c in 0..cm.n_cells() {
            let label = cm.label[c];
            let conn = cm.cell(c);
            let centroid = cell_centroid(&world_points, conn);
            match cm.types[c] {
                CellType::Tet => {
                    for f in TET_FACES {
                        let raw = [conn[f[0]], conn[f[1]], conn[f[2]]];
                        let out = orient_tri_outward(&world_points, raw, centroid);
                        let key = sort3(out);
                        tri_faces.entry(key).or_default().push((label, out));
                    }
                }
                CellType::Prism => {
                    for (fi, f) in PRISM_FACES.iter().enumerate() {
                        if fi < 2 {
                            let raw = [conn[f[0]], conn[f[1]], conn[f[2]]];
                            let out = orient_tri_outward(&world_points, raw, centroid);
                            let key = sort3(out);
                            tri_faces.entry(key).or_default().push((label, out));
                        } else {
                            let raw = [conn[f[0]], conn[f[1]], conn[f[2]], conn[f[3]]];
                            let out = orient_quad_outward(&world_points, raw, centroid);
                            let key = canonical_quad_face(out);
                            quad_faces.entry(key).or_default().push((label, out));
                        }
                    }
                }
                CellType::Hex => {
                    for f in HEX_FACES {
                        let raw = [conn[f[0]], conn[f[1]], conn[f[2]], conn[f[3]]];
                        let out = orient_quad_outward(&world_points, raw, centroid);
                        let key = canonical_quad_face(out);
                        quad_faces.entry(key).or_default().push((label, out));
                    }
                }
                other => {
                    return Err(format!("export_glb: unsupported 3D cell type {other:?}"));
                }
            }
        }

        for (_, entries) in tri_faces {
            if entries.len() == 1 {
                let (lbl, t) = entries[0];
                if region_for_label(lbl).2 {
                    label_tris.entry(lbl).or_default().push([t[0] as usize, t[1] as usize, t[2] as usize]);
                }
            } else if entries.len() == 2 && entries[0].0 != entries[1].0 {
                for (lbl, t) in entries {
                    if region_for_label(lbl).2 {
                        label_tris.entry(lbl).or_default().push([t[0] as usize, t[1] as usize, t[2] as usize]);
                    }
                }
            }
        }
        for (_, entries) in quad_faces {
            let emit_quad = |lbl: i32, q: [u32; 4], map: &mut BTreeMap<i32, Vec<[usize; 3]>>| {
                if region_for_label(lbl).2 {
                    let list = map.entry(lbl).or_default();
                    list.push([q[0] as usize, q[1] as usize, q[2] as usize]);
                    list.push([q[0] as usize, q[2] as usize, q[3] as usize]);
                }
            };
            if entries.len() == 1 {
                emit_quad(entries[0].0, entries[0].1, &mut label_tris);
            } else if entries.len() == 2 && entries[0].0 != entries[1].0 {
                for (lbl, q) in entries {
                    emit_quad(lbl, q, &mut label_tris);
                }
            }
        }
    }

    if label_tris.is_empty() {
        return Err("export_glb: mesh produced no exportable boundary surfaces".to_string());
    }

    let mut surfaces = Vec::with_capacity(label_tris.len());
    for (label, tris) in label_tris {
        let (name, kind, _) = region_for_label(label);
        let idx = usize::try_from(label).unwrap_or(1).saturating_sub(1);
        surfaces.push(build_surface_from_points(
            name,
            palette_rgba(idx, kind),
            double_sided,
            &world_points,
            &tris,
            z_mid,
            opts.z_scale,
        )?);
    }
    build_glb_bytes(&surfaces)
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum GroupKey {
    Region(usize),
    Sheet(String, usize),
}

fn validate_z_scale(z_scale: f64) -> Result<(), String> {
    if !z_scale.is_finite() || z_scale <= 0.0 {
        return Err(format!("export_glb: z_scale must be finite and > 0 (got {z_scale})"));
    }
    Ok(())
}

#[inline]
fn world_to_gltf_yup(p: [f64; 3], z_mid: f64, z_scale: f64) -> [f32; 3] {
    let zs = z_mid + (p[2] - z_mid) * z_scale;
    [p[0] as f32, zs as f32, (-p[1]) as f32]
}

fn apply_axis_perm(axis: usize, v: [f64; 3]) -> [f64; 3] {
    let perm = axis_perm(axis);
    let mut o = [0.0; 3];
    for i in 0..3 {
        o[perm[i]] = v[i];
    }
    o
}

fn build_surface_from_points(
    name: String,
    rgba_linear: [f64; 4],
    double_sided: bool,
    world_points: &[[f64; 3]],
    tris: &[[usize; 3]],
    z_mid: f64,
    z_scale: f64,
) -> Result<RegionSurface, String> {
    let mut remap: BTreeMap<usize, u32> = BTreeMap::new();
    let mut positions: Vec<[f32; 3]> = Vec::new();
    let mut normals_accum: Vec<[f64; 3]> = Vec::new();
    let mut indices: Vec<u32> = Vec::with_capacity(tris.len() * 3);

    for &[i0, i1, i2] in tris {
        let mut local = [0u32; 3];
        for (slot, &orig) in local.iter_mut().zip(&[i0, i1, i2]) {
            if let Some(&id) = remap.get(&orig) {
                *slot = id;
            } else {
                let id =
                    u32::try_from(positions.len()).map_err(|_| "export_glb: vertex index exceeds u32".to_string())?;
                positions.push(world_to_gltf_yup(world_points[orig], z_mid, z_scale));
                normals_accum.push([0.0; 3]);
                remap.insert(orig, id);
                *slot = id;
            }
        }
        let a = positions[local[0] as usize];
        let b = positions[local[1] as usize];
        let c = positions[local[2] as usize];
        let ab = [(b[0] - a[0]) as f64, (b[1] - a[1]) as f64, (b[2] - a[2]) as f64];
        let ac = [(c[0] - a[0]) as f64, (c[1] - a[1]) as f64, (c[2] - a[2]) as f64];
        let cross = [ab[1] * ac[2] - ab[2] * ac[1], ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
        for &vid in &local {
            let n = &mut normals_accum[vid as usize];
            n[0] += cross[0];
            n[1] += cross[1];
            n[2] += cross[2];
        }
        indices.extend_from_slice(&local);
    }

    let normals: Vec<[f32; 3]> = normals_accum
        .into_iter()
        .map(|n| {
            let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            if len > 1e-30 {
                [(n[0] / len) as f32, (n[1] / len) as f32, (n[2] / len) as f32]
            } else {
                [0.0, 1.0, 0.0]
            }
        })
        .collect();

    Ok(RegionSurface { name, rgba_linear, double_sided, positions, normals, indices })
}

fn build_glb_bytes(surfaces: &[RegionSurface]) -> Result<GlbExportReport, String> {
    let mut bin: Vec<u8> = Vec::new();
    let mut buffer_views: Vec<Value> = Vec::new();
    let mut accessors: Vec<Value> = Vec::new();
    let mut materials: Vec<Value> = Vec::new();
    let mut meshes: Vec<Value> = Vec::new();
    let mut nodes: Vec<Value> = Vec::new();
    let mut scene_nodes: Vec<usize> = Vec::new();
    let mut region_names: Vec<String> = Vec::new();
    let mut total_triangles: usize = 0;

    // Ensure unique display names deterministically if duplicate labels occur.
    let mut seen_names: BTreeSet<String> = BTreeSet::new();

    for (idx, s) in surfaces.iter().enumerate() {
        let mut node_name = s.name.clone();
        if !seen_names.insert(node_name.clone()) {
            node_name = format!("{}_{}", s.name, idx);
            seen_names.insert(node_name.clone());
        }
        region_names.push(node_name.clone());
        total_triangles += s.indices.len() / 3;

        // 1. POSITION bufferView + accessor with exact min/max bounds.
        pad4_zero(&mut bin);
        let pos_offset = bin.len();
        let mut min_p = [f32::INFINITY; 3];
        let mut max_p = [f32::NEG_INFINITY; 3];
        for &p in &s.positions {
            for k in 0..3 {
                let v = if p[k] == 0.0 { 0.0 } else { p[k] };
                min_p[k] = min_p[k].min(v);
                max_p[k] = max_p[k].max(v);
                bin.extend_from_slice(&v.to_le_bytes());
            }
        }
        let pos_len = bin.len() - pos_offset;
        let pos_bv = buffer_views.len();
        buffer_views.push(json!({
            "buffer": 0,
            "byteOffset": pos_offset,
            "byteLength": pos_len,
            "target": TARGET_ARRAY_BUFFER,
        }));
        let pos_acc = accessors.len();
        accessors.push(json!({
            "bufferView": pos_bv,
            "componentType": COMPONENT_TYPE_FLOAT,
            "count": s.positions.len(),
            "type": "VEC3",
            "min": [min_p[0] as f64, min_p[1] as f64, min_p[2] as f64],
            "max": [max_p[0] as f64, max_p[1] as f64, max_p[2] as f64],
        }));

        // 2. NORMAL bufferView + accessor.
        pad4_zero(&mut bin);
        let nrm_offset = bin.len();
        for &n in &s.normals {
            for &comp in &n {
                let v = if comp == 0.0 { 0.0 } else { comp };
                bin.extend_from_slice(&v.to_le_bytes());
            }
        }
        let nrm_len = bin.len() - nrm_offset;
        let nrm_bv = buffer_views.len();
        buffer_views.push(json!({
            "buffer": 0,
            "byteOffset": nrm_offset,
            "byteLength": nrm_len,
            "target": TARGET_ARRAY_BUFFER,
        }));
        let nrm_acc = accessors.len();
        accessors.push(json!({
            "bufferView": nrm_bv,
            "componentType": COMPONENT_TYPE_FLOAT,
            "count": s.normals.len(),
            "type": "VEC3",
        }));

        // 3. INDICES bufferView + accessor.
        pad4_zero(&mut bin);
        let idx_offset = bin.len();
        for &id in &s.indices {
            bin.extend_from_slice(&id.to_le_bytes());
        }
        let idx_len = bin.len() - idx_offset;
        let idx_bv = buffer_views.len();
        buffer_views.push(json!({
            "buffer": 0,
            "byteOffset": idx_offset,
            "byteLength": idx_len,
            "target": TARGET_ELEMENT_ARRAY_BUFFER,
        }));
        let idx_acc = accessors.len();
        accessors.push(json!({
            "bufferView": idx_bv,
            "componentType": COMPONENT_TYPE_UNSIGNED_INT,
            "count": s.indices.len(),
            "type": "SCALAR",
        }));

        // 4. Material + Mesh + Node.
        let mat_idx = materials.len();
        let mut mat = json!({
            "name": format!("{node_name}_mat"),
            "pbrMetallicRoughness": {
                "baseColorFactor": s.rgba_linear,
                "metallicFactor": 0.12,
                "roughnessFactor": 0.55,
            },
            "doubleSided": s.double_sided,
        });
        if s.rgba_linear[3] < 0.999 {
            mat["alphaMode"] = json!("BLEND");
        }
        materials.push(mat);

        let mesh_idx = meshes.len();
        meshes.push(json!({
            "name": node_name,
            "primitives": [{
                "attributes": {
                    "POSITION": pos_acc,
                    "NORMAL": nrm_acc,
                },
                "indices": idx_acc,
                "material": mat_idx,
                "mode": 4,
            }],
        }));

        let node_idx = nodes.len();
        nodes.push(json!({
            "name": node_name,
            "mesh": mesh_idx,
        }));
        scene_nodes.push(node_idx);
    }

    pad4_zero(&mut bin);

    let root = json!({
        "asset": {
            "version": "2.0",
            "generator": "nyx",
        },
        "scene": 0,
        "scenes": [{
            "name": "nyx",
            "nodes": scene_nodes,
        }],
        "nodes": nodes,
        "meshes": meshes,
        "materials": materials,
        "accessors": accessors,
        "bufferViews": buffer_views,
        "buffers": [{
            "byteLength": bin.len(),
        }],
    });

    let mut json_bytes =
        serde_json::to_vec(&root).map_err(|e| format!("export_glb: JSON serialization failed: {e}"))?;
    while !json_bytes.len().is_multiple_of(4) {
        json_bytes.push(b' ');
    }

    let total_len = 12usize
        .checked_add(8 + json_bytes.len())
        .and_then(|v| v.checked_add(8 + bin.len()))
        .ok_or_else(|| "export_glb: output size overflow".to_string())?;
    let total_len_u32 =
        u32::try_from(total_len).map_err(|_| "export_glb: output exceeds 4 GiB glTF 2.0 limit".to_string())?;
    let json_len_u32 = u32::try_from(json_bytes.len()).map_err(|_| "export_glb: JSON chunk exceeds u32".to_string())?;
    let bin_len_u32 = u32::try_from(bin.len()).map_err(|_| "export_glb: BIN chunk exceeds u32".to_string())?;

    let mut out = Vec::with_capacity(total_len);
    out.extend_from_slice(&GLB_MAGIC.to_le_bytes());
    out.extend_from_slice(&GLB_VERSION.to_le_bytes());
    out.extend_from_slice(&total_len_u32.to_le_bytes());

    out.extend_from_slice(&json_len_u32.to_le_bytes());
    out.extend_from_slice(&CHUNK_JSON.to_le_bytes());
    out.extend_from_slice(&json_bytes);

    out.extend_from_slice(&bin_len_u32.to_le_bytes());
    out.extend_from_slice(&CHUNK_BIN.to_le_bytes());
    out.extend_from_slice(&bin);

    Ok(GlbExportReport {
        bytes: out,
        nodes: scene_nodes.len(),
        meshes: surfaces.len(),
        triangles: total_triangles,
        region_names,
    })
}

fn pad4_zero(buf: &mut Vec<u8>) {
    while !buf.len().is_multiple_of(4) {
        buf.push(0);
    }
}

fn region_display_name(idx: usize, r: &Region) -> String {
    if r.name.is_empty() {
        format!("region_{}", idx + 1)
    } else {
        r.name.clone()
    }
}

fn srgb_u8_to_linear(c: u8) -> f64 {
    let s = c as f64 / 255.0;
    if s <= 0.04045 {
        s / 12.92
    } else {
        ((s + 0.055) / 1.055).powf(2.4)
    }
}

fn palette_rgba(idx: usize, kind: RegionKind) -> [f64; 4] {
    const REGION_RGB: [[u8; 3]; 10] = [
        [0x4C, 0x78, 0xA8],
        [0xF5, 0x85, 0x18],
        [0x54, 0xA2, 0x4B],
        [0xE4, 0x57, 0x56],
        [0x72, 0xB7, 0xB2],
        [0xB2, 0x79, 0xA2],
        [0xFF, 0x9D, 0xA6],
        [0x9D, 0x75, 0x5D],
        [0x88, 0xA6, 0xC8],
        [0xEA, 0xB8, 0x51],
    ];
    match kind {
        RegionKind::Void => [srgb_u8_to_linear(0xB8), srgb_u8_to_linear(0xC4), srgb_u8_to_linear(0xD0), 0.25],
        RegionKind::Pml => [srgb_u8_to_linear(0x9C), srgb_u8_to_linear(0x75), srgb_u8_to_linear(0x5F), 0.65],
        RegionKind::Hole => [srgb_u8_to_linear(0xD9), srgb_u8_to_linear(0xD9), srgb_u8_to_linear(0xD9), 0.45],
        RegionKind::Material => {
            let rgb = REGION_RGB[idx % REGION_RGB.len()];
            [srgb_u8_to_linear(rgb[0]), srgb_u8_to_linear(rgb[1]), srgb_u8_to_linear(rgb[2]), 1.0]
        }
    }
}

fn sheet_rgba() -> [f64; 4] {
    [srgb_u8_to_linear(0xEC), srgb_u8_to_linear(0xB2), srgb_u8_to_linear(0x2E), 1.0]
}

fn cell_centroid(pts: &[[f64; 3]], conn: &[u32]) -> [f64; 3] {
    let mut sum = [0.0; 3];
    for &v in conn {
        let p = pts[v as usize];
        sum[0] += p[0];
        sum[1] += p[1];
        sum[2] += p[2];
    }
    let inv = 1.0 / (conn.len().max(1) as f64);
    [sum[0] * inv, sum[1] * inv, sum[2] * inv]
}

fn orient_tri_outward(pts: &[[f64; 3]], t: [u32; 3], centroid: [f64; 3]) -> [u32; 3] {
    let a = pts[t[0] as usize];
    let b = pts[t[1] as usize];
    let c = pts[t[2] as usize];
    let fc = [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0, (a[2] + b[2] + c[2]) / 3.0];
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let n = [ab[1] * ac[2] - ab[2] * ac[1], ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
    let d = (fc[0] - centroid[0]) * n[0] + (fc[1] - centroid[1]) * n[1] + (fc[2] - centroid[2]) * n[2];
    if d < 0.0 {
        [t[0], t[2], t[1]]
    } else {
        t
    }
}

fn orient_quad_outward(pts: &[[f64; 3]], q: [u32; 4], centroid: [f64; 3]) -> [u32; 4] {
    let a = pts[q[0] as usize];
    let b = pts[q[1] as usize];
    let c = pts[q[2] as usize];
    let d_pt = pts[q[3] as usize];
    let fc = [
        0.25 * (a[0] + b[0] + c[0] + d_pt[0]),
        0.25 * (a[1] + b[1] + c[1] + d_pt[1]),
        0.25 * (a[2] + b[2] + c[2] + d_pt[2]),
    ];
    let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
    let n = [ab[1] * ac[2] - ab[2] * ac[1], ab[2] * ac[0] - ab[0] * ac[2], ab[0] * ac[1] - ab[1] * ac[0]];
    let dot = (fc[0] - centroid[0]) * n[0] + (fc[1] - centroid[1]) * n[1] + (fc[2] - centroid[2]) * n[2];
    if dot < 0.0 {
        [q[0], q[3], q[2], q[1]]
    } else {
        q
    }
}

fn sort3(mut t: [u32; 3]) -> [u32; 3] {
    t.sort_unstable();
    t
}
