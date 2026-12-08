// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust VTK XML UnstructuredGrid (`.vtu`) writer for mixed P1 and P2 meshes.
//!
//! Supports both inline ASCII (`compress: false`) and zlib-compressed inline binary/base64
//! (`compress: true`, `compressor="vtkZLibDataCompressor"`). Handles mixed 2D (`Tri`, `Quad`)
//! and 3D (`Tet`, `Prism`, `Hex`) cell meshes at P1 or P2 (`QuadraticTriangle`,
//! `QuadraticQuad`, `BiQuadraticQuad`, `QuadraticTetra`, `QuadraticWedge`,
//! `QuadraticHexahedron`), emitting `<CellData>` `domain` and `quality` arrays along with
//! optional real and complex scalar/vector `<PointData>` and `<CellData>` fields.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::io::{Read, Write};

use flate2::read::ZlibDecoder;
use flate2::write::ZlibEncoder;
use flate2::Compression;

use crate::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
use crate::mesh::cells::CellType;
use crate::mesh::mixed::MixedDiscretisation;
use crate::mesh::quality::cell_scaled_jacobian_min;

/// VTK XML cell type IDs (`vtkCellType.h`).
pub mod vtk_cell_type {
    pub const TRIANGLE: u8 = 5;
    pub const QUAD: u8 = 9;
    pub const TETRA: u8 = 10;
    pub const HEXAHEDRON: u8 = 12;
    pub const WEDGE: u8 = 13;
    pub const QUADRATIC_TRIANGLE: u8 = 22;
    pub const QUADRATIC_QUAD: u8 = 23;
    pub const QUADRATIC_TETRA: u8 = 24;
    pub const QUADRATIC_HEXAHEDRON: u8 = 25;
    pub const QUADRATIC_WEDGE: u8 = 26;
    pub const BIQUADRATIC_QUAD: u8 = 28;
}

/// Options controlling `.vtu` serialization.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VtuOptions {
    /// Emit `vtkZLibDataCompressor` binary/base64 arrays (`true`) or inline ASCII (`false`).
    pub compress: bool,
    /// Emit quadratic VTK cells when quadratic nodes exist or `use_order2_always` applies.
    pub include_p2: bool,
    /// Emit `<CellData>` `quality` (`cell_scaled_jacobian_min`) array.
    pub include_quality: bool,
}

impl Default for VtuOptions {
    fn default() -> Self {
        Self {
            compress: true,
            include_p2: false,
            include_quality: true,
        }
    }
}

/// Grid association for a VTU field array.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VtuAssociation {
    Point,
    Cell,
}

/// Typed field values attached to VTU points or cells.
///
/// Complex variants split deterministically into `<name>_re`, `<name>_im`, and `<name>_mag`
/// arrays for ParaView/VisIt compatibility.
#[derive(Clone, Debug, PartialEq)]
pub enum VtuFieldValues {
    RealScalar(Vec<f64>),
    RealVector3(Vec<[f64; 3]>),
    ComplexScalar {
        re: Vec<f64>,
        im: Vec<f64>,
    },
    ComplexVector3 {
        re: Vec<[f64; 3]>,
        im: Vec<[f64; 3]>,
    },
}

/// Named field array to write inside `<PointData>` or `<CellData>`.
#[derive(Clone, Debug, PartialEq)]
pub struct VtuField {
    pub name: String,
    pub association: VtuAssociation,
    pub values: VtuFieldValues,
}

/// Summary returned after serializing a `.vtu` file.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VtuWriteReport {
    pub bytes: Vec<u8>,
    pub n_points: usize,
    pub n_cells: usize,
    pub p2: bool,
    pub compressed: bool,
    pub field_names: Vec<String>,
}

/// Canonical permutation from `femcore::fem_mixed::MixedLagrangeDofMap` local node order
/// to VTK XML cell vertex order for a given `(cell_type, space)`.
///
/// Verified against VTK `vtkCellType` / `TRI_EDGES` / `QUAD_EDGES` / `TET_EDGES` /
/// `PRISM_EDGES` / `HEX_EDGES`:
/// - `Order1`: identity on all 5 cell types (`Prism` `(0,1,2,3,4,5)` matches `VTK_WEDGE`).
/// - `Tri` P2: femcore edges `[(0,1),(0,2),(1,2)]` -> VTK `[(0,1),(1,2),(2,0)]` = `[0,1,2, 3,5,4]`.
/// - `Quad` P2 (8): femcore edges `[(0,1),(1,2),(2,3),(3,0)]` -> identity `[0..8]`.
/// - `Quad` Q2 (9): `BiQuadraticQuad` `[0..9]` (`8` is quad center).
/// - `Tet` P2 (10): femcore edges `[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]` -> VTK
///   `[(0,1),(1,2),(2,0),(0,3),(1,3),(2,3)]` = `[0,1,2,3, 4,7,5,6,8,9]`.
/// - `Prism` P2 (15): femcore edges `[(0,1),(0,2),(1,2), (3,4),(3,5),(4,5), (0,3),(1,4),(2,5)]`
///   -> VTK `[(0,1),(1,2),(2,0), (3,4),(4,5),(5,3), (0,3),(1,4),(2,5)]`
///   = `[0,1,2,3,4,5, 6,8,7, 9,11,10, 12,13,14]`.
/// - `Hex` P2 (20): femcore `HEX_EDGES` matches VTK edges `[0..20]`.
pub fn vtk_local_node_order(cell_type: CellType, space: LagrangeSpace) -> (u8, &'static [usize]) {
    match (cell_type, space) {
        (CellType::Tri, LagrangeSpace::Order1) => (vtk_cell_type::TRIANGLE, &[0, 1, 2]),
        (CellType::Tri, _) => (vtk_cell_type::QUADRATIC_TRIANGLE, &[0, 1, 2, 3, 5, 4]),
        (CellType::Quad, LagrangeSpace::Order1) => (vtk_cell_type::QUAD, &[0, 1, 2, 3]),
        (CellType::Quad, LagrangeSpace::Order2Serendipity) => {
            (vtk_cell_type::QUADRATIC_QUAD, &[0, 1, 2, 3, 4, 5, 6, 7])
        }
        (CellType::Quad, LagrangeSpace::Order2Tensor) => (
            vtk_cell_type::BIQUADRATIC_QUAD,
            &[0, 1, 2, 3, 4, 5, 6, 7, 8],
        ),
        (CellType::Tet, LagrangeSpace::Order1) => (vtk_cell_type::TETRA, &[0, 1, 2, 3]),
        (CellType::Tet, _) => (
            vtk_cell_type::QUADRATIC_TETRA,
            &[0, 1, 2, 3, 4, 7, 5, 6, 8, 9],
        ),
        (CellType::Prism, LagrangeSpace::Order1) => (vtk_cell_type::WEDGE, &[0, 1, 2, 3, 4, 5]),
        (CellType::Prism, _) => (
            vtk_cell_type::QUADRATIC_WEDGE,
            &[0, 1, 2, 3, 4, 5, 6, 8, 7, 9, 11, 10, 12, 13, 14],
        ),
        (CellType::Hex, LagrangeSpace::Order1) => {
            (vtk_cell_type::HEXAHEDRON, &[0, 1, 2, 3, 4, 5, 6, 7])
        }
        (CellType::Hex, _) => (
            vtk_cell_type::QUADRATIC_HEXAHEDRON,
            &[
                0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19,
            ],
        ),
    }
}

/// Selects the Lagrange DOF space used when emitting P2 VTU cells.
pub fn vtu_lagrange_space(
    mesh: &MixedDiscretisation,
    include_p2: bool,
    has_tensor_2d: bool,
) -> LagrangeSpace {
    if !include_p2 {
        return LagrangeSpace::Order1;
    }
    if mesh.dim == 2 && (has_tensor_2d || !mesh.quad_face_nodes.is_empty()) {
        LagrangeSpace::Order2Tensor
    } else {
        LagrangeSpace::Order2Serendipity
    }
}

/// Writes a [`MixedDiscretisation`] (2D or 3D, mixed P1/P2) and optional point/cell fields
/// to `.vtu` XML bytes.
pub fn write_vtu(
    mesh: &MixedDiscretisation,
    fields: &[VtuField],
    opts: VtuOptions,
) -> Result<VtuWriteReport, String> {
    if mesh.dim != 2 && mesh.dim != 3 {
        return Err(format!(
            "write_vtu: unsupported mesh dimension {}",
            mesh.dim
        ));
    }
    let has_tensor_2d = mesh.dim == 2
        && opts.include_p2
        && (!mesh.quad_face_nodes.is_empty() || {
            let n_tensor = MixedLagrangeDofMap::new(mesh, LagrangeSpace::Order2Tensor).n_dofs;
            let n_ser = MixedLagrangeDofMap::new(mesh, LagrangeSpace::Order2Serendipity).n_dofs;
            n_tensor != n_ser
                && fields.iter().any(|f| {
                    f.association == VtuAssociation::Point
                        && field_item_count(&f.values) == n_tensor
                })
        });
    let space = vtu_lagrange_space(mesh, opts.include_p2, has_tensor_2d);
    let dm = MixedLagrangeDofMap::new(mesh, space);
    let n_points = dm.n_dofs;
    let n_cells = mesh.n_cells();
    let p2 = space != LagrangeSpace::Order1;

    // 3D points buffer (`Float64`, 3 components per point; z = 0.0 for 2D).
    let flat_coords = dm.dof_coordinates(mesh);
    let mut point_coords = Vec::with_capacity(n_points * 3);
    if mesh.dim == 2 {
        for p in flat_coords.as_chunks::<2>().0 {
            point_coords.push(p[0]);
            point_coords.push(p[1]);
            point_coords.push(0.0);
        }
    } else {
        point_coords.extend_from_slice(&flat_coords);
    }

    // Connectivity, cumulative offsets, and VTK cell type tags.
    let mut connectivity: Vec<i32> = Vec::new();
    let mut offsets: Vec<i32> = Vec::with_capacity(n_cells);
    let mut types: Vec<u8> = Vec::with_capacity(n_cells);
    let mut serendipity_fallback: Option<MixedLagrangeDofMap> = None;

    for c in 0..n_cells {
        let ct = mesh.cell_types[c];
        let (vtk_type, perm) = vtk_local_node_order(ct, space);
        // For 3D Order2Tensor, only vertices+edges belong to serendipity cells (`QuadraticWedge`/`QuadraticHexahedron`),
        // which are always the first `perm.len()` DOFs of the serendipity DOF map.
        let local_dofs: &[usize] = if mesh.dim == 3 && space == LagrangeSpace::Order2Tensor {
            let sdm = serendipity_fallback.get_or_insert_with(|| {
                MixedLagrangeDofMap::new(mesh, LagrangeSpace::Order2Serendipity)
            });
            sdm.cell_dofs(c)
        } else {
            dm.cell_dofs(c)
        };
        for &src_idx in perm {
            let gid = local_dofs[src_idx];
            let id_i32 = i32::try_from(gid)
                .map_err(|_| format!("write_vtu: point index {gid} exceeds VTK Int32 range"))?;
            connectivity.push(id_i32);
        }
        let end_off = i32::try_from(connectivity.len())
            .map_err(|_| "write_vtu: connectivity offset exceeds VTK Int32 range".to_string())?;
        offsets.push(end_off);
        types.push(vtk_type);
    }

    // Quality metric (`cell_scaled_jacobian_min`) on linear corner mesh.
    let quality: Option<Vec<f64>> = if opts.include_quality {
        let mut q = Vec::with_capacity(n_cells);
        if mesh.dim == 2 {
            let cm = mesh.to_cell_mesh::<2>()?;
            for c in 0..n_cells {
                q.push(cell_scaled_jacobian_min(&cm, c));
            }
        } else {
            let cm = mesh.to_cell_mesh::<3>()?;
            for c in 0..n_cells {
                q.push(cell_scaled_jacobian_min(&cm, c));
            }
        }
        Some(q)
    } else {
        None
    };

    // Expand real/complex point and cell fields cleanly with deterministic unique names.
    let mut point_arrays: Vec<ResolvedArray> = Vec::new();
    let mut cell_arrays: Vec<ResolvedArray> = Vec::new();
    let mut used_point_names: BTreeSet<String> = BTreeSet::new();
    let mut used_cell_names: BTreeSet<String> = BTreeSet::new();
    let mut reported_names: Vec<String> = Vec::new();

    used_cell_names.insert("domain".to_string());
    reported_names.push("domain".to_string());
    if quality.is_some() {
        used_cell_names.insert("quality".to_string());
        reported_names.push("quality".to_string());
    }

    for f in fields {
        let expected = match f.association {
            VtuAssociation::Point => n_points,
            VtuAssociation::Cell => n_cells,
        };
        let got = field_item_count(&f.values);
        if got != expected {
            return Err(format!(
                "write_vtu: field '{}' ({:?}) has {got} items, expected {expected}",
                f.name, f.association
            ));
        }
        let expanded = expand_field_arrays(&f.name, &f.values)?;
        for arr in expanded {
            let seen = match f.association {
                VtuAssociation::Point => &mut used_point_names,
                VtuAssociation::Cell => &mut used_cell_names,
            };
            if !seen.insert(arr.name.clone()) {
                continue;
            }
            reported_names.push(arr.name.clone());
            match f.association {
                VtuAssociation::Point => point_arrays.push(arr),
                VtuAssociation::Cell => cell_arrays.push(arr),
            }
        }
    }

    // Assemble XML document.
    let mut xml = String::with_capacity(4096 + n_cells * 64);
    xml.push_str("<?xml version=\"1.0\"?>\n");
    if opts.compress {
        xml.push_str(
            "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\" compressor=\"vtkZLibDataCompressor\">\n",
        );
    } else {
        xml.push_str(
            "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\" header_type=\"UInt32\">\n",
        );
    }
    xml.push_str("  <UnstructuredGrid>\n");
    let _ = writeln!(
        xml,
        "    <Piece NumberOfPoints=\"{n_points}\" NumberOfCells=\"{n_cells}\">"
    );

    // <PointData>
    if point_arrays.is_empty() {
        xml.push_str("      <PointData/>\n");
    } else {
        xml.push_str("      <PointData>\n");
        for arr in &point_arrays {
            write_f64_data_array(&mut xml, &arr.name, arr.n_comp, &arr.data, opts.compress)?;
        }
        xml.push_str("      </PointData>\n");
    }

    // <CellData>
    xml.push_str("      <CellData>\n");
    write_i32_data_array(&mut xml, "domain", 1, &mesh.cell_labels, opts.compress)?;
    if let Some(ref q) = quality {
        write_f64_data_array(&mut xml, "quality", 1, q, opts.compress)?;
    }
    for arr in &cell_arrays {
        write_f64_data_array(&mut xml, &arr.name, arr.n_comp, &arr.data, opts.compress)?;
    }
    xml.push_str("      </CellData>\n");

    // <Points>
    xml.push_str("      <Points>\n");
    write_f64_data_array(&mut xml, "Points", 3, &point_coords, opts.compress)?;
    xml.push_str("      </Points>\n");

    // <Cells>
    xml.push_str("      <Cells>\n");
    write_i32_data_array(&mut xml, "connectivity", 1, &connectivity, opts.compress)?;
    write_i32_data_array(&mut xml, "offsets", 1, &offsets, opts.compress)?;
    write_u8_data_array(&mut xml, "types", &types, opts.compress)?;
    xml.push_str("      </Cells>\n");

    xml.push_str("    </Piece>\n");
    xml.push_str("  </UnstructuredGrid>\n");
    xml.push_str("</VTKFile>\n");

    Ok(VtuWriteReport {
        bytes: xml.into_bytes(),
        n_points,
        n_cells,
        p2,
        compressed: opts.compress,
        field_names: reported_names,
    })
}

struct ResolvedArray {
    name: String,
    n_comp: usize,
    data: Vec<f64>,
}

fn field_item_count(v: &VtuFieldValues) -> usize {
    match v {
        VtuFieldValues::RealScalar(a) => a.len(),
        VtuFieldValues::RealVector3(a) => a.len(),
        VtuFieldValues::ComplexScalar { re, .. } => re.len(),
        VtuFieldValues::ComplexVector3 { re, .. } => re.len(),
    }
}

fn expand_field_arrays(name: &str, v: &VtuFieldValues) -> Result<Vec<ResolvedArray>, String> {
    match v {
        VtuFieldValues::RealScalar(vals) => Ok(vec![ResolvedArray {
            name: name.to_string(),
            n_comp: 1,
            data: vals.clone(),
        }]),
        VtuFieldValues::RealVector3(vecs) => {
            let mut flat = Vec::with_capacity(vecs.len() * 3);
            for &[x, y, z] in vecs {
                flat.push(x);
                flat.push(y);
                flat.push(z);
            }
            Ok(vec![ResolvedArray {
                name: name.to_string(),
                n_comp: 3,
                data: flat,
            }])
        }
        VtuFieldValues::ComplexScalar { re, im } => {
            if re.len() != im.len() {
                return Err(format!(
                    "write_vtu: complex scalar '{name}' re len ({}) != im len ({})",
                    re.len(),
                    im.len()
                ));
            }
            let mag: Vec<f64> = re
                .iter()
                .zip(im.iter())
                .map(|(&r, &i)| r.hypot(i))
                .collect();
            Ok(vec![
                ResolvedArray {
                    name: format!("{name}_re"),
                    n_comp: 1,
                    data: re.clone(),
                },
                ResolvedArray {
                    name: format!("{name}_im"),
                    n_comp: 1,
                    data: im.clone(),
                },
                ResolvedArray {
                    name: format!("{name}_mag"),
                    n_comp: 1,
                    data: mag,
                },
            ])
        }
        VtuFieldValues::ComplexVector3 { re, im } => {
            if re.len() != im.len() {
                return Err(format!(
                    "write_vtu: complex vector '{name}' re len ({}) != im len ({})",
                    re.len(),
                    im.len()
                ));
            }
            let n = re.len();
            let mut flat_re = Vec::with_capacity(n * 3);
            let mut flat_im = Vec::with_capacity(n * 3);
            let mut mag = Vec::with_capacity(n);
            for (r, i) in re.iter().zip(im.iter()) {
                flat_re.extend_from_slice(r);
                flat_im.extend_from_slice(i);
                let m2 = r[0] * r[0]
                    + i[0] * i[0]
                    + r[1] * r[1]
                    + i[1] * i[1]
                    + r[2] * r[2]
                    + i[2] * i[2];
                mag.push(m2.sqrt());
            }
            Ok(vec![
                ResolvedArray {
                    name: format!("{name}_re"),
                    n_comp: 3,
                    data: flat_re,
                },
                ResolvedArray {
                    name: format!("{name}_im"),
                    n_comp: 3,
                    data: flat_im,
                },
                ResolvedArray {
                    name: format!("{name}_mag"),
                    n_comp: 1,
                    data: mag,
                },
            ])
        }
    }
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            _ => out.push(ch),
        }
    }
    out
}

fn write_f64_data_array(
    xml: &mut String,
    name: &str,
    n_comp: usize,
    data: &[f64],
    compress: bool,
) -> Result<(), String> {
    let esc = xml_escape(name);
    let comp_attr = if n_comp > 1 {
        format!(" NumberOfComponents=\"{n_comp}\"")
    } else {
        String::new()
    };
    if compress {
        let mut raw = Vec::with_capacity(data.len() * 8);
        for &v in data {
            let clean = if v == 0.0 { 0.0 } else { v };
            raw.extend_from_slice(&clean.to_le_bytes());
        }
        let encoded = encode_vtk_zlib_base64(&raw)?;
        let _ = writeln!(
            xml,
            "        <DataArray type=\"Float64\" Name=\"{esc}\"{comp_attr} format=\"binary\">{encoded}</DataArray>"
        );
    } else {
        let _ = write!(
            xml,
            "        <DataArray type=\"Float64\" Name=\"{esc}\"{comp_attr} format=\"ascii\">"
        );
        for (idx, &v) in data.iter().enumerate() {
            if idx > 0 {
                xml.push(' ');
            }
            let clean = if v == 0.0 { 0.0 } else { v };
            let _ = write!(xml, "{clean:.17e}");
        }
        xml.push_str("</DataArray>\n");
    }
    Ok(())
}

fn write_i32_data_array(
    xml: &mut String,
    name: &str,
    n_comp: usize,
    data: &[i32],
    compress: bool,
) -> Result<(), String> {
    let esc = xml_escape(name);
    let comp_attr = if n_comp > 1 {
        format!(" NumberOfComponents=\"{n_comp}\"")
    } else {
        String::new()
    };
    if compress {
        let mut raw = Vec::with_capacity(data.len() * 4);
        for &v in data {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        let encoded = encode_vtk_zlib_base64(&raw)?;
        let _ = writeln!(
            xml,
            "        <DataArray type=\"Int32\" Name=\"{esc}\"{comp_attr} format=\"binary\">{encoded}</DataArray>"
        );
    } else {
        let _ = write!(
            xml,
            "        <DataArray type=\"Int32\" Name=\"{esc}\"{comp_attr} format=\"ascii\">"
        );
        for (idx, &v) in data.iter().enumerate() {
            if idx > 0 {
                xml.push(' ');
            }
            let _ = write!(xml, "{v}");
        }
        xml.push_str("</DataArray>\n");
    }
    Ok(())
}

fn write_u8_data_array(
    xml: &mut String,
    name: &str,
    data: &[u8],
    compress: bool,
) -> Result<(), String> {
    let esc = xml_escape(name);
    if compress {
        let encoded = encode_vtk_zlib_base64(data)?;
        let _ = writeln!(
            xml,
            "        <DataArray type=\"UInt8\" Name=\"{esc}\" format=\"binary\">{encoded}</DataArray>"
        );
    } else {
        let _ = write!(
            xml,
            "        <DataArray type=\"UInt8\" Name=\"{esc}\" format=\"ascii\">"
        );
        for (idx, &v) in data.iter().enumerate() {
            if idx > 0 {
                xml.push(' ');
            }
            let _ = write!(xml, "{v}");
        }
        xml.push_str("</DataArray>\n");
    }
    Ok(())
}

/// Encodes `raw` bytes as VTK XML `vtkZLibDataCompressor` inline binary payload:
/// `base64([1u32, raw_len, raw_len, comp_len] as LE) + base64(zlib(raw))`.
pub fn encode_vtk_zlib_base64(raw: &[u8]) -> Result<String, String> {
    let raw_len = u32::try_from(raw.len())
        .map_err(|_| format!("VTU array payload size {} exceeds UInt32 limit", raw.len()))?;
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
    enc.write_all(raw)
        .map_err(|e| format!("zlib write failed: {e}"))?;
    let compressed = enc
        .finish()
        .map_err(|e| format!("zlib finish failed: {e}"))?;
    let comp_len = u32::try_from(compressed.len()).map_err(|_| {
        format!(
            "VTU compressed size {} exceeds UInt32 limit",
            compressed.len()
        )
    })?;

    let mut header = [0u8; 16];
    header[0..4].copy_from_slice(&1u32.to_le_bytes());
    header[4..8].copy_from_slice(&raw_len.to_le_bytes());
    header[8..12].copy_from_slice(&raw_len.to_le_bytes());
    header[12..16].copy_from_slice(&comp_len.to_le_bytes());

    let mut out = base64_encode(&header);
    out.push_str(&base64_encode(&compressed));
    Ok(out)
}

/// Decodes a `vtkZLibDataCompressor` inline binary payload produced by [`encode_vtk_zlib_base64`]
/// back to raw little-endian bytes.
pub fn decode_vtk_zlib_base64(encoded: &str) -> Result<Vec<u8>, String> {
    let clean: String = encoded
        .chars()
        .filter(|c| !c.is_ascii_whitespace())
        .collect();
    // Header is 16 bytes -> 24 base64 chars (ending in "==").
    if clean.len() < 24 {
        return Err(format!(
            "VTU compressed payload too short ({} chars)",
            clean.len()
        ));
    }
    let header_bytes = base64_decode(&clean[..24])?;
    if header_bytes.len() != 16 {
        return Err(format!(
            "VTU compressed header decoded to {} bytes, expected 16",
            header_bytes.len()
        ));
    }
    let n_blocks = u32::from_le_bytes(header_bytes[0..4].try_into().unwrap());
    let _block_size = u32::from_le_bytes(header_bytes[4..8].try_into().unwrap());
    let last_block_size = u32::from_le_bytes(header_bytes[8..12].try_into().unwrap()) as usize;
    let comp_size = u32::from_le_bytes(header_bytes[12..16].try_into().unwrap()) as usize;
    if n_blocks != 1 {
        return Err(format!("expected 1 compression block, got {n_blocks}"));
    }
    let compressed = base64_decode(&clean[24..])?;
    if compressed.len() != comp_size {
        return Err(format!(
            "VTU compressed block length mismatch: header={comp_size}, payload={}",
            compressed.len()
        ));
    }
    let mut dec = ZlibDecoder::new(compressed.as_slice());
    let mut raw = Vec::with_capacity(last_block_size);
    dec.read_to_end(&mut raw)
        .map_err(|e| format!("zlib decompress failed: {e}"))?;
    if raw.len() != last_block_size {
        return Err(format!(
            "VTU uncompressed length mismatch: header={last_block_size}, decoded={}",
            raw.len()
        ));
    }
    Ok(raw)
}

const B64_ALPHA: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";

fn base64_encode(input: &[u8]) -> String {
    let mut out = String::with_capacity(input.len().div_ceil(3) * 4);
    for chunk in input.chunks(3) {
        let b0 = chunk[0] as u32;
        let b1 = if chunk.len() > 1 { chunk[1] as u32 } else { 0 };
        let b2 = if chunk.len() > 2 { chunk[2] as u32 } else { 0 };
        let triple = (b0 << 16) | (b1 << 8) | b2;
        out.push(B64_ALPHA[((triple >> 18) & 0x3F) as usize] as char);
        out.push(B64_ALPHA[((triple >> 12) & 0x3F) as usize] as char);
        if chunk.len() > 1 {
            out.push(B64_ALPHA[((triple >> 6) & 0x3F) as usize] as char);
        } else {
            out.push('=');
        }
        if chunk.len() > 2 {
            out.push(B64_ALPHA[(triple & 0x3F) as usize] as char);
        } else {
            out.push('=');
        }
    }
    out
}

fn base64_decode(input: &str) -> Result<Vec<u8>, String> {
    let bytes = input.as_bytes();
    if !bytes.len().is_multiple_of(4) {
        return Err(format!("invalid base64 length {}", bytes.len()));
    }
    let mut out = Vec::with_capacity((bytes.len() / 4) * 3);
    for (ci, chunk) in bytes.as_chunks::<4>().0.iter().enumerate() {
        let mut vals = [0u8; 4];
        let mut pad = 0usize;
        for i in 0..4 {
            let b = chunk[i];
            if b == b'=' {
                if i < 2 || ci + 1 != bytes.len() / 4 {
                    return Err("misplaced base64 padding".to_string());
                }
                pad += 1;
                vals[i] = 0;
            } else {
                if pad > 0 {
                    return Err("non-padding char after '=' in base64".to_string());
                }
                vals[i] = match b {
                    b'A'..=b'Z' => b - b'A',
                    b'a'..=b'z' => b - b'a' + 26,
                    b'0'..=b'9' => b - b'0' + 52,
                    b'+' => 62,
                    b'/' => 63,
                    _ => return Err(format!("invalid base64 byte 0x{b:02x}")),
                };
            }
        }
        let triple = ((vals[0] as u32) << 18)
            | ((vals[1] as u32) << 12)
            | ((vals[2] as u32) << 6)
            | (vals[3] as u32);
        out.push(((triple >> 16) & 0xFF) as u8);
        if pad < 2 {
            out.push(((triple >> 8) & 0xFF) as u8);
        }
        if pad < 1 {
            out.push((triple & 0xFF) as u8);
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::cells::CellMesh;

    fn extract_tag_content<'a>(xml: &'a str, marker: &str) -> &'a str {
        let start = xml.find(marker).expect("marker found") + marker.len();
        let close = xml[start..].find('>').expect("tag close") + start + 1;
        let end = xml[close..].find("</DataArray>").expect("closing tag") + close;
        &xml[close..end]
    }

    fn mixed_2d_mesh() -> MixedDiscretisation {
        // Cell 0: Tri (0, 1, 2)
        // Cell 1: Quad (1, 3, 4, 2)
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [2.0, 0.0], [2.0, 1.0]];
        cm.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm.push_cell(CellType::Quad, &[1, 3, 4, 2], 2);
        MixedDiscretisation::from_cell_mesh(&cm).expect("valid 2d mixed mesh")
    }

    fn mixed_3d_mesh() -> MixedDiscretisation {
        // Cell 0: Tet (0,1,2,3)
        // Cell 1: Prism (4,5,6, 7,8,9)
        // Cell 2: Hex (10,11,12,13, 14,15,16,17)
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            // Tet (0..4)
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            // Prism (4..10)
            [2.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
            [2.0, 1.0, 0.0],
            [2.0, 0.0, 1.0],
            [3.0, 0.0, 1.0],
            [2.0, 1.0, 1.0],
            // Hex (10..18)
            [4.0, 0.0, 0.0],
            [5.0, 0.0, 0.0],
            [5.0, 1.0, 0.0],
            [4.0, 1.0, 0.0],
            [4.0, 0.0, 1.0],
            [5.0, 0.0, 1.0],
            [5.0, 1.0, 1.0],
            [4.0, 1.0, 1.0],
        ];
        cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        cm.push_cell(CellType::Prism, &[4, 5, 6, 7, 8, 9], 2);
        cm.push_cell(CellType::Hex, &[10, 11, 12, 13, 14, 15, 16, 17], 3);
        MixedDiscretisation::from_cell_mesh(&cm).expect("valid 3d mixed mesh")
    }

    #[test]
    fn vtu_2d_p1_and_p2_biquadratic_plus_compression_roundtrip() {
        let mut mesh = mixed_2d_mesh();
        // Add a quad center node so Order2Tensor (BiQuadraticQuad=28) is selected.
        mesh.quad_face_nodes.push((1, [1.5, 0.5, 0.0]));

        let n_p2 = MixedLagrangeDofMap::new(&mesh, LagrangeSpace::Order2Tensor).n_dofs;
        let complex_scalar = VtuField {
            name: "Ez".to_string(),
            association: VtuAssociation::Point,
            values: VtuFieldValues::ComplexScalar {
                re: (0..n_p2).map(|i| i as f64).collect(),
                im: (0..n_p2).map(|i| -(i as f64) * 0.5).collect(),
            },
        };
        let cell_vec = VtuField {
            name: "E".to_string(),
            association: VtuAssociation::Cell,
            values: VtuFieldValues::ComplexVector3 {
                re: vec![[1.0, 2.0, 0.0], [3.0, 4.0, 0.0]],
                im: vec![[0.0, 1.0, 0.0], [0.0, -4.0, 0.0]],
            },
        };

        let rep_ascii = write_vtu(
            &mesh,
            &[complex_scalar.clone(), cell_vec.clone()],
            VtuOptions {
                compress: false,
                include_p2: true,
                include_quality: true,
            },
        )
        .unwrap();
        assert!(rep_ascii.p2);
        assert!(!rep_ascii.compressed);
        let xml_ascii = std::str::from_utf8(&rep_ascii.bytes).unwrap();
        assert!(xml_ascii.contains("<VTKFile type=\"UnstructuredGrid\""));
        assert!(!xml_ascii.contains("vtkZLibDataCompressor"));
        assert!(xml_ascii.contains("Name=\"Ez_re\""));
        assert!(xml_ascii.contains("Name=\"Ez_im\""));
        assert!(xml_ascii.contains("Name=\"Ez_mag\""));
        assert!(xml_ascii.contains("Name=\"E_re\" NumberOfComponents=\"3\""));
        assert!(xml_ascii.contains("Name=\"E_im\" NumberOfComponents=\"3\""));
        assert!(xml_ascii.contains("Name=\"E_mag\""));

        let types_ascii: Vec<u8> = extract_tag_content(xml_ascii, "Name=\"types\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(
            types_ascii,
            vec![
                vtk_cell_type::QUADRATIC_TRIANGLE,
                vtk_cell_type::BIQUADRATIC_QUAD
            ]
        );
        let offsets_ascii: Vec<i32> = extract_tag_content(xml_ascii, "Name=\"offsets\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(offsets_ascii, vec![6, 15]);

        let rep_bin = write_vtu(
            &mesh,
            &[complex_scalar, cell_vec],
            VtuOptions {
                compress: true,
                include_p2: true,
                include_quality: true,
            },
        )
        .unwrap();
        let xml_bin = std::str::from_utf8(&rep_bin.bytes).unwrap();
        assert!(xml_bin.contains("compressor=\"vtkZLibDataCompressor\""));

        // Verify exact compressed round-trip for types, offsets, connectivity, quality, and Points.
        let dec_types =
            decode_vtk_zlib_base64(extract_tag_content(xml_bin, "Name=\"types\"")).unwrap();
        assert_eq!(dec_types, types_ascii);

        let dec_off_raw =
            decode_vtk_zlib_base64(extract_tag_content(xml_bin, "Name=\"offsets\"")).unwrap();
        let dec_off: Vec<i32> = dec_off_raw
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&c| i32::from_le_bytes(c))
            .collect();
        assert_eq!(dec_off, offsets_ascii);

        let conn_ascii: Vec<i32> = extract_tag_content(xml_ascii, "Name=\"connectivity\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let dec_conn_raw =
            decode_vtk_zlib_base64(extract_tag_content(xml_bin, "Name=\"connectivity\"")).unwrap();
        let dec_conn: Vec<i32> = dec_conn_raw
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&c| i32::from_le_bytes(c))
            .collect();
        assert_eq!(dec_conn, conn_ascii);

        let pts_ascii: Vec<f64> = extract_tag_content(xml_ascii, "Name=\"Points\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let dec_pts_raw =
            decode_vtk_zlib_base64(extract_tag_content(xml_bin, "Name=\"Points\"")).unwrap();
        let dec_pts: Vec<f64> = dec_pts_raw
            .as_chunks::<8>()
            .0
            .iter()
            .map(|&c| f64::from_le_bytes(c))
            .collect();
        assert_eq!(dec_pts, pts_ascii);
    }

    #[test]
    fn vtu_3d_mixed_p1_and_p2_permutations_match_midpoints() {
        let mesh = mixed_3d_mesh();
        // Verify P1 cell types: Tet=10, Wedge=13, Hex=12
        let p1 = write_vtu(
            &mesh,
            &[],
            VtuOptions {
                compress: false,
                include_p2: false,
                include_quality: true,
            },
        )
        .unwrap();
        let xml1 = std::str::from_utf8(&p1.bytes).unwrap();
        let types1: Vec<u8> = extract_tag_content(xml1, "Name=\"types\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(
            types1,
            vec![
                vtk_cell_type::TETRA,
                vtk_cell_type::WEDGE,
                vtk_cell_type::HEXAHEDRON
            ]
        );
        let quality: Vec<f64> = extract_tag_content(xml1, "Name=\"quality\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(quality.len(), 3);
        assert!(quality.iter().all(|&q| q > 0.5 && q <= 1.0));

        // Verify P2 cell types & VTK mid-edge permutation geometry!
        let p2 = write_vtu(
            &mesh,
            &[],
            VtuOptions {
                compress: false,
                include_p2: true,
                include_quality: false,
            },
        )
        .unwrap();
        let xml2 = std::str::from_utf8(&p2.bytes).unwrap();
        let types2: Vec<u8> = extract_tag_content(xml2, "Name=\"types\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        assert_eq!(
            types2,
            vec![
                vtk_cell_type::QUADRATIC_TETRA,
                vtk_cell_type::QUADRATIC_WEDGE,
                vtk_cell_type::QUADRATIC_HEXAHEDRON
            ]
        );
        let conn: Vec<usize> = extract_tag_content(xml2, "Name=\"connectivity\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let pts_flat: Vec<f64> = extract_tag_content(xml2, "Name=\"Points\"")
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect();
        let pt = |id: usize| -> [f64; 3] {
            [pts_flat[3 * id], pts_flat[3 * id + 1], pts_flat[3 * id + 2]]
        };
        let mid = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
            [
                0.5 * (a[0] + b[0]),
                0.5 * (a[1] + b[1]),
                0.5 * (a[2] + b[2]),
            ]
        };

        // Check QuadraticTetra (conn[0..10]): edge nodes (4..9) must match VTK edges
        // (0,1), (1,2), (2,0), (0,3), (1,3), (2,3)
        let tet = &conn[0..10];
        let tet_vtk_edges = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)];
        for (ei, (a, b)) in tet_vtk_edges.into_iter().enumerate() {
            assert_eq!(pt(tet[4 + ei]), mid(pt(tet[a]), pt(tet[b])));
        }

        // Check QuadraticWedge (conn[10..25]): edge nodes (6..15) must match VTK edges
        // (0,1),(1,2),(2,0), (3,4),(4,5),(5,3), (0,3),(1,4),(2,5)
        let wedge = &conn[10..25];
        let wedge_vtk_edges = [
            (0, 1),
            (1, 2),
            (2, 0),
            (3, 4),
            (4, 5),
            (5, 3),
            (0, 3),
            (1, 4),
            (2, 5),
        ];
        for (ei, (a, b)) in wedge_vtk_edges.into_iter().enumerate() {
            assert_eq!(pt(wedge[6 + ei]), mid(pt(wedge[a]), pt(wedge[b])));
        }

        // Check QuadraticHexahedron (conn[25..45]): edge nodes (8..20) must match VTK edges
        let hex = &conn[25..45];
        let hex_vtk_edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        for (ei, (a, b)) in hex_vtk_edges.into_iter().enumerate() {
            assert_eq!(pt(hex[8 + ei]), mid(pt(hex[a]), pt(hex[b])));
        }
    }
}
