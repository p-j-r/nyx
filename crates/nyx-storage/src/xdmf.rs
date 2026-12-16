// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Direct-path ParaView XDMF 3.0 companion XML generator eliminating HDF5 `/viz` hard links.

use crate::sweep::atomic_write_bytes;
use crate::{cell_order_text, link_name, MeshData, ModeHeader};
use anyhow::{bail, Result};
use std::path::{Path, PathBuf};

fn reject_xdmf_delimiters(label: &str, value: &str) -> Result<()> {
    if let Some(bad) = value.chars().find(|c| matches!(c, ':' | '\n' | '\r')) {
        bail!("invalid character {:?} in XDMF {} {:?}", bad, label, value);
    }
    Ok(())
}

/// Sanitizes a `nyx` field dataset name like `"00_|E|"` or `"03_Re Ex"` into its legacy `/viz` link name (`"_E_"`, `"Re_Ex"`).
pub fn viz_link_name(field_dataset_name: &str) -> String {
    let raw = match field_dataset_name.find('_') {
        Some(idx) if field_dataset_name[..idx].chars().all(|c| c.is_ascii_digit()) => &field_dataset_name[idx + 1..],
        _ => field_dataset_name,
    };
    raw.chars().map(|c| if c.is_ascii_alphanumeric() { c } else { '_' }).collect()
}

fn xml_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            _ => out.push(ch),
        }
    }
    out
}

/// Generates a ParaView-ready XDMF 3.0 companion XML referencing `<h5_filename>` datasets directly,
/// eliminating the need for `/viz` hard links (`SCHEMA_AND_XDMF_SPEC.md`).
///
/// Each entry in `field_datasets` is `(dataset_key, display_name, num_components)` where `num_components` is `1` (Scalar) or `3` (Vector).
///
/// Rejects `':'`, `'\n'`, and `'\r'` inside `h5_filename`, `physics`, and `ds_key` (`SEC-41`).
pub fn generate_direct_xdmf(
    h5_filename: &str,
    mesh: &MeshData,
    physics: &str,
    headers: &[ModeHeader],
    field_datasets: &[(String, String, usize)],
) -> Result<String> {
    reject_xdmf_delimiters("h5_filename", h5_filename)?;
    reject_xdmf_delimiters("physics", physics)?;
    for (ds_key, _, _) in field_datasets {
        reject_xdmf_delimiters("ds_key", ds_key)?;
    }

    let n_cells = mesh.n_cells();
    let n_verts = mesh.cells_shape[1];
    let n_pts = mesh.points_shape[0];
    let dim = mesh.points_shape[1];
    let geom_type = if dim == 2 { "XY" } else { "XYZ" };
    let h5_esc = xml_escape(h5_filename);
    let topo_esc = xml_escape(&mesh.cell_topology);
    let phys_esc = xml_escape(physics);
    let is_mixed = mesh.is_mixed();
    let mixed_topo_len = mesh.cell_types.len() + mesh.cells.len();

    let mut xml = String::with_capacity(8192);
    xml.push_str("<?xml version=\"1.0\"?>\n");
    xml.push_str("<Xdmf Version=\"3.0\">\n");
    xml.push_str("  <Domain>\n");

    // 1. Base mesh grid
    xml.push_str("    <Grid Name=\"mesh\" GridType=\"Uniform\">\n");
    if is_mixed {
        xml.push_str(&format!("      <Topology TopologyType=\"Mixed\" NumberOfElements=\"{}\">\n", n_cells));
        xml.push_str(&format!(
            "        <DataItem Dimensions=\"{}\" NumberType=\"UInt\" Precision=\"4\" Format=\"HDF\">{}:/mesh/xdmf_topology</DataItem>\n",
            mixed_topo_len, h5_esc
        ));
    } else {
        xml.push_str(&format!("      <Topology TopologyType=\"{}\" NumberOfElements=\"{}\">\n", topo_esc, n_cells));
        xml.push_str(&format!(
            "        <DataItem Dimensions=\"{} {}\" NumberType=\"UInt\" Precision=\"4\" Format=\"HDF\">{}:/mesh/cells</DataItem>\n",
            n_cells, n_verts, h5_esc
        ));
    }
    xml.push_str("      </Topology>\n");
    xml.push_str(&format!("      <Geometry GeometryType=\"{}\">\n", geom_type));
    xml.push_str(&format!(
        "        <DataItem Dimensions=\"{} {}\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">{}:/mesh/points</DataItem>\n",
        n_pts, dim, h5_esc
    ));
    xml.push_str("      </Geometry>\n");
    xml.push_str("      <Attribute Name=\"cell_labels\" AttributeType=\"Scalar\" Center=\"Cell\">\n");
    xml.push_str(&format!(
        "        <DataItem Dimensions=\"{}\" NumberType=\"Int\" Precision=\"4\" Format=\"HDF\">{}:/mesh/cell_labels</DataItem>\n",
        n_cells, h5_esc
    ));
    xml.push_str("      </Attribute>\n");
    xml.push_str("    </Grid>\n");

    // 2. Per-mode solution grids
    if !headers.is_empty() {
        xml.push_str(&format!(
            "    <Grid Name=\"{}\" GridType=\"Collection\" CollectionType=\"Temporal\">\n",
            phys_esc
        ));
        for h in headers {
            xml.push_str(&format!("      <Grid Name=\"mode_{}\" GridType=\"Uniform\">\n", h.mode_index));
            xml.push_str(&format!("        <Time Value=\"{:.16e}\"/>\n", h.eig_re));
            if is_mixed {
                xml.push_str(&format!("        <Topology TopologyType=\"Mixed\" NumberOfElements=\"{}\">\n", n_cells));
                xml.push_str(&format!(
                    "          <DataItem Dimensions=\"{}\" NumberType=\"UInt\" Precision=\"4\" Format=\"HDF\">{}:/mesh/xdmf_topology</DataItem>\n",
                    mixed_topo_len, h5_esc
                ));
            } else {
                xml.push_str(&format!(
                    "        <Topology TopologyType=\"{}\" NumberOfElements=\"{}\">\n",
                    topo_esc, n_cells
                ));
                xml.push_str(&format!(
                    "          <DataItem Dimensions=\"{} {}\" NumberType=\"UInt\" Precision=\"4\" Format=\"HDF\">{}:/mesh/cells</DataItem>\n",
                    n_cells, n_verts, h5_esc
                ));
            }
            xml.push_str("        </Topology>\n");
            xml.push_str(&format!("        <Geometry GeometryType=\"{}\">\n", geom_type));
            xml.push_str(&format!(
                "          <DataItem Dimensions=\"{} {}\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">{}:/mesh/points</DataItem>\n",
                n_pts, dim, h5_esc
            ));
            xml.push_str("        </Geometry>\n");

            for (ds_key, display_name, n_comp) in field_datasets {
                let (attr_type, dims) =
                    if *n_comp == 3 { ("Vector", format!("{} 3", n_pts)) } else { ("Scalar", format!("{}", n_pts)) };
                xml.push_str(&format!(
                    "        <Attribute Name=\"{}\" AttributeType=\"{}\" Center=\"Node\">\n",
                    xml_escape(display_name),
                    attr_type
                ));
                xml.push_str(&format!(
                    "          <DataItem Dimensions=\"{}\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">{}:/results/{}/solution_{}/fields/{}</DataItem>\n",
                    dims,
                    h5_esc,
                    phys_esc,
                    h.mode_index,
                    xml_escape(ds_key)
                ));
                xml.push_str("        </Attribute>\n");
            }
            xml.push_str("      </Grid>\n");
        }
        xml.push_str("    </Grid>\n");
    }

    xml.push_str("  </Domain>\n");
    xml.push_str("</Xdmf>\n");
    Ok(xml)
}

/// Atomically writes a direct-path ParaView `.xdmf` companion file to `xdmf_path`.
pub fn write_direct_xdmf(
    xdmf_path: &Path,
    h5_filename: &str,
    mesh: &MeshData,
    physics: &str,
    headers: &[ModeHeader],
    field_datasets: &[(String, String, usize)],
) -> Result<()> {
    let xml = generate_direct_xdmf(h5_filename, mesh, physics, headers, field_datasets)?;
    atomic_write_bytes(xdmf_path, xml.as_bytes())
}

const NYX_XDMF_NOTE: &str = "Index of a nyx results file, made for nyx and its tools only. Do not open it with ParaView, VisIt or another XDMF viewer: the cells of a quadratic mesh are listed in the cell node order of nyx (see CellNodeOrder), not in the order those programs assume, so they would draw them wrongly.";

/// Target viewer mode for XDMF 3.0 index generation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum XdmfTarget {
    /// Nyx-native node order referencing `/results/<physics>/{points,cells}` with `CellNodeOrder` info.
    NyxOnly,
    /// Straight-edge / ParaView P1 geometry referencing `/mesh/{points,cells}`.
    ParaViewStraight,
}

/// Lightweight nodal field descriptor for XDMF attribute blocks.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct XdmfFieldRef {
    pub name: String,
    pub components: Vec<String>,
}

/// Lightweight per-solution descriptor for XDMF grids.
#[derive(Clone, Debug, PartialEq)]
pub struct XdmfSolutionGrid {
    pub value: Option<f64>,
    pub fields: Vec<XdmfFieldRef>,
}

/// Lightweight per-physics descriptor for XDMF collections.
#[derive(Clone, Debug, PartialEq)]
pub struct XdmfPhysicsGrid {
    pub code: String,
    pub study: String,
    pub dim: usize,
    pub order: usize,
    pub n_cells: usize,
    pub n_dofs: usize,
    pub cell_nloc: usize,
    pub solutions: Vec<XdmfSolutionGrid>,
}

fn xml_escape_attr(s: &str) -> String {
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

fn results_topology(dim: usize, order: usize) -> &'static str {
    match (dim, order) {
        (2, 1) => "Triangle",
        (3, 1) => "Tetrahedron",
        (2, _) => "Triangle_6",
        (_, _) => "Tetrahedron_10",
    }
}

/// Generates an XDMF 3.0 companion XML string for `nyx-results` v4 files.
///
/// Omits external DTD declarations and rejects `':'`, `'\n'`, and `'\r'` inside `h5_filename`,
/// physics codes, and field dataset names (`SEC-41`).
pub fn generate_results_xdmf(
    h5_filename: &str,
    has_curved: bool,
    mesh_n_points: usize,
    mesh_n_cells: usize,
    mesh_dim: usize,
    physics: &[XdmfPhysicsGrid],
    target: XdmfTarget,
) -> Result<String> {
    generate_results_xdmf_mixed(h5_filename, has_curved, mesh_n_points, mesh_n_cells, mesh_dim, physics, target, None)
}

/// Generates an XDMF 3.0 companion XML string, emitting `TopologyType="Mixed"` referencing `:/mesh/xdmf_topology`
/// when `mixed_xdmf_topology_len` is `Some(len)` and `target == XdmfTarget::ParaViewStraight`.
#[allow(clippy::too_many_arguments)]
pub fn generate_results_xdmf_mixed(
    h5_filename: &str,
    has_curved: bool,
    mesh_n_points: usize,
    mesh_n_cells: usize,
    mesh_dim: usize,
    physics: &[XdmfPhysicsGrid],
    target: XdmfTarget,
    mixed_xdmf_topology_len: Option<usize>,
) -> Result<String> {
    reject_xdmf_delimiters("h5_filename", h5_filename)?;
    for p in physics {
        reject_xdmf_delimiters("physics", &p.code)?;
        for s in &p.solutions {
            for f in &s.fields {
                reject_xdmf_delimiters("field_name", &f.name)?;
            }
        }
    }

    let h5_esc = xml_escape_attr(h5_filename);
    let mut xml = String::with_capacity(8192);
    xml.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    xml.push_str("<Xdmf Version=\"3.0\">\n");
    xml.push_str(&format!("  <!--{}-->\n", NYX_XDMF_NOTE));
    xml.push_str("  <Domain>\n");
    xml.push_str(&format!("    <Information Name=\"Note\" Value=\"{}\"/>\n", xml_escape_attr(NYX_XDMF_NOTE)));
    if has_curved {
        xml.push_str("    <Information Name=\"CurvedEdgesIgnored\" Value=\"mesh contains curved mid-edge geometry nodes that XDMF linear/quadratic cell topology indexes without curved surface projection\"/>\n");
    }

    for p in physics {
        let ord = if p.order == 2 { 2 } else { 1 };
        let base = format!("/results/{}", link_name(&p.code));
        let (topo, n_cells, dims_str, n_pts, cells_path, pts_path, cell_order) = match target {
            XdmfTarget::NyxOnly => (
                results_topology(p.dim, ord),
                p.n_cells,
                format!("{} {}", p.n_cells, p.cell_nloc),
                p.n_dofs,
                format!("{base}/dof_cells"),
                format!("{base}/points"),
                cell_order_text(p.dim, ord),
            ),
            XdmfTarget::ParaViewStraight => match mixed_xdmf_topology_len {
                Some(tlen) => (
                    "Mixed",
                    mesh_n_cells,
                    tlen.to_string(),
                    mesh_n_points,
                    "/mesh/xdmf_topology".to_string(),
                    "/mesh/points".to_string(),
                    cell_order_text(mesh_dim, 1),
                ),
                None => (
                    results_topology(mesh_dim, 1),
                    mesh_n_cells,
                    format!("{mesh_n_cells} {}", mesh_dim + 1),
                    mesh_n_points,
                    "/mesh/cells".to_string(),
                    "/mesh/points".to_string(),
                    cell_order_text(mesh_dim, 1),
                ),
            },
        };
        reject_xdmf_delimiters("cells_path", &cells_path)?;
        reject_xdmf_delimiters("pts_path", &pts_path)?;
        let geom_type = if p.dim == 2 { "XY" } else { "XYZ" };
        let times_ok = p.solutions.len() > 1
            && p.study.contains("transient")
            && p.solutions.iter().all(|s| s.value.is_some())
            && p.solutions.windows(2).all(|w| w[1].value >= w[0].value);
        let collection = p.solutions.len() > 1;
        let pad = if collection { "      " } else { "    " };
        if collection {
            xml.push_str(&format!(
                "    <Grid Name=\"{}\" GridType=\"Collection\" CollectionType=\"Temporal\">\n",
                xml_escape_attr(&p.code)
            ));
        }
        for (k, s) in p.solutions.iter().enumerate() {
            xml.push_str(&format!(
                "{pad}<Grid Name=\"{}\" GridType=\"Uniform\">\n",
                xml_escape_attr(&format!("{}_solution_{k}", p.code))
            ));
            if collection {
                let tv = if times_ok { s.value.unwrap_or(k as f64) } else { k as f64 };
                xml.push_str(&format!("{pad}  <Time Value=\"{tv:e}\"/>\n"));
            }
            xml.push_str(&format!("{pad}  <Topology TopologyType=\"{topo}\" NumberOfElements=\"{n_cells}\">\n"));
            xml.push_str(&format!("{pad}    <Information Name=\"CellNodeOrder\" Value=\"{cell_order}\"/>\n"));
            xml.push_str(&format!(
                "{pad}    <DataItem Dimensions=\"{dims_str}\" NumberType=\"UInt\" Precision=\"4\" Format=\"HDF\">{h5_esc}:{}</DataItem>\n",
                xml_escape_attr(&cells_path)
            ));
            xml.push_str(&format!("{pad}  </Topology>\n"));
            xml.push_str(&format!("{pad}  <Geometry GeometryType=\"{geom_type}\">\n"));
            xml.push_str(&format!(
                "{pad}    <DataItem Dimensions=\"{n_pts} {}\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">{h5_esc}:{}</DataItem>\n",
                p.dim,
                xml_escape_attr(&pts_path)
            ));
            xml.push_str(&format!("{pad}  </Geometry>\n"));
            for (i, f) in s.fields.iter().enumerate() {
                let m = f.components.len();
                let attr_type = match m {
                    0 => "Scalar",
                    3 => "Vector",
                    _ => "Matrix",
                };
                xml.push_str(&format!(
                    "{pad}  <Attribute Name=\"{}\" AttributeType=\"{attr_type}\" Center=\"Node\">\n",
                    xml_escape_attr(&f.name)
                ));
                if m > 0 {
                    xml.push_str(&format!(
                        "{pad}    <Information Name=\"Components\" Value=\"{}\"/>\n",
                        xml_escape_attr(&f.components.join(" "))
                    ));
                }
                let dims = if m == 0 { n_pts.to_string() } else { format!("{n_pts} {m}") };
                let src = format!("{base}/solution_{k}/fields/{i:02}_{}", link_name(&f.name));
                reject_xdmf_delimiters("ds_key", &src)?;
                xml.push_str(&format!(
                    "{pad}    <DataItem Dimensions=\"{dims}\" NumberType=\"Float\" Precision=\"8\" Format=\"HDF\">{h5_esc}:{}</DataItem>\n",
                    xml_escape_attr(&src)
                ));
                xml.push_str(&format!("{pad}  </Attribute>\n"));
            }
            xml.push_str(&format!("{pad}</Grid>\n"));
        }
        if collection {
            xml.push_str("    </Grid>\n");
        }
    }
    xml.push_str("  </Domain>\n");
    xml.push_str("</Xdmf>\n");
    Ok(xml)
}

/// Atomically writes an XDMF 3.0 companion index next to `h5_path` (`<stem>.xdmf`).
pub fn write_results_xdmf(
    h5_path: &Path,
    has_curved: bool,
    mesh_n_points: usize,
    mesh_n_cells: usize,
    mesh_dim: usize,
    physics: &[XdmfPhysicsGrid],
    target: XdmfTarget,
) -> Result<PathBuf> {
    write_results_xdmf_mixed(h5_path, has_curved, mesh_n_points, mesh_n_cells, mesh_dim, physics, target, None)
}

/// Atomically writes an XDMF 3.0 companion index next to `h5_path` (`<stem>.xdmf`), emitting
/// `TopologyType="Mixed"` when `mixed_xdmf_topology_len` is `Some(len)` and `target == XdmfTarget::ParaViewStraight`.
#[allow(clippy::too_many_arguments)]
pub fn write_results_xdmf_mixed(
    h5_path: &Path,
    has_curved: bool,
    mesh_n_points: usize,
    mesh_n_cells: usize,
    mesh_dim: usize,
    physics: &[XdmfPhysicsGrid],
    target: XdmfTarget,
    mixed_xdmf_topology_len: Option<usize>,
) -> Result<PathBuf> {
    if mesh_n_cells == 0 || mesh_n_points == 0 {
        bail!("cannot write XDMF index for a results file with no saved mesh/fields");
    }
    let h5_filename = h5_path.file_name().and_then(|n| n.to_str()).ok_or_else(|| anyhow::anyhow!("bad file name"))?;
    let xml = generate_results_xdmf_mixed(
        h5_filename,
        has_curved,
        mesh_n_points,
        mesh_n_cells,
        mesh_dim,
        physics,
        target,
        mixed_xdmf_topology_len,
    )?;
    let out = h5_path.with_extension("xdmf");
    atomic_write_bytes(&out, xml.as_bytes())?;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dummy_mesh() -> MeshData {
        MeshData {
            cell_topology: "Triangle".into(),
            element_family: "Lagrange".into(),
            element_degree: 1,
            space_dimension: 2,
            cell_labels: vec![1],
            cells_shape: [1, 3],
            cells: vec![0, 1, 2],
            facet_labels: vec![1],
            facets_shape: [1, 2],
            facets: vec![0, 1],
            points_shape: [3, 2],
            points: vec![0.0, 0.0, 1.0, 0.0, 0.0, 1.0],
            edge_node_pairs: Vec::new(),
            edge_node_points: Vec::new(),
            qp_edge_pairs: Vec::new(),
            ..Default::default()
        }
    }

    #[test]
    fn direct_xdmf_omits_dtd_and_validates_delimiters() {
        let mesh = dummy_mesh();
        let headers = vec![ModeHeader { mode_index: 0, eig_re: 2.5, eig_im: 0.0, label: "m0".into() }];
        let fields = vec![("00_|E|".to_string(), "|E|".to_string(), 1usize)];

        let ok = generate_direct_xdmf("out.h5", &mesh, "ems", &headers, &fields).unwrap();
        assert!(ok.starts_with("<?xml version=\"1.0\"?>\n<Xdmf Version=\"3.0\">\n"));
        assert!(!ok.contains("<!DOCTYPE"));
        assert!(!ok.contains("Xdmf.dtd"));

        for bad_h5 in ["a:b.h5", "a\nb.h5", "a\rb.h5"] {
            assert!(generate_direct_xdmf(bad_h5, &mesh, "ems", &headers, &fields).is_err());
        }
        for bad_key in ["00:E", "00\nE", "00\rE"] {
            let bad_fields = vec![(bad_key.to_string(), "E".to_string(), 1usize)];
            assert!(generate_direct_xdmf("out.h5", &mesh, "ems", &headers, &bad_fields).is_err());
        }
        assert!(generate_direct_xdmf("out.h5", &mesh, "ems:bad", &headers, &fields).is_err());
    }

    #[test]
    fn results_xdmf_omits_dtd_and_validates_delimiters() {
        let grid = XdmfPhysicsGrid {
            code: "ems".into(),
            study: "modes".into(),
            dim: 2,
            order: 1,
            n_cells: 1,
            n_dofs: 3,
            cell_nloc: 3,
            solutions: vec![XdmfSolutionGrid {
                value: Some(2.5),
                fields: vec![XdmfFieldRef { name: "|E|".into(), components: vec![] }],
            }],
        };

        let ok =
            generate_results_xdmf("out.h5", false, 3, 1, 2, std::slice::from_ref(&grid), XdmfTarget::NyxOnly).unwrap();
        assert!(ok.starts_with("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n<Xdmf Version=\"3.0\">\n"));
        assert!(!ok.contains("<!DOCTYPE"));
        assert!(!ok.contains("Xdmf.dtd"));

        for bad_h5 in ["a:b.h5", "a\nb.h5", "a\rb.h5"] {
            assert!(generate_results_xdmf(bad_h5, false, 3, 1, 2, std::slice::from_ref(&grid), XdmfTarget::NyxOnly)
                .is_err());
        }
        for bad_code in ["ems:bad", "ems\nbad", "ems\rbad"] {
            let mut g = grid.clone();
            g.code = bad_code.into();
            assert!(generate_results_xdmf("out.h5", false, 3, 1, 2, &[g], XdmfTarget::NyxOnly).is_err());
        }
        for bad_field in ["E:bad", "E\nbad", "E\rbad"] {
            let mut g = grid.clone();
            g.solutions[0].fields[0].name = bad_field.into();
            assert!(generate_results_xdmf("out.h5", false, 3, 1, 2, &[g], XdmfTarget::NyxOnly).is_err());
        }
    }
}
