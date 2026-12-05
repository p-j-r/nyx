// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust HDF5 writers for packed 5D (`L2 Shuffle+LZF`, `L3 Contiguous`, `L1 Deflate-3`),
//! incremental mode-by-mode streaming (`File::open_rw` + `append_staged`), and legacy `nyx-results` v3.

use crate::reader::{attr_i64, attr_str, NyxV3Summary};
use crate::sweep::write_file_builder_atomic;
use crate::xdmf::viz_link_name;
use crate::{
    cell_order_text, cell_type_n_verts, link_name, FieldStorageLayout, MeshData, MeshView, ModeHeader,
    PackedComponentMeta, PhysicsResultView, ResultsFileRecord, ResultsFileView, ScalarView,
};
use anyhow::{anyhow, bail, Result};
use hdf5_pure::{
    make_f64_type, make_i32_type, make_u32_type, make_u8_type, AttrValue, DatasetBuilder, DeflateLevel, File,
    FileBuilder, GroupBuilder, MaxExtent,
};
use std::path::Path;

fn write_mesh_group(fb: &mut FileBuilder, mesh: &MeshData) -> Result<()> {
    if mesh.edge_node_pairs.len() != mesh.edge_node_points.len() {
        bail!(
            "MeshData curved edge mismatch: {} pairs vs {} points",
            mesh.edge_node_pairs.len(),
            mesh.edge_node_points.len()
        );
    }

    let expected_cells =
        mesh.cells_shape[0].checked_mul(mesh.cells_shape[1]).ok_or_else(|| anyhow!("mesh.cells_shape overflow"))?;
    if mesh.cells.len() != expected_cells {
        bail!("mesh.cells len {} != shape {:?} product {}", mesh.cells.len(), mesh.cells_shape, expected_cells);
    }

    let expected_facets =
        mesh.facets_shape[0].checked_mul(mesh.facets_shape[1]).ok_or_else(|| anyhow!("mesh.facets_shape overflow"))?;
    if mesh.facets.len() != expected_facets {
        bail!("mesh.facets len {} != shape {:?} product {}", mesh.facets.len(), mesh.facets_shape, expected_facets);
    }

    let expected_points =
        mesh.points_shape[0].checked_mul(mesh.points_shape[1]).ok_or_else(|| anyhow!("mesh.points_shape overflow"))?;
    if mesh.points.len() != expected_points {
        bail!("mesh.points len {} != shape {:?} product {}", mesh.points.len(), mesh.points_shape, expected_points);
    }

    let mut mg = fb.create_group("mesh");
    mg.set_attr("cell_topology", AttrValue::VarLenString(mesh.cell_topology.clone()));
    mg.set_attr("element_family", AttrValue::VarLenString(mesh.element_family.clone()));
    mg.set_attr("element_degree", AttrValue::I64(mesh.element_degree));
    mg.set_attr("space_dimension", AttrValue::I64(mesh.space_dimension));

    put_i32_1d(&mut mg, "cell_labels", &mesh.cell_labels);
    put_u32_2d(&mut mg, "cells", &mesh.cells, mesh.cells_shape);
    put_i32_1d(&mut mg, "facet_labels", &mesh.facet_labels);
    put_u32_2d(&mut mg, "facets", &mesh.facets, mesh.facets_shape);
    put_f64_2d(&mut mg, "points", &mesh.points, mesh.points_shape);

    if !mesh.edge_node_pairs.is_empty() {
        let n_curved = mesh.edge_node_pairs.len();
        let pairs_flat: Vec<u32> = mesh.edge_node_pairs.iter().flat_map(|p| p.iter().copied()).collect();
        let pts_flat: Vec<f64> = mesh.edge_node_points.iter().flat_map(|p| p.iter().copied()).collect();
        put_u32_2d(&mut mg, "edge_node_pairs", &pairs_flat, [n_curved, 2]);
        put_f64_2d(&mut mg, "edge_node_points", &pts_flat, [n_curved, 3]);
    }
    if !mesh.qp_edge_pairs.is_empty() {
        let qp_flat: Vec<u32> = mesh.qp_edge_pairs.iter().flat_map(|p| p.iter().copied()).collect();
        put_u32_2d(&mut mg, "qp_edge_pairs", &qp_flat, [mesh.qp_edge_pairs.len(), 2]);
    }

    fb.add_group(mg.finish());
    Ok(())
}

fn put_i32_1d(grp: &mut GroupBuilder, name: &str, data: &[i32]) {
    let ds = grp.create_dataset(name);
    if data.is_empty() {
        ds.with_dtype(make_i32_type()).with_shape(&[0]);
    } else {
        ds.with_i32_data(data).with_shape(&[data.len() as u64]);
        if data.len() >= 4096 {
            ds.with_chunks(&[data.len().min(32768) as u64]).with_shuffle().with_lzf();
        }
    }
}

fn put_u32_2d(grp: &mut GroupBuilder, name: &str, data: &[u32], shape: [usize; 2]) {
    let ds = grp.create_dataset(name);
    let r = shape[0] as u64;
    let c = shape[1] as u64;
    if data.is_empty() || r == 0 || c == 0 {
        ds.with_dtype(make_u32_type()).with_shape(&[r, c]);
    } else {
        ds.with_u32_data(data).with_shape(&[r, c]);
        if data.len() >= 4096 {
            let chunk_r = (32768 / shape[1].max(1)).max(1).min(shape[0]) as u64;
            ds.with_chunks(&[chunk_r, c]).with_shuffle().with_lzf();
        }
    }
}

fn put_f64_2d(grp: &mut GroupBuilder, name: &str, data: &[f64], shape: [usize; 2]) {
    let ds = grp.create_dataset(name);
    let r = shape[0] as u64;
    let c = shape[1] as u64;
    if data.is_empty() || r == 0 || c == 0 {
        ds.with_dtype(make_f64_type()).with_shape(&[r, c]);
    } else {
        ds.with_f64_data(data).with_shape(&[r, c]);
        if data.len() >= 4096 {
            let chunk_r = (32768 / shape[1].max(1)).max(1).min(shape[0]) as u64;
            ds.with_chunks(&[chunk_r, c]).with_shuffle().with_lzf();
        }
    }
}

/// Writes a complete `nyx-results` file with packed 5D `cell_fields_packed [M, C, N_c, N_v, 2]`,
/// `eigenvalues [M, 2]`, `cell_fields_meta` JSON, and optional curved mesh edges,
/// atomically replacing `target_path` via a randomized exclusive sibling staging file -> `std::fs::rename`.
#[allow(clippy::too_many_arguments)]
pub fn write_nyx_packed(
    target_path: &Path,
    project_json: &[u8],
    mesh: &MeshData,
    physics: &str,
    kind: &str,
    wavelength: Option<f64>,
    headers: &[ModeHeader],
    components: &[PackedComponentMeta],
    packed_cell_fields: &[f64],
    layout: FieldStorageLayout,
) -> Result<()> {
    let m = headers.len();
    let c = components.len();
    let n_c = mesh.cells_shape[0];
    let n_v = mesh.cells_shape[1];
    let expected_len = m
        .checked_mul(c)
        .and_then(|x| x.checked_mul(n_c))
        .and_then(|x| x.checked_mul(n_v))
        .and_then(|x| x.checked_mul(2))
        .ok_or_else(|| anyhow!("packed_cell_fields shape overflow"))?;
    if packed_cell_fields.len() != expected_len {
        bail!(
            "packed_cell_fields length {} != expected [M={}, C={}, N_c={}, N_v={}, 2] = {}",
            packed_cell_fields.len(),
            m,
            c,
            n_c,
            n_v,
            expected_len
        );
    }

    let mut fb = FileBuilder::new();
    fb.set_attr("format", AttrValue::VarLenString("nyx-results".into()));
    fb.set_attr("version", AttrValue::I32(4));
    fb.set_attr("writer", AttrValue::VarLenString("nyx".into()));
    fb.set_attr("processes", AttrValue::I64(1));
    fb.create_dataset("project").with_u8_data(project_json);

    write_mesh_group(&mut fb, mesh)?;

    let mut res = fb.create_group("results");
    let mut pg = res.create_group(physics);
    pg.set_attr("physics", AttrValue::VarLenString(physics.to_string()));
    pg.set_attr("n_solutions", AttrValue::I64(m as i64));
    pg.set_attr("kind", AttrValue::VarLenString(kind.to_string()));
    pg.set_attr("field_layout", AttrValue::VarLenString(layout.as_str().to_string()));
    if let Some(wl) = wavelength {
        pg.set_attr("wavelength", AttrValue::F64(wl));
    }

    let labels: Vec<&str> = headers.iter().map(|h| h.label.as_str()).collect();
    let labels_json = serde_json::to_string(&labels)?;
    pg.set_attr("mode_labels_json", AttrValue::VarLenString(labels_json));

    let meta_json = serde_json::to_vec(components)?;
    pg.create_dataset("cell_fields_meta").with_u8_data(&meta_json);

    let mut eig_flat = Vec::with_capacity(m * 2);
    for h in headers {
        eig_flat.push(h.eig_re);
        eig_flat.push(h.eig_im);
    }
    let ds_eig = pg.create_dataset("eigenvalues");
    if m == 0 {
        ds_eig.with_dtype(make_f64_type()).with_shape(&[0, 2]);
    } else {
        ds_eig.with_f64_data(&eig_flat).with_shape(&[m as u64, 2]);
    }

    let shape_5d = [m as u64, c as u64, n_c as u64, n_v as u64, 2];
    let ds_cf = pg.create_dataset("cell_fields_packed");
    if expected_len == 0 {
        ds_cf.with_dtype(make_f64_type()).with_shape(&shape_5d);
    } else {
        ds_cf.with_f64_data(packed_cell_fields).with_shape(&shape_5d);
        let chunk_5d = [1, c as u64, n_c as u64, n_v as u64, 2];
        match layout {
            FieldStorageLayout::L2ShuffleLzfPacked => {
                ds_cf.with_chunks(&chunk_5d).with_shuffle().with_lzf();
            }
            FieldStorageLayout::L1LegacyGzip3 => {
                ds_cf.with_chunks(&chunk_5d).with_shuffle().with_deflate(DeflateLevel::Three);
            }
            FieldStorageLayout::L3ContiguousPacked => {}
        }
    }

    res.add_group(pg.finish());
    fb.add_group(res.finish());

    write_file_builder_atomic(fb, target_path)?;
    Ok(())
}

/// Initializes a streaming `nyx-results` file (`n_solutions = 0`) with extensible chunked datasets
/// ready for incremental mode-by-mode appends via [`append_solved_mode_in_place`].
#[allow(clippy::too_many_arguments)]
pub fn init_nyx_packed_streaming(
    target_path: &Path,
    project_json: &[u8],
    mesh: &MeshData,
    physics: &str,
    kind: &str,
    wavelength: Option<f64>,
    components: &[PackedComponentMeta],
    layout: FieldStorageLayout,
) -> Result<()> {
    let c = components.len() as u64;
    let n_c = mesh.cells_shape[0] as u64;
    let n_v = mesh.cells_shape[1] as u64;
    let mode_elems = c
        .checked_mul(n_c)
        .and_then(|x| x.checked_mul(n_v))
        .and_then(|x| x.checked_mul(2))
        .ok_or_else(|| anyhow!("streaming mode_elems overflow"))?;

    let mut fb = FileBuilder::new();
    fb.set_attr("format", AttrValue::VarLenString("nyx-results".into()));
    fb.set_attr("version", AttrValue::I32(4));
    fb.set_attr("writer", AttrValue::VarLenString("nyx".into()));
    fb.set_attr("processes", AttrValue::I64(1));
    fb.create_dataset("project").with_u8_data(project_json);

    write_mesh_group(&mut fb, mesh)?;

    let mut res = fb.create_group("results");
    let mut pg = res.create_group(physics);
    pg.set_attr("physics", AttrValue::VarLenString(physics.to_string()));
    pg.set_attr("n_solutions", AttrValue::I64(0));
    pg.set_attr("kind", AttrValue::VarLenString(kind.to_string()));
    pg.set_attr("field_layout", AttrValue::VarLenString(layout.as_str().to_string()));
    pg.set_attr("mode_labels_json", AttrValue::VarLenString("[]".to_string()));
    if let Some(wl) = wavelength {
        pg.set_attr("wavelength", AttrValue::F64(wl));
    }

    let meta_json = serde_json::to_vec(components)?;
    pg.create_dataset("cell_fields_meta").with_u8_data(&meta_json);

    // `hdf5-pure 0.48.0` supports `append_staged` on rank-1 unlimited chunked datasets;
    // `@logical_shape_tail` records the trailing dimensions so `NyxReader` slices one mode chunk identically.
    pg.create_dataset("eigenvalues")
        .with_dtype(make_f64_type())
        .with_shape(&[0])
        .with_maxshape(&[MaxExtent::Unlimited])
        .with_chunks(&[2])
        .set_attr("logical_shape_tail", AttrValue::I64Array(vec![2]));

    let ds_cf = pg
        .create_dataset("cell_fields_packed")
        .with_dtype(make_f64_type())
        .with_shape(&[0])
        .with_maxshape(&[MaxExtent::Unlimited])
        .with_chunks(&[mode_elems.max(1)])
        .set_attr("logical_shape_tail", AttrValue::I64Array(vec![c as i64, n_c as i64, n_v as i64, 2]));

    match layout {
        FieldStorageLayout::L2ShuffleLzfPacked => {
            ds_cf.with_shuffle().with_lzf();
        }
        FieldStorageLayout::L1LegacyGzip3 => {
            ds_cf.with_shuffle().with_deflate(DeflateLevel::Three);
        }
        FieldStorageLayout::L3ContiguousPacked => {}
    }

    res.add_group(pg.finish());
    fb.add_group(res.finish());

    write_file_builder_atomic(fb, target_path)?;
    Ok(())
}

/// Appends one solved mode in place (`eigenvalues`, `cell_fields_packed`, `@n_solutions`, `@mode_labels_json`)
/// via `File::open_rw` + `append_staged` + `commit()`, without re-encoding previously written mode chunks.
pub fn append_solved_mode_in_place(
    path: &Path,
    physics: &str,
    header: &ModeHeader,
    one_mode_slice: &[f64],
) -> Result<()> {
    let phys_path = format!("results/{physics}");
    let eig_path = format!("{phys_path}/eigenvalues");
    let cf_path = format!("{phys_path}/cell_fields_packed");

    let session = File::open_rw(path)?;
    {
        let phys_grp = session.group(&phys_path)?;
        let pattrs = phys_grp.attrs()?;
        let cur_n = attr_i64(&pattrs, "n_solutions")?.max(0) as usize;
        let mut labels: Vec<String> =
            attr_str(&pattrs, "mode_labels_json").ok().and_then(|j| serde_json::from_str(&j).ok()).unwrap_or_default();
        while labels.len() < cur_n {
            labels.push(format!("mode_{}", labels.len()));
        }
        labels.push(header.label.clone());

        let mut ds_cf = session.dataset(&cf_path)?;
        let cf_attrs = ds_cf.attrs()?;
        let tail = cf_attrs
            .get("logical_shape_tail")
            .and_then(AttrValue::to_i64s)
            .ok_or_else(|| anyhow!("{} is not an extensible streaming dataset", cf_path))?;
        let expected_elems = tail
            .iter()
            .try_fold(1usize, |acc, &d| acc.checked_mul(d.max(0) as usize))
            .ok_or_else(|| anyhow!("logical_shape_tail overflow"))?;
        if one_mode_slice.len() != expected_elems {
            bail!(
                "append_solved_mode_in_place slice len {} != expected mode_elems {}",
                one_mode_slice.len(),
                expected_elems
            );
        }

        let mut ds_eig = session.dataset(&eig_path)?;
        ds_eig.append_staged(|b| {
            b.append_f64(&[header.eig_re, header.eig_im]);
        })?;
        if !one_mode_slice.is_empty() {
            ds_cf.append_staged(|b| {
                b.append_f64(one_mode_slice);
            })?;
        }

        phys_grp.set_attr("n_solutions", AttrValue::I64((cur_n + 1) as i64))?;
        phys_grp.set_attr("mode_labels_json", AttrValue::VarLenString(serde_json::to_string(&labels)?))?;
    }
    session.commit()?;
    drop(session);
    Ok(())
}

/// Writes a legacy `nyx-results` v3 file from [`NyxV3Summary`] (`Layout L1` per-solution `Deflate-3`)
/// atomically via a randomized exclusive sibling staging file -> `std::fs::rename`.
pub fn write_nyx_v3(summary: &NyxV3Summary, target_path: &Path) -> Result<()> {
    let mut fb = FileBuilder::new();
    fb.set_attr("format", AttrValue::VarLenString(summary.format.clone()));
    fb.set_attr("version", AttrValue::I64(summary.version));
    fb.set_attr("writer", AttrValue::VarLenString(summary.writer.clone()));
    fb.set_attr("processes", AttrValue::I64(summary.processes));

    fb.create_dataset("project").with_u8_data(&summary.project_bytes);

    let mut mesh_grp = fb.create_group("mesh");
    mesh_grp.create_dataset("cell_labels").with_i32_data(&summary.mesh_cell_labels);
    mesh_grp
        .create_dataset("cells")
        .with_u32_data(&summary.mesh_cells)
        .with_shape(&[summary.mesh_cells_shape[0] as u64, summary.mesh_cells_shape[1] as u64])
        .with_chunks(&[summary.mesh_cells_shape[0].max(1) as u64, summary.mesh_cells_shape[1].max(1) as u64])
        .with_deflate(DeflateLevel::Three);
    mesh_grp.create_dataset("facet_labels").with_i32_data(&summary.mesh_facet_labels);
    mesh_grp
        .create_dataset("facets")
        .with_u32_data(&summary.mesh_facets)
        .with_shape(&[summary.mesh_facets_shape[0] as u64, summary.mesh_facets_shape[1] as u64]);
    mesh_grp
        .create_dataset("points")
        .with_f64_data(&summary.mesh_points)
        .with_shape(&[summary.mesh_points_shape[0] as u64, summary.mesh_points_shape[1] as u64]);
    fb.add_group(mesh_grp.finish());

    let mut res_grp = fb.create_group("results");
    let mut phys_grp = res_grp.create_group(&summary.physics);
    phys_grp.set_attr("physics", AttrValue::VarLenString(summary.physics.clone()));
    phys_grp.set_attr("study", AttrValue::VarLenString(summary.study.clone()));
    phys_grp.set_attr("dim", AttrValue::I64(summary.dim));
    phys_grp.set_attr("dofs", AttrValue::I64(summary.dofs));
    phys_grp.set_attr("n_solutions", AttrValue::I64(summary.n_solutions));
    phys_grp.set_attr("order", AttrValue::I64(summary.order));
    phys_grp.set_attr("seconds", AttrValue::F64(summary.seconds));
    phys_grp.create_dataset("log").with_u8_data(&summary.log_bytes);
    phys_grp.create_dataset("scalars").with_u8_data(&summary.scalars_bytes);

    for (k, sol) in summary.solutions.iter().enumerate() {
        let mut sol_grp = phys_grp.create_group(&format!("solution_{k}"));
        sol_grp.set_attr("eig_re", AttrValue::F64(sol.eig_re));
        sol_grp.set_attr("eig_im", AttrValue::F64(sol.eig_im));
        sol_grp.set_attr("label", AttrValue::VarLenString(sol.label.clone()));

        let mut cf_grp = sol_grp.create_group("cell_fields");
        for (cf_key, (c_name, c_unit, c_nloc, re, im)) in &sol.cell_fields {
            let mut comp_grp = cf_grp.create_group(cf_key);
            comp_grp.set_attr("name", AttrValue::VarLenString(c_name.clone()));
            comp_grp.set_attr("unit", AttrValue::VarLenString(c_unit.clone()));
            comp_grp.set_attr("nloc", AttrValue::I64(*c_nloc));
            comp_grp
                .create_dataset("re")
                .with_f64_data(re)
                .with_chunks(&[re.len().max(1) as u64])
                .with_deflate(DeflateLevel::Three);
            comp_grp
                .create_dataset("im")
                .with_f64_data(im)
                .with_chunks(&[im.len().max(1) as u64])
                .with_deflate(DeflateLevel::Three);
            cf_grp.add_group(comp_grp.finish());
        }
        sol_grp.add_group(cf_grp.finish());

        let mut f_grp = sol_grp.create_group("fields");
        f_grp.set_attr("order", AttrValue::VarLenString(sol.fields_order_json.clone()));
        for (f_key, (f_name, f_unit, f_comp, data)) in &sol.fields {
            f_grp
                .create_dataset(f_key)
                .with_f64_data(data)
                .set_attr("name", AttrValue::VarLenString(f_name.clone()))
                .set_attr("unit", AttrValue::VarLenString(f_unit.clone()))
                .set_attr("components", AttrValue::VarLenString(f_comp.clone()));
        }
        sol_grp.add_group(f_grp.finish());
        phys_grp.add_group(sol_grp.finish());
    }
    res_grp.add_group(phys_grp.finish());
    fb.add_group(res_grp.finish());

    let mut viz_grp = fb.create_group("viz");
    let mut vphys_grp = viz_grp.create_group(&summary.physics);
    vphys_grp.set_attr("topology", AttrValue::VarLenString(summary.viz_topology.clone()));
    vphys_grp
        .create_dataset("cells")
        .with_u32_data(&summary.viz_cells)
        .with_shape(&[summary.viz_cells_shape[0] as u64, summary.viz_cells_shape[1] as u64])
        .with_chunks(&[summary.viz_cells_shape[0].max(1) as u64, summary.viz_cells_shape[1].max(1) as u64])
        .with_deflate(DeflateLevel::Three);
    vphys_grp
        .create_dataset("points")
        .with_f64_data(&summary.viz_points)
        .with_shape(&[summary.viz_points_shape[0] as u64, summary.viz_points_shape[1] as u64])
        .with_chunks(&[summary.viz_points_shape[0].max(1) as u64, summary.viz_points_shape[1].max(1) as u64])
        .with_deflate(DeflateLevel::Three);

    for (k, sol) in summary.solutions.iter().enumerate() {
        let mut vsol_grp = vphys_grp.create_group(&format!("sol_{k}"));
        for (f_key, (_f_name, _f_unit, _f_comp, data)) in &sol.fields {
            let v_key = viz_link_name(f_key);
            vsol_grp.create_dataset(&v_key).with_f64_data(data);
        }
        vphys_grp.add_group(vsol_grp.finish());
    }
    viz_grp.add_group(vphys_grp.finish());
    fb.add_group(viz_grp.finish());

    write_file_builder_atomic(fb, target_path)?;
    Ok(())
}

fn text_attr_checked(s: &str) -> Result<AttrValue> {
    if s.contains('\0') {
        bail!("text could not be stored (it contains a NUL character)");
    }
    Ok(AttrValue::VarLenString(s.to_string()))
}

fn v4_chunk_dims(rows: usize, cols: usize) -> Vec<u64> {
    match 32768usize.checked_div(cols) {
        None => vec![rows.min(32768) as u64],
        Some(q) => vec![rows.min(q.max(1)) as u64, cols as u64],
    }
}

fn apply_v4_numeric_filter(ds: &mut DatasetBuilder, len: usize, rows: usize, cols: usize, layout: FieldStorageLayout) {
    if rows == 0 {
        return;
    }
    match layout {
        FieldStorageLayout::L1LegacyGzip3 if len >= 4096 => {
            let chunks = v4_chunk_dims(rows, cols);
            ds.with_chunks(&chunks).with_deflate(DeflateLevel::Three);
        }
        FieldStorageLayout::L2ShuffleLzfPacked if len >= 128 => {
            let chunks = v4_chunk_dims(rows, cols);
            ds.with_chunks(&chunks).with_shuffle().with_lzf();
        }
        _ => {}
    }
}

fn fill_v4_f64<'a>(
    ds: &'a mut DatasetBuilder,
    data: &[f64],
    cols: usize,
    layout: FieldStorageLayout,
) -> &'a mut DatasetBuilder {
    if data.is_empty() {
        ds.with_dtype(make_f64_type());
        if cols == 0 {
            ds.with_shape(&[0]);
        } else {
            ds.with_shape(&[0, cols as u64]);
        }
        return ds;
    }
    let rows = data.len().checked_div(cols).unwrap_or(data.len());
    ds.with_f64_data(data);
    if cols == 0 {
        ds.with_shape(&[rows as u64]);
    } else {
        ds.with_shape(&[rows as u64, cols as u64]);
    }
    apply_v4_numeric_filter(ds, data.len(), rows, cols, layout);
    ds
}

fn fill_v4_u32<'a>(
    ds: &'a mut DatasetBuilder,
    data: &[u32],
    cols: usize,
    layout: FieldStorageLayout,
) -> &'a mut DatasetBuilder {
    if data.is_empty() {
        ds.with_dtype(make_u32_type());
        if cols == 0 {
            ds.with_shape(&[0]);
        } else {
            ds.with_shape(&[0, cols as u64]);
        }
        return ds;
    }
    let rows = data.len().checked_div(cols).unwrap_or(data.len());
    ds.with_u32_data(data);
    if cols == 0 {
        ds.with_shape(&[rows as u64]);
    } else {
        ds.with_shape(&[rows as u64, cols as u64]);
    }
    apply_v4_numeric_filter(ds, data.len(), rows, cols, layout);
    ds
}

fn fill_v4_i32<'a>(
    ds: &'a mut DatasetBuilder,
    data: &[i32],
    cols: usize,
    layout: FieldStorageLayout,
) -> &'a mut DatasetBuilder {
    if data.is_empty() {
        ds.with_dtype(make_i32_type());
        if cols == 0 {
            ds.with_shape(&[0]);
        } else {
            ds.with_shape(&[0, cols as u64]);
        }
        return ds;
    }
    let rows = data.len().checked_div(cols).unwrap_or(data.len());
    ds.with_i32_data(data);
    if cols == 0 {
        ds.with_shape(&[rows as u64]);
    } else {
        ds.with_shape(&[rows as u64, cols as u64]);
    }
    apply_v4_numeric_filter(ds, data.len(), rows, cols, layout);
    ds
}

fn fill_v4_u8<'a>(ds: &'a mut DatasetBuilder, data: &[u8], layout: FieldStorageLayout) -> &'a mut DatasetBuilder {
    if data.is_empty() {
        return ds.with_dtype(make_u8_type()).with_shape(&[0]);
    }
    ds.with_u8_data(data).with_shape(&[data.len() as u64]);
    if data.len() >= 4096 && layout != FieldStorageLayout::L3ContiguousPacked {
        ds.with_chunks(&[data.len().min(32768) as u64]).with_deflate(DeflateLevel::Three);
    }
    ds
}

fn packable_view_cell_fields(r: &PhysicsResultView<'_>, n_cells: usize) -> Option<(usize, Vec<PackedComponentMeta>)> {
    if r.solutions.is_empty() || n_cells == 0 {
        return None;
    }
    let first = &r.solutions[0].cell_fields;
    if first.is_empty() {
        return None;
    }
    let nloc = first[0].nloc;
    if nloc == 0 {
        return None;
    }
    let field_len = n_cells.checked_mul(nloc)?;
    let meta: Vec<PackedComponentMeta> = first
        .iter()
        .map(|f| PackedComponentMeta {
            name: f.name.to_string(),
            unit: f.unit.to_string(),
            nloc: f.nloc,
            has_im: !f.im.is_empty(),
            sample_order: f.sample_order,
        })
        .collect();
    for s in &r.solutions {
        if s.cell_fields.len() != meta.len() {
            return None;
        }
        for (f, m) in s.cell_fields.iter().zip(&meta) {
            if f.name != m.name
                || f.unit != m.unit
                || f.nloc != nloc
                || f.sample_order != m.sample_order
                || f.re.len() != field_len
            {
                return None;
            }
            if m.has_im {
                if f.im.len() != field_len {
                    return None;
                }
            } else if !f.im.is_empty() {
                return None;
            }
        }
    }
    Some((nloc, meta))
}

fn build_view_packed_cell_fields_le(
    r: &PhysicsResultView<'_>,
    meta: &[PackedComponentMeta],
    field_len: usize,
) -> (usize, u64, Vec<u8>) {
    let any_im = meta.iter().any(|m| m.has_im);
    let ri = if any_im { 2 } else { 1 };
    let total_elems = r.solutions.len() * meta.len() * field_len * ri;
    let mut raw = Vec::with_capacity(total_elems * 8);
    if any_im {
        for s in &r.solutions {
            for (f, m) in s.cell_fields.iter().zip(meta) {
                if m.has_im {
                    for (&re, &im) in f.re.iter().zip(f.im) {
                        raw.extend_from_slice(&re.to_le_bytes());
                        raw.extend_from_slice(&im.to_le_bytes());
                    }
                } else {
                    for &re in f.re {
                        raw.extend_from_slice(&re.to_le_bytes());
                        raw.extend_from_slice(&0.0_f64.to_le_bytes());
                    }
                }
            }
        }
    } else {
        for s in &r.solutions {
            for f in &s.cell_fields {
                for &re in f.re {
                    raw.extend_from_slice(&re.to_le_bytes());
                }
            }
        }
    }
    (ri, total_elems as u64, raw)
}

fn serialize_scalar_views(scalars: &[(&str, ScalarView<'_>)]) -> String {
    let items: Vec<serde_json::Value> = scalars
        .iter()
        .map(|(n, v)| match v {
            ScalarView::Num(x) => serde_json::json!([n, x]),
            ScalarView::Text(t) => serde_json::json!([n, t]),
        })
        .collect();
    serde_json::Value::Array(items).to_string()
}

fn write_v4_mesh_datasets(
    m: &mut GroupBuilder,
    mesh: &MeshView<'_>,
    d: usize,
    layout: FieldStorageLayout,
) -> Result<()> {
    if mesh.edge_node_pairs.len() != mesh.edge_node_points.len() {
        bail!(
            "MeshData curved edge mismatch: {} pairs vs {} points",
            mesh.edge_node_pairs.len(),
            mesh.edge_node_points.len()
        );
    }
    if mesh.quad_face_node_keys.len() != mesh.quad_face_node_points.len() {
        bail!(
            "MeshData quad face node mismatch: {} keys vs {} points",
            mesh.quad_face_node_keys.len(),
            mesh.quad_face_node_points.len()
        );
    }
    fill_v4_f64(m.create_dataset("points"), mesh.points, d, layout);
    if mesh.is_mixed() {
        let nc = mesh.cell_types.len();
        if mesh.cell_labels.len() != nc {
            bail!("mixed MeshView cell_labels len {} != cell_types len {nc}", mesh.cell_labels.len());
        }
        if mesh.cell_offsets.len() != nc + 1 {
            bail!("mixed MeshView cell_offsets len {} != {}", mesh.cell_offsets.len(), nc + 1);
        }
        if mesh.cell_offsets.first().copied() != Some(0) || mesh.cell_offsets[nc] as usize != mesh.cells.len() {
            bail!("mixed MeshView cell_offsets endpoints invalid for cells len {}", mesh.cells.len());
        }
        let mut xdmf_topo = Vec::with_capacity(nc + mesh.cells.len());
        for c in 0..nc {
            let ct = mesh.cell_types[c];
            let nv = cell_type_n_verts(ct)
                .ok_or_else(|| anyhow!("mixed MeshView cell {c} has unknown topology code {ct}"))?;
            let a = mesh.cell_offsets[c];
            let b = mesh.cell_offsets[c + 1];
            if b < a || (b - a) as usize != nv {
                bail!("mixed MeshView cell {c}: type {ct} expects {nv} vertices, got {}..{b}", a);
            }
            xdmf_topo.push(ct as u32);
            xdmf_topo.extend_from_slice(&mesh.cells[a as usize..b as usize]);
        }
        let nf = mesh.facet_labels.len();
        if mesh.facet_offsets.len() != nf + 1 {
            bail!("mixed MeshView facet_offsets len {} != {}", mesh.facet_offsets.len(), nf + 1);
        }
        if mesh.facet_offsets.first().copied() != Some(0) || mesh.facet_offsets[nf] as usize != mesh.facets.len() {
            bail!("mixed MeshView facet_offsets endpoints invalid for facets len {}", mesh.facets.len());
        }
        for f in 0..nf {
            if mesh.facet_offsets[f + 1] < mesh.facet_offsets[f] {
                bail!("mixed MeshView facet_offsets not monotonic at {f}");
            }
        }
        m.set_attr("cell_topology", text_attr_checked("Mixed")?);
        fill_v4_u8(m.create_dataset("cell_types"), mesh.cell_types, layout);
        fill_v4_u32(m.create_dataset("cell_offsets"), mesh.cell_offsets, 0, layout);
        fill_v4_u32(m.create_dataset("cell_vertices"), mesh.cells, 0, layout);
        fill_v4_i32(m.create_dataset("cell_labels"), mesh.cell_labels, 0, layout);
        fill_v4_u32(m.create_dataset("facet_offsets"), mesh.facet_offsets, 0, layout);
        fill_v4_u32(m.create_dataset("facet_vertices"), mesh.facets, 0, layout);
        fill_v4_i32(m.create_dataset("facet_labels"), mesh.facet_labels, 0, layout);
        fill_v4_u32(m.create_dataset("xdmf_topology"), &xdmf_topo, 0, layout);
    } else {
        fill_v4_u32(m.create_dataset("cells"), mesh.cells, d + 1, layout);
        fill_v4_i32(m.create_dataset("cell_labels"), mesh.cell_labels, 0, layout);
        fill_v4_u32(m.create_dataset("facets"), mesh.facets, d, layout);
        fill_v4_i32(m.create_dataset("facet_labels"), mesh.facet_labels, 0, layout);
    }
    if !mesh.edge_node_pairs.is_empty() {
        let pairs: Vec<u32> = mesh.edge_node_pairs.iter().flat_map(|e| *e).collect();
        let pos: Vec<f64> = mesh.edge_node_points.iter().flat_map(|e| *e).collect();
        fill_v4_u32(m.create_dataset("edge_node_pairs"), &pairs, 2, layout);
        fill_v4_f64(m.create_dataset("edge_node_points"), &pos, 3, layout);
    }
    if !mesh.qp_edge_pairs.is_empty() {
        let qp_pairs: Vec<u32> = mesh.qp_edge_pairs.iter().flat_map(|e| *e).collect();
        fill_v4_u32(m.create_dataset("qp_edge_pairs"), &qp_pairs, 2, layout);
    }
    if !mesh.quad_face_node_keys.is_empty() {
        let keys: Vec<u32> = mesh.quad_face_node_keys.iter().flat_map(|k| *k).collect();
        let pos: Vec<f64> = mesh.quad_face_node_points.iter().flat_map(|p| *p).collect();
        fill_v4_u32(m.create_dataset("quad_face_node_keys"), &keys, 4, layout);
        fill_v4_f64(m.create_dataset("quad_face_node_points"), &pos, 3, layout);
    }
    Ok(())
}

/// Writes a full `nyx-results` v4 HDF5 file (`I32(4)` version, `/project`, `/provenance`, `/mesh`, `/results`)
/// atomically via a temporary staging file + rename without timestamp attributes (0-byte-diff reproducibility).
pub fn write_results_v4(path: &Path, record: &ResultsFileRecord, layout: FieldStorageLayout) -> Result<()> {
    write_results_v4_view(path, &record.as_view(), layout)
}

/// Zero-copy borrowed counterpart of [`write_results_v4`] writing directly from caller slices with single-pass
/// LE cell-field packing (`DatasetBuilder::with_raw_data`).
pub fn write_results_v4_view(path: &Path, record: &ResultsFileView<'_>, layout: FieldStorageLayout) -> Result<()> {
    let mut fb = FileBuilder::new();
    let p = &record.provenance;
    fb.set_attr("writer", text_attr_checked(p.writer)?);
    fb.set_attr("processes", AttrValue::I64(p.processes));
    fb.set_attr("format", text_attr_checked("nyx-results")?);
    fb.set_attr("version", AttrValue::I32(4));
    fb.set_attr("nyx_version", text_attr_checked(p.nyx_version)?);
    fb.set_attr("git_commit", text_attr_checked(p.git_commit)?);
    fb.set_attr("rustc_version", text_attr_checked(p.rustc_version)?);
    fb.set_attr("nyx_threads", AttrValue::I64(p.nyx_threads));
    fb.set_attr("nyx_factor_threads", AttrValue::I64(p.nyx_factor_threads));

    if !record.fields_saved {
        fb.set_attr("fields_saved", AttrValue::I64(0));
        fb.set_attr("mesh_dim", AttrValue::I64(record.mesh_dim as i64));
        fb.set_attr("mesh_points", AttrValue::I64(record.mesh_points_count as i64));
        fb.set_attr("mesh_cells", AttrValue::I64(record.mesh_cells_count as i64));
    }

    fill_v4_u8(fb.create_dataset("project"), record.project_json.as_bytes(), layout);

    let mut prov = fb.create_group("provenance");
    let validated = if p.validated_json.is_empty() { b"{}".as_slice() } else { p.validated_json };
    let materials = if p.materials_json.is_empty() { b"{}".as_slice() } else { p.materials_json };
    fill_v4_u8(prov.create_dataset("validated_json"), validated, layout);
    fill_v4_u8(prov.create_dataset("materials_json"), materials, layout);
    fb.add_group(prov.finish());

    let d = record.mesh_dim;
    if record.fields_saved {
        let mut m = fb.create_group("mesh");
        write_v4_mesh_datasets(&mut m, &record.mesh, d, layout)?;
        fb.add_group(m.finish());
    }

    let mut root = fb.create_group("results");
    let n_cells = record.mesh_cells_count;
    for (code, r) in &record.results {
        let mut g = root.create_group(&link_name(code));
        g.set_attr("physics", text_attr_checked(code)?);
        g.set_attr("study", text_attr_checked(r.study)?);
        g.set_attr("order", AttrValue::I64(r.order as i64));
        g.set_attr("dim", AttrValue::I64(r.dim as i64));
        g.set_attr("dofs", AttrValue::I64(r.dofs as i64));
        g.set_attr("seconds", AttrValue::F64(r.seconds));
        g.set_attr("n_solutions", AttrValue::I64(r.solutions.len() as i64));
        if !record.fields_saved {
            g.set_attr("fields_saved", AttrValue::I64(0));
        }

        let ord = if r.field_sample_order.unwrap_or(r.order) == 2 { 2 } else { 1 };
        if record.fields_saved {
            fill_v4_f64(g.create_dataset("points"), r.dof_points, d, layout);
            fill_v4_u32(g.create_dataset("cells"), r.dof_cells, r.cell_nloc, layout);
            if let Some(pm) = &r.mesh {
                let pm_d = (pm.space_dimension as usize).max(1);
                let mut mg = g.create_group("mesh");
                write_v4_mesh_datasets(&mut mg, pm, pm_d, layout)?;
                g.add_group(mg.finish());
            }
        }
        g.set_attr("cell_order", text_attr_checked(cell_order_text(d, ord))?);

        let scalars_text = serialize_scalar_views(&r.scalars);
        fill_v4_u8(g.create_dataset("scalars"), scalars_text.as_bytes(), layout);
        if let Some(ms) = r.mode_scalars_json.filter(|b| !b.is_empty() && *b != b"[]") {
            fill_v4_u8(g.create_dataset("mode_scalars_json"), ms, layout);
        }
        if let Some(ext) = r.extensions_json.filter(|b| !b.is_empty() && *b != b"null") {
            fill_v4_u8(g.create_dataset("extensions_json"), ext, layout);
        }
        let log_text = serde_json::to_string(r.log)?;
        fill_v4_u8(g.create_dataset("log"), log_text.as_bytes(), layout);
        let diag_bytes = r.diagnostics_json.unwrap_or(b"null");
        fill_v4_u8(g.create_dataset("diagnostics_json"), diag_bytes, layout);
        let budget_bytes = r.error_budget_json.unwrap_or(b"null");
        fill_v4_u8(g.create_dataset("error_budget_json"), budget_bytes, layout);

        let m_sol = r.solutions.len();
        if m_sol == 0 {
            g.create_dataset("eigenvalues").with_dtype(make_f64_type()).with_shape(&[0, 2]);
        } else {
            let mut eig_flat = Vec::with_capacity(m_sol * 2);
            for s in &r.solutions {
                let [re, im] = s.eigenvalue.unwrap_or([s.value.unwrap_or(0.0), 0.0]);
                eig_flat.push(re);
                eig_flat.push(im);
            }
            fill_v4_f64(g.create_dataset("eigenvalues"), &eig_flat, 2, layout);
        }

        let packed_info = if record.fields_saved && layout != FieldStorageLayout::L1LegacyGzip3 {
            packable_view_cell_fields(r, n_cells)
        } else {
            None
        };
        let effective_layout =
            if !record.fields_saved || packed_info.is_some() || r.solutions.iter().all(|s| s.cell_fields.is_empty()) {
                layout
            } else {
                FieldStorageLayout::L1LegacyGzip3
            };
        g.set_attr("field_layout", text_attr_checked(effective_layout.as_str())?);

        if record.fields_saved {
            if let Some((nloc_cf, ref meta)) = packed_info {
                let field_len = n_cells * nloc_cf;
                let (ri, total_elems, packed_bytes) = build_view_packed_cell_fields_le(r, meta, field_len);
                let c_comp = meta.len() as u64;
                let ri_u64 = ri as u64;
                let ds_packed = g
                    .create_dataset("cell_fields_packed")
                    .with_raw_data(make_f64_type(), packed_bytes, total_elems)
                    .with_shape(&[m_sol as u64, c_comp, n_cells as u64, nloc_cf as u64, ri_u64]);
                if layout == FieldStorageLayout::L2ShuffleLzfPacked {
                    ds_packed
                        .with_chunks(&[1, c_comp, n_cells as u64, nloc_cf as u64, ri_u64])
                        .with_shuffle()
                        .with_lzf();
                }
                let meta_bytes = serde_json::to_vec(meta)?;
                fill_v4_u8(g.create_dataset("cell_fields_meta"), &meta_bytes, layout);
            }
        }

        for (k, s) in r.solutions.iter().enumerate() {
            let mut sg = g.create_group(&format!("solution_{k}"));
            sg.set_attr("label", text_attr_checked(s.label)?);
            if let Some(v) = s.value {
                sg.set_attr("value", AttrValue::F64(v));
            }
            if let Some([re, im]) = s.eigenvalue {
                sg.set_attr("eig_re", AttrValue::F64(re));
                sg.set_attr("eig_im", AttrValue::F64(im));
            }

            if record.fields_saved {
                let mut fg = sg.create_group("fields");
                let order: Vec<&str> = s.fields.iter().map(|f| f.name).collect();
                fg.set_attr("order", text_attr_checked(&serde_json::to_string(&order)?)?);
                for (i, f) in s.fields.iter().enumerate() {
                    let comp_json = serde_json::to_string(f.components)?;
                    let ds =
                        fill_v4_f64(fg.create_dataset(&format!("{i:02}_{}", link_name(f.name))), f.values, 0, layout);
                    ds.set_attr("name", text_attr_checked(f.name)?)
                        .set_attr("unit", text_attr_checked(f.unit)?)
                        .set_attr("components", text_attr_checked(&comp_json)?);
                    if let Some(so) = f.sample_order {
                        ds.set_attr("sample_order", AttrValue::I64(so as i64));
                    }
                }
                sg.add_group(fg.finish());

                if packed_info.is_none() && !s.cell_fields.is_empty() {
                    let mut cg = sg.create_group("cell_fields");
                    for (i, f) in s.cell_fields.iter().enumerate() {
                        let mut fgp = cg.create_group(&format!("{i:02}_{}", link_name(f.name)));
                        fgp.set_attr("name", text_attr_checked(f.name)?);
                        fgp.set_attr("unit", text_attr_checked(f.unit)?);
                        fgp.set_attr("nloc", AttrValue::I64(f.nloc as i64));
                        if let Some(so) = f.sample_order {
                            fgp.set_attr("sample_order", AttrValue::I64(so as i64));
                        }
                        fill_v4_f64(fgp.create_dataset("re"), f.re, 0, FieldStorageLayout::L1LegacyGzip3);
                        if !f.im.is_empty() {
                            fill_v4_f64(fgp.create_dataset("im"), f.im, 0, FieldStorageLayout::L1LegacyGzip3);
                        }
                        cg.add_group(fgp.finish());
                    }
                    sg.add_group(cg.finish());
                }
            }

            g.add_group(sg.finish());
        }
        root.add_group(g.finish());
    }
    fb.add_group(root.finish());

    write_file_builder_atomic(fb, path)?;
    Ok(())
}
