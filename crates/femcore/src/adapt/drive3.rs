//! The 3D adaptation driver: iterate split, collapse, flip and smooth passes until the mesh conforms to the metric field (the 3D
//! counterpart of `drive`, with the operators of `ops3`).

use super::drive::{AdaptReport, IterStats};
use super::field::MetricField;
use super::geom3::{FacetGeometry, Geometry3};
use super::metric::Sym;
use super::ops3::{
    all_edges_of, collapse_pass, edge_removal_pass, elen, flip_pass, smooth_pass, split_pass,
    surface_flip_pass_with_geom, tet_q, unresolved_frozen, AdaptOptions3,
};
use super::topo3::{TaggedTopo3, TopoOptions3, Work3};
use crate::adapt::work::SimplexMesh;

pub struct Adapted3 {
    pub mesh: SimplexMesh<3>,
    /// Metric at the vertices of `mesh`.
    pub metrics: Vec<Sym<3>>,
    pub report: AdaptReport,
}

/// Output of [`adapt3_with_tagged`]: the adapted mesh, per-vertex metrics, adaptation report,
/// and lossless [`TaggedTopo3`] face/crease/corner tags in the compacted vertex numbering.
pub struct AdaptedTagged3 {
    pub adapted: Adapted3,
    pub tags: TaggedTopo3,
}

fn stats(w: &Work3, iter: usize, ops: [usize; 4]) -> IterStats {
    let edges = all_edges_of(w);
    let band: usize = crate::meshing::mis::par_map_chunks(&edges, 512, 512, |_, chunk| {
        chunk
            .iter()
            .filter(|e| {
                (std::f64::consts::FRAC_1_SQRT_2..=std::f64::consts::SQRT_2)
                    .contains(&elen(w, e[0], e[1]))
            })
            .count()
    })
    .into_iter()
    .sum();
    let chunk_stats = crate::meshing::mis::par_map_chunks(&w.tets, 512, 512, |base, chunk| {
        let mut qmin = f64::INFINITY;
        let mut qsum = 0.0f64;
        let mut nt = 0usize;
        for (i, tt) in chunk.iter().enumerate() {
            if w.talive[base + i] {
                let q = tet_q(w, tt);
                qmin = qmin.min(q);
                qsum += q;
                nt += 1;
            }
        }
        (qmin, qsum, nt)
    });
    let (mut qmin, mut qsum, mut nt) = (f64::INFINITY, 0.0, 0);
    for (cqmin, cqsum, cnt) in chunk_stats {
        qmin = qmin.min(cqmin);
        qsum += cqsum;
        nt += cnt;
    }
    let mut seen = vec![false; w.pts.len()];
    let mut n_vertices = 0usize;
    for (t, tt) in w.tets.iter().enumerate() {
        if w.talive[t] {
            for &v in tt {
                let idx = v as usize;
                if !seen[idx] {
                    seen[idx] = true;
                    n_vertices += 1;
                }
            }
        }
    }
    IterStats {
        iter,
        n_vertices,
        n_triangles: nt,
        splits: ops[0],
        collapses: ops[1],
        flips: ops[2],
        moves: ops[3],
        in_band: band as f64 / edges.len().max(1) as f64,
        q_min: qmin,
        q_mean: qsum / nt.max(1) as f64,
    }
}

/// Adapt `mesh` to `field` with the facet geometry of its own boundary and interfaces. `AdaptReport::iters[..].n_triangles` counts
/// tetrahedra here.
pub fn adapt3(
    mesh: &SimplexMesh<3>,
    field: &dyn MetricField<3>,
    topo: &TopoOptions3,
    opt: &AdaptOptions3,
) -> Result<Adapted3, String> {
    adapt3_with(mesh, field, topo, opt, FacetGeometry::from_work)
}

fn adapt3_run_loop<G: Geometry3>(
    w: &mut Work3,
    field: &dyn MetricField<3>,
    geom: &G,
    opt: &AdaptOptions3,
    report: &mut AdaptReport,
) -> Result<(), String> {
    // FEMMESH_CHECK=1 validates the working mesh after every pass and names the first one that breaks it
    let check = std::env::var_os("FEMMESH_CHECK").is_some();
    let verify = |w: &Work3, what: &str, iter: usize| -> Result<(), String> {
        if check {
            w.check()
                .map_err(|e| format!("after {what} in iteration {iter}: {e}"))?;
        }
        Ok(())
    };
    for iter in 0..opt.max_iter {
        crate::progress::check()?;
        w.compact_tets();
        let (mut ns, mut nc, mut nf, mut nm) = (0, 0, 0, 0);
        for _ in 0..30 {
            crate::progress::check()?;
            w.compact_tets();
            if opt
                .max_cells
                .is_some_and(|m| w.n_alive() >= m.saturating_mul(20))
            {
                report.capped = true;
                break;
            }
            let n = report.phases.time("split", || {
                split_pass(w, field, geom, opt, iter < opt.sample_iters)
            });
            verify(w, "split", iter)?;
            ns += n;
            if n == 0 {
                break;
            }
            nf += report.phases.time("flip", || flip_pass(w));
            verify(w, "flip after split", iter)?;
        }
        for _ in 0..10 {
            w.compact_tets();
            let n = report.phases.time("collapse", || collapse_pass(w, opt));
            verify(w, "collapse", iter)?;
            nc += n;
            if n as f64 <= opt.sweep_frac * w.n_alive() as f64 {
                break;
            }
        }
        for _ in 0..10 {
            w.compact_tets();
            let mut n = report.phases.time("flip", || flip_pass(w));
            verify(w, "flip", iter)?;
            if opt.edge_removal {
                n += report.phases.time("edge removal", || edge_removal_pass(w));
                verify(w, "edge removal", iter)?;
                n += report.phases.time("surface flip", || {
                    surface_flip_pass_with_geom(w, Some(geom))
                });
                verify(w, "surface flip", iter)?;
            }
            nf += n;
            if n as f64 <= opt.sweep_frac * w.n_alive() as f64 {
                break;
            }
        }
        for _ in 0..opt.smooth_sweeps {
            nm += report
                .phases
                .time("smooth", || smooth_pass(w, field, geom, opt));
            verify(w, "smooth", iter)?;
        }
        let st = stats(w, iter, [ns, nc, nf, nm]);
        let done = (ns + nc) as f64 <= opt.converge_frac * st.n_triangles as f64;
        if std::env::var_os("FEMMESH_VERBOSE").is_some() {
            eprintln!(
                "  iter {:2}: {:7} tets +{} -{} flips {} moves {} in-band {:.3} qmin {:.3}",
                st.iter,
                st.n_triangles,
                st.splits,
                st.collapses,
                st.flips,
                st.moves,
                st.in_band,
                st.q_min
            );
        }
        report.iters.push(st);
        if done {
            report.converged = true;
            break;
        }
        if report.capped
            || (iter >= 1
                && opt
                    .max_cells
                    .is_some_and(|m| report.iters.last().is_some_and(|s| s.n_triangles > m)))
        {
            report.capped = true;
            break;
        }
    }
    for _ in 0..opt.smooth_sweeps {
        report.phases.time("flip", || flip_pass(w));
        report
            .phases
            .time("smooth", || smooth_pass(w, field, geom, opt));
    }
    if std::env::var_os("FEMMESH_VERBOSE").is_some() {
        let (mut long, mut short) = ([0; 2], [0; 2]);
        for e in all_edges_of(w) {
            let l = elen(w, e[0], e[1]);
            let surf = (w.vclass[e[0] as usize] != super::topo3::VClass3::Interior) as usize
                + (w.vclass[e[1] as usize] != super::topo3::VClass3::Interior) as usize;
            let k = (surf > 0) as usize;
            if l > opt.lmax {
                long[k] += 1;
            } else if l < opt.lmin {
                short[k] += 1;
            }
        }
        eprintln!("  left: long [interior, touching surface] {long:?}, short {short:?}");
    }
    report.unresolved_frozen = unresolved_frozen(w, opt.lmax);
    w.check()
        .map_err(|e| format!("internal error after adaptation: {e}"))?;
    Ok(())
}

/// Adapt with a geometry built from the classified working mesh (for example a [`FacetGeometry`] with analytic projectors for curved
/// surfaces).
pub fn adapt3_with<G: Geometry3>(
    mesh: &SimplexMesh<3>,
    field: &dyn MetricField<3>,
    topo: &TopoOptions3,
    opt: &AdaptOptions3,
    make_geom: impl FnOnce(&Work3) -> G,
) -> Result<Adapted3, String> {
    let mut report = AdaptReport::default();
    let mut w = report
        .phases
        .time("classify", || Work3::from_mesh(mesh, field, topo))?;
    let geom = make_geom(&w);
    adapt3_run_loop(&mut w, field, &geom, opt, &mut report)?;
    let (out, metrics) = w.to_mesh();
    out.check_with_sheets(&topo.interior_sheet_labels)
        .map_err(|e| format!("adapted mesh invalid: {e}"))?;
    Ok(Adapted3 {
        mesh: out,
        metrics,
        report,
    })
}

/// Adapt a 3D mesh with explicit [`TaggedTopo3`] face/crease/corner tags (`Work3::from_tagged_mesh` -> `to_mesh_tagged`),
/// preserving logical `face_id`, `is_sheet`, `crease_id`, and `corner_verts` losslessly across adaptation.
pub fn adapt3_with_tagged<G: Geometry3>(
    mesh: &SimplexMesh<3>,
    field: &dyn MetricField<3>,
    tags: &TaggedTopo3,
    topo: &TopoOptions3,
    opt: &AdaptOptions3,
    make_geom: impl FnOnce(&Work3) -> G,
) -> Result<(Adapted3, TaggedTopo3), String> {
    let mut report = AdaptReport::default();
    let mut eff_tags = tags.clone();
    for &fl in &topo.frozen_labels {
        if !eff_tags.frozen_face_ids.contains(&fl) {
            eff_tags.frozen_face_ids.push(fl);
        }
    }
    for &fv in &topo.fixed_vertices {
        eff_tags.insert_corner(fv);
    }
    let mut w = report.phases.time("classify", || {
        Work3::from_tagged_mesh(mesh, field, &eff_tags)
    })?;
    let geom = make_geom(&w);
    adapt3_run_loop(&mut w, field, &geom, opt, &mut report)?;
    let (out, metrics, out_tags) = w.to_mesh_tagged();
    let mut sheet_labels = topo.interior_sheet_labels.clone();
    sheet_labels.extend(out_tags.sheet_labels());
    sheet_labels.sort_unstable();
    sheet_labels.dedup();
    out.check_with_sheets(&sheet_labels)
        .map_err(|e| format!("adapted tagged mesh invalid: {e}"))?;
    Ok((
        Adapted3 {
            mesh: out,
            metrics,
            report,
        },
        out_tags,
    ))
}
