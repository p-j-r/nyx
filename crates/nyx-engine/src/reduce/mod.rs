// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Whole-array operations on results (productivity plan N1, ADR 90): `field`, `field_op`, `integrate`, `extremum`, `probe`, `line_cut`,
//! `overlap` and `confinement` as engine commands. A script, the MCP server and the window's Results tab call these same commands.
//!
//! **Handles are values.** A handle is a small JSON tree, not an id the engine keeps: a leaf `{"field": "Ex", "physics": "ems", "solution": 0}`
//! (what `field` returns), a number, or `{"op": "mul", "args": [a, b]}` with the operations `add sub mul div neg abs abs2 re im conj sqrt pow`
//! (`pow` takes `"n"`, a whole number 1 to 16). A bare string stands for a leaf of the request's `physics` and `solution`. The tree is parsed
//! into `femcore::fieldexpr::Tree` and evaluated there, so a formula of N2 and a handle are one request with one evaluator. Because nothing is
//! kept, a handle cannot go stale in the engine; it is resolved against the stored results each time it is used, and the answer says whether
//! the result it read is `stale`.
//!
//! **What a leaf reads.** The un-averaged per-cell fields of a solution (`cell_fields`: `Ex`, `uz`, ..., complex when the solve is) when one has
//! the name; else a node-averaged field by its flat name (`T`, `V`, `|E|`; real, one value per dof). Both are Lagrange P1 or P2 interpolants
//! on the cells of the mesh the result was solved on (the result keeps that mesh, so a result is read on its own cells whatever the project's
//! mesh is now).
//!
//! **Fields of results on different meshes (ADR 135).** The first leaf of a request fixes the primary mesh. A leaf whose result was solved
//! on another mesh (a physics meshed on its own, `Project::mesh_by_physics`) is not refused: `femcore::transfer` samples it directly at the
//! degree-4 quadrature points of every primary cell (for `integrate`, `overlap` and `confinement`, exact for any polynomial of the source
//! order even when the primary mesh has a lower element order or coarser cells) and at the local nodes of every primary cell (for `extremum`,
//! `probe`, `line_cut` and boundary integrals), each point read only in source cells of the same canonical region as its primary cell so a
//! field that jumps at an interface is never smeared. A primary point whose region the other mesh does not have (an active-domain subset)
//! reads 0. The answer carries `cross_mesh_transfer: true` and `cross_mesh` with the snapped and missing quadrature-point counts.
//!
//! **Quadrature (the rule S5 must reproduce bit for bit).** Integrals use the degree-4 symmetric rule of `femcore::fem::quad_rule` (6 points
//! on a triangle, 14 on a tetrahedron), exact for the product of two P2 fields, so `|E|^2` of a P2 field is exact up to rounding; an
//! integrand of higher degree (a product of three fields, `sqrt`, a quotient) carries the quadrature error. At each point every leaf is the
//! interpolant `sum_a N_a(q) v_a` (a in local node order, starting from 0.0) and the tree is evaluated on those values. A cell adds
//! `vol * sum_q (w_q * f_q)`; cells are summed in blocks of `BLOCK` consecutive cell numbers in cell order and the blocks in block order, so the
//! sum has the same bits for any thread count. With `revolution` the integrand at each point is multiplied by `2 pi r` (r is mesh axis 0; the
//! mesh must be 2D); the default is the plane measure, and an answer says which was used.
//!
//! **Boundary integrals (N2b).** `integrate` with `boundary` sums over the faces of a named boundary instead of the cells: the facet rule of
//! `fem::facet_rule` (3-point Gauss on an edge, the degree-4 triangle rule on a face) at points mapped into the barycentric coordinates of the
//! cell each face is read in, `measure * sum_q (w_q f_q)` per face, in blocks of `BLOCK` faces in face order. A face next to two cells (an
//! interface) is read in the cell of the region `side`; the normal `nx ny nz` points out of that cell. See ADR 90, N2b.
//!
//! **Maxima** are taken over the values at the nodes of the cells (the vertices, and the edge midpoints of a P2 mesh), not over the interpolant:
//! the true maximum of a P2 field between nodes can be larger. A node shared by cells has one value per cell (the fields are not averaged);
//! all of them count. **Points** (`probe`, `line_cut`) are in mesh axes (a 2D mesh: x then z of the wafer; 3D: x, y, z); a point outside the
//! mesh gives `inside: false` and a null value, not an error; a point on the face between cells is read in the cell with the lowest number.

use crate::engine::Engine;
use femcore::fem_mixed::{cell_measure_mixed, lagrange_shape_into, LagrangeSpace, MixedLagrangeDofMap};
use femcore::fieldexpr::{Fun, Op, Tree, MAX_POWER};
use femcore::fields::mixed_lagrange_space_for_stride;
use femcore::formula::{self, Names};
use femcore::hp::dofmap::HpDofMap;
use femcore::linalg::csr::C;
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::FacetType;
use femcore::mesh::MixedDiscretisation;
use nyx_physics::eme_basis::EmeFieldEvaluator;
use nyx_physics::{Error, HpFieldSpace, HpModalData, HpModalSolution, LabelResolver, SolveResult};
use serde_json::{json, Value};
use std::sync::Arc;

use crate::meshing::MeshedModel;

type R = Result<Value, Error>;

/// Raw binary field or mesh array produced for out-of-band length-prefixed RPC transfers.
pub(crate) struct BinaryArray {
    pub bytes: Vec<u8>,
    pub dtype: &'static str,
    pub shape: Vec<usize>,
    pub meta: Value,
}

struct SampledPoints {
    re: Vec<f64>,
    im: Option<Vec<f64>>,
    inside: Vec<bool>,
    cells: Vec<Option<usize>>,
    cell_counts: Option<Vec<usize>>,
    complex: bool,
}

/// Evaluates `slice_grid` on a `ny x nx` plane before formatting as JSON or binary bytes.
pub(crate) struct SliceGridData {
    pub re: Vec<f64>,
    pub im: Option<Vec<f64>>,
    pub inside: Vec<bool>,
    pub nx: usize,
    pub ny: usize,
    pub u_coords: Vec<f64>,
    pub v_coords: Vec<f64>,
    pub origin: Vec<f64>,
    pub u: Vec<f64>,
    pub v: Vec<f64>,
    pub complex: bool,
    pub meta: Value,
}

/// Consecutive cells summed together before the blocks are added in order.
pub const BLOCK: usize = 2048;
/// Barycentric slack for "the point is inside the cell".
const INSIDE: f64 = 1e-10;
const MAX_DEPTH: usize = 64;
const MAX_POINTS: usize = 200_000;

/// What a leaf reads (N2): a field, a coordinate, a material value or the indicator of a region. All of them live on the mesh of one result.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum What {
    Field,
    /// a wafer coordinate, 0 x, 1 y, 2 z; `name` is its letter
    Coord(usize),
    /// the value of a property of the material of each cell, under the descriptor name in `name`, at the wavelength given (m), else the study's
    Material(Option<f64>),
    /// 1 in the cells of the region `name`, else 0
    Region,
    /// a component of the unit normal of a boundary facet (wafer axis 0 x, 1 y, 2 z); only in an `integrate` over a `boundary`
    Normal(usize),
}

/// One leaf of an expression: a named field of one solution of one physics (or, with `what`, a coordinate, a material value, a region).
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Spec {
    pub physics: String,
    pub solution: usize,
    pub name: String,
    pub what: What,
}

/// Where the arguments say a bare name comes from.
#[derive(Clone)]
pub(crate) struct Defaults {
    physics: Option<String>,
    solution: usize,
    /// Matched `(solution_index, time_s)` when `time` resolved against a transient/FDTD result.
    matched_time: Option<(usize, f64)>,
    /// `wavelength` of the request: where the materials are read for a dispersive model (m); None is the wavelength of the study
    wavelength: Option<f64>,
    /// the request integrates over a `boundary`, so `nx ny nz` mean something
    boundary: bool,
    /// the request evaluates over a batch of `solutions`, so bare field handles follow `solution`
    batch_solutions: bool,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum EmeFieldComp {
    Ex,
    Ey,
    Ez,
    Hx,
    Hy,
    Hz,
    MagE,
    MagH,
    ReEx,
    ReEy,
    ReEz,
    ReHx,
    ReHy,
    ReHz,
}

impl EmeFieldComp {
    fn from_name(name: &str) -> Option<(Self, bool, &'static str)> {
        match name {
            "Ex" => Some((Self::Ex, true, "a.u.")),
            "Ey" => Some((Self::Ey, true, "a.u.")),
            "Ez" => Some((Self::Ez, true, "a.u.")),
            "Hx" => Some((Self::Hx, true, "A/m")),
            "Hy" => Some((Self::Hy, true, "A/m")),
            "Hz" => Some((Self::Hz, true, "A/m")),
            "|E|" => Some((Self::MagE, false, "a.u.")),
            "|H|" => Some((Self::MagH, false, "A/m")),
            "Re Ex" => Some((Self::ReEx, false, "a.u.")),
            "Re Ey" => Some((Self::ReEy, false, "a.u.")),
            "Re Ez" => Some((Self::ReEz, false, "a.u.")),
            "Re Hx" => Some((Self::ReHx, false, "A/m")),
            "Re Hy" => Some((Self::ReHy, false, "A/m")),
            "Re Hz" => Some((Self::ReHz, false, "A/m")),
            _ => None,
        }
    }

    fn eval(self, e: [C; 3], h: [C; 3]) -> C {
        match self {
            Self::Ex => e[0],
            Self::Ey => e[1],
            Self::Ez => e[2],
            Self::Hx => h[0],
            Self::Hy => h[1],
            Self::Hz => h[2],
            Self::MagE => C::new((e[0].norm_sqr() + e[1].norm_sqr() + e[2].norm_sqr()).sqrt(), 0.0),
            Self::MagH => C::new((h[0].norm_sqr() + h[1].norm_sqr() + h[2].norm_sqr()).sqrt(), 0.0),
            Self::ReEx => C::new(e[0].re, 0.0),
            Self::ReEy => C::new(e[1].re, 0.0),
            Self::ReEz => C::new(e[2].re, 0.0),
            Self::ReHx => C::new(h[0].re, 0.0),
            Self::ReHy => C::new(h[1].re, 0.0),
            Self::ReHz => C::new(h[2].re, 0.0),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum HpModalPart {
    Comp(usize),
    ReComp(usize),
    ImComp(usize),
    Norm,
    EComp(usize),
    EReComp(usize),
    EImComp(usize),
    ENorm,
    HComp(usize),
    HReComp(usize),
    HImComp(usize),
    HNorm,
}

const HCURL_FIELD_NAMES: [&str; 20] = [
    "Ex", "Ey", "Ez", "|E|", "Re Ex", "Re Ey", "Re Ez", "Im Ex", "Im Ey", "Im Ez", "Hx", "Hy", "Hz", "|H|", "Re Hx",
    "Re Hy", "Re Hz", "Im Hx", "Im Hy", "Im Hz",
];

type MuInvMat = [[C; 3]; 3];
type MuInvTable = Arc<Vec<MuInvMat>>;
type SrcHpRef<'a> = (&'a HpModalSolution, &'a HpDofMap, Option<&'a [MuInvMat]>);

fn hp_modal_base_name(names: &[String]) -> Option<&str> {
    if names.len() == 1 {
        return Some(names[0].as_str());
    }
    let first = names.first()?;
    let base = first.strip_suffix(['x', 'y', 'z'])?;
    if base.is_empty() {
        return None;
    }
    names.iter().all(|n| n.strip_prefix(base).is_some_and(|s| matches!(s, "x" | "y" | "z"))).then_some(base)
}

fn hp_modal_part(hp_sol: &HpModalSolution, name: &str) -> Option<(HpModalPart, bool)> {
    let is_cx = !hp_sol.im.is_empty();
    if let Some(comp) = hp_sol.names.iter().position(|n| n == name) {
        return Some((HpModalPart::Comp(comp), is_cx));
    }
    if let Some(rest) = name.strip_prefix("Re ") {
        if let Some(comp) = hp_sol.names.iter().position(|n| n == rest) {
            return Some((HpModalPart::ReComp(comp), false));
        }
    }
    if let Some(rest) = name.strip_prefix("Im ") {
        if let Some(comp) = hp_sol.names.iter().position(|n| n == rest) {
            return Some((HpModalPart::ImComp(comp), false));
        }
    }
    if let Some(base) = hp_modal_base_name(&hp_sol.names) {
        if name.len() == base.len() + 2
            && name.starts_with('|')
            && name.ends_with('|')
            && &name[1..1 + base.len()] == base
        {
            return Some((HpModalPart::Norm, false));
        }
    }
    None
}

/// Returns `(part, is_complex, is_magnetic)` for an `HpFieldSpace::HCurl` field/component name.
fn hp_modal_hcurl_part(hp_sol: &HpModalSolution, name: &str) -> Option<(HpModalPart, bool, bool)> {
    let e_cx = !hp_sol.im.is_empty();
    match name {
        "Ex" => Some((HpModalPart::EComp(0), e_cx, false)),
        "Ey" => Some((HpModalPart::EComp(1), e_cx, false)),
        "Ez" => Some((HpModalPart::EComp(2), e_cx, false)),
        "|E|" => Some((HpModalPart::ENorm, false, false)),
        "Re Ex" => Some((HpModalPart::EReComp(0), false, false)),
        "Re Ey" => Some((HpModalPart::EReComp(1), false, false)),
        "Re Ez" => Some((HpModalPart::EReComp(2), false, false)),
        "Im Ex" => Some((HpModalPart::EImComp(0), false, false)),
        "Im Ey" => Some((HpModalPart::EImComp(1), false, false)),
        "Im Ez" => Some((HpModalPart::EImComp(2), false, false)),
        "Hx" => Some((HpModalPart::HComp(0), true, true)),
        "Hy" => Some((HpModalPart::HComp(1), true, true)),
        "Hz" => Some((HpModalPart::HComp(2), true, true)),
        "|H|" => Some((HpModalPart::HNorm, false, true)),
        "Re Hx" => Some((HpModalPart::HReComp(0), false, true)),
        "Re Hy" => Some((HpModalPart::HReComp(1), false, true)),
        "Re Hz" => Some((HpModalPart::HReComp(2), false, true)),
        "Im Hx" => Some((HpModalPart::HImComp(0), false, true)),
        "Im Hy" => Some((HpModalPart::HImComp(1), false, true)),
        "Im Hz" => Some((HpModalPart::HImComp(2), false, true)),
        _ => None,
    }
}

fn hp_modal_freq_hz(res: &SolveResult, sol_idx: usize) -> Option<f64> {
    let sol = res.solutions.get(sol_idx)?;
    sol.value.or_else(|| sol.eigenvalue.map(|e| e[0])).filter(|f| f.is_finite() && *f > 0.0)
}

fn hp_modal_valid(res: &SolveResult, sol_idx: usize) -> Option<(&HpModalData, &HpModalSolution)> {
    let hp = HpModalData::of(res)?;
    let valid_space = match hp.space {
        HpFieldSpace::H1 => hp.n_comp > 0,
        HpFieldSpace::HCurl => hp.n_comp == 1,
    };
    if !valid_space {
        return None;
    }
    let hp_sol = hp.solutions.get(sol_idx)?;
    if hp_sol.names.len() != hp.n_comp {
        return None;
    }
    Some((hp, hp_sol))
}

fn hp_dof_map_order(hp: &HpModalData, dm: &HpDofMap) -> usize {
    dm.spec.cell_orders.iter().copied().fold(hp.order, u8::max).max(1) as usize
}

enum Kind {
    /// index into `Solution::cell_fields`
    Cell(usize),
    /// full-coefficient arbitrary-order `H¹` or `H(curl)` modal vector stored on `SolveExtensions::hp_modes`
    HpModal {
        dm_idx: usize,
        space: HpFieldSpace,
        n_comp: usize,
        order: usize,
        part: HpModalPart,
        h_prefactor: C,
        mu_inv_idx: Option<usize>,
    },
    /// analytically evaluated on an [`EmeFieldBasis`] without 3D volumetric cell fields
    EmeBasis(EmeFieldComp),
    /// the node-averaged values of the field, one per dof
    Dof(Vec<f64>),
    /// a wafer coordinate (0 x, 1 y, 2 z), interpolated from the coordinates of the nodes
    Coord(usize),
    /// one value per cell, the same at every point of the cell (a material value, a region indicator): not interpolated
    Const(Vec<f64>),
    /// a component of the normal of the facet being integrated (set per facet by the boundary integral, 0 elsewhere)
    Normal(usize),
    /// a field solved on another mesh, sampled directly at the degree-4 quadrature points (`quad_re[quad_offsets[c] + q]`)
    /// and at the padded local nodes (`node_re[c * nloc + a]`) of every cell of the primary mesh (ADR 135); `*_im` empty for a real field
    Transferred {
        quad_offsets: Vec<usize>,
        quad_re: Vec<f64>,
        quad_im: Vec<f64>,
        node_re: Vec<f64>,
        node_im: Vec<f64>,
        order: usize,
    },
}

struct Leaf {
    res: Arc<SolveResult>,
    sol: usize,
    kind: Kind,
    complex: bool,
    unit: String,
}

/// How the side of an interior boundary or sheet is chosen in `integrate`.
enum SideSpec {
    /// Domain label(s) of the region on one side of the interface/sheet.
    Domains(Vec<i32>),
    /// Signed wafer axis `(axis: 0=x, 1=y, 2=z, positive: true for +axis side, false for -axis side)`
    /// for a sheet embedded inside a single homogeneous region (`rb == ra`).
    Axis(usize, bool),
}

/// A face of a boundary: its shape, cyclic corner vertices, and the adjacent cell(s).
struct Face {
    ftype: FacetType,
    v: [u32; 4],
    cells: Vec<usize>,
}

/// The leaves of one request resolved against the stored results, and the mesh they live on.
pub(crate) struct Prep {
    leaves: Vec<Leaf>,
    model: Arc<MeshedModel>,
    mesh: Arc<MixedDiscretisation>,
    order: usize,
    space: LagrangeSpace,
    nloc: usize,
    dof_map: Option<MixedLagrangeDofMap>,
    hp_dof_maps: Vec<Arc<HpDofMap>>,
    hp_mu_inv: Vec<MuInvTable>,
    hp_max_geom_order: usize,
    physics: Vec<String>,
    /// some leaf was solved on another mesh and was transferred onto this one (ADR 135), with the nodes snapped to their region and the
    /// nodes whose region the other mesh does not have (read as 0)
    cross_mesh: Option<(usize, usize)>,
}

fn invalid<T>(text: impl Into<String>) -> Result<T, Error> {
    Err(Error::invalid(text))
}

fn slot(specs: &mut Vec<Spec>, s: Spec) -> usize {
    match specs.iter().position(|x| *x == s) {
        Some(i) => i,
        None => {
            specs.push(s);
            specs.len() - 1
        }
    }
}

fn same_mesh(a: &MixedDiscretisation, b: &MixedDiscretisation) -> bool {
    femcore::transfer::same_mixed_mesh(a, b)
}

/// A leaf computed on the mesh of its own result moved onto the primary mesh of the request (ADR 135): a field is sampled directly at the
/// degree-4 quadrature points and at the local nodes of every primary cell, a per-cell value at the centre of every primary cell, each
/// point read only in the source cells of the same canonical region as its primary cell (`femcore::transfer`). Coordinates and normals are
/// the same on any mesh and stay as they are.
#[allow(clippy::too_many_arguments)]
fn transfer_leaf(
    kind: Kind,
    sol: &nyx_physics::Solution,
    src_hp: Option<SrcHpRef<'_>>,
    src_model: &MeshedModel,
    src_mesh: &MixedDiscretisation,
    src_order: usize,
    src_space: LagrangeSpace,
    base_model: &MeshedModel,
    base_mesh: &MixedDiscretisation,
    base_space: LagrangeSpace,
    stats: &mut (usize, usize),
) -> Result<Kind, Error> {
    use femcore::transfer::{canonical_name, SourceField, SourceMesh, TransferIndex, TransferOptions};
    let err = |e: femcore::transfer::TransferError| Error::invalid(e.to_string());
    if matches!(kind, Kind::Coord(_) | Kind::Normal(_) | Kind::EmeBasis(_) | Kind::Transferred { .. }) {
        return Ok(kind);
    }
    let src_names = src_model.domain_name_map();
    let base_names = base_model.domain_name_map();
    let index = TransferIndex::new(SourceMesh::Mixed(src_mesh), &src_names, TransferOptions::default()).map_err(err)?;
    type EvalSample = (Vec<usize>, Vec<f64>, Vec<f64>);
    let mut both = |field: SourceField| -> Result<EvalSample, Error> {
        let q = index.sample_quadrature_mixed(&field, base_mesh, &base_names, 4).map_err(err)?;
        let n = index.sample_cell_nodes_mixed(&field, base_mesh, &base_names, base_space).map_err(err)?;
        stats.0 += q.sampled.snapped;
        stats.1 += q.sampled.missing;
        Ok((q.cell_offsets, q.sampled.values, n.values))
    };
    match kind {
        Kind::HpModal { space, n_comp, order, part, h_prefactor, .. } => {
            let (hp_sol, dm, mu_inv) =
                src_hp.ok_or_else(|| Error::invalid("source hp modal payload missing during cross-mesh transfer"))?;
            let q_rules = femcore::fem_mixed::quad_rules_mixed_table(4);
            let nloc_base = base_mesh.max_lagrange_nloc(base_space);
            let nc_base = base_mesh.n_cells();
            let mut quad_offsets = Vec::with_capacity(nc_base + 1);
            quad_offsets.push(0);
            let mut quad_re = Vec::new();
            let has_im = (!hp_sol.im.is_empty() && matches!(part, HpModalPart::Comp(_) | HpModalPart::EComp(_)))
                || matches!(part, HpModalPart::HComp(_));
            let mut quad_im = Vec::new();
            let mut node_re = vec![0.0; nc_base * nloc_base];
            let mut node_im = if has_im { vec![0.0; nc_base * nloc_base] } else { Vec::new() };
            let mut hp_sc = eval::HpEvalScratch::default();
            let (mut sn, mut sdn) = (Vec::with_capacity(27), Vec::with_capacity(27));
            let dim = base_mesh.dim;
            for c in 0..nc_base {
                let ct = base_mesh.cell_type(c);
                let dom_name = canonical_name(&base_names, base_mesh.cell_labels[c]);
                let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(base_mesh, c);
                let rule = &q_rules[ct.code() as usize];
                for pt in &rule.pts {
                    let x = iso.eval_into(pt, &mut sn, &mut sdn).x;
                    let val = match index.locate(&x[..dim], Some(dom_name.as_str())) {
                        Some(hit) => {
                            if hit.snapped {
                                stats.0 += 1;
                            }
                            eval::eval_hp_modal_at(
                                src_mesh,
                                dm,
                                0,
                                space,
                                hp_sol,
                                n_comp,
                                part,
                                h_prefactor,
                                mu_inv,
                                hit.cell,
                                [hit.coords[0], hit.coords[1], hit.coords[2]],
                                &mut hp_sc,
                            )
                        }
                        None => {
                            stats.1 += 1;
                            C::new(0.0, 0.0)
                        }
                    };
                    quad_re.push(val.re);
                    if has_im {
                        quad_im.push(val.im);
                    }
                }
                quad_offsets.push(quad_re.len());
                let refs = femcore::fem_mixed::lagrange_ref_nodes(ct, base_space);
                for (a, xi) in refs.iter().enumerate() {
                    let x = iso.eval_into(xi, &mut sn, &mut sdn).x;
                    if let Some(hit) = index.locate(&x[..dim], Some(dom_name.as_str())) {
                        let val = eval::eval_hp_modal_at(
                            src_mesh,
                            dm,
                            0,
                            space,
                            hp_sol,
                            n_comp,
                            part,
                            h_prefactor,
                            mu_inv,
                            hit.cell,
                            [hit.coords[0], hit.coords[1], hit.coords[2]],
                            &mut hp_sc,
                        );
                        node_re[c * nloc_base + a] = val.re;
                        if has_im {
                            node_im[c * nloc_base + a] = val.im;
                        }
                    }
                }
            }
            Ok(Kind::Transferred { quad_offsets, quad_re, quad_im, node_re, node_im, order })
        }
        Kind::Cell(i) => {
            let f = sol.cell_fields.get(i).ok_or_else(|| Error::invalid("a cell field of the result is missing"))?;
            let (quad_offsets, quad_re, node_re) =
                both(SourceField::MixedCell { space: src_space, nloc: f.nloc, values: &f.re })?;
            let (quad_im, node_im) = if f.im.is_empty() {
                (vec![], vec![])
            } else {
                let (_, qi, ni) = both(SourceField::MixedCell { space: src_space, nloc: f.nloc, values: &f.im })?;
                (qi, ni)
            };
            Ok(Kind::Transferred { quad_offsets, quad_re, quad_im, node_re, node_im, order: src_order })
        }
        Kind::Dof(vals) => {
            let src_dm = MixedLagrangeDofMap::new(src_mesh, src_space);
            let (quad_offsets, quad_re, node_re) =
                both(SourceField::MixedNodal { dofs: &src_dm, space: src_space, values: &vals, ncomp: 1 })?;
            Ok(Kind::Transferred { quad_offsets, quad_re, quad_im: vec![], node_re, node_im: vec![], order: src_order })
        }
        Kind::Const(v) => {
            let d = base_mesh.dim;
            let mut points = Vec::with_capacity(base_mesh.n_cells() * d);
            let names: Vec<String> = base_mesh.cell_labels.iter().map(|&l| canonical_name(&base_names, l)).collect();
            for c in 0..base_mesh.n_cells() {
                let vs = base_mesh.cell(c);
                for k in 0..d {
                    points.push(vs.iter().map(|&x| base_mesh.point(x as usize)[k]).sum::<f64>() / vs.len() as f64);
                }
            }
            let domains: Vec<Option<&str>> = names.iter().map(|n| Some(n.as_str())).collect();
            let s = index.eval_at_points(&SourceField::PerCell { values: &v }, &points, &domains).map_err(err)?;
            stats.0 += s.snapped;
            stats.1 += s.missing;
            Ok(Kind::Const(s.values))
        }
        other => Ok(other),
    }
}

#[inline]
fn cell_vol_simplex(mesh: &MixedDiscretisation, c: usize) -> f64 {
    let v = mesh.cell(c);
    let x0 = mesh.point(v[0] as usize);
    if mesh.dim == 2 {
        let x1 = mesh.point(v[1] as usize);
        let x2 = mesh.point(v[2] as usize);
        let det = (x1[0] - x0[0]) * (x2[1] - x0[1]) - (x1[1] - x0[1]) * (x2[0] - x0[0]);
        det.abs() / 2.0
    } else {
        let x1 = mesh.point(v[1] as usize);
        let x2 = mesh.point(v[2] as usize);
        let x3 = mesh.point(v[3] as usize);
        let m0 = [x1[0] - x0[0], x1[1] - x0[1], x1[2] - x0[2]];
        let m1 = [x2[0] - x0[0], x2[1] - x0[1], x2[2] - x0[2]];
        let m2 = [x3[0] - x0[0], x3[1] - x0[1], x3[2] - x0[2]];
        let c00 = m1[1] * m2[2] - m1[2] * m2[1];
        let c01 = m1[2] * m2[0] - m1[0] * m2[2];
        let c02 = m1[0] * m2[1] - m1[1] * m2[0];
        let det = m0[0] * c00 + m0[1] * c01 + m0[2] * c02;
        det.abs() / 6.0
    }
}

#[allow(dead_code)]
#[inline]
fn cell_vol(mesh: &MixedDiscretisation, c: usize) -> f64 {
    if matches!(mesh.cell_type(c), CellType::Tri | CellType::Tet) && !mesh.cell_is_curved(c) {
        cell_vol_simplex(mesh, c)
    } else {
        cell_measure_mixed(mesh, c)
    }
}

fn interp(n: &[f64], loc: &[C]) -> C {
    let (mut re, mut im) = (0.0, 0.0);
    for a in 0..n.len() {
        re += n[a] * loc[a].re;
        im += n[a] * loc[a].im;
    }
    C::new(re, im)
}

mod dag;
mod eval;
mod extremum;
mod locator;
mod namer;

use dag::Region;
use extremum::{attach_quadrature_warnings, quadrature_warnings};
use locator::{locate, number_array, pair, Locator};
use namer::{tensor_component, BatchExpr, Namer, AXES};
impl Engine {
    fn defaults(&self, args: &Value) -> Result<Defaults, Error> {
        let physics = match args.get("physics") {
            None | Some(Value::Null) => {
                (self.results.len() == 1).then(|| self.results.keys().next().cloned()).flatten().or_else(|| {
                    (self.results.is_empty() && self.saved_results.len() == 1)
                        .then(|| self.saved_results.keys().next().cloned())
                        .flatten()
                })
            }
            Some(Value::String(s)) => Some(s.clone()),
            Some(o) => return invalid(format!("`physics` must be text, not {o}")),
        };
        let mut matched_time = None;
        let solution = if let Some(t_val) = args.get("time").filter(|v| !v.is_null()) {
            if args.get("solution").is_some_and(|v| !v.is_null()) || args.get("solutions").is_some_and(|v| !v.is_null())
            {
                return invalid("give `time` or `solution`/`solutions`, not both");
            }
            let target_t = t_val
                .as_f64()
                .filter(|v| v.is_finite())
                .ok_or_else(|| Error::invalid("`time` must be a finite number of seconds"))?;
            let phys = physics.as_deref().ok_or_else(|| {
                Error::invalid(format!(
                    "give `physics` with `time` (the results are: {})",
                    self.available_result_keys().join(", ")
                ))
            })?;
            let stored = self.require_stored_result(phys)?;
            if !(stored.result.study.contains("transient") || stored.result.study == "fdtd") {
                return invalid(format!(
                    "`time` requires a transient or FDTD result with stored time steps, not study '{}'",
                    stored.result.study
                ));
            }
            let mut best: Option<(usize, f64, f64)> = None;
            for (idx, sol) in stored.result.solutions.iter().enumerate() {
                if let Some(t) = sol.value.filter(|v| v.is_finite()) {
                    let diff = (t - target_t).abs();
                    if best.is_none_or(|(_, _, bd)| diff < bd) {
                        best = Some((idx, t, diff));
                    }
                }
            }
            let (best_idx, best_t, _) =
                best.ok_or_else(|| Error::invalid(format!("the result of '{phys}' has no time-stamped solutions")))?;
            matched_time = Some((best_idx, best_t));
            best_idx
        } else {
            match args.get("solution") {
                None | Some(Value::Null) => 0,
                Some(v) => {
                    v.as_u64().ok_or_else(|| Error::invalid("`solution` must be a non-negative integer (>= 0)"))?
                        as usize
                }
            }
        };
        let wavelength = match args.get("wavelength") {
            None | Some(Value::Null) => None,
            Some(v) => match v.as_f64() {
                Some(w) if w > 0.0 && w.is_finite() => Some(w),
                _ => return invalid("`wavelength` must be a positive number of metres"),
            },
        };
        let boundary = args.get("boundary").is_some_and(|v| !v.is_null());
        Ok(Defaults { physics, solution, matched_time, wavelength, boundary, batch_solutions: false })
    }

    /// Resolves `solutions` (`"all"` or `[0, 1, ...]`) or falls back to `vec![d.solution]`.
    /// Refuses if both `solution` and `solutions` are explicitly passed, or if `solutions` is empty / out-of-range.
    fn parse_solutions(&self, args: &Value, d: &Defaults) -> Result<(Vec<usize>, bool), Error> {
        let Some(sols_val) = args.get("solutions").filter(|v| !v.is_null()) else {
            return Ok((vec![d.solution], false));
        };
        if args.get("solution").is_some_and(|v| !v.is_null()) {
            return invalid("give `solution` or `solutions`, not both");
        }
        let physics = d.physics.as_deref().ok_or_else(|| {
            Error::invalid(format!(
                "give `physics` with `solutions` (the results are: {})",
                self.available_result_keys().join(", ")
            ))
        })?;
        let stored = self.require_stored_result(physics)?;
        let n_sol = stored.result.solutions.len();
        match sols_val {
            Value::String(s) if s == "all" => {
                if n_sol == 0 {
                    return invalid(format!("the result of '{physics}' has no solutions"));
                }
                Ok(((0..n_sol).collect(), true))
            }
            Value::Array(arr) => {
                if arr.is_empty() {
                    return invalid("`solutions` cannot be empty");
                }
                let mut out = Vec::with_capacity(arr.len());
                for v in arr {
                    let idx = v.as_u64().ok_or_else(|| {
                        Error::invalid(
                            "`solutions` must be \"all\" or a list of non-negative integer (>= 0) solution indices",
                        )
                    })? as usize;
                    if idx >= n_sol {
                        return invalid(format!("the result of '{physics}' has {n_sol} solutions; there is no {idx}"));
                    }
                    out.push(idx);
                }
                Ok((out, true))
            }
            _ => invalid("`solutions` must be \"all\" or a list of non-negative integer (>= 0) solution indices"),
        }
    }

    fn parse_expr(&self, v: &Value, d: &Defaults, specs: &mut Vec<Spec>, depth: usize) -> Result<Tree, Error> {
        if depth > MAX_DEPTH {
            return invalid("the expression is nested too deeply");
        }
        let leaf = |name: &str, physics: Option<&str>, solution: usize, specs: &mut Vec<Spec>| -> Result<Tree, Error> {
            let physics = physics.ok_or_else(|| {
                Error::invalid(format!(
                    "the field '{name}' needs a physics: give `physics` (the results are: {})",
                    self.available_result_keys().join(", ")
                ))
            })?;
            Ok(Tree::Leaf(slot(
                specs,
                Spec { physics: physics.to_string(), solution, name: name.to_string(), what: What::Field },
            )))
        };
        match v {
            Value::Number(n) => Ok(Tree::num(n.as_f64().ok_or_else(|| Error::invalid("a number is out of range"))?)),
            Value::String(s) => self.parse_text(s, d, specs),
            Value::Object(m) => {
                if let Some(f) = m.get("field") {
                    let name = f.as_str().ok_or_else(|| Error::invalid("`field` must be the name of a field"))?;
                    let physics = match m.get("physics") {
                        Some(Value::String(p)) => Some(p.as_str()),
                        _ => d.physics.as_deref(),
                    };
                    let solution = if d.batch_solutions {
                        d.solution
                    } else {
                        match m.get("solution") {
                            Some(s) => s
                                .as_u64()
                                .ok_or_else(|| Error::invalid("`solution` must be a non-negative integer (>= 0)"))?
                                as usize,
                            None => d.solution,
                        }
                    };
                    return leaf(name, physics, solution, specs);
                }
                if let Some(n) = m.get("num").or_else(|| m.get("const")) {
                    return match n {
                        Value::Number(x) => Ok(Tree::num(x.as_f64().unwrap_or(f64::NAN))),
                        Value::Array(a) if a.len() == 2 => match (a[0].as_f64(), a[1].as_f64()) {
                            (Some(re), Some(im)) => Ok(Tree::Num(C::new(re, im))),
                            _ => invalid("`num` pairs are [re, im] numbers"),
                        },
                        _ => invalid("`num` is a number or a pair [re, im]"),
                    };
                }
                if let Some(c) = m.get("coord") {
                    let axis = match c {
                        Value::String(s) => ["x", "y", "z"]
                            .iter()
                            .position(|a| a == s)
                            .ok_or_else(|| Error::invalid("`coord` must be \"x\", \"y\" or \"z\""))?,
                        Value::Number(n) => n
                            .as_u64()
                            .filter(|&a| a < 3)
                            .ok_or_else(|| Error::invalid("`coord` axis must be 0, 1 or 2"))?
                            as usize,
                        _ => return invalid("`coord` must be \"x\", \"y\" or \"z\""),
                    };
                    let physics = match m.get("physics").and_then(Value::as_str) {
                        Some(p) => p,
                        None => d.physics.as_deref().ok_or_else(|| Error::invalid("give `physics`"))?,
                    };
                    return Ok(Tree::Leaf(slot(
                        specs,
                        Spec {
                            physics: physics.to_string(),
                            solution: 0,
                            name: AXES[axis].to_string(),
                            what: What::Coord(axis),
                        },
                    )));
                }
                if let Some(n) = m.get("normal") {
                    if !d.boundary {
                        return invalid(
                            "`nx`, `ny` and `nz` are the normal of a boundary: they exist in `integrate` with `boundary`",
                        );
                    }
                    let axis = match n {
                        Value::String(s) => ["nx", "ny", "nz"]
                            .iter()
                            .position(|a| a == s)
                            .or_else(|| ["x", "y", "z"].iter().position(|a| a == s))
                            .ok_or_else(|| Error::invalid("`normal` must be \"nx\", \"ny\" or \"nz\""))?,
                        Value::Number(n) => n
                            .as_u64()
                            .filter(|&a| a < 3)
                            .ok_or_else(|| Error::invalid("`normal` axis must be 0, 1 or 2"))?
                            as usize,
                        _ => return invalid("`normal` must be \"nx\", \"ny\" or \"nz\""),
                    };
                    let physics = match m.get("physics").and_then(Value::as_str) {
                        Some(p) => p,
                        None => d.physics.as_deref().ok_or_else(|| Error::invalid("give `physics`"))?,
                    };
                    return Ok(Tree::Leaf(slot(
                        specs,
                        Spec {
                            physics: physics.to_string(),
                            solution: 0,
                            name: format!("n{}", AXES[axis]),
                            what: What::Normal(axis),
                        },
                    )));
                }
                if let Some(mat) = m.get("material").and_then(Value::as_str) {
                    let mut namer = Namer { engine: self, d, specs, missing: None, unknown: false };
                    return namer.material(mat).map_err(|e| namer.missing.take().unwrap_or_else(|| Error::invalid(e)));
                }
                if let Some(reg) = m.get("region").and_then(Value::as_str) {
                    let mut namer = Namer { engine: self, d, specs, missing: None, unknown: false };
                    return namer.region(reg).map_err(|e| namer.missing.take().unwrap_or_else(|| Error::invalid(e)));
                }
                let op = m
                    .get("op")
                    .and_then(Value::as_str)
                    .ok_or_else(|| Error::invalid("an expression object has `field`, `num` or `op`"))?;
                let args: &[Value] = m
                    .get("args")
                    .and_then(Value::as_array)
                    .map(Vec::as_slice)
                    .ok_or_else(|| Error::invalid(format!("the operation '{op}' needs `args`, a list")))?;
                let mut sub = Vec::with_capacity(args.len());
                for a in args {
                    sub.push(self.parse_expr(a, d, specs, depth + 1)?);
                }
                let one = |sub: Vec<Tree>| -> Result<Tree, Error> {
                    if sub.len() != 1 {
                        return invalid(format!("'{op}' takes one argument, not {}", sub.len()));
                    }
                    Ok(sub.into_iter().next().expect("one argument"))
                };
                let two = |sub: Vec<Tree>| -> Result<(Tree, Tree), Error> {
                    if sub.len() != 2 {
                        return invalid(format!("'{op}' takes two arguments, not {}", sub.len()));
                    }
                    let mut it = sub.into_iter();
                    Ok((it.next().expect("two arguments"), it.next().expect("two arguments")))
                };
                let fold = |op_: Op, sub: Vec<Tree>| -> Result<Tree, Error> {
                    if sub.len() < 2 {
                        return invalid(format!("'{op}' takes at least two arguments"));
                    }
                    let mut it = sub.into_iter();
                    let first = it.next().expect("an argument");
                    Ok(it.fold(first, |acc, t| Tree::Bin(op_, Box::new(acc), Box::new(t))))
                };
                match op {
                    "add" => fold(Op::Add, sub),
                    "mul" => fold(Op::Mul, sub),
                    "sub" | "div" => {
                        let (a, b) = two(sub)?;
                        Ok(Tree::Bin(if op == "sub" { Op::Sub } else { Op::Div }, Box::new(a), Box::new(b)))
                    }
                    "neg" => Ok(Tree::Neg(Box::new(one(sub)?))),
                    "abs" | "abs2" | "re" | "im" | "conj" | "sqrt" => {
                        let f = match op {
                            "abs" => Fun::Abs,
                            "abs2" => Fun::Abs2,
                            "re" => Fun::Re,
                            "im" => Fun::Im,
                            "conj" => Fun::Conj,
                            _ => Fun::Sqrt,
                        };
                        Ok(Tree::Call(f, Box::new(one(sub)?)))
                    }
                    "pow" => {
                        let n = m
                            .get("n")
                            .and_then(Value::as_u64)
                            .filter(|n| (1..=MAX_POWER as u64).contains(n))
                            .ok_or_else(|| {
                                Error::invalid(format!("`pow` needs `n`, a whole number from 1 to {MAX_POWER}"))
                            })?;
                        Ok(Tree::Pow(Box::new(one(sub)?), n as u32))
                    }
                    other => invalid(format!(
                        "no operation '{other}' (they are: add, sub, mul, div, neg, abs, abs2, re, im, conj, sqrt, pow)"
                    )),
                }
            }
            other => invalid(format!("an expression is a field name, a number or an object, not {other}")),
        }
    }

    /// A string in an expression: the exact name of a field (`Ex`, `|E|`, `Re Ex`: what a bare string always meant), else a formula
    /// (`femcore::formula`, N2). A string that is not a formula either and reads like a name is reported as a missing field.
    fn parse_text(&self, text: &str, d: &Defaults, specs: &mut Vec<Spec>) -> Result<Tree, Error> {
        let plain = |s: &str| {
            !s.chars().any(|c| "+-*/^()<>=!,[]\"'`.:".contains(c)) && !s.contains(" and ") && !s.contains(" or ")
        };
        if let Some(p) = d.physics.as_deref() {
            let named = self.stored_result(p).is_some_and(|st| {
                st.result
                    .solutions
                    .get(d.solution)
                    .is_some_and(|sol| Self::field_names(&st.result, sol, d.solution).iter().any(|n| n == text))
            });
            if named {
                return Ok(Tree::Leaf(slot(
                    specs,
                    Spec { physics: p.to_string(), solution: d.solution, name: text.to_string(), what: What::Field },
                )));
            }
        }
        let mut namer = Namer { engine: self, d, specs, missing: None, unknown: false };
        match formula::parse(text, &mut namer) {
            Ok(t) => Ok(t),
            Err(e) => {
                if let Some(m) = namer.missing.take() {
                    return Err(m);
                }
                if namer.unknown && plain(text.trim()) {
                    // a name that is no field and no formula: say which fields there are, as a missing field always did
                    let physics = d.physics.as_deref().ok_or_else(|| {
                        Error::invalid(format!(
                            "the field '{text}' needs a physics: give `physics` (the results are: {})",
                            self.available_result_keys().join(", ")
                        ))
                    })?;
                    namer.specs.push(Spec {
                        physics: physics.to_string(),
                        solution: d.solution,
                        name: text.to_string(),
                        what: What::Field,
                    });
                    return Ok(Tree::Leaf(namer.specs.len() - 1));
                }
                Err(Error::invalid(format!("the formula '{text}' does not read: {e}")))
            }
        }
    }

    /// The value of a material property in each cell of the mesh a result was solved on: the problem's materials as the solver saw them
    /// (library or inline numbers, the optical model at the wavelength of the study), under the descriptor name (`eps_r`, `rho`, ...).
    /// A property that is a tensor in some material of the mesh is refused rather than read as its scalar default.
    fn material_values(
        &self,
        s: &Spec,
        wavelength: Option<f64>,
        model: &Arc<MeshedModel>,
        mesh: &MixedDiscretisation,
    ) -> Result<(Vec<f64>, String), Error> {
        let (stored, stashed_spec) = self.stored_result_with_spec(&s.physics).ok_or_else(|| {
            Error::invalid(format!(
                "there is no result for '{}' yet; solve first{}",
                s.physics,
                self.available_results_suffix()
            ))
        })?;
        let phys_id = stored.result.physics.as_str();
        let p = crate::physics_for(&self.registry, phys_id)?;
        let spec = stashed_spec.or_else(|| self.project.spec(phys_id)).ok_or_else(|| {
            Error::invalid(format!("the project has no problem for '{}', so its materials are not known", s.physics))
        })?;
        let props = p.properties();
        let component = tensor_component(&s.name);
        let base = component.map_or(s.name.as_str(), |(b, _, _)| b);
        let desc = props.iter().find(|d| d.name == base).ok_or_else(|| {
            Error::invalid(format!(
                "'{}' has no material property '{}' (it has: {})",
                s.physics,
                s.name,
                props.iter().map(|d| d.name.clone()).collect::<Vec<_>>().join(", ")
            ))
        })?;
        let mut ctx = nyx_physics::Ctx::new(model.as_ref());
        ctx.library = Some(self.library()?);
        ctx.wavelength = wavelength.or_else(|| crate::materials::study_wavelength(p, spec));
        let m = nyx_physics::decode::materials_by_label(spec, &ctx, &props)?;
        let kind = match base {
            "eps_r" => Some(femcore::props::TensorKind::Permittivity),
            "k" => Some(femcore::props::TensorKind::Conductivity),
            "alpha" => Some(femcore::props::TensorKind::Expansion),
            _ => None,
        };
        if let (Some((_, i, j)), Some(kind)) = (component, kind) {
            // the tensor the solver used, in wafer axes (x, y, z) with the crystal orientation applied; an isotropic material is `v I`
            let t = m.cell_tensor_labels(&mesh.cell_labels, kind, desc.default).map_err(Error::invalid)?;
            return Ok((t.iter().map(|c| c[i][j]).collect(), desc.unit.clone()));
        }
        let tensor = |a: &femcore::material::Anisotropy| match s.name.as_str() {
            "eps_r" => a.permittivity.is_some(),
            "k" => a.conductivity.is_some(),
            "alpha" => a.expansion.is_some(),
            _ => false,
        };
        if mesh.domain_labels().iter().any(|l| m.aniso.get(l).is_some_and(tensor)) {
            return invalid(format!(
                "'{n}' is a tensor in a material of this mesh (an anisotropic or rotated crystal): read its entries {n}_xx, {n}_yy, {n}_zz, {n}_xy, {n}_xz, {n}_yz (wafer axes)",
                n = s.name
            ));
        }
        let v = m.cell_values_labels(&mesh.cell_labels, &s.name, desc.default).map_err(Error::invalid)?;
        Ok((v, desc.unit.clone()))
    }

    /// Resolves per-cell inverse relative permeability tensors `mu_r^-1` (defaulting to identity when absent).
    fn resolve_mu_inv_cells(
        &self,
        physics_key: &str,
        model: &Arc<MeshedModel>,
        mesh: &MixedDiscretisation,
    ) -> Result<Option<MuInvTable>, Error> {
        let Some((stored, stashed_spec)) = self.stored_result_with_spec(physics_key) else {
            return Ok(None);
        };
        let phys_id = stored.result.physics.as_str();
        let Some(spec) = stashed_spec.or_else(|| self.project.spec(phys_id)) else {
            return Ok(None);
        };
        let Ok(p) = crate::physics_for(&self.registry, phys_id) else {
            return Ok(None);
        };
        let props = p.properties();
        let mut ctx = nyx_physics::Ctx::new(model.as_ref());
        ctx.library = Some(self.library()?);
        ctx.wavelength = crate::materials::study_wavelength(p, spec);
        let m = nyx_physics::decode::materials_by_label(spec, &ctx, &props)?;
        let has_tensor_mu = m.has_tensor(femcore::props::TensorKind::Permeability)
            || m.has_tensor(femcore::props::TensorKind::PermeabilityIm)
            || m.aniso.values().any(|a| a.mu_gyrotropy.is_some() || a.mu_gyrotropy_im.is_some());
        let cells = if has_tensor_mu {
            let tbl =
                m.domain_full_complex_permeability_inv_table(&mesh.cell_labels, Some(1.0)).map_err(Error::invalid)?;
            (0..mesh.n_cells()).map(|ci| *tbl.get_cell(&mesh.cell_labels, ci)).collect()
        } else {
            let mur = m.cell_values_labels(&mesh.cell_labels, "mu_r", Some(1.0)).map_err(Error::invalid)?;
            let mut out = Vec::with_capacity(mur.len());
            for mu in mur {
                if !mu.is_finite() || mu == 0.0 {
                    return invalid(format!("'{physics_key}' has invalid relative permeability mu_r = {mu}"));
                }
                let inv = 1.0 / mu;
                out.push([
                    [C::new(inv, 0.0), C::new(0.0, 0.0), C::new(0.0, 0.0)],
                    [C::new(0.0, 0.0), C::new(inv, 0.0), C::new(0.0, 0.0)],
                    [C::new(0.0, 0.0), C::new(0.0, 0.0), C::new(inv, 0.0)],
                ]);
            }
            out
        };
        Ok(Some(Arc::new(cells)))
    }

    /// The names a solution offers: its `HpModalData` names (`H¹` or `H(curl)`), cell fields, flat fields, and on-demand EME basis fields.
    fn field_names(res: &SolveResult, sol: &nyx_physics::Solution, sol_idx: usize) -> Vec<String> {
        let mut v: Vec<String> = sol.cell_fields.iter().map(|f| f.name.clone()).collect();
        for (n, _, _) in sol.flat_fields() {
            if !v.contains(&n) {
                v.push(n);
            }
        }
        if let Some((hp, hp_sol)) = hp_modal_valid(res, sol_idx) {
            if hp.space == HpFieldSpace::HCurl {
                for n in HCURL_FIELD_NAMES {
                    if !v.iter().any(|x| x == n) {
                        v.push(n.to_string());
                    }
                }
            } else {
                for n in &hp_sol.names {
                    if !v.contains(n) {
                        v.push(n.clone());
                    }
                }
                if let Some(base) = hp_modal_base_name(&hp_sol.names) {
                    let norm_name = format!("|{base}|");
                    if !v.contains(&norm_name) {
                        v.push(norm_name);
                    }
                }
                for n in &hp_sol.names {
                    let re_name = format!("Re {n}");
                    if !v.contains(&re_name) {
                        v.push(re_name);
                    }
                    if !hp_sol.im.is_empty() {
                        let im_name = format!("Im {n}");
                        if !v.contains(&im_name) {
                            v.push(im_name);
                        }
                    }
                }
            }
        }
        if sol_idx == 0
            && sol.cell_fields.is_empty()
            && res.extensions.as_ref().and_then(|e| e.eme_basis.as_ref()).is_some()
        {
            for n in
                ["Ex", "Ey", "Ez", "Hx", "Hy", "Hz", "|E|", "Re Ex", "Re Ey", "Re Ez", "|H|", "Re Hx", "Re Hy", "Re Hz"]
            {
                if !v.iter().any(|x| x == n) {
                    v.push(n.to_string());
                }
            }
        }
        v
    }

    /// Resolves the leaves against the stored results.
    pub(crate) fn prepare(&self, specs: &[Spec]) -> Result<Prep, Error> {
        let mut base: Option<(Arc<MeshedModel>, Arc<MixedDiscretisation>, usize, LagrangeSpace)> = None;
        let mut leaves = Vec::with_capacity(specs.len());
        let mut physics: Vec<String> = vec![];
        let mut hp_dof_maps: Vec<Arc<HpDofMap>> = vec![];
        let mut hp_dm_owners: Vec<(Arc<SolveResult>, usize)> = vec![];
        let mut hp_mu_inv: Vec<MuInvTable> = vec![];
        let mut hp_mu_owners: Vec<(String, Option<usize>)> = vec![];
        let mut cross = false;
        let mut stats = (0usize, 0usize);
        for s in specs {
            let stored = self.require_stored_result(&s.physics)?;
            if !physics.contains(&s.physics) {
                physics.push(s.physics.clone());
            }
            let res = &stored.result;
            let sol = res.solutions.get(s.solution).ok_or_else(|| {
                Error::invalid(format!(
                    "the result of '{}' has {} solutions; there is no {}",
                    s.physics,
                    res.solutions.len(),
                    s.solution
                ))
            })?;
            let mesh = stored.model.result_mixed_mesh(res);
            let order = res.field_sample_order();
            let infer_default_space = || -> LagrangeSpace {
                if let Some(cf) = sol.cell_fields.first() {
                    mixed_lagrange_space_for_stride(&mesh, order, cf.nloc)
                } else if order <= 1 {
                    LagrangeSpace::Order1
                } else {
                    LagrangeSpace::Order2Serendipity
                }
            };
            // the first leaf fixes the primary mesh; a leaf of a result solved on another mesh is transferred onto it (ADR 135)
            let foreign = match &base {
                Some((m, b, _, _)) => !Arc::ptr_eq(m, &stored.model) && !same_mesh(b, &mesh),
                None => false,
            };
            let mut foreign_hp: Option<(&HpModalSolution, Arc<HpDofMap>, Option<MuInvTable>)> = None;
            let (kind, space, complex, unit) = match &s.what {
                What::Coord(a) => (Kind::Coord(*a), infer_default_space(), false, "m".to_string()),
                What::Normal(a) => (Kind::Normal(*a), infer_default_space(), false, String::new()),
                What::Region => {
                    // a region indicator is read on the primary mesh directly
                    let (rmodel, rmesh) = match (&base, foreign) {
                        (Some((m, b, _, _)), true) => (m.clone(), b.clone()),
                        _ => (stored.model.clone(), mesh.clone()),
                    };
                    let labels = rmodel.domains(&s.name)?;
                    let v: Vec<f64> =
                        rmesh.cell_labels.iter().map(|l| if labels.contains(l) { 1.0 } else { 0.0 }).collect();
                    if !v.contains(&1.0) {
                        return invalid(format!("the region '{}' has no cells", s.name));
                    }
                    (Kind::Const(v), infer_default_space(), false, String::new())
                }
                What::Material(wavelength) => {
                    let (v, unit) = self.material_values(s, *wavelength, &stored.model, &mesh)?;
                    (Kind::Const(v), infer_default_space(), false, unit)
                }
                What::Field => {
                    let hp_hit = hp_modal_valid(res, s.solution).and_then(|(hp, hp_sol)| {
                        let (part, is_cx, is_mag) = match hp.space {
                            HpFieldSpace::H1 => {
                                let (p, cx) = hp_modal_part(hp_sol, &s.name)?;
                                (p, cx, false)
                            }
                            HpFieldSpace::HCurl => hp_modal_hcurl_part(hp_sol, &s.name)?,
                        };
                        Some((hp, hp_sol, part, is_cx, is_mag))
                    });
                    if let Some((hp, hp_sol, part, is_cx, is_mag)) = hp_hit {
                        let (h_prefactor, foreign_mu, mu_inv_idx) = if is_mag {
                            let freq_hz = hp_modal_freq_hz(res, s.solution).ok_or_else(|| {
                                let got = res
                                    .solutions
                                    .get(s.solution)
                                    .and_then(|x| x.value.or_else(|| x.eigenvalue.map(|e| e[0])));
                                Error::invalid(format!(
                                    "magnetic field '{}' of '{}' solution {} requires a positive eigenfrequency (got {got:?})",
                                    s.name, s.physics, s.solution
                                ))
                            })?;
                            let h_pre =
                                C::new(0.0, 1.0 / (2.0 * std::f64::consts::PI * freq_hz * femcore::optical::MU0));
                            if foreign {
                                (h_pre, self.resolve_mu_inv_cells(&s.physics, &stored.model, &mesh)?, None)
                            } else if let Some((_, idx_opt)) = hp_mu_owners.iter().find(|(k, _)| k == &s.physics) {
                                (h_pre, None, *idx_opt)
                            } else {
                                let idx_opt = self.resolve_mu_inv_cells(&s.physics, &stored.model, &mesh)?.map(|tbl| {
                                    let id = hp_mu_inv.len();
                                    hp_mu_inv.push(tbl);
                                    id
                                });
                                hp_mu_owners.push((s.physics.clone(), idx_opt));
                                (h_pre, None, idx_opt)
                            }
                        } else {
                            (C::new(0.0, 0.0), None, None)
                        };
                        let dm = if foreign {
                            Arc::new(hp.reconstruct_dof_map(&mesh))
                        } else if let Some((_, idx)) = hp_dm_owners.iter().find(|(r, _)| Arc::ptr_eq(r, res)) {
                            hp_dof_maps[*idx].clone()
                        } else {
                            let d = Arc::new(hp.reconstruct_dof_map(&mesh));
                            let idx = hp_dof_maps.len();
                            hp_dof_maps.push(d.clone());
                            hp_dm_owners.push((res.clone(), idx));
                            d
                        };
                        let expected_len = hp.n_comp * dm.n_dofs;
                        if hp_sol.re.len() != expected_len || (!hp_sol.im.is_empty() && hp_sol.im.len() != expected_len)
                        {
                            return invalid(format!(
                                "the hp modal field '{}' of '{}' does not fit its mesh ({} values for {} components x {} dofs)",
                                s.name,
                                s.physics,
                                hp_sol.re.len(),
                                hp.n_comp,
                                dm.n_dofs
                            ));
                        }
                        let hp_order = hp_dof_map_order(hp, &dm);
                        let dm_idx = if foreign {
                            foreign_hp = Some((hp_sol, dm, foreign_mu));
                            0
                        } else {
                            hp_dm_owners.iter().find(|(r, _)| Arc::ptr_eq(r, res)).expect("hp dof map cached").1
                        };
                        let unit = if is_mag { "A/m".to_string() } else { hp_sol.unit.clone() };
                        (
                            Kind::HpModal {
                                dm_idx,
                                space: hp.space,
                                n_comp: hp.n_comp,
                                order: hp_order,
                                part,
                                h_prefactor,
                                mu_inv_idx,
                            },
                            infer_default_space(),
                            is_cx,
                            unit,
                        )
                    } else if let Some(i) = sol.cell_fields.iter().position(|f| f.name == s.name) {
                        let f = &sol.cell_fields[i];
                        let sp = mixed_lagrange_space_for_stride(&mesh, order, f.nloc);
                        let nloc = mesh.max_lagrange_nloc(sp);
                        if f.nloc != nloc
                            || f.re.len() != mesh.n_cells() * nloc
                            || (!f.im.is_empty() && f.im.len() != f.re.len())
                        {
                            return invalid(format!(
                                "the field '{}' of '{}' does not fit its mesh ({} values for {} cells of {} nodes)",
                                s.name,
                                s.physics,
                                f.re.len(),
                                mesh.n_cells(),
                                nloc
                            ));
                        }
                        (Kind::Cell(i), sp, !f.im.is_empty(), f.unit.clone())
                    } else if let Some((_, unit, vals)) = sol.flat_fields().into_iter().find(|(n, _, _)| *n == s.name) {
                        let sp = if order <= 1 {
                            LagrangeSpace::Order1
                        } else {
                            let n_ser = MixedLagrangeDofMap::new(&mesh, LagrangeSpace::Order2Serendipity).n_dofs;
                            if vals.len() == n_ser {
                                LagrangeSpace::Order2Serendipity
                            } else {
                                LagrangeSpace::Order2Tensor
                            }
                        };
                        let nd = MixedLagrangeDofMap::new(&mesh, sp).n_dofs;
                        if vals.len() != nd {
                            return invalid(format!(
                                "the field '{}' of '{}' has {} values for {} dofs",
                                s.name,
                                s.physics,
                                vals.len(),
                                nd
                            ));
                        }
                        (Kind::Dof(vals), sp, false, unit)
                    } else if s.solution == 0 {
                        if let Some(basis) = res.extensions.as_ref().and_then(|e| e.eme_basis.as_ref()) {
                            if let Some((comp, is_cx, unit)) = EmeFieldComp::from_name(&s.name) {
                                let _ = EmeFieldEvaluator::new(basis)?;
                                (Kind::EmeBasis(comp), infer_default_space(), is_cx, unit.to_string())
                            } else {
                                return invalid(format!(
                                    "'{}' has no field '{}' in solution {} (the fields are: {})",
                                    s.physics,
                                    s.name,
                                    s.solution,
                                    Self::field_names(res, sol, s.solution).join(", ")
                                ));
                            }
                        } else {
                            return invalid(format!(
                                "'{}' has no field '{}' in solution {} (the fields are: {})",
                                s.physics,
                                s.name,
                                s.solution,
                                Self::field_names(res, sol, s.solution).join(", ")
                            ));
                        }
                    } else {
                        return invalid(format!(
                            "'{}' has no field '{}' in solution {} (the fields are: {})",
                            s.physics,
                            s.name,
                            s.solution,
                            Self::field_names(res, sol, s.solution).join(", ")
                        ));
                    }
                }
            };
            match &base {
                None => base = Some((stored.model.clone(), mesh, order, space)),
                Some((m, b, o, sp)) => {
                    if foreign {
                        let kind = if matches!(s.what, What::Region) {
                            kind
                        } else {
                            let src_hp_ref = foreign_hp
                                .as_ref()
                                .map(|(hs, dm, mu)| (*hs, dm.as_ref(), mu.as_deref().map(Vec::as_slice)));
                            transfer_leaf(
                                kind,
                                sol,
                                src_hp_ref,
                                &stored.model,
                                &mesh,
                                order,
                                space,
                                m,
                                b,
                                *sp,
                                &mut stats,
                            )?
                        };
                        cross = true;
                        leaves.push(Leaf { res: res.clone(), sol: s.solution, kind, complex, unit });
                        continue;
                    }
                    if *o != order || *sp != space {
                        return invalid(format!(
                            "'{}' is solved at order {order} and an earlier field at order {o}; an expression reads fields of one order",
                            s.physics
                        ));
                    }
                }
            }
            leaves.push(Leaf { res: res.clone(), sol: s.solution, kind, complex, unit });
        }
        let (model, mesh, order, space) = base.ok_or_else(|| Error::invalid("the expression reads no field"))?;
        let nloc = mesh.max_lagrange_nloc(space);
        let need_dof_map = leaves.iter().any(|l| matches!(l.kind, Kind::Dof(_)));
        let dof_map = need_dof_map.then(|| MixedLagrangeDofMap::new(&mesh, space));
        let hp_max_geom_order = if !hp_dof_maps.is_empty() {
            (0..mesh.n_cells())
                .map(|c| femcore::fem_mixed::IsoparametricCell::from_mesh(&mesh, c).geom_order())
                .max()
                .unwrap_or(1)
        } else {
            1
        };
        Ok(Prep {
            leaves,
            model,
            mesh,
            order,
            space,
            nloc,
            dof_map,
            hp_dof_maps,
            hp_mu_inv,
            hp_max_geom_order,
            physics,
            cross_mesh: cross.then_some(stats),
        })
    }

    /// Parses expressions that share one leaf table (each a handle, a name or a number), resolved against the stored results.
    pub(crate) fn expressions(&self, args: &Value, exprs: &[&Value]) -> Result<(Vec<Tree>, Prep), Error> {
        let d = self.defaults(args)?;
        self.expressions_for_solutions(&d, &[d.solution], false, exprs)
    }

    /// Parses `exprs` across `solutions` (`sol_idx` outer, `expr_idx` inner) against one deduplicated `Prep`.
    pub(crate) fn expressions_for_solutions(
        &self,
        d: &Defaults,
        solutions: &[usize],
        batch_solutions: bool,
        exprs: &[&Value],
    ) -> Result<(Vec<Tree>, Prep), Error> {
        fn can_remap(v: &Value, batch_solutions: bool) -> bool {
            match v {
                Value::Number(_) => true,
                Value::String(s) => !s.contains(':'),
                Value::Object(m) => {
                    if m.contains_key("field") {
                        return batch_solutions || !m.contains_key("solution");
                    }
                    if let Some(args) = m.get("args").and_then(Value::as_array) {
                        return args.iter().all(|a| can_remap(a, batch_solutions));
                    }
                    true
                }
                _ => false,
            }
        }
        fn remap_tree(t: &Tree, sol: usize, specs: &mut Vec<Spec>) -> Tree {
            match t {
                Tree::Num(z) => Tree::Num(*z),
                Tree::Leaf(i) => {
                    let mut s = specs[*i].clone();
                    if matches!(s.what, What::Field) {
                        s.solution = sol;
                    }
                    Tree::Leaf(slot(specs, s))
                }
                Tree::Neg(a) => Tree::Neg(Box::new(remap_tree(a, sol, specs))),
                Tree::Bin(op, a, b) => {
                    Tree::Bin(*op, Box::new(remap_tree(a, sol, specs)), Box::new(remap_tree(b, sol, specs)))
                }
                Tree::Call(f, a) => Tree::Call(*f, Box::new(remap_tree(a, sol, specs))),
                Tree::Call2(f, a, b) => {
                    Tree::Call2(*f, Box::new(remap_tree(a, sol, specs)), Box::new(remap_tree(b, sol, specs)))
                }
                Tree::Pow(a, n) => Tree::Pow(Box::new(remap_tree(a, sol, specs)), *n),
                Tree::Cmp(c, a, b) => {
                    Tree::Cmp(*c, Box::new(remap_tree(a, sol, specs)), Box::new(remap_tree(b, sol, specs)))
                }
                Tree::Where(c, a, b) => Tree::Where(
                    Box::new(remap_tree(c, sol, specs)),
                    Box::new(remap_tree(a, sol, specs)),
                    Box::new(remap_tree(b, sol, specs)),
                ),
            }
        }

        let mut specs = vec![];
        let mut trees = Vec::with_capacity(solutions.len() * exprs.len());
        let remappable = solutions.len() > 1 && exprs.iter().all(|e| can_remap(e, batch_solutions));
        if remappable {
            let sol0 = solutions[0];
            let mut d_sol = d.clone();
            d_sol.solution = sol0;
            d_sol.batch_solutions = batch_solutions;
            for e in exprs {
                trees.push(self.parse_expr(e, &d_sol, &mut specs, 0)?);
            }
            let n_exprs = exprs.len();
            for &sol in &solutions[1..] {
                for e_idx in 0..n_exprs {
                    let remapped = remap_tree(&trees[e_idx], sol, &mut specs);
                    trees.push(remapped);
                }
            }
        } else {
            for &sol in solutions {
                let mut d_sol = d.clone();
                d_sol.solution = sol;
                d_sol.batch_solutions = batch_solutions;
                for e in exprs {
                    trees.push(self.parse_expr(e, &d_sol, &mut specs, 0)?);
                }
            }
        }
        // an expression of numbers only (`1` for an area) still needs a mesh to integrate over: the one of the default result
        if specs.is_empty() {
            if let Some(p) = &d.physics {
                let sol = solutions.first().copied().unwrap_or(d.solution);
                specs.push(Spec { physics: p.clone(), solution: sol, name: "x".into(), what: What::Coord(0) });
            }
        }
        let prep = self.prepare(&specs)?;
        let flags = prep.complex_flags();
        let check_count = if remappable { exprs.len() } else { trees.len() };
        let n_exprs = exprs.len();
        for (idx, t) in trees.iter().take(check_count).enumerate() {
            let e = exprs[idx % n_exprs];
            t.check(&flags).map_err(|m| match e {
                Value::String(s) => Error::invalid(format!("the formula '{s}': {m}")),
                _ => Error::invalid(m),
            })?;
        }
        Ok((trees, prep))
    }

    fn one_expr(&self, args: &Value, key: &str) -> Result<(Tree, Prep), Error> {
        let e = args
            .get(key)
            .ok_or_else(|| Error::invalid(format!("`{key}` is required: a field name, a number or an expression")))?;
        let (mut t, p) = self.expressions(args, &[e])?;
        Ok((t.remove(0), p))
    }

    /// Adds the staleness of what an answer read, and whether a field was transferred from another mesh (ADR 135).
    fn decorate(&self, v: &mut Value, p: &Prep) {
        self.decorate_physics(v, &p.physics);
        if let Some((snapped, missing)) = p.cross_mesh {
            v["cross_mesh_transfer"] = json!(true);
            v["cross_mesh"] = json!({
                "primary_physics": p.physics.first(),
                "sampling": "direct degree-4 quadrature points of the primary mesh, read only in source cells of the same region",
                "snapped_points": snapped,
                "missing_points": missing,
                "snapped_nodes": snapped,
                "missing_nodes": missing,
            });
        }
    }

    fn decorate_physics(&self, v: &mut Value, physics: &[String]) {
        let stale = physics.iter().any(|k| self.is_stale(k));
        let age = physics
            .iter()
            .filter_map(|k| self.result_age(k))
            .fold(None, |m: Option<f64>, a| Some(m.map_or(a, |m| m.max(a))));
        v["physics"] = json!(physics);
        v["stale"] = json!(stale);
        v["age_s"] = json!(age);
        v["validated"] = self.validated_of(physics);
    }

    /// The names of the regions of the mesh a result was solved on (what the Results tab offers to reduce over).
    pub fn result_regions(&self, physics: &str) -> Vec<String> {
        self.stored_result(physics).map(|s| s.model.regions().into_iter().map(|(_, n)| n).collect()).unwrap_or_default()
    }
    // ------------------------------------------------------------------------------------------------------------- commands

    /// `field`: a handle to a field of a solution, with what it holds. A vector name (`E` when `Ex`, `Ez` exist) answers one handle per component.
    pub(crate) fn cmd_field(&self, args: &Value) -> R {
        let d = self.defaults(args)?;
        let name = args
            .get("name")
            .and_then(Value::as_str)
            .ok_or_else(|| Error::invalid("`name` is required: the field, e.g. \"Ex\""))?;
        let physics = d.physics.clone().ok_or_else(|| {
            Error::invalid(format!("give `physics` (the results are: {})", self.available_result_keys().join(", ")))
        })?;
        let handle = |n: &str| json!({ "field": n, "physics": physics, "solution": d.solution });
        let describe = |n: &str| -> Result<Value, Error> {
            let spec = Spec { physics: physics.clone(), solution: d.solution, name: n.to_string(), what: What::Field };
            let p = self.prepare(std::slice::from_ref(&spec))?;
            let l = &p.leaves[0];
            Ok(json!({
                "handle": handle(n), "name": n, "unit": l.unit, "complex": l.complex,
                "source": match l.kind {
                    Kind::Cell(_) => "cell",
                    Kind::HpModal { .. } => "hp_modal",
                    Kind::Dof(_) => "dof",
                    Kind::EmeBasis(_) => "eme_basis",
                    _ => "formula",
                },
                "order": match l.kind {
                    Kind::HpModal { order: ho, .. } => ho,
                    _ => p.order,
                },
                "cells": p.mesh.n_cells(), "nodes_per_cell": p.nloc,
            }))
        };
        let stored = self.require_stored_result(&physics)?;
        let sol = stored.result.solutions.get(d.solution).ok_or_else(|| {
            Error::invalid(format!(
                "the result has {} solutions; there is no {}",
                stored.result.solutions.len(),
                d.solution
            ))
        })?;
        let names = Self::field_names(&stored.result, sol, d.solution);
        let mut out = if names.iter().any(|n| n == name) {
            describe(name)?
        } else {
            let comps: Vec<(String, String)> = ["x", "y", "z"]
                .iter()
                .map(|c| (c.to_string(), format!("{name}{c}")))
                .filter(|(_, n)| names.iter().any(|f| f == n))
                .collect();
            if comps.len() < 2 {
                return invalid(format!(
                    "'{physics}' has no field '{name}' in solution {} (the fields are: {})",
                    d.solution,
                    names.join(", ")
                ));
            }
            let mut m = serde_json::Map::new();
            for (c, n) in &comps {
                m.insert(c.clone(), describe(n)?);
            }
            json!({ "name": name, "components": Value::Object(m) })
        };
        self.decorate_physics(&mut out, std::slice::from_ref(&physics));
        Ok(out)
    }

    /// `field_op`: arithmetic on handles. The operation is checked against the results (every leaf must resolve) and the handle comes back.
    pub(crate) fn cmd_field_op(&self, args: &Value) -> R {
        let op = args.get("op").cloned().ok_or_else(|| Error::invalid("`op` is required"))?;
        let list = args.get("args").cloned().ok_or_else(|| Error::invalid("`args` is required: the operands"))?;
        let mut e = json!({ "op": op, "args": list });
        if let Some(n) = args.get("n") {
            e["n"] = n.clone();
        }
        let (tree, prep) = self.expressions(args, &[&e])?;
        let flags: Vec<bool> = prep.leaves.iter().map(|l| l.complex).collect();
        let mut out = json!({ "handle": e, "complex": !tree[0].is_real_valued(&flags) });
        self.decorate(&mut out, &prep);
        Ok(out)
    }
}

// ------------------------------------------------------------------------------------------------------------- evaluation

impl Engine {
    fn revolution(args: &Value) -> bool {
        args.get("revolution").and_then(Value::as_bool).unwrap_or(false)
    }

    fn resolve_revolution(&self, args: &Value, p: &Prep) -> Result<bool, Error> {
        match args.get("revolution") {
            None | Some(Value::Null) => {
                Ok(p.physics.iter().any(|k| self.stored_result(k).is_some_and(|s| s.result.study.contains("axisym"))))
            }
            Some(Value::Bool(b)) => Ok(*b),
            Some(_) => invalid("`revolution` must be true or false"),
        }
    }

    fn attach_matched_time(out: &mut Value, matched_time: Option<(usize, f64)>) {
        if let Some((idx, time_s)) = matched_time {
            out["solution"] = json!(idx);
            out["time_s"] = json!(time_s);
        }
    }

    fn region_arg(args: &Value) -> Option<&str> {
        args.get("region").and_then(Value::as_str)
    }

    /// A note when a result of a study named `axisymmetric...` is integrated without the revolution weight.
    fn axisym_note(&self, p: &Prep, revolution: bool, out: &mut Value) {
        if !revolution
            && p.physics.iter().any(|k| self.stored_result(k).is_some_and(|s| s.result.study.contains("axisym")))
        {
            out["note"] = json!(
                "this is an axisymmetric result: pass `revolution: true` for the 2 pi r weight of a body of revolution"
            );
        }
    }

    pub(crate) fn cmd_integrate(&self, args: &Value) -> R {
        let d = self.defaults(args)?;
        let mut out = self.cmd_integrate_inner(args, &d)?;
        Self::attach_matched_time(&mut out, d.matched_time);
        Ok(out)
    }

    fn cmd_integrate_inner(&self, args: &Value, d: &Defaults) -> R {
        let raw_expr = args
            .get("expr")
            .ok_or_else(|| Error::invalid("`expr` is required: a field name, a number or an expression"))?;
        let batch_expr = BatchExpr::from_value(raw_expr)?;
        let by_region = match args.get("by_region") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            Some(_) => return invalid("`by_region` must be true or false"),
        };
        let (sol_indices, has_solutions_arg) = self.parse_solutions(args, d)?;
        let is_batch = has_solutions_arg || by_region || batch_expr.is_multi();
        if !is_batch {
            let (tree, p) = self.one_expr(args, "expr")?;
            let rev = self.resolve_revolution(args, &p)?;
            if let Some(b) = args.get("boundary").filter(|v| !v.is_null()) {
                return self.integrate_over_boundary(args, &tree, &p, b, rev);
            }
            if args.get("side").is_some_and(|v| !v.is_null()) {
                return invalid("`side` goes with `boundary`: the region an interface is read in");
            }
            let region = p.region(Self::region_arg(args))?;
            let s = p.integrate(&tree, &region, rev)?;
            let real = tree.is_real_valued(&p.complex_flags());
            let mut out = json!({
                "value": if real { json!(s.re) } else { pair(s.re, s.im) }, "complex": !real,
                "measure": s.measure, "cells": region.cells, "revolution": rev, "region": Self::region_arg(args),
            });
            self.axisym_note(&p, rev, &mut out);
            let active_deg = p.vol_quad_degree(std::slice::from_ref(&tree), rev);
            attach_quadrature_warnings(&mut out, quadrature_warnings(std::slice::from_ref(&tree), &p, rev, active_deg));
            self.decorate(&mut out, &p);
            return Ok(out);
        }

        let expr_vals = batch_expr.values();
        let (trees, p) = self.expressions_for_solutions(d, &sol_indices, has_solutions_arg, &expr_vals)?;
        let rev = self.resolve_revolution(args, &p)?;
        if let Some(b) = args.get("boundary").filter(|v| !v.is_null()) {
            if by_region {
                return invalid(
                    "give `boundary` or `by_region`, not both: a boundary integral sums over facets, not regions",
                );
            }
            return self.integrate_over_boundary_batch(args, &batch_expr, &sol_indices, &trees, &p, b, rev);
        }
        if args.get("side").is_some_and(|v| !v.is_null()) {
            return invalid("`side` goes with `boundary`: the region an interface is read in");
        }
        let reg_arg = Self::region_arg(args);
        let region = p.region(reg_arg)?;
        let dom_map = if by_region { Some(p.build_domain_map(&region, reg_arg)?) } else { None };
        let batch = p.integrate_batch(&trees, &region, dom_map.as_ref(), rev)?;
        let flags = p.complex_flags();
        let real_flags: Vec<bool> = trees.iter().map(|t| t.is_real_valued(&flags)).collect();
        let n_exprs = expr_vals.len();
        let val_of = |t_idx: usize, (re, im): (f64, f64)| -> Value {
            if real_flags[t_idx] {
                json!(re)
            } else {
                pair(re, im)
            }
        };
        let pack_values = |base: usize, slice: &[(f64, f64)]| -> Value {
            match &batch_expr {
                BatchExpr::Single(_) => val_of(base, slice[0]),
                BatchExpr::List(_) => Value::Array((0..n_exprs).map(|e| val_of(base + e, slice[e])).collect()),
                BatchExpr::Map(entries) => {
                    let mut m = serde_json::Map::with_capacity(n_exprs);
                    for (e, (k, _)) in entries.iter().enumerate() {
                        m.insert(k.clone(), val_of(base + e, slice[e]));
                    }
                    Value::Object(m)
                }
            }
        };

        let mut sol_entries = Vec::with_capacity(sol_indices.len());
        for (s_idx, &sol_id) in sol_indices.iter().enumerate() {
            let base = s_idx * n_exprs;
            let vals = pack_values(base, &batch.total[base..base + n_exprs]);
            let mut sol_obj = serde_json::Map::new();
            sol_obj.insert("solution".into(), json!(sol_id));
            if matches!(batch_expr, BatchExpr::Single(_)) {
                sol_obj.insert("value".into(), vals.clone());
            }
            sol_obj.insert("values".into(), vals);
            if let Some(dm) = &dom_map {
                let mut reg_map = serde_json::Map::with_capacity(dm.names.len());
                for (d_idx, dom_name) in dm.names.iter().enumerate() {
                    let r_vals = pack_values(base, &batch.region_totals[d_idx][base..base + n_exprs]);
                    reg_map.insert(dom_name.clone(), r_vals);
                }
                sol_obj.insert("regions".into(), Value::Object(reg_map));
            }
            sol_obj.insert("measure".into(), json!(batch.measure));
            sol_obj.insert("cells".into(), json!(region.cells));
            sol_entries.push(Value::Object(sol_obj));
        }

        let mut out = json!({
            "batch": true,
            "by_region": by_region,
            "solutions": sol_entries,
            "measure": batch.measure,
            "cells": region.cells,
            "revolution": rev,
            "region": reg_arg,
        });
        if let Some(dm) = &dom_map {
            let mut rm = serde_json::Map::with_capacity(dm.names.len());
            let mut rc = serde_json::Map::with_capacity(dm.names.len());
            for (d_idx, dom_name) in dm.names.iter().enumerate() {
                rm.insert(dom_name.clone(), json!(batch.region_measures[d_idx]));
                rc.insert(dom_name.clone(), json!(dm.cells[d_idx]));
            }
            out["region_measures"] = Value::Object(rm);
            out["region_cells"] = Value::Object(rc);
        }
        if out["solutions"].as_array().is_some_and(|a| a.len() == 1) {
            let first = out["solutions"][0].clone();
            out["values"] = first["values"].clone();
            if matches!(batch_expr, BatchExpr::Single(_)) {
                out["value"] = first["value"].clone();
                out["complex"] = json!(!real_flags[0]);
            }
            if by_region {
                out["regions"] = first["regions"].clone();
            }
        }
        self.axisym_note(&p, rev, &mut out);
        let active_deg = p.vol_quad_degree(&trees, rev);
        attach_quadrature_warnings(&mut out, quadrature_warnings(&trees, &p, rev, active_deg));
        self.decorate(&mut out, &p);
        Ok(out)
    }

    /// `integrate` over the facets of a named boundary (ADR 90, N2b): a line integral on a 2D mesh, a surface integral on a 3D one.
    fn integrate_over_boundary(&self, args: &Value, tree: &Tree, p: &Prep, boundary: &Value, rev: bool) -> R {
        let (name, side_arg, facets) = Self::resolve_boundary_facets(args, p, boundary)?;
        let s = p.integrate_boundary(tree, &facets, rev)?;
        let real = tree.is_real_valued(&p.complex_flags());
        let mut out = json!({
            "value": if real { json!(s.re) } else { pair(s.re, s.im) }, "complex": !real,
            "measure": s.measure, "facets": facets.len(), "revolution": rev, "boundary": name, "side": side_arg,
            "on": if p.mesh.dim == 2 { "a line (the edges of the boundary)" } else { "a surface (the faces of the boundary)" },
            "normal": "nx, ny, nz: the unit normal in wafer axes, out of the cell each facet is read in",
        });
        self.axisym_note(p, rev, &mut out);
        let active_deg = p.facet_quad_degree(std::slice::from_ref(tree), rev);
        attach_quadrature_warnings(&mut out, quadrature_warnings(std::slice::from_ref(tree), p, rev, active_deg));
        self.decorate(&mut out, p);
        Ok(out)
    }

    #[allow(clippy::too_many_arguments)]
    fn integrate_over_boundary_batch(
        &self,
        args: &Value,
        batch_expr: &BatchExpr,
        sol_indices: &[usize],
        trees: &[Tree],
        p: &Prep,
        boundary: &Value,
        rev: bool,
    ) -> R {
        let (name, side_arg, facets) = Self::resolve_boundary_facets(args, p, boundary)?;
        let batch = p.integrate_boundary_batch(trees, &facets, rev)?;
        let flags = p.complex_flags();
        let real_flags: Vec<bool> = trees.iter().map(|t| t.is_real_valued(&flags)).collect();
        let n_exprs = batch_expr.values().len();
        let val_of = |t_idx: usize, (re, im): (f64, f64)| -> Value {
            if real_flags[t_idx] {
                json!(re)
            } else {
                pair(re, im)
            }
        };
        let pack_values = |base: usize, slice: &[(f64, f64)]| -> Value {
            match batch_expr {
                BatchExpr::Single(_) => val_of(base, slice[0]),
                BatchExpr::List(_) => Value::Array((0..n_exprs).map(|e| val_of(base + e, slice[e])).collect()),
                BatchExpr::Map(entries) => {
                    let mut m = serde_json::Map::with_capacity(n_exprs);
                    for (e, (k, _)) in entries.iter().enumerate() {
                        m.insert(k.clone(), val_of(base + e, slice[e]));
                    }
                    Value::Object(m)
                }
            }
        };
        let mut sol_entries = Vec::with_capacity(sol_indices.len());
        for (s_idx, &sol_id) in sol_indices.iter().enumerate() {
            let base = s_idx * n_exprs;
            let vals = pack_values(base, &batch.total[base..base + n_exprs]);
            let mut sol_obj = serde_json::Map::new();
            sol_obj.insert("solution".into(), json!(sol_id));
            if matches!(batch_expr, BatchExpr::Single(_)) {
                sol_obj.insert("value".into(), vals.clone());
            }
            sol_obj.insert("values".into(), vals);
            sol_obj.insert("measure".into(), json!(batch.measure));
            sol_obj.insert("facets".into(), json!(facets.len()));
            sol_entries.push(Value::Object(sol_obj));
        }
        let mut out = json!({
            "batch": true,
            "by_region": false,
            "solutions": sol_entries,
            "measure": batch.measure,
            "facets": facets.len(),
            "revolution": rev,
            "boundary": name,
            "side": side_arg,
            "on": if p.mesh.dim == 2 { "a line (the edges of the boundary)" } else { "a surface (the faces of the boundary)" },
            "normal": "nx, ny, nz: the unit normal in wafer axes, out of the cell each facet is read in",
        });
        if out["solutions"].as_array().is_some_and(|a| a.len() == 1) {
            let first = out["solutions"][0].clone();
            out["values"] = first["values"].clone();
            if matches!(batch_expr, BatchExpr::Single(_)) {
                out["value"] = first["value"].clone();
                out["complex"] = json!(!real_flags[0]);
            }
        }
        self.axisym_note(p, rev, &mut out);
        let active_deg = p.facet_quad_degree(trees, rev);
        attach_quadrature_warnings(&mut out, quadrature_warnings(trees, p, rev, active_deg));
        self.decorate(&mut out, p);
        Ok(out)
    }

    fn resolve_boundary_facets<'a>(
        args: &'a Value,
        p: &Prep,
        boundary: &'a Value,
    ) -> Result<(&'a str, Option<&'a str>, Vec<Face>), Error> {
        let name = boundary.as_str().filter(|s| !s.trim().is_empty()).ok_or_else(|| {
            Error::invalid("`boundary` is the name of a boundary, or a selector that picks boundaries (e.g. \"outer & plane(z = 0)\")")
        })?;
        if Self::region_arg(args).is_some_and(|r| !r.trim().is_empty()) {
            return invalid(
                "give `boundary` or `region`, not both: a boundary integral has no region (an interface takes `side`)",
            );
        }
        let labels = p.model.boundaries(name)?;
        let side_arg = match args.get("side") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) if !s.trim().is_empty() => Some(s.as_str()),
            Some(_) => {
                return invalid("`side` is the name of a region (or \"+z\" / \"-z\" for a sheet inside one region)")
            }
        };
        let side = match side_arg.map(str::trim) {
            None => None,
            Some("+x") => Some(SideSpec::Axis(0, true)),
            Some("-x") => Some(SideSpec::Axis(0, false)),
            Some("+y") => Some(SideSpec::Axis(1, true)),
            Some("-y") => Some(SideSpec::Axis(1, false)),
            Some("+z") => Some(SideSpec::Axis(2, true)),
            Some("-z") => Some(SideSpec::Axis(2, false)),
            Some(s) => Some(SideSpec::Domains(p.model.domains(s)?)),
        };
        let facets = p.boundary_faces(&labels, side.as_ref(), name)?;
        Ok((name, side_arg, facets))
    }

    pub(crate) fn cmd_extremum(&self, args: &Value) -> R {
        let (tree, p) = self.one_expr(args, "expr")?;
        if !tree.is_real_valued(&p.complex_flags()) {
            return invalid("the expression is complex and has no order: wrap it in abs, abs2, re or im");
        }
        let op = args.get("op").and_then(Value::as_str).unwrap_or("max");
        if op != "max" && op != "min" {
            return invalid("`op` is \"max\" or \"min\"");
        }
        let use_interior = match args.get("interior") {
            None | Some(Value::Null) => false,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`interior` must be true or false"))?,
        };
        if let Some(b) = args.get("boundary").filter(|v| !v.is_null()) {
            let (name, side_arg, facets) = Self::resolve_boundary_facets(args, &p, b)?;
            if facets.is_empty() {
                return invalid(format!("boundary '{name}' has no facets"));
            }
            let found = p.extremum_boundary_with_interior(&tree, &facets, op == "max")?;
            let nodal = &found.nodal;
            let mut out = json!({
                "op": op,
                "value": nodal.value,
                "cell": nodal.cell,
                "facet": nodal.facet,
                "node": Value::Null,
                "point": nodal.point,
                "boundary": name,
                "side": side_arg,
                "facets": facets.len(),
                "at": "the nodes of the boundary facets",
            });
            if let Some(ie) = found.interior {
                let rel_diff = (ie.value - nodal.value).abs() / ie.value.abs().max(nodal.value.abs()).max(1.0e-30);
                if use_interior {
                    out["nodal_value"] = json!(nodal.value);
                    out["value"] = json!(ie.value);
                    out["cell"] = json!(ie.cell);
                    out["facet"] = json!(ie.facet);
                    out["point"] = json!(ie.point);
                    out["at"] = json!("P2 boundary facet interior (sub-sampled and refined over candidate facets)");
                } else {
                    out["interior_extremum"] = json!({
                        "value": ie.value,
                        "cell": ie.cell,
                        "facet": ie.facet,
                        "point": ie.point,
                        "rel_diff": rel_diff,
                    });
                    let sev = if rel_diff > 1.0e-4 {
                        nyx_physics::DiagnosticSeverity::Warning
                    } else {
                        nyx_physics::DiagnosticSeverity::Info
                    };
                    out["warnings"] = json!([nyx_physics::DiagnosticWarning {
                        code: "p2_interior_extremum_exceeds_nodal".into(),
                        severity: sev,
                        message: format!(
                            "P2 interior boundary {op} ({:.6e} on facet {}) exceeds nodal extremum ({:.6e}) by {:.2e} relative; pass `interior: true` to promote it",
                            ie.value, ie.facet, nodal.value, rel_diff
                        ),
                    }]);
                }
            }
            self.decorate(&mut out, &p);
            return Ok(out);
        }
        if args.get("side").is_some_and(|v| !v.is_null()) {
            return invalid("`side` goes with `boundary`: the region an interface is read in");
        }
        let region = p.region(Self::region_arg(args))?;
        let found = p.extremum_with_interior(&tree, &region, op == "max")?;
        let (v, c, a) = found.nodal;
        let mut out = json!({
            "op": op, "value": v, "cell": c, "node": a, "point": p.node_point(c, a), "region": Self::region_arg(args),
            "at": "the nodes of the cells (not between them)",
        });
        if let Some((iv, ic, ixi)) = found.interior {
            let ipoint = p.ref_point(ic, &ixi);
            let rel_diff = (iv - v).abs() / iv.abs().max(v.abs()).max(1.0e-30);
            let bary_or_ref: Vec<f64> = match p.mesh.cell_type(ic) {
                CellType::Tri => vec![1.0 - ixi[0] - ixi[1], ixi[0], ixi[1]],
                CellType::Tet => vec![1.0 - ixi[0] - ixi[1] - ixi[2], ixi[0], ixi[1], ixi[2]],
                _ => ixi.to_vec(),
            };
            if use_interior {
                out["nodal_value"] = json!(v);
                out["value"] = json!(iv);
                out["cell"] = json!(ic);
                out["node"] = Value::Null;
                out["point"] = json!(ipoint);
                if matches!(p.mesh.cell_type(ic), CellType::Tri | CellType::Tet) {
                    out["barycentric"] = json!(bary_or_ref);
                } else {
                    out["ref_coords"] = json!(bary_or_ref);
                }
                out["at"] = json!("P2 interior (sub-sampled and Newton-refined over candidate cells)");
            } else {
                let mut ie = serde_json::Map::new();
                ie.insert("value".into(), json!(iv));
                ie.insert("cell".into(), json!(ic));
                if matches!(p.mesh.cell_type(ic), CellType::Tri | CellType::Tet) {
                    ie.insert("barycentric".into(), json!(bary_or_ref));
                } else {
                    ie.insert("ref_coords".into(), json!(bary_or_ref));
                }
                ie.insert("point".into(), json!(ipoint));
                ie.insert("rel_diff".into(), json!(rel_diff));
                out["interior_extremum"] = Value::Object(ie);
                let sev = if rel_diff > 1.0e-4 {
                    nyx_physics::DiagnosticSeverity::Warning
                } else {
                    nyx_physics::DiagnosticSeverity::Info
                };
                out["warnings"] = json!([nyx_physics::DiagnosticWarning {
                    code: "p2_interior_extremum_exceeds_nodal".into(),
                    severity: sev,
                    message: format!(
                        "P2 interior {op} ({iv:.6e} in cell {ic}) exceeds nodal extremum ({v:.6e}) by {:.2e} relative; pass `interior: true` to promote it",
                        rel_diff
                    ),
                }]);
            }
        }
        self.decorate(&mut out, &p);
        Ok(out)
    }

    /// Sample points on `p.mesh` once, optionally averaging overlapping hits; outside points store `NaN`.
    fn sample_raw_with_average(&self, p: &Prep, tree: &Tree, points: &[Vec<f64>], average: bool) -> SampledPoints {
        let flags = p.complex_flags();
        let complex = !tree.is_real_valued(&flags);
        let n = points.len();
        if let Some(basis) = p.eme_basis() {
            if p.leaves.iter().all(|l| matches!(l.kind, Kind::EmeBasis(_) | Kind::Coord(_))) {
                let eval = EmeFieldEvaluator::new(basis).ok();
                let mut re = Vec::with_capacity(n);
                let mut im = if complex { Some(Vec::with_capacity(n)) } else { None };
                let mut inside = Vec::with_capacity(n);
                let cells = vec![None; n];
                let cell_counts = average.then(|| vec![0usize; n]);
                let mut work = Vec::with_capacity(p.leaves.len());
                for pt in points {
                    let hit = (pt.len() >= 3)
                        .then(|| eval.as_ref().and_then(|ev| ev.eval_eh([pt[0], pt[1], pt[2]])))
                        .flatten();
                    match hit {
                        Some((e, h)) => {
                            work.clear();
                            for l in &p.leaves {
                                work.push(match &l.kind {
                                    Kind::EmeBasis(comp) => comp.eval(e, h),
                                    Kind::Coord(a) => C::new(pt[*a], 0.0),
                                    _ => C::new(0.0, 0.0),
                                });
                            }
                            let v = tree.eval(&work);
                            re.push(v.re);
                            if let Some(ref mut imv) = im {
                                imv.push(v.im);
                            }
                            inside.push(true);
                        }
                        None => {
                            re.push(f64::NAN);
                            if let Some(ref mut imv) = im {
                                imv.push(f64::NAN);
                            }
                            inside.push(false);
                        }
                    }
                }
                return SampledPoints { re, im, inside, cells, cell_counts, complex };
            }
        }
        let loc = Locator::new(&p.mesh);
        let nloc = p.nloc;
        let eme_eval = p.eme_basis().and_then(|b| EmeFieldEvaluator::new(b).ok());
        let mut re = Vec::with_capacity(n);
        let mut im = if complex { Some(Vec::with_capacity(n)) } else { None };
        let mut inside = Vec::with_capacity(n);
        let mut cells = Vec::with_capacity(n);
        let mut cell_counts = if average { Some(Vec::with_capacity(n)) } else { None };
        let mut local = vec![C::new(0.0, 0.0); p.leaves.len() * nloc];
        let mut work = Vec::with_capacity(p.leaves.len());
        let (mut sh, mut dxi) = (Vec::with_capacity(27), Vec::with_capacity(27));
        let mut hp_sc = p.has_hp_modal().then(eval::HpEvalScratch::default);
        for pt in points {
            if average {
                let hits = loc.locate_all(pt);
                if hits.is_empty() {
                    re.push(f64::NAN);
                    if let Some(ref mut imv) = im {
                        imv.push(f64::NAN);
                    }
                    inside.push(false);
                    cells.push(None);
                    if let Some(ref mut cc) = cell_counts {
                        cc.push(0);
                    }
                } else {
                    let mut sum_re = 0.0;
                    let mut sum_im = 0.0;
                    for l in &hits {
                        p.gather(l.cell, &mut local);
                        lagrange_shape_into(p.mesh.cell_type(l.cell), p.space, &l.xi, &mut sh, &mut dxi);
                        let v = if let Some(ref mut sc) = hp_sc {
                            p.at_point_hp(tree, l.cell, l.xi, &local, &sh, None, None, sc, &mut work)
                        } else {
                            p.at_point(tree, &local, &sh, None, &mut work)
                        };
                        sum_re += v.re;
                        sum_im += v.im;
                    }
                    let inv = 1.0 / (hits.len() as f64);
                    re.push(sum_re * inv);
                    if let Some(ref mut imv) = im {
                        imv.push(sum_im * inv);
                    }
                    inside.push(true);
                    cells.push(Some(hits[0].cell));
                    if let Some(ref mut cc) = cell_counts {
                        cc.push(hits.len());
                    }
                }
            } else {
                match locate(&loc, pt) {
                    Some(l) => {
                        p.gather(l.cell, &mut local);
                        lagrange_shape_into(p.mesh.cell_type(l.cell), p.space, &l.xi, &mut sh, &mut dxi);
                        let eh = if pt.len() >= 3 {
                            eme_eval.as_ref().and_then(|ev| ev.eval_eh([pt[0], pt[1], pt[2]]))
                        } else {
                            None
                        };
                        let v = if let Some(ref mut sc) = hp_sc {
                            p.at_point_hp(tree, l.cell, l.xi, &local, &sh, None, eh, sc, &mut work)
                        } else if let Some((e, h)) = eh {
                            p.at_point_with_eme(tree, &local, &sh, None, Some((e, h)), &mut work)
                        } else {
                            p.at_point(tree, &local, &sh, None, &mut work)
                        };
                        re.push(v.re);
                        if let Some(ref mut imv) = im {
                            imv.push(v.im);
                        }
                        inside.push(true);
                        cells.push(Some(l.cell));
                    }
                    None => {
                        re.push(f64::NAN);
                        if let Some(ref mut imv) = im {
                            imv.push(f64::NAN);
                        }
                        inside.push(false);
                        cells.push(None);
                    }
                }
            }
        }
        SampledPoints { re, im, inside, cells, cell_counts, complex }
    }

    /// Sample points on `p.mesh` once; outside points store `NaN`.
    fn sample_raw(&self, p: &Prep, tree: &Tree, points: &[Vec<f64>]) -> SampledPoints {
        self.sample_raw_with_average(p, tree, points, false)
    }

    fn sample(&self, p: &Prep, tree: &Tree, points: &[Vec<f64>], average: bool) -> Value {
        let sampled = self.sample_raw_with_average(p, tree, points, average);
        let json_vals = |vals: &[f64]| -> Vec<Value> {
            vals.iter().zip(&sampled.inside).map(|(&v, &ins)| if ins { json!(v) } else { Value::Null }).collect()
        };
        let cell_vals: Vec<Value> = sampled.cells.into_iter().map(|c| c.map_or(Value::Null, |i| json!(i))).collect();
        let mut out = json!({
            "values": json_vals(&sampled.re),
            "inside": sampled.inside,
            "cells": cell_vals,
            "complex": sampled.complex,
        });
        if let Some(cc) = sampled.cell_counts {
            out["cell_counts"] = json!(cc);
        }
        if let Some(imv) = sampled.im {
            out["im"] = json!(json_vals(&imv));
        }
        out
    }

    pub(crate) fn cmd_probe(&self, args: &Value) -> R {
        let d = self.defaults(args)?;
        let (tree, p) = self.one_expr(args, "expr")?;
        p.reject_normal()?;
        let dim = p.dim();
        let average = match args.get("average") {
            None | Some(Value::Null) => false,
            Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`average` must be true or false"))?,
        };
        let pts = args
            .get("points")
            .and_then(Value::as_array)
            .ok_or_else(|| Error::invalid("`points` is required: a list of points"))?;
        if pts.is_empty() || pts.len() > MAX_POINTS {
            return invalid(format!("`points` holds 1 to {MAX_POINTS} points"));
        }
        let points: Vec<Vec<f64>> = pts.iter().map(|x| number_array(x, "points", dim)).collect::<Result<_, _>>()?;
        let mut out = self.sample(&p, &tree, &points, average);
        out["points"] = json!(points);
        out["average"] = json!(average);
        Self::attach_matched_time(&mut out, d.matched_time);
        self.decorate(&mut out, &p);
        Ok(out)
    }

    pub(crate) fn cmd_line_cut(&self, args: &Value) -> R {
        let (tree, p) = self.one_expr(args, "expr")?;
        p.reject_normal()?;
        let dim = p.dim();
        let from = number_array(args.get("from").unwrap_or(&Value::Null), "from", dim)?;
        let to = number_array(args.get("to").unwrap_or(&Value::Null), "to", dim)?;
        let n = args.get("n").and_then(Value::as_u64).unwrap_or(101) as usize;
        if !(2..=MAX_POINTS).contains(&n) {
            return invalid(format!("`n`, the number of points, is 2 to {MAX_POINTS}"));
        }
        let length = (0..dim).map(|k| (to[k] - from[k]) * (to[k] - from[k])).sum::<f64>().sqrt();
        let mut s = Vec::with_capacity(n);
        let points: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                let t = i as f64 / (n - 1) as f64;
                s.push(length * t);
                (0..dim).map(|k| from[k] + (to[k] - from[k]) * t).collect()
            })
            .collect();
        let mut out = self.sample(&p, &tree, &points, false);
        out["s"] = json!(s);
        out["from"] = json!(from);
        out["to"] = json!(to);
        self.decorate(&mut out, &p);
        Ok(out)
    }

    pub(crate) fn eval_slice_grid(&self, args: &Value, max_points: usize) -> Result<SliceGridData, Error> {
        let parse_grid_dim = |key: &str| -> Result<usize, Error> {
            match args.get(key) {
                None | Some(Value::Null) => Ok(64),
                Some(v) => {
                    let n = v
                        .as_u64()
                        .and_then(|u| usize::try_from(u).ok())
                        .filter(|&u| (2..=1024).contains(&u))
                        .ok_or_else(|| Error::invalid(format!("`{key}` must be an integer from 2 to 1024")))?;
                    Ok(n)
                }
            }
        };
        let nx = parse_grid_dim("nx")?;
        let ny = parse_grid_dim("ny")?;
        if nx.saturating_mul(ny) > max_points {
            return invalid(format!("grid size {nx} x {ny} exceeds the limit of {max_points} points"));
        }

        let (tree, p) = self.one_expr(args, "expr")?;
        p.reject_normal()?;
        let dim = p.dim();
        let (lo, hi) = p.bbox();

        let has_origin = args.get("origin").is_some_and(|v| !v.is_null());
        let has_u = args.get("u").is_some_and(|v| !v.is_null());
        let has_v = args.get("v").is_some_and(|v| !v.is_null());
        let has_bounds = args.get("bounds").is_some_and(|v| !v.is_null());
        let has_plane = args.get("plane").is_some_and(|v| !v.is_null());
        let has_offset = args.get("offset").is_some_and(|v| !v.is_null());

        let (origin, u, v, u_coords, v_coords) = if has_origin || has_u || has_v {
            if !(has_origin && has_u && has_v) {
                return invalid("give all three of `origin`, `u`, and `v`, or none of them");
            }
            if has_bounds || has_plane || has_offset {
                return invalid("`origin`/`u`/`v` cannot be combined with `bounds`, `plane`, or `offset`");
            }
            let o = number_array(args.get("origin").unwrap_or(&Value::Null), "origin", dim)?;
            let uv = number_array(args.get("u").unwrap_or(&Value::Null), "u", dim)?;
            let vv = number_array(args.get("v").unwrap_or(&Value::Null), "v", dim)?;
            let u_len = uv.iter().map(|x| x * x).sum::<f64>().sqrt();
            let v_len = vv.iter().map(|x| x * x).sum::<f64>().sqrt();
            if u_len <= 1e-30 || v_len <= 1e-30 {
                return invalid("`u` and `v` vectors must be non-zero");
            }
            let uc: Vec<f64> = (0..nx).map(|i| u_len * (i as f64 / (nx - 1) as f64)).collect();
            let vc: Vec<f64> = (0..ny).map(|j| v_len * (j as f64 / (ny - 1) as f64)).collect();
            (o, uv, vv, uc, vc)
        } else {
            let parse_bounds = || -> Result<([f64; 2], [f64; 2]), Error> {
                let arr = args
                    .get("bounds")
                    .and_then(Value::as_array)
                    .filter(|a| a.len() == 2)
                    .ok_or_else(|| Error::invalid("`bounds` must be [[u0, v0], [u1, v1]]"))?;
                let b0 = number_array(&arr[0], "bounds[0]", 2)?;
                let b1 = number_array(&arr[1], "bounds[1]", 2)?;
                if (b1[0] - b0[0]).abs() <= 1e-30 || (b1[1] - b0[1]).abs() <= 1e-30 {
                    return invalid("`bounds` must span a non-zero width and height");
                }
                Ok(([b0[0], b0[1]], [b1[0], b1[1]]))
            };

            let linspace = |a: f64, b: f64, count: usize| -> Vec<f64> {
                (0..count).map(|k| a + (b - a) * (k as f64 / (count - 1) as f64)).collect()
            };

            if dim == 2 {
                if has_plane || has_offset {
                    return invalid("2D meshes only slice in the (x, z) plane; omit `plane` and `offset`");
                }
                let ([x0, z0], [x1, z1]) = if has_bounds {
                    parse_bounds()?
                } else {
                    if (hi[0] - lo[0]).abs() <= 1e-30 || (hi[1] - lo[1]).abs() <= 1e-30 {
                        return invalid("mesh bounding box has zero span");
                    }
                    ([lo[0], lo[1]], [hi[0], hi[1]])
                };
                (vec![x0, z0], vec![x1 - x0, 0.0], vec![0.0, z1 - z0], linspace(x0, x1, nx), linspace(z0, z1, ny))
            } else {
                let plane_str = match args.get("plane").filter(|val| !val.is_null()) {
                    None => "xy".to_string(),
                    Some(val) => val
                        .as_str()
                        .map(|s| s.to_ascii_lowercase())
                        .ok_or_else(|| Error::invalid("`plane` must be \"xy\", \"xz\", or \"yz\""))?,
                };
                let (ax_u, ax_v, ax_n) = match plane_str.as_str() {
                    "xy" => (0usize, 1usize, 2usize),
                    "xz" => (0usize, 2usize, 1usize),
                    "yz" => (1usize, 2usize, 0usize),
                    _ => return invalid("`plane` must be \"xy\", \"xz\", or \"yz\""),
                };
                let offset = match args.get("offset").filter(|val| !val.is_null()) {
                    None => 0.5 * (lo[ax_n] + hi[ax_n]),
                    Some(val) => val
                        .as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or_else(|| Error::invalid("`offset` must be a finite number in metres"))?,
                };
                let ([u0, v0], [u1, v1]) = if has_bounds {
                    parse_bounds()?
                } else {
                    if (hi[ax_u] - lo[ax_u]).abs() <= 1e-30 || (hi[ax_v] - lo[ax_v]).abs() <= 1e-30 {
                        return invalid("mesh bounding box has zero in-plane span");
                    }
                    ([lo[ax_u], lo[ax_v]], [hi[ax_u], hi[ax_v]])
                };
                let mut o = vec![0.0; 3];
                o[ax_u] = u0;
                o[ax_v] = v0;
                o[ax_n] = offset;
                let mut uv = vec![0.0; 3];
                uv[ax_u] = u1 - u0;
                let mut vv = vec![0.0; 3];
                vv[ax_v] = v1 - v0;
                (o, uv, vv, linspace(u0, u1, nx), linspace(v0, v1, ny))
            }
        };

        let mut points = Vec::with_capacity(nx * ny);
        for j in 0..ny {
            let tv = j as f64 / (ny - 1) as f64;
            for i in 0..nx {
                let tu = i as f64 / (nx - 1) as f64;
                points.push((0..dim).map(|k| origin[k] + tu * u[k] + tv * v[k]).collect());
            }
        }
        let SampledPoints { re, im, inside, complex, .. } = self.sample_raw(&p, &tree, &points);
        let mut meta = Value::Object(serde_json::Map::new());
        self.decorate(&mut meta, &p);
        Ok(SliceGridData { re, im, inside, nx, ny, u_coords, v_coords, origin, u, v, complex, meta })
    }

    pub(crate) fn cmd_slice_grid(&self, args: &Value) -> R {
        let grid = self.eval_slice_grid(args, 16_384)?;
        let json_vals = |vals: &[f64]| -> Vec<Value> {
            vals.iter().zip(&grid.inside).map(|(&val, &ins)| if ins { json!(val) } else { Value::Null }).collect()
        };
        let inside_count = grid.inside.iter().filter(|&&b| b).count();
        let mut out = grid.meta;
        out["shape"] = json!([grid.ny, grid.nx]);
        out["values"] = json!(json_vals(&grid.re));
        if let Some(imv) = &grid.im {
            out["im"] = json!(json_vals(imv));
        }
        out["inside"] = json!(grid.inside);
        out["inside_count"] = json!(inside_count);
        out["total_points"] = json!(grid.nx * grid.ny);
        out["u_coords"] = json!(grid.u_coords);
        out["v_coords"] = json!(grid.v_coords);
        out["origin"] = json!(grid.origin);
        out["u"] = json!(grid.u);
        out["v"] = json!(grid.v);
        out["complex"] = json!(grid.complex);
        Ok(out)
    }

    pub(crate) fn eval_slice_grid_binary(&self, args: &Value) -> Result<BinaryArray, Error> {
        let grid = self.eval_slice_grid(args, 262_144)?;
        let total = grid.nx * grid.ny;
        let inside_count = grid.inside.iter().filter(|&&b| b).count();
        let (dtype, bytes) = match &grid.im {
            None => {
                let mut buf = Vec::with_capacity(total * 8);
                for &x in &grid.re {
                    buf.extend_from_slice(&x.to_le_bytes());
                }
                ("<f8", buf)
            }
            Some(imv) => {
                let mut buf = Vec::with_capacity(total * 16);
                for (&r, &i) in grid.re.iter().zip(imv) {
                    buf.extend_from_slice(&r.to_le_bytes());
                    buf.extend_from_slice(&i.to_le_bytes());
                }
                ("<c16", buf)
            }
        };
        let mut meta = grid.meta;
        meta["u_coords"] = json!(grid.u_coords);
        meta["v_coords"] = json!(grid.v_coords);
        meta["origin"] = json!(grid.origin);
        meta["u"] = json!(grid.u);
        meta["v"] = json!(grid.v);
        meta["complex"] = json!(grid.complex);
        meta["inside_count"] = json!(inside_count);
        meta["total_points"] = json!(total);
        meta["all_inside"] = json!(inside_count == total);
        Ok(BinaryArray { bytes, dtype, shape: vec![grid.ny, grid.nx], meta })
    }

    pub(crate) fn extract_field_array_binary(&self, args: &Value) -> Result<BinaryArray, Error> {
        let d = self.defaults(args)?;
        let physics = d.physics.ok_or_else(|| {
            Error::invalid(format!("give `physics` (the results are: {})", self.available_result_keys().join(", ")))
        })?;
        let stored = self.require_stored_result(&physics)?;
        let sol = stored.result.solutions.get(d.solution).ok_or_else(|| {
            Error::invalid(format!(
                "the result has {} solutions; there is no {}",
                stored.result.solutions.len(),
                d.solution
            ))
        })?;
        let name = args
            .get("field")
            .and_then(Value::as_str)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| Error::invalid("`field` is required: the field name, e.g. \"Ex\""))?;
        let cell_pref = match args.get("cell") {
            None | Some(Value::Null) => None,
            Some(v) => Some(v.as_bool().ok_or_else(|| Error::invalid("`cell` must be true or false"))?),
        };

        let nodal = if cell_pref != Some(true) { sol.field(name) } else { None };
        let cell = if nodal.is_none() && cell_pref != Some(false) {
            sol.cell_fields.iter().find(|cf| cf.name == name)
        } else {
            None
        };

        if let Some(f) = nodal {
            let comps = f.components.len().max(1);
            let n_pts = f.values.len().checked_div(comps).unwrap_or(0);
            let shape = if comps > 1 { vec![n_pts, comps] } else { vec![n_pts] };
            let mut bytes = Vec::with_capacity(f.values.len() * 8);
            for &x in &f.values {
                bytes.extend_from_slice(&x.to_le_bytes());
            }
            let mut meta = json!({
                "field": f.name,
                "unit": f.unit,
                "kind": "nodal",
                "components": f.components,
                "complex": false,
                "solution": d.solution,
                "sample_order": f.sample_order,
            });
            self.decorate_physics(&mut meta, std::slice::from_ref(&physics));
            return Ok(BinaryArray { bytes, dtype: "<f8", shape, meta });
        }

        if let Some(cf) = cell {
            let nloc = cf.nloc.max(1);
            let n_cells = cf.re.len().checked_div(nloc).unwrap_or(0);
            let complex = !cf.im.is_empty();
            let (dtype, bytes) = if complex {
                let mut buf = Vec::with_capacity(cf.re.len() * 16);
                for (&r, &i) in cf.re.iter().zip(&cf.im) {
                    buf.extend_from_slice(&r.to_le_bytes());
                    buf.extend_from_slice(&i.to_le_bytes());
                }
                ("<c16", buf)
            } else {
                let mut buf = Vec::with_capacity(cf.re.len() * 8);
                for &r in &cf.re {
                    buf.extend_from_slice(&r.to_le_bytes());
                }
                ("<f8", buf)
            };
            let mut meta = json!({
                "field": cf.name,
                "unit": cf.unit,
                "kind": "cell",
                "nloc": cf.nloc,
                "complex": complex,
                "solution": d.solution,
                "sample_order": cf.sample_order,
            });
            self.decorate_physics(&mut meta, std::slice::from_ref(&physics));
            return Ok(BinaryArray { bytes, dtype, shape: vec![n_cells, cf.nloc], meta });
        }

        let avail_nodal: Vec<&str> = sol.fields.iter().map(|f| f.name.as_str()).collect();
        let avail_cell: Vec<&str> = sol.cell_fields.iter().map(|f| f.name.as_str()).collect();
        invalid(format!(
            "'{physics}' solution {} has no matching field '{name}' (nodal: [{}], cell: [{}])",
            d.solution,
            avail_nodal.join(", "),
            avail_cell.join(", ")
        ))
    }

    pub(crate) fn extract_mesh_points_binary(&self, args: &Value) -> Result<BinaryArray, Error> {
        let phys = match args.get("physics") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => Some(s.as_str()),
            Some(o) => return invalid(format!("`physics` must be text, not {o}")),
        };
        let model = match phys {
            Some(p) => self.require_stored_result(p)?.model.clone(),
            None => self
                .model()
                .ok_or_else(|| Error::invalid("there is no mesh yet; call mesh_build or solve_run first"))?
                .clone(),
        };
        let mesh = model.mixed_mesh();
        let np = mesh.n_points();
        let dim = mesh.dim;
        let (lo, hi) = mesh.bbox();
        let mut bytes = Vec::with_capacity(np * dim * 8);
        for &coord in &mesh.points[..np * dim] {
            bytes.extend_from_slice(&coord.to_le_bytes());
        }
        let meta = json!({
            "dim": dim,
            "n_points": np,
            "n_cells": mesh.n_cells(),
            "bbox": { "min": lo[..dim], "max": hi[..dim] },
        });
        Ok(BinaryArray { bytes, dtype: "<f8", shape: vec![np, dim], meta })
    }

    /// The expressions of a list argument (`a`, `b`, `fields`): one expression, or a list of components.
    fn components<'a>(args: &'a Value, key: &str) -> Result<Vec<&'a Value>, Error> {
        match args.get(key) {
            None | Some(Value::Null) => invalid(format!("`{key}` is required: a field, or a list of components")),
            Some(Value::Array(a)) if a.is_empty() => invalid(format!("`{key}` is empty")),
            Some(Value::Array(a)) => Ok(a.iter().collect()),
            Some(v) => Ok(vec![v]),
        }
    }

    pub(crate) fn cmd_overlap(&self, args: &Value) -> R {
        let (a, b) = (Self::components(args, "a")?, Self::components(args, "b")?);
        if a.len() != b.len() {
            return invalid(format!("`a` has {} components and `b` {}; they must match", a.len(), b.len()));
        }
        let all: Vec<&Value> = a.iter().chain(b.iter()).copied().collect();
        let (trees, p) = self.expressions(args, &all)?;
        let (ta, tb) = trees.split_at(a.len());
        let sum = |mut it: Vec<Tree>| -> Tree {
            let first = it.remove(0);
            it.into_iter().fold(first, |acc, t| Tree::Bin(Op::Add, Box::new(acc), Box::new(t)))
        };
        let cross = sum(ta
            .iter()
            .zip(tb)
            .map(|(x, y)| Tree::Bin(Op::Mul, Box::new(Tree::Call(Fun::Conj, Box::new(x.clone()))), Box::new(y.clone())))
            .collect());
        let na = sum(ta.iter().map(|x| Tree::Call(Fun::Abs2, Box::new(x.clone()))).collect());
        let nb = sum(tb.iter().map(|x| Tree::Call(Fun::Abs2, Box::new(x.clone()))).collect());
        let region = p.region(Self::region_arg(args))?;
        let rev = Self::revolution(args);
        let x = p.integrate(&cross, &region, rev)?;
        let (xa, xb) = (p.integrate(&na, &region, rev)?, p.integrate(&nb, &region, rev)?);
        let coefficient = (x.re * x.re + x.im * x.im) / (xa.re * xb.re);
        let mut out = json!({
            "overlap": pair(x.re, x.im), "norm_a": xa.re, "norm_b": xb.re, "coefficient": coefficient,
            "cells": region.cells, "revolution": rev, "region": Self::region_arg(args),
            "meaning": "overlap = the integral of sum_k conj(a_k) b_k; norm = the integral of sum_k |c_k|^2; coefficient = |overlap|^2 / (norm_a norm_b), 0 to 1",
        });
        self.axisym_note(&p, rev, &mut out);
        self.decorate(&mut out, &p);
        Ok(out)
    }

    pub(crate) fn cmd_confinement(&self, args: &Value) -> R {
        let key = if args.get("fields").is_some() { "fields" } else { "expr" };
        let mut comps = Self::components(args, key)?;
        // an optional real weight (a formula: `eps_r` for the energy fraction) multiplies the integrand at every point; without one the tree is as it always was
        let weight_arg = args.get("weight").filter(|v| !v.is_null());
        if let Some(w) = weight_arg {
            comps.push(w);
        }
        let by_region = match args.get("by_region") {
            None | Some(Value::Null) => false,
            Some(Value::Bool(b)) => *b,
            Some(_) => return invalid("`by_region` must be true or false"),
        };
        if args.get("region").is_some_and(|v| !v.is_null()) && args.get("regions").is_some_and(|v| !v.is_null()) {
            return invalid("give `region` or `regions`, not both");
        }
        let explicit_regions: Option<Vec<String>> = match args.get("regions").filter(|v| !v.is_null()) {
            Some(Value::Array(arr)) => {
                if arr.is_empty() {
                    return invalid("`regions` cannot be empty");
                }
                let mut v = Vec::with_capacity(arr.len());
                for item in arr {
                    let s = item
                        .as_str()
                        .filter(|s| !s.trim().is_empty())
                        .ok_or_else(|| Error::invalid("`regions` must be a list of region names"))?;
                    v.push(s.to_string());
                }
                Some(v)
            }
            Some(_) => return invalid("`regions` must be a list of region names"),
            None => match args.get("region") {
                Some(Value::Array(arr)) => {
                    if arr.is_empty() {
                        return invalid("`region` list cannot be empty");
                    }
                    let mut v = Vec::with_capacity(arr.len());
                    for item in arr {
                        let s = item
                            .as_str()
                            .filter(|s| !s.trim().is_empty())
                            .ok_or_else(|| Error::invalid("`region` list must contain region names"))?;
                        v.push(s.to_string());
                    }
                    Some(v)
                }
                _ => None,
            },
        };
        let d = self.defaults(args)?;
        let (sol_indices, has_solutions_arg) = self.parse_solutions(args, &d)?;
        let is_batch = has_solutions_arg || by_region || explicit_regions.is_some();
        let (all_trees, p) = self.expressions_for_solutions(&d, &sol_indices, has_solutions_arg, &comps)?;
        let flags = p.complex_flags();
        let n_comps = comps.len();
        let mut power_trees = Vec::with_capacity(sol_indices.len());
        for s_idx in 0..sol_indices.len() {
            let mut trees: Vec<Tree> = all_trees[s_idx * n_comps..(s_idx + 1) * n_comps].to_vec();
            let weight = weight_arg.map(|_| trees.pop().expect("the weight"));
            if weight.as_ref().is_some_and(|w| !w.is_real_valued(&flags)) {
                return invalid("`weight` must be real: wrap a complex formula in abs, abs2, re or im");
            }
            let mut it = trees.into_iter().map(|t| Tree::Call(Fun::Abs2, Box::new(t)));
            let first = it.next().expect("a component");
            let mut power = it.fold(first, |acc, t| Tree::Bin(Op::Add, Box::new(acc), Box::new(t)));
            if let Some(w) = weight {
                power = Tree::Bin(Op::Mul, Box::new(w), Box::new(power));
            }
            power_trees.push(power);
        }
        let rev = Self::revolution(args);
        let meaning = if weight_arg.is_some() {
            "the integral of weight * sum_k |c_k|^2 over the region divided by the same over the whole mesh"
        } else {
            "the integral of sum_k |c_k|^2 over the region divided by the same over the whole mesh (no material weight)"
        };
        if !is_batch {
            let part = p.region(Some(
                Self::region_arg(args)
                    .ok_or_else(|| Error::invalid("`region` is required: the region the fraction is of"))?,
            ))?;
            let batch = p.confinement_batch(&power_trees, std::slice::from_ref(&part), rev)?;
            let inside = batch.inside[0][0];
            let total = batch.total[0];
            let mut out = json!({
                "fraction": inside / total, "inside": inside, "total": total, "cells": part.cells,
                "revolution": rev, "region": Self::region_arg(args),
                "weighted": weight_arg.is_some(),
                "meaning": meaning,
            });
            self.axisym_note(&p, rev, &mut out);
            self.decorate(&mut out, &p);
            return Ok(out);
        }

        let target_regions: Vec<(String, Region)> = if let Some(names) = &explicit_regions {
            let mut v = Vec::with_capacity(names.len());
            for name in names {
                v.push((name.clone(), p.region(Some(name))?));
            }
            v
        } else if by_region {
            let reg_arg = Self::region_arg(args);
            let filter_reg = p.region(reg_arg)?;
            let dm = p.build_domain_map(&filter_reg, reg_arg)?;
            let n_cells = p.mesh.n_cells();
            dm.names
                .into_iter()
                .enumerate()
                .map(|(d_idx, name)| {
                    let mask: Vec<bool> = (0..n_cells).map(|c| dm.cell_dom[c] == d_idx).collect();
                    let cells = dm.cells[d_idx];
                    (name, Region { mask, cells })
                })
                .collect()
        } else {
            let r_name = Self::region_arg(args)
                .ok_or_else(|| Error::invalid("`region` is required: the region the fraction is of"))?;
            vec![(r_name.to_string(), p.region(Some(r_name))?)]
        };

        let regs_only: Vec<Region> =
            target_regions.iter().map(|(_, r)| Region { mask: r.mask.clone(), cells: r.cells }).collect();
        let batch = p.confinement_batch(&power_trees, &regs_only, rev)?;
        let multi_region = by_region || explicit_regions.is_some();
        let mut sol_entries = Vec::with_capacity(sol_indices.len());
        for (s_idx, &sol_id) in sol_indices.iter().enumerate() {
            let tot = batch.total[s_idx];
            let mut sol_obj = serde_json::Map::new();
            sol_obj.insert("solution".into(), json!(sol_id));
            let mut reg_fracs = serde_json::Map::with_capacity(target_regions.len());
            let mut reg_insides = serde_json::Map::with_capacity(target_regions.len());
            for (r_idx, (r_name, _)) in target_regions.iter().enumerate() {
                let ins = batch.inside[r_idx][s_idx];
                reg_fracs.insert(r_name.clone(), json!(ins / tot));
                reg_insides.insert(r_name.clone(), json!(ins));
            }
            if !multi_region {
                let ins = batch.inside[0][s_idx];
                sol_obj.insert("fraction".into(), json!(ins / tot));
                sol_obj.insert("inside".into(), json!(ins));
                sol_obj.insert("total".into(), json!(tot));
                sol_obj.insert("cells".into(), json!(target_regions[0].1.cells));
                sol_obj.insert("region".into(), json!(target_regions[0].0));
                sol_obj.insert("regions".into(), Value::Object(reg_fracs.clone()));
                sol_obj.insert("fractions".into(), Value::Object(reg_fracs));
            } else {
                sol_obj.insert("regions".into(), Value::Object(reg_fracs.clone()));
                sol_obj.insert("fractions".into(), Value::Object(reg_fracs));
                sol_obj.insert("inside".into(), Value::Object(reg_insides));
                sol_obj.insert("total".into(), json!(tot));
            }
            sol_entries.push(Value::Object(sol_obj));
        }

        let mut region_cells = serde_json::Map::with_capacity(target_regions.len());
        for (r_name, reg) in &target_regions {
            region_cells.insert(r_name.clone(), json!(reg.cells));
        }
        let mut out = json!({
            "batch": true,
            "by_region": multi_region,
            "solutions": sol_entries,
            "region_cells": Value::Object(region_cells),
            "revolution": rev,
            "region": Self::region_arg(args),
            "weighted": weight_arg.is_some(),
            "meaning": meaning,
        });
        if out["solutions"].as_array().is_some_and(|a| a.len() == 1) {
            let first = out["solutions"][0].clone();
            out["regions"] = first["regions"].clone();
            out["fractions"] = first["fractions"].clone();
            out["inside"] = first["inside"].clone();
            out["total"] = first["total"].clone();
            if !multi_region {
                out["fraction"] = first["fraction"].clone();
                out["cells"] = first["cells"].clone();
            }
        }
        self.axisym_note(&p, rev, &mut out);
        self.decorate(&mut out, &p);
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integrate_works_on_both_sides_of_interior_sheets_and_geometry_names_exposes_sheet_edges() {
        let mut e = Engine::new();
        let mut call =
            |cmd: &str, args: Value| -> Value { e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}")) };
        call("project_new", json!({ "title": "3D sheet integrate", "dim": 3, "h": 40e-6 }));
        call("add_box", json!({ "name": "sub", "min": [-100e-6, -100e-6, -80e-6], "max": [100e-6, 100e-6, 0.0] }));
        call("add_box", json!({ "name": "vac", "min": [-100e-6, -100e-6, 0.0], "max": [100e-6, 100e-6, 80e-6] }));
        call(
            "add_polygons",
            json!({
                "name": "pad_1_poly",
                "polygons": [[[-40e-6, -40e-6], [40e-6, -40e-6], [40e-6, 40e-6], [-40e-6, 40e-6]]]
            }),
        );
        call("add_sheet", json!({ "name": "pad_1", "input": "pad_1_poly", "z": 0.0 }));
        call("add_rect", json!({ "name": "bridge_rect", "min": [-20e-6, -20e-6], "max": [20e-6, 20e-6] }));
        call("add_sheet", json!({ "name": "bridge", "input": "bridge_rect", "z": 30e-6 }));
        call(
            "add_overlay",
            json!({
                "regions": [
                    { "name": "substrate", "input": "sub" },
                    { "name": "vacuum", "input": "vac" }
                ]
            }),
        );

        let names = call("geometry_names", json!({}));
        let bnds: Vec<&str> = names["boundaries"].as_array().unwrap().iter().map(|v| v.as_str().unwrap()).collect();
        assert!(bnds.contains(&"pad_1") && bnds.contains(&"pad_1:edge"), "boundaries: {bnds:?}");
        assert!(bnds.contains(&"bridge") && bnds.contains(&"bridge:edge"), "boundaries: {bnds:?}");

        call("add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
        call("set_material", json!({ "physics": "dfs", "region": "substrate", "material": { "k": 10.0 } }));
        call("set_material", json!({ "physics": "dfs", "region": "vacuum", "material": { "k": 1.0 } }));
        call(
            "add_condition",
            json!({ "physics": "dfs", "on": "pad_1", "kind": "temperature", "params": { "value": 1.0 } }),
        );
        call(
            "add_condition",
            json!({ "physics": "dfs", "on": "outer", "kind": "temperature", "params": { "value": 0.0 } }),
        );
        call("solve_run", json!({}));

        // 1. Sheet on substrate|vacuum interface (z = 0): side="substrate" vs side="vacuum"
        let pad_area = 80e-6 * 80e-6;
        let r_sub = call("integrate", json!({ "expr": "nz", "boundary": "pad_1", "side": "substrate" }));
        let r_vac = call("integrate", json!({ "expr": "nz", "boundary": "pad_1", "side": "vacuum" }));
        // Out of substrate (-z side) points in +z (+pad_area); out of vacuum (+z side) points in -z (-pad_area)
        assert!((r_sub["measure"].as_f64().unwrap() - pad_area).abs() < 1e-12 * pad_area);
        assert!((r_vac["measure"].as_f64().unwrap() - pad_area).abs() < 1e-12 * pad_area);
        assert!((r_sub["value"].as_f64().unwrap() - pad_area).abs() < 1e-11 * pad_area);
        assert!((r_vac["value"].as_f64().unwrap() + pad_area).abs() < 1e-11 * pad_area);

        // Material property k differs across pad_1 (10 in substrate, 1 in vacuum)
        let k_sub = call("integrate", json!({ "expr": "k", "boundary": "pad_1", "side": "substrate" }));
        let k_vac = call("integrate", json!({ "expr": "k", "boundary": "pad_1", "side": "vacuum" }));
        assert!((k_sub["value"].as_f64().unwrap() - 10.0 * pad_area).abs() < 1e-11 * pad_area);
        assert!((k_vac["value"].as_f64().unwrap() - 1.0 * pad_area).abs() < 1e-11 * pad_area);

        // 2. Sheet embedded inside homogeneous vacuum (z = 30e-6, rb == ra): side="-z", side="+z", and side="vacuum"
        let br_area = 40e-6 * 40e-6;
        let br_mz = call("integrate", json!({ "expr": "nz", "boundary": "bridge", "side": "-z" }));
        let br_pz = call("integrate", json!({ "expr": "nz", "boundary": "bridge", "side": "+z" }));
        let br_vac = call("integrate", json!({ "expr": "nz", "boundary": "bridge", "side": "vacuum" }));
        assert!((br_mz["value"].as_f64().unwrap() - br_area).abs() < 1e-11 * br_area);
        assert!((br_pz["value"].as_f64().unwrap() + br_area).abs() < 1e-11 * br_area);
        assert!((br_vac["value"].as_f64().unwrap() - br_area).abs() < 1e-11 * br_area);
    }

    #[test]
    fn slice_grid_and_binary_extractors_match_probe_and_fields() {
        let mut e = Engine::new();
        let mut call =
            |cmd: &str, args: Value| -> Value { e.call(cmd, &args).unwrap_or_else(|err| panic!("{cmd}: {err}")) };
        call("project_new", json!({ "title": "SliceGrid 2D", "dim": 2, "h": 0.25 }));
        call("add_rect", json!({ "name": "box", "min": [0.0, 0.0], "max": [1.0, 1.0] }));
        call("add_overlay", json!({ "regions": [{ "name": "dom", "input": "box" }] }));
        call("add_physics", json!({ "physics": "dfs", "study": "heat_stationary", "order": 1 }));
        call("set_material", json!({ "physics": "dfs", "region": "dom", "material": { "k": 1.0 } }));
        call(
            "add_condition",
            json!({ "physics": "dfs", "on": "box.bottom", "kind": "temperature", "params": { "value": 0.0 } }),
        );
        call(
            "add_condition",
            json!({ "physics": "dfs", "on": "box.top", "kind": "temperature", "params": { "value": 10.0 } }),
        );
        call("solve_run", json!({}));

        let grid_json =
            call("slice_grid", json!({ "expr": "T", "nx": 5, "ny": 4, "bounds": [[0.1, 0.1], [0.9, 0.9]] }));
        assert_eq!(grid_json["shape"], json!([4, 5]));
        assert_eq!(grid_json["complex"], json!(false));
        let uc = grid_json["u_coords"].as_array().unwrap();
        let vc = grid_json["v_coords"].as_array().unwrap();
        let vals = grid_json["values"].as_array().unwrap();
        assert_eq!(vals.len(), 20);
        for (j, yv) in vc.iter().enumerate() {
            let z = yv.as_f64().unwrap();
            for (i, xv) in uc.iter().enumerate() {
                let x = xv.as_f64().unwrap();
                let pr = call("probe", json!({ "expr": "T", "points": [[x, z]] }));
                let expected = pr["values"][0].as_f64().unwrap();
                let got = vals[j * 5 + i].as_f64().unwrap();
                assert!((got - expected).abs() < 1e-11, "mismatch at ({x}, {z}): got {got} expected {expected}");
            }
        }

        // Binary real slice_grid and complex slice_grid expression
        let bin = e
            .eval_slice_grid_binary(&json!({ "expr": "T", "nx": 5, "ny": 4, "bounds": [[0.1, 0.1], [0.9, 0.9]] }))
            .unwrap();
        assert_eq!(bin.dtype, "<f8");
        assert_eq!(bin.shape, vec![4, 5]);
        assert_eq!(bin.bytes.len(), 20 * 8);
        for (k, val) in vals.iter().enumerate().take(20) {
            let v = f64::from_le_bytes(bin.bytes[k * 8..(k + 1) * 8].try_into().unwrap());
            assert!((v - val.as_f64().unwrap()).abs() < 1e-13);
        }

        let bin_c = e.eval_slice_grid_binary(&json!({ "expr": "T + 2j * z", "nx": 3, "ny": 3 })).unwrap();
        assert_eq!(bin_c.dtype, "<c16");
        assert_eq!(bin_c.shape, vec![3, 3]);
        assert_eq!(bin_c.bytes.len(), 9 * 16);

        // Full untruncated field and mesh points
        let fbin = e.extract_field_array_binary(&json!({ "physics": "dfs", "field": "T" })).unwrap();
        assert_eq!(fbin.dtype, "<f8");
        assert!(fbin.bytes.len() == fbin.shape.iter().product::<usize>() * 8);
        let mbin = e.extract_mesh_points_binary(&json!({})).unwrap();
        assert_eq!(mbin.dtype, "<f8");
        assert_eq!(mbin.shape[1], 2);
        assert_eq!(mbin.bytes.len(), mbin.shape[0] * mbin.shape[1] * 8);
    }

    fn dense_solve(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
        let mut m = vec![0.0; n * (n + 1)];
        for r in 0..n {
            for c in 0..n {
                m[r * (n + 1) + c] = a[r * n + c];
            }
            m[r * (n + 1) + n] = b[r];
        }
        for col in 0..n {
            let piv =
                (col..n).max_by(|&i, &j| m[i * (n + 1) + col].abs().total_cmp(&m[j * (n + 1) + col].abs())).unwrap();
            for c in col..=n {
                m.swap(col * (n + 1) + c, piv * (n + 1) + c);
            }
            let d = m[col * (n + 1) + col];
            for r in (col + 1)..n {
                let f = m[r * (n + 1) + col] / d;
                for c in col..=n {
                    m[r * (n + 1) + c] -= f * m[col * (n + 1) + c];
                }
            }
        }
        let mut x = vec![0.0; n];
        for r in (0..n).rev() {
            let mut s = m[r * (n + 1) + n];
            for c in (r + 1)..n {
                s -= m[r * (n + 1) + c] * x[c];
            }
            x[r] = s / m[r * (n + 1) + r];
        }
        x
    }

    fn project_hp_h1_3d(
        mesh: &MixedDiscretisation,
        dm: &HpDofMap,
        order: u8,
        f: impl Fn(f64, f64, f64) -> [C; 3],
    ) -> (Vec<f64>, Vec<f64>) {
        let n1 = dm.n_dofs;
        let mask = vec![1.0; mesh.n_cells()];
        let m_csr = femcore::hp::assemble::assemble_h1_scalar_mass(mesh, dm, &mask);
        let mut m_dense = vec![0.0; n1 * n1];
        for r in 0..n1 {
            let (cols, vals_r) = m_csr.row(r);
            for (&col, &val) in cols.iter().zip(vals_r) {
                m_dense[r * n1 + col as usize] = val;
            }
        }
        let mut rhs_re = [vec![0.0; n1], vec![0.0; n1], vec![0.0; n1]];
        let mut rhs_im = [vec![0.0; n1], vec![0.0; n1], vec![0.0; n1]];
        let qrule = femcore::hp::quad::hp_quad_rule(CellType::Tet, (2 * order + 2) as usize);
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        let (mut vals, mut grads) = (Vec::new(), Vec::new());
        for c in 0..mesh.n_cells() {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(mesh, c);
            let dofs = dm.cell_dofs(c);
            let ord = dm.cell_orders(mesh, c);
            let orient = dm.cell_orientation(c);
            vals.resize(dofs.len(), 0.0);
            grads.resize(dofs.len(), [0.0; 3]);
            for (&xi, &wq) in qrule.pts.iter().zip(&qrule.w) {
                let ev = iso.eval_into(&xi, &mut sn, &mut sdn);
                let w = wq * ev.det.abs();
                let u = f(ev.x[0], ev.x[1], ev.x[2]);
                femcore::hp::h1::eval_h1_into(mesh.cell_type(c), &ord, orient, xi, &mut vals, &mut grads);
                for (a, &gd) in dofs.iter().enumerate() {
                    let wp = w * vals[a];
                    for comp in 0..3 {
                        rhs_re[comp][gd] += wp * u[comp].re;
                        rhs_im[comp][gd] += wp * u[comp].im;
                    }
                }
            }
        }
        let mut re = vec![0.0; 3 * n1];
        let mut im = vec![0.0; 3 * n1];
        for comp in 0..3 {
            let sol_r = dense_solve(&m_dense, &rhs_re[comp], n1);
            let sol_i = dense_solve(&m_dense, &rhs_im[comp], n1);
            for d in 0..n1 {
                re[3 * d + comp] = sol_r[d];
                im[3 * d + comp] = sol_i[d];
            }
        }
        (re, im)
    }

    fn simplex_3d_monomial(a: u32, b: u32, c: u32) -> f64 {
        let mut v = 1.0_f64;
        for k in 1..=a {
            v *= k as f64;
        }
        for k in 1..=b {
            v *= k as f64;
        }
        for k in 1..=c {
            v *= k as f64;
        }
        for k in 1..=(a + b + c + 3) {
            v /= k as f64;
        }
        v
    }

    fn simplex_2d_monomial(a: u32, b: u32) -> f64 {
        let mut v = 1.0_f64;
        for k in 1..=a {
            v *= k as f64;
        }
        for k in 1..=b {
            v *= k as f64;
        }
        for k in 1..=(a + b + 2) {
            v /= k as f64;
        }
        v
    }

    #[test]
    fn hp_modal_order4_probe_line_cut_slice_and_integrals_exact() {
        use femcore::mesh::cells::CellMesh;
        use nyx_physics::{CellField, Field, SolveExtensions};

        let mut cm = CellMesh::<3>::new();
        cm.points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 1.0]];
        cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        cm.push_cell(CellType::Tet, &[1, 2, 4, 3], 2);
        cm.push_facet(&[0, 1, 2], 1);
        cm.push_facet(&[1, 2, 3], 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();

        let exact_u = |x: f64, y: f64, z: f64| -> [C; 3] {
            let ux = C::new(
                1.0 * x.powi(4) + 2.0 * x * x * y * z - 0.7 * y.powi(3) + 1.2 * z * z + 0.4,
                0.5 * x.powi(4) - 0.3 * x * x * y * z + 0.1,
            );
            let uy = C::new(0.6 * y.powi(4) + 1.5 * x.powi(3) * z + 0.8 * x * y - 0.3, -0.4 * y.powi(4) + 0.2 * x * z);
            let uz = C::new(-0.8 * z.powi(4) + 0.5 * x * y * y * z + 0.9 * x * x + 0.2, 0.9 * z.powi(4) - 0.5 * x * y);
            [ux, uy, uz]
        };

        // Exact analytic integrals over unit simplex Tet 0 (dom 1 = "core") and face core_bot (z = 0).
        let exact_terms_3d = [
            // (coeff, a, b, c) for each component real/imag polynomial
            (
                vec![(1.0, 4, 0, 0), (2.0, 2, 1, 1), (-0.7, 0, 3, 0), (1.2, 0, 0, 2), (0.4, 0, 0, 0)],
                vec![(0.5, 4, 0, 0), (-0.3, 2, 1, 1), (0.1, 0, 0, 0)],
            ),
            (
                vec![(0.6, 0, 4, 0), (1.5, 3, 0, 1), (0.8, 1, 1, 0), (-0.3, 0, 0, 0)],
                vec![(-0.4, 0, 4, 0), (0.2, 1, 0, 1)],
            ),
            (
                vec![(-0.8, 0, 0, 4), (0.5, 1, 2, 1), (0.9, 2, 0, 0), (0.2, 0, 0, 0)],
                vec![(0.9, 0, 0, 4), (-0.5, 1, 1, 0)],
            ),
        ];
        let mut exact_core_norm2 = 0.0_f64;
        for (re_terms, im_terms) in &exact_terms_3d {
            for terms in [re_terms, im_terms] {
                for &(c1, a1, b1, d1) in terms {
                    for &(c2, a2, b2, d2) in terms {
                        exact_core_norm2 += c1 * c2 * simplex_3d_monomial(a1 + a2, b1 + b2, d1 + d2);
                    }
                }
            }
        }
        let mut exact_core_ux_re = 0.0_f64;
        let mut exact_core_ux_im = 0.0_f64;
        for &(c1, a1, b1, d1) in &exact_terms_3d[0].0 {
            exact_core_ux_re += c1 * simplex_3d_monomial(a1, b1, d1);
        }
        for &(c1, a1, b1, d1) in &exact_terms_3d[0].1 {
            exact_core_ux_im += c1 * simplex_3d_monomial(a1, b1, d1);
        }

        // On core_bot (z = 0): outward normal is [0, 0, -1], so u . n = -uz(x, y, 0).
        // uz(x, y, 0) = (0.9 x^2 + 0.2) + i (-0.5 x y); also include y^4 / x^4 from norm2(u) (degree 8!).
        let exact_bot_flux_re = -(0.9 * simplex_2d_monomial(2, 0) + 0.2 * simplex_2d_monomial(0, 0));
        let exact_bot_flux_im = -(-0.5 * simplex_2d_monomial(1, 1));
        let exact_terms_bot = [
            (vec![(1.0, 4, 0), (-0.7, 0, 3), (0.4, 0, 0)], vec![(0.5, 4, 0), (0.1, 0, 0)]),
            (vec![(0.6, 0, 4), (0.8, 1, 1), (-0.3, 0, 0)], vec![(-0.4, 0, 4)]),
            (vec![(0.9, 2, 0), (0.2, 0, 0)], vec![(-0.5, 1, 1)]),
        ];
        let mut exact_bot_norm2 = 0.0_f64;
        for (re_terms, im_terms) in &exact_terms_bot {
            for terms in [re_terms, im_terms] {
                for &(c1, a1, b1) in terms {
                    for &(c2, a2, b2) in terms {
                        exact_bot_norm2 += c1 * c2 * simplex_2d_monomial(a1 + a2, b1 + b2);
                    }
                }
            }
        }
        // Degree-4 pure polynomial boundary integral (ux(x, y, 0) * nx? Wait: use ux on core_bot too!).
        let exact_bot_ux_re = 1.0 * simplex_2d_monomial(4, 0) - 0.7 * simplex_2d_monomial(0, 3) + 0.4 * 0.5;
        let exact_bot_ux_im = 0.5 * simplex_2d_monomial(4, 0) + 0.1 * 0.5;

        let hp_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::H1, 4);
        let (hp_re, hp_im) = project_hp_h1_3d(&md, &hp_dm, 4, exact_u);

        // Coarse P2-sampled cell fields matching hp_solid.rs.
        let p2_space = LagrangeSpace::Order2Serendipity;
        let p2_dm = MixedLagrangeDofMap::new(&md, p2_space);
        let stride = md.max_lagrange_nloc(p2_space);
        let nc = md.n_cells();
        let mut cf_re = [vec![0.0; nc * stride], vec![0.0; nc * stride], vec![0.0; nc * stride]];
        let mut cf_im = [vec![0.0; nc * stride], vec![0.0; nc * stride], vec![0.0; nc * stride]];
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for c in 0..nc {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(&md, c);
            let refs = femcore::fem_mixed::lagrange_ref_nodes(md.cell_type(c), p2_space);
            for (a, xi) in refs.iter().enumerate() {
                let x = iso.eval_into(xi, &mut sn, &mut sdn).x;
                let u = exact_u(x[0], x[1], x[2]);
                for comp in 0..3 {
                    cf_re[comp][c * stride + a] = u[comp].re;
                    cf_im[comp][c * stride + a] = u[comp].im;
                }
            }
        }
        let make_sol = || nyx_physics::Solution {
            label: "mode 1".into(),
            fields: vec![Field::scalar("Re ux", "m", vec![0.0; p2_dm.n_dofs]).with_sample_order(2)],
            value: Some(1.0e9),
            eigenvalue: Some([1.0e9, 0.0]),
            cell_fields: ["ux", "uy", "uz"]
                .iter()
                .enumerate()
                .map(|(k, nm)| CellField {
                    name: (*nm).into(),
                    unit: "m".into(),
                    nloc: stride,
                    re: cf_re[k].clone(),
                    im: cf_im[k].clone(),
                    sample_order: Some(2),
                })
                .collect(),
        };

        let hp_data = HpModalData {
            space: HpFieldSpace::H1,
            order: 4,
            n_comp: 3,
            cell_orders: Vec::new(),
            vkey: Vec::new(),
            solutions: vec![HpModalSolution {
                names: vec!["ux".into(), "uy".into(), "uz".into()],
                unit: "m".into(),
                re: hp_re,
                im: hp_im,
            }],
        };

        let res_hp = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            order: 4,
            dim: 3,
            dofs: 3 * hp_dm.n_dofs,
            solutions: vec![make_sol()],
            extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
            ..Default::default()
        };
        let res_p2 = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            order: 2,
            dim: 3,
            dofs: 3 * p2_dm.n_dofs,
            solutions: vec![make_sol()],
            ..Default::default()
        };

        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "hp_reduce_test", "dim": 3, "h": 1.0 })).unwrap();
        e.call("add_box", &json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] })).unwrap();
        e.call("add_overlay", &json!({ "regions": [{ "name": "core", "input": "box" }] })).unwrap();
        let ev = Arc::new(
            geom::eval::Evaluator::new()
                .eval_with_assets(&e.project.geometry, geom::eval::Tier::Complex, &e.project.plc_assets)
                .unwrap(),
        );
        let labels = geom::labels::LabelMap {
            domains: vec![
                geom::labels::DomainLabel {
                    id: 1,
                    name: "core".into(),
                    region: 0,
                    kind: geom::model::RegionKind::Material,
                    pinned: false,
                },
                geom::labels::DomainLabel {
                    id: 2,
                    name: "clad".into(),
                    region: 1,
                    kind: geom::model::RegionKind::Material,
                    pinned: false,
                },
            ],
            boundaries: vec![
                geom::labels::BoundaryLabel { id: 1, name: "core_bot".into(), entities: vec![0], pinned: false },
                geom::labels::BoundaryLabel { id: 2, name: "core_diag".into(), entities: vec![1], pinned: false },
            ],
            groups: Vec::new(),
            sheet_thickness_m: Default::default(),
            sheet_etch_depth_m: Default::default(),
            boundary_layers: Default::default(),
        };
        let model = Arc::new(MeshedModel::from_mixed_swept(md, ev, labels, None).unwrap());
        e.results.insert(
            "sms_hp".into(),
            crate::engine::Stored {
                result: Arc::new(res_hp),
                key: String::new(),
                job: 0,
                at: std::time::Instant::now(),
                model: model.clone(),
                run: None,
            },
        );
        e.results.insert(
            "sms_p2".into(),
            crate::engine::Stored {
                result: Arc::new(res_p2),
                key: String::new(),
                job: 0,
                at: std::time::Instant::now(),
                model,
                run: None,
            },
        );

        let f_meta = e.call("field", &json!({ "physics": "sms_hp", "name": "ux" })).unwrap();
        assert_eq!(f_meta["source"], json!("hp_modal"));
        assert_eq!(f_meta["order"], json!(4));
        assert_eq!(f_meta["complex"], json!(true));

        // 1. probe on both tets (exact quartic recovery vs coarse P2 error).
        let pts = vec![vec![0.35, 0.25, 0.15], vec![0.12, 0.61, 0.18], vec![0.55, 0.50, 0.45]];
        let pr_hp = e.call("probe", &json!({ "physics": "sms_hp", "expr": "ux", "points": pts })).unwrap();
        let pr_p2 = e.call("probe", &json!({ "physics": "sms_p2", "expr": "ux", "points": pts })).unwrap();
        let pr_re = e.call("probe", &json!({ "physics": "sms_hp", "expr": "Re ux", "points": pts })).unwrap();
        let pr_im = e.call("probe", &json!({ "physics": "sms_hp", "expr": "Im ux", "points": pts })).unwrap();
        let pr_nm = e.call("probe", &json!({ "physics": "sms_hp", "expr": "|u|", "points": pts })).unwrap();
        let mut max_p2_err = 0.0_f64;
        for (i, pt) in pts.iter().enumerate() {
            let ex = exact_u(pt[0], pt[1], pt[2]);
            let ex_norm = (ex[0].norm_sqr() + ex[1].norm_sqr() + ex[2].norm_sqr()).sqrt();
            let got_re = pr_hp["values"][i].as_f64().unwrap();
            let got_im = pr_hp["im"][i].as_f64().unwrap();
            assert!((got_re - ex[0].re).abs() < 1e-12, "probe re err at {i}: {got_re} vs {}", ex[0].re);
            assert!((got_im - ex[0].im).abs() < 1e-12, "probe im err at {i}: {got_im} vs {}", ex[0].im);
            assert!((pr_re["values"][i].as_f64().unwrap() - ex[0].re).abs() < 1e-12);
            assert!((pr_im["values"][i].as_f64().unwrap() - ex[0].im).abs() < 1e-12);
            assert!((pr_nm["values"][i].as_f64().unwrap() - ex_norm).abs() < 1e-12);
            max_p2_err = max_p2_err.max((pr_p2["values"][i].as_f64().unwrap() - ex[0].re).abs());
        }
        assert!(max_p2_err > 1e-2, "expected P2 subsampling error > 1e-2, got {max_p2_err}");

        // 2. line_cut across both tets.
        let lc = e
            .call(
                "line_cut",
                &json!({ "physics": "sms_hp", "expr": "uz", "from": [0.1, 0.1, 0.1], "to": [0.6, 0.5, 0.5], "n": 11 }),
            )
            .unwrap();
        for i in 0..11 {
            if lc["inside"][i].as_bool().unwrap() {
                let t = i as f64 / 10.0;
                let ex = exact_u(0.1 + 0.5 * t, 0.1 + 0.4 * t, 0.1 + 0.4 * t)[2];
                assert!((lc["values"][i].as_f64().unwrap() - ex.re).abs() < 1e-12);
                assert!((lc["im"][i].as_f64().unwrap() - ex.im).abs() < 1e-12);
            }
        }

        // 3. slice_grid on z = 0.2.
        let sg = e
            .call(
                "slice_grid",
                &json!({
                    "physics": "sms_hp", "expr": "uy", "plane": "xy", "offset": 0.2,
                    "bounds": [[0.05, 0.05], [0.65, 0.65]], "nx": 4, "ny": 4
                }),
            )
            .unwrap();
        let uc = sg["u_coords"].as_array().unwrap();
        let vc = sg["v_coords"].as_array().unwrap();
        for (j, yv) in vc.iter().enumerate() {
            for (i, xv) in uc.iter().enumerate() {
                let idx = j * 4 + i;
                if sg["inside"][idx].as_bool().unwrap() {
                    let ex = exact_u(xv.as_f64().unwrap(), yv.as_f64().unwrap(), 0.2)[1];
                    assert!((sg["values"][idx].as_f64().unwrap() - ex.re).abs() < 1e-12);
                    assert!((sg["im"][idx].as_f64().unwrap() - ex.im).abs() < 1e-12);
                }
            }
        }

        // 4. Volume integrate (single, batch, by_region, confinement) on degree-8 norm2(u) and complex ux.
        let int_hp =
            e.call("integrate", &json!({ "physics": "sms_hp", "expr": "norm2(u)", "region": "core" })).unwrap();
        let int_p2 =
            e.call("integrate", &json!({ "physics": "sms_p2", "expr": "norm2(u)", "region": "core" })).unwrap();
        let got_n2 = int_hp["value"].as_f64().unwrap();
        let rel_n2 = (got_n2 - exact_core_norm2).abs() / exact_core_norm2;
        assert!(rel_n2 < 1e-12, "volume norm2 rel err = {rel_n2:e} (got {got_n2} vs {exact_core_norm2})");
        let p2_rel_n2 = (int_p2["value"].as_f64().unwrap() - exact_core_norm2).abs() / exact_core_norm2;
        assert!(p2_rel_n2 > 1e-2, "expected P2 norm2 rel err > 1e-2, got {p2_rel_n2}");

        let batch = e
            .call(
                "integrate",
                &json!({ "physics": "sms_hp", "expr": ["ux", "norm2(u)"], "solutions": [0], "by_region": true }),
            )
            .unwrap();
        let core_ux = &batch["regions"]["core"][0];
        assert!((core_ux[0].as_f64().unwrap() - exact_core_ux_re).abs() < 1e-12);
        assert!((core_ux[1].as_f64().unwrap() - exact_core_ux_im).abs() < 1e-12);
        assert!((batch["regions"]["core"][1].as_f64().unwrap() - exact_core_norm2).abs() / exact_core_norm2 < 1e-12);
        let total_n2 = batch["values"][1].as_f64().unwrap();

        let conf = e
            .call("confinement", &json!({ "physics": "sms_hp", "fields": ["ux", "uy", "uz"], "region": "core" }))
            .unwrap();
        assert!((conf["fraction"].as_f64().unwrap() - exact_core_norm2 / total_n2).abs() < 1e-12);

        // 5. Boundary integrate (single & batch) on core_bot: degree-4 ux, flux u.n, and degree-8 norm2(u).
        let b_ux = e.call("integrate", &json!({ "physics": "sms_hp", "expr": "ux", "boundary": "core_bot" })).unwrap();
        assert!((b_ux["value"][0].as_f64().unwrap() - exact_bot_ux_re).abs() < 1e-12);
        assert!((b_ux["value"][1].as_f64().unwrap() - exact_bot_ux_im).abs() < 1e-12);

        let b_n2_hp =
            e.call("integrate", &json!({ "physics": "sms_hp", "expr": "norm2(u)", "boundary": "core_bot" })).unwrap();
        let b_n2_p2 =
            e.call("integrate", &json!({ "physics": "sms_p2", "expr": "norm2(u)", "boundary": "core_bot" })).unwrap();
        let got_bn2 = b_n2_hp["value"].as_f64().unwrap();
        assert!(
            (got_bn2 - exact_bot_norm2).abs() / exact_bot_norm2 < 1e-12,
            "boundary norm2 rel err = {:e}",
            (got_bn2 - exact_bot_norm2).abs() / exact_bot_norm2
        );
        assert!(
            (b_n2_p2["value"].as_f64().unwrap() - exact_bot_norm2).abs() / exact_bot_norm2 > 1e-2,
            "expected P2 boundary norm2 error > 1e-2"
        );

        let b_batch = e
            .call(
                "integrate",
                &json!({
                    "physics": "sms_hp",
                    "expr": ["ux * nx + uy * ny + uz * nz", "norm2(u)"],
                    "boundary": "core_bot",
                    "solutions": [0]
                }),
            )
            .unwrap();
        let flux = &b_batch["values"][0];
        assert!((flux[0].as_f64().unwrap() - exact_bot_flux_re).abs() < 1e-12);
        assert!((flux[1].as_f64().unwrap() - exact_bot_flux_im).abs() < 1e-12);
        assert!((b_batch["values"][1].as_f64().unwrap() - exact_bot_norm2).abs() / exact_bot_norm2 < 1e-12);

        // 6. extremum reads full HpModal values rather than zeroed scratch buffers.
        let ext = e
            .call("extremum", &json!({ "physics": "sms_hp", "expr": "Re ux", "region": "core", "op": "max" }))
            .unwrap();
        // At vertex (0, 0, 1), Re ux = 1.2 * 1^2 + 0.4 = 1.6 (larger than 1.4 at (1, 0, 0)).
        assert!((ext["value"].as_f64().unwrap() - 1.6).abs() < 1e-12, "ext = {ext}");
    }

    fn project_hp_hcurl_3d(
        mesh: &MixedDiscretisation,
        dm: &HpDofMap,
        order: u8,
        f: impl Fn(f64, f64, f64) -> [C; 3],
    ) -> (Vec<f64>, Vec<f64>) {
        let n = dm.n_dofs;
        let nc = mesh.n_cells();
        let zeros = vec![0.0; nc];
        let ones = vec![1.0; nc];
        let (_, m_csr) = femcore::hp::assemble::assemble_hcurl_3d(mesh, dm, &zeros, &ones);
        let mut m_dense = vec![0.0; n * n];
        for r in 0..n {
            let (cols, vals_r) = m_csr.row(r);
            for (&col, &val) in cols.iter().zip(vals_r) {
                m_dense[r * n + col as usize] = val;
            }
        }
        let mut rhs_re = vec![0.0; n];
        let mut rhs_im = vec![0.0; n];
        let qrule = femcore::hp::quad::hp_quad_rule(CellType::Tet, (2 * order + 2) as usize);
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        let (mut wv, mut cv) = (Vec::new(), Vec::new());
        for ci in 0..nc {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(mesh, ci);
            let dofs = dm.cell_dofs(ci);
            let ord = dm.cell_orders(mesh, ci);
            let orient = dm.cell_orientation(ci);
            wv.resize(dofs.len(), [0.0; 3]);
            cv.resize(dofs.len(), [0.0; 3]);
            for (&xi, &wq) in qrule.pts.iter().zip(&qrule.w) {
                let jac = iso.eval_safe_into(&xi, &mut sn, &mut sdn);
                let w = wq * jac.det.abs();
                let ev = f(jac.x[0], jac.x[1], jac.x[2]);
                femcore::hp::hcurl::eval_hcurl_into(mesh.cell_type(ci), &ord, orient, xi, &mut wv, &mut cv);
                for (a, &gd) in dofs.iter().enumerate() {
                    let wp = jac.covariant_piola(wv[a]);
                    rhs_re[gd] += w * (wp[0] * ev[0].re + wp[1] * ev[1].re + wp[2] * ev[2].re);
                    rhs_im[gd] += w * (wp[0] * ev[0].im + wp[1] * ev[1].im + wp[2] * ev[2].im);
                }
            }
        }
        let diag_inv_sqrt: Vec<f64> = (0..n).map(|i| 1.0 / m_dense[i * n + i].sqrt()).collect();
        let mut m_scaled = vec![0.0; n * n];
        for r in 0..n {
            for col in 0..n {
                m_scaled[r * n + col] = diag_inv_sqrt[r] * m_dense[r * n + col] * diag_inv_sqrt[col];
            }
        }
        let solve_ref = |b: &[f64]| -> Vec<f64> {
            let bs: Vec<f64> = (0..n).map(|i| diag_inv_sqrt[i] * b[i]).collect();
            let mut y = dense_solve(&m_scaled, &bs, n);
            let mut res = vec![0.0; n];
            for r in 0..n {
                let mut acc = bs[r];
                for col in 0..n {
                    acc -= m_scaled[r * n + col] * y[col];
                }
                res[r] = acc;
            }
            let dy = dense_solve(&m_scaled, &res, n);
            for i in 0..n {
                y[i] += dy[i];
            }
            (0..n).map(|i| diag_inv_sqrt[i] * y[i]).collect()
        };
        (solve_ref(&rhs_re), solve_ref(&rhs_im))
    }

    #[test]
    fn hp_modal_hcurl_order4_e_and_h_probe_line_cut_and_integrals_exact() {
        use femcore::mesh::cells::CellMesh;
        use nyx_physics::{CellField, Field, SolveExtensions};

        let mut cm = CellMesh::<3>::new();
        cm.points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 1.0]];
        cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        cm.push_cell(CellType::Tet, &[1, 2, 4, 3], 2);
        cm.push_facet(&[0, 1, 2], 1);
        cm.push_facet(&[1, 2, 3], 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();

        let freq_hz = 1.0e9_f64;
        let omega = 2.0 * std::f64::consts::PI * freq_hz;
        let mu_core = 2.5_f64;
        let mu_clad = 1.0_f64;
        let h_fac = C::new(0.0, 1.0 / (omega * femcore::optical::MU0));

        // Exact complex degree-3 polynomial E(x, y, z) in P_3^3 subset N_4(Tet), with non-zero curl.
        let ex_re: &[(f64, u32, u32, u32)] = &[(1.2, 3, 0, 0), (-0.8, 0, 2, 1), (0.5, 0, 0, 2), (0.4, 0, 0, 0)];
        let ex_im: &[(f64, u32, u32, u32)] = &[(0.6, 1, 2, 0), (-0.3, 0, 0, 3), (0.2, 0, 0, 0)];
        let ey_re: &[(f64, u32, u32, u32)] = &[(0.9, 0, 3, 0), (1.1, 2, 0, 1), (-0.7, 1, 0, 0), (0.3, 0, 0, 0)];
        let ey_im: &[(f64, u32, u32, u32)] = &[(-0.5, 3, 0, 0), (0.4, 0, 1, 1), (0.1, 0, 0, 0)];
        let ez_re: &[(f64, u32, u32, u32)] = &[(-0.7, 0, 0, 3), (1.3, 1, 1, 1), (0.6, 2, 0, 0), (-0.2, 0, 0, 0)];
        let ez_im: &[(f64, u32, u32, u32)] = &[(0.8, 0, 3, 0), (-0.6, 1, 1, 0), (0.3, 0, 0, 0)];

        type Poly = Vec<(f64, u32, u32, u32)>;
        let eval_p = |p: &[(f64, u32, u32, u32)], x: f64, y: f64, z: f64| -> f64 {
            p.iter().map(|&(c0, a, b, d)| c0 * x.powi(a as i32) * y.powi(b as i32) * z.powi(d as i32)).sum()
        };
        let deriv_p = |p: &[(f64, u32, u32, u32)], ax: usize| -> Poly {
            p.iter()
                .filter_map(|&(c0, a, b, d)| match ax {
                    0 if a > 0 => Some((c0 * a as f64, a - 1, b, d)),
                    1 if b > 0 => Some((c0 * b as f64, a, b - 1, d)),
                    2 if d > 0 => Some((c0 * d as f64, a, b, d - 1)),
                    _ => None,
                })
                .collect()
        };
        let sub_p = |a: &[(f64, u32, u32, u32)], b: &[(f64, u32, u32, u32)]| -> Poly {
            let mut out = a.to_vec();
            out.extend(b.iter().map(|&(c0, i, j, k)| (-c0, i, j, k)));
            out
        };
        let mul_p = |a: &[(f64, u32, u32, u32)], b: &[(f64, u32, u32, u32)]| -> Poly {
            let mut out = Vec::with_capacity(a.len() * b.len());
            for &(c1, a1, b1, d1) in a {
                for &(c2, a2, b2, d2) in b {
                    out.push((c1 * c2, a1 + a2, b1 + b2, d1 + d2));
                }
            }
            out
        };
        let int_tet = |p: &[(f64, u32, u32, u32)]| -> f64 {
            p.iter().map(|&(c0, a, b, d)| c0 * simplex_3d_monomial(a, b, d)).sum()
        };
        let int_bot = |p: &[(f64, u32, u32, u32)]| -> f64 {
            p.iter().filter(|&&(_, _, _, d)| d == 0).map(|&(c0, a, b, _)| c0 * simplex_2d_monomial(a, b)).sum()
        };

        let cx_re = sub_p(&deriv_p(ez_re, 1), &deriv_p(ey_re, 2));
        let cx_im = sub_p(&deriv_p(ez_im, 1), &deriv_p(ey_im, 2));
        let cy_re = sub_p(&deriv_p(ex_re, 2), &deriv_p(ez_re, 0));
        let cy_im = sub_p(&deriv_p(ex_im, 2), &deriv_p(ez_im, 0));
        let cz_re = sub_p(&deriv_p(ey_re, 0), &deriv_p(ex_re, 1));
        let cz_im = sub_p(&deriv_p(ey_im, 0), &deriv_p(ex_im, 1));

        let exact_e = |x: f64, y: f64, z: f64| -> [C; 3] {
            [
                C::new(eval_p(ex_re, x, y, z), eval_p(ex_im, x, y, z)),
                C::new(eval_p(ey_re, x, y, z), eval_p(ey_im, x, y, z)),
                C::new(eval_p(ez_re, x, y, z), eval_p(ez_im, x, y, z)),
            ]
        };
        let exact_h = |x: f64, y: f64, z: f64, mu_r: f64| -> [C; 3] {
            let scale = h_fac * (1.0 / mu_r);
            [
                C::new(eval_p(&cx_re, x, y, z), eval_p(&cx_im, x, y, z)) * scale,
                C::new(eval_p(&cy_re, x, y, z), eval_p(&cy_im, x, y, z)) * scale,
                C::new(eval_p(&cz_re, x, y, z), eval_p(&cz_im, x, y, z)) * scale,
            ]
        };

        let exact_core_e2: f64 = [ex_re, ex_im, ey_re, ey_im, ez_re, ez_im].iter().map(|p| int_tet(&mul_p(p, p))).sum();
        let h_scale_core = 1.0 / (omega * femcore::optical::MU0 * mu_core);
        let exact_core_h2: f64 = [&cx_re, &cx_im, &cy_re, &cy_im, &cz_re, &cz_im]
            .iter()
            .map(|p| int_tet(&mul_p(p, p)) * h_scale_core * h_scale_core)
            .sum();

        // On core_bot (z = 0), outward normal is [0, 0, -1], so:
        //   ((Re E) x conj(H)) . n = -(Re Ex * conj(Hy) - Re Ey * conj(Hx))
        // with H = i * s * curl E => conj(H) = -i * s * (curl_re - i curl_im) = s * (-curl_im - i curl_re).
        let poynting_re_poly = sub_p(&mul_p(ey_re, &cx_im), &mul_p(ex_re, &cy_im));
        let poynting_im_poly = sub_p(&mul_p(ey_re, &cx_re), &mul_p(ex_re, &cy_re));
        // Sign check: -((ex_re * conj(hy)) - (ey_re * conj(hx)))
        //   Re: -(ex_re * (-s cy_im) - ey_re * (-s cx_im)) = s * (ex_re * cy_im - ey_re * cx_im)
        //   Im: -(ex_re * (-s cy_re) - ey_re * (-s cx_re)) = s * (ex_re * cy_re - ey_re * cx_re)
        let exact_poynt_re = -h_scale_core * int_bot(&poynting_re_poly);
        let exact_poynt_im = -h_scale_core * int_bot(&poynting_im_poly);

        let hp_dm = HpDofMap::uniform(&md, femcore::hp::HpSpace::HCurl, 4);
        let (hp_re, hp_im) = project_hp_hcurl_3d(&md, &hp_dm, 4, exact_e);

        // Coarse P2-sampled cell fields matching hp_cavity.rs.
        let p2_space = LagrangeSpace::Order2Serendipity;
        let p2_dm = MixedLagrangeDofMap::new(&md, p2_space);
        let stride = md.max_lagrange_nloc(p2_space);
        let nc = md.n_cells();
        let mut cf_re = [vec![0.0; nc * stride], vec![0.0; nc * stride], vec![0.0; nc * stride]];
        let mut cf_im = [vec![0.0; nc * stride], vec![0.0; nc * stride], vec![0.0; nc * stride]];
        let (mut sn, mut sdn) = (Vec::new(), Vec::new());
        for c in 0..nc {
            let iso = femcore::fem_mixed::IsoparametricCell::from_mesh(&md, c);
            let refs = femcore::fem_mixed::lagrange_ref_nodes(md.cell_type(c), p2_space);
            for (a, xi) in refs.iter().enumerate() {
                let x = iso.eval_into(xi, &mut sn, &mut sdn).x;
                let ev = exact_e(x[0], x[1], x[2]);
                for comp in 0..3 {
                    cf_re[comp][c * stride + a] = ev[comp].re;
                    cf_im[comp][c * stride + a] = ev[comp].im;
                }
            }
        }
        let make_sol = |val: Option<f64>| nyx_physics::Solution {
            label: "mode 1".into(),
            fields: vec![Field::scalar("Re Ex", "a.u.", vec![0.0; p2_dm.n_dofs]).with_sample_order(2)],
            value: val,
            eigenvalue: val.map(|f| [f, 0.0]),
            cell_fields: ["Ex", "Ey", "Ez"]
                .iter()
                .enumerate()
                .map(|(k, nm)| CellField {
                    name: (*nm).into(),
                    unit: "a.u.".into(),
                    nloc: stride,
                    re: cf_re[k].clone(),
                    im: cf_im[k].clone(),
                    sample_order: Some(2),
                })
                .collect(),
        };

        let hp_data = HpModalData {
            space: HpFieldSpace::HCurl,
            order: 4,
            n_comp: 1,
            cell_orders: Vec::new(),
            vkey: Vec::new(),
            solutions: vec![HpModalSolution { names: vec!["E".into()], unit: "a.u.".into(), re: hp_re, im: hp_im }],
        };

        let res_hp = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 4,
            dim: 3,
            dofs: hp_dm.n_dofs,
            solutions: vec![make_sol(Some(freq_hz))],
            extensions: Some(SolveExtensions { hp_modes: Some(hp_data.clone()), ..Default::default() }),
            ..Default::default()
        };
        let res_hp_nofreq = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 4,
            dim: 3,
            dofs: hp_dm.n_dofs,
            solutions: vec![make_sol(None)],
            extensions: Some(SolveExtensions { hp_modes: Some(hp_data), ..Default::default() }),
            ..Default::default()
        };
        let res_p2 = SolveResult {
            physics: "ems".into(),
            study: "cavity".into(),
            order: 2,
            dim: 3,
            dofs: p2_dm.n_dofs,
            solutions: vec![make_sol(Some(freq_hz))],
            ..Default::default()
        };

        let mut e = Engine::new();
        e.call("project_new", &json!({ "title": "hp_hcurl_reduce_test", "dim": 3, "h": 1.0 })).unwrap();
        e.call("add_box", &json!({ "name": "box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] })).unwrap();
        e.call("add_box", &json!({ "name": "box_clad", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] })).unwrap();
        e.call(
            "add_overlay",
            &json!({ "regions": [{ "name": "core", "input": "box" }, { "name": "clad", "input": "box_clad" }] }),
        )
        .unwrap();
        e.call("add_physics", &json!({ "physics": "ems", "study": "cavity", "order": 4 })).unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "core", "material": { "mu_r": mu_core } }))
            .unwrap();
        e.call("set_material", &json!({ "physics": "ems", "region": "clad", "material": { "mu_r": mu_clad } }))
            .unwrap();
        let ev = Arc::new(
            geom::eval::Evaluator::new()
                .eval_with_assets(&e.project.geometry, geom::eval::Tier::Complex, &e.project.plc_assets)
                .unwrap(),
        );
        let labels = geom::labels::LabelMap {
            domains: vec![
                geom::labels::DomainLabel {
                    id: 1,
                    name: "core".into(),
                    region: 0,
                    kind: geom::model::RegionKind::Material,
                    pinned: false,
                },
                geom::labels::DomainLabel {
                    id: 2,
                    name: "clad".into(),
                    region: 1,
                    kind: geom::model::RegionKind::Material,
                    pinned: false,
                },
            ],
            boundaries: vec![
                geom::labels::BoundaryLabel { id: 1, name: "core_bot".into(), entities: vec![0], pinned: false },
                geom::labels::BoundaryLabel { id: 2, name: "core_diag".into(), entities: vec![1], pinned: false },
            ],
            groups: Vec::new(),
            sheet_thickness_m: Default::default(),
            sheet_etch_depth_m: Default::default(),
            boundary_layers: Default::default(),
        };
        let model = Arc::new(MeshedModel::from_mixed_swept(md, ev, labels, None).unwrap());
        let insert_res = |eng: &mut Engine, key: &str, r: SolveResult| {
            eng.results.insert(
                key.into(),
                crate::engine::Stored {
                    result: Arc::new(r),
                    key: String::new(),
                    job: 0,
                    at: std::time::Instant::now(),
                    model: model.clone(),
                    run: None,
                },
            );
        };
        insert_res(&mut e, "ems_hp", res_hp);
        insert_res(&mut e, "ems_hp_nofreq", res_hp_nofreq);
        insert_res(&mut e, "ems_p2", res_p2);

        // 0. field metadata for E, Re E, Im E, H, Re H, Im H, |E|, |H|.
        for vec_name in ["E", "Re E", "Im E", "H", "Re H", "Im H"] {
            let meta = e.call("field", &json!({ "physics": "ems_hp", "name": vec_name })).unwrap();
            assert!(meta["components"]["x"].is_object(), "missing x component for {vec_name}: {meta}");
            assert!(meta["components"]["y"].is_object(), "missing y component for {vec_name}: {meta}");
            assert!(meta["components"]["z"].is_object(), "missing z component for {vec_name}: {meta}");
            assert_eq!(meta["components"]["x"]["source"], json!("hp_modal"));
            assert_eq!(meta["components"]["x"]["order"], json!(4));
        }
        let mag_e_meta = e.call("field", &json!({ "physics": "ems_hp", "name": "|E|" })).unwrap();
        assert_eq!(mag_e_meta["source"], json!("hp_modal"));
        let mag_h_meta = e.call("field", &json!({ "physics": "ems_hp", "name": "|H|" })).unwrap();
        assert_eq!(mag_h_meta["unit"], json!("A/m"));

        // Missing frequency cleanly errors for H*.
        let h_err = e.call("field", &json!({ "physics": "ems_hp_nofreq", "name": "Hx" })).unwrap_err().to_string();
        assert!(h_err.contains("eigenfrequency"), "unexpected error: {h_err}");

        // 1. probe E and H on both tets (core has mu_r=2.5, clad has mu_r=1.0).
        let pts = vec![vec![0.35, 0.25, 0.15], vec![0.12, 0.61, 0.18], vec![0.55, 0.50, 0.45]];
        let mus = [mu_core, mu_core, mu_clad];
        let pr_ex = e.call("probe", &json!({ "physics": "ems_hp", "expr": "Ex", "points": pts })).unwrap();
        let pr_ex_p2 = e.call("probe", &json!({ "physics": "ems_p2", "expr": "Ex", "points": pts })).unwrap();
        let pr_ne = e.call("probe", &json!({ "physics": "ems_hp", "expr": "|E|", "points": pts })).unwrap();
        let pr_re_ex = e.call("probe", &json!({ "physics": "ems_hp", "expr": "Re Ex", "points": pts })).unwrap();
        let pr_im_ex = e.call("probe", &json!({ "physics": "ems_hp", "expr": "Im Ex", "points": pts })).unwrap();
        let pr_hx = e.call("probe", &json!({ "physics": "ems_hp", "expr": "Hx", "points": pts })).unwrap();
        let pr_nh = e.call("probe", &json!({ "physics": "ems_hp", "expr": "|H|", "points": pts })).unwrap();
        let pr_re_hx = e.call("probe", &json!({ "physics": "ems_hp", "expr": "Re Hx", "points": pts })).unwrap();
        let pr_im_hx = e.call("probe", &json!({ "physics": "ems_hp", "expr": "Im Hx", "points": pts })).unwrap();
        let mut max_p2_err = 0.0_f64;
        for (i, pt) in pts.iter().enumerate() {
            let ee = exact_e(pt[0], pt[1], pt[2]);
            let hh = exact_h(pt[0], pt[1], pt[2], mus[i]);
            let ee_norm = (ee[0].norm_sqr() + ee[1].norm_sqr() + ee[2].norm_sqr()).sqrt();
            let hh_norm = (hh[0].norm_sqr() + hh[1].norm_sqr() + hh[2].norm_sqr()).sqrt();
            assert!((pr_ex["values"][i].as_f64().unwrap() - ee[0].re).abs() < 1e-12);
            assert!((pr_ex["im"][i].as_f64().unwrap() - ee[0].im).abs() < 1e-12);
            assert!((pr_re_ex["values"][i].as_f64().unwrap() - ee[0].re).abs() < 1e-12);
            assert!((pr_im_ex["values"][i].as_f64().unwrap() - ee[0].im).abs() < 1e-12);
            assert!((pr_ne["values"][i].as_f64().unwrap() - ee_norm).abs() < 1e-12);
            let h_tol = 1e-12 * hh_norm.max(1.0);
            assert!((pr_hx["values"][i].as_f64().unwrap() - hh[0].re).abs() < h_tol);
            assert!((pr_hx["im"][i].as_f64().unwrap() - hh[0].im).abs() < h_tol);
            assert!((pr_re_hx["values"][i].as_f64().unwrap() - hh[0].re).abs() < h_tol);
            assert!((pr_im_hx["values"][i].as_f64().unwrap() - hh[0].im).abs() < h_tol);
            assert!((pr_nh["values"][i].as_f64().unwrap() - hh_norm).abs() < h_tol);
            max_p2_err = max_p2_err.max((pr_ex_p2["values"][i].as_f64().unwrap() - ee[0].re).abs());
        }
        assert!(max_p2_err > 1e-2, "expected P2 Ex error > 1e-2, got {max_p2_err}");

        // 2. line_cut on Ez and Hy.
        let lc_e = e
            .call(
                "line_cut",
                &json!({ "physics": "ems_hp", "expr": "Ez", "from": [0.1, 0.1, 0.1], "to": [0.6, 0.5, 0.5], "n": 11 }),
            )
            .unwrap();
        let lc_h = e
            .call(
                "line_cut",
                &json!({ "physics": "ems_hp", "expr": "Hy", "from": [0.1, 0.1, 0.1], "to": [0.4, 0.3, 0.2], "n": 7 }),
            )
            .unwrap();
        for i in 0..11 {
            if lc_e["inside"][i].as_bool().unwrap() {
                let t = i as f64 / 10.0;
                let ee = exact_e(0.1 + 0.5 * t, 0.1 + 0.4 * t, 0.1 + 0.4 * t)[2];
                assert!((lc_e["values"][i].as_f64().unwrap() - ee.re).abs() < 1e-12);
                assert!((lc_e["im"][i].as_f64().unwrap() - ee.im).abs() < 1e-12);
            }
        }
        for i in 0..7 {
            if lc_h["inside"][i].as_bool().unwrap() {
                let t = i as f64 / 6.0;
                let hh = exact_h(0.1 + 0.3 * t, 0.1 + 0.2 * t, 0.1 + 0.1 * t, mu_core)[1];
                let h_tol = 1e-12 * hh.norm().max(1.0);
                assert!((lc_h["values"][i].as_f64().unwrap() - hh.re).abs() < h_tol);
                assert!((lc_h["im"][i].as_f64().unwrap() - hh.im).abs() < h_tol);
            }
        }

        // 3. slice_grid on z = 0.2.
        let sg = e
            .call(
                "slice_grid",
                &json!({
                    "physics": "ems_hp", "expr": "Ey", "plane": "xy", "offset": 0.2,
                    "bounds": [[0.05, 0.05], [0.65, 0.65]], "nx": 4, "ny": 4
                }),
            )
            .unwrap();
        let uc = sg["u_coords"].as_array().unwrap();
        let vc = sg["v_coords"].as_array().unwrap();
        for (j, yv) in vc.iter().enumerate() {
            for (i, xv) in uc.iter().enumerate() {
                let idx = j * 4 + i;
                if sg["inside"][idx].as_bool().unwrap() {
                    let ee = exact_e(xv.as_f64().unwrap(), yv.as_f64().unwrap(), 0.2)[1];
                    assert!((sg["values"][idx].as_f64().unwrap() - ee.re).abs() < 1e-12);
                    assert!((sg["im"][idx].as_f64().unwrap() - ee.im).abs() < 1e-12);
                }
            }
        }

        // 4. Volume integrate of |E|^2 and |H|^2 on core (exact to < 1e-12 while P2 has > 1e-2 error on |E|^2).
        let int_e2_hp =
            e.call("integrate", &json!({ "physics": "ems_hp", "expr": "norm2(E)", "region": "core" })).unwrap();
        let int_e2_p2 =
            e.call("integrate", &json!({ "physics": "ems_p2", "expr": "norm2(E)", "region": "core" })).unwrap();
        let int_h2_hp =
            e.call("integrate", &json!({ "physics": "ems_hp", "expr": "norm2(H)", "region": "core" })).unwrap();
        let rel_e2 = (int_e2_hp["value"].as_f64().unwrap() - exact_core_e2).abs() / exact_core_e2;
        let rel_h2 = (int_h2_hp["value"].as_f64().unwrap() - exact_core_h2).abs() / exact_core_h2;
        let p2_rel_e2 = (int_e2_p2["value"].as_f64().unwrap() - exact_core_e2).abs() / exact_core_e2;
        assert!(rel_e2 < 1e-12, "|E|^2 rel err = {rel_e2:e}");
        assert!(rel_h2 < 1e-12, "|H|^2 rel err = {rel_h2:e}");
        assert!(p2_rel_e2 > 1e-2, "expected P2 |E|^2 rel err > 1e-2, got {p2_rel_e2:e}");

        // 5. Boundary integrate of Poynting flux (Re E x conj(H)) . n on core_bot.
        let poynt_expr = "(re(Ey) * conj(Hz) - re(Ez) * conj(Hy)) * nx + (re(Ez) * conj(Hx) - re(Ex) * conj(Hz)) * ny + (re(Ex) * conj(Hy) - re(Ey) * conj(Hx)) * nz";
        let b_poynt =
            e.call("integrate", &json!({ "physics": "ems_hp", "expr": poynt_expr, "boundary": "core_bot" })).unwrap();
        let p_scale = exact_poynt_re.hypot(exact_poynt_im).max(1.0);
        let got_pr = b_poynt["value"][0].as_f64().unwrap();
        let got_pi = b_poynt["value"][1].as_f64().unwrap();
        assert!(
            (got_pr - exact_poynt_re).abs() / p_scale < 1e-12,
            "Poynting Re err = {:e} ({got_pr} vs {exact_poynt_re})",
            (got_pr - exact_poynt_re).abs() / p_scale
        );
        assert!(
            (got_pi - exact_poynt_im).abs() / p_scale < 1e-12,
            "Poynting Im err = {:e} ({got_pi} vs {exact_poynt_im})",
            (got_pi - exact_poynt_im).abs() / p_scale
        );
    }
}
