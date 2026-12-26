# SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
# Copyright (C) 2026 p-j-r
# __init__.pyi -- generated from Engine::catalog(); do not edit (`nyx api stubs --client`).
from __future__ import annotations

import contextlib
import os
from collections.abc import Iterator, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

__version__: str

class NyxError(Exception):
    message: str
    code: int | None
    data: Any
    stderr_tail: str
    def __init__(self, message: str, *, code: int | None = ..., data: Any = ..., stderr_tail: str = ...) -> None: ...

class NyxNotFoundError(NyxError): ...
class NyxProtocolMismatchError(NyxError): ...

class NyxCommandError(NyxError):
    cmd: str | None
    def __init__(self, message: str, *, cmd: str | None = ..., code: int | None = ..., data: Any = ..., stderr_tail: str = ...) -> None: ...

class NyxCancelledError(NyxError): ...

class NyxProcessCrashedError(NyxError):
    returncode: int | None
    def __init__(self, message: str, *, returncode: int | None = ..., stderr_tail: str = ...) -> None: ...

def find_nyx_binary(executable: str | os.PathLike[str] | None = ...) -> tuple[list[str], Path]: ...

@dataclass
class SliceGrid:
    values: Any
    u_coords: list[float]
    v_coords: list[float]
    origin: list[float]
    u: list[float]
    v: list[float]
    complex: bool
    shape: tuple[int, ...]
    inside_count: int
    total_points: int
    stale: bool
    age_s: float | None
    validated: Any
    physics: list[str]
    meta: dict[str, Any]
    @property
    def extent(self) -> list[float]: ...

class Session:
    server_info: dict[str, Any]
    executable: Path
    def __init__(
        self,
        executable: str | os.PathLike[str] | None = ...,
        *,
        workspace: str | os.PathLike[str] | None = ...,
        workflow: str | None = ...,
        store: bool = ...,
        sandbox: str | os.PathLike[str] | None = ...,
        isolate: bool = ...,
        owner: str = ...,
        ephemeral: bool = ...,
        timeout: float | None = ...,
        cancel_timeout: float = ...,
    ) -> None: ...
    @property
    def stderr_tail(self) -> str: ...
    def __enter__(self) -> Session: ...
    def __exit__(self, *exc: Any) -> None: ...
    def close(self) -> None: ...
    def shutdown(self) -> Any: ...
    def ping(self) -> dict[str, Any]: ...
    def commands(self) -> list[dict[str, Any]]: ...
    def catalog(self) -> list[dict[str, Any]]: ...
    def call(self, cmd: str, args: Mapping[str, Any] | None = ..., /, **kwargs: Any) -> Any:
        """Invoke any nyx engine command by name."""
        ...
    def batch(self, calls: Sequence[tuple[str, Mapping[str, Any] | None]]) -> list[Any]: ...
    def slice_grid_array(
        self,
        expr: Any,
        *,
        nx: int = ...,
        ny: int = ...,
        bounds: Any = ...,
        origin: Any = ...,
        u: Any = ...,
        v: Any = ...,
        plane: str | None = ...,
        offset: float | None = ...,
        physics: str | None = ...,
        solution: int = ...,
        wavelength: float | None = ...,
    ) -> SliceGrid: ...
    def field_array(
        self,
        physics: str,
        field: str,
        *,
        solution: int = ...,
        cell: bool | None = ...,
    ) -> tuple[Any, dict[str, Any]]: ...
    def mesh_points(self, *, physics: str | None = ...) -> tuple[Any, dict[str, Any]]: ...
    @contextlib.contextmanager
    def ephemeral_loop(self) -> Iterator[Session]: ...
    @contextlib.contextmanager
    def store_fields_policy(self, policy: str | None) -> Iterator[Session]: ...
    def open_or_create_workflow(
        self,
        title: str,
        *,
        workspace: str | os.PathLike[str] | None = ...,
    ) -> Any: ...
    def export_nys(self, path: str | os.PathLike[str] | None = ...) -> str: ...
    def open_h5(self, path: str | os.PathLike[str]) -> Any: ...
    def list_commands(self) -> Any:
        """List the commands

        Every command with its title, access and schema."""
        ...
    def project_new(self, *, dim: Any = ..., ephemeral: Any = ..., h: Any = ..., title: Any = ...) -> Any:
        """New project

        Starts an empty project (dropping the current one, its mesh and results).

        dim: 2 (x-z cross-section, the default) or 3

        ephemeral: when true, marks the project ephemeral so automatic workspace storage (`auto_store`) is suppressed

        h: global element size in metres

        title: project title"""
        ...
    def project_info(self) -> Any:
        """Project summary

        Title, geometry size, the problem of each physics, the mesh, the results (and whether they are stale), the store binding and the jobs."""
        ...
    def project_json(self) -> Any:
        """Project as JSON

        The whole project as JSON text (the file that is saved)."""
        ...
    def project_script(self) -> Any:
        """Project as a script

        The project as a script (Python, `.nys`) that rebuilds it: project_new, set_param (each parameter reads `params`), one add_* per feature, set_mesh, add_material, set_problem, set_active. It does not solve. It is replayed on a scratch engine and offered only when it gives the same project; `form` says how it is written: `commands`, `geometry_json` (the geometry as one set_geometry, for ids and pins that must be kept) or `project_json` (one project_load of the whole project: exact, not readable). Starts with project_new, so over MCP it needs allow_destructive."""
        ...
    def project_load(self, *, json: Any) -> Any:
        """Load a project from JSON

        Replaces the project by JSON text, after checking it.

        json: project JSON text"""
        ...
    def project_open(self, *, path: Any) -> Any:
        """Open a project file

        Reads a project JSON file.

        path: file path"""
        ...
    def project_save(self, *, path: Any) -> Any:
        """Save the project to a file

        Writes the project as a JSON file.

        path: file path"""
        ...
    def list_operations(self) -> Any:
        """List the geometry operations

        Every geometry operation with its fields, types and defaults (what the add_* commands take)."""
        ...
    def list_features(self) -> Any:
        """List the features

        The feature list: parameters, and each feature with its kind and arguments."""
        ...
    def set_geometry(self, *, geometry: Any) -> Any:
        """Replace the geometry

        Replaces the whole feature list by one given as JSON (what the window's geometry editor writes); it is checked first.

        geometry: a feature list: { dim, params, features }"""
        ...
    def set_problem(self, *, physics: Any, problem: Any) -> Any:
        """Replace the problem of a physics

        Replaces the whole problem (study, order, materials, conditions, options) of a physics by one given as JSON, after checking it against the descriptors. Adds the physics if the project has no problem for it yet.

        physics: the three-letter code of the physics

        problem: a problem: { physics, order, study, materials, bcs, params }"""
        ...
    def update_feature(self, *, fields: Any, name: Any) -> Any:
        """Change a feature

        Changes some fields of a feature; give only the fields to change, in the form the add command takes.

        fields: fields to change

        name: feature name"""
        ...
    def remove_feature(self, *, name: Any) -> Any:
        """Remove a feature

        Removes a feature that no later feature uses.

        name: feature name"""
        ...
    def rename_feature(self, *, name: Any, new_name: Any) -> Any:
        """Rename a feature

        name: feature name

        new_name: new name"""
        ...
    def suppress_feature(self, *, name: Any, suppressed: Any = ...) -> Any:
        """Suppress or restore a feature

        A suppressed feature stays in the list and is skipped.

        name: feature name

        suppressed: true (default) to suppress, false to restore"""
        ...
    def tag_feature(self, *, name: Any, tag: Any, remove: Any = ...) -> Any:
        """Tag a feature

        Adds (or removes) a tag of a feature.

        name: feature name

        remove: true removes the tag

        tag: tag"""
        ...
    def set_param(self, *, name: Any, value: Any) -> Any:
        """Set a model parameter

        Sets (or creates) a named parameter that expressions in the features can use. A number, or an expression over other parameters.

        name: parameter name

        value: a number in metres (or the unit the features give it), or an expression over other parameters"""
        ...
    def remove_param(self, *, name: Any) -> Any:
        """Remove a model parameter

        name: parameter name"""
        ...
    def place_on(self, *, on: Any, target: Any, align: Any = ..., clearance: Any = ..., face: Any = ..., name: Any = ...) -> Any:
        """Place a feature onto a reference feature's face

        Evaluates the 2D/3D bounding boxes of `target` and `on`, computes a translation placing `target` flush onto `on`'s `face` (`"zmax"` default in 3D/2D) with optional `clearance` gap and tangential `align` (`"center"` default, `"min"`, `"max"`, or `"none"`), and appends a parametric `Op::Transform` (`TStep::Translate`) feature.

        align: tangential alignment along transverse axes (`"center"` default, `"min"`, `"max"`, or `"none"`; or per-axis list/map)

        clearance: optional gap distance normal to `face` in metres (or parameter expression, default 0.0)

        face: face of `on` (`"zmax"` default; in 2D `"zmin"`/`"zmax"` and `"ymin"`/`"ymax"` address the vertical x-z cross-section axis)

        name: optional name for the created Transform feature; default `transform1`, `transform2`, ...

        on: reference feature name or id whose face `target` sits on

        target: feature name or id to move"""
        ...
    def align(self, *, target: Any, to: Any, axes: Any = ..., mode: Any = ..., name: Any = ..., offset: Any = ...) -> Any:
        """Align a feature's bounding box to another feature

        Evaluates the 2D/3D bounding boxes of `target` and `to`, computes a translation aligning `target`'s `min`/`center`/`max` coordinate(s) to `to`'s along selected `axes` (`"x"`, `"y"`, `"z"`, `["x", "y"]`, etc.) plus optional `offset`, and appends a parametric `Op::Transform` (`TStep::Translate`) feature.

        axes: axis or axes to align (`"x"`, `"y"`, `"z"`, `["x", "y"]`, etc.; default all active axes)

        mode: bounding-box anchor (`"min"`, `"center"` default, `"max"`, or `{ target, to }`)

        name: optional name for the created Transform feature; default `transform1`, `transform2`, ...

        offset: optional offset in metres added along the aligned axes (scalar applied per selected axis, or [dx, dz] / [dx, dy, dz] vector, default 0.0)

        target: feature name or id to move

        to: reference feature name or id to align to"""
        ...
    def geometry_names(self) -> Any:
        """Evaluate the geometry and list its names

        Evaluates the model and returns the region names (with label, kind, area/volume `measure`, and per-region `bbox` `{ min, max }`), boundary names, groups, and overall bounding box a problem can use. Instant; it reports a geometry that does not evaluate."""
        ...
    def geometry_clearance(self, *, sel_a: Any, sel_b: Any) -> Any:
        """Exact minimum clearance between two selectors

        Evaluates the geometry at Tier::Complex and computes exact minimum Euclidean distance, clearance status (`Flush`, `NearGap`, `Intersecting`, `Disjoint`), and closest world-space witness points `[x, y, z]` between `sel_a` and `sel_b` without meshing.

        sel_a: first selector (region, boundary, feature, or selector expression such as "sharp(30)")

        sel_b: second selector (region, boundary, feature, or selector expression)"""
        ...
    def geometry_probe(self, *, points: Any) -> Any:
        """Probe regions and SDF bounds at sample points

        Evaluates points `[x, z]` (2D, mapped to `[x, 0, z]`) or `[x, y, z]` at `Tier::Classify` without building the boundary complex or mesh, returning per-point `{ point, region, region_id, sdf_bound }`.

        points: array of [x, z] (2D) or [x, y, z] (3D) points in metres"""
        ...
    def list_physics(self) -> Any:
        """List the physics of this build

        The physics compiled in, their studies, and which the project loads."""
        ...
    def describe_physics(self, *, physics: Any) -> Any:
        """Describe a physics

        Studies, conditions, properties, fields and couplings of one physics, and the JSON Schema of its problem.

        physics: the three-letter code of the physics"""
        ...
    def add_physics(self, *, physics: Any, order: Any = ..., study: Any = ..., study_params: Any = ..., target_error: Any = ...) -> Any:
        """Add a physics to the project

        Adds a problem for a physics (a project loads one to three). The study defaults to the first the physics lists. For `ems` `study = "fdtd"`, pass a JSON-encoded `FdtdStudyConfig` string in `study_params.config_json` (`grid`, `boundaries.faces`, `sources` with `kind`: `mode_source` | `plane_wave` | `gaussian_beam` | `tfsf` | `point_dipole` and `waveform.kind`: `gaussian_pulse` | `ricker` | `continuous_wave`, `monitors` with `kind`: `field_monitor` | `flux_monitor` | `mode_monitor` | `diffraction_monitor` | `field_time_monitor`, `run_time_s`, `dispersive_domains`, `resonance_finder`; see `docs/FDTD.md`).

        order: element order (1..=8) or "auto" (automatic order/refinement selection), default 1

        physics: the three-letter code of the physics

        study: study kind (see describe_physics)

        study_params: study parameters

        target_error: optional target relative error (> 0) for order = "auto" """
        ...
    def set_study(self, *, kind: Any, physics: Any, order: Any = ..., params: Any = ..., target_error: Any = ...) -> Any:
        """Set the study of a physics

        Sets the active study kind, parameters, and element order of a loaded physics. For `ems` `kind = "fdtd"`, pass a JSON-encoded `FdtdStudyConfig` string in `params.config_json` (top-level keys `run_time_s`, `max_steps`, `courant`, `shutoff_energy_ratio`, `grid`, `boundaries`, `sources`, `monitors`, `dispersive_domains`, `resonance_finder`, with `sources[].kind` in `mode_source` | `plane_wave` | `gaussian_beam` | `tfsf` | `point_dipole` and `monitors[].kind` in `field_monitor` | `flux_monitor` | `mode_monitor` | `diffraction_monitor` | `field_time_monitor`; see `docs/FDTD.md`).

        kind: study kind

        order: element order (1..=8) or "auto" (omit to leave unchanged)

        params: study parameters

        physics: the three-letter code of the physics

        target_error: optional target relative error (> 0) for order = "auto" (null clears)"""
        ...
    def set_material(self, *, material: Any, physics: Any, region: Any) -> Any:
        """Assign a material to a region

        A material by name (library or project: list_materials), a named material placed at an angle (`{"material": "sapphire", "euler_deg": [0, 57.6, 0]}`, Bunge Z-X-Z angles in degrees), or a named crystal cut (`{"material": "sapphire", "cut": "r-plane", "guide_along": "c_proj"}`, mutually exclusive with `euler_deg` and resolved immediately via `crystal_euler`), or inline scalar/tensor properties by descriptor name (`{"E": 1.7e11, "nu": 0.28}`, diagonal `{"eps_r": [9.4, 9.4, 11.6]}`, symmetric 6-vector `{"eps_r": [xx, yy, zz, xy, xz, yz]}`, symmetric 3x3 matrix `{"eps_r": [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]]}`, with optional `"euler_deg": [alpha, beta, gamma]` in degrees on inline tensor dicts, or loss/conductivity keys `{"eps_r": -37.0, "eps_r_im": 2.4}`, `loss_tangent`, `sigma`; inline electro-optic coefficients `r_ij` must be in SI `m/V`, e.g. `30.9e-12`). Under `exp(+j*omega*t)` (`eps* = eps_r - j*eps_r_im`), positive `eps_r_im` / `loss_tangent` represent passive absorption while negative `eps_r_im` is permitted for optical gain / QNM analytic continuation. In 2D waveguide cross-sections the wafer field frame is lateral `x`, normal `z`, propagation `+y` (left-handed): e.g. SOI `(001)/[110]` uses `[45, 0, 0]`; sapphire `r-plane` uses `[0, 57.6, 0]` (`guide_along: "c_proj"`, `eps_yz != 0`) or `[90, 57.6, 0]` (`guide_along: "a"`, `eps_xz != 0`), `c-plane` `[0, 0, 0]`, `a-plane` `[180, 90, 90]`/`[90, 90, 90]`, `m-plane` `[180, 90, 0]`/`[90, 90, 0]`; LiNbO3 `x-cut` `[90, 90, 90]` (`y-prop`), `y-cut` `[90, 90, 0]` (`x-prop`), `z-cut` `[0, 0, 0]`. Optical `[optical] dn_dT` is applied as a linear shift `dn_dT * (T - T_ref)`; photoelastic perturbations obey `Delta eps_r = -eps_r * (p : S) * eps_r`. Library materials with `[viscoelastic]` (e.g. `silicon`) yield finite intrinsic mechanical Q under `sms::eigenfrequency` unless `damping: "off"` is set, and `[residual_stress]` (e.g. `silicon_nitride`) activates with `prestress: true`.

        material: material name, { material, euler_deg }, { material, cut, guide_along? }, or inline scalar/tensor property map (scalar, [xx, yy, zz], [xx, yy, zz, xy, xz, yz], or symmetric 3x3 matrix, plus optional euler_deg)

        physics: the three-letter code of the physics

        region: region name"""
        ...
    def add_condition(self, *, kind: Any, on: Any, physics: Any, params: Any = ...) -> Any:
        """Add a boundary or domain condition

        `on` is a selector over the geometry (`outer & plane(x = 0)`), a boundary name or a region name. Note: `dim=2` models lie in the `(x, z)` cross-section plane (`x` lateral, `z` normal, `plane(x = ...)` / `plane(z = ...)`, `in_box([x0, 0, z0], [x1, 0, z1])`, and 3-component loads/displacements use `[x, y, z]`). Formula parameters use `where(cond, a, b)` (C-style ternary `a ? b : c` is not supported).

        kind: condition kind (see describe_physics)

        on: selector, boundary or region

        params: condition parameters

        physics: the three-letter code of the physics"""
        ...
    def set_condition(self, *, kind: Any, on: Any, physics: Any, index: Any = ..., params: Any = ...) -> Any:
        """Add or update a boundary or domain condition

        Updates an existing condition (by `index`, or matching `kind` and `on`) or appends a new one when no matching condition exists.

        index: optional 0-based condition index to replace directly

        kind: condition kind (see describe_physics)

        on: selector, boundary or region

        params: condition parameters

        physics: the three-letter code of the physics"""
        ...
    def remove_condition(self, *, index: Any, physics: Any) -> Any:
        """Remove a condition

        By its position (from 0) in the physics' list, as project_info shows.

        index: position from 0

        physics: the three-letter code of the physics"""
        ...
    def set_physics_params(self, *, params: Any, physics: Any) -> Any:
        """Set the options of a physics

        Sets physics solver options and optional policy flags (`auto_pml`, `allow_orphan_pml`, `allow_inactive_materials`, `allow_inactive_holes`, `exclude_domains`).

        params: physics options

        physics: the three-letter code of the physics"""
        ...
    def remove_physics(self, *, physics: Any) -> Any:
        """Remove a physics from the project

        physics: the three-letter code of the physics"""
        ...
    def set_active(self, *, physics: Any) -> Any:
        """Set the active physics

        The one solved by default.

        physics: the three-letter code of the physics"""
        ...
    def set_coupled_loop(self, *, anderson_m: Any = ..., auxiliary: Any = ..., brillouin: Any = ..., enabled: Any = ..., max_iters: Any = ..., picard_damping: Any = ..., rtol: Any = ..., source_scale: Any = ...) -> Any:
        """Configure two-way Anderson coupled loop

        Configures or disables an explicit opt-in two-way Anderson-accelerated self-consistent coupled loop (default history depth `m = 5`) for photothermal (`ems` <-> `dfs` `heat_stationary`), electrothermal (`dfs` `conduction` `auxiliary` <-> `dfs` `heat_stationary`), or Brillouin-thermal (`ems` + `sms` <-> `dfs` `heat_stationary`) convergence (`||T^{k+1} - T^k||_inf / max(1, ||T^k||_inf) <= rtol`). Pass `enabled: false` to clear.

        anderson_m: Anderson type-II history depth m (0..=64; 0 is Picard), default 5

        auxiliary: optional auxiliary source ProblemSpec (e.g. dfs conduction problem for intra-physics electrothermal V <-> T coupling); null clears auxiliary

        brillouin: optional Brillouin phonon-heating coupling object ({ pump_power_w, stokes_power_w, optical_mode, stokes_mode, mechanical_mode, scattering, length_m, q_mech_override, f_visc_override, anti_stokes, track_mode, stokes_problem, update_wavevector, kappa_opt_hz }) for ems + sms <-> dfs self-consistent heating; null clears

        enabled: when false, clears coupled_loop so solve_run enforces acyclic one-way chains; default true

        max_iters: maximum outer Anderson iterations (>= 1), default 25

        picard_damping: optional relaxation damping factor beta in (0, 1] used for automatic damped-Picard fallback when Anderson stalls; null clears

        rtol: relative L_inf temperature convergence tolerance (> 0), default 1e-6

        source_scale: non-negative multiplier applied to exported heat_source before thermal assembly (e.g. input optical power in W), default 1.0"""
        ...
    def set_output(self, *, exclude_pml_fields: Any = ..., keep_fields_best_k: Any = ..., keep_fields_last: Any = ..., max_workspace_gb: Any = ..., quota_policy: Any = ..., store_field_domains: Any = ..., store_field_names: Any = ..., store_fields: Any = ..., verbose_log: Any = ...) -> Any:
        """Configure HDF5 persistence and workspace quota policy

        Configures workspace persistence (`store_fields`: `"none" | "scalars" | "fields"`, optional component/domain/PML filters `store_field_names`, `store_field_domains`, `exclude_pml_fields`), rolling HDF5 retention (`keep_fields_last`, `keep_fields_best_k`), workspace disk quota (`max_workspace_gb`, `quota_policy`: `"downgrade" | "error"`), and verbose run logs (`verbose_log`). In-memory `SolveResult` and `save_fields` RAM behavior remain unaffected.

        exclude_pml_fields: zero out PML regions when persisting HDF5 fields without mutating in-memory SolveResult; default false

        keep_fields_best_k: KPI-aware retention protecting top-K runs on a metric from field eviction; null disables

        keep_fields_last: retain blobs/<rid>.h5 for only the newest N runs across the workflow; null disables

        max_workspace_gb: workspace disk cap in GB (10^9 bytes); null disables

        quota_policy: action when workspace usage >= max_workspace_gb: 'downgrade' (default) or 'error'; null resets to 'downgrade'

        store_field_domains: persistence-only whitelist of domain names whose DOFs/cells are saved (excluded domains masked to 0 on disk); null persists all

        store_field_names: persistence-only whitelist of field/component names (e.g. ["E", "u"]); null persists all

        store_fields: HDF5 persistence policy ('none', 'scalars', or 'fields'); null resets to context default

        verbose_log: write blobs/<rid>.log on successful runs as well as failures; default false"""
        ...
    def check_project(self) -> Any:
        """Check the project

        Checks the geometry, the element size and every problem against the descriptors of its physics, without meshing."""
        ...
    def import_gds(self, *, layers: Any, path: Any, arc_tol: Any = ..., cell: Any = ..., lateral_pad: Any = ..., layer_bbox: Any = ..., pin_layer: Any = ..., simplify_tol: Any = ..., split_islands: Any = ..., z: Any = ...) -> Any:
        """Import GDSII conductive sheets

        Reads a binary GDSII (.gds) stream in a 3D project, flattens SREF/AREF hierarchy and PATH/BOUNDARY/BOX geometry into SI metres, unions each requested [layer, datatype] pair, optionally splits disconnected conductive islands and renames islands from TEXT labels on `pin_layer`, fits circular arcs within `arc_tol`, and adds `Polygons` + `Sheet` features at height `z`. Returns `{ sheets, layers, bbox, unpadded_bbox, padded_bbox, lateral_pad, pins }`.

        arc_tol: 1-DOF endpoint-anchored circular arc fitting tolerance in metres (0 disables arc fitting), default 0

        cell: top structure cell name to flatten; omit to auto-select the unreferenced root cell

        lateral_pad: non-negative lateral buffer margin in metres added around the returned bbox, default 0

        layer_bbox: when true (default), return bbox over imported layers only; when false, return full top-cell bbox

        layers: map from base sheet name to [layer, datatype] GDSII integer pair, e.g. {"gnd": [1, 0], "sig": [1, 10]}

        path: file path to the binary GDSII (.gds) stream

        pin_layer: [layer, texttype] GDSII pair whose TEXT labels rename matching conductive islands

        simplify_tol: collinear/chord vertex simplification tolerance in metres (shared cross-layer contact vertices stay pinned), default 0

        split_islands: split disconnected polygons on each layer into separate sheets (<name>_0, <name>_1, ... or matched TEXT pin names), default true

        z: wafer-normal z height of the imported conductive sheets in metres, default 0"""
        ...
    def import_plc(self, *, path: Any, unit_scale: Any, crease_angle_deg: Any = ..., name: Any = ..., region: Any = ..., relative_weld_tol: Any = ..., up_axis: Any = ..., weld_tol: Any = ...) -> Any:
        """Import 3D CAD surface mesh

        Reads a binary/ASCII .stl, .msh v4.1, or .obj closed surface mesh in a 3D project, applies mandatory coordinate scaling (`unit_scale`) and optional `up_axis` normalization to Nyx Z-up metres, welds vertices scale-invariantly, verifies watertightness and consistent outward normals, segments STL surfaces by `crease_angle_deg`, stores the content-addressed asset in `project.plc_assets`, and adds an `ImportPlc` feature (plus optional `Overlay` region). Returns `{ feature, id, asset_hash, region, bbox, verts, tris, faces, creases, corners }`.

        crease_angle_deg: dihedral angle threshold in degrees (0..180) for STL face segmentation and crease extraction, default 30

        name: optional feature identifier for the added ImportPlc feature

        path: file path to the .stl, .msh (v4.1 binary/ASCII), or .obj surface mesh

        region: optional region name to add to the project's Overlay feature (creating one if absent)

        relative_weld_tol: scale-relative vertex welding tolerance as a fraction of bounding-box diagonal when weld_tol is omitted, default 1e-7

        unit_scale: mandatory uniform coordinate scale factor converting input CAD units to SI metres (> 0, e.g. 0.001 for mm or 1.0 for m)

        up_axis: input coordinate up-axis rotated deterministically into Nyx Z-up right-handed metres

        weld_tol: optional explicit vertex welding tolerance in metres (omit for automatic scale-relative welding at relative_weld_tol * bbox_diag)"""
        ...
    def add_lattice(self, *, nx: Any, ny: Any, height: Any = ..., kind: Any = ..., name: Any = ..., omit: Any = ..., origin: Any = ..., pitch: Any = ..., pitch_x: Any = ..., pitch_y: Any = ..., radius: Any = ..., shape: Any = ..., shift: Any = ..., size: Any = ..., union: Any = ..., z0: Any = ...) -> Any:
        """Add a 2D or 3D photonic-crystal lattice

        Expands into `Circle`/`Rect` (2D) or `Cylinder`/`Box` (3D when `height` is given) primitives and an optional `Union` feature without adding new `geom::Op` variants. Supports `hexagonal`, `square`, and `rectangular` grids with optional `omit` defects and per-site `shift` offsets.

        height: 3D projects: extrusion height along +z in metres

        kind: lattice type, default "hexagonal"

        name: base feature name (and union name when union is true), default "lattice"

        nx: number of sites along the first lattice vector (>= 1)

        ny: number of sites along the second lattice vector (>= 1)

        omit: optional [i, j] integer lattice indices to omit (e.g. L3 or W1 defects)

        origin: origin [x0, y0] (3D) or [x0, z0] (2D) in metres, default [0, 0]

        pitch: lattice constant a in metres (required for square/hexagonal; optional default for rectangular)

        pitch_x: x lattice constant in metres for rectangular lattices

        pitch_y: y (3D) or z (2D) lattice constant in metres for rectangular lattices

        radius: radius in metres when shape is "circle"

        shape: site geometry: "circle" (default) or "rect"

        shift: optional per-site positional offsets { ij: [i, j], dx, dy } in metres

        size: extent [wx, wy_or_wz] in metres when shape is "rect"

        union: combine generated sites into one Union feature named `name`, default true

        z0: 3D projects: base z elevation in metres, default 0"""
        ...
    def add_chip_stack(self, *, bbox: Any = ..., h_vac_bot: Any = ..., h_vac_top: Any = ..., lateral_pad: Any = ..., overlay: Any = ..., substrate_box: Any = ..., substrate_region: Any = ..., substrate_thickness: Any = ..., t_sub: Any = ..., t_vac_bot: Any = ..., t_vac_top: Any = ..., vac_bot_box: Any = ..., vac_bot_region: Any = ..., vac_bot_thickness: Any = ..., vac_top_box: Any = ..., vac_top_region: Any = ..., vac_top_thickness: Any = ..., z: Any = ...) -> Any:
        """Add a 3D chip dielectric stack

        Constructs a 3D chip dielectric stack (`VacBot`, `Si`, `VacTop` boxes and `Overlay`) over a 2D `[xmin, ymin, xmax, ymax]` bounding box (explicitly given or inferred from existing 2D/sheet features in the project), expanded laterally by `lateral_pad >= 0`.

        bbox: optional unpadded 2D bounding box [xmin, ymin, xmax, ymax] in metres; omit to infer from existing 2D/sheet features

        h_vac_bot: bottom vacuum thickness below the substrate in metres (0 omits bottom vacuum; aliases: t_vac_bot, vac_bot_thickness), default h_vac_top

        h_vac_top: top vacuum thickness above z in metres (aliases: t_vac_top, vac_top_thickness), default 3 * t_sub

        lateral_pad: non-negative lateral buffer margin in metres added on all 4 horizontal sides, default 0

        overlay: create or update the project's Overlay feature with the stack regions, default true

        substrate_box: feature name of the substrate Box, default "si_sub"

        substrate_region: region name of the substrate in Overlay, default "Si"

        substrate_thickness: alias for t_sub: substrate thickness in metres

        t_sub: substrate thickness in metres (alias: substrate_thickness), default 350e-6

        t_vac_bot: alias for h_vac_bot: bottom vacuum thickness in metres

        t_vac_top: alias for h_vac_top: top vacuum thickness in metres

        vac_bot_box: feature name of the bottom vacuum Box, default "vac_bot"

        vac_bot_region: region name of the bottom vacuum in Overlay, default "VacBot"

        vac_bot_thickness: alias for h_vac_bot: bottom vacuum thickness in metres

        vac_top_box: feature name of the top vacuum Box, default "vac_top"

        vac_top_region: region name of the top vacuum in Overlay, default "VacTop"

        vac_top_thickness: alias for h_vac_top: top vacuum thickness in metres

        z: wafer-normal z coordinate of the top substrate interface in metres, default 0"""
        ...
    def add_cpw(self, *, s: Any, w: Any, air_height: Any = ..., air_material: Any = ..., gap_mesh_size: Any = ..., ground: Any = ..., half_width: Any = ..., layers: Any = ..., order: Any = ..., overlay: Any = ..., setup_dfs: Any = ..., t: Any = ...) -> Any:
        """Add a 2D CPW cross-section

        Builds a 2D coplanar waveguide (CPW) cross-section (`dim: 2`) with a layered substrate stack (`layers`), finite- or zero-thickness center and ground conductors (`t >= 0`), a local `Size { box }` mesh refinement box covering both gaps (`O2-1`), and optional `dfs` electrostatic terminal/ground setup (`setup_dfs: true`, `order: 2`) ready for `analyse("transmission_line", ...)`.

        air_height: vacuum/air height above z = 0 in metres (> t), default max(10*(w+2*s), total_sub_thickness)

        air_material: material assignment for the air region (name or property map), default { "eps_r": 1.0 }

        gap_mesh_size: local mesh element size h in the gap refinement box in metres (> 0)

        ground: ground boundary extent: "outer" (ground planes + outer box walls, default) or "planes" (coplanar ground planes only)

        half_width: lateral half-width in metres (> w/2 + s), default max(10*(w+2*s), 5*w+10*s)

        layers: substrate layers stacked top-to-bottom below z = 0, each { name, thickness, material? }

        order: element order for auto-configured `dfs` study, default 2

        overlay: create or update the project's Overlay feature with the CPW regions, default true

        s: coplanar gap width in metres (> 0)

        setup_dfs: configure `dfs` electrostatic study, layer materials, terminal, and ground BCs automatically, default true

        t: metal conductor thickness in metres (>= 0; 0 creates zero-thickness 2D Sheet edges, > 0 carves conductor pockets out of air), default 0

        w: center conductor width in metres (> 0)"""
        ...
    def add_taper(self, *, h: Any, length: Any, w_end: Any, w_start: Any, exponent: Any = ..., interp: Any = ..., n_sections: Any = ..., name: Any = ..., profile: Any = ..., x0: Any = ..., y0: Any = ..., z0: Any = ...) -> Any:
        """Add a smooth 3D waveguide taper

        Expands into `n_sections` 2D rectangular `Rect` cross-section profiles and a single `Op::Loft { axis: "Y", interp }` feature along `+y` without adding new `geom::Op` variants (`scriptout` replays cleanly). Supports `"linear"`, `"parabolic"`, `"exponential"`, and `"cosine"` width profiles across `[y0, y0 + length]` centered laterally at `x0` and spanning `[z0, z0 + h]` vertically.

        exponent: power-law exponent used when profile is "parabolic" (must be > 0, default 2.0)

        h: waveguide core height along z in metres (> 0)

        interp: Op::Loft axial interpolation law, default "SmoothStepC2"

        length: taper propagation length along +y in metres (> 0)

        n_sections: number of cross-section stations along y (>= 2), default 16

        name: Loft feature name, default "taper"

        profile: width variation law w(t) over t in [0, 1], default "linear"

        w_end: ending waveguide width along x at y = y0 + length in metres (> 0)

        w_start: starting waveguide width along x at y = y0 in metres (> 0)

        x0: waveguide lateral center x in metres, default 0.0

        y0: taper start coordinate along +y in metres, default 0.0

        z0: waveguide base z elevation in metres (spans [z0, z0 + h]), default 0.0"""
        ...
    def set_mesh(self, *, active_domains: Any = ..., adapt_goal: Any = ..., adapt_grade: Any = ..., adapt_growth: Any = ..., adapt_max_cells: Any = ..., adapt_passes: Any = ..., adapt_rel_tol: Any = ..., adapt_scale: Any = ..., allow_inactive_holes: Any = ..., allow_inactive_materials: Any = ..., boundary_layers: Any = ..., corner_grading: Any = ..., curved: Any = ..., dz_min: Any = ..., edge_grading: Any = ..., exclude_domains: Any = ..., first_layer: Any = ..., gap_cells: Any = ..., geom_order: Any = ..., growth_ratio: Any = ..., h: Any = ..., max_cells: Any = ..., max_dev: Any = ..., max_steiner_multiplier: Any = ..., max_z_slabs: Any = ..., own: Any = ..., physics: Any = ..., physics_sizing: Any = ..., pml_mode: Any = ..., points_per_wavelength: Any = ..., quarter_point_xi: Any = ..., retain_amr_data: Any = ..., singular_edges: Any = ..., strict_mesh: Any = ..., structured_pml: Any = ..., sweep: Any = ..., sweep_axis: Any = ..., target_tol: Any = ..., z_coarsen: Any = ..., z_growth_ratio: Any = ...) -> Any:
        """Set the mesh settings

        Give only what changes. `adapt_scale`, `adapt_grade`, `adapt_max_cells`, `gap_cells`, `max_cells`, `dz_min`, `max_z_slabs`, `z_growth_ratio`, `max_steiner_multiplier`, `singular_edges`, `quarter_point_xi`, `pml_mode`, `structured_pml`, `geom_order`, `boundary_layers`, `first_layer`, `growth_ratio`, `sweep`, or `sweep_axis` set to null return to their defaults. `sweep` extrudes a 2D cross-section or a 3D geometry model along `sweep_axis` (default "Y") through layered intervals with optional `fill` or per-layer `regions` remap and creates end-cap boundary names (`ymin`/`ymax`, `xmin`/`xmax`, or `zmin`/`zmax` listed by `geometry_names`). With `physics_sizing: true`, default points per wavelength scale with physics order as `ppw = 12 / p` (12 at p=1, 6 at p=2, 4 at p=3, 3 at p=4, 2 at p=6, 1.5 at p=8). With `curved: true`, quadratic isoparametric geometry is applied for order `<= 2`, and high-order curving (`geom_order` in `3..=8`, auto-matched to the highest active physics order `>= 3` when `geom_order` is null) enforces at least 1 curved cell per 45 degrees of arc across 2D curved edges, 3D curved faces/edges, and native `Prism`/`Hex` swept extrusions. With `physics` the settings that physics is meshed with on its own are edited instead (per-physics meshing), and `active_domains` keeps only some regions of a mesh.

        active_domains: mesh only these regions (names or name* patterns); the other cells are dropped and the region names are kept, so fields still pair by region name across meshes; null meshes every region

        adapt_goal: goal functional for Dual-Weighted Residual (DWR) AMR including PML domains: null keeps standard residual/Hessian AMR (except axisymmetric_eigenfrequency PML); "auto", "q_factor", "eigenfrequency", "s21", "compliance", or "energy" activates goal-oriented DWR AMR

        adapt_grade: adaptive / AMR metric gradation slope (> 0); null uses 0.4

        adapt_growth: target mesh cell growth multiplier per ems::cavity / sms AMR pass (> 1.0); null uses 1.5

        adapt_max_cells: adaptive / AMR maximum cell count (>= 1); null uses 2000000

        adapt_passes: number of outer goal-oriented AMR passes for ems::cavity (Maxwell residual) and sms (Hessian estimator); null or 1 disables AMR

        adapt_rel_tol: relative quantity-of-interest tolerance between consecutive ems::cavity / sms AMR passes; null uses 1e-3

        adapt_scale: adaptive meshing: the factor on the sizes the model asks for (smaller is finer); null is the simple mesher

        allow_inactive_holes: allow topological holes when active_domains excludes interior/prefix-matched regions (default false)

        allow_inactive_materials: allow material assignments on regions excluded by active_domains (default false)

        boundary_layers: 3D boundary-layer inflation: global number of prism layers (>= 1) applied to exterior boundaries; null disables global BL unless per-boundary Size rules set it

        corner_grading: 3D sheet stack: radical Morrison-Lewis corner grading toward sharp 2D sheet corners, default false

        curved: curved (quadratic or high-order isoparametric) geometry for 2D curved arcs, 2D-to-3D swept cross-sections, 3D curved surfaces (ems::cavity, dfs, sheet3d), and fitted sheet arc rims, default false

        dz_min: 3D sheet stack: floor on initial vertical z-slab thickness near sheet planes in metres; null disables the floor

        edge_grading: 2D-to-3D swept meshes: geometric interface slab grading (conformal graded Quad/Hex on axis-aligned rectilinear multi-region cross-sections, corner-graded Tri/Prism fallback otherwise) paired with material+halo variable-order hp refinement for order >= 3 ems::cavity solves, default false

        exclude_domains: regions explicitly excluded from active_domains without triggering unintentional_inactive_hole; null clears

        first_layer: 3D boundary-layer inflation: global first prism layer thickness in metres (> 0); null defaults to h / 20 when boundary_layers is set

        gap_cells: 3D sheet stack: target minimum number of 2D triangles across narrow coplanar gaps between conductor sheets (positive number, e.g. 2.5); null disables automatic gap clamping

        geom_order: high-order geometric polynomial order (1..=8) when curved is true; null auto-matches the highest active physics order >= 3 (otherwise keeps legacy order <= 2 curving)

        growth_ratio: 3D boundary-layer inflation: global layer thickness growth ratio (>= 1.0); null defaults to 1.2

        h: global element size in metres

        max_cells: maximum number of mesh cells allowed before aborting meshing (overrides the default 2,000,000 cap on adaptive meshing and enforces pre-allocation guard on 3D sheet stacks); null restores default

        max_dev: largest chord deviation from a curved edge or face, metres; null: h / 50 for the adaptive mesher and no limit for the simple 3D mesher

        max_steiner_multiplier: 2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial PSLG vertices; null uses default max(20 * n_init, 100000)

        max_z_slabs: 3D sheet stack: maximum total number of horizontal z-slabs across active stack layers (must be >= active stack layers); null disables the cap

        own: with physics: false drops the physics' own mesh settings so it uses the project mesh again

        physics: edit the settings this physics is meshed with on its own (per-physics meshing; it starts from the project mesh settings); fields of physics on different meshes are transferred by region name

        physics_sizing: size the elements from the waves of the physics (points per wavelength: default 12 / p)

        pml_mode: how absorbing layers are meshed: "auto" (default, structured native Quad/Prism/Hex layers when PML regions exist), "structured", or "inline" (legacy unstructured simplices)

        points_per_wavelength: points per shortest wavelength when physics_sizing is on; null: 12 / p (12 for p=1, 6 for p=2, 4 for p=3, 3 for p=4, 2 for p=6, 1.5 for p=8)

        quarter_point_xi: 3D sheet stack: Barsoum quarter-point mid-edge parameter xi_QP in [0.25, 0.50]; null uses 0.25

        retain_amr_data: retain transient cellwise ElectroAmrData / CellErrorIndicator data on SolveResult instead of stripping them after solve, default false

        singular_edges: 3D sheet stack: edge singularity enrichment on zero-thickness conductor rims ("none" or "quarter_point"); null uses study defaults

        strict_mesh: fail meshing if 2D Ruppert refinement terminates early before completion or drops unhealed collinear sliver triangles, default true

        structured_pml: legacy boolean alias for pml_mode (true -> "structured", false -> "inline")

        sweep: layers to sweep a 2D cross-section or 3D geometry model along sweep_axis (default Y)

        sweep_axis: axis along which `sweep` extrudes a 2D cross-section or 3D model ("X", "Y", or "Z"); null defaults to "Y"

        target_tol: target relative discretization tolerance used to certify error bounds (e.g. Prager-Synge flux_bounds) before a convergence check; null uses default 1e-2

        z_coarsen: 3D sheet stack: progressively coarsen the 2D sheet triangulation away from the conductor plane along z via conforming pure-tetrahedral transition slabs, default false

        z_growth_ratio: 3D sheet stack: geometric growth ratio (> 1.0) for vertical z-slab thickness away from sheet planes; null uses default 1.35"""
        ...
    def mesh_build(self, *, wait: Any = ...) -> Any:
        """Mesh the geometry

        Meshes the geometry with the current settings. With wait false it starts a job and returns its id.

        wait: wait for the mesh, default true"""
        ...
    def solve_run(self, *, exclude_pml_fields: Any = ..., force: Any = ..., isolate: Any = ..., memory_wait_timeout_s: Any = ..., physics: Any = ..., post_analyses: Any = ..., retain_amr_data: Any = ..., save_fields: Any = ..., shared: Any = ..., store_field_domains: Any = ..., store_field_names: Any = ..., store_fields: Any = ..., strict_material_range: Any = ..., wait: Any = ...) -> Any:
        """Solve

        Solves the active physics (or the named ones, in coupling order), meshing first when needed. With wait false it starts a job. When the project is bound to a workflow the run is recorded.

        exclude_pml_fields: per-call persistence mask zeroing PML regions in HDF5 blobs without mutating RAM results

        force: start even when the memory estimate says this machine cannot hold the solve (an estimate exists once earlier solves of this kind ran in workers); without it such a solve is refused, and one that fits the machine but not the memory free now waits

        isolate: run the solve in a worker process: running out of memory or crashing fails this job and not the program, and a cancel stops it at once; the cost is a results round trip. Default: what the program was set up to do

        memory_wait_timeout_s: maximum seconds (>= 0) to wait when free RAM is below the solve estimate (overrides NYX_MEMORY_WAIT_TIMEOUT_S and engine default)

        physics: physics code(s); default the active one

        post_analyses: read-only post-solve analyses or field reductions run on full in-memory fields before fields are dropped (either { "analysis": "...", "physics"?: "...", "params"?: {...} } shorthand or { "cmd": "analyse" | "eme_sweep" | "integrate" | "confinement" | "extremum" | "probe" | "line_cut" | "slice_grid" | "overlap" | "driven_sparams", "args": {...} })

        retain_amr_data: retain transient cellwise ElectroAmrData indicators on SolveResult instead of stripping them after solve; default false

        save_fields: when false, omit mesh and nodal/cell field arrays from worker HDF5 I/O and stored results after running any post_analyses, keeping scalars and eigenvalues; default true

        shared: hand the solve to the queue of the workspace, which every program that uses the workspace shares (the window, the MCP server, `nyx queue`): a queue worker process runs the items one at a time in a worker, and keeps running when the program that asked is closed. Default: what the program was set up to do; implies a worker process

        store_field_domains: per-call persistence-only whitelist of domain names

        store_field_names: per-call persistence-only whitelist of field/component names

        store_fields: per-call HDF5 persistence override ('none', 'scalars', or 'fields') without affecting solver RAM or in-memory analyse() chains

        strict_material_range: refuse out-of-range material temperature evaluations with an error instead of clamping and emitting a warning (default false; overrides project strict_material_range)

        wait: wait for the result, default true"""
        ...
    def job_status(self, *, id: Any) -> Any:
        """Status of a job

        State, current stage, fraction done and elapsed time.

        id: job id"""
        ...
    def job_list(self) -> Any:
        """List the jobs"""
        ...
    def job_cancel(self, *, id: Any) -> Any:
        """Cancel a job

        The solver notices at its next check; a factorisation in progress finishes first.

        id: job id"""
        ...
    def job_wait(self, *, id: Any, timeout_s: Any = ...) -> Any:
        """Wait for a job

        Blocks until the job has finished and applies its outcome. With `timeout_s` it gives up after that many seconds and returns the job's entry with `waiting: true` (the job goes on; wait again).

        id: job id

        timeout_s: longest wait in seconds; omit to wait until the job has finished"""
        ...
    def queue_submit(self, *, apply_extrapolated: Any = ..., coarsen: Any = ..., detached: Any = ..., exclude_pml_fields: Any = ..., extrapolate: Any = ..., factor: Any = ..., force: Any = ..., grids: Any = ..., hold: Any = ..., isolate: Any = ..., kind: Any = ..., match: Any = ..., memory_wait_timeout_s: Any = ..., physics: Any = ..., post_analyses: Any = ..., priority: Any = ..., quantities: Any = ..., retain_amr_data: Any = ..., save_fields: Any = ..., shared: Any = ..., store_field_domains: Any = ..., store_field_names: Any = ..., store_fields: Any = ..., strict_material_range: Any = ..., supersede: Any = ..., tolerance: Any = ...) -> Any:
        """Submit work to the queue

        Queues a `solve` (default; `physics` is a code or a list), a `mesh` build or a mesh `convergence` check (`physics`, `factor`, `grids`, `tolerance`) and returns its entry at once. The heavy lane runs one job at a time in order of priority (1 a person's request, 2 an agent's, the default, 3 sweeps and batches; a waiting job rises one level after a minute), then in turns between owners, then in order of submission. The job carries a frozen copy of the project: later edits do not change it (`project_changed` says they happened). `supersede` replaces a queued request of the same kind and targets; `hold` keeps it from starting until `queue_release`. A job that comes after another of the same project reuses the mesh the first built.

        apply_extrapolated: convergence: promote extrapolated capacitance matrix onto stored result

        coarsen: convergence: invert factor < 1 into a coarsening ladder relative to present mesh

        detached: solve only, with `shared`: write the item into the queue and return at once, with nothing of this session waiting for it; the answer is the item (`shared_id`, and `results`, the file that `open_results` reads once its state is `done`). Closing the program leaves it running

        exclude_pml_fields: solve only: mask PML regions when persisting HDF5 fields

        extrapolate: convergence: optional Richardson extrapolation mode

        factor: convergence: comparison/present element size, default 0.6

        force: start even when the memory estimate says this machine cannot hold the solve (an estimate exists once earlier solves of this kind ran in workers); without it such a solve is refused, and one that fits the machine but not the memory free now waits

        grids: convergence: number of mesh levels (2 default, or 3 for Roache GCI)

        hold: start held

        isolate: solve in a worker process (only for kind solve): running out of memory or crashing fails this job and not the program, and a cancel stops it at once; the cost is a results round trip. Default: what the program was set up to do

        kind: default solve

        match: convergence: solution pairing strategy (index or nearest)

        memory_wait_timeout_s: solve only: maximum seconds (>= 0) to wait when free RAM is below the solve estimate (overrides NYX_MEMORY_WAIT_TIMEOUT_S and engine default)

        physics: physics code(s); default the active one

        post_analyses: read-only post-solve analyses or field reductions run on full in-memory fields before fields are dropped (either { "analysis": "...", "physics"?: "...", "params"?: {...} } shorthand or { "cmd": "analyse" | "eme_sweep" | "integrate" | "confinement" | "extremum" | "probe" | "line_cut" | "slice_grid" | "overlap" | "driven_sparams", "args": {...} })

        priority: 1, 2 or 3; lower runs first

        quantities: convergence: quantity filter list

        retain_amr_data: solve only: retain transient cellwise ElectroAmrData indicators on the stored result instead of stripping them after solve; default false

        save_fields: solve only: when false, omit mesh and nodal/cell field arrays from worker HDF5 I/O and stored results after running any post_analyses; default true

        shared: hand the solve to the queue of the workspace, which every program that uses the workspace shares (the window, the MCP server, `nyx queue`): a queue worker process runs the items one at a time in a worker, and keeps running when the program that asked is closed. Default: what the program was set up to do; implies a worker process

        store_field_domains: solve only: persistence-only domain whitelist

        store_field_names: solve only: persistence-only field/component whitelist

        store_fields: solve only: per-call HDF5 persistence override ('none', 'scalars', or 'fields')

        strict_material_range: solve only: refuse out-of-range material temperature evaluations with an error instead of clamping and emitting a warning (default false; overrides project strict_material_range)

        supersede: replace a queued request of the same kind and targets

        tolerance: convergence: largest accepted relative difference"""
        ...
    def queue_list(self, *, owner: Any = ..., state: Any = ...) -> Any:
        """List the queue

        Every job of this session and every item that another program wrote into the workspace queue (`foreign`, with a `shared_id`), oldest first, with its state (`queued`, `running`, `done`, `cancelled`, `failed`), lane, owner, priority, position in the queue, the time it waited and ran, its stage, what it was asked (`kind`, `targets`), `project_changed` and `applied`.

        owner: only this owner: gui, ai or cli

        state: only this state"""
        ...
    def queue_get(self, *, id: Any = ..., shared_id: Any = ...) -> Any:
        """One job of the queue

        The entry of `queue_list` for one job and the last lines of its stage log. Give `id` (a job of this session) or `shared_id` (an item of the workspace queue).

        id: job id

        shared_id: an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"""
        ...
    def queue_cancel(self, *, id: Any = ..., shared_id: Any = ...) -> Any:
        """Cancel a queued or running job

        A queued job never runs. A running one stops at its next check (a factorisation in progress finishes first; a solve in a worker process is stopped at once); `cancel_requested` says so until it stops. Give `id` or `shared_id`.

        id: job id

        shared_id: an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"""
        ...
    def queue_hold(self, *, id: Any = ..., shared_id: Any = ...) -> Any:
        """Hold a queued job

        Keeps a queued job from starting until `queue_release`. Give `id` or `shared_id`.

        id: job id

        shared_id: an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"""
        ...
    def queue_release(self, *, id: Any = ..., shared_id: Any = ...) -> Any:
        """Release a held job

        Give `id` or `shared_id`.

        id: job id

        shared_id: an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"""
        ...
    def queue_set_priority(self, *, priority: Any, id: Any = ..., shared_id: Any = ...) -> Any:
        """Change the priority of a queued job

        1 runs first, 3 last. Give `id` or `shared_id`.

        id: job id

        priority: 1, 2 or 3

        shared_id: an item of the workspace queue (from queue_list), instead of `id`: the queue is shared, so it can be an item another program wrote"""
        ...
    def queue_pause(self) -> Any:
        """Pause the queue

        Nothing new starts; what runs finishes."""
        ...
    def queue_resume(self) -> Any:
        """Resume the queue"""
        ...
    def queue_wait(self, *, id: Any, timeout_s: Any) -> Any:
        """Wait for a job, at most a while

        Waits for the job up to `timeout_s` seconds (required: a tool call must not block for ever) and applies its outcome. At the timeout it returns the job's entry with `waiting: true`, state and stage, and the job goes on.

        id: job id

        timeout_s: longest wait in seconds"""
        ...
    def sweep_run(self, *, checkpoint_lzf: Any = ..., checkpoint_path: Any = ..., exclude_pml_fields: Any = ..., force: Any = ..., hold: Any = ..., isolate: Any = ..., memory_wait_timeout_s: Any = ..., name: Any = ..., physics: Any = ..., points: Any = ..., post_analyses: Any = ..., priority: Any = ..., reuse: Any = ..., sampling: Any = ..., save_fields: Any = ..., series: Any = ..., shared: Any = ..., store_field_domains: Any = ..., store_field_names: Any = ..., store_fields: Any = ...) -> Any:
        """Run a sweep: one recorded run per point

        Queues one solve per explicit point (`points` or `series`) or streams a deterministic LHS / Sobol QMC ensemble (`sampling`, checking geometry and `SimplexMesh::check()` per sample and recording invalid samples as `skipped_invalid_geometry` without aborting the ensemble). An explicit point is a list of edits (`{ "cmd": "set_param", "args": { "name": "w", "value": 4e-7 } }`) applied to a copy of the project on demand without upfront `Vec<Engine>` cloning. `physics` is the code or list solved at every point (default: what a solve would solve). Points run at priority 3 on the engine's mesh/solve stage caches; optionally pass `checkpoint_path` (`.h5`) to stream points and skipped metadata incrementally to HDF5 `SweepCheckpoint`. Read the table with `sweep_table`.

        checkpoint_lzf: compress checkpoint columns with Shuffle+LZF; default false

        checkpoint_path: optional .h5 file path for incremental HDF5 SweepCheckpoint streaming of solved points and skipped invalid geometries

        exclude_pml_fields: mask PML regions when persisting sweep HDF5 fields; default false

        force: start even when the memory estimate says this machine cannot hold the solve (an estimate exists once earlier solves of this kind ran in workers); without it such a solve is refused, and one that fits the machine but not the memory free now waits

        hold: queue the points held; release each with queue_release

        isolate: solve every point in a worker process, as for solve_run

        memory_wait_timeout_s: maximum seconds (>= 0) to wait per sweep point when free RAM is below the solve estimate (overrides NYX_MEMORY_WAIT_TIMEOUT_S and engine default)

        name: a name for the table

        physics: code or list of codes to solve at every point

        points: the points, each a list of edits

        post_analyses: read-only post-solve analyses or field reductions run on full in-memory fields before fields are dropped (either { "analysis": "...", "physics"?: "...", "params"?: {...} } shorthand or { "cmd": "analyse" | "eme_sweep" | "integrate" | "confinement" | "extremum" | "probe" | "line_cut" | "slice_grid" | "overlap" | "driven_sparams", "args": {...} })

        priority: 1, 2 or 3; default 3

        reuse: `warm`: each point starts its eigensolves from the modes of the previous point instead of a random block (the first point only records them), which shortens the iterations of a sweep that keeps its mesh (a material, a study value, a boundary condition, a frequency with the mesh not sized by the physics; a point whose mesh or number of unknowns differs starts cold). The numbers agree to the solver's tolerance but not bit for bit with a cold solve, so a warm point is marked `exploratory` in its row and run (`reuse`) until it is solved cold. Default `none`: every point is a cold solve

        sampling: deterministic LHS / Sobol QMC streaming design-of-experiments (alternative to `points` or `series`)

        save_fields: when false, omit mesh and nodal/cell field arrays from worker HDF5 I/O and stored results at every sweep point after running any post_analyses; default true

        series: one command repeated with `field` set to each value

        shared: hand the solve to the queue of the workspace, which every program that uses the workspace shares (the window, the MCP server, `nyx queue`): a queue worker process runs the items one at a time in a worker, and keeps running when the program that asked is closed. Default: what the program was set up to do; implies a worker process

        store_field_domains: persistence-only domain whitelist for sweep HDF5 blobs

        store_field_names: persistence-only field/component whitelist for sweep HDF5 blobs

        store_fields: HDF5 persistence policy for sweep points ('none' default, 'scalars', or 'fields')"""
        ...
    def sweep_table(self, *, sweep: Any = ..., wait_s: Any = ...) -> Any:
        """The table of a sweep

        Applies the points that have finished and returns one row per point: its label and edits, its state (`queued`, `running`, `done`, `skipped_invalid_geometry`, `cancelled`, `failed`), the numbers of each physics solved (eigenvalues, values, numeric scalars), the unknowns and cells, the seconds and the run it was recorded as, plus `skipped_invalid_geometry` counts and optional HDF5 `checkpoint_path` when running QMC/checkpointed sweeps. With `wait_s` it waits up to that many seconds for the points to finish (`complete` says whether they all have). Without `sweep` it lists the sweeps of this session.

        sweep: the sweep's number

        wait_s: longest wait in seconds, default 0"""
        ...
    def sweep_cancel(self, *, sweep: Any) -> Any:
        """Cancel the points of a sweep that have not finished

        Queued points never run; a running one stops at its next check.

        sweep: the sweep's number"""
        ...
    def sensitivity_run(self, *, objective: Any, params: Any, fd_check: Any = ..., include_densities: Any = ..., isolate: Any = ..., physics: Any = ..., shape_step_rel: Any = ..., wait: Any = ...) -> Any:
        """Compute discrete adjoint sensitivities

        Evaluates the scalar or composite (`weighted_sum`, `smooth_min`) objective `J(p)` and its exact discrete adjoint, modal, or analytical Redheffer EME sensitivity gradient `dJ/dp` across named CAD parameters (`param_var`, via harmonic mesh-velocity extension), scalar material properties (`material_scalar`), EME segment lengths (`eme_segment_length`, via `dP_c/dL_c = -j beta_c P_c`), and Helmholtz-filtered SIMP/RAMP/optical cellwise densities (`topology_density`) without finite-difference solve loops. Pass `fd_check` (`true` or `{ step, params? }`) to spot-check central finite differences against the adjoint gradient.

        fd_check: optional central finite-difference spot-check against the adjoint gradient

        include_densities: include projected physical densities in the reply when topology parameters are present, default true

        isolate: run in an isolated worker process so out-of-memory stops or cancellation cannot affect the engine (default: follows engine worker isolation policy)

        objective: scalar or composite objective (`weighted_sum`, `smooth_min`) differentiated by discrete adjoint or modal sensitivity

        params: design parameters differentiated or optimized (`param_var`, `material_scalar`, `eme_segment_length`, or `topology_density`)

        physics: the three-letter code of the physics

        shape_step_rel: optional relative CAD step size for harmonic boundary velocity extraction, default 1e-6

        wait: wait until finished (default true); when false, start as a background job and return { job }"""
        ...
    def optimize_run(self, *, objective: Any, params: Any, algorithm: Any = ..., apply: Any = ..., checkpoint_path: Any = ..., constraints: Any = ..., continuation_schedule: Any = ..., ftol: Any = ..., gtol: Any = ..., isolate: Any = ..., max_iters: Any = ..., move_limit: Any = ..., optimize: Any = ..., physics: Any = ..., remesh: Any = ..., sense: Any = ..., shape_step_rel: Any = ..., wait: Any = ..., xtol: Any = ...) -> Any:
        """Run gradient-based shape, material, or topology optimization

        Optimizes CAD geometry parameters, scalar material properties, EME propagation segment lengths (`eme_segment_length`), or unstructured Helmholtz-filtered cellwise topology densities using `lbfgs`, `ncg` (Polak-Ribiere+), or constrained `mma` (method of moving asymptotes) driven by exact discrete adjoint / analytical Redheffer gradients, optional Heaviside `beta` continuation stages, and modal eigenvector tracking. Stores the final solved result (attaching `topology_density` when present) and optionally writes a JSON checkpoint to `checkpoint_path`.

        algorithm: gradient optimizer: lbfgs (default), ncg (Polak-Ribiere+ nonlinear conjugate gradients), or mma (method of moving asymptotes)

        apply: apply optimized parameters and store the final solved result on the active project, default true

        checkpoint_path: optional JSON file path for writing optimization history and final design checkpoint

        constraints: inequality constraints c_i(x) <= 0 enforced by mma

        continuation_schedule: optional multi-stage Heaviside beta continuation schedule [{ beta, max_iters }]

        ftol: relative objective change threshold (> 0) for lbfgs and ncg, default 1e-12

        gtol: relative gradient norm convergence threshold (> 0) for lbfgs and ncg, default 1e-6

        isolate: run in an isolated worker process so out-of-memory stops or cancellation cannot affect the engine (default: follows engine worker isolation policy)

        max_iters: maximum optimizer iterations per stage (>= 1), default 50

        move_limit: fractional per-iteration box move limit (> 0) for mma, default 0.2

        objective: scalar or composite objective (`weighted_sum`, `smooth_min`) differentiated by discrete adjoint or modal sensitivity

        optimize: optional OptimizeSpec object overriding default optimizer tolerances, constraints, or continuation stages

        params: design parameters differentiated or optimized (`param_var`, `material_scalar`, `eme_segment_length`, or `topology_density`)

        physics: the three-letter code of the physics

        remesh: rebuild the CAD mesh at every shape evaluation instead of smooth harmonic mesh morphing, default false

        sense: optimization direction: minimize (default) or maximize

        shape_step_rel: optional relative CAD step size for harmonic boundary velocity extraction, default 1e-6

        wait: wait until finished (default true); when false, start as a background job and return { job }

        xtol: maximum design variable step threshold (> 0) for mma, default 1e-6"""
        ...
    def poll_jobs(self) -> Any:
        """Apply finished jobs

        Applies every job that has finished since the last call and returns what each came to."""
        ...
    def result_info(self, *, physics: Any = ...) -> Any:
        """Describe the results

        For each physics solved: the study, size, time, `time_convention: "exp(+j*omega*t)"` (`Im f > 0` indicates temporal decay), `degeneracy_groups` (`indices`, `center`, `spread_rel`, `multiplicity`), `warnings` (including degenerate-multiplet truncation alerts), structured `ports` (`names`, `freqs_hz`, `s_matrix` as `[re, im]` pairs, `s21_db`), solutions with unified `value`, `eigenvalue: [re, im]`, `Q` (`|Re| / (2 |Im|)`, or `null` when lossless), `n_g`, `multiplicity`, nodal `fields` (node-averaged, real) and `cell_fields` (per-cell complex/real fields the reductions read), scalars, unconditional solver `diagnostics` and numerical `error_budget`, `stale` (whether what this result was made from has changed since: its own problem, the materials, the mesh or a physics it takes fields from) and `age_s` (seconds since it was stored), and `validated`: `{state, tier, reason, check?}` where `state` is `exploratory` (no mesh-convergence check with a tolerance has passed on this problem), `checked` (one did or flux bounds certified it) or `check_not_affordable` (not checked, and a check is expected not to fit this machine). A stale result is never checked; every answer that carries `stale` carries `validated`.

        physics: the three-letter code of the physics"""
        ...
    def driven_sparams(self, *, physics: Any = ..., port: Any = ..., z_ref: Any = ..., z_ref_ohm: Any = ...) -> Any:
        """Read driven port S-parameters and power

        Returns structured complex S-parameters (`ports` as a list of verbatim port names preserving commas such as `top:(0,0)TE`, `freqs_hz`, `z0_ohm`, `s_matrix` as `[re, im]` pairs, `s21_db`, optionally renormalized to `z_ref_ohm`) together with per-port/channel power (`channel_power`) and summed logical-port power `reflectance` and `transmittance` for the selected incident `port` (index or verbatim name, default 0).

        physics: the three-letter code of the physics

        port: optional incident port name (preserved verbatim, including commas such as 'top:(0,0)TE') or 0-based port index; default 0

        z_ref: alias for `z_ref_ohm`

        z_ref_ohm: optional scalar or per-port target circuit reference impedance Z_ref (Ohm) for Kurokawa S-matrix renormalization"""
        ...
    def result_field(self, *, field: Any, physics: Any, max_values: Any = ..., solution: Any = ...) -> Any:
        """Read a field

        The values of one field of one solution (sampled evenly when there are more than `max_values`), with `stale` and `age_s` of the result it was read from.

        field: field name

        max_values: default 2000

        physics: the three-letter code of the physics

        solution: solution number from 0, default 0"""
        ...
    def get_guide(self, *, topic: Any = ...) -> Any:
        """Read a nyx guide

        Read a short guide. Call with topic nyx-instructions before using other nyx tools. Other topics: geometry, optical-modes (reading mode tables), cqed (superconducting qubit capacitance, inductance, EPR, Hamiltonian and TLS participation), phononics-mems (solid mechanics, prestressed modal, MEMS, piezoelectric, thermal coupling), troubleshooting (errors).

        topic: which card; omit for nyx-instructions"""
        ...
    def field(self, *, name: Any, physics: Any = ..., solution: Any = ...) -> Any:
        """A handle to a field

        A handle to a field of a solution, to compute with (`integrate`, `extremum`, `probe`, `line_cut`, `overlap`, `confinement`, `field_op`). A handle is a small value, not the field: it names the physics, the solution and the field, and is read from the stored result each time it is used. A name is a per-cell field of the solution (`Ex`, `uz`, ...: complex when the solve is) or else a flat field of `result_info` (`T`, `|E|`: real). A vector name (`E` when `Ex` and `Ez` exist) answers one handle per component.

        name: field name, e.g. Ex, or a vector name such as E

        physics: the three-letter code of the physics

        solution: solution number from 0, default 0"""
        ...
    def field_op(self, *, args: Any, op: Any, n: Any = ..., physics: Any = ..., solution: Any = ..., wavelength: Any = ...) -> Any:
        """Arithmetic on handles

        Combines handles: `add`, `mul` (two or more operands), `sub`, `div`, `neg`, `abs`, `abs2` (|z|^2 with no square root), `re`, `im`, `conj`, `sqrt` and `pow` (with `n`, a whole number 1 to 16). An operand is a handle, a field name of `physics`/`solution`, a number, or another operation `{op, args}`. The operation is checked against the results and returned as one handle.

        args: the operands

        n: the power, for pow

        op: add, sub, mul, div, neg, abs, abs2, re, im, conj, sqrt or pow

        physics: the three-letter code of the physics

        solution: default 0

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def integrate(self, *, expr: Any, boundary: Any = ..., by_region: Any = ..., physics: Any = ..., region: Any = ..., revolution: Any = ..., side: Any = ..., solution: Any = ..., solutions: Any = ..., time: Any = ..., wavelength: Any = ...) -> Any:
        """Integrate an expression over a region

        The integral of an expression of fields over a region (a region name, comma list or `name*`; default the whole mesh), with the finite-element quadrature rule (degree 4 on 3D and low-degree 2D formulas; automatically promoted to degree 6 or degree 8 on 2D triangles and up to degree 9 on 1D boundary edges for higher-degree expressions or `revolution: true`). A real expression answers a number, a complex one [re, im]. `measure` is the area or volume of the region. `revolution: true` weights by 2 pi r for a body of revolution (a 2D r-z mesh; defaults to `true` for axisymmetric studies and `false` otherwise). BATCH REDUCTIONS: pass `solutions` (`"all"` or a list of 0-based indices), `by_region: true`, or a batch `expr` list `["abs2(Ex)", "abs2(Ey)"]` / named map `{"energy": "...", "ex2": "..."}` to evaluate every `(solution, region, expr)` combination in a single bit-exact quadrature pass. Answers `stale` and `age_s` of what it read. FORMULAS (every `expr` of the reductions takes one): a text such as `abs(Ex)^2 * eps_r` or `where(x > 0, T, 0)`, parsed once and evaluated at each point in Rust. Numbers (`2j` is imaginary), `pi`, `e`, `mu_0`, `eps_0`, `c_0`, `+ - * / ^`, comparisons, `and or not`; functions `abs abs2 re im conj sqrt exp sin cos arg log log10 tan sinh cosh tanh atan step min max atan2` and `where(cond, a, b)` (only the branch that applies is evaluated, so `where(x != 0, 1/x, 0)` is safe; C-style ternary `a ? b : c` is not supported). Names: the coordinates `x y z`; the fields of the result (`Ex`, `T`; in backticks when the name is not an identifier, `` `|E|` ``; `` `ems:Ex` `` or `` `ems:1:Ex` `` in backticks for another physics or solution); material values by their descriptor name (`eps_r`, `rho`; `eps` means `eps_r`; `material("rho")` to be explicit); `region("Si")` is 1 inside the region and 0 outside. A name like `E` stands for the vector (Ex, Ey, Ez) when the solution has those components: `dot(a, b)`, `inner(a, b)` (conjugates a), `cross`, `norm(v)`, `norm2(v)`, `E.x`. Orders, comparisons, `log` and `tan` read real values: wrap a complex one in `abs`, `re` or `im`. A material value is the one the solver saw in each cell. A tensor property (`eps_r`, `k`, `alpha`) has its entries as `eps_r_xx`, `eps_r_yy`, `eps_r_zz`, `eps_r_xy`, `eps_r_xz`, `eps_r_yz` in wafer axes with the crystal orientation applied (an isotropic material is the scalar times the identity); the plain `eps_r` is refused on a mesh where some material is a tensor. BOUNDARY INTEGRALS: with `boundary` (an outer boundary such as "window.top", an interface "oxide|silicon", or an interior 3D sheet) the sum is over the facets of the boundary instead of the cells: a line integral on a 2D mesh, a surface integral on a 3D one, with `revolution` weighting by 2 pi r. The formula may use `nx`, `ny`, `nz`, the unit normal in wafer axes, so the flux of a vector F is `dot(F, [nx, ny, nz])`. At an interface or interior sheet give `side` (a region name, or "+z"/"-z" for a sheet inside one region); the normal points out of it. On an outer boundary no `side` is needed. `wavelength` (m) reads the material values at that wavelength, not the study's; the fields stay those of the solve.

        boundary: integrate over the facets of this boundary (an outer boundary name, an interface "a|b", or a 3D sheet) instead of over cells: a line integral on a 2D mesh, a surface integral on 3D. The formula may use nx, ny, nz, the unit normal. Not with region or by_region

        by_region: accumulate per-region integrals across every domain (or within `region`) in a single pass, default false

        expr: a formula string such as "abs(Ex)^2 * eps_r", a handle/AST object ({op, args}, {field, ...}), a batch list of expressions ["abs2(Ex)", "abs2(Ey)"], or a batch named map {"energy": "...", "ex2": "..."}

        physics: the three-letter code of the physics

        region: region name(s); default all

        revolution: weight by 2 pi r (default true for axisymmetric studies, false otherwise)

        side: with boundary: the region (or "+z"/"-z" for a sheet inside one region) an interface is read in; the normal points out of it. Not needed on an outer boundary

        solution: 0-based solution index, default 0 (mutually exclusive with solutions and time)

        solutions: "all" or a list of 0-based solution indices to integrate in a single pass

        time: for transient or FDTD results, pick the stored time step nearest to this time in seconds (mutually exclusive with solution and solutions)

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def extremum(self, *, expr: Any, boundary: Any = ..., interior: Any = ..., op: Any = ..., physics: Any = ..., region: Any = ..., side: Any = ..., solution: Any = ..., wavelength: Any = ...) -> Any:
        """Largest or smallest value of an expression

        The largest (`op: max`, default) or smallest (`min`) real value of an expression in a region or along a `boundary` (outer boundary, interface `a|b`, or interior sheet; optional `side`). By default reports the extremum at the nodes while checking P2 candidate cells/facets for larger interior peaks (`interior_extremum`); pass `interior: true` to return the P2 sub-sampled/Newton-refined interior extremum directly as `value`. A complex expression has no order: wrap it in `abs`, `abs2`, `re` or `im` (or real non-negative expressions such as `sqrt(abs2(Ex)+abs2(Ey)+abs2(Ez))`).

        boundary: restrict the extremum to facets of this boundary (an outer boundary name, an interface "a|b", or a sheet; mutually exclusive with `region`)

        expr: a formula text such as "abs(Ex)^2 * eps_r" (see integrate), a handle, a field name, a number or {op, args}

        interior: for P2 fields, return the sub-sampled and Newton-refined interior extremum directly in `value` instead of the nodal value; default false still checks peak candidates and surfaces `interior_extremum` when higher

        op: default max

        physics: the three-letter code of the physics

        region: region name(s); default all (mutually exclusive with `boundary`)

        side: with `boundary`: the region (or "+z"/"-z" for a sheet inside one region) an interface is read in

        solution: default 0

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def probe(self, *, expr: Any, points: Any, average: Any = ..., physics: Any = ..., solution: Any = ..., time: Any = ..., wavelength: Any = ...) -> Any:
        """Value of an expression at points

        The value of an expression at points, interpolated in the cell that holds each point (or averaged over all cells whose domain contains the point within tolerance when `average: true`). Points are in mesh axes: [x, z] on a 2D mesh, [x, y, z] on a 3D one. A point outside the mesh answers `inside: false` and a null value. On transient or FDTD results, pass `time` (seconds) to select the nearest stored time step (returning `solution` and `time_s`). Conditional formulas use `where(cond, a, b)` rather than C-style ternary `a ? b : c`.

        average: when true, locate all cells containing each point within tolerance and average the evaluated value across them; default false (first containing cell)

        expr: a formula text such as "abs(Ex)^2 * eps_r" (see integrate), a handle, a field name, a number or {op, args}

        physics: the three-letter code of the physics

        points: a list of points, each a list of coordinates

        solution: default 0 (mutually exclusive with time)

        time: for transient or FDTD results, pick the stored time step nearest to this time in seconds (mutually exclusive with solution)

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def line_cut(self, *, expr: Any, to: Any, n: Any = ..., physics: Any = ..., solution: Any = ..., wavelength: Any = ..., **more: Any) -> Any:
        """Values of an expression along a line

        The value of an expression at `n` equally spaced points from `from` to `to` (inclusive), with the distance `s` along the line. Points outside the mesh answer `inside: false`.

        expr: a formula text such as "abs(Ex)^2 * eps_r" (see integrate), a handle, a field name, a number or {op, args}

        from: start point: [x, z] on a 2D mesh, [x, y, z] on a 3D one

        n: number of points, default 101

        physics: the three-letter code of the physics

        solution: default 0

        to: end point

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def slice_grid(self, *, expr: Any, bounds: Any = ..., nx: Any = ..., ny: Any = ..., offset: Any = ..., origin: Any = ..., physics: Any = ..., plane: Any = ..., solution: Any = ..., u: Any = ..., v: Any = ..., wavelength: Any = ...) -> Any:
        """Values of an expression on a 2D regular grid

        Evaluates an expression across a regular `ny x nx` grid in mesh coordinates (2D wafer `(x, z)` or a 2D slice plane in 3D via `plane`/`offset` or `origin`/`u`/`v`), returning `values` in row-major `[ny, nx]` order with coordinates and an `inside` mask. Each axis accepts `2` to `1024` samples subject to a total point cap `nx * ny <= 16384` for JSON `slice_grid` (`nx * ny <= 262144` via binary RPC `array`).

        bounds: optional [[u0, v0], [u1, v1]] corners (metres) clipping the 2D plane

        expr: a formula text such as "abs2(Ex)" (see integrate), a handle, a field name, a number or {op, args}

        nx: number of grid samples along u (default 64, 2 to 1024; total nx * ny <= 16384 in JSON slice_grid, or <= 262144 via binary RPC array)

        ny: number of grid samples along v (default 64, 2 to 1024; total nx * ny <= 16384 in JSON slice_grid, or <= 262144 via binary RPC array)

        offset: on a 3D mesh with `plane`, coordinate along the plane normal in metres (default mid-plane of mesh bounds)

        origin: explicit slice origin point in mesh coordinates (must be paired with `u` and `v`)

        physics: the three-letter code of the physics

        plane: on a 3D mesh, slice plane orientation (default "xy")

        solution: default 0

        u: explicit slice u-axis span vector in mesh coordinates

        v: explicit slice v-axis span vector in mesh coordinates

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def overlap(self, *, a: Any, b: Any, physics: Any = ..., region: Any = ..., revolution: Any = ..., solution: Any = ..., wavelength: Any = ...) -> Any:
        """Overlap of two fields

        The overlap integral of two fields (or two lists of components, e.g. [Ex, Ey, Ez]) over a region: the complex integral of sum_k conj(a_k) b_k, the two norms (integrals of sum_k |c_k|^2) and the coefficient |overlap|^2 / (norm_a norm_b), a number from 0 to 1.

        a: a field, a formula, an expression, or a list of components

        b: a field, a formula, an expression, or a list of components

        physics: the three-letter code of the physics

        region: region name(s); default all

        revolution: weight by 2 pi r, default false

        solution: default 0

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve"""
        ...
    def confinement(self, *, fields: Any, by_region: Any = ..., expr: Any = ..., physics: Any = ..., region: Any = ..., regions: Any = ..., revolution: Any = ..., solution: Any = ..., solutions: Any = ..., wavelength: Any = ..., weight: Any = ...) -> Any:
        """Fraction of a field in a region

        The integral of sum_k |c_k|^2 over one or more regions divided by the same over the whole mesh, for the components `fields` (e.g. [Ex, Ey, Ez]). Without `weight` it has no material weight; give `weight` a real formula such as "eps_r" for the energy fraction (the integrand is weight * sum_k |c_k|^2, in each region and over the whole mesh). Pass `solutions` (`"all"` or a list of 0-based indices), `by_region: true`, or `regions` (`[str]`) to accumulate all requested solutions and regions in a single bit-exact quadrature pass.

        by_region: compute confinement fractions across every region of the mesh (or within `region`) in a single pass, default false

        expr: optional alias for `fields`: a field, formula, expression, or list of components

        fields: a field, a formula, an expression, or a list of components

        physics: the three-letter code of the physics

        region: the region (or list of regions) the fraction is of; omit when `regions` or `by_region: true` is given

        regions: batch list of region names to compute confinement fractions over in a single pass

        revolution: weight by 2 pi r, default false

        solution: 0-based solution index, default 0 (mutually exclusive with solutions)

        solutions: "all" or a list of 0-based solution indices to evaluate in a single pass

        wavelength: metres: where the material values of a formula (eps_r of a dispersive model) are read; default the wavelength of the study. The fields stay those of the solve

        weight: a real formula that multiplies the integrand at each point, e.g. eps_r; default none"""
        ...
    def add_absorbing_layer(self, *, axis: Any = ..., center: Any = ..., coord: Any = ..., grading: Any = ..., layer_grading: Any = ..., layers: Any = ..., mode: Any = ..., name: Any = ..., regions: Any = ..., sides: Any = ..., thickness: Any = ..., window: Any = ...) -> Any:
        """Add an outward absorbing layer

        Adds an outward zero-padding absorbing layer (`Op::Pml` with `mode = "Outward"`, `window = null`, `coord = "Auto"`, `layer_grading = 2.0`, `thickness = "auto"`, `layers = "auto"`) around the exterior of the physical domain across Cartesian, Cylindrical, or Spherical topologies.

        axis: optional cylinder axis (X, Y, or Z)

        center: optional centre [x, y, z] (or [x, z] in 2D) for Cylindrical or Spherical shells

        coord: coordinate topology, default "Auto"

        grading: polynomial stretch profile order m, default 2.0

        layer_grading: geometric mesh layer grading ratio (>= 1; default 2.0)

        layers: number of structured element layers across the shell, or "auto" (default "auto")

        mode: growth mode, default "Outward"

        name: feature name; omit for pml1, pml2, ...

        regions: regions to extrude (empty: all)

        sides: active sides from ["XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"] (in 2D `(x, z)` cross-sections use XMin/XMax/ZMin/ZMax; in 3D and swept 3D waveguide meshes (`dim = 3` + `set_mesh(sweep=...)`) `YMin`/`YMax` add structured Prism/Hex propagation-end PMLs; empty: all)

        thickness: layer thickness in metres, or "auto" (default "auto")

        window: optional window feature when mode is Inward"""
        ...
    def add_pml_conditions(self, *, physics: Any, auto_scale: Any = ..., profile: Any = ..., strength: Any = ..., target_reflection: Any = ...) -> Any:
        """Add the absorbing-layer conditions

        Adds a `pml` (or `infinite_element` for static studies) condition for every absorbing piece the geometry made with `add_pml` or `add_absorbing_layer` (replacing earlier ones on those pieces), so the physics absorbs where the geometry says. When `strength <= 0` or `auto_scale: true`, parameters are jointly auto-calibrated across materials sharing each PML slab/shell from the study's wavelengths.

        auto_scale: jointly auto-calibrate strength, profile, and kappa_max/curvature from study wavelengths across materials sharing each PML slab/shell

        physics: the three-letter code of the physics

        profile: stretching profile ("auto" selects kappa_polynomial for eigenproblems/waveguides and rational for direct driven/static problems)

        strength: imaginary stretch at the outer edge (default 3; <= 0 auto-calibrates from study wavelengths)

        target_reflection: target normal-incidence amplitude reflection R_0 when auto_scale is enabled, default 1e-6"""
        ...
    def pml_diagnostics(self) -> Any:
        """Absorbing-layer mesh and stability diagnostics

        Returns absorbing-layer diagnostics across all PML domains: uncut `element_counts`, `min_pml_scaled_jacobian`, `pml_warnings`, normalized penetration depth `s_dist_bounds` `[0.0, 1.0]`, analytical electrical thickness (`electrical_thickness_min`) and reflection estimate (`theoretical_r0_max`, `theoretical_r0_db`), conductor/port clearance (`min_conductor_clearance_m`, `min_port_clearance_m`), `suggestions`, and pre-solve Christoffel backward-wave check (`has_backward_wave`, `min_projection`, `recommended_mpml_ratio`)."""
        ...
    def list_materials(self) -> Any:
        """List the materials

        The materials a problem can name: those of the library (material files) and those the project carries."""
        ...
    def describe_material(self, *, name: Any) -> Any:
        """Describe a material

        What a material gives (elastic class, optical model, thermal, electrical) and its TOML text.

        name: material name"""
        ...
    def add_material(self, *, name: Any, toml: Any) -> Any:
        """Add a material to the project

        Adds (or replaces) a material the project carries, as TOML text (units are written in the file; `extends = "silicon"` starts from a library material). Read at once, so a mistake is reported here.

        name: material name

        toml: the material file text"""
        ...
    def remove_material(self, *, name: Any) -> Any:
        """Remove a project material

        name: material name"""
        ...
    def list_remote_materials(self, *, domain: Any = ...) -> Any:
        """List downloadable remote materials

        Curated presets from open material databases (`refractiveindex.info`, `AFLOW`, `NumBAT`) that `fetch_material` can download and convert on demand.

        domain: physics domain filter, default all"""
        ...
    def import_material(self, *, content: Any, format: Any, name: Any, add_to_project: Any = ..., description: Any = ..., extends: Any = ..., folder: Any = ...) -> Any:
        """Import an external material record

        Converts raw payload text from an open database (`rii` YAML, `aflow` JSON, `mp` JSON or `numbat` JSONC) into validated TOML, optionally extending a library material and adding it to the project or writing `<name>.toml` into `folder`.

        add_to_project: add the converted material to the active project (default true)

        content: raw YAML, JSON or JSONC payload text from the external database

        description: optional one-line comparative summary written into the material description field

        extends: optional base material name in the library to inherit unprovided properties from

        folder: optional destination folder to write <name>.toml into

        format: source database format: rii, aflow, mp or numbat

        name: material name without slashes or commas"""
        ...
    def fetch_material(self, *, source: Any, add_to_project: Any = ..., api_key: Any = ..., description: Any = ..., extends: Any = ..., folder: Any = ..., name: Any = ..., target: Any = ...) -> Any:
        """Download a material from an open database

        Downloads a preset or database entry over HTTPS (no redirects) from an allowlisted host (`api.materialsproject.org`, `aflowlib.org`, `aflow.org`, `aflowlib.duke.edu`, `refractiveindex.info`, or curated `raw.githubusercontent.com` repo paths), converts it into validated TOML, and optionally adds it to the project or writes `<name>.toml` into `folder`. Refused in sandboxed script mode (`path_root`).

        add_to_project: add the downloaded material to the active project (default true)

        api_key: optional Materials Project API key (falls back to MP_API_KEY environment variable; sent only to api.materialsproject.org via curl stdin, never stored)

        description: optional one-line comparative summary written into the material description field

        extends: optional base material name in the library to inherit unprovided properties from

        folder: optional destination folder to write <name>.toml into

        name: material name in TOML (`[A-Za-z0-9_-]+`, 1..=64, no Windows reserved device names); defaults to the preset id or derived entry stem

        source: curated preset id (from `list_remote_materials`), `catalog`, `rii`, `aflow`, `mp` or `numbat`

        target: preset id, database entry key, Materials Project id (e.g. mp-149), AFLOW query, NumBAT stem or allowlisted https URL (refused for `mp` or when an API key is present); omit when `source` is a preset id"""
        ...
    def search_remote_materials(self, *, query: Any, api_key: Any = ..., domain: Any = ..., live: Any = ..., source: Any = ...) -> Any:
        """Search curated and live open material databases

        Searches the curated remote material presets by keyword, formula, domain or source database, and optionally queries live AFLOW and Materials Project HTTPS endpoints (live queries are refused in sandboxed script mode).

        api_key: optional Materials Project API key for live mp queries (falls back to MP_API_KEY environment variable)

        domain: physics domain filter, default all

        live: also query live AFLOW and Materials Project HTTPS endpoints (refused in sandboxed script mode), default false

        query: search keyword, chemical formula or material identifier (e.g. Si, AlN, LiNbO3, mp-149)

        source: database filter, default all"""
        ...
    def evaluate_material(self, *, name: Any, b_0_t: Any = ..., cut: Any = ..., e_field: Any = ..., euler_deg: Any = ..., film_model: Any = ..., frequency: Any = ..., guide_along: Any = ..., mu_c_ev: Any = ..., temperature: Any = ..., thickness: Any = ..., wavelength: Any = ...) -> Any:
        """Evaluate a material at temperature, frequency and wavelength

        Evaluates a material's temperature-, frequency-, wavelength- and electric-field-dependent properties: thermal curves at T, optical (n, k) and complex permittivity at (wavelength, T), microwave complex permittivity and TLS loss tangent at (frequency, T, e_field), piezoelectric Legendre duals (eps_clamped, eps_free, C^E, C^D), photoelastic, electro-optic, viscoelastic, BCS superconducting surface impedance, and `[sheet_2d]` tensor conductivity (`sigma_xx`, `sigma_xy`, `sigma_yx`, `sigma_yy`). Pass Bunge Z-X-Z `euler_deg` (e.g. sapphire `r-plane` `c_proj`: `[0, 57.6, 0]` for `eps_yz != 0`; `a`: `[90, 57.6, 0]` for `eps_xz != 0`; see `crystal_euler`) or `cut`/`guide_along` directly.

        b_0_t: out-of-plane magnetic bias override in Tesla for Kubo/Hall [sheet_2d] conductivity

        cut: optional wafer plane cut (e.g. 'r-plane', 'c-plane', '(001)'; mutually exclusive with euler_deg)

        e_field: electric-field amplitude in V/m for saturable TLS dielectric loss

        euler_deg: Bunge Z-X-Z crystal orientation angles in degrees [phi1, Phi, phi2]

        film_model: thin-film boundary formula for BCS sheet impedance, default kerr

        frequency: evaluation frequency in Hz for microwave dielectric, BCS superconducting, and [sheet_2d] models

        guide_along: optional waveguide propagation axis in the cut plane (e.g. 'c_proj', 'a', '[110]')

        mu_c_ev: chemical potential override in eV for Kubo [sheet_2d] graphene conductivity

        name: material name in the library or active project

        temperature: evaluation temperature in K (default: material reference_temperature)

        thickness: film thickness in m for BCS superconducting sheet impedance

        wavelength: evaluation free-space wavelength in m for optical and [sheet_2d] dispersion models"""
        ...
    def crystal_euler(self, *, cut: Any, material: Any, guide_along: Any = ...) -> Any:
        """Resolve a crystal wafer cut to Bunge Z-X-Z Euler angles

        Converts a crystal wafer plane `cut` (for example `r-plane`, `c-plane`, `a-plane`, `m-plane`, `x-cut`, `y-cut`, `z-cut`, `(001)`, `(110)`, `(111)`) and optional waveguide propagation axis `guide_along` (for example `c_proj`, `a`, `m`, `[110]`, `[100]`) into canonical Bunge Z-X-Z angles `euler_deg = [phi1, Phi, phi2]` in the Nyx wafer frame (`+x` lateral, `+y` propagation, `+z` wafer normal). Examples for `sapphire`: `r-plane` + `c_proj` -> `[0, 57.6, 0]` (`eps_yz != 0, eps_xz = 0`); `r-plane` + `a` -> `[90, 57.6, 0]` (`eps_xz != 0, eps_yz = 0`); `c-plane` -> `[0, 0, 0]`; for `silicon`: `(001)` + `[110]` -> `[45, 0, 0]`.

        cut: crystal wafer plane cut ('r-plane', 'c-plane', 'a-plane', 'm-plane', 'x-cut', 'y-cut', 'z-cut', '(001)', '(110)', '(111)')

        guide_along: optional waveguide propagation axis in the wafer plane (e.g. 'c_proj', 'a', 'm', 'x', 'y', '[110]', '[100]')

        material: material name in the library or active project (e.g. 'sapphire', 'lithium_niobate', 'silicon')"""
        ...
    def bcs_surface_impedance(self, *, freq: Any, thickness: Any, dynes_gamma: Any = ..., film_model: Any = ..., gap_0: Any = ..., gap_0_eV: Any = ..., lambda_L: Any = ..., material: Any = ..., mean_free_path: Any = ..., r_res: Any = ..., sigma_n: Any = ..., tc: Any = ..., temperature: Any = ..., x_qp_floor: Any = ..., xi_0: Any = ...) -> Any:
        """BCS thin-film surface impedance

        Evaluates Zimmermann arbitrary-purity BCS complex conductivity and thin-film surface impedance (Z_s = R_s + i omega L_k_sq) for a superconducting material or parameter set.

        dynes_gamma: Dynes pair-breaking broadening Gamma in J

        film_model: thin-film boundary convention: two_sided (interior sheet jump), kerr (one-sided backed wall) or thin_limit (Pearl d << lambda_eff)

        freq: frequency in Hz

        gap_0: zero-temperature energy gap Delta(0) in J

        gap_0_eV: zero-temperature energy gap Delta(0) in eV

        lambda_L: clean zero-temperature London penetration depth in metres

        material: name of a library or project material with a [superconducting] block

        mean_free_path: electron mean free path in metres

        r_res: residual sheet resistance floor in Ohm/sq

        sigma_n: normal-state conductivity in S/m

        tc: critical temperature T_c in K (when material is omitted or overridden)

        temperature: temperature in K, default 0.01

        thickness: film thickness in metres

        x_qp_floor: non-equilibrium normalized quasiparticle density floor

        xi_0: BCS coherence length in metres"""
        ...
    def convergence_check(self, *, physics: Any, apply_extrapolated: Any = ..., coarsen: Any = ..., coarsen_factors: Any = ..., dry_run: Any = ..., extrapolate: Any = ..., extrapolate_order: Any = ..., factor: Any = ..., force: Any = ..., grids: Any = ..., isolate: Any = ..., match: Any = ..., max_cells: Any = ..., max_seconds: Any = ..., quantities: Any = ..., scale_sizes: Any = ..., slice_multipliers: Any = ..., tolerance: Any = ..., track: Any = ..., wait: Any = ...) -> Any:
        """Check mesh convergence

        Solves the physics on 1 comparison mesh (2-grid default) or 2 comparison meshes (3-grid Roache GCI when `grids: 3`) with element sizes scaled by `factor` (`< 1` refines, `> 1` coarsens, or inverted coarsening ladder `[1.0, 1/factor, (1/factor)^2]` when `coarsen: true`; the active project is never mutated) and compares every eigenvalue, value and scalar across grids. When the target physics is an EME study (`study: "eme"`), keeps the 3D simplex mesh fixed, scales axial EME slice counts by `slice_multipliers` (default `[1, 2, 4]`) with `reconstruct_fields = "none"` on convergence sub-solves, and reports `s21_sq`, `r_p1`, `max_rel_delta`, `richardson_s21_sq`, and `converged`. By default `scale_sizes` is true so non-suppressed `add_size` rules (`h`, `max_deviation`, `min_layers`) and `gap_cells` scale proportionally on comparison copies. With `tolerance` each row says pass or fail, `converged` summarises, and the verdict is kept (`validated` becomes `checked` with tier `gci_verified` / `two_grid_checked` or stays `exploratory` / `non_convergent`). Sub-solves are isolated through `nyx-worker` and admitted against machine RAM when available. When mode ordering changes between meshes, `match: "nearest"` pairs mutual nearest eigenvalues and `track` filters candidate modes by target (`f`, `n_b` or `n_eff`) and/or physical mode signatures. With `extrapolate` (`"richardson_log_spd"` or `"richardson_linear"`), computes Richardson extrapolation (`extrapolate_order` defaults to 1.0 on 3D/sheet capacitance matrices, else `2 * order`) and promotes extrapolated capacitance matrices when `apply_extrapolated` is true (tagging `SpatialErrorEstimate.extrapolated_scalars_only = true`).

        apply_extrapolated: when true, promote the extrapolated capacitance matrix onto the stored latest result of physics and mark extrapolated_scalars_only in error_budget, default false

        coarsen: when true and factor < 1, invert factor into a coarsening ladder [1.0, 1/factor, (1/factor)^2] relative to the present mesh when memory headroom is tight, default false

        coarsen_factors: explicit coarsening element-size multipliers (> 1.0) relative to the present mesh (1 entry for grids=2, 2 entries for grids=3)

        dry_run: only build the comparison mesh(es) and answer their cells and what a solve of each is expected to cost; nothing is solved

        extrapolate: optional two-grid Richardson extrapolation mode: richardson_log_spd (SPD-preserving log-space Maxwell capacitance extrapolation) or richardson_linear

        extrapolate_order: asymptotic convergence order p > 0 for Richardson extrapolation and GCI theoretical order; default 1.0 for 3D/sheet capacitance matrices, else 2 * order

        factor: comparison/present element-size ratio, positive and not 1 (< 1 refines, > 1 coarsens), default 0.6

        force: start convergence sub-solves even when machine memory estimate flags low headroom, default false

        grids: number of mesh levels to solve: 2 (default fast check) or 3 (Roache GCI with observed order and safety factor)

        isolate: override worker process isolation for convergence sub-solves (default uses nyx-worker when configured)

        match: how the solutions of the meshes are paired: index (default) compares solution i with solution i; nearest pairs each mode with the nearest eigenvalue of the other mesh in the complex plane and lists the modes without a partner

        max_cells: refuse, before any solve, a check whose comparison mesh has more cells than this (an adaptive 2D mesh has 6 to 8 times as many cells at factor 0.6)

        max_seconds: refuse, before any solve, a check estimated (from the solves this machine has run; no refusal without an estimate) to take longer than this for the comparison mesh

        physics: the three-letter code of the physics

        quantities: non-empty list of quantity names to check; only matching rows count toward converged, worst_relative, and worst_quantity

        scale_sizes: scale non-suppressed add_size features (h, max_deviation, min_layers) proportionally with factor on comparison copies, default true

        slice_multipliers: EME study only: ascending slice-count multipliers >= 1 (default [1, 2, 4]) evaluated on a fixed 3D pure-simplex mesh with reconstruct_fields = "none"

        tolerance: largest accepted relative difference (or 3-grid GCI), e.g. 1e-3; omit to only report

        track: follow mode(s) matching a target eigenvalue (f, n_b or n_eff) and/or physical mode-signature filters across meshes

        wait: wait for the answer, default true; false starts a job that job_list, job_status and job_cancel see and job_wait answers"""
        ...
    def export_results(self, *, path: Any, parallel: Any = ..., wait: Any = ..., write_xdmf: Any = ...) -> Any:
        """Write the results to an HDF5 file

        Writes the project, the mesh and the latest result of every solved physics (all fields, compressed, exact) into an HDF5 file (pass `write_xdmf: true` to also write a companion `.xdmf` index next to it), for nyx and its tools only (not for ParaView or VisIt). Needs a build with HDF5 support; `parallel` also needs `phdf5`.

        parallel: write with the MPI-IO driver; every process of an MPI run calls this with the same arguments and writes its own rows (needs a build with the `phdf5` feature)

        path: file path, .h5

        wait: wait for the file, default true; false starts a job that writes what the engine holds now, under its name only when complete

        write_xdmf: also write a companion .xdmf index next to the HDF5 file; default false"""
        ...
    def export_step(self, *, path: Any, product_name: Any = ..., schema: Any = ...) -> Any:
        """Export 3D CAD B-Rep geometry to STEP

        Evaluates the current 3D project geometry at Tier::Complex (including imported PLC assets) and writes an ISO 10303-21 ASCII STEP AP242 or AP214 file (`export_step`), with exact analytic surfaces (cylinders, planes, spheres, cones, tori) and watertight tessellated fallbacks. Returns `{ path, bytes, schema, solid_count, analytic_faces, faceted_faces, warnings, euler_chars }`.

        path: output file path (.step or .stp)

        product_name: STEP PRODUCT entity identifier, default project title or "nyx"

        schema: STEP application protocol schema, default "ap242" """
        ...
    def export_vtu(self, *, path: Any, compressed: Any = ..., include_quality: Any = ..., p2: Any = ..., physics: Any = ..., solution: Any = ...) -> Any:
        """Export mesh and solved fields to ParaView VTU

        Exports the native mixed P1 or P2 mesh (`Tri`, `Quad`, `Tet`, `Prism`, `Hex` and quadratic VTK types 22/23/28/24/26/25) to VTK XML UnstructuredGrid (`.vtu`) with `<CellData>` `domain` and `quality`, plus mapped scalar/vector `<PointData>` and `<CellData>` fields (splitting complex phasors into `_re`, `_im`, `_mag`) when `physics` is solved. Returns `{ path, bytes, points, cells, p2, compressed, fields }`.

        compressed: compress data arrays with vtkZLibDataCompressor, default true

        include_quality: include CellData 'quality' (scaled Jacobian min), default true

        p2: emit quadratic P2 VTK cells; defaults to true when curved or order >= 2, else false

        path: output file path (.vtu)

        physics: solved physics code whose fields are mapped onto points and cells (optional)

        solution: 1-based solution index within the physics result, default 1"""
        ...
    def export_glb(self, *, path: Any, physics: Any = ..., source: Any = ..., z_scale: Any = ...) -> Any:
        """Export 3D model or mesh surface to binary glTF 2.0

        Exports evaluated 3D/2D geometry (`source: "geometry"`, default) or mixed mesh boundary surfaces (`source: "mesh"`, filtering `Void` regions) transformed from Nyx Z-up metres to glTF Y-up binary `.glb` with per-region PBR materials and named nodes. Returns `{ path, bytes, nodes, meshes, triangles }`.

        path: output file path (.glb)

        physics: physics code used when source = "mesh" (optional)

        source: surface source ('geometry' or 'mesh'), default "geometry"

        z_scale: positive vertical z exaggeration around z_mid, default 1.0"""
        ...
    def export_gds(self, *, path: Any, dbu_m: Any = ..., lib_name: Any = ..., physics: Any = ..., threshold: Any = ..., topology_datatype: Any = ..., topology_layer: Any = ...) -> Any:
        """Export 2D layout or layer stack to binary GDSII

        Exports evaluated 2D regions or 3D `LayerStack` layers to binary GDSII (`.gds`). When solved 2D `topology_density` cell fields are available (for `physics` or the active physics), extracts closed iso-contour `BOUNDARY` polygons at `threshold` (default 0.5) on `(topology_layer, topology_datatype)` (default `[100, 0]`). Returns `{ path, bytes, dbu_m, cells, polygons, topology_contours }`.

        dbu_m: GDSII database unit in metres, default 1e-9

        lib_name: top GDSII library and structure name, default "NYX"

        path: output file path (.gds)

        physics: solved 2D physics code used to extract "topology_density" iso-contours (optional)

        threshold: iso-contour threshold for topology_density, default 0.5

        topology_datatype: GDSII datatype for extracted topology contours, default 0

        topology_layer: GDSII layer number for extracted topology contours, default 100"""
        ...
    def vvuq_export(self, *, path: Any, export_h5: Any = ...) -> Any:
        """Export canonical VVUQ provenance and error-budget report

        Writes an unsigned, canonical JSON VVUQ provenance and error-budget report (`vvuq_report.v1`) linking BLAKE3 digests of canonical project JSON, solver mesh, active/resolved materials, and linked/saved `results.h5` with build metadata, `SimplexMesh::check()` summary, per-physics `SolverDiagnostics`, `NumericalErrorBudget`, `Validated` state/tier, and active material warnings. Pass `export_h5: true` to also write a companion `results.h5` file beside the report when solved and none is linked yet.

        export_h5: also export a companion results.h5 file beside the report if solved and no results.h5 is linked yet, default false

        path: output JSON file path for the vvuq_report.v1 report"""
        ...
    def results_file_info(self, *, path: Any) -> Any:
        """Describe an HDF5 results file

        The project title, the mesh size and for each physics the study, size, time, number of solutions, scalars, solver diagnostics and numerical error budget of a results file.

        path: file path"""
        ...
    def open_results(self, *, path: Any, wait: Any = ...) -> Any:
        """Open an HDF5 results file

        Makes the project of a results file the project, builds its mesh again (meshing is deterministic) and checks it is the stored mesh, then takes the stored results as the latest results, so every analysis, plot and export works on them as after a solve. Replaces the present project. Needs a build with HDF5 support. With `wait` false it starts a job (reading and meshing happen on it; the project is replaced when job_wait or poll_jobs applies it).

        path: file path, .h5

        wait: wait for it, default true"""
        ...
    def list_analyses(self) -> Any:
        """List the analyses

        The analyses of results (polarization, capacitance_matrix, inductance_matrix, epr, hamiltonian, tls_participation, network, piezo_resonator, saw, uq_cqed, farfield, overlap_beam, thermo_optic, mode_volume, optomechanics, transmission_line, wall_loss, cavity_metrics, dissipation, thermoelastic_q, box_modes, chi2_overlap, eo_vpi, nrps), which solved physics each applies to and, per physics, whether its result is `stale`."""
        ...
    def eme_sweep(self, *, mode: Any, compute_peaks: Any = ..., include_s_matrix: Any = ..., lengths: Any = ..., mode_counts: Any = ..., physics: Any = ..., reps: Any = ..., segment: Any = ..., subgrid: Any = ...) -> Any:
        """Run an analytical EME sweep

        Evaluates an analytical post-solve Eigenmode Expansion sweep (`length`, `periodicity`, or `modes`) on the cached `EmeData` of a solved `eme` study without re-solving 2D cross-section eigenmodes. `length` sweeps the propagation length of segment `segment`, `periodicity` sweeps `PeriodicSubgrid` `subgrid` repetitions in O(log N) Redheffer star products, and `modes` sweeps modal truncation counts across cached interface overlaps. Set `compute_peaks` (default `true`) to locate resonance extrema/peaks via quadratic Lagrange refinement, and `include_s_matrix: false` for compact power-only output. The reply carries `stale`, `age_s`, and `validated` of the result it was run on.

        compute_peaks: detect resonance peaks/dips via quadratic Lagrange refinement, default true

        include_s_matrix: include full complex S-matrices at each sweep point (set false for compact output), default true

        lengths: segment lengths in metres (>= 0) for mode = 'length'

        mode: post-solve EME sweep kind: 'length', 'periodicity', or 'modes'

        mode_counts: modal truncation counts (>= 1) per slice for mode = 'modes'

        physics: the three-letter code of the physics

        reps: unit-cell repetition counts (>= 1) for mode = 'periodicity'

        segment: 0-based EME segment index for mode = 'length', default 0

        subgrid: 0-based PeriodicSubgrid index for mode = 'periodicity', default 0"""
        ...
    def active_reflection(self, *, angles: Any = ..., phi_deg: Any = ..., physics: Any = ..., port: Any = ..., theta_deg: Any = ...) -> Any:
        """Run a Floquet active-reflection scan

        Sweeps oblique Floquet scan angles `(theta_deg, phi_deg)` on the configured 3D `ems` unit-cell `driven` problem with `periodic` Bloch pairs and `diffraction_port`, returning `(0,0)` TE/TM active reflection coefficient `s00`, `active_reflection_mag`, `active_reflection_db`, `scan_vswr`, `scan_loss_db`, and normalized `scan_impedance_norm`.

        angles: explicit [theta_deg, phi_deg] scan pairs (alternative to theta_deg x phi_deg)

        phi_deg: azimuthal scan plane angle(s) in degrees (default [0])

        physics: the three-letter code of the physics

        port: optional diffraction_port name when multiple Floquet ports exist

        theta_deg: polar scan angle(s) from broadside in degrees (e.g. [0, 15, 30, 45])"""
        ...
    def stash_result(self, *, name: Any, physics: Any) -> Any:
        """Stash a solved result under a name

        Saves an in-memory snapshot of the latest solved result (and its problem spec) for `physics` under `name` so subsequent solves can overwrite `physics` (for example with another azimuthal order, wavevector, or backward effective-index target). Field reductions (`integrate`, `field_op`, `field`, `probe`, `line_cut`, `slice_grid`, `extremum`) can reference stashed slots via backtick-quoted targets `` `slot:field` `` / `` `slot:sol:field` `` (or `material("slot:eps_r")` / `{"physics": slot, "field": ...}` handles), and `analyse` can pair stashed slots across `optomechanics`, `saw`, `chi2_overlap`, `eo_vpi`, and `nrps`.

        name: slot name (1..64 ASCII alphanumeric, '_', or '-')

        physics: the three-letter code of the physics"""
        ...
    def analyse(self, *, analysis: Any, physics: Any, params: Any = ...) -> Any:
        """Analyse a result

        Runs an analysis on the latest result of a physics: polarization, capacitance_matrix, inductance_matrix, epr, hamiltonian, tls_participation, network, jones, piezo_resonator, saw, uq_cqed, farfield, overlap_beam, thermo_optic, mode_volume, optomechanics, transmission_line, kinetic_inductance, wall_loss, cavity_metrics, dissipation, thermoelastic_q, box_modes, chi2_overlap, eo_vpi, nrps, fdtd_time_monitor, or fdtd_field_monitor. For `polarization`, degenerate eigenmodes on symmetric structures span an invariant subspace whose individual linear `psi_deg` angles (e.g. +-45 deg) reflect the solver's arbitrary basis choice (inspect `groups` for basis-independent metrics); for `axisymmetric_modes`, each row also carries `axisymmetric_class` (`pol`, `m`, `n_r`, `n_z`, `l_est`, `radial_e_fraction`, `azimuthal_fraction`) and normalized non-PML electric energy shares (`share in <region> N`). For `capacitance_matrix`, optional `params` perform ground projection or floating Schur elimination (`ground`, `eliminate: "drop" | "floating_schur"`), grounded/differential lumped qubit reduction (`qubits: [{ name, pads, E_J_Hz? }]`), resonator ZPF / dispersive coupling extraction (`resonators: [{ name, terminal, f_r_Hz, Z0_ohm?, resonator_type?, C_r_F? }]`, emitting Koch half-shift `chi_Hz` with `chi_convention: "half_shift_chi"` and full shift `chi_full_Hz = 2 * chi_Hz`), and matched-asymptotic finite-metal-thickness correction (`metal_thickness_m`, `edge_cutoff_m`). For `inductance_matrix`, extracts multi-terminal magnetostatic inductance `inductance_matrix_H`, and for `magnetodynamic` / `axisymmetric_magnetodynamic` results also returns frequency-dependent complex `impedance_matrix_Ohm` (`z_re`, `z_im`, `r_ac`, `r_dc`, `r_ac_over_r_dc`). For `epr` and `hamiltonian`, outputs include `f_cav_Hz`, `g_matrix_Hz`, `kappa_cav_Hz`, `t1_purcell_s`, and `chi_matrix_Hz` with `chi_convention: "full_shift_2chi"`, and `params` accept `sweep_port` (0-based index or port name), `squid_asymmetry`, `squid_flux_sweep`, and `ej_hz_sweep`. For `tls_participation`, interface thicknesses/permittivities/loss tangents auto-load from the material TOML `[interfaces.{ma,ms,sa}]`, `params` accept `trench_depth_m` (substrate over-etch depth in metres), `boundary_overrides`/`region_overrides`/`sa_zone_overrides`, and `distance_profile` (`{ origin | region | boundary, radii_m }`, where `origin` is `[x, y(, z)]`, `region` is a domain name/ID/array, and `boundary` is a boundary name/ID/array), and passing `electrostatic_physics` (e.g. `"dfs"`, with optional `port_terminals`, `modal_voltages`, `modal_freqs_hz`) evaluates hybrid quasi-electrostatic modal TLS participation and `T1_TLS_s` on the fine electrostatic mesh. For `network`, extracts damped companion-QEP modes, ROM-synthesized Z/Y/S matrices, Schur-complement Black-Box Quantization (`bbq_modes`), Taubin algebraic circle-fit resonator parameters (`s21_fit`), Wigner–Smith time-delay matrices (`wigner_smith`), Bode–Fano broadband matching bounds (`bode_fano`), Touchstone v1.1/v2.0 (`.sNp`, `touchstone_version`, `frequency_scale`, `z_ref_ohm`), mixed-mode balanced S-parameters (`mixed_mode`), IEEE Std 370 quality metrics (`quality: "p370"`), causal DC extrapolation (`include_dc`), and fixture `deembed` (`plane_shifts`, `2x_thru`, `1x_reflect`) from `CircuitRom`, `DrivenPortData`, or tabulated/Touchstone inputs (`freqs_hz` + `y_re`/`y_im` or `touchstone`/`s1p`/`s2p`, even without a prior FEM solve). For `jones`, extracts 2x2 Jones matrices and Faraday/Kerr rotation and ellipticity angles from `diffraction_port` driven solves (`tx_port`, `rx_port`, `m`, `n`). For `piezo_resonator`, extracts series/parallel resonance frequencies (`f_s_Hz`, `f_p_Hz`), IEEE coupling factors (`k_t2`, `k_eff2`), unwrapped phase-slope quality factors (`Q_s`, `Q_p`), and bounded 6-parameter mBVD equivalent circuit (`C_0`, `R_0`, `R_s`, `C_m`, `L_m`, `R_m`) from `DrivenPortData`. For `saw`, scores surface-acoustic-wave (SAW / SH-SAW) localization, computes open/short coupling `k2_saw` (`open_slot`/`short_slot`), and sweeps Bloch phase-advance dispersion (`bloch_sweep`) across stashed or inline open/short results. For `uq_cqed`, propagates fabrication and constitutive 1-sigma `uncertainties` (plus `seed`, `n_samples`, `electrostatic_physics` companion bounds) through zero-solve EPR/Hamiltonian/Capacitance/TLS post-processing while keeping ASME V&V 20 epistemic brackets strictly separated from aleatoric variances. For `farfield`, computes Stratton–Chu / equivalence far-field radiation patterns (and near/mid-zone fields at `radius_m`), directivity, gain, radiation efficiency (`use_port_power`), `realized_gain`, principal `cut` (`e_plane`, `h_plane`, `both`, `phi_cut_deg`), image `symmetry`, RCS, and closed-surface Poynting-flux radiation Q estimates (`Q_rad_flux`, `Q_rad_farfield`, `P_rad_flux_w`, `U_stored_j`) for 3D PEC-box cavities and driven PML results. For `overlap_beam`, evaluates pure electromagnetic Poynting flux (`planes` or `plane`, returning `p_inc_w`, `total_p_field_w`, and per-plane `{ name, p_field_w, fraction, area_m2, samples }`) and optional four-field Poynting coupling efficiency `eta` against `gaussian`, `thin_lens`, or `lp` `beam`/`beams` across 3D fields, `eme` results, 2D waveguide `modes` cross-sections (`axis: "y"` default), and 2D/3D `fdtd` DFT results (`mode: "e_only"` returns `null` for `p_field_w`); when `DrivenPortData` is present `p_inc_w` defaults to `1.0 W`. For `thermo_optic`, evaluates confinement factors `gamma`, dispersive group index `n_g` (alongside non-dispersive `n_g_waveguide`), effective thermo-optic slope `dn_eff_dT_per_k`, `delta_n_eff`, and `d_lambda_dT_pm_per_k` (auto-importing solved `dfs` temperature fields or taking `delta_t_k`). For `mode_volume`, computes effective mode volume `v_eff_m3` / `v_eff_lambda_n3` (3D/axisymmetric) or effective area `a_eff_m2` (2D), `localisation_fraction`, and per-domain `confinement_by_domain`. For `optomechanics`, evaluates photoelastic (`g_pe_hz`, plus indirect piezo-Pockels `electro_optic` contribution when piezoelectricity + `r^S_Ik` are present), moving-boundary (`g_mb_hz`, via anisotropic Schur complement), total vacuum optomechanical coupling (`g_0_hz`, `m_eff_kg = \\int \\rho |u|^2 dV / \\max |u|^2` normalized to peak displacement which also sets `x_zpf_m` and `g_0_hz`), and stimulated Brillouin scattering gain (`sbs_gain_w_inv_m_inv`) across shared or independent optical (`optical_physics`, `optical_slot`, `stokes_slot`) and mechanical (`mechanical_physics`, `mechanical_slot`) meshes, supporting 2D waveguides (FSBS/BSBS with signed $\\beta_s < 0$, $q = \\beta_p - \\beta_s = \\beta_p + |\\beta_s| \\approx 2\\beta$ exported as `q_expected_rad_per_m` and checked by `phase_matched`), 2D axisymmetric WGM disks/rings ($2\\pi r$ weighting, $m_p - m_s = M$, azimuthal `v_g` fallback for `sbs_gain_w_inv_m_inv`), and 3D swept/native/periodic Bloch cavities (`bloch_wavevector`, `kappa_opt_hz` for cooperativity $C_0$). Pass `scan_triple: true` (with `optical_slots`/`mechanical_slots`) to scan and rank phase- and frequency-matched `(pump, stokes, mechanical)` triples across stashed or active solves. Pointwise thermal fields (`temperature_field`, `opt_temperature_field`) and domain properties (`t_ref_k`, `dn_dt_per_k`, `c_temp_curve`, `viscosity_temp_curve`, `electro_optic`) auto-load from solved `dfs`/material specs; pass `propagation_length_m` (+ `pump_power_w`, `stokes_power_w`, `alpha_p_per_m`, `alpha_s_per_m`, `stokes_orders`, `propagation_steps`) to integrate 1D axial SBS envelope evolution. Every report emits a stable nullable schema (`frequency_matched`, `freq_detuning_hz`, `freq_detuning_over_linewidth` for triple-resonance checks, `q_expected_rad_per_m`, `sbs_gain_*`). Note that `optical_mode`, `stokes_mode`, and `mechanical_mode` are 1-based (`0` is rejected), while `optical_mode_index`, `stokes_mode_index`, and `mechanical_mode_index` are 0-based; pass `scan_modes: true` to scan all non-rigid mechanical modes (`> 1 kHz`). For `transmission_line`, computes per-unit-length `c_per_m`, `c0_per_m`, `l_per_m`, `v_phase_ki_m_s`, `l_k_per_m`, `l_tot_per_m`, `z0_ki_ohm`, `alpha_k`, characteristic impedance `z0_ohm`, effective permittivity `eps_eff`, and phase velocity `v_phase_m_s` from solved `dfs` capacitance (pass `vacuum_solve: true` to run the matched $\\varepsilon_r = 1$ vacuum solve automatically, or provide `c0_per_m` / `vacuum_result`). For `kinetic_inductance`, extracts kinetic inductance fraction `alpha_k`, `l_k_per_m`, and resonant frequency shifts relative to PEC references (`f_pec_hz`, `pec_result`, `length_sweep`). For `wall_loss`, integrates surface magnetic-field conductive wall losses `P_wall = 0.5 R_s \\int |H_t|^2 dS`, total power `p_total_w`, and conductor quality factor `q_c` on selected boundaries (with `r_s_ohm` and optional `boundaries`/`exclude_boundaries`/`solution`/`beta`). For `cavity_metrics`, evaluates SRF geometry factor `g_ohm`, `q0`, stored energies (`u_j`, `u_e_j`, `u_m_j`, `equipartition_err`, emitting `"h_boundary_underresolved"` warning when > 2%), optional seam losses via `seams` (`[{ name, boundary | point, g_seam_s_per_m | r_seam_ohm_m | r_s_ohm, width_m?, length_m? }]` -> `p_seam_w`, `q_wall`, `q_seam`, `q_total`, `y_seam_per_ohm_m`), cell-to-cell coupling `k_cc` (from `f_companion_hz`, `companion_slot`, or `passband_modes`), peak surface magnetic/electric fields `b_pk_t`/`e_pk_v_m`, `e_acc_v_m`, `v_acc_v`, `transit_time_factor`, `r_over_q_ohm` / `r_over_q_linac_ohm` / `r_over_q_circuit_ohm`, and `r_shunt_ohm` on `ems` cavity/eigenmode solves. For `dissipation`, evaluates structural/piezoelectric harmonic strain energy and material loss-angle dissipation `phi_eff`, `q_mech`, `p_loss_w`, and per-domain loss fractions on `sms` solves. For `thermoelastic_q`, solves the coupled harmonic heat-equation perturbation generated by an `sms` mechanical eigenmode's thermoelastic strain dilatation to extract the Zener / Lifshitz-Roukes quality factor `q_ted`, thermoelastic frequency shift `delta_f_over_f`, peak temperature rise `max_delta_t_k`, and energy-balance verification `energy_balance_rel_err` (`2D` plane stress/strain, `2D` axisymmetric, `2.5D` waveguide, and `3D`). For `box_modes`, evaluates exact zero-mesh analytical TE/TM cavity and package eigenmodes across arbitrary planar dielectric stacks (`a_m`, `b_m`, `layers` or `box_size_m`, `f_min_hz`, `f_max_hz`, `band_hz`, `wall_r_s_ohm`, `max_modes`) via pole-free $2\\times 2$ transmission-line propagation (`cutoff_fundamental_hz`, `band_collisions`, `band_clear`, `q_wall`, `q_diel`, `q_total`) without meshing or solving. For `chi2_overlap`, evaluates 2D-to-1D $\\chi^{(2)}$ SHG coupling (`d_eff_pm_per_v`, `eta_qpm_pct_per_w_cm2`, `qpm_period_ideal_m`, `gvm_fs_per_mm`, `bandwidth_fwhm_nm`, `shg_conversion_depleted`) between fundamental (`fundamental_slot`, `fundamental_mode` 1-based or `fundamental_solution` 0-based) and harmonic (`harmonic_slot`, `harmonic_mode` 1-based or `harmonic_solution` 0-based) modes. For `eo_vpi`, evaluates Pockels modulation efficiency (`v_pi_l_single_v_cm`, `v_pi_l_push_pull_v_cm`, `dn_eff_d_v_per_v`, peak-normalized `eo_overlap_gamma`, and textbook gap-normalized `eo_gap_overlap_gamma` when `gap_m` is passed) pairing optical `ems::modes` (`mode_slot`, `mode` 1-based or `mode_solution` 0-based) with DC `dfs::electrostatic` (`dc_slot`/`dc_physics`, `dc_solution` 0-based). For `nrps`, evaluates non-reciprocal phase shift (`delta_beta_rad_per_m`, `l_pi_m`, `l_pi_half_m`, `isolation_push_pull_db`, `insertion_loss_db`) pairing forward (`fwd_slot`) and backward (`bwd_slot`) magneto-optic waveguide modes. For `fdtd_time_monitor`, extracts recorded `FieldTimeMonitor` waveforms or evaluates arbitrary windowed source-normalized DFT spectra (`name`, `freqs_hz`, `normalize`, `start_time_s`, `end_time_s`, `window`); for `fdtd_field_monitor`, returns exact staggered Yee-grid point DFT spectra and stacked Prony resonances (`name?`). The reply carries `stale`, `age_s`, and `validated` of the result it was run on.

        analysis: analysis id (list_analyses)

        params: optional analysis parameters (capacitance_matrix: ground, eliminate, qubits, resonators, metal_thickness_m, edge_cutoff_m; hamiltonian: basis, fock_trunc, sweep_port, flux_sweep, squid_asymmetry, squid_flux_sweep, ej_hz_sweep; tls_participation: trench_depth_m, t_ma/t_ms/t_sa, distance_profile, tagged_layers, boundary_overrides, region_overrides, sa_zone_overrides, electrostatic_physics, port_terminals, modal_voltages, modal_freqs_hz; network: freqs_hz, y_re, y_im, touchstone, s1p, s2p, terminations_ohm, z_ref_ohm, active_ports, s21_ports, resonator_branch, touchstone_format, touchstone_version, frequency_scale, mixed_mode, quality, include_dc, deembed, wigner_smith, bode_fano; piezo_resonator: port, terminations, f_window_hz, z_ref_ohm, fix_r_s_ohm; saw: open_slot, short_slot, bloch_sweep, surface, polarization, skin_depth_m, wavevector, period_m, min_freq_hz, open_mode_index, short_mode_index; uq_cqed: seed, n_samples, basis, uncertainties, electrostatic_physics, qubits, resonators, metal_thickness_m; farfield: surface, radius_m, box, symmetry, use_port_power, cut, phi_cut_deg, theta_deg, phi_deg, solution; overlap_beam: plane {name, axis, position, lo, hi, n, h, normal_sign}, planes [{name, axis, position, lo, hi, n, h, normal_sign}], beam/beams {kind, waist_m, na, focus, direction, polarization, l, m, core_radius_m, n_core, n_clad}, p_inc_w, mode, solution; thermo_optic: solution, n_g, delta_t_k, t_ref_k, temperature_field, delta_t_field, wavelength_m; mode_volume: solution, regions, excluded_domains, wavelength_m; optomechanics: optical_physics, mechanical_physics, optical_slot, optical_slots, stokes_slot, mechanical_slot, mechanical_slots, scan_triple, optical_results, mechanical_results, max_detuning_over_linewidth, max_rel_detuning, max_candidates, require_stokes_downshift, skip_rigid_body, only_phase_matched, allow_same_mode, optical_mode (1-based) or optical_mode_index (0-based), stokes_mode (1-based) or stokes_mode_index (0-based), mechanical_mode (1-based) or mechanical_mode_index (0-based), scan_modes, length_m, optical_freq_hz, stokes_freq_hz, v_g_opt, scattering, axisymmetric, wavevector, bloch_wavevector, optical_azimuthal_order, stokes_azimuthal_order, mechanical_azimuthal_order, check_phase_matching, average_photoelastic_axisym, q_mech, kappa_opt_hz, temperature_k, temperature_field, opt_temperature_field, propagation_length_m, pump_power_w, stokes_power_w, alpha_p_per_m, alpha_s_per_m, stokes_orders, propagation_steps, domain_materials, core_domains, interface_boundaries, m_eff_normalization, acoustic_q; transmission_line: vacuum_solve, c0_per_m, vacuum_result, length_m, dv_v, voltage_v, terminal, terminal_index, mode, terminal_a, terminal_b; wall_loss: r_s_ohm, boundaries, exclude_boundaries, solution, beta, freq_hz; cavity_metrics: r_s_ohm, boundaries, exclude_boundaries, seams, f_companion_hz, companion_slot, companion_solution, passband_modes, solution, b0_axis, azimuthal_order, axisymmetric, length_m, cell_count, v_acc_v, z_range, beam_origin, beta; dissipation: phi, loss_angle, loss_angles, domains, e_pa, nu, temperature_k, freq_hz, f0_n, axisymmetric, plane, thickness_m, inactive, solution; thermoelastic_q: solution, mode, temperature_k, freq_hz, plane, thickness_m, axisymmetric, waveguide, azimuthal_order, wavevector, isothermal_boundaries, domains, inactive, k, rho, cp, alpha, e_pa, nu, c6; box_modes: a_m, b_m, layers [{ thickness_m, eps_r, mu_r, tan_delta }], box_size_m, f_min_hz, f_max_hz, band_hz, wall_r_s_ohm, max_modes; chi2_overlap: fundamental_slot, fundamental_physics, fundamental_mode, harmonic_slot, harmonic_physics, harmonic_mode, freq_1_hz, freq_2_hz, qpm_period_m, qpm_order, qpm_duty_cycle, length_m, pump_power_w; eo_vpi: mode_slot, optical_physics, mode, dc_slot, dc_physics, dc_solution, freq_hz, voltage_v, gap_m, length_m; nrps: fwd_slot, fwd_physics, fwd_mode, bwd_slot, bwd_physics, bwd_mode, freq_hz, length_m, excess_loss_db; epr options)

        physics: the three-letter code of the physics"""
        ...
    def figure(self, *, arrows: Any = ..., at: Any = ..., camera: Any = ..., clip: Any = ..., cmap: Any = ..., columns: Any = ..., core: Any = ..., expr: Any = ..., family: Any = ..., focus: Any = ..., inline: Any = ..., isosurfaces: Any = ..., kind: Any = ..., max_modes: Any = ..., modes: Any = ..., overlay: Any = ..., panel_width: Any = ..., path: Any = ..., periodic_phase: Any = ..., periodic_shift: Any = ..., physics: Any = ..., plane: Any = ..., repeat_periodic: Any = ..., scale: Any = ..., show_edges: Any = ..., source: Any = ..., warp: Any = ..., window: Any = ..., z_scale: Any = ...) -> Any:
        """Draw geometry, mesh, or result fields

        Renders a 2D or 3D figure of solved fields (`source: "result"`, default), the discretised mesh (`source: "mesh"`), or the evaluated CAD/B-rep geometry (`source: "geometry"`), written to `path` (.svg or .png) or rendered in-memory as a compact inline PNG (`path` omitted, `inline: true` by default; capped at 1 MP, <= 128 KiB, max 2 per call) alongside a compact spatial JSON manifest. Pre-solve `geometry` and `mesh` views default to `kind: "quad"` (2x2 Front XZ, Right YZ, Top XY, and Iso views in 3D, or cross-section in 2D) and support `overlay` (`"regions"`, `"bcs"`, `"ports"`, `"pml"`, plus mesh-only pre-solve heatmaps `"quality"`, `"lambda_per_h"`, `"curved_jacobian"`), `focus` (`"all"`, `"lint"`, `"worst_cells"` on meshes, region/boundary/feature name, or `{ target?, bounds? }`), and `z_scale` exaggeration. Result views default to `kind: "gallery"`, with 2D kinds (`gallery`, `components`) aligning each mode's phase and 3D kinds (`slice3d`, `cutaway3d`, `isosurface3d`, `mesh3d`, `quad`) evaluating `expr` (e.g. `re(Ex)`, `abs2(E)`) directly on un-averaged 8-subtet P2 `CellFields` with optional `camera`, `show_edges`, and zero-copy Bloch unit-cell tiling (`repeat_periodic` with `exp(-i m periodic_phase)` applied before `expr`).

        arrows: arrows of the in-plane motion, default true

        at: the y of the plane a 3D mesh is cut on (or slice3d axis offset), in metres; default its first plane or midpoint

        camera: 3D orthographic camera angles in degrees: { azimuth_deg, elevation_deg } or [azimuth_deg, elevation_deg]

        clip: 3D cutaway clip bounds in metres: { xmin, xmax, ymin, ymax, zmin, zmax } (or x/y/z [min, max] pairs) or [xmin, xmax, ymin, ymax, zmin, zmax]

        cmap: colour map: inferno (default for unsigned magnitudes), viridis, cividis, coolwarm (default symmetric map for signed 3D formulas)

        columns: panels per row of a gallery, default 4

        core: domain numbers that carry the mode (the guide, not the substrate): the phase and the scale are taken over them; default all

        expr: 3D scalar formula string evaluated per-cell without vertex averaging, e.g. "re(Ex)", "abs2(E)", "im(Hz)"; default |u| or |E|

        family: the vector field to draw, by its prefix (u, E); default the first

        focus: optional framing target: "all", "lint" (frames lint findings with markers), "worst_cells" (frames lowest-quality cells with markers on `source: "mesh"`), a region/boundary/feature name to zoom onto, or { target?, bounds?: [xmin, xmax, ymin, ymax, zmin, zmax] } in metres

        inline: attach an inline PNG image to the engine side-channel (capped at 1 MP, <= 128 KiB, max 2 per call); defaults to true when `path` is omitted, false when `path` is given

        isosurfaces: threshold levels for isosurface3d (default [0.25, 0.6] of peak, or [-0.6, -0.25, 0.25, 0.6] on signed formulas)

        kind: figure layout: gallery (default for source="result"), quad (2x2 Front XZ / Right YZ / Top XY / Iso views, default for source="geometry" or "mesh"), components, slice3d (3D planar slice), cutaway3d (3D clipped cutaway), isosurface3d (3D translucent marching-tets isosurfaces), or mesh3d (3D region/element surface view)

        max_modes: how many modes when `modes` is not given, default 12

        modes: the modes to draw, numbered from 1; default the first max_modes

        overlay: semantic or pre-solve heatmap coloring mode: "regions" (default), "bcs" (boundary conditions), "ports" (wave/lumped/diffraction ports), "pml" (absorbing layers), or mesh-only heatmaps "quality" (scaled Jacobian), "lambda_per_h" (cells per wavelength), and "curved_jacobian" (curved P2 Bernstein scaled Jacobian)

        panel_width: width of a panel in drawing units, default 250

        path: optional output location ending in .svg or .png; omit for in-memory inline PNG rendering with zero disk writes

        periodic_phase: explicit Bloch phase advance per period in radians for repeat_periodic; auto-detected from result scalars or periodic BC when omitted

        periodic_shift: explicit [dx, dy, dz] lattice translation in metres for repeat_periodic; auto-detected from periodic faces or y-extent when omitted

        physics: three-letter physics code (required when `source` is "result"; optional for "mesh" or "geometry" to scope mesh and BC/port overlays)

        plane: slice plane for slice3d: "x"/"y"/"z", { "axis": "x"|"y"|"z", "at": metres }, or { "origin": [x, y, z], "normal": [nx, ny, nz] }

        repeat_periodic: number of unit-cell copies to tile along periodic_shift with Bloch phase exp(-i m periodic_phase) applied before expr, default 1

        scale: pixels per drawing unit of a PNG, default 2

        show_edges: 3D wireframe overlay: "regions" (default for field views), "mesh" (default for mesh3d, or true) or "none" (or false)

        source: what to draw: "result" (default, solved fields of `physics`), "mesh" (pre-solve 2D/3D discretisation), or "geometry" (pre-solve evaluated CAD/B-rep)

        warp: largest motion of the deformed shape as a fraction of the window width; default 0.05 for a displacement (vector field `u`) and 0 for any other field; 0 draws the undeformed section

        window: [x0, x1, z0, z1] in metres; default the extent of the modes

        z_scale: optional positive vertical (z) visual exaggeration factor around z-midpoint for thin-film geometries (default 1.0)"""
        ...
    def circuit_quantize(self, *, basis: Any = ..., branches: Any = ..., custom_z: Any = ..., flux_grouping: Any = ..., from_fem: Any = ..., ground_node: Any = ..., gyrators: Any = ..., loop_flux_phi0: Any = ..., mutual_inductances: Any = ..., name: Any = ..., offset_charges: Any = ..., singular_policy: Any = ...) -> Any:
        """Quantize a superconducting circuit

        Quantizes a lumped-element or 3D-FEM-bridged (`from_fem`) superconducting circuit via 3-stage unimodular LLL-reduced transform, Harmonic/SincDvr/PO-DVR/Charge spectral bases, Dense / matrix-free LOBPCG or Jacobi-Davidson, or Hierarchical Diagonalization, returning transition frequencies, anharmonicities, full-shift cross-Kerr `chi_matrix_hz` (`chi_convention: "full_shift_2chi"`), Unitary Lowdin effective Hamiltonian `h_eff`, and a session handle. Unlabeled modes whose excitations are absent from the computed `n_evals` eigenstates return `null` with warnings.

        basis: basis/eigensolver/HD options (n_charge_cut, n_ho_cut, n_dvr, n_po_dvr, n_zak_q, n_zak_p, extended_basis ['harmonic' | 'sinc_dvr' | 'po_dvr' | 'zak_modular'], eigensolver ['auto' | 'dense' | 'lobpcg' | 'jacobi_davidson'], target_energy_hz, n_evals, tol, hierarchy, adaptive_ho_cutoff, adaptive_hd, mode_cutoffs, phi_grid_range)

        branches: lumped-element circuit branches (SI units c_f, l_h, e_j_hz, c_j_f, r_ohm, z0_ohm or c_fF, c_pF, e_c_GHz, l_nH, l_uH, e_j_GHz, c_j_fF, harmonics_GHz, r_kOhm, r_MOhm)

        custom_z: optional custom unimodular integer coordinate transformation matrix Z

        flux_grouping: external flux grouping policy ('auto', 'irrotational', 'closure', or custom branch map)

        from_fem: synthesize CircuitSpec from solved/stashed 3D FEM results: { cap_slot?, ind_slot?, em_slot?, junctions?, c_j_included_in_fem?, max_modes?, f_min_ghz?, f_max_ghz?, terminal_nodes? }

        ground_node: reference ground node name (defaults to '0', 'gnd', or lexicographically first node)

        gyrators: non-reciprocal two-port gyrator couplings between pairs of terminal branches (Faddeev–Jackiw / Williamson)

        loop_flux_phi0: external magnetic flux biases in units of Phi_0 keyed by loop or closure branch name

        mutual_inductances: mutual inductance couplings between pairs of inductor branches

        name: optional circuit identifier

        offset_charges: static gate offset charges n_g in units of 2e keyed by node or periodic mode index

        singular_policy: massless-node policy: { policy: 'reject' } or { policy: 'regularize_parasitic', c_p_f }"""
        ...
    def circuit_sweep(self, *, axis_a: Any, axis_b: Any = ..., basis: Any = ..., branches: Any = ..., custom_z: Any = ..., flux_grouping: Any = ..., ground_node: Any = ..., gyrators: Any = ..., handle: Any = ..., loop_flux_phi0: Any = ..., mutual_inductances: Any = ..., name: Any = ..., offset_charges: Any = ..., singular_policy: Any = ..., wait: Any = ..., with_derivative: Any = ...) -> Any:
        """Sweep parameters of a superconducting circuit

        Runs a deterministic 1D or 2D parameter sweep over flux_phi0, offset_charge, ej_hz, c_f, or l_h (and optional analytic Hellmann-Feynman/SOS derivatives) on the heavy job lane from either a circuit_quantize handle or an inline circuit specification.

        axis_a: primary sweep axis

        axis_b: optional secondary sweep axis for 2D grid sweeps

        basis: basis/eigensolver/HD options (n_charge_cut, n_ho_cut, n_dvr, n_po_dvr, n_zak_q, n_zak_p, extended_basis ['harmonic' | 'sinc_dvr' | 'po_dvr' | 'zak_modular'], eigensolver ['auto' | 'dense' | 'lobpcg' | 'jacobi_davidson'], target_energy_hz, n_evals, tol, hierarchy, adaptive_ho_cutoff, adaptive_hd, mode_cutoffs, phi_grid_range)

        branches: lumped-element circuit branches (SI units c_f, l_h, e_j_hz, c_j_f, r_ohm, z0_ohm or c_fF, c_pF, e_c_GHz, l_nH, l_uH, e_j_GHz, c_j_fF, harmonics_GHz, r_kOhm, r_MOhm)

        custom_z: optional custom unimodular integer coordinate transformation matrix Z

        flux_grouping: external flux grouping policy ('auto', 'irrotational', 'closure', or custom branch map)

        ground_node: reference ground node name (defaults to '0', 'gnd', or lexicographically first node)

        gyrators: non-reciprocal two-port gyrator couplings between pairs of terminal branches (Faddeev–Jackiw / Williamson)

        handle: existing circuit_quantize handle to sweep (alternative to inline branches)

        loop_flux_phi0: external magnetic flux biases in units of Phi_0 keyed by loop or closure branch name

        mutual_inductances: mutual inductance couplings between pairs of inductor branches

        name: optional circuit identifier

        offset_charges: static gate offset charges n_g in units of 2e keyed by node or periodic mode index

        singular_policy: massless-node policy: { policy: 'reject' } or { policy: 'regularize_parasitic', c_p_f }

        wait: block until sweep completes (default true); when false, returns { job }

        with_derivative: compute analytic Hellmann-Feynman and SOS 2nd derivatives along axis_a, default false"""
        ...
    def circuit_inspect(self, *, handle: Any, query: Any, blocks: Any = ..., bode_fano_params: Any = ..., deprit_params: Any = ..., em_slot: Any = ..., floquet_params: Any = ..., g_gyr_r: Any = ..., gate_time_ns: Any = ..., gate_time_s: Any = ..., instanton_params: Any = ..., junction: Any = ..., krotov_params: Any = ..., max_levels: Any = ..., mode: Any = ..., n_states: Any = ..., noise_params: Any = ..., open_system_params: Any = ..., operator: Any = ..., param_key: Any = ..., param_kind: Any = ..., time_evolve_params: Any = ..., tls_slot: Any = ...) -> Any:
        """Inspect a quantized circuit handle

        Queries full eigenenergies, labeled transitions, Lowdin h_eff, basis/truncation diagnostics, operator matrix elements (charge, flux, cos_phi, sin_phi), analytic Hellmann-Feynman/SOS derivatives, dressed-state T1/Tphi/T2 coherence, two-qubit Makhlin/Cartan Weyl-chamber gate invariants, Kato-Temple certified two-sided spectral bounds, Cederbaum-Schirmer-Meyer multi-block unitary block diagonalization, Shirley-Sambe-Breuer-Holthaus Floquet & MIST analysis, Bode-Fano broadband matching / Herglotz sum rules, Anderson KYP passive multi-port synthesis, Chebyshev matrix-free time evolution, Krotov optimal quantum control & Lie controllability, Yurke-Denker open-system Liouvillian & Gardiner-Collett scattering, 1-loop Callan-Coleman/Kramers instanton tunneling rates, or Deprit Lie-transform normal forms on a solved circuit handle.

        blocks: manifold block definitions for block_diagonalize query: [{ label, bare_labels }]

        bode_fano_params: Bode-Fano broadband limit and Herglotz check parameters (port_index, center_freq_hz, bandwidth_hz, matching_order_n, load_r_ohm, load_c_f, load_l_series_h, target_reflection_db, qubit_freq_hz, jpa_target_gain_db)

        deprit_params: Deprit Lie-transform normal form parameters (lie_order, include_sextic, resonance_tol)

        em_slot: optional EM slot or physics name containing passive CircuitRom for Purcell admittance, bode_fano, or kyp_synthesis

        floquet_params: Floquet/MIST parameters (drive_freq_hz, drive_amplitudes_hz, drive_phase_rad, operator, mode, junction, n_harmonics, n_states, tracked_states, ramp_rate_hz_per_s)

        g_gyr_r: optional skew-symmetric reduced-basis gyrator conductance matrix G_gyr in Siemens for kyp_synthesis

        gate_time_ns: optional gate duration in nanoseconds for gate_invariants query

        gate_time_s: optional gate duration in seconds for gate_invariants query (auto-selected from h_eff coupling if omitted)

        handle: handle returned by circuit_quantize

        instanton_params: 1-loop Callan-Coleman & Kramers instanton parameters (mode_index, temperature_k, damping_rad_s, n_fluc_grid)

        junction: junction branch name for cos_phi / sin_phi matrix_element

        krotov_params: Krotov optimal control parameters (duration_s, n_steps, max_iters, step_penalty, target_fidelity, initial_state, target_state, n_states, control_modes, target_gate_matrix)

        max_levels: maximum number of lowest levels to certify in spectral_bounds query

        mode: 0-based transformed mode index for matrix_element

        n_states: number of lowest eigenstates included in matrix_element

        noise_params: noise channel parameters for coherence query (state_i, state_j, temperature_k, q_cap, tan_delta_cap, tls_interfaces, q_ind, delta_bcs_ev, x_qp, purcell_ports, flux_line_m_h, charge_line_c_f, line_z0_ohm, a_flux_phi0, a_charge_2e, a_ic_rel, shot_noise_chi_hz, shot_noise_kappa_hz, shot_noise_f_cav_hz)

        open_system_params: Yurke-Denker open-system Liouvillian parameters (n_states, temp_k, port_re_y_s, coupling_hz, secular, duration_s, n_time_points, initial_state, operator, mode, junction, probe_freqs_hz, kappa_in_hz, kappa_out_hz, kappa_int_hz)

        operator: operator for matrix_element query

        param_key: loop, junction branch, or node key for derivative query

        param_kind: parameter category for derivative query

        query: inspection query kind

        time_evolve_params: Chebyshev time evolution parameters (duration_s, initial_dressed_amplitudes, initial_state, n_sample_steps)

        tls_slot: optional electrostatic/EM slot or physics name containing electric field for 3D FEM TLS participations"""
        ...
    def circuit_export(self, *, handle: Any, path: Any, format: Any = ...) -> Any:
        """Export quantized circuit results

        Writes full quantized circuit report, spectrum table, and effective Hamiltonian to JSON or CSV.

        format: export format (inferred from path extension if omitted)

        handle: handle returned by circuit_quantize

        path: output path (.json or .csv)"""
        ...
    def macromodel_export(self, *, path: Any, enforce_passivity: Any = ..., enforce_reciprocal: Any = ..., format: Any = ..., model_name: Any = ..., network_params: Any = ..., order: Any = ..., physics: Any = ...) -> Any:
        """Export passive SPICE/Verilog-A macromodel

        Fits a passive causal rational scattering macromodel via Relaxed Vector Fitting (e^{+j*omega*t}) with Hamiltonian passivity certification and KYP/Youla factorization on a solved CircuitRom or DrivenPortData result, and writes a SPICE3 `.subckt` and/or Verilog-A `.va` netlist.

        enforce_passivity: enforce global Hamiltonian passivity sigma_max(S) <= 1 + 1e-9 and KYP certification (default true)

        enforce_reciprocal: enforce reciprocal symmetry S = S^T (auto-detected from S when omitted)

        format: netlist format (inferred from .va extension if omitted, else spice; 'both' writes SPICE and sibling .va)

        model_name: subcircuit or Verilog-A module name (default nyx_macromodel)

        network_params: optional network analysis parameters forwarded to network evaluation (e.g. freqs_hz, terminations_ohm)

        order: target Vector Fitting pole order (automatically bounded by frequency sample count, default 8)

        path: output path (.sp/.cir for SPICE3 subcircuit or .va for Verilog-A; with format='both', writes <path> and sibling .va)

        physics: the three-letter code of the physics"""
        ...
    def pce_surrogate(self, *, max_degree: Any = ..., min_q2_loo: Any = ..., parameters: Any = ..., q_norm: Any = ..., qoi_name: Any = ..., quantity: Any = ..., samples: Any = ..., strict_guard: Any = ..., sweep: Any = ..., unit: Any = ..., values: Any = ..., wait_s: Any = ...) -> Any:
        """Fit sparse PCE surrogate and Sobol indices

        Fits an orthonormal Legendre/Hermite Polynomial Chaos Expansion surrogate on QMC sweep samples or inline data, returning analytic Sobol sensitivity indices (sobol_first, sobol_total), moments, and isolated LOO error interval while enforcing Blatman-Sudret Q^2_LOO >= 0.99 when strict_guard is enabled.

        max_degree: maximum sparse hyperbolic PCE polynomial degree <= 16 (default 6)

        min_q2_loo: Blatman-Sudret leave-one-out Q^2 threshold below which strict_guard refuses certification (default 0.99)

        parameters: inline marginal definitions [{name, dist: {kind: 'uniform'|'normal', min/max or mean/sigma}}]

        q_norm: hyperbolic truncation exponent q in (0, 1] (default 1.0)

        qoi_name: output quantity label recorded in UqQuantity (defaults to quantity or 'qoi')

        quantity: output scalar quantity key from sweep_table numbers or metrics (e.g. 'eigenvalue[0].re' or 'ems.eigenvalue[0].re')

        samples: inline N x D sample matrix matching parameters when not using a sweep

        strict_guard: refuse surrogate certification when Q^2_LOO < min_q2_loo and isolate error as epistemic (default true)

        sweep: completed QMC sweep id from sweep_run (provides marginals and samples)

        unit: physical unit label for the surrogate output

        values: inline length-N scalar response vector matching samples

        wait_s: seconds to wait if the sweep is still running (default 300)"""
        ...
    def store_save(self, *, workflow: Any = ..., workspace: Any = ...) -> Any:
        """Save into a workspace

        Binds the project to a workflow folder (`<workspace>/workflows/<slug>`, created or reused when `workflow` is given) or stores a new version of it. Later solves are recorded in `runs.jsonl`.

        workflow: optional workflow title/slug to reuse or create inside the workspace

        workspace: workspace folder, needed the first time"""
        ...
    def store_open(self, *, folder: Any, experiment: Any = ...) -> Any:
        """Open a workflow

        Opens a workflow folder and makes its experiment the project.

        experiment: experiment id, default the first

        folder: workflow folder"""
        ...
    def store_runs(self) -> Any:
        """Run table

        The runs of the bound experiment: status, time, params and metrics."""
        ...
    def add_rect(self, *, max: Any, min: Any, name: Any = ...) -> Any:
        """Rectangle

        A rectangle in the x-z cross-section, given by its two corners. [shape; dimensions [2]]

        max: 

        min: 

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_circle(self, *, center: Any, r: Any, name: Any = ...) -> Any:
        """Circle

        A disc in the x-z cross-section. [shape; dimensions [2]]

        center: 

        name: a name for the feature; default the kind and a number (`rect1`)

        r: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_ellipse(self, *, center: Any, radii: Any, angle_deg: Any = ..., name: Any = ...) -> Any:
        """Ellipse

        An ellipse in the x-z cross-section, rotated by an angle. [shape; dimensions [2]]

        angle_deg: a number in metres (or the unit of the field) or an expression over the model parameters

        center: 

        name: a name for the feature; default the kind and a number (`rect1`)

        radii: """
        ...
    def add_polygon(self, *, pts: Any, name: Any = ..., names: Any = ...) -> Any:
        """Polygon

        A closed polygon or open polyline/segment in the x-z cross-section. Use >= 3 points for a closed domain polygon, or >= 2 points as an open wire input to 2D `Sheet`. Edge i goes from point i to point i+1. [shape; dimensions [2]]

        name: a name for the feature; default the kind and a number (`rect1`)

        names: 

        pts: """
        ...
    def add_polygons(self, *, polygons: Any, arc_tol: Any = ..., holes: Any = ..., min_hole_area: Any = ..., name: Any = ..., simplify_tol: Any = ...) -> Any:
        """Polygon batch

        A batch of outer polygon rings and optional hole rings in 2D or 3D, with Ramer-Douglas-Peucker closed-ring simplification (shared corners pinned), 1-DOF endpoint-anchored circular arc fitting, and minimum hole area filtering. [shape; dimensions [2, 3]]

        arc_tol: a number in metres (or the unit of the field) or an expression over the model parameters

        holes: 

        min_hole_area: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)

        polygons: 

        simplify_tol: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_rounded_rect(self, *, max: Any, min: Any, r: Any, name: Any = ...) -> Any:
        """Rounded rectangle

        A rectangle with quarter-circle corners. [shape; dimensions [2]]

        max: 

        min: 

        name: a name for the feature; default the kind and a number (`rect1`)

        r: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_contour(self, *, segs: Any, name: Any = ...) -> Any:
        """Curved contour

        A closed 2D profile built from connected line, circular-arc, elliptical-arc, and Bézier segments. [shape; dimensions [2]]

        name: a name for the feature; default the kind and a number (`rect1`)

        segs: """
        ...
    def add_fillet2d(self, *, radius: Any, target: Any, corners: Any = ..., name: Any = ...) -> Any:
        """2D fillet

        Inserts circular tangent arc blends of `radius` at all (`corners` empty) or selected 0-based corners of a 2D closed profile. [build; dimensions [2]]

        corners: 

        name: a name for the feature; default the kind and a number (`rect1`)

        radius: a number in metres (or the unit of the field) or an expression over the model parameters

        target: the name of an earlier feature (or its id)"""
        ...
    def add_chamfer2d(self, *, dist: Any, target: Any, corners: Any = ..., name: Any = ...) -> Any:
        """2D chamfer

        Inserts symmetric linear bevels of `dist` at all (`corners` empty) or selected 0-based corners of a 2D closed profile. [build; dimensions [2]]

        corners: 

        dist: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)

        target: the name of an earlier feature (or its id)"""
        ...
    def add_offset2d(self, *, delta: Any, target: Any, join: Any = ..., name: Any = ...) -> Any:
        """2D offset

        Exact 2D offset of a closed 2D profile by signed `delta` (`> 0` outward, `< 0` inward) with `join` style and self-intersection trimming. [build; dimensions [2]]

        delta: a number in metres (or the unit of the field) or an expression over the model parameters

        join: 

        name: a name for the feature; default the kind and a number (`rect1`)

        target: the name of an earlier feature (or its id)"""
        ...
    def add_box(self, *, max: Any, min: Any, name: Any = ...) -> Any:
        """Box

        An axis-aligned box (3D). Face roles: xmin xmax ymin ymax zmin zmax. [shape; dimensions [3]]

        max: 

        min: 

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_cylinder(self, *, base: Any, h: Any, r: Any, axis: Any = ..., name: Any = ...) -> Any:
        """Cylinder

        A cylinder (3D) from `base` along `axis` (default Z). Face roles: side, bottom, top (`ymin`/`ymax` when swept along Y). [shape; dimensions [3]]

        axis: 

        base: 

        h: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)

        r: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_sphere(self, *, center: Any, r: Any, name: Any = ...) -> Any:
        """Sphere

        A sphere (3D). One face, `surface`; supports 3D Booleans and transverse intersections (grazing tangency is refused). [shape; dimensions [3]]

        center: 

        name: a name for the feature; default the kind and a number (`rect1`)

        r: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_cone(self, *, base: Any, h: Any, r0: Any, r1: Any, axis: Any = ..., name: Any = ...) -> Any:
        """Cone frustum

        A cone frustum (3D) along `axis` (default Z) from `base`; either radius may be 0. Faces side, bottom, top; supports 3D Booleans and flush/transverse intersections (grazing tangency is refused). [shape; dimensions [3]]

        axis: 

        base: 

        h: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)

        r0: a number in metres (or the unit of the field) or an expression over the model parameters

        r1: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_revolve(self, *, center: Any, profile: Any, angle_deg: Any = ..., axis: Any = ..., name: Any = ..., start_deg: Any = ...) -> Any:
        """Revolve

        A full or partial turn (`0 < |angle_deg| <= 360`, starting at `start_deg`) of a straight or curved 2D profile about `axis` (default Z) through `center` (3D). The profile's (x, y) are the radius (>= 0) and height along the axis; supports 3D Booleans and flush/transverse intersections. [build; dimensions [3]]

        angle_deg: a number in metres (or the unit of the field) or an expression over the model parameters

        axis: 

        center: 

        name: a name for the feature; default the kind and a number (`rect1`)

        profile: the name of an earlier feature (or its id)

        start_deg: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_torus(self, *, center: Any, major: Any, minor: Any, axis: Any = ..., name: Any = ...) -> Any:
        """Torus

        A torus along `axis` (default Z, 3D). One face, `surface`; supports 3D Booleans and transverse intersections (grazing tangency is refused). [shape; dimensions [3]]

        axis: 

        center: 

        major: a number in metres (or the unit of the field) or an expression over the model parameters

        minor: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_extrude(self, *, profile: Any, to: Any, axis: Any = ..., name: Any = ..., taper_deg: Any = ..., **more: Any) -> Any:
        """Extrude

        Sweeps a 2D profile feature along an axis (default y, the propagation direction) into a 3D solid. Roles side:<profile role> and the caps ymin, ymax. [build; dimensions [3]]

        axis: 

        from: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)

        profile: the name of an earlier feature (or its id)

        taper_deg: a number in metres (or the unit of the field) or an expression over the model parameters

        to: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_sweep(self, *, profile: Any, spine: Any, closed: Any = ..., name: Any = ..., up: Any = ...) -> Any:
        """Sweep

        Sweeps a 2D profile feature along a parametric 3D spine using rotation-minimizing Bishop frames. [build; dimensions [3]]

        closed: 

        name: a name for the feature; default the kind and a number (`rect1`)

        profile: the name of an earlier feature (or its id)

        spine: 

        up: """
        ...
    def add_loft(self, *, sections: Any, axis: Any = ..., interp: Any = ..., name: Any = ...) -> Any:
        """Loft

        Lofts ordered 2D cross-section stations into a smooth 3D solid. [build; dimensions [3]]

        axis: 

        interp: 

        name: a name for the feature; default the kind and a number (`rect1`)

        sections: """
        ...
    def add_sheet(self, *, input: Any, etch_depth: Any = ..., name: Any = ..., thickness: Any = ..., z: Any = ...) -> Any:
        """Zero-thickness sheet or conformal slab

        Embeds a 2D open/closed wire or profile at offset z in 2D (`dim = 2`, zero-thickness interior/boundary 1D sheet edges with `thickness = 0`, `etch_depth = 0`), or embeds a 2D profile/boolean at plane z in 3D (`dim = 3`) as a zero-thickness conductive sheet (`thickness = 0`) or a conformal finite-thickness conductor slab (`thickness > 0`) with optional substrate over-etch trench (`etch_depth > 0`). [build; dimensions [2, 3]]

        etch_depth: a number in metres (or the unit of the field) or an expression over the model parameters

        input: the name of an earlier feature (or its id)

        name: a name for the feature; default the kind and a number (`rect1`)

        thickness: a number in metres (or the unit of the field) or an expression over the model parameters

        z: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_transform(self, *, input: Any, steps: Any, name: Any = ...) -> Any:
        """Transform

        Moves, rotates, mirrors or scales (uniform `Scale` or anisotropic `ScaleAniso`) a feature; the steps apply in order. [build; dimensions [2, 3]]

        input: the name of an earlier feature (or its id)

        name: a name for the feature; default the kind and a number (`rect1`)

        steps: """
        ...
    def add_pattern(self, *, input: Any, kind: Any, n: Any, name: Any = ...) -> Any:
        """Pattern

        n copies of a feature, in a line or around an axis. [build; dimensions [2, 3]]

        input: the name of an earlier feature (or its id)

        kind: {"Linear": {"step": [dx, dy, dz]}} | {"Polar": {axis, center, total_deg}}

        n: a number in metres (or the unit of the field) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_union(self, *, ids: Any, name: Any = ...) -> Any:
        """Union

        The union of features. [build; dimensions [2, 3]]

        ids: 

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_difference(self, *, a: Any, b: Any, name: Any = ...) -> Any:
        """Difference

        The feature `a` with the features `b` cut away. [build; dimensions [2, 3]]

        a: the name of an earlier feature (or its id)

        b: 

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_intersect(self, *, ids: Any, name: Any = ...) -> Any:
        """Intersection

        The common part of features. [build; dimensions [2, 3]]

        ids: 

        name: a name for the feature; default the kind and a number (`rect1`)"""
        ...
    def add_imprint(self, *, target: Any, tool: Any, name: Any = ...) -> Any:
        """Imprint

        Non-destructively imprints `tool` curves (2D) or faces/sheet/solid (3D) onto `target`, creating conformal boundary patches or internal baffles while preserving target volume/area. [build; dimensions [2, 3]]

        name: a name for the feature; default the kind and a number (`rect1`)

        target: the name of an earlier feature (or its id)

        tool: the name of an earlier feature (or its id)"""
        ...
    def add_split(self, *, target: Any, tool: Any, name: Any = ...) -> Any:
        """Split

        Non-destructively partitions `target` along `tool`, keeping all resulting pieces separated by shared conformal interfaces. [build; dimensions [2, 3]]

        name: a name for the feature; default the kind and a number (`rect1`)

        target: the name of an earlier feature (or its id)

        tool: the name of an earlier feature (or its id)"""
        ...
    def add_chamfer3d(self, *, dist: Any, edges: Any, target: Any, name: Any = ...) -> Any:
        """3D Chamfer

        Applies symmetric equal-distance planar bevel chamfers along selected planar creases of a 3D solid. [build; dimensions [3]]

        dist: a number in metres (or the unit of the field) or an expression over the model parameters

        edges: selector text, e.g. `outer & plane(x = 0)`

        name: a name for the feature; default the kind and a number (`rect1`)

        target: the name of an earlier feature (or its id)"""
        ...
    def add_fillet3d(self, *, edges: Any, radius: Any, target: Any, name: Any = ...) -> Any:
        """3D Fillet

        Applies constant-radius rolling-ball fillets along planar creases (`Cylinder3`), coaxial cylinder-plane rims (`Torus3`), and 3-edge convex corners (`Sphere3`). [build; dimensions [3]]

        edges: selector text, e.g. `outer & plane(x = 0)`

        name: a name for the feature; default the kind and a number (`rect1`)

        radius: a number in metres (or the unit of the field) or an expression over the model parameters

        target: the name of an earlier feature (or its id)"""
        ...
    def add_shell(self, *, target: Any, thickness: Any, name: Any = ..., open_faces: Any = ...) -> Any:
        """3D Shell

        Hollows a convex/analytic 3D solid inward to uniform wall `thickness`, optionally leaving selected planar faces open. [build; dimensions [3]]

        name: a name for the feature; default the kind and a number (`rect1`)

        open_faces: optional selector text, e.g. `extreme(+z)`

        target: the name of an earlier feature (or its id)

        thickness: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_import_plc(self, *, asset_hash: Any, name: Any = ..., name_prefix: Any = ..., unit_scale: Any = ...) -> Any:
        """Imported 3D PLC

        Watertight closed 3D surface mesh imported from STL/MSH/OBJ and referenced by content-addressed `asset_hash` in `project.plc_assets`. [shape; dimensions [3]]

        asset_hash: 

        name: a name for the feature; default the kind and a number (`rect1`)

        name_prefix: 

        unit_scale: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_overlay(self, *, regions: Any, name: Any = ..., naming: Any = ..., pins: Any = ...) -> Any:
        """Regions (overlay)

        The root of the model: names the regions, in painter order (last wins where they overlap). A list has one overlay. Pins fix the integer label of selected boundaries. [naming; dimensions [2, 3]]

        name: a name for the feature; default the kind and a number (`rect1`)

        naming: 

        pins: 

        regions: """
        ...
    def add_pml(self, *, axis: Any = ..., center: Any = ..., coord: Any = ..., grading: Any = ..., layer_grading: Any = ..., layers: Any = ..., mode: Any = ..., name: Any = ..., regions: Any = ..., sides: Any = ..., thickness: Any = ..., window: Any = ...) -> Any:
        """Absorbing layers

        Absorbing layers around a window (`mode = "Inward"`) or extruded outward from the physical exterior (`mode = "Outward"`, `window` omitted); splits or extrudes matching regions into `<region>.pml_<piece>` sub-domains across Cartesian, Cylindrical, or Spherical topologies. [boundary; dimensions [2, 3]]

        axis: 

        center: 

        coord: 

        grading: a number in metres (or the unit of the field) or an expression over the model parameters

        layer_grading: a number in metres (or the unit of the field) or an expression over the model parameters

        layers: a number in metres (or the unit of the field) or an expression over the model parameters

        mode: 

        name: a name for the feature; default the kind and a number (`rect1`)

        regions: 

        sides: 

        thickness: a number in metres (or the unit of the field) or an expression over the model parameters

        window: the name of an earlier feature (or its id)"""
        ...
    def add_cut(self, *, keep: Any, normal: Any, offset: Any, name: Any = ...) -> Any:
        """Cut by a plane

        Keeps one side of the plane normal . p = offset. The cut face is named <feature>.cut and tagged `symmetry`. [boundary; dimensions [2, 3]]

        keep: 

        name: a name for the feature; default the kind and a number (`rect1`)

        normal: 

        offset: a number in metres (or the unit of the field) or an expression over the model parameters"""
        ...
    def add_periodic(self, *, sel_a: Any, sel_b: Any, translation: Any, name: Any = ...) -> Any:
        """Periodic pair

        Declares two boundary sets as periodic images of each other. [boundary; dimensions [2, 3]]

        name: a name for the feature; default the kind and a number (`rect1`)

        sel_a: selector text, e.g. `outer & plane(x = 0)`

        sel_b: selector text, e.g. `outer & plane(x = 0)`

        translation: """
        ...
    def add_size(self, *, sel: Any, boundary_layers: Any = ..., box: Any = ..., first_layer: Any = ..., growth_ratio: Any = ..., h: Any = ..., max_deviation: Any = ..., min_layers: Any = ..., name: Any = ...) -> Any:
        """Mesh size

        Sets the element size or 3D boundary-layer prism stack near the selected boundaries or regions. [naming; dimensions [2, 3]]

        boundary_layers: a number in metres (or the unit of the field) or an expression over the model parameters

        box: two corners [min, max] in metres: [x, z] (2D) or [x, y, z] (3D)

        first_layer: a number in metres (or the unit of the field) or an expression over the model parameters

        growth_ratio: a number in metres (or the unit of the field) or an expression over the model parameters

        h: a number in metres (or the unit of the field) or an expression over the model parameters

        max_deviation: a number in metres (or the unit of the field) or an expression over the model parameters

        min_layers: a dimensionless layer count (>= 1) or an expression over the model parameters

        name: a name for the feature; default the kind and a number (`rect1`)

        sel: selector text, e.g. `outer & plane(x = 0)`"""
        ...
    def add_tag(self, *, sel: Any, feature_name: Any = ..., name: Any = ..., tag: Any = ...) -> Any:
        """Tag

        Gives a selection a name (a boundary group) to refer to later. [naming; dimensions [2, 3]]

        feature_name: optional name for the Tag feature in the feature list; default `tag1`, `tag2`, ...

        name: the boundary group tag name delivered to Op::Tag (or pass `tag`)

        sel: selector text, e.g. `outer & plane(x = 0)`

        tag: alias for `name`: the boundary group tag name"""
        ...

def connect(
    executable: str | os.PathLike[str] | None = ...,
    *,
    workspace: str | os.PathLike[str] | None = ...,
    workflow: str | None = ...,
    store: bool = ...,
    sandbox: str | os.PathLike[str] | None = ...,
    isolate: bool = ...,
    owner: str = ...,
    ephemeral: bool = ...,
    timeout: float | None = ...,
    cancel_timeout: float = ...,
) -> Session: ...
