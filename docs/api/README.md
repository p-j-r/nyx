# nyx engine commands

Generated from `Engine::catalog()` by `nyx_engine::apiref` and checked by `crates/nyx-engine/tests/api_docs.rs`: **do not edit**. After a deliberate change of a command, rewrite with `NYX_WRITE_API=1 cargo test --release -p nyx-engine --test api_docs` (and the interface version, `engine_commands` in `docs/architecture/contracts/VERSIONS.md`, changes with it).

Catalog hash: `b3:0c6a19d5e8deea60ac6755920762b11d` · 155 commands. `nyx api list` and `nyx api show <command>` print the same text.

Geometry selectors (`docs/ux/selectors.md`) use the 2D `(x, z)` cross-section plane (`in_box([x0, z0], [x1, z1])` or `[x0, 0, z0]`), expose `<contour>.<role>` segment names from `add_contour`, and support bounded local refinement via `add_size(..., box=[min3, max3])`.

| Command | Access | What it does |
|---|---|---|
| [`active_reflection`](active_reflection.md) | expensive | Run a Floquet active-reflection scan |
| [`add_absorbing_layer`](add_absorbing_layer.md) | edit | Add an outward absorbing layer |
| [`add_box`](add_box.md) | edit | Box |
| [`add_chamfer2d`](add_chamfer2d.md) | edit | 2D chamfer |
| [`add_chamfer3d`](add_chamfer3d.md) | edit | 3D Chamfer |
| [`add_chip_stack`](add_chip_stack.md) | edit | Add a 3D chip dielectric stack |
| [`add_circle`](add_circle.md) | edit | Circle |
| [`add_condition`](add_condition.md) | edit | Add a boundary or domain condition |
| [`add_cone`](add_cone.md) | edit | Cone frustum |
| [`add_contour`](add_contour.md) | edit | Curved contour |
| [`add_cpw`](add_cpw.md) | edit | Add a 2D CPW cross-section |
| [`add_cut`](add_cut.md) | edit | Cut by a plane |
| [`add_cylinder`](add_cylinder.md) | edit | Cylinder |
| [`add_difference`](add_difference.md) | edit | Difference |
| [`add_ellipse`](add_ellipse.md) | edit | Ellipse |
| [`add_extrude`](add_extrude.md) | edit | Extrude |
| [`add_fillet2d`](add_fillet2d.md) | edit | 2D fillet |
| [`add_fillet3d`](add_fillet3d.md) | edit | 3D Fillet |
| [`add_import_plc`](add_import_plc.md) | edit | Imported 3D PLC |
| [`add_imprint`](add_imprint.md) | edit | Imprint |
| [`add_intersect`](add_intersect.md) | edit | Intersection |
| [`add_lattice`](add_lattice.md) | edit | Add a 2D or 3D photonic-crystal lattice |
| [`add_loft`](add_loft.md) | edit | Loft |
| [`add_material`](add_material.md) | edit | Add a material to the project |
| [`add_offset2d`](add_offset2d.md) | edit | 2D offset |
| [`add_overlay`](add_overlay.md) | edit | Regions (overlay) |
| [`add_pattern`](add_pattern.md) | edit | Pattern |
| [`add_periodic`](add_periodic.md) | edit | Periodic pair |
| [`add_physics`](add_physics.md) | edit | Add a physics to the project |
| [`add_pml`](add_pml.md) | edit | Absorbing layers |
| [`add_pml_conditions`](add_pml_conditions.md) | edit | Add the absorbing-layer conditions |
| [`add_polygon`](add_polygon.md) | edit | Polygon |
| [`add_polygons`](add_polygons.md) | edit | Polygon batch |
| [`add_rect`](add_rect.md) | edit | Rectangle |
| [`add_revolve`](add_revolve.md) | edit | Revolve |
| [`add_rounded_rect`](add_rounded_rect.md) | edit | Rounded rectangle |
| [`add_sheet`](add_sheet.md) | edit | Zero-thickness sheet or conformal slab |
| [`add_shell`](add_shell.md) | edit | 3D Shell |
| [`add_size`](add_size.md) | edit | Mesh size |
| [`add_sphere`](add_sphere.md) | edit | Sphere |
| [`add_split`](add_split.md) | edit | Split |
| [`add_sweep`](add_sweep.md) | edit | Sweep |
| [`add_tag`](add_tag.md) | edit | Tag |
| [`add_taper`](add_taper.md) | edit | Add a smooth 3D waveguide taper |
| [`add_torus`](add_torus.md) | edit | Torus |
| [`add_transform`](add_transform.md) | edit | Transform |
| [`add_union`](add_union.md) | edit | Union |
| [`align`](align.md) | edit | Align a feature's bounding box to another feature |
| [`analyse`](analyse.md) | read | Analyse a result |
| [`bcs_surface_impedance`](bcs_surface_impedance.md) | read | BCS thin-film surface impedance |
| [`check_project`](check_project.md) | read | Check the project |
| [`circuit_export`](circuit_export.md) | expensive | Export quantized circuit results |
| [`circuit_inspect`](circuit_inspect.md) | read | Inspect a quantized circuit handle |
| [`circuit_quantize`](circuit_quantize.md) | expensive | Quantize a superconducting circuit |
| [`circuit_sweep`](circuit_sweep.md) | expensive | Sweep parameters of a superconducting circuit |
| [`confinement`](confinement.md) | read | Fraction of a field in a region |
| [`convergence_check`](convergence_check.md) | expensive | Check mesh convergence |
| [`crystal_euler`](crystal_euler.md) | read | Resolve a crystal wafer cut to Bunge Z-X-Z Euler angles |
| [`describe_material`](describe_material.md) | read | Describe a material |
| [`describe_physics`](describe_physics.md) | read | Describe a physics |
| [`driven_sparams`](driven_sparams.md) | read | Read driven port S-parameters and power |
| [`eme_sweep`](eme_sweep.md) | read | Run an analytical EME sweep |
| [`evaluate_material`](evaluate_material.md) | read | Evaluate a material at temperature, frequency and wavelength |
| [`export_gds`](export_gds.md) | expensive | Export 2D layout or layer stack to binary GDSII |
| [`export_glb`](export_glb.md) | expensive | Export 3D model or mesh surface to binary glTF 2.0 |
| [`export_results`](export_results.md) | expensive | Write the results to an HDF5 file |
| [`export_step`](export_step.md) | expensive | Export 3D CAD B-Rep geometry to STEP |
| [`export_vtu`](export_vtu.md) | expensive | Export mesh and solved fields to ParaView VTU |
| [`extremum`](extremum.md) | read | Largest or smallest value of an expression |
| [`fetch_material`](fetch_material.md) | expensive | Download a material from an open database |
| [`field`](field.md) | read | A handle to a field |
| [`field_op`](field_op.md) | read | Arithmetic on handles |
| [`figure`](figure.md) | read | Draw geometry, mesh, or result fields |
| [`geometry_clearance`](geometry_clearance.md) | read | Exact minimum clearance between two selectors |
| [`geometry_names`](geometry_names.md) | read | Evaluate the geometry and list its names |
| [`geometry_probe`](geometry_probe.md) | read | Probe regions and SDF bounds at sample points |
| [`get_guide`](get_guide.md) | read | Read a nyx guide |
| [`import_gds`](import_gds.md) | edit | Import GDSII conductive sheets |
| [`import_material`](import_material.md) | edit | Import an external material record |
| [`import_plc`](import_plc.md) | edit | Import 3D CAD surface mesh |
| [`integrate`](integrate.md) | read | Integrate an expression over a region |
| [`job_cancel`](job_cancel.md) | expensive | Cancel a job |
| [`job_list`](job_list.md) | read | List the jobs |
| [`job_status`](job_status.md) | read | Status of a job |
| [`job_wait`](job_wait.md) | expensive | Wait for a job |
| [`line_cut`](line_cut.md) | read | Values of an expression along a line |
| [`list_analyses`](list_analyses.md) | read | List the analyses |
| [`list_commands`](list_commands.md) | read | List the commands |
| [`list_features`](list_features.md) | read | List the features |
| [`list_materials`](list_materials.md) | read | List the materials |
| [`list_operations`](list_operations.md) | read | List the geometry operations |
| [`list_physics`](list_physics.md) | read | List the physics of this build |
| [`list_remote_materials`](list_remote_materials.md) | read | List downloadable remote materials |
| [`macromodel_export`](macromodel_export.md) | expensive | Export passive SPICE/Verilog-A macromodel |
| [`mesh_build`](mesh_build.md) | expensive | Mesh the geometry |
| [`open_results`](open_results.md) | edit | Open an HDF5 results file |
| [`optimize_run`](optimize_run.md) | expensive | Run gradient-based shape, material, or topology optimization |
| [`overlap`](overlap.md) | read | Overlap of two fields |
| [`pce_surrogate`](pce_surrogate.md) | read | Fit sparse PCE surrogate and Sobol indices |
| [`place_on`](place_on.md) | edit | Place a feature onto a reference feature's face |
| [`pml_diagnostics`](pml_diagnostics.md) | read | Absorbing-layer mesh and stability diagnostics |
| [`poll_jobs`](poll_jobs.md) | read | Apply finished jobs |
| [`probe`](probe.md) | read | Value of an expression at points |
| [`project_info`](project_info.md) | read | Project summary |
| [`project_json`](project_json.md) | read | Project as JSON |
| [`project_load`](project_load.md) | edit | Load a project from JSON |
| [`project_new`](project_new.md) | edit | New project |
| [`project_open`](project_open.md) | edit | Open a project file |
| [`project_save`](project_save.md) | expensive | Save the project to a file |
| [`project_script`](project_script.md) | read | Project as a script |
| [`queue_cancel`](queue_cancel.md) | expensive | Cancel a queued or running job |
| [`queue_get`](queue_get.md) | read | One job of the queue |
| [`queue_hold`](queue_hold.md) | expensive | Hold a queued job |
| [`queue_list`](queue_list.md) | read | List the queue |
| [`queue_pause`](queue_pause.md) | expensive | Pause the queue |
| [`queue_release`](queue_release.md) | expensive | Release a held job |
| [`queue_resume`](queue_resume.md) | expensive | Resume the queue |
| [`queue_set_priority`](queue_set_priority.md) | expensive | Change the priority of a queued job |
| [`queue_submit`](queue_submit.md) | expensive | Submit work to the queue |
| [`queue_wait`](queue_wait.md) | expensive | Wait for a job, at most a while |
| [`remove_condition`](remove_condition.md) | edit | Remove a condition |
| [`remove_feature`](remove_feature.md) | edit | Remove a feature |
| [`remove_material`](remove_material.md) | edit | Remove a project material |
| [`remove_param`](remove_param.md) | edit | Remove a model parameter |
| [`remove_physics`](remove_physics.md) | edit | Remove a physics from the project |
| [`rename_feature`](rename_feature.md) | edit | Rename a feature |
| [`result_field`](result_field.md) | read | Read a field |
| [`result_info`](result_info.md) | read | Describe the results |
| [`results_file_info`](results_file_info.md) | read | Describe an HDF5 results file |
| [`search_remote_materials`](search_remote_materials.md) | read | Search curated and live open material databases |
| [`sensitivity_run`](sensitivity_run.md) | expensive | Compute discrete adjoint sensitivities |
| [`set_active`](set_active.md) | edit | Set the active physics |
| [`set_condition`](set_condition.md) | edit | Add or update a boundary or domain condition |
| [`set_coupled_loop`](set_coupled_loop.md) | edit | Configure two-way Anderson coupled loop |
| [`set_geometry`](set_geometry.md) | edit | Replace the geometry |
| [`set_material`](set_material.md) | edit | Assign a material to a region |
| [`set_mesh`](set_mesh.md) | edit | Set the mesh settings |
| [`set_output`](set_output.md) | edit | Configure HDF5 persistence and workspace quota policy |
| [`set_param`](set_param.md) | edit | Set a model parameter |
| [`set_physics_params`](set_physics_params.md) | edit | Set the options of a physics |
| [`set_problem`](set_problem.md) | edit | Replace the problem of a physics |
| [`set_study`](set_study.md) | edit | Set the study of a physics |
| [`slice_grid`](slice_grid.md) | read | Values of an expression on a 2D regular grid |
| [`solve_run`](solve_run.md) | expensive | Solve |
| [`stash_result`](stash_result.md) | edit | Stash a solved result under a name |
| [`store_open`](store_open.md) | edit | Open a workflow |
| [`store_runs`](store_runs.md) | read | Run table |
| [`store_save`](store_save.md) | expensive | Save into a workspace |
| [`suppress_feature`](suppress_feature.md) | edit | Suppress or restore a feature |
| [`sweep_cancel`](sweep_cancel.md) | expensive | Cancel the points of a sweep that have not finished |
| [`sweep_run`](sweep_run.md) | expensive | Run a sweep: one recorded run per point |
| [`sweep_table`](sweep_table.md) | read | The table of a sweep |
| [`tag_feature`](tag_feature.md) | edit | Tag a feature |
| [`update_feature`](update_feature.md) | edit | Change a feature |
| [`vvuq_export`](vvuq_export.md) | expensive | Export canonical VVUQ provenance and error-budget report |
