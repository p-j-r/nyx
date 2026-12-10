# Feature Tracker Cards

Concise module-level reference cards (`type: reference`) designed for surgical edits: read only the card(s) matching the subsystem you are changing to inspect `owned_files`, `do_not_touch`, `invariants`, `tests`, and `known_limits`. Cards grow organically as features evolve and are compacted periodically.

| Card | Crate | Status | Summary |
|---|---|---|---|
| [Geometry Kernel & GDSII](geom-kernel-gds.md) | `geom` | active | Analytic 2D/3D CSG, selectors, BVH, exact predicates, GDSII import, `geomdesc` schemas |
| [Meshing (`cdt3d`, `mesher3d`, `sheet3d`)](meshing-cdt3d-sheet3d.md) | `femcore` | active | 2D CDT, 3D PLC CDT / lattice fallback, 2.5D layered `sheet3d`, curving & QP |
| [Structured Curvilinear PML & Open BCs](pml-curvilinear-open.md) | `femcore` | active | Outward 2D/3D Cartesian/Cyl/Sphere `Quad`/`Prism`/`Hex` extrusion & Ward–Pendry tensors |
| [Linear Algebra Drivers & Iterative Solvers](linalg-direct-iter.md) | `femcore` | active | `DirectSolver`, `LBL^H`/`SymLblt`, `GCRO-DR`, LOBPCG/NLEIGS, AMG/AMS, `wgpu` context |
| [Material System (`format = 2`)](materials-format-v2.md) | `femcore` | active | TOML materials (`materials/*.toml`), SI tensors, optics, BCS, nonlinear & 2D sheets |
| [Embedded Material Library (`nyx-materials`)](nyx-materials.md) | `nyx-materials` | active | Zero-dep embedded `materials/*.toml` (`EMBEDDED_MATERIALS`), byte-synced with disk library |
| [Physics Trait & Problem Envelope](physics-plugin-api.md) | `nyx-physics` | active | `Physics` trait, `ProblemSpec` (`format = 1`), `SolveResult`, descriptors & schema |
| [Diffusion (`dfs`: Electro, Heat, Magneto, BEM)](dfs-electro-heat-bem.md) | `nyx-dfs` | active | 2D/3D electrostatics, steady/BDF2 heat, conduction, magnetostatics, layered BEM |
| [Solid Mechanics & Piezoelectrics (`sms`)](sms-solid-piezo-wg.md) | `nyx-sms` | active | Static, modal, axisym, 2.5D waveguide modes, M-PML backward waves, coupled piezo |
| [EM Waveguide, Cavity & Driven (`ems`)](ems-modes-cavity-driven.md) | `nyx-ems` | active | 2D modes, complex modes, axisym, 3D cavity, Hermite PROM driven, waveports & IBC |
| [EM Bloch, EME & Dispersive QNM (`ems`)](ems-bloch-eme-qnm.md) | `nyx-ems` | active | 3D Floquet-Bloch, Redheffer EME cascades, split-term TOAR-NLEIGS dispersive QNMs |
| [EM Time-Domain FDTD & DGTD (`ems`)](ems-fdtd-dgtd.md) | `nyx-ems` | active | Subpixel SIMD/GPU Yee FDTD + CPML, LTS nodal/curved DGTD, 2-pass FDTD adjoints |
| [Nonlinear Optics & 2D Sheet Materials (`ems`)](ems-nonlinear-sheet2d.md) | `nyx-ems` | active | Harmonic-balance $\chi^{(2)}$/$\chi^{(3)}$ Kerr, TPA/FCA, graphene/2D surface sheets |
| [Multiphysics, Adjoint Optimization & AMR](multiphysics-adjoint-amr.md) | `nyx-engine` | active | Cross-mesh field transfer, Anderson coupling, adjoint sensitivities, DWR/electro AMR |
| [cQED, Circuit Quantization & Network Analysis](analysis-cqed-circuit.md) | `nyx-analysis` | active | Capacitance/inductance, EPR, Craig-Bampton, general circuit quantizer, TLS, Foster |
| [Optomechanics, Polarization, UQ & Figures](analysis-optomech-uq-vf.md) | `nyx-analysis` | active | FSBS/BSBS & WGM optomechanics, Stokes, NFFFT, PCE/Sobol UQ, Vector Fitting, 2D/3D figs |
| [Workflow Store, Runs & `.nyx` Archives](store-workspace-archive.md) | `nyx-store` | active | Leaf JSON workflow manifests, append-only `runs.jsonl`, deterministic `.nyx` ZIPs |
| [HDF5 / XDMF Pure-Rust Storage](storage-hdf5-layout.md) | `nyx-storage` | active | Leaf `hdf5-pure` + `zlib-rs` layout v4 (`Shuffle+LZF`), budgets, streaming reader |
| [Engine, Shared Queue, Sweeps & Workers](engine-queue-workers.md) | `nyx-engine` | active | `Engine::call` catalog, `JobRunner`, cluster-safe queue, convergence, QMC, `nyx-worker` |
| [Monty Scripting Engine (`*.nys`)](script-monty-sandbox.md) | `nyx-script` | active | Pure-Rust Python-syntax sandbox (`local_pool`), `nyx-script-worker`, formula tracing |
| [Code-Mode MCP Server](mcp-code-mode.md) | `nyx-mcp` | active | Stdio JSON-RPC 4-tool MCP (`script_run`, `script_wait`, `script_check`, `api`) |
| [AI Host Config Connector](connect-ai-hosts.md) | `nyx-connect` | active | Leaf host config manager with `.nyx-backup` (`Claude`, `Cursor`, `Antigravity`, etc.) |
| [Calm Instrument Desktop Shell](gui-calm-shell-views.md) | `nyx` | active | `egui`/`eframe` desktop GUI & CLI (`crates/app`), descriptors, WCAG/CVD tokens, views |
| [Cross-Platform Installer & Packager](installer-packaging.md) | `nyx-install` | active | `nyx-setup`, `nyx-uninstall`, `nyx-pack`, `NYXINST1` PE trailer, LIFO rollback journal |
| [VVUQ, Supply-Chain Security & Lean 4 Formal](vvuq-security-formal.md) | `workspace` | active | Tier 1–3 VVUQ CI, Kani/Miri/Bolero, Lean 4 `core`/`math`/`binary`, `site-prep` |
