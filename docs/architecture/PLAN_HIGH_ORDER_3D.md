# Plan: fast and accurate 3D with high-order elements

**Status:** proposed, 25 December 2026. Nothing in this plan is built yet.
**Based on:** `main` at `e7aa9484` (v0.8.1).
**Goal:** make 3D eigenmode solves at least 10 times faster at high accuracy, by adding element orders 3, 4, 6 and 8 step by step, without changing any order 1 or 2 result.

## 1. Summary

1. **The elements are the bottleneck.** nyx stops at order 2 in 3D. Given an order 4 matrix, nyx's present eigensolver reaches a smaller error in 0.4 s than an order 2 matrix does in 7 s (measured, section 2.2).
2. **Build one element core for any order.** Orders 3 to 8 should be the same code with a different number. Writing order 3 and then order 4 by hand would double work that already spans about 360 places in 74 files.
3. **Curved geometry must rise with the order.** With today's quadratic geometry, order 6 on a sphere is less accurate than order 2 with about the same number of unknowns.
4. **Order alone does not fix sharp dielectric edges.** There the mesh also has to be graded towards the edges. Grading is its own phase.
5. **Mechanics goes first, then optics.** Mechanics has the simpler elements and the larger measured gain.

### What to expect from each order

| Order | Use it for | Evidence |
|---|---|---|
| 2 | Quick looks, about 0.1 % error. Stays the default until phase 7. | Today's behaviour |
| 3 | Optical cavities and photonic crystal cells | Nanobeam optics: roughly 10 times smaller error than order 2, at similar size |
| 4 | Mechanics; smooth optics such as spheres, disks and rings | Nanobeam mechanics: about 40 times smaller error than order 2, at similar size |
| 6 | Smooth problems below about 1e-5 error | Box: 1.4e-5 with 3,561 unknowns |
| 8 | Large smooth regions, reference solutions | Box: 8.4e-7 with 3,105 unknowns |

Orders 6 and 8 do not pay off for every device. On the nanobeam, order 6 needed 2.6 times the unknowns of order 4 for a change of about 1.4e-5.

## 2. Evidence

Every number here was **measured** on one computer (Apple M4, 10 cores, 16 GB) unless it says **projected**. Section 8 describes the method. nyx has no high-order elements yet, so the high-order matrices came from NGSolve.

### 2.1 Where the time goes today

| 3D problem, order 2 | Unknowns | Assembly | Factorisation | Rest of the eigensolver |
|---|---|---|---|---|
| Elastic box | 79,343 | 0.1 s | 9.4 s | 5.5 s |
| Photonic crystal cell | 31,700 | 0.1 s | 1.9 s | 1.5 s |
| Sphere with absorbing layer | 63,692 | 0.5 s | 9.4 s | 4.2 s |

Making assembly faster would gain nothing at order 2. Fewer unknowns help both of the slow stages.

### 2.2 The same eigensolver with high-order matrices

Elastic box, 13 modes requested, 12 compared with exact frequencies. Times are nyx's own `eigs_sym`, without assembly.

| Order | Unknowns | Largest error | Eigensolver time |
|---|---|---|---|
| 2 | 72,358 | 7.2e-5 | 6.9 to 9.5 s |
| 3 | 5,265 | 3.9e-4 | 0.2 s |
| 4 | 8,409 | 1.6e-5 | 0.4 to 0.5 s |
| 6 | 3,561 | 1.4e-5 | 0.3 to 0.4 s |
| 8 | 3,105 | 8.4e-7 | 0.6 to 0.7 s |

From order 4 to 8 the factorisation takes less than 0.1 s. Most of the remaining time is probably the solves and matrix products (about 200 in the order 2 runs), so phase 0 also looks at the number of iterations.

### 2.3 A real device: the nanobeam mirror cell of Chan et al. (2012)

Mechanics at Γ, compared with order 6 (54,038 unknowns):

| Order | Unknowns | Error, breathing mode (6.07 GHz) | Error, next mode (6.87 GHz) |
|---|---|---|---|
| 2 | 8,459 | 3.1e-5 | 1.7e-3 |
| 2 | 17,252 | 2.0e-5 | 1.1e-3 |
| 3 | 7,349 | 7.4e-6 | 3.1e-4 |
| 4 | 16,761 | 5.8e-7 | 2.5e-5 |
| 4 | 20,613 | 3.5e-7 | 1.4e-5 |

Order 2 is already good for the breathing mode. High order matters when every mode in a window has to be right.

Optics, edges of the gap at X, compared with order 4 (71,650 unknowns):

| Order | Unknowns | Larger of the two errors |
|---|---|---|
| 2 | 15,867 | 4.0e-4 |
| 2 | 38,070 | 1.3e-4 |
| 3 | 35,496 | 9e-6 |

The optical reference is itself only trustworthy to about 1e-5, so the true order 3 error could be up to about 2e-5.

### 2.4 Curved walls: geometry limits the result

Empty metal sphere, compared with the exact resonance:

| Field order | Geometry order | Unknowns | Error |
|---|---|---|---|
| 2 | 2 | 10,268 | 6.6e-5 |
| 4 | 2 | 9,720 | 1.5e-4 |
| 4 | 4 | 9,720 | 3.7e-7 |
| 6 | 2 | 11,472 | 6.7e-4 |
| 6 | 6 | 11,472 | 5.6e-8 |

nyx has quadratic geometry only (`CurvedTet`, `CellMesh::edge_nodes`).

### 2.5 Sharp dielectric edges: order alone does not help

Dielectric block (ε = 12.1) in a metal box, lowest resonance. Extrapolation puts the true value between 1.4896 and 1.4898, so the errors are estimates.

| Order | Element size at the edges | Unknowns | Resonance | Estimated error |
|---|---|---|---|---|
| 2 | 0.05 | 49,268 | 1.48817 | 1.0e-3 to 1.1e-3 |
| 3 | 0.1 | 54,030 | 1.48865 | 6e-4 to 8e-4 |
| 4 | 0.2 | 44,216 | 1.48826 | 9e-4 to 1.0e-3 |
| 4 | 0.1 | 119,204 | 1.48921 | 3e-4 to 4e-4 |

At equal size, order 4 is no better than order 2, and order 3 is only slightly better. Theory says that raising the order *and* grading the mesh geometrically towards corners converges exponentially ([Costabel, Dauge and Schwab](https://costabel.perso.math.cnrs.fr/publis/CoDaSchwab04.pdf), proved in 2D for nodal elements). My attempt to test this in 3D failed, so for nyx it is **untested**.

### 2.6 Other findings

| Finding | Measured | Where |
|---|---|---|
| Any positive search frequency skips Cholesky, even below the first mode | Box: 15 s in all with a 3 GHz search frequency, 10 s with 0 | `eigs_sym`, `definiteness(sigma <= 0.0)` |
| `LBLᵀ`, used for optical cavities, always runs on one thread | 4 threads: 1.2 to 1.6 times faster factorisation, 1.1 to 1.3 times faster solve | `par_for_factor_lblt` |
| nyx's nested dissection is worse than AMD on real element matrices | 3 to 7 times more factor entries (34,728 unknowns: 93 million against 31 million) | `ordering.rs` |
| Triangular solves of real problems use one thread | 72,358 unknowns, per vector: 15 ms in blocks of 8 as today, 12 ms with 4 threads, 6.5 ms with 4 threads and blocks of 32 | `opts_of`, `par_solve_min_n: 0` |

The comment on `par_for_factor_lblt` reports that one thread was 5 to 41 times *faster* on another computer, so that change needs measurements on several systems. The nested dissection result does no harm today, because `FillOrdering::Auto` compares both and keeps the smaller.

## 3. Targets

| Case | Today, best setting | Target | After phase |
|---|---|---|---|
| Elastic box, 12 modes, error ≤ 2.5e-5 | about 10 s | ≤ 0.8 s with assembly | 3 |
| Nanobeam mechanics, error ≤ 3e-5 | order 2 still at 1.1e-3 with 17,252 unknowns (worst mode compared) | ≤ 1.5 s per wave vector | 3 |
| Nanobeam optics, error ≤ 2e-5 | order 2 still at 1.3e-4 with 38,070 unknowns | ≤ 8 s | 4 |
| Metal sphere, error ≤ 1e-6 | order 2 still at 6.6e-5 with 10,268 unknowns | ≤ 1 s | 4 |
| Sharp dielectric block, error ≤ 1e-4 | not reached with 49,000 unknowns | ≤ 50,000 unknowns | 5 |
| Every order 1 and 2 golden file | passes | passes, unchanged | always |

All targets are **projected**. Phase 0 turns them into an automatic benchmark.

## 4. Phases

```mermaid
flowchart LR
  P0["0. Benchmark and quick wins"] --> P1["1. Element core, any order"]
  P1 --> P2["2. Curved geometry, any order"]
  P1 --> P3["3. Mechanics: 4, 6, 8"]
  P2 --> P3
  P2 --> P4["4. Optics: 3, 4, 6, 8"]
  P1 --> P4
  P4 --> P5["5. Edge grading"]
  P3 --> P6["6. Large problems"]
  P4 --> P6
  P5 --> P7["7. All studies, automatic order"]
  P6 --> P7
```

Each phase ends at a gate. If the gate fails, stop and revise the plan instead of starting the next phase.

### Phase 0: benchmark and quick wins

| Pull request | Change | Main files |
|---|---|---|
| 0.1 | `bench3d`: the five cases of section 3, reporting unknowns, error, time per stage and peak memory as JSON | `crates/nyx-engine/examples` |
| 0.2 | Try Cholesky first when the search frequency may lie below the spectrum; fall back to `LBLᵀ` if it fails | `linalg/driver/eigs.rs`, `linalg/direct.rs` |
| 0.3 | `LBLᵀ` on up to 4 threads above a size threshold. Also check the default thread count: nyx used 3 threads on this 10-core Mac, fewer than the 4 in my test | `linalg/direct.rs`, `calibrate.rs` |
| 0.4 | Spread real triangular solves over threads, as complex ones already are; test wider blocks, and a larger basis to cut the roughly 200 solves for 13 modes | `linalg/driver/eigs.rs`, `linalg/eps` |
| 0.5 | Correct the nested dissection comments | `linalg/ordering.rs` |
| 0.6 | Find out why Cholesky took about 4 s inside nyx (79,343 unknowns) but under 2 s in a separate test (72,358 unknowns) | `linalg/direct.rs` |

- **Gate:** the box takes at most 7 s with a 3 GHz search frequency, and no benchmark case gets slower on macOS, Linux or Windows.
- **Stop:** drop 0.3 if it is slower on any of the three systems at the chosen threshold. Results must keep both tiers of decision 0011.

### Phase 1: one element core for any order

Add `femcore::hp`, a single module with:

- **Shape functions:** hierarchical H¹ and H(curl) families for triangle, quadrilateral, tetrahedron, prism and hexahedron, following [Fuentes, Keith, Demkowicz and Nagaraj](https://arxiv.org/abs/1504.03025). That construction covers mixed meshes, builds in the orientation of edges and faces, and allows a different order on each edge, face and cell. Phase 5 can use that last property.
- **Numbering:** `HpDofMap`, with unknowns on vertices, edges, faces and cells, ordered by the vertex keys that periodic walls already use.
- **The gradient map** from H¹ of order p into H(curl) of order p. Cavity solves need it to remove static modes.
- **Quadrature** of any degree on all five shapes.
- **Assembly:** precomputed reference matrices for straight cells; batched dense products for curved ones. Assembly was free at order 2, but will not be at order 6.

| Order | Unknowns per tetrahedron, mechanics | Unknowns per tetrahedron, optics |
|---|---|---|
| 2 | 30 | 20 |
| 3 | 60 | 45 |
| 4 | 105 | 84 |
| 6 | 252 | 216 |
| 8 | 495 | 440 |

Build it on `MixedDiscretisation` only, since that also covers pure tetrahedral meshes. Leave `basis3_keyed`, `shape` and the order 2 code alone.

| Pull request | Change |
|---|---|
| 1.1 | Quadrature and H¹ functions |
| 1.2 | H(curl) functions and the gradient map |
| 1.3 | Numbering, periodic relations and Dirichlet conditions |
| 1.4 | Assembly for straight and curved cells |

- **Tests:** functions match across every shared face for all vertex orders; curl of gradient is zero to rounding; polynomials up to order p are reproduced; manufactured solutions converge at the expected rate for orders 1 to 8.
- **Gate:** at orders 1 and 2 the new core gives the same eigenvalues as the present code to 1e-9, where both use the same space. (Order 2 mechanics on prisms and hexahedra uses a reduced space, so compare those with `Order2Tensor`.) Assembly at order 4 takes less time than the eigensolver.
- **Stop:** if order 8 loses more than three digits to rounding, choose better-conditioned functions before going on.

### Phase 2: curved geometry above order 2

- Let `CellMesh` carry geometry nodes of any order on edges, faces and cells. This changes `mesh_cells.v1.json`, so it needs a new contract version. Old files must still load.
- Place the nodes with the existing surface projection (`curve3.rs`, `curve2.rs`), and blend them into the cell interior.
- Check that every curved cell has a positive Jacobian. If one does not, lower its geometry order, then refine it, and say so in the mesh report.
- Do swept prisms first. Their curved walls come straight from exact 2D outlines, so this is the easiest and most useful case.
- Default rule: geometry order equals field order.

| Pull request | Change |
|---|---|
| 2.1 | Geometry nodes in the mesh and its contract |
| 2.2 | Swept prisms and hexahedra |
| 2.3 | Tetrahedra from the 3D meshers |
| 2.4 | Validity check and mesh report |

- **Gate:** the volume of a sphere and of a drilled slab converges at the expected rate for geometry orders 2 to 6, with no inverted cell in any bundled example.
- **Stop:** if tetrahedra keep inverting, ship swept meshes first and keep quadratic tetrahedra with a warning.

### Phase 3: mechanics at order 4, then 6 and 8

- `sms` eigenfrequency on the new core: anisotropic stiffness, symmetry walls, Bloch walls, inactive regions.
- Allow orders above 2 for this study only. Every other study keeps refusing them with a clear message.
- Coarsen the mesh as the order rises. Order 4 on an order 2 mesh is only slower. Start from a fixed value of order × wavelength / element size, with at least one curved cell per 45° of arc.
- Keep the high-order coefficients in the result. Pictures may use a coarser sample, but coupling integrals may not.

| Pull request | Change |
|---|---|
| 3.1 | Order 3 and 4 eigenfrequency |
| 3.2 | Mesh size rule and `set_mesh` help |
| 3.3 | Results file, probes and plots |
| 3.4 | Orders 6 and 8 |

- **Gate:** the two mechanics targets of section 3.
- **Stop:** offer orders 6 and 8 only if each beats the order below it, at equal error, on at least one benchmark case.

### Phase 4: optics at order 3 and 4, then 6 and 8

- `ems` cavity on the new core, in this order: metal and magnetic walls, Bloch walls, absorbing layers, then ports and thin sheets.
- Remove static modes with the gradient map of the same order. Using the order 2 one would leave false modes behind.
- Use more quadrature points in absorbing layers, where the coefficients vary inside a cell.
- Compute mode volume, energy shares and Q from the full coefficients.

| Pull request | Change |
|---|---|
| 4.1 | Closed cavities, static modes |
| 4.2 | Bloch walls |
| 4.3 | Absorbing layers and Q |
| 4.4 | Derived quantities, optomechanical coupling |
| 4.5 | Orders 6 and 8 |

- **Gate:** the optics and metal sphere targets; the dielectric sphere's Q within 0.2 % of the exact 4,668.6; no false modes in any benchmark case.
- **Stop:** if false modes appear, fix the gradient map before adding features.

### Phase 5: grading towards sharp edges

- On swept meshes, shrink cells geometrically towards corners of the 2D outline and towards the top and bottom faces of each layer.
- Use low order in the smallest cells and high order in the large smooth ones. The element core already allows this.
- Offer it as one switch in `set_mesh`, off at first.

- **First step:** compute a reference value for the dielectric block that is good to 1e-5, then run a small grading experiment. The gain is untested, and today's reference is too rough to check the target.
- **Gate:** the sharp dielectric block target.
- **Stop:** if grading does not cut the unknowns by at least 3 times at 1e-3 error, keep order 3 with ordinary local refinement for such devices.

### Phase 6: large problems

| Pull request | Change | Why |
|---|---|---|
| 6.1 | Eliminate cell unknowns before factorisation, for order 5 and up | Factor size fell 1.4 times at order 6 and 1.7 times at order 8, but not at order 4 |
| 6.2 | Multigrid over element orders on top of the present algebraic multigrid, for problems that are positive definite | Avoids factorising large models. [Palace](https://awslabs.github.io/palace/stable) uses multigrid over orders too |
| 6.3 | Matrix-free products at order 4 and up, if 6.2 needs them | High-order matrices are dense and fill memory |

Keep the direct solver for cavities with a search frequency inside the spectrum. Those systems are indefinite, and I have no evidence that an iterative method would be reliable for them.

- **Gate:** a mechanics model with one million unknowns at order 4 solves within 16 GB.
- **Stop:** skip 6.3 if assembled matrices fit.

### Phase 7: every study, and automatic order

- Move the remaining 3D studies over, one pull request each: static mechanics, driven optics, Bloch, heat and electrostatics, piezoelectric, quasinormal modes, sensitivities.
- Add `order="auto"`: solve at two orders, compare, and raise the order in smooth regions or refine near edges.
- Report the estimated error with every result.
- Only then decide whether order 2 should stay the default in 3D.

- **Gate:** on every benchmark case, `auto` meets the requested error and takes at most twice the time of the best manual setting.

## 5. Fitting in with open work

| Pull request | Overlap | What to do |
|---|---|---|
| #127, #135 | 3D meshers, periodic walls | Merge before phase 2 |
| #133 | Eigensolver basis | Merge before 0.4 |
| #136 | Nanobeam validation case | Merge before 0.1, then reuse it |
| #137 | `cavity.rs`, `mixed_ops.rs` | Merge before phase 4 |
| #138 | `direct.rs` | Merge before 0.2 and 0.3 |

## 6. Risks

| Risk | How the plan handles it |
|---|---|
| About 360 checks such as `order == 2` treat anything else as order 1 or 2, giving wrong results without an error | Studies refuse orders above 2 until they are moved and tested |
| Goldens drift | The order 1 and 2 code stays in place. No golden is regenerated |
| Two element implementations for a while | Accepted until phase 7. The new core then replaces the old one study by study, if it is as fast |
| Users raise the order and see slower solves | The mesh coarsens with the order, and the log says so |
| Memory: order 8 matrices have hundreds of entries per row | The memory estimate learns about order in phase 3; phase 6 reduces it |
| One computer produced all the numbers here | `bench3d` runs on all three systems from phase 0 |

## 7. Decisions needed

| Question | Recommendation |
|---|---|
| Does mechanics go before optics? | Yes: simpler elements, larger gain, and it proves the core |
| New core beside the old code, or replace it at once? | Beside it, so no order 2 result changes |
| May the mesh contract get a new version? | Yes, in phase 2. High order on curved devices is pointless without it |
| Is order 8 a goal in itself? | No. Ship it if it passes its gate in phases 3 and 4 |

## 8. How the numbers were measured

- **nyx stages:** `NYX_PROFILE=1 nyx --batch` on saved projects, using a release build of `main` plus open pull requests. Other programs were running, so treat time differences below 30 % as noise.
- **Order study:** NGSolve 6.2.2608. The nanobeam cell came from phofo_sim 0.4.1. The box, sphere and block meshes came from Netgen.
- **Eigensolver on high-order matrices:** stiffness and mass matrices exported from NGSolve and passed to `eigs_sym`. This leaves out assembly.
- **`LBLᵀ` threads:** a local build with only that setting changed. Frequencies agreed to about 15 digits.
- **Different order 2 elements:** NGSolve's order 2 H(curl) space in the nanobeam runs is slightly richer than nyx's. nyx's own order 2 errors may therefore be a little larger than the table shows.
- **Not measured:** high-order assembly in nyx, absorbing layers above order 2, Linux, Windows, and models above 80,000 unknowns in nyx.

### Phase 7 Gate & 3D Default Order

Measured with `target/release/examples/bench3d.exe` on Windows x86_64 (`--order auto` vs manual `2, 3, 4, 5, 6`), with unconditional non-certifying `error_budget.spatial_discretization` populated on every solve (`hp_modal_tail_estimate`, `apriori_mesh_order_estimate`, `hp_auto_two_order_comparison`, or `hp_auto_p_convergence`, leaving `validated.state == "exploratory"`):

| Case | `target_error` | Best manual (`p`, time, err) | `auto` chosen `p` | `auto` `max_rel_error` | `auto` `est_rel_error` | `auto` time | Ratio (`auto / manual`) |
|---|---|---|---|---|---|---|---|
| `elastic_box_shift0` | `2.5e-5` | `p=3`, `46.609 s`, `3.856e-8` | `3` | `3.856e-8` | `9.916e-6` | `49.257 s` | `1.06x` |
| `elastic_box_shift3ghz` | `2.5e-5` | `p=3`, `32.003 s`, `3.856e-8` | `3` | `3.856e-8` | `9.916e-6` | `33.487 s` | `1.05x` |
| `chan2012_mechanics` | `3.0e-5` | `p=4`, `0.913 s`, `3.911e-3`* | `4` | `3.911e-3`* | `1.661e-5` | `1.283 s` | `1.41x` |
| `chan2012_optics` | `2.0e-5` | `p=4`, `37.661 s`, `3.577e-3`* | `4` | `3.577e-3`* | `1.212e-5` | `45.150 s` | `1.20x` |
| `metal_sphere` | `1.0e-6` | `p=4`, `3.085 s`, `4.369e-8` | `4` | `4.369e-8` | `9.549e-7` | `4.277 s` | `1.39x` |
| `dielectric_sphere_q` | `2.0e-3` | `p=4`, `6.696 s`, `3.422e-4` | `4` | `3.422e-4` | `5.145e-4` | `9.804 s` | `1.46x` |
| `dielectric_block_graded` | `1.0e-4` | `p=4`, `5.051 s`, `1.744e-5` (`p=5`: `14.681 s`, `5.545e-5`) | `5` | `5.545e-5` | `1.074e-5` | `19.716 s` | `1.34x` vs `p=5` (`3.90x` vs `p=4` due to 4th requested mode) |
| `dielectric_block` (ungraded tet) | `1.0e-4` | `p=4` (`311k` DOFs, `26.666 s`, `3.293e-4`, ungraded limit) | `4` (cost guard) | `3.293e-4` (ungraded limit) | `1.747e-4` | `34.474 s` | `1.29x` vs `p=4` (swept `edge_grading: true` needed for `1e-4`) |

\* `chan2012_mechanics` (`[6.07e9, 6.87e9]` Hz) and `chan2012_optics` (`[174e12, 207e12]` Hz) compare against 3-significant-digit rounded literature numbers; self-convergence residuals meet `target_error` at `p=4` (`est_rel_error = 1.661e-5` and `1.212e-5`).

**3D default order decision:** Keep `order = 2` as the manual default (preserving zero regressions on all existing `order <= 2` solver paths, goldens, and `edge_grading: false` defaults) while exposing `order = "auto"` (with optional `target_error`) as the opt-in adaptive selector for 3D `hp`-capable studies.

