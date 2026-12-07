# Geometry Selectors (`crates/geom/src/select.rs`)

Selectors resolve an evaluated geometry in the wafer frame (`x` lateral, `+y` propagation, `z` normal; in `dim = 2`, the `(x, z)` cross-section has `y = 0`) into a typed set of regions, facets (edges in 2D, faces in 3D), or creases. Use them anywhere a command asks for a selector (`add_condition`, `set_condition`, `add_size`, `add_periodic`, `add_tag`, `add_overlay` `pins`).

## Operators & Grouping

| Syntax | Meaning | Example |
|---|---|---|
| `a \| b` | Set union | `name(core.top) \| name(core.left)` |
| `a & b` | Set intersection | `outer & plane(x = 0)` |
| `a - b` | Set difference (`a` without `b`) | `outer - plane(y = 0)` |
| `!a` | Set complement | `!(plane(y = 0) \| plane(y = L))` |
| `(expr)` | Parenthesized grouping | `outer & !(plane(x = 0) \| plane(x = a))` |

## Atoms

| Term | Entity kind | Meaning |
|---|---|---|
| `outer` | Facets | Exterior boundaries bordering void (`name` not needed, no `()`) |
| `region(name)` | Regions | Domain volume/area named `name` in `add_overlay` |
| `boundary(sel)` | Facets | Boundaries of the region set `sel` (e.g. `boundary(region(Core))`) |
| `name(n)` | Facets | Facet or group named `n` (e.g. `name(cell.left)`, `name(box.bottom)`) |
| `<feat>:edge` | Edges/Vertices | Rim of a `Sheet` or feature (e.g. `pad1:edge`) |
| `tag(t)` | Matches tag | Entities tagged by `add_tag` or `Cut` (`tag(symmetry)`) |
| `interface(a, b)` | Facets | Interface between regions `a` and `b` (`interface(Si, *)` matches any neighbour) |
| `adjacent(sel)` | Facets | Facets bordering `sel` |
| `creases(sel)` / `edges(sel)` | Edges | Sharp crease edges within facet set `sel` |
| `from(feat, role)` | Facets | Facets from feature `feat` carrying `role` (e.g. `from(core, top)`) |
| `plane(axis = v [, tol])` | Facets | Facets lying on coordinate plane `x`, `y`, or `z = v` (`v` can be a parameter expression) |
| `plane([nx, ny, nz], d [, tol])` | Facets | Facets on general plane `n . p = d` |
| `normal(+x \| -z \| [nx, ny, nz] [, tol_deg])` | Facets | Facets whose outward normal points along direction |
| `extreme(+x \| -z)` | Subset | Entities in the preceding intersected set farthest along `±axis` (e.g. `boundary(region(Si)) & extreme(+z)`) |
| `in_box([x0, y0, z0], [x1, y1, z1] [, within \| touching])` or `in_box([x0, z0], [x1, z1] [, within \| touching])` | Entities | Entities inside (`within`, default) or intersecting (`touching`) the 3D box or 2D `(x, z)` rectangle |
| `kind(plane \| cylinder \| elliptic_cylinder \| cone \| sphere \| torus \| line \| circle \| ellipse)` | Facets | Surface or curve analytic kind |
| `radius(r [, tol])` | Facets | Cylindrical/spherical/circular facets of radius `r` |
| `area(< \| <= \| > \| >= val)` | Facets | Facets matching area (3D) or length (2D) comparison |
| `id(n)` | Entities | Low-level integer label `n` |

## Notes

- **Common mistake (`P3-3`):** Named selectors require `name(...)`: write `name(cell.left)`, not bare `cell.left` inside selector expressions (though `add_condition(on="box.bottom")` also accepts a plain boundary name directly when no operator is used).
- **Overlay input names (`P4-3`):** Outer rectangles retain their input feature edge name (e.g. `box.bottom`, `clad.top`); call `geometry_names()` to list all valid region and boundary names.
- **Swept 2D cross-sections (`P5-1`):** `set_mesh(sweep=[...], sweep_axis="Y")` adds swept end-cap boundaries `ymin` / `ymax` (`xmin` / `xmax` for `X`, `zmin` / `zmax` for `Z`), also listed in `geometry_names()`.
- **Condition validation (`GEN-3`):** `add_condition` and `set_condition` validate `on` immediately against the evaluated model and suggest closest valid names on typos.
- **2D `in_box` vectors:** In `dim = 2` (`(x, z)` cross-sections), `in_box` accepts either 2D `[x0, z0], [x1, z1]` or 3D `[x0, 0, z0], [x1, 0, z1]` bounds.
- **`add_contour` segment roles:** Naming `role` on a segment (`Line`, `Arc`, `EllArc`) in `add_contour` exposes `<contour>.<role>` boundary names directly (select via `name(<contour>.<role>)` or bare `<contour>.<role>`).
- **Local `add_size` bounding boxes:** `add_size` accepts `box: [[x0, y0, z0], [x1, y1, z1]]` (use `y = 0` in 2D) to restrict local element sizing inside a bounding box without partitioning geometry regions.
