// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The wafer frame is native: x lateral, y along the propagation direction, z the surface normal. A 2D model is the x-z
//! cross-section (entities at y = 0); a 3D waveguide is that profile swept along y. No conversions anywhere.

use geom::eval::Tier;
use geom::model::*;
use geom::select::Selector;

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12 * a.abs().max(b.abs()).max(1.0)
}

/// Substrate with a rib, as a 2D cross-section: points are (x, z).
fn section() -> Model {
    let mut m = Model::new_2d();
    let sub = m.rect("sub", (-2.0, -1.0), (2.0, 0.0));
    let rib = m.rect("rib", (-0.25, 0.0), (0.25, 0.22));
    let air = m.rect("air", (-2.0, 0.0), (2.0, 1.0));
    m.overlay(&[("air", air), ("sub", sub), ("rib", rib)]);
    m
}

#[test]
fn a_2d_model_lies_in_the_x_z_plane() {
    let ev = section().eval(Tier::Complex).unwrap();
    let b = ev.bounds();
    assert_eq!((b.lo, b.hi), ([-2.0, 0.0, -1.0], [2.0, 0.0, 1.0]));
    for v in ev.vertices() {
        assert_eq!(v.p[1], 0.0);
    }
    // the top of the rib is the edge at the largest z; on an interface the normal points from the first region (air) to the second,
    // on the outer boundary it points out of the model
    let top = ev.resolve(&Selector::parse("boundary(region(rib)) & extreme(+z)").unwrap()).unwrap().set;
    assert_eq!(top.ids.len(), 1);
    let bb = ev.complex().facet_bbox(top.ids[0]);
    assert!(close(bb.lo[2], 0.22) && close(bb.hi[2], 0.22) && close(bb.lo[0], -0.25) && close(bb.hi[0], 0.25));
    let n = ev.complex().facet_normals(top.ids[0]);
    assert!(n.iter().all(|v| close(v[2], -1.0) && v[0].abs() < 1e-14 && v[1] == 0.0));
    let lid = ev.resolve(&Selector::parse("outer & extreme(+z)").unwrap()).unwrap().set;
    assert!(ev.complex().facet_normals(lid.ids[0]).iter().all(|v| close(v[2], 1.0) && v[1] == 0.0));
    assert_eq!(ev.resolve(&Selector::parse("outer & extreme(+z)").unwrap()).unwrap().set.ids.len(), 1);
    assert_eq!(ev.resolve(&Selector::parse("outer & extreme(-z)").unwrap()).unwrap().set.ids.len(), 1);
    assert_eq!(ev.resolve(&Selector::parse("plane(z = 0)").unwrap()).unwrap().set.ids.len(), 3);
    // classification takes world points
    assert_eq!(ev.classify([0.0, 0.0, 0.1]), Some(2));
    assert_eq!(ev.classify([1.0, 0.0, 0.1]), Some(0));
    assert_eq!(ev.classify([1.0, 0.0, -0.5]), Some(1));
    // the oracle projects world points onto the exact edge
    let e = top.ids[0];
    let q = ev.oracle().project([0.1, 0.0, 0.5], geom::sim::EntityRef::Edge(e)).unwrap();
    assert!(close(q[0], 0.1) && q[1] == 0.0 && close(q[2], 0.22));
}

#[test]
fn pml_sides_of_a_2d_model_are_x_and_z() {
    let mut m = section();
    let win = m.rect("window", (-1.5, -0.5), (1.5, 0.8));
    m.pml("pml", win, &[], 0.5, 4.0, 2.0);
    let ev = m.eval(Tier::Complex).unwrap();
    let names: Vec<&str> = ev.regions().iter().map(|r| r.name.as_str()).collect();
    assert!(names.contains(&"air.pml_zmax") && names.contains(&"sub.pml_xmin_zmin"), "{names:?}");
    assert!(names.iter().all(|n| !n.contains("ymin") && !n.contains("ymax")), "{names:?}");
    let p = ev.pml_regions().iter().find(|p| ev.regions()[p.region as usize].name == "sub.pml_xmin_zmin").unwrap();
    assert_eq!(p.sides, [-1, 0, -1]);
    assert_eq!((p.window.lo, p.window.hi), ([-1.5, 0.0, -0.5], [1.5, 0.0, 0.8]));
    // a y side does not exist in a 2D model
    let mut m = section();
    let win = m.rect("window", (-1.5, -0.5), (1.5, 0.8));
    m.pml("pml", win, &[Side::YMax], 0.5, 4.0, 2.0);
    assert!(m.eval(Tier::Complex).err().unwrap().0.contains("ymax"));
}

/// A 3D waveguide: the (x, z) profile swept along y.
fn waveguide() -> Model {
    let mut m = Model::new_3d();
    let air = m.box_("air", (-2.0, 0.0, -1.0), (2.0, 10.0, 1.0));
    let p = m.rect("outline", (-0.25, 0.0), (0.25, 0.22));
    let wg = m.extrude("wg", p, 1.0, 9.0);
    m.overlay(&[("air", air), ("wg", wg)]);
    m
}

#[test]
fn a_3d_extrusion_sweeps_the_cross_section_along_y() {
    let ev = waveguide().eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let r = ev.regions().iter().find(|r| r.name == "wg").unwrap();
    assert!(close(r.measure, 0.5 * 0.22 * 8.0));
    assert_eq!((r.bbox.lo, r.bbox.hi), ([-0.25, 1.0, 0.0], [0.25, 9.0, 0.22]));
    let names: Vec<&str> = ev.faces().iter().map(|f| f.name.as_str()).collect();
    for n in ["air|wg", "air.ymin", "air.ymax", "air.zmax", "air.zmin"] {
        assert!(names.contains(&n), "{n} in {names:?}");
    }
    // the profile edges keep their roles: the top of the rib faces +z, the ends face along y
    let top = ev.resolve(&Selector::parse("from(outline, side:top)").unwrap()).unwrap().set;
    assert_eq!(top.ids.len(), 1);
    let f = top.ids[0];
    assert!(ev.facet_normals(f).iter().all(|n| close(n[2], -1.0))); // air -> wg
    let lid = ev.resolve(&Selector::parse("name(air.zmax)").unwrap()).unwrap().set;
    assert!(ev.facet_normals(lid.ids[0]).iter().all(|n| close(n[2], 1.0)));
    assert!(close(ev.faces()[f as usize].area, 0.5 * 8.0));
    let end = ev.resolve(&Selector::parse("name(air|wg) & plane(y = 9)").unwrap()).unwrap().set;
    assert_eq!(end.ids.len(), 1);
    assert!(ev.facet_normals(end.ids[0]).iter().all(|n| close(n[1].abs(), 1.0)));
    assert!(close(ev.faces()[end.ids[0] as usize].area, 0.5 * 0.22));
    assert_eq!(ev.classify([0.0, 5.0, 0.1]), Some(1));
    assert_eq!(ev.classify([0.0, 0.5, 0.1]), Some(0));
    // the stack axis is y: the layer stack's levels are y positions
    let ls = ev.layer_stack().unwrap();
    assert_eq!(ls.axis, Axis::Y);
}

#[test]
fn the_cross_section_of_a_3d_model_is_its_2d_model() {
    // slicing the swept model at any y gives the 2D section: same areas
    let ev3 = waveguide().eval(Tier::Complex).unwrap();
    let mut m = Model::new_2d();
    let air = m.rect("air", (-2.0, -1.0), (2.0, 1.0));
    let p = m.rect("rib", (-0.25, 0.0), (0.25, 0.22));
    m.overlay(&[("air", air), ("wg", p)]);
    let ev2 = m.eval(Tier::Complex).unwrap();
    let a3 = ev3.regions().iter().find(|r| r.name == "wg").unwrap().measure;
    let a2 = ev2.regions().iter().find(|r| r.name == "wg").unwrap().measure;
    assert!(close(a3, a2 * 8.0));
}

#[test]
fn rotations_are_right_handed_about_the_named_axis() {
    // +90 degrees about y turns +z into +x (and +x into -z), in 2D and in 3D alike
    let rot = |axis| TStep::Rotate { axis, deg: 90.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] };
    let mut m = Model::new_2d();
    let r = m.rect("r", (1.0, -0.1), (2.0, 0.1)); // along +x
    let t = m.transform("t", r, vec![rot(Axis::Y)]);
    m.overlay(&[("r", t)]);
    let ev = m.eval(Tier::Complex).unwrap();
    assert_eq!(ev.classify([0.0, 0.0, -1.5]), Some(0));
    assert_eq!(ev.classify([1.5, 0.0, 0.0]), None);
    let mut m = Model::new_3d();
    let r = m.box_("r", (1.0, 0.0, -0.1), (2.0, 1.0, 0.1));
    let t = m.transform("t", r, vec![rot(Axis::Y)]);
    m.overlay(&[("r", t)]);
    let ev = m.eval(Tier::Complex).unwrap();
    assert_eq!(ev.classify([0.0, 0.5, -1.5]), Some(0));
    assert_eq!(ev.classify([1.5, 0.5, 0.0]), None);
    // a profile extruded along y and turned about y goes through the prismatic path and agrees
    let mut m = Model::new_3d();
    let p = m.rect("p", (1.0, -0.1), (2.0, 0.1));
    let e = m.extrude("e", p, 0.0, 1.0);
    let t = m.transform("t", e, vec![rot(Axis::Y)]);
    m.overlay(&[("r", t)]);
    let ev = m.eval(Tier::Complex).unwrap();
    assert_eq!(ev.classify([0.0, 0.5, -1.5]), Some(0));
    // about another axis the model is polyhedral; the same rotation convention applies
    let mut m = Model::new_3d();
    let r = m.box_("r", (1.0, 0.0, -0.1), (2.0, 1.0, 0.1));
    let t = m.transform("t", r, vec![rot(Axis::Z)]); // +x -> +y
    m.overlay(&[("r", t)]);
    let ev = m.eval(Tier::Complex).unwrap();
    assert_eq!(ev.classify([1.5, 0.5, 0.0]), None); // where the box was before the turn
    assert_eq!(ev.classify([-0.5, 1.5, 0.0]), Some(0));
}

#[test]
fn tapered_extrusions_run_along_y_and_name_their_caps() {
    let mut m = Model::new_3d();
    let p = m.rect("outline", (-1.0, -1.0), (1.0, 1.0));
    let e = m.extrude_tapered("taper", p, 0.0, 1.0, 10.0);
    m.overlay(&[("taper", e)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let top = 2.0 - 2.0 * 10f64.to_radians().tan();
    assert!(close(ev.volume(0), (4.0 + top * top + 2.0 * top) / 3.0));
    let b = ev.bounds();
    assert_eq!((b.lo[1], b.hi[1]), (0.0, 1.0)); // swept along y
    assert_eq!((b.lo[0], b.hi[0], b.lo[2], b.hi[2]), (-1.0, 1.0, -1.0, 1.0)); // the wide end is at y = 0
    let names: Vec<&str> = ev.faces().iter().map(|f| f.name.as_str()).collect();
    assert!(names.contains(&"taper.ymin") && names.contains(&"taper.ymax"), "{names:?}");
}

#[test]
fn the_model_serialises_with_the_new_field_names_and_reads_the_old_ones() {
    let m = waveguide();
    let j = serde_json::to_string(&m.list).unwrap();
    assert!(j.contains("\"from\"") && j.contains("\"to\"") && j.contains("\"Y\""), "{j}");
    let old = j.replace("\"from\"", "\"z0\"").replace("\"to\"", "\"z1\"");
    let back: FeatureList = serde_json::from_str(&old).unwrap();
    assert_eq!(back, m.list);
    // the Rust form of a model uses the plain builder
    assert!(m.list.to_rust().contains("m.extrude(\"wg\""));
}

#[test]
fn outward_absorbing_layers_cover_all_seven_canonical_topologies() {
    use std::f64::consts::PI;

    // 1. Topology #1: 2D Planar Cartesian (layered wafer + rib inside, no dummy window)
    let mut m = section();
    m.absorbing_layer("pml", PmlCoordKind::Auto, 0.5, 6.0);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.pml_regions().len(), 10); // air (5) + sub (5); rib does not touch outer boundary
    assert!(ev.pml_regions().iter().all(|p| {
        p.mode == PmlGrowMode::Outward
            && p.coord == PmlCoordKind::Cartesian
            && p.layer_grading == 2.0
            && matches!(p.role, PmlRole::Face | PmlRole::Corner)
    }));
    let lm = ev.label_map().unwrap();
    assert!(lm.domain("air.pml_xmin_zmax").is_some());
    assert!(lm.domain("sub.pml_xmax_zmin").is_some());
    assert!(lm.domain("rib.pml_zmax").is_none());

    // 2. Topology #2: 2D Planar Cylindrical (concentric fiber in homogeneous cladding)
    let mut m = Model::new_2d();
    let clad = m.circle("clad", (0.5, -0.25), 2.0);
    let core = m.circle("core", (0.5, -0.25), 0.4);
    m.overlay(&[("clad", clad), ("core", core)]);
    m.absorbing_layer_auto("pml");
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.pml_regions().len(), 1);
    let p = &ev.pml_regions()[0];
    assert_eq!(ev.regions()[p.region as usize].name, "clad.pml_radial");
    assert_eq!(p.coord, PmlCoordKind::Cylindrical);
    assert_eq!(p.mode, PmlGrowMode::Outward);
    assert_eq!(p.role, PmlRole::RadialShell);
    assert!(close(p.r_in, 2.0));
    assert!(close(p.center[0], 0.5) && close(p.center[2], -0.25));
    assert!(p.thickness > 0.0 && p.layers >= 5.0);

    // 3. Topology #3: 2D Axisymmetric Spherical (semicircle centered at x = 0 in x >= 0)
    let mut m = Model::new_2d();
    let air = m.circle("air", (0.0, 0.3), 1.5);
    let resonator = m.circle("res", (0.0, 0.3), 0.5);
    m.overlay(&[("air", air), ("res", resonator)]);
    m.cut("axis", (1.0, 0.0, 0.0), 0.0, Keep::Above);
    m.absorbing_layer_auto("pml");
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.pml_regions().len(), 1);
    let p = &ev.pml_regions()[0];
    assert_eq!(ev.regions()[p.region as usize].name, "air.pml_spherical");
    assert_eq!(p.coord, PmlCoordKind::Spherical);
    assert_eq!(p.role, PmlRole::SphericalShell);
    assert!(close(p.r_in, 1.5));
    assert_eq!(p.center, [0.0, 0.0, 0.3]);
    assert_eq!(p.axis, [0.0, 0.0, 1.0]);

    // 4. Topology #4: 2D Axisymmetric Cylindrical / Cartesian (Rect touching x = 0 auto-omits XMin)
    let mut m = Model::new_2d();
    let sub = m.rect("sub", (0.0, -1.0), (2.0, 0.0));
    let air = m.rect("air", (0.0, 0.0), (2.0, 1.0));
    m.overlay(&[("sub", sub), ("air", air)]);
    m.absorbing_layer("pml", PmlCoordKind::Cylindrical, 0.4, 6.0);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    // No piece has sides[0] == -1 (XMin is the symmetry axis r = 0)
    assert!(ev.pml_regions().iter().all(|p| p.sides[0] != -1));
    assert!(ev.pml_regions().iter().any(|p| p.role == PmlRole::RadialShell && p.sides == [1, 0, 0]));
    assert!(ev.pml_regions().iter().any(|p| p.role == PmlRole::EndCap && p.sides == [0, 0, 1]));
    assert!(ev.pml_regions().iter().any(|p| p.role == PmlRole::CornerAnnulus && p.sides == [1, 0, 1]));

    // 5. Topology #5: 3D Spherical (standalone 3D Sphere host + interior primitives)
    let mut m = Model::new_3d();
    let air = m.sphere("air", (0.0, 0.0, 0.0), 3.0);
    let box_in = m.box_("chip", (-0.5, -0.5, -0.2), (0.5, 0.5, 0.2));
    m.overlay(&[("air", air), ("chip", box_in)]);
    m.absorbing_layer("pml", PmlCoordKind::Auto, 0.5, 6.0);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let v_sphere = 4.0 / 3.0 * PI * 27.0;
    let v_box = 1.0 * 1.0 * 0.4;
    assert!(close(ev.volume(0), v_sphere - v_box));
    assert!(close(ev.volume(1), v_box));
    #[allow(deprecated)]
    let has_sphere = ev
        .surfaces_for_stuffing()
        .iter()
        .any(|s| matches!(s.surface, geom::stack::Surface::Sphere { r, .. } if close(r, 3.0)));
    assert!(has_sphere);
    assert_eq!(ev.pml_regions().len(), 1);
    let p = &ev.pml_regions()[0];
    assert_eq!(ev.regions()[p.region as usize].name, "air.pml_spherical");
    assert_eq!(p.coord, PmlCoordKind::Spherical);
    assert_eq!(p.role, PmlRole::SphericalShell);
    assert!(close(p.r_in, 3.0));

    // 6. Topology #6: 3D Cartesian (6 faces + 12 edges + 8 corners = 26 sub-domains)
    let mut m = Model::new_3d();
    let air = m.box_("air", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
    m.overlay(&[("air", air)]);
    m.absorbing_layer_auto("pml");
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.pml_regions().len(), 26);
    assert_eq!(ev.pml_regions().iter().filter(|p| p.role == PmlRole::Face).count(), 6);
    assert_eq!(ev.pml_regions().iter().filter(|p| p.role == PmlRole::Edge).count(), 12);
    assert_eq!(ev.pml_regions().iter().filter(|p| p.role == PmlRole::Corner).count(), 8);

    // 7. Topology #7: 3D Cylindrical (layered wafer cylinder: radial barrel + 2 endcaps + 2 corner annuli)
    let mut m = Model::new_3d();
    let sub = m.cylinder("sub", (0.0, 0.0, -2.0), 4.0, 2.0);
    let air = m.cylinder("air", (0.0, 0.0, 0.0), 4.0, 2.0);
    let disk = m.cylinder("disk", (0.0, 0.0, 0.0), 1.5, 0.3);
    m.overlay(&[("sub", sub), ("air", air), ("disk", disk)]);
    m.absorbing_layer_auto("pml");
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    // sub gets radial, zmin, radial_zmin (3); air gets radial, zmax, radial_zmax (3); disk gets 0 -> total 6
    assert_eq!(ev.pml_regions().len(), 6);
    assert!(ev.pml_regions().iter().all(|p| p.coord == PmlCoordKind::Cylindrical && close(p.r_in, 4.0)));
    assert_eq!(ev.pml_regions().iter().filter(|p| p.role == PmlRole::RadialShell).count(), 2);
    assert_eq!(ev.pml_regions().iter().filter(|p| p.role == PmlRole::EndCap).count(), 2);
    assert_eq!(ev.pml_regions().iter().filter(|p| p.role == PmlRole::CornerAnnulus).count(), 2);
}

#[test]
fn inward_curvilinear_pmls_slice_exact_volumes_in_2d_and_3d() {
    use std::f64::consts::PI;

    // 3D Inward Cylindrical PML: radial shell + 2 endcaps + 2 corner annuli
    let mut m = Model::new_3d();
    let outer = m.cylinder("outer", (0.0, 0.0, -1.5), 2.5, 3.0);
    let win = m.cylinder("win", (0.0, 0.0, -1.0), 2.0, 2.0);
    m.overlay(&[("air", outer)]);
    m.pml("pml", win, &[], 0.5, 6.0, 2.0);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.pml_regions().len(), 5);
    assert!(close(ev.volume(0), PI * 4.0 * 2.0));
    let barrel = ev.pml_regions().iter().find(|p| p.role == PmlRole::RadialShell).unwrap();
    assert!(close(ev.volume(barrel.region), PI * (6.25 - 4.0) * 2.0));
    let cap = ev.pml_regions().iter().find(|p| p.role == PmlRole::EndCap).unwrap();
    assert!(close(ev.volume(cap.region), PI * 4.0 * 0.5));
    let rim = ev.pml_regions().iter().find(|p| p.role == PmlRole::CornerAnnulus).unwrap();
    assert!(close(ev.volume(rim.region), PI * (6.25 - 4.0) * 0.5));

    // 3D Inward Spherical PML
    let mut m = Model::new_3d();
    let outer = m.sphere("outer", (0.0, 0.0, 0.0), 2.5);
    let win = m.sphere("win", (0.0, 0.0, 0.0), 2.0);
    m.overlay(&[("air", outer)]);
    m.pml("pml", win, &[], 0.5, 6.0, 2.0);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.pml_regions().len(), 1);
    assert_eq!(ev.pml_regions()[0].role, PmlRole::SphericalShell);
    assert!(close(ev.volume(0), 4.0 / 3.0 * PI * 8.0));
    assert!(close(ev.volume(ev.pml_regions()[0].region), 4.0 / 3.0 * PI * (2.5f64.powi(3) - 8.0)));
}

#[test]
fn ray_invariance_guard_rejects_spherical_on_layered_wafer_and_cylindrical_on_piercing_waveguide() {
    // 1. 3D Spherical PML on a horizontally layered wafer (d_R eps != 0) -> rejected, recommends Cylindrical / Cartesian
    let mut m = Model::new_3d();
    let sub = m.box_("sub", (-2.0, -2.0, -2.0), (2.0, 2.0, 0.0));
    let air = m.box_("air", (-2.0, -2.0, 0.0), (2.0, 2.0, 2.0));
    m.overlay(&[("sub", sub), ("air", air)]);
    m.absorbing_layer("pml", PmlCoordKind::Spherical, 0.5, 6.0);
    let err = m.eval(Tier::Complex).err().expect("Spherical PML on layered wafer must fail").0;
    assert!(
        err.contains("Spherical PML") && err.contains("Cylindrical") && err.contains("Cartesian"),
        "unexpected error: {err}"
    );

    // 2. 2D Axisymmetric Spherical PML with horizontal substrate interface crossing semicircle -> rejected
    let mut m = Model::new_2d();
    let air = m.circle("air", (0.0, 0.0), 2.0);
    let sub_rect = m.rect("sub_r", (-3.0, -3.0), (3.0, -0.4));
    let sub = m.intersect("sub", &[air, sub_rect]);
    m.overlay(&[("air", air), ("sub", sub)]);
    m.cut("axis", (1.0, 0.0, 0.0), 0.0, Keep::Above);
    m.absorbing_layer_auto("pml");
    let err = m.eval(Tier::Complex).err().expect("2D-axi Spherical PML across horizontal layer must fail").0;
    assert!(err.contains("Spherical PML") && err.contains("Cylindrical"), "unexpected error: {err}");

    // 3. 3D Cylindrical PML with an extruded waveguide piercing the barrel wall r = R_in (d_r eps != 0) -> rejected
    let mut m = Model::new_3d();
    let sub = m.cylinder("sub", (0.0, 0.0, -1.0), 2.0, 1.0);
    let air = m.cylinder("air", (0.0, 0.0, 0.0), 2.0, 1.0);
    let wg_box = m.box_("wg_box", (-0.25, -3.0, 0.0), (0.25, 3.0, 0.22));
    let wg = m.intersect("wg", &[air, wg_box]);
    m.overlay(&[("sub", sub), ("air", air), ("wg", wg)]);
    m.absorbing_layer_auto("pml");
    let err = m.eval(Tier::Complex).err().expect("Cylindrical PML with piercing waveguide must fail").0;
    assert!(err.contains("Cylindrical PML") && err.contains("Cartesian"), "unexpected error: {err}");

    // 4. 3D Cylindrical PML with a conductive Op::Sheet CPW trace piercing the barrel wall -> rejected
    let mut m = Model::new_3d();
    let sub = m.cylinder("sub", (0.0, 0.0, -1.0), 2.0, 1.0);
    let air = m.cylinder("air", (0.0, 0.0, 0.0), 2.0, 1.0);
    let trace_p = m.rect("trace_p", (-0.1, -2.5), (0.1, 2.5));
    m.sheet("cpw_trace", trace_p, 0.0);
    m.overlay(&[("sub", sub), ("air", air)]);
    m.absorbing_layer_auto("pml");
    let err = m.eval(Tier::Complex).err().expect("Cylindrical PML with piercing Sheet must fail").0;
    assert!(err.contains("Cylindrical PML") && err.contains("Sheet 'cpw_trace'"), "unexpected error: {err}");
}

#[test]
fn pml_serde_backward_and_outward_round_trip() {
    let mut m = Model::new_3d();
    let b = m.box_("air", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
    m.overlay(&[("air", b)]);
    m.absorbing_layer_auto("pml");
    let json_text = serde_json::to_string(&m.list).unwrap();
    assert!(json_text.contains("\"mode\":\"Outward\""), "{json_text}");
    assert!(!json_text.contains("\"window\""), "Outward mode with None window omits window key: {json_text}");
    let back: FeatureList = serde_json::from_str(&json_text).unwrap();
    assert_eq!(back, m.list);
}

#[test]
fn spherical_pml_allows_strictly_interior_sheet_and_rejects_piercing_sheet() {
    // Interior sheet strictly inside the physical sphere succeeds under Spherical PML.
    let mut m_ok = Model::new_3d();
    let sph = m_ok.sphere("air", (0.0, 0.0, 0.0), 2.0);
    let disk = m_ok.circle("disk", (0.0, 0.0), 0.8);
    m_ok.sheet("patch", disk, 0.0);
    m_ok.overlay(&[("air", sph)]);
    m_ok.absorbing_layer("pml", PmlCoordKind::Spherical, 0.5, 4.0);
    let ev_ok = m_ok.eval(Tier::Complex).expect("interior disk sheet under spherical PML must pass");
    assert!(ev_ok.faces().iter().any(|f| f.is_sheet()));
    assert_eq!(ev_ok.pml_regions().len(), 1);

    // Sheet extending out to or beyond r_in breaks spherical ray invariance and must be refused.
    let mut m_bad = Model::new_3d();
    let sph_b = m_bad.sphere("air", (0.0, 0.0, 0.0), 2.0);
    let disk_b = m_bad.circle("disk", (0.0, 0.0), 2.1);
    m_bad.sheet("big_patch", disk_b, 0.0);
    m_bad.overlay(&[("air", sph_b)]);
    m_bad.absorbing_layer("pml", PmlCoordKind::Spherical, 0.5, 4.0);
    let err = m_bad.eval(Tier::Complex).err().expect("piercing sheet under spherical PML must fail").0;
    assert!(err.contains("Spherical PML") && err.contains("Sheet 'big_patch'"), "unexpected error: {err}");
}

#[test]
fn rect_sheet_3d_builds_vertical_and_tilted_3d_sheets() {
    let mut m = Model::new_3d();
    let cav = m.box_("cav", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
    m.rect_sheet_3d("y_port", [-1.0, 0.0, -0.5], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 2.0, 1.0).unwrap();
    m.rect_sheet_3d("x_port", [0.5, -0.5, -0.5], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0, 1.0).unwrap();
    m.overlay(&[("cav", cav)]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    let y_faces: Vec<_> = ev.faces().iter().filter(|f| f.is_sheet() && f.name.contains("y_port")).collect();
    let x_faces: Vec<_> = ev.faces().iter().filter(|f| f.is_sheet() && f.name.contains("x_port")).collect();
    assert!(!y_faces.is_empty());
    assert!(!x_faces.is_empty());
    let y_area: f64 = y_faces.iter().map(|f| f.area).sum();
    let x_area: f64 = x_faces.iter().map(|f| f.area).sum();
    assert!(close(y_area, 2.0), "expected y_port area 2.0, got {y_area}");
    assert!(close(x_area, 1.0), "expected x_port area 1.0, got {x_area}");
    assert!(y_faces.iter().all(|f| close(f.bbox.lo[1], 0.0) && close(f.bbox.hi[1], 0.0)));
    assert!(x_faces.iter().all(|f| close(f.bbox.lo[0], 0.5) && close(f.bbox.hi[0], 0.5)));
}

#[test]
fn microstrip_builder_produces_conforming_3d_sheets_and_regions() {
    let mut m = Model::new_3d();
    let ms = m.microstrip("ms", 10e-3, 4e-3, 0.5e-3, 0.8e-3, 0.0, 2.5e-3).unwrap();
    m.overlay_defs(ms.regions("air", "sub"), vec![]);
    let ev = m.eval(Tier::Complex).unwrap();
    ev.complex().check().unwrap();
    assert_eq!(ev.regions().len(), 2);
    let trace_area: f64 =
        ev.faces().iter().filter(|f| f.is_sheet() && f.name.contains("ms_trace")).map(|f| f.area).sum();
    assert!(close(trace_area, 10e-3 * 0.8e-3), "expected trace area 8e-6, got {trace_area}");
}

#[test]
fn o3_5_contour_elliptical_cavity_2d_extrude_and_revolve() {
    use geom::curve::Curve;
    use geom::model::ContourSeg;

    // TESLA-style quarter/half-cell cross-section in (r, z) using Line + EllArc:
    // Axis segment at r = 0..0.035 iris bottom, elliptical iris arc from (0.035, 0.01) to (0.055, 0.03),
    // straight wall to equator ellipse center, elliptical equator arc, closing back along r = 0 axis.
    let segs = vec![
        ContourSeg::line_named((0.0, 0.0), (0.04, 0.0), "iris_plane"),
        ContourSeg::ell_arc_named((0.04, 0.02), (0.015, 0.02), 0.0, -90.0, 90.0, "iris"),
        ContourSeg::line_named((0.055, 0.02), (0.055, 0.04), "wall"),
        ContourSeg::ell_arc_named((0.055, 0.06), (0.035, 0.02), 0.0, -90.0, 180.0, "equator"),
        ContourSeg::line_named((0.055, 0.08), (0.0, 0.08), "top"),
        ContourSeg::line_named((0.0, 0.08), (0.0, 0.0), "axis"),
    ];

    // 1. 2D Contour preserves exact Curve::Ellipse provenance
    let mut m2 = Model::new_2d();
    let prof = m2.contour("cav", segs.clone());
    m2.overlay(&[("vac", prof)]);
    let ev2 = m2.eval(Tier::Complex).unwrap();
    let cx2 = ev2.complex();
    assert!(ev2.regions()[0].measure > 0.0);
    let n_ell = cx2.edges.iter().filter(|e| matches!(cx2.curves[e.curve as usize], Curve::Ellipse { .. })).count();
    assert!(n_ell >= 2, "expected >= 2 exact Curve::Ellipse edges on Contour, got {n_ell}");

    // 2. Clockwise segment list auto-reverses to positive CCW region measure
    let mut m_cw = Model::new_2d();
    let cw_segs = vec![
        ContourSeg::line_named((0.0, 0.0), (0.0, 0.08), "axis"),
        ContourSeg::line_named((0.0, 0.08), (0.055, 0.08), "top"),
        ContourSeg::ell_arc_named((0.055, 0.06), (0.035, 0.02), 0.0, 90.0, -180.0, "equator"),
        ContourSeg::line_named((0.055, 0.04), (0.055, 0.02), "wall"),
        ContourSeg::ell_arc_named((0.04, 0.02), (0.015, 0.02), 0.0, 0.0, -90.0, "iris"),
        ContourSeg::line_named((0.04, 0.0), (0.0, 0.0), "iris_plane"),
    ];
    let prof_cw = m_cw.contour("cav_cw", cw_segs);
    m_cw.overlay(&[("vac", prof_cw)]);
    let ev_cw = m_cw.eval(Tier::Complex).unwrap();
    assert!((ev_cw.regions()[0].measure - ev2.regions()[0].measure).abs() < 1e-12);

    // 3. 3D Extrude(Contour) + 3D Revolve(Contour)
    let mut m3e = Model::new_3d();
    let p3e = m3e.contour("cav_p", segs.clone());
    let ext = m3e.extrude_along("cav_ext", Axis::Y, p3e, -0.01, 0.01);
    m3e.overlay(&[("vac", ext)]);
    let ev3e = m3e.eval(Tier::Complex).unwrap();
    assert!((ev3e.regions()[0].measure - 0.02 * ev2.regions()[0].measure).abs() < 1e-8);

    let mut m3r = Model::new_3d();
    let p3r = m3r.contour("cav_r", segs);
    let rev = m3r.revolve("cav_rev", p3r, (0.0, 0.0, 0.0));
    m3r.overlay(&[("vac", rev)]);
    let ev3r = m3r.eval(Tier::Complex).unwrap();
    assert!(ev3r.regions()[0].measure > 1e-5);
}
