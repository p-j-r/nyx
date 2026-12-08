// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! `FeatureList::to_rust`: prints the builder calls that recreate a list (the "Copy as Rust" of the GUI). One statement per feature,
//! `let fN = m.method(...)` where `N` is the feature id; operations without a builder shorthand fall back to `m.push(name, Op::...)`
//! in `Debug` form. Ids are assumed to be 1..n in order (as the builder assigns them).

use crate::expr::Expr;
use crate::model::*;

fn e(x: &Expr) -> String {
    match x {
        Expr::Num(v) => format!("{v:?}"),
        Expr::Text(s) => format!("{s:?}"),
    }
}
fn ex(x: &Expr) -> String {
    format!("Expr::from({})", e(x))
}
fn t2(v: &[Expr; 2]) -> String {
    format!("({}, {})", e(&v[0]), e(&v[1]))
}
fn t3(v: &[Expr; 3]) -> String {
    format!("({}, {}, {})", e(&v[0]), e(&v[1]), e(&v[2]))
}
fn ids(v: &[FeatureId]) -> String {
    v.iter().map(|i| format!("f{i}")).collect::<Vec<_>>().join(", ")
}
fn opt(x: &Option<Expr>) -> String {
    match x {
        Some(v) => format!("Some({})", ex(v)),
        None => "None".into(),
    }
}
fn strs(v: &[String]) -> String {
    v.iter().map(|s| format!("{s:?}")).collect::<Vec<_>>().join(", ")
}
fn contour_segs(v: &[ContourSeg]) -> String {
    let parts: Vec<String> = v
        .iter()
        .map(|s| match s {
            ContourSeg::Line { p0, p1, role: None } => format!("ContourSeg::line({}, {})", t2(p0), t2(p1)),
            ContourSeg::Line { p0, p1, role: Some(r) } => {
                format!("ContourSeg::line_named({}, {}, {r:?})", t2(p0), t2(p1))
            }
            ContourSeg::Arc { center, r, a0_deg, sweep_deg, role: None } => {
                format!("ContourSeg::arc({}, {}, {}, {})", t2(center), e(r), e(a0_deg), e(sweep_deg))
            }
            ContourSeg::Arc { center, r, a0_deg, sweep_deg, role: Some(role) } => {
                format!("ContourSeg::arc_named({}, {}, {}, {}, {role:?})", t2(center), e(r), e(a0_deg), e(sweep_deg))
            }
            ContourSeg::EllArc { center, radii, angle_deg, a0_deg, sweep_deg, role: None } => format!(
                "ContourSeg::ell_arc({}, {}, {}, {}, {})",
                t2(center),
                t2(radii),
                e(angle_deg),
                e(a0_deg),
                e(sweep_deg)
            ),
            ContourSeg::EllArc { center, radii, angle_deg, a0_deg, sweep_deg, role: Some(role) } => format!(
                "ContourSeg::ell_arc_named({}, {}, {}, {}, {}, {role:?})",
                t2(center),
                t2(radii),
                e(angle_deg),
                e(a0_deg),
                e(sweep_deg)
            ),
            ContourSeg::QuadBezier { p0, p1, p2, role: None } => {
                format!("ContourSeg::quad({}, {}, {})", t2(p0), t2(p1), t2(p2))
            }
            ContourSeg::QuadBezier { p0, p1, p2, role: Some(r) } => {
                format!("ContourSeg::quad_named({}, {}, {}, {r:?})", t2(p0), t2(p1), t2(p2))
            }
            ContourSeg::CubicBezier { p0, p1, p2, p3, role: None } => {
                format!("ContourSeg::cubic({}, {}, {}, {})", t2(p0), t2(p1), t2(p2), t2(p3))
            }
            ContourSeg::CubicBezier { p0, p1, p2, p3, role: Some(r) } => {
                format!("ContourSeg::cubic_named({}, {}, {}, {}, {r:?})", t2(p0), t2(p1), t2(p2), t2(p3))
            }
        })
        .collect();
    format!("vec![{}]", parts.join(", "))
}
fn spine_segs(v: &[SpineSeg]) -> String {
    let parts: Vec<String> = v
        .iter()
        .map(|s| match s {
            SpineSeg::Line { p0, p1 } => format!("SpineSeg::line({}, {})", t3(p0), t3(p1)),
            SpineSeg::Arc { center, start, axis, angle_deg } => {
                format!("SpineSeg::arc({}, {}, {}, {})", t3(center), t3(start), t3(axis), e(angle_deg))
            }
            SpineSeg::QuadBezier { p0, p1, p2 } => format!("SpineSeg::quad({}, {}, {})", t3(p0), t3(p1), t3(p2)),
            SpineSeg::CubicBezier { p0, p1, p2, p3 } => {
                format!("SpineSeg::cubic({}, {}, {}, {})", t3(p0), t3(p1), t3(p2), t3(p3))
            }
        })
        .collect();
    format!("vec![{}]", parts.join(", "))
}
fn loft_section(sec: &LoftSection) -> String {
    let opt3 = |o: &Option<[Expr; 3]>| match o {
        Some(v) => format!("Some([{}, {}, {}])", ex(&v[0]), ex(&v[1]), ex(&v[2])),
        None => "None".into(),
    };
    if sec.normal.is_none() && sec.up.is_none() {
        format!("LoftSection::at(f{}, {})", sec.profile, t3(&sec.origin))
    } else {
        format!(
            "LoftSection {{ profile: f{}, origin: [{}, {}, {}], normal: {}, up: {} }}",
            sec.profile,
            ex(&sec.origin[0]),
            ex(&sec.origin[1]),
            ex(&sec.origin[2]),
            opt3(&sec.normal),
            opt3(&sec.up),
        )
    }
}

pub fn to_rust(l: &FeatureList) -> String {
    let mut s = String::new();
    s.push_str(&format!("let mut m = Model::new_{}d();\n", l.dim));
    for p in &l.params {
        s.push_str(&format!("m.param({:?}, {});\n", p.name, e(&p.value)));
    }
    for f in &l.features {
        let n = format!("{:?}", f.name);
        let id = f.id;
        let naming = if let Op::Overlay { naming, .. } = &f.op { *naming } else { NameScheme::Feature };
        let call = match &f.op {
            Op::Rect { min, max } => format!("m.rect({n}, {}, {})", t2(min), t2(max)),
            Op::RoundedRect { min, max, r } => format!("m.rounded_rect({n}, {}, {}, {})", t2(min), t2(max), e(r)),
            Op::Contour { segs } => format!("m.contour({n}, {})", contour_segs(segs)),
            Op::Fillet2d { target, radius, corners } => {
                let cs: Vec<String> = corners.iter().map(|c| c.to_string()).collect();
                format!("m.fillet_2d({n}, f{target}, {}, &[{}])", e(radius), cs.join(", "))
            }
            Op::Chamfer2d { target, dist, corners } => {
                let cs: Vec<String> = corners.iter().map(|c| c.to_string()).collect();
                format!("m.chamfer_2d({n}, f{target}, {}, &[{}])", e(dist), cs.join(", "))
            }
            Op::Offset2d { target, delta, join } => {
                format!("m.offset_2d({n}, f{target}, {}, OffsetJoin::{join:?})", e(delta))
            }
            Op::Circle { center, r } => format!("m.circle({n}, {}, {})", t2(center), e(r)),
            Op::Revolve { profile, axis: Axis::Z, center, angle_deg, start_deg }
                if *angle_deg == Expr::Num(360.0) && *start_deg == Expr::Num(0.0) =>
            {
                format!("m.revolve({n}, f{profile}, {})", t3(center))
            }
            Op::Revolve { profile, axis, center, angle_deg, start_deg }
                if *angle_deg == Expr::Num(360.0) && *start_deg == Expr::Num(0.0) =>
            {
                format!("m.revolve_along({n}, Axis::{axis:?}, f{profile}, {})", t3(center))
            }
            Op::Revolve { profile, axis, center, angle_deg, start_deg } if *start_deg == Expr::Num(0.0) => {
                format!("m.revolve_arc({n}, Axis::{axis:?}, f{profile}, {}, {})", t3(center), e(angle_deg))
            }
            Op::Revolve { profile, axis, center, angle_deg, start_deg } => {
                format!(
                    "m.revolve_sector({n}, Axis::{axis:?}, f{profile}, {}, {}, {})",
                    t3(center),
                    e(start_deg),
                    e(angle_deg)
                )
            }
            Op::Cone { base, axis: Axis::Z, r0, r1, h } => {
                format!("m.cone({n}, {}, {}, {}, {})", t3(base), e(r0), e(r1), e(h))
            }
            Op::Cone { base, axis, r0, r1, h } => {
                format!("m.cone_along({n}, Axis::{axis:?}, {}, {}, {}, {})", t3(base), e(r0), e(r1), e(h))
            }
            Op::Sphere { center, r } => format!("m.sphere({n}, {}, {})", t3(center), e(r)),
            Op::Torus { center, axis: Axis::Z, major, minor } => {
                format!("m.torus({n}, {}, {}, {})", t3(center), e(major), e(minor))
            }
            Op::Torus { center, axis, major, minor } => {
                format!("m.torus_along({n}, Axis::{axis:?}, {}, {}, {})", t3(center), e(major), e(minor))
            }
            Op::Box { min, max } => format!("m.box_({n}, {}, {})", t3(min), t3(max)),
            Op::Cylinder { base, axis: Axis::Z, r, h } => format!("m.cylinder({n}, {}, {}, {})", t3(base), e(r), e(h)),
            Op::Extrude { profile, axis: Axis::Y, from: z0, to: z1, taper_deg: Some(t) } => {
                format!("m.extrude_tapered({n}, f{profile}, {}, {}, {})", e(z0), e(z1), e(t))
            }
            Op::Cylinder { base, axis, r, h } => {
                format!("m.cylinder_along({n}, Axis::{axis:?}, {}, {}, {})", t3(base), e(r), e(h))
            }
            Op::Extrude { profile, axis, from: z0, to: z1, taper_deg: None } if *axis != Axis::Y => {
                format!("m.extrude_along({n}, Axis::{axis:?}, f{profile}, {}, {})", e(z0), e(z1))
            }
            Op::Extrude { profile, axis: Axis::Y, from: z0, to: z1, taper_deg: None } => {
                format!("m.extrude({n}, f{profile}, {}, {})", e(z0), e(z1))
            }
            Op::Sweep { profile, spine, up: None, closed: false } => {
                format!("m.sweep({n}, f{profile}, {})", spine_segs(spine))
            }
            Op::Sweep { profile, spine, up: Some(u), closed: false } => {
                format!("m.sweep_with_up({n}, f{profile}, {}, {})", spine_segs(spine), t3(u))
            }
            Op::Sweep { profile, spine, up, closed: true } => {
                let up_s = match up {
                    Some(u) => format!("Some({})", t3(u)),
                    None => "None::<(f64, f64, f64)>".to_string(),
                };
                format!("m.sweep_closed({n}, f{profile}, {}, {up_s})", spine_segs(spine))
            }
            Op::Loft { sections, axis: Some(ax), interp }
                if sections.iter().all(|s| {
                    s.normal.is_none()
                        && s.up.is_none()
                        && (0..3).all(|j| j == ax.index() || s.origin[j] == Expr::Num(0.0))
                }) =>
            {
                let st: Vec<String> =
                    sections.iter().map(|s| format!("(f{}, {})", s.profile, ex(&s.origin[ax.index()]))).collect();
                format!("m.loft_along({n}, Axis::{ax:?}, &[{}], LoftInterp::{interp:?})", st.join(", "))
            }
            Op::Loft { sections, axis: None, interp } => {
                let st: Vec<String> = sections.iter().map(loft_section).collect();
                format!("m.loft({n}, vec![{}], LoftInterp::{interp:?})", st.join(", "))
            }
            Op::Loft { sections, axis: Some(ax), interp } => {
                let st: Vec<String> = sections.iter().map(loft_section).collect();
                format!(
                    "m.push({n}, Op::Loft {{ sections: vec![{}], axis: Some(Axis::{ax:?}), interp: LoftInterp::{interp:?} }})",
                    st.join(", ")
                )
            }
            Op::Sheet { input, z, thickness, etch_depth } => {
                if *thickness == Expr::Num(0.0) && *etch_depth == Expr::Num(0.0) {
                    format!("m.sheet({n}, f{input}, {})", e(z))
                } else {
                    format!("m.sheet_thick({n}, f{input}, {}, {}, {})", e(z), e(thickness), e(etch_depth))
                }
            }
            Op::Ellipse { center, radii, angle_deg } => {
                format!("m.ellipse({n}, {}, {}, {})", t2(center), t2(radii), e(angle_deg))
            }
            Op::Polygon { pts, names } => {
                let p: Vec<String> = pts.iter().map(|q| format!("({}, {})", ex(&q[0]), ex(&q[1]))).collect();
                if names.is_empty() {
                    format!("m.polygon({n}, &[{}])", p.join(", "))
                } else {
                    format!("m.polygon_named({n}, &[{}], &[{}])", p.join(", "), strs(names))
                }
            }
            Op::Transform { input, steps } => match steps.as_slice() {
                [TStep::Translate(v)] => format!("m.translate({n}, f{input}, {})", t3(v)),
                [TStep::ScaleAniso { factors, about }] => {
                    format!("m.scale_aniso({n}, f{input}, {}, {})", t3(factors), t3(about))
                }
                _ => format!("m.push({n}, {})", dbg(&f.op)),
            },
            Op::Pattern { input, kind: PatternKind::Linear { step }, n: cnt } => {
                format!("m.linear_pattern({n}, f{input}, {}, {})", t3(step), e(cnt))
            }
            Op::Union { ids: v } => format!("m.union({n}, &[{}])", ids(v)),
            Op::Intersect { ids: v } => format!("m.intersect({n}, &[{}])", ids(v)),
            Op::Imprint { target, tool } => format!("m.imprint({n}, f{target}, f{tool})"),
            Op::Split { target, tool } => format!("m.split({n}, f{target}, f{tool})"),
            Op::Chamfer3d { target, edges, dist } => {
                format!("m.chamfer_3d({n}, f{target}, Selector::parse({:?}).unwrap(), {})", edges.to_string(), e(dist))
            }
            Op::Fillet3d { target, edges, radius } => {
                format!("m.fillet_3d({n}, f{target}, Selector::parse({:?}).unwrap(), {})", edges.to_string(), e(radius))
            }
            Op::Shell { target, thickness, open_faces } => {
                let of = open_faces
                    .as_ref()
                    .map_or("None".to_string(), |s| format!("Some(Selector::parse({:?}).unwrap())", s.to_string()));
                format!("m.shell({n}, f{target}, {}, {of})", e(thickness))
            }
            Op::Difference { a, b } => format!("m.difference({n}, f{a}, &[{}])", ids(b)),
            Op::Overlay { regions, pins, .. } if f.name == "overlay" => {
                if pins.is_empty() && regions.iter().all(|r| r.kind == RegionKind::Material && r.pinned_id.is_none()) {
                    let r: Vec<String> = regions.iter().map(|r| format!("({:?}, f{})", r.name, r.input)).collect();
                    format!("m.overlay(&[{}])", r.join(", "))
                } else {
                    let r: Vec<String> = regions
                        .iter()
                        .map(|r| {
                            format!(
                                "({:?}, f{}, RegionKind::{:?}, {})",
                                r.name,
                                r.input,
                                r.kind,
                                r.pinned_id.map_or("None".to_string(), |p| format!("Some({p})"))
                            )
                        })
                        .collect();
                    let p: Vec<String> = pins.iter().map(|p| format!("({:?}, {})", p.sel.to_string(), p.id)).collect();
                    format!("m.overlay_full(&[{}], &[{}])", r.join(", "), p.join(", "))
                }
            }
            Op::Pml {
                window: Some(window),
                sides,
                thickness,
                layers,
                grading,
                regions,
                mode: PmlGrowMode::Inward,
                coord: PmlCoordKind::Auto,
                center: None,
                axis: None,
                layer_grading: None,
            } if regions.is_empty() => {
                let sd: Vec<String> = sides.iter().map(|s| format!("Side::{s:?}")).collect();
                format!("m.pml({n}, f{window}, &[{}], {}, {}, {})", sd.join(", "), e(thickness), e(layers), e(grading))
            }
            Op::Pml {
                window: None,
                sides,
                thickness,
                layers,
                grading,
                regions,
                mode: PmlGrowMode::Outward,
                coord,
                center: None,
                axis: None,
                layer_grading: Some(lg),
            } if regions.is_empty() && *grading == Expr::Num(2.0) => {
                let sd: Vec<String> = sides.iter().map(|s| format!("Side::{s:?}")).collect();
                format!(
                    "m.pml_outward({n}, PmlCoordKind::{coord:?}, &[{}], {}, {}, {})",
                    sd.join(", "),
                    e(thickness),
                    e(layers),
                    e(lg),
                )
            }
            Op::Cut { normal, offset, keep } if normal.iter().all(|x| matches!(x, Expr::Num(_))) => {
                let c = |i: usize| e(&normal[i]);
                format!("m.cut({n}, ({}, {}, {}), {}, Keep::{keep:?})", c(0), c(1), c(2), e(offset))
            }
            Op::Periodic { sel_a, sel_b, translation } => format!(
                "m.periodic({n}, Selector::parse({:?})?, Selector::parse({:?})?, {})",
                sel_a.to_string(),
                sel_b.to_string(),
                t3(translation)
            ),
            Op::Size { sel, h, max_deviation, min_layers, boundary_layers, first_layer, growth_ratio, region_box }
                if boundary_layers.is_none() && first_layer.is_none() && growth_ratio.is_none() =>
            {
                match region_box {
                    None => format!(
                        "m.size({n}, Selector::parse({:?})?, {}, {}, {})",
                        sel.to_string(),
                        opt(h),
                        opt(max_deviation),
                        opt(min_layers)
                    ),
                    Some([b0, b1]) => format!(
                        "m.size_in_box({n}, Selector::parse({:?})?, {}, {}, {}, {}, {})",
                        sel.to_string(),
                        opt(h),
                        opt(max_deviation),
                        opt(min_layers),
                        t3(b0),
                        t3(b1),
                    ),
                }
            }
            Op::Size {
                sel,
                h: None,
                max_deviation: None,
                min_layers: None,
                boundary_layers,
                first_layer,
                growth_ratio,
                region_box: None,
            } => format!(
                "m.size_boundary_layers({n}, Selector::parse({:?})?, {}, {}, {})",
                sel.to_string(),
                opt(boundary_layers),
                opt(first_layer),
                opt(growth_ratio)
            ),
            Op::Size {
                sel,
                h,
                max_deviation,
                min_layers,
                boundary_layers,
                first_layer,
                growth_ratio,
                region_box: None,
            } => format!(
                "m.size_with_boundary_layers({n}, Selector::parse({:?})?, {}, {}, {}, {}, {}, {})",
                sel.to_string(),
                opt(h),
                opt(max_deviation),
                opt(min_layers),
                opt(boundary_layers),
                opt(first_layer),
                opt(growth_ratio)
            ),
            Op::Tag { sel, name } => format!("m.tag({n}, Selector::parse({:?})?, {name:?})", sel.to_string()),
            Op::ImportPlc { asset_hash, name_prefix, unit_scale } => {
                format!("m.import_plc({n}, {asset_hash:?}, {name_prefix:?}, {})", e(unit_scale))
            }
            op => format!("m.push({n}, {})", dbg(op)),
        };
        s.push_str(&format!("let f{id} = {call};\n"));
        if naming != NameScheme::Feature {
            s.push_str(&format!("m.set_naming(NameScheme::{naming:?});\n"));
        }
        if f.suppressed {
            s.push_str(&format!("m.suppress(f{id}, true);\n"));
        }
        for t in &f.tags {
            s.push_str(&format!("m.tag_feature(f{id}, {t:?});\n"));
        }
    }
    s
}

/// `Debug` form of an operation (valid with `use geom::{expr::Expr::*, model::*, select::*}` in scope).
fn dbg(op: &Op) -> String {
    format!("{op:?}")
}
