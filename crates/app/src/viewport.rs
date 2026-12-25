// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The 2D/3D viewport: camera, drawing of meshes and result fields, picking.

use crate::colormap::Colormap;
use crate::regions::{self, Paint, Style};
use crate::scene::{Colors, DepthMask, Scene, SceneData};
use crate::theme::{rgb, with_alpha, Ink};
use crate::tokens;
use eframe::egui::epaint::{Mesh, Vertex, WHITE_UV};
use eframe::egui::{
    self, Align2, Color32, FontId, Pos2, Rect, Role, Sense, Shape, Stroke, Ui, Vec2, WidgetInfo,
};
use nyx_engine::facade::{CellType, Display, MixedDiscretisation, ViewMesh};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::Arc;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ViewPreset {
    Iso,
    Top,
    Front,
    Right,
}

#[derive(Clone, Debug)]
pub struct Camera {
    pub yaw: f32,
    pub pitch: f32,
    pub zoom: f32,
    pub pan: Vec2,
    pub center: [f32; 3],
    pub base_scale: f32,
    pub is3d: bool,
}

impl Default for Camera {
    fn default() -> Self {
        Camera {
            yaw: -0.7,
            pitch: 0.5,
            zoom: 1.0,
            pan: Vec2::ZERO,
            center: [0.0; 3],
            base_scale: 100.0,
            is3d: false,
        }
    }
}

impl Camera {
    pub fn fit(&mut self, bbox: ([f32; 3], [f32; 3]), size: Vec2, is3d: bool, margin_right: f32) {
        let size = Vec2::new((size.x - margin_right).max(50.0), size.y);
        let (lo, hi) = bbox;
        self.is3d = is3d;
        self.center = [
            (lo[0] + hi[0]) / 2.0,
            (lo[1] + hi[1]) / 2.0,
            (lo[2] + hi[2]) / 2.0,
        ];
        let ext = [hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]];
        let radius = if is3d {
            0.5 * (ext[0] * ext[0] + ext[1] * ext[1] + ext[2] * ext[2]).sqrt()
        } else {
            0.5 * ext[0].max(ext[1])
        };
        let radius = if radius > 0.0 { radius } else { 1.0 };
        self.base_scale = 0.42 * size.x.min(size.y).max(50.0) / radius;
        if !is3d {
            // fit the rectangle, not the circle
            let sx = 0.86 * size.x / ext[0].max(1e-30);
            let sy = 0.86 * size.y / ext[1].max(1e-30);
            self.base_scale = sx.min(sy);
            self.yaw = 0.0;
            self.pitch = std::f32::consts::FRAC_PI_2;
        } else {
            self.yaw = -0.7;
            self.pitch = 0.5;
        }
        self.zoom = 1.0;
        self.pan = Vec2::new(-margin_right / 2.0, 0.0);
    }

    #[inline]
    pub fn project(&self, p: [f32; 3], c: Pos2) -> (Pos2, f32) {
        let q = [
            p[0] - self.center[0],
            p[1] - self.center[1],
            p[2] - self.center[2],
        ];
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        let xr = cy * q[0] - sy * q[1];
        let yr = sy * q[0] + cy * q[1];
        let up = q[2] * cp + yr * sp;
        let depth = yr * cp - q[2] * sp;
        let s = self.base_scale * self.zoom;
        (
            Pos2::new(c.x + self.pan.x + xr * s, c.y + self.pan.y - up * s),
            depth,
        )
    }

    /// World (x, y) under a screen position in 2D mode.
    pub fn unproject_2d(&self, s: Pos2, c: Pos2) -> [f32; 2] {
        let k = self.base_scale * self.zoom;
        [
            self.center[0] + (s.x - c.x - self.pan.x) / k,
            self.center[1] - (s.y - c.y - self.pan.y) / k,
        ]
    }

    pub(crate) fn signed_view_normal_z(&self, a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f32 {
        let e1 = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let e2 = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let n = [
            e1[1] * e2[2] - e1[2] * e2[1],
            e1[2] * e2[0] - e1[0] * e2[2],
            e1[0] * e2[1] - e1[1] * e2[0],
        ];
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt().max(1e-30);
        let (sy, cy) = self.yaw.sin_cos();
        let (sp, cp) = self.pitch.sin_cos();
        // cos between the face normal and the view direction: the gradient of
        // depth = yr cp - z sp with yr = sy x + cy y
        let dv = [sy * cp, cy * cp, -sp];
        (n[0] * dv[0] + n[1] * dv[1] + n[2] * dv[2]) / len
    }

    pub(crate) fn view_normal_z(&self, a: [f32; 3], b: [f32; 3], c: [f32; 3]) -> f32 {
        self.signed_view_normal_z(a, b, c).abs()
    }

    pub fn set_preset(&mut self, preset: ViewPreset) {
        match preset {
            ViewPreset::Iso => {
                self.yaw = -0.7;
                self.pitch = 0.5;
            }
            ViewPreset::Top => {
                self.yaw = 0.0;
                self.pitch = std::f32::consts::FRAC_PI_2 - 0.001;
            }
            ViewPreset::Front => {
                self.yaw = 0.0;
                self.pitch = 0.0;
            }
            ViewPreset::Right => {
                self.yaw = -std::f32::consts::FRAC_PI_2;
                self.pitch = 0.0;
            }
        }
        self.pan = Vec2::ZERO;
        self.zoom = 1.0;
    }
}

/// What to draw.
pub enum Content<'a> {
    Mesh {
        view: &'a ViewMesh,
        /// colour of boundary numbers that belong to a boundary condition
        bc_colors: &'a HashMap<i32, Color32>,
        selected: &'a [i32],
        show_edges: bool,
        show_numbers: bool,
        /// the colour plan of the regions (2D) or surfaces (3D), see `regions.rs`
        paint: &'a Paint,
    },
    Field {
        display: &'a Display,
        view: &'a ViewMesh,
        values: &'a [f32],
        range: (f32, f32),
        cmap: Colormap,
        unit: &'a str,
        title: &'a str,
        /// displacement of each display point (3 per point) and its scale
        warp: Option<(&'a [f32], f32)>,
        show_edges: bool,
    },
    Empty,
}

pub struct ViewOutput {
    /// boundary number clicked (in picking mode)
    pub picked: Option<i32>,
    pub probe: Option<String>,
    /// where the plot was drawn (overlays that belong to it are placed from here)
    pub rect: eframe::egui::Rect,
    pub response: egui::Response,
    pub secondary_clicked: bool,
    pub is3d: bool,
}

pub struct Viewport {
    pub cam: Camera,
    /// bumps when the content changes enough to refit the camera
    pub fit_token: u64,
    last_fit: u64,
    /// optional bounding box consumed on the next camera fit ("Zoom to field")
    pub fit_bbox: Option<([f32; 3], [f32; 3])>,
    /// what was computed for the last frame (see `scene.rs`)
    scene: Scene,
    /// places of the boundary numbers (world position per label), valid for `anchors_key`
    anchors: Vec<(i32, [f32; 3])>,
    anchors_key: u64,
    /// display point of each mesh vertex (result view, for the element edges), valid for `vmap_key`
    vmap: Vec<u32>,
    vmap_key: u64,
    /// the legend row (slot) that is isolated: the other regions are dimmed and this one keeps its outline; cleared when the mesh changes
    pub isolate: Option<usize>,
    isolate_view: u64,
    /// the list of every legend row is open (the card shows 12 and "N more")
    pub legend_all: bool,
    /// where the number chip of every region sits (2D), valid for `region_anchors_key`
    region_anchors: Vec<(i32, [f32; 3])>,
    region_anchors_key: u64,
    /// the edges of the isolated slot that no other triangle of the slot shares, valid for `outline_key`
    outline: Vec<[u32; 2]>,
    outline_key: u64,
    /// 3D clip plane axis (`0=X, 1=Y, 2=Z`), normalized offset (`0.0..=1.0`), and inversion flag
    pub clip_axis: Option<u8>,
    pub clip_offset: f32,
    pub clip_invert: bool,
    /// 3D surface opacity (`0.0..=1.0`, default `1.0`)
    pub surface_alpha: f32,
    /// optional interior volume mesh & nodal values for cross-section slicing on the clip plane
    pub slice_mesh: Option<Arc<MixedDiscretisation>>,
    pub slice_values: Option<Arc<Vec<f32>>>,
    /// deformation exaggeration scale badge, unscaled eigenmode flag & undeformed wireframe toggle
    pub deformation_scale: Option<f32>,
    pub deformation_unscaled: bool,
    pub show_undeformed: bool,
    /// material-interface field mode badge drawn below colorbar (`V7`)
    pub boundary_mode: crate::state::BoundaryDisplayMode,
    /// human-readable boundary & domain names for hover probes
    pub boundary_names: HashMap<i32, String>,
    pub domain_names: HashMap<i32, String>,
    /// two-way panel/canvas hover & selection tracking
    pub hover_domain: Option<i32>,
    pub clicked_domain: Option<i32>,
    pub hover_boundary: Option<i32>,
    pub ext_highlight_domains: Vec<i32>,
    pub ext_highlight_boundaries: Vec<i32>,
    /// live preview & meshing status indicators
    pub preview_stale: bool,
    pub meshing_active: bool,
    /// accumulated pointer drag distance for distinguishing click from orbit
    drag_dist: f32,
    /// accumulated secondary-button drag distance for distinguishing right-click from right-drag pan
    pub(crate) secondary_drag_dist: f32,
    /// 3D pick-through cycling state
    pick_cycle_pos: Option<Pos2>,
    pick_cycle_idx: usize,
    /// cached clipped + sliced geometry for 3D clip planes
    clip_cache_key: u64,
    clip_tris: Vec<[u32; 3]>,
    clip_orig_tri: Vec<Option<usize>>,
    clip_slice_domain: Vec<Option<i32>>,
    clip_pts: Arc<Vec<[f32; 3]>>,
    clip_tri_colors: Arc<Vec<Color32>>,
    clip_vert_colors: Arc<Vec<Color32>>,
    clip_vert_vals: Arc<Vec<f32>>,
    /// monotonic generation tokens passed from Doc / ResultView (avoid pointer-address ABA collisions)
    pub mesh_gen: u64,
    pub result_gen: u64,
    pub values_gen: u64,
    pub slice_mesh_gen: u64,
    /// cached per-tet axis bounds `[min_x, min_y, min_z, max_x, max_y, max_z]` for `slice_mesh`
    tet_bounds_key: u64,
    tet_bounds: Arc<Vec<[f32; 6]>>,
    /// cached deduplicated surface wireframe edges
    mesh_edges_key: u64,
    mesh_edges: Vec<[u32; 2]>,
    field_edges_key: u64,
    field_edges: Vec<[u32; 2]>,
    /// cached undeformed 3D feature edges
    undeformed_edges: Vec<[u32; 2]>,
    undeformed_edges_key: u64,
}

impl Default for Viewport {
    fn default() -> Self {
        Viewport {
            cam: Camera::default(),
            fit_token: 1,
            last_fit: 0,
            fit_bbox: None,
            scene: Scene::default(),
            anchors: vec![],
            anchors_key: 0,
            vmap: vec![],
            vmap_key: 0,
            isolate: None,
            isolate_view: 0,
            legend_all: false,
            region_anchors: vec![],
            region_anchors_key: 0,
            outline: vec![],
            outline_key: 0,
            clip_axis: None,
            clip_offset: 1.0,
            clip_invert: false,
            surface_alpha: 1.0,
            slice_mesh: None,
            slice_values: None,
            deformation_scale: None,
            deformation_unscaled: false,
            show_undeformed: false,
            boundary_mode: crate::state::BoundaryDisplayMode::None,
            boundary_names: HashMap::new(),
            domain_names: HashMap::new(),
            hover_domain: None,
            clicked_domain: None,
            hover_boundary: None,
            ext_highlight_domains: vec![],
            ext_highlight_boundaries: vec![],
            preview_stale: false,
            meshing_active: false,
            drag_dist: 0.0,
            secondary_drag_dist: 0.0,
            pick_cycle_pos: None,
            pick_cycle_idx: 0,
            clip_cache_key: 0,
            clip_tris: vec![],
            clip_orig_tri: vec![],
            clip_slice_domain: vec![],
            clip_pts: Arc::new(vec![]),
            clip_tri_colors: Arc::new(vec![]),
            clip_vert_colors: Arc::new(vec![]),
            clip_vert_vals: Arc::new(vec![]),
            mesh_gen: 0,
            result_gen: 0,
            values_gen: 0,
            slice_mesh_gen: 0,
            tet_bounds_key: 0,
            tet_bounds: Arc::new(vec![]),
            mesh_edges_key: 0,
            mesh_edges: vec![],
            field_edges_key: 0,
            field_edges: vec![],
            undeformed_edges: vec![],
            undeformed_edges_key: 0,
        }
    }
}

/// Shades a colour by the cosine `k` between the face normal and the view direction.
pub(crate) fn shade(c: Color32, k: f32) -> Color32 {
    let f = 0.35 + 0.65 * k;
    Color32::from_rgba_unmultiplied(
        (c.r() as f32 * f) as u8,
        (c.g() as f32 * f) as u8,
        (c.b() as f32 * f) as u8,
        c.a(),
    )
}

pub(crate) fn point_in_tri(p: Pos2, a: Pos2, b: Pos2, c: Pos2) -> Option<[f32; 3]> {
    let d = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
    if d.abs() < 1e-12 {
        return None;
    }
    let l0 = ((b.y - c.y) * (p.x - c.x) + (c.x - b.x) * (p.y - c.y)) / d;
    let l1 = ((c.y - a.y) * (p.x - c.x) + (a.x - c.x) * (p.y - c.y)) / d;
    let l2 = 1.0 - l0 - l1;
    let e = -1e-4;
    if l0 >= e && l1 >= e && l2 >= e {
        Some([l0, l1, l2])
    } else {
        None
    }
}

fn dist_to_segment(p: Pos2, a: Pos2, b: Pos2) -> f32 {
    let ab = b - a;
    let t = if ab.length_sq() > 0.0 {
        ((p - a).dot(ab) / ab.length_sq()).clamp(0.0, 1.0)
    } else {
        0.0
    };
    (a + ab * t - p).length()
}

fn text_halo(
    painter: &egui::Painter,
    pos: Pos2,
    text: &str,
    color: Color32,
    halo: Color32,
    size: f32,
) {
    let font = FontId::proportional(size);
    for (dx, dy) in [(-1.0, 0.0), (1.0, 0.0), (0.0, -1.0), (0.0, 1.0)] {
        painter.text(
            pos + Vec2::new(dx, dy),
            Align2::CENTER_CENTER,
            text,
            font.clone(),
            halo,
        );
    }
    painter.text(pos, Align2::CENTER_CENTER, text, font, color);
}

fn mix(h: u64, v: u64) -> u64 {
    (h ^ v).wrapping_mul(0x0000_0100_0000_01b3).rotate_left(23)
}

/// A few values spread over a slice, so that a new array at a recycled address does not look like the old one.
fn sample_hash(v: &[f32]) -> u64 {
    let mut h = mix(0xcbf2_9ce4_8422_2325, v.len() as u64);
    let step = (v.len() / 32).max(1);
    for i in (0..v.len()).step_by(step) {
        h = mix(h, v[i].to_bits() as u64);
    }
    if let Some(last) = v.last() {
        h = mix(h, last.to_bits() as u64);
    }
    h
}

fn pos_sample_hash(pts: &[[f32; 3]]) -> u64 {
    let mut h = mix(0x9e37_79b9_7f4a_7c15, pts.len() as u64);
    let step = (pts.len() / 16).max(1);
    for p in pts.iter().step_by(step) {
        h = mix(
            h,
            mix(
                p[0].to_bits() as u64,
                mix(p[1].to_bits() as u64, p[2].to_bits() as u64),
            ),
        );
    }
    h
}

fn dedup_tri_edges(tris: &[[u32; 3]], orig_filter: Option<&[Option<usize>]>) -> Vec<[u32; 2]> {
    let mut edges = Vec::with_capacity(tris.len() * 3);
    for (t, tri) in tris.iter().enumerate() {
        if let Some(f) = orig_filter {
            if f.get(t).copied().flatten().is_none() {
                continue;
            }
        }
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            let u = tri[a];
            let v = tri[b];
            edges.push(if u < v { [u, v] } else { [v, u] });
        }
    }
    edges.sort_unstable();
    edges.dedup();
    edges
}

/// Edges are drawn only when this many triangles (those on the screen) or fewer are visible: beyond it they are
/// finer than a pixel and egui would spend tens of milliseconds on lines nobody can see.
fn edge_limit(is3d: bool) -> usize {
    // egui turns every line into geometry on every frame (about 100 ns each): 25,000 triangles are 75,000 lines, ~8 ms
    if is3d {
        20_000
    } else {
        25_000
    }
}

type SlicePolyVert = ([f32; 3], f32, usize, usize);

impl Viewport {
    pub fn set_view_preset(&mut self, preset: ViewPreset) {
        if self.cam.is3d {
            self.cam.set_preset(preset);
        }
    }

    pub fn zoom_by(&mut self, factor: f32) {
        self.cam.zoom = (self.cam.zoom * factor).clamp(0.02, 1e5);
    }

    fn clip_plane_params(
        &self,
        bbox: ([f32; 3], [f32; 3]),
        is3d: bool,
    ) -> Option<(usize, f32, bool, f32)> {
        if !is3d {
            return None;
        }
        let ax = self.clip_axis? as usize;
        if ax >= 3 {
            return None;
        }
        let offset = self.clip_offset.clamp(0.0, 1.0);
        if (!self.clip_invert && offset >= 0.9999) || (self.clip_invert && offset <= 0.0001) {
            return None;
        }
        let span = (bbox.1[ax] - bbox.0[ax]).max(1e-30);
        let cut = bbox.0[ax] + span * offset;
        Some((ax, cut, self.clip_invert, span))
    }

    pub fn show(
        &mut self,
        ui: &mut Ui,
        content: Content<'_>,
        picking: bool,
        ink: &Ink,
    ) -> ViewOutput {
        let size = ui.available_size().max(Vec2::splat(50.0));
        let (resp, painter) = ui.allocate_painter(size, Sense::click_and_drag());
        let rect = resp.rect;
        painter.rect_filled(rect, 0.0, ink.bg);
        let (bbox, is3d, has_content) = match &content {
            Content::Mesh { view, .. } | Content::Field { view, .. } => {
                (view.bbox, view.dim == 3, true)
            }
            Content::Empty => (([0.0; 3], [1.0; 3]), false, false),
        };
        if ui.input(|i| i.pointer.secondary_pressed()) {
            self.secondary_drag_dist = 0.0;
        }
        if resp.dragged_by(egui::PointerButton::Secondary) {
            self.secondary_drag_dist += resp.drag_delta().length();
        }
        let secondary_clicked = resp.secondary_clicked() && self.secondary_drag_dist <= 4.0;
        let mut out = ViewOutput {
            picked: None,
            probe: None,
            rect,
            response: resp.clone(),
            secondary_clicked,
            is3d,
        };
        self.hover_domain = None;
        self.hover_boundary = None;
        self.clicked_domain = None;
        if !picking {
            self.pick_cycle_pos = None;
            self.pick_cycle_idx = 0;
        }
        if !has_content {
            let msg = if self.meshing_active {
                "Meshing…"
            } else {
                "Build a geometry or open a file (File > Open, or drop it here)"
            };
            let col = if self.meshing_active {
                ink.text
            } else {
                ink.muted
            };
            painter.text(
                rect.center(),
                Align2::CENTER_CENTER,
                msg,
                FontId::proportional(15.0),
                col,
            );
            return out;
        }
        if self.last_fit != self.fit_token || self.cam.is3d != is3d {
            let target_bbox = self.fit_bbox.take().unwrap_or(bbox);
            // room on the right for the colour bar (fields) or the legend of the regions (meshes)
            let margin = match &content {
                Content::Field { .. } => 110.0,
                Content::Mesh { paint, .. } if !paint.rows.is_empty() => 240.0,
                _ => 0.0,
            };
            self.cam.fit(target_bbox, rect.size(), is3d, margin);
            self.last_fit = self.fit_token;
        }
        let center = rect.center();

        // ---- interaction (3D orbit stays active in picking mode; drag > 4 px = orbit, <= 4 px = click)
        if ui.input(|i| i.pointer.primary_pressed()) {
            self.drag_dist = 0.0;
        }
        if resp.dragged_by(egui::PointerButton::Primary) {
            let d = resp.drag_delta();
            self.drag_dist += d.length();
            if is3d {
                if !picking || self.drag_dist > 4.0 {
                    self.cam.yaw -= d.x * 0.01;
                    self.cam.pitch = (self.cam.pitch + d.y * 0.01).clamp(-1.55, 1.55);
                }
            } else {
                self.cam.pan += d;
            }
        } else if resp.dragged_by(egui::PointerButton::Middle)
            || resp.dragged_by(egui::PointerButton::Secondary)
        {
            self.cam.pan += resp.drag_delta();
        }
        if resp.hovered() {
            let scroll = ui.input(|i| i.smooth_scroll_delta.y);
            if scroll != 0.0 {
                let f = (scroll * 0.0025).exp();
                if let Some(m) = resp.hover_pos() {
                    let rel = m - center;
                    self.cam.pan = rel - (rel - self.cam.pan) * f;
                }
                self.cam.zoom = (self.cam.zoom * f).clamp(0.02, 1e5);
            }
        }
        if resp.double_clicked() {
            self.fit_bbox = None;
            self.fit_token += 1;
        }
        let cam = self.cam.clone();
        let hover = resp.hover_pos();
        let is_click = resp.clicked() && self.drag_dist <= 4.0;
        let log = std::env::var_os("NYX_FRAME_LOG").is_some();
        let t_frame = std::time::Instant::now();
        let accent_col = rgb(tokens::ACCENT.get(ink.mode));
        let clip = self.clip_plane_params(bbox, is3d);
        let alpha = self.surface_alpha.clamp(0.05, 1.0);

        // Pre-probe hover target from previous frame's screen cache so highlight changes take effect immediately.
        let mut deform_badge_scale: Option<f32> = None;

        match content {
            Content::Empty => {}
            Content::Mesh {
                view,
                bc_colors,
                selected,
                show_edges,
                show_numbers,
                paint,
            } => {
                let view_key = if self.mesh_gen != 0 {
                    mix(
                        mix(0x1, self.mesh_gen),
                        (view.tris.len() * 31 + view.points.len()) as u64,
                    )
                } else {
                    mix(
                        mix(0x1, (view.tris.len() * 31 + view.points.len()) as u64),
                        pos_sample_hash(&view.points),
                    )
                };
                if self.isolate_view != view_key {
                    // another mesh: the isolated row of the legend belongs to the old one
                    self.isolate = None;
                    self.legend_all = false;
                    self.isolate_view = view_key;
                }
                if self.isolate.is_some_and(|s| s >= paint.rows.len()) {
                    self.isolate = None;
                }
                let iso = self.isolate;
                let mut key = view_key;
                key = mix(key, is3d as u64);
                key = mix(
                    mix(mix(key, ink.mode as u64 + 11), paint.hash),
                    iso.map_or(0, |s| s as u64 + 1),
                );
                let mut cs = 0u64;
                for (l, c) in bc_colors {
                    cs = cs.wrapping_add(mix(*l as u64, u32::from_le_bytes(c.to_array()) as u64));
                }
                key = mix(key, cs);
                for l in selected {
                    key = mix(key, *l as u64 + 1000);
                }
                for l in &self.ext_highlight_boundaries {
                    key = mix(key, *l as u64 + 2000);
                }
                for l in &self.ext_highlight_domains {
                    key = mix(key, *l as u64 + 3000);
                }
                if let Some((ax, cut, inv, _)) = clip {
                    key = mix(
                        mix(key, ax as u64 + 17),
                        mix(cut.to_bits() as u64, inv as u64 + 3),
                    );
                    if let Some(sm) = &self.slice_mesh {
                        let sm_key = if self.slice_mesh_gen != 0 {
                            self.slice_mesh_gen
                        } else {
                            mix(sm.n_cells() as u64, (sm.n_points() * 17 + sm.dim) as u64)
                        };
                        key = mix(key, sm_key);
                    }
                }

                if let Some((ax, cut, invert, span)) = clip {
                    let ckey = mix(key, 0xC11F);
                    if self.clip_cache_key != ckey {
                        let base_colors: Vec<Color32> = view
                            .tri_label
                            .par_iter()
                            .map(|&lab| {
                                mesh_tri_color(
                                    lab,
                                    is3d,
                                    bc_colors,
                                    selected,
                                    &self.ext_highlight_boundaries,
                                    &self.ext_highlight_domains,
                                    iso,
                                    paint,
                                    ink,
                                    accent_col,
                                )
                            })
                            .collect();
                        self.rebuild_clip_mesh(
                            &view.points,
                            &view.tris,
                            &base_colors,
                            ax,
                            cut,
                            invert,
                            span,
                            self.slice_mesh.clone(),
                            Some((paint, iso, ink)),
                        );
                        self.clip_cache_key = ckey;
                    }
                    let pts = self.clip_pts.clone();
                    let cols = self.clip_tri_colors.clone();
                    let tris_slice = &self.clip_tris;
                    let times = self.scene.update_opts(
                        key,
                        || SceneData {
                            pos: pts,
                            colors: Colors::PerTri(cols),
                        },
                        tris_slice,
                        &cam,
                        center,
                        alpha,
                        false,
                    );
                    let _ = times;
                } else {
                    let times = self.scene.update_opts(
                        key,
                        || {
                            let colors: Vec<Color32> = view
                                .tri_label
                                .par_iter()
                                .map(|&lab| {
                                    mesh_tri_color(
                                        lab,
                                        is3d,
                                        bc_colors,
                                        selected,
                                        &self.ext_highlight_boundaries,
                                        &self.ext_highlight_domains,
                                        iso,
                                        paint,
                                        ink,
                                        accent_col,
                                    )
                                })
                                .collect();
                            SceneData {
                                pos: Arc::new(view.points.clone()),
                                colors: Colors::PerTri(Arc::new(colors)),
                            }
                        },
                        &view.tris,
                        &cam,
                        center,
                        alpha,
                        true,
                    );
                    if log {
                        eprintln!("VIEWPORT mesh: {} tris, passes (ms) data {:?} rotation {:?} camera {:?}, total {:.2} ms", view.tris.len(), times.data.map(|x| (x * 10.0).round() / 10.0), times.rotation.map(|x| (x * 10.0).round() / 10.0), times.camera.map(|x| (x * 10.0).round() / 10.0), t_frame.elapsed().as_secs_f64() * 1e3);
                    }
                }
                let active_tris: &[[u32; 3]] = if clip.is_some() {
                    &self.clip_tris
                } else {
                    &view.tris
                };
                painter.add(Shape::mesh(self.scene.mesh()));
                let screen = self.scene.screen();
                let depth = self.scene.depth();
                let zmask = if is3d
                    && (show_edges
                        || show_numbers
                        || !selected.is_empty()
                        || !self.ext_highlight_boundaries.is_empty())
                {
                    Some(DepthMask::build(
                        screen,
                        depth,
                        active_tris,
                        self.scene.order(),
                        rect,
                    ))
                } else {
                    None
                };

                // Hover & pick evaluation
                if let Some(h) = hover {
                    if is3d {
                        if let Some((t_idx, _, _)) = self.scene.pick(active_tris, h) {
                            if clip.is_some() {
                                if let Some(orig) = self.clip_orig_tri.get(t_idx).copied().flatten()
                                {
                                    self.hover_boundary = Some(view.tri_label[orig]);
                                } else if let Some(dom) =
                                    self.clip_slice_domain.get(t_idx).copied().flatten()
                                {
                                    self.hover_domain = Some(dom);
                                }
                            } else {
                                self.hover_boundary = Some(view.tri_label[t_idx]);
                            }
                        }
                    } else {
                        self.hover_boundary = pick_boundary_2d(screen, view, h);
                        if let Some((t_idx, _, _)) = self.scene.pick(active_tris, h) {
                            self.hover_domain = Some(view.tri_label[t_idx]);
                        }
                    }
                }
                if is_click && !picking {
                    self.clicked_domain = self.hover_domain;
                }

                // the hatch of slots 9 to 16 and of the absorbing layers (2D): thin diagonal lines over the solid fill
                let hatched = |lab: i32| {
                    matches!(paint.style(lab), Style::Hatched(_) | Style::Pml(_))
                        && iso.is_none_or(|s| paint.slot(lab) == Some(s))
                };
                let has_hatch = !is3d && view.tri_label.iter().any(|&l| hatched(l));
                if show_edges || has_hatch {
                    let limit = edge_limit(is3d);
                    let vis = self
                        .scene
                        .visible_tris(active_tris, rect.min, rect.max, limit + 1);
                    if vis.len() <= limit {
                        if has_hatch {
                            let stroke = Stroke::new(1.0, with_alpha(ink.text, 200));
                            for &t in vis.iter().filter(|&&t| hatched(view.tri_label[t])) {
                                let tri = view.tris[t];
                                hatch_triangle(
                                    &painter,
                                    [
                                        screen[tri[0] as usize],
                                        screen[tri[1] as usize],
                                        screen[tri[2] as usize],
                                    ],
                                    HATCH_SPACING,
                                    stroke,
                                );
                            }
                        }
                        if show_edges {
                            let ekey = if clip.is_some() {
                                self.clip_cache_key
                            } else {
                                view_key
                            };
                            if self.mesh_edges_key != ekey {
                                let filter =
                                    clip.is_some().then_some(self.clip_orig_tri.as_slice());
                                self.mesh_edges = dedup_tri_edges(active_tris, filter);
                                self.mesh_edges_key = ekey;
                            }
                            let edge_alpha = if is3d {
                                (45.0 * alpha).round() as u8
                            } else {
                                70
                            };
                            let stroke = Stroke::new(0.5, with_alpha(ink.text, edge_alpha));
                            let dspan = zmask.as_ref().map_or(1.0, |m| m.depth_span());
                            for &[va_u, vb_u] in &self.mesh_edges {
                                let (va, vb) = (va_u as usize, vb_u as usize);
                                let (sa, sb) = (screen[va], screen[vb]);
                                if !(rect.contains(sa) || rect.contains(sb)) {
                                    continue;
                                }
                                if let Some(zm) = &zmask {
                                    let (da, db) = (depth[va], depth[vb]);
                                    let seg_dz = (da - db).abs();
                                    let seg_ext = (sa - sb).length().max(2.0);
                                    let bias = 2.5 * (seg_dz / seg_ext) + 2e-4 * dspan;
                                    if zm.is_edge_visible(sa, da, sb, db, bias) {
                                        painter.line_segment([sa, sb], stroke);
                                    }
                                } else {
                                    painter.line_segment([sa, sb], stroke);
                                }
                            }
                        }
                    }
                }
                if is3d && clip.is_none() {
                    // Distinct outline around selected / hovered / externally highlighted 3D boundaries
                    let mut hl_labs: Vec<(i32, Stroke)> = vec![];
                    for &l in selected {
                        hl_labs.push((l, Stroke::new(2.2, accent_col)));
                    }
                    for &l in &self.ext_highlight_boundaries {
                        if !selected.contains(&l) {
                            hl_labs.push((l, Stroke::new(1.8, ink.line)));
                        }
                    }
                    if let Some(hb) = self.hover_boundary {
                        if !selected.contains(&hb) && !self.ext_highlight_boundaries.contains(&hb) {
                            hl_labs.push((hb, Stroke::new(1.8, ink.line)));
                        }
                    }
                    if !hl_labs.is_empty() {
                        draw_boundary_outline_3d(
                            &painter,
                            view,
                            screen,
                            depth,
                            zmask.as_ref(),
                            &hl_labs,
                        );
                    }
                }
                if !is3d {
                    // the isolated row keeps an outline in the text colour, never the accent
                    if let Some(s) = iso {
                        let okey = mix(mix(view_key, 0x07), s as u64 + paint.hash);
                        if self.outline_key != okey {
                            self.outline = slot_outline(view, paint, s);
                            self.outline_key = okey;
                        }
                        for e in &self.outline {
                            painter.line_segment(
                                [screen[e[0] as usize], screen[e[1] as usize]],
                                Stroke::new(2.0, ink.line),
                            );
                        }
                    }
                    for (seg, &lab) in view.segs.iter().zip(&view.seg_label) {
                        let (a, b) = (screen[seg[0] as usize], screen[seg[1] as usize]);
                        let sel = selected.contains(&lab);
                        let hl = self.hover_boundary == Some(lab)
                            || self.ext_highlight_boundaries.contains(&lab);
                        let width = if sel {
                            4.0
                        } else if hl {
                            3.5
                        } else if bc_colors.contains_key(&lab) {
                            3.0
                        } else {
                            1.6
                        };
                        let col = if sel {
                            accent_col
                        } else if hl {
                            ink.line
                        } else {
                            bc_colors.get(&lab).copied().unwrap_or(ink.muted)
                        };
                        // a casing in the canvas colour keeps a condition's line apart from a region fill of the same hue
                        if sel || hl || bc_colors.contains_key(&lab) {
                            painter.line_segment([a, b], Stroke::new(width + 2.0, ink.bg));
                        }
                        painter.line_segment([a, b], Stroke::new(width, col));
                    }
                    // region number chips
                    let rkey = mix(view_key, 0x5e61);
                    if self.region_anchors_key != rkey {
                        self.region_anchors = region_anchors(view);
                        self.region_anchors_key = rkey;
                    }
                    for (lab, p) in &self.region_anchors {
                        let (s, _) = cam.project(*p, center);
                        if rect.expand(8.0).contains(s) {
                            chip(&painter, s, &lab.to_string(), ink);
                        }
                    }
                }
                let show_3d_numbers = !is3d
                    || (show_numbers
                        && (picking
                            || !selected.is_empty()
                            || self.hover_boundary.is_some()
                            || self.hover_domain.is_some()
                            || !self.ext_highlight_boundaries.is_empty()
                            || !self.ext_highlight_domains.is_empty()
                            || cam.zoom > 1.8));
                if show_numbers && show_3d_numbers {
                    let akey = mix(view_key, 77);
                    if self.anchors_key != akey {
                        self.anchors = label_anchors(view);
                        self.anchors_key = akey;
                    }
                    if is3d {
                        // Prioritize selected / hovered / BC labels before general labels during de-overlap
                        let mut ordered: Vec<(i32, [f32; 3], u8)> = self
                            .anchors
                            .iter()
                            .map(|&(lab, p)| {
                                let prio = if selected.contains(&lab)
                                    || self.hover_boundary == Some(lab)
                                    || self.ext_highlight_boundaries.contains(&lab)
                                {
                                    0
                                } else if bc_colors.contains_key(&lab) {
                                    1
                                } else {
                                    2
                                };
                                (lab, p, prio)
                            })
                            .collect();
                        ordered.sort_by_key(|x| (x.2, x.0));
                        let mut placed: Vec<Pos2> = vec![];
                        let dspan = zmask.as_ref().map_or(1.0, |m| m.depth_span());
                        for (lab, p, _) in ordered {
                            if !point_kept_by_clip(p, clip) {
                                continue;
                            }
                            let (s, d) = cam.project(p, center);
                            if !rect.shrink(12.0).contains(s) {
                                continue;
                            }
                            if let Some(zm) = &zmask {
                                if !zm.is_point_visible(s, d, 0.015 * dspan) {
                                    continue;
                                }
                            }
                            if placed.iter().any(|q| (s - *q).length_sq() < 26.0 * 26.0) {
                                continue;
                            }
                            placed.push(s);
                            let col = bc_colors.get(&lab).copied().unwrap_or(ink.text);
                            text_halo(&painter, s, &lab.to_string(), col, ink.bg, 13.0);
                        }
                    } else {
                        for (lab, p) in &self.anchors {
                            let (s, _) = cam.project(*p, center);
                            if rect.expand(8.0).contains(s) {
                                let col = bc_colors.get(lab).copied().unwrap_or(ink.text);
                                text_halo(&painter, s, &lab.to_string(), col, ink.bg, 13.0);
                            }
                        }
                    }
                }
                if picking && is_click {
                    if let Some(p) = resp.interact_pointer_pos() {
                        if is3d {
                            let hits = self.scene.pick_all(active_tris, p);
                            let mut labels: Vec<i32> = Vec::new();
                            for (t_idx, _, _) in hits {
                                let lab = if clip.is_some() {
                                    self.clip_orig_tri
                                        .get(t_idx)
                                        .copied()
                                        .flatten()
                                        .map(|o| view.tri_label[o])
                                } else {
                                    Some(view.tri_label[t_idx])
                                };
                                if let Some(l) = lab {
                                    if !labels.contains(&l) {
                                        labels.push(l);
                                    }
                                }
                            }
                            if !labels.is_empty() {
                                if self
                                    .pick_cycle_pos
                                    .is_some_and(|prev| (p - prev).length() <= 4.0)
                                {
                                    self.pick_cycle_idx = (self.pick_cycle_idx + 1) % labels.len();
                                } else {
                                    self.pick_cycle_pos = Some(p);
                                    self.pick_cycle_idx = 0;
                                }
                                out.picked = Some(labels[self.pick_cycle_idx]);
                            }
                        } else {
                            out.picked = pick_boundary_2d(screen, view, p);
                        }
                    }
                }
                if !paint.rows.is_empty() {
                    self.legend(ui, &resp, rect, paint, ink);
                }
                if let Some(h) = hover {
                    if let Some(l) = self.hover_boundary {
                        let bname = self
                            .boundary_names
                            .get(&l)
                            .map(|s| s.as_str())
                            .filter(|s| !s.is_empty());
                        out.probe = Some(match bname {
                            Some(n) => format!("{n} (boundary {l})"),
                            None => format!("boundary {l}"),
                        });
                    } else if let Some(d) = self.hover_domain {
                        let dname = self
                            .domain_names
                            .get(&d)
                            .map(|s| s.as_str())
                            .filter(|s| !s.is_empty());
                        let prefix = match dname {
                            Some(n) => format!("{n} (region {d})"),
                            None => format!("region {d}"),
                        };
                        if view.dim == 2 {
                            let w = cam.unproject_2d(h, center);
                            out.probe = Some(format!(
                                "{prefix}  ({}, {})",
                                format_coord(w[0]),
                                format_coord(w[1])
                            ));
                        } else {
                            out.probe = Some(prefix);
                        }
                    } else if !view.tris.is_empty() && view.dim == 2 {
                        let w = cam.unproject_2d(h, center);
                        out.probe =
                            Some(format!("({}, {})", format_coord(w[0]), format_coord(w[1])));
                    }
                }
            }
            Content::Field {
                display,
                view,
                values,
                range,
                cmap,
                unit,
                title,
                warp,
                show_edges,
            } => {
                let (lo, hi) = range;
                if let Some((_, s)) = warp {
                    if s > 0.0 {
                        deform_badge_scale = Some(self.deformation_scale.unwrap_or(s));
                    }
                }
                // Undeformed outline drawn underneath deformed field when requested
                if self.show_undeformed && warp.is_some() {
                    let u_stroke = Stroke::new(1.0, with_alpha(ink.muted, 110));
                    if !is3d {
                        for seg in &view.segs {
                            let a = cam.project(view.points[seg[0] as usize], center).0;
                            let b = cam.project(view.points[seg[1] as usize], center).0;
                            painter.line_segment([a, b], u_stroke);
                        }
                    } else {
                        let ukey = if self.mesh_gen != 0 {
                            mix(0x0D3F, self.mesh_gen)
                        } else {
                            mix(0x0D3F, pos_sample_hash(&view.points))
                        };
                        if self.undeformed_edges_key != ukey {
                            self.undeformed_edges = undeformed_edges_3d(view);
                            self.undeformed_edges_key = ukey;
                        }
                        for e in &self.undeformed_edges {
                            let (pa, pb) = (view.points[e[0] as usize], view.points[e[1] as usize]);
                            if point_kept_by_clip(pa, clip) && point_kept_by_clip(pb, clip) {
                                let a = cam.project(pa, center).0;
                                let b = cam.project(pb, center).0;
                                painter.line_segment([a, b], u_stroke);
                            }
                        }
                    }
                }

                let disp_key = if self.result_gen != 0 {
                    mix(
                        mix(0x2, self.result_gen),
                        (display.tris.len() * 31 + display.points.len()) as u64,
                    )
                } else {
                    mix(
                        mix(0x2, (display.tris.len() * 31 + display.points.len()) as u64),
                        pos_sample_hash(&display.points),
                    )
                };
                let val_key = if self.values_gen != 0 {
                    mix(self.values_gen, values.len() as u64)
                } else {
                    sample_hash(values)
                };
                let mut key = mix(disp_key, val_key);
                key = mix(mix(key, lo.to_bits() as u64), hi.to_bits() as u64);
                key = mix(key, cmap as u64);
                if let Some((d, s)) = warp {
                    key = mix(mix(key, sample_hash(d)), s.to_bits() as u64);
                }
                if let Some((ax, cut, inv, _)) = clip {
                    key = mix(
                        mix(key, ax as u64 + 17),
                        mix(cut.to_bits() as u64, inv as u64 + 3),
                    );
                    if let Some(sm) = &self.slice_mesh {
                        let sm_key = if self.slice_mesh_gen != 0 {
                            self.slice_mesh_gen
                        } else {
                            mix(sm.n_cells() as u64, (sm.n_points() * 17 + sm.dim) as u64)
                        };
                        key = mix(key, sm_key);
                    }
                    if let Some(sv) = &self.slice_values {
                        key = mix(key, sample_hash(sv));
                    }
                }

                if let Some((ax, cut, invert, span_clip)) = clip {
                    let ckey = mix(key, 0xF1E1);
                    if self.clip_cache_key != ckey {
                        let pos: Vec<[f32; 3]> = match warp {
                            Some((d, s)) => display
                                .points
                                .par_iter()
                                .enumerate()
                                .map(|(i, p)| {
                                    [
                                        p[0] + s * d[3 * i],
                                        p[1] + s * d[3 * i + 1],
                                        p[2] + s * d[3 * i + 2],
                                    ]
                                })
                                .collect(),
                            None => display.points.clone(),
                        };
                        let span = if hi > lo { hi - lo } else { 1.0 };
                        let colors: Vec<Color32> = values
                            .par_iter()
                            .map(|&v| cmap.sample((v - lo) / span))
                            .collect();
                        self.rebuild_clip_field(
                            &pos,
                            &display.tris,
                            values,
                            &colors,
                            ax,
                            cut,
                            invert,
                            span_clip,
                            lo,
                            span,
                            cmap,
                        );
                        self.clip_cache_key = ckey;
                    }
                    let pts = self.clip_pts.clone();
                    let cols = self.clip_vert_colors.clone();
                    let tris_slice = &self.clip_tris;
                    let times = self.scene.update_opts(
                        key,
                        || SceneData {
                            pos: pts,
                            colors: Colors::PerVertex(cols),
                        },
                        tris_slice,
                        &cam,
                        center,
                        alpha,
                        false,
                    );
                    let _ = times;
                } else {
                    let times = self.scene.update_opts(
                        key,
                        || {
                            let pos: Vec<[f32; 3]> = match warp {
                                Some((d, s)) => display
                                    .points
                                    .par_iter()
                                    .enumerate()
                                    .map(|(i, p)| {
                                        [
                                            p[0] + s * d[3 * i],
                                            p[1] + s * d[3 * i + 1],
                                            p[2] + s * d[3 * i + 2],
                                        ]
                                    })
                                    .collect(),
                                None => display.points.clone(),
                            };
                            let span = if hi > lo { hi - lo } else { 1.0 };
                            let colors: Vec<Color32> = values
                                .par_iter()
                                .map(|&v| cmap.sample((v - lo) / span))
                                .collect();
                            SceneData {
                                pos: Arc::new(pos),
                                colors: Colors::PerVertex(Arc::new(colors)),
                            }
                        },
                        &display.tris,
                        &cam,
                        center,
                        alpha,
                        true,
                    );
                    if log {
                        eprintln!("VIEWPORT field: {} tris, passes (ms) data {:?} rotation {:?} camera {:?}, total {:.2} ms", display.tris.len(), times.data.map(|x| (x * 10.0).round() / 10.0), times.rotation.map(|x| (x * 10.0).round() / 10.0), times.camera.map(|x| (x * 10.0).round() / 10.0), t_frame.elapsed().as_secs_f64() * 1e3);
                    }
                }
                let active_tris: &[[u32; 3]] = if clip.is_some() {
                    &self.clip_tris
                } else {
                    &display.tris
                };
                painter.add(Shape::mesh(self.scene.mesh()));
                let screen = self.scene.screen();
                let depth = self.scene.depth();
                if show_edges {
                    let vkey = mix(0x3, disp_key);
                    if self.vmap_key != vkey || self.vmap.len() != view.points.len() {
                        let mut m = vec![u32::MAX; view.points.len()];
                        for (i, &d) in display.dofs.iter().enumerate() {
                            if d < view.points.len() {
                                m[d] = i as u32;
                            }
                        }
                        self.vmap = m;
                        self.vmap_key = vkey;
                    }
                    if self.field_edges_key != vkey {
                        let mut mapped = Vec::with_capacity(view.tris.len());
                        for tri in &view.tris {
                            let (a, b, c) = (
                                self.vmap[tri[0] as usize],
                                self.vmap[tri[1] as usize],
                                self.vmap[tri[2] as usize],
                            );
                            if a != u32::MAX && b != u32::MAX && c != u32::MAX {
                                mapped.push([a, b, c]);
                            }
                        }
                        self.field_edges = dedup_tri_edges(&mapped, None);
                        self.field_edges_key = vkey;
                    }
                    let limit = edge_limit(is3d);
                    let stroke = Stroke::new(0.6, Color32::from_black_alpha(110));
                    let zmask = if is3d {
                        Some(DepthMask::build(
                            screen,
                            depth,
                            active_tris,
                            self.scene.order(),
                            rect,
                        ))
                    } else {
                        None
                    };
                    let dspan = zmask.as_ref().map_or(1.0, |m| m.depth_span());
                    let scene_pos = self.scene.pos();
                    let mut drawn = 0usize;
                    let max_edges = limit * 2;
                    for &[ia_u, ib_u] in &self.field_edges {
                        let (ia, ib) = (ia_u as usize, ib_u as usize);
                        let (sa, sb) = (screen[ia], screen[ib]);
                        if !(rect.contains(sa) || rect.contains(sb)) {
                            continue;
                        }
                        if clip.is_some()
                            && !(point_kept_by_clip(scene_pos[ia], clip)
                                && point_kept_by_clip(scene_pos[ib], clip))
                        {
                            continue;
                        }
                        drawn += 1;
                        if drawn > max_edges {
                            break;
                        }
                        if let Some(zm) = &zmask {
                            let (da, db) = (depth[ia], depth[ib]);
                            let seg_dz = (da - db).abs();
                            let seg_ext = (sa - sb).length().max(2.0);
                            let bias = 2.5 * (seg_dz / seg_ext) + 2e-4 * dspan;
                            if zm.is_edge_visible(sa, da, sb, db, bias) {
                                painter.line_segment([sa, sb], stroke);
                            }
                        } else {
                            painter.line_segment([sa, sb], stroke);
                        }
                    }
                }
                draw_colorbar(
                    &painter,
                    rect,
                    &ColorbarSpec {
                        range,
                        cmap,
                        unit,
                        title,
                        boundary_mode: self.boundary_mode,
                    },
                    ink,
                );
                if let Some(h) = hover {
                    if let Some((t_idx, l, _)) = self.scene.pick(active_tris, h) {
                        let tri = active_tris[t_idx];
                        let val_slice: &[f32] = if clip.is_some() {
                            &self.clip_vert_vals
                        } else {
                            values
                        };
                        let v = l[0] * val_slice[tri[0] as usize]
                            + l[1] * val_slice[tri[1] as usize]
                            + l[2] * val_slice[tri[2] as usize];
                        let scene_pos = self.scene.pos();
                        let wp = [
                            l[0] * scene_pos[tri[0] as usize][0]
                                + l[1] * scene_pos[tri[1] as usize][0]
                                + l[2] * scene_pos[tri[2] as usize][0],
                            l[0] * scene_pos[tri[0] as usize][1]
                                + l[1] * scene_pos[tri[1] as usize][1]
                                + l[2] * scene_pos[tri[2] as usize][1],
                            l[0] * scene_pos[tri[0] as usize][2]
                                + l[1] * scene_pos[tri[1] as usize][2]
                                + l[2] * scene_pos[tri[2] as usize][2],
                        ];
                        let orig = if clip.is_some() {
                            self.clip_orig_tri.get(t_idx).copied().flatten()
                        } else {
                            Some(t_idx)
                        };
                        let region_suffix = if let Some(ot) = orig {
                            if let Some(&lab) = display.tri_label.get(ot) {
                                if is3d {
                                    self.hover_boundary = Some(lab);
                                    self.boundary_names
                                        .get(&lab)
                                        .filter(|s| !s.is_empty())
                                        .map(|s| format!(" · {s}"))
                                } else {
                                    self.hover_domain = Some(lab);
                                    self.domain_names
                                        .get(&lab)
                                        .filter(|s| !s.is_empty())
                                        .map(|s| format!(" · {s}"))
                                }
                            } else {
                                None
                            }
                        } else if let Some(dom) =
                            self.clip_slice_domain.get(t_idx).copied().flatten()
                        {
                            self.hover_domain = Some(dom);
                            self.domain_names
                                .get(&dom)
                                .filter(|s| !s.is_empty())
                                .map(|s| format!(" · {s}"))
                        } else {
                            None
                        };
                        let val_str = format_probe_val(v, unit);
                        let coords = if is3d {
                            format!(
                                "({}, {}, {})",
                                format_coord(wp[0]),
                                format_coord(wp[1]),
                                format_coord(wp[2])
                            )
                        } else {
                            format!("({}, {})", format_coord(wp[0]), format_coord(wp[1]))
                        };
                        let suffix = region_suffix.unwrap_or_default();
                        out.probe = Some(format!("{title} = {val_str}  {coords}{suffix}"));
                    }
                }
                if is_click {
                    self.clicked_domain = self.hover_domain;
                }
            }
        }
        if is3d {
            draw_triad(&painter, rect, &self.cam, ink);
        } else {
            draw_axes_2d(&painter, rect, ink);
        }
        draw_scale_bar(&painter, rect, &self.cam, ink);

        // Top canvas banners (picking, preview stale, deformation exaggeration)
        let mut banner_y = 12.0;
        if picking {
            draw_banner(
                &painter,
                rect,
                banner_y,
                "Click a boundary in the model · Esc to cancel",
                accent_col,
                ink,
            );
            banner_y += 28.0;
        }
        if self.preview_stale {
            draw_banner(
                &painter,
                rect,
                banner_y,
                "Preview (not meshed) · Build mesh",
                rgb(tokens::ACTIVITY.get(ink.mode)),
                ink,
            );
            banner_y += 28.0;
        }
        if let Some(scale) = deform_badge_scale {
            let _ = banner_y;
            let text = if self.deformation_unscaled {
                "Deformation (not to scale)".to_string()
            } else if (scale - 1.0).abs() < 1e-3 {
                "Deformation ×1 (true scale)".to_string()
            } else {
                format!("Deformation ×{} (exaggerated)", format_scale(scale))
            };
            draw_banner(&painter, rect, banner_y, &text, accent_col, ink);
        }

        if let Some(text) = &out.probe {
            if let Some(h) = hover {
                let galley =
                    painter.layout_no_wrap(text.clone(), FontId::monospace(12.0), ink.text);
                let r = clamp_tooltip_rect(h, galley.size() + Vec2::new(10.0, 6.0), rect);
                painter.rect_filled(r, 4.0, with_alpha(ink.chip, 235));
                painter.rect_stroke(
                    r,
                    4.0,
                    Stroke::new(1.0, with_alpha(ink.text, 90)),
                    egui::StrokeKind::Inside,
                );
                painter.galley(r.min + Vec2::new(5.0, 3.0), galley, ink.text);
            }
        }
        if rect.width() >= 1120.0 {
            let hint = if is3d {
                "drag: rotate · right-drag: pan · right-click: menu · wheel: zoom · dbl-click: fit"
            } else {
                "drag: pan · right-click: menu · wheel: zoom · dbl-click: fit"
            };
            painter.text(
                rect.left_bottom() + Vec2::new(8.0, -6.0),
                Align2::LEFT_BOTTOM,
                hint,
                FontId::proportional(11.0),
                ink.muted,
            );
        }
        out
    }

    fn mixed_cell_corners_and_edges(ct: CellType) -> Option<(usize, &'static [[usize; 2]])> {
        const TET_EDGES: [[usize; 2]; 6] = [[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]];
        const PRISM_EDGES: [[usize; 2]; 9] = [
            [0, 1],
            [1, 2],
            [2, 0],
            [3, 4],
            [4, 5],
            [5, 3],
            [0, 3],
            [1, 4],
            [2, 5],
        ];
        const HEX_EDGES: [[usize; 2]; 12] = [
            [0, 1],
            [1, 2],
            [2, 3],
            [3, 0],
            [4, 5],
            [5, 6],
            [6, 7],
            [7, 4],
            [0, 4],
            [1, 5],
            [2, 6],
            [3, 7],
        ];
        match ct {
            CellType::Tet => Some((4, &TET_EDGES)),
            CellType::Prism => Some((6, &PRISM_EDGES)),
            CellType::Hex => Some((8, &HEX_EDGES)),
            _ => None,
        }
    }

    fn slice_mixed_cell_polygon(
        sm: &MixedDiscretisation,
        cell_idx: usize,
        cut: f32,
        ax: usize,
    ) -> Option<Vec<SlicePolyVert>> {
        let (n_corners, edges) = Self::mixed_cell_corners_and_edges(sm.cell_type(cell_idx))?;
        let vs = sm.cell(cell_idx);
        if vs.len() < n_corners {
            return None;
        }
        let corners = &vs[..n_corners];
        let mut pts = [[0.0_f32; 3]; 8];
        let mut ds = [0.0_f32; 8];
        let (mut has_neg, mut has_pos) = (false, false);
        for (i, &v) in corners.iter().enumerate() {
            let vi = v as usize;
            let p = [
                sm.points[3 * vi] as f32,
                sm.points[3 * vi + 1] as f32,
                sm.points[3 * vi + 2] as f32,
            ];
            let d = p[ax] - cut;
            pts[i] = p;
            ds[i] = d;
            if d < 0.0 {
                has_neg = true;
            } else {
                has_pos = true;
            }
        }
        if !has_neg || !has_pos {
            return None;
        }
        let mut max_edge_sq = 0.0_f32;
        for &[eu, ev] in edges {
            let (pu, pv) = (pts[eu], pts[ev]);
            let dx = pu[0] - pv[0];
            let dy = pu[1] - pv[1];
            let dz = pu[2] - pv[2];
            max_edge_sq = max_edge_sq.max(dx * dx + dy * dy + dz * dz);
        }
        let eps_sq = (1e-10 * max_edge_sq).max(1e-24);
        let mut poly: Vec<SlicePolyVert> = Vec::with_capacity(6);
        for &[eu, ev] in edges {
            if (ds[eu] < 0.0) == (ds[ev] < 0.0) {
                continue;
            }
            let (u, v) = (corners[eu] as usize, corners[ev] as usize);
            let t = ds[eu] / (ds[eu] - ds[ev]);
            let (pu, pv) = (pts[eu], pts[ev]);
            let pt = [
                pu[0] + t * (pv[0] - pu[0]),
                pu[1] + t * (pv[1] - pu[1]),
                pu[2] + t * (pv[2] - pu[2]),
            ];
            if poly.iter().any(|(q, _, _, _)| {
                let dx = pt[0] - q[0];
                let dy = pt[1] - q[1];
                let dz = pt[2] - q[2];
                dx * dx + dy * dy + dz * dz <= eps_sq
            }) {
                continue;
            }
            poly.push((pt, t, u, v));
        }
        if poly.len() < 3 {
            return None;
        }
        let (a1, a2) = ((ax + 1) % 3, (ax + 2) % 3);
        let inv_k = 1.0 / (poly.len() as f32);
        let c1: f32 = poly.iter().map(|(p, _, _, _)| p[a1]).sum::<f32>() * inv_k;
        let c2: f32 = poly.iter().map(|(p, _, _, _)| p[a2]).sum::<f32>() * inv_k;
        poly.sort_by(|(pa, _, _, _), (pb, _, _, _)| {
            let ang_a = (pa[a2] - c2).atan2(pa[a1] - c1);
            let ang_b = (pb[a2] - c2).atan2(pb[a1] - c1);
            ang_a.total_cmp(&ang_b)
        });
        Some(poly)
    }

    fn ensure_cell_bounds(&mut self, sm: &MixedDiscretisation) -> Arc<Vec<[f32; 6]>> {
        let sm_key = if self.slice_mesh_gen != 0 {
            self.slice_mesh_gen
        } else {
            mix(sm.n_cells() as u64, (sm.n_points() * 17 + sm.dim) as u64)
        };
        if self.tet_bounds_key != sm_key || self.tet_bounds.len() != sm.n_cells() {
            let bounds: Vec<[f32; 6]> = (0..sm.n_cells())
                .into_par_iter()
                .map(|c| {
                    let mut lo = [f32::INFINITY; 3];
                    let mut hi = [f32::NEG_INFINITY; 3];
                    for &vi in sm.cell(c) {
                        let vi = vi as usize;
                        for d in 0..3 {
                            let x = sm.points[3 * vi + d] as f32;
                            lo[d] = lo[d].min(x);
                            hi[d] = hi[d].max(x);
                        }
                    }
                    [lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]]
                })
                .collect();
            self.tet_bounds = Arc::new(bounds);
            self.tet_bounds_key = sm_key;
        }
        self.tet_bounds.clone()
    }

    #[allow(clippy::too_many_arguments)]
    fn rebuild_clip_mesh(
        &mut self,
        pts: &[[f32; 3]],
        tris: &[[u32; 3]],
        tri_colors: &[Color32],
        ax: usize,
        cut: f32,
        invert: bool,
        span: f32,
        slice_mesh: Option<Arc<MixedDiscretisation>>,
        slice_paint: Option<(&Paint, Option<usize>, &Ink)>,
    ) {
        let mut out_pts = pts.to_vec();
        let mut out_tris = Vec::with_capacity(tris.len());
        let mut out_colors = Vec::with_capacity(tris.len());
        let mut out_orig = Vec::with_capacity(tris.len());
        let mut out_dom = Vec::with_capacity(tris.len());
        let eps = 1e-6 * span;
        let sd = |p: &[f32; 3]| if invert { cut - p[ax] } else { p[ax] - cut };
        let lerp_p = |a: [f32; 3], b: [f32; 3], t: f32| {
            [
                a[0] + t * (b[0] - a[0]),
                a[1] + t * (b[1] - a[1]),
                a[2] + t * (b[2] - a[2]),
            ]
        };

        for (t_idx, &tri) in tris.iter().enumerate() {
            let ds = [
                sd(&pts[tri[0] as usize]),
                sd(&pts[tri[1] as usize]),
                sd(&pts[tri[2] as usize]),
            ];
            let inside = [ds[0] <= eps, ds[1] <= eps, ds[2] <= eps];
            let n_in = inside.iter().filter(|&&b| b).count();
            let col = tri_colors[t_idx];
            match n_in {
                0 => {}
                3 => {
                    out_tris.push(tri);
                    out_colors.push(col);
                    out_orig.push(Some(t_idx));
                    out_dom.push(None);
                }
                1 => {
                    let i0 = inside.iter().position(|&b| b).unwrap();
                    let i1 = (i0 + 1) % 3;
                    let i2 = (i0 + 2) % 3;
                    let (v0, v1, v2) = (tri[i0], tri[i1], tri[i2]);
                    let t01 = ds[i0] / (ds[i0] - ds[i1]);
                    let t02 = ds[i0] / (ds[i0] - ds[i2]);
                    let a = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v0 as usize], pts[v1 as usize], t01));
                    let b = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v0 as usize], pts[v2 as usize], t02));
                    out_tris.push([v0, a, b]);
                    out_colors.push(col);
                    out_orig.push(Some(t_idx));
                    out_dom.push(None);
                }
                2 => {
                    let o0 = inside.iter().position(|&b| !b).unwrap();
                    let i1 = (o0 + 1) % 3;
                    let i2 = (o0 + 2) % 3;
                    let (vo, v1, v2) = (tri[o0], tri[i1], tri[i2]);
                    let t1o = ds[i1] / (ds[i1] - ds[o0]);
                    let t2o = ds[i2] / (ds[i2] - ds[o0]);
                    let a = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v1 as usize], pts[vo as usize], t1o));
                    let b = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v2 as usize], pts[vo as usize], t2o));
                    out_tris.push([v1, v2, b]);
                    out_tris.push([v1, b, a]);
                    out_colors.extend([col, col]);
                    out_orig.extend([Some(t_idx), Some(t_idx)]);
                    out_dom.extend([None, None]);
                }
                _ => {}
            }
        }

        if let (Some(sm), Some((paint, iso, ink))) = (slice_mesh, slice_paint) {
            if sm.dim == 3 {
                type FlatSliceTri = ([f32; 3], [f32; 3], [f32; 3], i32, Color32);
                let bounds = self.ensure_cell_bounds(&sm);
                let cell_indices: Vec<usize> = (0..sm.n_cells()).collect();
                let chunks: Vec<Vec<FlatSliceTri>> = cell_indices
                    .par_chunks(1024)
                    .map(|chunk| {
                        let mut local = Vec::new();
                        for &c in chunk {
                            let b = bounds[c];
                            if b[ax + 3] < cut || b[ax] >= cut {
                                continue;
                            }
                            let Some(poly) = Self::slice_mixed_cell_polygon(&sm, c, cut, ax) else {
                                continue;
                            };
                            let lab = sm.cell_labels[c];
                            let base_col = regions::fill(paint.style(lab), ink.mode);
                            let col = if iso.is_some() && paint.slot(lab) != iso {
                                dim(base_col, ink.bg)
                            } else {
                                base_col
                            };
                            let p0 = poly[0].0;
                            for i in 1..(poly.len() - 1) {
                                local.push((p0, poly[i].0, poly[i + 1].0, lab, col));
                            }
                        }
                        local
                    })
                    .collect();
                for chunk in chunks {
                    for (p0, p1, p2, lab, col) in chunk {
                        let base_i = out_pts.len() as u32;
                        out_pts.extend([p0, p1, p2]);
                        out_tris.push([base_i, base_i + 1, base_i + 2]);
                        out_colors.push(col);
                        out_orig.push(None);
                        out_dom.push(Some(lab));
                    }
                }
            }
        }

        // Compact surviving vertices so unused culled points don't bloat Scene buffers
        let mut remap = vec![u32::MAX; out_pts.len()];
        let mut comp_pts = Vec::with_capacity(out_tris.len() * 2);
        for tri in &mut out_tris {
            for vi in tri.iter_mut() {
                let r = &mut remap[*vi as usize];
                if *r == u32::MAX {
                    *r = comp_pts.len() as u32;
                    comp_pts.push(out_pts[*vi as usize]);
                }
                *vi = *r;
            }
        }

        self.clip_pts = Arc::new(comp_pts);
        self.clip_tris = out_tris;
        self.clip_tri_colors = Arc::new(out_colors);
        self.clip_orig_tri = out_orig;
        self.clip_slice_domain = out_dom;
        self.clip_vert_colors = Arc::new(vec![]);
        self.clip_vert_vals = Arc::new(vec![]);
    }

    #[allow(clippy::too_many_arguments)]
    fn rebuild_clip_field(
        &mut self,
        pts: &[[f32; 3]],
        tris: &[[u32; 3]],
        values: &[f32],
        vert_colors: &[Color32],
        ax: usize,
        cut: f32,
        invert: bool,
        span_clip: f32,
        lo: f32,
        span: f32,
        cmap: Colormap,
    ) {
        let mut out_pts = pts.to_vec();
        let mut out_vals = values.to_vec();
        let mut out_colors = vert_colors.to_vec();
        let mut out_tris = Vec::with_capacity(tris.len());
        let mut out_orig = Vec::with_capacity(tris.len());
        let mut out_dom = Vec::with_capacity(tris.len());
        let eps = 1e-6 * span_clip;
        let sd = |p: &[f32; 3]| if invert { cut - p[ax] } else { p[ax] - cut };
        let lerp_p = |a: [f32; 3], b: [f32; 3], t: f32| {
            [
                a[0] + t * (b[0] - a[0]),
                a[1] + t * (b[1] - a[1]),
                a[2] + t * (b[2] - a[2]),
            ]
        };

        for (t_idx, &tri) in tris.iter().enumerate() {
            let ds = [
                sd(&pts[tri[0] as usize]),
                sd(&pts[tri[1] as usize]),
                sd(&pts[tri[2] as usize]),
            ];
            let inside = [ds[0] <= eps, ds[1] <= eps, ds[2] <= eps];
            let n_in = inside.iter().filter(|&&b| b).count();
            match n_in {
                0 => {}
                3 => {
                    out_tris.push(tri);
                    out_orig.push(Some(t_idx));
                    out_dom.push(None);
                }
                1 => {
                    let i0 = inside.iter().position(|&b| b).unwrap();
                    let i1 = (i0 + 1) % 3;
                    let i2 = (i0 + 2) % 3;
                    let (v0, v1, v2) = (tri[i0] as usize, tri[i1] as usize, tri[i2] as usize);
                    let t01 = ds[i0] / (ds[i0] - ds[i1]);
                    let t02 = ds[i0] / (ds[i0] - ds[i2]);
                    let a = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v0], pts[v1], t01));
                    let va = values[v0] + t01 * (values[v1] - values[v0]);
                    out_vals.push(va);
                    out_colors.push(cmap.sample((va - lo) / span));
                    let b = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v0], pts[v2], t02));
                    let vb = values[v0] + t02 * (values[v2] - values[v0]);
                    out_vals.push(vb);
                    out_colors.push(cmap.sample((vb - lo) / span));
                    out_tris.push([tri[i0], a, b]);
                    out_orig.push(Some(t_idx));
                    out_dom.push(None);
                }
                2 => {
                    let o0 = inside.iter().position(|&b| !b).unwrap();
                    let i1 = (o0 + 1) % 3;
                    let i2 = (o0 + 2) % 3;
                    let (vo, v1, v2) = (tri[o0] as usize, tri[i1] as usize, tri[i2] as usize);
                    let t1o = ds[i1] / (ds[i1] - ds[o0]);
                    let t2o = ds[i2] / (ds[i2] - ds[o0]);
                    let a = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v1], pts[vo], t1o));
                    let va = values[v1] + t1o * (values[vo] - values[v1]);
                    out_vals.push(va);
                    out_colors.push(cmap.sample((va - lo) / span));
                    let b = out_pts.len() as u32;
                    out_pts.push(lerp_p(pts[v2], pts[vo], t2o));
                    let vb = values[v2] + t2o * (values[vo] - values[v2]);
                    out_vals.push(vb);
                    out_colors.push(cmap.sample((vb - lo) / span));
                    out_tris.push([tri[i1], tri[i2], b]);
                    out_tris.push([tri[i1], b, a]);
                    out_orig.extend([Some(t_idx), Some(t_idx)]);
                    out_dom.extend([None, None]);
                }
                _ => {}
            }
        }

        if let (Some(sm), Some(sv)) = (self.slice_mesh.clone(), self.slice_values.clone()) {
            let np = sm.n_points();
            if sm.dim == 3 && sv.len() >= np {
                type FieldSliceTri = ([f32; 3], f32, [f32; 3], f32, [f32; 3], f32, i32);
                let bounds = self.ensure_cell_bounds(&sm);
                let cell_indices: Vec<usize> = (0..sm.n_cells()).collect();
                let chunks: Vec<Vec<FieldSliceTri>> = cell_indices
                    .par_chunks(1024)
                    .map(|chunk| {
                        let mut local = Vec::new();
                        for &c in chunk {
                            let b = bounds[c];
                            if b[ax + 3] < cut || b[ax] >= cut {
                                continue;
                            }
                            let Some(poly) = Self::slice_mixed_cell_polygon(&sm, c, cut, ax) else {
                                continue;
                            };
                            let lab = sm.cell_labels[c];
                            let eval_v = |(pt, t, u, v): SlicePolyVert| -> ([f32; 3], f32) {
                                (pt, sv[u] + t * (sv[v] - sv[u]))
                            };
                            let (p0, v0) = eval_v(poly[0]);
                            for i in 1..(poly.len() - 1) {
                                let (p1, v1) = eval_v(poly[i]);
                                let (p2, v2) = eval_v(poly[i + 1]);
                                local.push((p0, v0, p1, v1, p2, v2, lab));
                            }
                        }
                        local
                    })
                    .collect();
                for chunk in chunks {
                    for (p0, v0, p1, v1, p2, v2, lab) in chunk {
                        let base_i = out_pts.len() as u32;
                        out_pts.extend([p0, p1, p2]);
                        out_vals.extend([v0, v1, v2]);
                        out_colors.extend([
                            cmap.sample((v0 - lo) / span),
                            cmap.sample((v1 - lo) / span),
                            cmap.sample((v2 - lo) / span),
                        ]);
                        out_tris.push([base_i, base_i + 1, base_i + 2]);
                        out_orig.push(None);
                        out_dom.push(Some(lab));
                    }
                }
            }
        }

        // Compact surviving vertices so unused culled points don't bloat Scene buffers
        let mut remap = vec![u32::MAX; out_pts.len()];
        let mut comp_pts = Vec::with_capacity(out_tris.len() * 2);
        let mut comp_vals = Vec::with_capacity(out_tris.len() * 2);
        let mut comp_cols = Vec::with_capacity(out_tris.len() * 2);
        for tri in &mut out_tris {
            for vi in tri.iter_mut() {
                let r = &mut remap[*vi as usize];
                if *r == u32::MAX {
                    *r = comp_pts.len() as u32;
                    comp_pts.push(out_pts[*vi as usize]);
                    comp_vals.push(out_vals[*vi as usize]);
                    comp_cols.push(out_colors[*vi as usize]);
                }
                *vi = *r;
            }
        }

        self.clip_pts = Arc::new(comp_pts);
        self.clip_tris = out_tris;
        self.clip_vert_vals = Arc::new(comp_vals);
        self.clip_vert_colors = Arc::new(comp_cols);
        self.clip_orig_tri = out_orig;
        self.clip_slice_domain = out_dom;
        self.clip_tri_colors = Arc::new(vec![]);
    }

    /// One row of the legend in `r`: swatch (hatch included), material, the region numbers; a click isolates the row (or brings everything back).
    fn legend_row(
        &mut self,
        ui: &mut Ui,
        painter: &egui::Painter,
        r: Rect,
        row: &regions::Row,
        ink: &Ink,
        salt: &str,
    ) {
        let id = egui::Id::unique(salt).with(row.slot);
        let resp = ui.interact(r, id, Sense::click());
        let on = self.isolate == Some(row.slot);
        let label = if row.labels.len() == 1 {
            row.name.clone()
        } else {
            format!("{} ({} regions)", row.name, row.labels.len())
        };
        resp.widget_info(|| {
            WidgetInfo::selected(Role::Button, true, on, format!("Show only {label}"))
        });
        if resp.clicked() {
            self.isolate = if on { None } else { Some(row.slot) };
        }
        if on || resp.hovered() {
            painter.rect_filled(r, 4.0, with_alpha(ink.text, if on { 40 } else { 20 }));
        }
        if on {
            painter.rect_stroke(r, 4.0, Stroke::new(2.0, ink.line), egui::StrokeKind::Inside);
        }
        // the swatch is drawn the way the canvas draws the slot, hatch included
        let sw = Rect::from_min_size(
            r.min + Vec2::new(6.0, (r.height() - 14.0) / 2.0),
            Vec2::splat(14.0),
        );
        let style = row.style;
        painter.rect_filled(sw, 2.0, regions::fill(style, ink.mode));
        if matches!(style, Style::Hatched(_) | Style::Pml(_)) {
            let p = painter.with_clip_rect(sw);
            hatch_triangle(
                &p,
                [sw.left_top(), sw.right_top(), sw.left_bottom()],
                4.0,
                Stroke::new(1.0, ink.text),
            );
            hatch_triangle(
                &p,
                [sw.right_top(), sw.right_bottom(), sw.left_bottom()],
                4.0,
                Stroke::new(1.0, ink.text),
            );
        }
        painter.rect_stroke(
            sw,
            2.0,
            Stroke::new(1.0, with_alpha(ink.text, 120)),
            egui::StrokeKind::Inside,
        );
        let ids = row
            .labels
            .iter()
            .take(4)
            .map(|l| l.to_string())
            .collect::<Vec<_>>()
            .join(", ")
            + if row.labels.len() > 4 { "…" } else { "" };
        let name = crate::fmt::ellipsize(&row.name, 16);
        painter.text(
            Pos2::new(sw.right() + 8.0, r.center().y),
            Align2::LEFT_CENTER,
            name,
            FontId::proportional(12.5),
            ink.text,
        );
        painter.text(
            Pos2::new(r.right() - 6.0, r.center().y),
            Align2::RIGHT_CENTER,
            ids,
            FontId::monospace(11.0),
            ink.muted,
        );
        let _ = resp.on_hover_text(format!(
            "{label}: region {}\nClick to show only this; click again to show all.",
            row.labels
                .iter()
                .map(|l| l.to_string())
                .collect::<Vec<_>>()
                .join(", ")
        ));
    }

    /// Every row of the legend in a window that scrolls (the card of the canvas shows 12 and "N more"): the same rows, the same click to isolate.
    fn legend_list(&mut self, ui: &mut Ui, rect: Rect, paint: &Paint, ink: &Ink) {
        let mut open = true;
        let max_h = (rect.height() - 90.0).max(120.0);
        egui::Window::new("All regions")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .default_pos(Pos2::new(
                (rect.right() - 280.0).max(rect.left() + 8.0),
                rect.top() + 10.0,
            ))
            .show(ui.ctx(), |ui| {
                ui.set_width(260.0);
                ui.label(
                    egui::RichText::new(format!(
                        "{} colour rows; click one to show only it",
                        paint.rows.len()
                    ))
                    .weak()
                    .size(12.0),
                );
                egui::ScrollArea::vertical()
                    .max_height(max_h)
                    .show(ui, |ui| {
                        for row in &paint.rows {
                            let (r, _) = ui.allocate_exact_size(
                                Vec2::new(ui.available_width(), 22.0),
                                Sense::hover(),
                            );
                            let painter = ui.painter().clone();
                            self.legend_row(ui, &painter, r, row, ink, "nyx-legend-list-row");
                        }
                    });
            });
        if !open {
            self.legend_all = false;
        }
    }

    /// The legend of the regions at the top right of the canvas (2D): one row per colour slot with the regions that share it. A click on a row
    /// isolates it (the others fade, the row keeps an outline); a click on the same row, or on the empty canvas, brings everything back.
    fn legend(
        &mut self,
        ui: &mut Ui,
        canvas: &egui::Response,
        rect: Rect,
        paint: &Paint,
        ink: &Ink,
    ) {
        const ROW: f32 = 22.0;
        const SHOWN: usize = 12;
        let shown = paint.rows.len().min(SHOWN);
        let more = paint.rows.len() - shown;
        let width = 220.0f32.min(rect.width() - 20.0);
        if width < 120.0 {
            return;
        }
        let height = (shown as f32 + if more > 0 { 1.0 } else { 0.0 }) * ROW + 8.0;
        let card = Rect::from_min_size(
            Pos2::new(rect.right() - width - 10.0, rect.top() + 10.0),
            Vec2::new(width, height.min(rect.height() - 20.0)),
        );
        let painter = ui.painter_at(rect);
        painter.rect_filled(card, 6.0, with_alpha(ink.chip, 235));
        painter.rect_stroke(
            card,
            6.0,
            Stroke::new(1.0, with_alpha(ink.text, 90)),
            egui::StrokeKind::Inside,
        );
        for (i, row) in paint.rows.iter().take(shown).enumerate() {
            let r = Rect::from_min_size(
                card.min + Vec2::new(4.0, 4.0 + i as f32 * ROW),
                Vec2::new(width - 8.0, ROW),
            );
            if r.bottom() > card.bottom() {
                break;
            }
            self.legend_row(ui, &painter, r, row, ink, "nyx-legend-row");
        }
        if more > 0 {
            let r = Rect::from_min_size(
                card.min + Vec2::new(4.0, 4.0 + shown as f32 * ROW),
                Vec2::new(width - 8.0, ROW),
            );
            if r.bottom() <= card.bottom() {
                let resp = ui.interact(r, egui::Id::unique("nyx-legend-more"), Sense::click());
                resp.widget_info(|| {
                    WidgetInfo::labeled(
                        Role::Button,
                        true,
                        format!("Show all {} colour rows", paint.rows.len()),
                    )
                });
                if resp.hovered() {
                    painter.rect_filled(r, 4.0, with_alpha(ink.text, 20));
                }
                painter.text(
                    Pos2::new(r.left() + 8.0, r.center().y),
                    Align2::LEFT_CENTER,
                    format!("{more} more…"),
                    FontId::proportional(12.5),
                    ink.text,
                );
                if resp.clicked() {
                    self.legend_all = true;
                }
                let _ = resp.on_hover_text("Click to list every row of the legend.");
            }
        }
        if self.legend_all && more > 0 {
            self.legend_list(ui, rect, paint, ink);
        }
        // a click on the empty canvas (not on a row) clears the isolation
        if canvas.clicked()
            && self.isolate.is_some()
            && canvas
                .interact_pointer_pos()
                .is_some_and(|p| !card.contains(p))
        {
            self.isolate = None;
        }
    }
}

/// Lines of the hatch are this many pixels apart (plan section 5).
const HATCH_SPACING: f32 = 6.0;

/// A colour faded towards the canvas colour: what a region that is not isolated looks like.
fn dim(c: Color32, bg: Color32) -> Color32 {
    let m = |a: u8, b: u8| (f32::from(a) * 0.22 + f32::from(b) * 0.78).round() as u8;
    Color32::from_rgb(m(c.r(), bg.r()), m(c.g(), bg.g()), m(c.b(), bg.b()))
}

/// A region number on a chip in the colour of the canvas, so that the number reads the same on every region colour.
fn chip(painter: &egui::Painter, at: Pos2, text: &str, ink: &Ink) {
    let galley = painter.layout_no_wrap(text.to_string(), FontId::proportional(12.0), ink.text);
    let r = Rect::from_center_size(at, Vec2::new(galley.size().x.max(10.0) + 10.0, 18.0));
    painter.rect_filled(r, 9.0, ink.chip);
    painter.rect_stroke(
        r,
        9.0,
        Stroke::new(1.0, with_alpha(ink.text, 140)),
        egui::StrokeKind::Inside,
    );
    painter.galley(r.center() - galley.size() / 2.0, galley, ink.text);
}

/// 1 px lines at 45 degrees, `spacing` apart on one grid for the whole canvas (so neighbouring triangles join their lines), clipped to the triangle.
pub(crate) fn hatch_triangle(
    painter: &egui::Painter,
    tri: [Pos2; 3],
    spacing: f32,
    stroke: Stroke,
) {
    for s in hatch_segments(tri, spacing) {
        painter.line_segment(s, stroke);
    }
}

/// The segments of `hatch_triangle`.
fn hatch_segments(tri: [Pos2; 3], spacing: f32) -> Vec<[Pos2; 2]> {
    let mut out = vec![];
    let f = |p: Pos2| (p.x + p.y) * std::f32::consts::FRAC_1_SQRT_2;
    let fv = [f(tri[0]), f(tri[1]), f(tri[2])];
    let (lo, hi) = (fv[0].min(fv[1]).min(fv[2]), fv[0].max(fv[1]).max(fv[2]));
    if !(lo.is_finite() && hi.is_finite()) {
        return out;
    }
    let (k0, k1) = ((lo / spacing).ceil() as i64, (hi / spacing).floor() as i64);
    if k1 < k0 || k1 - k0 > 4000 {
        return out; // a triangle that spans no line, or one far larger than the screen
    }
    for k in k0..=k1 {
        let u = k as f32 * spacing;
        let mut pts = [Pos2::ZERO; 2];
        let mut n = 0;
        for (i, j) in [(0, 1), (1, 2), (2, 0)] {
            let (a, b) = (fv[i], fv[j]);
            // half-open on the value, so a line through a vertex is not counted twice
            if ((a <= u && b > u) || (b <= u && a > u)) && n < 2 {
                let t = (u - a) / (b - a);
                pts[n] = tri[i] + (tri[j] - tri[i]) * t;
                n += 1;
            }
        }
        if n == 2 {
            out.push(pts);
        }
    }
    out
}

/// The edges of the triangles of one slot that belong to exactly one of them: the outline of the regions of that slot.
fn slot_outline(view: &ViewMesh, paint: &Paint, slot: usize) -> Vec<[u32; 2]> {
    let mut count: HashMap<(u32, u32), u8> = HashMap::new();
    for (tri, &lab) in view.tris.iter().zip(&view.tri_label) {
        if paint.slot(lab) != Some(slot) {
            continue;
        }
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            let (p, q) = (tri[a].min(tri[b]), tri[a].max(tri[b]));
            let c = count.entry((p, q)).or_insert(0);
            *c = c.saturating_add(1);
        }
    }
    let mut out: Vec<[u32; 2]> = count
        .into_iter()
        .filter(|(_, c)| *c == 1)
        .map(|((p, q), _)| [p, q])
        .collect();
    out.sort_unstable();
    out
}

/// Where the number chip of each region (2D) sits: the triangle of the region whose middle is nearest to the mean of all of its middles.
fn region_anchors(view: &ViewMesh) -> Vec<(i32, [f32; 3])> {
    let mut acc: HashMap<i32, Vec<[f32; 3]>> = HashMap::new();
    for (tri, &lab) in view.tris.iter().zip(&view.tri_label) {
        let (a, b, c) = (
            view.points[tri[0] as usize],
            view.points[tri[1] as usize],
            view.points[tri[2] as usize],
        );
        acc.entry(lab).or_default().push([
            (a[0] + b[0] + c[0]) / 3.0,
            (a[1] + b[1] + c[1]) / 3.0,
            (a[2] + b[2] + c[2]) / 3.0,
        ]);
    }
    nearest_to_mean(acc)
}

/// Where the number of every boundary is written: the surface triangle (3D) or segment (2D) whose middle is nearest to
/// the mean of all of that boundary's middles, in world coordinates.
fn label_anchors(view: &ViewMesh) -> Vec<(i32, [f32; 3])> {
    let mut acc: HashMap<i32, Vec<[f32; 3]>> = HashMap::new();
    if view.dim == 3 {
        for (tri, &lab) in view.tris.iter().zip(&view.tri_label) {
            let (a, b, c) = (
                view.points[tri[0] as usize],
                view.points[tri[1] as usize],
                view.points[tri[2] as usize],
            );
            acc.entry(lab).or_default().push([
                (a[0] + b[0] + c[0]) / 3.0,
                (a[1] + b[1] + c[1]) / 3.0,
                (a[2] + b[2] + c[2]) / 3.0,
            ]);
        }
    } else {
        for (seg, &lab) in view.segs.iter().zip(&view.seg_label) {
            let (a, b) = (view.points[seg[0] as usize], view.points[seg[1] as usize]);
            acc.entry(lab).or_default().push([
                (a[0] + b[0]) / 2.0,
                (a[1] + b[1]) / 2.0,
                (a[2] + b[2]) / 2.0,
            ]);
        }
    }
    nearest_to_mean(acc)
}

/// For every label the one of its points that is nearest to the mean of all of them, in label order.
fn nearest_to_mean(acc: HashMap<i32, Vec<[f32; 3]>>) -> Vec<(i32, [f32; 3])> {
    let mut out: Vec<(i32, [f32; 3])> = acc
        .into_iter()
        .map(|(lab, pts)| {
            let n = pts.len() as f32;
            let mean = pts.iter().fold([0.0f32; 3], |s, p| {
                [s[0] + p[0] / n, s[1] + p[1] / n, s[2] + p[2] / n]
            });
            let d2 = |p: &[f32; 3]| {
                (p[0] - mean[0]).powi(2) + (p[1] - mean[1]).powi(2) + (p[2] - mean[2]).powi(2)
            };
            let best = pts
                .iter()
                .min_by(|a, b| d2(a).total_cmp(&d2(b)))
                .copied()
                .unwrap_or(mean);
            (lab, best)
        })
        .collect();
    out.sort_by_key(|o| o.0);
    out
}

fn point_kept_by_clip(p: [f32; 3], clip: Option<(usize, f32, bool, f32)>) -> bool {
    let Some((ax, cut, invert, span)) = clip else {
        return true;
    };
    let d = if invert { cut - p[ax] } else { p[ax] - cut };
    d <= 1e-6 * span
}

fn blend_color(a: Color32, b: Color32, t: f32) -> Color32 {
    let t = t.clamp(0.0, 1.0);
    let m = |u: u8, v: u8| (f32::from(u) * (1.0 - t) + f32::from(v) * t).round() as u8;
    rgb([m(a.r(), b.r()), m(a.g(), b.g()), m(a.b(), b.b())])
}

#[allow(clippy::too_many_arguments)]
fn mesh_tri_color(
    lab: i32,
    is3d: bool,
    bc_colors: &HashMap<i32, Color32>,
    selected: &[i32],
    ext_hl_bnd: &[i32],
    ext_hl_dom: &[i32],
    iso: Option<usize>,
    paint: &Paint,
    ink: &Ink,
    accent: Color32,
) -> Color32 {
    if is3d {
        let base = match bc_colors.get(&lab) {
            Some(c) => *c,
            None => {
                let c = regions::fill(paint.style(lab), ink.mode);
                if iso.is_some() && paint.slot(lab) != iso {
                    dim(c, ink.bg)
                } else {
                    c
                }
            }
        };
        if selected.contains(&lab) {
            blend_color(base, accent, 0.55)
        } else if ext_hl_bnd.contains(&lab) {
            blend_color(base, ink.text, 0.25)
        } else {
            base
        }
    } else {
        let c = regions::fill(paint.style(lab), ink.mode);
        let c = if iso.is_some() && paint.slot(lab) != iso {
            dim(c, ink.bg)
        } else {
            c
        };
        if ext_hl_dom.contains(&lab) {
            blend_color(c, ink.text, 0.18)
        } else {
            c
        }
    }
}

fn draw_boundary_outline_3d(
    painter: &egui::Painter,
    view: &ViewMesh,
    screen: &[Pos2],
    depth: &[f32],
    zmask: Option<&DepthMask>,
    labels: &[(i32, Stroke)],
) {
    let dspan = zmask.map_or(1.0, |m| m.depth_span());
    for &(lab, stroke) in labels {
        let mut counts: HashMap<(u32, u32), u8> = HashMap::new();
        for (tri, &tl) in view.tris.iter().zip(&view.tri_label) {
            if tl != lab {
                continue;
            }
            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                let (u, v) = (tri[a].min(tri[b]), tri[a].max(tri[b]));
                let e = counts.entry((u, v)).or_insert(0);
                *e = e.saturating_add(1);
            }
        }
        for ((u, v), cnt) in counts {
            if cnt == 1 {
                let (ua, va) = (u as usize, v as usize);
                if let Some(zm) = zmask {
                    if !zm.is_edge_visible(
                        screen[ua],
                        depth[ua],
                        screen[va],
                        depth[va],
                        0.015 * dspan,
                    ) {
                        continue;
                    }
                }
                painter.line_segment([screen[ua], screen[va]], stroke);
            }
        }
    }
}

fn undeformed_edges_3d(view: &ViewMesh) -> Vec<[u32; 2]> {
    let mut edge_labs: HashMap<(u32, u32), (i32, u8)> = HashMap::new();
    for (tri, &lab) in view.tris.iter().zip(&view.tri_label) {
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            let (u, v) = (tri[a].min(tri[b]), tri[a].max(tri[b]));
            edge_labs
                .entry((u, v))
                .and_modify(|(prev_lab, diff)| {
                    if *prev_lab != lab {
                        *diff = 2;
                    } else if *diff == 0 {
                        *diff = 1;
                    }
                })
                .or_insert((lab, 0));
        }
    }
    let mut out: Vec<[u32; 2]> = edge_labs
        .into_iter()
        .filter(|(_, (_, kind))| *kind == 0 || *kind == 2)
        .map(|((u, v), _)| [u, v])
        .collect();
    if out.is_empty() && view.tris.len() <= 2000 {
        for tri in &view.tris {
            for (a, b) in [(0, 1), (1, 2), (2, 0)] {
                out.push([tri[a].min(tri[b]), tri[a].max(tri[b])]);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

fn pick_boundary_2d(screen: &[Pos2], view: &ViewMesh, p: Pos2) -> Option<i32> {
    let mut best: Option<(f32, i32)> = None;
    for (seg, &lab) in view.segs.iter().zip(&view.seg_label) {
        let d = dist_to_segment(p, screen[seg[0] as usize], screen[seg[1] as usize]);
        if d < 12.0 && best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, lab));
        }
    }
    best.map(|b| b.1)
}

/// Boundary number under the screen position `p`: the nearest segment within 12 pixels (2D) or the front-most surface
/// triangle (3D), using the screen positions of the last drawn frame.
#[allow(dead_code)]
fn pick_boundary(scene: &Scene, view: &ViewMesh, p: Pos2) -> Option<i32> {
    let screen = scene.screen();
    if view.dim == 2 {
        pick_boundary_2d(screen, view, p)
    } else {
        scene.pick(&view.tris, p).map(|(t, _, _)| view.tri_label[t])
    }
}

fn format_probe_val(v: f32, unit: &str) -> String {
    if unit.is_empty() {
        format_value(v)
    } else {
        crate::fmt::si(v as f64, unit).trim().to_string()
    }
}

fn format_coord(v: f32) -> String {
    if v.abs() < 1e-12 {
        "0".into()
    } else if v.abs() >= 1e-3 && v.abs() < 1e4 {
        format!("{v:.3}")
    } else {
        format!("{v:.3e}")
    }
}

fn format_scale(s: f32) -> String {
    if s.abs() > 0.0 && (s.abs() >= 1000.0 || s.abs() < 0.01) {
        format!("{s:.2e}")
    } else if (s - s.round()).abs() < 1e-3 && s.abs() < 1e5 {
        format!("{s:.0}")
    } else {
        let t = format!("{s:.2}");
        t.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

fn clamp_tooltip_rect(h: Pos2, size: Vec2, rect: Rect) -> Rect {
    let mut pos = h + Vec2::new(14.0, 14.0);
    if pos.x + size.x > rect.right() - 4.0 {
        pos.x = h.x - 14.0 - size.x;
    }
    if pos.y + size.y > rect.bottom() - 4.0 {
        pos.y = h.y - 14.0 - size.y;
    }
    let min_x = rect.left() + 4.0;
    let max_x = (rect.right() - size.x - 4.0).max(min_x);
    let min_y = rect.top() + 4.0;
    let max_y = (rect.bottom() - size.y - 4.0).max(min_y);
    pos.x = pos.x.clamp(min_x, max_x);
    pos.y = pos.y.clamp(min_y, max_y);
    Rect::from_min_size(pos, size)
}

fn draw_banner(
    painter: &egui::Painter,
    rect: Rect,
    y_offset: f32,
    text: &str,
    border: Color32,
    ink: &Ink,
) {
    let galley = painter.layout_no_wrap(text.to_string(), FontId::proportional(12.5), ink.text);
    let sz = galley.size() + Vec2::new(18.0, 8.0);
    let x = (rect.center().x - sz.x * 0.5).clamp(
        rect.left() + 8.0,
        (rect.right() - sz.x - 8.0).max(rect.left() + 8.0),
    );
    let y = (rect.top() + y_offset).min((rect.bottom() - sz.y - 8.0).max(rect.top() + 4.0));
    let r = Rect::from_min_size(Pos2::new(x, y), sz);
    painter.rect_filled(r, 12.0, with_alpha(ink.chip, 240));
    painter.rect_stroke(r, 12.0, Stroke::new(1.2, border), egui::StrokeKind::Inside);
    painter.galley(r.min + Vec2::new(9.0, 4.0), galley, ink.text);
}

struct ColorbarSpec<'a> {
    range: (f32, f32),
    cmap: Colormap,
    unit: &'a str,
    title: &'a str,
    boundary_mode: crate::state::BoundaryDisplayMode,
}

fn draw_colorbar(painter: &egui::Painter, rect: Rect, spec: &ColorbarSpec<'_>, ink: &Ink) {
    let ColorbarSpec {
        range,
        cmap,
        unit,
        title,
        boundary_mode,
    } = *spec;
    let w = 16.0;
    let bar = Rect::from_min_max(
        Pos2::new(rect.right() - 90.0, rect.top() + 40.0),
        Pos2::new(rect.right() - 90.0 + w, rect.bottom() - 60.0),
    );
    if bar.height() < 40.0 {
        return;
    }
    let n = 64;
    let mut mesh = Mesh::default();
    for i in 0..=n {
        let t = i as f32 / n as f32;
        let y = bar.bottom() - t * bar.height();
        let c = cmap.sample(t);
        mesh.vertices.push(Vertex {
            pos: Pos2::new(bar.left(), y),
            uv: WHITE_UV,
            color: c,
        });
        mesh.vertices.push(Vertex {
            pos: Pos2::new(bar.right(), y),
            uv: WHITE_UV,
            color: c,
        });
        if i > 0 {
            let b = (2 * i) as u32;
            mesh.indices
                .extend_from_slice(&[b - 2, b - 1, b, b - 1, b + 1, b]);
        }
    }
    painter.add(Shape::mesh(mesh));
    painter.rect_stroke(
        bar,
        0.0,
        Stroke::new(1.0, ink.muted),
        egui::StrokeKind::Outside,
    );
    let font = FontId::monospace(11.0);
    let txt = ink.text;
    for (i, t) in [0.0f32, 0.25, 0.5, 0.75, 1.0].iter().enumerate() {
        let v = range.0 + (range.1 - range.0) * t;
        let y = bar.bottom() - t * bar.height();
        painter.line_segment(
            [Pos2::new(bar.right(), y), Pos2::new(bar.right() + 4.0, y)],
            Stroke::new(1.0, txt),
        );
        let _ = i;
        painter.text(
            Pos2::new(bar.right() + 6.0, y),
            Align2::LEFT_CENTER,
            format_value(v),
            font.clone(),
            txt,
        );
    }
    let header = if unit.is_empty() {
        title.to_string()
    } else {
        format!("{title} [{unit}]")
    };
    painter.text(
        Pos2::new(bar.left(), bar.top() - 18.0),
        Align2::LEFT_BOTTOM,
        header,
        FontId::proportional(12.0),
        ink.text,
    );
    match boundary_mode {
        crate::state::BoundaryDisplayMode::None => {}
        crate::state::BoundaryDisplayMode::PerMaterial => {
            painter.text(
                Pos2::new(bar.left(), bar.bottom() + 10.0),
                Align2::LEFT_TOP,
                "Per-material",
                FontId::proportional(11.0),
                rgb(tokens::SUCCESS.get(ink.mode)),
            );
        }
        crate::state::BoundaryDisplayMode::Smoothed => {
            let text_col = rgb(tokens::ACTIVITY_TEXT.get(ink.mode));
            let border_col = rgb(tokens::ACTIVITY.get(ink.mode));
            let galley =
                painter.layout_no_wrap("smoothed".into(), FontId::proportional(11.0), text_col);
            let pad = Vec2::new(6.0, 2.0);
            let pill = Rect::from_min_size(
                Pos2::new(bar.left(), bar.bottom() + 8.0),
                galley.size() + pad * 2.0,
            );
            painter.rect_filled(pill, 4.0, rgb(tokens::ACTIVITY_TINT.get(ink.mode)));
            painter.rect_stroke(
                pill,
                4.0,
                Stroke::new(1.0, border_col),
                egui::StrokeKind::Inside,
            );
            painter.galley(pill.min + pad, galley, text_col);
        }
    }
}

pub fn format_value(v: f32) -> String {
    if v == 0.0 {
        "0".into()
    } else if v.abs() >= 1e4 || v.abs() < 1e-2 {
        format!("{v:.3e}")
    } else {
        format!("{v:.4}")
    }
}

fn draw_arrow(painter: &egui::Painter, from: Pos2, to: Pos2, stroke: Stroke, head_len: f32) {
    painter.line_segment([from, to], stroke);
    let d = to - from;
    let len = d.length();
    if len <= 4.0 {
        return;
    }
    let dir = d / len;
    let perp = Vec2::new(-dir.y, dir.x);
    let hl = head_len.min(len * 0.45);
    let base = to - dir * hl;
    let wing = perp * (hl * 0.45);
    painter.line_segment([to, base + wing], stroke);
    painter.line_segment([to, base - wing], stroke);
}

fn draw_axes_2d(painter: &egui::Painter, rect: Rect, ink: &Ink) {
    let o = rect.left_bottom() + Vec2::new(22.0, -34.0);
    for (dir, idx, name) in [
        (Vec2::new(28.0, 0.0), 0, "x"),
        (Vec2::new(0.0, -28.0), 2, "z"),
    ] {
        let base_col = crate::theme::axis_colour(idx);
        let col = if ink.mode == crate::tokens::Mode::Light {
            shade(base_col, 0.4)
        } else {
            base_col
        };
        let tip = o + dir;
        draw_arrow(painter, o, tip, Stroke::new(1.8, col), 6.0);
        painter.text(
            tip + dir.normalized() * 8.0,
            Align2::CENTER_CENTER,
            name,
            FontId::proportional(12.0),
            col,
        );
    }
}

fn draw_triad(painter: &egui::Painter, rect: Rect, cam: &Camera, ink: &Ink) {
    let o = rect.left_bottom() + Vec2::new(46.0, -46.0);
    let mut c2 = cam.clone();
    c2.center = [0.0; 3];
    c2.pan = Vec2::ZERO;
    c2.zoom = 1.0;
    c2.base_scale = 30.0;
    for (axis, col, name) in [
        ([1.0, 0.0, 0.0], crate::theme::axis_colour(0), "x"),
        ([0.0, 1.0, 0.0], crate::theme::axis_colour(1), "y"),
        ([0.0, 0.0, 1.0], crate::theme::axis_colour(2), "z"),
    ] {
        // the axis colours are the convention (x red, y green, z blue); on a light canvas they are darkened to stay readable
        let col = if ink.mode == crate::tokens::Mode::Light {
            shade(col, 0.4)
        } else {
            col
        };
        let (p, _) = c2.project(axis, Pos2::ZERO);
        let tip = o + p.to_vec2();
        draw_arrow(painter, o, tip, Stroke::new(2.0, col), 6.0);
        if p.to_vec2().length() > 1e-3 {
            painter.text(
                tip + (p.to_vec2().normalized() * 8.0),
                Align2::CENTER_CENTER,
                name,
                FontId::proportional(12.0),
                col,
            );
        }
    }
}

fn draw_scale_bar(painter: &egui::Painter, rect: Rect, cam: &Camera, ink: &Ink) {
    let px_per_m = cam.base_scale * cam.zoom;
    if !(px_per_m.is_finite() && px_per_m > 0.0) || rect.width() < 220.0 {
        return;
    }
    let target_world = 90.0 / px_per_m;
    let exp = target_world.log10().floor();
    let base = 10f32.powf(exp);
    let mut best_len = base;
    let mut best_err = f32::INFINITY;
    for mult in [1.0f32, 2.0, 5.0, 10.0] {
        let px = mult * base * px_per_m;
        if (36.0..=150.0).contains(&px) {
            let err = (px - 90.0).abs();
            if err < best_err {
                best_err = err;
                best_len = mult * base;
            }
        }
    }
    let bar_px = (best_len * px_per_m).clamp(36.0, 150.0);
    let label = crate::fmt::si(best_len as f64, "m").trim().to_string();
    let x0 = rect.left() + 96.0;
    let y = rect.bottom() - 28.0;
    if x0 + bar_px > rect.right() - 20.0 {
        return;
    }
    let stroke = Stroke::new(1.5, ink.text);
    painter.line_segment([Pos2::new(x0, y), Pos2::new(x0 + bar_px, y)], stroke);
    painter.line_segment([Pos2::new(x0, y - 4.0), Pos2::new(x0, y + 4.0)], stroke);
    painter.line_segment(
        [
            Pos2::new(x0 + bar_px, y - 4.0),
            Pos2::new(x0 + bar_px, y + 4.0),
        ],
        stroke,
    );
    text_halo(
        painter,
        Pos2::new(x0 + bar_px * 0.5, y - 10.0),
        &label,
        ink.text,
        ink.bg,
        11.0,
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn picking_finds_boundaries_in_2d_and_3d() {
        let p = femcore::meshing::geomdrive::plate(2.0, 1.0, 0.5).unwrap();
        let pm = MixedDiscretisation::from_simplex_mesh(&p.mesh).unwrap();
        let view = ViewMesh::from_mixed(&pm);
        let mut cam = Camera::default();
        cam.fit(view.bbox, Vec2::new(800.0, 600.0), false, 0.0);
        let c = Pos2::new(400.0, 300.0);
        let mut sc = Scene::default();
        let data = |v: &ViewMesh| SceneData {
            pos: Arc::new(v.points.clone()),
            colors: Colors::PerTri(Arc::new(vec![Color32::GRAY; v.tris.len()])),
        };
        sc.update(1, || data(&view), &view.tris, &cam, c);
        // a point on the left edge (x = 0, second axis 0.5) is the boundary of x = 0, the bottom edge midpoint the boundary of z = 0
        let left = cam.project([0.0, 0.5, 0.0], c).0;
        assert_eq!(
            pick_boundary(&sc, &view, left + Vec2::new(3.0, 0.0)),
            Some(p.xmin[0])
        );
        let bottom = cam.project([1.0, 0.0, 0.0], c).0;
        assert_eq!(
            pick_boundary(&sc, &view, bottom + Vec2::new(0.0, -3.0)),
            Some(p.zmin[0])
        );
        let far = cam.project([1.0, 0.5, 0.0], c).0;
        assert_eq!(pick_boundary(&sc, &view, far), None);

        let b = femcore::meshing::geomdrive::block(1.0, 1.0, 1.0, 0.5, 2).unwrap();
        let bm = MixedDiscretisation::from_simplex_mesh(&b.mesh).unwrap();
        let v3 = ViewMesh::from_mixed(&bm);
        let mut cam = Camera::default();
        cam.fit(v3.bbox, Vec2::new(800.0, 600.0), true, 0.0);
        // looking from above (pitch 90 deg) the nearest facet at the centre is the top face (z = lz)
        cam.pitch = std::f32::consts::FRAC_PI_2;
        cam.yaw = 0.0;
        let mut sc = Scene::default();
        sc.update(2, || data(&v3), &v3.tris, &cam, c);
        let top = cam.project([0.5, 0.5, 1.0], c).0;
        assert_eq!(pick_boundary(&sc, &v3, top), Some(b.zmax[0]));
    }

    #[test]
    fn label_anchors_sit_on_the_boundaries() {
        let p = femcore::meshing::geomdrive::plate(2.0, 1.0, 0.5).unwrap();
        let pm = MixedDiscretisation::from_simplex_mesh(&p.mesh).unwrap();
        let view = ViewMesh::from_mixed(&pm);
        let a = label_anchors(&view);
        let mut labels: Vec<i32> = a.iter().map(|x| x.0).collect();
        labels.sort();
        assert_eq!(labels, pm.boundary_labels());
        // the boundary of x = 0 is anchored at x = 0, the boundary of x = lx at x = lx
        let at = |l: i32| a.iter().find(|x| x.0 == l).unwrap().1;
        assert!(at(p.xmin[0])[0].abs() < 1e-6 && (at(p.xmax[0])[0] - 2.0).abs() < 1e-6);
    }
}

#[cfg(test)]
mod region_tests {
    use super::*;
    use crate::tokens::Mode;

    fn tri() -> [Pos2; 3] {
        [
            Pos2::new(10.0, 10.0),
            Pos2::new(70.0, 14.0),
            Pos2::new(30.0, 60.0),
        ]
    }

    #[test]
    fn hatch_lines_sit_on_one_grid_and_stay_inside_the_triangle() {
        let t = tri();
        let segs = hatch_segments(t, 6.0);
        // across the lines the triangle spans 14.1 to 63.6 px: the grid lines 3 to 10 (6 px apart) cross it
        assert_eq!(segs.len(), 8, "{segs:?}");
        for s in &segs {
            for p in s {
                // every end is on a grid line x + y = k * 6 * sqrt(2)
                let u = (p.x + p.y) * std::f32::consts::FRAC_1_SQRT_2 / 6.0;
                assert!((u - u.round()).abs() < 1e-3, "{p:?} is off the grid ({u})");
                // and on the triangle (barycentric coordinates are not negative)
                assert!(
                    point_in_tri(*p, t[0], t[1], t[2]).is_some(),
                    "{p:?} is outside the triangle"
                );
            }
        }
        // a tiny triangle between two lines has none
        let tiny = [
            Pos2::new(10.0, 10.0),
            Pos2::new(11.0, 10.0),
            Pos2::new(10.0, 11.0),
        ];
        assert!(hatch_segments(tiny, 6.0).len() <= 1);
        // a degenerate or non-finite triangle never panics
        assert!(hatch_segments([Pos2::new(f32::NAN, 0.0); 3], 6.0).is_empty());
    }

    #[test]
    fn two_triangles_that_share_an_edge_join_their_hatch() {
        // a square cut along its diagonal: each line crossing the diagonal ends at the same point in both halves
        let (a, b, c, d) = (
            Pos2::new(0.0, 0.0),
            Pos2::new(60.0, 0.0),
            Pos2::new(60.0, 60.0),
            Pos2::new(0.0, 60.0),
        );
        let s1 = hatch_segments([a, b, c], 6.0);
        let s2 = hatch_segments([a, c, d], 6.0);
        let near = |p: Pos2, q: Pos2| (p - q).length() < 0.01;
        let on_diag = |p: Pos2| (p.x - p.y).abs() < 0.01;
        for s in &s1 {
            for p in s.iter().filter(|p| on_diag(**p)) {
                assert!(
                    s2.iter().flatten().any(|q| near(*p, *q)),
                    "{p:?} has no partner in the other triangle"
                );
            }
        }
    }

    #[test]
    fn the_outline_of_a_slot_is_the_edges_only_one_of_its_triangles_has() {
        // two triangles of slot 0 forming a square, one triangle of slot 1 beside it
        let view = ViewMesh {
            dim: 2,
            points: vec![
                [0.0; 3],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
            ],
            tris: vec![[0, 1, 2], [0, 2, 3], [1, 4, 2]],
            tri_label: vec![1, 1, 2],
            segs: vec![],
            seg_label: vec![],
            domain_labels: vec![1, 2],
            boundary_labels: vec![],
            n_cells: 3,
            bbox: ([0.0; 3], [2.0, 1.0, 0.0]),
            types: vec![],
            view_only: None,
        };
        let paint = regions::assign(&view.domain_labels, |l| l.to_string(), true);
        let o = slot_outline(&view, &paint, 0);
        // the square has four outer edges; the diagonal 0-2 is shared, and 1-2 is an outer edge of the square although slot 1 touches it
        assert_eq!(o.len(), 4, "{o:?}");
        assert!(!o.contains(&[0, 2]));
        assert!(o.contains(&[1, 2]));
        let a = region_anchors(&view);
        assert_eq!(a.iter().map(|x| x.0).collect::<Vec<_>>(), vec![1, 2]);
    }

    #[test]
    fn a_dimmed_region_is_closer_to_the_canvas_and_stays_opaque() {
        let bg = Color32::from_rgb(0x18, 0x1A, 0x1E);
        let c = Color32::from_rgb(0xC8, 0x32, 0x20);
        let d = dim(c, bg);
        assert_eq!(d.a(), 255);
        assert!(
            (i32::from(d.r()) - i32::from(bg.r())).abs()
                < (i32::from(c.r()) - i32::from(bg.r())).abs()
        );
    }

    #[test]
    fn shading_keeps_the_hue_of_a_region() {
        // the 3D faces are shaded by scaling the three channels together: the ratios, and so the hue, stay
        let hue = |c: Color32| {
            let (r, g, b) = (f32::from(c.r()), f32::from(c.g()), f32::from(c.b()));
            let (mx, mn) = (r.max(g).max(b), r.min(g).min(b));
            let d = mx - mn;
            let h = if mx == r {
                ((g - b) / d).rem_euclid(6.0)
            } else if mx == g {
                (b - r) / d + 2.0
            } else {
                (r - g) / d + 4.0
            };
            h * 60.0
        };
        for mode in [Mode::Dark, Mode::Light] {
            for i in 0..8 {
                let c = regions::fill(Style::Solid(i), mode);
                for k in [0.2, 0.6, 1.0] {
                    let s = shade(c, k);
                    let dh = (hue(c) - hue(s)).abs();
                    assert!(
                        dh.min(360.0 - dh) < 3.0,
                        "{mode:?} slot {i} at {k}: hue {} -> {}",
                        hue(c),
                        hue(s)
                    );
                }
            }
        }
    }

    #[test]
    fn every_region_fill_is_opaque() {
        for mode in [Mode::Dark, Mode::Light] {
            for n in 0..20 {
                assert_eq!(regions::fill(regions::style_of(n, true), mode).a(), 255);
            }
        }
    }

    #[test]
    fn probe_and_tooltip_formatting_and_clamping() {
        assert_eq!(format_probe_val(1.5, ""), "1.5000");
        assert_eq!(format_probe_val(2.5e6, "Pa"), "2.5 MPa");
        assert_eq!(format_coord(0.5224), "0.522");
        assert_eq!(format_coord(-0.3771), "-0.377");
        assert_eq!(format_scale(10.0), "10");
        assert_eq!(format_scale(2.5), "2.5");
        assert_eq!(format_scale(1e-6), "1.00e-6");
        assert_eq!(format_scale(1.4e-6), "1.40e-6");
        assert_eq!(format_scale(0.0), "0");
        assert_eq!(format_scale(1500.0), "1.50e3");
        let bounds = Rect::from_min_max(Pos2::new(0.0, 0.0), Pos2::new(400.0, 300.0));
        let r = clamp_tooltip_rect(Pos2::new(395.0, 295.0), Vec2::new(120.0, 24.0), bounds);
        assert!(r.right() <= bounds.right() && r.bottom() <= bounds.bottom());
        assert!(r.left() >= bounds.left() && r.top() >= bounds.top());
    }

    #[test]
    fn clip_and_interior_slice_generates_cut_cavity_tris() {
        let b = femcore::meshing::geomdrive::block(1.0, 1.0, 1.0, 0.5, 2).unwrap();
        let bm = Arc::new(MixedDiscretisation::from_simplex_mesh(&b.mesh).unwrap());
        let view = ViewMesh::from_mixed(&bm);
        let mut vp = Viewport {
            clip_axis: Some(0),
            clip_offset: 0.5,
            ..Default::default()
        };
        let paint = regions::assign(&view.boundary_labels, |l| l.to_string(), false);
        let ink = crate::theme::ink_of(Mode::Dark);
        let colors: Vec<Color32> = view
            .tri_label
            .iter()
            .map(|&l| regions::fill(paint.style(l), ink.mode))
            .collect();
        vp.rebuild_clip_mesh(
            &view.points,
            &view.tris,
            &colors,
            0,
            0.5,
            false,
            1.0,
            Some(bm),
            Some((&paint, None, &ink)),
        );
        assert!(!vp.clip_tris.is_empty());
        assert!(vp
            .clip_tris
            .iter()
            .flatten()
            .all(|&vi| vp.clip_pts[vi as usize][0] <= 0.5 + 1e-4));
        assert!(
            vp.clip_orig_tri.iter().any(|o| o.is_none()),
            "interior slice triangles emitted"
        );
        assert!(
            vp.clip_slice_domain.iter().any(|d| d.is_some()),
            "interior slice domain recorded"
        );
    }

    #[test]
    fn clip_and_interior_slice_mixed_hex_prism_tet() {
        let mut cm = femcore::mesh::cells::CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],  // 0
            [1.0, 0.0, 0.0],  // 1
            [1.0, 1.0, 0.0],  // 2
            [0.0, 1.0, 0.0],  // 3
            [0.0, 0.0, 1.0],  // 4
            [1.0, 0.0, 1.0],  // 5
            [1.0, 1.0, 1.0],  // 6
            [0.0, 1.0, 1.0],  // 7
            [2.0, 0.0, 0.0],  // 8
            [2.0, 0.0, 1.0],  // 9
            [-1.0, 0.0, 0.0], // 10
            [-1.0, 1.0, 0.0], // 11
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_cell(CellType::Tet, &[0, 11, 10, 4], 3);
        cm.push_facet(&[0, 3, 2, 1], 10);
        cm.push_facet(&[4, 5, 6, 7], 11);
        let mm = Arc::new(MixedDiscretisation::from_cell_mesh(&cm).unwrap());
        let view = ViewMesh::from_mixed(&mm);

        let mut vp = Viewport {
            clip_axis: Some(2),
            clip_offset: 0.5,
            ..Default::default()
        };
        let paint = regions::assign(&view.boundary_labels, |l| l.to_string(), false);
        let ink = crate::theme::ink_of(Mode::Dark);
        let colors: Vec<Color32> = view
            .tri_label
            .iter()
            .map(|&l| regions::fill(paint.style(l), ink.mode))
            .collect();
        vp.rebuild_clip_mesh(
            &view.points,
            &view.tris,
            &colors,
            2,
            0.5,
            false,
            2.0,
            Some(mm.clone()),
            Some((&paint, None, &ink)),
        );

        let tri_area_xy = |t: [u32; 3]| -> f32 {
            let a = vp.clip_pts[t[0] as usize];
            let b = vp.clip_pts[t[1] as usize];
            let c = vp.clip_pts[t[2] as usize];
            0.5 * ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs()
        };
        let mut area_by_dom = [0.0_f32; 4];
        let mut slice_tris = 0usize;
        for (idx, &tri) in vp.clip_tris.iter().enumerate() {
            if let Some(dom) = vp.clip_slice_domain[idx] {
                assert!(vp.clip_orig_tri[idx].is_none());
                slice_tris += 1;
                area_by_dom[dom as usize] += tri_area_xy(tri);
            }
        }
        assert_eq!(
            slice_tris, 4,
            "expected 4 slice tris (2 hex + 1 prism + 1 tet), got {slice_tris}"
        );
        assert!(
            (area_by_dom[1] - 1.0).abs() < 1e-4,
            "hex slice area {}",
            area_by_dom[1]
        );
        assert!(
            (area_by_dom[2] - 0.5).abs() < 1e-4,
            "prism slice area {}",
            area_by_dom[2]
        );
        assert!(
            (area_by_dom[3] - 0.125).abs() < 1e-4,
            "tet slice area {}",
            area_by_dom[3]
        );

        // Linear field slice test via rebuild_clip_field
        let eval_lin = |x: f32, y: f32, z: f32| -> f32 { 2.0 * x - 3.0 * y + 5.0 * z + 1.0 };
        let nodal_vals: Vec<f32> = (0..mm.n_points())
            .map(|i| {
                eval_lin(
                    mm.points[3 * i] as f32,
                    mm.points[3 * i + 1] as f32,
                    mm.points[3 * i + 2] as f32,
                )
            })
            .collect();
        vp.slice_mesh = Some(mm);
        vp.slice_values = Some(Arc::new(nodal_vals));
        let cmap = crate::colormap::Colormap::Viridis;
        let view_vals: Vec<f32> = view
            .points
            .iter()
            .map(|p| eval_lin(p[0], p[1], p[2]))
            .collect();
        let vert_colors: Vec<Color32> = view_vals
            .iter()
            .map(|&v| cmap.sample((v + 10.0) / 20.0))
            .collect();
        vp.rebuild_clip_field(
            &view.points,
            &view.tris,
            &view_vals,
            &vert_colors,
            2,
            0.5,
            false,
            2.0,
            -10.0,
            20.0,
            cmap,
        );
        let mut checked_slice_verts = 0usize;
        for (idx, &tri) in vp.clip_tris.iter().enumerate() {
            if vp.clip_slice_domain[idx].is_some() {
                for &vi in &tri {
                    let p = vp.clip_pts[vi as usize];
                    let v = vp.clip_vert_vals[vi as usize];
                    assert!((p[2] - 0.5).abs() < 1e-4, "slice z = {}", p[2]);
                    assert!(
                        (v - eval_lin(p[0], p[1], p[2])).abs() < 1e-4,
                        "interpolated field {v} vs exact {}",
                        eval_lin(p[0], p[1], p[2])
                    );
                    checked_slice_verts += 1;
                }
            }
        }
        assert!(checked_slice_verts > 0);
    }

    #[test]
    fn scene_pick_all_orders_front_to_back_for_cycling() {
        let b = femcore::meshing::geomdrive::block(1.0, 1.0, 1.0, 0.5, 2).unwrap();
        let bm = MixedDiscretisation::from_simplex_mesh(&b.mesh).unwrap();
        let v3 = ViewMesh::from_mixed(&bm);
        let mut cam = Camera::default();
        cam.fit(v3.bbox, Vec2::new(800.0, 600.0), true, 0.0);
        cam.pitch = std::f32::consts::FRAC_PI_2;
        cam.yaw = 0.0;
        let c = Pos2::new(400.0, 300.0);
        let mut sc = Scene::default();
        let ink = crate::theme::ink_of(Mode::Dark);
        sc.update(
            1,
            || SceneData {
                pos: Arc::new(v3.points.clone()),
                colors: Colors::PerTri(Arc::new(vec![ink.text; v3.tris.len()])),
            },
            &v3.tris,
            &cam,
            c,
        );
        let mid = cam.project([0.5, 0.5, 1.0], c).0;
        let hits = sc.pick_all(&v3.tris, mid);
        assert!(
            hits.len() >= 2,
            "expected front and back hits, got {}",
            hits.len()
        );
        assert!(hits.windows(2).all(|w| w[0].2 <= w[1].2));
        assert_eq!(v3.tri_label[hits[0].0], b.zmax[0]);
        assert_eq!(v3.tri_label[hits.last().unwrap().0], b.zmin[0]);
    }

    #[test]
    fn camera_presets_and_zoom_work() {
        let mut vp = Viewport::default();
        vp.cam.is3d = true;
        vp.set_view_preset(ViewPreset::Iso);
        let iso = (vp.cam.yaw, vp.cam.pitch);
        vp.set_view_preset(ViewPreset::Top);
        let top = (vp.cam.yaw, vp.cam.pitch);
        vp.set_view_preset(ViewPreset::Front);
        let front = (vp.cam.yaw, vp.cam.pitch);
        vp.set_view_preset(ViewPreset::Right);
        let right = (vp.cam.yaw, vp.cam.pitch);
        assert_ne!(iso, top);
        assert_ne!(top, front);
        assert_ne!(front, right);
        vp.zoom_by(2.0);
        assert!((vp.cam.zoom - 2.0).abs() < 1e-5);
        vp.zoom_by(1e9);
        assert!((vp.cam.zoom - 1e5).abs() < 1e-2);
    }
}
