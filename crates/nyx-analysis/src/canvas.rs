// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! A figure as a list of drawing items (rectangles, polylines, triangles, text, raster images) on a canvas, written as SVG or as PNG (ADR 99).
//!
//! The items are what both outputs can draw. A field on a mesh is not a vector drawing: thousands of coloured triangles make a heavy SVG that
//! renders slowly, so a field is rasterised into an `Image` item (`raster_field`) and the SVG embeds it as a PNG; the axes, outlines, arrows and
//! text stay vector in the SVG. The PNG output draws everything itself (software rasteriser, drawn at twice the size and averaged down, text
//! with `ab_glyph` in the font of the window): no system library, no font to install.

use base64::Engine as _;

pub type Rgba = [u8; 4];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Anchor {
    Start,
    Middle,
    End,
}

#[derive(Clone, Debug)]
pub enum Item {
    /// a rectangle: fill and/or a border of `width`
    Rect { x: f64, y: f64, w: f64, h: f64, fill: Option<Rgba>, stroke: Option<(Rgba, f64)> },
    /// an open polyline or, with two points, a segment
    Line { pts: Vec<[f64; 2]>, color: Rgba, width: f64 },
    /// a filled triangle (an arrow head)
    Tri { pts: [[f64; 2]; 3], fill: Rgba },
    /// text with its baseline at `y`
    Text { x: f64, y: f64, text: String, size: f64, color: Rgba, anchor: Anchor, bold: bool },
    /// a raster image of `px` by `py` pixels, RGBA, drawn in the rectangle
    Image { x: f64, y: f64, w: f64, h: f64, px: u32, py: u32, rgba: Vec<u8> },
}

#[derive(Clone, Debug)]
pub struct Canvas {
    pub width: f64,
    pub height: f64,
    pub background: Rgba,
    pub items: Vec<Item>,
}

pub const WHITE: Rgba = [255, 255, 255, 255];
pub const INK: Rgba = [24, 28, 36, 255];
pub const MUTED: Rgba = [96, 104, 118, 255];

impl Canvas {
    pub fn new(width: f64, height: f64) -> Canvas {
        Canvas { width, height, background: WHITE, items: vec![] }
    }

    pub fn push(&mut self, item: Item) {
        self.items.push(item);
    }

    pub fn text(&mut self, x: f64, y: f64, text: &str, size: f64, color: Rgba, anchor: Anchor) {
        self.items.push(Item::Text { x, y, text: text.to_string(), size, color, anchor, bold: false });
    }

    pub fn bold(&mut self, x: f64, y: f64, text: &str, size: f64, color: Rgba, anchor: Anchor) {
        self.items.push(Item::Text { x, y, text: text.to_string(), size, color, anchor, bold: true });
    }

    /// The figure as SVG text. Fields are embedded as PNG images.
    pub fn to_svg(&self) -> Result<String, String> {
        use std::fmt::Write;
        let mut s = String::new();
        let css = |c: Rgba| format!("rgb({},{},{})", c[0], c[1], c[2]);
        let op =
            |c: Rgba| if c[3] == 255 { String::new() } else { format!(" opacity=\"{:.3}\"", f64::from(c[3]) / 255.0) };
        let w = |r: &mut String, a: std::fmt::Arguments<'_>| {
            let _ = r.write_fmt(a);
        };
        w(&mut s, format_args!("<svg xmlns=\"http://www.w3.org/2000/svg\" xmlns:xlink=\"http://www.w3.org/1999/xlink\" width=\"{0}\" height=\"{1}\" viewBox=\"0 0 {0} {1}\">\n", self.width, self.height));
        w(&mut s, format_args!("<rect width=\"100%\" height=\"100%\" fill=\"{}\"/>\n", css(self.background)));
        for it in &self.items {
            match it {
                Item::Rect { x, y, w: rw, h, fill, stroke } => {
                    let f = fill.map_or("none".to_string(), css);
                    let (sc, sw) = stroke.map_or(("none".to_string(), 0.0), |(c, wd)| (css(c), wd));
                    w(&mut s, format_args!("<rect x=\"{x:.2}\" y=\"{y:.2}\" width=\"{rw:.2}\" height=\"{h:.2}\" fill=\"{f}\" stroke=\"{sc}\" stroke-width=\"{sw}\"/>\n"));
                }
                Item::Line { pts, color, width } => {
                    let p: Vec<String> = pts.iter().map(|q| format!("{:.2},{:.2}", q[0], q[1])).collect();
                    w(&mut s, format_args!("<polyline points=\"{}\" fill=\"none\" stroke=\"{}\"{} stroke-width=\"{width}\" stroke-linecap=\"round\" stroke-linejoin=\"round\"/>\n", p.join(" "), css(*color), op(*color)));
                }
                Item::Tri { pts, fill } => {
                    w(
                        &mut s,
                        format_args!(
                            "<polygon points=\"{:.2},{:.2} {:.2},{:.2} {:.2},{:.2}\" fill=\"{}\"{}/>\n",
                            pts[0][0],
                            pts[0][1],
                            pts[1][0],
                            pts[1][1],
                            pts[2][0],
                            pts[2][1],
                            css(*fill),
                            op(*fill)
                        ),
                    );
                }
                Item::Text { x, y, text, size, color, anchor, bold } => {
                    let a = match anchor {
                        Anchor::Start => "start",
                        Anchor::Middle => "middle",
                        Anchor::End => "end",
                    };
                    let esc = text.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;");
                    w(&mut s, format_args!("<text x=\"{x:.2}\" y=\"{y:.2}\" font-family=\"Ubuntu, 'Segoe UI', Helvetica, Arial, sans-serif\" font-size=\"{size}\"{} fill=\"{}\" text-anchor=\"{a}\">{esc}</text>\n", if *bold { " font-weight=\"bold\"" } else { "" }, css(*color)));
                }
                Item::Image { x, y, w: iw, h, px, py, rgba } => {
                    let png = encode_png(*px, *py, rgba)?;
                    let b64 = to_base64(&png);
                    w(&mut s, format_args!("<image x=\"{x:.2}\" y=\"{y:.2}\" width=\"{iw:.2}\" height=\"{h:.2}\" preserveAspectRatio=\"none\" xlink:href=\"data:image/png;base64,{b64}\"/>\n"));
                }
            }
        }
        s.push_str("</svg>\n");
        Ok(s)
    }

    /// The figure as PNG bytes, `scale` pixels per unit of the canvas (2 gives a sharp figure on a screen).
    pub fn to_png(&self, scale: f64) -> Result<Vec<u8>, String> {
        let (w, h, rgba) = crate::raster::render(self, scale)?;
        encode_png(w, h, &rgba)
    }

    /// The figure as maximally compressed lossless PNG bytes (`Compression::High`).
    pub fn to_png_compact(&self, scale: f64) -> Result<Vec<u8>, String> {
        let (w, h, rgba) = crate::raster::render(self, scale)?;
        encode_png_compact(w, h, &rgba)
    }
}

/// Encodes a byte slice as standard Base64.
pub fn to_base64(bytes: &[u8]) -> String {
    base64::engine::general_purpose::STANDARD.encode(bytes)
}

fn try_build_indexed(rgba: &[u8]) -> Option<(Vec<u8>, Vec<u8>)> {
    let n_px = rgba.len() / 4;
    const TABLE_MASK: usize = 1023;
    const OCCUPIED: u32 = 0x0100_0000;
    let mut table = [(0u32, 0u8); 1024];
    let mut palette = Vec::with_capacity(256 * 3);
    let mut indices = Vec::with_capacity(n_px);
    let mut count = 0usize;
    let mut last_key = u32::MAX;
    let mut last_idx = 0u8;

    for p in rgba.as_chunks::<4>().0 {
        let key = ((u32::from(p[0]) << 16) | (u32::from(p[1]) << 8) | u32::from(p[2])) | OCCUPIED;
        if key == last_key {
            indices.push(last_idx);
            continue;
        }
        let mut slot = (key.wrapping_mul(0x9E37_79B1) >> 22) as usize & TABLE_MASK;
        let idx = loop {
            let (entry_key, entry_idx) = table[slot];
            if entry_key == key {
                break entry_idx;
            }
            if entry_key == 0 {
                if count == 256 {
                    return None;
                }
                let new_idx = count as u8;
                table[slot] = (key, new_idx);
                palette.extend_from_slice(&p[..3]);
                count += 1;
                break new_idx;
            }
            slot = (slot + 1) & TABLE_MASK;
        };
        last_key = key;
        last_idx = idx;
        indices.push(idx);
    }
    Some((palette, indices))
}

fn encode_png_with(w: u32, h: u32, rgba: &[u8], compression: png::Compression) -> Result<Vec<u8>, String> {
    let expected = (w as usize)
        .checked_mul(h as usize)
        .and_then(|n| n.checked_mul(4))
        .ok_or_else(|| format!("PNG: image dimensions {w}x{h} overflow"))?;
    if rgba.len() != expected {
        return Err(format!("PNG: expected {expected} RGBA bytes for {w}x{h}, got {}", rgba.len()));
    }
    let all_opaque = rgba.as_chunks::<4>().0.iter().all(|p| p[3] == 255);
    let mut out = Vec::new();
    {
        let mut enc = png::Encoder::new(&mut out, w, h);
        enc.set_depth(png::BitDepth::Eight);
        enc.set_compression(compression);
        if all_opaque {
            if let Some((palette, indices)) = try_build_indexed(rgba) {
                enc.set_color(png::ColorType::Indexed);
                enc.set_palette(palette);
                enc.set_filter(png::Filter::NoFilter);
                let mut wr = enc.write_header().map_err(|e| format!("PNG: {e}"))?;
                wr.write_image_data(&indices).map_err(|e| format!("PNG: {e}"))?;
            } else {
                let mut rgb = Vec::with_capacity((w as usize) * (h as usize) * 3);
                for p in rgba.as_chunks::<4>().0 {
                    rgb.extend_from_slice(&p[..3]);
                }
                enc.set_color(png::ColorType::Rgb);
                enc.set_filter(png::Filter::Paeth);
                let mut wr = enc.write_header().map_err(|e| format!("PNG: {e}"))?;
                wr.write_image_data(&rgb).map_err(|e| format!("PNG: {e}"))?;
            }
        } else {
            enc.set_color(png::ColorType::Rgba);
            enc.set_filter(png::Filter::Paeth);
            let mut wr = enc.write_header().map_err(|e| format!("PNG: {e}"))?;
            wr.write_image_data(rgba).map_err(|e| format!("PNG: {e}"))?;
        }
    }
    Ok(out)
}

/// An optimized lossless PNG of RGBA pixels (Indexed if opaque with <= 256 colors, RGB if opaque, else RGBA).
pub fn encode_png(w: u32, h: u32, rgba: &[u8]) -> Result<Vec<u8>, String> {
    encode_png_with(w, h, rgba, png::Compression::Balanced)
}

/// An optimized lossless PNG of RGBA pixels using maximum DEFLATE compression (`Compression::High`).
pub fn encode_png_compact(w: u32, h: u32, rgba: &[u8]) -> Result<Vec<u8>, String> {
    encode_png_with(w, h, rgba, png::Compression::High)
}
