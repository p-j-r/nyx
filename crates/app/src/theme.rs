// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The nyx look: every colour of the shell comes from `tokens.rs` (ADR 88) through the functions here, in a light and a dark look, both installed
//! once (`apply_mode`) so a switch of the theme only changes which one is active. Body text is Inter and numbers JetBrains Mono when they are
//! installed (next to the executable in `fonts/`, or on the system); otherwise Segoe UI and Cascadia/Consolas are used, and finally egui's own fonts. No font is shipped with nyx (ADR 124 retired the serif italic of ADR 123).

use crate::tokens::{self, Mode, Pair, Rgb};
use eframe::egui::{
    self, Color32, CornerRadius, FontData, FontDefinitions, FontFamily, FontId, Stroke, TextStyle,
    Theme, Visuals,
};
use std::sync::Arc;

/// A heading: the plain interface face, smaller than the size asked for (the sizes were chosen for a display italic; ADR 123).
pub fn title(size: f32) -> FontId {
    FontId::proportional((size * 0.62).round())
}

/// A token colour as an egui colour.
pub fn rgb(c: Rgb) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}

/// True when the colours are the dark ones (`apply_mode`).
pub fn is_dark(ctx: &egui::Context) -> bool {
    ctx.global_style().visuals.dark_mode
}

pub fn mode(ctx: &egui::Context) -> Mode {
    if is_dark(ctx) {
        Mode::Dark
    } else {
        Mode::Light
    }
}

/// The value of a token in the look that is active.
pub fn role(ctx: &egui::Context, p: Pair) -> Color32 {
    rgb(p.get(mode(ctx)))
}

pub fn page(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::PAGE)
}
/// Window page background for an explicit dark/light mode (used by `eframe::App::clear_color`).
pub fn page_for_dark(dark: bool) -> Color32 {
    rgb(tokens::PAGE.get(if dark { Mode::Dark } else { Mode::Light }))
}
pub fn card(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::CARD)
}
/// hover and pressed neutral fills, popups, chips
pub fn raised(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::RAISED)
}
/// Dividers and card outlines. Never the edge of a control: that is `edge`.
pub fn line(ctx: &egui::Context) -> Color32 {
    if look(ctx).high_contrast {
        edge(ctx)
    } else {
        role(ctx, tokens::SEPARATOR)
    }
}
/// The edge of buttons, fields and checkboxes (3:1 against the page and the card).
pub fn edge(ctx: &egui::Context) -> Color32 {
    role(
        ctx,
        if look(ctx).high_contrast {
            tokens::CONTROL_EDGE_HIGH
        } else {
            tokens::CONTROL_EDGE
        },
    )
}
pub fn text(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::TEXT)
}
pub fn muted(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::MUTED)
}
pub fn accent(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::ACCENT)
}
/// Text on an accent fill: white on the plum, ink on the dark pink.
pub fn on_accent(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::ON_ACCENT)
}
pub fn tint(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::TINT)
}
/// Amber: time and attention (running, queued, stale) and nothing else.
pub fn activity(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::ACTIVITY)
}
/// The activity colour as text (on `warm`).
pub fn activity_text(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::ACTIVITY_TEXT)
}
/// Background of the busy chip and the stale band.
pub fn warm(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::ACTIVITY_TINT)
}
pub fn success(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::SUCCESS)
}
pub fn danger(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::DANGER)
}
/// Inner high-contrast focus stroke paired with `focus_ring_outer` for >= 3:1 visibility across Light, Dark, and Viridis colormaps.
pub fn focus_ring_inner(ctx: &egui::Context) -> Color32 {
    if is_dark(ctx) {
        rgb(tokens::CARD.get(Mode::Light))
    } else {
        rgb(tokens::TEXT.get(Mode::Light))
    }
}
/// Opposing outer halo for the dual-stroke focus ring.
pub fn focus_ring_outer(ctx: &egui::Context) -> Color32 {
    if is_dark(ctx) {
        rgb(tokens::PAGE.get(Mode::Dark))
    } else {
        rgb(tokens::CARD.get(Mode::Light))
    }
}
/// High-visibility beacon stroke for the Ctrl+K Spatial Spotlight overlay.
pub fn spotlight_ring(ctx: &egui::Context) -> Color32 {
    activity(ctx)
}

/// Syntax highlighting: Python / `.nys` keywords (`def`, `for`, `if`, `import`, ...).
pub fn syntax_keyword(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::SYNTAX_KEYWORD)
}

/// Syntax highlighting: string literals.
pub fn syntax_string(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::SYNTAX_STRING)
}

/// Syntax highlighting: `# ...` comments.
pub fn syntax_comment(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::SYNTAX_COMMENT)
}

/// Syntax highlighting: numeric literals.
pub fn syntax_number(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::SYNTAX_NUMBER)
}

/// Syntax highlighting: function and `nyx.*` method calls.
pub fn syntax_call(ctx: &egui::Context) -> Color32 {
    role(ctx, tokens::SYNTAX_FUNCTION)
}

/// Full semantic `TextFormat` for a `.nys` token class from `nyx_script::highlight`.
pub fn syntax_format(
    ctx: &egui::Context,
    class: nyx_script::highlight::TokenClass,
    font: FontId,
) -> egui::TextFormat {
    use nyx_script::highlight::TokenClass as T;
    let (color, italics, underline) = match class {
        T::Keyword | T::Decorator => (syntax_keyword(ctx), false, Stroke::NONE),
        T::Singleton | T::Constant => (role(ctx, tokens::SYNTAX_CONSTANT), false, Stroke::NONE),
        T::NyxNamespace | T::NyxCommand | T::NyxBuiltin | T::ClassDef => {
            (role(ctx, tokens::SYNTAX_NYX_API), false, Stroke::NONE)
        }
        T::BuiltinType => (role(ctx, tokens::SYNTAX_NYX_API), true, Stroke::NONE),
        T::FunctionDef | T::FunctionCall | T::BuiltinFunction => {
            (syntax_call(ctx), false, Stroke::NONE)
        }
        T::Parameter => (role(ctx, tokens::SYNTAX_PARAMETER), false, Stroke::NONE),
        T::KeywordArg => (role(ctx, tokens::SYNTAX_PARAMETER), true, Stroke::NONE),
        T::Property => (role(ctx, tokens::SYNTAX_PROPERTY), false, Stroke::NONE),
        T::Variable => (role(ctx, tokens::SYNTAX_VARIABLE), false, Stroke::NONE),
        T::String => (syntax_string(ctx), false, Stroke::NONE),
        T::Docstring => (syntax_string(ctx), true, Stroke::NONE),
        T::Number => (syntax_number(ctx), false, Stroke::NONE),
        T::Operator | T::Punctuation => (role(ctx, tokens::SYNTAX_OPERATOR), false, Stroke::NONE),
        T::Comment => (syntax_comment(ctx), true, Stroke::NONE),
        T::Error => {
            let err = danger(ctx);
            (err, false, Stroke::new(1.0, err))
        }
    };
    egui::TextFormat {
        font_id: font,
        color,
        italics,
        underline,
        ..Default::default()
    }
}

/// Syntax highlighting: subtle background highlight for lines with static-check or runtime errors.
pub fn syntax_error_bg(ctx: &egui::Context) -> Color32 {
    with_alpha(danger(ctx), if is_dark(ctx) { 48 } else { 32 })
}

/// The black scrim behind a sheet and under a shadow (a veil, not a palette colour).
pub fn scrim(alpha: u8) -> Color32 {
    Color32::from_black_alpha(alpha)
}

/// Domain tones for shaded section cards (`kit::shaded_section`) and calm status callouts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SectionTone {
    Geometry,
    Materials,
    Physics,
    Study,
    Verification,
    Warning,
    Blocking,
    Neutral,
}

#[cfg(test)]
impl SectionTone {
    pub const ALL: [SectionTone; 8] = [
        SectionTone::Geometry,
        SectionTone::Materials,
        SectionTone::Physics,
        SectionTone::Study,
        SectionTone::Verification,
        SectionTone::Warning,
        SectionTone::Blocking,
        SectionTone::Neutral,
    ];
}

/// Resolved colour set for a shaded section card in the active theme mode.
#[derive(Clone, Copy, Debug)]
pub struct SectionPalette {
    pub header_bg: Color32,
    pub body_bg: Color32,
    pub bar: Color32,
    pub outline: Color32,
    pub title_fg: Color32,
    pub badge_bg: Color32,
    pub badge_fg: Color32,
}

fn c(hex_str: &str) -> Color32 {
    rgb(tokens::hex(hex_str))
}

/// Domain-tinted shaded header, left accent bar, and outline colours (Dark + Light Editorial `F08`).
pub fn section_palette(ctx: &egui::Context, tone: SectionTone) -> SectionPalette {
    let dark = is_dark(ctx);
    let body_bg = card(ctx);
    let high = look(ctx).high_contrast;
    if dark {
        let mut p = match tone {
            SectionTone::Geometry => SectionPalette {
                header_bg: c("#1A2232"),
                body_bg,
                bar: c("#4A7BD0"),
                outline: c("#35425C"),
                title_fg: c("#ECE7EF"),
                badge_bg: c("#243047"),
                badge_fg: c("#A9C4F5"),
            },
            SectionTone::Materials => SectionPalette {
                header_bg: c("#15252C"),
                body_bg,
                bar: c("#109EC6"),
                outline: c("#254652"),
                title_fg: c("#ECE7EF"),
                badge_bg: c("#1D353F"),
                badge_fg: c("#8ADAF0"),
            },
            SectionTone::Physics => SectionPalette {
                header_bg: c("#241C30"),
                body_bg,
                bar: c("#9D71F3"),
                outline: c("#413354"),
                title_fg: c("#ECE7EF"),
                badge_bg: c("#312642"),
                badge_fg: c("#CEB8FA"),
            },
            SectionTone::Study => SectionPalette {
                header_bg: c("#291C27"),
                body_bg,
                bar: c("#D96AA4"),
                outline: c("#4D2E44"),
                title_fg: c("#ECE7EF"),
                badge_bg: c("#382334"),
                badge_fg: c("#F0A8CE"),
            },
            SectionTone::Verification => SectionPalette {
                header_bg: c("#152820"),
                body_bg,
                bar: c("#5FC08C"),
                outline: c("#2A5B44"),
                title_fg: c("#ECE7EF"),
                badge_bg: c("#1D382C"),
                badge_fg: c("#8CE0B3"),
            },
            SectionTone::Warning => SectionPalette {
                header_bg: c("#3D2D1A"),
                body_bg,
                bar: c("#F2B35E"),
                outline: c("#7A5C2E"),
                title_fg: c("#F2B35E"),
                badge_bg: c("#4D3820"),
                badge_fg: c("#F7CA88"),
            },
            SectionTone::Blocking => SectionPalette {
                header_bg: c("#33191D"),
                body_bg,
                bar: c("#F27A7A"),
                outline: c("#6E2C34"),
                title_fg: c("#F27A7A"),
                badge_bg: c("#472126"),
                badge_fg: c("#F7A6A6"),
            },
            SectionTone::Neutral => SectionPalette {
                header_bg: c("#211D28"),
                body_bg,
                bar: c("#6E6578"),
                outline: c("#2E2A35"),
                title_fg: c("#ECE7EF"),
                badge_bg: c("#2B2634"),
                badge_fg: c("#C4BCCB"),
            },
        };
        if high {
            p.outline = edge(ctx);
        }
        p
    } else {
        let mut p = match tone {
            SectionTone::Geometry => SectionPalette {
                header_bg: c("#EEF3FB"),
                body_bg,
                bar: c("#2B60C2"),
                outline: c("#C7D6EE"),
                title_fg: c("#1D1224"),
                badge_bg: c("#DCE7F8"),
                badge_fg: c("#1E4691"),
            },
            SectionTone::Materials => SectionPalette {
                header_bg: c("#EAF5F8"),
                body_bg,
                bar: c("#0E7B9C"),
                outline: c("#BFE0EA"),
                title_fg: c("#1D1224"),
                badge_bg: c("#D6ECF2"),
                badge_fg: c("#0B5C75"),
            },
            SectionTone::Physics => SectionPalette {
                header_bg: c("#F3EEFA"),
                body_bg,
                bar: c("#820C4F"),
                outline: c("#D9CCE8"),
                title_fg: c("#1D1224"),
                badge_bg: c("#E8DDF5"),
                badge_fg: c("#5E1D6B"),
            },
            SectionTone::Study => SectionPalette {
                header_bg: c("#F9EEF4"),
                body_bg,
                bar: c("#820C4F"),
                outline: c("#E5C7D8"),
                title_fg: c("#1D1224"),
                badge_bg: c("#F1DCE8"),
                badge_fg: c("#820C4F"),
            },
            SectionTone::Verification => SectionPalette {
                header_bg: c("#EAF6EF"),
                body_bg,
                bar: c("#1F6B43"),
                outline: c("#B7DFC7"),
                title_fg: c("#1D1224"),
                badge_bg: c("#D4EEDF"),
                badge_fg: c("#185736"),
            },
            SectionTone::Warning => SectionPalette {
                header_bg: c("#FFF1DC"),
                body_bg,
                bar: c("#B4690E"),
                outline: c("#E8C994"),
                title_fg: c("#6B4300"),
                badge_bg: c("#FCE3BD"),
                badge_fg: c("#6B4300"),
            },
            SectionTone::Blocking => SectionPalette {
                header_bg: c("#FDECEC"),
                body_bg,
                bar: c("#A32020"),
                outline: c("#EABABA"),
                title_fg: c("#A32020"),
                badge_bg: c("#FAD7D7"),
                badge_fg: c("#8A1919"),
            },
            SectionTone::Neutral => SectionPalette {
                header_bg: c("#F3F0F5"),
                body_bg,
                bar: c("#8A8091"),
                outline: c("#DDD7E1"),
                title_fg: c("#1D1224"),
                badge_bg: c("#E7E2EB"),
                badge_fg: c("#5C5062"),
            },
        };
        if high {
            p.outline = edge(ctx);
        }
        p
    }
}

/// Crisp floating HUD card fill (high legibility without frosted glass blur).
pub fn hud_fill(ctx: &egui::Context) -> Color32 {
    with_alpha(card(ctx), 240)
}

/// Active item background on the 5-stage navigation rail.
pub fn rail_active_bg(ctx: &egui::Context) -> Color32 {
    tint(ctx)
}

/// Soft crisp elevation shadow for floating Overview and detached sub-cards.
pub fn shadow_soft(ctx: &egui::Context) -> egui::Shadow {
    let alpha = if is_dark(ctx) { 110 } else { 42 };
    egui::Shadow {
        offset: [0, 6],
        blur: 22,
        spread: 0,
        color: scrim(alpha),
    }
}

// Colours of figures: hues that belong to the picture (a Poincaré sphere, an axis triad, a chart series), not to a role of the shell. They are
// named here so that a window file holds no colour literal, and so that a change of one is a change of one place.

/// The ink of the Poincaré sphere (its lines and outline): blue-grey, lighter in the dark look.
pub fn sphere_ink(dark: bool) -> Color32 {
    if dark {
        Color32::from_rgb(155, 183, 217)
    } else {
        Color32::from_rgb(59, 91, 130)
    }
}
/// The translucent ball of the Poincaré sphere (the caller sets the opacity).
pub fn sphere_body() -> Color32 {
    Color32::from_rgb(141, 179, 221)
}
/// A mode marker's ring and number: white reads on every marker hue.
pub fn on_marker() -> Color32 {
    Color32::WHITE
}
/// The x, y and z axes of the 3D triad (red, green, blue, the convention of every 3D tool).
pub fn axis_colour(i: usize) -> Color32 {
    [
        Color32::from_rgb(230, 80, 80),
        Color32::from_rgb(90, 200, 90),
        Color32::from_rgb(90, 140, 240),
    ][i % 3]
}
/// The series of a small chart after the accent: blue, orange, green, red (readable on the card in both looks).
pub fn series(i: usize) -> Color32 {
    [
        Color32::from_rgb(0x3A, 0x4A, 0x9B),
        Color32::from_rgb(0xC9, 0x7F, 0x1F),
        Color32::from_rgb(0x2F, 0x7A, 0x66),
        Color32::from_rgb(0x9B, 0x3A, 0x3A),
    ][i % 4]
}

/// The settings of the look that are not the light or dark colours.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Look {
    pub dark: bool,
    /// control edges at 4.5:1 and 1.5 px, separators as strong as edges
    pub high_contrast: bool,
    /// no easing, no sliding progress block
    pub reduce_motion: bool,
}

fn look_id() -> egui::Id {
    egui::Id::unique("nyx-look")
}

/// The look that was installed last (`apply_look`).
pub fn look(ctx: &egui::Context) -> Look {
    ctx.data(|d| d.get_temp::<Look>(look_id()))
        .unwrap_or_default()
}

pub fn reduce_motion(ctx: &egui::Context) -> bool {
    look(ctx).reduce_motion
}

/// The mode of the canvas that is drawn: dark by default also in a light window, the mode of the look when `follow_theme`.
pub fn canvas_mode(ctx: &egui::Context, follow_theme: bool) -> Mode {
    if follow_theme {
        mode(ctx)
    } else {
        Mode::Dark
    }
}

/// Everything drawn on the canvas, in the colours of the canvas and not of the window (a light window can hold a dark canvas): the viewport and the
/// plots read their background, ink, chips and region colours from here.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Ink {
    pub mode: Mode,
    pub bg: Color32,
    pub text: Color32,
    pub muted: Color32,
    /// background of a region number chip (the canvas colour, so the chip does not depend on the region it sits on)
    pub chip: Color32,
    /// the outline of the selected region and the hatch lines
    pub line: Color32,
    /// mesh edges: the text colour at low opacity, so they show on either canvas
    pub edge: Color32,
}

pub fn ink(ctx: &egui::Context, follow_theme: bool) -> Ink {
    ink_of(canvas_mode(ctx, follow_theme))
}

pub fn ink_of(m: Mode) -> Ink {
    let (text, edge) = (rgb(tokens::TEXT.get(m)), rgb(tokens::TEXT.get(m)));
    Ink {
        mode: m,
        bg: rgb(tokens::CANVAS.get(m)),
        text,
        muted: rgb(tokens::MUTED.get(m)),
        chip: rgb(tokens::CHIP.get(m)),
        line: text,
        edge: with_alpha(edge, 70),
    }
}

/// A colour with the given opacity (0 to 255), not premultiplied.
pub fn with_alpha(c: Color32, a: u8) -> Color32 {
    Color32::from_rgba_unmultiplied(c.r(), c.g(), c.b(), a)
}

/// True when the system asks for High Contrast: read from Windows (`SPI_GETHIGHCONTRAST`); other platforms have no such flag we read yet.
pub fn system_high_contrast() -> bool {
    platform_high_contrast()
}

#[cfg(not(windows))]
fn platform_high_contrast() -> bool {
    false
}

#[cfg(windows)]
fn platform_high_contrast() -> bool {
    {
        #[repr(C)]
        struct HighContrastW {
            size: u32,
            flags: u32,
            default_scheme: *mut u16,
        }
        #[link(name = "user32")]
        unsafe extern "system" {
            fn SystemParametersInfoW(
                action: u32,
                param: u32,
                data: *mut HighContrastW,
                win_ini: u32,
            ) -> i32;
        }
        const SPI_GETHIGHCONTRAST: u32 = 0x0042;
        const HCF_HIGHCONTRASTON: u32 = 0x0000_0001;
        let mut hc = HighContrastW {
            size: std::mem::size_of::<HighContrastW>() as u32,
            flags: 0,
            default_scheme: std::ptr::null_mut(),
        };
        // SAFETY: `hc` is a valid HIGHCONTRASTW with its size set; the call only writes into it.
        let ok = unsafe { SystemParametersInfoW(SPI_GETHIGHCONTRAST, hc.size, &mut hc, 0) };
        ok != 0 && hc.flags & HCF_HIGHCONTRASTON != 0
    }
}

/// The High contrast setting ("auto", "standard", "high") as a yes or no.
pub fn resolve_contrast(setting: &str) -> bool {
    match setting {
        "high" => true,
        "standard" => false,
        _ => system_high_contrast(),
    }
}

fn keyboard_nav_id() -> egui::Id {
    egui::Id::unique("nyx-keyboard-nav")
}

#[derive(Clone, Copy, Debug, Default)]
struct KeyboardNavState {
    pass_nr: u64,
    active: bool,
}

/// Tracks whether keyboard navigation (`Tab`, `Shift+Tab`, arrow keys) happened more recently than a pointer press,
/// so keyboard focus rings appear on keyboard traversal and do not linger after mouse clicks.
pub fn keyboard_nav(ctx: &egui::Context) -> bool {
    let pass = ctx.cumulative_pass_nr();
    let mut state = ctx
        .data(|d| d.get_temp::<KeyboardNavState>(keyboard_nav_id()))
        .unwrap_or_default();
    if state.pass_nr != pass || state.pass_nr == 0 {
        let (key_nav, pointer_down) = ctx.input(|i| {
            let k = i.events.iter().any(|e| {
                matches!(
                    e,
                    egui::Event::Key {
                        key: egui::Key::Tab
                            | egui::Key::ArrowUp
                            | egui::Key::ArrowDown
                            | egui::Key::ArrowLeft
                            | egui::Key::ArrowRight,
                        pressed: true,
                        ..
                    }
                )
            });
            let p = i
                .events
                .iter()
                .any(|e| matches!(e, egui::Event::PointerButton { pressed: true, .. }));
            (k, p)
        });
        let mut active = state.active;
        if pointer_down {
            active = false;
        }
        if key_nav {
            active = true;
        }
        if active != state.active {
            sync_focus_stroke(ctx, active);
        }
        state = KeyboardNavState {
            pass_nr: pass,
            active,
        };
        ctx.data_mut(|d| d.insert_temp(keyboard_nav_id(), state));
    }
    state.active
}

fn active_stroke(m: Mode, high: bool, keyboard_focus: bool) -> Stroke {
    if keyboard_focus {
        Stroke::new(2.0, rgb(tokens::ACCENT.get(m)))
    } else {
        let edge_role = if high {
            tokens::CONTROL_EDGE_HIGH
        } else {
            tokens::CONTROL_EDGE
        };
        Stroke::new(if high { 1.5 } else { 1.0 }, rgb(edge_role.get(m)))
    }
}

fn sync_focus_stroke(ctx: &egui::Context, keyboard_focus: bool) {
    let high = look(ctx).high_contrast;
    ctx.set_visuals_of(
        Theme::Light,
        build_visuals_with_focus(Mode::Light, high, keyboard_focus),
    );
    ctx.set_visuals_of(
        Theme::Dark,
        build_visuals_with_focus(Mode::Dark, high, keyboard_focus),
    );
}

/// Light visuals (what tests and the first frame use).
pub fn apply(ctx: &egui::Context) {
    apply_mode(ctx, false);
}

/// The full `Visuals` of one look. Neutral fills come from the tokens, `selection.stroke` is the 2 px accent ring,
/// mouse-active `widgets.active` uses a subtle edge stroke unless keyboard navigation is active (`keyboard_nav`),
/// every control has a 3:1 edge and dividers use the separator colour only.
fn build_visuals_with_focus(m: Mode, high: bool, keyboard_focus: bool) -> Visuals {
    let g = |p: Pair| rgb(p.get(m));
    let mut v = if m == Mode::Dark {
        Visuals::dark()
    } else {
        Visuals::light()
    };
    let edge_role = if high {
        tokens::CONTROL_EDGE_HIGH
    } else {
        tokens::CONTROL_EDGE
    };
    let (page, card, raised, line, edge, text, accent, tint) = (
        g(tokens::PAGE),
        g(tokens::CARD),
        g(tokens::RAISED),
        if high {
            g(edge_role)
        } else {
            g(tokens::SEPARATOR)
        },
        g(edge_role),
        g(tokens::TEXT),
        g(tokens::ACCENT),
        g(tokens::TINT),
    );
    v.panel_fill = page;
    v.window_fill = card;
    v.extreme_bg_color = card;
    v.faint_bg_color = page.lerp_to_gamma(raised, 0.5);
    v.override_text_color = Some(text);
    v.weak_text_color = Some(g(tokens::MUTED));
    v.selection.bg_fill = card.lerp_to_gamma(accent, 0.30);
    v.selection.stroke = Stroke::new(2.0, accent);
    v.hyperlink_color = accent;
    v.warn_fg_color = g(tokens::ACTIVITY_TEXT);
    v.error_fg_color = g(tokens::DANGER);
    v.window_stroke = Stroke::new(1.0, line);
    v.window_corner_radius = CornerRadius::same(14);
    let r = CornerRadius::same(8);
    for w in [
        &mut v.widgets.noninteractive,
        &mut v.widgets.inactive,
        &mut v.widgets.hovered,
        &mut v.widgets.active,
        &mut v.widgets.open,
    ] {
        w.corner_radius = r;
        w.fg_stroke = Stroke::new(1.0, text);
    }
    v.widgets.noninteractive.bg_fill = page;
    v.widgets.noninteractive.weak_bg_fill = page;
    v.widgets.noninteractive.bg_stroke = Stroke::new(1.0, line);
    v.widgets.inactive.bg_fill = card;
    v.widgets.inactive.weak_bg_fill = card;
    v.widgets.inactive.bg_stroke = Stroke::new(if high { 1.5 } else { 1.0 }, edge);
    v.widgets.hovered.bg_fill = raised;
    v.widgets.hovered.weak_bg_fill = raised;
    v.widgets.hovered.bg_stroke = Stroke::new(1.0, accent);
    v.widgets.active.bg_fill = tint;
    v.widgets.active.weak_bg_fill = tint;
    v.widgets.active.bg_stroke = active_stroke(m, high, keyboard_focus);
    v.widgets.open.bg_fill = raised;
    v.widgets.open.weak_bg_fill = raised;
    v.widgets.open.bg_stroke = Stroke::new(1.0, edge);
    v
}

/// Light or dark with the other options of the look as they were last set (`apply_look`).
pub fn apply_mode(ctx: &egui::Context, dark: bool) {
    apply_look(ctx, Look { dark, ..look(ctx) });
}

/// Installs the light and the dark look and makes `look.dark` the active one. Both are installed every time (it is cheap) so nothing depends on
/// which was installed first. The window decides light or dark itself (Settings: follow the system, light, dark) and pins the theme here, so egui
/// never switches on its own.
pub fn apply_look(ctx: &egui::Context, look: Look) {
    ctx.data_mut(|d| d.insert_temp(look_id(), look));
    let kb = ctx
        .data(|d| d.get_temp::<KeyboardNavState>(keyboard_nav_id()))
        .is_some_and(|s| s.active);
    ctx.set_visuals_of(
        Theme::Light,
        build_visuals_with_focus(Mode::Light, look.high_contrast, kb),
    );
    ctx.set_visuals_of(
        Theme::Dark,
        build_visuals_with_focus(Mode::Dark, look.high_contrast, kb),
    );
    let (dark, motion) = (look.dark, look.reduce_motion);
    // spacing and fonts belong to the style of each theme: set them on both, or a switch of theme would lose them
    ctx.all_styles_mut(|style| {
        style.spacing.item_spacing = egui::vec2(8.0, 6.0);
        style.spacing.button_padding = egui::vec2(12.0, 5.0);
        style.spacing.interact_size.y = 28.0;
        style.animation_time = if motion { 0.0 } else { 1.0 / 12.0 };
        style
            .text_styles
            .insert(TextStyle::Body, FontId::new(14.0, FontFamily::Proportional));
        style.text_styles.insert(
            TextStyle::Button,
            FontId::new(14.0, FontFamily::Proportional),
        );
        style.text_styles.insert(
            TextStyle::Heading,
            FontId::new(18.0, FontFamily::Proportional),
        );
        style.text_styles.insert(
            TextStyle::Small,
            FontId::new(12.0, FontFamily::Proportional),
        );
        style.text_styles.insert(
            TextStyle::Monospace,
            FontId::new(13.0, FontFamily::Monospace),
        );
    });
    ctx.set_theme(if dark { Theme::Dark } else { Theme::Light });
}

fn first_font(paths: &[&str]) -> Option<Vec<u8>> {
    let mut dirs: Vec<std::path::PathBuf> = vec![];
    let mut push_unique = |p: std::path::PathBuf| {
        if !dirs.contains(&p) {
            dirs.push(p);
        }
    };
    if let Ok(exe) = std::env::current_exe() {
        for cand in [Some(exe.clone()), exe.canonicalize().ok()] {
            if let Some(d) = cand.as_deref().and_then(std::path::Path::parent) {
                push_unique(d.join("fonts"));
                push_unique(d.join("..").join("fonts"));
                push_unique(d.join("..").join("Resources").join("fonts"));
                push_unique(d.join("..").join("share").join("nyx").join("fonts"));
            }
        }
    }
    push_unique("crates/app/assets/fonts".into());
    push_unique("C:/Windows/Fonts".into());
    if let Ok(h) = std::env::var("USERPROFILE") {
        push_unique(std::path::PathBuf::from(h).join("AppData/Local/Microsoft/Windows/Fonts"));
    }
    push_unique("/usr/share/fonts/truetype/inter".into());
    push_unique("/usr/share/fonts/truetype/dejavu".into());
    for p in paths {
        for d in &dirs {
            if let Ok(b) = std::fs::read(d.join(p)) {
                return Some(b);
            }
        }
    }
    None
}

/// Installs the fonts that are available (see the module comment). Anything missing falls back to egui's own fonts.
pub fn install_fonts(ctx: &egui::Context) {
    let mut fonts = FontDefinitions::default();
    let mut add = |name: &str, bytes: Vec<u8>, families: &[FontFamily], first: bool| {
        fonts
            .font_data
            .insert(name.to_string(), Arc::new(FontData::from_owned(bytes)));
        for f in families {
            let list = fonts.families.entry(f.clone()).or_default();
            if first {
                list.insert(0, name.to_string());
            } else {
                list.push(name.to_string());
            }
        }
    };
    if let Some(b) = first_font(&["Inter-Regular.ttf", "Inter.ttf", "segoeui.ttf"]) {
        add("ui", b, &[FontFamily::Proportional], true);
    }
    if let Some(b) = first_font(&[
        "JetBrainsMono-Regular.ttf",
        "JetBrainsMono.ttf",
        "CascadiaMono.ttf",
        "consola.ttf",
    ]) {
        add("mono", b, &[FontFamily::Monospace], true);
    }
    ctx.set_fonts(fonts);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn focus_visuals_and_keyboard_nav_distinguish_mouse_vs_keyboard() {
        let ctx = egui::Context::default();
        apply(&ctx);
        assert_eq!(ctx.global_style().visuals.selection.stroke.width, 2.0);
        assert_eq!(
            ctx.global_style().visuals.widgets.active.bg_stroke.width,
            1.0
        );

        let mut tab_in = egui::RawInput::default();
        tab_in.events.push(egui::Event::Key {
            key: egui::Key::Tab,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        });
        let mut out = ctx.run_ui(tab_in, |ui| {
            assert!(keyboard_nav(ui.ctx()));
        });
        out.textures_delta.clear();
        assert_eq!(
            ctx.global_style().visuals.widgets.active.bg_stroke.width,
            2.0
        );

        let mut click_in = egui::RawInput::default();
        click_in.events.push(egui::Event::PointerButton {
            pos: egui::pos2(10.0, 10.0),
            button: egui::PointerButton::Primary,
            pressed: true,
            modifiers: egui::Modifiers::NONE,
        });
        let mut out = ctx.run_ui(click_in, |ui| {
            assert!(!keyboard_nav(ui.ctx()));
        });
        out.textures_delta.clear();
        assert_eq!(
            ctx.global_style().visuals.widgets.active.bg_stroke.width,
            1.0
        );
    }

    #[test]
    fn syntax_tokens_differ_and_work_in_both_modes() {
        let ctx = egui::Context::default();
        for dark in [false, true] {
            apply_mode(&ctx, dark);
            let kw = syntax_keyword(&ctx);
            let st = syntax_string(&ctx);
            let cm = syntax_comment(&ctx);
            let nm = syntax_number(&ctx);
            let cl = syntax_call(&ctx);
            let err = syntax_error_bg(&ctx);
            assert_ne!(kw, st);
            assert_ne!(kw, cm);
            assert_ne!(st, cl);
            assert_ne!(nm, cm);
            assert!(err.a() > 0 && err.a() < 255);
        }
    }

    #[test]
    fn syntax_format_covers_all_token_classes_in_both_modes() {
        use nyx_script::highlight::TokenClass as T;
        let all = [
            T::Keyword,
            T::Singleton,
            T::NyxNamespace,
            T::NyxCommand,
            T::NyxBuiltin,
            T::BuiltinFunction,
            T::BuiltinType,
            T::FunctionDef,
            T::FunctionCall,
            T::ClassDef,
            T::Decorator,
            T::Parameter,
            T::KeywordArg,
            T::Property,
            T::Constant,
            T::Variable,
            T::String,
            T::Docstring,
            T::Number,
            T::Operator,
            T::Punctuation,
            T::Comment,
            T::Error,
        ];
        let ctx = egui::Context::default();
        let font = FontId::monospace(13.0);
        apply_mode(&ctx, false);
        let light: Vec<_> = all
            .iter()
            .map(|&c| syntax_format(&ctx, c, font.clone()))
            .collect();
        apply_mode(&ctx, true);
        let dark: Vec<_> = all
            .iter()
            .map(|&c| syntax_format(&ctx, c, font.clone()))
            .collect();
        for (i, &cls) in all.iter().enumerate() {
            assert_ne!(
                light[i].color, dark[i].color,
                "{cls:?} should differ between light and dark"
            );
            let want_italic = matches!(
                cls,
                T::Comment | T::Docstring | T::KeywordArg | T::BuiltinType
            );
            assert_eq!(light[i].italics, want_italic, "{cls:?} light italics");
            assert_eq!(dark[i].italics, want_italic, "{cls:?} dark italics");
            if cls == T::Error {
                assert_ne!(light[i].underline, Stroke::NONE);
                assert_ne!(dark[i].underline, Stroke::NONE);
                assert_eq!(dark[i].color, danger(&ctx));
            } else {
                assert_eq!(light[i].underline, Stroke::NONE);
                assert_eq!(dark[i].underline, Stroke::NONE);
            }
        }
    }

    #[test]
    fn section_palettes_meet_wcag_aa_in_both_modes() {
        fn lin(c: Color32) -> [f64; 3] {
            [c.r(), c.g(), c.b()].map(|v| {
                let v = f64::from(v) / 255.0;
                if v <= 0.04045 {
                    v / 12.92
                } else {
                    ((v + 0.055) / 1.055).powf(2.4)
                }
            })
        }
        fn lum(c: Color32) -> f64 {
            let [r, g, b] = lin(c);
            0.2126 * r + 0.7152 * g + 0.0722 * b
        }
        fn contrast(a: Color32, b: Color32) -> f64 {
            let (x, y) = (lum(a), lum(b));
            (x.max(y) + 0.05) / (x.min(y) + 0.05)
        }

        let ctx = egui::Context::default();
        for dark in [false, true] {
            apply_mode(&ctx, dark);
            for tone in SectionTone::ALL {
                let p = section_palette(&ctx, tone);
                let ct = contrast(p.title_fg, p.header_bg);
                let cb = contrast(p.badge_fg, p.badge_bg);
                assert!(
                    ct >= 4.5,
                    "dark={dark} {tone:?}: title contrast {ct:.2}:1 < 4.5"
                );
                assert!(
                    cb >= 4.5,
                    "dark={dark} {tone:?}: badge contrast {cb:.2}:1 < 4.5"
                );
            }
        }
    }
}
