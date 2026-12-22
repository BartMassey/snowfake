//! Rendering crystals to PNG and SVG.
//!
//! Each lattice cell is drawn as the hexagon of the honeycomb
//! around it, shaded by its crystal mass. As in Gravner and
//! Griffeath's pictures, the shading brings out the ridges and
//! other markings ("hieroglyphs") inside the crystal.

use crate::sim::Crystal;
use rayon::prelude::*;
use std::f64::consts::PI;
use std::fmt::Write as _;
use std::io::{self, Write};
use std::path::Path;

/// √3/2, the row spacing of the lattice.
const H: f64 = 0.866_025_403_784_438_6;

/// An sRGB color.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Rgb(pub u8, pub u8, pub u8);

impl Rgb {
    /// Parse `#rrggbb` or `rrggbb`.
    pub fn parse(s: &str) -> Result<Rgb, String> {
        let h = s.strip_prefix('#').unwrap_or(s);
        if h.len() != 6 || !h.chars().all(|c| c.is_ascii_hexdigit()) {
            return Err(format!("bad color {s:?}: want #rrggbb"));
        }
        let v = u32::from_str_radix(h, 16).unwrap();
        Ok(Rgb((v >> 16) as u8, (v >> 8) as u8, v as u8))
    }

    /// Linear interpolation between two colors.
    fn lerp(self, o: Rgb, t: f64) -> Rgb {
        let f = |a: u8, b: u8| (a as f64 + (b as f64 - a as f64) * t).round() as u8;
        Rgb(f(self.0, o.0), f(self.1, o.1), f(self.2, o.2))
    }

    /// `#rrggbb` form.
    fn hex(self) -> String {
        format!("#{:02x}{:02x}{:02x}", self.0, self.1, self.2)
    }
}

/// Colors used to draw a crystal.
#[derive(Clone, Debug)]
pub struct Style {
    /// Background color at the edges.
    pub bg: Rgb,
    /// Background color at the center, for a radial glow.
    pub bg_center: Option<Rgb>,
    /// Gradient stops from least to most crystal mass.
    pub stops: Vec<Rgb>,
    /// Exponent applied to normalized mass before coloring.
    pub gamma: f64,
    /// How crystal mass is mapped onto the gradient.
    pub shading: Shading,
}

/// How crystal mass is mapped onto the color gradient.
#[derive(Clone, Copy, Debug, PartialEq, Eq, clap::ValueEnum)]
pub enum Shading {
    /// Proportional to mass, clipped to the 1st..95th
    /// percentile range. The heaviest ridges saturate.
    Linear,
    /// By rank among all cells (histogram equalization): every
    /// shade is used equally, which shows the most detail.
    Equalize,
}

/// A named color scheme: name, description, background, center
/// glow, and gradient stops.
type Palette = (
    &'static str,
    &'static str,
    &'static str,
    Option<&'static str>,
    &'static [&'static str],
);

/// The built-in color schemes.
const PALETTES: &[Palette] = &[
    (
        "ice",
        "white and pale blue on deep navy",
        "#06142b",
        Some("#18365f"),
        &["#3d6fa8", "#9cc8ee", "#ffffff"],
    ),
    (
        "frost",
        "deep blue on white, darker = more ice (good for printing)",
        "#ffffff",
        None,
        &["#d6e9f8", "#6aa3d8", "#0b3d91"],
    ),
    (
        "gold",
        "gold on Christmas red",
        "#4a0a10",
        Some("#7a1620"),
        &["#9a6a20", "#e8c060", "#fff4d0"],
    ),
    (
        "silver",
        "silver on evergreen",
        "#082a1d",
        Some("#13492f"),
        &["#6f8f84", "#c8d8d2", "#ffffff"],
    ),
    (
        "midnight",
        "electric blue on black",
        "#000000",
        Some("#0a0f2a"),
        &["#1d3a8a", "#5fa0f0", "#e8f4ff"],
    ),
    (
        "ink",
        "black on white",
        "#ffffff",
        None,
        &["#b0b0b0", "#505050", "#000000"],
    ),
];

/// Names and descriptions of the built-in palettes.
pub fn palettes() -> impl Iterator<Item = (&'static str, &'static str)> {
    PALETTES.iter().map(|p| (p.0, p.1))
}

impl Style {
    /// Look up a named palette.
    pub fn named(name: &str) -> Option<Style> {
        let p = PALETTES.iter().find(|p| p.0 == name)?;
        Some(Style {
            bg: Rgb::parse(p.2).unwrap(),
            bg_center: p.3.map(|c| Rgb::parse(c).unwrap()),
            stops: p.4.iter().map(|c| Rgb::parse(c).unwrap()).collect(),
            gamma: 1.0,
            shading: Shading::Linear,
        })
    }

    /// Color for normalized mass `t` in `[0, 1]`.
    fn color(&self, t: f64) -> Rgb {
        let t = t.clamp(0.0, 1.0).powf(self.gamma);
        let n = self.stops.len();
        if n == 1 {
            return self.stops[0];
        }
        let x = t * (n - 1) as f64;
        let k = (x.floor() as usize).min(n - 2);
        self.stops[k].lerp(self.stops[k + 1], x - k as f64)
    }

    /// Background color at normalized distance `u` from the
    /// center (1 at the corners).
    fn background(&self, u: f64) -> Rgb {
        match self.bg_center {
            Some(c) => c.lerp(self.bg, u.clamp(0.0, 1.0).powf(0.8)),
            None => self.bg,
        }
    }
}

/// Image geometry.
#[derive(Clone, Debug)]
pub struct View {
    /// Width in pixels.
    pub width: u32,
    /// Height in pixels.
    pub height: u32,
    /// Rotation in degrees. At 30° one arm points straight up.
    pub rotate: f64,
    /// Blank margin as a fraction of the smaller dimension.
    pub margin: f64,
    /// Resolution recorded in the PNG, in dots per inch.
    pub dpi: Option<f64>,
}

/// Mapping between the plane and image pixels, plus mass
/// normalization, computed once per render.
struct Frame {
    scale: f64,
    cos: f64,
    sin: f64,
    cx: f64,
    cy: f64,
    lo: f32,
    hi: f32,
    shading: Shading,
    /// All crystal masses, sorted, for equalization.
    sorted: Vec<f32>,
}

impl Frame {
    fn new(cr: &Crystal, view: &View, shading: Shading) -> Frame {
        let th = view.rotate * PI / 180.0;
        let (sin, cos) = th.sin_cos();
        // Extent of the rotated crystal in lattice units.
        let (mut ex, mut ey) = (1.0f64, 1.0f64);
        let mut masses = Vec::new();
        for (dr, dc, m) in cr.cells() {
            let (x, y) = plane(dr as f64, dc as f64);
            let (rx, ry) = (x * cos - y * sin, x * sin + y * cos);
            ex = ex.max(rx.abs());
            ey = ey.max(ry.abs());
            masses.push(m);
        }
        // Allow for the cell's own hexagon.
        ex += 0.6;
        ey += 0.6;
        let usable = 1.0 - 2.0 * view.margin;
        let scale =
            (view.width as f64 * usable / (2.0 * ex)).min(view.height as f64 * usable / (2.0 * ey));
        masses.sort_by(f32::total_cmp);
        let pct = |p: f64| {
            if masses.is_empty() {
                1.0
            } else {
                masses[((masses.len() - 1) as f64 * p) as usize]
            }
        };
        let lo = pct(0.01);
        let mut hi = pct(0.95);
        if hi <= lo {
            hi = lo + 1.0;
        }
        Frame {
            scale,
            cos,
            sin,
            cx: view.width as f64 / 2.0,
            cy: view.height as f64 / 2.0,
            lo,
            hi,
            shading,
            sorted: masses,
        }
    }

    /// Normalized mass.
    fn norm(&self, m: f32) -> f64 {
        match self.shading {
            Shading::Linear => ((m - self.lo) / (self.hi - self.lo)) as f64,
            Shading::Equalize => {
                let k = self.sorted.partition_point(|&x| x < m);
                k as f64 / self.sorted.len().max(2).saturating_sub(1) as f64
            }
        }
    }

    /// Lattice cell under pixel position `(px, py)`.
    fn cell_at(&self, px: f64, py: f64) -> (isize, isize) {
        let x0 = (px - self.cx) / self.scale;
        let y0 = (self.cy - py) / self.scale;
        // Undo the rotation.
        let x = x0 * self.cos + y0 * self.sin;
        let y = -x0 * self.sin + y0 * self.cos;
        let r = y / H;
        let c = x + r / 2.0;
        hex_round(r, c)
    }

    /// Pixel position of the center of lattice offset `(dr, dc)`.
    fn to_pixel(&self, dr: f64, dc: f64) -> (f64, f64) {
        let (x, y) = plane(dr, dc);
        let (rx, ry) = (x * self.cos - y * self.sin, x * self.sin + y * self.cos);
        (self.cx + rx * self.scale, self.cy - ry * self.scale)
    }
}

/// Plane position of lattice offset `(dr, dc)`.
fn plane(dr: f64, dc: f64) -> (f64, f64) {
    (dc - dr / 2.0, dr * H)
}

/// Nearest lattice cell to fractional coordinates `(r, c)`.
fn hex_round(r: f64, c: f64) -> (isize, isize) {
    // Cube coordinates: x = c, z = -r, y = r - c.
    let (x, z) = (c, -r);
    let y = -x - z;
    let (mut rx, ry, mut rz) = (x.round(), y.round(), z.round());
    let (dx, dy, dz) = ((rx - x).abs(), (ry - y).abs(), (rz - z).abs());
    // Fix up whichever coordinate rounded worst. (If that is y,
    // x and z are already right.)
    if dx > dy && dx > dz {
        rx = -ry - rz;
    } else if dz >= dy {
        rz = -rx - ry;
    }
    (-rz as isize, rx as isize)
}

/// Render to an RGB buffer, `ss`×`ss` supersampled.
pub fn rasterize(cr: &Crystal, style: &Style, view: &View, ss: u32) -> Vec<u8> {
    let f = Frame::new(cr, view, style.shading);
    let (w, h) = (view.width as usize, view.height as usize);
    let half_diag = (f.cx * f.cx + f.cy * f.cy).sqrt();
    let ss = ss.max(1);
    let n = (ss * ss) as f64;
    let mut buf = vec![0u8; w * h * 3];
    buf.par_chunks_mut(w * 3).enumerate().for_each(|(py, row)| {
        for px in 0..w {
            let mut acc = [0.0f64; 3];
            for sy in 0..ss {
                for sx in 0..ss {
                    let x = px as f64 + (sx as f64 + 0.5) / ss as f64;
                    let y = py as f64 + (sy as f64 + 0.5) / ss as f64;
                    let (r, c) = f.cell_at(x, y);
                    let col = match cr.get(r + cr.center as isize, c + cr.center as isize) {
                        Some(m) => style.color(f.norm(m)),
                        None => {
                            let u = ((x - f.cx).powi(2) + (y - f.cy).powi(2)).sqrt() / half_diag;
                            style.background(u)
                        }
                    };
                    acc[0] += col.0 as f64;
                    acc[1] += col.1 as f64;
                    acc[2] += col.2 as f64;
                }
            }
            for k in 0..3 {
                row[px * 3 + k] = (acc[k] / n).round() as u8;
            }
        }
    });
    buf
}

/// Render a PNG file. `note` is stored as a text chunk so the
/// parameters that made a flake travel with the picture.
pub fn write_png(
    cr: &Crystal,
    style: &Style,
    view: &View,
    ss: u32,
    path: &Path,
    note: &str,
) -> io::Result<()> {
    let buf = rasterize(cr, style, view, ss);
    let file = io::BufWriter::new(std::fs::File::create(path)?);
    let mut enc = png::Encoder::new(file, view.width, view.height);
    enc.set_color(png::ColorType::Rgb);
    enc.set_depth(png::BitDepth::Eight);
    if let Some(dpi) = view.dpi {
        let ppm = (dpi / 0.0254).round() as u32;
        enc.set_pixel_dims(Some(png::PixelDimensions {
            xppu: ppm,
            yppu: ppm,
            unit: png::Unit::Meter,
        }));
    }
    enc.add_text_chunk("Software".into(), "snowfake".into())
        .map_err(io::Error::other)?;
    enc.add_text_chunk("Comment".into(), note.into())
        .map_err(io::Error::other)?;
    let mut w = enc.write_header().map_err(io::Error::other)?;
    w.write_image_data(&buf).map_err(io::Error::other)?;
    w.finish().map_err(io::Error::other)
}

/// Number of distinct shades in SVG output.
const SVG_LEVELS: usize = 96;

/// Render an SVG file with one hexagon per crystal cell. Cells
/// are grouped into one path per shade to keep the file small.
pub fn write_svg(
    cr: &Crystal,
    style: &Style,
    view: &View,
    path: &Path,
    note: &str,
) -> io::Result<()> {
    let f = Frame::new(cr, view, style.shading);
    // Hexagon vertex offsets in pixels, relative from one vertex
    // to the next. Cell vertices sit at distance 1/√3 from the
    // center, at 30° + 60°k (plus the view rotation), and we
    // enlarge them slightly so neighbors overlap and no hairline
    // seams show.
    let rad = f.scale / 3f64.sqrt() * 1.02;
    let th = view.rotate * PI / 180.0;
    let verts: Vec<(f64, f64)> = (0..6)
        .map(|k| {
            let a = th + PI / 6.0 + k as f64 * PI / 3.0;
            (rad * a.cos(), -rad * a.sin())
        })
        .collect();
    let mut rel = String::new();
    for k in 1..6 {
        let (dx, dy) = (verts[k].0 - verts[k - 1].0, verts[k].1 - verts[k - 1].1);
        write!(rel, "l{dx:.2} {dy:.2}").unwrap();
    }
    rel.push('z');

    let mut groups = vec![String::new(); SVG_LEVELS];
    for (dr, dc, m) in cr.cells() {
        let t = f.norm(m).clamp(0.0, 1.0);
        let k = ((t * (SVG_LEVELS - 1) as f64).round() as usize).min(SVG_LEVELS - 1);
        let (x, y) = f.to_pixel(dr as f64, dc as f64);
        write!(
            groups[k],
            "M{:.2} {:.2}{rel}",
            x + verts[0].0,
            y + verts[0].1
        )
        .unwrap();
    }

    let (w, h) = (view.width, view.height);
    let mut out = io::BufWriter::new(std::fs::File::create(path)?);
    writeln!(out, r#"<?xml version="1.0" encoding="UTF-8"?>"#)?;
    writeln!(
        out,
        r#"<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">"#
    )?;
    let esc = note
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace("--", "- -");
    writeln!(out, "<!-- snowfake: {esc} -->")?;
    match style.bg_center {
        Some(c) => {
            writeln!(
                out,
                r#"<defs><radialGradient id="bg" cx="50%" cy="50%" r="71%"><stop offset="0" stop-color="{}"/><stop offset="1" stop-color="{}"/></radialGradient></defs>"#,
                c.hex(),
                style.bg.hex()
            )?;
            writeln!(out, r#"<rect width="{w}" height="{h}" fill="url(#bg)"/>"#)?;
        }
        None => writeln!(
            out,
            r#"<rect width="{w}" height="{h}" fill="{}"/>"#,
            style.bg.hex()
        )?,
    }
    for (k, d) in groups.iter().enumerate() {
        if d.is_empty() {
            continue;
        }
        let col = style.color(k as f64 / (SVG_LEVELS - 1) as f64).hex();
        writeln!(out, r#"<path fill="{col}" d="{d}"/>"#)?;
    }
    writeln!(out, "</svg>")?;
    out.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hex_round_finds_cell_centers() {
        for dr in -3..=3 {
            for dc in -3..=3 {
                let (x, y) = plane(dr as f64, dc as f64);
                // Nudge off center a little.
                let (x, y) = (x + 0.2, y - 0.15);
                let r = y / H;
                let c = x + r / 2.0;
                assert_eq!(hex_round(r, c), (dr, dc));
            }
        }
    }

    #[test]
    fn parse_colors() {
        assert_eq!(Rgb::parse("#ff8000").unwrap(), Rgb(255, 128, 0));
        assert!(Rgb::parse("ff80").is_err());
    }
}
