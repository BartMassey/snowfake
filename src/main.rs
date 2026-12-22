//! Generate Gravner–Griffeath "snowfakes".
//!
//! Janko Gravner and David Griffeath, "Modeling Snow Crystal
//! Growth II: A mesoscopic lattice map with plausible dynamics",
//! Physica D: Nonlinear Phenomena 237 (2008) 385–404.

mod params;
mod render;
mod sim;

use clap::Parser;
use params::{Event, Params};
use render::{Rgb, Shading, Style, View};
use sim::{Crystal, Sim};
use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

/// Grow a Gravner–Griffeath snow crystal and render it.
///
/// Parameters start from a preset (default "simple-star") and
/// any of them can be overridden. Output format follows the file
/// extension: .png, .svg, or .sfk (raw crystal, which can be
/// re-rendered later with --load).
#[derive(Parser, Debug)]
#[command(version, after_help = AFTER_HELP)]
struct Args {
    /// Parameter preset (see --list).
    #[arg(short, long, default_value = "simple-star")]
    preset: String,

    /// List presets and palettes, then exit.
    #[arg(long)]
    list: bool,

    /// Output files (.png, .svg, .sfk). May be repeated.
    #[arg(short, long = "output", default_value = "snowfake.png")]
    outputs: Vec<PathBuf>,

    /// Render a crystal saved earlier as .sfk instead of growing.
    #[arg(long)]
    load: Option<PathBuf>,

    /// Vapor density ρ.
    #[arg(long)]
    rho: Option<f64>,
    /// Attachment threshold β for tips and flat edges.
    #[arg(long)]
    beta: Option<f64>,
    /// Knife-edge attachment threshold α.
    #[arg(long)]
    alpha: Option<f64>,
    /// Knife-edge vapor threshold θ.
    #[arg(long)]
    theta: Option<f64>,
    /// Freezing fraction κ.
    #[arg(long)]
    kappa: Option<f64>,
    /// Boundary-mass melting fraction μ.
    #[arg(long)]
    mu: Option<f64>,
    /// Crystal-mass melting fraction γ.
    #[arg(long)]
    gamma: Option<f64>,
    /// Noise level σ.
    #[arg(long)]
    sigma: Option<f64>,
    /// Proportional vapor increase per step.
    #[arg(long)]
    drift: Option<f64>,
    /// Environmental change STEP:FACTOR[:KAPPA]; replaces the
    /// preset's events. May be repeated.
    #[arg(long = "event", value_parser = params::parse_event)]
    events: Vec<Event>,

    /// Stop when the crystal reaches this radius in cells.
    #[arg(short, long)]
    radius: Option<usize>,
    /// Radius of the simulated domain [default: 2 × radius].
    #[arg(long)]
    domain: Option<usize>,
    /// Stop after this many steps.
    #[arg(long)]
    max_steps: Option<u64>,
    /// Random seed for noise.
    #[arg(long, default_value_t = 1)]
    seed: u64,

    /// Image width in pixels.
    #[arg(long, default_value_t = 2400)]
    width: u32,
    /// Image height in pixels [default: same as width].
    #[arg(long)]
    height: Option<u32>,
    /// Card size in inches, e.g. 5x7; sets width and height
    /// from --dpi.
    #[arg(long)]
    card: Option<String>,
    /// Print resolution.
    #[arg(long, default_value_t = 300.0)]
    dpi: f64,
    /// Margin around the flake, as a fraction of the image.
    #[arg(long, default_value_t = 0.06)]
    margin: f64,
    /// Rotation in degrees; 30 points an arm straight up.
    #[arg(long, default_value_t = 30.0)]
    rotate: f64,
    /// Color palette (see --list).
    #[arg(long, default_value = "ice")]
    palette: String,
    /// Override background color (#rrggbb).
    #[arg(long)]
    bg: Option<String>,
    /// Override the background center glow (#rrggbb, or "none").
    #[arg(long)]
    glow: Option<String>,
    /// Override the flake gradient: comma-separated colors from
    /// least to most crystal mass.
    #[arg(long)]
    colors: Option<String>,
    /// Contrast exponent applied to crystal mass shading.
    #[arg(long, default_value_t = 1.0)]
    contrast: f64,
    /// How crystal mass maps onto the color gradient.
    #[arg(long, value_enum, default_value_t = Shading::Linear)]
    shading: Shading,
    /// Supersampling factor for PNG antialiasing.
    #[arg(long, default_value_t = 3)]
    supersample: u32,
}

const AFTER_HELP: &str = "\
Examples:
  snowfake -o star.png
  snowfake -p stellar-dendrite --palette gold --card 5x7 -o card.png
  snowfake -p fern -o fern.sfk -o fern.svg
  snowfake --load fern.sfk --palette frost -o fern-print.png";

fn main() -> ExitCode {
    match run(Args::parse()) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("snowfake: {e}");
            ExitCode::FAILURE
        }
    }
}

fn list() {
    println!("Presets:");
    for p in params::presets() {
        println!("  {:<18} {}", p.name, p.description);
    }
    println!("\nPalettes:");
    for (name, desc) in render::palettes() {
        println!("  {name:<18} {desc}");
    }
}

/// Build the model parameters from the preset and overrides.
fn build_params(args: &Args, mut p: Params) -> Params {
    let set = |dst: &mut f64, v: Option<f64>| {
        if let Some(v) = v {
            *dst = v;
        }
    };
    set(&mut p.rho, args.rho);
    set(&mut p.beta, args.beta);
    set(&mut p.alpha, args.alpha);
    set(&mut p.theta, args.theta);
    set(&mut p.kappa, args.kappa);
    set(&mut p.mu, args.mu);
    set(&mut p.gamma, args.gamma);
    set(&mut p.sigma, args.sigma);
    set(&mut p.drift, args.drift);
    if !args.events.is_empty() {
        p.events = args.events.clone();
    }
    p
}

/// Grow a crystal according to the arguments.
fn grow(args: &Args) -> Result<(Crystal, String), String> {
    let preset = params::preset(&args.preset)
        .ok_or_else(|| format!("unknown preset {:?} (try --list)", args.preset))?;
    let params = build_params(args, preset.params.clone());
    let radius = args.radius.unwrap_or(preset.radius).max(4);
    let domain = args.domain.unwrap_or(2 * radius).max(radius + 4);
    let max_steps = args.max_steps.unwrap_or(preset.max_steps);
    let note = format!("preset={} {params} seed={}", args.preset, args.seed);
    eprintln!("{note}");
    eprintln!(
        "growing to radius {radius} in a domain of radius {domain}, at most {max_steps} steps"
    );

    let mut sim = Sim::new(params, domain, args.seed);
    let start = Instant::now();
    let mut last_report = Instant::now();
    let limit = domain.saturating_sub(3);
    while sim.radius < radius && sim.step < max_steps {
        sim.step();
        if sim.radius >= limit {
            eprintln!("\nwarning: crystal reached the edge of the domain");
            break;
        }
        if last_report.elapsed().as_millis() >= 500 {
            eprint!(
                "\r  step {:>7}  radius {:>4}/{radius}  cells {:>8}",
                sim.step, sim.radius, sim.attached_count
            );
            last_report = Instant::now();
        }
    }
    eprintln!(
        "\r  step {:>7}  radius {:>4}/{radius}  cells {:>8}  ({:.1}s)",
        sim.step,
        sim.radius,
        sim.attached_count,
        start.elapsed().as_secs_f64()
    );
    if sim.radius < radius {
        eprintln!(
            "note: stopped at the step limit before reaching radius {radius}; \
             raise --max-steps for a bigger flake"
        );
    }
    let note = format!("{note} steps={} radius={}", sim.step, sim.radius);
    Ok((sim.crystal(), note))
}

/// Build the rendering style from the arguments.
fn build_style(args: &Args) -> Result<Style, String> {
    let mut style = Style::named(&args.palette)
        .ok_or_else(|| format!("unknown palette {:?} (try --list)", args.palette))?;
    if let Some(bg) = &args.bg {
        style.bg = Rgb::parse(bg)?;
        if args.glow.is_none() {
            style.bg_center = None;
        }
    }
    match args.glow.as_deref() {
        None => {}
        Some("none") => style.bg_center = None,
        Some(g) => style.bg_center = Some(Rgb::parse(g)?),
    }
    if let Some(cs) = &args.colors {
        style.stops = cs
            .split(',')
            .map(|c| Rgb::parse(c.trim()))
            .collect::<Result<_, _>>()?;
        if style.stops.is_empty() {
            return Err("--colors needs at least one color".into());
        }
    }
    style.gamma = args.contrast;
    style.shading = args.shading;
    Ok(style)
}

/// Work out image dimensions from --card or --width/--height.
fn build_view(args: &Args) -> Result<View, String> {
    let (width, height) = match &args.card {
        Some(card) => {
            let (w, h) = card
                .split_once(['x', 'X'])
                .ok_or_else(|| format!("bad card size {card:?}: want WxH in inches"))?;
            let inch = |s: &str| {
                s.trim()
                    .parse::<f64>()
                    .map_err(|e| format!("bad card size {card:?}: {e}"))
            };
            (
                (inch(w)? * args.dpi).round() as u32,
                (inch(h)? * args.dpi).round() as u32,
            )
        }
        None => (args.width, args.height.unwrap_or(args.width)),
    };
    if width == 0 || height == 0 {
        return Err("image size must be positive".into());
    }
    Ok(View {
        width,
        height,
        rotate: args.rotate,
        margin: args.margin.clamp(0.0, 0.45),
        dpi: Some(args.dpi),
    })
}

fn run(args: Args) -> Result<(), String> {
    if args.list {
        list();
        return Ok(());
    }
    let style = build_style(&args)?;
    let view = build_view(&args)?;
    let (crystal, note) = match &args.load {
        Some(path) => Crystal::load(path).map_err(|e| format!("{}: {e}", path.display()))?,
        None => grow(&args)?,
    };
    for out in &args.outputs {
        let ext = out
            .extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase);
        let res = match ext.as_deref() {
            Some("png") => render::write_png(&crystal, &style, &view, args.supersample, out, &note),
            Some("svg") => render::write_svg(&crystal, &style, &view, out, &note),
            Some("sfk") => crystal.save(out, &note),
            _ => {
                return Err(format!(
                    "{}: unknown output type (want .png, .svg or .sfk)",
                    out.display()
                ));
            }
        };
        res.map_err(|e| format!("{}: {e}", out.display()))?;
        eprintln!("wrote {} ({}x{})", out.display(), view.width, view.height);
    }
    Ok(())
}
