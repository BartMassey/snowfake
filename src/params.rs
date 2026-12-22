//! Model parameters and named presets.
//!
//! Parameter names follow Gravner and Griffeath, "Modeling Snow
//! Crystal Growth II", Physica D 237 (2008) 385–404. The presets
//! are taken from the appendix of that paper ("Parameter values
//! used in figures"); the figure each one comes from is noted.

use std::fmt;

/// A change to the environment at a given time step.
///
/// The paper uses these to model a crystal drifting through
/// different parts of a cloud: vapor density drops suddenly, and
/// sometimes the freezing rate changes with it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Event {
    /// Time step at which the event fires.
    pub step: u64,
    /// Factor by which all diffusive mass is multiplied.
    pub vapor_factor: f64,
    /// New value of κ, if it changes.
    pub kappa: Option<f64>,
}

/// The parameters of the Gravner–Griffeath model.
#[derive(Clone, Debug, PartialEq)]
pub struct Params {
    /// ρ: initial vapor density. Typically 0.3..0.9.
    pub rho: f64,
    /// β: boundary mass needed to attach with 1 or 2 attached
    /// neighbors. Typically 1.05..3.
    pub beta: f64,
    /// α: boundary mass needed to attach with 3 attached
    /// neighbors when the neighborhood vapor is below θ.
    pub alpha: f64,
    /// θ: neighborhood vapor threshold for the α rule.
    pub theta: f64,
    /// κ: fraction of boundary vapor that freezes directly.
    pub kappa: f64,
    /// μ: fraction of boundary mass that melts back to vapor.
    pub mu: f64,
    /// γ: fraction of (unattached) crystal mass that melts back
    /// to vapor.
    pub gamma: f64,
    /// σ: noise; each step every vapor cell is multiplied by
    /// 1 ± σ with equal probability.
    pub sigma: f64,
    /// Proportional increase of all vapor at each step (the
    /// paper's footnote b, modeling a snowflake falling faster).
    /// Negative values make the vapor decrease.
    pub drift: f64,
    /// Sudden environmental changes.
    pub events: Vec<Event>,
}

impl Default for Params {
    /// The "simple star" of Fig. 13 (left): quick to grow and
    /// very pretty.
    fn default() -> Self {
        preset("simple-star").unwrap().params
    }
}

impl fmt::Display for Params {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "rho={} beta={} alpha={} theta={} kappa={} mu={} \
             gamma={} sigma={} drift={}",
            self.rho,
            self.beta,
            self.alpha,
            self.theta,
            self.kappa,
            self.mu,
            self.gamma,
            self.sigma,
            self.drift
        )?;
        for e in &self.events {
            write!(f, " event={}:{}", e.step, e.vapor_factor)?;
            if let Some(k) = e.kappa {
                write!(f, ":{k}")?;
            }
        }
        Ok(())
    }
}

/// A named parameter set with recommended simulation extents.
#[derive(Clone, Debug)]
pub struct Preset {
    /// Name used on the command line.
    pub name: &'static str,
    /// Short human description.
    pub description: &'static str,
    /// Model parameters.
    pub params: Params,
    /// Suggested crystal radius (in cells) at which to stop.
    pub radius: usize,
    /// Suggested step limit.
    pub max_steps: u64,
}

/// Shorthand constructor for a preset's parameters.
#[allow(clippy::too_many_arguments)]
fn p(
    rho: f64,
    beta: f64,
    alpha: f64,
    theta: f64,
    kappa: f64,
    mu: f64,
    gamma: f64,
    sigma: f64,
) -> Params {
    Params {
        rho,
        beta,
        alpha,
        theta,
        kappa,
        mu,
        gamma,
        sigma,
        drift: 0.0,
        events: Vec::new(),
    }
}

/// All built-in presets.
pub fn presets() -> Vec<Preset> {
    let ev = |step, vapor_factor, kappa| Event {
        step,
        vapor_factor,
        kappa,
    };
    vec![
        Preset {
            name: "simple-star",
            description: "Fig. 13 left: six faceted arms, rich ridges",
            params: p(0.65, 1.75, 0.2, 0.026, 0.15, 0.015, 0.0001, 0.0),
            radius: 200,
            max_steps: 40_000,
        },
        Preset {
            name: "stellar-dendrite",
            description: "Fig. 2 bottom: classic branched stellar dendrite",
            params: p(0.64, 1.6, 0.21, 0.0205, 0.07, 0.015, 0.00005, 0.0),
            radius: 200,
            max_steps: 40_000,
        },
        Preset {
            name: "sectored-plate",
            description: "Fig. 2 top: sectored plate in rising vapor",
            params: Params {
                drift: 0.00002,
                ..p(0.8, 2.9, 0.006, 0.004, 0.05, 0.015, 0.0001, 0.0)
            },
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "fern",
            description: "Fig. 10 left (beta = 1.9): fernlike dendrite",
            params: p(0.8, 1.9, 0.004, 0.001, 0.05, 0.015, 0.0001, 0.0),
            radius: 200,
            max_steps: 40_000,
        },
        Preset {
            name: "delicate-dendrite",
            description: "Fig. 12 left (mu = 0.04): delicate stellar dendrite",
            params: p(0.5, 1.4, 0.1, 0.005, 0.001, 0.04, 0.001, 0.0),
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "stellar-plate",
            description: "Fig. 12 right (mu = 0.09): stellar plate",
            params: p(0.5, 1.4, 0.1, 0.005, 0.001, 0.09, 0.001, 0.0),
            radius: 200,
            max_steps: 100_000,
        },
        Preset {
            name: "plate",
            description: "Fig. 9 left (rho = 0.4): hexagonal plate",
            params: p(0.4, 1.3, 0.08, 0.025, 0.003, 0.07, 0.00005, 0.0),
            radius: 160,
            max_steps: 150_000,
        },
        Preset {
            name: "plate-ends",
            description: "Fig. 13 middle: stellar crystal with plate ends (slow)",
            params: p(0.36, 1.09, 0.01, 0.0745, 0.0001, 0.14, 0.00001, 0.0),
            radius: 160,
            max_steps: 200_000,
        },
        Preset {
            name: "dendrite-ends",
            description: "Fig. 13 right: plate with dendrite ends",
            params: p(0.38, 1.06, 0.35, 0.112, 0.001, 0.14, 0.00006, 0.0),
            radius: 200,
            max_steps: 100_000,
        },
        Preset {
            name: "ribbed-plate",
            description: "Fig. 14 right: hexagonal plate with ribs",
            params: p(0.37, 1.09, 0.02, 0.09, 0.003, 0.12, 0.000001, 0.0),
            radius: 160,
            max_steps: 200_000,
        },
        Preset {
            name: "rising-plate",
            description: "Fig. 15 top left: plate turning dendritic as vapor rises",
            params: Params {
                drift: 0.00002,
                ..p(0.65, 1.8, 0.6, 0.067, 0.001, 0.05, 0.0005, 0.0)
            },
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "faceting-dendrite",
            description: "Fig. 15 top right: dendrite faceting as vapor falls",
            params: Params {
                drift: -0.00001,
                ..p(0.5, 1.3, 0.08, 0.025, 0.003, 0.07, 0.00005, 0.0)
            },
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "broad-facets",
            description: "Fig. 15 bottom left: dendrite that grows broad facets",
            params: Params {
                events: vec![ev(4000, 0.6, None)],
                ..p(0.66, 1.6, 0.4, 0.025, 0.075, 0.015, 0.00005, 0.0)
            },
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "curved-ridges",
            description: "Fig. 15 bottom middle: outwardly curved ridges",
            params: Params {
                events: vec![ev(10_000, 0.7, Some(0.01))],
                ..p(0.65, 1.75, 0.2, 0.026, 0.15, 0.015, 0.00001, 0.0)
            },
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "rimmed-plate",
            description: "Fig. 15 bottom right: plate with a thick rim",
            params: Params {
                events: vec![ev(7500, 0.6, None)],
                ..p(0.6, 1.3, 0.3, 0.1, 0.0001, 0.1, 0.0001, 0.0)
            },
            radius: 180,
            max_steps: 100_000,
        },
        Preset {
            name: "noisy-sectored",
            description: "Fig. 16 left: sectored branches with slight noise",
            params: p(0.66, 1.6, 0.4, 0.025, 0.075, 0.015, 0.00005, 0.000006),
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "noisy-star",
            description: "Fig. 16 middle: star with slight noise",
            params: p(0.65, 1.6, 0.2, 0.0245, 0.1, 0.015, 0.00005, 0.00001),
            radius: 200,
            max_steps: 60_000,
        },
        Preset {
            name: "noisy-dendrite",
            description: "Fig. 16 right: faceted dendrite with slight noise",
            params: p(0.8, 2.6, 0.006, 0.005, 0.05, 0.015, 0.0001, 0.00005),
            radius: 200,
            max_steps: 60_000,
        },
    ]
}

/// Look up a preset by name.
pub fn preset(name: &str) -> Option<Preset> {
    presets().into_iter().find(|p| p.name == name)
}

/// Parse an event given as `STEP:FACTOR[:KAPPA]`.
pub fn parse_event(s: &str) -> Result<Event, String> {
    let parts: Vec<&str> = s.split(':').collect();
    if !(2..=3).contains(&parts.len()) {
        return Err(format!("expected STEP:FACTOR[:KAPPA], got {s:?}"));
    }
    let step = parts[0]
        .parse()
        .map_err(|e| format!("bad step {:?}: {e}", parts[0]))?;
    let vapor_factor = parts[1]
        .parse()
        .map_err(|e| format!("bad factor {:?}: {e}", parts[1]))?;
    let kappa = match parts.get(2) {
        Some(k) => Some(k.parse().map_err(|e| format!("bad kappa {k:?}: {e}"))?),
        None => None,
    };
    Ok(Event {
        step,
        vapor_factor,
        kappa,
    })
}
