//! The Gravner–Griffeath snow crystal lattice map.
//!
//! # Lattice
//!
//! The triangular lattice is stored on a square array: cell
//! `(r, c)` has the six neighbors `(r±1, c)`, `(r, c±1)`,
//! `(r+1, c+1)` and `(r-1, c-1)`. In the plane, cell `(r, c)` sits
//! at `(c - r/2, r·√3/2)`, so all six neighbors are at distance 1.
//!
//! # Domain
//!
//! The simulated region is the hexagon of cells within lattice
//! distance `domain` of the center. Cells outside it form a vapor
//! reservoir held at the ambient density. Because the domain is a
//! hexagon, the reservoir does not break the crystal's six-fold
//! symmetry.
//!
//! # Arithmetic
//!
//! All masses are fixed-point integers (`SCALE` units per unit of
//! mass). Integer addition is associative, so a neighborhood sum
//! comes out identical whichever direction it is taken in, and the
//! deterministic model keeps its exact dihedral symmetry. With
//! floating point, rounding differences between the six arms get
//! amplified by the threshold rules and the arms drift apart.

use crate::params::Params;
use rayon::prelude::*;

/// Fixed-point units per unit of mass.
pub const SCALE: f64 = (1u64 << 40) as f64;

/// Convert a mass to fixed point.
pub fn to_fixed(m: f64) -> i64 {
    (m * SCALE).round() as i64
}

/// Convert a fixed-point mass to floating point.
pub fn from_fixed(m: i64) -> f64 {
    m as f64 / SCALE
}

/// Multiply a fixed-point mass by a real factor, rounding.
fn scale_by(m: i64, f: f64) -> i64 {
    (m as f64 * f).round() as i64
}

/// Lattice distance between the origin and offset `(dr, dc)`.
pub fn hex_dist(dr: isize, dc: isize) -> usize {
    if (dr >= 0) == (dc >= 0) {
        dr.unsigned_abs().max(dc.unsigned_abs())
    } else {
        dr.unsigned_abs() + dc.unsigned_abs()
    }
}

/// Column range (inclusive) of cells in row offset `dr` that lie
/// within lattice distance `radius` of the center, as offsets.
fn hex_row_range(dr: isize, radius: isize) -> (isize, isize) {
    if dr >= 0 {
        (dr - radius, radius)
    } else {
        (-radius, radius + dr)
    }
}

/// Simulation state.
pub struct Sim {
    /// Model parameters (κ may change during a run).
    pub params: Params,
    /// Radius of the simulated hexagonal domain.
    pub domain: usize,
    /// Side of the square storage array.
    pub side: usize,
    /// Index of the center row and column.
    pub center: usize,
    /// Current time step.
    pub step: u64,
    /// Largest lattice distance of an attached cell from center.
    pub radius: usize,
    /// Number of attached cells.
    pub attached_count: usize,
    /// Attachment flags.
    a: Vec<bool>,
    /// Boundary mass (quasi-liquid).
    b: Vec<i64>,
    /// Crystal mass (ice).
    c: Vec<i64>,
    /// Diffusive mass (vapor).
    d: Vec<i64>,
    /// Scratch buffer for diffusion.
    d_next: Vec<i64>,
    /// Neighbor index offsets in the flat array.
    nbrs: [isize; 6],
    /// Noise seed.
    seed: u64,
}

/// SplitMix64 hash, used as a stateless parallel noise source.
fn splitmix(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

impl Sim {
    /// Create a simulation with a single crystal cell at the
    /// center of a hexagonal domain of radius `domain`.
    pub fn new(params: Params, domain: usize, seed: u64) -> Self {
        assert!(domain >= 4, "domain too small");
        let side = 2 * domain + 3;
        let center = domain + 1;
        let n = side * side;
        let w = side as isize;
        let rho = to_fixed(params.rho);
        let mut sim = Sim {
            params,
            domain,
            side,
            center,
            step: 0,
            radius: 0,
            attached_count: 1,
            a: vec![false; n],
            b: vec![0; n],
            c: vec![0; n],
            d: vec![rho; n],
            d_next: vec![rho; n],
            nbrs: [-w - 1, -w, -1, 1, w, w + 1],
            seed,
        };
        let o = sim.idx(center, center);
        sim.a[o] = true;
        sim.c[o] = to_fixed(1.0);
        sim.d[o] = 0;
        sim.d_next[o] = 0;
        sim
    }

    /// Flat index of cell `(r, c)`.
    #[inline]
    pub fn idx(&self, r: usize, c: usize) -> usize {
        r * self.side + c
    }

    /// Total mass in the domain (excluding the reservoir).
    #[cfg(test)]
    pub fn total_mass(&self) -> f64 {
        let mut t: i128 = 0;
        self.for_hex(self.domain, |i| {
            t += (self.b[i] + self.c[i] + self.d[i]) as i128;
        });
        t as f64 / SCALE
    }

    /// Call `f` on the index of each cell within lattice distance
    /// `radius` of the center.
    #[cfg(test)]
    fn for_hex(&self, radius: usize, mut f: impl FnMut(usize)) {
        let rad = radius as isize;
        for dr in -rad..=rad {
            let (lo, hi) = hex_row_range(dr, rad);
            let r = (self.center as isize + dr) as usize;
            for dc in lo..=hi {
                let c = (self.center as isize + dc) as usize;
                f(self.idx(r, c));
            }
        }
    }

    /// Absolute column range of row `r` inside lattice distance
    /// `radius`, or `None` if the row lies outside it.
    fn row_span(&self, r: usize, radius: usize) -> Option<(usize, usize)> {
        let dr = r as isize - self.center as isize;
        let rad = radius as isize;
        if dr.abs() > rad {
            return None;
        }
        let (lo, hi) = hex_row_range(dr, rad);
        let c0 = self.center as isize;
        Some(((c0 + lo) as usize, (c0 + hi) as usize))
    }

    /// Advance the simulation by one time step. Returns the
    /// number of cells that attached.
    pub fn step(&mut self) -> usize {
        self.step += 1;
        for e in self.params.events.clone() {
            if e.step == self.step {
                self.scale_vapor(e.vapor_factor);
                if let Some(k) = e.kappa {
                    self.params.kappa = k;
                }
            }
        }
        self.diffuse_and_freeze();
        let n = self.attach();
        self.melt();
        if self.params.sigma != 0.0 {
            self.noise();
        }
        if self.params.drift != 0.0 {
            self.scale_vapor(1.0 + self.params.drift);
        }
        n
    }

    /// Steps i and ii: diffusion everywhere outside the crystal,
    /// then freezing at boundary cells. Freezing only needs a
    /// cell's own post-diffusion vapor, so the two are fused.
    fn diffuse_and_freeze(&mut self) {
        let side = self.side;
        let nbrs = self.nbrs;
        let kappa = self.params.kappa;
        let domain = self.domain;
        let center = self.center;
        let a = &self.a;
        let d = &self.d;
        self.d_next
            .par_chunks_mut(side)
            .zip(self.b.par_chunks_mut(side))
            .zip(self.c.par_chunks_mut(side))
            .enumerate()
            .for_each(|(r, ((dn, b), c))| {
                let row = r * side;
                // Reservoir cells carry over unchanged.
                dn.copy_from_slice(&d[row..row + side]);
                let dr = r as isize - center as isize;
                if dr.unsigned_abs() > domain {
                    return;
                }
                let (lo, hi) = hex_row_range(dr, domain as isize);
                let lo = (center as isize + lo) as usize;
                let hi = (center as isize + hi) as usize;
                for col in lo..=hi {
                    let i = row + col;
                    if a[i] {
                        dn[col] = 0;
                        continue;
                    }
                    let own = d[i];
                    let mut sum = own;
                    let mut boundary = false;
                    for &o in &nbrs {
                        let j = (i as isize + o) as usize;
                        if a[j] {
                            // Reflecting boundary at the crystal.
                            sum += own;
                            boundary = true;
                        } else {
                            sum += d[j];
                        }
                    }
                    let nd = (sum + 3) / 7;
                    if boundary {
                        let k = scale_by(nd, kappa);
                        b[col] += nd - k;
                        c[col] += k;
                        dn[col] = 0;
                    } else {
                        dn[col] = nd;
                    }
                }
            });
        std::mem::swap(&mut self.d, &mut self.d_next);
    }

    /// Step iii: attachment. All decisions are made from the
    /// state before any cell attaches this step, then applied.
    fn attach(&mut self) -> usize {
        let one = to_fixed(1.0);
        let beta = to_fixed(self.params.beta);
        let alpha = to_fixed(self.params.alpha);
        let theta = to_fixed(self.params.theta);
        let reach = (self.radius + 1).min(self.domain);
        let rows: Vec<usize> = (self.center - reach..=self.center + reach).collect();
        let this = &*self;
        let joins: Vec<usize> = rows
            .par_iter()
            .flat_map_iter(|&r| {
                let (lo, hi) = this.row_span(r, reach).unwrap();
                (lo..=hi).filter_map(move |col| {
                    let i = this.idx(r, col);
                    if this.a[i] {
                        return None;
                    }
                    let mut n = 0;
                    for &o in &this.nbrs {
                        n += this.a[(i as isize + o) as usize] as u32;
                    }
                    let b = this.b[i];
                    let join = match n {
                        0 => false,
                        1 | 2 => b >= beta,
                        3 => {
                            b >= one
                                || (b >= alpha && {
                                    let mut s = this.d[i];
                                    for &o in &this.nbrs {
                                        s += this.d[(i as isize + o) as usize];
                                    }
                                    s < theta
                                })
                        }
                        _ => true,
                    };
                    join.then_some(i)
                })
            })
            .collect();
        for &i in &joins {
            self.a[i] = true;
            self.c[i] += self.b[i];
            self.b[i] = 0;
            let r = i / self.side;
            let col = i % self.side;
            let dist = hex_dist(
                r as isize - self.center as isize,
                col as isize - self.center as isize,
            );
            self.radius = self.radius.max(dist);
        }
        self.attached_count += joins.len();
        joins.len()
    }

    /// Step iv: melting at boundary cells.
    fn melt(&mut self) {
        let mu = self.params.mu;
        let gamma = self.params.gamma;
        let reach = (self.radius + 1).min(self.domain);
        let side = self.side;
        let center = self.center;
        let nbrs = self.nbrs;
        let a = &self.a;
        let r0 = center - reach;
        let r1 = center + reach;
        let span = r0 * side..(r1 + 1) * side;
        self.b[span.clone()]
            .par_chunks_mut(side)
            .zip(self.c[span.clone()].par_chunks_mut(side))
            .zip(self.d[span].par_chunks_mut(side))
            .enumerate()
            .for_each(|(k, ((b, c), d))| {
                let r = r0 + k;
                let dr = r as isize - center as isize;
                let (lo, hi) = hex_row_range(dr, reach as isize);
                let lo = (center as isize + lo) as usize;
                let hi = (center as isize + hi) as usize;
                for col in lo..=hi {
                    let i = r * side + col;
                    if a[i] {
                        continue;
                    }
                    let boundary = nbrs.iter().any(|&o| a[(i as isize + o) as usize]);
                    if !boundary {
                        continue;
                    }
                    let mb = scale_by(b[col], mu);
                    let mc = scale_by(c[col], gamma);
                    b[col] -= mb;
                    c[col] -= mc;
                    d[col] += mb + mc;
                }
            });
    }

    /// Step v: multiply each vapor cell in the domain by 1 ± σ.
    fn noise(&mut self) {
        let sigma = self.params.sigma;
        let side = self.side;
        let domain = self.domain;
        let center = self.center;
        let key = splitmix(self.seed ^ splitmix(self.step));
        self.d.par_chunks_mut(side).enumerate().for_each(|(r, d)| {
            let dr = r as isize - center as isize;
            if dr.unsigned_abs() > domain {
                return;
            }
            let (lo, hi) = hex_row_range(dr, domain as isize);
            let lo = (center as isize + lo) as usize;
            let hi = (center as isize + hi) as usize;
            for (col, v) in d.iter_mut().enumerate().take(hi + 1).skip(lo) {
                let h = splitmix(key ^ (r * side + col) as u64);
                let f = if h & 1 == 0 { 1.0 + sigma } else { 1.0 - sigma };
                *v = scale_by(*v, f);
            }
        });
    }

    /// Multiply all vapor, reservoir included, by `f`.
    fn scale_vapor(&mut self, f: f64) {
        self.d.par_iter_mut().for_each(|d| *d = scale_by(*d, f));
    }

    /// Extract the crystal for rendering or saving.
    pub fn crystal(&self) -> Crystal {
        let mut mass = vec![f32::NAN; self.side * self.side];
        for (i, m) in mass.iter_mut().enumerate() {
            if self.a[i] {
                *m = from_fixed(self.c[i]) as f32;
            }
        }
        Crystal {
            side: self.side,
            center: self.center,
            radius: self.radius,
            mass,
        }
    }
}

/// A grown crystal: crystal mass of each attached cell.
#[derive(Clone, Debug, PartialEq)]
pub struct Crystal {
    /// Side of the square storage array.
    pub side: usize,
    /// Index of the center row and column.
    pub center: usize,
    /// Largest lattice distance of an attached cell from center.
    pub radius: usize,
    /// Crystal mass per cell, `NAN` where not attached.
    pub mass: Vec<f32>,
}

impl Crystal {
    /// Crystal mass at `(r, c)`, if attached and in range.
    #[inline]
    pub fn get(&self, r: isize, c: isize) -> Option<f32> {
        if r < 0 || c < 0 || r >= self.side as isize || c >= self.side as isize {
            return None;
        }
        let m = self.mass[r as usize * self.side + c as usize];
        (!m.is_nan()).then_some(m)
    }

    /// Iterate over attached cells as `(dr, dc, mass)`, with
    /// offsets relative to the center.
    pub fn cells(&self) -> impl Iterator<Item = (isize, isize, f32)> + '_ {
        self.mass.iter().enumerate().filter_map(move |(i, &m)| {
            if m.is_nan() {
                return None;
            }
            let r = (i / self.side) as isize - self.center as isize;
            let c = (i % self.side) as isize - self.center as isize;
            Some((r, c, m))
        })
    }

    /// Write the crystal in a simple binary format.
    pub fn save(&self, path: &std::path::Path, note: &str) -> std::io::Result<()> {
        use std::io::Write;
        let mut w = std::io::BufWriter::new(std::fs::File::create(path)?);
        w.write_all(b"SNOWFAKE1\n")?;
        w.write_all(&(note.len() as u32).to_le_bytes())?;
        w.write_all(note.as_bytes())?;
        for v in [self.side, self.center, self.radius] {
            w.write_all(&(v as u32).to_le_bytes())?;
        }
        for m in &self.mass {
            w.write_all(&m.to_le_bytes())?;
        }
        w.flush()
    }

    /// Read a crystal written by [`Crystal::save`]. Returns the
    /// crystal and the note stored with it.
    pub fn load(path: &std::path::Path) -> std::io::Result<(Crystal, String)> {
        use std::io::{Error, ErrorKind};
        let buf = std::fs::read(path)?;
        let bad = || Error::new(ErrorKind::InvalidData, "not a snowfake crystal file");
        let rest = buf.strip_prefix(b"SNOWFAKE1\n").ok_or_else(bad)?;
        let mut pos = 0;
        let u32_at = |pos: &mut usize| -> std::io::Result<u32> {
            let bytes = rest.get(*pos..*pos + 4).ok_or_else(bad)?;
            *pos += 4;
            Ok(u32::from_le_bytes(bytes.try_into().unwrap()))
        };
        let nlen = u32_at(&mut pos)? as usize;
        let note = rest.get(pos..pos + nlen).ok_or_else(bad)?;
        let note = String::from_utf8_lossy(note).into_owned();
        pos += nlen;
        let side = u32_at(&mut pos)? as usize;
        let center = u32_at(&mut pos)? as usize;
        let radius = u32_at(&mut pos)? as usize;
        let body = rest.get(pos..).ok_or_else(bad)?;
        if body.len() != side * side * 4 {
            return Err(bad());
        }
        let mass = body
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&b| f32::from_le_bytes(b))
            .collect();
        Ok((
            Crystal {
                side,
                center,
                radius,
                mass,
            },
            note,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::params::preset;

    /// Rotate offset `(dr, dc)` by 60° about the center.
    fn rot60(dr: isize, dc: isize) -> (isize, isize) {
        // The basis vectors are e_c at 0° and e_r at 120°.
        // Rotating by 60° sends e_c to e_r + e_c and e_r to -e_c.
        (dc, dc - dr)
    }

    #[test]
    fn rot60_is_lattice_rotation() {
        // Six rotations return to the start; neighbors map to
        // neighbors.
        let mut p = (2, 5);
        for _ in 0..6 {
            p = rot60(p.0, p.1);
        }
        assert_eq!(p, (2, 5));
        for (dr, dc) in [(-1, -1), (-1, 0), (0, -1), (0, 1), (1, 0), (1, 1)] {
            let (r, c) = rot60(dr, dc);
            assert_eq!(hex_dist(r, c), 1);
        }
    }

    #[test]
    fn deterministic_growth_is_symmetric() {
        let mut sim = Sim::new(preset("simple-star").unwrap().params, 60, 1);
        while sim.radius < 30 && sim.step < 20_000 {
            sim.step();
        }
        assert!(sim.radius >= 30, "crystal did not grow");
        let cr = sim.crystal();
        let cells: Vec<_> = cr.cells().collect();
        assert!(cells.len() > 100);
        for &(dr, dc, m) in &cells {
            let (r2, c2) = rot60(dr, dc);
            let m2 = cr
                .get(r2 + cr.center as isize, c2 + cr.center as isize)
                .expect("rotated cell not attached");
            assert_eq!(m, m2, "mass differs under rotation at {dr},{dc}");
            // Swapping e_r and e_c is a mirror about the 60° line.
            let m3 = cr
                .get(dc + cr.center as isize, dr + cr.center as isize)
                .expect("reflected cell not attached");
            assert_eq!(m, m3);
        }
    }

    #[test]
    fn mass_is_conserved_before_reaching_reservoir() {
        let mut sim = Sim::new(preset("stellar-dendrite").unwrap().params, 200, 1);
        let m0 = sim.total_mass();
        for _ in 0..150 {
            sim.step();
        }
        let m1 = sim.total_mass();
        assert!((m1 - m0).abs() / m0 < 1e-9, "{m0} -> {m1}");
        assert!(sim.attached_count > 1);
    }

    #[test]
    fn save_and_load_round_trip() {
        let mut sim = Sim::new(Params::default(), 20, 1);
        for _ in 0..500 {
            sim.step();
        }
        let cr = sim.crystal();
        let dir = std::env::temp_dir().join(format!("snowfake-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("t.sfk");
        cr.save(&path, "hello").unwrap();
        let (cr2, note) = Crystal::load(&path).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        assert_eq!(note, "hello");
        assert_eq!(cr.side, cr2.side);
        assert_eq!(cr.radius, cr2.radius);
        assert!(
            cr.mass
                .iter()
                .zip(&cr2.mass)
                .all(|(a, b)| a.to_bits() == b.to_bits())
        );
    }
}
