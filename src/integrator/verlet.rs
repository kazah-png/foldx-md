//! Velocity Verlet molecular dynamics with optional RATTLE (SHAKE + velocity projection)
//! constraints on X–H bonds and a Langevin (Ornstein–Uhlenbeck) thermostat.
//!
//! One step of length Δt ("BAB" + "O" splitting):
//!
//! ```text
//! v ← v + (Δt/2) F/m                         (B)
//! x ← x + Δt v ;  SHAKE(x) ;  v ← Δx/Δt      (A + RATTLE position stage)
//! F ← −∇U(x)
//! v ← v + (Δt/2) F/m ;  RATTLE(v)            (B + RATTLE velocity stage)
//! v ← c₁ v + c₂ √(k_BT/m) ξ ;  RATTLE(v)     (O, only if γ > 0)
//! ```
//!
//! with c₁ = e^{−γΔt}, c₂ = √(1 − c₁²) and ξ ~ N(0, 1) from a seeded `ChaCha8Rng`. With γ = 0 this
//! reduces exactly to the symplectic, time-reversible velocity Verlet / RATTLE integrator (NVE).
//!
//! Units: Å, fs, amu, kcal/mol. Acceleration a = F/m · 4.184×10⁻⁴ Å/fs².

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::chem::amino_acids::AtomType;
use crate::chem::polypeptide::Topology;
use crate::forcefield::parameters::{ACCEL_CONVERSION, BOLTZMANN};
use crate::forcefield::{EnergyTerms, ForceField, NeighborList};
use crate::math::Vec3;

/// MD settings.
#[derive(Clone, Copy, Debug)]
pub struct MdSettings {
    /// Time step (fs).
    pub timestep: f64,
    /// Thermostat / initial-velocity temperature (K).
    pub temperature: f64,
    /// Langevin friction γ (ps⁻¹); 0 gives NVE.
    pub friction: f64,
    /// Constrain bonds involving hydrogen with RATTLE.
    pub constrain_h_bonds: bool,
    /// Relative constraint tolerance |r² − d₀²| / d₀².
    pub constraint_tolerance: f64,
    pub max_constraint_iterations: usize,
    pub seed: u64,
}

impl Default for MdSettings {
    fn default() -> Self {
        Self {
            timestep: 1.0,
            temperature: 300.0,
            friction: 1.0,
            constrain_h_bonds: false,
            constraint_tolerance: 1e-12,
            max_constraint_iterations: 500,
            seed: 2024,
        }
    }
}

/// Holonomic distance constraint |x_i − x_j| = d₀.
#[derive(Clone, Copy, Debug)]
pub struct Constraint {
    pub i: usize,
    pub j: usize,
    pub d0: f64,
}

/// A running MD simulation.
pub struct MdSimulation<'a> {
    pub ff: &'a ForceField,
    pub settings: MdSettings,
    pub positions: Vec<Vec3>,
    pub velocities: Vec<Vec3>,
    pub forces: Vec<Vec3>,
    pub terms: EnergyTerms,
    pub nlist: NeighborList,
    pub constraints: Vec<Constraint>,
    pub step_count: u64,
    inv_mass: Vec<f64>,
    old_positions: Vec<Vec3>,
    rng: ChaCha8Rng,
}

/// Standard normal deviate (Box–Muller).
pub fn gaussian(rng: &mut ChaCha8Rng) -> f64 {
    loop {
        let u1: f64 = rng.gen();
        if u1 > 1e-300 {
            let u2: f64 = rng.gen();
            return (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
        }
    }
}

impl<'a> MdSimulation<'a> {
    /// Create a simulation at rest; call [`Self::randomize_velocities`] to thermalise.
    pub fn new(
        ff: &'a ForceField,
        top: &Topology,
        positions: Vec<Vec3>,
        settings: MdSettings,
    ) -> Self {
        let n = positions.len();
        let constraints = if settings.constrain_h_bonds {
            ff.bonds
                .iter()
                .filter(|b| top.atoms[b.i].ty == AtomType::H || top.atoms[b.j].ty == AtomType::H)
                .map(|b| Constraint {
                    i: b.i,
                    j: b.j,
                    d0: b.r0,
                })
                .collect()
        } else {
            Vec::new()
        };
        let mut sim = Self {
            ff,
            settings,
            positions,
            velocities: vec![Vec3::ZERO; n],
            forces: vec![Vec3::ZERO; n],
            terms: EnergyTerms::default(),
            nlist: ff.neighbor_list(),
            constraints,
            step_count: 0,
            inv_mass: ff.masses.iter().map(|m| 1.0 / m).collect(),
            old_positions: vec![Vec3::ZERO; n],
            rng: ChaCha8Rng::seed_from_u64(settings.seed),
        };
        if !sim.constraints.is_empty() {
            sim.old_positions.copy_from_slice(&sim.positions);
            sim.shake();
        }
        sim.terms = ff.compute(&sim.positions, &mut sim.nlist, &mut sim.forces);
        sim
    }

    /// Degrees of freedom: 3N − N_constraints − 3 (centre-of-mass momentum removed).
    pub fn degrees_of_freedom(&self) -> f64 {
        (3 * self.positions.len()) as f64 - self.constraints.len() as f64 - 3.0
    }

    /// Kinetic energy (kcal/mol).
    pub fn kinetic_energy(&self) -> f64 {
        let mut k = 0.0;
        for (v, m) in self.velocities.iter().zip(&self.ff.masses) {
            k += 0.5 * m * v.norm2();
        }
        k / ACCEL_CONVERSION
    }

    /// Instantaneous temperature (K).
    pub fn temperature(&self) -> f64 {
        2.0 * self.kinetic_energy() / (self.degrees_of_freedom() * BOLTZMANN)
    }

    pub fn potential_energy(&self) -> f64 {
        self.terms.total()
    }

    pub fn total_energy(&self) -> f64 {
        self.potential_energy() + self.kinetic_energy()
    }

    /// Simulated time in ps.
    pub fn time_ps(&self) -> f64 {
        self.step_count as f64 * self.settings.timestep * 1e-3
    }

    /// Draw Maxwell–Boltzmann velocities at `temperature`, remove centre-of-mass motion,
    /// project out constraint components and rescale to the exact target temperature.
    pub fn randomize_velocities(&mut self, temperature: f64) {
        for i in 0..self.velocities.len() {
            let s = (BOLTZMANN * temperature * ACCEL_CONVERSION * self.inv_mass[i]).sqrt();
            self.velocities[i] = Vec3::new(
                gaussian(&mut self.rng),
                gaussian(&mut self.rng),
                gaussian(&mut self.rng),
            ) * s;
        }
        self.remove_com_motion();
        self.rattle_velocities();
        let t = self.temperature();
        if t > 0.0 {
            let f = (temperature / t).sqrt();
            self.velocities.iter_mut().for_each(|v| *v *= f);
        }
    }

    /// Remove centre-of-mass linear momentum.
    pub fn remove_com_motion(&mut self) {
        let mut p = Vec3::ZERO;
        let mut mt = 0.0;
        for (v, m) in self.velocities.iter().zip(&self.ff.masses) {
            p += *v * *m;
            mt += m;
        }
        let vcom = p / mt;
        self.velocities.iter_mut().for_each(|v| *v -= vcom);
    }

    /// SHAKE: iteratively correct positions along the previous-step bond vectors.
    fn shake(&mut self) {
        let tol = self.settings.constraint_tolerance;
        for _ in 0..self.settings.max_constraint_iterations {
            let mut done = true;
            for c in &self.constraints {
                let r = self.positions[c.i] - self.positions[c.j];
                let d02 = c.d0 * c.d0;
                let diff = d02 - r.norm2();
                if diff.abs() > tol * d02 {
                    done = false;
                    let rref = self.old_positions[c.i] - self.old_positions[c.j];
                    let (wi, wj) = (self.inv_mass[c.i], self.inv_mass[c.j]);
                    let denom = 2.0 * r.dot(rref) * (wi + wj);
                    let g = diff / denom;
                    self.positions[c.i] += rref * (g * wi);
                    self.positions[c.j] -= rref * (g * wj);
                }
            }
            if done {
                return;
            }
        }
    }

    /// RATTLE velocity stage: remove relative velocity components along constrained bonds.
    fn rattle_velocities(&mut self) {
        if self.constraints.is_empty() {
            return;
        }
        let tol = self.settings.constraint_tolerance;
        for _ in 0..self.settings.max_constraint_iterations {
            let mut done = true;
            for c in &self.constraints {
                let r = self.positions[c.i] - self.positions[c.j];
                let dv = self.velocities[c.i] - self.velocities[c.j];
                let (wi, wj) = (self.inv_mass[c.i], self.inv_mass[c.j]);
                let rv = r.dot(dv);
                let k = rv / (c.d0 * c.d0 * (wi + wj));
                if rv.abs() > tol * c.d0 * dv.norm().max(1e-30) {
                    done = false;
                }
                self.velocities[c.i] -= r * (k * wi);
                self.velocities[c.j] += r * (k * wj);
            }
            if done {
                return;
            }
        }
    }

    /// Advance one time step.
    pub fn step(&mut self) {
        let dt = self.settings.timestep;
        let half = 0.5 * dt * ACCEL_CONVERSION;
        let n = self.positions.len();
        for i in 0..n {
            self.velocities[i] += self.forces[i] * (half * self.inv_mass[i]);
        }
        self.old_positions.copy_from_slice(&self.positions);
        for i in 0..n {
            self.positions[i] += self.velocities[i] * dt;
        }
        if !self.constraints.is_empty() {
            self.shake();
            for i in 0..n {
                self.velocities[i] = (self.positions[i] - self.old_positions[i]) / dt;
            }
        }
        self.terms = self
            .ff
            .compute(&self.positions, &mut self.nlist, &mut self.forces);
        for i in 0..n {
            self.velocities[i] += self.forces[i] * (half * self.inv_mass[i]);
        }
        self.rattle_velocities();
        if self.settings.friction > 0.0 {
            let gamma = self.settings.friction * 1e-3; // ps⁻¹ → fs⁻¹
            let c1 = (-gamma * dt).exp();
            let c2 = (1.0 - c1 * c1).sqrt();
            let kt = BOLTZMANN * self.settings.temperature * ACCEL_CONVERSION;
            for i in 0..n {
                let s = c2 * (kt * self.inv_mass[i]).sqrt();
                let xi = Vec3::new(
                    gaussian(&mut self.rng),
                    gaussian(&mut self.rng),
                    gaussian(&mut self.rng),
                );
                self.velocities[i] = self.velocities[i] * c1 + xi * s;
            }
            self.rattle_velocities();
        }
        self.step_count += 1;
    }

    /// Heat and equilibrate before production.
    ///
    /// Velocities are drawn at `t_start`; the Langevin thermostat target is ramped linearly to
    /// `settings.temperature` over the first 60 % of `steps` and held for the remaining 40 %,
    /// using friction `friction` (ps⁻¹, typically stronger than in production). The production
    /// settings are restored afterwards and the step counter is reset, so production time starts
    /// at zero. Returns the mean temperature over the hold phase.
    pub fn equilibrate<F: FnMut(&MdSimulation<'a>)>(
        &mut self,
        t_start: f64,
        steps: usize,
        friction: f64,
        mut observer: F,
    ) -> f64 {
        let production = self.settings;
        let target = production.temperature;
        self.randomize_velocities(t_start.max(1.0));
        self.settings.friction = friction;
        let ramp = ((steps as f64) * 0.6).ceil().max(1.0);
        let mut t_sum = 0.0;
        let mut t_n = 0usize;
        for k in 0..steps {
            let frac = ((k + 1) as f64 / ramp).min(1.0);
            self.settings.temperature = t_start + (target - t_start) * frac;
            self.step();
            if frac >= 1.0 {
                t_sum += self.temperature();
                t_n += 1;
            }
            observer(self);
        }
        self.settings = production;
        self.step_count = 0;
        if t_n == 0 {
            self.temperature()
        } else {
            t_sum / t_n as f64
        }
    }

    /// Run `n` steps, invoking `observer` after every step.
    pub fn run<F: FnMut(&MdSimulation<'a>)>(&mut self, n: usize, mut observer: F) {
        for _ in 0..n {
            self.step();
            observer(self);
        }
    }

    /// Largest relative constraint violation |r − d₀|/d₀.
    pub fn max_constraint_violation(&self) -> f64 {
        self.constraints
            .iter()
            .map(|c| (self.positions[c.i].distance(self.positions[c.j]) - c.d0).abs() / c.d0)
            .fold(0.0, f64::max)
    }
}
