//! Torsion-space Monte Carlo: pivot / crankshaft moves on (φ, ψ, χ) with Metropolis acceptance,
//! simulated annealing, and Parallel Tempering (Replica-Exchange MC, Swendsen & Wang 1986;
//! Hukushima & Nemoto 1996).
//!
//! Moves (all proposal densities are symmetric, so plain Metropolis satisfies detailed balance):
//! * **Local pivot** — rotate one backbone torsion by δ ~ U(−Δ, Δ); the smaller side of the
//!   chain is rotated rigidly so bond lengths and angles are preserved exactly.
//! * **Crankshaft** — concerted ψ_i += δ, φ_{i+1} −= δ; the two nearly-parallel axes make this
//!   a local "peptide-plane flip" that leaves distant atoms almost in place.
//! * **Global pivot** — set one backbone torsion to a uniformly random value (barrier crossing).
//! * **Side-chain** — set one χ angle to a uniformly random value.
//!
//! Replica exchange between neighbouring temperatures is accepted with
//! min{1, exp[(β_i − β_j)(E_i − E_j)]}. Replicas propagate in parallel on OS threads; all random
//! streams derive from one seed (`ChaCha8Rng`), so results are bit-reproducible.

use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

use crate::chem::polypeptide::{Topology, TorsionKind};
use crate::forcefield::parameters::BOLTZMANN;
use crate::forcefield::{ForceField, NeighborList};
use crate::math::Vec3;

/// Move-set parameters.
#[derive(Clone, Copy, Debug)]
pub struct McSettings {
    /// Half-width Δ (degrees) of local pivot / crankshaft moves at the lowest temperature.
    pub step_deg_min: f64,
    /// Half-width Δ (degrees) at the highest temperature (linear interpolation in between).
    pub step_deg_max: f64,
    pub p_crankshaft: f64,
    pub p_global: f64,
    pub p_sidechain: f64,
}

impl Default for McSettings {
    fn default() -> Self {
        Self {
            step_deg_min: 12.0,
            step_deg_max: 35.0,
            p_crankshaft: 0.3,
            p_global: 0.05,
            p_sidechain: 0.15,
        }
    }
}

/// Precomputed move tables for a topology.
#[derive(Clone, Debug)]
pub struct MoveSet {
    pub backbone: Vec<usize>,
    pub sidechain: Vec<usize>,
    /// (ψ_i index, φ_{i+1} index) pairs for crankshaft moves.
    pub crankshaft: Vec<(usize, usize)>,
}

impl MoveSet {
    pub fn new(top: &Topology) -> Self {
        let mut backbone = Vec::new();
        let mut sidechain = Vec::new();
        let mut crankshaft = Vec::new();
        for (idx, t) in top.rotatable.iter().enumerate() {
            match t.kind {
                TorsionKind::Phi(_) => backbone.push(idx),
                TorsionKind::Psi(r) => {
                    backbone.push(idx);
                    if let Some(phi_next) = top.torsion_index(TorsionKind::Phi(r + 1)) {
                        crankshaft.push((idx, phi_next));
                    }
                }
                TorsionKind::Chi(..) => sidechain.push(idx),
            }
        }
        Self {
            backbone,
            sidechain,
            crankshaft,
        }
    }
}

/// One Markov chain at fixed temperature.
#[derive(Clone)]
pub struct McReplica {
    pub temperature: f64,
    pub step_rad: f64,
    pub positions: Vec<Vec3>,
    pub energy: f64,
    pub best_positions: Vec<Vec3>,
    pub best_energy: f64,
    pub attempted: u64,
    pub accepted: u64,
    nlist: NeighborList,
    forces: Vec<Vec3>,
    backup: Vec<Vec3>,
    rng: ChaCha8Rng,
}

impl McReplica {
    pub fn new(
        ff: &ForceField,
        positions: Vec<Vec3>,
        temperature: f64,
        step_deg: f64,
        seed: u64,
    ) -> Self {
        let mut nlist = ff.neighbor_list();
        let mut forces = vec![Vec3::ZERO; positions.len()];
        let energy = ff.compute(&positions, &mut nlist, &mut forces).total();
        Self {
            temperature,
            step_rad: step_deg.to_radians(),
            best_positions: positions.clone(),
            best_energy: energy,
            backup: positions.clone(),
            positions,
            energy,
            attempted: 0,
            accepted: 0,
            nlist,
            forces,
            rng: ChaCha8Rng::seed_from_u64(seed),
        }
    }

    pub fn acceptance(&self) -> f64 {
        if self.attempted == 0 {
            0.0
        } else {
            self.accepted as f64 / self.attempted as f64
        }
    }

    /// Propose and accept/reject one move. Returns true if accepted.
    pub fn attempt(
        &mut self,
        ff: &ForceField,
        top: &Topology,
        moves: &MoveSet,
        s: &McSettings,
    ) -> bool {
        self.backup.copy_from_slice(&self.positions);
        let r: f64 = self.rng.gen();
        let pi = std::f64::consts::PI;
        let local = |rng: &mut ChaCha8Rng, w: f64| rng.gen_range(-w..w);
        if r < s.p_crankshaft && !moves.crankshaft.is_empty() {
            let (a, b) = moves.crankshaft[self.rng.gen_range(0..moves.crankshaft.len())];
            let d = local(&mut self.rng, self.step_rad);
            top.rotatable[a].rotate(&mut self.positions, d);
            top.rotatable[b].rotate(&mut self.positions, -d);
        } else if r < s.p_crankshaft + s.p_sidechain && !moves.sidechain.is_empty() {
            let t = moves.sidechain[self.rng.gen_range(0..moves.sidechain.len())];
            let d = local(&mut self.rng, pi);
            top.rotatable[t].rotate(&mut self.positions, d);
        } else if !moves.backbone.is_empty() {
            let t = moves.backbone[self.rng.gen_range(0..moves.backbone.len())];
            let global = r > 1.0 - s.p_global;
            let d = if global {
                local(&mut self.rng, pi)
            } else {
                local(&mut self.rng, self.step_rad)
            };
            top.rotatable[t].rotate(&mut self.positions, d);
        } else {
            return false;
        }
        self.attempted += 1;
        // Metropolis needs energies only; `forces` is just a scratch buffer here.
        let e_new = ff
            .energy_into(&self.positions, &mut self.nlist, &mut self.forces)
            .total();
        let de = e_new - self.energy;
        let accept = de <= 0.0 || {
            let beta = 1.0 / (BOLTZMANN * self.temperature);
            self.rng.gen::<f64>() < (-beta * de).exp()
        };
        if accept && e_new.is_finite() {
            self.energy = e_new;
            self.accepted += 1;
            if e_new < self.best_energy {
                self.best_energy = e_new;
                self.best_positions.copy_from_slice(&self.positions);
            }
            true
        } else {
            self.positions.copy_from_slice(&self.backup);
            false
        }
    }

    /// Run `n` move attempts.
    pub fn run(
        &mut self,
        ff: &ForceField,
        top: &Topology,
        moves: &MoveSet,
        s: &McSettings,
        n: usize,
    ) {
        for _ in 0..n {
            self.attempt(ff, top, moves, s);
        }
    }
}

/// Geometric temperature ladder T_k = T_min (T_max/T_min)^{k/(n−1)}.
pub fn geometric_temperatures(n: usize, t_min: f64, t_max: f64) -> Vec<f64> {
    if n <= 1 {
        return vec![t_min];
    }
    (0..n)
        .map(|k| t_min * (t_max / t_min).powf(k as f64 / (n - 1) as f64))
        .collect()
}

/// Replica-exchange settings.
#[derive(Clone, Copy, Debug)]
pub struct RemcSettings {
    pub n_replicas: usize,
    pub t_min: f64,
    pub t_max: f64,
    /// Number of exchange cycles.
    pub cycles: usize,
    /// MC move attempts per replica between exchange attempts.
    pub steps_per_cycle: usize,
    pub seed: u64,
    /// Propagate replicas on parallel threads.
    pub parallel: bool,
    pub moves: McSettings,
    /// Rebuild the starting structure with ideal covalent geometry (keeping its φ/ψ/χ) before
    /// sampling. Torsional moves freeze bond lengths and angles, so sampling inherits whatever
    /// geometry the start has; see [`Peptide::idealize`](crate::chem::Peptide::idealize). Falls
    /// back to the given coordinates for topologies the builder cannot reproduce.
    pub idealize_geometry: bool,
}

impl Default for RemcSettings {
    fn default() -> Self {
        Self {
            n_replicas: 8,
            t_min: 280.0,
            t_max: 450.0,
            cycles: 400,
            steps_per_cycle: 250,
            seed: 2024,
            parallel: true,
            moves: McSettings::default(),
            idealize_geometry: true,
        }
    }
}

/// Progress report passed to the REMC observer after each exchange cycle.
pub struct RemcProgress<'a> {
    pub cycle: usize,
    pub temperatures: &'a [f64],
    pub energies: Vec<f64>,
    /// Coordinates currently at the lowest temperature.
    pub lowest_t_positions: &'a [Vec3],
    pub best_energy: f64,
    /// All replicas, ordered by temperature (index k ↔ `temperatures[k]`), after the exchange
    /// step of this cycle. Used to collect canonical samples at every temperature.
    pub replicas: &'a [McReplica],
}

/// Outcome of a replica-exchange run.
#[derive(Clone, Debug)]
pub struct RemcResult {
    pub best_positions: Vec<Vec3>,
    pub best_energy: f64,
    pub lowest_t_positions: Vec<Vec3>,
    pub lowest_t_energy: f64,
    pub temperatures: Vec<f64>,
    pub move_acceptance: Vec<f64>,
    pub exchange_acceptance: Vec<f64>,
}

/// Run Parallel-Tempering torsional MC from `initial` coordinates.
pub fn replica_exchange<F: FnMut(&RemcProgress)>(
    ff: &ForceField,
    top: &Topology,
    initial: &[Vec3],
    s: &RemcSettings,
    mut observer: F,
) -> RemcResult {
    let temps = geometric_temperatures(s.n_replicas, s.t_min, s.t_max);
    let moves = MoveSet::new(top);
    let start: Vec<Vec3> = if s.idealize_geometry {
        crate::chem::Peptide::idealize(top, initial).unwrap_or_else(|_| initial.to_vec())
    } else {
        initial.to_vec()
    };
    let initial = start.as_slice();
    let nrep = temps.len();
    let mut replicas: Vec<McReplica> = temps
        .iter()
        .enumerate()
        .map(|(k, &t)| {
            let frac = if nrep > 1 {
                k as f64 / (nrep - 1) as f64
            } else {
                0.0
            };
            let step = s.moves.step_deg_min + frac * (s.moves.step_deg_max - s.moves.step_deg_min);
            McReplica::new(
                ff,
                initial.to_vec(),
                t,
                step,
                s.seed.wrapping_add(1000 + k as u64),
            )
        })
        .collect();
    let mut master = ChaCha8Rng::seed_from_u64(s.seed);
    let mut ex_att = vec![0u64; nrep.saturating_sub(1)];
    let mut ex_acc = vec![0u64; nrep.saturating_sub(1)];
    let mut best_energy = f64::INFINITY;
    let mut best_positions = initial.to_vec();

    for cycle in 0..s.cycles {
        if s.parallel && nrep > 1 {
            std::thread::scope(|scope| {
                for rep in replicas.iter_mut() {
                    let moves = &moves;
                    // Replica threads already saturate the machine: nested kernels run their
                    // (identical) chunk decomposition serially instead of spawning more threads.
                    scope.spawn(move || {
                        crate::parallel::as_worker(|| {
                            rep.run(ff, top, moves, &s.moves, s.steps_per_cycle)
                        })
                    });
                }
            });
        } else {
            for rep in replicas.iter_mut() {
                rep.run(ff, top, &moves, &s.moves, s.steps_per_cycle);
            }
        }
        for rep in &replicas {
            if rep.best_energy < best_energy {
                best_energy = rep.best_energy;
                best_positions.copy_from_slice(&rep.best_positions);
            }
        }
        // Neighbour exchanges (alternating even/odd pairs).
        let offset = cycle % 2;
        let mut k = offset;
        while k + 1 < nrep {
            let (bi, bj) = (
                1.0 / (BOLTZMANN * replicas[k].temperature),
                1.0 / (BOLTZMANN * replicas[k + 1].temperature),
            );
            let delta = (bi - bj) * (replicas[k].energy - replicas[k + 1].energy);
            ex_att[k] += 1;
            if delta >= 0.0 || master.gen::<f64>() < delta.exp() {
                ex_acc[k] += 1;
                let (lo, hi) = replicas.split_at_mut(k + 1);
                let (a, b) = (&mut lo[k], &mut hi[0]);
                std::mem::swap(&mut a.positions, &mut b.positions);
                std::mem::swap(&mut a.energy, &mut b.energy);
                std::mem::swap(&mut a.nlist, &mut b.nlist);
            }
            k += 2;
        }
        observer(&RemcProgress {
            cycle,
            temperatures: &temps,
            energies: replicas.iter().map(|r| r.energy).collect(),
            lowest_t_positions: &replicas[0].positions,
            best_energy,
            replicas: &replicas,
        });
    }

    RemcResult {
        best_positions,
        best_energy,
        lowest_t_positions: replicas[0].positions.clone(),
        lowest_t_energy: replicas[0].energy,
        temperatures: temps,
        move_acceptance: replicas.iter().map(|r| r.acceptance()).collect(),
        exchange_acceptance: ex_att
            .iter()
            .zip(&ex_acc)
            .map(|(&a, &c)| if a == 0 { 0.0 } else { c as f64 / a as f64 })
            .collect(),
    }
}

/// Simulated annealing in torsion space with a geometric schedule T_start → T_end.
/// Returns (lowest-energy coordinates, lowest energy).
pub fn simulated_annealing(
    ff: &ForceField,
    top: &Topology,
    initial: &[Vec3],
    t_start: f64,
    t_end: f64,
    steps: usize,
    moves_cfg: &McSettings,
    seed: u64,
) -> (Vec<Vec3>, f64) {
    let moves = MoveSet::new(top);
    let mut rep = McReplica::new(ff, initial.to_vec(), t_start, moves_cfg.step_deg_max, seed);
    let blocks = 100usize;
    let per = (steps / blocks).max(1);
    for b in 0..blocks {
        let frac = b as f64 / (blocks - 1) as f64;
        rep.temperature = t_start * (t_end / t_start).powf(frac);
        let step =
            moves_cfg.step_deg_max + frac * (moves_cfg.step_deg_min - moves_cfg.step_deg_max);
        rep.step_rad = step.to_radians();
        rep.run(ff, top, &moves, moves_cfg, per);
    }
    (rep.best_positions, rep.best_energy)
}
