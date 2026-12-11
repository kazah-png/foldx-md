//! NVE energy conservation of the Velocity Verlet / RATTLE integrator on a minimised peptide.
//!
//! Drift is measured as the difference between the mean total energy over the last and first
//! 10 % of the trajectory (which removes the bounded O(Δt²) shadow-Hamiltonian oscillation that
//! every symplectic integrator exhibits), relative to |E₀|; we also fit a linear trend.

#![allow(clippy::needless_range_loop)]

use foldx_md::chem::{Conformation, Peptide};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::integrator::{lbfgs, MdSettings, MdSimulation};

const STEPS: usize = 5000;
const MAX_REL_DRIFT: f64 = 5e-4;

struct DriftReport {
    e0: f64,
    rel_drift: f64,
    rel_slope_total: f64,
    max_dev: f64,
    t_final: f64,
}

fn run_nve(dt: f64, constrain: bool, temperature: f64, seed: u64) -> DriftReport {
    let mut p = Peptide::build("AAAAAAAAAAAA", &Conformation::AlphaHelix).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
    let mut nl = ff.neighbor_list();
    let rep = lbfgs(&ff, &mut p.positions, &mut nl, 5000, 1e-3);
    assert!(rep.converged, "minimisation did not converge: {rep:?}");
    let settings = MdSettings {
        timestep: dt,
        temperature,
        friction: 0.0,
        constrain_h_bonds: constrain,
        seed,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.randomize_velocities(temperature);
    let e0 = md.total_energy();
    let mut es = Vec::with_capacity(STEPS);
    for _ in 0..STEPS {
        md.step();
        es.push(md.total_energy());
        if constrain {
            assert!(md.max_constraint_violation() < 1e-9);
        }
    }
    let k = STEPS / 10;
    let first = es[..k].iter().sum::<f64>() / k as f64;
    let last = es[STEPS - k..].iter().sum::<f64>() / k as f64;
    // Least-squares slope of E(t).
    let n = es.len() as f64;
    let mx = (n - 1.0) / 2.0;
    let my = es.iter().sum::<f64>() / n;
    let (mut sxy, mut sxx) = (0.0, 0.0);
    for (i, e) in es.iter().enumerate() {
        let dx = i as f64 - mx;
        sxy += dx * (e - my);
        sxx += dx * dx;
    }
    let slope = sxy / sxx;
    let r = DriftReport {
        e0,
        rel_drift: (last - first).abs() / e0.abs(),
        rel_slope_total: (slope * n).abs() / e0.abs(),
        max_dev: es.iter().map(|e| (e - e0).abs()).fold(0.0, f64::max),
        t_final: md.temperature(),
    };
    println!(
        "dt = {dt} fs, RATTLE = {constrain}: E0 = {:.4} kcal/mol, |ΔE/E0| = {:.3e}, trend = {:.3e}, max |E−E0| = {:.4}, T_final = {:.1} K",
        r.e0, r.rel_drift, r.rel_slope_total, r.max_dev, r.t_final
    );
    r
}

#[test]
fn nve_velocity_verlet_1fs_unconstrained() {
    let r = run_nve(1.0, false, 300.0, 7);
    assert!(r.rel_drift < MAX_REL_DRIFT, "drift {:e}", r.rel_drift);
    assert!(
        r.rel_slope_total < MAX_REL_DRIFT,
        "trend {:e}",
        r.rel_slope_total
    );
    assert!(r.max_dev / r.e0.abs() < 0.02, "fluctuation too large");
}

#[test]
fn nve_rattle_1fs() {
    let r = run_nve(1.0, true, 300.0, 11);
    assert!(r.rel_drift < MAX_REL_DRIFT, "drift {:e}", r.rel_drift);
    assert!(
        r.rel_slope_total < MAX_REL_DRIFT,
        "trend {:e}",
        r.rel_slope_total
    );
}

/// At 2 fs only X–H bonds are constrained; the C=O stretch (period ≈ 20 fs) and X–H bends are
/// still integrated explicitly, so energy conservation is noticeably worse than at 1 fs. This is a
/// stability check with a looser, documented bound (the 5×10⁻⁴ specification applies to 1 fs).
const MAX_REL_DRIFT_2FS: f64 = 3e-3;

#[test]
fn nve_rattle_2fs_stability() {
    let r = run_nve(2.0, true, 300.0, 13);
    assert!(r.rel_drift < MAX_REL_DRIFT_2FS, "drift {:e}", r.rel_drift);
    assert!(
        r.rel_slope_total < MAX_REL_DRIFT_2FS,
        "trend {:e}",
        r.rel_slope_total
    );
}

#[test]
fn halving_the_timestep_reduces_fluctuations_quadratically() {
    // Velocity Verlet is second order: energy error ∝ Δt².
    let a = run_nve(1.0, false, 300.0, 21);
    let b = run_nve(0.5, false, 300.0, 21);
    let ratio = a.max_dev / b.max_dev;
    assert!(ratio > 2.5, "error ratio {ratio} (expected ≈ 4)");
}

#[test]
fn velocity_verlet_is_time_reversible() {
    let mut p = Peptide::build("AAAAAA", &Conformation::AlphaHelix).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
    let mut nl = ff.neighbor_list();
    lbfgs(&ff, &mut p.positions, &mut nl, 2000, 1e-2);
    let settings = MdSettings {
        timestep: 1.0,
        friction: 0.0,
        seed: 5,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.randomize_velocities(300.0);
    let x0 = md.positions.clone();
    for _ in 0..200 {
        md.step();
    }
    md.velocities.iter_mut().for_each(|v| *v = -*v);
    for _ in 0..200 {
        md.step();
    }
    let err = x0
        .iter()
        .zip(&md.positions)
        .map(|(a, b)| a.distance(*b))
        .fold(0.0, f64::max);
    println!("time-reversal max displacement error: {err:.3e} Å");
    assert!(err < 1e-6, "time reversal error {err}");
}
