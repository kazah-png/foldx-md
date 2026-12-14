//! Langevin thermostat and heating/equilibration protocol: the ramp reaches the target, and the
//! production run samples the target temperature.

use foldx_md::chem::{Conformation, Peptide};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::integrator::{lbfgs, MdSettings, MdSimulation};

fn setup() -> (Peptide, ForceField) {
    let mut p = Peptide::build("AAAAAAAAAAAA", &Conformation::AlphaHelix).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
    let mut nl = ff.neighbor_list();
    lbfgs(&ff, &mut p.positions, &mut nl, 5000, 0.01);
    (p, ff)
}

#[test]
fn equilibration_reaches_target_and_production_samples_it() {
    let (p, ff) = setup();
    let target = 300.0;
    let settings = MdSettings {
        timestep: 1.0,
        temperature: target,
        friction: 1.0,
        seed: 99,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    let mut ramp = Vec::new();
    let t_hold = md.equilibrate(50.0, 10_000, 5.0, |s| ramp.push(s.settings.temperature));
    assert_eq!(md.step_count, 0, "production clock starts at zero");
    assert!(
        (md.settings.friction - 1.0).abs() < 1e-12,
        "production friction restored"
    );
    assert!((ramp[0] - 50.0).abs() < 1.0 && (ramp.last().unwrap() - target).abs() < 1e-9);
    assert!(
        ramp.windows(2).all(|w| w[1] >= w[0] - 1e-12),
        "ramp must be monotone"
    );

    // Production: 20 ps at γ = 1 ps⁻¹.
    let mut t_sum = 0.0;
    let n = 20_000;
    for _ in 0..n {
        md.step();
        t_sum += md.temperature();
    }
    let t_prod = t_sum / n as f64;
    println!("hold-phase <T> = {t_hold:.1} K, production <T> = {t_prod:.1} K");
    assert!((t_hold - target).abs() < 20.0, "hold <T> = {t_hold}");
    assert!((t_prod - target).abs() < 12.0, "production <T> = {t_prod}");
}

#[test]
fn without_equilibration_a_minimised_start_runs_cold() {
    // Documents why equilibration exists: starting at T from a minimum, equipartition moves
    // about half of the kinetic energy into potential energy within the first picosecond.
    let (p, ff) = setup();
    let settings = MdSettings {
        timestep: 1.0,
        temperature: 300.0,
        friction: 0.0,
        seed: 7,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.randomize_velocities(300.0);
    let mut t_sum = 0.0;
    for _ in 0..2000 {
        md.step();
        t_sum += md.temperature();
    }
    let t = t_sum / 2000.0;
    println!("NVE from a minimum: <T> = {t:.1} K");
    assert!(t < 220.0, "expected equipartition cooling, got {t}");
}
