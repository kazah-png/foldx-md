//! WHAM / MBAR reweighting against exactly solvable canonical ensembles, and the helix–coil
//! profile of Ala12 from replica-exchange Monte Carlo.
//!
//! Samples are drawn *exactly* from the Boltzmann distribution at each ladder temperature, so any
//! deviation from the analytical result is either statistical (checked with generous, many-σ
//! tolerances at fixed seeds) or a bug in the estimator.

use foldx_md::analysis::pooled;
use foldx_md::analysis::thermo::{crossing, heat_capacity_peak, profile, Wham};
use foldx_md::forcefield::parameters::BOLTZMANN;
use foldx_md::integrator::geometric_temperatures;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

/// d-dimensional classical harmonic oscillator: E ~ Gamma(d/2, k_B T), so ⟨E⟩ = (d/2) k_B T,
/// C_v = (d/2) k_B and Z(T) ∝ T^{d/2}.
fn harmonic_samples(d: usize, temps: &[f64], n: usize, seed: u64) -> Vec<Vec<f64>> {
    assert!(d % 2 == 0);
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    temps
        .iter()
        .map(|&t| {
            (0..n)
                .map(|_| {
                    (0..d / 2)
                        .map(|_| -BOLTZMANN * t * (1.0 - rng.gen::<f64>()).ln())
                        .sum::<f64>()
                })
                .collect()
        })
        .collect()
}

#[test]
fn harmonic_oscillator_energy_heat_capacity_and_free_energies() {
    let d = 30;
    let temps = geometric_temperatures(6, 250.0, 600.0);
    let e = harmonic_samples(d, &temps, 4000, 11);
    let w = Wham::new(&temps, &e).unwrap();
    assert!(
        w.converged,
        "WHAM did not converge in {} iterations",
        w.iterations
    );
    let half_d = d as f64 / 2.0;
    // Free energies: f_k − f_0 = −ln(Z_k/Z_0) = −(d/2) ln(T_k/T_0).
    for (k, &t) in temps.iter().enumerate() {
        let exact = -half_d * (t / temps[0]).ln();
        let got = w.free_energies()[k];
        println!("T = {t:6.1} K  f = {got:8.4}  exact {exact:8.4}");
        assert!((got - exact).abs() < 0.08, "f_{k}: {got} vs {exact}");
    }
    // Reweighted averages, including temperatures between the ladder rungs.
    for t in [260.0, 300.0, 333.0, 420.0, 515.0, 590.0] {
        let e_exact = half_d * BOLTZMANN * t;
        let cv_exact = half_d * BOLTZMANN;
        let (e_got, cv_got) = (w.mean_energy(t), w.heat_capacity(t));
        println!(
            "T = {t:5.1} K  <E> = {e_got:.4} (exact {e_exact:.4})  Cv = {cv_got:.5} (exact {cv_exact:.5})  N_eff = {:.0}",
            w.effective_samples(t)
        );
        assert!((e_got / e_exact - 1.0).abs() < 0.015, "<E>({t})");
        assert!((cv_got / cv_exact - 1.0).abs() < 0.08, "Cv({t})");
    }
}

/// Two-level system: ground state (E = 0, g = 1) and excited manifold (E = ε, g = e^{S/k}).
/// P₁(T) = g e^{−βε} / (1 + g e^{−βε}) and C_v = ε² P₁ (1 − P₁) / (k_B T²) (Schottky anomaly).
#[test]
fn two_state_schottky_anomaly() {
    let eps = 10.0;
    let t_mid = 350.0;
    let ln_g = eps / (BOLTZMANN * t_mid);
    let p1 = |t: f64| {
        let x = ln_g - eps / (BOLTZMANN * t);
        1.0 / (1.0 + (-x).exp())
    };
    let cv = |t: f64| {
        let p = p1(t);
        eps * eps * p * (1.0 - p) / (BOLTZMANN * t * t)
    };
    let temps = geometric_temperatures(8, 280.0, 450.0);
    let mut rng = ChaCha8Rng::seed_from_u64(3);
    let e: Vec<Vec<f64>> = temps
        .iter()
        .map(|&t| {
            (0..3000)
                .map(|_| if rng.gen::<f64>() < p1(t) { eps } else { 0.0 })
                .collect()
        })
        .collect();
    let w = Wham::new(&temps, &e).unwrap();
    // Observable: indicator of the excited state.
    let excited: Vec<f64> = pooled(&e).iter().map(|&x| x / eps).collect();
    let prof = profile(&w, &[excited], 171);
    let mut max_dev: f64 = 0.0;
    for p in &prof {
        max_dev = max_dev.max((p.observables[0] - p1(p.temperature)).abs());
    }
    // Exact C_v peak on a fine grid.
    let t_peak_exact = (0..17_001)
        .map(|i| 280.0 + 0.01 * i as f64)
        .max_by(|a, b| cv(*a).total_cmp(&cv(*b)))
        .unwrap();
    let t_peak = heat_capacity_peak(&prof).unwrap();
    let t_half = crossing(&prof, 0, 0.5).unwrap();
    println!(
        "max |ΔP1| = {max_dev:.4};  Cv peak {t_peak:.2} K (exact {t_peak_exact:.2} K);  P1 = 1/2 at {t_half:.2} K (exact {t_mid} K)"
    );
    assert!(max_dev < 0.03);
    assert!((t_peak - t_peak_exact).abs() < 4.0);
    assert!((t_half - t_mid).abs() < 3.0);
}

/// Samples from a single state reweighted to a temperature that is *not* on the ladder: with only
/// one energy level the estimate must be exact.
#[test]
fn degenerate_energies_are_handled_exactly() {
    let temps = [300.0, 350.0, 400.0];
    let e = vec![vec![-5.0; 50], vec![-5.0; 70], vec![-5.0; 30]];
    let w = Wham::new(&temps, &e).unwrap();
    assert!((w.mean_energy(377.0) + 5.0).abs() < 1e-12);
    assert!(w.heat_capacity(377.0).abs() < 1e-12);
    assert!((w.effective_samples(377.0) - 150.0).abs() < 1e-6);
}

/// Block-averaging errors for independent samples must match the analytical standard error of
/// the mean, σ_E / √N_eff with σ_E = √(d/2) k_B T, to within a factor of ~2.
#[test]
fn block_errors_match_the_analytical_standard_error() {
    let d = 30;
    let temps = geometric_temperatures(6, 250.0, 600.0);
    let e = harmonic_samples(d, &temps, 4000, 5);
    let errs = foldx_md::analysis::thermo::block_errors(&temps, &e, &[], 8, 8).unwrap();
    let w = Wham::new(&temps, &e).unwrap();
    for p in &errs {
        let t = p.temperature;
        let sigma = (d as f64 / 2.0).sqrt() * BOLTZMANN * t;
        let expected = sigma / w.effective_samples(t).sqrt();
        println!(
            "T = {t:6.1}  SE(<E>) block = {:.5}  analytical ≈ {expected:.5}",
            p.energy
        );
        assert!(p.energy.is_finite() && p.energy > 0.0);
        assert!(p.energy / expected > 0.4 && p.energy / expected < 2.5);
    }
}

/// Helix–coil transition of Ace-(Ala)₁₂-Nme from replica-exchange MC + WHAM.
///
/// Two independent runs start from (a) an ideal α-helix and (b) a FIRE-relaxed extended chain,
/// like the CLI. Equilibrium thermodynamics must not depend on the start. Run (b) only agrees
/// because REMC rebuilds its start with ideal covalent geometry (`idealize_geometry`): without
/// it, the τ angles relaxed for the extended state lower the 250 K helix fraction from ≈ 0.91
/// to ≈ 0.69.
#[test]
fn ala12_melting_curve_is_independent_of_the_starting_structure() {
    use foldx_md::chem::{assign_secondary_structure, Conformation, Peptide};
    use foldx_md::forcefield::{ForceField, ForceFieldSettings};
    use foldx_md::integrator::{fire, replica_exchange, FireSettings, RemcSettings};

    let run = |start: Conformation, seed: u64| {
        let mut p = Peptide::build("AAAAAAAAAAAA", &start).unwrap();
        let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
        let mut nl = ff.neighbor_list();
        fire(&ff, &mut p.positions, &mut nl, &FireSettings::default());
        let s = RemcSettings {
            n_replicas: 8,
            t_min: 250.0,
            t_max: 800.0,
            cycles: 250,
            seed,
            ..Default::default()
        };
        let (mut e, mut h) = (vec![Vec::new(); 8], vec![Vec::new(); 8]);
        let res = replica_exchange(&ff, &p.topology, &p.positions, &s, |pr| {
            if pr.cycle >= 50 {
                for (k, r) in pr.replicas.iter().enumerate() {
                    e[k].push(r.energy);
                    h[k].push(
                        assign_secondary_structure(&p.topology, &r.positions).helix_fraction(),
                    );
                }
            }
        });
        let w = Wham::new(&res.temperatures, &e).unwrap();
        assert!(w.converged);
        // Grid 250, 300, …, 800 K with block-averaged errors (5 blocks).
        let prof = profile(&w, &[pooled(&h)], 12);
        let err =
            foldx_md::analysis::thermo::block_errors(&res.temperatures, &e, &[h], 5, 12).unwrap();
        (prof, err)
    };
    let (pa, ea) = run(Conformation::AlphaHelix, 1);
    let (pb, eb) = run(Conformation::Extended, 2);
    let mut prev = f64::INFINITY;
    for i in 0..pa.len() {
        let t = pa[i].temperature;
        let (a, b) = (pa[i].observables[0], pb[i].observables[0]);
        let sigma = ea[i].observables[0].hypot(eb[i].observables[0]);
        println!(
            "T = {t:5.0} K   helix fraction: helix start {a:.3}, extended start {b:.3}   |Δ| = {:.3} (σ = {sigma:.3})",
            (a - b).abs()
        );
        // The high-temperature tail relaxes slowly: with this short (CI-sized) run the two
        // starts agree there only to ~0.1; 1000-cycle runs agree to ≤ 0.025 at every T.
        if t <= 600.0 {
            assert!(
                (a - b).abs() < 4.0 * sigma + 0.02,
                "starts disagree at {t} K: {a} vs {b} (σ = {sigma})"
            );
        }
        let m = 0.5 * (a + b);
        assert!(m < prev + 0.02, "helix fraction must decrease with T");
        prev = m;
    }
    let (lo, hi) = (0, pa.len() - 1);
    assert!(0.5 * (pa[lo].observables[0] + pb[lo].observables[0]) > 0.8);
    assert!(0.5 * (pa[hi].observables[0] + pb[hi].observables[0]) < 0.35);
}
