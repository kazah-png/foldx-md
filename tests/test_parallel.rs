//! Deterministic multi-threaded kernels: the chunked (parallel) evaluation of the non-bonded and
//! Generalized Born terms must agree with the serial evaluation to round-off, be bit-reproducible
//! between calls, and still match finite differences.

use foldx_md::chem::{Conformation, Peptide};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::math::Vec3;
use foldx_md::parallel::PAIR_THRESHOLD;

/// A 60-residue helix: 610 atoms, ~186 000 GB pairs — above the parallel threshold.
fn big_system() -> Peptide {
    Peptide::build(&"ACDEFGHIKLMNPQRSTVWY".repeat(3), &Conformation::AlphaHelix).unwrap()
}

fn evaluate(p: &Peptide, settings: ForceFieldSettings) -> (f64, Vec<Vec3>, usize) {
    let ff = ForceField::new(&p.topology, settings);
    let mut nl = ff.neighbor_list();
    let mut f = vec![Vec3::ZERO; p.positions.len()];
    let e = ff.compute(&p.positions, &mut nl, &mut f).total();
    (e, f, nl.pairs().len())
}

fn compare(settings: ForceFieldSettings, label: &str) {
    let p = big_system();
    let serial = ForceFieldSettings {
        parallel: false,
        ..settings
    };
    let (es, fs, pairs) = evaluate(&p, serial);
    assert!(
        pairs >= PAIR_THRESHOLD,
        "{label}: {pairs} pairs do not exercise the parallel path"
    );
    let (ep, fp, _) = evaluate(&p, settings);
    let max_df = fs
        .iter()
        .zip(&fp)
        .map(|(a, b)| (*a - *b).norm())
        .fold(0.0, f64::max);
    println!(
        "{label}: {pairs} pairs, E serial {es:.9}, E parallel {ep:.9}, max |ΔF| = {max_df:.2e}"
    );
    assert!(
        (es - ep).abs() <= 1e-9 * es.abs().max(1.0),
        "{label}: energy {es} vs {ep}"
    );
    assert!(max_df < 1e-9, "{label}: force mismatch {max_df}");
    // Bit-reproducible between calls.
    let (ep2, fp2, _) = evaluate(&p, settings);
    assert_eq!(ep.to_bits(), ep2.to_bits());
    assert!(fp.iter().zip(&fp2).all(|(a, b)| a == b));
}

#[test]
fn generalized_born_parallel_matches_serial() {
    compare(ForceFieldSettings::gb_obc(), "GB-OBC2");
}

#[test]
fn distance_dependent_parallel_matches_serial() {
    // With the default 12 Å cut-off only proteins of ~150+ residues exceed the threshold; a 60 Å
    // cut-off pushes the 60-residue helix (≈ 90 Å long) over it.
    let settings = ForceFieldSettings {
        cutoff: 60.0,
        ..ForceFieldSettings::default()
    };
    compare(settings, "eps=4r rc=60");
}

#[test]
fn parallel_forces_match_finite_differences() {
    // Spot-check 24 Cartesian components spread over the chain on the parallel path.
    let p = big_system();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::gb_obc());
    let mut nl = ff.neighbor_list();
    let mut f = vec![Vec3::ZERO; p.positions.len()];
    ff.compute(&p.positions, &mut nl, &mut f);
    let mut pos = p.positions.clone();
    let h = 1e-6;
    let n = pos.len();
    let mut max_err: f64 = 0.0;
    for k in 0..24 {
        let i = (k * 7919) % n;
        let ax = k % 3;
        let x0 = pos[i].get(ax);
        *pos[i].get_mut(ax) = x0 + h;
        let ep = ff.energy(&pos, &mut nl).total();
        *pos[i].get_mut(ax) = x0 - h;
        let em = ff.energy(&pos, &mut nl).total();
        *pos[i].get_mut(ax) = x0;
        let fd = -(ep - em) / (2.0 * h);
        max_err = max_err.max((fd - f[i].get(ax)).abs());
    }
    println!("parallel path: max |F_an − F_fd| = {max_err:.2e}");
    assert!(max_err < 1e-5, "max error {max_err}");
}

/// The energy-only path used by Monte Carlo (no GB chain-rule pass) must reproduce the energies
/// of the full force evaluation bit for bit, both below and above the parallel threshold.
#[test]
fn energy_only_path_is_bit_identical_to_compute() {
    let small = Peptide::build("SWTWENGKWTWK", &Conformation::BetaHairpin).unwrap();
    for p in [&small, &big_system()] {
        for settings in [ForceFieldSettings::gb_obc(), ForceFieldSettings::default()] {
            let ff = ForceField::new(&p.topology, settings);
            let mut nl = ff.neighbor_list();
            let mut f = vec![Vec3::ZERO; p.positions.len()];
            let full = ff.compute(&p.positions, &mut nl, &mut f);
            let fast = ff.energy(&p.positions, &mut nl);
            assert_eq!(full.total().to_bits(), fast.total().to_bits());
            assert_eq!(full.gb_polar.to_bits(), fast.gb_polar.to_bits());
            assert_eq!(full.gb_nonpolar.to_bits(), fast.gb_nonpolar.to_bits());
        }
    }
}
