//! Analytical forces F = −∇U versus central finite differences
//! −[U(r + δê) − U(r − δê)] / 2δ with δ = 10⁻⁶ Å, for every Cartesian component of every atom.

#![allow(clippy::needless_range_loop)]

use foldx_md::chem::{Conformation, Peptide};
use foldx_md::forcefield::{Dielectric, ForceField, ForceFieldSettings};
use foldx_md::integrator::{fire, FireSettings};
use foldx_md::math::Vec3;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

const DELTA: f64 = 1e-6;
const TOL: f64 = 1e-6;

/// Build, relax clashes, then perturb so that every bonded term carries a non-zero gradient.
fn prepare(
    seq: &str,
    conf: Conformation,
    settings: ForceFieldSettings,
    seed: u64,
) -> (Peptide, ForceField) {
    let mut p = Peptide::build(seq, &conf).unwrap();
    let ff = ForceField::new(&p.topology, settings);
    let mut nl = ff.neighbor_list();
    let s = FireSettings {
        max_steps: 400,
        force_tolerance: 5.0,
        ..Default::default()
    };
    fire(&ff, &mut p.positions, &mut nl, &s);
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    for x in p.positions.iter_mut() {
        *x += Vec3::new(
            rng.gen_range(-0.03..0.03),
            rng.gen_range(-0.03..0.03),
            rng.gen_range(-0.03..0.03),
        );
    }
    (p, ff)
}

/// Returns (max abs error, max |F| component, number of components checked).
fn check(p: &Peptide, ff: &ForceField) -> (f64, f64, usize) {
    let mut nl = ff.neighbor_list();
    let mut pos = p.positions.clone();
    let mut forces = vec![Vec3::ZERO; pos.len()];
    ff.compute(&pos, &mut nl, &mut forces);
    let mut scratch = vec![Vec3::ZERO; pos.len()];
    let mut max_err: f64 = 0.0;
    let mut max_f: f64 = 0.0;
    let mut worst = (0, 0);
    let mut n = 0;
    for i in 0..pos.len() {
        for ax in 0..3 {
            let x0 = pos[i].get(ax);
            *pos[i].get_mut(ax) = x0 + DELTA;
            let ep = ff.compute(&pos, &mut nl, &mut scratch).total();
            *pos[i].get_mut(ax) = x0 - DELTA;
            let em = ff.compute(&pos, &mut nl, &mut scratch).total();
            *pos[i].get_mut(ax) = x0;
            let fd = -(ep - em) / (2.0 * DELTA);
            let an = forces[i].get(ax);
            let err = (fd - an).abs();
            if err > max_err {
                max_err = err;
                worst = (i, ax);
            }
            max_f = max_f.max(an.abs());
            n += 1;
        }
    }
    println!(
        "  {} components, max |F| = {:.3} kcal/mol/Å, max |F_an − F_fd| = {:.3e} (atom {} {} axis {})",
        n, max_f, max_err, worst.0, p.topology.atoms[worst.0].name, worst.1
    );
    (max_err, max_f, n)
}

#[test]
fn all_twenty_amino_acids_helix_distance_dependent_dielectric() {
    // Every residue type, helical so that backbone H-bonds and side-chain contacts are active.
    let (p, ff) = prepare(
        "ACDEFGHIKLMNPQRSTVWY",
        Conformation::AlphaHelix,
        ForceFieldSettings::default(),
        7,
    );
    let mut nl = ff.neighbor_list();
    let e = ff.energy(&p.positions, &mut nl);
    println!("{p}\n  terms: {e:?}");
    assert!(e.hbond < -1.0, "H-bond term must be exercised");
    assert!(e.bond > 0.0 && e.angle > 0.0 && e.dihedral != 0.0 && e.improper > 0.0);
    let (err, _, n) = check(&p, &ff);
    assert_eq!(n, 3 * p.topology.n_atoms());
    assert!(err < TOL, "max force error {err:e} exceeds {TOL:e}");
}

#[test]
fn polyalanine_extended_constant_dielectric() {
    let settings = ForceFieldSettings {
        dielectric: Dielectric::Constant(1.0),
        ..Default::default()
    };
    let (p, ff) = prepare("AAAAAAAAAAAA", Conformation::Extended, settings, 11);
    let (err, _, _) = check(&p, &ff);
    assert!(err < TOL, "max force error {err:e} exceeds {TOL:e}");
}

#[test]
fn hairpin_with_short_cutoff_crossing_atoms() {
    // A 6 Å cut-off puts many pairs near r_c, exercising the shifted-force truncation.
    let settings = ForceFieldSettings {
        cutoff: 6.0,
        skin: 1.0,
        ..Default::default()
    };
    let (p, ff) = prepare("KTWNPATGKWTE", Conformation::BetaHairpin, settings, 13);
    let (err, _, _) = check(&p, &ff);
    assert!(err < TOL, "max force error {err:e} exceeds {TOL:e}");
}

#[test]
fn all_twenty_amino_acids_generalized_born() {
    // GB-OBC2: forces depend on positions directly and through every Born radius.
    let (p, ff) = prepare(
        "ACDEFGHIKLMNPQRSTVWY",
        Conformation::AlphaHelix,
        ForceFieldSettings::gb_obc(),
        17,
    );
    let mut nl = ff.neighbor_list();
    let e = ff.energy(&p.positions, &mut nl);
    println!(
        "  GB terms: polar = {:.3}, non-polar = {:.3}",
        e.gb_polar, e.gb_nonpolar
    );
    assert!(e.gb_polar < -10.0 && e.gb_nonpolar > 0.0);
    let (err, _, _) = check(&p, &ff);
    assert!(err < TOL, "max force error {err:e} exceeds {TOL:e}");
}

#[test]
fn charged_peptide_generalized_born_extended() {
    let (p, ff) = prepare(
        "KEKRDEKR",
        Conformation::Extended,
        ForceFieldSettings::gb_obc(),
        19,
    );
    let (err, _, _) = check(&p, &ff);
    assert!(err < TOL, "max force error {err:e} exceeds {TOL:e}");
}

#[test]
fn net_force_and_torque_vanish() {
    // Translational and rotational invariance of U ⇒ ΣF = 0 and Σ r×F = 0.
    let (p, ff) = prepare(
        "ACDEFGHIKLMNPQRSTVWY",
        Conformation::AlphaHelix,
        ForceFieldSettings::default(),
        3,
    );
    let mut nl = ff.neighbor_list();
    let mut f = vec![Vec3::ZERO; p.positions.len()];
    ff.compute(&p.positions, &mut nl, &mut f);
    let mut net = Vec3::ZERO;
    let mut torque = Vec3::ZERO;
    for (x, fi) in p.positions.iter().zip(&f) {
        net += *fi;
        torque += x.cross(*fi);
    }
    assert!(net.norm() < 1e-9, "net force {net:?}");
    assert!(torque.norm() < 1e-8, "net torque {torque:?}");
}
