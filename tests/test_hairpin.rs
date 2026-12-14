//! β-hairpin construction, rotamer packing and kinetic stability.
//!
//! Note: with the current force field the α-helix is lower in energy than the β-hairpin even for
//! sequences that form hairpins experimentally (trpzip2, GB1 41–56), so de novo hairpin folding
//! is not expected — see README "Model scope and limitations". These tests validate what the
//! engine does provide: well-formed hairpin structures, side-chain packing that untangles
//! interpenetrating aromatic rings, and a hairpin that stays folded during GB dynamics.

use foldx_md::analysis::{kabsch_rmsd, steric_clashes};
use foldx_md::chem::{assign_secondary_structure, Conformation, Peptide, SecondaryStructure};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::integrator::{fire, lbfgs, pack_side_chains, FireSettings, MdSettings, MdSimulation};

fn cross_strand_hbonds(ss: &SecondaryStructure) -> usize {
    ss.hbonds
        .iter()
        .filter(|h| h.acceptor_res.abs_diff(h.donor_res) > 2)
        .count()
}

fn relaxed(seq: &str, settings: ForceFieldSettings) -> (Peptide, ForceField) {
    let mut p = Peptide::build(seq, &Conformation::BetaHairpin).unwrap();
    let ff = ForceField::new(&p.topology, settings);
    pack_side_chains(&ff, &p.topology, &mut p.positions, 10);
    let mut nl = ff.neighbor_list();
    fire(&ff, &mut p.positions, &mut nl, &FireSettings::default());
    lbfgs(&ff, &mut p.positions, &mut nl, 5000, 0.01);
    (p, ff)
}

#[test]
fn hairpin_template_is_a_clean_two_two_hairpin() {
    let (p, _) = relaxed("AAAAANGAAAAA", ForceFieldSettings::default());
    let ss = assign_secondary_structure(&p.topology, &p.positions);
    println!(
        "DSSP {}  cross-strand H-bonds {}",
        ss.to_string_amino(),
        cross_strand_hbonds(&ss)
    );
    assert_eq!(ss.to_string_amino(), "EEEEETTEEEEE");
    assert!(cross_strand_hbonds(&ss) >= 5);
    assert!(steric_clashes(&p.topology, &p.positions, 0.4).is_empty());
}

#[test]
fn packing_untangles_trpzip_aromatic_rings() {
    let mut p = Peptide::build("SWTWENGKWTWK", &Conformation::BetaHairpin).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
    let before = steric_clashes(&p.topology, &p.positions, 0.4).len();
    let rep = pack_side_chains(&ff, &p.topology, &mut p.positions, 10);
    let after = steric_clashes(&p.topology, &p.positions, 0.4).len();
    println!(
        "clashes {before} → {after}; E {:.3e} → {:.2} kcal/mol ({} changes, {} sweeps)",
        rep.initial_energy, rep.final_energy, rep.changes, rep.sweeps
    );
    assert!(before > 50, "default rotamers should interpenetrate");
    assert!(
        rep.final_energy < 1e3,
        "packing must remove the ring overlap"
    );
    assert!(after < before / 10);
    // Backbone untouched by packing.
    let ss = assign_secondary_structure(&p.topology, &p.positions);
    assert!(ss.to_string_amino().matches('E').count() >= 8);
}

#[test]
fn packed_hairpins_have_no_clashes_after_minimisation() {
    for seq in ["SWTWENGKWTWK", "GEWTYDDATKTFTVTE"] {
        let (p, _) = relaxed(seq, ForceFieldSettings::default());
        let ss = assign_secondary_structure(&p.topology, &p.positions);
        println!("{seq}: DSSP {}", ss.to_string_amino());
        assert!(
            steric_clashes(&p.topology, &p.positions, 0.4).is_empty(),
            "{seq} clashes"
        );
        assert!(
            ss.strand_fraction() >= 0.6,
            "{seq} strand fraction {}",
            ss.strand_fraction()
        );
    }
}

/// Runs 10 ps of GB Langevin MD from the relaxed trpzip2 hairpin and returns
/// (mean DSSP strand fraction, maximum Cα-RMSD from the start in Å).
///
/// Instantaneous DSSP is noisy: one transiently broken H-bond can drop a single frame to 0.5.
/// Exact trajectories also differ between platforms because libm `exp`/`sin`/`cos` differ in the
/// last ulp. The stability criterion is therefore a time average plus a structural RMSD bound,
/// not a minimum over individual frames.
fn hairpin_md(seed: u64) -> (f64, f64) {
    let (p, ff) = relaxed("SWTWENGKWTWK", ForceFieldSettings::gb_obc());
    let ca = p.topology.ca_indices();
    let ref_ca: Vec<_> = ca.iter().map(|&i| p.positions[i]).collect();
    let settings = MdSettings {
        temperature: 300.0,
        friction: 1.0,
        seed,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.equilibrate(50.0, 3000, 5.0, |_| {});
    let (mut sum_strand, mut frames, mut max_rmsd) = (0.0, 0.0, 0.0f64);
    for k in 1..=10_000 {
        md.step();
        if k % 500 == 0 {
            let ss = assign_secondary_structure(&p.topology, &md.positions);
            let cur: Vec<_> = ca.iter().map(|&i| md.positions[i]).collect();
            let rmsd = kabsch_rmsd(&cur, &ref_ca);
            if k % 2000 == 0 {
                println!(
                    "seed {seed} {:>5.1} ps  {}  RMSD {rmsd:.2} Å",
                    md.time_ps(),
                    ss.to_string_amino()
                );
            }
            sum_strand += ss.strand_fraction();
            frames += 1.0;
            max_rmsd = max_rmsd.max(rmsd);
        }
    }
    (sum_strand / frames, max_rmsd)
}

#[test]
fn trpzip_hairpin_is_kinetically_stable_in_generalized_born() {
    let (mean_strand, max_rmsd) = hairpin_md(5);
    println!("mean strand fraction {mean_strand:.3}, max Cα-RMSD {max_rmsd:.2} Å");
    assert!(
        mean_strand >= 0.5,
        "hairpin unfolded: mean strand fraction {mean_strand}"
    );
    assert!(max_rmsd < 3.0, "hairpin unfolded: Cα-RMSD {max_rmsd} Å");
}
