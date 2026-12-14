//! β-hairpin construction, rotamer packing and kinetic stability.
//!
//! Note: with the current force field the α-helix is lower in energy than the β-hairpin even for
//! sequences that form hairpins experimentally (trpzip2, GB1 41–56), so de novo hairpin folding
//! is not expected — see README "Model scope and limitations". These tests validate what the
//! engine does provide: well-formed hairpin structures, side-chain packing that untangles
//! interpenetrating aromatic rings, and a hairpin that stays folded during GB dynamics.

use foldx_md::analysis::steric_clashes;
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

#[test]
fn trpzip_hairpin_is_kinetically_stable_in_generalized_born() {
    let (p, ff) = relaxed("SWTWENGKWTWK", ForceFieldSettings::gb_obc());
    let settings = MdSettings {
        temperature: 300.0,
        friction: 1.0,
        seed: 5,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.equilibrate(50.0, 3000, 5.0, |_| {});
    let mut min_strand: f64 = 1.0;
    for k in 1..=10_000 {
        md.step();
        if k % 2000 == 0 {
            let ss = assign_secondary_structure(&p.topology, &md.positions);
            println!("{:>5.1} ps  {}", md.time_ps(), ss.to_string_amino());
            min_strand = min_strand.min(ss.strand_fraction());
        }
    }
    assert!(
        min_strand >= 0.6,
        "hairpin unfolded: strand fraction {min_strand}"
    );
}
