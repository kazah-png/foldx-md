//! De novo folding of ACE-(Ala)₁₂-NME from a fully extended chain (φ = ψ = 180°) into an
//! α-helix with replica-exchange torsional Monte Carlo (8 replicas, 280–450 K).
//!
//! Success criteria: large potential-energy drop, ≥ 5 i→i+4 backbone H-bonds (DSSP),
//! ≥ 80 % of residues in the αR Ramachandran basin with ⟨φ, ψ⟩ ≈ (−60°, −45°), Cα-RMSD to an
//! ideal α-helix below 1 Å, no steric clashes, and an energy within a few kcal/mol of the
//! minimised ideal helix.

#![allow(clippy::needless_range_loop)]

use foldx_md::analysis::{kabsch_rmsd, ramachandran, steric_clashes, summarize};
use foldx_md::chem::{assign_secondary_structure, Conformation, Peptide};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::integrator::{fire, lbfgs, replica_exchange, FireSettings, RemcSettings};
use foldx_md::math::Vec3;

const SEQ: &str = "AAAAAAAAAAAA";

fn ca(p: &Peptide, pos: &[Vec3]) -> Vec<Vec3> {
    p.topology.ca_indices().iter().map(|&i| pos[i]).collect()
}

#[test]
fn polyalanine_folds_into_alpha_helix() {
    let mut peptide = Peptide::build(SEQ, &Conformation::Extended).unwrap();
    let top = peptide.topology.clone();
    let ff = ForceField::new(&top, ForceFieldSettings::default());
    let mut nl = ff.neighbor_list();

    // Extended starting state, clash-relaxed.
    let ss0 = assign_secondary_structure(&top, &peptide.positions);
    assert_eq!(ss0.count_hbonds_with_offset(4), 0);
    fire(
        &ff,
        &mut peptide.positions,
        &mut nl,
        &FireSettings::default(),
    );
    let e_extended = ff.energy(&peptide.positions, &mut nl).total();

    // Reference: minimised ideal α-helix.
    let ideal = Peptide::build(SEQ, &Conformation::AlphaHelix).unwrap();
    let mut ideal_pos = ideal.positions.clone();
    lbfgs(&ff, &mut ideal_pos, &mut nl, 5000, 0.01);
    let e_ideal = ff.energy(&ideal_pos, &mut nl).total();

    // Replica-exchange folding.
    let settings = RemcSettings {
        cycles: 160,
        steps_per_cycle: 250,
        seed: 2024,
        ..Default::default()
    };
    let t = std::time::Instant::now();
    let res = replica_exchange(&ff, &top, &peptide.positions, &settings, |_| {});
    let mut folded = res.best_positions.clone();
    let rep = lbfgs(&ff, &mut folded, &mut nl, 5000, 0.01);
    let e_folded = rep.final_energy;

    let ss = assign_secondary_structure(&top, &folded);
    let rama = ramachandran::ramachandran(&top, &folded);
    let rs = summarize(&rama);
    let rmsd = kabsch_rmsd(&ca(&peptide, &folded), &ca(&ideal, &ideal.positions));
    let clashes = steric_clashes(&top, &folded, 0.4);

    println!(
        "REMC: {:.2} s, move acceptance {:?}",
        t.elapsed().as_secs_f64(),
        res.move_acceptance
    );
    println!("swap acceptance {:?}", res.exchange_acceptance);
    println!("E(extended) = {e_extended:.2}, E(folded) = {e_folded:.2}, E(ideal helix) = {e_ideal:.2} kcal/mol");
    println!("DSSP  {}", ss.to_string_amino());
    println!(
        "i→i+4 H-bonds: {}, αR {}/{}, <φ,ψ> = ({:.1}, {:.1}), Cα-RMSD = {:.3} Å, clashes = {}",
        ss.count_hbonds_with_offset(4),
        rs.alpha_right,
        rs.n,
        rs.mean_alpha_phi,
        rs.mean_alpha_psi,
        rmsd,
        clashes.len()
    );
    for p in &rama {
        println!(
            "  {} {:>3}  φ = {:7.1}  ψ = {:7.1}  {}",
            p.name3,
            p.residue,
            p.phi,
            p.psi,
            p.region.label()
        );
    }

    assert!(e_extended - e_folded > 50.0, "insufficient energy drop");
    assert!(ss.count_hbonds_with_offset(4) >= 5, "too few i→i+4 H-bonds");
    assert!(
        ss.helix_fraction() >= 0.5,
        "DSSP helix fraction {}",
        ss.helix_fraction()
    );
    assert!(
        rs.alpha_fraction() >= 0.8,
        "αR fraction {}",
        rs.alpha_fraction()
    );
    assert!(
        (-80.0..=-50.0).contains(&rs.mean_alpha_phi),
        "<φ> = {}",
        rs.mean_alpha_phi
    );
    assert!(
        (-60.0..=-25.0).contains(&rs.mean_alpha_psi),
        "<ψ> = {}",
        rs.mean_alpha_psi
    );
    assert!(rmsd < 1.0, "Cα-RMSD to ideal helix {rmsd}");
    assert!(clashes.is_empty(), "steric clashes: {clashes:?}");
    assert!(
        e_folded < e_ideal + 3.0,
        "folded state not near the helical minimum"
    );
}

#[test]
fn helix_is_the_lowest_energy_canonical_conformation() {
    // Thermodynamic sanity of the force field: after local minimisation the α-helix of
    // poly-Ala lies below the β-strand, PPII and fully extended conformations.
    let mut energies = Vec::new();
    for conf in [
        Conformation::AlphaHelix,
        Conformation::BetaStrand,
        Conformation::PolyProlineII,
        Conformation::Extended,
    ] {
        let mut p = Peptide::build(SEQ, &conf).unwrap();
        let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
        let mut nl = ff.neighbor_list();
        let r = lbfgs(&ff, &mut p.positions, &mut nl, 5000, 0.01);
        println!("{conf:?}: E_min = {:.3} kcal/mol", r.final_energy);
        energies.push(r.final_energy);
    }
    for e in &energies[1..] {
        assert!(energies[0] < *e - 10.0, "helix {} vs {}", energies[0], e);
    }
}
