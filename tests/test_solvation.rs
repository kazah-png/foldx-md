//! Generalized Born (OBC2) implicit solvent: physical sanity, conformational preferences,
//! NVE energy conservation, and exact PDB restart.

use foldx_md::chem::{Conformation, Peptide};
use foldx_md::forcefield::{ForceField, ForceFieldSettings};
use foldx_md::integrator::{lbfgs, MdSettings, MdSimulation};
use foldx_md::io::{coordinates_for_topology, parse_pdb, sequence_from_model, PdbTrajectoryWriter};

fn minimized(seq: &str, conf: Conformation, settings: ForceFieldSettings) -> (Peptide, ForceField) {
    let mut p = Peptide::build(seq, &conf).unwrap();
    let ff = ForceField::new(&p.topology, settings);
    let mut nl = ff.neighbor_list();
    lbfgs(&ff, &mut p.positions, &mut nl, 5000, 0.01);
    (p, ff)
}

#[test]
fn charged_residues_are_strongly_solvated() {
    // ΔG_pol of a charged side chain (Lys, Glu) is tens of kcal/mol more favourable than that
    // of a neutral one (Ala) — the hallmark of Born solvation.
    let settings = ForceFieldSettings::gb_obc();
    let mut dg = Vec::new();
    for seq in ["AAA", "AKA", "AEA"] {
        let p = Peptide::build(seq, &Conformation::Extended).unwrap();
        let ff = ForceField::new(&p.topology, settings);
        let mut nl = ff.neighbor_list();
        let e = ff.energy(&p.positions, &mut nl);
        println!(
            "ACE-{seq}-NME: ΔG_pol = {:.2}, ΔG_np = {:.2} kcal/mol",
            e.gb_polar, e.gb_nonpolar
        );
        assert!(e.gb_polar < 0.0 && e.gb_nonpolar > 0.0);
        dg.push(e.gb_polar);
    }
    assert!(dg[1] < dg[0] - 30.0, "Lys not solvated: {dg:?}");
    assert!(dg[2] < dg[0] - 30.0, "Glu not solvated: {dg:?}");
}

#[test]
fn born_radii_are_bounded_and_grow_with_burial() {
    let p = Peptide::build("AAAAAAAAAAAA", &Conformation::AlphaHelix).unwrap();
    let ff = ForceField::new(&p.topology, ForceFieldSettings::gb_obc());
    let r_helix = ff.born_radii(&p.positions).unwrap();
    let ext = Peptide::build("AAAAAAAAAAAA", &Conformation::Extended).unwrap();
    let r_ext = ff.born_radii(&ext.positions).unwrap();
    let gb = ff.gb.as_ref().unwrap();
    for (i, &r) in r_helix.iter().enumerate() {
        let rho_off = gb.radii[i] - gb.params.offset;
        assert!(r >= rho_off - 1e-12, "Born radius below intrinsic radius");
        assert!(r < 30.0);
    }
    // The compact helix buries atoms more than the extended chain on average.
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    println!(
        "mean Born radius: helix {:.3} Å, extended {:.3} Å",
        mean(&r_helix),
        mean(&r_ext)
    );
    assert!(mean(&r_helix) > mean(&r_ext));
}

#[test]
fn helix_is_lowest_canonical_conformation_in_gb() {
    let mut e = Vec::new();
    for conf in [
        Conformation::AlphaHelix,
        Conformation::BetaStrand,
        Conformation::PolyProlineII,
        Conformation::Extended,
    ] {
        let (p, ff) = minimized("AAAAAAAAAAAA", conf.clone(), ForceFieldSettings::gb_obc());
        let mut nl = ff.neighbor_list();
        let t = ff.energy(&p.positions, &mut nl);
        println!("{conf:?}: E = {:.2} (GB {:.2})", t.total(), t.gb_polar);
        e.push(t.total());
    }
    for x in &e[1..] {
        assert!(e[0] < *x - 10.0, "helix {} vs {}", e[0], x);
    }
}

#[test]
fn nve_energy_conservation_with_gb() {
    let (p, ff) = minimized(
        "AAAAAAAA",
        Conformation::AlphaHelix,
        ForceFieldSettings::gb_obc(),
    );
    let settings = MdSettings {
        timestep: 1.0,
        friction: 0.0,
        seed: 3,
        ..Default::default()
    };
    let mut md = MdSimulation::new(&ff, &p.topology, p.positions.clone(), settings);
    md.randomize_velocities(300.0);
    let e0 = md.total_energy();
    let mut es = Vec::new();
    for _ in 0..2000 {
        md.step();
        es.push(md.total_energy());
    }
    let k = es.len() / 10;
    let first = es[..k].iter().sum::<f64>() / k as f64;
    let last = es[es.len() - k..].iter().sum::<f64>() / k as f64;
    let drift = (last - first).abs() / e0.abs();
    println!("GB NVE: E0 = {e0:.3}, |ΔE/E0| = {drift:.3e}");
    assert!(drift < 5e-4, "drift {drift:e}");
}

#[test]
fn pdb_restart_reproduces_energy() {
    let (p, ff) = minimized(
        "ACDEFGHIKLMNPQRSTVWY",
        Conformation::AlphaHelix,
        ForceFieldSettings::gb_obc(),
    );
    let mut w = PdbTrajectoryWriter::new(Vec::new(), &p.topology, "restart").unwrap();
    w.write_model(&p.topology, &p.positions, &[]).unwrap();
    let text = String::from_utf8(w.finish(&p.topology).unwrap()).unwrap();
    let model = &parse_pdb(&text).unwrap()[0];
    let seq = sequence_from_model(model).unwrap();
    let restarted = Peptide::build(&seq, &Conformation::Extended).unwrap();
    let pos = coordinates_for_topology(model, &restarted.topology).unwrap();
    let mut nl = ff.neighbor_list();
    let e_orig = ff.energy(&p.positions, &mut nl).total();
    let e_rest = ff.energy(&pos, &mut nl).total();
    println!("original {e_orig:.4}, restarted {e_rest:.4}");
    // PDB stores 3 decimals (±5×10⁻⁴ Å per coordinate).
    assert!((e_orig - e_rest).abs() < 0.5, "{e_orig} vs {e_rest}");
}
