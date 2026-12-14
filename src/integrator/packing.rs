//! Greedy side-chain packing over the rotamer library.
//!
//! Default rotamers are fine for isolated residues, but in compact structures (hairpins, tightly
//! packed helices) they can interpenetrate. Aromatic rings threaded through each other cannot be
//! untangled by minimisation. The packer visits every residue with rotatable χ angles and tries:
//! * each library rotamer;
//! * each rotamer with χ1 and χ2 independently offset by −20°, 0° and +20°;
//! * the current conformation.
//!
//! It keeps the lowest-energy choice (full force field, backbone fixed) and repeats sweeps until no
//! residue changes. This is the classic iterative "greedy" packer: deterministic and cheap.

use crate::chem::polypeptide::{ResidueKind, Topology, TorsionKind};
use crate::forcefield::ForceField;
use crate::math::Vec3;

/// Outcome of a packing run.
#[derive(Clone, Copy, Debug)]
pub struct PackingReport {
    pub sweeps: usize,
    /// Residue rotamer changes accepted (all sweeps).
    pub changes: usize,
    pub initial_energy: f64,
    pub final_energy: f64,
}

/// Candidate χ sets for one residue: library rotamers, each with χ1/χ2 offsets of −20°, 0°, +20°.
fn candidates(rotamers: &[&[f64]], n_chi: usize) -> Vec<Vec<f64>> {
    let offsets = [-20.0, 0.0, 20.0];
    let mut out = Vec::new();
    for rot in rotamers {
        if rot.len() != n_chi || n_chi == 0 {
            continue;
        }
        let o2: &[f64] = if n_chi >= 2 { &offsets } else { &[0.0] };
        for &d1 in &offsets {
            for &d2 in o2 {
                let mut c = rot.to_vec();
                c[0] += d1;
                if n_chi >= 2 {
                    c[1] += d2;
                }
                out.push(c);
            }
        }
    }
    out
}

/// Pack side chains in place (backbone untouched). Returns energies before and after.
pub fn pack_side_chains(
    ff: &ForceField,
    top: &Topology,
    pos: &mut [Vec3],
    max_sweeps: usize,
) -> PackingReport {
    let mut nl = ff.neighbor_list();
    let mut forces = vec![Vec3::ZERO; pos.len()];
    let mut energy = ff.compute(pos, &mut nl, &mut forces).total();
    let initial = energy;
    let mut changes = 0;
    let mut sweeps = 0;
    // Residues whose every χ is rotatable (proline's ring χ are not).
    let residues: Vec<(usize, Vec<usize>, Vec<Vec<f64>>)> = top
        .residues
        .iter()
        .enumerate()
        .filter(|(_, r)| r.kind == ResidueKind::Amino)
        .filter_map(|(ri, r)| {
            let t = r.template?;
            if t.n_chi == 0 {
                return None;
            }
            let idx: Option<Vec<usize>> = (0..t.n_chi)
                .map(|k| top.torsion_index(TorsionKind::Chi(ri, k)))
                .collect();
            Some((ri, idx?, candidates(t.rotamers, t.n_chi)))
        })
        .collect();
    let mut trial = pos.to_vec();
    while sweeps < max_sweeps {
        sweeps += 1;
        let mut changed = false;
        for (_, torsions, cands) in &residues {
            let mut best: Option<Vec<Vec3>> = None;
            let mut best_e = energy;
            for chi in cands {
                trial.copy_from_slice(pos);
                for (k, &ti) in torsions.iter().enumerate() {
                    let t = &top.rotatable[ti];
                    let delta = chi[k].to_radians() - t.value(&trial);
                    t.rotate(&mut trial, delta);
                }
                let e = ff.compute(&trial, &mut nl, &mut forces).total();
                if e.is_finite() && e < best_e - 1e-6 {
                    best_e = e;
                    best = Some(trial.clone());
                }
            }
            if let Some(b) = best {
                pos.copy_from_slice(&b);
                energy = best_e;
                changes += 1;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    PackingReport {
        sweeps,
        changes,
        initial_energy: initial,
        final_energy: energy,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn candidate_sets_cover_offsets() {
        let rots: &[&[f64]] = &[&[-65.0, 95.0], &[180.0, 80.0]];
        let c = candidates(rots, 2);
        assert_eq!(c.len(), 18);
        assert!(c.contains(&vec![-85.0, 115.0]));
        let c1 = candidates(&[&[60.0]], 1);
        assert_eq!(c1, vec![vec![40.0], vec![60.0], vec![80.0]]);
    }
}
