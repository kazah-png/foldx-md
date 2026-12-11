//! Kabsch–Sander (DSSP) backbone hydrogen-bond detection and secondary-structure assignment
//! (W. Kabsch & C. Sander, Biopolymers 22, 2577 (1983)).
//!
//! The electrostatic H-bond energy between the C=O of residue *i* and the N–H of residue *j* is
//!
//! E = 0.084 · 332 · (1/r_ON + 1/r_CH − 1/r_OH − 1/r_CN)  kcal/mol,
//!
//! and a hydrogen bond exists when E < −0.5 kcal/mol. Explicit amide hydrogens of the polar-H
//! model are used directly (DSSP proper reconstructs them).
//!
//! Assignment: n-turn(i) ⇔ Hbond(i, i+n). Two consecutive 4-turns at i−1, i give α-helix `H`
//! on residues i..i+3; likewise 3-turns give 3₁₀ `G` and 5-turns π `I`. Bridges: parallel if
//! [Hb(i−1, j) ∧ Hb(j, i+1)] ∨ [Hb(j−1, i) ∧ Hb(i, j+1)], antiparallel if
//! [Hb(i, j) ∧ Hb(j, i)] ∨ [Hb(i−1, j+1) ∧ Hb(j−1, i+1)]; consecutive bridges form ladders `E`,
//! isolated ones `B`. Residues covered only by a turn are `T`; everything else is coil `-`.

use crate::chem::polypeptide::Topology;
use crate::math::Vec3;

/// Kabsch–Sander H-bond energy threshold (kcal/mol).
pub const KS_HBOND_CUTOFF: f64 = -0.5;

/// Kabsch–Sander electrostatic H-bond energy (kcal/mol) for C=O ··· H–N.
pub fn kabsch_sander_energy(c: Vec3, o: Vec3, n: Vec3, h: Vec3) -> f64 {
    let d = |a: Vec3, b: Vec3| a.distance(b).max(0.5);
    let e = 0.084 * 332.0 * (1.0 / d(o, n) + 1.0 / d(c, h) - 1.0 / d(o, h) - 1.0 / d(c, n));
    e.max(-9.9)
}

/// A detected backbone hydrogen bond C=O(acceptor_res) ··· H–N(donor_res).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BackboneHBond {
    pub acceptor_res: usize,
    pub donor_res: usize,
    pub energy: f64,
}

/// Per-residue DSSP codes (caps included, indices match `Topology::residues`).
#[derive(Clone, Debug)]
pub struct SecondaryStructure {
    pub codes: Vec<char>,
    pub hbonds: Vec<BackboneHBond>,
}

impl SecondaryStructure {
    /// DSSP string over amino-acid residues only (caps dropped).
    pub fn to_string_amino(&self) -> String {
        let n = self.codes.len();
        self.codes[1..n - 1].iter().collect()
    }

    fn fraction_of(&self, code: char) -> f64 {
        let n = self.codes.len().saturating_sub(2).max(1);
        let k = self.codes[1..self.codes.len() - 1]
            .iter()
            .filter(|&&c| c == code)
            .count();
        k as f64 / n as f64
    }

    /// Fraction of amino-acid residues assigned α-helix (`H`).
    pub fn helix_fraction(&self) -> f64 {
        self.fraction_of('H')
    }

    /// Fraction of amino-acid residues in β-ladders (`E`).
    pub fn strand_fraction(&self) -> f64 {
        self.fraction_of('E')
    }

    /// Number of H-bonds with donor_res − acceptor_res == `offset` (4 → α-helical i→i+4).
    pub fn count_hbonds_with_offset(&self, offset: isize) -> usize {
        self.hbonds
            .iter()
            .filter(|h| h.donor_res as isize - h.acceptor_res as isize == offset)
            .count()
    }
}

/// Run DSSP on the current coordinates.
pub fn assign_secondary_structure(top: &Topology, pos: &[Vec3]) -> SecondaryStructure {
    let nres = top.residues.len();
    let mut hb = vec![vec![false; nres]; nres];
    let mut hbonds = Vec::new();
    for (i, ri) in top.residues.iter().enumerate() {
        let (Some(c), Some(o)) = (ri.c, ri.o) else {
            continue;
        };
        for (j, rj) in top.residues.iter().enumerate() {
            if j == i || j == i + 1 {
                continue;
            }
            let (Some(n), Some(h)) = (rj.n, rj.h) else {
                continue;
            };
            if pos[o].distance2(pos[n]) > 25.0 {
                continue;
            }
            let e = kabsch_sander_energy(pos[c], pos[o], pos[n], pos[h]);
            if e < KS_HBOND_CUTOFF {
                hb[i][j] = true;
                hbonds.push(BackboneHBond {
                    acceptor_res: i,
                    donor_res: j,
                    energy: e,
                });
            }
        }
    }
    let hbond = |i: isize, j: isize| -> bool {
        i >= 0 && j >= 0 && (i as usize) < nres && (j as usize) < nres && hb[i as usize][j as usize]
    };

    let mut codes = vec!['-'; nres];
    let turn = |n: isize, i: isize| hbond(i, i + n);

    // Helices (priority H > G > I handled by assignment order and "only if coil").
    let helix_pass = |n: isize, code: char, codes: &mut Vec<char>| {
        for i in 1..nres as isize {
            if turn(n, i - 1) && turn(n, i) {
                for k in i..(i + n).min(nres as isize) {
                    let k = k as usize;
                    if codes[k] == '-' || codes[k] == 'T' {
                        codes[k] = code;
                    }
                }
            }
        }
    };
    helix_pass(4, 'H', &mut codes);

    // β-bridges.
    let mut bridge = vec![false; nres];
    for i in 1..nres as isize - 1 {
        for j in 1..nres as isize - 1 {
            if (i - j).abs() < 3 {
                continue;
            }
            let parallel =
                (hbond(i - 1, j) && hbond(j, i + 1)) || (hbond(j - 1, i) && hbond(i, j + 1));
            let antiparallel =
                (hbond(i, j) && hbond(j, i)) || (hbond(i - 1, j + 1) && hbond(j - 1, i + 1));
            if parallel || antiparallel {
                bridge[i as usize] = true;
            }
        }
    }
    for i in 0..nres {
        if bridge[i] && codes[i] != 'H' {
            let ladder = (i > 0 && bridge[i - 1]) || (i + 1 < nres && bridge[i + 1]);
            codes[i] = if ladder { 'E' } else { 'B' };
        }
    }

    helix_pass(3, 'G', &mut codes);
    helix_pass(5, 'I', &mut codes);

    // Turns.
    for n in 3..=5isize {
        for i in 0..nres as isize {
            if turn(n, i) {
                for k in (i + 1)..(i + n).min(nres as isize) {
                    if codes[k as usize] == '-' {
                        codes[k as usize] = 'T';
                    }
                }
            }
        }
    }

    SecondaryStructure { codes, hbonds }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chem::polypeptide::{Conformation, Peptide};

    #[test]
    fn ideal_helix_is_assigned_h() {
        let p = Peptide::build("AAAAAAAAAAAA", &Conformation::AlphaHelix).unwrap();
        let ss = assign_secondary_structure(&p.topology, &p.positions);
        assert!(ss.count_hbonds_with_offset(4) >= 8, "{:?}", ss.hbonds);
        assert!(ss.helix_fraction() > 0.7, "{}", ss.to_string_amino());
    }

    #[test]
    fn extended_chain_has_no_hbonds() {
        let p = Peptide::build("AAAAAAAAAAAA", &Conformation::Extended).unwrap();
        let ss = assign_secondary_structure(&p.topology, &p.positions);
        assert!(ss.hbonds.is_empty());
        assert_eq!(ss.helix_fraction(), 0.0);
    }
}
