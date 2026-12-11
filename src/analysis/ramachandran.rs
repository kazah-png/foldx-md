//! Backbone (φ, ψ) auditing against Ramachandran basins and a hard-sphere steric clash check.

use crate::chem::amino_acids::{AtomType, Element};
use crate::chem::polypeptide::{ResidueKind, Topology};
use crate::math::{dihedral_angle, Vec3};

/// Coarse Ramachandran region.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RamaRegion {
    AlphaRight,
    Beta,
    PolyProII,
    AlphaLeft,
    Other,
}

impl RamaRegion {
    pub fn label(self) -> &'static str {
        match self {
            RamaRegion::AlphaRight => "alphaR",
            RamaRegion::Beta => "beta",
            RamaRegion::PolyProII => "PPII",
            RamaRegion::AlphaLeft => "alphaL",
            RamaRegion::Other => "other",
        }
    }
}

/// Classify (φ, ψ) in degrees.
pub fn classify(phi: f64, psi: f64) -> RamaRegion {
    if (-160.0..=-20.0).contains(&phi) && (-100.0..=45.0).contains(&psi) {
        RamaRegion::AlphaRight
    } else if (-180.0..=-90.0).contains(&phi) && (psi >= 90.0 || psi <= -150.0) {
        RamaRegion::Beta
    } else if (-90.0..=-45.0).contains(&phi) && (psi >= 90.0 || psi <= -150.0) {
        RamaRegion::PolyProII
    } else if (20.0..=120.0).contains(&phi) && (-60.0..=100.0).contains(&psi) {
        RamaRegion::AlphaLeft
    } else {
        RamaRegion::Other
    }
}

/// (φ, ψ) of one residue.
#[derive(Clone, Copy, Debug)]
pub struct RamaPoint {
    pub residue: usize,
    pub name3: &'static str,
    pub phi: f64,
    pub psi: f64,
    pub region: RamaRegion,
}

/// Backbone dihedrals of all amino-acid residues (degrees).
pub fn ramachandran(top: &Topology, pos: &[Vec3]) -> Vec<RamaPoint> {
    let mut out = Vec::new();
    for (ri, r) in top.residues.iter().enumerate() {
        if r.kind != ResidueKind::Amino {
            continue;
        }
        let prev_c = top.residues[ri - 1].c.unwrap();
        let next_n = top.residues[ri + 1].n.unwrap();
        let (n, ca, c) = (r.n.unwrap(), r.ca.unwrap(), r.c.unwrap());
        let phi = dihedral_angle(pos[prev_c], pos[n], pos[ca], pos[c]).to_degrees();
        let psi = dihedral_angle(pos[n], pos[ca], pos[c], pos[next_n]).to_degrees();
        out.push(RamaPoint {
            residue: ri,
            name3: r.name3,
            phi,
            psi,
            region: classify(phi, psi),
        });
    }
    out
}

/// Ramachandran statistics.
#[derive(Clone, Copy, Debug, Default)]
pub struct RamaSummary {
    pub n: usize,
    pub alpha_right: usize,
    pub beta: usize,
    pub ppii: usize,
    pub alpha_left: usize,
    pub other: usize,
    /// Mean φ, ψ over residues in the αR basin (degrees).
    pub mean_alpha_phi: f64,
    pub mean_alpha_psi: f64,
}

impl RamaSummary {
    pub fn alpha_fraction(&self) -> f64 {
        if self.n == 0 {
            0.0
        } else {
            self.alpha_right as f64 / self.n as f64
        }
    }
}

/// Summarise a set of Ramachandran points.
pub fn summarize(points: &[RamaPoint]) -> RamaSummary {
    let mut s = RamaSummary {
        n: points.len(),
        ..Default::default()
    };
    let (mut sp, mut ss) = (0.0, 0.0);
    for p in points {
        match p.region {
            RamaRegion::AlphaRight => {
                s.alpha_right += 1;
                sp += p.phi;
                ss += p.psi;
            }
            RamaRegion::Beta => s.beta += 1,
            RamaRegion::PolyProII => s.ppii += 1,
            RamaRegion::AlphaLeft => s.alpha_left += 1,
            RamaRegion::Other => s.other += 1,
        }
    }
    if s.alpha_right > 0 {
        s.mean_alpha_phi = sp / s.alpha_right as f64;
        s.mean_alpha_psi = ss / s.alpha_right as f64;
    }
    s
}

/// A pair of non-bonded atoms overlapping by more than the allowed tolerance.
#[derive(Clone, Copy, Debug)]
pub struct Clash {
    pub i: usize,
    pub j: usize,
    pub distance: f64,
    pub overlap: f64,
}

/// MolProbity-style clash detection: atoms separated by ≥ 4 bonds (not 1-2/1-3/1-4) whose
/// hard-sphere radii overlap by more than `tolerance` Å (0.4 Å is the MolProbity criterion).
/// Polar H ··· N/O pairs are exempt (hydrogen bonds).
pub fn steric_clashes(top: &Topology, pos: &[Vec3], tolerance: f64) -> Vec<Clash> {
    let mut out = Vec::new();
    let n = pos.len();
    for i in 0..n {
        for j in i + 1..n {
            if top.is_excluded(i, j) {
                continue;
            }
            let (ti, tj) = (top.atoms[i].ty, top.atoms[j].ty);
            let polar = |a: AtomType| matches!(a.element(), Element::N | Element::O);
            if (ti == AtomType::H && polar(tj)) || (tj == AtomType::H && polar(ti)) {
                continue;
            }
            let d = pos[i].distance(pos[j]);
            let overlap = ti.vdw_radius() + tj.vdw_radius() - d;
            if overlap > tolerance {
                out.push(Clash {
                    i,
                    j,
                    distance: d,
                    overlap,
                });
            }
        }
    }
    out
}
