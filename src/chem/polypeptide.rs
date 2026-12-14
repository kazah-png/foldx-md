//! Sequence parsing (FASTA / one-letter codes) and construction of a complete 3D polypeptide
//! (ACE-cap · residues · NME-cap) with its molecular topology graph.
//!
//! Construction proceeds in two stages:
//! 1. **Geometry** — backbone N/Cα/C atoms are chained by NeRF from (φ, ψ, ω); carbonyl O, amide
//!    H and side chains (Z-matrix templates in [`crate::chem::amino_acids`]) are attached.
//! 2. **Topology** — covalent bonds from the templates generate angles (1-3), proper dihedrals
//!    (1-4), improper planarity terms, the 1-4 pair list, non-bonded exclusions, hydrogen-bond
//!    donor/acceptor groups and the rotatable torsions (φ, ψ, χ) used by torsional Monte Carlo.
//!
//! The freshly built, strain-free geometry is stored as [`Topology::reference_geometry`] and is
//! the single source of equilibrium bond lengths and angles for the force field.

use std::collections::{BTreeSet, VecDeque};
use std::fmt;

use crate::chem::amino_acids::{self, backbone_charges, AminoAcid, AtomType, Torsion};
use crate::math::{dihedral_angle, InternalCoordinate, Mat3, Vec3};
use crate::FoldxError;

/// Engh & Huber (1991) ideal backbone geometry (Å, degrees).
pub mod geometry {
    pub const N_CA: f64 = 1.458;
    pub const CA_C: f64 = 1.525;
    pub const C_N: f64 = 1.329;
    pub const C_O: f64 = 1.231;
    pub const N_H: f64 = 1.010;
    pub const CAP_CH3_C: f64 = 1.520;
    pub const ANGLE_N_CA_C: f64 = 111.2;
    pub const ANGLE_CA_C_N: f64 = 116.2;
    pub const ANGLE_C_N_CA: f64 = 121.7;
    pub const ANGLE_CA_C_O: f64 = 120.8;
    pub const ANGLE_C_N_H: f64 = 119.2;
}

/// Backbone dihedrals of one residue in degrees. `omega` is the peptide bond *following* the
/// residue (Cα(i)–C(i)–N(i+1)–Cα(i+1)).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BackboneDihedrals {
    pub phi: f64,
    pub psi: f64,
    pub omega: f64,
}

impl BackboneDihedrals {
    pub const fn new(phi: f64, psi: f64, omega: f64) -> Self {
        Self { phi, psi, omega }
    }
    /// Fully extended chain (φ = ψ = 180°).
    pub const EXTENDED: Self = Self::new(180.0, 180.0, 180.0);
    /// Ideal right-handed α-helix (Pauling–Corey: φ = −57°, ψ = −47°).
    pub const ALPHA_HELIX: Self = Self::new(-57.0, -47.0, 180.0);
    /// Antiparallel β-strand.
    pub const BETA_STRAND: Self = Self::new(-120.0, 130.0, 180.0);
    /// Polyproline-II helix.
    pub const PPII: Self = Self::new(-75.0, 145.0, 180.0);
}

/// Starting conformation of a built peptide.
#[derive(Clone, Debug, PartialEq)]
pub enum Conformation {
    Extended,
    AlphaHelix,
    BetaStrand,
    PolyProlineII,
    /// 2:2 β-hairpin: two antiparallel strands joined by a type-I′ turn at the chain centre.
    /// Strand and turn-flanking dihedrals were chosen by a systematic grid search maximising
    /// cross-strand Kabsch–Sander H-bonds without steric clashes (ACE-A₅NGA₅-NME minimises to
    /// DSSP `EEEEETTEEEEE` with 6 cross-strand H-bonds).
    BetaHairpin,
    /// Explicit per-residue dihedrals (must match the sequence length).
    Custom(Vec<BackboneDihedrals>),
}

impl Conformation {
    /// Per-residue backbone dihedrals for a chain of `n` residues.
    pub fn dihedrals(&self, n: usize) -> Result<Vec<BackboneDihedrals>, FoldxError> {
        Ok(match self {
            Conformation::Extended => vec![BackboneDihedrals::EXTENDED; n],
            Conformation::AlphaHelix => vec![BackboneDihedrals::ALPHA_HELIX; n],
            Conformation::BetaStrand => vec![BackboneDihedrals::BETA_STRAND; n],
            Conformation::PolyProlineII => vec![BackboneDihedrals::PPII; n],
            Conformation::BetaHairpin => {
                let mut v = vec![BackboneDihedrals::new(-100.0, 110.0, 180.0); n];
                if n >= 4 {
                    let t = n / 2 - 1;
                    // Type-I′ turn (i+1, i+2) with its flanking strand residues.
                    v[t] = BackboneDihedrals::new(60.0, 30.0, 180.0);
                    v[t + 1] = BackboneDihedrals::new(90.0, 0.0, 180.0);
                    if t >= 1 {
                        v[t - 1] = BackboneDihedrals::new(-130.0, 120.0, 180.0);
                    }
                    if t + 2 < n {
                        v[t + 2] = BackboneDihedrals::new(-100.0, 100.0, 180.0);
                    }
                }
                v
            }
            Conformation::Custom(d) => {
                if d.len() != n {
                    return Err(FoldxError::new(format!(
                        "custom conformation has {} dihedral sets for {} residues",
                        d.len(),
                        n
                    )));
                }
                d.clone()
            }
        })
    }
}

/// Residue category.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ResidueKind {
    /// N-terminal acetyl cap (CH3–C(=O)–).
    AceCap,
    /// Canonical amino acid.
    Amino,
    /// C-terminal N-methylamide cap (–NH–CH3).
    NmeCap,
}

/// Per-atom topology record.
#[derive(Clone, Debug)]
pub struct AtomInfo {
    pub name: &'static str,
    pub ty: AtomType,
    pub charge: f64,
    pub mass: f64,
    pub residue: usize,
}

/// Per-residue topology record. Indices refer to the global atom array.
#[derive(Clone, Debug)]
pub struct ResidueInfo {
    pub name3: &'static str,
    pub kind: ResidueKind,
    pub template: Option<&'static AminoAcid>,
    pub first_atom: usize,
    pub n_atoms: usize,
    pub n: Option<usize>,
    pub h: Option<usize>,
    /// Cα (or the methyl carbon of a cap).
    pub ca: Option<usize>,
    pub c: Option<usize>,
    pub o: Option<usize>,
}

impl ResidueInfo {
    pub fn atom_range(&self) -> std::ops::Range<usize> {
        self.first_atom..self.first_atom + self.n_atoms
    }
}

/// Semantic label of a rotatable torsion.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TorsionKind {
    Phi(usize),
    Psi(usize),
    /// (residue, χ index)
    Chi(usize, usize),
}

/// A torsion that can be rotated rigidly (pivot move) without breaking covalent geometry.
#[derive(Clone, Debug)]
pub struct RotatableTorsion {
    pub kind: TorsionKind,
    /// Dihedral-defining atoms (a, b, c, d); the rotation axis is b→c.
    pub atoms: [usize; 4],
    /// Atoms moved by the rotation (the smaller side of the b–c bond).
    pub moving: Vec<usize>,
    /// +1 if `moving` lies on the c side, −1 if on the b side.
    pub sign: f64,
}

impl RotatableTorsion {
    /// Rotate so that the dihedral increases by `delta` radians.
    pub fn rotate(&self, pos: &mut [Vec3], delta: f64) {
        let origin = pos[self.atoms[1]];
        let axis = pos[self.atoms[2]] - origin;
        let rot = Mat3::from_axis_angle(axis, delta * self.sign);
        for &a in &self.moving {
            pos[a] = origin + rot * (pos[a] - origin);
        }
    }

    /// Current dihedral value in radians.
    pub fn value(&self, pos: &[Vec3]) -> f64 {
        let [a, b, c, d] = self.atoms;
        dihedral_angle(pos[a], pos[b], pos[c], pos[d])
    }
}

/// Backbone hydrogen-bond donor group N–H.
#[derive(Clone, Copy, Debug)]
pub struct HBondDonor {
    pub n: usize,
    pub h: usize,
    pub residue: usize,
}

/// Backbone hydrogen-bond acceptor group C=O.
#[derive(Clone, Copy, Debug)]
pub struct HBondAcceptor {
    pub o: usize,
    pub c: usize,
    pub residue: usize,
}

/// Complete molecular topology of a capped polypeptide.
#[derive(Clone, Debug)]
pub struct Topology {
    pub atoms: Vec<AtomInfo>,
    pub residues: Vec<ResidueInfo>,
    pub bonds: Vec<[usize; 2]>,
    pub angles: Vec<[usize; 3]>,
    pub propers: Vec<[usize; 4]>,
    /// Impropers as (n1, n2, centre, n3) — AMBER convention with the centre third.
    pub impropers: Vec<[usize; 4]>,
    pub pairs14: Vec<[usize; 2]>,
    /// Per-atom sorted list of atoms excluded from the cut-off non-bonded sum
    /// (1-2, 1-3 and 1-4 partners; 1-4 pairs are evaluated separately with scaling).
    pub excluded: Vec<Vec<usize>>,
    pub adjacency: Vec<Vec<usize>>,
    pub rotatable: Vec<RotatableTorsion>,
    pub donors: Vec<HBondDonor>,
    pub acceptors: Vec<HBondAcceptor>,
    /// Strain-free geometry as built from ideal internal coordinates; source of r₀ and θ₀.
    pub reference_geometry: Vec<Vec3>,
}

impl Topology {
    pub fn n_atoms(&self) -> usize {
        self.atoms.len()
    }

    pub fn masses(&self) -> Vec<f64> {
        self.atoms.iter().map(|a| a.mass).collect()
    }

    /// Indices of the residues that are amino acids (excluding caps).
    pub fn amino_residues(&self) -> impl Iterator<Item = (usize, &ResidueInfo)> {
        self.residues
            .iter()
            .enumerate()
            .filter(|(_, r)| r.kind == ResidueKind::Amino)
    }

    /// Cα atom indices of the amino-acid residues.
    pub fn ca_indices(&self) -> Vec<usize> {
        self.amino_residues().filter_map(|(_, r)| r.ca).collect()
    }

    /// One-letter sequence (caps excluded).
    pub fn sequence(&self) -> String {
        self.amino_residues()
            .filter_map(|(_, r)| r.template.map(|t| t.code))
            .collect()
    }

    pub fn is_excluded(&self, i: usize, j: usize) -> bool {
        self.excluded[i].binary_search(&j).is_ok()
    }

    /// Index of a rotatable torsion by kind.
    pub fn torsion_index(&self, kind: TorsionKind) -> Option<usize> {
        self.rotatable.iter().position(|t| t.kind == kind)
    }

    /// Set a backbone/side-chain torsion to an absolute value (degrees) by pivot rotation.
    pub fn set_torsion(&self, pos: &mut [Vec3], kind: TorsionKind, value_deg: f64) -> bool {
        match self.torsion_index(kind) {
            Some(idx) => {
                let t = &self.rotatable[idx];
                let delta = value_deg.to_radians() - t.value(pos);
                t.rotate(pos, delta);
                true
            }
            None => false,
        }
    }

    /// Atom index by residue and atom name.
    pub fn find_atom(&self, residue: usize, name: &str) -> Option<usize> {
        self.residues
            .get(residue)?
            .atom_range()
            .find(|&i| self.atoms[i].name == name)
    }
}

/// A built polypeptide: topology + Cartesian coordinates.
#[derive(Clone, Debug)]
pub struct Peptide {
    pub topology: Topology,
    pub positions: Vec<Vec3>,
}

impl fmt::Display for Peptide {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "ACE-{}-NME ({} residues, {} atoms, {} bonds)",
            self.topology.sequence(),
            self.topology.residues.len() - 2,
            self.topology.n_atoms(),
            self.topology.bonds.len()
        )
    }
}

/// Extract a one-letter sequence from FASTA text (or a bare sequence).
///
/// Header (`>`) and comment (`;`) lines are skipped, whitespace and digits are ignored, and a
/// trailing `*` stop symbol is tolerated. Every remaining letter must be one of the 20 canonical
/// amino acids. Only the first record of a multi-record FASTA file is used.
pub fn parse_fasta(text: &str) -> Result<String, FoldxError> {
    let mut seq = String::new();
    let mut seen_header = false;
    for line in text.lines() {
        let line = line.trim();
        if line.starts_with('>') {
            if seen_header && !seq.is_empty() {
                break;
            }
            seen_header = true;
            continue;
        }
        if line.starts_with(';') || line.is_empty() {
            continue;
        }
        for ch in line.chars() {
            if ch.is_whitespace() || ch.is_ascii_digit() || ch == '*' || ch == '-' {
                continue;
            }
            if amino_acids::by_code(ch).is_none() {
                return Err(FoldxError::new(format!(
                    "unsupported residue code '{ch}' (only the 20 canonical amino acids are allowed; caps are added automatically)"
                )));
            }
            seq.push(ch.to_ascii_uppercase());
        }
    }
    if seq.is_empty() {
        return Err(FoldxError::new("empty amino-acid sequence"));
    }
    Ok(seq)
}

/// Parse a sequence into residue templates. Accepts an optional `ACE-` prefix and `-NME`
/// suffix (caps are always added).
pub fn parse_sequence(seq: &str) -> Result<Vec<&'static AminoAcid>, FoldxError> {
    let mut s = seq.trim().to_ascii_uppercase();
    if let Some(rest) = s.strip_prefix("ACE-") {
        s = rest.to_string();
    }
    if let Some(rest) = s.strip_suffix("-NME") {
        s = rest.to_string();
    }
    let clean = parse_fasta(&s)?;
    Ok(clean
        .chars()
        .map(|c| amino_acids::by_code(c).expect("validated by parse_fasta"))
        .collect())
}

struct AtomDraft {
    name: &'static str,
    ty: AtomType,
    charge: f64,
    pos: Vec3,
}

impl Peptide {
    /// Build `ACE-<sequence>-NME` in the requested conformation with default rotamers.
    pub fn build(sequence: &str, conformation: &Conformation) -> Result<Self, FoldxError> {
        let residues = parse_sequence(sequence)?;
        let bb = conformation.dihedrals(residues.len())?;
        let chis: Vec<Vec<f64>> = residues.iter().map(|r| r.default_chis()).collect();
        Ok(Self::build_from_templates(&residues, &bb, &chis))
    }

    /// Rebuild `pos` with ideal covalent geometry, keeping every rotatable torsion, and
    /// superimpose the result onto `pos`.
    ///
    /// The ideal geometry uses the builder's Engh–Huber bond lengths and angles and planar trans
    /// peptides. Every rotatable torsion (φ, ψ, χ) keeps its value from `pos`.
    ///
    /// Torsion-space methods (Monte Carlo) freeze bond lengths and angles, so they inherit the
    /// covalent geometry of their starting structure. Cartesian minimisation of an extended chain
    /// relaxes the backbone angle τ = N–Cα–C toward extended-state values (≈ +1.7° for
    /// Ace-Ala₁₂-Nme with FIRE). Freezing that geometry penalises helices: at 250 K the helix
    /// fraction drops from 0.91 to 0.69. Idealising first removes this conformation-dependent bias.
    ///
    /// Fails if `top` was not produced by [`Peptide::build`] for its own sequence.
    pub fn idealize(top: &Topology, pos: &[Vec3]) -> Result<Vec<Vec3>, FoldxError> {
        let ideal = Peptide::build(&top.sequence(), &Conformation::Extended)?;
        if ideal.topology.n_atoms() != top.n_atoms()
            || pos.len() != top.n_atoms()
            || ideal.topology.rotatable.len() != top.rotatable.len()
            || ideal
                .topology
                .rotatable
                .iter()
                .zip(&top.rotatable)
                .any(|(a, b)| a.atoms != b.atoms)
        {
            return Err(FoldxError::new(
                "idealize: topology does not match the builder topology of its sequence",
            ));
        }
        let mut out = ideal.positions;
        for t in &top.rotatable {
            let delta = t.value(pos) - t.value(&out);
            t.rotate(&mut out, delta);
        }
        let fit = crate::analysis::superpose(&out, pos);
        Ok(out.iter().map(|&p| fit.apply(p)).collect())
    }

    /// Build from explicit templates, backbone dihedrals and χ angles (all in degrees).
    pub fn build_from_templates(
        seq: &[&'static AminoAcid],
        bb: &[BackboneDihedrals],
        chis: &[Vec<f64>],
    ) -> Self {
        use geometry::*;
        assert_eq!(seq.len(), bb.len(), "one BackboneDihedrals per residue");
        assert_eq!(seq.len(), chis.len(), "one chi set per residue");
        let n = seq.len();
        let nres = n + 2;
        let rad = f64::to_radians;

        let phi = |r: usize| -> f64 { seq[r - 1].fixed_phi.unwrap_or(bb[r - 1].phi) };
        // ψ and ω of residue r (r = 0 is the ACE cap).
        let psi = |r: usize| -> f64 {
            if r == 0 {
                180.0
            } else {
                bb[r - 1].psi
            }
        };
        let omega = |r: usize| -> f64 {
            if r == 0 {
                180.0
            } else {
                bb[r - 1].omega
            }
        };

        // ---- Stage 1: backbone trace -----------------------------------------------------
        let mut n_pos = vec![Vec3::ZERO; nres];
        let mut ca_pos = vec![Vec3::ZERO; nres];
        let mut c_pos = vec![Vec3::ZERO; nres];
        // ACE: CH3 plays the role of Cα₀; a virtual N₀ seeds the first NeRF frame.
        let virtual_n0 = Vec3::new(-0.6, 1.35, 0.0);
        ca_pos[0] = Vec3::ZERO;
        c_pos[0] = Vec3::new(CAP_CH3_C, 0.0, 0.0);
        let (mut pn, mut pca, mut pc) = (virtual_n0, ca_pos[0], c_pos[0]);
        for r in 1..nres {
            let nn = crate::math::place_atom(pn, pca, pc, C_N, rad(ANGLE_CA_C_N), rad(psi(r - 1)));
            let ca =
                crate::math::place_atom(pca, pc, nn, N_CA, rad(ANGLE_C_N_CA), rad(omega(r - 1)));
            n_pos[r] = nn;
            ca_pos[r] = ca;
            if r <= n {
                let c = crate::math::place_atom(pc, nn, ca, CA_C, rad(ANGLE_N_CA_C), rad(phi(r)));
                c_pos[r] = c;
                pn = nn;
                pca = ca;
                pc = c;
            }
        }
        let o_pos = |r: usize| -> Vec3 {
            InternalCoordinate::new(C_O, ANGLE_CA_C_O, 180.0).place(
                n_pos[r + 1],
                ca_pos[r],
                c_pos[r],
            )
        };
        let h_pos = |r: usize| -> Vec3 {
            InternalCoordinate::new(N_H, ANGLE_C_N_H, omega(r - 1) - 180.0).place(
                ca_pos[r - 1],
                c_pos[r - 1],
                n_pos[r],
            )
        };

        // ---- Stage 2: atoms, residues and bonds ------------------------------------------
        let mut atoms: Vec<AtomInfo> = Vec::new();
        let mut positions: Vec<Vec3> = Vec::new();
        let mut residues: Vec<ResidueInfo> = Vec::with_capacity(nres);
        let mut bonds: Vec<[usize; 2]> = Vec::new();
        let mut prev_c: Option<usize> = None;

        let mut push_residue = |kind: ResidueKind,
                                name3: &'static str,
                                template: Option<&'static AminoAcid>,
                                drafts: Vec<AtomDraft>,
                                intra_bonds: Vec<(&'static str, &'static str)>,
                                atoms: &mut Vec<AtomInfo>,
                                positions: &mut Vec<Vec3>,
                                bonds: &mut Vec<[usize; 2]>,
                                prev_c: &mut Option<usize>| {
            let ridx = residues.len();
            let first = atoms.len();
            for d in &drafts {
                atoms.push(AtomInfo {
                    name: d.name,
                    ty: d.ty,
                    charge: d.charge,
                    mass: d.ty.mass(),
                    residue: ridx,
                });
                positions.push(d.pos);
            }
            let find = |name: &str| -> Option<usize> {
                drafts
                    .iter()
                    .position(|d| d.name == name)
                    .map(|p| first + p)
            };
            for (a, b) in intra_bonds {
                let (ia, ib) = (find(a).expect("bond atom"), find(b).expect("bond atom"));
                bonds.push([ia.min(ib), ia.max(ib)]);
            }
            let nidx = find("N");
            if let (Some(pc), Some(ni)) = (*prev_c, nidx) {
                bonds.push([pc.min(ni), pc.max(ni)]);
            }
            let (ca, c) = match kind {
                ResidueKind::Amino => (find("CA"), find("C")),
                _ => (find("CH3"), find("C")),
            };
            residues.push(ResidueInfo {
                name3,
                kind,
                template,
                first_atom: first,
                n_atoms: drafts.len(),
                n: nidx,
                h: find("H"),
                ca,
                c,
                o: find("O"),
            });
            *prev_c = c;
        };

        // ACE cap
        push_residue(
            ResidueKind::AceCap,
            "ACE",
            None,
            vec![
                AtomDraft {
                    name: "CH3",
                    ty: AtomType::CH3,
                    charge: 0.0,
                    pos: ca_pos[0],
                },
                AtomDraft {
                    name: "C",
                    ty: AtomType::C,
                    charge: backbone_charges::C,
                    pos: c_pos[0],
                },
                AtomDraft {
                    name: "O",
                    ty: AtomType::O,
                    charge: backbone_charges::O,
                    pos: o_pos(0),
                },
            ],
            vec![("CH3", "C"), ("C", "O")],
            &mut atoms,
            &mut positions,
            &mut bonds,
            &mut prev_c,
        );

        // Amino-acid residues
        for r in 1..=n {
            let t = seq[r - 1];
            let mut placed: Vec<(&'static str, Vec3)> =
                vec![("N", n_pos[r]), ("CA", ca_pos[r]), ("C", c_pos[r])];
            let get = |placed: &Vec<(&'static str, Vec3)>, name: &str| -> Vec3 {
                placed
                    .iter()
                    .find(|(n, _)| *n == name)
                    .map(|(_, p)| *p)
                    .expect("z-matrix ref")
            };
            let mut drafts = vec![
                AtomDraft {
                    name: "N",
                    ty: AtomType::N,
                    charge: t.n_charge,
                    pos: n_pos[r],
                },
                AtomDraft {
                    name: "CA",
                    ty: t.ca_type,
                    charge: t.ca_charge,
                    pos: ca_pos[r],
                },
                AtomDraft {
                    name: "C",
                    ty: AtomType::C,
                    charge: backbone_charges::C,
                    pos: c_pos[r],
                },
                AtomDraft {
                    name: "O",
                    ty: AtomType::O,
                    charge: backbone_charges::O,
                    pos: o_pos(r),
                },
            ];
            let mut intra: Vec<(&'static str, &'static str)> =
                vec![("N", "CA"), ("CA", "C"), ("C", "O")];
            for sa in t.side_chain {
                let tor = match sa.torsion {
                    Torsion::Fixed(v) => v,
                    Torsion::Chi(k, off) => chis[r - 1][k] + off,
                };
                let p = InternalCoordinate::new(sa.bond, sa.angle, tor).place(
                    get(&placed, sa.refs[0]),
                    get(&placed, sa.refs[1]),
                    get(&placed, sa.refs[2]),
                );
                placed.push((sa.name, p));
                drafts.push(AtomDraft {
                    name: sa.name,
                    ty: sa.ty,
                    charge: sa.charge,
                    pos: p,
                });
                intra.push((sa.refs[2], sa.name));
            }
            intra.extend_from_slice(t.ring_closures);
            if t.has_amide_h {
                drafts.push(AtomDraft {
                    name: "H",
                    ty: AtomType::H,
                    charge: backbone_charges::H,
                    pos: h_pos(r),
                });
                intra.push(("N", "H"));
            }
            push_residue(
                ResidueKind::Amino,
                t.name3,
                Some(t),
                drafts,
                intra,
                &mut atoms,
                &mut positions,
                &mut bonds,
                &mut prev_c,
            );
        }

        // NME cap
        let r = n + 1;
        push_residue(
            ResidueKind::NmeCap,
            "NME",
            None,
            vec![
                AtomDraft {
                    name: "N",
                    ty: AtomType::N,
                    charge: backbone_charges::N,
                    pos: n_pos[r],
                },
                AtomDraft {
                    name: "H",
                    ty: AtomType::H,
                    charge: backbone_charges::H,
                    pos: h_pos(r),
                },
                AtomDraft {
                    name: "CH3",
                    ty: AtomType::CH3,
                    charge: backbone_charges::CA,
                    pos: ca_pos[r],
                },
            ],
            vec![("N", "H"), ("N", "CH3")],
            &mut atoms,
            &mut positions,
            &mut bonds,
            &mut prev_c,
        );

        let topology = Topology::from_graph(atoms, residues, bonds, positions.clone());
        Peptide {
            topology,
            positions,
        }
    }
}

/// Atoms reachable from `start` without traversing the edge `start–blocked`.
/// Returns `None` if `blocked` is reachable (the bond is part of a ring).
fn side_of_bond(adj: &[Vec<usize>], blocked: usize, start: usize) -> Option<Vec<usize>> {
    let mut seen = vec![false; adj.len()];
    seen[start] = true;
    let mut queue = VecDeque::from([start]);
    let mut out = vec![start];
    while let Some(u) = queue.pop_front() {
        for &v in &adj[u] {
            if u == start && v == blocked {
                continue;
            }
            if v == blocked {
                return None;
            }
            if !seen[v] {
                seen[v] = true;
                out.push(v);
                queue.push_back(v);
            }
        }
    }
    Some(out)
}

impl Topology {
    /// Derive the full bonded topology from atoms, residues and covalent bonds.
    pub fn from_graph(
        atoms: Vec<AtomInfo>,
        residues: Vec<ResidueInfo>,
        mut bonds: Vec<[usize; 2]>,
        reference_geometry: Vec<Vec3>,
    ) -> Self {
        let na = atoms.len();
        bonds.sort_unstable();
        bonds.dedup();
        let mut adjacency = vec![Vec::new(); na];
        for &[a, b] in &bonds {
            adjacency[a].push(b);
            adjacency[b].push(a);
        }
        for l in adjacency.iter_mut() {
            l.sort_unstable();
        }

        // Angles (i–j–k) around every centre j.
        let mut angles = Vec::new();
        for j in 0..na {
            let nb = &adjacency[j];
            for x in 0..nb.len() {
                for y in x + 1..nb.len() {
                    angles.push([nb[x], j, nb[y]]);
                }
            }
        }

        // Proper dihedrals i–j–k–l about every bond j–k.
        let mut propers = Vec::new();
        for &[j, k] in &bonds {
            for &i in &adjacency[j] {
                if i == k {
                    continue;
                }
                for &l in &adjacency[k] {
                    if l == j || l == i {
                        continue;
                    }
                    propers.push([i, j, k, l]);
                }
            }
        }

        // Impropers on 3-coordinate planar centres.
        let mut impropers = Vec::new();
        for c in 0..na {
            if atoms[c].ty.is_planar_center() && adjacency[c].len() == 3 {
                let nb = &adjacency[c];
                impropers.push([nb[0], nb[1], c, nb[2]]);
            }
        }

        // Exclusions and 1-4 pairs.
        let mut excl12_13: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); na];
        for &[a, b] in &bonds {
            excl12_13[a].insert(b);
            excl12_13[b].insert(a);
        }
        for &[i, _, k] in &angles {
            excl12_13[i].insert(k);
            excl12_13[k].insert(i);
        }
        let mut pairs14: BTreeSet<[usize; 2]> = BTreeSet::new();
        for &[i, _, _, l] in &propers {
            if !excl12_13[i].contains(&l) {
                pairs14.insert([i.min(l), i.max(l)]);
            }
        }
        let pairs14: Vec<[usize; 2]> = pairs14.into_iter().collect();
        let mut excluded: Vec<Vec<usize>> = excl12_13
            .into_iter()
            .map(|s| s.into_iter().collect())
            .collect();
        for &[i, l] in &pairs14 {
            excluded[i].push(l);
            excluded[l].push(i);
        }
        for e in excluded.iter_mut() {
            e.sort_unstable();
            e.dedup();
        }

        // Hydrogen-bond groups (backbone and cap amides/carbonyls).
        let mut donors = Vec::new();
        let mut acceptors = Vec::new();
        for (ri, r) in residues.iter().enumerate() {
            if let (Some(nn), Some(h)) = (r.n, r.h) {
                donors.push(HBondDonor {
                    n: nn,
                    h,
                    residue: ri,
                });
            }
            if let (Some(o), Some(c)) = (r.o, r.c) {
                acceptors.push(HBondAcceptor { o, c, residue: ri });
            }
        }

        // Rotatable torsions.
        let mut rotatable = Vec::new();
        let add_torsion =
            |kind: TorsionKind, quad: [usize; 4], rotatable: &mut Vec<RotatableTorsion>| {
                let (b, c) = (quad[1], quad[2]);
                if let Some(c_side) = side_of_bond(&adjacency, b, c) {
                    let (moving, sign) = if c_side.len() * 2 <= na {
                        (c_side, 1.0)
                    } else {
                        let mut in_c = vec![false; na];
                        for &x in &c_side {
                            in_c[x] = true;
                        }
                        ((0..na).filter(|&x| !in_c[x]).collect(), -1.0)
                    };
                    rotatable.push(RotatableTorsion {
                        kind,
                        atoms: quad,
                        moving,
                        sign,
                    });
                }
            };
        let find = |ri: usize, name: &str| -> Option<usize> {
            let r: &ResidueInfo = &residues[ri];
            r.atom_range().find(|&i| atoms[i].name == name)
        };
        for ri in 0..residues.len() {
            let r = &residues[ri];
            if r.kind != ResidueKind::Amino {
                continue;
            }
            let t = r.template.expect("amino template");
            let (nn, ca, c) = (r.n.unwrap(), r.ca.unwrap(), r.c.unwrap());
            let prev_c = residues[ri - 1].c.unwrap();
            let next_n = residues[ri + 1].n.unwrap();
            if t.fixed_phi.is_none() {
                add_torsion(TorsionKind::Phi(ri), [prev_c, nn, ca, c], &mut rotatable);
            }
            add_torsion(TorsionKind::Psi(ri), [nn, ca, c, next_n], &mut rotatable);
            for k in 0..t.n_chi {
                if let Some(sa) = t
                    .side_chain
                    .iter()
                    .find(|a| a.torsion == Torsion::Chi(k, 0.0))
                {
                    let q = [
                        find(ri, sa.refs[0]).unwrap(),
                        find(ri, sa.refs[1]).unwrap(),
                        find(ri, sa.refs[2]).unwrap(),
                        find(ri, sa.name).unwrap(),
                    ];
                    add_torsion(TorsionKind::Chi(ri, k), q, &mut rotatable);
                }
            }
        }

        Topology {
            atoms,
            residues,
            bonds,
            angles,
            propers,
            impropers,
            pairs14,
            excluded,
            adjacency,
            rotatable,
            donors,
            acceptors,
            reference_geometry,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::bond_angle;

    #[test]
    fn fasta_parsing() {
        let s = parse_fasta(">sp|test\nACDEF GHIKL\nMNPQRSTVWY*\n").unwrap();
        assert_eq!(s, "ACDEFGHIKLMNPQRSTVWY");
        assert!(parse_fasta("ACXZ").is_err());
        assert_eq!(parse_sequence("ace-AAA-nme").unwrap().len(), 3);
    }

    #[test]
    fn ala_tripeptide_counts() {
        let p = Peptide::build("AAA", &Conformation::Extended).unwrap();
        // ACE(3) + 3×Ala(6) + NME(3)
        assert_eq!(p.topology.n_atoms(), 24);
        assert_eq!(p.topology.residues.len(), 5);
        assert_eq!(p.topology.bonds.len(), 23); // acyclic: atoms − 1
        assert_eq!(p.topology.donors.len(), 4);
        assert_eq!(p.topology.acceptors.len(), 4);
    }

    #[test]
    fn idealize_restores_covalent_geometry_and_keeps_torsions() {
        let seq = "ACDEFGHIKLMNPQRSTVWY";
        let ideal = Peptide::build(seq, &Conformation::AlphaHelix).unwrap();
        let t = &ideal.topology;
        // Idempotent on an ideal structure.
        let same = Peptide::idealize(t, &ideal.positions).unwrap();
        let dev = same
            .iter()
            .zip(&ideal.positions)
            .map(|(a, b)| a.distance(*b))
            .fold(0.0, f64::max);
        assert!(dev < 1e-8, "idempotence {dev}");
        // Deterministic ±0.1 Å perturbation of every atom (distorts bonds, angles and torsions).
        let mut state = 12345u64;
        let mut rnd = || {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((state >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.2
        };
        let distorted: Vec<Vec3> = ideal
            .positions
            .iter()
            .map(|p| *p + Vec3::new(rnd(), rnd(), rnd()))
            .collect();
        let fixed = Peptide::idealize(t, &distorted).unwrap();
        for rt in &t.rotatable {
            let want = rt.value(&distorted);
            let got = rt.value(&fixed);
            let d = (got - want + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU)
                - std::f64::consts::PI;
            assert!(d.abs() < 1e-9, "torsion {:?}: {d}", rt.kind);
        }
        for &[i, j] in &t.bonds {
            let (a, b) = (
                fixed[i].distance(fixed[j]),
                ideal.positions[i].distance(ideal.positions[j]),
            );
            assert!((a - b).abs() < 1e-9, "bond {i}-{j}: {a} vs {b}");
        }
        for &[i, j, k] in &t.angles {
            let a = bond_angle(fixed[i], fixed[j], fixed[k]);
            let b = bond_angle(ideal.positions[i], ideal.positions[j], ideal.positions[k]);
            assert!((a - b).abs() < 1e-9, "angle {i}-{j}-{k}");
        }
    }

    #[test]
    fn backbone_dihedrals_are_reproduced() {
        let p = Peptide::build("AGSA", &Conformation::AlphaHelix).unwrap();
        let t = &p.topology;
        for rt in &t.rotatable {
            let v = rt.value(&p.positions).to_degrees();
            match rt.kind {
                TorsionKind::Phi(_) => assert!((v + 57.0).abs() < 1e-6, "phi {v}"),
                TorsionKind::Psi(_) => assert!((v + 47.0).abs() < 1e-6, "psi {v}"),
                _ => {}
            }
        }
    }

    #[test]
    fn residues_are_l_chiral() {
        // (N−Cα)·[(C−Cα)×(Cβ−Cα)] > 0 for L-amino acids (CORN rule).
        let p = Peptide::build("ACDEFHIKLMNPQRSTVWY", &Conformation::Extended).unwrap();
        let t = &p.topology;
        for (ri, r) in t.amino_residues() {
            let cb = t.find_atom(ri, "CB").unwrap();
            let ca = p.positions[r.ca.unwrap()];
            let v = (p.positions[r.n.unwrap()] - ca)
                .dot((p.positions[r.c.unwrap()] - ca).cross(p.positions[cb] - ca));
            assert!(v > 0.0, "{} is not L (signed volume {v})", r.name3);
        }
    }

    #[test]
    fn torsion_rotation_changes_only_target_dihedral() {
        let mut p = Peptide::build("AAAA", &Conformation::Extended).unwrap();
        let t = p.topology.clone();
        let before: Vec<f64> = t.rotatable.iter().map(|r| r.value(&p.positions)).collect();
        let k = 3;
        t.rotatable[k].rotate(&mut p.positions, 0.5);
        for (i, rt) in t.rotatable.iter().enumerate() {
            let d = crate::math::wrap_degrees((rt.value(&p.positions) - before[i]).to_degrees());
            let expect = if i == k { 0.5f64.to_degrees() } else { 0.0 };
            assert!((d - expect).abs() < 1e-8, "torsion {i}: {d}");
        }
        // Covalent geometry untouched.
        for &[a, b] in &t.bonds {
            let d0 = t.reference_geometry[a].distance(t.reference_geometry[b]);
            assert!((p.positions[a].distance(p.positions[b]) - d0).abs() < 1e-10);
        }
        for &[a, b, c] in &t.angles {
            let r = &t.reference_geometry;
            let th0 = bond_angle(r[a], r[b], r[c]);
            let th = bond_angle(p.positions[a], p.positions[b], p.positions[c]);
            assert!((th - th0).abs() < 1e-10);
        }
    }

    #[test]
    fn ring_closures_are_reasonable() {
        let p = Peptide::build("FYWHP", &Conformation::Extended).unwrap();
        let t = &p.topology;
        for &[a, b] in &t.bonds {
            let d = p.positions[a].distance(p.positions[b]);
            assert!(
                d > 0.9 && d < 1.65,
                "{}-{} bond {d}",
                t.atoms[a].name,
                t.atoms[b].name
            );
        }
    }
}
