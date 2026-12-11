//! Standard 20 L-amino-acid residue templates in a **polar-hydrogen (united-atom)** representation.
//!
//! Heavy atoms are explicit; hydrogens bonded to N/O (the ones that donate hydrogen bonds) are
//! explicit; aliphatic/aromatic C–H hydrogens are folded into united-atom carbon types
//! (CH1/CH2/CH3/CR1), as in CHARMM19 / OPLS-UA. Partial charges follow the CHARMM19 polar-hydrogen
//! charge set (every residue is neutral except Asp/Glu = −1 and Lys/Arg = +1).
//!
//! Side chains are described as Z-matrices: every atom is placed by NeRF from three reference
//! atoms (by name, within the residue) with a bond length (Å), bond angle (deg) and a dihedral
//! that is either fixed or tied to a side-chain χ angle plus an offset. The *third* reference
//! atom is the covalent parent of the new atom; ring-closure bonds are listed separately.

/// Chemical element.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Element {
    H,
    C,
    N,
    O,
    S,
}

impl Element {
    pub fn symbol(self) -> &'static str {
        match self {
            Element::H => "H",
            Element::C => "C",
            Element::N => "N",
            Element::O => "O",
            Element::S => "S",
        }
    }
}

/// Force-field atom type (polar-hydrogen / united-atom model).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum AtomType {
    /// sp2 nitrogen (backbone amide, side-chain amide, guanidinium, aromatic ring N).
    N,
    /// sp3 ammonium nitrogen (Lys NZ).
    N3,
    /// Polar hydrogen bonded to N or O.
    H,
    /// sp2 carbon without hydrogens (carbonyl, carboxylate, aromatic quaternary, guanidinium).
    C,
    /// United-atom aromatic CH.
    CR1,
    /// United-atom aliphatic CH.
    CH1,
    /// United-atom aliphatic CH2.
    CH2,
    /// United-atom aliphatic CH3.
    CH3,
    /// Carbonyl oxygen.
    O,
    /// Carboxylate oxygen.
    O2,
    /// Hydroxyl oxygen.
    OH,
    /// Sulfur (Cys SG, Met SD).
    S,
}

impl AtomType {
    pub fn element(self) -> Element {
        match self {
            AtomType::N | AtomType::N3 => Element::N,
            AtomType::H => Element::H,
            AtomType::C | AtomType::CR1 | AtomType::CH1 | AtomType::CH2 | AtomType::CH3 => {
                Element::C
            }
            AtomType::O | AtomType::O2 | AtomType::OH => Element::O,
            AtomType::S => Element::S,
        }
    }

    /// Atomic mass in amu (united atoms carry the mass of their implicit hydrogens).
    pub fn mass(self) -> f64 {
        match self {
            AtomType::N | AtomType::N3 => 14.007,
            AtomType::H => 1.008,
            AtomType::C => 12.011,
            AtomType::CR1 | AtomType::CH1 => 13.019,
            AtomType::CH2 => 14.027,
            AtomType::CH3 => 15.035,
            AtomType::O | AtomType::O2 | AtomType::OH => 15.999,
            AtomType::S => 32.06,
        }
    }

    /// Trigonal-planar centre (eligible for improper planarity restraints when 3-coordinate).
    pub fn is_planar_center(self) -> bool {
        matches!(self, AtomType::C | AtomType::N)
    }

    /// sp2-hybridised atom (for torsion parameter assignment).
    pub fn is_sp2(self) -> bool {
        matches!(self, AtomType::C | AtomType::CR1 | AtomType::N)
    }

    /// Aliphatic united-atom carbon.
    pub fn is_aliphatic_carbon(self) -> bool {
        matches!(self, AtomType::CH1 | AtomType::CH2 | AtomType::CH3)
    }

    /// Hard-sphere van der Waals radius (Å) used by the steric clash auditor.
    pub fn vdw_radius(self) -> f64 {
        match self {
            AtomType::N | AtomType::N3 => 1.55,
            AtomType::H => 1.00,
            AtomType::C => 1.70,
            AtomType::CR1 => 1.80,
            AtomType::CH1 | AtomType::CH2 | AtomType::CH3 => 1.90,
            AtomType::O | AtomType::O2 | AtomType::OH => 1.52,
            AtomType::S => 1.80,
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            AtomType::N => "N",
            AtomType::N3 => "N3",
            AtomType::H => "H",
            AtomType::C => "C",
            AtomType::CR1 => "CR1",
            AtomType::CH1 => "CH1",
            AtomType::CH2 => "CH2",
            AtomType::CH3 => "CH3",
            AtomType::O => "O",
            AtomType::O2 => "O2",
            AtomType::OH => "OH",
            AtomType::S => "S",
        }
    }
}

/// Dihedral specification of a side-chain Z-matrix entry (degrees).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Torsion {
    /// Fixed dihedral value.
    Fixed(f64),
    /// χ angle `index` (0-based) plus an offset.
    Chi(usize, f64),
}

/// One side-chain atom of a residue template.
#[derive(Clone, Copy, Debug)]
pub struct SideChainAtom {
    pub name: &'static str,
    pub ty: AtomType,
    pub charge: f64,
    /// NeRF reference atoms (A, B, C); C is the covalent parent.
    pub refs: [&'static str; 3],
    pub bond: f64,
    pub angle: f64,
    pub torsion: Torsion,
}

/// Residue template of a canonical L-amino acid.
#[derive(Debug)]
pub struct AminoAcid {
    pub code: char,
    pub name3: &'static str,
    pub name: &'static str,
    /// Type of the Cα united atom (CH1, or CH2 for glycine).
    pub ca_type: AtomType,
    pub n_charge: f64,
    pub ca_charge: f64,
    /// False for proline (imino acid, no amide hydrogen).
    pub has_amide_h: bool,
    pub side_chain: &'static [SideChainAtom],
    /// Additional covalent bonds closing rings (Pro, Phe, Tyr, Trp, His).
    pub ring_closures: &'static [(&'static str, &'static str)],
    /// Number of χ angles referenced by the Z-matrix.
    pub n_chi: usize,
    /// Rotamer library (χ sets in degrees); entry 0 is the default build rotamer.
    pub rotamers: &'static [&'static [f64]],
    /// Proline-type residues have a fixed φ (ring); value used by the builder.
    pub fixed_phi: Option<f64>,
}

impl AminoAcid {
    /// Default χ angles (first rotamer).
    pub fn default_chis(&self) -> Vec<f64> {
        self.rotamers
            .first()
            .map(|r| r.to_vec())
            .unwrap_or_default()
    }

    /// Net formal charge of the residue (sum of partial charges, rounded).
    pub fn net_charge(&self) -> f64 {
        let bb = self.n_charge + self.ca_charge + 0.55 - 0.55
            + if self.has_amide_h { 0.25 } else { 0.0 };
        let sc: f64 = self.side_chain.iter().map(|a| a.charge).sum();
        ((bb + sc) * 1000.0).round() / 1000.0
    }
}

/// Backbone partial charges (CHARMM19 polar-hydrogen set).
pub mod backbone_charges {
    pub const N: f64 = -0.35;
    pub const H: f64 = 0.25;
    pub const CA: f64 = 0.10;
    pub const C: f64 = 0.55;
    pub const O: f64 = -0.55;
    pub const N_PRO: f64 = -0.20;
}

use AtomType::*;
use Torsion::{Chi, Fixed};

const fn sc(
    name: &'static str,
    ty: AtomType,
    charge: f64,
    refs: [&'static str; 3],
    bond: f64,
    angle: f64,
    torsion: Torsion,
) -> SideChainAtom {
    SideChainAtom {
        name,
        ty,
        charge,
        refs,
        bond,
        angle,
        torsion,
    }
}

/// Cβ placement shared by all non-glycine residues: bond Cα–Cβ, angle C–Cα–Cβ and the
/// N–C–Cα–Cβ dihedral that produces L-chirality.
const fn cb(ty: AtomType, charge: f64) -> SideChainAtom {
    sc(
        "CB",
        ty,
        charge,
        ["N", "C", "CA"],
        1.530,
        110.1,
        Fixed(122.6),
    )
}

const NBC: [&str; 3] = ["N", "CA", "CB"];
const ABG: [&str; 3] = ["CA", "CB", "CG"];

static ALA_SC: [SideChainAtom; 1] = [cb(CH3, 0.0)];

static ARG_SC: [SideChainAtom; 12] = [
    cb(CH2, 0.0),
    sc("CG", CH2, 0.0, NBC, 1.520, 114.1, Chi(0, 0.0)),
    sc("CD", CH2, 0.10, ABG, 1.520, 111.5, Chi(1, 0.0)),
    sc(
        "NE",
        N,
        -0.40,
        ["CB", "CG", "CD"],
        1.460,
        112.0,
        Chi(2, 0.0),
    ),
    sc("CZ", C, 0.50, ["CG", "CD", "NE"], 1.330, 124.5, Chi(3, 0.0)),
    sc(
        "HE",
        H,
        0.30,
        ["CG", "CD", "NE"],
        1.010,
        117.5,
        Chi(3, 180.0),
    ),
    sc(
        "NH1",
        N,
        -0.45,
        ["CD", "NE", "CZ"],
        1.330,
        120.0,
        Fixed(0.0),
    ),
    sc(
        "NH2",
        N,
        -0.45,
        ["CD", "NE", "CZ"],
        1.330,
        120.0,
        Fixed(180.0),
    ),
    sc(
        "HH11",
        H,
        0.35,
        ["NE", "CZ", "NH1"],
        1.010,
        120.0,
        Fixed(0.0),
    ),
    sc(
        "HH12",
        H,
        0.35,
        ["NE", "CZ", "NH1"],
        1.010,
        120.0,
        Fixed(180.0),
    ),
    sc(
        "HH21",
        H,
        0.35,
        ["NE", "CZ", "NH2"],
        1.010,
        120.0,
        Fixed(0.0),
    ),
    sc(
        "HH22",
        H,
        0.35,
        ["NE", "CZ", "NH2"],
        1.010,
        120.0,
        Fixed(180.0),
    ),
];

static ASN_SC: [SideChainAtom; 6] = [
    cb(CH2, 0.0),
    sc("CG", C, 0.55, NBC, 1.520, 112.6, Chi(0, 0.0)),
    sc("OD1", O, -0.55, ABG, 1.231, 120.8, Chi(1, 0.0)),
    sc("ND2", N, -0.60, ABG, 1.328, 116.4, Chi(1, 180.0)),
    sc(
        "HD21",
        H,
        0.30,
        ["CB", "CG", "ND2"],
        1.010,
        120.0,
        Fixed(0.0),
    ),
    sc(
        "HD22",
        H,
        0.30,
        ["CB", "CG", "ND2"],
        1.010,
        120.0,
        Fixed(180.0),
    ),
];

static ASP_SC: [SideChainAtom; 4] = [
    cb(CH2, -0.16),
    sc("CG", C, 0.36, NBC, 1.520, 112.6, Chi(0, 0.0)),
    sc("OD1", O2, -0.60, ABG, 1.250, 118.4, Chi(1, 0.0)),
    sc("OD2", O2, -0.60, ABG, 1.250, 118.4, Chi(1, 180.0)),
];

static CYS_SC: [SideChainAtom; 2] = [
    cb(CH2, 0.19),
    sc("SG", S, -0.19, NBC, 1.808, 113.8, Chi(0, 0.0)),
];

static GLN_SC: [SideChainAtom; 7] = [
    cb(CH2, 0.0),
    sc("CG", CH2, 0.0, NBC, 1.520, 114.1, Chi(0, 0.0)),
    sc("CD", C, 0.55, ABG, 1.516, 112.6, Chi(1, 0.0)),
    sc(
        "OE1",
        O,
        -0.55,
        ["CB", "CG", "CD"],
        1.231,
        120.8,
        Chi(2, 0.0),
    ),
    sc(
        "NE2",
        N,
        -0.60,
        ["CB", "CG", "CD"],
        1.328,
        116.4,
        Chi(2, 180.0),
    ),
    sc(
        "HE21",
        H,
        0.30,
        ["CG", "CD", "NE2"],
        1.010,
        120.0,
        Fixed(0.0),
    ),
    sc(
        "HE22",
        H,
        0.30,
        ["CG", "CD", "NE2"],
        1.010,
        120.0,
        Fixed(180.0),
    ),
];

static GLU_SC: [SideChainAtom; 5] = [
    cb(CH2, 0.0),
    sc("CG", CH2, -0.16, NBC, 1.520, 114.1, Chi(0, 0.0)),
    sc("CD", C, 0.36, ABG, 1.520, 112.6, Chi(1, 0.0)),
    sc(
        "OE1",
        O2,
        -0.60,
        ["CB", "CG", "CD"],
        1.250,
        118.4,
        Chi(2, 0.0),
    ),
    sc(
        "OE2",
        O2,
        -0.60,
        ["CB", "CG", "CD"],
        1.250,
        118.4,
        Chi(2, 180.0),
    ),
];

static HIS_SC: [SideChainAtom; 7] = [
    cb(CH2, 0.0),
    sc("CG", C, 0.10, NBC, 1.497, 113.7, Chi(0, 0.0)),
    sc("ND1", N, -0.40, ABG, 1.378, 122.7, Chi(1, 0.0)),
    sc("CD2", CR1, 0.10, ABG, 1.356, 131.0, Chi(1, 180.0)),
    sc(
        "CE1",
        CR1,
        0.30,
        ["CB", "CG", "ND1"],
        1.321,
        109.0,
        Fixed(180.0),
    ),
    sc(
        "NE2",
        N,
        -0.40,
        ["CB", "CG", "CD2"],
        1.374,
        107.0,
        Fixed(180.0),
    ),
    sc(
        "HD1",
        H,
        0.30,
        ["CB", "CG", "ND1"],
        1.010,
        125.5,
        Fixed(0.0),
    ),
];

static ILE_SC: [SideChainAtom; 4] = [
    cb(CH1, 0.0),
    sc("CG1", CH2, 0.0, NBC, 1.530, 110.4, Chi(0, 0.0)),
    sc("CG2", CH3, 0.0, NBC, 1.530, 110.5, Chi(0, -120.0)),
    sc(
        "CD1",
        CH3,
        0.0,
        ["CA", "CB", "CG1"],
        1.520,
        113.9,
        Chi(1, 0.0),
    ),
];

static LEU_SC: [SideChainAtom; 4] = [
    cb(CH2, 0.0),
    sc("CG", CH1, 0.0, NBC, 1.530, 116.3, Chi(0, 0.0)),
    sc("CD1", CH3, 0.0, ABG, 1.521, 110.7, Chi(1, 0.0)),
    sc("CD2", CH3, 0.0, ABG, 1.521, 110.7, Chi(1, -120.0)),
];

static LYS_SC: [SideChainAtom; 8] = [
    cb(CH2, 0.0),
    sc("CG", CH2, 0.0, NBC, 1.520, 114.1, Chi(0, 0.0)),
    sc("CD", CH2, 0.0, ABG, 1.520, 111.3, Chi(1, 0.0)),
    sc(
        "CE",
        CH2,
        0.25,
        ["CB", "CG", "CD"],
        1.520,
        111.3,
        Chi(2, 0.0),
    ),
    sc(
        "NZ",
        N3,
        -0.30,
        ["CG", "CD", "CE"],
        1.489,
        111.9,
        Chi(3, 0.0),
    ),
    sc(
        "HZ1",
        H,
        0.35,
        ["CD", "CE", "NZ"],
        1.010,
        109.5,
        Fixed(180.0),
    ),
    sc(
        "HZ2",
        H,
        0.35,
        ["CD", "CE", "NZ"],
        1.010,
        109.5,
        Fixed(60.0),
    ),
    sc(
        "HZ3",
        H,
        0.35,
        ["CD", "CE", "NZ"],
        1.010,
        109.5,
        Fixed(-60.0),
    ),
];

static MET_SC: [SideChainAtom; 4] = [
    cb(CH2, 0.0),
    sc("CG", CH2, 0.06, NBC, 1.520, 114.1, Chi(0, 0.0)),
    sc("SD", S, -0.12, ABG, 1.810, 112.7, Chi(1, 0.0)),
    sc(
        "CE",
        CH3,
        0.06,
        ["CB", "CG", "SD"],
        1.790,
        100.6,
        Chi(2, 0.0),
    ),
];

static PHE_SC: [SideChainAtom; 7] = [
    cb(CH2, 0.0),
    sc("CG", C, 0.0, NBC, 1.502, 113.8, Chi(0, 0.0)),
    sc("CD1", CR1, 0.0, ABG, 1.389, 120.7, Chi(1, 0.0)),
    sc("CD2", CR1, 0.0, ABG, 1.389, 120.7, Chi(1, 180.0)),
    sc(
        "CE1",
        CR1,
        0.0,
        ["CB", "CG", "CD1"],
        1.389,
        120.7,
        Fixed(180.0),
    ),
    sc(
        "CE2",
        CR1,
        0.0,
        ["CB", "CG", "CD2"],
        1.389,
        120.7,
        Fixed(180.0),
    ),
    sc(
        "CZ",
        CR1,
        0.0,
        ["CG", "CD1", "CE1"],
        1.389,
        120.0,
        Fixed(0.0),
    ),
];

static PRO_SC: [SideChainAtom; 3] = [
    cb(CH2, 0.0),
    sc("CG", CH2, 0.0, NBC, 1.500, 102.5, Chi(0, 0.0)),
    sc("CD", CH2, 0.10, ABG, 1.510, 103.5, Chi(1, 0.0)),
];

static SER_SC: [SideChainAtom; 3] = [
    cb(CH2, 0.25),
    sc("OG", OH, -0.65, NBC, 1.417, 111.1, Chi(0, 0.0)),
    sc("HG", H, 0.40, ["CA", "CB", "OG"], 0.960, 109.5, Chi(1, 0.0)),
];

static THR_SC: [SideChainAtom; 4] = [
    cb(CH1, 0.25),
    sc("OG1", OH, -0.65, NBC, 1.433, 109.2, Chi(0, 0.0)),
    sc("CG2", CH3, 0.0, NBC, 1.521, 111.1, Chi(0, -120.0)),
    sc(
        "HG1",
        H,
        0.40,
        ["CA", "CB", "OG1"],
        0.960,
        109.5,
        Chi(1, 0.0),
    ),
];

static TRP_SC: [SideChainAtom; 11] = [
    cb(CH2, 0.0),
    sc("CG", C, -0.03, NBC, 1.498, 113.6, Chi(0, 0.0)),
    sc("CD1", CR1, 0.06, ABG, 1.365, 126.9, Chi(1, 0.0)),
    sc("CD2", C, 0.10, ABG, 1.433, 126.6, Chi(1, 180.0)),
    sc(
        "NE1",
        N,
        -0.36,
        ["CB", "CG", "CD1"],
        1.374,
        110.2,
        Fixed(180.0),
    ),
    sc(
        "CE2",
        C,
        -0.04,
        ["CB", "CG", "CD2"],
        1.409,
        107.2,
        Fixed(180.0),
    ),
    sc(
        "CE3",
        CR1,
        -0.03,
        ["CB", "CG", "CD2"],
        1.398,
        133.9,
        Fixed(0.0),
    ),
    sc(
        "CZ2",
        CR1,
        0.0,
        ["CG", "CD2", "CE2"],
        1.394,
        122.3,
        Fixed(180.0),
    ),
    sc(
        "CZ3",
        CR1,
        0.0,
        ["CG", "CD2", "CE3"],
        1.382,
        118.8,
        Fixed(180.0),
    ),
    sc(
        "CH2",
        CR1,
        0.0,
        ["CD2", "CE2", "CZ2"],
        1.368,
        117.5,
        Fixed(0.0),
    ),
    sc(
        "HE1",
        H,
        0.30,
        ["CG", "CD1", "NE1"],
        1.010,
        125.0,
        Fixed(180.0),
    ),
];

static TYR_SC: [SideChainAtom; 9] = [
    cb(CH2, 0.0),
    sc("CG", C, 0.0, NBC, 1.512, 113.8, Chi(0, 0.0)),
    sc("CD1", CR1, 0.0, ABG, 1.389, 120.8, Chi(1, 0.0)),
    sc("CD2", CR1, 0.0, ABG, 1.389, 120.8, Chi(1, 180.0)),
    sc(
        "CE1",
        CR1,
        0.0,
        ["CB", "CG", "CD1"],
        1.389,
        121.2,
        Fixed(180.0),
    ),
    sc(
        "CE2",
        CR1,
        0.0,
        ["CB", "CG", "CD2"],
        1.389,
        121.2,
        Fixed(180.0),
    ),
    sc(
        "CZ",
        C,
        0.25,
        ["CG", "CD1", "CE1"],
        1.378,
        119.6,
        Fixed(0.0),
    ),
    sc(
        "OH",
        OH,
        -0.65,
        ["CD1", "CE1", "CZ"],
        1.376,
        119.8,
        Fixed(180.0),
    ),
    sc("HH", H, 0.40, ["CE1", "CZ", "OH"], 0.960, 109.5, Fixed(0.0)),
];

static VAL_SC: [SideChainAtom; 3] = [
    cb(CH1, 0.0),
    sc("CG1", CH3, 0.0, NBC, 1.527, 110.7, Chi(0, 0.0)),
    sc("CG2", CH3, 0.0, NBC, 1.527, 110.4, Chi(0, -120.0)),
];

const fn aa(
    code: char,
    name3: &'static str,
    name: &'static str,
    side_chain: &'static [SideChainAtom],
    ring_closures: &'static [(&'static str, &'static str)],
    n_chi: usize,
    rotamers: &'static [&'static [f64]],
) -> AminoAcid {
    AminoAcid {
        code,
        name3,
        name,
        ca_type: CH1,
        n_charge: backbone_charges::N,
        ca_charge: backbone_charges::CA,
        has_amide_h: true,
        side_chain,
        ring_closures,
        n_chi,
        rotamers,
        fixed_phi: None,
    }
}

/// The 20 canonical L-amino acids (alphabetical by one-letter code).
pub static AMINO_ACIDS: [AminoAcid; 20] = [
    aa('A', "ALA", "Alanine", &ALA_SC, &[], 0, &[&[]]),
    aa(
        'C',
        "CYS",
        "Cysteine",
        &CYS_SC,
        &[],
        1,
        &[&[-65.0], &[-177.0], &[62.0]],
    ),
    aa(
        'D',
        "ASP",
        "Aspartate",
        &ASP_SC,
        &[],
        2,
        &[&[-70.0, -15.0], &[-177.0, 0.0], &[62.0, 10.0]],
    ),
    aa(
        'E',
        "GLU",
        "Glutamate",
        &GLU_SC,
        &[],
        3,
        &[
            &[-65.0, 180.0, -10.0],
            &[-177.0, 180.0, 0.0],
            &[-65.0, -65.0, -40.0],
        ],
    ),
    aa(
        'F',
        "PHE",
        "Phenylalanine",
        &PHE_SC,
        &[("CE2", "CZ")],
        2,
        &[&[-65.0, 95.0], &[-177.0, 80.0], &[62.0, 90.0]],
    ),
    AminoAcid {
        code: 'G',
        name3: "GLY",
        name: "Glycine",
        ca_type: CH2,
        n_charge: backbone_charges::N,
        ca_charge: backbone_charges::CA,
        has_amide_h: true,
        side_chain: &[],
        ring_closures: &[],
        n_chi: 0,
        rotamers: &[&[]],
        fixed_phi: None,
    },
    aa(
        'H',
        "HIS",
        "Histidine (Nδ1-H tautomer)",
        &HIS_SC,
        &[("CE1", "NE2")],
        2,
        &[&[-65.0, -70.0], &[-177.0, 80.0], &[62.0, -75.0]],
    ),
    aa(
        'I',
        "ILE",
        "Isoleucine",
        &ILE_SC,
        &[],
        2,
        &[
            &[-65.0, 170.0],
            &[-57.0, -60.0],
            &[62.0, 170.0],
            &[-177.0, 170.0],
        ],
    ),
    aa(
        'K',
        "LYS",
        "Lysine",
        &LYS_SC,
        &[],
        4,
        &[
            &[-65.0, 180.0, 180.0, 180.0],
            &[-177.0, 180.0, 180.0, 180.0],
            &[62.0, 180.0, 180.0, 180.0],
        ],
    ),
    aa(
        'L',
        "LEU",
        "Leucine",
        &LEU_SC,
        &[],
        2,
        &[
            &[-65.0, 175.0],
            &[-177.0, 65.0],
            &[-85.0, 65.0],
            &[62.0, 80.0],
        ],
    ),
    aa(
        'M',
        "MET",
        "Methionine",
        &MET_SC,
        &[],
        3,
        &[
            &[-65.0, 180.0, -70.0],
            &[-177.0, 180.0, 75.0],
            &[-65.0, -65.0, -70.0],
        ],
    ),
    aa(
        'N',
        "ASN",
        "Asparagine",
        &ASN_SC,
        &[],
        2,
        &[&[-65.0, -40.0], &[-177.0, 30.0], &[62.0, 0.0]],
    ),
    AminoAcid {
        code: 'P',
        name3: "PRO",
        name: "Proline",
        ca_type: CH1,
        n_charge: backbone_charges::N_PRO,
        ca_charge: backbone_charges::CA,
        has_amide_h: false,
        side_chain: &PRO_SC,
        ring_closures: &[("CD", "N")],
        n_chi: 2,
        // Cγ-endo / Cγ-exo puckers that close the N–Cδ bond at 1.48 Å with this ring geometry.
        rotamers: &[&[16.0, -31.0], &[-16.0, 31.0]],
        fixed_phi: Some(-65.0),
    },
    aa(
        'Q',
        "GLN",
        "Glutamine",
        &GLN_SC,
        &[],
        3,
        &[
            &[-65.0, 180.0, -25.0],
            &[-177.0, 180.0, 0.0],
            &[-65.0, -65.0, -40.0],
        ],
    ),
    aa(
        'R',
        "ARG",
        "Arginine",
        &ARG_SC,
        &[],
        4,
        &[
            &[-65.0, 180.0, 180.0, 180.0],
            &[-177.0, 180.0, 180.0, 180.0],
            &[62.0, 180.0, 180.0, 180.0],
        ],
    ),
    aa(
        'S',
        "SER",
        "Serine",
        &SER_SC,
        &[],
        2,
        &[&[65.0, 180.0], &[-65.0, 180.0], &[180.0, 180.0]],
    ),
    aa(
        'T',
        "THR",
        "Threonine",
        &THR_SC,
        &[],
        2,
        &[&[60.0, 180.0], &[-60.0, 180.0], &[180.0, 180.0]],
    ),
    aa(
        'V',
        "VAL",
        "Valine",
        &VAL_SC,
        &[],
        1,
        &[&[175.0], &[-60.0], &[63.0]],
    ),
    aa(
        'W',
        "TRP",
        "Tryptophan",
        &TRP_SC,
        &[("NE1", "CE2"), ("CZ3", "CH2")],
        2,
        &[&[-65.0, 95.0], &[-177.0, -105.0], &[62.0, -90.0]],
    ),
    aa(
        'Y',
        "TYR",
        "Tyrosine",
        &TYR_SC,
        &[("CE2", "CZ")],
        2,
        &[&[-65.0, 95.0], &[-177.0, 80.0], &[62.0, 90.0]],
    ),
];

/// Look up a residue template by one-letter code (case-insensitive).
pub fn by_code(code: char) -> Option<&'static AminoAcid> {
    let c = code.to_ascii_uppercase();
    AMINO_ACIDS.iter().find(|a| a.code == c)
}

/// Look up a residue template by three-letter name (case-insensitive).
pub fn by_name3(name: &str) -> Option<&'static AminoAcid> {
    let n = name.to_ascii_uppercase();
    AMINO_ACIDS.iter().find(|a| a.name3 == n)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn residue_net_charges_are_integral() {
        for a in AMINO_ACIDS.iter() {
            let q = a.net_charge();
            let expected = match a.code {
                'D' | 'E' => -1.0,
                'K' | 'R' => 1.0,
                _ => 0.0,
            };
            assert!((q - expected).abs() < 1e-9, "{} net charge {}", a.name3, q);
        }
    }

    #[test]
    fn zmatrix_references_are_defined_before_use() {
        for a in AMINO_ACIDS.iter() {
            let mut known: Vec<&str> = vec!["N", "CA", "C"];
            for atom in a.side_chain {
                for r in atom.refs {
                    assert!(
                        known.contains(&r),
                        "{}:{} references unknown {}",
                        a.name3,
                        atom.name,
                        r
                    );
                }
                if let Torsion::Chi(k, _) = atom.torsion {
                    assert!(k < a.n_chi, "{}:{} chi index", a.name3, atom.name);
                }
                known.push(atom.name);
            }
            for r in a.rotamers {
                assert_eq!(r.len(), a.n_chi, "{} rotamer length", a.name3);
            }
        }
    }
}
