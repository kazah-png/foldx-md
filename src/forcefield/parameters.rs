//! AMBER ff99SB-inspired parameter tables adapted to the polar-hydrogen / united-atom model.
//!
//! Units: Å, kcal/mol, amu, elementary charge, radians internally (degrees in tables).
//!
//! * **Bond / angle force constants** follow AMBER magnitudes (E = k(r − r₀)², E = k(θ − θ₀)²).
//!   Equilibrium values r₀/θ₀ are *not* tabulated separately: they are taken from the ideal
//!   Engh–Huber internal coordinates used by the NeRF builder (single source of truth).
//! * **Torsions** use the AMBER Fourier form (V_n/2)[1 + cos(nφ − γ)]; backbone φ/ψ use the
//!   ff99SB C–N–Cα–C / N–Cα–C–N Fourier series.
//! * **Lennard-Jones** parameters: AMBER for polar atoms, OPLS-UA for united-atom carbons and S.

use super::gb::GbParams;
use crate::chem::amino_acids::AtomType;
use crate::chem::polypeptide::Topology;

/// Coulomb constant 1/(4πε₀) in kcal·Å/(mol·e²).
pub const COULOMB_CONSTANT: f64 = 332.063_7;
/// Boltzmann constant in kcal/(mol·K).
pub const BOLTZMANN: f64 = 0.001_987_204_1;
/// Converts (kcal/mol/Å)/amu to Å/fs².
pub const ACCEL_CONVERSION: f64 = 4.184e-4;

/// Lennard-Jones σ (Å) and ε (kcal/mol).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LjParams {
    pub sigma: f64,
    pub epsilon: f64,
}

/// Lennard-Jones parameters per atom type.
pub fn lj_params(ty: AtomType) -> LjParams {
    let (sigma, epsilon) = match ty {
        AtomType::N | AtomType::N3 => (3.250, 0.170),
        AtomType::H => (1.069, 0.0157),
        AtomType::C => (3.400, 0.086),
        AtomType::CR1 => (3.750, 0.110),
        AtomType::CH1 => (3.800, 0.080),
        AtomType::CH2 => (3.905, 0.118),
        AtomType::CH3 => (3.905, 0.175),
        AtomType::O | AtomType::O2 => (2.960, 0.210),
        AtomType::OH => (3.066, 0.170),
        AtomType::S => (3.560, 0.250),
    };
    LjParams { sigma, epsilon }
}

/// Harmonic bond force constant k_b (kcal/mol/Å²) for E = k_b (r − r₀)².
pub fn bond_force_constant(a: AtomType, b: AtomType) -> f64 {
    use AtomType::*;
    let (x, y) = if (a as u8) <= (b as u8) {
        (a, b)
    } else {
        (b, a)
    };
    match (x, y) {
        (N, H) | (N3, H) => 434.0,
        (H, OH) => 553.0,
        (N, C) => 490.0,
        (N, CR1) => 488.0,
        (C, O) => 570.0,
        (C, O2) => 656.0,
        (C, OH) => 450.0,
        (C, C) | (C, CR1) | (CR1, CR1) => 469.0,
        (N, CH1) | (N, CH2) | (N, CH3) => 337.0,
        (N3, CH2) => 367.0,
        (C, CH1) | (C, CH2) | (C, CH3) => 317.0,
        (CH1, OH) | (CH2, OH) => 320.0,
        (CH2, S) | (CH3, S) => 237.0,
        _ if x.is_aliphatic_carbon() && y.is_aliphatic_carbon() => 310.0,
        _ => 300.0,
    }
}

/// Harmonic angle force constant k_θ (kcal/mol/rad²) for E = k_θ (θ − θ₀)².
pub fn angle_force_constant(a: AtomType, center: AtomType, c: AtomType) -> f64 {
    let n_h = (a == AtomType::H) as u8 + (c == AtomType::H) as u8;
    match n_h {
        2 => 35.0,
        1 => {
            if center.element() == crate::chem::Element::O {
                55.0
            } else {
                50.0
            }
        }
        _ => {
            if center.is_sp2() {
                70.0
            } else {
                63.0
            }
        }
    }
}

/// One Fourier term (V_n/2)[1 + cos(nφ − γ)].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FourierTerm {
    /// Barrier V_n/2 (kcal/mol).
    pub k: f64,
    /// Periodicity n.
    pub n: f64,
    /// Phase γ (radians).
    pub gamma: f64,
}

impl FourierTerm {
    pub fn new(k: f64, n: u32, gamma_deg: f64) -> Self {
        Self {
            k,
            n: n as f64,
            gamma: gamma_deg.to_radians(),
        }
    }
}

/// Fourier terms for the proper dihedral i–j–k–l (empty → no torsional potential).
pub fn proper_torsion_terms(top: &Topology, q: [usize; 4]) -> Vec<FourierTerm> {
    let at = |i: usize| &top.atoms[i];
    let [i, j, k, l] = q;
    let (tj, tk) = (at(j).ty, at(k).ty);
    let (ni, nj, nk, nl) = (at(i).name, at(j).name, at(k).name, at(l).name);
    let same_res = at(j).residue == at(k).residue;

    // Backbone φ: C(i−1)–N–Cα–C (either direction), ff99SB.
    let is_phi = |a: &str, b: &str, c: &str, d: &str| a == "C" && b == "N" && c == "CA" && d == "C";
    if (is_phi(ni, nj, nk, nl) || is_phi(nl, nk, nj, ni)) && same_res {
        return vec![
            FourierTerm::new(0.42, 3, 0.0),
            FourierTerm::new(0.27, 2, 0.0),
        ];
    }
    // Backbone ψ: N–Cα–C–N(i+1), ff99SB.
    let is_psi = |a: &str, b: &str, c: &str, d: &str| a == "N" && b == "CA" && c == "C" && d == "N";
    if (is_psi(ni, nj, nk, nl) || is_psi(nl, nk, nj, ni)) && same_res {
        return vec![
            FourierTerm::new(0.45, 1, 180.0),
            FourierTerm::new(1.58, 2, 180.0),
            FourierTerm::new(0.55, 3, 180.0),
        ];
    }
    // Other paths through the backbone N–Cα and Cα–C bonds carry no torsional term.
    let backbone_ca =
        (nj == "CA" || nk == "CA") && (nj == "N" || nk == "N" || nj == "C" || nk == "C");
    if backbone_ca && same_res {
        return Vec::new();
    }

    use AtomType::*;
    let central = |a: AtomType, b: AtomType| -> (AtomType, AtomType) {
        if (a as u8) <= (b as u8) {
            (a, b)
        } else {
            (b, a)
        }
    };
    match central(tj, tk) {
        // Amide / peptide / guanidinium / aromatic C–N: planar, 2-fold, 2.5 per path.
        (N, C) | (N, CR1) => vec![FourierTerm::new(2.5, 2, 180.0)],
        // Aromatic ring C–C bonds.
        (C, C) | (C, CR1) | (CR1, CR1) => vec![FourierTerm::new(3.625, 2, 180.0)],
        // Phenol C–O.
        (C, OH) => vec![FourierTerm::new(0.9, 2, 180.0)],
        // sp3–sp3 rotors.
        (a, b) if a.is_aliphatic_carbon() && b.is_aliphatic_carbon() => {
            vec![FourierTerm::new(0.156, 3, 0.0)]
        }
        (N3, b) if b.is_aliphatic_carbon() => vec![FourierTerm::new(0.156, 3, 0.0)],
        (a, OH) if a.is_aliphatic_carbon() => vec![FourierTerm::new(0.167, 3, 0.0)],
        (a, S) if a.is_aliphatic_carbon() => vec![FourierTerm::new(0.333, 3, 0.0)],
        _ => Vec::new(),
    }
}

/// Improper planarity barrier V/2 (kcal/mol, n = 2, γ = 180°) for a 3-coordinate centre.
pub fn improper_force_constant(top: &Topology, q: [usize; 4]) -> f64 {
    let center = &top.atoms[q[2]];
    let carbonyl = [q[0], q[1], q[3]]
        .iter()
        .any(|&x| matches!(top.atoms[x].ty, AtomType::O | AtomType::O2));
    match center.ty {
        AtomType::C if carbonyl => 10.5,
        AtomType::C => 1.1,
        AtomType::N => 1.0,
        _ => 0.0,
    }
}

/// Implicit-solvent dielectric model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Dielectric {
    /// ε(r) = ε.
    Constant(f64),
    /// ε(r) = s·r (s = 4 is the classic distance-dependent dielectric).
    DistanceDependent(f64),
}

/// Directional backbone hydrogen-bond potential (DREIDING 12-10 × cos⁴θ, smoothly switched).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HBondParams {
    /// Well depth D_hb (kcal/mol).
    pub depth: f64,
    /// Optimal donor–acceptor (N···O) distance R_hb (Å).
    pub r0: f64,
    /// Switching onset (Å).
    pub r_on: f64,
    /// Switching cut-off (Å).
    pub r_off: f64,
    /// Minimum residue separation |i − j| for an H-bond to count.
    pub min_separation: usize,
}

impl Default for HBondParams {
    fn default() -> Self {
        Self {
            depth: 2.5,
            r0: 2.9,
            r_on: 4.5,
            r_off: 5.5,
            min_separation: 3,
        }
    }
}

/// Global force-field settings.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ForceFieldSettings {
    /// Non-bonded cut-off (Å); LJ and Coulomb are shifted-force truncated here.
    pub cutoff: f64,
    /// Verlet neighbour-list skin (Å).
    pub skin: f64,
    pub dielectric: Dielectric,
    /// 1-4 Lennard-Jones scale (AMBER: 1/2).
    pub scale14_vdw: f64,
    /// 1-4 electrostatic scale (AMBER: 1/1.2).
    pub scale14_elec: f64,
    pub hbond: HBondParams,
    pub use_hbond: bool,
    /// Generalized Born (OBC2) implicit solvent; `None` uses the dielectric model alone.
    pub gb: Option<GbParams>,
    /// Allow deterministic multi-threaded kernels for large systems (see [`crate::parallel`]).
    pub parallel: bool,
}

impl Default for ForceFieldSettings {
    fn default() -> Self {
        Self {
            cutoff: 12.0,
            skin: 2.0,
            dielectric: Dielectric::DistanceDependent(4.0),
            scale14_vdw: 0.5,
            scale14_elec: 1.0 / 1.2,
            hbond: HBondParams::default(),
            use_hbond: true,
            gb: None,
            parallel: true,
        }
    }
}

/// Effectively infinite cut-off (Å) used with Generalized Born, whose solvation term is evaluated
/// over all pairs: truncating only the Coulomb part would leave unscreened GB interactions at
/// long range.
pub const NO_CUTOFF: f64 = 999.0;

impl ForceFieldSettings {
    /// Distance-dependent dielectric ε = 4r with a 12 Å shifted-force cut-off (default; fastest).
    pub fn distance_dependent() -> Self {
        Self::default()
    }

    /// Generalized Born OBC2 + ACE non-polar term, vacuum Coulomb (ε = 1), no cut-off.
    pub fn gb_obc() -> Self {
        Self {
            cutoff: NO_CUTOFF,
            skin: 2.0,
            dielectric: Dielectric::Constant(1.0),
            gb: Some(GbParams::default()),
            ..Self::default()
        }
    }
}

/// Intrinsic Generalized Born radius ρ (Å): mbondi2-style values; united-atom carbons are
/// enlarged to account for their implicit hydrogens, and amide/amine H (1.3 Å) are distinguished
/// from hydroxyl H (1.2 Å).
pub fn gb_radius(top: &Topology, atom: usize) -> f64 {
    match top.atoms[atom].ty {
        AtomType::N | AtomType::N3 => 1.55,
        AtomType::H => {
            let on_n = top.adjacency[atom]
                .iter()
                .any(|&j| top.atoms[j].ty.element() == crate::chem::Element::N);
            if on_n {
                1.3
            } else {
                1.2
            }
        }
        AtomType::C => 1.7,
        AtomType::CR1 => 1.8,
        AtomType::CH1 | AtomType::CH2 | AtomType::CH3 => 1.9,
        AtomType::O | AtomType::O2 | AtomType::OH => 1.5,
        AtomType::S => 1.8,
    }
}

/// HCT descreening scale factor by element (Hawkins, Cramer & Truhlar 1996).
pub fn gb_scale(ty: AtomType) -> f64 {
    use crate::chem::Element;
    match ty.element() {
        Element::H => 0.85,
        Element::C => 0.72,
        Element::N => 0.79,
        Element::O => 0.85,
        Element::S => 0.96,
    }
}
