//! Empirical all-atom (polar-hydrogen) force field:
//!
//! U = Σ k_b(r−r₀)² + Σ k_θ(θ−θ₀)² + Σ (V_n/2)[1+cos(nφ−γ)] + Σ_impr (V/2)[1+cos(2ξ−π)]
//!   + Σ_{i<j} { 4ε_ij[(σ_ij/r)¹² − (σ_ij/r)⁶] + q_i q_j / (4πε₀ ε_r(r) r) }   (shifted force, r_c)
//!   + 1-4 pairs scaled by 1/2 (LJ) and 1/1.2 (Coulomb)
//!   + U_hb (directional backbone hydrogen bonds)
//!   + ΔG_GB + ΔG_np (optional Generalized Born OBC2 implicit solvent)
//!
//! Every term returns exact analytical forces F = −∇U.

pub mod bonded;
pub mod gb;
pub mod hbond;
pub mod nonbonded;
pub mod parameters;

pub use gb::{GbParams, GeneralizedBorn};
pub use nonbonded::NeighborList;
pub use parameters::{Dielectric, ForceFieldSettings, FourierTerm, HBondParams};

use crate::chem::polypeptide::{HBondAcceptor, HBondDonor, Topology};
use crate::math::{bond_angle, Vec3};

/// Neumaier-compensated summation: keeps the energy accurate to ~1 ulp of |U| regardless of the
/// number of terms, which is what makes 10⁻⁶ Å finite-difference gradient checks meaningful.
#[derive(Clone, Copy, Debug, Default)]
pub struct Accumulator {
    sum: f64,
    comp: f64,
}

impl Accumulator {
    #[inline]
    pub fn add(&mut self, x: f64) {
        let t = self.sum + x;
        if self.sum.abs() >= x.abs() {
            self.comp += (self.sum - t) + x;
        } else {
            self.comp += (x - t) + self.sum;
        }
        self.sum = t;
    }

    #[inline]
    pub fn value(&self) -> f64 {
        self.sum + self.comp
    }
}

/// Decomposed potential energy (kcal/mol).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EnergyTerms {
    pub bond: f64,
    pub angle: f64,
    pub dihedral: f64,
    pub improper: f64,
    pub vdw: f64,
    pub elec: f64,
    pub vdw14: f64,
    pub elec14: f64,
    pub hbond: f64,
    /// Generalized Born polar solvation free energy (0 without GB).
    pub gb_polar: f64,
    /// ACE non-polar (surface) solvation free energy (0 without GB).
    pub gb_nonpolar: f64,
}

impl EnergyTerms {
    /// Total implicit-solvent (GB polar + non-polar) contribution.
    pub fn solvation(&self) -> f64 {
        self.gb_polar + self.gb_nonpolar
    }

    pub fn bonded(&self) -> f64 {
        let mut a = Accumulator::default();
        for x in [self.bond, self.angle, self.dihedral, self.improper] {
            a.add(x);
        }
        a.value()
    }

    pub fn nonbonded(&self) -> f64 {
        let mut a = Accumulator::default();
        for x in [
            self.vdw,
            self.elec,
            self.vdw14,
            self.elec14,
            self.hbond,
            self.gb_polar,
            self.gb_nonpolar,
        ] {
            a.add(x);
        }
        a.value()
    }

    /// Total potential energy.
    pub fn total(&self) -> f64 {
        let mut a = Accumulator::default();
        for x in [
            self.bond,
            self.angle,
            self.dihedral,
            self.improper,
            self.vdw,
            self.elec,
            self.vdw14,
            self.elec14,
            self.hbond,
            self.gb_polar,
            self.gb_nonpolar,
        ] {
            a.add(x);
        }
        a.value()
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BondTerm {
    pub i: usize,
    pub j: usize,
    pub k: f64,
    pub r0: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct AngleTerm {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub k_theta: f64,
    pub theta0: f64,
}

#[derive(Clone, Debug)]
pub struct TorsionTerm {
    pub atoms: [usize; 4],
    pub terms: Vec<FourierTerm>,
}

#[derive(Clone, Copy, Debug)]
pub struct Pair14 {
    pub i: usize,
    pub j: usize,
    pub sigma: f64,
    pub epsilon: f64,
    pub qq: f64,
    pub scale_vdw: f64,
    pub scale_elec: f64,
}

/// Fully parameterised force field for one topology.
#[derive(Clone, Debug)]
pub struct ForceField {
    pub settings: ForceFieldSettings,
    pub bonds: Vec<BondTerm>,
    pub angles: Vec<AngleTerm>,
    pub propers: Vec<TorsionTerm>,
    pub impropers: Vec<TorsionTerm>,
    pub pairs14: Vec<Pair14>,
    pub charges: Vec<f64>,
    /// Lennard-Jones type index of every atom.
    pub lj_type: Vec<usize>,
    pub n_lj_types: usize,
    /// Row-major `n_lj_types × n_lj_types` table of combined LJ coefficients.
    pub lj_table: Vec<nonbonded::LjPair>,
    pub masses: Vec<f64>,
    pub excluded: Vec<Vec<usize>>,
    pub donors: Vec<HBondDonor>,
    pub acceptors: Vec<HBondAcceptor>,
    /// Generalized Born implicit solvent (present when `settings.gb` is set).
    pub gb: Option<GeneralizedBorn>,
}

impl ForceField {
    /// Parameterise `top`. Equilibrium bond lengths / angles come from the topology's
    /// strain-free reference geometry.
    pub fn new(top: &Topology, settings: ForceFieldSettings) -> Self {
        let r = &top.reference_geometry;
        let ty = |i: usize| top.atoms[i].ty;
        let bonds = top
            .bonds
            .iter()
            .map(|&[i, j]| BondTerm {
                i,
                j,
                k: parameters::bond_force_constant(ty(i), ty(j)),
                r0: r[i].distance(r[j]),
            })
            .collect();
        let angles = top
            .angles
            .iter()
            .map(|&[i, j, k]| AngleTerm {
                i,
                j,
                k,
                k_theta: parameters::angle_force_constant(ty(i), ty(j), ty(k)),
                theta0: bond_angle(r[i], r[j], r[k]),
            })
            .collect();
        let propers = top
            .propers
            .iter()
            .filter_map(|&q| {
                let terms = parameters::proper_torsion_terms(top, q);
                (!terms.is_empty()).then_some(TorsionTerm { atoms: q, terms })
            })
            .collect();
        let impropers = top
            .impropers
            .iter()
            .filter_map(|&q| {
                let k = parameters::improper_force_constant(top, q);
                (k > 0.0).then(|| TorsionTerm {
                    atoms: q,
                    terms: vec![FourierTerm::new(k, 2, 180.0)],
                })
            })
            .collect();
        let lj: Vec<_> = top
            .atoms
            .iter()
            .map(|a| parameters::lj_params(a.ty))
            .collect();
        let charges: Vec<f64> = top.atoms.iter().map(|a| a.charge).collect();
        let pairs14 = top
            .pairs14
            .iter()
            .map(|&[i, j]| Pair14 {
                i,
                j,
                sigma: 0.5 * (lj[i].sigma + lj[j].sigma),
                epsilon: (lj[i].epsilon * lj[j].epsilon).sqrt(),
                qq: charges[i] * charges[j],
                scale_vdw: settings.scale14_vdw,
                scale_elec: settings.scale14_elec,
            })
            .collect();
        // Distinct atom types present → Lorentz–Berthelot combined pair table.
        let mut types: Vec<crate::chem::AtomType> = Vec::new();
        for a in &top.atoms {
            if !types.contains(&a.ty) {
                types.push(a.ty);
            }
        }
        let lj_type: Vec<usize> = top
            .atoms
            .iter()
            .map(|a| types.iter().position(|&t| t == a.ty).unwrap())
            .collect();
        let nt = types.len();
        let mut lj_table = vec![nonbonded::LjPair::default(); nt * nt];
        for (x, &ta) in types.iter().enumerate() {
            for (y, &tb) in types.iter().enumerate() {
                let (pa, pb) = (parameters::lj_params(ta), parameters::lj_params(tb));
                lj_table[x * nt + y] = nonbonded::LjPair::new(
                    0.5 * (pa.sigma + pb.sigma),
                    (pa.epsilon * pb.epsilon).sqrt(),
                    settings.cutoff,
                );
            }
        }
        let gb = settings.gb.map(|p| {
            let mut gb = GeneralizedBorn::new(
                p,
                charges.clone(),
                (0..top.n_atoms())
                    .map(|i| parameters::gb_radius(top, i))
                    .collect(),
                top.atoms
                    .iter()
                    .map(|a| parameters::gb_scale(a.ty))
                    .collect(),
            );
            gb.parallel = settings.parallel;
            gb
        });
        Self {
            settings,
            bonds,
            angles,
            propers,
            impropers,
            pairs14,
            gb,
            lj_type,
            n_lj_types: nt,
            lj_table,
            charges,
            masses: top.masses(),
            excluded: top.excluded.clone(),
            donors: top.donors.clone(),
            acceptors: top.acceptors.clone(),
        }
    }

    pub fn n_atoms(&self) -> usize {
        self.masses.len()
    }

    /// A neighbour list configured with this force field's cut-off and skin.
    pub fn neighbor_list(&self) -> NeighborList {
        NeighborList::new(self.settings.cutoff, self.settings.skin)
    }

    /// Compute the potential energy terms and overwrite `forces` with F = −∇U.
    pub fn compute(&self, pos: &[Vec3], nl: &mut NeighborList, forces: &mut [Vec3]) -> EnergyTerms {
        debug_assert_eq!(pos.len(), self.n_atoms());
        forces.iter_mut().for_each(|f| *f = Vec3::ZERO);
        let mut e = EnergyTerms::default();
        bonded::compute_bonded(self, pos, forces, &mut e);
        nonbonded::compute_nonbonded(self, pos, nl, forces, &mut e);
        nonbonded::compute_pairs14(self, pos, forces, &mut e);
        hbond::compute_hbonds(self, pos, forces, &mut e);
        if let Some(gb) = &self.gb {
            let (polar, nonpolar) = gb.compute(pos, forces);
            e.gb_polar = polar;
            e.gb_nonpolar = nonpolar;
        }
        e
    }

    /// Effective Born radii of the current conformation (`None` without GB).
    pub fn born_radii(&self, pos: &[Vec3]) -> Option<Vec<f64>> {
        self.gb.as_ref().map(|gb| gb.born_radii(pos).0)
    }

    /// Energy only (allocates a scratch force buffer; see [`energy_into`](Self::energy_into)).
    pub fn energy(&self, pos: &[Vec3], nl: &mut NeighborList) -> EnergyTerms {
        let mut f = vec![Vec3::ZERO; pos.len()];
        self.energy_into(pos, nl, &mut f)
    }

    /// Energy only, bit-identical to [`compute`](Self::compute). The cheap terms still write
    /// their forces into `scratch`, which holds garbage afterwards. The Generalized Born
    /// chain-rule pass, the dominant force cost with GB, is skipped entirely.
    pub fn energy_into(
        &self,
        pos: &[Vec3],
        nl: &mut NeighborList,
        scratch: &mut [Vec3],
    ) -> EnergyTerms {
        debug_assert_eq!(pos.len(), self.n_atoms());
        scratch.iter_mut().for_each(|f| *f = Vec3::ZERO);
        let mut e = EnergyTerms::default();
        bonded::compute_bonded(self, pos, scratch, &mut e);
        nonbonded::compute_nonbonded(self, pos, nl, scratch, &mut e);
        nonbonded::compute_pairs14(self, pos, scratch, &mut e);
        hbond::compute_hbonds(self, pos, scratch, &mut e);
        if let Some(gb) = &self.gb {
            let (polar, nonpolar) = gb.energy(pos);
            e.gb_polar = polar;
            e.gb_nonpolar = nonpolar;
        }
        e
    }
}

/// Largest per-atom force magnitude.
pub fn max_force(forces: &[Vec3]) -> f64 {
    forces.iter().map(|f| f.norm()).fold(0.0, f64::max)
}

/// Root-mean-square per-atom force magnitude.
pub fn rms_force(forces: &[Vec3]) -> f64 {
    if forces.is_empty() {
        return 0.0;
    }
    (forces.iter().map(|f| f.norm2()).sum::<f64>() / forces.len() as f64).sqrt()
}
