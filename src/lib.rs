//! # FOLDX-MD
//!
//! A self-contained all-atom (polar-hydrogen / united-atom) molecular dynamics and torsional
//! replica-exchange Monte Carlo protein-folding engine.
//!
//! * [`math`] — f64 vector algebra, dihedrals, NeRF internal-coordinate kinematics
//! * [`chem`] — amino-acid templates, peptide builder & topology, DSSP
//! * [`forcefield`] — bonded, Lennard-Jones, Coulomb (implicit solvent) and H-bond terms
//! * [`integrator`] — FIRE / L-BFGS minimisers, Velocity Verlet + RATTLE + Langevin, REMC
//! * [`analysis`] — Kabsch quaternion RMSD, radius of gyration, Ramachandran & clash audits
//! * [`io`] — multi-model PDB and CSV writers
//!
//! Units throughout: Å, fs, amu, kcal/mol, elementary charge, Kelvin.

// Index-based loops are the clearest notation for the numerical kernels in this crate, and a few
// physics routines legitimately take many scalar parameters.
#![allow(clippy::needless_range_loop, clippy::too_many_arguments)]

pub mod analysis;
pub mod chem;
pub mod forcefield;
pub mod integrator;
pub mod io;
pub mod math;
pub mod parallel;

use std::fmt;

/// Library error type.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FoldxError(pub String);

impl FoldxError {
    pub fn new(msg: impl Into<String>) -> Self {
        Self(msg.into())
    }
}

impl fmt::Display for FoldxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for FoldxError {}

impl From<std::io::Error> for FoldxError {
    fn from(e: std::io::Error) -> Self {
        Self(e.to_string())
    }
}

/// Convenience re-exports.
pub mod prelude {
    pub use crate::analysis::{kabsch_rmsd, radius_of_gyration, ramachandran, summarize};
    pub use crate::chem::{assign_secondary_structure, Conformation, Peptide, Topology};
    pub use crate::forcefield::{EnergyTerms, ForceField, ForceFieldSettings, NeighborList};
    pub use crate::integrator::{
        fire, lbfgs, replica_exchange, FireSettings, MdSettings, MdSimulation, RemcSettings,
    };
    pub use crate::io::{CsvMetricsWriter, PdbTrajectoryWriter};
    pub use crate::math::Vec3;
    pub use crate::FoldxError;
}
