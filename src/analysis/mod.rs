//! Structural analysis: Kabsch/quaternion RMSD, radius of gyration, Ramachandran and clash audits,
//! and WHAM/MBAR thermodynamics from replica-exchange samples.

pub mod ramachandran;
pub mod rmsd;
pub mod thermo;

pub use ramachandran::{
    classify, ramachandran, steric_clashes, summarize, RamaRegion, RamaSummary,
};
pub use rmsd::{kabsch_rmsd, radius_of_gyration, superpose, Superposition};
pub use thermo::{heat_capacity_peak, pooled, profile, ThermoPoint, Wham};
