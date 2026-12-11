//! Structural analysis: Kabsch/quaternion RMSD, radius of gyration, Ramachandran and clash audits.

pub mod ramachandran;
pub mod rmsd;

pub use ramachandran::{
    classify, ramachandran, steric_clashes, summarize, RamaRegion, RamaSummary,
};
pub use rmsd::{kabsch_rmsd, radius_of_gyration, superpose, Superposition};
