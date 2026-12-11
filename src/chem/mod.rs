//! Chemistry layer: residue templates, polypeptide construction / topology and DSSP.

pub mod amino_acids;
pub mod polypeptide;
pub mod secondary;

pub use amino_acids::{AminoAcid, AtomType, Element};
pub use polypeptide::{
    parse_fasta, parse_sequence, BackboneDihedrals, Conformation, Peptide, ResidueKind, Topology,
    TorsionKind,
};
pub use secondary::{assign_secondary_structure, SecondaryStructure};
