//! File output: multi-model PDB trajectories and CSV telemetry.

pub mod pdb_writer;

pub use pdb_writer::{write_pdb, CsvMetricsWriter, MetricsRow, PdbTrajectoryWriter};
