//! File I/O: multi-model PDB trajectories (read & write) and CSV telemetry.

pub mod pdb_reader;
pub mod pdb_writer;

pub use pdb_reader::{
    coordinates_for_topology, parse_pdb, read_pdb_file, sequence_from_model, PdbModel,
};
pub use pdb_writer::{write_pdb, CsvMetricsWriter, MetricsRow, PdbTrajectoryWriter};
