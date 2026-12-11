# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] — 2026-12-11

### Added
- NeRF internal → Cartesian builder for ACE-capped and NME-capped peptides covering all 20 canonical L-amino acids
  (polar-hydrogen / united-atom templates, Engh–Huber geometry, rotamer library, FASTA parser).
- Automatic topology from the bond graph: angles, proper and improper dihedrals, 1-4 pairs, exclusions,
  H-bond donor/acceptor groups, and rigid-pivot torsion sets with ring detection.
- AMBER ff99SB-inspired force field:
  - harmonic bonds and angles
  - Fourier torsions and impropers
  - Lennard-Jones 12-6 and Coulomb with ε = 4r or constant ε, 12 Å shifted force, 1-4 scaling
  - DREIDING-type directional backbone hydrogen bond
  - exact analytical forces with compensated energy summation
- Cell-list-built Verlet neighbour lists with displacement-triggered rebuilds.
- FIRE, L-BFGS and steepest-descent minimisers.
- Velocity Verlet MD with RATTLE X–H constraints, a Langevin thermostat and Maxwell–Boltzmann initialisation.
- Torsional Monte Carlo (pivot, crankshaft and χ moves), simulated annealing, and multi-threaded replica exchange.
- Quaternion Kabsch RMSD, radius of gyration, DSSP, Ramachandran classification and a clash audit.
- Multi-model PDB trajectory writer with CONECT records, and a CSV telemetry writer.
- `foldx-md` CLI covering the full build → FIRE → REMC → L-BFGS → Langevin MD pipeline.
- Scientific test suite: force gradients vs finite differences, NVE energy drift, time reversibility,
  Kabsch SE(3) invariance, and de novo α-helix folding of ACE-A₁₂-NME.
- Documentation: `docs/FORCE_FIELD.md` and `docs/ALGORITHMS.md`; CI with fmt, clippy and release-mode tests.
