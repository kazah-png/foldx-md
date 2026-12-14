# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.3.0] — 2026-12-14

### Added
- **Deterministic parallel kernels** (`src/parallel.rs`):
  - scoped threads over a fixed number of chunks (16), with results reduced in chunk order, so output is bit-identical for any thread count
  - used for the non-bonded pair loop (above 120k pairs) and for both Generalized Born passes
  - the thread count comes from the `FOLDX_THREADS` environment variable; `ForceFieldSettings::parallel` turns parallelism on or off
  - GB speedup: 200 residues 211 → 42 ms per evaluation
- **Heating / equilibration** before production: `MdSimulation::equilibrate` ramps the Langevin target temperature, then holds it. CLI: `--equil N` (default 5000); CSV phase `equil`.
- **Side-chain packer** (`integrator::pack_side_chains`): greedy rotamer sweeps with χ1/χ2 offsets. Runs automatically on built structures. On trpzip2, clashes go from 134 to 9.
- **β-hairpin template**: `Conformation::BetaHairpin` (type I′ turn), CLI `--start hairpin`.
- Tests: parallel vs serial equivalence (GB and ε=4r); thermostat temperature control; hairpin geometry, H-bonds and stability.

### Changed
- The GB derivative cache is now kept per chunk, replacing the earlier n×n cache (O(n) memory).
- CLI stages renumbered: build → packing → FIRE → REMC → L-BFGS → equilibrate → MD.

### Known limitations
- The force field favours helices. For trpzip2 and GB1 41–56, the minimised helix lies 20–33 kcal/mol below the hairpin, so REMC does not fold hairpins de novo. Hairpins are kinetically stable in GB MD over 10–20 ps.

## [0.2.0] — 2026-12-11

### Added
- **Generalized Born implicit solvent (OBC2)**:
  - HCT pairwise descreening, mbondi2-style radii and the ACE non-polar surface term
  - exact analytical forces through the Born radii (two-pass chain rule with cached dH/dr)
  - enabled with `ForceFieldSettings::gb_obc()` or `--solvent gb`
  - new `EnergyTerms::gb_polar` / `gb_nonpolar` fields and matching CSV columns
- **PDB reader**: multi-model parsing, sequence inference from residue names (including HIS/CYS variants),
  and coordinate mapping onto a topology with atom-name aliases.
- **Restart from any frame**: `--pdb FILE [--model N]` (sequence inferred, or verified against `--seq`).
- Tests:
  - GB force gradients for all 20 residue types and for a charged peptide
  - analytical Born-ion limit and HCT derivative
  - solvation physics: ion solvation, Born-radius bounds, helix preference
  - NVE drift with GB, and PDB round-trip / restart energy.

### Changed
- The GB pairwise loop evaluates each distance once and both descreening directions together (2× faster).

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
