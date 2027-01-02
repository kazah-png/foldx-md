<p align="center">
  <img src="assets/icon.svg" width="112" alt="FOLDX-MD logo: an alpha-helix ribbon"/>
</p>

<h1 align="center">FOLDX-MD</h1>

<p align="center">
  <b>All-atom molecular dynamics & torsional replica-exchange Monte Carlo protein folding engine, written from scratch in Rust.</b>
</p>

<p align="center">
  <a href="https://github.com/kazah-png/foldx-md/actions/workflows/ci.yml"><img src="https://github.com/kazah-png/foldx-md/actions/workflows/ci.yml/badge.svg" alt="CI"/></a>
  <img src="https://img.shields.io/badge/rust-1.75%2B-orange?logo=rust" alt="Rust 1.75+"/>
  <img src="https://img.shields.io/badge/license-MIT-blue" alt="MIT"/>
</p>

<p align="center">
  <img src="docs/img/folding.svg" width="860" alt="Animation: Ace-Ala12-Nme folds from a fully extended chain into an alpha-helix during replica-exchange Monte Carlo, then fluctuates in Langevin MD at 300 K"/>
  <br/><sub>A real FOLDX-MD run, rendered frame by frame from the engine's own coordinates (seed 2024): build → FIRE → replica-exchange MC → L-BFGS → Langevin MD.</sub>
</p>

FOLDX-MD builds a complete three-dimensional polypeptide (ACE-capped, NME-capped) from a one-letter
sequence or FASTA file, parameterises it with an AMBER/CHARMM-style empirical force field in a
polar-hydrogen (united-atom) representation, removes clashes with FIRE, searches conformational space
with parallel-tempering Monte Carlo in dihedral space, refines with L-BFGS, propagates Newtonian /
Langevin dynamics with Velocity Verlet + RATTLE, and writes a multi-model PDB trajectory (PyMOL /
ChimeraX / VMD) plus a CSV of thermodynamic and structural telemetry.

No chemistry, physics or linear-algebra libraries are used — the only dependency is a seeded
ChaCha8 PRNG (`rand`, `rand_chacha`) for bit-reproducible trajectories.

```text
$ cargo run --release -- --seq AAAAAAAAAAAA --steps 20000 --out trajectory.pdb --metrics energy.csv

[1] build        E =      161.270 kcal/mol   Rg = 12.59 Å   DSSP ------------
[2] packing      E =      161.270 kcal/mol   (0 rotamer changes in 1 sweeps)
[3] FIRE         E =       70.913 kcal/mol   |F|max = 0.993  (140 steps, converged = true)
[4] REMC         E_best =    17.364 kcal/mol   8 replicas 280-450 K, 600000 moves in 5.18 s
[5] L-BFGS       E =       -3.076 kcal/mol   |F|max = 0.0440  (252 steps)   DSSP HHHHHHHHHHHT
[6] equilibrate  5000 steps: heat 50 → 300 K, hold <T> = 288.1 K  (0.20 s)
[7] Langevin MD  20000 steps × 1 fs = 20.0 ps at 300 K  (<T> = 305.9 K, 2071.4 ns/day, 202 nlist builds)
  Ramachandran : αR 12/12  β 0  PPII 0  αL 0  other 0   <φ,ψ>_αR = (-75.9°, -24.4°)
```

## Gallery

Every figure below is computed by the engine and drawn as plain SVG by
[`examples/figures.rs`](examples/figures.rs), with no plotting or chemistry crates. Regenerate all of them (≈ 25 s) with:

```bash
cargo run --release --example figures        # writes docs/img/*.svg
```

**Folding pipeline.** From an extended chain to a helix: a helical nucleus appears within about ten REMC
cycles and propagates to more than half the chain by cycle ~25. Each panel shows E, Rg, helix content and i→i+4 H-bonds.

<p align="center"><img src="docs/img/folding_stages.svg" width="100%" alt="Four panels: extended chain, REMC nucleation, refined helix, helix after 20 ps of MD, each with a DSSP strip"/></p>

**Replica-exchange trajectory.** Energy, Cα-RMSD to an ideal α-helix and the per-residue DSSP
assignment of the 280 K replica across 300 exchange cycles.

<p align="center"><img src="docs/img/remc_trace.svg" width="100%" alt="REMC energy, RMSD and DSSP heat map versus exchange cycle"/></p>

**Helix–coil thermodynamics.** Every replica's samples are reweighted with binless WHAM onto a
continuous temperature axis, with ±2σ block-averaging bands. The dashed curve shows a bias found and
fixed in this release. Torsional MC freezes bond angles, so starting from a FIRE-relaxed extended chain
(τ opened by 1.7°) lowers the melting midpoint by 160 K. REMC now starts from ideal covalent geometry.

<p align="center"><img src="docs/img/melting.svg" width="100%" alt="Helix fraction and heat capacity of Ala12 versus temperature from REMC and WHAM, with error bands and the biased curve"/></p>

<table>
<tr>
<td width="42%"><img src="docs/img/ramachandran.svg" alt="Ramachandran map: residues move from the extended corner to the alpha-R basin"/></td>
<td><img src="docs/img/hairpin.svg" alt="trpzip2 beta-hairpin with cross-strand hydrogen bonds and its RMSD and strand fraction during GB MD"/></td>
</tr>
<tr>
<td><sub><b>Ramachandran map.</b> All residues start at φ = ψ = 180° and end in the αR basin. The cloud shows the 20 ps MD ensemble at 300 K.</sub></td>
<td><sub><b>trpzip2 β-hairpin</b> (template + rotamer packing, GB OBC2). The hairpin keeps 6 cross-strand H-bonds and stays below 1.5 Å Cα-RMSD over 10 ps of MD. See <a href="#model-scope-and-limitations">limitations</a>: the hairpin does not fold de novo.</sub></td>
</tr>
</table>

## Physics

The total potential energy is

$$
U(\mathbf r)=\sum_{\text{bonds}}k_b\,(r-r_0)^2+\sum_{\text{angles}}k_\theta\,(\theta-\theta_0)^2
+\sum_{\text{dihedrals}}\frac{V_n}{2}\bigl[1+\cos(n\phi-\gamma)\bigr]
+\sum_{\text{impropers}}\frac{V}{2}\bigl[1+\cos(2\xi-\pi)\bigr]
$$

$$
+\sum_{i<j}\left(4\epsilon_{ij}\left[\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12}-\left(\frac{\sigma_{ij}}{r_{ij}}\right)^{6}\right]
+\frac{q_iq_j}{4\pi\varepsilon_0\,\varepsilon_r(r_{ij})\,r_{ij}}\right)+U_{\text{H-bond}}
$$

with Lorentz–Berthelot combination ($\sigma_{ij}=\tfrac12(\sigma_i+\sigma_j)$, $\epsilon_{ij}=\sqrt{\epsilon_i\epsilon_j}$),
the distance-dependent dielectric $\varepsilon_r(r)=4r$ as implicit solvent, shifted-force truncation at
$r_c=12$ Å,

$$
u_{\text{sf}}(r)=u(r)-u(r_c)-(r-r_c)\,u'(r_c),
$$

AMBER 1-4 scaling (½ for van der Waals, 1/1.2 for electrostatics), and a directional backbone hydrogen bond

$$
U_{\text{H-bond}}=\sum_{\text{N–H}\cdots\text{O=C}}D_{hb}\left[5\left(\frac{R_{hb}}{R}\right)^{12}-6\left(\frac{R_{hb}}{R}\right)^{10}\right]\cos^4\theta_{\text{NHO}}\;S(R).
$$

Every term has an exact analytical gradient $\mathbf F_i=-\nabla_{\mathbf r_i}U$; agreement with central finite
differences is verified to < 1.3 × 10⁻⁷ kcal mol⁻¹ Å⁻¹ for all 20 amino acids.

See [docs/FORCE_FIELD.md](docs/FORCE_FIELD.md) for the complete parameterisation, NeRF kinematics and
DSSP criteria, and [docs/ALGORITHMS.md](docs/ALGORITHMS.md) for neighbour lists, FIRE, L-BFGS, RATTLE,
Langevin dynamics, replica exchange and quaternion Kabsch alignment.

## Features

| Area | Implementation |
|---|---|
| Builder | NeRF internal → Cartesian; 20 canonical L-amino acids + ACE/NME caps; Engh–Huber geometry; rotamer library; FASTA parser; helix / strand / PPII / **2:2 β-hairpin** templates |
| Side-chain packing | Greedy iterative rotamer packer (library rotamers ± 20° in χ₁/χ₂) that untangles interpenetrating aromatic rings |
| Topology | Bonds, angles, propers, impropers, 1-4 pairs, exclusions, H-bond donors/acceptors and rigid-pivot torsion sets derived automatically from the bond graph |
| Force field | Harmonic bonds/angles, Fourier torsions (ff99SB φ/ψ), impropers, LJ 12-6, Coulomb with ε = 4r or constant ε, 12 Å shifted force, DREIDING-type H-bond |
| Implicit solvent | Distance-dependent dielectric ε = 4r (fast) or **Generalized Born OBC2 + ACE non-polar term** with exact two-pass Born-radius forces |
| Neighbour search | O(N) cell list → Verlet list with 2 Å skin, automatic displacement-triggered rebuilds; complete lists (GB) are never rebuilt needlessly |
| Parallelism | Deterministic multi-threaded non-bonded and GB kernels: a fixed number of chunks reduced in order, bit-identical on any machine; up to 5× faster GB for 300-residue proteins; no nested oversubscription inside replica threads |
| Minimisers | FIRE (clash removal), L-BFGS (two-loop, Armijo), steepest descent |
| Dynamics | Velocity Verlet, RATTLE on X–H bonds (2 fs), Langevin O-step thermostat, Maxwell–Boltzmann initialisation, heating/equilibration ramp before production |
| Sampling | Torsional pivot / crankshaft / χ moves, Metropolis, simulated annealing, multi-threaded parallel tempering from ideal covalent geometry; energy-only moves (1.5× faster with GB) |
| Thermodynamics | **Binless WHAM / MBAR** over all replicas: ⟨E⟩, C_v, helix fraction, H-bonds and Rg at any temperature in the ladder, with block-averaged errors (`--thermo`) |
| Analysis | Quaternion Kabsch RMSD, radius of gyration, DSSP (H/G/I/E/B/T), Ramachandran basins, MolProbity-style clash audit |
| I/O | Multi-model PDB writer (MODEL/ATOM/TER/ENDMDL/CONECT/END) and reader (restart from any frame, sequence inference), CSV telemetry |

## Usage

```bash
cargo build --release
./target/release/foldx-md --seq AAAAAAAAAAAA --steps 20000 --out trajectory.pdb --metrics energy.csv
./target/release/foldx-md --fasta peptide.fasta --mc-cycles 600 --replicas 12 --dt 2.0 --temp 310
./target/release/foldx-md --seq AAAAAAAAAAAA --solvent gb            # Generalized Born OBC2
./target/release/foldx-md --pdb trajectory.pdb --mc-cycles 0 --steps 50000   # continue from last frame
./target/release/foldx-md --seq SWTWENGKWTWK --start hairpin --solvent gb --mc-cycles 0   # trpzip2 hairpin MD
./target/release/foldx-md --seq AAAAAAAAAAAA --replicas 12 --tmin 250 --tmax 800 --mc-cycles 600 \
    --steps 0 --thermo thermo.csv                                     # helix–coil melting curve
./target/release/foldx-md --help
```

Key options: `--solvent eps4r|gb`, `--pdb FILE [--model N]`, `--mc-cycles`, `--mc-steps`, `--replicas`, `--tmin`/`--tmax` (REMC); `--steps`, `--dt`
(2 fs enables RATTLE), `--temp`, `--friction` (0 = NVE), `--equil` (MD); `--frame-every`, `--seed`,
`--start extended|helix|beta|ppii|hairpin`, `--thermo FILE [--burn-in FRAC]` (WHAM thermodynamics from all replicas).
Set `FOLDX_THREADS=N` to limit worker threads.

Open the trajectory with `pymol trajectory.pdb` (use `set all_states, off` and the movie controls) or
`chimerax trajectory.pdb` (`coordset #1`).

Library use:

```rust
use foldx_md::prelude::*;

let mut p = Peptide::build("AAAAAAAAAAAA", &Conformation::Extended)?;
let ff = ForceField::new(&p.topology, ForceFieldSettings::default());
let mut nl = ff.neighbor_list();
fire(&ff, &mut p.positions, &mut nl, &FireSettings::default());
let res = replica_exchange(&ff, &p.topology, &p.positions, &RemcSettings::default(), |_| {});
```

## Verification

`cargo test --release` (≈ 60 s) runs 75 tests, including:

| Test | Criterion | Result |
|---|---|---|
| `test_force_gradients` | analytical vs central FD (δ = 10⁻⁶ Å), every component of every atom, ε = 4r / constant ε / GB | max error 2.1 × 10⁻⁷ (< 10⁻⁶) kcal mol⁻¹ Å⁻¹ |
| `test_energy_drift` | 5 000-step NVE, Δt = 1 fs, \|ΔE/E₀\| < 5 × 10⁻⁴ | 6 × 10⁻⁵ (unconstrained), 8 × 10⁻⁵ (RATTLE); time reversal to 10⁻¹⁴ Å |
| `test_kabsch_rmsd` | zero RMSD under 500 random SE(3) transforms; mirror images rejected | < 10⁻¹⁰ Å |
| `test_helix_folding` | ACE-A₁₂-NME from φ = ψ = 180° | DSSP `HHHHHHHHHHHT`, 9 i→i+4 H-bonds, 12/12 αR, ⟨φ,ψ⟩ = (−67°, −35°), Cα-RMSD 0.26 Å |
| `test_solvation` | GB: ion solvation, Born-radius bounds, helix preference, NVE drift, PDB restart | Lys/Glu solvated ~75 kcal/mol more than Ala; drift 1.5 × 10⁻⁵; restart ΔE 0.02 kcal/mol |
| `test_parallel` | chunked parallel kernels vs serial (GB and ε = 4r), reproducibility, FD spot check | identical energies; max ΔF 2 × 10⁻¹¹; bit-reproducible |
| `test_thermostat` | heating ramp, then 20 ps of Langevin production at 300 K | production ⟨T⟩ = 298.9 K (vs 150 K without equilibration) |
| `test_hairpin` | hairpin template, rotamer packing, trpzip2 GB dynamics | DSSP `EEEEETTEEEEE` with 6 cross-strand H-bonds; trpzip2 clashes 134 → 9 before minimisation; hairpin stable for 10 ps |
| `test_thermo` | WHAM vs exact ensembles (harmonic oscillator, two-state Schottky); Ala12 REMC from two starts | free energies to 0.005, C_v to 1.5 %, Schottky C_v peak to 0.13 K; helix and extended starts agree within block errors |

<p align="center"><img src="docs/img/force_gradients.svg" width="100%" alt="Parity plot of analytical versus finite-difference forces and histogram of their differences, all below 1e-6"/></p>

<p align="center"><img src="docs/img/nve_conservation.svg" width="100%" alt="NVE total, potential and kinetic energy over 5000 steps, and the relative total-energy deviation"/></p>

<p align="center"><img src="docs/img/parallel_scaling.svg" width="100%" alt="Bar chart: serial versus 12-thread Generalized Born evaluation time for 100, 200 and 300 residues"/></p>

## Model scope and limitations

* Polar-hydrogen / united-atom representation (CHARMM19-style charges, OPLS-UA aliphatic LJ); not a
  drop-in replacement for production all-hydrogen AMBER/CHARMM force fields.
* Implicit solvent only (ε = 4r or GB-OBC2); no explicit water. GB is evaluated over all pairs (O(N²)),
  which is ideal for peptides and small proteins but grows quadratically with system size.
* Non-periodic, single-chain peptides with neutral His (Nδ1-H) and charged Asp/Glu/Lys/Arg.
* At 2 fs only X–H bonds are constrained; NVE drift there is ~10⁻³ (documented in the tests).
* Torsional MC samples dihedral space at fixed (ideal) bond lengths and angles without a Fixman
  correction; thermodynamics refer to that model.
* **Helix bias.** After minimisation the α-helix lies below a well-formed β-hairpin for every sequence
  tested, including hairpin-forming peptides:

  | Peptide | ε = 4r (helix − hairpin) | GB (helix − hairpin) |
  |---|---|---|
  | trpzip2 | −24 kcal/mol | −33 kcal/mol |
  | GB1 41–56 | −20 kcal/mol | −32 kcal/mol |

  REMC therefore folds helices de novo but not hairpins. A pre-formed trpzip2 hairpin is kinetically
  stable in GB dynamics, but frays at the turn with ε = 4r.

  The energy decomposition shows that no single term is to blame:

  * Backbone torsions favour the helix by 1–27 kcal/mol, depending on the peptide and solvent.
  * Van der Waals packing favours the more compact helix.
  * With GB, Coulomb and polar solvation largely cancel.
  * Removing the directional H-bond term entirely shrinks the trpzip2 gap only from −33 to
    −27 kcal/mol (GB).

  The same bias makes Ala12 melt at T½ ≈ 546 K (`--thermo`), far above experiment. Rebalancing (backbone
  φ/ψ torsions for β-branched residues, aromatic cross-strand packing) is on the roadmap.

## Documentation checks

The documentation assets can be checked offline without compiling or
running the Rust package. Python 3.9+ is sufficient:

```bash
python3 scripts/check_docs.py
python3 scripts/check_docs.py --json
python3 -m unittest discover -s scripts -p 'test_*.py'
```

The optional JSON output is a single schema-1 object with integer fields
`markdown_files`, `local_links` and `svg_resources`. It reports the same
counts as the default human-readable output with no filenames or document
contents. On failed checks the JSON mode writes no stdout, keeps the
diagnostics on stderr and returns exit status 1 (the default text mode
retains its summary even on failure). Argument errors return status 2.

The check validates local inline Markdown links, single-line reference
declarations, and quoted HTML resource paths outside fenced examples.
Reference declarations are checked once at their definition (even when
unused or referenced multiple times); quoted/parenthesized titles are
not destinations, and footnote definitions are excluded. Multiline
definitions and label resolution are not parsed. It rejects paths
escaping the checkout and parses the existing SVG resources as XML. Local URL paths are decoded
once and must have valid percent escapes; control characters, absolute
paths, backslashes, and non-file/directory targets are rejected.
Markdown and SVG inputs must be regular files. Each resource is read
through one checked descriptor, with nonblocking/no-follow flags where
available, a bound based on the observed size, and identity, extent and
timestamp comparison before and after the read. In-checkout symlinks
remain valid if their resolved target stays unchanged. These observations
detect ordinary concurrent edits or replacement; they are not an atomic
filesystem snapshot. The independent
Documentation checks workflow uses Python 3.12 on Ubuntu 24.04 and
runs these offline commands for changes
to documentation, assets, and the checker itself; it does not build
or run the Rust package. The check does not retrieve remote links,
validate heading anchors, render figures, or validate scientific
content. Sixteen tests use inert document and SVG fixtures, including
reference declarations, partial reads and filesystem replacement cases
where supported.

## License

MIT — see [LICENSE](LICENSE).
