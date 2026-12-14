# FOLDX-MD algorithms

## 1. Verlet neighbour lists with a cell-list build

* The list stores every non-excluded pair with r < r_c + skin (r_c = 12 Å, skin = 2 Å).
* **Build (O(N))**: atoms are binned into cubic cells of edge ≥ r_c + skin over the bounding box (non-periodic).
  Each unordered pair of neighbouring cells is visited once. The edge is enlarged when needed, so the grid
  never exceeds about 8 cells per atom.
* **Exclusion test**: excluded partners are at most a few bonds apart, so they are close in index space.
  Pairs whose index separation exceeds the largest excluded separation skip the per-atom sorted
  exclusion lookup entirely.
* **Rebuild criterion**: the list is rebuilt as soon as any atom has moved more than skin/2 since the last
  build. This guarantees that no pair can enter the cut-off sphere unseen, so results are identical to an
  all-pairs sum.
* Cell buffers are reused across builds, which avoids allocator contention when replicas run in parallel.
* Monte Carlo pivot moves displace many atoms, so the same criterion simply triggers rebuilds as needed;
  correctness never depends on the caller.
* **Complete lists**: if the bounding-box diagonal at build time is below r_c + skin, the list contains
  *every* non-excluded pair and is flagged complete. Generalized Born uses an effectively infinite
  cut-off, so its list is always complete. A complete list stays valid however far atoms move, as long
  as the diagonal stays below r_c + skin. This check replaces the skin/2 test, so a large pivot move
  never triggers an O(N²) rebuild.

## 2. Energy minimisation

### FIRE (Fast Inertial Relaxation Engine)

Damped dynamics with unit masses (Bitzek et al. 2006, with FIRE 2.0 corrections):

```
v ← v + Δt F                                   (semi-implicit Euler)
v ← (1 − α) v + α |v| F̂                         (steer velocity towards the force)
if P = F·v > 0 for more than N_min steps:  Δt ← min(1.1 Δt, Δt_max),  α ← 0.99 α
if P ≤ 0:  x ← x − Δt v / 2,  v ← 0,  Δt ← Δt / 2,  α ← α_start
```

* The per-step displacement is capped at 0.1 Å by rescaling the velocity itself, so momentum stays
  bounded even when overlapping atoms produce forces of 10¹⁰ kcal mol⁻¹ Å⁻¹.
* Non-finite trial steps are rejected: the coordinates are restored, the velocities quenched and Δt halved.
* Parameters: Δt₀ = 0.01, Δt_max = 0.05 (stability limit of the stiffest bond with m = 1),
  N_min = 5, α_start = 0.1, |F|max tolerance = 1 kcal mol⁻¹ Å⁻¹.

### L-BFGS

* Limited-memory BFGS with m = 10 correction pairs and the two-loop recursion.
* Initial Hessian scaling γ = sᵀy / yᵀy.
* Each step is capped at 0.2 Å per atom.
* Armijo backtracking line search (c₁ = 10⁻⁴).
* The history is reset if the direction is not a descent direction or the line search fails.
* Used for tight refinement (|F|max < 0.05 kcal mol⁻¹ Å⁻¹).

### Steepest descent

Fixed direction F/|F|max with an adaptive step: ×1.2 on success, ×0.5 on failure.

## 3. Molecular dynamics: Velocity Verlet + RATTLE + Langevin

The integrator applies the splitting B A B O, then repeats:

```
B  v ← v + (Δt/2) a(x)
A  x ← x + Δt v ;  SHAKE(x) ;  v ← (x − x_old)/Δt
   a ← F(x)/m · 4.184×10⁻⁴   (Å fs⁻², with F in kcal mol⁻¹ Å⁻¹ and m in amu)
B  v ← v + (Δt/2) a ;  RATTLE_v
O  v ← c₁ v + c₂ √(k_B T/m) ξ ;  RATTLE_v      (c₁ = e^{−γΔt}, c₂ = √(1 − c₁²))
```

* **SHAKE**: iterative correction along the previous-step bond vector,
  g = (d₀² − r²) / (2 r·r_old (1/m_i + 1/m_j)), with relative tolerance 10⁻¹².
* **RATTLE velocity stage**: removes the relative velocity along each constrained bond,
  k = r·Δv / (d₀² (1/m_i + 1/m_j)).
* With γ = 0 the scheme is exactly the time-reversible, symplectic RATTLE / Velocity Verlet integrator.
  Reversing all velocities after 200 steps recovers the initial coordinates to 10⁻¹⁴ Å.
* **Initial velocities**: drawn from Maxwell–Boltzmann (Box–Muller on a seeded ChaCha8 stream). Centre-of-mass
  momentum is removed, constraint components are projected out, and velocities are rescaled to the exact
  target temperature.
* **Temperature**: T = 2K / (N_df k_B), with N_df = 3N − N_constraints − 3.

**Energy conservation (ACE-A₁₂-NME, 300 K, 5 000 steps)**: drift is measured as |⟨E⟩_last 10 % − ⟨E⟩_first 10 %| / |E₀|.

| Δt | Constraints | Drift |
|---|---|---|
| 1 fs | none | 6 × 10⁻⁵ |
| 1 fs | RATTLE on X–H | 8 × 10⁻⁵ |
| 2 fs | RATTLE on X–H | ≈ 10⁻³ |

At 2 fs the C=O stretch and the X–H bends are still integrated explicitly.

**Heating and equilibration** (`MdSimulation::equilibrate`, CLI `--equil N`, default 5 000 steps). A
minimised structure has no potential energy above its minimum. If production starts with velocities at
T, equipartition moves about half of the kinetic energy into the potential within ~1 ps, and the run
sits near T/2: 150 K instead of 300 K in NVE, as asserted by `test_thermostat`. The protocol is:

1. Draw velocities at 50 K.
2. Ramp the Langevin target linearly to T over 60 % of the steps, with γ = 5 ps⁻¹.
3. Hold at T for the remaining 40 %.
4. Restore the production settings and reset the clock to zero.

Production then samples the target: ⟨T⟩ = 298.9 K over 20 ps at 300 K.

## 4. Torsion-space Monte Carlo and replica exchange

All proposals are symmetric, so the Metropolis rule min{1, e^{−βΔU}} satisfies detailed balance.

| Move | p | Proposal |
|---|---|---|
| crankshaft | 0.30 | ψ_i += δ, φ_{i+1} −= δ with δ ~ U(−Δ, Δ). The nearly parallel axes give a local peptide-plane flip. |
| side chain | 0.15 | one χ_k += U(−π, π) |
| global pivot | 0.05 | one φ/ψ += U(−π, π) |
| local pivot | 0.50 | one φ/ψ += U(−Δ, Δ) |

* Every rotation rotates the smaller side of the chain rigidly, so covalent geometry is preserved exactly.
* Δ rises linearly from 12° at T_min to 35° at T_max. It is fixed per replica, so detailed balance holds.

**Parallel tempering**: the ladder is geometric, T_k = T_min (T_max/T_min)^{k/(n−1)}, by default 8 replicas
from 280 to 450 K.

* After every cycle of `steps_per_cycle` moves per replica, neighbouring pairs (alternating even/odd)
  attempt a swap with probability min{1, exp[(β_i − β_j)(E_i − E_j)]}.
* Replicas propagate concurrently on scoped OS threads. Every random stream derives from a single seed,
  so a run is bit-reproducible regardless of thread scheduling.
* For ACE-A₁₂-NME, swap acceptance is 0.7–0.9 and move acceptance 0.38–0.60. The fully extended chain
  reaches a complete α-helix (12/12 αR, Cα-RMSD 0.26 Å) within about 40 000 moves per replica.

**Ideal covalent geometry**: torsional moves keep bond lengths and angles frozen at the starting
structure's values. Cartesian minimisation of the extended start (FIRE in the CLI pipeline) relaxes them
toward extended-state values; in particular τ = N–Cα–C opens from 111.2° to ≈ 112.9° in Ace-Ala₁₂-Nme.
Freezing that geometry biases every replica against the helix:

| REMC start geometry | helix fraction at 250 K | T½ (helix = 0.5) |
|---|---|---|
| FIRE-relaxed extended chain | 0.69 | 388 K |
| ideal (Engh–Huber) geometry | 0.91 | 546 K |

`replica_exchange` therefore rebuilds its start with `Peptide::idealize` by default
(`RemcSettings::idealize_geometry`). The rebuild keeps every rotatable torsion (φ, ψ, χ) of the input,
resets bond lengths, bond angles and ω to the builder's ideal values, and superimposes the result on
the input. This is the standard choice of fixed-geometry torsion-space models (ECEPP, Rosetta). With it,
REMC started from a helix and from a relaxed extended chain gives the same melting curve
(`test_thermo`).

**Energy-only moves**: the Metropolis test needs ΔU only. Moves evaluate `ForceField::energy_into`,
which returns energies bit-identical to the full evaluation but skips the parts that exist only for
forces:

* the Generalized Born chain-rule pass through the Born radii, with its dH/dr cache;
* the derivative arithmetic of the HCT integrals and of the GB pair loop, removed at compile time via
  const generics.

The Born-radius pass dominates the remaining cost. Per-move cost with GB, measured single-threaded:

| Peptide | Atoms | Energy + forces | Energy only | Speed-up |
|---|---|---|---|---|
| trpzip2 | 148 | 0.76 ms | 0.50 ms | 1.5× |
| trpzip2 + GB1 41–56 | 305 | 3.16 ms | 2.10 ms | 1.5× |

**Simulated annealing** is also provided: a geometric T schedule in 100 blocks, with the step width shrinking
from Δ_max to Δ_min.

## 5. Kabsch alignment via quaternions (Horn / Davenport q-method)

For centred point sets x (mobile) and y (target), form S_ab = Σ x_a y_b and the symmetric key matrix

```
N = | Sxx+Syy+Szz   Syz−Szy       Szx−Sxz       Sxy−Syx     |
    | Syz−Szy       Sxx−Syy−Szz   Sxy+Syx       Szx+Sxz     |
    | Szx−Sxz       Sxy+Syx      −Sxx+Syy−Szz   Syz+Szy     |
    | Sxy−Syx       Szx+Sxz       Syz+Szy      −Sxx−Syy+Szz |
```

* The optimal rotation is the unit quaternion q that maximises qᵀNq, i.e. the eigenvector of N's largest
  eigenvalue. It is found with cyclic Jacobi rotations, which are unconditionally stable for symmetric
  matrices.
* q is converted to a proper rotation matrix, so reflections are impossible: mirror-image helices do not
  superimpose.
* The RMSD is evaluated explicitly after applying the rotation, rather than from λ_max, to avoid catastrophic
  cancellation. Arbitrary SE(3) transforms therefore yield RMSD < 10⁻¹⁰ Å.

The radius of gyration is R_g = √(Σ w_i |r_i − r_c|² / Σ w_i), unweighted or mass-weighted.

## 6. PDB input and restarts

`foldx-md --pdb FILE [--model N]` restarts from any frame of a FOLDX-MD trajectory, or from any capped
peptide written by another program.

* **Parsing**: ATOM and HETATM records are read with fixed PDB columns, and MODEL/ENDMDL blocks are
  respected. Without MODEL records, the whole file is treated as one model.
* **Residues**: a new residue starts whenever the chain, residue number or insertion code changes.
* **Sequence**: inferred from the residue names. ACE/NME caps, water and ions are skipped;
  HID/HIE/HIP/HSD/HSE/HSP map to His and CYX/CYM to Cys.
* **Coordinates**: mapped onto the topology by residue order and atom name, with a few aliases
  (H/HN/H1 for the amide H, C/CA for the NME methyl carbon). Extra atoms, such as the non-polar hydrogens
  of an all-hydrogen model, are ignored. Missing atoms produce an explicit error listing the first ten.
* **Equilibrium geometry**: always taken from the ideal NeRF-built reference, not from the input file,
  so a strained input relaxes towards the force-field geometry.

## 7. Side-chain packing

`pack_side_chains` runs a greedy iterative packer with the backbone fixed:

* Each residue with rotatable χ angles (not proline, whose χ are part of its ring) gets a candidate set:
  every library rotamer with χ₁ and χ₂ independently offset by −20°, 0° and +20°, plus its current
  conformation.
* Each candidate is applied by rigid pivot rotations and scored with the full force field. The
  lowest-energy candidate is kept.
* Sweeps repeat until no residue changes.

Minimisation alone cannot untangle aromatic rings threaded through each other in compact templates. For
the trpzip2 hairpin the packer removes 134 → 9 clashes (3.5 × 10⁹ → 94 kcal/mol) in 3 sweeps, and the
subsequent minimisation removes the rest. The CLI packs every built structure; PDB inputs keep their
own rotamers.

## 8. β-hairpin template

The 2:2 hairpin template has a type-I′ turn at the chain centre (i+1: φ/ψ = 60°/30°;
i+2: 90°/0°). The strand residues use (−100°, 110°), and the turn-flanking residues use
(−130°, 120°) before the turn and (−100°, 100°) after it.

These values came from a systematic grid search (10° steps over strand and flank dihedrals, 262 144
builds) that maximised Kabsch–Sander cross-strand H-bonds and DSSP `E` residues while minimising clashes.
Uniform-strand templates, the textbook (−120°, 130°) included, never exceeded 3 cross-strand H-bonds
without clashing. The chosen template minimises to `EEEEETTEEEEE` with 6 cross-strand H-bonds for
ACE-A₅NGA₅-NME.

## 9. Deterministic parallelism

`crate::parallel` uses only `std::thread::scope`, no external crates.

* **Fixed chunking**: every parallel kernel is split into a fixed 16 chunks, independent of the core count.
  Each chunk accumulates into its own force buffer and energy accumulators, and the partial results are
  reduced in chunk order.
* **Reproducibility**: results are therefore bit-identical on any machine and with any thread count
  (`FOLDX_THREADS=1` included). Seeded trajectories stay reproducible.
* **When it goes parallel**: only when a kernel has at least 120 000 pair interactions, a decision based on
  the data, never the hardware. Below that, thread start-up (~0.4 ms on Windows) costs more than it saves,
  and small peptides are already parallelised across replica-exchange replicas.
* **Non-bonded kernel**: the neighbour list is cut into 16 equal pair ranges.
* **Generalized Born**: the pair triangle is cut into 16 row ranges with equal pair counts. Each chunk
  caches its dH/dr values in pair order during the Born-radius pass and replays them in the force pass
  over the same rows.
* **Settings**: `ForceFieldSettings::parallel = false` forces serial evaluation.
* **No nested parallelism**: chunk workers and replica-exchange threads mark themselves as workers via a
  thread-local flag (`parallel::as_worker`). Kernels called on a worker run the same 16-chunk
  decomposition serially instead of spawning more threads, so results stay bit-identical. Without this,
  8 replicas × 12 kernel threads would oversubscribe the machine for large GB systems.

Measured on a 6-core / 12-thread desktop, helical test proteins (ms per energy + force evaluation):

| Residues | Atoms | ε = 4r, serial | ε = 4r, 12 threads | GB, serial | GB, 12 threads |
|---|---|---|---|---|---|
| 100 | 1 021 | 1.9 | 2.3 | 61.5 | 20.0 |
| 200 | 2 036 | 3.4 | 2.1 | 211 | 41.7 |
| 300 | 3 051 | 5.0 | 2.7 | 502 | 96.9 |

For 100 residues with ε = 4r there are 77 455 pairs, below the threshold, so the parallel kernel does
not run and the difference between the two columns is measurement noise.

## 10. Reproducibility and numerics

* All randomness (velocities, thermostat noise, MC proposals, Metropolis tests, replica swaps) comes from
  `ChaCha8Rng` streams seeded from `--seed`.
* Energies use Neumaier compensated summation.
* Analytical gradients are verified against central differences (δ = 10⁻⁶ Å) for every atom and Cartesian
  component, across all 20 residue types, both dielectric models, Generalized Born and a short (6 Å)
  cut-off; the maximum error is 2.1 × 10⁻⁷ kcal mol⁻¹ Å⁻¹.
* The code is portable Rust compiled at `opt-level = 3` with thin LTO. No hand-written SIMD intrinsics are
  used; the compiler auto-vectorises the inner kernels.

## 11. Equilibrium thermodynamics: binless WHAM / MBAR

After burn-in, every replica contributes one canonical sample per exchange cycle (`RemcProgress::replicas`).
Replica k at β_k = 1/(k_B T_k) contributes N_k energies E_n. The dimensionless free energies
f_k = −ln Z_k solve the self-consistent binless WHAM equations (Kumar et al. 1992), identical to MBAR
for a temperature ladder (Shirts & Chodera 2008):

```
f_k = −ln Σ_n exp(−β_k E_n) / D_n,     D_n = Σ_j N_j exp(f_j − β_j E_n)
```

The equations are iterated from f = 0 until max |Δf| < 10⁻¹⁰, with f_0 = 0 fixed. Every sum is a
log-sum-exp, so energies of hundreds of kcal/mol cannot overflow. The canonical average at any β in
the sampled range is

```
⟨A⟩_β = Σ_n w_n A_n,    w_n ∝ exp(−β E_n) / D_n
```

and the configurational heat capacity is C_v = (⟨E²⟩ − ⟨E⟩²)/(k_B T²).

* **Errors**: block averaging. Each series is cut into B = 5 contiguous blocks in time, WHAM is solved
  per block, and the standard error over blocks is s/√B. Block b of every temperature covers the same
  fraction of the run, so replica exchange keeps the blocks consistent.
* **Diagnostics**: the Kish effective sample size 1/Σ w_n² at each temperature.
* **CLI**: `--thermo FILE` writes ⟨E⟩, C_v, helix fraction, i→i+4 H-bonds and Rg with errors on a
  61-point grid; `--burn-in` sets the discarded fraction of cycles (default 0.2).

**Validation against exact ensembles** (`tests/test_thermo.rs`; the samples are drawn exactly from the
Boltzmann distribution at each rung):

| System | Quantity | Result |
|---|---|---|
| 30-dimensional harmonic oscillator, 6 rungs, 250–600 K | f_k vs −(d/2) ln(T_k/T_0) | \|Δf\| ≤ 0.005 |
| | ⟨E⟩, C_v between rungs | ≤ 0.3 % and ≤ 1.5 % error |
| Two-state (Schottky), ε = 10 kcal/mol, T½ = 350 K | P₁(T) | max error 0.0014 |
| | C_v peak | 343.31 K vs exact 343.44 K |
| | block errors vs σ/√N_eff | agree to within a factor of 1.6 |

**Ace-(Ala)₁₂-Nme helix–coil transition** (ε = 4r, 12 replicas 250–800 K, 600 cycles):

* The helix fraction falls from 0.91 at 250 K to 0.15 at 800 K, with T½ ≈ 546 K.
* The transition is broad and weakly cooperative, as expected for 12 residues. C_v has only a broad
  maximum near 750 K, with large errors.
* Runs started from the helix and from the extended chain agree to ≤ 0.025 at every temperature after
  1000 cycles. At the CI-sized 250 cycles they agree within block errors up to 600 K, while the
  high-temperature tail is still relaxing.
* Experimentally, alanine-rich peptides melt near room temperature, so the high T½ is another
  manifestation of the model's helix bias (README, limitations).

Torsional MC samples the Boltzmann distribution in dihedral space at fixed bond lengths and angles
(no Fixman/Jacobian correction), so C_v is the configurational heat capacity of that model.
