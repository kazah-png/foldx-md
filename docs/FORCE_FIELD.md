# FOLDX-MD force field, kinematics and secondary-structure criteria

Units: Å, kcal/mol, amu, fs, elementary charge *e*, K. Angles are in radians internally and in
degrees in the parameter tables.

## 1. Representation

FOLDX-MD uses a **polar-hydrogen (united-atom)** model, as in CHARMM19:

* every heavy atom is explicit;
* hydrogens bonded to N or O (backbone amide H, side-chain amide / guanidinium / ammonium /
  hydroxyl / indole / imidazole H) are explicit, because they donate hydrogen bonds;
* aliphatic and aromatic C–H hydrogens are merged into united-atom carbons (`CH1`, `CH2`, `CH3`, `CR1`)
  that carry the hydrogen mass and an enlarged van der Waals radius.

ACE-(Ala)₁₂-NME therefore has 78 atoms (vs. 133 in an all-hydrogen model).

| Type | Description | mass | σ (Å) | ε (kcal/mol) | source |
|---|---|---|---|---|---|
| `N` | sp² N (amide, guanidinium, aromatic) | 14.007 | 3.250 | 0.170 | AMBER |
| `N3` | sp³ ammonium N (Lys NZ) | 14.007 | 3.250 | 0.170 | AMBER |
| `H` | polar H | 1.008 | 1.069 | 0.0157 | AMBER |
| `C` | sp² C without H | 12.011 | 3.400 | 0.086 | AMBER |
| `CR1` | aromatic CH | 13.019 | 3.750 | 0.110 | OPLS-UA |
| `CH1` | aliphatic CH | 13.019 | 3.800 | 0.080 | OPLS-UA |
| `CH2` | aliphatic CH₂ | 14.027 | 3.905 | 0.118 | OPLS-UA |
| `CH3` | aliphatic CH₃ | 15.035 | 3.905 | 0.175 | OPLS-UA |
| `O` | carbonyl O | 15.999 | 2.960 | 0.210 | AMBER |
| `O2` | carboxylate O | 15.999 | 2.960 | 0.210 | AMBER |
| `OH` | hydroxyl O | 15.999 | 3.066 | 0.170 | AMBER |
| `S` | sulfur | 32.06 | 3.560 | 0.250 | OPLS |

Partial charges follow CHARMM19: backbone N −0.35, H +0.25, Cα +0.10, C +0.55, O −0.55 (Pro N −0.20,
Cδ +0.10). Residues are neutral except Asp/Glu (−1) and Lys/Arg (+1); His is the neutral Nδ1-H
tautomer. A unit test checks every residue's net charge.

## 2. Potential energy function

$$
U = U_{\text{bond}} + U_{\text{angle}} + U_{\text{torsion}} + U_{\text{improper}} + U_{\text{LJ}} + U_{\text{Coul}} + U_{14} + U_{\text{hb}}
$$

### 2.1 Bonds and angles

$$
U_{\text{bond}} = \sum k_b (r - r_0)^2, \qquad \mathbf F_i = -2k_b (r-r_0)\,\frac{\mathbf r_i - \mathbf r_j}{r}
$$

$$
U_{\text{angle}} = \sum k_\theta (\theta - \theta_0)^2,\qquad
\frac{\partial\theta}{\partial \mathbf r_i} = \frac{1}{\sin\theta}\left(\frac{\cos\theta\,\mathbf u}{|\mathbf u|^2} - \frac{\mathbf v}{|\mathbf u||\mathbf v|}\right),
$$

with $\mathbf u = \mathbf r_i - \mathbf r_j$, $\mathbf v = \mathbf r_k - \mathbf r_j$ and $\theta = \operatorname{atan2}(|\mathbf u\times\mathbf v|, \mathbf u\cdot\mathbf v)$.

Force constants (AMBER magnitudes, kcal mol⁻¹ Å⁻² or rad⁻²): C–N 490, C=O 570, C–O₂ 656, N–Cα 337,
C–CHₓ 317, CHₓ–CHₓ 310, aromatic 469, N–H 434, O–H 553, C–S 237; angles 70 (sp² centre), 63 (sp³
centre), 50/55 with one terminal H, 35 with two.

**Equilibrium values are not tabulated twice.** r₀ and θ₀ are measured on the strain-free geometry built
from the Engh–Huber internal coordinates (the same tables the NeRF builder uses), so the builder and the
force field cannot disagree. Ring-closure bonds (Pro, Phe, Tyr, Trp, His) take r₀ from that same
reference geometry.

### 2.2 Torsions and impropers

$$
U_{\text{torsion}} = \sum \sum_n \frac{V_n}{2}\bigl[1 + \cos(n\phi - \gamma_n)\bigr]
$$

| Torsion | V_n/2 (kcal/mol), n, γ |
|---|---|
| φ: C–N–Cα–C (ff99SB) | 0.42, 3, 0°; 0.27, 2, 0° |
| ψ: N–Cα–C–N (ff99SB) | 0.45, 1, 180°; 1.58, 2, 180°; 0.55, 3, 180° |
| other paths about N–Cα and Cα–C | none |
| X–C–N–X (peptide, amide, guanidinium, aromatic C–N) | 2.5, 2, 180° per path |
| aromatic C–C | 3.625, 2, 180° |
| aliphatic sp³–sp³ (C–C, C–N₃) | 0.156, 3, 0° |
| C–OH aliphatic / phenolic | 0.167, 3, 0° / 0.9, 2, 180° |
| C–S | 0.333, 3, 0° |

Impropers (n1, n2, centre, n3) on every 3-coordinate sp² C or N: V/2 = 10.5 (carbonyl/carboxyl C), 1.1
(other sp² C), 1.0 (N); n = 2, γ = 180°, so both ξ = 0 and ξ = 180° are minima.

Dihedral gradients use the Blondel–Karplus formulation with $\mathbf F = \mathbf r_i-\mathbf r_j$,
$\mathbf G = \mathbf r_j-\mathbf r_k$, $\mathbf H = \mathbf r_l-\mathbf r_k$, $\mathbf A = \mathbf F\times\mathbf G$,
$\mathbf B = \mathbf H\times\mathbf G$:

$$
\frac{\partial\phi}{\partial\mathbf r_i} = -\frac{|\mathbf G|}{A^2}\mathbf A,\quad
\frac{\partial\phi}{\partial\mathbf r_l} = \frac{|\mathbf G|}{B^2}\mathbf B,\quad
\frac{\partial\phi}{\partial\mathbf r_j} = \frac{|\mathbf G|}{A^2}\mathbf A + \frac{\mathbf F\cdot\mathbf G}{A^2|\mathbf G|}\mathbf A - \frac{\mathbf H\cdot\mathbf G}{B^2|\mathbf G|}\mathbf B,
$$

and $\partial\phi/\partial\mathbf r_k$ follows from translational invariance.

### 2.3 Non-bonded

$$
U_{\text{LJ}}+U_{\text{Coul}} = \sum_{i<j,\;r_{ij}<r_c}\Bigl[u^{\text{LJ}}_{\text{sf}}(r_{ij}) + u^{\text{C}}_{\text{sf}}(r_{ij})\Bigr],
\qquad u_{\text{sf}}(r) = u(r) - u(r_c) - (r - r_c)\,u'(r_c)
$$

* $u^{\text{LJ}} = 4\epsilon_{ij}[(\sigma_{ij}/r)^{12} - (\sigma_{ij}/r)^6]$ with Lorentz–Berthelot mixing.
* $u^{\text{C}} = 332.0637\, q_i q_j / (\varepsilon_r(r)\, r)$ with $\varepsilon_r(r) = 4r$ (default) or a constant.
* $r_c = 12$ Å; shifted force makes energy and force continuous at the cut-off.
* 1-2 and 1-3 pairs are excluded. 1-4 pairs are evaluated separately, without cut-off or shift, scaled by
  0.5 (LJ) and 1/1.2 (Coulomb).

### 2.4 Backbone hydrogen bond

For every backbone donor N–H and acceptor O=C in residues separated by at least 3:

$$
U_{\text{hb}} = D_{hb}\left[5\left(\frac{R_{hb}}{R}\right)^{12} - 6\left(\frac{R_{hb}}{R}\right)^{10}\right]\cos^4\theta\; S(R)
\quad\text{for } \cos\theta < 0,
$$

where R = |N···O|, θ = ∠N–H···O, $D_{hb} = 2.5$ kcal/mol, $R_{hb} = 2.9$ Å, and
$S(x) = 1 - 10x^3 + 15x^4 - 6x^5$ with $x = (R - 4.5)/(5.5 - 4.5)$, a C² switch. The cos⁴ factor and
its first three derivatives vanish at θ = 90°, so the potential is smooth everywhere.

### 2.5 Generalized Born implicit solvent (optional, `--solvent gb`)

Selecting GB switches the Coulomb term to vacuum (ε = 1) and removes the cut-off: the non-bonded
list then covers all pairs, and 999 Å acts as an infinite cut-off. Truncating only the Coulomb part
would leave unscreened GB interactions at long range. Two solvation terms are added, as in AMBER
`igb=5` and OpenMM `GBSAOBCForce`.

**Polar term** (Still et al. 1990), summed over all ordered pairs including i = j:

$$
\Delta G_{\text{pol}} = -\frac{k_C}{2}\left(\frac{1}{\varepsilon_{\text{in}}} - \frac{1}{\varepsilon_{\text{out}}}\right)
\sum_{i}\sum_{j}\frac{q_iq_j}{f_{GB}(r_{ij})},\qquad
f_{GB} = \sqrt{r^2 + R_iR_j\,e^{-r^2/4R_iR_j}}
$$

with ε_in = 1 and ε_out = 78.5. The i = j terms are Born self-energies (f_GB = R_i).

**Effective Born radii** (OBC2: α = 1.0, β = 0.8, γ = 4.85, dielectric offset 0.09 Å,
ρ̃ = ρ − 0.09):

$$
\frac{1}{R_i} = \frac{1}{\tilde\rho_i} - \frac{\tanh(\alpha\psi_i - \beta\psi_i^2 + \gamma\psi_i^3)}{\rho_i},\qquad
\psi_i = \tilde\rho_i \sum_{j\ne i} H(r_{ij}, \tilde\rho_i, s_j\tilde\rho_j)
$$

H is the Hawkins–Cramer–Truhlar pairwise descreening integral. With L = max(ρ̃_i, |r − sr|) and
U = r + sr:

$$
H = \tfrac12\left[\frac1L - \frac1U + \frac r4\left(\frac1{U^2} - \frac1{L^2}\right) + \frac1{2r}\ln\frac LU + \frac{sr^2}{4r}\left(\frac1{L^2} - \frac1{U^2}\right)\right]
$$

plus 2(1/ρ̃_i − 1/L) when atom i lies inside the descreening sphere of j, and H = 0 when
ρ̃_i ≥ r + sr.

**Intrinsic radii ρ** (mbondi2-style): N 1.55, H on N 1.3, H on O 1.2, sp² C 1.7, aromatic CH 1.8,
united CHₓ 1.9, O 1.5, S 1.8 Å. **HCT scale factors s**: H 0.85, C 0.72, N 0.79, O 0.85, S 0.96.

**Non-polar term** (ACE approximation, γ_sa = 0.0054 kcal mol⁻¹ Å⁻², probe radius 1.4 Å):

$$
\Delta G_{\text{np}} = \sum_i 4\pi\gamma_{sa}\,(\tilde\rho_i + 1.4)^2\left(\frac{\tilde\rho_i}{R_i}\right)^6
$$

**Exact forces.** U depends on the positions directly, through f_GB, and indirectly, through every
Born radius, so the gradient is evaluated in two passes:

1. The first pass accumulates the direct forces and ∂E/∂R_i, using
   ∂f/∂R_i = R_j e^{−D}(1 + D)/2f with D = r²/4R_iR_j, the self term −½k′q²/R² and the ACE term −6E_np/R.
2. The second pass applies ∂E/∂R_i · ∂R_i/∂I_i · dH/dr along every descreening pair. The dH/dr values
   are cached from the Born-radius pass, so the HCT integrals are never re-evaluated.

The cost is O(N²): about 0.2 ms per evaluation for ACE-A₁₂-NME, roughly 5× the ε = 4r model.

**Validation.**

| Check | Result |
|---|---|
| Isolated ion vs the analytical Born formula | exact (10⁻¹²) |
| Two distant ions vs screened Coulomb | agree |
| Forces vs central finite differences, all 20 residue types | 2 × 10⁻⁷ kcal mol⁻¹ Å⁻¹ |
| NVE drift, 1 fs | 1.5 × 10⁻⁵ |

For ACE-A₁₂-NME, GB solvates the extended chain better than the helix (−86 vs −56 kcal/mol), but
intramolecular H-bonds and electrostatics still make the helix the global minimum (−166 vs −114 kcal/mol).
The charged side chains of Lys and Glu are solvated about 75 kcal/mol more strongly than Ala.

### 2.6 Numerical accuracy

All energy sums use Neumaier compensated summation, so U is accurate to about 1 ulp of |U|. This is what
lets a central finite difference with δ = 10⁻⁶ Å resolve force errors well below 10⁻⁶ kcal mol⁻¹ Å⁻¹.

## 3. NeRF polypeptide kinematics

Given placed atoms A, B, C and internal coordinates (r, θ, φ) of a new atom D bonded to C:

$$
\mathbf d_2 = \begin{pmatrix} -r\cos\theta \\ r\sin\theta\cos\phi \\ r\sin\theta\sin\phi \end{pmatrix},\quad
\hat{\mathbf{bc}} = \frac{\mathbf C - \mathbf B}{|\mathbf C - \mathbf B|},\quad
\hat{\mathbf n} = \frac{(\mathbf B-\mathbf A)\times\hat{\mathbf{bc}}}{|\cdot|},\quad
\mathbf D = \mathbf C + [\hat{\mathbf{bc}},\ \hat{\mathbf n}\times\hat{\mathbf{bc}},\ \hat{\mathbf n}]\,\mathbf d_2 .
$$

Backbone (Engh & Huber 1991): N–Cα 1.458, Cα–C 1.525, C–N 1.329, C=O 1.231, N–H 1.010 Å; ∠N–Cα–C 111.2°,
∠Cα–C–N 116.2°, ∠C–N–Cα 121.7°, ∠Cα–C–O 120.8°, ∠C–N–H 119.2°.

* N(i) ← (N, Cα, C)(i−1), dihedral ψ(i−1); Cα(i) ← (Cα, C)(i−1), N(i), dihedral ω(i−1); C(i) ← C(i−1), N(i), Cα(i), dihedral φ(i).
* O(i) ← N(i+1), Cα(i), C(i) with dihedral 180°; H(i) ← Cα(i−1), C(i−1), N(i) with dihedral ω − 180°.
* Cβ ← (N, C, Cα): 1.530 Å, ∠C–Cα–Cβ 110.1°, N–C–Cα–Cβ = +122.6°, which gives L-chirality. A test asserts
  (N−Cα)·[(C−Cα)×(Cβ−Cα)] > 0 (CORN rule) for every residue.
* Side chains are Z-matrices whose dihedrals are fixed or χ_k + offset (`src/chem/amino_acids.rs`).
* Proline φ is fixed at −65°. The ring (χ1, χ2) = (16°, −31°) / (−16°, 31°) closes N–Cδ at 1.48 Å.

**Rigid pivots.** For each rotatable torsion (φ, ψ, χ) the bond graph is cut at the axis bond. The smaller
connected component is stored and rotated about the axis (Rodrigues), which changes exactly one dihedral
and preserves every bond length and angle to machine precision (unit-tested). Ring bonds are detected,
because the cut leaves the graph connected, and are never rotatable.

## 4. Secondary structure (Kabsch–Sander DSSP)

$$
E_{\text{hb}} = 0.084\cdot 332\left(\frac{1}{r_{ON}} + \frac{1}{r_{CH}} - \frac{1}{r_{OH}} - \frac{1}{r_{CN}}\right),\qquad \text{H-bond} \iff E_{\text{hb}} < -0.5\ \text{kcal/mol}
$$

* n-turn(i) ⇔ Hbond(C=O of i → N–H of i+n), n ∈ {3, 4, 5}.
* α-helix `H`: 4-turn(i−1) ∧ 4-turn(i) marks residues i … i+3; 3₁₀ `G` and π `I` work analogously.
* Bridges: parallel [Hb(i−1,j) ∧ Hb(j,i+1)] ∨ [Hb(j−1,i) ∧ Hb(i,j+1)];
  antiparallel [Hb(i,j) ∧ Hb(j,i)] ∨ [Hb(i−1,j+1) ∧ Hb(j−1,i+1)]. Consecutive bridges give `E`, isolated ones `B`.
* Residues covered only by a turn are `T`; all others are coil `-`.
* Explicit amide hydrogens of the model are used (DSSP proper reconstructs them).

## 5. Ramachandran basins

| Basin | φ | ψ |
|---|---|---|
| αR | −160° … −20° | −100° … 45° |
| β | −180° … −90° | ≥ 90° or ≤ −150° |
| PPII | −90° … −45° | ≥ 90° or ≤ −150° |
| αL | 20° … 120° | −60° … 100° |

The steric audit flags pairs separated by more than three bonds whose hard-sphere radii overlap by more
than 0.4 Å (the MolProbity criterion). Polar H···N/O pairs are exempt, since they are hydrogen bonds.
