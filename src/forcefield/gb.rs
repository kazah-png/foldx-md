//! Generalized Born implicit solvent — OBC2 effective Born radii (Onufriev, Bashford & Case,
//! Proteins 55, 383 (2004)) with the HCT pairwise descreening integral (Hawkins, Cramer &
//! Truhlar, J. Phys. Chem. 100, 19824 (1996)) — plus the ACE non-polar surface term
//! (Schaefer, Bartels & Karplus 1998), as used by AMBER `igb=5` and OpenMM `GBSAOBCForce`.
//!
//! Polar solvation energy (Still et al. 1990):
//!
//! ΔG_pol = −½ k_C (1/ε_in − 1/ε_out) Σ_i Σ_j q_i q_j / f_GB(r_ij),
//! f_GB = √(r² + R_i R_j exp(−r²/4R_iR_j)),   f_GB(0) = R_i (Born self-energy).
//!
//! Effective Born radii (ρ̃ = ρ − offset, ψ = I_i ρ̃_i):
//!
//! 1/R_i = 1/ρ̃_i − tanh(αψ − βψ² + γψ³)/ρ_i,   I_i = Σ_{j≠i} H(r_ij, ρ̃_i, s_j ρ̃_j).
//!
//! Non-polar term: ΔG_np = Σ_i 4πγ (ρ̃_i + r_probe)² (ρ̃_i / R_i)⁶.
//!
//! Forces are exact: the energy depends on positions directly through f_GB and indirectly through
//! the Born radii, so a first pass accumulates ∂E/∂R_i and a second pass applies
//! ∂E/∂R_i · ∂R_i/∂I_i · ∂H/∂r along every descreening pair. Cost is O(N²) (no cut-off, so the
//! energy is smooth everywhere); intended for peptides and small proteins.

use super::parameters::COULOMB_CONSTANT;
use super::Accumulator;
use crate::math::Vec3;
use crate::parallel;

/// OBC2 / ACE parameters.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GbParams {
    pub solute_dielectric: f64,
    pub solvent_dielectric: f64,
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
    /// Dielectric offset subtracted from intrinsic radii (Å).
    pub offset: f64,
    /// ACE surface tension γ (kcal/mol/Å²); 0 disables the non-polar term.
    pub surface_tension: f64,
    /// Solvent probe radius (Å).
    pub probe_radius: f64,
}

impl Default for GbParams {
    fn default() -> Self {
        Self {
            solute_dielectric: 1.0,
            solvent_dielectric: 78.5,
            alpha: 1.0,
            beta: 0.8,
            gamma: 4.85,
            offset: 0.09,
            surface_tension: 0.0054,
            probe_radius: 1.4,
        }
    }
}

/// HCT descreening integral H(r; ρ̃_i, s_jρ̃_j) and its derivative dH/dr.
#[inline]
pub fn hct_integral(r: f64, rho: f64, sr: f64) -> (f64, f64) {
    if rho >= r + sr {
        return (0.0, 0.0);
    }
    let u = r + sr;
    let (l, dl) = if rho > (r - sr).abs() {
        (rho, 0.0)
    } else {
        ((r - sr).abs(), (r - sr).signum())
    };
    let (il, iu) = (1.0 / l, 1.0 / u);
    let (il2, iu2) = (il * il, iu * iu);
    let ln = (l / u).ln();
    let s2 = sr * sr;
    let ir = 1.0 / r;
    let h = 0.5 * (il - iu + 0.25 * r * (iu2 - il2) + 0.5 * ir * ln + 0.25 * s2 * ir * (il2 - iu2));
    // Total derivative: ∂H/∂r|_{L,U} + ∂H/∂L·dL/dr + ∂H/∂U·dU/dr (dU/dr = 1).
    let dh_dr = 0.5 * (0.25 * (iu2 - il2) - 0.5 * ir * ir * ln - 0.25 * s2 * ir * ir * (il2 - iu2));
    let dh_dl = 0.5 * (-il2 + 0.5 * r * il2 * il + 0.5 * ir * il - 0.5 * s2 * ir * il2 * il);
    let dh_du = 0.5 * (iu2 - 0.5 * r * iu2 * iu - 0.5 * ir * iu + 0.5 * s2 * ir * iu2 * iu);
    let mut val = h;
    let mut d = dh_dr + dh_dl * dl + dh_du;
    if rho < sr - r {
        // Atom i lies entirely inside the descreening sphere of j.
        val += 2.0 * (1.0 / rho - il);
        d += 2.0 * il2 * dl;
    }
    (val, d)
}

/// Generalized Born solvent model for one system.
#[derive(Clone, Debug)]
pub struct GeneralizedBorn {
    pub params: GbParams,
    pub charges: Vec<f64>,
    /// Intrinsic radii ρ_i (Å).
    pub radii: Vec<f64>,
    /// HCT descreening scale factors s_i.
    pub scales: Vec<f64>,
    /// Use chunked multi-threaded evaluation for large systems.
    pub parallel: bool,
}

impl GeneralizedBorn {
    pub fn new(params: GbParams, charges: Vec<f64>, radii: Vec<f64>, scales: Vec<f64>) -> Self {
        assert!(charges.len() == radii.len() && radii.len() == scales.len());
        Self {
            params,
            charges,
            radii,
            scales,
            parallel: true,
        }
    }

    /// Effective Born radii R_i and the chain factors dR_i/dI_i.
    pub fn born_radii(&self, pos: &[Vec3]) -> (Vec<f64>, Vec<f64>) {
        let rows = self.row_chunks(pos.len());
        self.born_radii_chunked::<false>(pos, &rows).0
    }

    /// Row ranges of the pair triangle: one chunk for small systems, [`parallel::CHUNKS`]
    /// balanced chunks (evaluated on worker threads) above [`parallel::PAIR_THRESHOLD`] pairs.
    fn row_chunks(&self, n: usize) -> Vec<std::ops::Range<usize>> {
        let pairs = n * n.saturating_sub(1) / 2;
        let parts = if self.parallel && pairs >= parallel::PAIR_THRESHOLD {
            parallel::CHUNKS
        } else {
            1
        };
        parallel::triangle_ranges(n, parts)
    }

    /// Born radii, chain factors and (optionally) the per-chunk caches of
    /// (dH_ij/dr, dH_ji/dr) in the pair order of each row chunk, so the force pass never
    /// re-evaluates the HCT integrals.
    #[allow(clippy::type_complexity)]
    ///
    /// `KEEP` is a const generic so that the energy-only instantiation lets the compiler drop the
    /// derivative arithmetic of the HCT integrals entirely.
    fn born_radii_chunked<const KEEP: bool>(
        &self,
        pos: &[Vec3],
        rows: &[std::ops::Range<usize>],
    ) -> ((Vec<f64>, Vec<f64>), Vec<Vec<(f64, f64)>>) {
        let p = &self.params;
        let n = pos.len();
        let rho_off: Vec<f64> = self.radii.iter().map(|r| r - p.offset).collect();
        let sr: Vec<f64> = rho_off
            .iter()
            .zip(&self.scales)
            .map(|(r, s)| r * s)
            .collect();
        // Each unordered pair: one distance, both descreening directions.
        let parts = parallel::map_chunks(rows.len(), |k| {
            let mut integral = vec![0.0; n];
            let mut cache = Vec::new();
            for i in rows[k].clone() {
                for j in i + 1..n {
                    let r = pos[i].distance(pos[j]);
                    let (hij, dij) = hct_integral(r, rho_off[i], sr[j]);
                    let (hji, dji) = hct_integral(r, rho_off[j], sr[i]);
                    integral[i] += hij;
                    integral[j] += hji;
                    if KEEP {
                        cache.push((dij, dji));
                    }
                }
            }
            (integral, cache)
        });
        let mut integral = vec![0.0; n];
        let mut caches = Vec::with_capacity(parts.len());
        for (part, cache) in parts {
            for (a, b) in integral.iter_mut().zip(&part) {
                *a += *b;
            }
            caches.push(cache);
        }
        let mut big_r = vec![0.0; n];
        let mut dr_di = vec![0.0; n];
        for i in 0..n {
            let rho = self.radii[i];
            let rho_off = rho_off[i];
            let psi = integral[i] * rho_off;
            let arg = p.alpha * psi - p.beta * psi * psi + p.gamma * psi * psi * psi;
            let t = arg.tanh();
            let r_born = 1.0 / (1.0 / rho_off - t / rho);
            big_r[i] = r_born;
            let darg = p.alpha - 2.0 * p.beta * psi + 3.0 * p.gamma * psi * psi;
            dr_di[i] = r_born * r_born * (1.0 - t * t) * darg * rho_off / rho;
        }
        ((big_r, dr_di), caches)
    }

    /// (polar, non-polar) solvation energies without forces.
    ///
    /// Skips the dH/dr cache and the chain-rule pass through the Born radii, which exist only
    /// for forces. This is the hot path of Monte Carlo, which needs energies alone. The values are
    /// bit-identical to [`compute`](Self::compute): same chunks, same accumulation order.
    pub fn energy(&self, pos: &[Vec3]) -> (f64, f64) {
        let p = &self.params;
        let n = pos.len();
        let rows = self.row_chunks(n);
        let ((big_r, _), _) = self.born_radii_chunked::<false>(pos, &rows);
        let pref = -COULOMB_CONSTANT * (1.0 / p.solute_dielectric - 1.0 / p.solvent_dielectric);
        let pass1 = parallel::map_chunks(rows.len(), |k| {
            let mut polar = Accumulator::default();
            let mut nonpolar = Accumulator::default();
            self.pair_pass::<false>(
                pos,
                rows[k].clone(),
                &big_r,
                pref,
                &mut [],
                &mut [],
                &mut polar,
                &mut nonpolar,
            );
            (polar.value(), nonpolar.value())
        });
        let mut polar = Accumulator::default();
        let mut nonpolar = Accumulator::default();
        for (ep, enp) in pass1 {
            polar.add(ep);
            nonpolar.add(enp);
        }
        (polar.value(), nonpolar.value())
    }

    /// Accumulate forces into `forces`; returns (polar, non-polar) solvation energies.
    pub fn compute(&self, pos: &[Vec3], forces: &mut [Vec3]) -> (f64, f64) {
        let p = &self.params;
        let n = pos.len();
        let rows = self.row_chunks(n);
        let ((big_r, dr_di), caches) = self.born_radii_chunked::<true>(pos, &rows);
        let pref = -COULOMB_CONSTANT * (1.0 / p.solute_dielectric - 1.0 / p.solvent_dielectric);

        // Pass 1 (per row chunk): energies, direct forces and ∂E/∂R_i.
        let pass1 = parallel::map_chunks(rows.len(), |k| {
            let mut forces = vec![Vec3::ZERO; n];
            let mut de_dr = vec![0.0; n];
            let mut polar = Accumulator::default();
            let mut nonpolar = Accumulator::default();
            self.pair_pass::<true>(
                pos,
                rows[k].clone(),
                &big_r,
                pref,
                &mut forces,
                &mut de_dr,
                &mut polar,
                &mut nonpolar,
            );
            (forces, de_dr, polar.value(), nonpolar.value())
        });
        let mut de_dr = vec![0.0; n];
        let mut polar = Accumulator::default();
        let mut nonpolar = Accumulator::default();
        for (f, d, ep, enp) in pass1 {
            for (a, b) in forces.iter_mut().zip(&f) {
                *a += *b;
            }
            for (a, b) in de_dr.iter_mut().zip(&d) {
                *a += *b;
            }
            polar.add(ep);
            nonpolar.add(enp);
        }

        // Pass 2 (per row chunk): chain rule through the Born radii, using the cached dH/dr.
        let chain: Vec<f64> = de_dr.iter().zip(&dr_di).map(|(a, b)| a * b).collect();
        let pass2 = parallel::map_chunks(rows.len(), |k| {
            let mut forces = vec![Vec3::ZERO; n];
            let mut cache = caches[k].iter();
            for i in rows[k].clone() {
                for j in i + 1..n {
                    let &(dij, dji) = cache.next().expect("cache covers the row chunk");
                    // Both descreening directions of the pair act along the same unit vector.
                    let coef = chain[i] * dij + chain[j] * dji;
                    if coef != 0.0 {
                        let d = pos[i] - pos[j];
                        let g = d * (coef / d.norm());
                        forces[i] -= g;
                        forces[j] += g;
                    }
                }
            }
            forces
        });
        for f in pass2 {
            for (a, b) in forces.iter_mut().zip(&f) {
                *a += *b;
            }
        }
        (polar.value(), nonpolar.value())
    }

    /// Self, non-polar and pair terms for the rows `rows` of the pair triangle. With
    /// `FORCES = false` only the energies are accumulated (`forces` and `de_dr` are untouched).
    #[allow(clippy::too_many_arguments)]
    fn pair_pass<const FORCES: bool>(
        &self,
        pos: &[Vec3],
        rows: std::ops::Range<usize>,
        big_r: &[f64],
        pref: f64,
        forces: &mut [Vec3],
        de_dr: &mut [f64],
        polar: &mut Accumulator,
        nonpolar: &mut Accumulator,
    ) {
        let p = &self.params;
        let n = pos.len();
        for i in rows {
            let qi = self.charges[i];
            if qi != 0.0 {
                polar.add(0.5 * pref * qi * qi / big_r[i]);
                if FORCES {
                    de_dr[i] -= 0.5 * pref * qi * qi / (big_r[i] * big_r[i]);
                }
            }
            if p.surface_tension > 0.0 {
                let rho_off = self.radii[i] - p.offset;
                let ratio = rho_off / big_r[i];
                let r6 = ratio * ratio * ratio;
                let e = 4.0
                    * std::f64::consts::PI
                    * p.surface_tension
                    * (rho_off + p.probe_radius).powi(2)
                    * r6
                    * r6;
                nonpolar.add(e);
                if FORCES {
                    de_dr[i] -= 6.0 * e / big_r[i];
                }
            }
            if qi == 0.0 {
                continue;
            }
            for j in i + 1..n {
                let qj = self.charges[j];
                if qj == 0.0 {
                    continue;
                }
                let d = pos[i] - pos[j];
                let r2 = d.norm2();
                let rr = big_r[i] * big_r[j];
                let ex = (-r2 / (4.0 * rr)).exp();
                let f2 = r2 + rr * ex;
                let f = f2.sqrt();
                let e = pref * qi * qj / f;
                polar.add(e);
                if !FORCES {
                    continue;
                }
                let de_df = -e / f;
                // ∂f/∂r · r̂ = d (1 − e^{−D}/4) / f
                let g = d * (de_df * (1.0 - 0.25 * ex) / f);
                forces[i] -= g;
                forces[j] += g;
                // ∂f/∂R_i = R_j e^{−D}(1 + D) / 2f
                let dd = r2 / (4.0 * rr);
                let common = de_df * ex * (1.0 + dd) / (2.0 * f);
                de_dr[i] += common * big_r[j];
                de_dr[j] += common * big_r[i];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn kprime(p: &GbParams) -> f64 {
        COULOMB_CONSTANT * (1.0 / p.solute_dielectric - 1.0 / p.solvent_dielectric)
    }

    #[test]
    fn isolated_ion_reproduces_born_formula() {
        // ΔG = −k_C (1 − 1/ε) q² / (2a) with a = ρ − offset for an isolated sphere.
        let p = GbParams {
            surface_tension: 0.0,
            ..Default::default()
        };
        let gb = GeneralizedBorn::new(p, vec![1.0], vec![1.5], vec![0.8]);
        let mut f = vec![Vec3::ZERO];
        let (e, np) = gb.compute(&[Vec3::ZERO], &mut f);
        let a = 1.5 - p.offset;
        let expected = -kprime(&p) / (2.0 * a);
        assert!((e - expected).abs() < 1e-12, "{e} vs {expected}");
        assert_eq!(np, 0.0);
    }

    #[test]
    fn distant_ions_approach_screened_coulomb() {
        // At large separation descreening vanishes and f_GB → r.
        let p = GbParams {
            surface_tension: 0.0,
            ..Default::default()
        };
        let gb = GeneralizedBorn::new(p, vec![1.0, -1.0], vec![1.5, 1.5], vec![0.8, 0.8]);
        let r = 200.0;
        let mut f = vec![Vec3::ZERO; 2];
        let (e, _) = gb.compute(&[Vec3::ZERO, Vec3::new(r, 0.0, 0.0)], &mut f);
        let a = 1.5 - p.offset;
        let expected = -kprime(&p) / a + kprime(&p) / r;
        assert!((e - expected).abs() < 1e-4, "{e} vs {expected}");
    }

    #[test]
    fn hct_derivative_matches_finite_difference() {
        let h = 1e-6;
        for &(rho, sr) in &[(1.41, 1.1), (1.81, 0.9), (0.5, 3.0), (1.4, 1.4)] {
            for &r in &[0.3, 0.8, 1.5, 2.2, 3.7, 6.0] {
                let (v, d) = hct_integral(r, rho, sr);
                if v == 0.0 {
                    continue;
                }
                let fd =
                    (hct_integral(r + h, rho, sr).0 - hct_integral(r - h, rho, sr).0) / (2.0 * h);
                assert!(
                    (fd - d).abs() < 1e-6,
                    "rho {rho} sr {sr} r {r}: {d} vs {fd}"
                );
            }
        }
    }
}
