//! Equilibrium thermodynamics from replica-exchange samples: binless WHAM / MBAR reweighting.
//!
//! Replica k samples the canonical ensemble at inverse temperature β_k = 1/(k_B T_k) and
//! contributes N_k potential energies. The binless weighted-histogram equations (Kumar et al.
//! 1992; Shirts & Chodera 2008, MBAR for a temperature ladder) are solved self-consistently for
//! the dimensionless free energies f_k = −ln Z_k:
//!
//! ```text
//! f_k = −ln Σ_n exp(−β_k E_n) / Σ_j N_j exp(f_j − β_j E_n)
//! ```
//!
//! where n runs over all pooled samples. The canonical average of any observable A at an
//! arbitrary inverse temperature β (inside the sampled range) is then
//!
//! ```text
//! ⟨A⟩_β = Σ_n w_n A_n,    w_n ∝ exp(−β E_n) / Σ_j N_j exp(f_j − β_j E_n)
//! ```
//!
//! and the configurational heat capacity is C_v(T) = (⟨E²⟩ − ⟨E⟩²) / (k_B T²).
//! Everything is evaluated in the log domain (log-sum-exp), so energies of hundreds of kcal/mol
//! at β ≈ 1.7 mol/kcal cannot overflow.
//!
//! Caveat: torsional Monte Carlo samples the Boltzmann distribution in dihedral space with rigid
//! bond lengths and angles (no Fixman/Jacobian correction), so C_v is the configurational heat
//! capacity of that torsion-space model.

use crate::forcefield::parameters::BOLTZMANN;
use crate::FoldxError;

/// Numerically stable ln Σ exp(x_i). Returns −∞ for an empty slice.
pub fn log_sum_exp(x: &[f64]) -> f64 {
    let m = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !m.is_finite() {
        return m;
    }
    m + x.iter().map(|v| (v - m).exp()).sum::<f64>().ln()
}

/// Solved WHAM / MBAR estimator over a temperature ladder.
#[derive(Clone, Debug)]
pub struct Wham {
    temperatures: Vec<f64>,
    counts: Vec<usize>,
    /// Pooled energies, temperature-major (all samples of T_0, then T_1, …).
    energies: Vec<f64>,
    /// ln Σ_j N_j exp(f_j − β_j E_n) for every pooled sample.
    log_denominator: Vec<f64>,
    /// Dimensionless free energies f_k = −ln Z_k, shifted so that f_0 = 0.
    free_energies: Vec<f64>,
    /// Self-consistent iterations performed.
    pub iterations: usize,
    /// Whether max |Δf| fell below the tolerance.
    pub converged: bool,
}

/// Concatenate per-temperature observables into the pooled (temperature-major) order used by
/// [`Wham`].
pub fn pooled(per_temperature: &[Vec<f64>]) -> Vec<f64> {
    per_temperature.iter().flatten().copied().collect()
}

impl Wham {
    /// Solve the WHAM equations. `energies[k]` holds the potential energies (kcal/mol) sampled at
    /// `temperatures[k]` (K). Temperatures with no samples are allowed and simply carry no data.
    pub fn new(temperatures: &[f64], energies: &[Vec<f64>]) -> Result<Self, FoldxError> {
        Self::with_tolerance(temperatures, energies, 1e-10, 100_000)
    }

    pub fn with_tolerance(
        temperatures: &[f64],
        energies: &[Vec<f64>],
        tolerance: f64,
        max_iterations: usize,
    ) -> Result<Self, FoldxError> {
        if temperatures.len() != energies.len() || temperatures.is_empty() {
            return Err(FoldxError::new(
                "WHAM: one energy series per temperature is required",
            ));
        }
        if temperatures.iter().any(|&t| !t.is_finite() || t <= 0.0) {
            return Err(FoldxError::new("WHAM: temperatures must be positive"));
        }
        let counts: Vec<usize> = energies.iter().map(Vec::len).collect();
        let pooled_e = pooled(energies);
        if pooled_e.is_empty() {
            return Err(FoldxError::new("WHAM: no samples"));
        }
        if pooled_e.iter().any(|e| !e.is_finite()) {
            return Err(FoldxError::new("WHAM: non-finite energy sample"));
        }
        let betas: Vec<f64> = temperatures
            .iter()
            .map(|&t| 1.0 / (BOLTZMANN * t))
            .collect();
        let active: Vec<usize> = (0..temperatures.len()).filter(|&k| counts[k] > 0).collect();
        let log_n: Vec<f64> = counts
            .iter()
            .map(|&c| if c > 0 { (c as f64).ln() } else { 0.0 })
            .collect();
        let nk = temperatures.len();
        let mut f = vec![0.0; nk];
        let mut log_den = vec![0.0; pooled_e.len()];
        let mut terms = vec![0.0; active.len()];
        let mut buf = vec![0.0; pooled_e.len()];
        let (mut iterations, mut converged) = (0, false);
        while iterations < max_iterations {
            iterations += 1;
            for (n, &e) in pooled_e.iter().enumerate() {
                for (slot, &k) in terms.iter_mut().zip(&active) {
                    *slot = log_n[k] + f[k] - betas[k] * e;
                }
                log_den[n] = log_sum_exp(&terms);
            }
            let mut f_new = vec![0.0; nk];
            for k in 0..nk {
                for (n, &e) in pooled_e.iter().enumerate() {
                    buf[n] = -betas[k] * e - log_den[n];
                }
                f_new[k] = -log_sum_exp(&buf);
            }
            let shift = f_new[0];
            f_new.iter_mut().for_each(|v| *v -= shift);
            let diff = f_new
                .iter()
                .zip(&f)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max);
            f = f_new;
            if diff < tolerance {
                converged = true;
                break;
            }
        }
        // Final denominators consistent with the converged f.
        for (n, &e) in pooled_e.iter().enumerate() {
            for (slot, &k) in terms.iter_mut().zip(&active) {
                *slot = log_n[k] + f[k] - betas[k] * e;
            }
            log_den[n] = log_sum_exp(&terms);
        }
        Ok(Self {
            temperatures: temperatures.to_vec(),
            counts,
            energies: pooled_e,
            log_denominator: log_den,
            free_energies: f,
            iterations,
            converged,
        })
    }

    pub fn temperatures(&self) -> &[f64] {
        &self.temperatures
    }

    /// Samples contributed by each temperature.
    pub fn counts(&self) -> &[usize] {
        &self.counts
    }

    /// Total number of pooled samples (the length every pooled observable must have).
    pub fn n_samples(&self) -> usize {
        self.energies.len()
    }

    /// Dimensionless free energies f_k = −ln(Z_k / Z_0).
    pub fn free_energies(&self) -> &[f64] {
        &self.free_energies
    }

    /// Normalised weights w_n (Σ w_n = 1) of every pooled sample at temperature `t` (K).
    pub fn weights(&self, t: f64) -> Vec<f64> {
        let beta = 1.0 / (BOLTZMANN * t);
        let logw: Vec<f64> = self
            .energies
            .iter()
            .zip(&self.log_denominator)
            .map(|(&e, &d)| -beta * e - d)
            .collect();
        let norm = log_sum_exp(&logw);
        logw.iter().map(|l| (l - norm).exp()).collect()
    }

    /// Canonical average of a pooled observable at temperature `t`.
    pub fn expectation(&self, t: f64, observable: &[f64]) -> f64 {
        assert_eq!(observable.len(), self.energies.len(), "pooled length");
        let w = self.weights(t);
        w.iter().zip(observable).map(|(a, b)| a * b).sum()
    }

    /// ⟨E⟩ (kcal/mol) at temperature `t`.
    pub fn mean_energy(&self, t: f64) -> f64 {
        self.expectation(t, &self.energies)
    }

    /// Configurational heat capacity C_v = (⟨E²⟩ − ⟨E⟩²)/(k_B T²) in kcal mol⁻¹ K⁻¹.
    pub fn heat_capacity(&self, t: f64) -> f64 {
        let w = self.weights(t);
        let m: f64 = w.iter().zip(&self.energies).map(|(a, e)| a * e).sum();
        let var: f64 = w
            .iter()
            .zip(&self.energies)
            .map(|(a, e)| a * (e - m) * (e - m))
            .sum();
        var / (BOLTZMANN * t * t)
    }

    /// Kish effective sample size 1/Σ w_n² at temperature `t`: a reweighting-quality diagnostic
    /// (small values mean the temperature is poorly covered by the ladder).
    pub fn effective_samples(&self, t: f64) -> f64 {
        1.0 / self.weights(t).iter().map(|w| w * w).sum::<f64>()
    }
}

/// One row of a reweighted thermodynamic profile.
#[derive(Clone, Debug)]
pub struct ThermoPoint {
    pub temperature: f64,
    pub energy: f64,
    pub heat_capacity: f64,
    /// Reweighted averages of the observables passed to [`profile`], in the same order.
    pub observables: Vec<f64>,
    pub effective_samples: f64,
}

/// Reweight onto `n_points` evenly spaced temperatures spanning the ladder.
pub fn profile(wham: &Wham, observables: &[Vec<f64>], n_points: usize) -> Vec<ThermoPoint> {
    let (t0, t1) = wham
        .temperatures()
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &t| {
            (a.min(t), b.max(t))
        });
    let n = n_points.max(2);
    (0..n)
        .map(|i| {
            let t = t0 + (t1 - t0) * i as f64 / (n - 1) as f64;
            let w = wham.weights(t);
            let avg = |a: &[f64]| -> f64 { w.iter().zip(a).map(|(x, y)| x * y).sum() };
            let m = avg(&wham.energies);
            let var: f64 = w
                .iter()
                .zip(&wham.energies)
                .map(|(x, e)| x * (e - m) * (e - m))
                .sum();
            ThermoPoint {
                temperature: t,
                energy: m,
                heat_capacity: var / (BOLTZMANN * t * t),
                observables: observables.iter().map(|o| avg(o)).collect(),
                effective_samples: 1.0 / w.iter().map(|x| x * x).sum::<f64>(),
            }
        })
        .collect()
}

/// Block-averaging standard errors of a reweighted profile.
///
/// Every series is split into `n_blocks` contiguous blocks in simulation time (block b of every
/// temperature covers the same fraction of the run, so replica exchange keeps blocks consistent).
/// WHAM is solved independently on each block, and the standard error of the mean over blocks,
/// s/√B, is returned for every grid point as a [`ThermoPoint`] whose fields hold errors (the
/// `temperature` field holds the grid temperature itself). Blocks much longer than the
/// autocorrelation time give honest errors for correlated Monte Carlo data.
pub fn block_errors(
    temperatures: &[f64],
    energies: &[Vec<f64>],
    observables: &[Vec<Vec<f64>>],
    n_blocks: usize,
    n_points: usize,
) -> Result<Vec<ThermoPoint>, FoldxError> {
    if n_blocks < 2 {
        return Err(FoldxError::new(
            "block_errors: at least two blocks are required",
        ));
    }
    let block = |series: &[f64], b: usize| -> Vec<f64> {
        let n = series.len();
        series[b * n / n_blocks..(b + 1) * n / n_blocks].to_vec()
    };
    let mut profiles = Vec::with_capacity(n_blocks);
    for b in 0..n_blocks {
        let e: Vec<Vec<f64>> = energies.iter().map(|s| block(s, b)).collect();
        let w = Wham::new(temperatures, &e)?;
        let obs: Vec<Vec<f64>> = observables
            .iter()
            .map(|per_t| pooled(&per_t.iter().map(|s| block(s, b)).collect::<Vec<_>>()))
            .collect();
        profiles.push(profile(&w, &obs, n_points));
    }
    let nb = n_blocks as f64;
    let sem = |vals: Vec<f64>| -> f64 {
        let m = vals.iter().sum::<f64>() / nb;
        let var = vals.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (nb - 1.0);
        (var / nb).sqrt()
    };
    let n_obs = observables.len();
    Ok((0..profiles[0].len())
        .map(|i| ThermoPoint {
            temperature: profiles[0][i].temperature,
            energy: sem(profiles.iter().map(|p| p[i].energy).collect()),
            heat_capacity: sem(profiles.iter().map(|p| p[i].heat_capacity).collect()),
            observables: (0..n_obs)
                .map(|o| sem(profiles.iter().map(|p| p[i].observables[o]).collect()))
                .collect(),
            effective_samples: profiles.iter().map(|p| p[i].effective_samples).sum(),
        })
        .collect())
}

/// Temperature of the heat-capacity maximum, refined by a parabola through the three grid points
/// around the peak. `None` if the maximum lies on the boundary of the profile (no interior peak).
pub fn heat_capacity_peak(points: &[ThermoPoint]) -> Option<f64> {
    let k = points
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.heat_capacity.total_cmp(&b.1.heat_capacity))?
        .0;
    if k == 0 || k + 1 >= points.len() {
        return None;
    }
    let (y0, y1, y2) = (
        points[k - 1].heat_capacity,
        points[k].heat_capacity,
        points[k + 1].heat_capacity,
    );
    let h = points[k + 1].temperature - points[k].temperature;
    let denom = y0 - 2.0 * y1 + y2;
    let off = if denom.abs() > 0.0 {
        0.5 * (y0 - y2) / denom
    } else {
        0.0
    };
    Some(points[k].temperature + off.clamp(-1.0, 1.0) * h)
}

/// First temperature at which observable `index` crosses `level` (linear interpolation).
pub fn crossing(points: &[ThermoPoint], index: usize, level: f64) -> Option<f64> {
    points.windows(2).find_map(|w| {
        let (a, b) = (w[0].observables[index], w[1].observables[index]);
        if (a - level) * (b - level) <= 0.0 && a != b {
            let t = (level - a) / (b - a);
            Some(w[0].temperature + t * (w[1].temperature - w[0].temperature))
        } else {
            None
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn log_sum_exp_is_stable() {
        assert!((log_sum_exp(&[1000.0, 1000.0]) - (1000.0 + 2f64.ln())).abs() < 1e-12);
        assert!((log_sum_exp(&[-1000.0, -1000.0]) - (-1000.0 + 2f64.ln())).abs() < 1e-12);
        assert_eq!(log_sum_exp(&[]), f64::NEG_INFINITY);
    }

    #[test]
    fn single_temperature_reproduces_the_sample_mean() {
        let e = vec![vec![-3.0, 1.0, 2.5, -0.5, 4.0]];
        let w = Wham::new(&[300.0], &e).unwrap();
        let mean = e[0].iter().sum::<f64>() / 5.0;
        assert!((w.mean_energy(300.0) - mean).abs() < 1e-12);
        assert!((w.effective_samples(300.0) - 5.0).abs() < 1e-9);
    }

    #[test]
    fn rejects_bad_input() {
        assert!(Wham::new(&[300.0, 310.0], &[vec![1.0]]).is_err());
        assert!(Wham::new(&[300.0], &[vec![]]).is_err());
        assert!(Wham::new(&[-1.0], &[vec![1.0]]).is_err());
    }

    #[test]
    fn parabolic_peak_refinement() {
        let pts: Vec<ThermoPoint> = (0..21)
            .map(|i| {
                let t = 300.0 + 5.0 * i as f64;
                ThermoPoint {
                    temperature: t,
                    energy: 0.0,
                    heat_capacity: 10.0 - (t - 342.0).powi(2) / 100.0,
                    observables: vec![1.0 - (t - 300.0) / 100.0],
                    effective_samples: 1.0,
                }
            })
            .collect();
        assert!((heat_capacity_peak(&pts).unwrap() - 342.0).abs() < 1e-9);
        assert!((crossing(&pts, 0, 0.5).unwrap() - 350.0).abs() < 1e-9);
    }
}
