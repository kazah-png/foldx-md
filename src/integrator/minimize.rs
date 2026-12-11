//! Energy minimisers: steepest descent, FIRE and L-BFGS.
//!
//! * **FIRE** (Bitzek et al., PRL 97, 170201 (2006); FIRE 2.0 corrections of Guénolé et al.,
//!   Comput. Mater. Sci. 175, 109584 (2020)): damped inertial dynamics that mixes the velocity
//!   towards the force direction, ideal for removing the steric clashes of a freshly built chain.
//! * **L-BFGS** (Nocedal 1980): limited-memory quasi-Newton with the two-loop recursion and an
//!   Armijo backtracking line search, used to converge tightly to a local minimum.
//! * **Steepest descent** with adaptive step length as a robust fallback.

use crate::forcefield::{max_force, ForceField, NeighborList};
use crate::math::Vec3;

/// Outcome of a minimisation.
#[derive(Clone, Copy, Debug)]
pub struct MinimizationReport {
    pub method: &'static str,
    pub iterations: usize,
    pub initial_energy: f64,
    pub final_energy: f64,
    pub max_force: f64,
    pub converged: bool,
}

/// FIRE parameters (unit masses; dt in arbitrary time units, F in kcal/mol/Å, x in Å).
#[derive(Clone, Copy, Debug)]
pub struct FireSettings {
    pub max_steps: usize,
    /// Convergence: largest per-atom force below this value (kcal/mol/Å).
    pub force_tolerance: f64,
    pub dt_start: f64,
    pub dt_max: f64,
    pub dt_min: f64,
    /// Maximum displacement of any atom per step (Å).
    pub max_displacement: f64,
    pub n_min: usize,
    pub f_inc: f64,
    pub f_dec: f64,
    pub alpha_start: f64,
    pub f_alpha: f64,
}

impl Default for FireSettings {
    fn default() -> Self {
        Self {
            max_steps: 5000,
            force_tolerance: 1.0,
            dt_start: 0.01,
            dt_max: 0.05,
            dt_min: 1e-4,
            max_displacement: 0.1,
            n_min: 5,
            f_inc: 1.1,
            f_dec: 0.5,
            alpha_start: 0.1,
            f_alpha: 0.99,
        }
    }
}

fn dot(a: &[Vec3], b: &[Vec3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x.dot(*y)).sum()
}

fn norm(a: &[Vec3]) -> f64 {
    dot(a, a).sqrt()
}

/// FIRE minimisation of `pos` in place.
pub fn fire(
    ff: &ForceField,
    pos: &mut [Vec3],
    nl: &mut NeighborList,
    s: &FireSettings,
) -> MinimizationReport {
    let n = pos.len();
    let mut f = vec![Vec3::ZERO; n];
    let mut v = vec![Vec3::ZERO; n];
    let mut e = ff.compute(pos, nl, &mut f).total();
    let e0 = e;
    let mut dt = s.dt_start;
    let mut alpha = s.alpha_start;
    let mut n_pos = 0usize;
    let mut it = 0;
    let mut fmax = max_force(&f);
    let mut backup = pos.to_vec();
    while it < s.max_steps && fmax > s.force_tolerance {
        it += 1;
        let p = dot(&f, &v);
        if p > 0.0 {
            n_pos += 1;
            if n_pos > s.n_min {
                dt = (dt * s.f_inc).min(s.dt_max);
                alpha *= s.f_alpha;
            }
        } else {
            n_pos = 0;
            dt = (dt * s.f_dec).max(s.dt_min);
            alpha = s.alpha_start;
            for (x, vi) in pos.iter_mut().zip(&v) {
                *x -= *vi * (0.5 * dt);
            }
            v.iter_mut().for_each(|vi| *vi = Vec3::ZERO);
        }
        // Semi-implicit Euler with FIRE velocity mixing.
        for (vi, fi) in v.iter_mut().zip(&f) {
            *vi += *fi * dt;
        }
        let (vn, fnorm) = (norm(&v), norm(&f));
        if fnorm > 0.0 {
            for (vi, fi) in v.iter_mut().zip(&f) {
                *vi = *vi * (1.0 - alpha) + *fi * (alpha * vn / fnorm);
            }
        }
        // Cap the step: rescaling the velocity itself keeps the inertia bounded when the
        // forces are enormous (overlapping atoms in a freshly built structure).
        let max_dx = v.iter().map(|vi| vi.norm() * dt).fold(0.0, f64::max);
        if max_dx > s.max_displacement {
            let scale = s.max_displacement / max_dx;
            v.iter_mut().for_each(|vi| *vi *= scale);
        }
        backup.copy_from_slice(pos);
        for (x, vi) in pos.iter_mut().zip(&v) {
            *x += *vi * dt;
        }
        let e_new = ff.compute(pos, nl, &mut f).total();
        if !e_new.is_finite() {
            // Reject a non-finite step: restore, quench and shrink the time step.
            pos.copy_from_slice(&backup);
            v.iter_mut().for_each(|vi| *vi = Vec3::ZERO);
            dt = (dt * s.f_dec).max(s.dt_min);
            e = ff.compute(pos, nl, &mut f).total();
        } else {
            e = e_new;
        }
        fmax = max_force(&f);
    }
    MinimizationReport {
        method: "FIRE",
        iterations: it,
        initial_energy: e0,
        final_energy: e,
        max_force: fmax,
        converged: fmax <= s.force_tolerance,
    }
}

/// Steepest descent with adaptive step size (step capped at `max_step` Å per atom).
pub fn steepest_descent(
    ff: &ForceField,
    pos: &mut [Vec3],
    nl: &mut NeighborList,
    max_steps: usize,
    force_tolerance: f64,
) -> MinimizationReport {
    let n = pos.len();
    let mut f = vec![Vec3::ZERO; n];
    let mut e = ff.compute(pos, nl, &mut f).total();
    let e0 = e;
    let mut step = 0.01;
    let mut trial = pos.to_vec();
    let mut ft = vec![Vec3::ZERO; n];
    let mut it = 0;
    let mut fmax = max_force(&f);
    while it < max_steps && fmax > force_tolerance {
        it += 1;
        for i in 0..n {
            trial[i] = pos[i] + f[i] * (step / fmax);
        }
        let et = ff.compute(&trial, nl, &mut ft).total();
        if et < e {
            pos.copy_from_slice(&trial);
            std::mem::swap(&mut f, &mut ft);
            e = et;
            fmax = max_force(&f);
            step = (step * 1.2).min(0.2);
        } else {
            step *= 0.5;
            if step < 1e-10 {
                break;
            }
        }
    }
    MinimizationReport {
        method: "steepest-descent",
        iterations: it,
        initial_energy: e0,
        final_energy: e,
        max_force: fmax,
        converged: fmax <= force_tolerance,
    }
}

/// L-BFGS minimisation (history `m`, per-atom step cap `max_step` Å).
pub fn lbfgs(
    ff: &ForceField,
    pos: &mut [Vec3],
    nl: &mut NeighborList,
    max_steps: usize,
    force_tolerance: f64,
) -> MinimizationReport {
    const M: usize = 10;
    const MAX_STEP: f64 = 0.2;
    const C1: f64 = 1e-4;
    let n = pos.len();
    let mut f = vec![Vec3::ZERO; n];
    let mut e = ff.compute(pos, nl, &mut f).total();
    let e0 = e;
    // gradient g = −F
    let mut g: Vec<Vec3> = f.iter().map(|x| -*x).collect();
    let mut s_hist: Vec<Vec<Vec3>> = Vec::new();
    let mut y_hist: Vec<Vec<Vec3>> = Vec::new();
    let mut rho_hist: Vec<f64> = Vec::new();
    let mut trial = vec![Vec3::ZERO; n];
    let mut ft = vec![Vec3::ZERO; n];
    let mut fmax = max_force(&f);
    let mut it = 0;
    while it < max_steps && fmax > force_tolerance {
        it += 1;
        // Two-loop recursion: d = −H g
        let mut q = g.clone();
        let k = s_hist.len();
        let mut alphas = vec![0.0; k];
        for idx in (0..k).rev() {
            let a = rho_hist[idx] * dot(&s_hist[idx], &q);
            alphas[idx] = a;
            for (qi, yi) in q.iter_mut().zip(&y_hist[idx]) {
                *qi -= *yi * a;
            }
        }
        let gamma = if k > 0 {
            dot(&s_hist[k - 1], &y_hist[k - 1]) / dot(&y_hist[k - 1], &y_hist[k - 1])
        } else {
            0.01 / fmax.max(1e-12)
        };
        for qi in q.iter_mut() {
            *qi *= gamma;
        }
        for idx in 0..k {
            let b = rho_hist[idx] * dot(&y_hist[idx], &q);
            for (qi, si) in q.iter_mut().zip(&s_hist[idx]) {
                *qi += *si * (alphas[idx] - b);
            }
        }
        let mut d: Vec<Vec3> = q.iter().map(|x| -*x).collect();
        let mut slope = dot(&d, &g);
        if slope >= 0.0 {
            // Not a descent direction: reset to steepest descent.
            s_hist.clear();
            y_hist.clear();
            rho_hist.clear();
            d = f.clone();
            let scale = 0.01 / fmax.max(1e-12);
            d.iter_mut().for_each(|x| *x *= scale);
            slope = dot(&d, &g);
        }
        let dmax = d.iter().map(|x| x.norm()).fold(0.0, f64::max);
        if dmax > MAX_STEP {
            let sc = MAX_STEP / dmax;
            d.iter_mut().for_each(|x| *x *= sc);
            slope *= sc;
        }
        // Armijo backtracking.
        let mut step = 1.0;
        let mut accepted = false;
        let mut et = e;
        for _ in 0..30 {
            for i in 0..n {
                trial[i] = pos[i] + d[i] * step;
            }
            et = ff.compute(&trial, nl, &mut ft).total();
            if et <= e + C1 * step * slope {
                accepted = true;
                break;
            }
            step *= 0.5;
        }
        if !accepted {
            if s_hist.is_empty() {
                break; // line search failed even along steepest descent: at numerical minimum
            }
            s_hist.clear();
            y_hist.clear();
            rho_hist.clear();
            continue;
        }
        let s_vec: Vec<Vec3> = d.iter().map(|x| *x * step).collect();
        let g_new: Vec<Vec3> = ft.iter().map(|x| -*x).collect();
        let y_vec: Vec<Vec3> = g_new.iter().zip(&g).map(|(a, b)| *a - *b).collect();
        let sy = dot(&s_vec, &y_vec);
        pos.copy_from_slice(&trial);
        std::mem::swap(&mut f, &mut ft);
        g = g_new;
        e = et;
        fmax = max_force(&f);
        if sy > 1e-12 {
            if s_hist.len() == M {
                s_hist.remove(0);
                y_hist.remove(0);
                rho_hist.remove(0);
            }
            s_hist.push(s_vec);
            y_hist.push(y_vec);
            rho_hist.push(1.0 / sy);
        }
    }
    MinimizationReport {
        method: "L-BFGS",
        iterations: it,
        initial_energy: e0,
        final_energy: e,
        max_force: fmax,
        converged: fmax <= force_tolerance,
    }
}
