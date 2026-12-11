//! Bonded interactions with exact analytical gradients:
//!
//! * harmonic bonds      E = k_b (r − r₀)²
//! * harmonic angles     E = k_θ (θ − θ₀)²
//! * Fourier torsions    E = Σ (V_n/2)[1 + cos(nφ − γ)]  (proper and improper)
//!
//! Dihedral gradients use the singularity-free Blondel–Karplus formulation
//! (J. Comput. Chem. 17, 1132 (1996)).

use super::{Accumulator, EnergyTerms, ForceField, TorsionTerm};
use crate::math::Vec3;

/// Harmonic bond energy and the force on atom i (force on j is the negative).
#[inline]
pub fn bond_energy_force(pi: Vec3, pj: Vec3, k: f64, r0: f64) -> (f64, Vec3) {
    let d = pi - pj;
    let r = d.norm();
    let dr = r - r0;
    let e = k * dr * dr;
    let f = d * (-2.0 * k * dr / r);
    (e, f)
}

/// Angle θ (rad) at j and its gradient with respect to (r_i, r_j, r_k).
#[inline]
pub fn angle_gradient(pi: Vec3, pj: Vec3, pk: Vec3) -> (f64, [Vec3; 3]) {
    let u = pi - pj;
    let v = pk - pj;
    let (lu, lv) = (u.norm(), v.norm());
    let cross = u.cross(v).norm();
    let dot = u.dot(v);
    let theta = cross.atan2(dot);
    let cos_t = dot / (lu * lv);
    let sin_t = (cross / (lu * lv)).max(1e-12);
    // dθ/du = (cosθ û/|u| − v/(|u||v|)) / sinθ
    let gi = (u * (cos_t / (lu * lu)) - v / (lu * lv)) / sin_t;
    let gk = (v * (cos_t / (lv * lv)) - u / (lu * lv)) / sin_t;
    (theta, [gi, -(gi + gk), gk])
}

/// Harmonic angle energy and forces.
#[inline]
pub fn angle_energy_force(pi: Vec3, pj: Vec3, pk: Vec3, k: f64, theta0: f64) -> (f64, [Vec3; 3]) {
    let (theta, g) = angle_gradient(pi, pj, pk);
    let dt = theta - theta0;
    let e = k * dt * dt;
    let de = 2.0 * k * dt;
    (e, [g[0] * -de, g[1] * -de, g[2] * -de])
}

/// IUPAC dihedral φ (rad) of i–j–k–l and its gradient (Blondel–Karplus).
#[inline]
pub fn dihedral_gradient(pi: Vec3, pj: Vec3, pk: Vec3, pl: Vec3) -> (f64, [Vec3; 4]) {
    let f = pi - pj;
    let g = pj - pk;
    let h = pl - pk;
    let a = f.cross(g);
    let b = h.cross(g);
    let (a2, b2) = (a.norm2(), b.norm2());
    let lg = g.norm();
    let cos_p = a.dot(b);
    let sin_p = b.cross(a).dot(g) / lg;
    let phi = sin_p.atan2(cos_p);
    let a2 = a2.max(1e-24);
    let b2 = b2.max(1e-24);
    let gi = a * (-lg / a2);
    let gl = b * (lg / b2);
    let fg = f.dot(g);
    let hg = h.dot(g);
    let gj = a * (lg / a2 + fg / (a2 * lg)) - b * (hg / (b2 * lg));
    let gk = b * (hg / (b2 * lg) - lg / b2) - a * (fg / (a2 * lg));
    (phi, [gi, gj, gk, gl])
}

/// Energy and dE/dφ of a single Fourier term.
#[inline]
pub fn fourier_energy(phi: f64, k: f64, n: f64, gamma: f64) -> (f64, f64) {
    let arg = n * phi - gamma;
    (k * (1.0 + arg.cos()), -k * n * arg.sin())
}

fn torsion_sum(pos: &[Vec3], forces: &mut [Vec3], terms: &[TorsionTerm]) -> f64 {
    let mut acc = Accumulator::default();
    for t in terms {
        let [i, j, k, l] = t.atoms;
        let (phi, g) = dihedral_gradient(pos[i], pos[j], pos[k], pos[l]);
        let mut e = 0.0;
        let mut de = 0.0;
        for ft in &t.terms {
            let (ei, dei) = fourier_energy(phi, ft.k, ft.n, ft.gamma);
            e += ei;
            de += dei;
        }
        acc.add(e);
        forces[i] -= g[0] * de;
        forces[j] -= g[1] * de;
        forces[k] -= g[2] * de;
        forces[l] -= g[3] * de;
    }
    acc.value()
}

/// Accumulate all bonded energies into `out` and forces into `forces`.
pub fn compute_bonded(ff: &ForceField, pos: &[Vec3], forces: &mut [Vec3], out: &mut EnergyTerms) {
    let mut acc = Accumulator::default();
    for b in &ff.bonds {
        let (e, f) = bond_energy_force(pos[b.i], pos[b.j], b.k, b.r0);
        acc.add(e);
        forces[b.i] += f;
        forces[b.j] -= f;
    }
    out.bond = acc.value();

    let mut acc = Accumulator::default();
    for a in &ff.angles {
        let (e, f) = angle_energy_force(pos[a.i], pos[a.j], pos[a.k], a.k_theta, a.theta0);
        acc.add(e);
        forces[a.i] += f[0];
        forces[a.j] += f[1];
        forces[a.k] += f[2];
    }
    out.angle = acc.value();

    out.dihedral = torsion_sum(pos, forces, &ff.propers);
    out.improper = torsion_sum(pos, forces, &ff.impropers);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::math::dihedral_angle;

    #[test]
    fn dihedral_gradient_matches_iupac_and_finite_differences() {
        let p = [
            Vec3::new(0.3, 1.1, -0.2),
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(1.5, 0.1, 0.05),
            Vec3::new(2.1, -0.7, 1.0),
        ];
        let (phi, g) = dihedral_gradient(p[0], p[1], p[2], p[3]);
        assert!((phi - dihedral_angle(p[0], p[1], p[2], p[3])).abs() < 1e-12);
        let h = 1e-6;
        for a in 0..4 {
            for ax in 0..3 {
                let mut pp = p;
                let mut pm = p;
                *pp[a].get_mut(ax) += h;
                *pm[a].get_mut(ax) -= h;
                let fd = (dihedral_angle(pp[0], pp[1], pp[2], pp[3])
                    - dihedral_angle(pm[0], pm[1], pm[2], pm[3]))
                    / (2.0 * h);
                assert!(
                    (fd - g[a].get(ax)).abs() < 1e-7,
                    "atom {a} axis {ax}: {fd} vs {}",
                    g[a].get(ax)
                );
            }
        }
    }

    #[test]
    fn angle_gradient_matches_finite_differences() {
        let p = [
            Vec3::new(1.2, 0.1, 0.0),
            Vec3::new(0.0, 0.0, 0.3),
            Vec3::new(-0.4, 1.3, 0.2),
        ];
        let (_, g) = angle_gradient(p[0], p[1], p[2]);
        let h = 1e-6;
        for a in 0..3 {
            for ax in 0..3 {
                let mut pp = p;
                let mut pm = p;
                *pp[a].get_mut(ax) += h;
                *pm[a].get_mut(ax) -= h;
                let fd = (crate::math::bond_angle(pp[0], pp[1], pp[2])
                    - crate::math::bond_angle(pm[0], pm[1], pm[2]))
                    / (2.0 * h);
                assert!((fd - g[a].get(ax)).abs() < 1e-7);
            }
        }
    }
}
