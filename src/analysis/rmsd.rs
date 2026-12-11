//! Optimal rigid-body superposition (Kabsch problem) solved with Horn's quaternion method
//! (Davenport q-method): the optimal rotation is the unit quaternion maximising qᵀNq, i.e. the
//! eigenvector of the 4×4 symmetric "key matrix" N with the largest eigenvalue. The eigenproblem is
//! solved with cyclic Jacobi rotations, which is unconditionally stable and never yields an
//! improper rotation (reflection).

use crate::math::{Mat3, Vec3};

/// Result of a superposition of `mobile` onto `target`: x' = R (x − c_mobile) + c_target.
#[derive(Clone, Copy, Debug)]
pub struct Superposition {
    pub rotation: Mat3,
    pub mobile_center: Vec3,
    pub target_center: Vec3,
    pub rmsd: f64,
}

impl Superposition {
    pub fn apply(&self, x: Vec3) -> Vec3 {
        self.rotation * (x - self.mobile_center) + self.target_center
    }
}

/// Unweighted centroid.
pub fn centroid(p: &[Vec3]) -> Vec3 {
    let mut c = Vec3::ZERO;
    for x in p {
        c += *x;
    }
    c / p.len() as f64
}

/// Eigen-decomposition of a symmetric 4×4 matrix by cyclic Jacobi rotations.
/// Returns (eigenvalues, eigenvectors as columns).
pub fn jacobi_eigen4(mut a: [[f64; 4]; 4]) -> ([f64; 4], [[f64; 4]; 4]) {
    let mut v = [[0.0; 4]; 4];
    for (i, row) in v.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    for _sweep in 0..100 {
        let off: f64 = (0..4)
            .flat_map(|i| (0..4).map(move |j| (i, j)))
            .filter(|(i, j)| i != j)
            .map(|(i, j)| a[i][j] * a[i][j])
            .sum();
        let scale: f64 = (0..4).map(|i| a[i][i] * a[i][i]).sum::<f64>().max(1e-300);
        if off <= 1e-30 * scale || off < 1e-300 {
            break;
        }
        for p in 0..3 {
            for q in p + 1..4 {
                if a[p][q].abs() < 1e-300 {
                    continue;
                }
                let theta = (a[q][q] - a[p][p]) / (2.0 * a[p][q]);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..4 {
                    let akp = a[k][p];
                    let akq = a[k][q];
                    a[k][p] = c * akp - s * akq;
                    a[k][q] = s * akp + c * akq;
                }
                for k in 0..4 {
                    let apk = a[p][k];
                    let aqk = a[q][k];
                    a[p][k] = c * apk - s * aqk;
                    a[q][k] = s * apk + c * aqk;
                }
                for k in 0..4 {
                    let vkp = v[k][p];
                    let vkq = v[k][q];
                    v[k][p] = c * vkp - s * vkq;
                    v[k][q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ([a[0][0], a[1][1], a[2][2], a[3][3]], v)
}

/// Optimal superposition of `mobile` onto `target` (equal-weight points).
pub fn superpose(mobile: &[Vec3], target: &[Vec3]) -> Superposition {
    assert_eq!(
        mobile.len(),
        target.len(),
        "point sets must have equal size"
    );
    assert!(!mobile.is_empty(), "empty point sets");
    let cm = centroid(mobile);
    let ct = centroid(target);
    // Correlation matrix S_ab = Σ x_a y_b (x: mobile, y: target, centred).
    let mut s = [[0.0; 3]; 3];
    for (x, y) in mobile.iter().zip(target) {
        let a = *x - cm;
        let b = *y - ct;
        for i in 0..3 {
            for j in 0..3 {
                s[i][j] += a.get(i) * b.get(j);
            }
        }
    }
    let [[sxx, sxy, sxz], [syx, syy, syz], [szx, szy, szz]] = s;
    let n = [
        [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
        [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
        [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
        [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
    ];
    let (vals, vecs) = jacobi_eigen4(n);
    let mut best = 0;
    for k in 1..4 {
        if vals[k] > vals[best] {
            best = k;
        }
    }
    let q = [vecs[0][best], vecs[1][best], vecs[2][best], vecs[3][best]];
    let rotation = Mat3::from_quaternion(q);
    let mut sup = Superposition {
        rotation,
        mobile_center: cm,
        target_center: ct,
        rmsd: 0.0,
    };
    // Explicit RMSD after superposition (avoids cancellation in the eigenvalue formula).
    let mut ss = 0.0;
    for (x, y) in mobile.iter().zip(target) {
        ss += sup.apply(*x).distance2(*y);
    }
    sup.rmsd = (ss / mobile.len() as f64).sqrt();
    sup
}

/// Minimum RMSD between two conformations after optimal superposition.
pub fn kabsch_rmsd(mobile: &[Vec3], target: &[Vec3]) -> f64 {
    superpose(mobile, target).rmsd
}

/// RMSD without superposition.
pub fn raw_rmsd(a: &[Vec3], b: &[Vec3]) -> f64 {
    let ss: f64 = a.iter().zip(b).map(|(x, y)| x.distance2(*y)).sum();
    (ss / a.len() as f64).sqrt()
}

/// Radius of gyration; mass-weighted if `masses` is given.
pub fn radius_of_gyration(pos: &[Vec3], masses: Option<&[f64]>) -> f64 {
    let w = |i: usize| masses.map_or(1.0, |m| m[i]);
    let mut c = Vec3::ZERO;
    let mut wt = 0.0;
    for (i, p) in pos.iter().enumerate() {
        c += *p * w(i);
        wt += w(i);
    }
    c /= wt;
    let mut s = 0.0;
    for (i, p) in pos.iter().enumerate() {
        s += w(i) * p.distance2(c);
    }
    (s / wt).sqrt()
}
