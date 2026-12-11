//! Natural Extension Reference Frame (NeRF) internal-to-Cartesian conversion
//! (Parsons et al., J. Comput. Chem. 26, 1063 (2005)).
//!
//! Given three already-placed atoms A, B, C and the internal coordinates of a new atom D
//! bonded to C — bond length r = |CD|, bond angle θ = ∠BCD and dihedral φ = ∠(A,B,C,D) —
//! D is placed as
//!
//! ```text
//! d₂ = ( −r cos θ,  r sin θ cos φ,  r sin θ sin φ )
//! b̂c = (C − B)/|C − B|,   n̂ = (AB × b̂c)/|AB × b̂c|,   M = [ b̂c, n̂ × b̂c, n̂ ]
//! D  = C + M d₂
//! ```

use super::vec3::{bond_angle, dihedral_angle, Vec3};

/// Internal coordinate triple of an atom relative to three reference atoms.
/// Angles are stored in **degrees** (input convention of all residue templates).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct InternalCoordinate {
    /// Bond length |CD| in Å.
    pub bond: f64,
    /// Bond angle ∠BCD in degrees.
    pub angle: f64,
    /// Dihedral ∠ABCD in degrees (IUPAC sign convention).
    pub torsion: f64,
}

impl InternalCoordinate {
    pub const fn new(bond: f64, angle: f64, torsion: f64) -> Self {
        Self {
            bond,
            angle,
            torsion,
        }
    }

    /// Measure the internal coordinates of `d` with respect to `a`, `b`, `c`.
    pub fn measure(a: Vec3, b: Vec3, c: Vec3, d: Vec3) -> Self {
        Self {
            bond: c.distance(d),
            angle: bond_angle(b, c, d).to_degrees(),
            torsion: dihedral_angle(a, b, c, d).to_degrees(),
        }
    }

    /// Place an atom from this internal coordinate.
    pub fn place(&self, a: Vec3, b: Vec3, c: Vec3) -> Vec3 {
        place_atom(
            a,
            b,
            c,
            self.bond,
            self.angle.to_radians(),
            self.torsion.to_radians(),
        )
    }
}

/// NeRF placement of atom D bonded to C (angles in **radians**).
#[inline]
pub fn place_atom(a: Vec3, b: Vec3, c: Vec3, bond: f64, angle: f64, torsion: f64) -> Vec3 {
    let bc = (c - b).normalized();
    let n = (b - a).cross(bc).normalized();
    let m = n.cross(bc);
    let (sa, ca) = angle.sin_cos();
    let (st, ct) = torsion.sin_cos();
    let d2 = Vec3::new(-bond * ca, bond * sa * ct, bond * sa * st);
    c + bc * d2.x + m * d2.y + n * d2.z
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nerf_roundtrip_reproduces_internal_coordinates() {
        let a = Vec3::new(0.3, -1.2, 0.5);
        let b = Vec3::new(1.1, 0.2, -0.4);
        let c = Vec3::new(2.4, 0.1, 0.3);
        for &tor in &[-179.0, -120.0, -57.0, 0.0, 33.0, 90.0, 150.0, 180.0] {
            for &ang in &[95.0, 109.5, 121.7, 150.0] {
                let ic = InternalCoordinate::new(1.458, ang, tor);
                let d = ic.place(a, b, c);
                let m = InternalCoordinate::measure(a, b, c, d);
                assert!((m.bond - 1.458).abs() < 1e-12);
                assert!((m.angle - ang).abs() < 1e-9);
                let dt = crate::math::vec3::wrap_degrees(m.torsion - tor);
                assert!(dt.abs() < 1e-9, "torsion {tor} measured {}", m.torsion);
            }
        }
    }
}
