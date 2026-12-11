//! Directional backbone hydrogen-bond potential N–H···O=C.
//!
//! DREIDING-style 12-10 radial term on the donor–acceptor (N···O) distance R, modulated by the
//! cos⁴ of the D–H···A angle θ (only for θ > 90°, i.e. cos θ < 0) and a C²-continuous quintic
//! switch S(R) between r_on and r_off:
//!
//! U_hb = D_hb [5 (R_hb/R)¹² − 6 (R_hb/R)¹⁰] · cos⁴θ · S(R)
//!
//! S(x) = 1 − 10x³ + 15x⁴ − 6x⁵ with x = (R − r_on)/(r_off − r_on).
//!
//! The term complements the electrostatic interaction of the polar-hydrogen charge model and
//! provides the cooperative stabilisation of α-helices and β-sheets.

use super::{Accumulator, EnergyTerms, ForceField};
use crate::math::Vec3;

/// Quintic switching function and its derivative with respect to R.
#[inline]
pub fn switch(r: f64, r_on: f64, r_off: f64) -> (f64, f64) {
    if r <= r_on {
        (1.0, 0.0)
    } else if r >= r_off {
        (0.0, 0.0)
    } else {
        let w = r_off - r_on;
        let x = (r - r_on) / w;
        let x2 = x * x;
        let x3 = x2 * x;
        let s = 1.0 - 10.0 * x3 + 15.0 * x3 * x - 6.0 * x3 * x2;
        let ds = (-30.0 * x2 + 60.0 * x3 - 30.0 * x3 * x) / w;
        (s, ds)
    }
}

/// Energy of one donor/acceptor pair and the gradients w.r.t. (N, H, O).
#[inline]
pub fn hbond_pair(
    n: Vec3,
    h: Vec3,
    o: Vec3,
    depth: f64,
    r0: f64,
    r_on: f64,
    r_off: f64,
) -> Option<(f64, [Vec3; 3])> {
    let dno = o - n;
    let r = dno.norm();
    if r >= r_off {
        return None;
    }
    let u = n - h;
    let v = o - h;
    let (lu, lv) = (u.norm(), v.norm());
    let cos_t = u.dot(v) / (lu * lv);
    if cos_t >= 0.0 {
        return None;
    }
    let q2 = (r0 / r) * (r0 / r);
    let q10 = q2 * q2 * q2 * q2 * q2;
    let q12 = q10 * q2;
    let er = depth * (5.0 * q12 - 6.0 * q10);
    let der = depth * (-60.0 * q12 + 60.0 * q10) / r;
    let (s, ds) = switch(r, r_on, r_off);
    let c2 = cos_t * cos_t;
    let ang = c2 * c2;
    let dang = 4.0 * c2 * cos_t;
    let e = er * s * ang;
    // radial part
    let de_dr = (der * s + er * ds) * ang;
    let g_o_rad = dno * (de_dr / r);
    // angular part: d cosθ / du and d cosθ / dv
    let de_dc = er * s * dang;
    let dc_du = v / (lu * lv) - u * (cos_t / (lu * lu));
    let dc_dv = u / (lu * lv) - v * (cos_t / (lv * lv));
    let g_n = -g_o_rad + dc_du * de_dc;
    let g_o = g_o_rad + dc_dv * de_dc;
    let g_h = -(dc_du + dc_dv) * de_dc;
    Some((e, [g_n, g_h, g_o]))
}

/// Accumulate the backbone H-bond energy and forces.
pub fn compute_hbonds(ff: &ForceField, pos: &[Vec3], forces: &mut [Vec3], out: &mut EnergyTerms) {
    let p = ff.settings.hbond;
    let mut acc = Accumulator::default();
    if !ff.settings.use_hbond {
        out.hbond = 0.0;
        return;
    }
    let roff2 = p.r_off * p.r_off;
    for d in &ff.donors {
        for a in &ff.acceptors {
            if d.residue.abs_diff(a.residue) < p.min_separation {
                continue;
            }
            if pos[d.n].distance2(pos[a.o]) >= roff2 {
                continue;
            }
            if let Some((e, g)) =
                hbond_pair(pos[d.n], pos[d.h], pos[a.o], p.depth, p.r0, p.r_on, p.r_off)
            {
                acc.add(e);
                forces[d.n] -= g[0];
                forces[d.h] -= g[1];
                forces[a.o] -= g[2];
            }
        }
    }
    out.hbond = acc.value();
}
