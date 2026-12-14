//! Non-bonded interactions: Lennard-Jones 12-6 + Coulomb with an implicit-solvent dielectric,
//! shifted-force truncation at r_c, Verlet neighbour lists built with a spatial cell list, and
//! separately evaluated (unshifted, scaled) 1-4 pairs.
//!
//! Shifted-force truncation of a pair potential u(r):
//!
//! u_sf(r) = u(r) − u(r_c) − (r − r_c)·u′(r_c)   for r < r_c, 0 otherwise,
//!
//! makes both energy and force continuous at the cut-off, which keeps NVE dynamics symplectic
//! in practice and keeps finite-difference gradient checks exact.

use super::parameters::{Dielectric, COULOMB_CONSTANT};
use super::{Accumulator, EnergyTerms, ForceField};
use crate::math::Vec3;
use crate::parallel;

/// Verlet neighbour list (pairs within r_c + skin), rebuilt automatically when any atom has
/// moved more than skin/2 since the last build.
///
/// When the whole molecule fits inside r_c + skin (always the case with Generalized Born, whose
/// cut-off is effectively infinite) the list holds *every* non-excluded pair and is flagged
/// complete. It then stays valid however far atoms move, as long as the bounding-box diagonal
/// remains below r_c + skin, so the O(N²) rebuilds triggered by large Monte Carlo pivot moves are
/// skipped.
#[derive(Clone, Debug)]
pub struct NeighborList {
    pub cutoff: f64,
    pub skin: f64,
    pairs: Vec<[u32; 2]>,
    reference: Vec<Vec3>,
    cells: Vec<Vec<u32>>,
    builds: usize,
    complete: bool,
}

/// Length of the diagonal of the axis-aligned bounding box of `pos`.
fn bbox_diagonal(pos: &[Vec3]) -> f64 {
    let Some(&first) = pos.first() else {
        return 0.0;
    };
    let (mut lo, mut hi) = (first, first);
    for p in pos {
        lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
        hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
    }
    (hi - lo).norm()
}

impl NeighborList {
    pub fn new(cutoff: f64, skin: f64) -> Self {
        Self {
            cutoff,
            skin,
            pairs: Vec::new(),
            reference: Vec::new(),
            cells: Vec::new(),
            builds: 0,
            complete: false,
        }
    }

    /// Candidate pairs (i < j) within r_c + skin, excluding 1-2 / 1-3 / 1-4 partners.
    pub fn pairs(&self) -> &[[u32; 2]] {
        &self.pairs
    }

    /// Number of (re)builds performed so far.
    pub fn builds(&self) -> usize {
        self.builds
    }

    /// Whether the last build contained every non-excluded pair (molecule inside r_c + skin).
    pub fn is_complete(&self) -> bool {
        self.complete
    }

    /// Force a rebuild at the next update.
    pub fn invalidate(&mut self) {
        self.reference.clear();
        self.complete = false;
    }

    pub fn needs_rebuild(&self, pos: &[Vec3]) -> bool {
        if self.reference.len() != pos.len() {
            return true;
        }
        if self.complete {
            // Every pair is listed; only a molecule outgrowing r_list can invalidate the list.
            let d = bbox_diagonal(pos);
            return d.is_nan() || d >= self.cutoff + self.skin;
        }
        let limit2 = 0.25 * self.skin * self.skin;
        pos.iter()
            .zip(&self.reference)
            .any(|(p, r)| p.distance2(*r) > limit2)
    }

    /// Rebuild if required; returns true if a rebuild happened.
    pub fn update(&mut self, pos: &[Vec3], excluded: &[Vec<usize>]) -> bool {
        if self.needs_rebuild(pos) {
            self.build(pos, excluded);
            true
        } else {
            false
        }
    }

    /// Build the pair list with an O(N) cell list (cell edge = r_c + skin, non-periodic).
    ///
    /// Exclusions only connect atoms a few bonds apart, hence close in index space: pairs whose
    /// index separation exceeds the largest excluded separation skip the exclusion lookup.
    pub fn build(&mut self, pos: &[Vec3], excluded: &[Vec<usize>]) {
        let n = pos.len();
        self.pairs.clear();
        self.reference.clear();
        self.reference.extend_from_slice(pos);
        self.builds += 1;
        self.complete = false;
        if n < 2 {
            return;
        }
        let rlist2 = (self.cutoff + self.skin) * (self.cutoff + self.skin);
        if pos.iter().any(|p| !p.is_finite()) {
            // Non-finite coordinates (diverged trajectory): no pairs; energies will report NaN.
            return;
        }
        // Strictly inside r_list ⇒ every pair passes the distance test below.
        self.complete = bbox_diagonal(pos) < self.cutoff + self.skin;
        let span = excluded
            .iter()
            .enumerate()
            .flat_map(|(i, l)| l.iter().map(move |&j| i.abs_diff(j)))
            .max()
            .unwrap_or(0);
        let mut lo = pos[0];
        let mut hi = pos[0];
        for p in pos {
            lo = Vec3::new(lo.x.min(p.x), lo.y.min(p.y), lo.z.min(p.z));
            hi = Vec3::new(hi.x.max(p.x), hi.y.max(p.y), hi.z.max(p.z));
        }
        // Cell edge ≥ r_list, enlarged if needed so the grid never exceeds ~8 cells per atom.
        let mut rlist = self.cutoff + self.skin;
        let ext = hi - lo;
        let max_cells = (8 * n + 64) as f64;
        let count = |r: f64| {
            ((ext.x / r).floor() + 1.0) * ((ext.y / r).floor() + 1.0) * ((ext.z / r).floor() + 1.0)
        };
        while count(rlist) > max_cells {
            rlist *= 2.0;
        }
        let dims = |a: f64, b: f64| -> usize { (((b - a) / rlist).floor() as usize + 1).max(1) };
        let (nx, ny, nz) = (dims(lo.x, hi.x), dims(lo.y, hi.y), dims(lo.z, hi.z));
        let cell_of = |p: Vec3| -> (usize, usize, usize) {
            let c = |v: f64, l: f64, nmax: usize| (((v - l) / rlist) as usize).min(nmax - 1);
            (c(p.x, lo.x, nx), c(p.y, lo.y, ny), c(p.z, lo.z, nz))
        };
        let ncell = nx * ny * nz;
        if self.cells.len() < ncell {
            self.cells.resize(ncell, Vec::new());
        }
        let cells = &mut self.cells;
        cells.iter_mut().for_each(|c| c.clear());
        let flat = |x: usize, y: usize, z: usize| (x * ny + y) * nz + z;
        for (i, p) in pos.iter().enumerate() {
            let (x, y, z) = cell_of(*p);
            cells[flat(x, y, z)].push(i as u32);
        }
        let pairs = &mut self.pairs;
        let mut try_pair = |i: u32, j: u32| {
            let (a, b) = if i < j {
                (i as usize, j as usize)
            } else {
                (j as usize, i as usize)
            };
            if pos[a].distance2(pos[b]) < rlist2
                && (b - a > span || excluded[a].binary_search(&b).is_err())
            {
                pairs.push([a as u32, b as u32]);
            }
        };
        for x in 0..nx {
            for y in 0..ny {
                for z in 0..nz {
                    let c = flat(x, y, z);
                    for dx in -1i64..=1 {
                        for dy in -1i64..=1 {
                            for dz in -1i64..=1 {
                                let (xx, yy, zz) = (x as i64 + dx, y as i64 + dy, z as i64 + dz);
                                if xx < 0
                                    || yy < 0
                                    || zz < 0
                                    || xx >= nx as i64
                                    || yy >= ny as i64
                                    || zz >= nz as i64
                                {
                                    continue;
                                }
                                let c2 = flat(xx as usize, yy as usize, zz as usize);
                                if c2 < c {
                                    continue;
                                }
                                if c2 == c {
                                    let cell = &cells[c];
                                    for a in 0..cell.len() {
                                        for b in a + 1..cell.len() {
                                            try_pair(cell[a], cell[b]);
                                        }
                                    }
                                } else {
                                    for &a in &cells[c] {
                                        for &b in &cells[c2] {
                                            try_pair(a, b);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Lennard-Jones 12-6 energy and dU/dr.
#[inline]
pub fn lennard_jones(r: f64, sigma: f64, epsilon: f64) -> (f64, f64) {
    let sr2 = (sigma / r) * (sigma / r);
    let sr6 = sr2 * sr2 * sr2;
    let sr12 = sr6 * sr6;
    (
        4.0 * epsilon * (sr12 - sr6),
        4.0 * epsilon * (-12.0 * sr12 + 6.0 * sr6) / r,
    )
}

/// Coulomb energy and dU/dr for charge product `qq` under the chosen dielectric.
#[inline]
pub fn coulomb(r: f64, qq: f64, dielectric: Dielectric) -> (f64, f64) {
    match dielectric {
        Dielectric::Constant(eps) => {
            let e = COULOMB_CONSTANT * qq / (eps * r);
            (e, -e / r)
        }
        Dielectric::DistanceDependent(s) => {
            let e = COULOMB_CONSTANT * qq / (s * r * r);
            (e, -2.0 * e / r)
        }
    }
}

/// Precomputed Lennard-Jones coefficients of one atom-type pair (Lorentz–Berthelot combined)
/// with the shifted-force constants u(r_c) and u′(r_c).
#[derive(Clone, Copy, Debug, Default)]
pub struct LjPair {
    /// 4εσ¹²
    pub c12: f64,
    /// 4εσ⁶
    pub c6: f64,
    pub e_rc: f64,
    pub de_rc: f64,
}

impl LjPair {
    pub fn new(sigma: f64, epsilon: f64, rc: f64) -> Self {
        let s6 = sigma.powi(6);
        let (e_rc, de_rc) = lennard_jones(rc, sigma, epsilon);
        Self {
            c12: 4.0 * epsilon * s6 * s6,
            c6: 4.0 * epsilon * s6,
            e_rc,
            de_rc,
        }
    }
}

/// Cut-off non-bonded energy (LJ + Coulomb, shifted force) over the neighbour list.
pub fn compute_nonbonded(
    ff: &ForceField,
    pos: &[Vec3],
    nl: &mut NeighborList,
    forces: &mut [Vec3],
    out: &mut EnergyTerms,
) {
    nl.update(pos, &ff.excluded);
    let pairs = nl.pairs();
    if !ff.settings.parallel || pairs.len() < parallel::PAIR_THRESHOLD {
        let (ev, ee) = pair_kernel(ff, pos, pairs, forces);
        out.vdw = ev.value();
        out.elec = ee.value();
        return;
    }
    // Deterministic chunked evaluation: per-chunk force buffers reduced in chunk order.
    let ranges = parallel::even_ranges(pairs.len(), parallel::CHUNKS);
    let parts = parallel::map_chunks(parallel::CHUNKS, |k| {
        let mut local = vec![Vec3::ZERO; pos.len()];
        let (ev, ee) = pair_kernel(ff, pos, &pairs[ranges[k].clone()], &mut local);
        (ev.value(), ee.value(), local)
    });
    let mut evdw = Accumulator::default();
    let mut eelec = Accumulator::default();
    for (ev, ee, local) in parts {
        evdw.add(ev);
        eelec.add(ee);
        for (f, l) in forces.iter_mut().zip(&local) {
            *f += *l;
        }
    }
    out.vdw = evdw.value();
    out.elec = eelec.value();
}

/// LJ + Coulomb (shifted force) over a slice of pairs; forces are accumulated into `forces`.
fn pair_kernel(
    ff: &ForceField,
    pos: &[Vec3],
    pairs: &[[u32; 2]],
    forces: &mut [Vec3],
) -> (Accumulator, Accumulator) {
    let rc = ff.settings.cutoff;
    let rc2 = rc * rc;
    let (inv_rc, inv_rc2) = (1.0 / rc, 1.0 / rc2);
    let inv_rc3 = inv_rc2 * inv_rc;
    let (pref, distance_dependent) = match ff.settings.dielectric {
        Dielectric::DistanceDependent(s) => (COULOMB_CONSTANT / s, true),
        Dielectric::Constant(eps) => (COULOMB_CONSTANT / eps, false),
    };
    let nt = ff.n_lj_types;
    let mut evdw = Accumulator::default();
    let mut eelec = Accumulator::default();
    for &[a, b] in pairs {
        let (i, j) = (a as usize, b as usize);
        let d = pos[i] - pos[j];
        let r2 = d.norm2();
        if r2 >= rc2 {
            continue;
        }
        let inv_r2 = 1.0 / r2;
        let r = r2.sqrt();
        let inv_r = r * inv_r2;
        let dr = r - rc;
        // Lennard-Jones, shifted force.
        let p = &ff.lj_table[ff.lj_type[i] * nt + ff.lj_type[j]];
        let inv_r6 = inv_r2 * inv_r2 * inv_r2;
        let e12 = p.c12 * inv_r6 * inv_r6;
        let e6 = p.c6 * inv_r6;
        evdw.add(e12 - e6 - p.e_rc - dr * p.de_rc);
        let mut dudr = (-12.0 * e12 + 6.0 * e6) * inv_r - p.de_rc;
        // Coulomb, shifted force: u_sf = k[f(r) − f(r_c) − (r − r_c) f′(r_c)].
        let qq = ff.charges[i] * ff.charges[j];
        if qq != 0.0 {
            let k = pref * qq;
            if distance_dependent {
                eelec.add(k * (inv_r2 - inv_rc2 + 2.0 * dr * inv_rc3));
                dudr += k * (-2.0 * inv_r2 * inv_r + 2.0 * inv_rc3);
            } else {
                eelec.add(k * (inv_r - inv_rc + dr * inv_rc2));
                dudr += k * (-inv_r2 + inv_rc2);
            }
        }
        let f = d * (-dudr * inv_r);
        forces[i] += f;
        forces[j] -= f;
    }
    (evdw, eelec)
}

/// Scaled 1-4 interactions (no cut-off, no shift).
pub fn compute_pairs14(ff: &ForceField, pos: &[Vec3], forces: &mut [Vec3], out: &mut EnergyTerms) {
    let diel = ff.settings.dielectric;
    let mut evdw = Accumulator::default();
    let mut eelec = Accumulator::default();
    for p in &ff.pairs14 {
        let d = pos[p.i] - pos[p.j];
        let r = d.norm();
        let (ev, dv) = lennard_jones(r, p.sigma, p.epsilon);
        let (ec, dc) = if p.qq != 0.0 {
            coulomb(r, p.qq, diel)
        } else {
            (0.0, 0.0)
        };
        evdw.add(ev * p.scale_vdw);
        eelec.add(ec * p.scale_elec);
        let dudr = dv * p.scale_vdw + dc * p.scale_elec;
        let f = d * (-dudr / r);
        forces[p.i] += f;
        forces[p.j] -= f;
    }
    out.vdw14 = evdw.value();
    out.elec14 = eelec.value();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn neighbor_list_matches_brute_force() {
        let mut pos = Vec::new();
        let mut s: u64 = 12345;
        let mut rnd = || {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (s >> 11) as f64 / (1u64 << 53) as f64
        };
        for _ in 0..300 {
            pos.push(Vec3::new(rnd() * 40.0, rnd() * 25.0, rnd() * 30.0));
        }
        // Exclude a few index-local pairs to exercise the span shortcut.
        let mut excluded = vec![Vec::new(); pos.len()];
        for i in 0..pos.len() - 2 {
            excluded[i].push(i + 2);
            excluded[i + 2].push(i);
        }
        for e in excluded.iter_mut() {
            e.sort_unstable();
        }
        let mut nl = NeighborList::new(8.0, 1.5);
        nl.build(&pos, &excluded);
        let mut got = nl.pairs().to_vec();
        got.sort_unstable();
        let mut brute = Vec::new();
        for i in 0..pos.len() {
            for j in i + 1..pos.len() {
                if pos[i].distance(pos[j]) < 9.5 && j != i + 2 {
                    brute.push([i as u32, j as u32]);
                }
            }
        }
        assert_eq!(got, brute);
        assert!(!nl.is_complete());
    }

    #[test]
    fn complete_list_survives_large_moves_until_the_molecule_outgrows_it() {
        let mut pos: Vec<Vec3> = (0..40)
            .map(|i| {
                Vec3::new(
                    (i % 4) as f64 * 3.0,
                    ((i / 4) % 5) as f64 * 3.0,
                    (i / 20) as f64 * 3.0,
                )
            })
            .collect();
        let excluded = vec![Vec::new(); pos.len()];
        let mut nl = NeighborList::new(999.0, 2.0);
        assert!(nl.update(&pos, &excluded));
        assert!(nl.is_complete());
        assert_eq!(nl.pairs().len(), 40 * 39 / 2);
        // A 6 Å displacement (≫ skin/2) would normally force a rebuild.
        pos[7] += Vec3::new(6.0, -6.0, 6.0);
        assert!(!nl.needs_rebuild(&pos));
        assert!(!nl.update(&pos, &excluded));
        assert_eq!(nl.builds(), 1);
        // Outgrowing r_c + skin invalidates the completeness guarantee.
        pos[0] = Vec3::new(5000.0, 0.0, 0.0);
        assert!(nl.needs_rebuild(&pos));
        // A finite cut-off never yields a complete list for an extended system.
        let mut short = NeighborList::new(4.0, 1.0);
        short.build(&pos, &excluded);
        assert!(!short.is_complete());
    }

    #[test]
    fn shifted_lj_matches_reference_formula() {
        let rc = 10.0;
        let p = LjPair::new(3.4, 0.1, rc);
        for &r in &[3.0, 3.8, 6.0, 9.99] {
            let (u, du) = lennard_jones(r, 3.4, 0.1);
            let e = p.c12 / r.powi(12) - p.c6 / r.powi(6) - p.e_rc - (r - rc) * p.de_rc;
            assert!((e - (u - p.e_rc - (r - rc) * p.de_rc)).abs() < 1e-12);
            assert!((du - p.de_rc).is_finite());
        }
        let (u, _) = lennard_jones(rc, 3.4, 0.1);
        assert!((u - p.e_rc).abs() < 1e-15);
    }

    #[test]
    fn coulomb_derivative_is_consistent() {
        for diel in [
            Dielectric::Constant(1.0),
            Dielectric::DistanceDependent(4.0),
        ] {
            let (r, h) = (4.2, 1e-6);
            let (_, du) = coulomb(r, -0.3, diel);
            let fd = (coulomb(r + h, -0.3, diel).0 - coulomb(r - h, -0.3, diel).0) / (2.0 * h);
            assert!((du - fd).abs() < 1e-7);
        }
    }
}
