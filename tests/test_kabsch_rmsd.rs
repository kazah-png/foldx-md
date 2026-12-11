//! Kabsch / quaternion superposition: exact recovery of zero RMSD under arbitrary SE(3)
//! transformations, rejection of reflections, and agreement with known RMSD values.

use foldx_md::analysis::{kabsch_rmsd, radius_of_gyration, superpose};
use foldx_md::chem::{Conformation, Peptide};
use foldx_md::math::{Mat3, Vec3};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;

fn random_rotation(rng: &mut ChaCha8Rng) -> Mat3 {
    // Uniform random unit quaternion (Shoemake).
    let (u1, u2, u3): (f64, f64, f64) = (rng.gen(), rng.gen(), rng.gen());
    let tau = std::f64::consts::TAU;
    let q = [
        (1.0 - u1).sqrt() * (tau * u2).sin(),
        (1.0 - u1).sqrt() * (tau * u2).cos(),
        u1.sqrt() * (tau * u3).sin(),
        u1.sqrt() * (tau * u3).cos(),
    ];
    Mat3::from_quaternion(q)
}

fn transform(p: &[Vec3], r: &Mat3, t: Vec3) -> Vec<Vec3> {
    p.iter().map(|x| *r * *x + t).collect()
}

fn helix_ca(seq: &str) -> Vec<Vec3> {
    let p = Peptide::build(seq, &Conformation::AlphaHelix).unwrap();
    p.topology
        .ca_indices()
        .iter()
        .map(|&i| p.positions[i])
        .collect()
}

#[test]
fn zero_rmsd_under_random_rigid_transformations() {
    let mut rng = ChaCha8Rng::seed_from_u64(42);
    let ca = helix_ca("ACDEFGHIKLMNPQRSTVWY");
    for _ in 0..500 {
        let r = random_rotation(&mut rng);
        assert!((r.determinant() - 1.0).abs() < 1e-12);
        let t = Vec3::new(
            rng.gen_range(-100.0..100.0),
            rng.gen_range(-100.0..100.0),
            rng.gen_range(-100.0..100.0),
        );
        let moved = transform(&ca, &r, t);
        let rmsd = kabsch_rmsd(&moved, &ca);
        assert!(rmsd < 1e-10, "rmsd {rmsd}");
        // The recovered rotation is the inverse of the applied one.
        let s = superpose(&moved, &ca);
        let id = s.rotation * r;
        for (a, row) in id.m.iter().enumerate() {
            for (b, &v) in row.iter().enumerate() {
                let e = if a == b { 1.0 } else { 0.0 };
                assert!((v - e).abs() < 1e-9);
            }
        }
    }
}

#[test]
fn random_point_clouds_and_degenerate_cases() {
    let mut rng = ChaCha8Rng::seed_from_u64(7);
    for n in [3usize, 4, 10, 100] {
        let pts: Vec<Vec3> = (0..n)
            .map(|_| {
                Vec3::new(
                    rng.gen_range(-10.0..10.0),
                    rng.gen_range(-10.0..10.0),
                    rng.gen_range(-10.0..10.0),
                )
            })
            .collect();
        let r = random_rotation(&mut rng);
        let moved = transform(&pts, &r, Vec3::new(3.0, -7.0, 11.0));
        assert!(kabsch_rmsd(&moved, &pts) < 1e-10);
    }
    // Collinear points (rotation about the line is undetermined, RMSD must still be zero).
    let line: Vec<Vec3> = (0..8)
        .map(|i| Vec3::new(i as f64, 2.0 * i as f64, -0.5 * i as f64))
        .collect();
    let r = random_rotation(&mut rng);
    assert!(kabsch_rmsd(&transform(&line, &r, Vec3::new(1.0, 1.0, 1.0)), &line) < 1e-10);
}

#[test]
fn mirror_image_is_not_superimposable() {
    // A right-handed helix and its mirror image (left-handed) must have non-zero RMSD:
    // the quaternion method only produces proper rotations.
    let ca = helix_ca("AAAAAAAAAAAA");
    let mirror: Vec<Vec3> = ca.iter().map(|p| Vec3::new(p.x, p.y, -p.z)).collect();
    let rmsd = kabsch_rmsd(&mirror, &ca);
    assert!(rmsd > 1.0, "mirror rmsd {rmsd}");
    let s = superpose(&mirror, &ca);
    assert!((s.rotation.determinant() - 1.0).abs() < 1e-12);
}

#[test]
fn known_rmsd_value() {
    // Displace every point by ±d along a fixed axis with zero net translation:
    // the optimal superposition cannot remove it when the displacement pattern is not rigid.
    let a = vec![
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    ];
    let b = vec![
        Vec3::new(1.5, 0.0, 0.0),
        Vec3::new(-1.5, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
    ];
    // A pure stretch along x: optimal rotation is identity, RMSD = sqrt((0.25+0.25)/4).
    assert!((kabsch_rmsd(&a, &b) - (0.125f64).sqrt()).abs() < 1e-12);
    // Symmetry.
    assert!((kabsch_rmsd(&a, &b) - kabsch_rmsd(&b, &a)).abs() < 1e-12);
}

#[test]
fn helix_versus_strand_and_radius_of_gyration() {
    let h = helix_ca("AAAAAAAAAAAA");
    let p = Peptide::build("AAAAAAAAAAAA", &Conformation::Extended).unwrap();
    let e: Vec<Vec3> = p
        .topology
        .ca_indices()
        .iter()
        .map(|&i| p.positions[i])
        .collect();
    let rmsd = kabsch_rmsd(&e, &h);
    assert!(rmsd > 5.0, "extended vs helix rmsd {rmsd}");
    let (rg_h, rg_e) = (radius_of_gyration(&h, None), radius_of_gyration(&e, None));
    // α-helix rises 1.5 Å/residue, the extended chain ~3.6 Å/residue.
    assert!(rg_h < rg_e, "Rg helix {rg_h} vs extended {rg_e}");
    assert!((5.0..6.5).contains(&rg_h), "Rg helix {rg_h}");
    let mut rng = ChaCha8Rng::seed_from_u64(1);
    let r = random_rotation(&mut rng);
    let moved = transform(&h, &r, Vec3::new(5.0, 5.0, 5.0));
    assert!((radius_of_gyration(&moved, None) - rg_h).abs() < 1e-12);
}
