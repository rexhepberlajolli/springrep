//! A corner of a triangular prism whose edges are rounded alike, two of them first and the third
//! after that. The ball of the third is as large as the two rounds it ends between, and rests in
//! both of them there. How the prism lies decides by a rounding which way it goes on, so it is
//! turned to many places.

use std::f64::consts::{PI, TAU};

use springrep::{
    blend::fillet_edges,
    check,
    math::{Frame, Vec2, Vec3},
    measure::{edge_at, volume},
    profile::Profile,
    sweep::extrude,
};

/// The prism's height.
const H: f64 = 60.0;
/// The side of its triangle.
const L: f64 = 100.0;

/// What is left of the prism with a corner rounded by `r`. A level a height `r − √(r² − ρ²)`
/// inside the two rounded walls is the triangle less that far along two sides, with its corner
/// rounded by `ρ`, integrated over the round's height.
fn left(r: f64) -> f64 {
    let s3 = 3.0_f64.sqrt();
    let corner = s3 - PI / 3.0;
    let (d, d2, rho2) = (1.0 - PI / 4.0, 5.0 / 3.0 - PI / 2.0, 2.0 / 3.0);
    let sides = s3 / 4.0 * (L * L * r - 8.0 / s3 * L * d * r * r + 16.0 / 3.0 * d2 * r.powi(3));
    (H - r) * (s3 / 4.0 * L * L - corner * r * r) + sides - corner * rho2 * r.powi(3)
}

#[test]
fn a_corner_whose_last_edge_is_rounded_as_the_others_were_comes_out_whole_or_is_refused() {
    let mut whole = 0;
    for turn in 0..8 {
        let at = |k: u32| {
            let (y, x) = (f64::from(k) * TAU / 3.0 + 0.1 * f64::from(turn)).sin_cos();
            Vec2::new(x, y) * (L / 3.0_f64.sqrt())
        };
        let [p, q, s] = [0, 1, 2].map(at);
        let outline = Profile::polygon(&[p, q, s], &["a", "b", "c"]);
        let body = extrude(&outline, &Frame::WORLD, -H, "p").unwrap();
        let mid = |a: Vec2| Vec3::new(0.5 * (p.x + a.x), 0.5 * (p.y + a.y), 0.0);
        let upright = Vec3::new(p.x, p.y, -0.5 * H);
        for r in [1.0, 5.0] {
            for [first, second, last] in [[upright, mid(s), mid(q)], [mid(s), mid(q), upright]] {
                let two = [first, second].map(|x| edge_at(&body, x).unwrap().0);
                let rounded = fillet_edges(&body, &two, r, "f").unwrap();
                let third = edge_at(&rounded, last).unwrap().0;
                let Ok(out) = fillet_edges(&rounded, &[third], r, "g") else {
                    continue;
                };
                assert!(check::check(&out).is_empty(), "{turn} {r}");
                let off = volume(&out) - left(r);
                assert!(off.abs() < 1e-6, "{turn} {r}: {off}");
                whole += 1;
            }
        }
    }
    assert!(whole > 0);
}
