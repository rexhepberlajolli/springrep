//! Places on an edge by how far along it they are.

use springrep::{
    boolean::difference,
    geom::BSpline,
    math::{Frame, Point3, Vec2, Vec3},
    measure::{edge_length, length_to, param_at_length},
    primitive::cylinder,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
};

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Vec3::new(x, y, z)
}

#[test]
fn a_place_on_an_edge_is_found_by_its_length_and_back() {
    let wave = [
        at(0.0, 0.0, 0.0),
        at(30.0, 20.0, 0.0),
        at(70.0, -20.0, 0.0),
        at(100.0, 0.0, 0.0),
    ];
    let wave = BSpline::interpolate(&wave).unwrap();
    let p = |x, y| Vec2::new(x, y);
    let line = |a, b| Segment::Line { a, b };
    let segments = vec![
        NamedSegment::new(
            Segment::Spline {
                curve: wave,
                reversed: false,
            },
            "wave",
        ),
        NamedSegment::new(line(p(100.0, 0.0), p(100.0, 80.0)), "right"),
        NamedSegment::new(line(p(100.0, 80.0), p(0.0, 80.0)), "back"),
        NamedSegment::new(line(p(0.0, 80.0), p(0.0, 0.0)), "left"),
    ];
    let profile = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let b = extrude(&profile, &Frame::WORLD, 60.0, "b").unwrap();
    let axis = Frame::new(at(50.0, 40.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let b = difference(&b, &cylinder(&axis, 10.0, 200.0, "h").unwrap()).unwrap();
    for e in b.edge_ids() {
        let edge = b.edge(e);
        let whole = edge_length(&b, e);
        for k in [0.0, 0.1, 0.5, 0.9, 1.0] {
            let t = param_at_length(&b, e, k * whole);
            assert!((length_to(&b, e, t) - k * whole).abs() < 1e-7, "{e:?} {k}");
        }
        assert_eq!(
            [-1.0, whole + 1.0].map(|by| param_at_length(&b, e, by)),
            <[f64; 2]>::from(edge.range)
        );
        // As far as a line of many short pieces is long.
        let curve = edge.curve.as_ref().unwrap();
        let (t0, t1) = edge.range;
        let to = param_at_length(&b, e, 0.3 * whole);
        let points = (0..=20000).map(|k| curve.eval(t0 + (to - t0) * f64::from(k) / 20000.0));
        let points: Vec<_> = points.collect();
        let long: f64 = points.windows(2).map(|w| w[0].dist(w[1])).sum();
        assert!((long - 0.3 * whole).abs() < 1e-4, "{e:?}: {long}, {t1}");
    }
}
