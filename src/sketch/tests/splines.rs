use super::*;
use crate::{
    distance::{Nearest, Selection},
    math::{Frame, Point3},
    pick,
    profile::{NamedSegment, areas},
    sweep,
};

fn fit(through: &[usize]) -> Curve {
    Curve::Fit {
        through: through.to_vec(),
    }
}

fn control(points: &[usize]) -> Curve {
    Curve::Control {
        points: points.to_vec(),
    }
}

/// Where a curve is at a part of the whole, its direction, and how much it bends to the left.
fn look(s: &Sketch, curve: usize, part: f64) -> (Vec2, Vec2, f64) {
    look_at(&s.segment(curve).unwrap(), part)
}

fn look_at(segment: &Segment, part: f64) -> (Vec2, Vec2, f64) {
    let p = segment.at(part);
    match segment {
        Segment::Spline { curve, .. } => {
            let (from, to) = curve.domain();
            let ders = curve.eval_ders(from + (to - from) * part, 2);
            let [_, d1, d2] = ders.map(|d| v(d.x, d.y));
            (p, d1 / d1.norm(), d1.cross(d2) / d1.norm().powi(3))
        }
        Segment::Line { a, b } => (p, (*b - *a) / a.dist(*b), 0.0),
        Segment::Arc { center, radius, .. } => (p, (p - *center).perp() / *radius, 1.0 / radius),
        Segment::Circle { center, radius, .. } => (p, (p - *center).perp() / *radius, 1.0 / radius),
        other => panic!("{other:?}"),
    }
}

/// The part of a curve at which `f`, which is at least 0, is least, and how much it is there.
fn least(f: impl Fn(f64) -> f64) -> (f64, f64) {
    let near = |mid: f64, reach: f64, tries: i32| {
        let at = |k: i32| mid + reach * f64::from(k) / f64::from(tries);
        let parts = (-tries..=tries).map(|k| at(k).clamp(0.0, 1.0));
        parts.min_by(|&a, &b| f(a).total_cmp(&f(b))).unwrap()
    };
    let far = near(0.5, 0.5, 1000);
    let part = (0..5).fold(far, |part, k| near(part, 0.001 * 0.02_f64.powi(k), 100));
    (part, f(part))
}

/// How far a point is from a curve.
fn off(s: &Sketch, curve: usize, p: Vec2) -> f64 {
    let segment = s.segment(curve).unwrap();
    least(|part| segment.at(part).dist(p)).1
}

#[test]
fn a_closed_spline_is_as_smooth_at_its_start_as_elsewhere() {
    let points = [(0.0, 0.0), (80.0, -10.0), (95.0, 60.0), (30.0, 90.0)];
    let s = sketch(
        &points,
        0,
        &[
            fit(&[0, 1, 2, 3, 0]),
            control(&[0, 1, 2, 3, 0]),
            fit(&[1, 2, 3, 0, 1]),
        ],
    );
    for curve in 0..3 {
        let segment = s.segment(curve).unwrap();
        assert!(segment.is_closed());
        let (p, way, bend) = look(&s, curve, 0.0);
        let (q, way_back, bend_back) = look(&s, curve, 1.0 - 1e-9);
        assert!(p.dist(q) < 1e-6 && way.dist(way_back) < 1e-6);
        assert!(
            bend > 1e-3 && (bend - bend_back).abs() < 1e-6,
            "{bend} and {bend_back}"
        );
    }
    // Through its points, wherever it starts.
    for p in &s.points {
        assert!(off(&s, 0, *p) < 1e-9 && off(&s, 2, *p) < 1e-9);
    }
    assert!(off(&s, 2, look(&s, 0, 0.1).0) < 1e-6);
    // Two points that are one at its ends make a corner.
    let mut open = sketch(&points, 0, &[control(&[0, 1, 2, 3])]);
    open.points[3] = open.points[0];
    assert!(look(&open, 0, 0.0).1.dist(look(&open, 0, 1.0).1) > 0.5);
}

#[test]
fn an_arc_goes_counter_clockwise_in_a_profile_too() {
    let s = sketch(&[(1.0, 1.0), (1.0, 6.0), (1.0, -4.0)], 0, &[arc(0, 1, 2)]);
    for (part, x, y) in [(0.0, 1.0, 6.0), (0.5, -4.0, 1.0), (1.0, 1.0, -4.0)] {
        assert!(look(&s, 0, part).0.dist(v(x, y)) < 1e-12);
    }
}

#[test]
fn what_is_solved_is_what_is_extruded() {
    // A wave with a flat bottom, and a closed spline of each kind beside it.
    let points = [
        (0.0, 0.0),
        (30.0, 25.0),
        (60.0, 20.0),
        (90.0, 40.0),
        (120.0, 0.0),
        (200.0, 0.0),
        (260.0, 10.0),
        (240.0, 60.0),
        (195.0, 50.0),
        (0.0, 80.0),
        (0.0, 90.0),
        (300.0, 300.0),
        (360.0, 310.0),
        (340.0, 360.0),
        (295.0, 350.0),
    ];
    let curves = [
        fit(&[0, 1, 2, 3, 4]),
        line(4, 0),
        fit(&[5, 6, 7, 8, 5]),
        control(&[11, 12, 13, 14, 11]),
    ];
    let s = sketch(&points, 1, &curves).with(&[
        Rule::Horizontal(P(1), Some(P(2))),
        apart(P(6), Some(P(7)), 60.0),
        Rule::Vertical(P(12), Some(P(13))),
    ]);
    let s = solved(&s).sketch;
    let named = |k: usize| NamedSegment::new(s.segment(k).unwrap(), k.to_string());
    let found = areas(&(0..4).map(named).collect::<Vec<_>>()).unwrap();
    assert_eq!(found.all().len(), 3);
    for (area, spline, points) in [(0, "0", vec![0, 1, 2, 3, 4]), (1, "2", vec![5, 6, 7, 8])] {
        let profile = &found.all()[area].profile;
        let body = sweep::extrude(profile, &Frame::WORLD, 10.0, "e").unwrap();
        let sides = Selection::faces(pick::faces_named(&body, &format!("e.{spline}")));
        let side = Nearest::of(&body, &sides).unwrap();
        for p in points {
            let p = s.points[p];
            let far = side.to(Point3::new(p.x, p.y, 5.0)).unwrap().distance;
            assert!(far < 1e-9, "{p:?} is {far} from side {spline}");
        }
    }
}

#[test]
fn points_of_a_spline_are_not_dragged_onto_each_other() {
    let points = [(0.0, 0.0), (30.0, 25.0), (70.0, 20.0), (100.0, 5.0)];
    for spline in [fit(&[0, 1, 2, 3, 0]), control(&[0, 1, 2, 3])] {
        let s = sketch(&points, 0, &[spline]);
        let out = drag_point(&s, 1, points[2]);
        assert!(
            out.points[1].dist(out.points[2]) > 0.99 * RESOLVED,
            "{out:?}"
        );
    }
}

#[test]
fn a_fixed_spline_stays() {
    let points = [(0.0, 0.0), (30.0, 25.0), (70.0, 20.0), (100.0, 5.0)];
    for spline in [fit(&[0, 1, 2, 3, 0]), control(&[0, 1, 2, 3])] {
        let s = sketch(&points, 0, &[spline]).with(&[Rule::Fix(C(0))]);
        let out = solved(&s);
        assert_eq!((&out.sketch, out.freedom), (&s, 0));
        assert_eq!((out.curves_move, out.redundant), (vec![false], vec![]));
        assert_eq!(
            conflicts(&s.with(&[apart(P(1), Some(P(2)), 50.0)])),
            [[0, 1]]
        );
    }
}

#[test]
fn splines_that_mean_nothing_are_refused() {
    let points = [
        (0.0, 0.0),
        (30.0, 25.0),
        (70.0, 20.0),
        (100.0, 5.0),
        (70.0, 20.0),
        (50.0, 80.0),
    ];
    let curves = [
        fit(&[0, 1, 2]),
        control(&[2, 3, 0, 2]),
        line(2, 3),
        circle(5, 9.0),
        fit(&[2, 3, 1]),
        line(0, 1),
        line(3, 5),
    ];
    let s = sketch(&points, 0, &curves);
    solved(&s);
    let refused = |s: &Sketch| {
        let out = solve(s);
        assert!(
            matches!(out, Err(Error::InvalidInput(_))),
            "{out:?} for {s:?}"
        );
    };
    for of in [
        &[][..],
        &[0],
        &[0, 0],
        &[0, 1, 0],
        &[0, 9, 1],
        &[0, 1, 2, 1],
        &[1, 0, 2, 0, 1],
        &[2, 4, 5],
    ] {
        for curve in [fit(of), control(of)] {
            let mut s = s.clone();
            s.curves.push(curve);
            refused(&s);
            if of != [2, 4, 5] {
                assert!(s.segment(7).is_err());
            }
        }
    }
    let mirrored = |a, b| Rule::Symmetric { a, b, over: C(5) };
    for rule in [
        Rule::Coincident(C(0), C(1)),
        Rule::Coincident(P(5), C(0)),
        Rule::Tangent(C(0), C(2)),
        mirrored(C(0), C(4)),
        Rule::Horizontal(C(0), None),
        Rule::Parallel(C(0), C(2)),
        Rule::Equal(C(0), C(4)),
        Rule::Concentric(C(0), C(3)),
        Rule::Midpoint {
            point: P(5),
            of: C(0),
        },
        Rule::Tangent(C(0), P(5)),
        Rule::Radius {
            a: C(0),
            value: 5.0,
        },
        length(C(0), 50.0),
        apart(P(5), Some(C(0)), 5.0),
        // Of another kind, and not of as many points.
        mirrored(C(0), C(1)),
        mirrored(C(0), C(2)),
    ] {
        refused(&s.with(&[rule]));
    }
    let mut more = s.clone();
    more.curves.push(fit(&[0, 1, 2, 3]));
    refused(&more.with(&[mirrored(C(0), C(7))]));
}
