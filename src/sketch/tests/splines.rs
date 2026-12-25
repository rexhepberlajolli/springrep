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

/// The control points of `y = 2x − x²/10` from 0 to 20, highest at (10, 10).
const HILL: [(f64, f64); 3] = [(0.0, 0.0), (10.0, 20.0), (20.0, 0.0)];

/// The hill, which stays, with more points and curves.
fn hill(more: &[(f64, f64)], curves: &[Curve]) -> Sketch {
    let curves = [&[control(&[0, 1, 2])], curves].concat();
    sketch(&[&HILL, more].concat(), 3, &curves)
}

#[test]
fn slopes_of_laws_about_splines_are_their_derivatives() {
    // Splines of every kind and length, beside each other, a line, an arc and a circle.
    let places = [
        (0.0, 0.0),
        (9.0, 6.0),
        (21.0, 5.0),
        (26.0, -4.0),
        (40.0, -1.0),
        (47.0, 9.0),
    ];
    let rest = [
        (3.0, -8.0),
        (30.0, 11.0),
        (0.0, -9.0),
        (-9.0, -9.0),
        (12.0, 7.0),
        (-6.0, 3.0),
        (-12.0, -4.0),
        (-23.0, -12.0),
        (-21.0, -28.0),
    ];
    for closed in [false, true] {
        for n in if closed { 3..6 } else { 2..7 } {
            let mut of: Vec<usize> = (0..n).collect();
            of.extend(closed.then_some(0));
            for one in [fit(&of), control(&of)] {
                let points = [&places[..n], &rest].concat();
                let curves = [
                    one,
                    fit(&[0, n + 6, n + 7, n + 8]),
                    line(n, n + 1),
                    arc(n + 2, 0, n + 3),
                    circle(n, 7.0),
                ];
                let s = sketch(&points, 0, &curves).with(&[
                    Rule::Coincident(P(n + 4), C(0)),
                    Rule::Coincident(P(n + 5), C(0)),
                    Rule::Coincident(P(n), C(0)),
                    Rule::Coincident(P(n + 1), C(1)),
                ]);
                let laws = laws::Laws::new(&s).unwrap();
                let all: Vec<_> = s.rules.iter().flat_map(|r| laws.of(r).unwrap()).collect();
                let ends = all.iter().filter_map(|l| l.at_the_end(&laws.start));
                let all: Vec<_> = ends.chain(all.iter().cloned()).collect();
                assert_slopes(&all, &laws.start, 1e-6);
            }
        }
    }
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
    // A wave with a flat bottom, a closed spline of each kind beside it, and a point on each.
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
        (50.0, 35.0),
        (270.0, 30.0),
        (300.0, 300.0),
        (360.0, 310.0),
        (340.0, 360.0),
        (295.0, 350.0),
        (300.0, 330.0),
    ];
    let curves = [
        fit(&[0, 1, 2, 3, 4]),
        line(4, 0),
        fit(&[5, 6, 7, 8, 5]),
        control(&[11, 12, 13, 14, 11]),
    ];
    let s = sketch(&points, 1, &curves).with(&[
        Rule::Coincident(P(9), C(0)),
        Rule::Coincident(P(10), C(2)),
        Rule::Coincident(P(15), C(3)),
    ]);
    let s = solved(&s).sketch;
    assert_ne!(s.points[1], v(30.0, 25.0));
    let named = |k: usize| NamedSegment::new(s.segment(k).unwrap(), k.to_string());
    let found = areas(&(0..4).map(named).collect::<Vec<_>>()).unwrap();
    assert_eq!(found.all().len(), 3);
    for (area, spline, points) in [
        (0, "0", vec![0, 1, 2, 3, 4, 9]),
        (1, "2", vec![5, 6, 7, 8, 10]),
        (2, "3", vec![15]),
    ] {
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
fn a_point_is_put_on_a_spline_between_its_ends() {
    let place = |p: (f64, f64), curve: Curve| {
        let mut s = hill(&[(p.0, 50.0), p], &[]);
        s.curves[0] = curve;
        s.still.push(3);
        solved(&s.with(&[Rule::Coincident(C(0), P(4))]))
            .sketch
            .points[4]
    };
    // Above its top, and past both of its ends.
    assert!(place((10.0, 13.0), control(&[0, 1, 2])).dist(v(10.0, 10.0)) < 1e-9);
    assert!(place((-3.0, -9.0), control(&[0, 1, 2])).dist(v(0.0, 0.0)) < 1e-9);
    assert!(place((29.0, 4.0), control(&[0, 1, 2])).dist(v(20.0, 0.0)) < 1e-9);
    // Where that is also upright above another point.
    let s = hill(&[(5.0, 50.0), (5.5, 9.0)], &[]);
    let mut s = s.with(&[
        Rule::Vertical(P(3), Some(P(4))),
        Rule::Coincident(P(4), C(0)),
    ]);
    s.still.push(3);
    let out = solved(&s);
    assert!(out.sketch.points[4].dist(v(5.0, 7.5)) < 1e-9);
    assert_eq!((out.freedom, out.redundant), (0, vec![]));
    // Beside the tip of a cusp, too.
    let points = [
        (0.0, 0.0),
        (100.0, 100.0),
        (100.0, 0.0),
        (0.0, 100.0),
        (80.0, 50.0),
    ];
    let cusp = sketch(&points, 4, &[control(&[0, 1, 2, 3])]);
    let out = solved(&cusp.with(&[Rule::Coincident(P(4), C(0))])).sketch;
    assert!(out.points[4].dist(v(75.0, 50.0)) < 1e-6, "{out:?}");
    // There is no such place past the end.
    s.points[3].x = 21.0;
    assert_eq!(conflicts(&s), [[0, 1]]);
    // One end can only follow if it is not held.
    s.still = vec![0, 1, 3];
    let out = solved(&s).sketch;
    assert!(out.points[4].x == 21.0 && off(&out, 0, out.points[4]) < 1e-9);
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
fn a_fixed_spline_stays_and_what_is_already_on_it_adds_nothing() {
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
        let ends = solved(&s.with(&[Rule::Coincident(P(0), C(0))]));
        let own = matches!(s.curves[0], Curve::Control { .. });
        assert!(!own || ends.redundant == [1]);
    }
    let out = solved(
        &sketch(&points, 0, &[fit(&[0, 1, 2, 3])])
            .with(&[Rule::Coincident(P(1), C(0)), Rule::Coincident(P(3), C(0))]),
    );
    assert_eq!((out.freedom, out.redundant), (8, vec![0, 1]));
    assert_eq!(out.curves_move, [true]);
}

#[test]
fn a_point_is_dragged_along_a_spline() {
    // Along the hill, as near to the pointer as it goes, and no further than the end.
    let s = solved(&hill(&[(3.0, 5.0)], &[]).with(&[Rule::Coincident(P(3), C(0))])).sketch;
    let there = drag_point(&s, 3, (10.0, 30.0));
    assert!(there.points[3].dist(v(10.0, 10.0)) < 1e-3, "{there:?}");
    let there = drag_point(&there, 3, (40.0, -5.0));
    assert!(there.points[3].dist(v(20.0, 0.0)) < 1e-6, "{there:?}");
    let there = drag_point(&s, 3, (25.0, 17.5));
    assert!(there.points[3].dist(v(15.0, 7.5)) < 1e-3, "{there:?}");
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
