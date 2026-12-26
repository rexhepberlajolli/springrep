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

/// Where a spline is on the whole of a line or circle and goes the same way, and how far it is from
/// that at best.
fn touch(s: &Sketch, spline: usize, other: usize) -> (Vec2, f64) {
    let (spline, other) = (s.segment(spline).unwrap(), s.segment(other).unwrap());
    let (part, far) = least(|part| {
        let (p, way, _) = look_at(&spline, part);
        let (off, along) = match other {
            Segment::Line { a, b } => {
                let u = (b - a) / a.dist(b);
                (u.cross(p - a), u)
            }
            Segment::Circle { center, radius, .. } => (
                p.dist(center) - radius,
                (p - center).perp() / p.dist(center),
            ),
            ref other => panic!("{other:?}"),
        };
        off.abs() + 10.0 * way.cross(along).abs()
    });
    (spline.at(part), far)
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
                let mut s = sketch(&points, 0, &curves).with(&[
                    Rule::Coincident(P(n + 4), C(0)),
                    Rule::Coincident(P(n + 5), C(0)),
                    Rule::Tangent(C(0), C(2)),
                    Rule::Tangent(C(0), C(4)),
                    Rule::Tangent(C(1), C(2)),
                ]);
                if !closed {
                    s = s.with(&[
                        Rule::Curvature(C(0), C(1)),
                        Rule::Curvature(C(3), C(0)),
                        Rule::Tangent(C(0), C(1)),
                    ]);
                }
                let mut laws = laws::Laws::new(&s).unwrap();
                // The contacts, beside the curves and past an end.
                let contacts = laws.of_contacts();
                laws.start[contacts].copy_from_slice(&[14.0, 3.0, 8.0, -5.0, 5.0, 14.0]);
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
fn a_spline_touches_another_curve_somewhere_between_its_ends() {
    let touches = |more: &[(f64, f64)], curve: Curve, rules: &[Rule]| {
        let rules = [&[Rule::Tangent(C(1), C(0))], rules].concat();
        solved(&hill(more, &[curve]).with(&rules))
    };
    // A level line comes down on the top.
    let level = Rule::Horizontal(C(1), None);
    let out = touches(&[(-5.0, 14.0), (9.0, 14.5)], line(3, 4), &[level]);
    for p in [3, 4] {
        assert!((out.sketch.points[p].y - 10.0).abs() < 1e-9, "{out:?}");
    }
    assert_eq!((out.freedom, out.redundant), (2, vec![]));
    // A circle as well, and one that is held grows to it.
    let four = Rule::Radius {
        a: C(1),
        value: 4.0,
    };
    let out = touches(&[(10.0, 16.0)], circle(3, 4.0), &[four]);
    assert!(out.sketch.points[3].dist(v(10.0, 14.0)) < 1e-9, "{out:?}");
    let out = touches(&[(10.0, 17.0)], circle(3, 4.0), &[Rule::Fix(P(3))]);
    assert!((out.sketch.radius(1) - 7.0).abs() < 1e-9, "{out:?}");
    // And a spline, a valley over the hill, of which only the lowest point is free.
    let valley = [(0.0, 41.0), (10.0, 17.0), (20.0, 41.0)];
    let s = hill(&valley, &[control(&[3, 4, 5])]).with(&[
        Rule::Tangent(C(0), C(1)),
        Rule::Fix(P(3)),
        Rule::Fix(P(5)),
        Rule::Vertical(P(1), Some(P(4))),
    ]);
    let out = solved(&s).sketch;
    assert!(out.points[4].dist(v(10.0, -21.0)) < 1e-9, "{out:?}");
    // A second one says nothing more.
    let out = touches(
        &[(-5.0, 14.0), (9.0, 14.5)],
        line(3, 4),
        &[Rule::Tangent(C(0), C(1))],
    );
    assert_eq!((out.freedom, out.redundant), (3, vec![1]));
    // Two that are straight become one line, on which it is all the same where they touch.
    let points = [(0.0, 0.0), (50.0, 0.0), (10.0, 5.0), (80.0, 9.0)];
    let s = sketch(&points, 0, &[fit(&[0, 1]), line(2, 3)]);
    assert_eq!(solved(&s.with(&[Rule::Tangent(C(0), C(1))])).freedom, 6);
    // The line at the slope the hill has where it starts touches that end, and no steeper line does.
    let mut s = hill(&[(-10.0, 3.0), (-10.0, 3.0)], &[line(3, 4)]).with(&[
        Rule::Tangent(C(0), C(1)),
        along(C(1), None, U, 5.0),
        along(C(1), None, V, 10.0),
    ]);
    s.points[4] = s.points[3] + v(5.0, 10.0);
    let out = solved(&s).sketch;
    assert!(
        (2.0 * out.points[3].x - out.points[3].y).abs() < 1e-8,
        "{out:?}"
    );
    s.points[4].y += 1.0;
    s.rules[2] = along(C(1), None, V, 11.0);
    assert_eq!(conflicts(&s), [[0, 1, 2]]);
}

#[test]
fn a_spline_is_tangent_at_a_point_on_both() {
    let points = [
        (0.0, 0.0),
        (30.0, 25.0),
        (70.0, 20.0),
        (100.0, 5.0),
        (-40.0, 10.0),
        (140.0, 40.0),
    ];
    for spline in [fit(&[0, 1, 2, 3]), control(&[0, 1, 2, 3])] {
        // A line at one end and an arc at the other.
        let arc_end = arc(6, 3, 7);
        let mut s = sketch(&points, 0, &[spline, line(4, 0), arc_end]);
        s.points.extend([v(100.0, 45.0), v(140.0, 45.0)]);
        let s = s.with(&[Rule::Tangent(C(0), C(1)), Rule::Tangent(C(2), C(0))]);
        let out = solved(&s);
        for (part, other, at) in [(0.0, 1, 1.0), (1.0, 2, 0.0)] {
            let (p, way, _) = look(&out.sketch, 0, part);
            let (q, along, _) = look(&out.sketch, other, at);
            assert!(
                p.dist(q) < 1e-9 && way.dist(along) < 1e-9,
                "{way:?} for {along:?}"
            );
        }
        assert_eq!((out.freedom, out.redundant), (2 * 8 - 1 - 2, vec![]));
    }
    // In the middle of one, where a line ends on it.
    let s = sketch(&points, 0, &[fit(&[0, 1, 2, 3]), line(4, 5), line(4, 1)]);
    let rules = [
        Rule::Coincident(P(5), C(0)),
        Rule::Tangent(C(1), C(0)),
        Rule::Tangent(C(2), C(0)),
    ];
    let out = solved(&s.with(&rules)).sketch;
    for (end, other) in [(5, 1), (1, 2)] {
        let p = out.points[end];
        let (part, far) = least(|part| look(&out, 0, part).0.dist(p));
        let turn = look(&out, 0, part).1.cross(look(&out, other, 0.0).1);
        assert!(far < 1e-9 && turn.abs() < 1e-6, "{far} and {turn}");
    }
}

#[test]
fn a_rule_of_two_curves_that_share_both_ends_is_about_the_one_where_it_is_true() {
    let points = [(0.0, 0.0), (10.0, 40.0), (70.0, 55.0), (100.0, 0.0)];
    let turns = |s: &Sketch| {
        let turn = |a: f64, b: f64| look(s, 0, a).1.cross(look(s, 1, b).1).abs();
        [turn(0.0, 1.0), turn(1.0, 0.0)]
    };
    for rule in [Rule::Tangent, Rule::Curvature] {
        for (one, other) in [(3, 0), (0, 3)] {
            // They share one end, and go on in each other there. Then they get to share the other one.
            let mut s = sketch(&points, 0, &[fit(&[0, 1, 2, 3])]);
            s.points.extend([v(50.0, -20.0), s.points[other]]);
            s.curves
                .push(if one == 3 { arc(4, 3, 5) } else { arc(4, 5, 0) });
            let s = solved(&s.with(&[rule(C(0), C(1))])).sketch;
            let mut s = solved(&s.with(&[Rule::Coincident(P(5), P(other))])).sketch;
            assert_eq!(s.shared(0), Ok(Some(one)));
            let there = usize::from(one == 3);
            let both = turns(&s);
            assert!(both[there] < 1e-9 && both[1 - there] > 1e-3, "{both:?}");
            // One more of them is about the other end.
            s.rules.push(rule(C(1), C(0)));
            assert_eq!(s.shared(2), Ok(Some(5)));
            if matches!(s.rules[2], Rule::Curvature(..)) {
                // An arc has one bend, and this spline does not get to that at both of its ends.
                continue;
            }
            let out = solved(&s).sketch;
            let both = turns(&out);
            assert!(both[0] < 1e-9 && both[1] < 1e-9, "{both:?}");
            s.rules.push(rule(C(0), C(1)));
            assert_eq!(solved(&s).redundant, [3]);
        }
    }
}

#[test]
fn a_spline_goes_on_in_another_curve_with_its_bend() {
    let points = [
        (0.0, 0.0),
        (30.0, 25.0),
        (70.0, 20.0),
        (100.0, 5.0),
        (-10.0, 40.0),
        (-40.0, 30.0),
        (-30.0, -20.0),
        (-60.0, -25.0),
    ];
    for (spline, end) in [
        (fit(&[0, 1, 2, 3]), 0.0),
        (control(&[0, 1, 2, 3]), 0.0),
        (fit(&[3, 2, 1, 0]), 1.0),
        (control(&[3, 2, 1, 0]), 1.0),
    ] {
        // An arc that comes in at the end of the spline, or goes out, a line and a spline.
        for (other, at) in [
            (arc(4, 5, 0), 1.0),
            (line(0, 6), 0.0),
            (fit(&[7, 6, 0]), 1.0),
            (control(&[0, 6, 7, 5]), 0.0),
        ] {
            let mut s = sketch(&points, 0, &[spline.clone(), other]);
            s.points[5] = s.points[4] + v(-(1700.0_f64.sqrt()), 0.0);
            let out = solved(&s.with(&[Rule::Curvature(C(1), C(0))])).sketch;
            let (p, way, bend) = look(&out, 0, end);
            let (q, along, as_much) = look(&out, 1, at);
            // The other way round when both start there, or both stop there.
            let sense = if end == at { -1.0 } else { 1.0 };
            assert!(p.dist(q) < 1e-9 && way.dist(along * sense) < 1e-9);
            assert!(
                (bend - as_much * sense).abs() < 1e-9,
                "{bend} for {as_much}: {out:?}"
            );
        }
    }
    // Of two points a spline is straight, which an arc never is.
    let s = sketch(
        &[(0.0, 0.0), (50.0, 0.0), (0.0, 30.0), (-30.0, 30.0)],
        0,
        &[fit(&[0, 1]), arc(2, 3, 0)],
    );
    assert_eq!(conflicts(&s.with(&[Rule::Curvature(C(0), C(1))])), [[0]]);
}

#[test]
fn where_curves_touch_is_found_to_the_end_before_they_are_checked() {
    // Beside there are places that are nearly as near.
    let points = [
        (-138.572_942_932_336_96, 43.146_800_987_981_12),
        (0.0, 0.0),
        (-8.014_230_302_887_336, 294.722_897_598_902_14),
        (116.210_583_574_529_55, 478.089_360_212_767),
        (399.082_253_353_872_83, 199.644_402_666_218_13),
    ];
    let around = circle(0, 150.946_734_300_397_3);
    let s = sketch(&points, 1, &[fit(&[0, 1, 2, 3, 4]), around]);
    let touches = s.with(&[Rule::Tangent(C(0), C(1))]);
    assert!(check(&touches, 1e-6).unwrap());
    let mut larger = touches.clone();
    larger.curves[1] = circle(0, 151.0);
    assert!(!check(&larger, 1e-3).unwrap());
}

#[test]
fn a_spline_that_goes_on_in_a_line_is_not_folded_for_that() {
    let hill = vec![(0.0, 0.0), (60.0, 100.0), (200.0, 20.0)];
    let zigzag = vec![
        (0.0, 0.0),
        (50.0, 80.0),
        (100.0, 0.0),
        (150.0, 80.0),
        (200.0, 0.0),
    ];
    for (mut points, degrees) in [hill, zigzag]
        .into_iter()
        .flat_map(|points| (0..12).map(move |k| (points.clone(), 30.0 * f64::from(k))))
    {
        let count = points.len();
        let along: Vec<usize> = (0..count).collect();
        let back: Vec<usize> = (0..count).rev().collect();
        let (sin, cos) = f64::to_radians(degrees).sin_cos();
        points.push((150.0 * cos, 150.0 * sin));
        for (spline, holds) in [&along, &back].map(|s| [(s, true), (s, false)]).concat() {
            let mut s = sketch(&points, 0, &[fit(spline), line(count, 0)]);
            // The line stays, or nothing does.
            s.still = if holds { vec![0, count] } else { vec![] };
            let name = format!("{spline:?} {degrees} {holds}");
            match solve(&s.with(&[Rule::Curvature(C(0), C(1))])).unwrap() {
                Outcome::Solved(out) => {
                    let ways = (0..=400).map(|k| look(&out.sketch, 0, f64::from(k) / 400.0).1);
                    let ways: Vec<Vec2> = ways.collect();
                    let least = ways.windows(2).map(|two| two[0].dot(two[1]));
                    let least = least.fold(1.0, f64::min);
                    assert!(least > 0.9, "{name}: {least} {out:?}");
                }
                // Only where the line comes from the side that the spline goes to.
                Outcome::Conflicting(_) => assert!(!(130.0..280.0).contains(&degrees), "{name}"),
            }
        }
    }
}

#[test]
fn what_has_to_turn_far_does_not_fly_off() {
    // The line comes back along the spline, and has to go on in it.
    let points = [(0.0, 0.0), (40.0, 30.0), (100.0, 0.0), (60.0, 20.0)];
    let s = sketch(&points, 0, &[fit(&[0, 1, 2]), line(0, 3)]);
    let out = solved(&s.with(&[Rule::Curvature(C(0), C(1))])).sketch;
    let ways = [look(&out, 0, 0.0).1, look(&out, 1, 0.0).1];
    assert!((ways[0] + ways[1]).norm() < 1e-9);
    for (p, &(x, y)) in out.points.iter().zip(&points) {
        assert!(p.dist(v(x, y)) < 200.0, "{out:?}");
    }
}

/// How fast a spline goes at the second point it goes through, as part of its mean speed there.
fn speed(s: &Sketch) -> f64 {
    match s.segment(0).unwrap() {
        Segment::Spline { curve, .. } => curve.eval_ders(curve.knots()[4], 1)[1].norm(),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_spline_gets_no_cusp_where_it_is_tangent() {
    // Four points, the second with a line that goes on past the third: the spline could turn into
    // that on the spot, by stopping there.
    let line_on = |points: &[(f64, f64)]| {
        let s = sketch(points, 0, &[fit(&[0, 1, 2, 3]), line(1, 4)]);
        solved(&s.with(&[Rule::Tangent(C(0), C(1)), Rule::Coincident(P(2), C(1))])).sketch
    };
    let points = [
        (91.0, 98.0),
        (6.0, 97.0),
        (-48.0, -72.0),
        (34.0, -18.0),
        (60.0, 44.0),
    ];
    let out = line_on(&points);
    assert!(speed(&out) > 0.5, "{}: {out:?}", speed(&out));
    let points = [
        (37.0, 25.0),
        (15.0, -96.0),
        (-13.0, 48.0),
        (-80.0, 49.0),
        (-20.0, -33.0),
    ];
    let mut at = line_on(&points);
    let start = at.points[4];
    for k in 1..=10 {
        let to = start.lerp(v(86.0, 52.0), f64::from(k) / 10.0);
        at = drag_point(&at, 4, (to.x, to.y));
        assert!(speed(&at) > 0.04, "{k}: {}", speed(&at));
    }
    // Where the spline slows down it is not made to stop: a closed one with a level line on it.
    let points = [
        (44.5, 61.0),
        (88.0, 97.0),
        (154.0, 35.0),
        (206.5, -83.0),
        (-75.0, 1.0),
        (153.0, 49.0),
    ];
    let s = sketch(&points, 0, &[fit(&[0, 1, 2, 3, 0]), line(4, 5)]);
    let rules = [Rule::Tangent(C(0), C(1)), Rule::Horizontal(C(1), None)];
    let mut at = solved(&s.with(&rules)).sketch;
    let start = at.points[0];
    for k in 1..=4 {
        let to = start + v(12.0, 9.0) * f64::from(k);
        at = drag_point(&at, 0, (to.x, to.y));
        assert!(at.points[0].dist(to) < 1e-3, "{k}: {at:?}");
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
fn curves_that_can_touch_are_found_to() {
    // Some only where they do not go the same way yet, or not where the least is missing for it.
    let line_on = |still, of: &[usize], points: [(f64, f64); 4]| {
        sketch(&points, still, &[control(of), line(1, 3)])
    };
    for s in [
        line_on(
            0,
            &[0, 1, 2],
            [(1.0, 64.0), (105.5, -92.0), (84.0, -2.0), (35.0, -51.0)],
        ),
        line_on(
            3,
            &[0, 1, 2],
            [(25.0, -21.0), (53.0, 11.0), (81.5, 20.0), (123.0, -58.0)],
        ),
        line_on(
            0,
            &[0, 1, 2, 0],
            [(20.0, 6.0), (86.5, 32.0), (121.5, 72.0), (130.0, -68.0)],
        ),
    ] {
        let out = solved(&s.with(&[Rule::Tangent(C(0), C(1))])).sketch;
        assert!(touch(&out, 0, 1).1 < 1e-6, "{out:?}");
        // And there it is found again, as near as looking for the place comes.
        let again = solved(&out).sketch;
        for (one, other) in out.points.iter().zip(&again.points) {
            assert!(one.dist(*other) < 1e-9, "{out:?} {again:?}");
        }
        // It is checked where that is, and not when the line is moved away from there.
        assert!(
            check(&out, 1e-9).unwrap()
                && !check(&s.with(&[Rule::Tangent(C(0), C(1))]), 1e-3).unwrap()
        );
        let mut beside = out.clone();
        beside.points[3] = beside.points[3] + v(0.02, 0.02);
        assert!(!check(&beside, 1e-4).unwrap() && check(&beside, 0.1).unwrap());
    }
    // Also a circle far smaller than the spline is long.
    let s = hill(&[(3.0, 5.3)], &[circle(3, 0.05)]);
    let out = solved(&s.with(&[Rule::Tangent(C(0), C(1))])).sketch;
    assert_eq!(solved(&out).sketch, out);
}

#[test]
fn splines_are_mirrored_point_by_point() {
    // The second starts elsewhere and goes round the other way.
    let half = [(10.0, 0.0), (40.0, 5.0), (45.0, 50.0), (12.0, 40.0)];
    let mut points = vec![(0.0, 0.0), (0.0, 10.0)];
    points.extend(half);
    points.extend([(-44.0, 47.0), (-42.0, 5.0), (-8.0, 1.0), (-12.0, 44.0)]);
    let one = [2, 3, 4, 5];
    for (closed, two, pairs) in [
        (false, [8, 7, 6, 9], [8, 7, 6, 9]),
        (false, [9, 6, 7, 8], [8, 7, 6, 9]),
        (true, [6, 9, 8, 7], [8, 7, 6, 9]),
        (true, [6, 7, 8, 9], [8, 7, 6, 9]),
    ] {
        for make in [fit, control] {
            let of = |points: [usize; 4]| {
                let first = closed.then_some(points[0]);
                make(&points.into_iter().chain(first).collect::<Vec<_>>())
            };
            let s = sketch(&points, 2, &[line(0, 1), of(one), of(two)]);
            let rule = Rule::Symmetric {
                a: C(1),
                b: C(2),
                over: C(0),
            };
            let out = solved(&s.with(&[rule]));
            for (a, b) in one.into_iter().zip(pairs) {
                let (a, b) = (out.sketch.points[a], out.sketch.points[b]);
                assert!(a.dist(v(-b.x, b.y)) < 1e-9, "{a:?} and {b:?}");
            }
            let image = look(&out.sketch, 1, 0.3).0;
            assert!(off(&out.sketch, 2, v(-image.x, image.y)) < 1e-6);
            assert_eq!(out.freedom, 8);
        }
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
fn a_line_is_dragged_round_a_closed_spline() {
    let around = |k: usize| {
        let (sin, cos) = (k as f64 * std::f64::consts::TAU / 12.0).sin_cos();
        (100.0 * cos, 60.0 * sin)
    };
    let mut points: Vec<_> = (0..12).map(around).collect();
    points.extend([(-90.0, 61.0), (90.0, 61.0)]);
    let all: Vec<usize> = (0..12).chain([0]).collect();
    for spline in [fit(&all), control(&all)] {
        let s = sketch(&points, 12, &[spline, line(12, 13)]);
        let s = s.with(&[Rule::Tangent(C(0), C(1)), length(C(1), 180.0)]);
        let mut at = solved(&s).sketch;
        let start = at.points[13];
        let mut round = 0.0;
        // The end of the line goes round once, and the place where it touches goes along.
        for k in 1..=60 {
            let (sin, cos) = (f64::from(k) * -std::f64::consts::TAU / 60.0).sin_cos();
            let to = v(start.x * cos - start.y * sin, start.x * sin + start.y * cos);
            let before = touch(&at, 0, 1).0;
            at = drag_point(&at, 13, (to.x, to.y));
            let (now, far) = touch(&at, 0, 1);
            assert!(
                far < 1e-6 && (at.radius(1) - 180.0).abs() < 1e-9,
                "{k}: {far}"
            );
            assert!(now.dist(before) < 45.0, "{k}: from {before:?} to {now:?}");
            assert!(at.points[13].dist(to) < 1e-3, "{k}: {:?}", at.points[13]);
            round += before.cross(now) / (before.norm() * now.norm());
        }
        assert!((round + std::f64::consts::TAU).abs() < 0.1, "{round}");
    }
}

#[test]
fn a_spline_is_dragged_by_a_point_on_it_and_by_the_place_it_is_held_at() {
    // Along the hill, as near to the pointer as it goes, and no further than the end.
    let s = solved(&hill(&[(3.0, 5.0)], &[]).with(&[Rule::Coincident(P(3), C(0))])).sketch;
    let there = drag_point(&s, 3, (10.0, 30.0));
    assert!(there.points[3].dist(v(10.0, 10.0)) < 1e-3, "{there:?}");
    let there = drag_point(&there, 3, (40.0, -5.0));
    assert!(there.points[3].dist(v(20.0, 0.0)) < 1e-6, "{there:?}");
    let there = drag_point(&s, 3, (25.0, 17.5));
    assert!(there.points[3].dist(v(15.0, 7.5)) < 1e-3, "{there:?}");
    // A line that rocks on a flat hill touches it far from where it did.
    let points = [
        (0.0, 0.0),
        (500.0, 10.0),
        (1000.0, 0.0),
        (450.0, 5.2),
        (550.0, 5.2),
    ];
    let flat = sketch(&points, 3, &[control(&[0, 1, 2]), line(3, 4)]);
    let flat = solved(&flat.with(&[Rule::Tangent(C(0), C(1)), length(C(1), 100.0)])).sketch;
    let to = flat.points[4] + v(0.0, 0.5);
    assert!(drag_point(&flat, 4, (to.x, to.y)).points[4].dist(to) < 1e-6);
    // The whole of one goes along.
    let points = [(0.0, 0.0), (30.0, 25.0), (70.0, 20.0), (100.0, 5.0)];
    for spline in [fit(&[0, 1, 2, 3]), control(&[0, 1, 2, 3, 0])] {
        let s = sketch(&points, 0, &[spline]);
        let held = look(&s, 0, 0.3).0;
        let pull = |to| Pull::Spline {
            spline: 0,
            at: 0.3,
            to,
        };
        let out = drag(&s, &pull(held + v(12.0, -7.0))).unwrap();
        for (p, q) in out.points.iter().zip(&s.points) {
            assert!(p.dist(*q + v(12.0, -7.0)) < 1e-6, "{out:?}");
        }
        // One end stays, and the place still gets there.
        let held_end = s.with(&[Rule::Fix(P(3))]);
        let out = drag(&held_end, &pull(held + v(12.0, -7.0))).unwrap();
        assert_eq!(out.points[3], s.points[3]);
        assert!(out.points[0].dist(v(12.0, -7.0)) < 1e-3, "{out:?}");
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
        // No end in common, no end at all, no spline.
        Rule::Curvature(C(1), C(2)),
        Rule::Curvature(C(0), C(3)),
        Rule::Curvature(C(0), P(0)),
        Rule::Curvature(C(0), C(6)),
        Rule::Curvature(C(2), C(6)),
    ] {
        refused(&s.with(&[rule]));
    }
    let mut more = s.clone();
    more.curves.push(fit(&[0, 1, 2, 3]));
    refused(&more.with(&[mirrored(C(0), C(7))]));
    let to = v(1.0, 1.0);
    for (spline, at) in [(2, 0.5), (0, 1.5), (0, f64::NAN), (9, 0.5)] {
        let pull = Pull::Spline { spline, at, to };
        assert!(drag(&s, &pull).is_err(), "{pull:?}");
    }
}

#[test]
fn a_step_that_throws_a_spline_far_off_does_not_take_for_ever() {
    // Two of the points that pull at a closed spline are to be one, which it cannot be then.
    let points = [
        (-88.39458273505669, 312.6364921551386),
        (147.9657214820743, 216.37584760396166),
        (-162.2811572180603, -18.09862672859008),
        (185.28525244342657, 60.923483968196734),
        (147.9657214820743, 216.37584760396166),
        (-168.64758543473587, -300.3830419291283),
        (-47.247951738834175, -144.72564657396188),
        (-162.2811572180603, -18.09862672859008),
    ];
    let s = sketch(&points, 0, &[control(&[0, 1, 2, 0]), fit(&[3, 4, 5, 6, 7])]);
    let s = s.with(&[
        Rule::Coincident(P(7), P(2)),
        Rule::Coincident(P(4), P(1)),
        Rule::Tangent(C(0), C(1)),
        Rule::Coincident(P(7), P(4)),
    ]);
    assert_eq!(conflicts(&s), [[0, 1, 3]]);
}
