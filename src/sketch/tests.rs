use super::{
    Axis::{U, V},
    Item::{Curve as C, Point as P},
    *,
};
use crate::{Error, tol::RESOLVED};

mod splines;

fn v(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

/// A sketch with points, the first `still` of which never move, and curves.
fn sketch(points: &[(f64, f64)], still: usize, curves: &[Curve]) -> Sketch {
    Sketch {
        points: points.iter().map(|&(x, y)| v(x, y)).collect(),
        still: (0..still).collect(),
        curves: curves.to_vec(),
        rules: Vec::new(),
    }
}

fn line(from: usize, to: usize) -> Curve {
    Curve::Line { from, to }
}

fn circle(centre: usize, radius: f64) -> Curve {
    Curve::Circle { centre, radius }
}

fn arc(centre: usize, from: usize, to: usize) -> Curve {
    Curve::Arc { centre, from, to }
}

fn length(a: Item, value: f64) -> Rule {
    apart(a, None, value)
}

fn apart(a: Item, b: Option<Item>, value: f64) -> Rule {
    Rule::Distance {
        a,
        b,
        along: None,
        value,
    }
}

fn along(a: Item, b: Option<Item>, axis: Axis, value: f64) -> Rule {
    Rule::Distance {
        a,
        b,
        along: Some(axis),
        value,
    }
}

impl Sketch {
    fn with(&self, rules: &[Rule]) -> Sketch {
        let mut out = self.clone();
        out.rules.extend(rules);
        out
    }

    fn radius(&self, curve: usize) -> f64 {
        match self.curves[curve] {
            Curve::Circle { radius, .. } => radius,
            Curve::Arc { centre, from, .. } => self.points[centre].dist(self.points[from]),
            Curve::Line { from, to } => self.points[from].dist(self.points[to]),
            _ => panic!("a spline has no radius"),
        }
    }
}

#[track_caller]
fn solved(s: &Sketch) -> Solved {
    match solve(s).unwrap() {
        Outcome::Solved(out) => out,
        Outcome::Conflicting(c) => panic!("conflicts {c:?} in {s:?}"),
    }
}

#[track_caller]
fn conflicts(s: &Sketch) -> Vec<Vec<usize>> {
    match solve(s).unwrap() {
        Outcome::Conflicting(c) => c,
        Outcome::Solved(out) => panic!("solved as {out:?}"),
    }
}

/// Without any one of the rules `found` the rest can be true.
#[track_caller]
fn assert_least(s: &Sketch, found: &[usize]) {
    for &leave in found {
        let mut fewer = s.clone();
        let rest = found.iter().filter(|&&r| r != leave);
        fewer.rules = rest.map(|&r| s.rules[r]).collect();
        solved(&fewer);
    }
}

#[track_caller]
fn assert_at(s: &Sketch, points: &[(f64, f64)]) {
    assert_eq!(s.points.len(), points.len());
    for (k, (p, &(x, y))) in s.points.iter().zip(points).enumerate() {
        assert!(
            p.dist(v(x, y)) < 1e-7,
            "point {k} is at {p:?}, not {x}, {y}"
        );
    }
}

#[test]
fn each_rule_moves_what_is_free_the_shortest_way() {
    // What is still is the first points. The rest has one nearest place, worked out by hand.
    type Case = (Sketch, Vec<Rule>, Vec<(f64, f64)>);
    let base = [(0.0, 0.0), (10.0, 0.0)];
    let on_base = |more: &[(f64, f64)], curves: &[Curve]| {
        let curves = [&[line(0, 1)], curves].concat();
        sketch(&[&base, more].concat(), 2, &curves)
    };
    let half = 0.5_f64.sqrt();
    let cases: Vec<Case> = vec![
        // Points and curves on each other.
        (
            sketch(&[(0.0, 0.0), (4.0, 2.0)], 0, &[]),
            vec![Rule::Coincident(P(0), P(1))],
            vec![(2.0, 1.0); 2],
        ),
        (
            on_base(&[(3.0, 4.0)], &[]),
            vec![Rule::Coincident(P(2), C(0))],
            vec![base[0], base[1], (3.0, 0.0)],
        ),
        // Past its end, a line goes on.
        (
            on_base(&[(13.0, 4.0)], &[]),
            vec![Rule::Coincident(C(0), P(2))],
            vec![base[0], base[1], (13.0, 0.0)],
        ),
        (
            sketch(&[(0.0, 0.0), (6.0, 8.0)], 1, &[circle(0, 5.0)]),
            vec![
                Rule::Radius {
                    a: C(0),
                    value: 5.0,
                },
                Rule::Coincident(P(1), C(0)),
            ],
            vec![(0.0, 0.0), (3.0, 4.0)],
        ),
        (
            sketch(
                &[(0.0, 0.0), (5.0, 0.0), (0.0, 5.0), (-6.0, -8.0)],
                3,
                &[arc(0, 1, 2)],
            ),
            vec![Rule::Coincident(P(3), C(0))],
            vec![(0.0, 0.0), (5.0, 0.0), (0.0, 5.0), (-3.0, -4.0)],
        ),
        // Level and upright.
        (
            sketch(&[(0.0, 0.0), (10.0, 2.0)], 0, &[]),
            vec![Rule::Horizontal(P(0), Some(P(1)))],
            vec![(0.0, 1.0), (10.0, 1.0)],
        ),
        (
            sketch(&[(0.0, 0.0), (2.0, 10.0)], 0, &[]),
            vec![Rule::Vertical(P(0), Some(P(1)))],
            vec![(1.0, 0.0), (1.0, 10.0)],
        ),
        // Two lines, the second with a length and one end that is still.
        (
            sketch(
                &[(0.0, 0.0), (10.0, 0.0), (0.0, 5.0), (3.0, 9.0)],
                3,
                &[line(0, 1), line(2, 3)],
            ),
            vec![length(C(1), 5.0), Rule::Parallel(C(0), C(1))],
            vec![(0.0, 0.0), (10.0, 0.0), (0.0, 5.0), (5.0, 5.0)],
        ),
        (
            sketch(
                &[(0.0, 0.0), (10.0, 0.0), (0.0, 5.0), (3.0, 9.0)],
                3,
                &[line(0, 1), line(2, 3)],
            ),
            vec![length(C(1), 5.0), Rule::Perpendicular(C(0), C(1))],
            vec![(0.0, 0.0), (10.0, 0.0), (0.0, 5.0), (0.0, 10.0)],
        ),
        (
            on_base(&[(20.0, 1.0), (28.0, 3.0)], &[line(2, 3)]),
            vec![Rule::Collinear(C(1), C(0))],
            vec![base[0], base[1], (20.0, 0.0), (28.0, 0.0)],
        ),
        (
            on_base(&[(0.0, 3.0), (8.0, 5.0)], &[line(2, 3)]),
            vec![apart(C(0), Some(C(1)), 7.0)],
            vec![base[0], base[1], (0.0, 7.0), (8.0, 7.0)],
        ),
        // Distances, along an axis too.
        (
            sketch(&[(0.0, 0.0), (3.0, 4.0)], 1, &[]),
            vec![apart(P(0), Some(P(1)), 10.0)],
            vec![(0.0, 0.0), (6.0, 8.0)],
        ),
        (
            sketch(&[(0.0, 0.0), (3.0, 4.0)], 1, &[line(0, 1)]),
            vec![along(C(0), None, U, 10.0)],
            vec![(0.0, 0.0), (10.0, 4.0)],
        ),
        (
            sketch(&[(0.0, 0.0), (3.0, -4.0)], 1, &[]),
            vec![along(P(0), Some(P(1)), V, 10.0)],
            vec![(0.0, 0.0), (3.0, -10.0)],
        ),
        (
            on_base(&[(3.0, 4.0)], &[]),
            vec![apart(P(2), Some(C(0)), 6.0)],
            vec![base[0], base[1], (3.0, 6.0)],
        ),
        // Half way, and mirrored.
        (
            on_base(&[(3.0, 4.0)], &[]),
            vec![Rule::Midpoint {
                point: P(2),
                of: C(0),
            }],
            vec![base[0], base[1], (5.0, 0.0)],
        ),
        (
            on_base(&[(3.0, 4.0), (5.0, -6.0)], &[]),
            vec![Rule::Symmetric {
                a: P(2),
                b: P(3),
                over: C(0),
            }],
            vec![base[0], base[1], (4.0, 5.0), (4.0, -5.0)],
        ),
        // The second line runs the other way than the image of the first.
        (
            on_base(
                &[(1.0, 1.0), (5.0, 3.0), (5.0, -5.0), (1.0, -1.0)],
                &[line(2, 3), line(4, 5)],
            ),
            vec![Rule::Symmetric {
                a: C(1),
                b: C(2),
                over: C(0),
            }],
            vec![
                base[0],
                base[1],
                (1.0, 1.0),
                (5.0, 4.0),
                (5.0, -4.0),
                (1.0, -1.0),
            ],
        ),
        (
            on_base(
                &[(3.0, 4.0), (5.0, -6.0)],
                &[circle(2, 1.0), circle(3, 3.0)],
            ),
            vec![Rule::Symmetric {
                a: C(1),
                b: C(2),
                over: C(0),
            }],
            vec![base[0], base[1], (4.0, 5.0), (4.0, -5.0)],
        ),
        // A circle and what it touches, of which only the circle can move, or only its radius.
        (
            on_base(&[(5.0, 4.0)], &[circle(2, 3.0)]),
            vec![
                Rule::Radius {
                    a: C(1),
                    value: 3.0,
                },
                Rule::Tangent(C(0), C(1)),
            ],
            vec![base[0], base[1], (5.0, 3.0)],
        ),
        (
            sketch(
                &[(0.0, 0.0), (6.0, 8.0)],
                1,
                &[circle(0, 5.0), circle(1, 4.0)],
            ),
            vec![
                Rule::Radius {
                    a: C(0),
                    value: 5.0,
                },
                Rule::Diameter {
                    a: C(1),
                    value: 6.0,
                },
                Rule::Tangent(C(0), C(1)),
            ],
            vec![(0.0, 0.0), (4.8, 6.4)],
        ),
        (
            sketch(
                &[(0.0, 0.0), (0.6, 0.8)],
                1,
                &[circle(0, 5.0), circle(1, 3.0)],
            ),
            vec![
                Rule::Radius {
                    a: C(0),
                    value: 5.0,
                },
                Rule::Radius {
                    a: C(1),
                    value: 3.0,
                },
                Rule::Tangent(C(0), C(1)),
            ],
            vec![(0.0, 0.0), (1.2, 1.6)],
        ),
        (
            sketch(
                &[(0.0, 0.0), (4.0, 2.0)],
                1,
                &[circle(0, 5.0), circle(1, 3.0)],
            ),
            vec![Rule::Concentric(C(0), C(1))],
            vec![(0.0, 0.0); 2],
        ),
        // An angle at the end two lines share, whichever way they are drawn.
        (
            on_base(&[(2.0, 0.1)], &[line(2, 0)]),
            vec![
                length(C(1), 5.0),
                Rule::Angle {
                    a: C(0),
                    b: C(1),
                    degrees: 45.0,
                },
            ],
            vec![base[0], base[1], (5.0 * half, 5.0 * half)],
        ),
    ];
    for (s, rules, points) in cases {
        let s = s.with(&rules);
        let out = solved(&s);
        println!("{rules:?}");
        assert_at(&out.sketch, &points);
        assert_eq!(out.redundant, [0; 0], "{rules:?}");
    }
}

#[test]
fn radii_and_lengths_become_equal_half_way() {
    let points = [
        (0.0, 0.0),
        (50.0, 0.0),
        (0.0, 20.0),
        (10.0, 20.0),
        (50.0, 20.0),
        (64.0, 20.0),
    ];
    let curves = [circle(0, 3.0), circle(1, 5.0), line(2, 3), line(4, 5)];
    let s = sketch(&points, 0, &curves).with(&[Rule::Equal(C(0), C(1)), Rule::Equal(C(2), C(3))]);
    let out = solved(&s).sketch;
    assert_eq!(out.radius(0).to_bits(), out.radius(1).to_bits());
    assert!((out.radius(0) - 4.0).abs() < 1e-9);
    for k in [2, 3] {
        assert!((out.radius(k) - 12.0).abs() < 1e-9);
    }
}

#[test]
fn arcs_touch_at_the_end_they_share_on_the_side_they_are() {
    // A quarter circle that ends at the top, and an arc that goes on from there, its centre above
    // the end or below it.
    for (centre, to) in [((1.0, 17.0), (7.0, 17.0)), ((1.0, 4.0), (-6.0, 4.0))] {
        let points = [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0), centre, to];
        let s = sketch(&points, 3, &[arc(0, 1, 2), arc(3, 2, 4)]);
        let out = solved(&s.with(&[Rule::Tangent(C(1), C(0))]));
        let at = out.sketch.points[3];
        assert!(at.x.abs() < 1e-9 && (at.y - centre.1).abs() < 1.0, "{at:?}");
        // Along the line, and round the arc.
        assert_eq!(out.freedom, 2);
    }
}

#[test]
fn an_arc_is_mirrored_whole() {
    let points = [
        (0.0, 0.0),
        (0.0, 10.0),
        (5.0, 0.0),
        (9.0, 0.0),
        (5.0, 4.0),
        (-6.0, 1.0),
        (-6.0, 4.0),
        (-11.0, 1.0),
    ];
    let s = sketch(&points, 2, &[line(0, 1), arc(2, 3, 4), arc(5, 6, 7)]);
    let out = solved(&s.with(&[Rule::Symmetric {
        a: C(1),
        b: C(2),
        over: C(0),
    }]))
    .sketch;
    for (a, b) in [(2, 5), (3, 7), (4, 6)] {
        let (a, b) = (out.points[a], out.points[b]);
        assert!(a.dist(v(-b.x, b.y)) < 1e-9, "{a:?} and {b:?}");
    }
}

#[test]
fn what_is_fixed_stays_where_it_is() {
    let points = [
        (0.0, 0.0),
        (10.0, 1.0),
        (30.0, 0.0),
        (50.0, 0.0),
        (55.0, 0.0),
        (50.0, 5.0),
    ];
    let s = sketch(&points, 0, &[line(0, 1), circle(2, 4.0), arc(3, 4, 5)]);
    let mut fixed = s.with(&[Rule::Fix(C(0)), Rule::Fix(C(1)), Rule::Fix(C(2))]);
    // Free points come to them.
    for (k, x) in [(0, 5.0), (1, 36.0), (2, 58.0)] {
        fixed.points.push(v(x, 3.0));
        fixed.rules.push(Rule::Coincident(P(6 + k), C(k)));
    }
    let out = solved(&fixed);
    assert_eq!(
        (&out.sketch.points[..6], &out.sketch.curves),
        (&s.points[..], &s.curves)
    );
    assert_eq!((out.freedom, out.redundant), (3, vec![]));
    assert_eq!(out.curves_move, [false; 3]);
    // And a size of one that is fixed cannot be another.
    for (k, rule) in [
        length(C(0), 12.0),
        Rule::Radius {
            a: C(1),
            value: 5.0,
        },
        Rule::Radius {
            a: C(2),
            value: 4.0,
        },
    ]
    .into_iter()
    .enumerate()
    {
        assert_eq!(conflicts(&fixed.with(&[rule])), [[k, 6]]);
    }
}

#[test]
fn slopes_are_the_derivatives_of_the_laws() {
    // Every kind of measure, at a place where no rule is true.
    let points = [
        (0.0, 0.0),
        (9.0, 2.0),
        (3.0, 7.0),
        (-4.0, 5.0),
        (6.0, -3.0),
        (1.0, 8.5),
    ];
    let curves = [
        line(0, 1),
        line(2, 3),
        circle(4, 2.5),
        arc(1, 2, 5),
        line(3, 5),
    ];
    let s = sketch(&points, 0, &curves).with(&[
        Rule::Coincident(P(5), C(0)),
        Rule::Coincident(P(3), C(2)),
        Rule::Parallel(C(0), C(1)),
        Rule::Perpendicular(C(0), C(4)),
        Rule::Tangent(C(1), C(2)),
        Rule::Tangent(C(1), C(3)),
        Rule::Tangent(C(2), C(3)),
        Rule::Equal(C(0), C(1)),
        Rule::Symmetric {
            a: P(2),
            b: P(4),
            over: C(0),
        },
        Rule::Angle {
            a: C(0),
            b: C(4),
            degrees: 100.0,
        },
    ]);
    let laws = laws::Laws::new(&s).unwrap();
    let x = laws.start.clone();
    let reach = laws::Law::new(vec![(2.0, laws::Measure::Reach(v(3.0, 3.0), 4))], 0.0);
    let turn = laws.turning(&Rule::Vertical(C(4), None)).unwrap();
    let mut all = vec![reach, turn];
    all.extend(laws.own());
    all.extend(s.rules.iter().flat_map(|r| laws.of(r).unwrap()));
    assert_slopes(&all, &x, 1e-8);
}

#[track_caller]
fn assert_slopes(all: &[laws::Law], x: &[f64], within: f64) {
    for law in all {
        let mut slopes = vec![0.0; x.len()];
        law.read(x, |v, g| slopes[v] += g);
        for (k, slope) in slopes.iter().enumerate() {
            let at = |d: f64| {
                let mut x = x.to_vec();
                x[k] += d;
                law.read(&x, |_, _| ())
            };
            let expected = (at(1e-5) - at(-1e-5)) / 2e-5;
            assert!(
                (slope - expected).abs() < within,
                "{law:?} along {k}: {slope} for {expected}"
            );
        }
    }
}

#[test]
fn a_rule_keeps_the_side_sense_and_direction_it_has() {
    // A point below a line, or right of one drawn the other way, stays there.
    for (from, to) in [(0, 1), (1, 0)] {
        let s = sketch(
            &[(0.0, 0.0), (10.0, 0.0), (5.0, -1.0)],
            2,
            &[line(from, to)],
        );
        let out = solved(&s.with(&[apart(P(2), Some(C(0)), 80.0)]));
        assert_at(&out.sketch, &[(0.0, 0.0), (10.0, 0.0), (5.0, -80.0)]);
    }
    // A line drawn against another stays against it, however near to square it was.
    let s = sketch(
        &[(0.0, 0.0), (10.0, 0.0), (0.0, 5.0), (-1.0, 15.0)],
        3,
        &[line(0, 1), line(2, 3)],
    );
    let out = solved(&s.with(&[Rule::Parallel(C(0), C(1))])).sketch;
    assert!(out.points[3].x < -1.0 && (out.points[3].y - 5.0).abs() < 1e-9);
    // An angle grows on the side it is on, far past where the nearer answer would be the mirrored.
    for side in [1.0, -1.0] {
        let s = sketch(
            &[(0.0, 0.0), (10.0, 0.0), (10.0, side)],
            2,
            &[line(0, 1), line(0, 2)],
        );
        let angle = |degrees| Rule::Angle {
            a: C(0),
            b: C(1),
            degrees,
        };
        let out = solved(&s.with(&[length(C(1), 10.0), angle(150.0)])).sketch;
        let x = 10.0 * (0.75_f64).sqrt();
        assert_at(&out, &[(0.0, 0.0), (10.0, 0.0), (-x, side * 5.0)]);
    }
    // A circle inside another stays inside when it grows, and one outside, outside.
    let two = |x: f64| {
        sketch(
            &[(0.0, 0.0), (x, 0.0)],
            1,
            &[circle(0, 50.0), circle(1, 10.0)],
        )
    };
    for (x, value, at) in [(38.0, 30.0, 20.0), (62.0, 30.0, 80.0)] {
        let rules = [
            Rule::Radius {
                a: C(0),
                value: 50.0,
            },
            Rule::Radius { a: C(1), value },
            Rule::Tangent(C(0), C(1)),
        ];
        assert_at(
            &solved(&two(x).with(&rules)).sketch,
            &[(0.0, 0.0), (at, 0.0)],
        );
    }
}

#[test]
fn a_line_that_has_to_turn_far_does_not_fly_off() {
    let points = [(0.0, 0.0), (100.0, 0.0), (99.0, 5.0)];
    for degrees in [120.0, 150.0, 180.0] {
        let s = sketch(&points, 2, &[line(0, 1), line(0, 2)]);
        let angle = Rule::Angle {
            a: C(0),
            b: C(1),
            degrees,
        };
        let out = solved(&s.with(&[angle])).sketch;
        assert!(out.radius(1) < 500.0, "{degrees}: {}", out.radius(1));
    }
}

/// Equal sides round a circle at 0 with radius 500, that touch it or have their ends on it: first its
/// centre, then the corners, and for sides that touch it the middle of the first. After the sides comes
/// a line that is still.
fn polygon(count: usize, touches: bool, turn: f64) -> Sketch {
    let half = std::f64::consts::PI / count as f64;
    let far = if touches { 500.0 / half.cos() } else { 500.0 };
    let corner = |k: usize| {
        let turn = turn + 2.0 * half * k as f64;
        (far * turn.cos(), far * turn.sin())
    };
    let mut points = vec![(0.0, 0.0)];
    points.extend((0..count).map(corner));
    let (one, two) = (points[1], points[2]);
    points.push((0.5 * (one.0 + two.0), 0.5 * (one.1 + two.1)));
    points.extend([(800.0, -100.0), (1100.0, -10.0)]);
    let mut curves = vec![circle(0, 500.0)];
    curves.extend((0..count).map(|k| line(1 + k, 1 + (k + 1) % count)));
    curves.push(line(count + 2, count + 3));
    let mut s = sketch(&points, 0, &curves);
    s.still = vec![count + 2, count + 3];
    s.rules.push(Rule::Midpoint {
        point: P(count + 1),
        of: C(1),
    });
    match touches {
        true => {
            s.rules.push(Rule::Coincident(P(count + 1), C(0)));
            let sides = (1..=count).map(|k| Rule::Tangent(C(k), C(0)));
            s.rules.extend(sides);
        }
        false => {
            let corners = (1..=count).map(|k| Rule::Coincident(P(k), C(0)));
            s.rules.extend(corners);
        }
    }
    let equal = (1..count).map(|k| Rule::Equal(C(k), C(k + 1)));
    s.rules.extend(equal);
    s
}

/// How far a corner of what was made by [`polygon`] is from where the first one says, going round
/// the same way.
fn uneven(s: &Sketch, count: usize) -> f64 {
    let way = |k: usize| s.points[k] - s.points[0];
    let off = (0..count).map(|k| {
        let turn = std::f64::consts::TAU * k as f64 / count as f64;
        let wanted = way(1) * turn.cos() + way(1).perp() * turn.sin();
        way(1 + k).dist(wanted)
    });
    off.fold(0.0, f64::max)
}

#[test]
fn a_polygon_is_turned_whole_by_a_rule_and_stays_as_large() {
    for (count, touches) in [3, 4, 7, 12, 47, 48]
        .into_iter()
        .flat_map(|n| [(n, false), (n, true)])
    {
        let still = C(count + 1);
        for (k, turn) in [0.1, 0.9, 2.2, 3.6, 5.0].into_iter().enumerate() {
            let s = polygon(count, touches, turn);
            let side = C(1 + k % count);
            for rule in [
                Rule::Horizontal(side, None),
                Rule::Vertical(side, None),
                Rule::Parallel(side, still),
                Rule::Perpendicular(still, side),
                Rule::Angle {
                    a: side,
                    b: still,
                    degrees: 25.0,
                },
            ] {
                let out = solved(&s.with(&[rule])).sketch;
                let name = format!("{count} {touches} {turn} {rule:?}");
                assert!(uneven(&out, count) < 1e-6, "{name}: {out:?}");
                assert!(
                    (out.radius(0) - 500.0).abs() < 1e-2,
                    "{name}: {}",
                    out.radius(0)
                );
            }
        }
    }
}

#[test]
fn what_is_drawn_gets_a_hundred_times_smaller_or_larger_at_once() {
    for (count, touches) in [5, 17, 24, 48].map(|n| [(n, false), (n, true)]).concat() {
        let turned = polygon(count, touches, 0.3);
        // With a side that is level it cannot turn instead.
        let top = std::f64::consts::PI * (0.5 - 1.0 / count as f64);
        let level = polygon(count, touches, top).with(&[Rule::Horizontal(C(1), None)]);
        for (s, is_level) in [(turned, false), (level, true)] {
            let (half, third) = (1 + count / 2, 2 + count / 3);
            let far = |a: usize, b: usize| s.points[b] - s.points[a];
            for times in [0.01, 0.02, 0.0746, 0.1, 100.0] {
                for rule in [
                    length(C(1), s.radius(1) * times),
                    apart(P(1), Some(P(half)), far(1, half).norm() * times),
                    along(P(1), Some(P(half)), U, far(1, half).x.abs() * times),
                    apart(P(2), Some(P(third)), far(2, third).norm() * times),
                ] {
                    let out = solved(&s.with(&[rule])).sketch;
                    let off = uneven(&out, count);
                    let name = format!("{count} {touches} {is_level} {times} {rule:?}");
                    assert!(off < 1e-6, "{name}: {off}");
                }
            }
        }
    }
    let plate = Plate::without(&[Plate::WIDTH, Plate::HEIGHT, Plate::RADIUS]);
    for (a, b) in (0..8).flat_map(|a| (0..a).map(move |b| (a, b))) {
        let way = plate.points[a] - plate.points[b];
        for times in [0.01, 0.1, 100.0] {
            for (size, along) in [(way.norm(), None), (way.x, Some(U)), (way.y, Some(V))] {
                let value = size.abs() * times;
                if value > 0.5 {
                    let (a, b) = (P(a), Some(P(b)));
                    solved(&plate.with(&[Rule::Distance { a, b, along, value }]));
                }
            }
        }
    }
    // An arc between two points that nothing holds.
    let s = sketch(
        &[(0.0, 0.0), (300.0, 0.0), (100.0, 280.0)],
        0,
        &[arc(0, 1, 2)],
    );
    for value in [3.0, 30.0, 30_000.0] {
        let out = solved(&s.with(&[Rule::Radius { a: C(0), value }]));
        assert!((out.sketch.radius(0) - value).abs() < 1e-9, "{out:?}");
    }
}

#[test]
fn a_polygon_is_put_on_a_line_with_a_side_that_looks_away_from_it() {
    for (count, touches) in [7, 12, 47, 48].map(|n| [(n, false), (n, true)]).concat() {
        for k in 0..18 {
            let s = polygon(count, touches, (20.0 * k as f64 + 3.7).to_radians());
            let on = Rule::Collinear(C(1 + k % count), C(count + 1));
            let out = solved(&s.with(&[on])).sketch;
            assert!(uneven(&out, count) < 1e-6, "{count} {touches} {k}: {out:?}");
        }
    }
}

#[test]
fn a_rectangle_is_turned_whole_by_a_rule_and_stays_as_large() {
    for degrees in [3.0, 44.0, 91.0, 170.0, 260.0_f64] {
        let u = v(degrees.to_radians().cos(), degrees.to_radians().sin());
        let (w, h) = (u * 900.0, u.perp() * 20.0);
        let corners = [Vec2::ZERO, w, w + h, h].map(|p| (p.x, p.y));
        let sides: Vec<Curve> = (0..4).map(|k| line(k, (k + 1) % 4)).collect();
        let s = sketch(&corners, 0, &sides).with(&[
            Rule::Parallel(C(0), C(2)),
            Rule::Parallel(C(1), C(3)),
            Rule::Perpendicular(C(0), C(1)),
        ]);
        for side in 0..4 {
            for rule in [
                Rule::Horizontal(C(side), None),
                Rule::Vertical(C(side), None),
            ] {
                let out = solved(&s.with(&[rule])).sketch;
                for (k, long) in [(0, 900.0), (1, 20.0)] {
                    assert!(
                        (out.radius(k) - long).abs() < 1e-2,
                        "{degrees} {rule:?} {out:?}"
                    );
                }
            }
        }
    }
}

#[test]
fn a_rule_is_also_tried_from_where_the_sketch_began() {
    // With the rules before it, the lines are where the last one crushes them.
    let points = [
        (0.0, 0.0),
        (-16.0, 58.0),
        (153.0, -224.0),
        (-116.784_658_723_959_75, -195.693_853_720_497_8),
    ];
    let s = sketch(&points, 1, &[arc(2, 0, 3), line(1, 0), line(2, 1)]);
    let out = solved(&s.with(&[
        Rule::Vertical(C(2), None),
        Rule::Vertical(C(1), None),
        Rule::Midpoint {
            point: P(3),
            of: C(1),
        },
        along(C(2), None, V, 45.0),
    ]));
    assert_at(
        &out.sketch,
        &[(0.0, 0.0), (0.0, 60.0), (0.0, 15.0), (0.0, 30.0)],
    );
}

#[test]
fn a_steep_line_is_turned_level_and_not_crushed() {
    for (x, y) in [(3.0, 100.0), (0.0, 100.0), (-3.0, -100.0)] {
        let s = sketch(&[(0.0, 0.0), (x, y)], 1, &[line(0, 1)]);
        let out = solved(&s.with(&[Rule::Horizontal(C(0), None)])).sketch;
        assert_eq!(out.points[1].y.to_bits(), out.points[0].y.to_bits());
        assert!(
            out.points[1].x * if x < 0.0 { -1.0 } else { 1.0 } > 50.0,
            "{out:?}"
        );
    }
}

/// A plate `w` by `h` with corners rounded by `r` and a hole, placed by its left and bottom side.
/// The bottom left end of its bottom side is still.
struct Plate;

impl Plate {
    const BOTTOM: usize = 0;
    const RIGHT: usize = 1;
    const TOP: usize = 2;
    const LEFT: usize = 3;
    const CORNER: usize = 4;
    const HOLE: usize = 8;
    /// The rules that are dimensions.
    const RADIUS: usize = 15;
    const WIDTH: usize = 16;
    const HEIGHT: usize = 17;
    const HOLE_X: usize = 18;

    fn points(w: f64, h: f64, r: f64) -> Vec<(f64, f64)> {
        let (x, y) = (w - r, h - r);
        vec![
            (r, 0.0),
            (x, 0.0),
            (w, r),
            (w, y),
            (x, h),
            (r, h),
            (0.0, y),
            (0.0, r),
            (x, r),
            (x, y),
            (r, y),
            (r, r),
            (100.0, 120.0),
        ]
    }

    fn sized(w: f64, h: f64, r: f64) -> Sketch {
        let mut curves: Vec<Curve> = (0..4).map(|k| line(2 * k, 2 * k + 1)).collect();
        curves.extend((0..4).map(|k| arc(8 + k, 2 * k + 1, (2 * k + 2) % 8)));
        curves.push(circle(12, 17.5));
        let mut rules = vec![
            Rule::Horizontal(C(0), None),
            Rule::Vertical(C(1), None),
            Rule::Horizontal(C(2), None),
            Rule::Vertical(C(3), None),
        ];
        for k in 0..4 {
            rules.push(Rule::Tangent(C(k), C(4 + k)));
            rules.push(Rule::Tangent(C(4 + k), C((k + 1) % 4)));
        }
        rules.extend((5..8).map(|k| Rule::Equal(C(4), C(k))));
        rules.extend([
            Rule::Radius { a: C(4), value: r },
            apart(C(3), Some(P(2)), w),
            apart(P(4), Some(C(0)), h),
            apart(P(12), Some(C(3)), 100.0),
            apart(P(12), Some(C(0)), 120.0),
            Rule::Diameter {
                a: C(8),
                value: 35.0,
            },
        ]);
        sketch(&Plate::points(w, h, r), 1, &curves).with(&rules)
    }

    fn without(rules: &[usize]) -> Sketch {
        let mut out = Plate::sized(600.0, 400.0, 30.0);
        let mut k = 0;
        out.rules.retain(|_| {
            k += 1;
            !rules.contains(&(k - 1))
        });
        out
    }
}

/// Changes the value of a dimension.
fn set(s: &mut Sketch, rule: usize, to: f64) {
    match &mut s.rules[rule] {
        Rule::Radius { value, .. } | Rule::Distance { value, .. } => *value = to,
        other => panic!("{other:?} has no value"),
    }
}

#[test]
fn a_rounded_plate_follows_its_dimensions() {
    // The sides touch the arcs at ends they share, where a distance between them has no slope.
    let mut s = Plate::sized(600.0, 400.0, 30.0);
    let before = solved(&s);
    assert_eq!((before.freedom, before.redundant), (0, vec![]));
    // What is solved stays where it is, to the bit.
    assert_eq!(before.sketch, s);
    assert!(!before.points_move.contains(&true) && !before.curves_move.contains(&true));
    set(&mut s, Plate::WIDTH, 900.0);
    let wide = solved(&s).sketch;
    assert_at(&wide, &Plate::points(900.0, 400.0, 30.0));
    let mut s = wide;
    set(&mut s, Plate::RADIUS, 199.0);
    let round = solved(&s).sketch;
    // The left end of the bottom side is still, so the left side moves away from it.
    let moved: Vec<_> = Plate::points(900.0, 400.0, 199.0)
        .iter()
        .map(|&(x, y)| (x - 169.0, y))
        .collect();
    assert_at(&round, &moved);
}

#[test]
fn what_can_still_move_is_told() {
    let out = solved(&Plate::without(&[Plate::WIDTH, Plate::RADIUS + 5]));
    assert_eq!(out.freedom, 2);
    let moving: Vec<usize> = (0..13).filter(|&p| out.points_move[p]).collect();
    // The right end of the plate and nothing else; the hole can change its size.
    assert_eq!(moving, [1, 2, 3, 4, 8, 9]);
    let moving: Vec<usize> = (0..9).filter(|&k| out.curves_move[k]).collect();
    let expected = [Plate::BOTTOM, Plate::RIGHT, Plate::TOP, 4, 5, Plate::HOLE];
    assert_eq!(moving, expected);
    // With nothing said everything can.
    let mut s = Plate::sized(600.0, 400.0, 30.0);
    s.rules.clear();
    s.still.clear();
    // Two for each point and one for the hole, less one for each arc.
    assert_eq!(solved(&s).freedom, 26 + 1 - 4);
}

#[test]
fn the_last_rule_that_adds_nothing_is_named() {
    let plate = Plate::sized(600.0, 400.0, 30.0);
    let more = plate.rules.len();
    for rule in [
        Rule::Vertical(C(Plate::RIGHT), None),
        Rule::Parallel(C(Plate::LEFT), C(Plate::RIGHT)),
        apart(P(12), Some(C(Plate::RIGHT)), 500.0),
        apart(C(Plate::LEFT), Some(C(Plate::RIGHT)), 600.0),
        Rule::Concentric(C(Plate::CORNER), C(Plate::CORNER)),
        Rule::Fix(P(3)),
    ] {
        if matches!(rule, Rule::Concentric(..)) {
            // A thing is always where it is itself, but that is no rule.
            assert!(matches!(
                solve(&plate.with(&[rule])),
                Err(Error::InvalidInput(_))
            ));
            continue;
        }
        let out = solved(&plate.with(&[rule]));
        assert_eq!((out.redundant, out.freedom), (vec![more], 0), "{rule:?}");
    }
    // Two of three corners that are square make the fourth, whatever is said first.
    let four = [(0.0, 0.0), (10.0, 0.0), (10.0, 5.0), (0.0, 5.0)];
    let sides: Vec<Curve> = (0..4).map(|k| line(k, (k + 1) % 4)).collect();
    let square: Vec<Rule> = (0..4)
        .map(|k| Rule::Perpendicular(C(k), C((k + 1) % 4)))
        .collect();
    let out = solved(&sketch(&four, 0, &sides).with(&square));
    assert_eq!((out.redundant, out.freedom), (vec![3], 5));
}

#[test]
fn a_rule_that_only_seems_to_add_nothing_is_not_named() {
    // A point as far from both ends of a base as they allow lies on it. There neither distance has a
    // slope of its own, but without either the point can go round.
    let s = sketch(&[(0.0, 0.0), (70.0, 0.0), (30.0, 0.0)], 2, &[]);
    let rules = [apart(P(0), Some(P(2)), 30.0), apart(P(1), Some(P(2)), 40.0)];
    assert_eq!(solved(&s.with(&rules)).redundant, [0; 0]);
}

#[test]
fn a_conflict_names_the_few_rules_in_it() {
    let plate = Plate::sized(600.0, 400.0, 30.0);
    let more = plate.rules.len();
    // The hole is 100 from the left and 450 from the right of 600.
    let s = plate.with(&[apart(P(12), Some(C(Plate::RIGHT)), 450.0)]);
    let found = conflicts(&s);
    assert_eq!(found.len(), 1);
    assert!(found[0].len() <= 5, "{found:?}");
    for rule in [Plate::WIDTH, Plate::HOLE_X, more] {
        assert!(found[0].contains(&rule), "{found:?}");
    }
    assert_least(&s, &found[0]);
    // Two conflicts that have nothing to do with each other are two.
    let s = plate.with(&[
        apart(P(12), Some(C(Plate::RIGHT)), 450.0),
        Rule::Radius {
            a: C(Plate::HOLE),
            value: 20.0,
        },
    ]);
    let found = conflicts(&s);
    assert_eq!(found.len(), 2, "{found:?}");
    assert_eq!(found[1], [Plate::RADIUS + 5, more + 1]);
}

#[test]
fn a_conflict_with_many_rules_in_it_is_found_before_the_work_runs_out() {
    // Beside the polygon two points that have nothing to do with it.
    let beside = |mut s: Sketch| {
        let first = s.points.len();
        s.points.extend([v(-900.0, 0.0), v(-900.0, 50.0)]);
        s.with(&[Rule::Vertical(P(first), Some(P(first + 1)))])
    };
    // Sides that are near each other are never square to each other, both level or parallel.
    let level = |side| Rule::Horizontal(C(side), None);
    for more in [
        vec![Rule::Perpendicular(C(1), C(2))],
        vec![level(1), level(3)],
        vec![Rule::Parallel(C(1), C(3))],
    ] {
        let s = beside(polygon(48, false, 0.3));
        let free = s.rules.len() - 1;
        let s = s.with(&more);
        let found = conflicts(&s);
        assert_eq!(found.len(), 1, "{more:?}");
        assert!(found[0].contains(&(s.rules.len() - 1)));
        assert!(!found[0].contains(&free), "{more:?}");
        // Without what is named, the rest can be true.
        let mut rest = s.clone();
        let mut index = 0..;
        rest.rules
            .retain(|_| !found[0].contains(&index.next().unwrap()));
        solved(&rest);
    }
}

#[test]
fn lengths_that_do_not_reach_are_a_conflict() {
    let s = sketch(
        &[(0.0, 0.0), (30.0, 0.0), (30.0, 40.0)],
        0,
        &[line(0, 1), line(1, 2), line(2, 0)],
    );
    let sides = |c| [length(C(0), 30.0), length(C(1), 40.0), length(C(2), c)];
    assert_eq!(solved(&s.with(&sides(69.0))).freedom, 3);
    assert_eq!(conflicts(&s.with(&sides(71.0))), [[0, 1, 2]]);
}

#[test]
fn what_is_only_true_of_nothing_is_not_solved() {
    // Level and upright at once is a line of no length.
    let s = sketch(&[(0.0, 0.0), (30.0, 5.0)], 0, &[line(0, 1)]);
    let both = [Rule::Horizontal(C(0), None), Rule::Vertical(C(0), None)];
    assert_eq!(conflicts(&s.with(&both)), [[0, 1]]);
    // Corners that take all of the side between them, or more: the side goes to nothing, or would
    // have to turn round.
    for radius in [200.0, 250.0] {
        let mut s = Plate::sized(600.0, 400.0, 30.0);
        set(&mut s, Plate::RADIUS, radius);
        let found = conflicts(&s);
        assert!(
            found[0].contains(&Plate::RADIUS) && found[0].contains(&Plate::HEIGHT),
            "{found:?}"
        );
        assert_least(&s, &found[0]);
    }
    // Neither is one that would have to turn round: 10 right of a point that is left of its start.
    let s = sketch(&[(0.0, 0.0), (-15.0, 0.0), (10.0, 0.0)], 2, &[line(0, 2)]);
    let right = along(P(1), Some(P(2)), U, 10.0);
    conflicts(&s.with(&[Rule::Horizontal(C(0), None), right]));
    // A line cannot touch a circle and go through its centre, also where the end of the line that
    // is to be on the circle starts at the centre.
    let s = sketch(
        &[(0.0, 0.0), (0.0, 0.0), (30.0, 40.0)],
        1,
        &[circle(0, 10.0), line(2, 1)],
    );
    let touches = [
        Rule::Coincident(P(0), C(1)),
        Rule::Coincident(P(1), C(0)),
        Rule::Tangent(C(0), C(1)),
    ];
    assert_eq!(conflicts(&s.with(&touches)), [[0, 2]]);
    // A circle does not touch another of its size from the inside.
    let s = sketch(
        &[(0.0, 0.0), (3.0, 0.0)],
        0,
        &[circle(0, 10.0), circle(1, 8.0)],
    );
    let rules = [Rule::Equal(C(0), C(1)), Rule::Tangent(C(0), C(1))];
    assert_eq!(conflicts(&s.with(&rules)), [[0, 1]]);
}

#[test]
fn a_free_radius_does_not_turn_corners_inside_out() {
    // The left side is moved right by 300, and neither the width nor the radius is given. The
    // shortest way is a radius far below 0.
    let mut s = Plate::without(&[Plate::RADIUS, Plate::WIDTH, Plate::HOLE_X]);
    s.still.clear();
    let s = {
        let k = s.points.len();
        s.points.push(v(-50.0, 0.0));
        s.points.push(v(-50.0, 10.0));
        s.still = vec![k, k + 1];
        s.curves.push(line(k, k + 1));
        s.with(&[
            apart(P(6), Some(C(9)), 350.0),
            apart(P(3), Some(C(9)), 650.0),
        ])
    };
    let out = solved(&s).sketch;
    for k in 0..4 {
        assert!(out.radius(Plate::CORNER + k) > 1.0, "{out:?}");
        let (a, b) = (
            s.points[2 * k + 1] - s.points[2 * k],
            out.points[2 * k + 1] - out.points[2 * k],
        );
        assert!(a.dot(b) > 0.0, "side {k} turned round");
    }
}

fn drag_point(s: &Sketch, point: usize, to: (f64, f64)) -> Sketch {
    drag(
        s,
        &Pull::Point {
            point,
            to: v(to.0, to.1),
        },
    )
    .unwrap()
}

#[test]
fn a_dragged_corner_takes_along_only_what_it_has_to() {
    let s = solved(&Plate::without(&[Plate::WIDTH, Plate::HEIGHT])).sketch;
    // Its top right corner by the end of the right side. The left end of the plate stays.
    let mut at = s;
    for (x, y) in [(610.0, 360.0), (700.0, 300.0), (650.0, 500.0)] {
        at = drag_point(&at, 3, (x, y));
        assert_at(&at, &Plate::points(x, y + 30.0, 30.0));
    }
}

#[test]
fn a_polygon_that_is_dragged_far_stays_regular() {
    let mut s = polygon(48, true, 0.3);
    s.still.push(0);
    for degrees in [93.0, 183.0, 213.0, 303.0_f64] {
        let way = v(degrees.to_radians().cos(), degrees.to_radians().sin());
        let to = s.points[1] + way * 9000.0;
        let out = drag_point(&s, 1, (to.x, to.y));
        assert!(out.points[1].dist(to) < 1e-3, "{degrees}");
        assert!(uneven(&out, 48) < 1e-3, "{degrees}: {}", uneven(&out, 48));
    }
}

#[test]
fn a_pointer_out_of_reach_is_followed_as_near_as_possible() {
    // A point on a circle follows the pointer round it.
    let on = sketch(&[(0.0, 0.0), (100.0, 0.0)], 1, &[circle(0, 100.0)]).with(&[
        Rule::Radius {
            a: C(0),
            value: 100.0,
        },
        Rule::Coincident(P(1), C(0)),
    ]);
    for (x, y) in [(300.0, 400.0), (30.0, 40.0), (3000.0, 4000.0)] {
        let near = drag_point(&on, 1, (x, y)).points[1];
        assert!(near.dist(v(60.0, 80.0)) < 1e-3, "{near:?}");
    }
    // An arm of two parts reaches 150. Stretched, it still goes round with the pointer.
    let arm = sketch(
        &[(0.0, 0.0), (80.0, 60.0), (130.0, 60.0)],
        1,
        &[line(0, 1), line(1, 2)],
    )
    .with(&[length(C(0), 100.0), length(C(1), 50.0)]);
    let mut at = arm;
    for (x, y) in [(300.0, 0.0), (180.0, 240.0), (0.0, 500.0), (-90.0, 120.0)] {
        at = drag_point(&at, 2, (x, y));
        let far = v(x, y).norm();
        let end = v(x, y) * (150.0 / far);
        assert!(
            at.points[2].dist(end) < 1e-3,
            "{:?} for {end:?}",
            at.points[2]
        );
        assert!((at.radius(0) - 100.0).abs() < 1e-9 && (at.radius(1) - 50.0).abs() < 1e-9);
    }
}

#[test]
fn a_rectangle_that_is_dragged_past_its_other_side_turns_over() {
    let corners = [(0.0, 0.0), (60.0, 0.0), (60.0, 40.0), (0.0, 40.0)];
    let sides: Vec<Curve> = (0..4).map(|k| line(k, (k + 1) % 4)).collect();
    let level = sketch(&corners, 0, &sides).with(&[
        Rule::Horizontal(C(0), None),
        Rule::Vertical(C(1), None),
        Rule::Horizontal(C(2), None),
        Rule::Vertical(C(3), None),
    ]);
    // Nothing holds the other sides, and they stay.
    for (x, y) in [(-50.0, 70.0), (-5000.0, 40.0), (-50.0, -70.0), (30.0, -0.2)] {
        let over = drag_point(&level, 2, (x, y));
        assert_at(&over, &[(0.0, 0.0), (x, 0.0), (x, y), (0.0, y)]);
        let back = drag_point(&over, 2, (30.0, 20.0));
        assert_at(&back, &[(0.0, 0.0), (30.0, 0.0), (30.0, 20.0), (0.0, 20.0)]);
    }
    let to = v(-50.0, 10.0);
    let pull = Pull::Line {
        line: 1,
        at: 0.25,
        to,
    };
    assert_at(
        &drag(&level, &pull).unwrap(),
        &[(0.0, 0.0), (-50.0, 0.0), (-50.0, 40.0), (0.0, 40.0)],
    );
    // No thinner than can be where the pointer is nearly at the other side.
    let near = drag_point(&level, 2, (0.2 * RESOLVED, 40.0));
    assert!((near.points[2].x - RESOLVED).abs() < 1e-8, "{near:?}");
    assert!(near.points[0].x.abs() < 1e-8, "{near:?}");
    // One at an angle, that nothing keeps from turning, stays a rectangle.
    let turned = |(x, y): (f64, f64)| (0.8 * x - 0.6 * y, 0.6 * x + 0.8 * y);
    let turned = sketch(&corners.map(turned), 1, &sides).with(&[
        Rule::Parallel(C(0), C(2)),
        Rule::Parallel(C(1), C(3)),
        Rule::Perpendicular(C(0), C(1)),
    ]);
    let out = drag_point(&turned, 2, (-90.0, -60.0));
    assert!(out.points[2].dist(v(-90.0, -60.0)) < 1e-6, "{out:?}");
    let [a, b, c, d] = [0, 1, 2, 3].map(|k| out.points[k]);
    assert!((a + c).dist(b + d) < 1e-6 && (b - a).dot(d - a).abs() < 1e-6);
    // A line with nothing said of it can turn, so its end passes the other, which stays.
    let free = sketch(&[(0.0, 0.0), (50.0, 0.0)], 0, &[line(0, 1)]);
    assert_at(
        &drag_point(&free, 1, (-20.0, 0.0)),
        &[(0.0, 0.0), (-20.0, 0.0)],
    );
}

#[test]
fn what_cannot_turn_over_stops_and_pushes_nothing_along() {
    // Rounded corners would be inside out.
    let mut plate = Plate::without(&[Plate::WIDTH, Plate::HEIGHT]);
    plate.still.clear();
    let plate = solved(&plate).sketch;
    let least = 60.0 + RESOLVED;
    for (x, y, width, height) in [
        (-200.0, 300.0, least, 330.0),
        (-5000.0, -900.0, least, least),
        (500.0, -900.0, 500.0, least),
    ] {
        let out = drag_point(&plate, 3, (x, y));
        // The left and the bottom side stay, and so does what is measured from them.
        for (p, (x, y)) in out.points.iter().zip(Plate::points(width, height, 30.0)) {
            assert!(p.dist(v(x, y)) < 1e-6, "{p:?}, not {x}, {y}");
        }
        let back = drag_point(&out, 3, (610.0, 360.0));
        assert_at(&back, &Plate::points(610.0, 390.0, 30.0));
    }
    // Two lines at an angle that is set: the first would be at another one.
    let s = sketch(
        &[(0.0, 0.0), (100.0, 0.0), (30.0, 40.0)],
        0,
        &[line(0, 1), line(0, 2)],
    );
    let angle = Rule::Angle {
        a: C(0),
        b: C(1),
        degrees: 60.0,
    };
    let s = solved(&s.with(&[angle, Rule::Horizontal(C(0), None)])).sketch;
    let out = drag_point(&s, 1, (-300.0, s.points[1].y));
    assert!(out.points[0].dist(s.points[0]) < 1e-6, "{out:?}");
    assert!((out.radius(0) - RESOLVED).abs() < 1e-6, "{out:?}");
}

#[test]
fn curves_are_dragged_by_the_place_they_are_held_at() {
    let points = [(0.0, 0.0), (100.0, 0.0), (300.0, 0.0), (7.0, 9.0)];
    let s = sketch(&points, 0, &[line(0, 1), circle(2, 20.0)]);
    // A line goes along whole.
    let to = v(30.0, 40.0);
    let out = drag(
        &s,
        &Pull::Line {
            line: 0,
            at: 0.25,
            to,
        },
    )
    .unwrap();
    assert_at(&out, &[(5.0, 40.0), (105.0, 40.0), points[2], points[3]]);
    // What it is not tied to is not touched.
    assert_eq!(out.points[3], s.points[3]);
    // At the limit it stops, so that what it gives can be dragged on.
    let far = sketch(
        &[(LIMIT - 200.0, 0.0), (LIMIT - 100.0, 0.0)],
        0,
        &[line(0, 1)],
    );
    let hold = |s: &Sketch, x: f64| {
        let to = v(x, 0.0);
        drag(
            s,
            &Pull::Line {
                line: 0,
                at: 0.0,
                to,
            },
        )
        .unwrap()
    };
    let back = hold(&hold(&far, LIMIT), LIMIT - 300.0);
    assert!(
        back.points[0].dist(v(LIMIT - 300.0, 0.0)) < 1e-6,
        "{back:?}"
    );
    // A circle grows by its rim, and moves only when its radius is given.
    let rim = |s: &Sketch, x: f64| {
        drag(
            s,
            &Pull::Rim {
                curve: 1,
                to: v(x, 0.0),
            },
        )
        .unwrap()
    };
    let grown = rim(&s, 350.0);
    assert!((grown.radius(1) - 50.0).abs() < 1e-6);
    assert!(grown.points[2] == v(300.0, 0.0));
    let moved = rim(
        &s.with(&[Rule::Radius {
            a: C(1),
            value: 20.0,
        }]),
        350.0,
    );
    assert!((moved.radius(1) - 20.0).abs() < 1e-9);
    assert!(moved.points[2].dist(v(330.0, 0.0)) < 1e-6);
}

#[test]
fn points_that_are_one_are_one_to_the_bit() {
    let points = [
        (0.1, 0.2),
        (33.3, 7.7),
        (33.4, 7.6),
        (50.0, 44.4),
        (50.1, 44.3),
        (0.3, 0.1),
    ];
    let s = sketch(&points, 0, &[line(0, 1), line(2, 3), line(4, 5)]).with(&[
        Rule::Coincident(P(1), P(2)),
        Rule::Coincident(P(3), P(4)),
        Rule::Coincident(P(5), P(0)),
        length(C(0), 41.7),
        Rule::Angle {
            a: C(0),
            b: C(1),
            degrees: 73.0,
        },
    ]);
    let same = |s: &Sketch| {
        for (a, b) in [(1, 2), (3, 4), (5, 0)] {
            let bits = |p: usize| [s.points[p].x.to_bits(), s.points[p].y.to_bits()];
            assert_eq!(bits(a), bits(b));
        }
    };
    let out = solved(&s).sketch;
    same(&out);
    same(&drag_point(&out, 3, (71.3, 12.9)));
}

#[test]
fn an_angle_needs_no_trigonometry() {
    for degrees in [
        0.0, 1e-3, 17.3, 44.999, 45.0, 60.0, 90.0, 135.0, 179.5, 180.0_f64,
    ] {
        let u = laws::direction(degrees);
        let (sin, cos) = degrees.to_radians().sin_cos();
        assert!(u.dist(v(cos, sin)) < 4e-16, "{degrees}: {u:?}");
    }
    assert_eq!(laws::direction(90.0), v(-0.0, 1.0));
}

#[test]
fn what_means_nothing_is_refused() {
    let points = [(0.0, 0.0), (10.0, 0.0), (0.0, 10.0), (5.0, 5.0)];
    let s = sketch(
        &points,
        0,
        &[line(0, 1), circle(3, 2.0), arc(0, 1, 2), line(1, 2)],
    );
    solved(&s);
    let refused = |s: &Sketch| match solve(s) {
        Err(Error::InvalidInput(why)) => why,
        out => panic!("{out:?} for {s:?}"),
    };
    // Numbers and places.
    for bad in [f64::NAN, f64::INFINITY, -1.1 * LIMIT] {
        let mut s = s.clone();
        s.points[3].y = bad;
        assert!(refused(&s).starts_with("point 3"));
        let to = v(bad, 0.0);
        assert!(drag(&sketch(&points, 0, &[]), &Pull::Point { point: 0, to }).is_err());
    }
    for curve in [
        line(0, 0),
        line(0, 9),
        circle(3, 0.0),
        circle(3, -1.0),
        circle(3, 1.1 * LIMIT),
        circle(9, 1.0),
        arc(0, 1, 1),
    ] {
        let mut s = s.clone();
        s.curves.push(curve);
        let why = refused(&s);
        assert!(
            why.starts_with("curve 4") || why.ends_with("point 9"),
            "{why}"
        );
    }
    let mut far = s.clone();
    far.still.push(4);
    refused(&far);
    // Rules on what is not there, on one thing twice, or on what they do not fit.
    let radius = |a, value| Rule::Radius { a, value };
    let angle = |a, b, degrees| Rule::Angle { a, b, degrees };
    for rule in [
        Rule::Coincident(P(0), P(4)),
        Rule::Fix(C(4)),
        Rule::Coincident(P(1), P(1)),
        Rule::Equal(C(0), C(0)),
        Rule::Coincident(C(0), C(3)),
        Rule::Horizontal(P(0), None),
        Rule::Horizontal(C(1), None),
        Rule::Vertical(C(0), Some(C(3))),
        Rule::Parallel(C(0), C(1)),
        Rule::Perpendicular(C(0), P(3)),
        Rule::Collinear(C(1), C(2)),
        Rule::Tangent(C(0), C(3)),
        Rule::Tangent(P(0), C(1)),
        Rule::Equal(C(0), C(1)),
        Rule::Concentric(C(0), C(1)),
        Rule::Midpoint {
            point: P(3),
            of: C(1),
        },
        Rule::Symmetric {
            a: P(1),
            b: C(1),
            over: C(0),
        },
        Rule::Symmetric {
            a: C(1),
            b: C(2),
            over: C(0),
        },
        Rule::Symmetric {
            a: P(1),
            b: P(2),
            over: C(1),
        },
        apart(C(1), None, 5.0),
        apart(P(0), None, 5.0),
        apart(P(0), Some(C(1)), 5.0),
        along(P(2), Some(C(0)), U, 5.0),
        radius(C(0), 5.0),
        angle(C(0), C(1), 30.0),
        // Values that cannot be.
        radius(C(1), 0.0),
        radius(C(1), -2.0),
        radius(C(1), f64::NAN),
        length(C(0), 0.0),
        length(C(0), 2.0 * LIMIT),
        apart(P(3), Some(C(0)), -1.0),
        angle(C(0), C(3), 181.0),
        angle(C(0), C(3), f64::NAN),
    ] {
        refused(&s.with(&[rule]));
    }
    // A drag of what is not there, or of what is not solved.
    let to = v(1.0, 1.0);
    for pull in [
        Pull::Point { point: 4, to },
        Pull::Line {
            line: 1,
            at: 0.5,
            to,
        },
        Pull::Line {
            line: 0,
            at: 1.5,
            to,
        },
        Pull::Rim { curve: 0, to },
        Pull::Rim { curve: 7, to },
    ] {
        assert!(
            matches!(drag(&s, &pull), Err(Error::InvalidInput(_))),
            "{pull:?}"
        );
    }
    let both = [length(C(0), 5.0), length(C(0), 6.0)];
    assert!(drag(&s.with(&both), &Pull::Point { point: 0, to }).is_err());
}

#[test]
fn a_sketch_is_checked_as_it_is() {
    let true_to = |s: &Sketch, within| check(s, within).unwrap();
    let plate = Plate::sized(600.0, 400.0, 30.0);
    assert!(true_to(&plate, 1e-9));
    for (point, by) in [(2, v(1e-3, 0.0)), (12, v(0.0, -1e-3))] {
        let mut s = plate.clone();
        s.points[point] = s.points[point] + by;
        assert!(!true_to(&s, 1e-4) && true_to(&s, 1e-2), "{point}");
    }
    // An arc has ends on its circle, whatever the rules.
    let bent = sketch(&[(0.0, 0.0), (50.0, 0.0), (0.0, 50.1)], 0, &[arc(0, 1, 2)]);
    assert!(!true_to(&bent, 1e-3) && true_to(&bent, 0.1));
    let nothing = sketch(&[(0.0, 0.0), (0.0, 0.0)], 0, &[line(0, 1)]);
    assert!(check(&nothing, 1.0).is_err());
}

#[test]
fn a_sketch_made_to_be_slow_is_refused() {
    // Many points, each as far from every other: true of three of them.
    let points: Vec<(f64, f64)> = (0..120)
        .map(|k| (f64::from(k * 7919 % 1009), f64::from(k * k * 31 % 997)))
        .collect();
    let mut s = sketch(&points, 0, &[]);
    for a in 0..120 {
        s.rules
            .extend((0..a).map(|b| apart(P(a), Some(P(b)), 300.0)));
    }
    let out = solve(&s);
    assert!(matches!(out, Err(Error::Unsupported(_))), "{out:?}");
}
