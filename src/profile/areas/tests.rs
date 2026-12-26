use super::*;
use crate::{check, geom::BSpline, math::Vec3, measure, sweep};

fn v(x: f64, y: f64) -> Vec2 {
    Vec2::new(x, y)
}

fn line(name: &str, a: (f64, f64), b: (f64, f64)) -> NamedSegment {
    NamedSegment::line(v(a.0, a.1), v(b.0, b.1), name)
}

fn circle(name: &str, c: (f64, f64), radius: f64) -> NamedSegment {
    let circle = Segment::Circle {
        center: v(c.0, c.1),
        radius,
        ccw: true,
    };
    NamedSegment::new(circle, name)
}

fn rect(name: &str, (x0, y0): (f64, f64), (x1, y1): (f64, f64)) -> Vec<NamedSegment> {
    let p = [(x0, y0), (x1, y0), (x1, y1), (x0, y1)];
    (0..4)
        .map(|k| line(&format!("{name}{k}"), p[k], p[(k + 1) % 4]))
        .collect()
}

fn points(p: &[(f64, f64)]) -> Vec<Vec3> {
    p.iter().map(|&(x, y)| Vec3::new(x, y, 0.0)).collect()
}

/// The spline on control points, clamped, its inner knots a unit apart.
fn control(name: &str, p: &[(f64, f64)]) -> NamedSegment {
    let mut knots = vec![0.0; 4];
    knots.extend((1..p.len() - 3).map(|k| k as f64));
    knots.extend([(p.len() - 3) as f64; 4]);
    let curve = BSpline::new(3, knots, points(p)).unwrap();
    NamedSegment::new(
        Segment::Spline {
            curve,
            reversed: false,
        },
        name,
    )
}

fn closed_through(name: &str, p: &[(f64, f64)]) -> NamedSegment {
    let curve = BSpline::interpolate_periodic(&points(p)).unwrap();
    NamedSegment::new(
        Segment::Spline {
            curve,
            reversed: false,
        },
        name,
    )
}

/// The area a profile encloses, by Green's theorem on each segment's own form, about a point of
/// its outline.
fn measured(p: &Profile) -> f64 {
    let o = p.loops[0].segments[0].segment.start();
    p.loops
        .iter()
        .flat_map(|l| &l.segments)
        .map(|s| match &s.segment {
            Segment::Line { a, b } => (*a - o).cross(*b - o) / 2.0,
            Segment::Arc {
                center,
                radius: r,
                start,
                sweep,
            } => {
                let (c, end) = (*center - o, start + sweep);
                let across = c.x * (end.sin() - start.sin()) - c.y * (end.cos() - start.cos());
                r * (r * sweep + across) / 2.0
            }
            Segment::Circle { radius, ccw, .. } => {
                PI * radius * radius * if *ccw { 1.0 } else { -1.0 }
            }
            other => {
                let placed = other.place(&Frame::WORLD);
                let (t0, t1) = placed.range;
                let mut ends = vec![t0];
                ends.extend(placed.curve.breakpoints(t0, t1));
                ends.push(t1);
                let twice: f64 = ends
                    .windows(2)
                    .map(|w| {
                        let mut f = |t: f64| {
                            let (p, d) = placed.curve.d1(t);
                            (p - Vec3::new(o.x, o.y, 0.0)).cross(d).z
                        };
                        crate::numeric::gauss_fixed(&mut f, w[0], w[1], 8)
                    })
                    .sum();
                twice / if placed.forward { 2.0 } else { -2.0 }
            }
        })
        .sum()
}

/// Every area extrudes to a solid that passes its check and has the area's volume.
fn assert_solid(areas: &[Area]) {
    for (k, a) in areas.iter().enumerate() {
        let at = || format!("area {k}: {:?}", a.profile);
        let solid = sweep::extrude(&a.profile, &Frame::WORLD, 10.0, "e")
            .unwrap_or_else(|e| panic!("{e} in {}", at()));
        let issues = check::check(&solid);
        assert!(issues.is_empty(), "{issues:?} in {}", at());
        let volume = measure::volume(&solid);
        let expected = 10.0 * measured(&a.profile);
        assert!(
            (volume - expected).abs() <= 1e-9 * (1.0 + expected),
            "{volume} for {expected} in {}",
            at()
        );
        assert_eq!(a.sides.len(), a.profile.loops.len());
        for (sides, lp) in a.sides.iter().zip(&a.profile.loops) {
            assert_eq!(sides.len(), lp.segments.len());
            for (side, segment) in sides.iter().zip(&lp.segments) {
                let named: Names = side.iter().map(|(name, _)| name.clone()).collect();
                assert_eq!(named, segment.names);
            }
        }
    }
}

/// The areas of `curves`, each proven to extrude, with their sizes from small to large.
fn found(curves: &[NamedSegment]) -> (Areas, Vec<f64>) {
    let out = areas(curves).unwrap();
    assert_solid(out.all());
    let mut sizes: Vec<f64> = out.all().iter().map(|a| measured(&a.profile)).collect();
    sizes.sort_by(f64::total_cmp);
    (out, sizes)
}

fn assert_sizes(curves: &[NamedSegment], expected: &[f64]) -> Areas {
    let (out, sizes) = found(curves);
    assert_eq!(sizes.len(), expected.len(), "{sizes:?} for {expected:?}");
    for (size, want) in sizes.iter().zip(expected) {
        assert!(
            (size - want).abs() <= 1e-9 * (1.0 + want),
            "{sizes:?} for {expected:?}"
        );
    }
    out
}

/// The sides of an area, its curves in the order of their names: what a caller knows it by.
fn sides(a: &Area) -> String {
    let all: Sides = a.sides.iter().flatten().flatten().cloned().collect();
    let one = |(name, side): &(String, Side)| match side {
        Side::Left => format!("{name}<"),
        Side::Right => format!("{name}>"),
    };
    all.iter().map(one).collect::<Vec<_>>().join(" ")
}

fn all_sides(areas: &Areas) -> Vec<String> {
    let mut out: Vec<String> = areas.all().iter().map(sides).collect();
    out.sort();
    out
}

fn loops(a: &Area) -> Vec<usize> {
    a.profile.loops.iter().map(|l| l.segments.len()).collect()
}

fn reversed(c: &NamedSegment) -> NamedSegment {
    let mut c = c.clone();
    c.segment.reverse();
    c
}

/// Numbers from 0 to 1, the same in every run.
struct Random(u64);

impl Random {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[test]
fn overlapping_rectangles_bound_three_areas_known_by_the_sides_of_their_curves() {
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    curves.extend(rect("b", (5.0, 5.0), (20.0, 12.0)));
    let out = assert_sizes(&curves, &[25.0, 75.0, 80.0]);
    let expected = [
        "a0< a1< a2< a3< b0> b3>",
        "a1< a2< b0< b3<",
        "a1> a2> b0< b1< b2< b3<",
    ];
    assert_eq!(all_sides(&out), expected);

    // With its points moved, and drawn in another order and the other way round, each area still
    // lies on the same sides, but for those of the curves turned round.
    let mut moved = rect("b", (3.0, 6.0), (25.0, 11.0));
    moved.extend(rect("a", (-1.0, 1.0), (9.0, 9.0)).iter().map(reversed));
    let (out, _) = found(&moved);
    let turned = expected.map(|s| {
        let turn = |w: &str| match (w.starts_with('a'), w.ends_with('<')) {
            (true, true) => w.replace('<', ">"),
            (true, false) => w.replace('>', "<"),
            _ => w.to_string(),
        };
        s.split(' ').map(turn).collect::<Vec<_>>().join(" ")
    });
    let mut turned = turned.to_vec();
    turned.sort();
    assert_eq!(all_sides(&out), turned);

    // Joined, the lines between them are gone.
    let one = out.joined(&[0, 1, 2]).unwrap();
    assert_solid(&one);
    assert_eq!(one.len(), 1);
    assert_eq!(loops(&one[0]), [8]);
    assert!(out.joined(&[3]).is_err());
}

#[test]
fn a_line_through_a_circle_halves_it_and_its_ends_bound_nothing() {
    let curves = [
        circle("c", (3.0, 1.0), 10.0),
        line("l", (-20.0, 1.0), (20.0, 1.0)),
    ];
    let out = assert_sizes(&curves, &[PI * 50.0; 2]);
    assert_eq!(all_sides(&out), ["c< l<", "c< l>"]);
    // Joined, the circle is whole again, however it was cut.
    let whole = out.joined(&[0, 1]).unwrap();
    assert_eq!(whole[0].profile.loops[0].segments, curves[..1]);
}

#[test]
fn a_circle_in_a_rectangle_is_an_area_and_a_hole() {
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    curves.push(circle("c", (5.0, 5.0), 2.0));
    let out = assert_sizes(&curves, &[4.0 * PI, 100.0 - 4.0 * PI]);
    assert_eq!(all_sides(&out), ["a0< a1< a2< a3< c>", "c<"]);
    assert_eq!(loops(&out.all()[0]), [4, 1]);
    let whole = out.joined(&[0, 1]).unwrap();
    assert_eq!(whole.iter().map(loops).collect::<Vec<_>>(), [[4]]);
}

#[test]
fn without_a_curve_what_it_is_between_is_one_and_what_it_closes_is_none() {
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    curves.extend(rect("b", (10.0, 0.0), (20.0, 10.0)));
    curves.push(line("l", (-5.0, 5.0), (25.0, 5.0)));
    let out = assert_sizes(&curves, &[50.0; 4]);
    let sizes = |names: &[&str]| {
        let parts = out.without(&names.iter().copied().collect());
        let whole = parts.iter().map(|part| out.joined(part).unwrap());
        let sizes = whole.map(|one| one.iter().map(|a| measured(&a.profile).round()).collect());
        sizes.collect::<Vec<Vec<f64>>>()
    };
    assert_eq!(sizes(&[]), vec![[50.0]; 4]);
    assert_eq!(sizes(&["l"]), [[100.0], [100.0]]);
    // The side that both have is still there with one of them gone.
    assert_eq!(sizes(&["l", "a1"]), [[100.0], [100.0]]);
    assert_eq!(sizes(&["l", "a1", "b3"]), [[200.0]]);
    assert_eq!(sizes(&["a0"]), vec![[50.0]; 3]);
}

#[test]
fn a_grid_of_lines_joins_along_edges_and_not_at_corners() {
    let curves: Vec<NamedSegment> = (0..11)
        .flat_map(|k| {
            let at = f64::from(k);
            [
                line(&format!("across{k}"), (-1.0, at), (10.5, at)),
                line(&format!("up{k}"), (at, 11.0), (at, 0.0)),
            ]
        })
        .collect();
    let out = assert_sizes(&curves, &[1.0; 100]);
    let at = |x: f64, y: f64| {
        let corner = |a: &Area| {
            a.profile.loops[0]
                .segments
                .iter()
                .any(|s| s.segment.start().dist(v(x, y)) < 1e-9)
        };
        let far = |a: &Area| {
            a.profile.loops[0]
                .segments
                .iter()
                .any(|s| s.segment.start().dist(v(x + 1.0, y + 1.0)) < 1e-9)
        };
        out.all().iter().position(|a| corner(a) && far(a)).unwrap()
    };
    let joined = |cells: &[(f64, f64)]| {
        let chosen: Vec<usize> = cells.iter().map(|&(x, y)| at(x, y)).collect();
        let areas = out.joined(&chosen).unwrap();
        assert_solid(&areas);
        // Its groups say beforehand which of them each is made of.
        let groups = out.groups(&chosen).unwrap();
        let each = groups.iter().map(|group| out.joined(group).unwrap());
        assert_eq!(
            each.collect::<Vec<_>>(),
            areas.iter().map(|a| vec![a.clone()]).collect::<Vec<_>>()
        );
        areas
            .iter()
            .map(|a| (loops(a), measured(&a.profile).round()))
            .collect::<Vec<_>>()
    };
    // Two that share a corner stay two, and one that closes the way between them makes them one.
    assert_eq!(
        joined(&[(2.0, 2.0), (3.0, 3.0)]),
        [(vec![4], 1.0), (vec![4], 1.0)]
    );
    assert_eq!(
        joined(&[(2.0, 2.0), (3.0, 3.0), (2.0, 3.0)]),
        [(vec![6], 3.0)]
    );
    // Eight round one leave a hole; seven that meet again at a corner have one that touches there.
    let ring = [
        (2.0, 2.0),
        (3.0, 2.0),
        (4.0, 2.0),
        (4.0, 3.0),
        (4.0, 4.0),
        (3.0, 4.0),
        (2.0, 4.0),
        (2.0, 3.0),
    ];
    assert_eq!(joined(&ring), [(vec![4, 4], 8.0)]);
    assert_eq!(joined(&ring[1..]), [(vec![6, 4], 7.0)]);
}

#[test]
fn curves_that_only_touch_bound_areas_that_touch() {
    let (nine, sixteen) = (9.0 * PI, 16.0 * PI);
    let big = circle("c", (0.0, 0.0), 5.0);
    let outside = [big.clone(), circle("d", (8.0, 0.0), 3.0)];
    let out = assert_sizes(&outside, &[nine, 25.0 * PI]);
    assert_eq!(out.joined(&[0, 1]).unwrap().len(), 2);
    // Inside, the one round the other has a hole that touches its outline, and round one centre
    // one that does not.
    for x in [2.0, 0.0] {
        let out = assert_sizes(&[big.clone(), circle("d", (x, 0.0), 3.0)], &[nine, sixteen]);
        assert_eq!(all_sides(&out), ["c< d>", "d<"]);
        assert_eq!(out.all()[0].profile.loops.len(), 2);
    }
    // A square standing on its corner, in a square whose side its corner touches.
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    let p = [(5.0, 0.0), (7.0, 2.0), (5.0, 4.0), (3.0, 2.0)];
    curves.extend((0..4).map(|k| line(&format!("b{k}"), p[k], p[(k + 1) % 4])));
    let out = assert_sizes(&curves, &[8.0, 92.0]);
    assert_eq!(out.all()[0].profile.loops.len(), 2);
}

#[test]
fn closed_splines_that_touch_at_a_smooth_place_are_cut_there() {
    // The second is the first at half its size about a point of it, inside it and then outside.
    let round = [(10.0, 0.0), (0.0, 7.0), (-10.0, 0.0), (0.0, -7.0)];
    let first = closed_through("s", &round);
    let whole = found(std::slice::from_ref(&first)).1[0];
    for (scale, big) in [(0.5, 0.75 * whole), (-0.5, whole)] {
        let half = round.map(|(x, y)| (10.0 + scale * (x - 10.0), scale * y));
        let out = assert_sizes(
            &[first.clone(), closed_through("t", &half)],
            &[0.25 * whole, big],
        );
        // Only the area that touches itself there needs the vertex.
        let mut each: Vec<_> = out.all().iter().map(loops).collect();
        each.sort();
        let expected = if scale > 0.0 { vec![2, 2] } else { vec![1] };
        assert_eq!(each, [vec![1], expected]);
        let one = if scale > 0.0 { 1 } else { 2 };
        assert_eq!(out.joined(&[0, 1]).unwrap().len(), one);
    }
}

#[test]
fn a_line_and_an_arc_that_leave_a_shared_end_in_one_direction_bound_the_wedge_between_them() {
    // A slot's round end inside the square end of a rectangle.
    let quarter = 0.5 * PI;
    let arc = |start| NamedSegment::arc(v(10.0, 5.0), 5.0, start, 2.0 * quarter, "arc");
    let mut curves = rect("a", (0.0, 0.0), (15.0, 10.0));
    curves[0] = line("a0", (0.0, 0.0), (10.0, 0.0));
    curves.push(line("a4", (10.0, 0.0), (15.0, 0.0)));
    curves.push(arc(-quarter));
    let corner = 25.0 * (1.0 - PI / 4.0);
    let out = assert_sizes(&curves, &[corner, corner, 100.0 + 12.5 * PI]);
    let expected = ["a0< a2< a3< arc<", "a1< a2< arc>", "a1< a4< arc>"];
    assert_eq!(all_sides(&out), expected);
    // As a spline, which touches the rectangle's end between two of its points.
    let out = 10.0 + 20.0 / 3.0;
    curves.pop();
    curves.push(control(
        "arc",
        &[(10.0, 0.0), (out, 0.0), (out, 10.0), (10.0, 10.0)],
    ));
    let (out, sizes) = found(&curves);
    assert_eq!(all_sides(&out), expected);
    assert!((sizes[0] - sizes[1]).abs() < 1e-9, "{sizes:?}");
    assert!(
        (sizes.iter().sum::<f64>() - 150.0).abs() < 1e-9,
        "{sizes:?}"
    );
}

#[test]
fn a_line_that_lies_on_part_of_another_is_one_edge_with_it() {
    // Two rectangles side by side, the second's side on part of the first's and past it.
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    curves.extend(rect("b", (10.0, 4.0), (16.0, 15.0)));
    let out = assert_sizes(&curves, &[66.0, 100.0]);
    // What lies beside an area cuts neither its sides nor changes what it is known by.
    assert_eq!(all_sides(&out), ["a0< a1< a2< a3<", "b0< b1< b2< b3<"]);
    assert!(out.all().iter().all(|a| loops(a) == [4]));
    let both = out.joined(&[0, 1]).unwrap();
    assert_solid(&both);
    assert_eq!(both.iter().map(loops).collect::<Vec<_>>(), [[8]]);
    // Two that lie on each other for a part close an outline as one would.
    curves.truncate(4);
    curves[1] = line("a1", (10.0, 0.0), (10.0, 6.0));
    curves.push(line("on", (10.0, 10.0), (10.0, 4.0)));
    let out = assert_sizes(&curves, &[100.0]);
    assert_eq!(all_sides(&out), ["a0< a1< a2< a3< on>"]);
    // One that lies on another from end to end, the other way, gives its name too.
    curves.truncate(4);
    curves[1] = line("a1", (10.0, 0.0), (10.0, 10.0));
    curves.push(line("twice", (10.0, 10.0), (10.0, 0.0)));
    let out = assert_sizes(&curves, &[100.0]);
    assert_eq!(all_sides(&out), ["a0< a1< a2< a3< twice>"]);
    assert_eq!(loops(&out.all()[0]), [4]);
}

#[test]
fn a_line_that_ends_on_others_divides_and_one_that_ends_inside_does_not() {
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    curves.push(line("across", (0.0, 4.0), (10.0, 4.0)));
    assert_sizes(&curves, &[40.0, 60.0]);
    // One that ends within the tolerance of a side ends on it.
    curves[4] = line("across", (9e-8, 4.0), (10.0 - 9e-8, 4.0));
    assert_eq!(found(&curves).1.len(), 2);
    let rim = circle("c", (0.0, 0.0), 5.0);
    let across = [rim, line("l", (-5.0 + 9e-8, 0.0), (5.0 - 9e-8, 0.0))];
    assert_eq!(areas(&across).unwrap().all().len(), 2);
    curves[4] = line("across", (0.0, 4.0), (9.0, 4.0));
    let out = assert_sizes(&curves, &[100.0]);
    assert_eq!(loops(&out.all()[0]), [4]);
    // Nor does one that leads to an island, which stays a hole.
    curves[4] = circle("island", (5.0, 5.0), 2.0);
    curves.push(line("bridge", (5.0, 7.0), (5.0, 10.0)));
    curves.push(line("spur", (5.0, 7.0), (4.0, 8.0)));
    let out = assert_sizes(&curves, &[4.0 * PI, 100.0 - 4.0 * PI]);
    assert_eq!(all_sides(&out), ["a0< a1< a2< a3< island>", "island<"]);
}

#[test]
fn a_spline_that_crosses_itself_bounds_what_it_goes_round() {
    // A figure eight, its one crossing where it starts and ends, and one with loose ends.
    let ends = [
        (0.0, 0.0),
        (30.0, 20.0),
        (30.0, -20.0),
        (0.0, 0.0),
        (-30.0, 20.0),
        (-30.0, -20.0),
        (0.0, 0.0),
    ];
    let (out, sizes) = found(&[control("s", &ends)]);
    assert_eq!(sizes.len(), 2);
    assert!((sizes[0] - sizes[1]).abs() < 1e-9, "{sizes:?}");
    assert_eq!(all_sides(&out), ["s<", "s>"]);
    let loose = [(-5.0, 10.0), (40.0, 0.0), (-40.0, 0.0), (5.0, 10.0)];
    let (out, _) = found(&[control("s", &loose)]);
    assert_eq!(all_sides(&out), ["s>"]);
    // Closed and smooth, its crossing between any two of its points.
    let round = [
        (1.0, 1.0),
        (20.0, 12.0),
        (30.0, 0.0),
        (20.0, -12.0),
        (-1.0, 1.0),
        (-20.0, 12.0),
        (-30.0, 0.0),
        (-20.0, -12.0),
    ];
    let curve = closed_through("s", &round);
    let (out, there) = found(std::slice::from_ref(&curve));
    assert_eq!(all_sides(&out), ["s<", "s>"]);
    let (out, back) = found(&[reversed(&curve)]);
    assert_eq!(all_sides(&out), ["s<", "s>"]);
    assert!(there.iter().zip(&back).all(|(a, b)| (a - b).abs() < 1e-9));
}

#[test]
fn a_closed_spline_that_meets_nothing_is_one_area_either_way_round() {
    let round = [(10.0, 0.0), (0.0, 7.0), (-10.0, 0.0), (0.0, -7.0)];
    let curve = closed_through("s", &round);
    for (curve, side) in [(curve.clone(), "s<"), (reversed(&curve), "s>")] {
        let (out, _) = found(std::slice::from_ref(&curve));
        assert_eq!(all_sides(&out), [side]);
        assert_eq!(loops(&out.all()[0]), [1]);
        // A line through the point it starts at halves it.
        let halves = found(&[curve, line("l", (-20.0, 0.0), (20.0, 0.0))]).1;
        assert_eq!(halves.len(), 2);
        assert!((halves[0] - halves[1]).abs() < 1e-9, "{halves:?}");
    }
}

#[test]
fn curves_that_all_but_touch_cross_twice_and_bound_the_sliver_between() {
    let rim = circle("c", (0.0, 0.0), 10.0);
    for depth in [1e-2f64, 1e-4, 1e-5] {
        let y = 10.0 - depth;
        let sliver = {
            let half = (y / 10.0).acos();
            // Less rounding than from the sector less its triangle, for a turn so small.
            100.0 * (2.0 * half.powi(3) / 3.0 - 2.0 * half.powi(5) / 15.0)
        };
        let across = line("l", (-20.0, y), (20.0, y));
        let (_, sizes) = found(&[rim.clone(), across]);
        assert_eq!(sizes.len(), 2, "{depth}");
        assert!(
            (sizes[0] - sliver).abs() <= 1e-4 * sliver,
            "{} for {sliver}",
            sizes[0]
        );
        // A parabola bent as the circle is the other way, as deep in it.
        let (w, h) = (5.0, 1.25);
        let bent = [
            (-w, y + h),
            (-w / 3.0, y - h / 3.0),
            (w / 3.0, y - h / 3.0),
            (w, y + h),
        ];
        let (_, sizes) = found(&[rim.clone(), control("s", &bent)]);
        assert_eq!(sizes.len(), 2, "{depth}");
        assert!(
            sizes[0] > 0.4 * sliver && sizes[0] < 0.8 * sliver,
            "{} by {sliver}",
            sizes[0]
        );
    }
    // Closer than the tolerance they touch.
    assert_sizes(
        &[rim, line("l", (-20.0, 10.0 - 1e-8), (20.0, 10.0 - 1e-8))],
        &[100.0 * PI],
    );
}

#[test]
fn a_thing_a_hundredth_wide_beside_one_a_kilometre_wide_is_found() {
    let mut curves = rect("a", (0.0, 0.0), (1e6, 1e6));
    let far = 1e6 - 0.015;
    curves.extend(rect("b", (far, far), (far + 0.02, far + 0.02)));
    assert_sizes(&curves, &[1.75e-4, 2.25e-4, 1e12]);
}

#[test]
fn splines_that_run_along_each_other_part_where_they_do() {
    // One is the other with its last point moved: they are one up to the knot before last, and
    // bound what lies between them after it with a line that joins their ends.
    let p = [
        (0.0, 0.0),
        (5.0, 8.0),
        (12.0, 9.0),
        (20.0, 0.0),
        (28.0, 2.0),
        (30.0, 10.0),
    ];
    let mut q = p;
    q[5] = (36.0, 4.0);
    let curves = [
        control("p", &p),
        reversed(&control("q", &q)),
        line("l", p[5], q[5]),
    ];
    let (out, sizes) = found(&curves);
    assert_eq!(sizes.len(), 1);
    assert_eq!(all_sides(&out), ["l> p> q>"]);
    // With a line over it all that both start on, what is under it has both their names.
    let under = line("m", (0.0, 0.0), (20.0, 5.0));
    let (out, _) = found(&[curves[0].clone(), curves[1].clone(), under]);
    assert_eq!(all_sides(&out), ["m< p> q<"]);
}

#[test]
fn a_line_along_the_straight_middle_of_a_spline_is_one_edge_with_it() {
    // Two of its spans are straight, between the ends that rise.
    let p = [
        (0.0, 8.0),
        (2.0, 0.0),
        (4.0, 0.0),
        (6.0, 0.0),
        (8.0, 0.0),
        (10.0, 0.0),
        (12.0, 8.0),
    ];
    let mut curves = vec![control("s", &p)];
    curves.push(line("left", (0.0, 8.0), (0.0, 0.0)));
    curves.push(line("under", (0.0, 0.0), (12.0, 0.0)));
    curves.push(line("right", (12.0, 0.0), (12.0, 8.0)));
    let (out, sizes) = found(&curves);
    assert_eq!(all_sides(&out), ["left< s> under<", "right< s> under<"]);
    // Neither has any of the stretch where the two are one.
    let ends = |a: &Area| {
        let segments = a.profile.loops[0].segments.iter();
        segments.map(|s| s.segment.start().x).collect::<Vec<_>>()
    };
    let left = ends(&out.all()[0]).into_iter().fold(f64::MIN, f64::max);
    let right = ends(&out.all()[1]).into_iter().fold(f64::MAX, f64::min);
    assert!(left < 5.0 && right > 7.0, "{left} {right}");
    assert!((sizes[0] - sizes[1]).abs() < 1e-9, "{sizes:?}");
}

#[test]
fn a_spline_that_runs_back_along_itself_bounds_nothing_by_that() {
    // Out along a line and back on it, and closed over a bent way there and back.
    let fold = control("s", &[(0.0, 0.0), (30.0, 15.0), (20.0, 10.0), (4.0, 2.0)]);
    assert_sizes(std::slice::from_ref(&fold), &[]);
    let bent = closed_through(
        "s",
        &[(20.0, 50.0), (10.0, 0.0), (20.0, 50.0), (40.0, 30.0)],
    );
    assert_sizes(&[bent], &[]);
    // It divides an area as a line there would, which only its way out does all along.
    let mut curves = rect("a", (2.0, -1.0), (10.0, 7.0));
    curves.push(fold);
    let out = found(&curves).0;
    assert_eq!(out.all().len(), 2);
    assert_eq!(all_sides(&out), ["a0< a1< a3< s>", "a1< a2< a3< s<"]);
}

#[test]
fn a_straight_spline_crosses_a_line_as_a_line_does_however_they_lie() {
    for k in 0..40 {
        let (sin, cos) = (0.157 * f64::from(k)).sin_cos();
        let at = |x: f64, y: f64| (x * cos - y * sin, x * sin + y * cos);
        let p = [at(0.0, 0.0), at(10.0, 0.0), at(10.0, 10.0), at(0.0, 10.0)];
        let mut curves: Vec<NamedSegment> = (0..4)
            .map(|k| line(&format!("a{k}"), p[k], p[(k + 1) % 4]))
            .collect();
        // Square to two sides of the square, on a corner of which it starts, or not.
        for x in [4.0, 0.0] {
            let along = [at(x, -3.0), at(x, 2.0), at(x, 9.0), at(x, 17.0)];
            curves.truncate(4);
            curves.push(control("s", &along));
            let expected: &[f64] = if x > 0.0 { &[40.0, 60.0] } else { &[100.0] };
            assert_sizes(&curves, expected);
        }
    }
}

#[test]
fn splines_that_cross_where_both_bend_sharply_are_cut_there() {
    // They cross at (40, 50), a knot of each, where along no stretch's own chord they overlap. Of
    // the 11 crossings 3 are the closed one's with itself: 23 edges between 13 vertices.
    let round = [
        (20.0, 40.0),
        (0.0, 40.0),
        (60.0, 50.0),
        (40.0, 50.0),
        (0.0, 20.0),
    ];
    let through = [
        (10.0, 60.0),
        (0.0, 20.0),
        (40.0, 50.0),
        (40.0, 40.0),
        (60.0, 40.0),
    ];
    let curve = BSpline::interpolate(&points(&through)).unwrap();
    let across = Segment::Spline {
        curve,
        reversed: false,
    };
    let (_, sizes) = found(&[closed_through("s", &round), NamedSegment::new(across, "t")]);
    assert_eq!(sizes.len(), 11);
}

#[test]
fn splines_that_bend_and_turn_hard_are_cut_wherever_they_meet() {
    // Closed and open splines through points of a grid, each found by a search over many: sharp
    // bends, ends of a run back along itself and crossings at a knot or at the very start.
    let open = |name: &str, p: &[(f64, f64)]| {
        let segment = Segment::Spline {
            curve: BSpline::interpolate(&points(p)).unwrap(),
            reversed: false,
        };
        NamedSegment::new(segment, name)
    };
    let back = |name: &str, p: &[(f64, f64)]| reversed(&closed_through(name, p));
    let quarters = Segment::Arc {
        center: v(40.0, 10.0),
        radius: 15.0,
        start: 1.5 * PI,
        sweep: 1.5 * PI,
    };
    let cases = [
        vec![
            NamedSegment::new(quarters, "s"),
            back(
                "t",
                &[
                    (60.0, 20.0),
                    (40.0, 20.0),
                    (60.0, 20.0),
                    (30.0, 30.0),
                    (20.0, 40.0),
                    (30.0, 30.0),
                ],
            ),
        ],
        vec![
            closed_through(
                "s",
                &[
                    (0.0, 0.0),
                    (60.0, 10.0),
                    (10.0, 40.0),
                    (10.0, 10.0),
                    (50.0, 30.0),
                ],
            ),
            open(
                "t",
                &[(40.0, 20.0), (60.0, 10.0), (20.0, 30.0), (0.0, 40.0)],
            ),
        ],
        vec![
            closed_through(
                "s",
                &[
                    (0.0, 0.0),
                    (60.0, 40.0),
                    (40.0, 10.0),
                    (10.0, 30.0),
                    (30.0, 10.0),
                    (10.0, 20.0),
                    (0.0, 30.0),
                ],
            ),
            back("t", &[(10.0, 30.0), (0.0, 30.0), (40.0, 40.0), (40.0, 0.0)]),
        ],
        vec![
            back(
                "s",
                &[
                    (0.0, 20.0),
                    (50.0, 30.0),
                    (20.0, 0.0),
                    (40.0, 30.0),
                    (20.0, 0.0),
                    (50.0, 30.0),
                ],
            ),
            back(
                "t",
                &[
                    (10.0, 40.0),
                    (40.0, 20.0),
                    (30.0, 60.0),
                    (40.0, 20.0),
                    (40.0, 30.0),
                ],
            ),
        ],
        vec![
            open("s", &[(20.0, 60.0), (60.0, 20.0), (30.0, 40.0)]),
            back(
                "t",
                &[(60.0, 20.0), (40.0, 40.0), (20.0, 0.0), (10.0, 50.0)],
            ),
        ],
        vec![back(
            "s",
            &[
                (20.0, 10.0),
                (30.0, 0.0),
                (40.0, 0.0),
                (30.0, 0.0),
                (20.0, 20.0),
                (30.0, 0.0),
            ],
        )],
    ];
    let count = cases.map(|curves| found(&curves).1.len());
    assert_eq!(count, [2, 5, 15, 10, 6, 4]);
}

/// How many areas curves in general position bound, by Euler's formula from their crossings: the
/// edges less the vertices, and one for each connected part. A vertex is an end or a crossing, or
/// one put on a circle that nothing crosses.
fn counted(curves: &[NamedSegment]) -> usize {
    let n = curves.len();
    let mut parts = Groups::new(n);
    let (mut vertices, mut edges) = (0, 0);
    let mut on = vec![0; n];
    for i in 0..n {
        for j in 0..i {
            let crossings = match (&curves[i].segment, &curves[j].segment) {
                (Segment::Line { a, b }, Segment::Line { a: p, b: q }) => {
                    let side = |a: Vec2, b: Vec2, p: Vec2| (b - a).cross(p - a) > 0.0;
                    let parted = side(*a, *b, *p) != side(*a, *b, *q);
                    usize::from(parted && side(*p, *q, *a) != side(*p, *q, *b))
                }
                (
                    Segment::Circle {
                        center: c,
                        radius: r,
                        ..
                    },
                    Segment::Circle { center, radius, .. },
                ) => {
                    let far = c.dist(*center);
                    2 * usize::from(far < r + radius && far > (r - radius).abs())
                }
                (
                    Segment::Line { a, b },
                    Segment::Circle {
                        center: c,
                        radius: r,
                        ..
                    },
                )
                | (
                    Segment::Circle {
                        center: c,
                        radius: r,
                        ..
                    },
                    Segment::Line { a, b },
                ) => {
                    let (d, from) = (*b - *a, *a - *c);
                    let (half, rest) =
                        (from.dot(d) / d.dot(d), (from.dot(from) - r * r) / d.dot(d));
                    let root = (half * half - rest).sqrt();
                    let within = |t: f64| usize::from(t > 0.0 && t < 1.0);
                    within(-half - root) + within(-half + root)
                }
                _ => unreachable!(),
            };
            vertices += crossings;
            on[i] += crossings;
            on[j] += crossings;
            if crossings > 0 {
                parts.join(i, j);
            }
        }
    }
    for (curve, &on) in curves.iter().zip(&on) {
        let closed = curve.segment.is_closed();
        vertices += if closed { usize::from(on == 0) } else { 2 };
        edges += if closed { on.max(1) } else { on + 1 };
    }
    let parts = (0..n).filter(|&k| parts.of(k) == k).count();
    edges + parts - vertices
}

#[test]
fn random_curves_bound_as_many_areas_as_eulers_formula_counts() {
    let mut random = Random(7);
    let mut most = 0;
    for _ in 0..60 {
        let n = 2 + (random.next() * 12.0) as usize;
        let curves: Vec<NamedSegment> = (0..n)
            .map(|k| {
                let mut at = || (100.0 * random.next(), 100.0 * random.next());
                let (a, b) = (at(), at());
                if k % 2 == 0 {
                    line(&k.to_string(), a, b)
                } else {
                    circle(&k.to_string(), a, 2.0 + 0.4 * b.0)
                }
            })
            .collect();
        let (out, sizes) = found(&curves);
        assert_eq!(out.all().len(), counted(&curves), "{curves:?}");
        most = most.max(sizes.len());
        // All of them joined cover what each covers.
        let all: Vec<usize> = (0..sizes.len()).collect();
        let joined: f64 = out
            .joined(&all)
            .unwrap()
            .iter()
            .map(|a| measured(&a.profile))
            .sum();
        let sum: f64 = sizes.iter().sum();
        assert!(
            (joined - sum).abs() <= 1e-9 * (1.0 + sum),
            "{joined} for {sum}"
        );
    }
    assert!(most > 30, "{most}");
}

#[test]
fn a_spline_of_straight_stretches_bounds_what_lines_along_it_do() {
    let mut random = Random(11);
    for _ in 0..60 {
        let n = 3 + (random.next() * 12.0) as usize;
        let corners: Vec<(f64, f64)> = (0..n)
            .map(|_| (100.0 * random.next(), 100.0 * random.next()))
            .collect();
        let lines: Vec<NamedSegment> = corners.windows(2).map(|w| line("s", w[0], w[1])).collect();
        let last = (n - 1) as f64;
        let knots = [
            &[0.0],
            &(0..n).map(|k| k as f64).collect::<Vec<_>>()[..],
            &[last],
        ]
        .concat();
        let curve = BSpline::new(1, knots, points(&corners)).unwrap();
        let one = Segment::Spline {
            curve,
            reversed: false,
        };
        let (_, sizes) = found(&lines);
        assert_sizes(&[NamedSegment::new(one, "s")], &sizes);
    }
}

#[test]
fn input_that_would_take_long_or_is_no_curve_is_refused() {
    let mut random = Random(3);
    let mut at = || (100.0 * random.next(), 100.0 * random.next());
    let lines: Vec<NamedSegment> = (0..2000)
        .map(|k| line(&k.to_string(), at(), at()))
        .collect();
    assert!(matches!(areas(&lines), Err(Error::Unsupported(_))));
    let scribble: Vec<(f64, f64)> = (0..2000).map(|_| at()).collect();
    assert!(matches!(
        areas(&[control("s", &scribble)]),
        Err(Error::Unsupported(_))
    ));
    let nowhere = line("l", (0.0, 0.0), (f64::NAN, 1.0));
    assert!(matches!(areas(&[nowhere]), Err(Error::InvalidInput(_))));
    // What is too short to bound anything does no harm.
    let mut curves = rect("a", (0.0, 0.0), (10.0, 10.0));
    curves.extend([
        line("p", (0.0, 0.0), (0.0, 0.0)),
        circle("q", (10.0, 10.0), 0.0),
    ]);
    assert_sizes(&curves, &[100.0]);
}
