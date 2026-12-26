//! Plane faces cut in two along a line, and what is made of the parts after that.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, chamfer_vertices, fillet_edges},
    boolean::difference,
    check,
    edit::{pull_faces, split_face},
    geom::BSpline,
    math::{Frame, Point3, Vec2, Vec3},
    measure::{edge_at, face_area, face_at, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::{Brep, EdgeId, FaceId},
};

const UP: f64 = 60.0;

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Vec3::new(x, y, z)
}

/// 100 by 80 and 60 high.
fn cube() -> Brep {
    block(&Frame::WORLD, at(100.0, 80.0, UP), "b").unwrap()
}

fn drill(b: &Brep, x: f64, y: f64, radius: f64) -> Brep {
    let axis = Frame::new(at(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
    difference(b, &cylinder(&axis, radius, 200.0, "h").unwrap()).unwrap()
}

fn face(b: &Brep, p: Point3) -> FaceId {
    face_at(b, p).unwrap().0
}

fn place(b: &Brep, p: Point3) -> (EdgeId, f64) {
    let (e, off) = edge_at(b, p).unwrap();
    assert!(off < 1e-9, "{p:?} is on no edge");
    let edge = b.edge(e);
    let (t0, t1) = edge.range;
    (e, edge.curve.as_ref().unwrap().project(p, t0, t1))
}

/// The face at `on` split from `p` to `q`: the same solid, with a part to the left and one to the
/// right of these areas.
fn split(b: &Brep, on: Point3, (p, q): (Point3, Point3), feature: &str, areas: [f64; 2]) -> Brep {
    let (out, parts) = split_face(b, face(b, on), place(b, p), place(b, q), feature).unwrap();
    assert_valid(&out);
    assert!((volume(&out) - volume(b)).abs() < 1e-6);
    assert_eq!(out.face_count(), b.face_count() + 1);
    for (part, (area, side)) in parts
        .into_iter()
        .zip(areas.into_iter().zip(["left", "right"]))
    {
        let got = face_area(&out, part);
        assert!((got - area).abs() < 1e-6, "{side}: {got} and not {area}");
        let name = format!("{feature}.{side}_part");
        let names: Vec<_> = out.face(part).names.iter().collect();
        assert!(names.iter().any(|n| n.to_string() == name), "{names:?}");
    }
    out
}

fn assert_valid(b: &Brep) {
    let issues = check::check(b);
    assert!(issues.is_empty(), "{issues:?}");
}

fn part(b: &Brep, name: &str) -> FaceId {
    let mut all = b.face_ids().filter(|&f| {
        let names = &b.face(f).names;
        names.iter().any(|n| n.to_string() == name)
    });
    let found = all.next().unwrap_or_else(|| panic!("no {name}"));
    assert_eq!(all.next(), None, "{name} twice");
    found
}

const TOP: Point3 = Vec3::new(50.0, 40.0, UP);

#[test]
fn the_part_on_each_side_of_the_line_is_seen_from_outside() {
    let b = cube();
    let up = (at(30.0, 0.0, UP), at(30.0, 80.0, UP));
    split(&b, TOP, up, "s", [2400.0, 5600.0]);
    split(&b, TOP, (up.1, up.0), "s", [5600.0, 2400.0]);
    // From below the same way has the other side to its left.
    let down = (at(30.0, 0.0, 0.0), at(30.0, 80.0, 0.0));
    split(&b, at(50.0, 40.0, 0.0), down, "s", [5600.0, 2400.0]);
    // Two corners, one corner, and two edges that meet.
    let across = (at(0.0, 0.0, UP), at(100.0, 80.0, UP));
    let out = split(&b, TOP, across, "s", [4000.0, 4000.0]);
    assert_eq!(out.vertex_ids().count(), 8);
    let one = (at(0.0, 0.0, UP), at(100.0, 40.0, UP));
    split(&b, TOP, one, "s", [6000.0, 2000.0]);
    let notch = (at(20.0, 0.0, UP), at(0.0, 10.0, UP));
    split(&b, TOP, notch, "s", [100.0, 7900.0]);
}

fn named(segment: Segment, name: &str) -> NamedSegment {
    NamedSegment::new(segment, name)
}

#[test]
fn a_line_ends_on_curved_edges_also_twice_on_one() {
    // A disc by a chord at half its radius, over the seam and beside it.
    let disc = cylinder(&Frame::WORLD, 50.0, UP, "d").unwrap();
    let cap = 2500.0 * (PI / 3.0 - 3f64.sqrt() / 4.0);
    let rest = 2500.0 * PI - cap;
    let half = 50.0 * 0.75f64.sqrt();
    for (p, q) in [
        (at(half, -25.0, UP), at(-half, -25.0, UP)),
        (at(25.0, -half, UP), at(25.0, half, UP)),
    ] {
        let right = [cap, rest];
        let areas = if p.x == q.x { [rest, cap] } else { right };
        split(&disc, at(0.0, 0.0, UP), (p, q), "s", areas);
        split(&disc, at(0.0, 0.0, UP), (q, p), "s", [areas[1], areas[0]]);
    }
    // From a spline to the straight side across it.
    let p = |x, y| Vec2::new(x, y);
    let line = |a, b| Segment::Line { a, b };
    let wave = BSpline::interpolate(&[
        at(100.0, 80.0, 0.0),
        at(60.0, 100.0, 0.0),
        at(40.0, 60.0, 0.0),
        at(0.0, 80.0, 0.0),
    ]);
    let segments = vec![
        named(line(p(0.0, 0.0), p(100.0, 0.0)), "front"),
        named(line(p(100.0, 0.0), p(100.0, 80.0)), "right"),
        named(
            Segment::Spline {
                curve: wave.unwrap(),
                reversed: false,
            },
            "wave",
        ),
        named(line(p(0.0, 80.0), p(0.0, 0.0)), "left"),
    ];
    let profile = Profile {
        loops: vec![ProfileLoop { segments }],
    };
    let b = extrude(&profile, &Frame::WORLD, UP, "b").unwrap();
    let top = face(&b, at(50.0, 20.0, UP));
    let wavy = place(&b, at(60.0, 100.0, UP));
    let (out, parts) = split_face(&b, top, place(&b, at(60.0, 0.0, UP)), wavy, "s").unwrap();
    assert_valid(&out);
    let sum: f64 = parts.iter().map(|&f| face_area(&out, f)).sum();
    assert!((sum - face_area(&b, top)).abs() < 1e-6);
}

#[test]
fn each_hole_goes_to_the_part_that_it_is_in() {
    let b = drill(&drill(&cube(), 20.0, 40.0, 10.0), 70.0, 40.0, 5.0);
    let (hole, small) = (100.0 * PI, 25.0 * PI);
    let whole = 8000.0 - hole - small;
    let up = |x| (at(x, 0.0, UP), at(x, 80.0, UP));
    let on = at(45.0, 40.0, UP);
    split(&b, on, up(40.0), "s", [3200.0 - hole, 4800.0 - small]);
    split(&b, on, up(90.0), "s", [whole - 800.0, 800.0]);
    split(&b, on, up(5.0), "s", [400.0, whole - 400.0]);
    // A hole in the form of an L: the line goes from the end of one arm to that of the other, and
    // what is between them, with the small hole, is a part. The other one still has the L as its hole.
    let l = [
        [10.0, 10.0],
        [90.0, 10.0],
        [90.0, 20.0],
        [20.0, 20.0],
        [20.0, 70.0],
        [10.0, 70.0],
    ];
    let l: Vec<_> = l.iter().map(|&[x, y]| Vec2::new(x, y)).collect();
    let names = ["1", "2", "3", "4", "5", "6"];
    let axis = Frame::new(at(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let l = extrude(&Profile::polygon(&l, &names), &axis, 200.0, "l").unwrap();
    let b = drill(&difference(&cube(), &l).unwrap(), 35.0, 35.0, 5.0);
    let line = (at(90.0, 20.0, UP), at(20.0, 70.0, UP));
    let [inside, outside] = [1750.0 - small, 8000.0 - 1300.0 - 1750.0];
    let on = at(5.0, 40.0, UP);
    split(&b, on, line, "s", [inside, outside]);
    split(&b, on, (line.1, line.0), "s", [outside, inside]);
}

#[test]
fn a_line_that_does_not_cut_a_face_in_two_is_refused() {
    let refused = |b: &Brep, on: Point3, p: Point3, q: Point3| {
        let out = split_face(b, face(b, on), place(b, p), place(b, q), "s");
        assert!(matches!(out, Err(Error::InvalidInput(_))), "{p:?} {q:?}");
    };
    let b = cube();
    // Along an edge, all of it or a part, to the same place, and to an edge of another face.
    refused(&b, TOP, at(0.0, 0.0, UP), at(100.0, 0.0, UP));
    refused(&b, TOP, at(20.0, 0.0, UP), at(30.0, 0.0, UP));
    refused(&b, TOP, at(20.0, 0.0, UP), at(20.0, 0.0, UP));
    refused(&b, TOP, at(20.0, 0.0, UP), at(20.0, 0.0, 0.0));
    // A side of a drum is not flat.
    let disc = cylinder(&Frame::WORLD, 50.0, UP, "d").unwrap();
    refused(
        &disc,
        at(0.0, 50.0, 30.0),
        at(0.0, 50.0, 0.0),
        at(0.0, 50.0, UP),
    );
    // To a hole, over it, and only touching it.
    let b = drill(&cube(), 30.0, 40.0, 10.0);
    let on = at(5.0, 5.0, UP);
    refused(&b, on, at(0.0, 40.0, UP), at(20.0, 40.0, UP));
    refused(&b, on, at(0.0, 40.0, UP), at(100.0, 40.0, UP));
    refused(&b, on, at(0.0, 50.0, UP), at(100.0, 50.0, UP));
    // Through the air between two arms, and past the corner that goes in between them.
    let u = [
        [0.0, 0.0],
        [90.0, 0.0],
        [90.0, 60.0],
        [40.0, 60.0],
        [40.0, 30.0],
        [20.0, 30.0],
        [20.0, 60.0],
        [0.0, 60.0],
    ];
    let u: Vec<_> = u.iter().map(|&[x, y]| Vec2::new(x, y)).collect();
    let names = ["1", "2", "3", "4", "5", "6", "7", "8"];
    let u = extrude(&Profile::polygon(&u, &names), &Frame::WORLD, UP, "u").unwrap();
    let on = at(10.0, 10.0, UP);
    refused(&u, on, at(20.0, 50.0, UP), at(40.0, 50.0, UP));
    refused(&u, on, at(0.0, 50.0, UP), at(90.0, 50.0, UP));
    for y in 40..60 {
        let slope = 20.0 / (f64::from(y) - 30.0);
        let end = at(20.0 + 30.0 * slope, 0.0, UP);
        refused(&u, on, at(0.0, f64::from(y), UP), end);
    }
    refused(&u, on, at(0.0, 30.0, UP), at(90.0, 30.0, UP));
}

/// The top of the cube in parts: 30 to the left, and what is right of that at 50 to the back.
fn thirds() -> Brep {
    let b = split(
        &cube(),
        TOP,
        (at(30.0, 0.0, UP), at(30.0, 80.0, UP)),
        "s1",
        [2400.0, 5600.0],
    );
    split(
        &b,
        TOP,
        (at(30.0, 50.0, UP), at(100.0, 50.0, UP)),
        "s2",
        [2100.0, 3500.0],
    )
}

#[test]
fn the_parts_stay_apart_in_the_blends_and_the_booleans_after_it() {
    let b = thirds();
    let assert_parts = |out: &Brep, more: f64, faces: usize| {
        assert_valid(out);
        let off = volume(out) - volume(&b);
        assert!((off - more).abs() < 1e-6, "{off} and not {more}");
        assert_eq!(out.face_count(), b.face_count() + faces);
        for name in ["s1.left_part", "s2.left_part", "s2.right_part"] {
            part(out, name);
        }
    };
    let round = (PI / 4.0 - 1.0) * 25.0;
    let edge = |p| place(&b, p).0;
    // On an edge that a line cuts in two, across the lines, and away from them.
    let ends = [
        (at(60.0, 0.0, UP), 100.0),
        (at(10.0, 80.0, UP), 100.0),
        (at(100.0, 70.0, UP), 80.0),
        (at(0.0, 20.0, UP), 80.0),
        (at(100.0, 0.0, 20.0), 60.0),
        (at(50.0, 0.0, 0.0), 100.0),
    ];
    for (p, long) in ends {
        let out = fillet_edges(&b, &[edge(p)], 5.0, "f").unwrap();
        assert_parts(&out, round * long, 1);
        let out = chamfer_edges(&b, &[edge(p)], 5.0, "c").unwrap();
        assert_parts(&out, -12.5 * long, 1);
    }
    let corner = |p: Point3| {
        let mut all = b.vertex_ids();
        all.find(|&v| b.vertex(v).point.dist(p) < 1e-9).unwrap()
    };
    let out = chamfer_vertices(&b, &[corner(at(0.0, 0.0, UP))], 6.0, "c").unwrap();
    assert_parts(&out, -36.0, 1);
    assert_parts(&drill(&b, 30.0, 40.0, 10.0), -6000.0 * PI, 1);
    // An upright edge below the end of a line from corner to corner.
    let across = (at(0.0, 0.0, UP), at(100.0, 80.0, UP));
    let halves = split(&cube(), TOP, across, "s", [4000.0, 4000.0]);
    let upright = place(&halves, at(0.0, 0.0, 30.0)).0;
    let out = fillet_edges(&halves, &[upright], 5.0, "f").unwrap();
    assert_valid(&out);
    assert!((volume(&out) - volume(&b) - round * UP).abs() < 1e-6);
    // Where a line is there is nothing to round or to cut off.
    assert!(fillet_edges(&b, &[edge(at(30.0, 10.0, UP))], 5.0, "f").is_err());
    assert!(chamfer_vertices(&b, &[corner(at(30.0, 0.0, UP))], 5.0, "c").is_err());
}

#[test]
fn a_part_is_pulled_and_its_walls_stand_on_the_lines() {
    let b = thirds();
    let pull = |name: &str, by: f64| {
        let out = pull_faces(&b, &[part(&b, name)], by, "p").unwrap();
        assert_valid(&out);
        out
    };
    for by in [7.0, -7.0, -UP] {
        for (name, area) in [
            ("s1.left_part", 2400.0),
            ("s2.left_part", 2100.0),
            ("s2.right_part", 3500.0),
        ] {
            let off = volume(&pull(name, by)) - volume(&b);
            assert!((off - area * by).abs() < 1e-6, "{name} {by}: {off}");
        }
    }
    // The two walls of the part in the corner, and all of the top beside it stays where it is.
    let out = pull("s2.left_part", -7.0);
    assert_eq!(out.face_count(), b.face_count() + 2);
    for p in [at(30.0, 60.0, UP - 3.0), at(60.0, 50.0, UP - 3.0)] {
        assert!(face_at(&out, p).unwrap().1 < 1e-9);
    }
    // Rounded, the corner is filled up, also where it ends between two parts of the top.
    let corner = place(&out, at(30.0, 50.0, UP - 3.0)).0;
    let filled = fillet_edges(&out, &[corner], 5.0, "f").unwrap();
    assert_valid(&filled);
    let more = volume(&filled) - volume(&out);
    assert!(
        (more - (1.0 - PI / 4.0) * 25.0 * 7.0).abs() < 1e-6,
        "{more}"
    );
    // The line that another one ends on is two edges, and has one wall.
    for (by, z) in [(-7.0, UP), (7.0, UP)] {
        let out = pull("s1.left_part", by);
        assert_eq!(out.face_count(), b.face_count() + 1);
        let edge = place(&out, at(30.0, 20.0, z)).0;
        let out = fillet_edges(&out, &[edge], 2.0, "f").unwrap();
        assert_valid(&out);
        for name in ["s1.left_part", "s2.left_part", "s2.right_part"] {
            part(&out, name);
        }
    }
    // Both edges of a step are rounded: off above, and filled up below.
    let round = (1.0 - PI / 4.0) * 4.0 * 80.0;
    let b = split(
        &cube(),
        TOP,
        (at(30.0, 0.0, UP), at(30.0, 80.0, UP)),
        "s",
        [2400.0, 5600.0],
    );
    let step = pull_faces(&b, &[part(&b, "s.left_part")], -10.0, "p").unwrap();
    for (z, more) in [(UP, -round), (UP - 10.0, round)] {
        let edge = place(&step, at(30.0, 40.0, z)).0;
        let out = fillet_edges(&step, &[edge], 2.0, "f").unwrap();
        assert_valid(&out);
        assert!((volume(&out) - volume(&step) - more).abs() < 1e-6);
    }
}
