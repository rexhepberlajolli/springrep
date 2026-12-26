//! Plane faces pulled straight out and in, against what comes and goes.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::{chamfer_edges, chamfer_vertices, fillet_edges},
    boolean::difference,
    check,
    edit::{join_edges, pull_faces},
    geom::BSpline,
    math::{Frame, Point3, Vec2, Vec3},
    measure::{edge_at, face_area, face_at, face_centroid, volume},
    primitive::{block, cylinder},
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::{Brep, FaceId},
};

const UP: f64 = 60.0;

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Vec3::new(x, y, z)
}

fn boxed(lo: Point3, hi: Point3, name: &str) -> Brep {
    block(&Frame::new(lo, Vec3::Z, Vec3::X).unwrap(), hi - lo, name).unwrap()
}

/// 100 by 80 and 60 high, each side with a name of its own.
fn cube() -> Brep {
    let ring = [[0.0, 0.0], [100.0, 0.0], [100.0, 80.0], [0.0, 80.0]];
    prism(&ring, &["front", "right", "back", "left"])
}

fn prism(ring: &[[f64; 2]], names: &[&str]) -> Brep {
    let ring: Vec<_> = ring.iter().map(|&[x, y]| Vec2::new(x, y)).collect();
    extrude(&Profile::polygon(&ring, names), &Frame::WORLD, UP, "b").unwrap()
}

fn drill(b: &Brep, x: f64, y: f64, radius: f64) -> Brep {
    let axis = Frame::new(at(x, y, -1.0), Vec3::Z, Vec3::X).unwrap();
    difference(b, &cylinder(&axis, radius, 200.0, "h").unwrap()).unwrap()
}

fn face(b: &Brep, p: Point3) -> FaceId {
    face_at(b, p).unwrap().0
}

fn pull(b: &Brep, places: &[Point3], distance: f64) -> Brep {
    let faces: Vec<_> = places.iter().map(|&p| face(b, p)).collect();
    let out = pull_faces(b, &faces, distance, "p").unwrap();
    let issues = check::check(&out);
    assert!(issues.is_empty(), "{issues:?}");
    out
}

/// How much more there is, and that nothing else is there than one solid.
fn assert_more(b: &Brep, out: &Brep, more: f64) {
    let off = volume(out) - volume(b);
    assert!((off - more).abs() < 1e-5, "{off} and not {more}");
    assert_eq!(out.solid_ids().count(), 1);
}

/// What each face is called, without the numbers of the new walls.
fn names(b: &Brep) -> Vec<String> {
    let mut all: Vec<_> = b
        .face_ids()
        .map(|f| {
            let names = b.face(f).names.iter().map(ToString::to_string);
            let names = names.collect::<Vec<_>>().join("+");
            match names.split_once(".wall_") {
                Some((feature, number)) if number.parse::<usize>().is_ok() => {
                    format!("{feature}.wall")
                }
                _ => names,
            }
        })
        .collect();
    all.sort();
    all
}

/// The names of `b` with others in the place of some, or more.
fn with(b: &Brep, more: &[&str]) -> Vec<String> {
    let mut all = names(b);
    all.extend(more.iter().map(ToString::to_string));
    all.sort();
    all
}

const TOP: Point3 = Vec3::new(50.0, 40.0, UP);
const RIGHT: Point3 = Vec3::new(100.0, 40.0, 30.0);

#[test]
fn a_whole_side_of_a_box_moves_and_the_box_keeps_its_faces() {
    let b = cube();
    for (place, area) in [
        (TOP, 8000.0),
        (at(50.0, 40.0, 0.0), 8000.0),
        (RIGHT, 4800.0),
        (at(50.0, 0.0, 30.0), 6000.0),
    ] {
        for d in [0.1, 7.0, -7.0, -59.9, 2500.0] {
            let out = pull(&b, &[place], d);
            assert_more(&b, &out, area * d);
            assert_eq!(names(&out), names(&b), "{place:?} {d}");
            let was = b.face(face(&b, place)).names.clone();
            let mut now = out.face_ids().filter(|&f| out.face(f).names == was);
            let off = face_centroid(&out, now.next().unwrap()) - face_centroid(&b, face(&b, place));
            assert!((off.norm() - d.abs()).abs() < 1e-9, "{off:?}");
        }
    }
}

#[test]
fn an_edge_that_goes_on_in_what_was_added_is_joined_to_one() {
    let sides = [
        TOP,
        at(50.0, 40.0, 0.0),
        RIGHT,
        at(0.0, 40.0, 30.0),
        at(50.0, 0.0, 30.0),
        at(50.0, 80.0, 30.0),
    ];
    let long = |b: &Brep| {
        let edges = b.edge_ids().map(|e| b.edge(e).range);
        let mut long: Vec<_> = edges.map(|(from, to)| (to - from).round() as i64).collect();
        long.sort_unstable();
        long
    };
    let grown = |x: f64, y: f64, z: f64| {
        let all = boxed(at(0.0, 0.0, 0.0), at(100.0 + x, 80.0 + y, UP + z), "b");
        long(&all)
    };
    let joined = |b: &Brep, places: &[Point3], distance: f64| {
        let pulled = pull(b, places, distance);
        let out = join_edges(&pulled).unwrap();
        assert!(check::check(&out).is_empty());
        assert_eq!(names(&out), names(&pulled));
        assert!((volume(&out) - volume(&pulled)).abs() < 1e-6);
        out
    };
    let b = cube();
    let (up, along, deep) = ([0.0, 0.0, 7.0], [7.0, 0.0, 0.0], [0.0, 7.0, 0.0]);
    for (place, [x, y, z]) in sides.iter().zip([up, up, along, along, deep, deep]) {
        let out = joined(&b, &[*place], 7.0);
        assert_eq!(long(&out), grown(x, y, z), "{place:?}");
    }
    // At both of its ends at once, and once more.
    let out = joined(&b, &sides[2..4], 7.0);
    assert_eq!(long(&out), grown(14.0, 0.0, 0.0));
    let out = joined(&out, &[at(107.0, 40.0, 30.0)], 5.0);
    assert_eq!(long(&out), grown(19.0, 0.0, 0.0));
}

#[test]
fn a_hole_in_the_face_goes_on_and_one_beside_it_stays() {
    let b = drill(&cube(), 30.0, 40.0, 10.0);
    let area = 8000.0 - PI * 100.0;
    for d in [7.0, -7.0] {
        for z in [UP, 0.0] {
            let out = pull(&b, &[at(80.0, 40.0, z)], d);
            assert_more(&b, &out, area * d);
            assert_eq!(names(&out), names(&b));
        }
        let out = pull(&b, &[RIGHT], d);
        assert_more(&b, &out, 4800.0 * d);
        assert_eq!(names(&out), names(&b));
    }
    // From the side right into the hole.
    let out = pull(&b, &[RIGHT], -70.0);
    assert_more(&b, &out, -(70.0 * 80.0 - PI * 50.0) * UP);
}

#[test]
fn walls_are_straight_beside_a_round_a_bevel_and_a_side_that_leans() {
    let b = cube();
    let edge = [edge_at(&b, at(100.0, 40.0, UP)).unwrap().0];
    let lean = prism(
        &[[0.0, 0.0], [100.0, 0.0], [70.0, 80.0], [0.0, 80.0]],
        &["front", "right", "back", "left"],
    );
    let back = at(35.0, 80.0, 30.0);
    for (b, place, area) in [
        (fillet_edges(&b, &edge, 9.0, "f").unwrap(), TOP, 91.0 * 80.0),
        (
            chamfer_edges(&b, &edge, 9.0, "f").unwrap(),
            TOP,
            91.0 * 80.0,
        ),
        (lean, back, 70.0 * UP),
    ] {
        for d in [7.0, -7.0, -20.0] {
            let out = pull(&b, &[place], d);
            assert_more(&b, &out, area * d);
            assert_eq!(names(&out), with(&b, &["p.wall"]));
        }
    }
    // Pulled itself, a bevel has a new wall on all four sides.
    let b = chamfer_edges(&b, &edge, 9.0, "f").unwrap();
    let bevel = at(95.5, 40.0, UP - 4.5);
    let out = pull(&b, &[bevel], 5.0);
    assert_more(&b, &out, 9.0 * 2.0_f64.sqrt() * 80.0 * 5.0);
    assert_eq!(names(&out), with(&b, &["p.wall", "p.wall"]));
}

#[test]
fn a_face_with_any_curve_round_it_is_pulled() {
    let points = (0..8).map(|k| {
        let (turn, far) = (
            PI * f64::from(k) / 4.0,
            if k % 2 == 0 { 40.0 } else { 28.0 },
        );
        at(far * turn.cos(), far * turn.sin(), 0.0)
    });
    let curve = BSpline::interpolate_periodic(&points.collect::<Vec<_>>()).unwrap();
    let on_rim = curve.eval(0.3) + Vec3::Z * UP;
    let reversed = false;
    let segments = vec![NamedSegment::new(Segment::Spline { curve, reversed }, "w")];
    let loops = vec![ProfileLoop { segments }];
    let wavy = extrude(&Profile { loops }, &Frame::WORLD, UP, "b").unwrap();
    let rim = [edge_at(&wavy, on_rim).unwrap().0];
    let beveled = chamfer_edges(&wavy, &rim, 3.0, "f").unwrap();
    let disc = cylinder(&Frame::WORLD, 30.0, UP, "b").unwrap();
    let rim = [edge_at(&disc, at(30.0, 0.0, UP)).unwrap().0];
    let round = fillet_edges(&disc, &rim, 5.0, "f").unwrap();
    let cone = chamfer_edges(&disc, &rim, 5.0, "f").unwrap();
    let cut = |b: &Brep, x: f64| {
        let off = boxed(at(x, -100.0, -1.0), at(100.0, 100.0, 100.0), "k");
        difference(b, &off).unwrap()
    };
    let (top, side) = (at(0.0, 0.0, UP), |x: f64| at(x, 0.0, 30.0));
    let hole = drill(&cube(), 10.0, 10.0, 6.0);
    let corner = hole.vertex_ids();
    let corner: Vec<_> = corner
        .filter(|&v| hole.vertex(v).point.dist(at(0.0, 0.0, UP)) < 1e-9)
        .collect();
    let slanted = chamfer_vertices(&hole, &corner, 35.0, "f").unwrap();
    for (b, place, walls) in [
        // Closed splines, and a part of one.
        (&wavy, top, 0),
        (&beveled, top, 1),
        (&cut(&wavy, 5.0), top, 0),
        (&cut(&wavy, 5.0), side(5.0), 2),
        (&cut(&beveled, 5.0), side(5.0), 4),
        // A circle, a hyperbola, where a flat meets a ring, and an ellipse.
        (&round, top, 1),
        (&cut(&cone, 26.0), side(26.0), 4),
        (&cut(&round, 26.0), side(26.0), 4),
        (&slanted, at(1.0, 24.0, UP - 10.0), 4),
    ] {
        let area = face_area(b, face(b, place));
        let out = pull(b, &[place], 7.0);
        assert_more(b, &out, area * 7.0);
        assert_eq!(names(&out), with(b, &vec!["p.wall"; walls]));
        // The hole goes on below the slanted one at another angle.
        if !std::ptr::eq(b, &slanted) {
            assert_more(b, &pull(b, &[place], -2.0), -area * 2.0);
        }
    }
}

#[test]
fn faces_that_meet_each_go_their_own_way() {
    let b = cube();
    let out = pull(&b, &[TOP, RIGHT], 7.0);
    // Nothing fills the corner between them.
    assert_more(&b, &out, (8000.0 + 4800.0) * 7.0);
    assert_eq!(names(&out), with(&b, &["p.wall", "p.wall"]));
    let out = pull(&b, &[TOP, RIGHT], -7.0);
    assert_more(&b, &out, -(8000.0 + 4800.0 - 7.0 * 80.0) * 7.0);
    assert_eq!(names(&out), names(&b));
    // In the inside of a step it is the other way round.
    let step = step();
    let two = [at(70.0, 40.0, 30.0), at(40.0, 40.0, 45.0)];
    let out = pull(&step, &two, 7.0);
    assert_more(&step, &out, (60.0 + 30.0 - 7.0) * 7.0 * 80.0);
    assert_eq!(names(&out), names(&step));
    let out = pull(&step, &two, -7.0);
    assert_more(&step, &out, -(60.0 + 30.0) * 7.0 * 80.0);
    assert_eq!(names(&out), with(&step, &["p.wall", "p.wall"]));
    // The two ends of the box.
    let out = pull(&b, &[TOP, at(50.0, 40.0, 0.0)], -7.0);
    assert_more(&b, &out, -2.0 * 8000.0 * 7.0);
}

/// 100 long and 80 deep, 60 high on the left and 30 from 40 on, drawn from the front.
fn step() -> Brep {
    let ring = [
        [0.0, 0.0],
        [100.0, 0.0],
        [100.0, 30.0],
        [40.0, 30.0],
        [40.0, 60.0],
        [0.0, 60.0],
    ];
    let ring = ring.map(|[x, y]| Vec2::new(x, y));
    let names = ["below", "right", "low", "riser", "high", "left"];
    let front = Frame::new(at(0.0, 80.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let front = Frame {
        y: Vec3::Z,
        z: -Vec3::Y,
        ..front
    };
    extrude(&Profile::polygon(&ring, &names), &front, 80.0, "b").unwrap()
}

#[test]
fn a_face_that_comes_level_with_a_neighbour_stays_a_face_of_its_own() {
    let b = step();
    let low = at(70.0, 40.0, 30.0);
    for d in [29.0, 30.0, 31.0] {
        let out = pull(&b, &[low], d);
        assert_more(&b, &out, 60.0 * 80.0 * d);
        let mut kept = names(&b);
        if d >= 30.0 {
            // Nothing is left of the riser. Past it the wall looks the other way.
            kept.retain(|name| name != "b.riser");
        }
        if d > 30.0 {
            kept.push("p.wall".into());
        }
        assert_eq!(names(&out), kept, "{d}");
    }
    // So do two that were level all along, in the one that is pulled and beside it.
    let ring = [
        [0.0, 0.0],
        [50.0, 0.0],
        [100.0, 0.0],
        [100.0, 80.0],
        [0.0, 80.0],
    ];
    let b = prism(&ring, &["one", "two", "right", "back", "left"]);
    let out = pull(&b, &[TOP], 7.0);
    assert_eq!(names(&out), names(&b));
    let out = pull(&b, &[at(20.0, 0.0, 30.0), at(80.0, 0.0, 30.0)], 7.0);
    assert_more(&b, &out, 6000.0 * 7.0);
    assert_eq!(names(&out), names(&b));
    let out = pull(&b, &[at(20.0, 0.0, 30.0)], 7.0);
    assert_eq!(names(&out), with(&b, &["p.wall"]));
}

#[test]
fn what_is_on_the_way_is_cut_or_joined() {
    // A window of 20 by 20, 40 from the side.
    let window = boxed(at(40.0, 30.0, -1.0), at(60.0, 50.0, 61.0), "n");
    let b = difference(&cube(), &window).unwrap();
    let wall = at(60.0, 40.0, 30.0);
    let out = pull(&b, &[wall], -39.0);
    assert_more(&b, &out, -39.0 * 20.0 * UP);
    // Exactly as far as there is something it is open, and further on there is nothing to cut.
    for d in [-40.0, -45.0] {
        let out = pull(&b, &[wall], d);
        assert_more(&b, &out, -40.0 * 20.0 * UP);
        let mut left = with(&b, &["b.right"]);
        left.retain(|name| {
            !b.face(face(&b, wall))
                .names
                .iter()
                .any(|n| n.to_string() == *name)
        });
        assert_eq!(names(&out), left);
    }
    // The other way it fills the window, and stops at nothing.
    for d in [20.0, 30.0] {
        let out = pull(&b, &[wall], d);
        assert_more(&b, &out, 20.0 * 20.0 * UP);
        assert_eq!(names(&out), names(&cube()));
    }
}

#[test]
fn nothing_can_be_left_or_more_than_one_piece() {
    for d in [-60.0, -70.0] {
        let b = cube();
        assert_eq!(pull(&b, &[TOP], d).solid_ids().count(), 0);
        assert_eq!(pull(&b, &[TOP, RIGHT], d).solid_ids().count(), 0);
    }
    let groove = boxed(at(40.0, -1.0, 30.0), at(60.0, 81.0, 61.0), "n");
    let b = difference(&cube(), &groove).unwrap();
    let floor = at(50.0, 40.0, 30.0);
    assert_eq!(pull(&b, &[floor], -29.0).solid_ids().count(), 1);
    assert_eq!(pull(&b, &[floor], -30.0).solid_ids().count(), 2);
}

#[test]
fn a_face_that_touches_itself_at_a_point_is_pulled() {
    // The tip of a hole is on the outside.
    let square = [[0.0, 0.0], [100.0, 0.0], [100.0, 80.0], [0.0, 80.0]];
    let hole = [[100.0, 40.0], [80.0, 20.0], [60.0, 40.0], [80.0, 60.0]];
    let ring = |all: &[[f64; 2]], name: &str| ProfileLoop {
        segments: (0..all.len())
            .map(|k| {
                let [a, b] = [all[k], all[(k + 1) % all.len()]].map(|[x, y]| Vec2::new(x, y));
                NamedSegment::line(a, b, &format!("{name}{k}"))
            })
            .collect(),
    };
    let loops = vec![ring(&square, "o"), ring(&hole, "i")];
    let b = extrude(&Profile { loops }, &Frame::WORLD, UP, "b").unwrap();
    for d in [7.0, -7.0] {
        let out = pull(&b, &[at(20.0, 40.0, UP)], d);
        assert_more(&b, &out, (8000.0 - 800.0) * d);
    }
}

#[test]
fn a_wrong_choice_is_refused() {
    let b = drill(&cube(), 30.0, 40.0, 10.0);
    let (top, hole) = (face(&b, at(80.0, 40.0, UP)), face(&b, at(40.0, 40.0, 30.0)));
    let made = pull_faces(&b, &[top, hole], 5.0, "p");
    assert!(matches!(made, Err(Error::Unsupported(_))));
    let one: &[FaceId] = &[top];
    for (faces, distance) in [
        (&[][..], 5.0),
        (&[top, top], 5.0),
        (one, 0.0),
        (one, f64::NAN),
    ] {
        let made = pull_faces(&b, faces, distance, "p");
        assert!(matches!(made, Err(Error::InvalidInput(_))));
    }
}
