//! Faces moved together with all that go on smoothly in them, against what comes and goes.

use std::f64::consts::PI;

use springrep::{
    Error,
    blend::fillet_edges,
    boolean::union,
    check,
    ctx::{self, Ctx},
    edit::{offset_smooth, smooth_faces},
    geom::BSpline,
    math::{Frame, Point3, Vec2, Vec3},
    measure::{edge_at, face_at, volume},
    primitive::cylinder,
    profile::{NamedSegment, Profile, ProfileLoop, Segment},
    sweep::extrude,
    topo::{Brep, FaceId},
};

const UP: f64 = 60.0;

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Vec3::new(x, y, z)
}

/// 100 by 80 and 60 high, the right side in two pieces that go on in each other.
fn cube() -> Brep {
    extrude(&cube_section(), &Frame::WORLD, UP, "b").unwrap()
}

fn cube_section() -> Profile {
    let ring = [
        [0.0, 0.0],
        [100.0, 0.0],
        [100.0, 30.0],
        [100.0, 80.0],
        [0.0, 80.0],
    ];
    section(&ring, &["front", "right", "far", "back", "left"])
}

fn section(ring: &[[f64; 2]], names: &[&str]) -> Profile {
    let ring: Vec<_> = ring.iter().map(|&[x, y]| Vec2::new(x, y)).collect();
    Profile::polygon(&ring, names)
}

fn prism(ring: &[[f64; 2]], names: &[&str]) -> Brep {
    extrude(&section(ring, names), &Frame::WORLD, UP, "b").unwrap()
}

/// Upright, about a place on the ground.
fn post(x: f64, y: f64, radius: f64, height: f64, name: &str) -> Brep {
    let axis = Frame::new(at(x, y, 0.0), Vec3::Z, Vec3::X).unwrap();
    cylinder(&axis, radius, height, name).unwrap()
}

fn round(b: &Brep, p: Point3, radius: f64) -> Brep {
    fillet_edges(b, &[edge_at(b, p).unwrap().0], radius, "r").unwrap()
}

fn face(b: &Brep, p: Point3) -> FaceId {
    face_at(b, p).unwrap().0
}

fn moved(b: &Brep, p: Point3, distance: f64) -> Brep {
    let out = offset_smooth(b, &[face(b, p)], distance).unwrap();
    let issues = check::check(&out);
    assert!(issues.is_empty(), "{issues:?}");
    out
}

fn names(b: &Brep) -> Vec<String> {
    let names = |f| b.face(f).names.iter().map(ToString::to_string);
    let mut all: Vec<_> = b
        .face_ids()
        .map(|f| names(f).collect::<Vec<_>>().join("+"))
        .collect();
    all.sort();
    all
}

fn without(b: &Brep, gone: &[&str]) -> Vec<String> {
    let mut all = names(b);
    all.retain(|name| !gone.contains(&name.as_str()));
    all
}

#[track_caller]
fn assert_volume(b: &Brep, want: f64) {
    let volume = volume(b);
    assert!((volume - want).abs() < 1e-5, "{volume} and not {want}");
    assert_eq!(b.solid_ids().count(), 1);
}

#[test]
fn what_goes_on_smoothly_is_found_across_flat_faces_and_rounds() {
    let b = round(&cube(), at(50.0, 0.0, UP), 10.0);
    let mut sets: Vec<Vec<String>> = smooth_faces(&b)
        .into_iter()
        .map(|set| {
            let names = set.into_iter().flat_map(|f| b.face(f).names.clone());
            let mut names: Vec<_> = names.map(|name| name.to_string()).collect();
            names.sort();
            names
        })
        .collect();
    sets.sort();
    let front = vec!["b.end", "b.front", "r.round_0"];
    let rest = [vec!["b.left"], vec!["b.right", "b.far"], vec!["b.start"]];
    let mut want = [vec![front, vec!["b.back"]], rest.to_vec()].concat();
    for set in &mut want {
        set.sort_unstable();
    }
    want.sort();
    assert_eq!(sets, want);
    // An arc that touches both lines, but comes back over them: each corner is a thin point.
    let arc = Segment::Arc {
        center: Vec2::new(0.0, 50.0),
        radius: 50.0,
        start: 0.0,
        sweep: -PI / 2.0,
    };
    let [a, b, c] = [[0.0, 0.0], [50.0, 0.0], [50.0, 50.0]].map(|[x, y]| Vec2::new(x, y));
    let segments = vec![
        NamedSegment::line(a, b, "front"),
        NamedSegment::line(b, c, "right"),
        NamedSegment::new(arc, "arc"),
    ];
    let loops = vec![ProfileLoop { segments }];
    let thin = extrude(&Profile { loops }, &Frame::WORLD, UP, "b").unwrap();
    assert_eq!(smooth_faces(&thin).len(), 5);
}

#[test]
fn a_round_moves_with_the_faces_it_goes_on_in_and_its_radius_changes() {
    let b = round(&cube(), at(50.0, 0.0, UP), 10.0);
    let middle = 10.0 - 10.0 / 2_f64.sqrt();
    for p in [
        at(50.0, middle, UP - middle),
        at(50.0, 50.0, UP),
        at(50.0, 0.0, 20.0),
    ] {
        for d in [7.0, -4.0, -10.0, -15.0] {
            let r = f64::max(10.0 + d, 0.0);
            let out = moved(&b, p, d);
            let size = (80.0 + d) * (UP + d) - (1.0 - PI / 4.0) * r * r;
            assert_volume(&out, 100.0 * size);
            // Without a radius it is a sharp edge.
            let gone: &[_] = if r > 0.0 { &[] } else { &["r.round_0"] };
            assert_eq!(names(&out), without(&b, gone), "{d}");
        }
    }
}

#[test]
fn a_hole_closes_and_nothing_else_becomes_one_face() {
    let hole = Profile::named_circle(Vec2::new(40.0, 40.0), 24.0, "hole");
    let section = cube_section().with_holes(hole.loops);
    let b = extrude(&section, &Frame::WORLD, UP, "b").unwrap();
    let wall = at(52.0, 40.0, 30.0);
    let whole = 100.0 * 80.0 * UP;
    for d in [5.0, -20.0, 12.0, 30.0] {
        let r = f64::max(12.0 - d, 0.0);
        let out = moved(&b, wall, d);
        assert_volume(&out, whole - PI * r * r * UP);
        let gone: &[_] = if r > 0.0 { &[] } else { &["b.hole"] };
        assert_eq!(names(&out), without(&b, gone), "{d}");
    }
    // Past the sides that it is between.
    let refused = offset_smooth(&b, &[face(&b, wall)], -45.0);
    assert!(
        matches!(refused, Err(Error::InvalidInput(_))),
        "{refused:?}"
    );
}

#[test]
fn faces_that_come_level_stay_apart() {
    let steps = [
        [0.0, 0.0],
        [100.0, 0.0],
        [100.0, 30.0],
        [60.0, 30.0],
        [60.0, 80.0],
        [0.0, 80.0],
    ];
    let b = prism(&steps, &["front", "right", "low", "riser", "high", "left"]);
    let out = moved(&b, at(80.0, 30.0, 10.0), 50.0);
    assert_volume(&out, 100.0 * 80.0 * UP);
    assert_eq!(names(&out), without(&b, &["b.riser"]));
}

/// The area that two circles of one radius cover, whose middles are `apart`.
fn two_circles(radius: f64, apart: f64) -> f64 {
    let half = (apart / 2.0 / radius).acos();
    2.0 * PI * radius * radius - radius * radius * (2.0 * half - (2.0 * half).sin())
}

#[test]
fn round_faces_that_run_into_each_other_leave_the_faces_round_them_their_names() {
    let hole = |x: f64, name| Profile::named_circle(Vec2::new(x, 40.0), 20.0, name).loops;
    let holes = [hole(30.0, "h"), hole(70.0, "g")].concat();
    let section = cube_section().with_holes(holes);
    let b = extrude(&section, &Frame::WORLD, UP, "b").unwrap();
    let walls = [at(30.0, 30.0, 20.0), at(70.0, 30.0, 20.0)].map(|p| face(&b, p));
    let out = offset_smooth(&b, &walls, -12.0).unwrap();
    assert!(check::check(&out).is_empty());
    let all = 100.0 * 80.0 * UP;
    assert_volume(&out, all - UP * two_circles(22.0, 40.0));
    assert_eq!(names(&out), names(&b));

    // Two posts on a foot, one higher than the other.
    let foot = union(&cube(), &post(30.0, 40.0, 10.0, 90.0, "h")).unwrap();
    let b = union(&foot, &post(70.0, 40.0, 10.0, 75.0, "g")).unwrap();
    let walls = [at(20.0, 40.0, 70.0), at(80.0, 40.0, 70.0)].map(|p| face(&b, p));
    let out = offset_smooth(&b, &walls, 12.0).unwrap();
    assert!(check::check(&out).is_empty());
    assert_volume(
        &out,
        all + 15.0 * (two_circles(22.0, 40.0) + PI * 22.0 * 22.0),
    );
    assert_eq!(names(&out), names(&b));
}

#[test]
fn nothing_is_left_when_a_face_reaches_the_other_side_or_goes_past_it() {
    let b = cube();
    for d in [-UP, -UP - 5.0] {
        let out = offset_smooth(&b, &[face(&b, at(50.0, 40.0, UP))], d).unwrap();
        assert_eq!(out.face_count(), 0, "{d}");
    }
}

#[test]
fn a_move_that_a_neighbour_cannot_follow_is_refused_at_once() {
    // A spline ends where its last point is, so there is none further out.
    let line = |a: [f64; 2], b: [f64; 2], name: &str| {
        NamedSegment::line(Vec2::new(a[0], a[1]), Vec2::new(b[0], b[1]), name)
    };
    let through = [
        [100.0, 80.0],
        [75.0, 90.0],
        [50.0, 70.0],
        [25.0, 90.0],
        [0.0, 80.0],
    ];
    let through = through.map(|[x, y]| at(x, y, 0.0));
    let wave = Segment::Spline {
        curve: BSpline::interpolate(&through).unwrap(),
        reversed: false,
    };
    let ring = vec![
        line([0.0, 0.0], [100.0, 0.0], "front"),
        line([100.0, 0.0], [100.0, 80.0], "right"),
        NamedSegment::new(wave, "wave"),
        line([0.0, 80.0], [0.0, 0.0], "left"),
    ];
    let profile = Profile {
        loops: vec![ProfileLoop { segments: ring }],
    };
    let b = extrude(&profile, &Frame::WORLD, UP, "b").unwrap();
    let right = [face(&b, at(100.0, 40.0, 30.0))];
    let limited = Ctx::with_limit(5000);
    let refused = ctx::edit::offset_smooth(&limited, &b, &right, 5.0);
    assert!(refused.is_err_and(|why| why != Error::Canceled));
    assert!(offset_smooth(&b, &right, -5.0).is_ok());
}

#[test]
fn a_wavy_wall_moved_past_its_bends_takes_and_counts_the_work_that_it_is() {
    // A desk with a waist, all round one spline. What is left of its parallel runs past the place
    // where that begins and ends.
    let ring = [
        [0.0, 40.0],
        [20.0, 10.0],
        [50.0, 30.0],
        [80.0, 10.0],
        [100.0, 40.0],
        [80.0, 70.0],
        [50.0, 50.0],
        [20.0, 70.0],
    ];
    let ring = ring.map(|[x, y]| at(x, y, 0.0));
    let curve = BSpline::interpolate_periodic(&ring).unwrap();
    let wall = Segment::Spline {
        curve,
        reversed: false,
    };
    let segments = vec![NamedSegment::new(wall, "wall")];
    let loops = vec![ProfileLoop { segments }];
    let b = extrude(&Profile { loops }, &Frame::WORLD, UP, "b").unwrap();
    let wall = [face(&b, at(0.0, 40.0, 30.0))];
    let limited = Ctx::with_limit(1_000_000);
    let out = ctx::edit::offset_smooth(&limited, &b, &wall, -9.5);
    assert!(out.is_ok_and(|out| check::check(&out).is_empty()));
    // About a second of it, so not next to nothing either.
    let work = limited.spent();
    assert!((100_000..500_000).contains(&work), "{work}");
}
