//! Corners cut off flat, against the pyramids that go or come.

use springrep::{
    Error,
    blend::{chamfer_edges, chamfer_vertices, fillet_edges},
    boolean::{difference, half_space, union},
    check,
    geom::Surface,
    math::{Frame, Point3, Vec2, Vec3},
    measure::{edge_at, volume},
    mesh::solid,
    primitive::{block, cylinder},
    profile::Profile,
    sweep::extrude,
    topo::{Brep, VertexId},
};

const UP: f64 = 60.0;

fn at(x: f64, y: f64, z: f64) -> Point3 {
    Vec3::new(x, y, z)
}

fn boxed(lo: Point3, hi: Point3, name: &str) -> Brep {
    block(&Frame::new(lo, Vec3::Z, Vec3::X).unwrap(), hi - lo, name).unwrap()
}

fn cube() -> Brep {
    boxed(Vec3::ZERO, at(100.0, 80.0, UP), "b")
}

fn vertex(b: &Brep, p: Point3) -> VertexId {
    let mut all = b.vertex_ids();
    all.find(|&v| b.vertex(v).point.dist(p) < 1e-9).unwrap()
}

fn cut(b: &Brep, points: &[Point3], distance: f64) -> Result<Brep, Error> {
    let vertices: Vec<_> = points.iter().map(|&p| vertex(b, p)).collect();
    let out = chamfer_vertices(b, &vertices, distance, "c")?;
    let issues = check::check(&out);
    assert!(issues.is_empty(), "{issues:?}");
    assert_eq!(out.solid_ids().count(), 1);
    for i in 0..points.len() {
        assert_eq!(out.name_counts()[&format!("c.corner_{i}")], 1);
    }
    Ok(out)
}

/// How much more there is, and how many faces.
fn change(b: &Brep, out: &Brep) -> (f64, isize) {
    let faces = out.face_count() as isize - b.face_count() as isize;
    (volume(out) - volume(b), faces)
}

fn assert_change(b: &Brep, out: &Brep, more: f64, faces: isize) {
    let (off, new) = change(b, out);
    assert!((off - more).abs() < 1e-6, "{off} and not {more}");
    assert_eq!(new, faces);
}

fn corners() -> Vec<Point3> {
    let ends = |far: f64| [0.0, far];
    let all = ends(100.0).into_iter().flat_map(|x| {
        let across = ends(80.0).into_iter();
        across.flat_map(move |y| ends(UP).map(|z| at(x, y, z)))
    });
    all.collect()
}

#[test]
fn one_corner_and_all_of_a_box_lose_a_pyramid_each() {
    let b = cube();
    for d in [0.1, 12.0, 60.0] {
        let out = cut(&b, &corners()[..1], d).unwrap();
        assert_change(&b, &out, -d * d * d / 6.0, 1);
    }
    // In the middle of the shortest edges two meet.
    for (d, edges) in [(12.0, 36), (30.0, 32)] {
        let out = cut(&b, &corners(), d).unwrap();
        assert_change(&b, &out, -8.0 * d * d * d / 6.0, 8);
        assert_eq!(out.edge_ids().count(), edges);
    }
}

#[test]
fn a_slanted_corner_goes_as_far_along_each_edge() {
    let ring = [[0.0, 0.0], [90.0, 0.0], [30.0, 70.0]].map(|[x, y]| Vec2::new(x, y));
    let b = extrude(
        &Profile::polygon(&ring, &["a", "b", "c"]),
        &Frame::WORLD,
        UP,
        "p",
    )
    .unwrap();
    let out = cut(&b, &[at(0.0, 0.0, UP)], 20.0).unwrap();
    let along = Vec2::new(30.0, 70.0).norm();
    assert_change(&b, &out, -20.0_f64.powi(3) / 6.0 * 70.0 / along, 1);
}

#[test]
fn a_corner_that_goes_in_is_filled_and_one_that_stands_on_a_face_is_cut() {
    let d = 9.0;
    let pyramid = d * d * d / 6.0;
    let hi = at(100.0, 80.0, UP);
    // Out of an edge that stands up, out of a corner, and out of the middle of the top.
    let notch = boxed(at(60.0, 50.0, -1.0), at(101.0, 81.0, 61.0), "n");
    let step = boxed(at(60.0, 50.0, 30.0), at(101.0, 81.0, 61.0), "n");
    let pocket = boxed(at(20.0, 20.0, 30.0), at(50.0, 50.0, 61.0), "n");
    for (tool, corner) in [
        (&notch, at(60.0, 50.0, UP)),
        (&step, at(60.0, 50.0, 30.0)),
        (&pocket, at(20.0, 20.0, 30.0)),
    ] {
        let b = difference(&cube(), tool).unwrap();
        let out = cut(&b, &[corner], d).unwrap();
        assert_change(&b, &out, pyramid, 1);
    }
    // A post on the top: its foot, and its head.
    let post = boxed(at(20.0, 20.0, UP), at(50.0, 50.0, 90.0), "n");
    let b = union(&cube(), &post).unwrap();
    for z in [UP, 90.0] {
        assert_change(&b, &cut(&b, &[at(20.0, 20.0, z)], d).unwrap(), -pyramid, 1);
    }
    // One of each at once.
    let b = difference(&cube(), &notch).unwrap();
    let out = cut(&b, &[at(60.0, 50.0, UP), hi - at(40.0, 0.0, 0.0)], d).unwrap();
    assert_change(&b, &out, 0.0, 2);
}

#[test]
fn a_corner_of_four_edges_is_cut_where_one_plane_does_it() {
    // A pyramid of 80 by 80, 40 high, and the same with its top to one side.
    let b = boxed(Vec3::ZERO, at(80.0, 80.0, 50.0), "b");
    let top = |b: &Brep| {
        edges(
            b,
            &[[40.0, 0.0], [80.0, 40.0], [40.0, 80.0], [0.0, 40.0]],
            50.0,
        )
    };
    let roof = chamfer_edges(&b, &top(&b), 40.0, "r").unwrap();
    let apex = at(40.0, 40.0, 50.0);
    assert_eq!(roof.vertex(vertex(&roof, apex)).point, apex);
    let d = 12.0;
    let high = d / 3.0_f64.sqrt();
    let out = cut(&roof, &[apex], d).unwrap();
    assert_change(&roof, &out, -4.0 * high * high * high / 3.0, 1);

    let mut leaning = boxed(at(-1.0, -1.0, 0.0), at(81.0, 81.0, 50.0), "b");
    let apex = at(30.0, 25.0, 40.0);
    let ring = [[0.0, 0.0], [80.0, 0.0], [80.0, 80.0], [0.0, 80.0]].map(|[x, y]| at(x, y, 0.0));
    for k in 0..4 {
        let out = (ring[(k + 1) % 4] - ring[k]).cross(apex - ring[k]);
        let half = half_space(&leaning, ring[k], out).unwrap();
        leaning = difference(&leaning, &half).unwrap();
    }
    refuse(cut(&leaning, &[apex], d), "in no one plane");
}

#[test]
fn a_corner_of_four_edges_that_go_in_and_out_is_refused() {
    // It stands on its tip and on one side of its base, and leans over the top.
    let foot = at(50.0, 40.0, UP);
    let base = [
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.6, 0.6],
        [0.6, 0.0, 0.6],
    ];
    let base = base.map(|[x, y, z]| foot + at(x, y, z) * 20.0);
    let points: Vec<_> = [foot].into_iter().chain(base).collect();
    let triangles = [
        [0, 2, 1],
        [0, 3, 2],
        [0, 4, 3],
        [0, 1, 4],
        [1, 2, 3],
        [1, 3, 4],
    ];
    let b = union(&cube(), &solid(&points, &triangles).unwrap()).unwrap();
    refuse(cut(&b, &[foot], 5.0), "some convex and some concave");
}

fn edges(b: &Brep, places: &[[f64; 2]], z: f64) -> Vec<springrep::topo::EdgeId> {
    let places = places
        .iter()
        .map(|&[x, y]| edge_at(b, at(x, y, z)).unwrap());
    places.map(|(edge, _)| edge).collect()
}

fn refuse(made: Result<Brep, Error>, why: &str) {
    match made {
        Err(Error::Unsupported(says)) if says.contains(why) => {}
        other => panic!("{:?} and not {why}", other.err()),
    }
}

#[test]
fn edges_need_room_for_the_distance_and_for_both_of_their_ends() {
    let b = cube();
    refuse(cut(&b, &corners()[..1], 60.001), "than there is room");
    refuse(cut(&b, &corners()[..2], 30.001), "than there is room");
    // The two are not on one edge.
    cut(&b, &[corners()[0], corners()[3]], 60.0).unwrap();
}

#[test]
fn beside_a_round_a_corner_is_cut_and_where_one_ends_it_is_refused() {
    let round = |places: &[[f64; 2]]| {
        let b = cube();
        fillet_edges(&b, &edges(&b, places, UP), 10.0, "f").unwrap()
    };
    let b = round(&[[100.0, 40.0]]);
    let out = cut(&b, &[at(0.0, 0.0, UP)], 20.0).unwrap();
    assert_change(&b, &out, -8000.0 / 6.0, 1);
    refuse(cut(&b, &[at(0.0, 0.0, UP)], 90.001), "than there is room");
    refuse(cut(&b, &[at(90.0, 0.0, UP)], 5.0), "faces lie flush");
    // The half of a disc.
    let disc = cylinder(&Frame::WORLD, 30.0, UP, "d").unwrap();
    let half = difference(&disc, &half_space(&disc, Vec3::ZERO, Vec3::Y).unwrap()).unwrap();
    refuse(
        cut(&half, &[at(30.0, 0.0, UP)], 5.0),
        "a curved edge or face",
    );
}

#[test]
fn a_hole_through_the_corner_stays_open_and_the_other_faces_keep_their_names() {
    let axis = Frame::new(at(8.0, 8.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let hole = cylinder(&axis, 3.0, UP + 2.0, "h").unwrap();
    let b = difference(&cube(), &hole).unwrap();
    let out = cut(&b, &[at(0.0, 0.0, UP)], 30.0).unwrap();
    // Above the middle of the hole the pyramid is 30 - 8 - 8 high.
    let gone = 4500.0 - std::f64::consts::PI * 9.0 * 14.0;
    assert_change(&b, &out, -gone, 1);
    let mut names = out.name_counts();
    names.remove("c.corner_0");
    assert_eq!(names, b.name_counts());
    let flat = |b: &Brep| {
        let faces = b.face_ids();
        faces
            .filter(|&f| matches!(b.face(f).surface, Surface::Plane(_)))
            .count()
    };
    assert_eq!(flat(&out), flat(&b) + 1);
}

#[test]
fn a_corner_that_two_parts_only_touch_at_is_refused() {
    let hi = at(100.0, 80.0, UP);
    let other = boxed(hi - at(0.0, 0.0, UP), hi * 2.0, "o");
    let b = union(&cube(), &other).unwrap();
    refuse(cut(&b, &[hi], 5.0), "not one ring");
}

#[test]
fn a_wrong_choice_is_refused() {
    let b = cube();
    let v = vertex(&b, Vec3::ZERO);
    for (vertices, distance) in [(vec![], 1.0), (vec![v, v], 1.0), (vec![v], -1.0)] {
        let made = chamfer_vertices(&b, &vertices, distance, "c");
        assert!(matches!(made, Err(Error::InvalidInput(_))));
    }
}
