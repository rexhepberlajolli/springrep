//! Plane faces pulled straight: what the outline of a face sweeps along the face's normal is added
//! to a solid, or taken away from it.

use crate::{
    boolean::{self, Known, Op},
    ctx::Ctx,
    error::{Result, invalid},
    math::Vec3,
    sweep, tol,
    topo::{Brep, CoedgeId, FaceId, FaceName},
};

/// Pulls each of `faces` straight along its outward normal, `distance` from where it is: outward it
/// adds what the face's outline sweeps, and inward, where `distance` is below 0, it takes that away,
/// whatever else of the solid is on the way. The walls are straight, whichever way the faces beside
/// it lean. The result can be empty, or more than one solid.
///
/// A pulled face keeps its names. So does every other face, and stays apart from a neighbour it was
/// apart from or comes to lie level with. The wall over an edge goes on in the face beside it where
/// the two are flush. Elsewhere it is a new face, `<feature>.wall_<i>` over edge `i` of `s`. Over
/// the pieces of one edge that the splits of the face beside it made, it is one, over the first.
///
/// A straight edge that goes on in what is added can be two edges there, one after the other.
/// [`join_edges`] makes one of them.
pub fn pull_faces(s: &Brep, faces: &[FaceId], distance: f64, feature: &str) -> Result<Brep> {
    super::twins::pull_faces(&Ctx::NONE, s, faces, distance, feature)
}

/// `b` with straight edges that go on in each other between the same two faces, and that no other
/// edge meets there, joined to one. Its faces, their names and its solids stay as they are.
pub fn join_edges(b: &Brep) -> Result<Brep> {
    super::twins::join_edges(&Ctx::NONE, b)
}

pub(super) fn pull_faces_in(
    ctx: &Ctx,
    s: &Brep,
    faces: &[FaceId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    if !(distance.is_finite() && distance.abs() > tol::LINEAR) {
        return invalid("the distance a face is pulled must be finite and not 0");
    }
    let once = faces
        .iter()
        .enumerate()
        .all(|(k, f)| !faces[..k].contains(f));
    if faces.is_empty() || !once || faces.iter().any(|f| f.index() >= s.face_count()) {
        return invalid("the faces to pull must be one or more faces of the solid, each once");
    }
    // While they are combined every face has a name of its own, and only pieces of one name become
    // one face.
    let mut out = s.clone();
    for f in s.face_ids() {
        out.set_face_names(f, [of_face(f)].into());
    }
    let mut prisms = Vec::with_capacity(faces.len());
    for &f in faces {
        prisms.push(prism(ctx, s, f, distance, faces)?);
    }
    let op = if distance > 0.0 {
        Op::Union
    } else {
        Op::Difference
    };
    let known = Known {
        by_name: true,
        ..Known::default()
    };
    let prisms: Vec<_> = prisms.iter().collect();
    for group in boolean::apart_groups(&prisms) {
        out = boolean::boolean_known(ctx, &out, &boolean::gathered(&prisms, &group), op, &known)?;
    }
    for f in out.face_ids().collect::<Vec<_>>() {
        let names = out.face(f).names.iter().flat_map(|name| {
            let was = name.face.parse().ok().and_then(|k| s.face_ids().nth(k));
            match was {
                Some(was) => s.face(was).names.clone(),
                None => [FaceName::new(feature, name.face.clone())].into(),
            }
        });
        let names = names.collect();
        out.set_face_names(f, names);
    }
    Ok(out)
}

/// The name of face `f`, and of what goes on in it, while the solids are combined.
fn of_face(f: FaceId) -> FaceName {
    FaceName::new("", f.index().to_string())
}

/// What face `f` sweeps when it is pulled `distance`. Its far end is the face itself.
fn prism(ctx: &Ctx, s: &Brep, f: FaceId, distance: f64, pulled: &[FaceId]) -> Result<Brep> {
    let wall = |c: CoedgeId, normal: Vec3| match goes_on(s, c, normal, distance, pulled) {
        Some(beside) => of_face(beside).face,
        None => format!("wall_{}", s.coedge(first_piece(s, c)).edge.index()),
    };
    let mut out = sweep::extrude_face(ctx, s, f, distance, "", wall)?;
    out.rename_faces(|name| match name.face.as_str() {
        FaceName::END => [of_face(f)],
        _ => [name.clone()],
    });
    Ok(out)
}

/// The first of the pieces of one edge that coedge `c` is of, along its loop, where the faces beside
/// them are the parts of one that was split there.
fn first_piece(s: &Brep, c: CoedgeId) -> CoedgeId {
    let coedges = &s.lp(s.coedge(c).lp).coedges;
    let beside = |c| Some(&s.face(s.coedge_face(s.partner(c)?)).names);
    let goes_on = |(before, c): (CoedgeId, CoedgeId)| {
        let [one, other] = [before, c].map(|c| s.edge(s.coedge(c).edge));
        let names = beside(before).zip(beside(c));
        one.curve == other.curve
            && names.is_some_and(|(one, other)| FaceName::are_split(one, other))
    };
    let at = coedges.iter().position(|&x| x == c).expect("in its loop");
    let back = coedges[..at].iter().rev().chain(coedges[at..].iter().rev());
    let mut first = c;
    for &before in back {
        if !goes_on((before, first)) {
            break;
        }
        first = before;
    }
    first
}

/// The face beside coedge `c` of a plane face, where the wall over that edge is flush with it: it
/// holds all that the edge sweeps, looks the same way, and stays where it is.
fn goes_on(
    s: &Brep,
    c: CoedgeId,
    normal: Vec3,
    distance: f64,
    pulled: &[FaceId],
) -> Option<FaceId> {
    let beside = s.coedge_face(s.partner(c)?);
    let face = s.face(beside);
    let co = s.coedge(c);
    let edge = s.edge(co.edge);
    let curve = edge.curve.as_ref()?;
    // Out of the solid through the wall, with the face to the left of the edge.
    let sense = if co.reversed == (distance > 0.0) {
        -1.0
    } else {
        1.0
    };
    let by = normal * distance.clamp(-tol::MODEL_SIZE, tol::MODEL_SIZE);
    let flush = [0.25, 0.5, 0.75].iter().all(|k| {
        let (p, along) = curve.d1(edge.range.0 + k * (edge.range.1 - edge.range.0));
        let uv = face.surface.project(p);
        let to = face.surface.normal(uv.x, uv.y) * if face.reversed { -1.0 } else { 1.0 };
        let swept = [p + by * 0.5, p + by];
        to.dot(along.cross(normal)) * sense > 0.0
            && swept
                .iter()
                .all(|&q| boolean::csi::signed_distance(&face.surface, q).abs() <= tol::LINEAR)
    });
    (flush && !pulled.contains(&beside)).then_some(beside)
}
