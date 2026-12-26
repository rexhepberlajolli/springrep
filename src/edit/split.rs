//! A plane face cut in two along a straight line between two places on its edges.

use crate::{
    check,
    ctx::Ctx,
    error::{Error, Result, invalid},
    geom::{Curve, Line, Surface, plane_meets},
    math::{Vec2, Vec3},
    measure::{self, Outline},
    tol,
    topo::{Brep, EdgeId, FaceId, FaceName, LoopId, PCurve, VertexId},
};

/// `b` with its plane face `f` cut in two along the straight line between two places on the edges
/// of one of its loops, each an edge and a parameter on it. The solid stays the same. A place
/// within [`tol::LINEAR`] of an edge's end is the vertex there, and elsewhere the edge is cut in
/// two at the place.
///
/// Returns the faces to the left and to the right of the line on the way from `from` to `to`, seen
/// from outside. Both carry the names of `f` and one more, `<feature>.left_part` or
/// `<feature>.right_part`, by which they stay apart in the booleans and the blends after it. Each
/// hole of `f` is in the one it lies in. Every face keeps its id, `f` as the one to the right.
///
/// A line that is not inside the face all the way between its ends is [`Error::InvalidInput`], as
/// where it leaves the face, touches another edge or runs along one, and so is one from one loop
/// to another, which leaves the face in one piece.
pub fn split_face(
    b: &Brep,
    f: FaceId,
    from: (EdgeId, f64),
    to: (EdgeId, f64),
    feature: &str,
) -> Result<(Brep, [FaceId; 2])> {
    split_face_in(&Ctx::NONE, b, f, (from, to), feature)
}

pub(super) fn split_face_in(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    (from, to): ((EdgeId, f64), (EdgeId, f64)),
    feature: &str,
) -> Result<(Brep, [FaceId; 2])> {
    if f.index() >= b.face_count() {
        return invalid("a face to split that is no face of the solid");
    }
    let Surface::Plane(plane) = &b.face(f).surface else {
        return invalid("only a plane face is split along a straight line");
    };
    let is_place = |(e, t): (EdgeId, f64)| {
        let beside = |lp: &LoopId| b.lp(*lp).coedges.iter().any(|&c| b.coedge(c).edge == e);
        b.face(f).loops.iter().any(beside) && {
            let (t0, t1) = b.edge(e).range;
            b.edge(e).curve.is_some() && (t0..=t1).contains(&t)
        }
    };
    if !is_place(from) || !is_place(to) {
        return invalid("a face is split between places on its own edges");
    }
    let mut out = b.clone();
    let (start, rest) = vertex_at(&mut out, from);
    // Where both places are on one edge, the second can be on what the first cut off it.
    let to = match rest {
        Some(rest) if to.0 == from.0 && to.1 >= from.1 => (rest, to.1),
        _ => to,
    };
    let (end, _) = vertex_at(&mut out, to);
    let [p, q] = [start, end].map(|v| out.vertex(v).point);
    let Some((line, length)) = Line::through(p, q).filter(|(_, l)| *l > tol::LINEAR) else {
        return invalid("a face is split between two places apart from each other");
    };
    if !is_inside(&out, f, &line, length, plane.frame.z) {
        return invalid("the line does not run inside the face from one end to the other");
    }
    let [here, there] = [p, q].map(|p| plane.frame.to_local(p));
    let run = (there - here) / length;
    let along = PCurve::Affine {
        origin: Vec2::new(here.x, here.y),
        dir: Vec2::new(run.x, run.y),
    };
    let curve = (Curve::Line(line), (0.0, length));
    let Some(g) = out.split_face(f, (start, end), curve, (along.clone(), along)) else {
        return invalid("the line joins two loops of the face, which stays in one piece");
    };
    share_holes(&mut out, f, g);
    for (part, side) in [(g, FaceName::LEFT_PART), (f, FaceName::RIGHT_PART)] {
        out.face_mut(part)
            .names
            .insert(FaceName::new(feature, side));
    }
    let issues = check::check_in(ctx, &out)?;
    if !issues.is_empty() {
        let issues = issues.iter().map(ToString::to_string).collect();
        return Err(Error::InvalidResult(issues));
    }
    Ok((out, [g, f]))
}

/// The vertex at a place on an edge, and the edge from there on where that is a new one.
fn vertex_at(b: &mut Brep, (e, t): (EdgeId, f64)) -> (VertexId, Option<EdgeId>) {
    let edge = b.edge(e);
    let at = edge.curve.as_ref().map(|c| c.eval(t));
    let is_there = |v: &VertexId| at.is_none_or(|p| b.vertex(*v).point.dist(p) <= tol::LINEAR);
    match [edge.start, edge.end].into_iter().find(is_there) {
        Some(v) => (v, None),
        None => {
            let (v, rest) = b.split_edge(e, t);
            (v, Some(rest))
        }
    }
}

/// Whether `line` is inside face `f`, on the plane with normal `normal`, all the way from 0 to
/// `length` but for its ends: no edge meets it between them, and its middle is on the face.
fn is_inside(b: &Brep, f: FaceId, line: &Line, length: f64, normal: Vec3) -> bool {
    let upright = (line.origin, line.dir.cross(normal));
    // A line that meets an edge at a small angle is found as much further along it.
    let near = 10.0 * tol::LINEAR;
    let mut edges = b.face(f).loops.iter().flat_map(|&lp| &b.lp(lp).coedges);
    let is_met = edges.any(|&c| {
        let edge = b.edge(b.coedge(c).edge);
        let Some(curve) = &edge.curve else {
            return false;
        };
        let ends = [edge.start, edge.end].map(|v| b.vertex(v).point);
        let ends = ends.into_iter().filter(|p| {
            let off = (*p - line.origin).dot(upright.1);
            off.abs() <= tol::LINEAR
        });
        let meets = plane_meets(curve, edge.range, upright, tol::LINEAR);
        let mut meets = meets.into_iter().map(|t| curve.eval(t)).chain(ends);
        meets.any(|p| {
            let far = (p - line.origin).dot(line.dir);
            far > near && far < length - near
        })
    });
    let middle = line.origin + line.dir * (0.5 * length);
    let to_edges = |p| measure::boundary_side(b, f, p).map_or(0.0, |(d, _)| d);
    !is_met
        && to_edges(middle) > tol::LINEAR
        && Outline::of(b, f).locate(b, f, middle, 0.0).is_some()
}

/// Gives each hole of a face, which are all with `f`, to the part that it lies in: `f`, or `g` that
/// was cut off it.
fn share_holes(b: &mut Brep, f: FaceId, g: FaceId) {
    let (loops, cut) = (b.face(f).loops.clone(), b.face(g).loops[0]);
    let was_cut = |lp: &LoopId| {
        let new = b.lp(cut).coedges.last().map(|&c| b.coedge(c).edge);
        let last = b.lp(*lp).coedges.last().map(|&c| b.coedge(c).edge);
        new == last
    };
    // What is cut off a hole goes round it still, or round the piece between it and the line.
    let is_round = |lp: LoopId| (measure::loop_area(b, lp) > 0.0) != b.face(f).reversed;
    let old = loops.iter().copied().find(was_cut).expect("the loop cut");
    let (piece, own, rest) = if old != loops[0] && is_round(old) {
        (f, old, g)
    } else {
        (g, cut, f)
    };
    let others = loops.into_iter().chain([cut]).filter(|&lp| lp != own);
    let others: Vec<_> = others.collect();
    b.share_loops((piece, vec![own]), (rest, others.clone()));
    let outline = Outline::of(b, piece);
    let is_in = |&lp: &LoopId| {
        let p = b.vertex(b.coedge_start(b.lp(lp).coedges[0])).point;
        lp != others[0] && lp != old && lp != cut && outline.locate(b, piece, p, 0.0).is_some()
    };
    let (inside, outside) = others.iter().copied().partition::<Vec<_>, _>(is_in);
    b.share_loops((piece, [vec![own], inside].concat()), (rest, outside));
}
