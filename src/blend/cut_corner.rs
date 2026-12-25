//! Corners cut off flat: each picked vertex goes, with a flat face through the points at one
//! distance from it along every edge that ends there.
//!
//! Between straight edges and plane faces, the corner and those points bound a pyramid whose sides
//! lie on the body's own faces. It holds nothing but material, and is cut off, or none, and is
//! filled up: three edges always bound one or the other, whichever of them are convex. The body
//! may still have a hole or a notch in it, which stays open.

use std::collections::BTreeSet;

use super::{run, twins};
use crate::{
    Error, Result, boolean,
    ctx::Ctx,
    error::invalid,
    geom::{Curve, Surface},
    sew::{Piece, Span, sew_in},
    tol,
    topo::{Brep, CoedgeId, FaceName, VertexId},
};

/// Cuts the corner at each of `vertices` off flat, through the points `distance` from it along its
/// edges. At a corner that goes into the body, the flat face closes it off instead. The face at
/// `vertices[i]` is `<feature>.corner_<i>`, and every other face keeps its names.
///
/// The edges there must be straight, their faces plane, and none of those flush with the next. Of
/// more than three edges, all must be convex or all concave, with the points in one plane. An edge
/// must be as long as the distance, and twice that between two picked vertices.
pub fn chamfer_vertices(
    body: &Brep,
    vertices: &[VertexId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    twins::chamfer_vertices(&Ctx::NONE, body, vertices, distance, feature)
}

pub(super) fn chamfer_vertices_in(
    ctx: &Ctx,
    body: &Brep,
    vertices: &[VertexId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    if !(distance.is_finite() && distance > tol::LINEAR) {
        return invalid("the distance a corner is cut off at must be positive");
    }
    let picked: BTreeSet<_> = vertices.iter().copied().collect();
    if picked.is_empty() || picked.len() < vertices.len() {
        return invalid("the corners to cut off must be one or more vertices, each once");
    }
    let mut leaving = vec![Vec::new(); body.vertex_ids().count()];
    for c in body.coedge_ids() {
        leaving[body.coedge_start(c).index()].push(c);
    }
    let (mut cut, mut filled) = (Vec::new(), Vec::new());
    for (i, v) in vertices.iter().enumerate() {
        let Some(leaving) = leaving.get(v.index()) else {
            return invalid("a corner to cut off must be a vertex of the body");
        };
        let name = FaceName::new(feature, format!("corner_{i}"));
        let (pyramid, is_material) = pyramid(ctx, body, leaving, &picked, distance, name)?;
        let to = if is_material { &mut cut } else { &mut filled };
        to.push(pyramid);
    }
    let mut out = body.clone();
    if !cut.is_empty() {
        let cut: Vec<_> = cut.iter().collect();
        out = boolean::twins::difference_all_in(ctx, &out, &cut)?;
    }
    if !filled.is_empty() {
        let parts: Vec<_> = [&out].into_iter().chain(&filled).collect();
        out = boolean::twins::union_all_in(ctx, &parts)?;
    }
    Ok(out)
}

/// The pyramid between a corner and the points `distance` along the edges that end there, its base
/// named `name` and its sides as the faces that they lie on; and whether it is material of the
/// body. `leaving` are the coedges that start at the corner.
fn pyramid(
    ctx: &Ctx,
    body: &Brep,
    leaving: &[CoedgeId],
    picked: &BTreeSet<VertexId>,
    distance: f64,
    name: FaceName,
) -> Result<(Brep, bool)> {
    let unsupported = |why: &str| Err(Error::Unsupported(format!("cutting off a corner {why}")));
    let ring = round(body, leaving);
    if ring.len() < 3 || ring.len() != leaving.len() {
        return unsupported("that is not one ring of three or more faces");
    }
    let corner = body.vertex(body.coedge_start(ring[0])).point;
    let mut points = Vec::with_capacity(ring.len());
    let mut convex = 0;
    for &c in &ring {
        let face = body.face(body.coedge_face(c));
        let edge = body.edge(body.coedge(c).edge);
        if !matches!(
            (&edge.curve, &face.surface),
            (Some(Curve::Line(_)), Surface::Plane(_))
        ) {
            return unsupported("with a curved edge or face");
        }
        match run::convex(body, c) {
            Some(is_convex) => convex += usize::from(is_convex),
            None => return unsupported("where faces lie flush"),
        }
        let other = body.coedge_end(c);
        let along = body.vertex(other).point - corner;
        let takers = if picked.contains(&other) { 2.0 } else { 1.0 };
        if takers * distance > along.norm() + tol::LINEAR {
            return unsupported("further along an edge than there is room");
        }
        points.push(corner + along * (distance / along.norm()));
    }
    let is_material = match (convex, ring.len()) {
        (convex, all) if convex == all => true,
        (0, _) => false,
        // One edge that stands up from a flat face, or goes down into it.
        (1, 3) => true,
        (2, 3) => false,
        _ => return unsupported("of more than three edges, some convex and some concave"),
    };
    let mut sides = Vec::with_capacity(ring.len() + 1);
    let mut base = Vec::with_capacity(ring.len());
    for (k, &c) in ring.iter().enumerate() {
        let (a, b) = (points[k], points[(k + 1) % points.len()]);
        let outline = vec![
            Span::line(corner, a)?,
            Span::line(a, b)?,
            Span::line(b, corner)?,
        ];
        let surface = body.face(body.coedge_face(c)).surface.clone();
        sides.push(Piece::bounded(surface, vec![outline], ""));
        base.push(Span::line(a, b)?);
    }
    let Ok(base) = Piece::planar(vec![base], "") else {
        return unsupported("whose edges reach the distance in no one plane");
    };
    sides.push(base);
    let names = |k: usize| match ring.get(k) {
        Some(&c) => body.face(body.coedge_face(c)).names.clone(),
        None => [name.clone()].into(),
    };
    Ok((sew_in(ctx, &sides, tol::LINEAR, names)?, is_material))
}

/// The coedges that leave a vertex in the order of their faces round it, from the first of
/// `leaving`: as many as there are before it comes back, or to an edge that is open.
fn round(body: &Brep, leaving: &[CoedgeId]) -> Vec<CoedgeId> {
    let next = |c: &CoedgeId| {
        let coedges = &body.lp(body.coedge(*c).lp).coedges;
        let at = coedges.iter().position(|other| other == c)?;
        body.partner(coedges[(at + coedges.len() - 1) % coedges.len()])
    };
    let first = leaving.first().copied();
    let ring = std::iter::successors(first, |c| next(c).filter(|c| Some(*c) != first));
    ring.take(leaving.len()).collect()
}
