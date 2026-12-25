//! Faces that go on smoothly in each other, and such faces moved together along their normals.

use super::tweak;
use crate::{
    Error, Result,
    ctx::Ctx,
    error::invalid,
    measure, tol,
    topo::{Brep, FaceId, FaceName},
};

/// The faces of `b` in sets that go on smoothly in each other, tangent all along an edge between
/// them. Every face is in one.
pub fn smooth_faces(b: &Brep) -> Vec<Vec<FaceId>> {
    smooth_faces_in(&Ctx::NONE, b).expect("a context never canceled")
}

pub(super) fn smooth_faces_in(ctx: &Ctx, b: &Brep) -> Result<Vec<Vec<FaceId>>> {
    let mut sets: Vec<Vec<FaceId>> = b.face_ids().map(|f| vec![f]).collect();
    for e in b.edge_ids() {
        ctx.poll()?;
        let x = b.edge(e);
        let (Some(c), [j, k]) = (&x.curve, b.edge_uses(e)) else {
            continue;
        };
        let (f, g) = (b.coedge_face(*j), b.coedge_face(*k));
        let smooth = [0.25, 0.5, 0.75].iter().all(|k| {
            let p = c.eval(x.range.0 + (x.range.1 - x.range.0) * k);
            let [n, m] = [f, g].map(|f| {
                let uv = measure::face_params(b, f, p);
                let n = b.face(f).surface.normal(uv.x, uv.y);
                if b.face(f).reversed { -n } else { n }
            });
            n.dot(m) > 0.0 && n.cross(m).norm() <= tol::TANGENT
        });
        let of = |f: FaceId| sets.iter().position(|set| set.contains(&f));
        if smooth
            && let (Some(i), Some(j)) = (of(f), of(g))
            && i != j
        {
            let rest = sets.remove(i.max(j));
            sets[i.min(j)].extend(rest);
        }
    }
    Ok(sets)
}

/// `b` with `faces` moved `distance` along their outward normals, each onto its offset surface, and
/// with them every face that goes on smoothly in one of them ([`smooth_faces`]): moved alone, one
/// leaves a neighbour that it is tangent to without meeting it again. The faces beside those keep
/// their surfaces and are run on or cut back to where they meet them now.
///
/// Every face keeps its names, and stays apart from one that it comes to lie level with. A face that
/// closes on the way is gone, as a hole filled up is. The result is empty where nothing is left, and
/// can be more than one solid.
pub fn offset_smooth(b: &Brep, faces: &[FaceId], distance: f64) -> Result<Brep> {
    super::twins::offset_smooth(&Ctx::NONE, b, faces, distance)
}

pub(super) fn offset_smooth_in(
    ctx: &Ctx,
    b: &Brep,
    faces: &[FaceId],
    distance: f64,
) -> Result<Brep> {
    if !(distance.is_finite() && distance.abs() > tol::LINEAR) {
        return invalid("the distance faces are moved must be finite and not 0");
    }
    if faces.is_empty() || faces.iter().any(|f| f.index() >= b.face_count()) {
        return invalid("the faces to move must be one or more faces of the solid");
    }
    let sets = smooth_faces_in(ctx, b)?.into_iter();
    let by = sets
        .filter(|set| set.iter().any(|f| faces.contains(f)))
        .flatten()
        .map(|f| (f, distance))
        .collect();
    // While they move every face has a name of its own, and only pieces of one name become one face.
    let mut named = b.clone();
    for f in b.face_ids() {
        named.set_face_names(f, [FaceName::new("", f.index().to_string())].into());
    }
    let mut out = match tweak::offset_followed(ctx, &named, &by, true) {
        Err(Error::InvalidInput(why)) if why == tweak::through::PASSED => Brep::new(),
        out => out?.0,
    };
    for f in out.face_ids().collect::<Vec<_>>() {
        let was = out.face(f).names.iter();
        let was = was.filter_map(|name| b.face_ids().nth(name.face.parse().ok()?));
        let names = was.flat_map(|f| b.face(f).names.clone()).collect();
        out.set_face_names(f, names);
    }
    Ok(out)
}
