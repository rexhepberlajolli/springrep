//! The functions of [`crate::ctx::edit`] that poll as they go: offsets and thickening, with a
//! [`Ctx`] first. Each reports [`Stage::Offsetting`], and runs its booleans under the same context
//! without progress of their own, so a cancel stops it within the boolean it is in.

pub use super::delete::twins::delete_faces;

use super::{smooth, tweak};
use crate::{
    Result,
    boolean::simplify::merge_edges_either_way,
    ctx::{Ctx, Stage},
    topo::{Brep, EdgeId, FaceId},
};

/// [`crate::edit::offset`], under `ctx`.
pub fn offset(ctx: &Ctx, s: &Brep, distance: f64, feature: &str) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Offsetting, None);
    ctx.finish(super::offset_in(
        &ctx.clone_without_progress(),
        s,
        distance,
        feature,
    ))
}

/// [`crate::edit::offset_faces`], under `ctx`.
#[allow(clippy::disallowed_types)]
pub fn offset_faces(
    ctx: &Ctx,
    b: &Brep,
    by: &std::collections::HashMap<FaceId, f64>,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Offsetting, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(tweak::offset_faces_closing(&inner, b, &tweak::fixed(by)).map(|(out, _)| out))
}

/// [`crate::edit::smooth_faces`], under `ctx`.
pub fn smooth_faces(ctx: &Ctx, b: &Brep) -> Result<Vec<Vec<FaceId>>> {
    ctx.poll()?;
    ctx.finish(smooth::smooth_faces_in(ctx, b))
}

/// [`crate::edit::offset_smooth`], under `ctx`.
pub fn offset_smooth(ctx: &Ctx, b: &Brep, faces: &[FaceId], distance: f64) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Offsetting, None);
    let inner = ctx.clone_without_progress();
    ctx.finish(smooth::offset_smooth_in(&inner, b, faces, distance))
}

/// [`crate::edit::split_face`], under `ctx`.
pub fn split_face(
    ctx: &Ctx,
    b: &Brep,
    f: FaceId,
    from: (EdgeId, f64),
    to: (EdgeId, f64),
    feature: &str,
) -> Result<(Brep, [FaceId; 2])> {
    ctx.poll()?;
    ctx.finish(super::split::split_face_in(ctx, b, f, (from, to), feature))
}

/// [`crate::edit::thicken`], under `ctx`.
pub fn thicken(ctx: &Ctx, s: &Brep, faces: &[FaceId], thickness: f64) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Offsetting, None);
    ctx.finish(super::thicken_in(
        &ctx.clone_without_progress(),
        s,
        faces,
        thickness,
    ))
}

/// [`crate::edit::pull_faces`], under `ctx`.
pub fn pull_faces(
    ctx: &Ctx,
    s: &Brep,
    faces: &[FaceId],
    distance: f64,
    feature: &str,
) -> Result<Brep> {
    ctx.poll()?;
    ctx.enter(Stage::Offsetting, None);
    ctx.finish(super::pull::pull_faces_in(
        &ctx.clone_without_progress(),
        s,
        faces,
        distance,
        feature,
    ))
}

/// [`crate::edit::join_edges`], under `ctx`.
pub fn join_edges(ctx: &Ctx, b: &Brep) -> Result<Brep> {
    ctx.poll()?;
    ctx.finish(merge_edges_either_way(ctx, b.clone()))
}
