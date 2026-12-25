//! The functions of [`crate::sketch`], with a [`Ctx`] first, each marking its context done when it
//! returns. They poll as they go.

use crate::{
    Result,
    ctx::Ctx,
    sketch::{Outcome, Pull, Sketch},
};

/// [`crate::sketch::solve`], under `ctx`.
pub fn solve(ctx: &Ctx, sketch: &Sketch) -> Result<Outcome> {
    ctx.finish(crate::sketch::solve_in(ctx, sketch))
}

/// [`crate::sketch::drag`], under `ctx`.
pub fn drag(ctx: &Ctx, sketch: &Sketch, pull: &Pull) -> Result<Sketch> {
    ctx.finish(crate::sketch::drag_in(ctx, sketch, pull))
}
