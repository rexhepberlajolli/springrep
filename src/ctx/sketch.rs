//! The functions of [`crate::sketch`], with a [`Ctx`] first, each marking its context done when it
//! returns. They poll as they go.

use crate::{
    Result,
    ctx::Ctx,
    sketch::{Outcome, Sketch},
};

/// [`crate::sketch::solve`], under `ctx`.
pub fn solve(ctx: &Ctx, sketch: &Sketch) -> Result<Outcome> {
    ctx.finish(crate::sketch::solve_in(ctx, sketch))
}
