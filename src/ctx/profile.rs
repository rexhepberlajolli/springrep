//! The functions of [`crate::profile`], with a [`Ctx`] first, each marking its context done when it
//! returns. They poll as they go.

use crate::{
    Result,
    ctx::Ctx,
    profile::{Areas, NamedSegment},
};

/// [`crate::profile::areas`], under `ctx`.
pub fn areas(ctx: &Ctx, curves: &[NamedSegment]) -> Result<Areas> {
    ctx.finish(crate::profile::areas_in(ctx, curves))
}
