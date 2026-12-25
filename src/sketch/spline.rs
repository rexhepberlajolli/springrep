//! The splines of a sketch: the curve that its points make.

use super::Curve;
use crate::{
    Result,
    error::invalid,
    geom::BSpline,
    math::{Vec2, Vec3},
};

/// The points a spline is made of, each named once.
#[derive(Clone, Debug)]
pub(super) struct Spline {
    pub(super) points: Vec<usize>,
    pub(super) closed: bool,
    /// Whether it goes through its points, and is not only pulled by them.
    pub(super) fit: bool,
}

impl Spline {
    /// The spline that `curve` is, if it is one. Refuses one of too few points, or twice of one.
    pub(super) fn of(curve: &Curve) -> Result<Option<Spline>> {
        let (points, fit) = match curve {
            Curve::Fit { through } => (through, true),
            Curve::Control { points } => (points, false),
            _ => return Ok(None),
        };
        let closed = points.len() > 1 && points.first() == points.last();
        let points = points[..points.len() - usize::from(closed)].to_vec();
        if points.len() < if closed { 3 } else { 2 } {
            return invalid("a spline needs two points, and three to be closed");
        }
        let mut each = points.clone();
        each.sort_unstable();
        if each.windows(2).any(|w| w[0] == w[1]) {
            return invalid("a spline names a point twice that is not both its first and its last");
        }
        Ok(Some(Spline {
            points,
            closed,
            fit,
        }))
    }

    /// The curve, with its points `at` these places. There is no other definition of it.
    pub(super) fn curve(&self, at: impl Fn(usize) -> Vec2) -> Result<BSpline> {
        let place = |&p: &usize| Vec3::new(at(p).x, at(p).y, 0.0);
        let points: Vec<Vec3> = self.points.iter().map(place).collect();
        let degree = (points.len() - 1).min(3);
        match (self.fit, self.closed) {
            (true, false) => BSpline::interpolate_bessel(&points),
            (true, true) => BSpline::interpolate_periodic(&points),
            (false, false) => BSpline::clamped_uniform(degree, &points),
            (false, true) => BSpline::periodic_uniform(degree, &points),
        }
    }

    /// Each point with the next.
    pub(super) fn steps(&self) -> impl Iterator<Item = (usize, usize)> {
        let next = self.points.iter().cycle().skip(1);
        let steps = self.points.len() - usize::from(!self.closed);
        self.points.iter().copied().zip(next.copied()).take(steps)
    }
}
