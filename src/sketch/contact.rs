//! Where a spline and another curve touch along the way.

use std::rc::Rc;

use super::{
    laws::{Thing, sign, unit},
    model::Work,
    spline::Spline,
};
use crate::{Result, math::Vec2, numeric::bisect};

/// Where a spline touches another curve, at no point of the sketch: a point of its own, that is on
/// both and moves as it likes.
pub(super) struct Contact {
    pub(super) rule: usize,
    pub(super) p: usize,
    pub(super) spline: Rc<Spline>,
    pub(super) other: Thing,
    /// 1 or -1: whether the two curves go the same way there, or opposite ways.
    pub(super) sense: Option<f64>,
}

impl Contact {
    /// Puts it in `x` where on the spline the least has to change for the two to touch, or with
    /// `less` at the place that many times next best. Tells in which sense they do, if there is such
    /// a place.
    pub(super) fn find(&self, work: &Work, x: &mut [f64], less: usize) -> Result<Option<f64>> {
        let size = self.spline.points.len();
        let once = match &self.other {
            Thing::Bent(other) => 400 + 40 * other.points.len(),
            _ => 100,
        };
        // Enough to tell apart places that are close together.
        let parts = (100 / size).max(8);
        work.spend((parts * size + 200) * once)?;
        let Some(curve) = self.spline.made(x) else {
            return Ok(None);
        };
        let knots = &curve.knots()[curve.degree()..=curve.control_points().len()];
        let ends: Vec<_> = knots.iter().map(|&t| curve.eval(t)).collect();
        // The sine of the angle between them there, how far they are from touching, by the way between
        // them and how far both ends of the span have to turn, where that is and in which sense.
        let look = |t: f64| {
            let span = knots[1..knots.len() - 1].partition_point(|&k| k <= t);
            let both = 2.0 * ends[span].dist(ends[span + 1]);
            let [q, d, _] = curve.eval_ders(t, 1);
            let (q, d) = (Vec2::new(q.x, q.y), Vec2::new(d.x, d.y));
            let (off, way) = self.other.beside(x, q)?;
            let (u, _) = unit(d);
            let sense = self.sense.unwrap_or(sign(u.dot(way)));
            let (cos, sin) = (sense * u.dot(way), u.cross(way));
            // The square of twice the sine of half the angle.
            let swing = match cos > 0.0 {
                true => 2.0 * sin * sin / (1.0 + cos),
                false => 2.0 * (1.0 - cos),
            };
            Some((sin, off * off + both * both * swing, q, sense))
        };
        let part = |span: &[f64], k: usize| span[0] + (span[1] - span[0]) * k as f64 / parts as f64;
        let mut at: Vec<f64> = (knots.windows(2))
            .flat_map(|span| (0..parts).map(|k| part(span, k)))
            .collect();
        at.extend(knots.last());
        let nowhere = (0.0, f64::INFINITY, Vec2::ZERO, 1.0);
        let look = |t: f64| look(t).unwrap_or(nowhere);
        let seen: Vec<_> = at.iter().map(|&t| look(t)).collect();
        // Where they have one direction, and where they are nearest to touching without.
        let mut places = Vec::new();
        for k in 0..at.len() {
            let (low, high) = (k.saturating_sub(1), (k + 1).min(at.len() - 1));
            let (before, here, after) = (seen[low], seen[k], seen[high]);
            if here.1 <= before.1.min(after.1) {
                places.push(here);
            }
            if here.0 * after.0 < 0.0 {
                places.push(look(bisect(&mut |t| look(t).0, at[k], at[high])));
            }
        }
        places.sort_by(|a, b| a.1.total_cmp(&b.1));
        let Some(&(_, _, q, sense)) = places.get(less).filter(|p| p.1 < f64::INFINITY) else {
            return Ok(None);
        };
        (x[2 * self.p], x[2 * self.p + 1]) = (q.x, q.y);
        Ok(Some(sense))
    }
}
