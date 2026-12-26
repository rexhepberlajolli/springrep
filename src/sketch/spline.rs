//! The splines of a sketch: the curve that its points make, and how that follows them.

use std::{cell::RefCell, collections::VecDeque, rc::Rc};

use super::{Curve, LIMIT, laws::point, model::Work};
use crate::{
    Result,
    error::invalid,
    geom::BSpline,
    math::{Vec2, Vec3},
    numeric::{solve_banded, solve_cyclic},
};

/// The farthest a point of a spline goes in a step along either axis, in mm. Nothing ends that far off.
const FAR: f64 = 10.0 * LIMIT;

/// The curve that points at these places make, if they make one.
type Made = (Vec<Vec2>, Option<Rc<BSpline>>);

/// The points a spline is made of, each named once.
#[derive(Clone, Debug)]
pub(super) struct Spline {
    pub(super) points: Vec<usize>,
    pub(super) closed: bool,
    /// Whether it goes through its points, and is not only pulled by them.
    pub(super) fit: bool,
    /// The curves last asked for, with where the points were: many laws ask for the same ones.
    last: RefCell<VecDeque<Made>>,
}

/// Which place on a spline.
#[derive(Clone, Copy, Debug)]
pub(super) enum Spot {
    /// Where one of its own points is, by its place in their list.
    Own(usize),
    /// The nearest to a point of the sketch.
    Foot(usize),
}

/// A place on a spline.
pub(super) struct Place<'a> {
    spline: &'a Spline,
    curve: Rc<BSpline>,
    /// Between which two knots it is, and how much of the way, 0 to 1.
    span: usize,
    way: f64,
    /// Where it is, and how that changes with `way`, to first and second order.
    pub(super) ders: [Vec2; 3],
    /// The point it is the nearest place to, and the way there, where it goes along with that.
    pub(super) foot: Option<(usize, Vec2)>,
    /// Past an end, 1 or -1: whether the spline goes to that end or comes from it.
    pub(super) end: Option<f64>,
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
            last: RefCell::default(),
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

    /// [`Spline::curve`] for the numbers `x`, or none where the points make no curve, or where a step
    /// went so far that no place on it could be found.
    pub(super) fn made(&self, x: &[f64]) -> Option<Rc<BSpline>> {
        let points: Vec<Vec2> = self.points.iter().map(|&p| point(x, p)).collect();
        let mut last = self.last.borrow_mut();
        if let Some(found) = last.iter().find(|made| made.0 == points) {
            return found.1.clone();
        }
        let is_near = |p: &Vec2| p.x.abs().max(p.y.abs()) <= FAR;
        let curve = points
            .iter()
            .all(is_near)
            .then(|| self.curve(|p| point(x, p)));
        let curve = curve.and_then(Result::ok).map(Rc::new);
        // One for where a step starts, and one for where it ends.
        last.truncate(1);
        last.push_front((points, curve.clone()));
        curve
    }

    /// Each point with the next.
    pub(super) fn steps(&self) -> impl Iterator<Item = (usize, usize)> {
        let next = self.points.iter().cycle().skip(1);
        let steps = self.points.len() - usize::from(!self.closed);
        self.points.iter().copied().zip(next.copied()).take(steps)
    }

    /// Its first and last point, where it has ends.
    pub(super) fn ends(&self) -> Option<(usize, usize)> {
        match (self.closed, self.points.first(), self.points.last()) {
            (false, Some(&a), Some(&b)) => Some((a, b)),
            _ => None,
        }
    }

    /// Where it starts, for -1, or stops, for 1.
    pub(super) fn at_end(&self, end: f64) -> Spot {
        Spot::Own(if end < 0.0 { 0 } else { self.points.len() - 1 })
    }

    /// Those of its points that are on it whatever they do.
    pub(super) fn on_it(&self) -> Vec<usize> {
        match self.fit {
            true => self.points.clone(),
            false => self.ends().map_or(Vec::new(), |(a, b)| vec![a, b]),
        }
    }

    /// Where point `p`, which is on it, is on it.
    pub(super) fn spot(&self, p: usize) -> Spot {
        match self.points.iter().position(|&q| q == p) {
            Some(k) if self.on_it().contains(&p) => Spot::Own(k),
            _ => Spot::Foot(p),
        }
    }

    /// The place `spot`, or none where its points make no curve.
    pub(super) fn at(&self, x: &[f64], spot: Spot) -> Option<Place<'_>> {
        match spot {
            Spot::Own(k) => {
                let curve = self.made(x)?;
                let last = curve.control_points().len() - curve.degree() - 1;
                // A control point is on the curve only at an end.
                let (span, way) = match k {
                    0 => (0, 0.0),
                    k if self.fit && k <= last => (k, 0.0),
                    _ => (last, 1.0),
                };
                Some(Place::new(self, curve, span, way))
            }
            Spot::Foot(p) => {
                let mut place = self.nearest(x, point(x, p))?;
                // Where even that stops it goes along with nothing.
                if place.way > -1.0 + 1e-9 && place.way < 2.0 - 1e-9 {
                    place.foot = Some((p, point(x, p) - place.ders[0]));
                }
                Some(place)
            }
        }
    }

    /// How fast it goes where it is slowest, as a part of how fast it would go evenly: nearly nothing
    /// where it has a cusp, and nothing where it folds back.
    pub(super) fn slowest(&self, work: &Work, x: &[f64]) -> Result<f64> {
        work.spend(1000 * self.points.len())?;
        let Some(curve) = self.made(x) else {
            return Ok(0.0);
        };
        let spans = curve.control_points().len() - curve.degree();
        let places = (0..spans).flat_map(|span| [0.0, 0.25, 0.5, 0.75].map(|way| (span, way)));
        let places = places.chain([(spans - 1, 1.0)]);
        let speeds: Vec<Vec2> = places
            .map(|(span, way)| Place::new(self, curve.clone(), span, way))
            .map(|place| place.ders[1] / place.chord())
            .collect();
        let back = speeds.windows(2).any(|two| two[0].dot(two[1]) <= 0.0);
        let slowest = speeds
            .iter()
            .map(|v| v.norm())
            .fold(f64::INFINITY, f64::min);
        Ok(if back { 0.0 } else { slowest })
    }

    /// The place nearest to `q`. When that is an end the spline goes on past it, as long as the span
    /// there again, and it is looked for on that: so nothing changes at once at an end.
    pub(super) fn nearest(&self, x: &[f64], q: Vec2) -> Option<Place<'_>> {
        let curve = self.made(x)?;
        let (a, b) = curve.domain();
        let q = Vec3::new(q.x, q.y, 0.0);
        let last = curve.control_points().len() - curve.degree() - 1;
        let knots = &curve.knots()[curve.degree()..];
        let mut t = curve.nearest(q, None, a, b);
        let mut end = None;
        if !self.closed && (t <= a || t >= b) {
            let (out, range) = match t <= a {
                true => (-1.0, (a + a - knots[1], a)),
                false => (1.0, (b, b + b - knots[last])),
            };
            t = curve.nearest(q, None, range.0, range.1);
            end = (t < a || t > b).then_some(out);
        }
        let span = knots[1..=last].partition_point(|&k| k <= t);
        let way = (t - knots[span]) / (knots[span + 1] - knots[span]);
        let mut place = Place::new(self, curve, span, way);
        place.end = end;
        Some(place)
    }
}

impl<'a> Place<'a> {
    fn new(spline: &'a Spline, curve: Rc<BSpline>, span: usize, way: f64) -> Place<'a> {
        let knots = &curve.knots()[curve.degree()..];
        let length = knots[span + 1] - knots[span];
        let ders = curve.eval_ders(knots[span] + length * way, 2);
        let flat = |d: Vec3, times: f64| Vec2::new(d.x, d.y) * times;
        Place {
            ders: [
                flat(ders[0], 1.0),
                flat(ders[1], length),
                flat(ders[2], length * length),
            ],
            spline,
            curve,
            span,
            way,
            foot: None,
            end: None,
        }
    }

    /// How far it is from the knot before it to the one after.
    pub(super) fn chord(&self) -> f64 {
        let knots = &self.curve.knots()[self.curve.degree() + self.span..];
        self.curve.eval(knots[0]).dist(self.curve.eval(knots[1]))
    }

    /// Tells `pull` how fast something grows with each point, which grows as `with` says with where
    /// this place is and with the two derivatives there.
    pub(super) fn pull(&self, x: &[f64], with: [Vec2; 3], pull: &mut impl FnMut(usize, Vec2)) {
        let [mut value, mut first, second] = with;
        if let Some((p, off)) = self.foot {
            // The way to the point stays square to the curve.
            let [_, d1, d2] = self.ders;
            let rate = value.dot(d1) + first.dot(d2);
            let along = rate / (d1.dot(d1) - off.dot(d2)).max(0.1 * d1.dot(d1));
            if along.is_finite() {
                pull(p, d1 * along);
                value = value - d1 * along;
                first = first + off * along;
            }
        }
        let with = [value, first, second];
        match self.spline.fit {
            true => self.pull_through(x, with, pull),
            false => self.pull_control(with, pull),
        }
    }

    fn pull_control(&self, with: [Vec2; 3], pull: &mut impl FnMut(usize, Vec2)) {
        let (degree, points) = (self.curve.degree(), &self.spline.points);
        let t = self.curve.knots()[degree + self.span] + self.way;
        let basis = self.curve.basis_ders(degree + self.span, t, 2);
        let mut on = vec![Vec2::ZERO; points.len()];
        for (row, with) in basis.iter().zip(with) {
            for (k, times) in row[..=degree].iter().enumerate() {
                let on = &mut on[(self.span + k) % points.len()];
                *on = *on + with * *times;
            }
        }
        points.iter().zip(on).for_each(|(&p, g)| pull(p, g));
    }

    /// Between two points the curve is the cubic with its slopes at both, and those solve the
    /// equations that say that its bend is one on both sides of each point. So how anything follows
    /// the points comes from solving the same equations once, for what follows the slopes.
    fn pull_through(&self, x: &[f64], with: [Vec2; 3], pull: &mut impl FnMut(usize, Vec2)) {
        let points = &self.spline.points;
        let n = points.len();
        let ways: Vec<Vec2> = (self.spline.steps())
            .map(|(p, q)| point(x, q) - point(x, p))
            .collect();
        let steps = ways.len();
        let far: Vec<f64> = ways.iter().map(|d| d.norm()).collect();
        let way: Vec<Vec2> = ways.iter().zip(&far).map(|(&d, &h)| d / h).collect();
        let knots = &self.curve.knots()[self.curve.degree()..];
        let slope: Vec<Vec2> = (knots[..n].iter())
            .map(|&t| self.curve.eval_ders(t, 1)[1])
            .map(|d| Vec2::new(d.x, d.y))
            .collect();

        // By the two points and the two slopes about the place.
        let (s, k, next) = (self.way, self.span, (self.span + 1) % n);
        let rows = [
            [
                1.0 - s * s * (3.0 - 2.0 * s),
                s * (1.0 - s) * (1.0 - s),
                s * s * (3.0 - 2.0 * s),
                s * s * (s - 1.0),
            ],
            [
                6.0 * s * (s - 1.0),
                (1.0 - s) * (1.0 - 3.0 * s),
                6.0 * s * (1.0 - s),
                s * (3.0 * s - 2.0),
            ],
            [12.0 * s - 6.0, 6.0 * s - 4.0, 6.0 - 12.0 * s, 6.0 * s - 2.0],
        ];
        let by = |c: usize| (0..3).fold(Vec2::ZERO, |sum, d| sum + with[d] * rows[d][c]);
        let mut on_point = vec![Vec2::ZERO; n];
        let mut on_slope = vec![Vec2::ZERO; n];
        let mut on_way = vec![Vec2::ZERO; steps];
        let mut on_far = vec![0.0; steps];
        on_point[k] = by(0);
        on_point[next] = by(2);
        on_slope[k] = by(1) * far[k];
        on_slope[next] = by(3) * far[k];
        on_far[k] = by(1).dot(slope[k]) + by(3).dot(slope[next]);

        // The slopes, each by those beside it.
        let close: Vec<f64> = far.iter().map(|h| 1.0 / h).collect();
        let inside = if self.spline.closed { 0..n } else { 1..n - 1 };
        let row = |k: usize| {
            let (a, b) = (close[(k + steps - 1) % steps], close[k]);
            let mut row = vec![a, 2.0 * (a + b), b];
            if self.spline.closed {
                return ((k + n - 1) % n, row);
            }
            row.truncate(if k + 2 == n { 2 } else { 3 });
            if k == 1 {
                row.remove(0);
            }
            (k.max(2) - 2, row)
        };
        let table = inside.clone().map(row).collect();
        let wanted = on_slope[inside.clone()].iter().flat_map(|g| [g.x, g.y]);
        let solved = match self.spline.closed {
            true => solve_cyclic(table, wanted.collect(), 2),
            false => solve_banded(table, wanted.collect(), 2),
        };
        let mut through = vec![Vec2::ZERO; n];
        for (k, g) in inside.zip(solved.unwrap_or_default().chunks(2)) {
            through[k] = Vec2::new(g[0], g[1]);
        }
        for k in 0..steps {
            let (a, b) = (k, (k + 1) % n);
            let half = slope[a] + slope[b] - way[k] * 3.0;
            let grows = through[a].dot(half + slope[a]) + through[b].dot(half + slope[b]);
            on_far[k] += grows * close[k] * close[k];
            on_way[k] = on_way[k] + (through[a] + through[b]) * (3.0 * close[k]);
        }

        // At an end it is the slope of the cubic through the four points there.
        if !self.spline.closed {
            on_slope[0] = on_slope[0] - through[1] * close[0];
            on_slope[n - 1] = on_slope[n - 1] - through[n - 2] * close[steps - 1];
            for (end, back) in [(0, false), (n - 1, true)] {
                let g = on_slope[end];
                let step = |k: usize| if back { steps - 1 - k } else { k };
                on_way[step(0)] = on_way[step(0)] + g;
                if steps < 2 {
                    continue;
                }
                let (k0, k1) = (step(0), step(1));
                let (h0, h1) = (far[k0], far[k1]);
                let both = h0 + h1;
                let bent = g.dot(way[k1] - way[k0]);
                let part = h0 / both;
                // How often the first bend counts, and the second, which there is of four points.
                let (mut once, mut more) = (1.0, 0.0);
                if steps > 2 {
                    let k2 = step(2);
                    let h2 = far[k2];
                    let all = both + h2;
                    once += both / all;
                    more = h0 * both / (all * (h1 + h2));
                    let next = g.dot(way[k2] - way[k1]) * more;
                    let less = 1.0 / all + 1.0 / (h1 + h2);
                    let grows = h2 / (all * all);
                    on_far[k0] += next * (1.0 / h0 + 1.0 / both - 1.0 / all) - bent * part * grows;
                    on_far[k1] += next * (1.0 / both - less) - bent * part * grows;
                    on_far[k2] += bent * part * both / (all * all) - next * less;
                    on_way[k2] = on_way[k2] + g * more;
                }
                on_far[k0] -= bent * once * h1 / (both * both);
                on_far[k1] += bent * once * h0 / (both * both);
                on_way[k0] = on_way[k0] + g * (part * once);
                on_way[k1] = on_way[k1] - g * (part * once + more);
            }
        }

        for (k, &u) in way.iter().enumerate() {
            let g = u * on_far[k] + (on_way[k] - u * u.dot(on_way[k])) * close[k];
            on_point[k] = on_point[k] - g;
            on_point[(k + 1) % n] = on_point[(k + 1) % n] + g;
        }
        points.iter().zip(on_point).for_each(|(&p, g)| pull(p, g));
    }
}
