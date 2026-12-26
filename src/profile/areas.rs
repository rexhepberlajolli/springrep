//! The closed areas that loose curves in a plane bound. The curves are cut where they cross, touch
//! or run onto each other, what is left forms a planar graph, and its faces are the areas.
//!
//! Lines, arcs and circles meet in closed form, as a region's do. A spline meets another curve, or
//! itself, in the stretches that subdivision cannot prove apart ([`near_stretches`]); along each of
//! these the gap between the two, signed by the side it is to, gives the crossings and touches. Two
//! curves that stay within the tolerance of each other for longer than [`tol::RESOLVED`] run along
//! each other and are cut at both ends of that run; closer together they meet at one point. Pieces
//! of two curves that coincide become one edge that carries both. Round each vertex the edges are
//! ordered by the direction they leave in, and tangent ones by the side they leave each other to, so
//! that each edge knows the area on either side of it. One with the same area on both sides, as a
//! dangling end or a line to an island, bounds nothing.

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{PI, TAU};

use super::{
    NamedSegment, Names, Profile, ProfileLoop, Segment,
    crossing::{segment_box, some_pairs_of_meeting_boxes},
    region::{Geom, carrier_crossings},
    touch,
};
use crate::{
    Error, Result,
    ctx::Ctx,
    error::invalid,
    geom::{
        Curve,
        spline_crossing::{NearRanges, SPLIT, Spline, box_of, near_stretches, turn_about},
    },
    hash::HashMap,
    math::{Aabb, Frame, Point3, Vec2},
    numeric::{bisect, roots},
    tol,
};

/// A side of a curve, seen along its own direction.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Side {
    Left,
    Right,
}

/// The curves a segment is a piece of, each with the side of it the area lies on.
pub type Sides = BTreeSet<(String, Side)>;

/// One of the smallest closed areas between some curves.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct Area {
    /// The area's outline, counter-clockwise, and its holes, clockwise. A segment is as long as
    /// one curve bounds the area, whatever meets that curve on the other side, and has the names
    /// of every curve it is a piece of.
    pub profile: Profile,
    /// For each segment of each loop of the profile, the curves it is a piece of with the side of
    /// each that the area lies on.
    pub sides: Vec<Vec<Sides>>,
}

/// The smallest closed areas between some curves, and how they lie beside each other.
#[derive(Clone, Debug, PartialEq)]
pub struct Areas {
    areas: Vec<Area>,
    graph: Graph,
}

/// How much work one call does at most: about one for each two lines tested against each other, so
/// that input made to be slow is refused, by the same input everywhere, and not after a time.
const MOST_WORK: u64 = 4_000_000;

/// The smallest closed areas that `curves` bound, in any order and direction: lines, arcs, circles
/// and non-rational splines, which may cross, touch, overlap, share ends and end anywhere. Two ends
/// within [`tol::LINEAR`] of each other are one point. An area inside another is an area itself and
/// a hole of the other. What bounds nothing is left out, so there may be no area at all.
///
/// The areas come in the order of the first curve round each. Input that needs more than a fixed
/// amount of work is [`Error::Unsupported`].
pub fn areas(curves: &[NamedSegment]) -> Result<Areas> {
    areas_in(&Ctx::NONE, curves)
}

/// [`areas`], polling `ctx` as it goes.
pub(crate) fn areas_in(ctx: &Ctx, curves: &[NamedSegment]) -> Result<Areas> {
    let work = Work {
        ctx,
        left: Cell::new(MOST_WORK),
    };
    let graph = Graph::of(&work, curves)?;
    let mut areas = Vec::with_capacity(graph.round.len());
    for face in 0..graph.round.len() {
        ctx.poll()?;
        areas.extend(graph.outlines(&BTreeSet::from([face]))?);
    }
    Ok(Areas { areas, graph })
}

impl Areas {
    /// The areas, each apart from the others.
    pub fn all(&self) -> &[Area] {
        &self.areas
    }

    /// The areas numbered `chosen` in [`Areas::all`] joined: what they share between them is gone,
    /// and those not connected along an edge, but at most at a point, are apart from each other.
    pub fn joined(&self, chosen: &[usize]) -> Result<Vec<Area>> {
        if let Some(k) = chosen.iter().find(|&&k| k >= self.areas.len()) {
            return invalid(format!("area {k} of {}", self.areas.len()));
        }
        self.graph.outlines(&chosen.iter().copied().collect())
    }

    /// The areas numbered `chosen` in the groups that [`Areas::joined`] joins, each in order, the
    /// one with the least number first.
    pub fn groups(&self, chosen: &[usize]) -> Result<Vec<Vec<usize>>> {
        if let Some(k) = chosen.iter().find(|&&k| k >= self.areas.len()) {
            return invalid(format!("area {k} of {}", self.areas.len()));
        }
        let mut chosen = chosen.to_vec();
        chosen.sort_unstable();
        chosen.dedup();
        let mut groups = self.graph.groups(&chosen);
        let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for (k, &area) in chosen.iter().enumerate() {
            out.entry(groups.of(k)).or_default().push(area);
        }
        Ok(out.into_values().collect())
    }

    /// The areas there would be without the curves of these names, each by the numbers in
    /// [`Areas::all`] of those that it is made of. What would not be closed then is left out.
    pub fn without(&self, names: &BTreeSet<&str>) -> Vec<Vec<usize>> {
        let goes = |curve: usize| {
            let mut own = self.graph.curves[curve].names.iter();
            own.all(|name| names.contains(name.as_str()))
        };
        let outside = self.areas.len();
        let mut groups = Groups::new(outside + 1);
        for (k, edge) in self.graph.edges.iter().enumerate() {
            if edge.sources.iter().all(|source| goes(source.curve)) {
                let [left, right] = [2 * k, 2 * k + 1].map(|half| self.graph.left[half]);
                groups.join(left.unwrap_or(outside), right.unwrap_or(outside));
            }
        }
        let open = groups.of(outside);
        let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for area in 0..outside {
            out.entry(groups.of(area)).or_default().push(area);
        }
        out.remove(&open);
        out.into_values().collect()
    }
}

/// The work a call has left.
struct Work<'a> {
    ctx: &'a Ctx,
    left: Cell<u64>,
}

impl Work<'_> {
    fn spend(&self, amount: usize) -> Result<()> {
        self.ctx.spend(amount as u64)?;
        match self.left.get().checked_sub(amount as u64) {
            Some(left) => {
                self.left.set(left);
                Ok(())
            }
            None => Err(too_much()),
        }
    }
}

fn too_much() -> Error {
    Error::Unsupported("the areas between so many curves, or curves so near each other".into())
}

fn unclear(p: Vec2) -> Error {
    Error::Numerical(format!(
        "the curves near ({:.6}, {:.6}) lie too close to tell the areas between them apart",
        p.x, p.y
    ))
}

/// A curve by the fraction along it, in its own direction. A closed one goes on past 1.
#[derive(Clone, Debug)]
struct Strand {
    segment: Segment,
    curve: Curve,
    range: (f64, f64),
    forward: bool,
    /// The line, arc or circle it is, which meets others in closed form.
    geom: Option<Geom>,
    /// Where a whole curve is cut whatever it meets ([`Strand::cut_at_stops`]).
    stops: Vec<f64>,
}

impl Strand {
    fn new(segment: Segment) -> Strand {
        let placed = segment.place(&Frame::WORLD);
        Strand {
            stops: Vec::new(),
            curve: placed.curve,
            range: placed.range,
            forward: placed.forward,
            geom: Geom::of(&segment),
            segment,
        }
    }

    fn param(&self, s: f64) -> f64 {
        let (a, b) = self.range;
        if self.forward {
            a + (b - a) * s
        } else {
            b - (b - a) * s
        }
    }

    fn at(&self, s: f64) -> Vec2 {
        let p = self.curve.eval(self.param(s));
        Vec2::new(p.x, p.y)
    }

    /// The direction of travel at `s`, by the chord a little further where the curve stops there.
    fn way(&self, s: f64) -> Vec2 {
        let d = self.curve.d1(self.param(s)).1;
        let d = Vec2::new(d.x, d.y) * if self.forward { 1.0 } else { -1.0 };
        if d.norm() * (self.range.1 - self.range.0) > tol::LINEAR {
            return d;
        }
        let near = |s: f64| if self.closed() { s } else { s.clamp(0.0, 1.0) };
        self.at(near(s + 1e-3)) - self.at(near(s - 1e-3))
    }

    /// [`Strand::way`] at `s` on the stretch from `from` to `to`, at each end of which it may turn a
    /// corner: from a hair inside.
    fn way_on(&self, s: f64, (from, to): (f64, f64)) -> Vec2 {
        let hair = 1e-9 * (to - from);
        self.way(s.max(from + hair).min(to - hair))
    }

    fn closed(&self) -> bool {
        self.segment.is_closed()
    }

    /// The place between `s0` and `s1` nearest `p`.
    fn nearest(&self, p: Vec2, (s0, s1): (f64, f64)) -> f64 {
        let (t0, t1) = (self.param(s0), self.param(s1));
        let (lo, hi) = (t0.min(t1), t0.max(t1));
        let p = Point3::new(p.x, p.y, 0.0);
        let mut t = self.curve.project(p, lo, hi);
        if self.geom.is_none() {
            t = self.settled(p, t, (lo, hi));
        }
        let (a, b) = self.range;
        let s = if self.forward { t - a } else { b - t } / (b - a);
        s.clamp(s0, s1)
    }

    /// [`Strand::nearest`] all along the curve, of the nearest in each of several parts: past a
    /// sharp bend a few samples can take one side of it for the other.
    fn nearest_of_all(&self, p: Vec2, (s0, s1): (f64, f64)) -> f64 {
        let parts = if self.geom.is_some() { 1 } else { 8 };
        let at = |k: i32| s0 + (s1 - s0) * f64::from(k) / f64::from(parts);
        let near = (0..parts).map(|k| self.nearest(p, (at(k), at(k + 1))));
        let near = near.min_by(|&s, &t| self.at(s).dist(p).total_cmp(&self.at(t).dist(p)));
        near.unwrap_or(s0)
    }

    /// The parameter nearest `p` about `t`, which is nearest by [`Curve::project`]. Where a spline
    /// all but stops, the steps that takes do not settle, and it is no more than the best sample.
    fn settled(&self, p: Point3, t: f64, (lo, hi): (f64, f64)) -> f64 {
        // Below 0 where the nearest point is further on.
        let past = |t: f64| {
            let (q, d) = self.curve.d1(t);
            (q - p).dot(d)
        };
        let (q, d) = self.curve.d1(t);
        let far = q.dist(p);
        let square = past(t).abs() <= 1e-6 * far * d.norm() && d.norm() * (hi - lo) > tol::LINEAR;
        if far <= 1e-3 * tol::LINEAR || square {
            return t;
        }
        let step = 0.125 * (hi - lo);
        let mut best = (far, t);
        for (mut from, mut to) in [(t, (t + step).min(hi)), ((t - step).max(lo), t)] {
            for _ in 0..60 {
                let mid = 0.5 * (from + to);
                if past(mid) < 0.0 {
                    from = mid;
                } else {
                    to = mid;
                }
            }
            let t = 0.5 * (from + to);
            let far = self.curve.eval(t).dist(p);
            if far < best.0 {
                best = (far, t);
            }
        }
        best.1
    }

    /// Whether the way from `s0` to `s1` stays about `p`, so that both are one place at `p`.
    fn stays(&self, (s0, s1): (f64, f64), p: Vec2) -> bool {
        (0..=4).all(|k| self.at(s0 + (s1 - s0) * f64::from(k) / 4.0).dist(p) <= 4.0 * tol::LINEAR)
    }

    /// The curve with the places noted where, as a spline, it stops or nearly does, or has a
    /// corner, between its ends: it may run back along itself from there.
    fn cut_at_stops(mut self) -> Strand {
        let Segment::Spline { curve, reversed } = &self.segment else {
            return self;
        };
        let (lo, hi) = curve.domain();
        let mut knots = vec![lo];
        knots.extend(curve.breakpoints(lo, hi));
        knots.push(hi);
        let speed = |t: f64| curve.eval_ders(t, 1)[1].norm();
        let steps = curve.control_points().windows(2);
        let slow = 0.05 * steps.map(|w| w[0].dist(w[1])).fold(0.0, f64::max) / (hi - lo);
        let mut out: Vec<f64> = Vec::new();
        for w in knots.windows(2) {
            // From a hair inside, for the span on this side of a knot.
            let hair = 1e-9 * (w[1] - w[0]);
            let (from, to) = (w[0] + hair, w[1] - hair);
            let second = |t: f64| curve.eval_ders(t, 2)[2];
            let third = (second(to) - second(from)) / (to - from);
            // Half the slope of the speed's square, a cubic, last: between the roots of each one's
            // slope, before it, it has one root at most.
            let slopes: [&dyn Fn(f64) -> f64; 3] = [
                &|t| second(t).dot(third),
                &|t| second(t).dot(second(t)) + curve.eval_ders(t, 1)[1].dot(third),
                &|t| curve.eval_ders(t, 1)[1].dot(second(t)),
            ];
            let mut between = vec![from, to];
            for f in slopes {
                let mut f = |t: f64| f(t);
                let found = between.windows(2);
                let found: Vec<f64> = found.flat_map(|w| roots(&mut f, w[0], w[1], 1)).collect();
                between = vec![from];
                between.extend(found);
                between.push(to);
            }
            out.extend(
                between
                    .into_iter()
                    .filter(|&t| t > from && t < to && speed(t) <= slow),
            );
        }
        for (k, &t) in knots.iter().enumerate() {
            let up_to = |k: &dyn Fn(f64) -> bool| curve.knots().partition_point(|&x| k(x));
            let repeated = up_to(&|x| x <= t) - up_to(&|x| x < t) >= curve.degree();
            let inner = k > 0 && k + 1 < knots.len() || (k == 0 && self.closed());
            if inner && (repeated || speed(t) <= slow) {
                out.push(t);
            }
        }
        let mut out: Vec<f64> = (out.into_iter())
            .map(|t| (t - lo) / (hi - lo))
            .map(|s| if *reversed && s > 0.0 { 1.0 - s } else { s })
            .collect();
        out.sort_by(f64::total_cmp);
        out.dedup_by(|x, y| (*x - *y).abs() <= 1e-9);
        self.stops = out;
        self
    }

    /// How much [`Work`] a search along it is for each time.
    fn cost(&self) -> usize {
        match &self.segment {
            Segment::Spline { curve, .. } => 8 + curve.control_points().len() / 4,
            _ => 1,
        }
    }

    /// The area between the curve and its chord, positive when it runs counter-clockwise round it.
    fn bulge(&self) -> f64 {
        match self.geom {
            Some(Geom::Line { .. }) => 0.0,
            Some(Geom::Arc { r, sweep, .. }) => {
                // The sweep less its sine, by its series where the two are close.
                let x = sweep * sweep;
                let rest = if x < 1e-2 {
                    sweep * x / 6.0 * (1.0 - x / 20.0 * (1.0 - x / 42.0 * (1.0 - x / 72.0)))
                } else {
                    sweep - sweep.sin()
                };
                0.5 * r * r * rest
            }
            None => {
                // Of degree 5 at most on each span, which three Gauss points integrate exactly.
                let from = self.curve.eval(self.range.0);
                let mut ends = vec![self.range.0];
                ends.extend(self.curve.breakpoints(self.range.0, self.range.1));
                ends.push(self.range.1);
                let twice: f64 = ends
                    .windows(2)
                    .map(|w| {
                        let (m, h) = (0.5 * (w[0] + w[1]), 0.5 * (w[1] - w[0]));
                        let x = 0.6f64.sqrt();
                        [(-x, 5.0 / 9.0), (0.0, 8.0 / 9.0), (x, 5.0 / 9.0)]
                            .iter()
                            .map(|&(x, weight)| {
                                let (p, d) = self.curve.d1(m + h * x);
                                weight * h * (p - from).cross(d).z
                            })
                            .sum::<f64>()
                    })
                    .sum();
                0.5 * if self.forward { twice } else { -twice }
            }
        }
    }

    /// How far round `p` the curve turns, seen from there.
    fn turn(&self, ctx: &Ctx, p: Vec2) -> Result<f64> {
        match &self.geom {
            Some(g) => Ok(g.winding(p)),
            None => turn_about(ctx, &Spline::of(&self.segment), p),
        }
    }
}

/// `segment` as areas are bounded by it: checked, a whole turn as a circle, and `None` where it is
/// too short to bound anything.
fn read(named: &NamedSegment) -> Result<Option<Segment>> {
    let segment = &named.segment;
    let finite = match segment {
        Segment::Line { a, b } => [a.x, a.y, b.x, b.y].iter().all(|x| x.is_finite()),
        Segment::Arc {
            center,
            radius,
            start,
            sweep,
        } => [center.x, center.y, *radius, *start, *sweep]
            .iter()
            .all(|x| x.is_finite()),
        Segment::Circle { center, radius, .. } => {
            [center.x, center.y, *radius].iter().all(|x| x.is_finite())
        }
        Segment::Spline { curve, .. } => {
            curve.control_points().iter().all(|p| p.is_finite())
                && curve.knots().iter().all(|k| k.is_finite())
        }
        _ => {
            return Err(Error::Unsupported(format!(
                "areas bounded by {}, which is no line, arc, circle or non-rational spline",
                named.label()
            )));
        }
    };
    if !finite {
        return invalid(format!("curve {} is not finite", named.label()));
    }
    let short = match segment {
        Segment::Line { a, b } => a.dist(*b) <= tol::LINEAR,
        Segment::Arc { radius, .. } | Segment::Circle { radius, .. } if *radius < 0.0 => {
            return invalid(format!("curve {} has a radius below 0", named.label()));
        }
        Segment::Arc { radius, sweep, .. } => {
            *radius <= tol::LINEAR || radius * sweep.abs() <= tol::LINEAR
        }
        Segment::Circle { radius, .. } => *radius <= tol::LINEAR,
        _ => segment_box(segment).diagonal() <= tol::LINEAR,
    };
    Ok((!short).then(|| match *segment {
        Segment::Arc {
            center,
            radius,
            sweep,
            ..
        } if sweep.abs() >= TAU - tol::ANGULAR
            || (sweep.abs() > PI && segment.start().dist(segment.end()) <= tol::LINEAR) =>
        {
            Segment::Circle {
                center,
                radius,
                ccw: sweep > 0.0,
            }
        }
        _ => segment.clone(),
    }))
}

/// The fraction `s` along a closed curve within its first turn, and at its very start where it is
/// only a rounding before or after.
fn first_turn(s: f64) -> f64 {
    let s = s - s.floor();
    if s.min(1.0 - s) <= 1e-12 { 0.0 } else { s }
}

/// The piece of `segment` from fraction `s0` to `s1`, which is past 1 where a closed one is
/// followed over its seam.
fn piece(segment: &Segment, (s0, s1): (f64, f64)) -> Result<Segment> {
    let (cuts, which) = if segment.is_closed() {
        let whole = s1 - s0 >= 1.0 - 1e-12;
        let (s0, end) = (first_turn(s0), first_turn(s1));
        if whole {
            (vec![s0], 0)
        } else if end > s0 {
            (vec![s0, end], 0)
        } else {
            (vec![end, s0], 1)
        }
    } else {
        let inside = |s: f64| s > 0.0 && s < 1.0;
        let cuts = [s0, s1].into_iter().filter(|&s| inside(s)).collect();
        (cuts, usize::from(inside(s0)))
    };
    touch::pieces(segment, &cuts)
        .and_then(|pieces| pieces.into_iter().nth(which))
        .ok_or_else(|| Error::Unsupported("a spline that could not be cut".into()))
}

/// `segment` with its ends moved, from within the tolerance, to exactly `from` and `to`. An arc
/// keeps its circle, so that pieces of one circle stay on one.
fn snapped(segment: Segment, from: Vec2, to: Vec2) -> Segment {
    match segment {
        Segment::Line { .. } => Segment::Line { a: from, b: to },
        Segment::Spline { curve, reversed } => {
            let (first, last) = if reversed { (to, from) } else { (from, to) };
            let mut points = curve.control_points().to_vec();
            let n = points.len();
            points[0] = Point3::new(first.x, first.y, 0.0);
            points[n - 1] = Point3::new(last.x, last.y, 0.0);
            let moved = crate::geom::BSpline::new(curve.degree(), curve.knots().to_vec(), points);
            Segment::Spline {
                curve: moved.unwrap_or(curve),
                reversed,
            }
        }
        other => other,
    }
}

/// A part of a curve as a spline to search, with the fractions along the curve it is from and to.
struct Part {
    spline: Spline,
    bounds: Aabb,
    from: f64,
    to: f64,
}

impl Part {
    /// `strand` in parts between the places where it stops or has a corner, from which it may run
    /// back along itself. A closed curve with none is taken over one turn from where no design
    /// puts a crossing.
    fn all(strand: &Strand) -> Vec<Part> {
        let mut ends = strand.stops.clone();
        if !strand.closed() {
            ends.insert(0, 0.0);
            ends.push(1.0);
        } else if let Some(&first) = ends.first() {
            ends.push(first + 1.0);
        } else {
            // [`Spline::of`] starts a circle at one place whichever way it runs.
            let first = match strand.segment {
                Segment::Circle { ccw: false, .. } => 1.0 - SPLIT,
                _ => SPLIT,
            };
            ends = vec![first, first + 1.0];
        }
        let whole = Spline::of(&strand.segment);
        let part = |w: &[f64]| {
            let (from, to) = (w[0], w[1]);
            let mut domain = whole.domain;
            if let Segment::Spline { curve, reversed } = &strand.segment {
                let (lo, hi) = curve.domain();
                // Against its parameter it runs over the parameters below 0, a closed one over the
                // two turns that end where it starts.
                let start = match (reversed, strand.closed()) {
                    (false, _) => lo,
                    (true, false) => -hi,
                    (true, true) => lo - 2.0 * hi,
                };
                let at = |s: f64| start + (hi - lo) * s;
                domain = (at(from), if to == 1.0 { at(0.0) + hi - lo } else { at(to) });
            }
            let spline = whole.over(domain);
            let bounds = box_of(
                spline
                    .homogeneous
                    .iter()
                    .map(|h| Vec2::new(h[0] / h[3], h[1] / h[3])),
            );
            Part {
                spline,
                bounds,
                from,
                to,
            }
        };
        ends.windows(2).map(part).collect()
    }

    /// The fraction along the curve of the spline's parameter `t`.
    fn fraction(&self, segment: &Segment, t: f64) -> f64 {
        let (t0, t1) = self.spline.domain;
        let along = match segment {
            Segment::Arc { sweep, .. } => turned(sweep.abs(), t - t0, t1 - t0),
            Segment::Circle { .. } => turned(TAU, t - t0, t1 - t0),
            _ => (t - t0) / (t1 - t0),
        };
        self.from + (self.to - self.from) * along
    }
}

/// How much of `turn` is behind at `t`, where it is a rational quadratic, which turns a little
/// unevenly, over each unit up to `pieces`.
fn turned(turn: f64, t: f64, pieces: f64) -> f64 {
    let k = t.floor().clamp(0.0, pieces - 1.0);
    let u = t - k;
    let half = 0.5 * turn / pieces;
    let x = half.cos() * ((1.0 - u) * (1.0 - u) + u * u) + 2.0 * u * (1.0 - u);
    let y = half.sin() * (2.0 * u - 1.0);
    (k + 0.5 + 0.5 * y.atan2(x) / half) / pieces
}

/// A place along one curve against another: the fractions along the two, the distance between them
/// there, and to which side of the second the first lies, as a distance below 0 on its right.
#[derive(Clone, Copy)]
struct Gap {
    s: f64,
    t: f64,
    far: f64,
    side: f64,
    /// The second's direction there.
    along: Vec2,
}

/// The part of two curves in which they are near each other.
struct Beside<'a> {
    work: &'a Work<'a>,
    a: &'a Strand,
    b: &'a Strand,
    /// Where on `b` the stretches near each place on `a` are, each from its place on.
    on: Vec<(f64, (f64, f64))>,
}

impl<'a> Beside<'a> {
    /// The two in the stretches `part` of `near`, sorted.
    fn new(
        work: &'a Work<'a>,
        (a, b): (&'a Strand, &'a Strand),
        near: &[NearRanges],
        part: &[usize],
    ) -> Result<Beside<'a>> {
        let mut from: Vec<f64> = part
            .iter()
            .flat_map(|&k| [near[k][0].0, near[k][0].1])
            .collect();
        from.sort_by(f64::total_cmp);
        from.dedup();
        let mut on: Vec<_> = from
            .into_iter()
            .map(|s| (s, (f64::MAX, f64::MIN)))
            .collect();
        for &k in part {
            let [along, beside] = near[k];
            let first = on.partition_point(|o| o.0 < along.0);
            // Up to and with the place it ends at, where the next ones start.
            for o in on[first..].iter_mut().take_while(|o| o.0 <= along.1) {
                work.spend(1)?;
                o.1 = (o.1.0.min(beside.0), o.1.1.max(beside.1));
            }
        }
        Ok(Beside { work, a, b, on })
    }

    fn gap(&self, s: f64) -> Gap {
        let p = self.a.at(s);
        let after = self.on.partition_point(|o| o.0 <= s);
        let on = self.on[after.saturating_sub(1)].1;
        let t = self.b.nearest(p, on);
        let (q, along) = (self.b.at(t), self.b.way_on(t, on));
        Gap {
            s,
            t,
            far: p.dist(q),
            side: along.cross(p - q) / along.norm().max(f64::MIN_POSITIVE),
            along,
        }
    }

    /// Where `f` of the gap changes sign between two places at which it differs in sign.
    fn root(&self, f: impl Fn(&Gap) -> f64, from: f64, to: f64) -> Gap {
        self.gap(bisect(&mut |s| f(&self.gap(s)), from.min(to), from.max(to)))
    }

    /// Between `lo` and `hi`, the place where `a` is furthest to the side `sign` says of `b`: where
    /// the two run in one direction, or by golden-section search where they never do.
    fn turning(&self, lo: f64, hi: f64, sign: f64) -> Gap {
        let slope = |g: &Gap| g.along.cross(self.a.way_on(g.s, (lo, hi)));
        if slope(&self.gap(lo)) * slope(&self.gap(hi)) < 0.0 {
            return self.root(slope, lo, hi);
        }
        let (mut lo, mut hi) = (lo, hi);
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..60 {
            let (x, y) = (hi - g * (hi - lo), lo + g * (hi - lo));
            if self.gap(x).side * sign >= self.gap(y).side * sign {
                hi = y;
            } else {
                lo = x;
            }
        }
        self.gap(0.5 * (lo + hi))
    }

    /// Where the two meet, by the fractions along each: a point for each crossing and touch, and
    /// the two ends of each run along each other.
    fn meetings(&self) -> Result<Vec<(f64, f64)>> {
        let cost = 2 * (self.a.cost() + self.b.cost());
        // Within one stretch both are straight to within the tolerance, or together throughout.
        let mut gaps: Vec<Gap> = Vec::with_capacity(2 * self.on.len());
        for (k, &(s, _)) in self.on.iter().enumerate() {
            self.work.spend(2 * cost)?;
            gaps.push(self.gap(s));
            if let Some(&(next, _)) = self.on.get(k + 1) {
                gaps.push(self.gap(0.5 * (s + next)));
            }
        }
        // The places where the gap closes, or is least on one side, between the samples.
        let mut more = Vec::new();
        for w in gaps.windows(2) {
            if w[0].side * w[1].side < 0.0 {
                self.work.spend(16 * cost)?;
                more.push(self.root(|g| g.side, w[0].s, w[1].s));
            }
        }
        for w in gaps.windows(3) {
            let sign = -w[1].side.signum();
            let [from, mid, to] = [w[0], w[1], w[2]].map(|g| g.side * sign);
            if from > mid || to > mid || from > 0.0 || to > 0.0 {
                continue;
            }
            self.work.spend(16 * cost)?;
            let top = self.turning(w[0].s, w[2].s, sign);
            if top.side * sign > 0.0 {
                self.work.spend(32 * cost)?;
                more.push(self.root(|g| g.side, w[0].s, top.s));
                more.push(self.root(|g| g.side, top.s, w[2].s));
            }
            more.push(top);
        }
        gaps.extend(more);
        gaps.sort_by(|x, y| x.s.total_cmp(&y.s));
        gaps.dedup_by(|x, y| x.s == y.s);
        let mut out = Vec::new();
        let mut k = 0;
        while k < gaps.len() {
            let start = k;
            while k < gaps.len() && gaps[k].far <= tol::LINEAR {
                k += 1;
            }
            if k > start {
                self.work.spend(16 * cost)?;
                let outside = (
                    start.checked_sub(1).map(|j| gaps[j].s),
                    gaps.get(k).map(|g| g.s),
                );
                self.run(&gaps[start..k], outside, &mut out);
            }
            k = k.max(start + 1);
        }
        Ok(out)
    }

    /// Adds to `out` where the two meet along `run`, places next to each other at each of which
    /// they are within the tolerance, between the nearest places `outside` where they are not.
    fn run(&self, run: &[Gap], outside: (Option<f64>, Option<f64>), out: &mut Vec<(f64, f64)>) {
        // The run ends where the gap reaches the tolerance: well within it, so that what follows
        // is not taken for part of it.
        let end = |inside: Gap, outside: Option<f64>| match outside {
            Some(to) if inside.far < 0.5 * tol::LINEAR => {
                self.root(|g| g.far - 0.5 * tol::LINEAR, inside.s, to)
            }
            _ => inside,
        };
        let (first, last) = (run[0], run[run.len() - 1]);
        let (from, to) = (end(first, outside.0), end(last, outside.1));
        let mut points = vec![self.a.at(from.s)];
        points.extend(run.iter().map(|g| self.a.at(g.s)));
        points.push(self.a.at(to.s));
        if points.windows(2).map(|w| w[0].dist(w[1])).sum::<f64>() > tol::RESOLVED {
            out.extend([(from.s, from.t), (to.s, to.t)]);
            return;
        }
        // An odd number of crossings within the tolerance of each other is one; an even number is
        // a touch, where the two are furthest apart between the middle ones.
        let crossed = |k: usize| match (k.checked_sub(1).map(|j| run[j]), run.get(k + 1)) {
            (Some(x), Some(y)) => x.side * y.side <= 0.0,
            _ => true,
        };
        let roots: Vec<usize> = (0..run.len())
            .filter(|&k| run[k].far <= 1e-3 * tol::LINEAR && crossed(k))
            .collect();
        let least = |x: &&Gap, y: &&Gap| x.far.total_cmp(&y.far);
        let at = match roots.len() {
            0 => run.iter().min_by(least),
            n if !n.is_multiple_of(2) => run.get(roots[n / 2]),
            n => run[roots[n / 2 - 1]..=roots[n / 2]].iter().max_by(least),
        };
        out.extend(at.map(|g| (g.s, g.t)));
    }
}

/// The pairs of `boxes` that meet, within what work is left.
fn pairs(work: &Work, boxes: &[Aabb]) -> Result<Vec<(usize, usize)>> {
    work.spend(boxes.len() * boxes.len() / 64)?;
    let most = work.left.get() as usize;
    let found = some_pairs_of_meeting_boxes(work.ctx, boxes, most)?.ok_or_else(too_much)?;
    work.spend(found.len())?;
    Ok(found)
}

/// Where a spline and another curve meet, or with no `b` where it meets itself, as fractions along
/// the two.
fn spline_meetings(work: &Work, a: &Strand, b: Option<&Strand>) -> Result<Vec<(f64, f64)>> {
    let mut out = Vec::new();
    work.spend(a.cost() + b.map_or(0, Strand::cost))?;
    let mut parts = Part::all(a);
    let own = parts.len();
    parts.extend(b.map(Part::all).unwrap_or_default());
    let boxes: Vec<Aabb> = parts.iter().map(|p| p.bounds).collect();
    for (i, j) in pairs(work, &boxes)? {
        match b {
            None => out.extend(part_meetings(work, (a, &parts[i]), (a, Some(&parts[j])))?),
            Some(b) if i < own && j >= own => {
                out.extend(part_meetings(work, (a, &parts[i]), (b, Some(&parts[j])))?);
            }
            Some(_) => {}
        }
    }
    if b.is_some() {
        return Ok(out);
    }
    for x in &parts {
        out.extend(part_meetings(work, (a, x), (a, None))?);
    }
    // Where a closed curve starts and ends it is next to itself, and so it is beside a bend.
    let next = |s: f64, t: f64| a.stays((s, t), a.at(s));
    out.retain(|&(s, t)| !next(s, t) && !(a.closed() && next(t - 1.0, s)));
    out.extend(a.stops.iter().map(|&s| (s, s)));
    Ok(out)
}

/// [`spline_meetings`] of one part of each curve, or of one part with itself.
fn part_meetings(
    work: &Work,
    (a, x): (&Strand, &Part),
    (b, y): (&Strand, Option<&Part>),
) -> Result<Vec<(f64, f64)>> {
    let near = near_stretches(
        &|points| work.spend(points - points.min(8) / 2),
        &x.spline,
        y.map(|y| &y.spline),
    )?;
    let y = y.unwrap_or(x);
    let mut near: Vec<NearRanges> = near
        .into_iter()
        .map(|[r, q]| {
            let along = |t| x.fraction(&a.segment, t);
            let beside = |t| y.fraction(&b.segment, t);
            [(along(r.0), along(r.1)), (beside(q.0), beside(q.1))]
        })
        .collect();
    near.sort_by(|u, v| (u[0].0.total_cmp(&v[0].0)).then(u[1].0.total_cmp(&v[1].0)));
    let mut out = Vec::new();
    for part in connected(work, &near)? {
        out.extend(Beside::new(work, (a, b), &near, &part)?.meetings()?);
    }
    Ok(out)
}

/// `near`, sorted, in groups that each follow on from one another along both curves.
fn connected(work: &Work, near: &[NearRanges]) -> Result<Vec<Vec<usize>>> {
    let meet = |x: (f64, f64), y: (f64, f64)| x.0 <= y.1 + 1e-12 && y.0 <= x.1 + 1e-12;
    let mut group = Groups::new(near.len());
    let mut open: Vec<usize> = Vec::new();
    for (k, r) in near.iter().enumerate() {
        work.spend(1 + open.len() / 8)?;
        open.retain(|&j| near[j][0].1 + 1e-12 >= r[0].0);
        for &j in &open {
            if meet(near[j][1], r[1]) {
                group.join(j, k);
            }
        }
        open.push(k);
    }
    let mut out: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for k in 0..near.len() {
        out.entry(group.of(k)).or_default().push(k);
    }
    Ok(out.into_values().collect())
}

/// Things joined into groups, each known by its least member.
struct Groups(Vec<usize>);

impl Groups {
    fn new(n: usize) -> Groups {
        Groups((0..n).collect())
    }

    fn of(&mut self, mut k: usize) -> usize {
        while self.0[k] != k {
            self.0[k] = self.0[self.0[k]];
            k = self.0[k];
        }
        k
    }

    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.of(a), self.of(b));
        self.0[a.max(b)] = a.min(b);
    }
}

/// Where a curve is cut: how far along it, and the vertex there.
type Cut = (f64, usize);

/// The curves and the points they are cut at, found one after the other and then gathered into
/// vertices.
struct Cuts {
    /// Each point, and whether a curve ends there.
    points: Vec<(Vec2, bool)>,
    /// For each curve, where it is cut and at which point.
    along: Vec<Vec<Cut>>,
}

impl Cuts {
    /// Every point where `strands` end, cross, touch, or start and stop running along each other.
    fn find(work: &Work, strands: &[Strand]) -> Result<Cuts> {
        let mut cuts = Cuts {
            points: Vec::new(),
            along: vec![Vec::new(); strands.len()],
        };
        for (i, a) in strands.iter().enumerate() {
            if !a.closed() {
                for (s, p) in [(0.0, a.segment.start()), (1.0, a.segment.end())] {
                    cuts.add(p, true, &[(i, s)]);
                }
            }
            if a.geom.is_none() {
                for (s, t) in spline_meetings(work, a, None)? {
                    cuts.add(a.at(s).lerp(a.at(t), 0.5), false, &[(i, s), (i, t)]);
                }
            }
        }
        let boxes: Vec<Aabb> = strands.iter().map(|a| segment_box(&a.segment)).collect();
        for (i, j) in pairs(work, &boxes)? {
            let (a, b) = (&strands[i], &strands[j]);
            let found = match (&a.geom, &b.geom) {
                (Some(g), Some(h)) => carrier_crossings(g, h)
                    .into_iter()
                    .filter_map(|p| {
                        let ((far, s), (away, t)) = (g.closest(p), h.closest(p));
                        (far <= tol::LINEAR && away <= tol::LINEAR).then_some((s, t))
                    })
                    .collect(),
                (Some(_), None) => {
                    let found = spline_meetings(work, b, Some(a))?;
                    found.into_iter().map(|(s, t)| (t, s)).collect()
                }
                _ => spline_meetings(work, a, Some(b))?,
            };
            for (s, t) in found {
                cuts.add(a.at(s).lerp(b.at(t), 0.5), false, &[(i, s), (j, t)]);
            }
        }
        // A closed curve that meets nothing starts and ends somewhere.
        for (i, a) in strands.iter().enumerate() {
            if cuts.along[i].is_empty() {
                cuts.add(a.at(0.0), false, &[(i, 0.0)]);
            }
        }
        Ok(cuts)
    }

    fn add(&mut self, p: Vec2, end: bool, on: &[(usize, f64)]) {
        for &(i, s) in on {
            self.along[i].push((s, self.points.len()));
        }
        self.points.push((p, end));
    }

    /// The vertices: points within the tolerance of one another, in chains, are one. It lies where
    /// curves end, if any end there, and otherwise in the middle of its points. The curves' cuts
    /// are at vertices from here on.
    fn gather(&mut self, work: &Work) -> Result<Vec<Vec2>> {
        let mut group = Groups::new(self.points.len());
        // The points kept to compare others with, by the square of the tolerance they are in. One
        // that is all but on another kept in its square adds nothing.
        let mut kept: HashMap<(i64, i64), Vec<usize>> = HashMap::default();
        for (k, &(p, _)) in self.points.iter().enumerate() {
            let cell = ((p.x / tol::LINEAR) as i64, (p.y / tol::LINEAR) as i64);
            let mut apart = true;
            for (dx, dy) in (-1..=1).flat_map(|dx| (-1..=1).map(move |dy| (dx, dy))) {
                let beside = (cell.0.saturating_add(dx), cell.1.saturating_add(dy));
                for &j in kept.get(&beside).into_iter().flatten() {
                    work.spend(1)?;
                    let far = self.points[j].0.dist(p);
                    if far <= tol::LINEAR {
                        group.join(j, k);
                        apart &= far > 0.1 * tol::LINEAR;
                    }
                }
            }
            if apart {
                kept.entry(cell).or_default().push(k);
            }
        }
        let mut number: BTreeMap<usize, usize> = BTreeMap::new();
        let mut boxes: Vec<(bool, Aabb)> = Vec::new();
        let mut at = Vec::with_capacity(self.points.len());
        for (k, &(p, end)) in self.points.iter().enumerate() {
            let v = *number.entry(group.of(k)).or_insert(boxes.len());
            if v == boxes.len() {
                boxes.push((end, Aabb::EMPTY));
            }
            if end && !boxes[v].0 {
                boxes[v] = (true, Aabb::EMPTY);
            }
            if end == boxes[v].0 {
                boxes[v].1.add(Point3::new(p.x, p.y, 0.0));
            }
            at.push(v);
        }
        for cut in self.along.iter_mut().flatten() {
            cut.1 = at[cut.1];
        }
        Ok(boxes.iter().map(|(_, b)| middle(b)).collect())
    }

    /// Cuts each curve at every vertex within the tolerance of it: where another ends on it, or
    /// two others cross on it. The cuts are in order.
    fn at_vertices(&mut self, work: &Work, strands: &[Strand], vertices: &[Vec2]) -> Result<()> {
        let mut by_left: Vec<usize> = (0..vertices.len()).collect();
        by_left.sort_by(|&u, &v| vertices[u].x.total_cmp(&vertices[v].x));
        for (a, cuts) in strands.iter().zip(&mut self.along) {
            // A line or an arc passes a point once, but a spline as often as it is cut.
            let stretches: Vec<[Cut; 2]> = match (&a.geom, cuts.as_slice()) {
                (Some(_), _) | (_, []) => Vec::new(),
                (None, &[first, .., last]) if a.closed() => (cuts.windows(2))
                    .map(|w| [w[0], w[1]])
                    .chain([[last, (first.0 + 1.0, first.1)]])
                    .collect(),
                (None, &[one]) if a.closed() => vec![[one, (one.0 + 1.0, one.1)]],
                _ => cuts.windows(2).map(|w| [w[0], w[1]]).collect(),
            };
            let mut more = Vec::new();
            let own: BTreeSet<usize> = cuts.iter().map(|c| c.1).collect();
            let b = segment_box(&a.segment);
            near_box(work, &b, &by_left, vertices, |v| {
                if let Some(g) = &a.geom {
                    work.spend(1)?;
                    let (far, s) = g.closest(vertices[v]);
                    if far <= tol::LINEAR && !own.contains(&v) {
                        more.push((s, v));
                    }
                }
                Ok(())
            })?;
            for [from, to] in stretches {
                let (t0, t1) = (a.param(from.0), a.param(to.0));
                let b = a.curve.bbox(t0.min(t1), t0.max(t1));
                work.spend(a.cost())?;
                near_box(work, &b, &by_left, vertices, |v| {
                    if v == from.1 || v == to.1 {
                        return Ok(());
                    }
                    work.spend(8 * a.cost())?;
                    let s = a.nearest_of_all(vertices[v], (from.0, to.0));
                    if a.at(s).dist(vertices[v]) <= tol::LINEAR {
                        more.push((s, v));
                    }
                    Ok(())
                })?;
            }
            cuts.extend(more);
        }
        Ok(())
    }

    /// Puts each curve's cuts in order, with those that are one place made one.
    fn settle(&mut self, strands: &[Strand], vertices: &[Vec2]) {
        for (a, cuts) in strands.iter().zip(&mut self.along) {
            if a.closed() {
                for c in cuts.iter_mut() {
                    c.0 = first_turn(c.0);
                }
            }
            cuts.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)));
            let one =
                |x: Cut, y: Cut| x.0 == y.0 || (x.1 == y.1 && a.stays((x.0, y.0), vertices[x.1]));
            // Of two, an end of the curve or where it stops, for past that it turns back, or else
            // the nearer to the vertex.
            let better = |x: Cut, y: Cut| {
                let end =
                    |c: Cut| !a.closed() && (c.0 == 0.0 || c.0 == 1.0) || a.stops.contains(&c.0);
                let far = |c: Cut| a.at(c.0).dist(vertices[c.1]);
                if end(x) || (!end(y) && far(x) <= far(y)) {
                    x
                } else {
                    y
                }
            };
            let mut kept: Vec<Cut> = Vec::with_capacity(cuts.len());
            for &c in cuts.iter() {
                match kept.last_mut() {
                    Some(l) if one(*l, c) => *l = better(*l, c),
                    _ => kept.push(c),
                }
            }
            if let (true, [first, .., last]) = (a.closed(), kept.as_slice())
                && one((last.0 - 1.0, last.1), *first)
            {
                kept.pop();
            }
            *cuts = kept;
        }
    }
}

fn middle(b: &Aabb) -> Vec2 {
    let c = b.center();
    Vec2::new(c.x, c.y)
}

/// Calls `found` with each of `vertices`, given `by_left` in the order of their x, that is in `b`
/// or within the tolerance of it.
fn near_box(
    work: &Work,
    b: &Aabb,
    by_left: &[usize],
    vertices: &[Vec2],
    mut found: impl FnMut(usize) -> Result<()>,
) -> Result<()> {
    let from = by_left.partition_point(|&v| vertices[v].x < b.min.x - tol::LINEAR);
    let to = by_left.partition_point(|&v| vertices[v].x <= b.max.x + tol::LINEAR);
    let within = by_left.get(from..to).unwrap_or_default();
    work.spend(within.len() / 32)?;
    for &v in within {
        let y = vertices[v].y;
        if y >= b.min.y - tol::LINEAR && y <= b.max.y + tol::LINEAR {
            found(v)?;
        }
    }
    Ok(())
}

/// A stretch of a curve between two cuts next to each other: the curve, the first of the two, and
/// whether the edge runs the curve's way.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Source {
    curve: usize,
    cut: usize,
    forward: bool,
}

/// An edge between two vertices, and every curve a stretch of which it is.
#[derive(Clone, Debug, PartialEq)]
struct Edge {
    ends: [usize; 2],
    sources: Vec<Source>,
}

/// The curves cut into edges between vertices, and the areas between them. Each edge is two
/// halves: `2e` runs its way and `2e + 1` against it, each with what is on its left.
#[derive(Clone, Debug, PartialEq)]
struct Graph {
    curves: Vec<NamedSegment>,
    cuts: Vec<Vec<Cut>>,
    vertices: Vec<Vec2>,
    edges: Vec<Edge>,
    /// The half leaving the same vertex next clockwise.
    clockwise: Vec<usize>,
    /// The area on the left of each half; `None` outside them all.
    left: Vec<Option<usize>>,
    /// The halves round each area.
    round: Vec<Vec<usize>>,
}

impl Graph {
    fn of(work: &Work, named: &[NamedSegment]) -> Result<Graph> {
        let mut curves = Vec::with_capacity(named.len());
        for n in named {
            work.spend(1)?;
            if let Some(segment) = read(n)? {
                curves.push(NamedSegment {
                    segment,
                    names: n.names.clone(),
                });
            }
        }
        let strands: Vec<Strand> = curves
            .iter()
            .map(|c| Strand::new(c.segment.clone()).cut_at_stops())
            .collect();
        let mut cuts = Cuts::find(work, &strands)?;
        let vertices = cuts.gather(work)?;
        cuts.settle(&strands, &vertices);
        cuts.at_vertices(work, &strands, &vertices)?;
        cuts.settle(&strands, &vertices);
        let along = cuts.along;
        let (edges, pieces) = edges(work, &strands, &along, &vertices)?;
        let mut graph = Graph {
            curves,
            cuts: along,
            vertices,
            clockwise: vec![0; 2 * edges.len()],
            left: vec![None; 2 * edges.len()],
            round: Vec::new(),
            edges,
        };
        graph.turn(work, &pieces)?;
        graph.find_areas(work, &pieces)?;
        Ok(graph)
    }

    fn from(&self, half: usize) -> usize {
        self.edges[half / 2].ends[half % 2]
    }

    /// Orders the halves that leave each vertex.
    fn turn(&mut self, work: &Work, pieces: &[Strand]) -> Result<()> {
        let mut leaving: Vec<Vec<usize>> = vec![Vec::new(); self.vertices.len()];
        for half in 0..2 * self.edges.len() {
            leaving[self.from(half)].push(half);
        }
        for (v, halves) in leaving.into_iter().enumerate() {
            let n = halves.len();
            work.spend(4 * n)?;
            let mut arms: Vec<Arm> = halves
                .into_iter()
                .map(|half| Arm::new(half, &pieces[half / 2], self.vertices[v]))
                .collect();
            arms.sort_by(|a, b| a.angle.total_cmp(&b.angle));
            // From after the widest gap, so that no run of tangent arms goes over the start.
            let gap = |k: usize| (arms[(k + 1) % n].angle - arms[k].angle).rem_euclid(TAU);
            let widest = (0..n).max_by(|&j, &k| gap(j).total_cmp(&gap(k)));
            arms.rotate_left(widest.map_or(0, |k| (k + 1) % n));
            // Each arm goes back past those before it that it is tangent to and right of.
            for k in 1..n {
                for j in (1..=k).rev() {
                    let between = (arms[j].angle - arms[j - 1].angle).rem_euclid(TAU);
                    if between.min(TAU - between) > NEAR_TANGENT {
                        break;
                    }
                    work.spend(64)?;
                    if !arms[j].right_of(&arms[j - 1]) {
                        break;
                    }
                    arms.swap(j, j - 1);
                }
            }
            for k in 0..n {
                self.clockwise[arms[(k + 1) % n].half] = arms[k].half;
            }
        }
        Ok(())
    }

    /// The closed walks along halves, each with one area on its left throughout: from the end of a
    /// half, on along the one next clockwise from the way back.
    fn walks(&self) -> Vec<Vec<usize>> {
        let mut seen = vec![false; self.clockwise.len()];
        let mut out = Vec::new();
        for first in 0..seen.len() {
            let mut walk = Vec::new();
            let mut half = first;
            while !seen[half] {
                seen[half] = true;
                walk.push(half);
                half = self.clockwise[half ^ 1];
            }
            if !walk.is_empty() {
                out.push(walk);
            }
        }
        out
    }

    /// The area `halves` go round, positive when counter-clockwise.
    fn area(&self, halves: &[usize], bulges: &[f64]) -> f64 {
        let o = halves
            .first()
            .map_or(Vec2::ZERO, |&h| self.vertices[self.from(h)]);
        halves
            .iter()
            .map(|&h| {
                let [p, q] = [h, h ^ 1].map(|h| self.vertices[self.from(h)] - o);
                let bulge = bulges[h / 2];
                0.5 * p.cross(q) + if h.is_multiple_of(2) { bulge } else { -bulge }
            })
            .sum()
    }

    /// `halves`, a closed walk, taken apart into loops that each pass a vertex once.
    fn loops(&self, halves: &[usize]) -> Vec<Vec<usize>> {
        let mut out = Vec::new();
        let mut walked: Vec<usize> = Vec::new();
        let mut place: BTreeMap<usize, usize> = BTreeMap::new();
        for &h in halves {
            place.insert(self.from(h), walked.len());
            walked.push(h);
            if let Some(&k) = place.get(&self.from(h ^ 1)) {
                let part = walked.split_off(k);
                for &h in &part {
                    place.remove(&self.from(h));
                }
                out.push(part);
            }
        }
        out
    }

    /// Finds the areas and what each half has on its left.
    fn find_areas(&mut self, work: &Work, pieces: &[Strand]) -> Result<()> {
        let bulges: Vec<f64> = pieces.iter().map(Strand::bulge).collect();
        let mut parts = Groups::new(self.vertices.len());
        for e in &self.edges {
            parts.join(e.ends[0], e.ends[1]);
        }
        // Each connected part of the graph: its walks, and the one round its outside, which is the
        // only one that runs clockwise.
        struct Part {
            walks: Vec<usize>,
            outside: usize,
            halves: usize,
            vertices: BTreeSet<usize>,
            bounds: Aabb,
        }
        let walks = self.walks();
        let mut found: BTreeMap<usize, Part> = BTreeMap::new();
        let areas: Vec<f64> = walks.iter().map(|w| self.area(w, &bulges)).collect();
        for (k, w) in walks.iter().enumerate() {
            let part = parts.of(self.from(w[0]));
            let part = found.entry(part).or_insert_with(|| Part {
                walks: Vec::new(),
                outside: k,
                halves: 0,
                vertices: BTreeSet::new(),
                bounds: Aabb::EMPTY,
            });
            if areas[k] < areas[part.outside] {
                part.outside = k;
            }
            part.walks.push(k);
            part.halves += w.len();
            for &h in w {
                part.vertices.insert(self.from(h));
                part.bounds.union(&segment_box(&pieces[h / 2].segment));
            }
        }
        for part in found.values() {
            // One walk alone goes round nothing, there and back along each edge.
            let clear =
                |&k: &usize| part.walks.len() == 1 || (areas[k] > 0.0) != (k == part.outside);
            // Euler's formula: anything else is no drawing in a plane.
            let planar = part.vertices.len() + part.walks.len() == part.halves / 2 + 2;
            if !planar || !part.walks.iter().all(clear) {
                return Err(unclear(self.vertices[self.from(walks[part.outside][0])]));
            }
        }
        let outside: BTreeSet<usize> = found.values().map(|p| p.outside).collect();
        let mut number: BTreeMap<usize, usize> = BTreeMap::new();
        for (k, w) in walks
            .iter()
            .enumerate()
            .filter(|(k, _)| !outside.contains(k))
        {
            number.insert(k, self.round.len());
            self.round.push(w.clone());
        }
        // What is round each part: of the areas of other parts whose outline goes round it, the
        // smallest.
        let mut outlines: HashMap<usize, (f64, Aabb, Vec<usize>)> = HashMap::default();
        for &k in number.keys() {
            let outline = self.loops(&walks[k]).into_iter();
            let outline = outline.max_by(|a, b| {
                let area = |l: &[usize]| self.area(l, &bulges);
                area(a).total_cmp(&area(b))
            });
            let outline = outline.unwrap_or_default();
            let mut bounds = Aabb::EMPTY;
            for &h in &outline {
                bounds.union(&segment_box(&pieces[h / 2].segment));
            }
            outlines.insert(k, (self.area(&outline, &bulges), bounds, outline));
        }
        let holds = |b: &Aabb, p: Vec2| {
            p.x >= b.min.x && p.x <= b.max.x && p.y >= b.min.y && p.y <= b.max.y
        };
        let mut islands: Vec<(usize, usize)> = Vec::new();
        for (part, own) in &found {
            let p = self.vertices[*part];
            let mut round: Option<(f64, usize)> = None;
            work.spend(1 + found.len() / 16)?;
            for (_, other) in found.iter().filter(|(o, _)| *o != part) {
                if !holds(&other.bounds, p) {
                    continue;
                }
                work.spend(other.walks.len() / 8)?;
                for k in &other.walks {
                    let Some((area, bounds, outline)) = outlines.get(k) else {
                        continue;
                    };
                    if !holds(bounds, p) || round.is_some_and(|(least, _)| least <= *area) {
                        continue;
                    }
                    let mut turn = 0.0;
                    for &h in outline {
                        let piece = &pieces[h / 2];
                        work.spend(piece.cost())?;
                        let by = piece.turn(work.ctx, p)?;
                        turn += if h.is_multiple_of(2) { by } else { -by };
                    }
                    if turn > PI {
                        round = Some((*area, *k));
                    }
                }
            }
            islands.extend(round.map(|(_, k)| (own.outside, number[&k])));
        }
        for (walk, area) in islands {
            self.round[area].extend(&walks[walk]);
        }
        for (area, halves) in self.round.iter().enumerate() {
            for &h in halves {
                self.left[h] = Some(area);
            }
        }
        Ok(())
    }

    /// Which of the areas `order`, sorted, is on the left of `half`.
    fn place(&self, order: &[usize], half: usize) -> Option<usize> {
        self.left[half].and_then(|a| order.binary_search(&a).ok())
    }

    /// The areas `order`, sorted, by their places in it, in groups connected along edges.
    fn groups(&self, order: &[usize]) -> Groups {
        let mut out = Groups::new(order.len());
        for &h in order.iter().flat_map(|&a| &self.round[a]) {
            if let (Some(a), Some(b)) = (self.place(order, h), self.place(order, h ^ 1)) {
                out.join(a, b);
            }
        }
        out
    }

    /// The outlines of the areas `chosen`, those connected along an edge as one.
    fn outlines(&self, chosen: &BTreeSet<usize>) -> Result<Vec<Area>> {
        let within = |h: usize| self.left[h].is_some_and(|a| chosen.contains(&a));
        let order: Vec<usize> = chosen.iter().copied().collect();
        let place = |h: usize| self.place(&order, h);
        let mut joined = self.groups(&order);
        let halves = || order.iter().flat_map(|&a| &self.round[a]).copied();
        // The walks round what is chosen, over the edges that have it on both sides.
        let mut seen: BTreeSet<usize> = BTreeSet::new();
        let mut round: BTreeMap<usize, Vec<Vec<usize>>> = BTreeMap::new();
        for first in halves() {
            let mut walk = Vec::new();
            let mut half = first;
            while !within(half ^ 1) && seen.insert(half) {
                walk.push(half);
                half = self.clockwise[half ^ 1];
                while within(half ^ 1) {
                    half = self.clockwise[half];
                }
            }
            if let (false, Some(a)) = (walk.is_empty(), place(first)) {
                let loops = self.loops(&walk);
                round.entry(joined.of(a)).or_default().extend(loops);
            }
        }
        round
            .into_values()
            .map(|loops| self.outline(loops))
            .collect()
    }

    /// The area `loops` bound, the outline first.
    fn outline(&self, loops: Vec<Vec<usize>>) -> Result<Area> {
        // Where loops touch, or one touches itself, each is cut, as a sweep would do there.
        let mut passes: BTreeMap<usize, usize> = BTreeMap::new();
        for &h in loops.iter().flatten() {
            *passes.entry(self.from(h)).or_default() += 1;
        }
        let touched = |v: usize| passes.get(&v).is_some_and(|&n| n > 1);
        let mut outline = None;
        let mut out = Area {
            profile: Profile { loops: Vec::new() },
            sides: Vec::new(),
        };
        for halves in &loops {
            let (lp, sides) = self.bounds(halves, &touched)?;
            // The segments as they are, not the polygon of a loop that may be thinner than its
            // arcs are flat.
            let strands = lp.segments.iter().map(|s| Strand::new(s.segment.clone()));
            let o = lp.segments[0].segment.start();
            let area: f64 = strands
                .map(|s| 0.5 * (s.at(0.0) - o).cross(s.at(1.0) - o) + s.bulge())
                .sum();
            if area > 0.0 {
                let at = out.sides.len();
                if outline.replace(at).is_some() {
                    return Err(unclear(o));
                }
            }
            out.profile.loops.push(lp);
            out.sides.push(sides);
        }
        let Some(outer) = outline else {
            let at = loops.first().map_or(0, |l| self.from(l[0]));
            return Err(unclear(self.vertices[at]));
        };
        out.profile.loops[..=outer].rotate_right(1);
        out.sides[..=outer].rotate_right(1);
        Ok(out)
    }

    /// The stretches of curves that `half` runs along.
    fn sources(&self, half: usize) -> impl Iterator<Item = Source> + '_ {
        let sources = self.edges[half / 2].sources.iter();
        sources.map(move |s| Source {
            forward: s.forward == half.is_multiple_of(2),
            ..*s
        })
    }

    /// Whether `next` goes on along the curve from where `last` ends.
    fn follows(&self, last: Source, next: Source) -> bool {
        let (closed, n) = (
            self.curves[last.curve].segment.is_closed(),
            self.cuts[last.curve].len(),
        );
        let after = |k: usize| if closed && k + 1 == n { 0 } else { k + 1 };
        last.curve == next.curve
            && last.forward == next.forward
            && if last.forward {
                after(last.cut) == next.cut
            } else {
                after(next.cut) == last.cut
            }
    }

    /// The segments along `halves`, a loop, each as far as one curve goes and no vertex is
    /// `touched`, with the sides of the curves that the loop's left is.
    fn bounds(
        &self,
        halves: &[usize],
        touched: &dyn Fn(usize) -> bool,
    ) -> Result<(ProfileLoop, Vec<Sides>)> {
        // The curves that run on from the stretches in `run` along `half`, each from where it
        // started.
        let onward = |run: &[(Source, Source)], half: usize| -> Vec<(Source, Source)> {
            let next: Vec<Source> = self.sources(half).collect();
            run.iter()
                .flat_map(|&(first, last)| {
                    let next = next.iter().filter(move |&&s| self.follows(last, s));
                    next.map(move |&s| (first, s))
                })
                .collect()
        };
        let fresh = |half: usize| self.sources(half).map(|s| (s, s)).collect::<Vec<_>>();
        let n = halves.len();
        let goes_on = |k: usize| {
            let (before, half) = (halves[(k + n - 1) % n], halves[k]);
            !touched(self.from(half)) && !onward(&fresh(before), half).is_empty()
        };
        let start = (0..n).find(|&k| !goes_on(k));
        let mut runs: Vec<(usize, Vec<(Source, Source)>)> = Vec::new();
        for k in 0..n {
            let half = halves[(start.unwrap_or(0) + k) % n];
            let on = match runs.last() {
                Some((_, run)) if !touched(self.from(half)) => onward(run, half),
                _ => Vec::new(),
            };
            match runs.last_mut() {
                Some((_, run)) if !on.is_empty() => *run = on,
                _ => runs.push((half, fresh(half))),
            }
        }
        let mut lp = ProfileLoop {
            segments: Vec::new(),
        };
        let mut sides = Vec::new();
        for (k, (half, run)) in runs.iter().enumerate() {
            let mut names = Names::new();
            let mut side = Sides::new();
            for (s, _) in run {
                let on = if s.forward { Side::Left } else { Side::Right };
                for name in &self.curves[s.curve].names {
                    names.insert(name.clone());
                    side.insert((name.clone(), on));
                }
            }
            let (first, last) = run[0];
            let curve = &self.curves[first.curve].segment;
            let to = runs[(k + 1) % runs.len()].0;
            let ends = [*half, to].map(|h| self.vertices[self.from(h)]);
            let whole = runs.len() == 1;
            let segments = if whole && start.is_none() && curve.is_closed() {
                vec![curve.clone()]
            } else {
                self.stretch(first, last, ends, whole)?
            };
            for mut segment in segments {
                if whole && start.is_none() && curve.is_closed() && !first.forward {
                    segment.reverse();
                }
                lp.segments.push(NamedSegment {
                    segment,
                    names: names.clone(),
                });
                sides.push(side.clone());
            }
        }
        Ok((lp, sides))
    }

    /// The piece of a curve from the start of `first` to the end of `last`, which it runs on to,
    /// its ends at `ends`; in two halves with `halved`, as a loop needs more than one segment.
    fn stretch(
        &self,
        first: Source,
        last: Source,
        ends: [Vec2; 2],
        halved: bool,
    ) -> Result<Vec<Segment>> {
        let curve = &self.curves[first.curve].segment;
        let cuts = &self.cuts[first.curve];
        let (low, high) = if first.forward {
            (first.cut, last.cut)
        } else {
            (last.cut, first.cut)
        };
        let from = cuts[low].0;
        let mut to = cuts[(high + 1) % cuts.len()].0;
        if to <= from {
            to += 1.0;
        }
        let [start, end] = if first.forward {
            ends
        } else {
            [ends[1], ends[0]]
        };
        let mut out = if halved {
            let half = 0.5 * (from + to);
            let p = Strand::new(curve.clone()).at(half);
            vec![
                snapped(piece(curve, (from, half))?, start, p),
                snapped(piece(curve, (half, to))?, p, end),
            ]
        } else {
            vec![snapped(piece(curve, (from, to))?, start, end)]
        };
        if !first.forward {
            out.reverse();
            out.iter_mut().for_each(Segment::reverse);
        }
        Ok(out)
    }
}

/// The curves cut into edges, with the piece of a curve each is: pieces that coincide are one.
fn edges(
    work: &Work,
    strands: &[Strand],
    along: &[Vec<Cut>],
    vertices: &[Vec2],
) -> Result<(Vec<Edge>, Vec<Strand>)> {
    let mut edges: Vec<Edge> = Vec::new();
    let mut pieces: Vec<Strand> = Vec::new();
    let mut between: HashMap<(usize, usize), Vec<usize>> = HashMap::default();
    for (curve, (a, cuts)) in strands.iter().zip(along).enumerate() {
        let n = cuts.len();
        let count = if a.closed() { n } else { n.saturating_sub(1) };
        for cut in 0..count {
            work.spend(4 * a.cost())?;
            let ((s, from), (t, to)) = (cuts[cut], cuts[(cut + 1) % n]);
            let t = if cut + 1 == n { t + 1.0 } else { t };
            let segment = snapped(piece(&a.segment, (s, t))?, vertices[from], vertices[to]);
            let strand = Strand::new(segment);
            let found = between.entry((from.min(to), from.max(to))).or_default();
            let mut same = None;
            for &e in found.iter() {
                work.spend(strand.cost())?;
                if let Some(forward) = coincide(&strand, &pieces[e]) {
                    same = Some((e, forward));
                    break;
                }
            }
            match same {
                Some((e, forward)) => edges[e].sources.push(Source {
                    curve,
                    cut,
                    forward,
                }),
                None => {
                    found.push(edges.len());
                    edges.push(Edge {
                        ends: [from, to],
                        sources: vec![Source {
                            curve,
                            cut,
                            forward: true,
                        }],
                    });
                    pieces.push(strand);
                }
            }
        }
    }
    Ok((edges, pieces))
}

/// Whether `a` and `b`, between the same two vertices, lie within the tolerance of each other all
/// along, and then whether they run the same way.
fn coincide(a: &Strand, b: &Strand) -> Option<bool> {
    let mut at = [0.0; 5];
    for (k, s) in [0.5, 0.25, 0.75, 0.125, 0.875].into_iter().enumerate() {
        let p = a.at(s);
        at[k] = b.nearest_of_all(p, (0.0, 1.0));
        if b.at(at[k]).dist(p) > tol::LINEAR {
            return None;
        }
    }
    Some(at[1] < at[2])
}

/// Arms closer in direction than this are compared where they are further apart.
const NEAR_TANGENT: f64 = 1e-2;

/// A half as it leaves its vertex: its direction there, and how far from the vertex it is after
/// each 32nd of its way.
struct Arm<'a> {
    half: usize,
    angle: f64,
    piece: &'a Strand,
    from: Vec2,
    far: [f64; 33],
}

impl<'a> Arm<'a> {
    fn new(half: usize, piece: &'a Strand, from: Vec2) -> Arm<'a> {
        let mut arm = Arm {
            half,
            angle: 0.0,
            piece,
            from,
            far: [0.0; 33],
        };
        let way = if half.is_multiple_of(2) {
            piece.way(0.0)
        } else {
            -piece.way(1.0)
        };
        arm.angle = way.y.atan2(way.x);
        for k in 1..=32 {
            arm.far[k] = arm.along(k as f64 / 32.0).norm();
        }
        arm
    }

    /// From the vertex to the point at fraction `s` of the way out.
    fn along(&self, s: f64) -> Vec2 {
        let s = if self.half.is_multiple_of(2) {
            s
        } else {
            1.0 - s
        };
        self.piece.at(s) - self.from
    }

    fn reach(&self) -> f64 {
        self.far.iter().copied().fold(0.0, f64::max)
    }

    /// The direction from the vertex to where the arm first is `far` from it.
    fn toward(&self, far: f64) -> Vec2 {
        let k = self.far.iter().position(|&d| d >= far).unwrap_or(32);
        if k == 0 {
            return self.along(0.0);
        }
        let (lo, hi) = ((k - 1) as f64 / 32.0, k as f64 / 32.0);
        self.along(bisect(&mut |s| self.along(s).norm() - far, lo, hi))
    }

    /// Whether this arm lies clockwise of `other`, both leaving in one direction or nearly. They
    /// meet nowhere before their ends, so on any circle about the vertex that both reach they lie
    /// in the same order. It is read from the first, of ever larger ones, on which they are well
    /// apart, before they can have turned to opposite sides; or from where they are most apart.
    fn right_of(&self, other: &Arm) -> bool {
        let most = 0.9 * self.reach().min(other.reach());
        let mut widest = 0.0f64;
        for k in (0..12).rev() {
            for part in [0.5, 1.0] {
                let far = part * most * 0.25f64.powi(k);
                let (u, v) = (self.toward(far), other.toward(far));
                let apart = far * u.cross(v).atan2(u.dot(v));
                if apart.abs() > widest.abs() {
                    widest = apart;
                }
                if widest.abs() > 10.0 * tol::LINEAR {
                    return widest > 0.0;
                }
            }
        }
        widest > 0.0
    }
}

#[cfg(test)]
mod tests;
