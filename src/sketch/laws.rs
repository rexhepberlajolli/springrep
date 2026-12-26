//! The rules of a sketch as equations. A law says what a sum of measures has to come to, in mm, and
//! gives its slope along every number of the sketch. A new kind of curve brings measures of its own.

use std::{ops::Range, rc::Rc};

use super::{
    Axis, Curve, Item, LIMIT, NOTHING, Rule, Sketch,
    contact::Contact,
    model::Work,
    spline::{Place, Spline, Spot},
};
use crate::{Result, error::invalid, math::Vec2};

/// A number of a sketch: `2p` and `2p + 1` are the coordinates of point `p`, then come those of each
/// [`Contact`] and a radius for each curve that has one.
pub(super) type Var = usize;

/// From one point to another.
pub(super) type Span = (usize, usize);

#[derive(Clone, Debug)]
pub(super) enum Measure {
    Number(Var),
    /// Of the vector that gives a direction.
    Length(Way),
    /// How far a point is from a place that stays.
    Reach(Vec2, usize),
    /// How far a point lies to the left of the line along a span.
    Beside(usize, Span),
    /// How far the first span goes along the second.
    Along(Span, Span),
    /// How far a span swings to the left of where it is to point: as `from` does, or the first axis,
    /// turned by the angle with cosine and sine `by`. It is the way of an end that is `arm` off,
    /// and grows all the way to the opposite direction, so that this is no way out.
    Swing {
        from: Option<Way>,
        to: Way,
        by: Vec2,
        arm: f64,
    },
    /// How far a point lies to the left of a spline, or past an end of what that goes on in.
    Off(usize, Rc<Spline>),
    /// How far a point is from the end of a spline, when it is nearest to what is past that, and else
    /// nothing. With 1 or -1, how far it is past that end in the direction there.
    Past(usize, Rc<Spline>, Option<f64>),
    /// The sum of how much curves bend, each times its factor, by how far that takes the ones that
    /// are splines aside: so a spline that grows does not bend less.
    Bend(Vec<(f64, Bend)>),
}

/// What bends.
#[derive(Clone, Debug)]
pub(super) enum Bend {
    /// A circle of this radius.
    Round(Var),
    /// A spline, at a point on it.
    Along(Rc<Spline>, usize),
}

/// What gives a direction.
#[derive(Clone, Debug)]
pub(super) enum Way {
    Span(Span),
    /// A spline, at a point on it.
    Along(Rc<Spline>, usize),
}

/// The sum of the measures, each times its factor, is `value`.
#[derive(Clone, Debug)]
pub(super) struct Law {
    pub(super) parts: Vec<(f64, Measure)>,
    pub(super) value: f64,
}

/// What a point can be past the end of a spline, in mm, and count as on it.
const PAST: f64 = 1e-9;

/// How far a law is from true at most, in mm, where it counts as true whatever rounding did to a sketch
/// that was saved.
const TRUE: f64 = 1e-5;

/// A law so simple that numbers become one, or are known.
pub(super) enum Tie {
    Same(Var, Var),
    Known(Var, f64),
}

pub(super) fn point(x: &[f64], p: usize) -> Vec2 {
    Vec2::new(x[2 * p], x[2 * p + 1])
}

pub(super) fn vector(x: &[f64], (a, b): Span) -> Vec2 {
    point(x, b) - point(x, a)
}

impl Way {
    /// The vector in the direction, and where on a spline that is. None where the spline is none.
    pub(super) fn at(&self, x: &[f64]) -> (Vec2, Option<Place<'_>>) {
        match self {
            Way::Span(span) => (vector(x, *span), None),
            Way::Along(spline, p) => {
                let place = spline.at(x, spline.spot(*p));
                (place.as_ref().map_or(Vec2::ZERO, |p| p.ders[1]), place)
            }
        }
    }

    /// How many points its spline has.
    pub(super) fn size(&self) -> usize {
        match self {
            Way::Span(_) => 0,
            Way::Along(spline, _) => spline.points.len(),
        }
    }

    /// Tells `pull` how fast something grows with each point, which grows as `g` says with the
    /// vector that [`Way::at`] gave.
    fn pull(&self, x: &[f64], place: Option<Place>, g: Vec2, pull: &mut impl FnMut(usize, Vec2)) {
        match self {
            Way::Span(span) => {
                pull(span.0, -g);
                pull(span.1, g);
            }
            Way::Along(spline, p) => {
                follow(x, spline, *p, place, [Vec2::ZERO, g, Vec2::ZERO], pull)
            }
        }
    }
}

/// [`Place::pull`], naming always the same points: also `p`, by which the place is known, and also
/// where there is no place.
fn follow(
    x: &[f64],
    spline: &Spline,
    p: usize,
    place: Option<Place>,
    with: [Vec2; 3],
    pull: &mut impl FnMut(usize, Vec2),
) {
    pull(p, Vec2::ZERO);
    match place {
        Some(place) => place.pull(x, with, pull),
        None => spline.points.iter().for_each(|&p| pull(p, Vec2::ZERO)),
    }
}

fn along(x: &[f64], span: Span) -> (Vec2, f64) {
    unit(vector(x, span))
}

/// How far `q` lies to the left of the direction at a place on a spline, and how far along it, with
/// what is square to that direction and how fast it turns with the vector it is of.
fn beside(q: Vec2, place: &Place) -> (f64, f64, Vec2, f64) {
    let off = q - place.ders[0];
    let (u, speed) = unit(place.ders[1]);
    let turn = if speed > 0.0 { 1.0 / speed } else { 0.0 };
    (u.perp().dot(off), u.dot(off), u.perp(), turn)
}

/// The direction and the length of a vector; some direction where it has none.
pub(super) fn unit(d: Vec2) -> (Vec2, f64) {
    let length = d.norm();
    if length > 0.0 {
        (d / length, length)
    } else {
        (Vec2::new(1.0, 0.0), 0.0)
    }
}

impl Measure {
    /// The measure at `x`, telling `slope` how fast it grows with each number it is about, always
    /// the same ones.
    fn read(&self, x: &[f64], slope: &mut impl FnMut(Var, f64)) -> f64 {
        let mut pull = |p: usize, g: Vec2| {
            slope(2 * p, g.x);
            slope(2 * p + 1, g.y);
        };
        match *self {
            Measure::Off(p, ref spline) => {
                let Some(place) = spline.at(x, Spot::Foot(p)) else {
                    follow(x, spline, p, None, [Vec2::ZERO; 3], &mut pull);
                    return LIMIT;
                };
                let (off, along, n, turn) = beside(point(x, p), &place);
                let (off, u, turn) = match place.foot.is_some() && along.abs() > 1e-9 {
                    // Where the spline stops, in a cusp, the way to a point can also be along it.
                    true => {
                        let (u, far) = unit(point(x, p) - place.ders[0]);
                        (far, u, Vec2::ZERO)
                    }
                    false => (off, n, n * -(along * turn)),
                };
                pull(p, u);
                follow(x, spline, p, Some(place), [-u, turn, Vec2::ZERO], &mut pull);
                off
            }
            Measure::Past(p, ref spline, held) => {
                let near = || spline.nearest(x, point(x, p))?.end;
                let place = held
                    .or_else(near)
                    .and_then(|end| Some((end, spline.at(x, spline.at_end(end))?)));
                if let Some((end, place)) = place {
                    let (off, along, n, turn) = beside(point(x, p), &place);
                    let (way, far) = unit(point(x, p) - place.ders[0]);
                    let (past, u, turn) = match held {
                        Some(_) => (end * along, n.perp() * -end, n * (end * off * turn)),
                        None => (far, way, Vec2::ZERO),
                    };
                    if held.is_some() || past > PAST {
                        pull(p, u);
                        follow(x, spline, p, Some(place), [-u, turn, Vec2::ZERO], &mut pull);
                        return past;
                    }
                }
                follow(x, spline, p, None, [Vec2::ZERO; 3], &mut pull);
                0.0
            }
            Measure::Bend(ref curves) => {
                let bends = curves.iter().map(|curve| match curve {
                    (times, Bend::Round(r)) => (times / x[*r], 1.0, None),
                    (times, Bend::Along(spline, p)) => {
                        let place = spline.at(x, spline.spot(*p));
                        let [_, d1, d2] = place.as_ref().map_or([Vec2::ZERO; 3], |p| p.ders);
                        let speed = d1.norm();
                        (times * d1.cross(d2) / (speed * speed * speed), speed, place)
                    }
                });
                let bends: Vec<_> = bends.collect();
                let whole = bends.iter().all(|b| b.1 > 0.0);
                let splines = bends.iter().filter(|b| b.2.is_some()).count();
                let sum: f64 = bends.iter().map(|b| b.0).sum();
                let speeds: f64 = bends.iter().map(|b| b.1).product();
                let (power, size) = match splines {
                    1 => (2.0, speeds * speeds),
                    _ => (1.0, speeds),
                };
                for ((times, curve), (bend, speed, place)) in curves.iter().zip(bends) {
                    match (curve, place) {
                        (Bend::Round(r), _) => slope(*r, -bend * size / x[*r]),
                        (Bend::Along(spline, p), Some(place)) if whole => {
                            let [_, d1, d2] = place.ders;
                            let times = times * size / (speed * speed * speed);
                            let along = (power * sum - 3.0 * bend) * size / (speed * speed);
                            let with = [
                                Vec2::ZERO,
                                d2.perp() * -times + d1 * along,
                                d1.perp() * times,
                            ];
                            follow(x, spline, *p, Some(place), with, &mut |p, g| {
                                slope(2 * p, g.x);
                                slope(2 * p + 1, g.y);
                            });
                        }
                        (Bend::Along(spline, p), _) => {
                            follow(x, spline, *p, None, [Vec2::ZERO; 3], &mut |p, _| {
                                slope(2 * p, 0.0);
                                slope(2 * p + 1, 0.0);
                            });
                        }
                    }
                }
                if whole { sum * size } else { LIMIT }
            }
            Measure::Number(v) => {
                slope(v, 1.0);
                x[v]
            }
            Measure::Length(ref way) => {
                let (vector, place) = way.at(x);
                let (u, length) = unit(vector);
                way.pull(x, place, u, &mut pull);
                length
            }
            Measure::Reach(from, p) => {
                let (u, length) = unit(point(x, p) - from);
                pull(p, u);
                length
            }
            Measure::Beside(p, line) => {
                let (u, length) = along(x, line);
                let (n, w) = (u.perp(), point(x, p) - point(x, line.0));
                let t = if length > 0.0 { u.dot(w) / length } else { 0.0 };
                pull(p, n);
                pull(line.0, n * (t - 1.0));
                pull(line.1, n * -t);
                n.dot(w)
            }
            Measure::Along(span, line) => {
                let (u, length) = along(x, line);
                let (n, w) = (u.perp(), vector(x, span));
                let lever = if length > 0.0 { n.dot(w) / length } else { 0.0 };
                pull(span.0, -u);
                pull(span.1, u);
                pull(line.0, n * -lever);
                pull(line.1, n * lever);
                u.dot(w)
            }
            Measure::Swing {
                ref from,
                ref to,
                by,
                arm,
            } => {
                let (to_vector, to_place) = to.at(x);
                let (u, length) = unit(to_vector);
                let from = from.as_ref().map(|way| (way, way.at(x)));
                let first = Vec2::new(1.0, 0.0);
                let (v, other) = from.as_ref().map_or((first, 0.0), |from| unit(from.1.0));
                let aim = v * by.x + v.perp() * by.y;
                let (cos, sin) = (aim.dot(u), aim.cross(u));
                // Twice the sine of half the angle, which needs no trigonometry.
                let swing = if cos > 0.0 {
                    sin * (2.0 / (1.0 + cos)).sqrt()
                } else {
                    (2.0 * (1.0 - cos)).sqrt().copysign(sin)
                };
                // Past a right angle steeper than it is, so that a step goes no farther than the span is
                // long: it would fly off, and in the opposite direction, where it is flat, stay.
                let rate = arm
                    * match cos > 0.0 {
                        true => (0.5 * (1.0 + cos)).sqrt(),
                        false => swing.abs(),
                    };
                let lever = |length: f64| if length > 0.0 { rate / length } else { 0.0 };
                to.pull(x, to_place, u.perp() * lever(length), &mut pull);
                if let Some((way, (_, place))) = from {
                    way.pull(x, place, v.perp() * -lever(other), &mut pull);
                }
                arm * swing
            }
        }
    }
}

impl Law {
    pub(super) fn new(parts: Vec<(f64, Measure)>, value: f64) -> Law {
        Law { parts, value }
    }

    /// How far it is from true at `x`, telling `slope` how fast that grows with each number, which
    /// may be named more than once.
    pub(super) fn read(&self, x: &[f64], mut slope: impl FnMut(Var, f64)) -> f64 {
        let sum: f64 = self
            .parts
            .iter()
            .map(|(k, m)| k * m.read(x, &mut |v, g| slope(v, k * g)))
            .sum();
        sum - self.value
    }

    pub(super) fn off(&self, x: &[f64]) -> f64 {
        self.read(x, |_, _| ()).abs()
    }

    /// About how many multiplications [`Law::read`] takes.
    pub(super) fn cost(&self) -> usize {
        let splines = self.parts.iter().map(|(_, m)| match m {
            Measure::Off(_, s) | Measure::Past(_, s, _) => s.points.len(),
            Measure::Bend(curves) => {
                let size = |curve: &(f64, Bend)| match &curve.1 {
                    Bend::Round(_) => 0,
                    Bend::Along(spline, _) => spline.points.len(),
                };
                curves.iter().map(size).sum()
            }
            Measure::Length(way) => way.size(),
            Measure::Swing { from, to, .. } => to.size() + from.as_ref().map_or(0, Way::size),
            _ => 0,
        });
        400 + 300 * splines.sum::<usize>()
    }

    /// What it says points in one direction.
    pub(super) fn ways(&self) -> impl Iterator<Item = &Way> {
        let ways = self.parts.iter().map(|(_, measure)| match measure {
            Measure::Swing { from, to, .. } => [from.as_ref(), Some(to)],
            _ => [None, None],
        });
        ways.flatten().flatten()
    }

    /// Whether it says only that something is not past the end of a spline, which it does not say to
    /// what is not: at one side of it there is no slope.
    pub(super) fn is_limit(&self) -> bool {
        matches!(self.parts[..], [(_, Measure::Past(_, _, None))])
    }

    /// For a limit that `x` is past, the law that holds it at that end.
    pub(super) fn at_the_end(&self, x: &[f64]) -> Option<Law> {
        let [(k, Measure::Past(p, spline, None))] = &self.parts[..] else {
            return None;
        };
        let end = (self.off(x) > 0.0)
            .then(|| spline.nearest(x, point(x, *p)))??
            .end;
        let measure = Measure::Past(*p, spline.clone(), end);
        Some(Law::new(vec![(*k, measure)], self.value))
    }

    pub(super) fn tie(&self) -> Option<Tie> {
        match self.parts[..] {
            [(k, Measure::Number(a))] => Some(Tie::Known(a, self.value / k)),
            [(k, Measure::Number(a)), (l, Measure::Number(b))] if k == -l && self.value == 0.0 => {
                Some(Tie::Same(a, b))
            }
            _ => None,
        }
    }
}

/// What a rule can be about.
#[derive(Clone)]
pub(super) enum Thing {
    Point(usize),
    Line(Span),
    /// A circle or an arc: its centre and its radius.
    Round(usize, Var),
    Bent(Rc<Spline>),
}

impl Thing {
    /// What gives the direction of a curve at point `p` on it, and whether that is square to it.
    fn way(&self, p: usize) -> Option<(Way, bool)> {
        match self {
            Thing::Point(_) => None,
            Thing::Line(span) => Some((Way::Span(*span), false)),
            Thing::Round(c, _) => Some((Way::Span((*c, p)), true)),
            Thing::Bent(spline) => Some((Way::Along(spline.clone(), p), false)),
        }
    }

    /// The laws that a point is on it.
    fn holds(&self, p: usize) -> Vec<Law> {
        let one = |measure| Law::new(vec![(1.0, measure)], 0.0);
        match self {
            Thing::Point(_) => Vec::new(),
            Thing::Line(span) => vec![one(Measure::Beside(p, *span))],
            Thing::Round(c, r) => vec![on_circle(p, *c, *r)],
            Thing::Bent(spline) => {
                let mut out = vec![one(Measure::Off(p, spline.clone()))];
                if !spline.closed {
                    out.push(one(Measure::Past(p, spline.clone(), None)));
                }
                out
            }
        }
    }

    /// How far `q` is from the curve, and the direction of that at the place it is nearest to.
    pub(super) fn beside(&self, x: &[f64], q: Vec2) -> Option<(f64, Vec2)> {
        match self {
            Thing::Point(_) => None,
            Thing::Line(span) => {
                let (u, _) = along(x, *span);
                Some((u.cross(q - point(x, span.0)), u))
            }
            Thing::Round(c, r) => {
                let (u, far) = unit(q - point(x, *c));
                (far > 0.0).then_some((far - x[*r], u.perp()))
            }
            Thing::Bent(spline) => {
                let mut place = spline.nearest(x, q)?;
                if let Some(end) = place.end {
                    place = spline.at(x, spline.at_end(end))?;
                }
                Some((q.dist(place.ders[0]), unit(place.ders[1]).0))
            }
        }
    }
}

/// The equations of a sketch. Sides, senses and directions are taken from how it is now.
pub(super) struct Laws<'a> {
    sketch: &'a Sketch,
    /// The numbers as they are now.
    pub(super) start: Vec<f64>,
    /// For each curve the number that is its radius, where it has one.
    pub(super) radii: Vec<Option<Var>>,
    /// The splines among the curves.
    splines: Vec<Option<Rc<Spline>>>,
    pub(super) contacts: Vec<Contact>,
    /// One point of each set that is to be one point.
    first: Vec<usize>,
    /// For each curve the points on it, its own ends first.
    on: Vec<Vec<usize>>,
}

impl<'a> Laws<'a> {
    /// Refuses a sketch that means nothing.
    pub(super) fn new(sketch: &'a Sketch) -> Result<Laws<'a>> {
        let known = |p: usize| match p < sketch.points.len() {
            true => Ok(()),
            false => invalid(format!("there is no point {p}")),
        };
        let mut start = Vec::with_capacity(2 * sketch.points.len() + sketch.curves.len());
        for (k, p) in sketch.points.iter().enumerate() {
            if !(p.x.abs() <= LIMIT && p.y.abs() <= LIMIT) {
                return invalid(format!("point {k} is not within {LIMIT} mm"));
            }
            start.extend([p.x, p.y]);
        }
        sketch.still.iter().try_for_each(|&p| known(p))?;
        let mut radii = Vec::with_capacity(sketch.curves.len());
        let mut splines = Vec::with_capacity(sketch.curves.len());
        for (k, curve) in sketch.curves.iter().enumerate() {
            let far = |a: usize, b: usize| (sketch.points[a] - sketch.points[b]).norm();
            let spline = Spline::of(curve)?;
            let (sizes, radius) = match *curve {
                Curve::Fit { .. } | Curve::Control { .. } => {
                    let spline = spline.iter();
                    spline
                        .clone()
                        .flat_map(|s| &s.points)
                        .try_for_each(|&p| known(p))?;
                    let steps = spline.flat_map(|s| s.steps()).map(|(a, b)| far(a, b));
                    ([steps.fold(f64::INFINITY, f64::min); 2], None)
                }
                Curve::Line { from, to } => {
                    [from, to].into_iter().try_for_each(known)?;
                    ([far(from, to); 2], None)
                }
                Curve::Circle { centre, radius } => {
                    known(centre)?;
                    ([radius; 2], Some(radius))
                }
                Curve::Arc { centre, from, to } => {
                    [centre, from, to].into_iter().try_for_each(known)?;
                    let radius = 0.5 * (far(centre, from) + far(centre, to));
                    let least = far(centre, from).min(far(centre, to));
                    ([least, far(from, to)], Some(radius))
                }
            };
            if !(sizes.iter().all(|&s| s > NOTHING) && radius.is_none_or(|r| r <= LIMIT)) {
                return invalid(format!(
                    "curve {k} has no size, or a radius past {LIMIT} mm"
                ));
            }
            radii.push(radius);
            splines.push(spline.map(Rc::new));
        }
        let mut laws = Laws {
            sketch,
            start,
            radii: vec![None; radii.len()],
            splines,
            contacts: Vec::new(),
            first: (0..sketch.points.len()).collect(),
            on: Vec::new(),
        };
        laws.find_shared()?;
        let mut touching = Vec::new();
        for (k, rule) in sketch.rules.iter().enumerate() {
            if let Rule::Tangent(a, b) = *rule
                && laws.shared(rule, a, b).is_none()
                && let (Thing::Bent(spline), _) | (_, Thing::Bent(spline)) =
                    (laws.thing(a)?, laws.thing(b)?)
            {
                touching.push((k, a, b, spline));
                laws.start.extend([0.0; 2]);
            }
        }
        for (var, radius) in laws.radii.iter_mut().zip(radii) {
            *var = radius.map(|r| {
                laws.start.push(r);
                laws.start.len() - 1
            });
        }
        for (rule, a, b, spline) in touching {
            let (a, b) = (laws.thing(a)?, laws.thing(b)?);
            laws.contacts.push(Contact {
                rule,
                p: sketch.points.len() + laws.contacts.len(),
                spline,
                other: if matches!(a, Thing::Bent(_)) { b } else { a },
                sense: None,
            });
        }
        Ok(laws)
    }

    /// Puts each contact where its curves are nearest to touching.
    pub(super) fn touch(&mut self, work: &Work) -> Result<()> {
        for contact in &mut self.contacts {
            contact.sense = contact.find(work, &mut self.start, 0)?;
        }
        Ok(())
    }

    /// The numbers that are of no point and no curve, but of contacts.
    pub(super) fn of_contacts(&self) -> Range<usize> {
        let first = 2 * self.sketch.points.len();
        first..first + 2 * self.contacts.len()
    }

    fn find_shared(&mut self) -> Result<()> {
        for rule in &self.sketch.rules {
            if let Rule::Coincident(a, b) = *rule
                && let (Thing::Point(a), Thing::Point(b)) = (self.thing(a)?, self.thing(b)?)
            {
                let (a, b) = (self.first[a], self.first[b]);
                for p in self.first.iter_mut().filter(|p| **p == b) {
                    *p = a;
                }
            }
        }
        self.on = self
            .sketch
            .curves
            .iter()
            .zip(&self.splines)
            .map(|(c, spline)| match *c {
                Curve::Line { from, to } | Curve::Arc { from, to, .. } => vec![from, to],
                _ => spline.as_ref().map_or(Vec::new(), |s| s.on_it()),
            })
            .collect();
        for rule in &self.sketch.rules {
            if let Rule::Coincident(Item::Point(p), Item::Curve(k))
            | Rule::Coincident(Item::Curve(k), Item::Point(p))
            | Rule::Midpoint {
                point: Item::Point(p),
                of: Item::Curve(k),
            } = *rule
            {
                self.thing(Item::Point(p))?;
                self.thing(Item::Curve(k))?;
                self.on[k].push(p);
            }
        }
        Ok(())
    }

    fn thing(&self, item: Item) -> Result<Thing> {
        match item {
            Item::Point(p) if p < self.sketch.points.len() => Ok(Thing::Point(p)),
            Item::Curve(k) if k < self.sketch.curves.len() => Ok(match self.sketch.curves[k] {
                Curve::Line { from, to } => Thing::Line((from, to)),
                Curve::Fit { .. } | Curve::Control { .. } => match &self.splines[k] {
                    Some(spline) => Thing::Bent(spline.clone()),
                    None => return invalid(format!("there is no {item:?}")),
                },
                Curve::Circle { centre, .. } | Curve::Arc { centre, .. } => {
                    Thing::Round(centre, self.radii[k].unwrap_or_default())
                }
            }),
            _ => invalid(format!("there is no {item:?}")),
        }
    }

    /// The point that a rule of two curves is about, where they share one, as each of them names it.
    pub(super) fn shared(&self, rule: &Rule, a: Item, b: Item) -> Option<Span> {
        if let Rule::Curvature(..) = rule {
            return self.ends_of(rule, a, b).map(|[(p, _), (q, _)]| (p, q));
        }
        let (Item::Curve(j), Item::Curve(k)) = (a, b) else {
            return None;
        };
        let (of_a, of_b) = (self.thing(a).ok()?, self.thing(b).ok()?);
        let law = |(p, q)| aligned(&self.start, (&of_a, p), (&of_b, q), None);
        self.one_of(rule, (j, &self.on[j]), (k, &self.on[k]), &|both| {
            Vec::from_iter(law(both))
        })
    }

    /// The one of these points on two curves that a rule is about, as each of them names it. Where there
    /// are more, as between two curves that share both ends, it is the one at which its laws are nearest
    /// to true, and the next rule of the same kind about the same two is about the next nearest.
    fn one_of(
        &self,
        rule: &Rule,
        a: (usize, &[usize]),
        b: (usize, &[usize]),
        laws: &dyn Fn(Span) -> Vec<Law>,
    ) -> Option<Span> {
        // In one order, whichever the rule names first.
        let is_turned = a.0 > b.0;
        let (on, others) = if is_turned { (b.1, a.1) } else { (a.1, b.1) };
        let mut both: Vec<Span> = Vec::new();
        for &p in on {
            let same = |q: &&usize| self.first[**q] == self.first[p];
            if let Some(&q) = others.iter().find(same)
                && !both.iter().any(|s| self.first[s.0] == self.first[p])
            {
                both.push((p, q));
            }
        }
        if is_turned {
            both.iter_mut().for_each(|(p, q)| std::mem::swap(p, q));
        }
        if both.len() > 1 {
            // Those at which it is true keep their order, whatever rounding makes of that.
            let off = |span: &Span| {
                laws(*span)
                    .iter()
                    .fold(TRUE, |m, l| l.off(&self.start).max(m))
            };
            both.sort_by(|a, b| off(a).total_cmp(&off(b)));
        }
        let kind = std::mem::discriminant(rule);
        let before = (self.sketch.rules.iter())
            .take_while(|r| !std::ptr::eq(*r, rule))
            .filter(|r| std::mem::discriminant(*r) == kind)
            .filter(|r| r.items().iter().all(|i| rule.items().contains(i)))
            .count();
        both.get(before).or(both.last()).copied()
    }

    /// What holds whatever the rules: a point that never moves, and the ends of an arc on its circle.
    pub(super) fn own(&self) -> Vec<Law> {
        let still = self.sketch.still.iter().flat_map(|&p| self.stay(p));
        let mut out: Vec<Law> = still.collect();
        for (curve, radius) in self.sketch.curves.iter().zip(&self.radii) {
            if let (&Curve::Arc { centre, from, to }, &Some(r)) = (curve, radius) {
                out.extend([from, to].map(|p| on_circle(p, centre, r)));
            }
        }
        out
    }

    fn stay(&self, p: usize) -> [Law; 2] {
        [2 * p, 2 * p + 1].map(|v| Law::new(vec![(1.0, Measure::Number(v))], self.start[v]))
    }

    /// The law that turns a line towards level or upright by the shortest way. The two ends at one
    /// height say the same, but would shrink a steep line rather than turn it.
    pub(super) fn turning(&self, rule: &Rule) -> Option<Law> {
        let (Item::Curve(k), up) = (match *rule {
            Rule::Horizontal(a, None) => (a, false),
            Rule::Vertical(a, None) => (a, true),
            _ => return None,
        }) else {
            return None;
        };
        let Curve::Line { from, to } = self.sketch.curves[k] else {
            return None;
        };
        let d = vector(&self.start, (from, to));
        let by = match up {
            true => Vec2::new(0.0, sign(d.y)),
            false => Vec2::new(sign(d.x), 0.0),
        };
        Some(swing(&self.start, None, Way::Span((from, to)), by))
    }

    /// The equations of a rule.
    pub(super) fn of(&self, rule: &Rule) -> Result<Vec<Law>> {
        use Thing::{Bent, Line, Point, Round};
        let items = rule.items();
        let of = |k: usize| self.thing(items[k]);
        for (k, a) in items.iter().enumerate() {
            of(k)?;
            if items[..k].contains(a) {
                return invalid(format!("{rule:?} names one thing twice"));
            }
        }
        let refuse = || invalid(format!("{rule:?} does not fit what it is about"));
        let x = &self.start;
        let number = |v| (1.0, Measure::Number(v));
        let same = |a, b| Law::new(vec![number(a), (-1.0, Measure::Number(b))], 0.0);
        let one = |a: usize, b: usize| vec![same(2 * a, 2 * b), same(2 * a + 1, 2 * b + 1)];
        let beside = |p, line, value| Law::new(vec![(1.0, Measure::Beside(p, line))], value);
        let dimension = |value: f64, least: f64| match value >= least && value <= LIMIT {
            true => Ok(value),
            false => invalid(format!("{rule:?} has a value that cannot be")),
        };
        // Both ends of the shorter line beside the longer one.
        let both = |a: Span, b: Span, value: f64| {
            let (a, b) = match vector(x, a).norm() < vector(x, b).norm() {
                true => (b, a),
                false => (a, b),
            };
            let now =
                beside(b.0, a, 0.0).read(x, |_, _| ()) + beside(b.1, a, 0.0).read(x, |_, _| ());
            [b.0, b.1].map(|p| beside(p, a, sign(now) * value)).to_vec()
        };
        Ok(match *rule {
            Rule::Coincident(..) => match (of(0)?, of(1)?) {
                (Point(a), Point(b)) => one(a, b),
                (Point(p), curve) | (curve, Point(p)) => curve.holds(p),
                _ => return refuse(),
            },
            Rule::Horizontal(_, b) | Rule::Vertical(_, b) => {
                let axis = usize::from(matches!(rule, Rule::Horizontal(..)));
                match (of(0)?, b.map(|_| of(1)).transpose()?) {
                    (Line((a, b)), None) | (Point(a), Some(Point(b))) => {
                        vec![same(2 * a + axis, 2 * b + axis)]
                    }
                    _ => return refuse(),
                }
            }
            Rule::Parallel(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => {
                    let way = sign(vector(x, a).dot(vector(x, b)));
                    vec![swing(
                        x,
                        Some(Way::Span(a)),
                        Way::Span(b),
                        Vec2::new(way, 0.0),
                    )]
                }
                _ => return refuse(),
            },
            Rule::Perpendicular(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => {
                    let way = sign(vector(x, a).cross(vector(x, b)));
                    vec![swing(
                        x,
                        Some(Way::Span(a)),
                        Way::Span(b),
                        Vec2::new(0.0, way),
                    )]
                }
                _ => return refuse(),
            },
            Rule::Angle { degrees, .. } => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => {
                    dimension(degrees, 0.0)?;
                    if degrees > 180.0 {
                        return invalid(format!("{rule:?} is past 180 degrees"));
                    }
                    let (a, b) = self.leaving(a, b);
                    let way = sign(vector(x, a).cross(vector(x, b)));
                    let by = direction(degrees);
                    vec![swing(
                        x,
                        Some(Way::Span(a)),
                        Way::Span(b),
                        Vec2::new(by.x, way * by.y),
                    )]
                }
                _ => return refuse(),
            },
            Rule::Collinear(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => both(a, b, 0.0),
                _ => return refuse(),
            },
            Rule::Tangent(a, b) => match (of(0)?, of(1)?, self.shared(rule, a, b)) {
                (Point(_), ..) | (_, Point(_), _) | (Line(_), Line(_), _) => return refuse(),
                (a, b, Some((p, q))) => {
                    aligned(x, (&a, p), (&b, q), None).map_or_else(refuse, |law| Ok(vec![law]))?
                }
                (Line(l), Round(c, r), None) | (Round(c, r), Line(l), None) => {
                    let side = sign(beside(c, l, 0.0).read(x, |_, _| ()));
                    let parts = vec![(1.0, Measure::Beside(c, l)), (-side, Measure::Number(r))];
                    vec![Law::new(parts, 0.0)]
                }
                (Round(c, r), Round(d, s), None) => {
                    let far = vector(x, (c, d)).norm();
                    let (sum, difference) = (x[r] + x[s], x[r] - x[s]);
                    let (r_sign, s_sign) = match (far - sum).abs() <= (far - difference.abs()).abs()
                    {
                        true => (-1.0, -1.0),
                        false => (-sign(difference), sign(difference)),
                    };
                    let radii = [(r_sign, Measure::Number(r)), (s_sign, Measure::Number(s))];
                    let mut parts = vec![(1.0, Measure::Length(Way::Span((c, d))))];
                    parts.extend(radii);
                    vec![Law::new(parts, 0.0)]
                }
                // The contact is a point on both, at which they are tangent.
                (a, b, None) => {
                    let here = |c: &&Contact| std::ptr::eq(&self.sketch.rules[c.rule], rule);
                    let Some(c) = self.contacts.iter().find(here).map(|c| c.p) else {
                        return refuse();
                    };
                    let tangent = aligned(x, (&a, c), (&b, c), None);
                    a.holds(c)
                        .into_iter()
                        .chain(b.holds(c))
                        .chain(tangent)
                        .collect()
                }
            },
            Rule::Curvature(a, b) => {
                let ends = self.ends_of(rule, a, b);
                let laws = ends.and_then(|ends| self.curvature(a, b, ends));
                laws.map_or_else(refuse, Ok)?
            }
            Rule::Equal(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => {
                    let parts = vec![
                        (1.0, Measure::Length(Way::Span(a))),
                        (-1.0, Measure::Length(Way::Span(b))),
                    ];
                    vec![Law::new(parts, 0.0)]
                }
                (Round(_, r), Round(_, s)) => vec![same(r, s)],
                _ => return refuse(),
            },
            Rule::Concentric(..) => match (of(0)?, of(1)?) {
                (Round(a, _), Round(b, _)) => one(a, b),
                _ => return refuse(),
            },
            Rule::Midpoint { .. } => match (of(0)?, of(1)?) {
                (Point(p), Line((a, b))) => [0, 1]
                    .map(|k| {
                        let half = |p| (-0.5, Measure::Number(2 * p + k));
                        Law::new(vec![number(2 * p + k), half(a), half(b)], 0.0)
                    })
                    .to_vec(),
                _ => return refuse(),
            },
            Rule::Symmetric { a, b, .. } => {
                let Line(over) = of(2)? else {
                    return refuse();
                };
                self.mirrored((a, of(0)?), (b, of(1)?), over)
                    .map_or_else(refuse, Ok)?
            }
            Rule::Fix(a) => match (a, of(0)?) {
                (_, Point(p)) => self.stay(p).to_vec(),
                (_, Line((a, b))) => [a, b].map(|p| self.stay(p)).concat(),
                (_, Bent(s)) => s.points.iter().flat_map(|&p| self.stay(p)).collect(),
                (Item::Curve(k), Round(c, r)) => {
                    let mut out = self.stay(c).to_vec();
                    match self.sketch.curves[k] {
                        Curve::Arc { from, to, .. } => {
                            out.extend([from, to].into_iter().flat_map(|p| self.stay(p)));
                        }
                        _ => out.push(Law::new(vec![number(r)], x[r])),
                    }
                    out
                }
                _ => return refuse(),
            },
            Rule::Distance {
                b, along, value, ..
            } => match (of(0)?, b.map(|_| of(1)).transpose()?, along) {
                (Line(span), None, None) => {
                    vec![Law::new(
                        vec![(1.0, Measure::Length(Way::Span(span)))],
                        dimension(value, NOTHING)?,
                    )]
                }
                (Point(a), Some(Point(b)), None) => {
                    vec![Law::new(
                        vec![(1.0, Measure::Length(Way::Span((a, b))))],
                        dimension(value, NOTHING)?,
                    )]
                }
                (Line((a, b)), None, Some(axis)) | (Point(a), Some(Point(b)), Some(axis)) => {
                    let k = usize::from(axis == Axis::V);
                    let (a, b) = (2 * a + k, 2 * b + k);
                    let way = sign(x[b] - x[a]);
                    let parts = vec![(way, Measure::Number(b)), (-way, Measure::Number(a))];
                    vec![Law::new(parts, dimension(value, 0.0)?)]
                }
                (Point(p), Some(Line(l)), None) | (Line(l), Some(Point(p)), None) => {
                    let side = sign(beside(p, l, 0.0).read(x, |_, _| ()));
                    vec![beside(p, l, side * dimension(value, 0.0)?)]
                }
                (Line(a), Some(Line(b)), None) => both(a, b, dimension(value, 0.0)?),
                _ => return refuse(),
            },
            Rule::Radius { value, .. } | Rule::Diameter { value, .. } => {
                let Round(_, r) = of(0)? else {
                    return refuse();
                };
                let whole = matches!(rule, Rule::Diameter { .. });
                let times = if whole { 2.0 } else { 1.0 };
                let value = dimension(value, NOTHING)?;
                vec![Law::new(vec![(times, Measure::Number(r))], value)]
            }
        })
    }

    /// The splines that rules bend at an end, with the rule, and whether that is where they stop.
    pub(super) fn bent(&self) -> impl Iterator<Item = (usize, Rc<Spline>, bool)> {
        let rules = self.sketch.rules.iter().enumerate();
        rules.flat_map(|(k, rule)| match *rule {
            Rule::Curvature(a, b) => self.ends_of(rule, a, b).map_or(Vec::new(), |ends| {
                let bent = [(a, ends[0]), (b, ends[1])].into_iter();
                bent.filter_map(|(item, (p, of))| match self.thing(item) {
                    Ok(Thing::Bent(spline)) => Some((k, spline, p == of.1)),
                    _ => None,
                })
                .collect()
            }),
            _ => Vec::new(),
        })
    }

    /// The end that two curves share, as each of them names it, with both ends of that curve.
    fn ends_of(&self, rule: &Rule, a: Item, b: Item) -> Option<[(usize, Span); 2]> {
        let (Item::Curve(j), Item::Curve(k)) = (a, b) else {
            return None;
        };
        let ends = |k: usize| match (&self.sketch.curves[k], &self.splines[k]) {
            (&Curve::Line { from, to } | &Curve::Arc { from, to, .. }, _) => Some((from, to)),
            (_, spline) => spline.as_ref()?.ends(),
        };
        let (of_a, of_b) = (ends(j)?, ends(k)?);
        let laws = |(p, q)| {
            let laws = self.curvature(a, b, [(p, of_a), (q, of_b)]);
            laws.unwrap_or_default()
        };
        let on = [[of_a.0, of_a.1], [of_b.0, of_b.1]];
        let (p, q) = self.one_of(rule, (j, &on[0]), (k, &on[1]), &laws)?;
        Some([(p, of_a), (q, of_b)])
    }

    /// The laws that two curves go on in each other at these ends: in the same direction, and with the
    /// same bend.
    fn curvature(&self, a: Item, b: Item, ends: [(usize, Span); 2]) -> Option<Vec<Law>> {
        let [(p, of_a), (q, of_b)] = ends;
        let (a, b) = (self.thing(a).ok()?, self.thing(b).ok()?);
        // Whether it starts there, 1, or stops there, -1.
        let leaves = |end, (from, _): Span| if end == from { 1.0 } else { -1.0 };
        let (from_a, from_b) = (leaves(p, of_a), leaves(q, of_b));
        let bend = |thing: &Thing, p, times| match thing {
            Thing::Bent(spline) => Some((times, Bend::Along(spline.clone(), p))),
            Thing::Round(_, r) => Some((times, Bend::Round(*r))),
            _ => None,
        };
        let bends = [bend(&a, p, from_a), bend(&b, q, from_b)];
        let bends: Vec<_> = bends.into_iter().flatten().collect();
        if !bends.iter().any(|b| matches!(b.1, Bend::Along(..))) {
            return None;
        }
        Some(vec![
            aligned(&self.start, (&a, p), (&b, q), Some(-from_a * from_b))?,
            Law::new(vec![(1.0, Measure::Bend(bends))], 0.0),
        ])
    }

    /// Two lines as rays from the end they share, or as they are drawn.
    fn leaving(&self, a: Span, b: Span) -> (Span, Span) {
        let turned = |(p, q): Span| (q, p);
        for a in [a, turned(a)] {
            for b in [b, turned(b)] {
                if self.first[a.0] == self.first[b.0] {
                    return (a, b);
                }
            }
        }
        (a, b)
    }

    /// The laws that make two things of one kind each other's mirror image.
    fn mirrored(&self, a: (Item, Thing), b: (Item, Thing), over: Span) -> Option<Vec<Law>> {
        let x = &self.start;
        let pair = |p: usize, q: usize| {
            let middle = [p, q].map(|p| (0.5, Measure::Beside(p, over)));
            let square = vec![(1.0, Measure::Along((p, q), over))];
            [Law::new(middle.to_vec(), 0.0), Law::new(square, 0.0)]
        };
        let off = |p, q| pair(p, q).iter().map(|l| l.off(x)).sum::<f64>();
        Some(match (a, b) {
            ((_, Thing::Point(p)), (_, Thing::Point(q))) => pair(p, q).to_vec(),
            ((_, Thing::Line(a)), (_, Thing::Line(b))) => {
                let (c, d) = match off(a.0, b.0) + off(a.1, b.1) <= off(a.0, b.1) + off(a.1, b.0) {
                    true => (b.0, b.1),
                    false => (b.1, b.0),
                };
                [pair(a.0, c), pair(a.1, d)].concat()
            }
            ((Item::Curve(j), Thing::Round(c, r)), (Item::Curve(k), Thing::Round(d, s))) => {
                let mut out = pair(c, d).to_vec();
                match (&self.sketch.curves[j], &self.sketch.curves[k]) {
                    (Curve::Circle { .. }, Curve::Circle { .. }) => {
                        let parts = vec![(1.0, Measure::Number(r)), (-1.0, Measure::Number(s))];
                        out.push(Law::new(parts, 0.0));
                    }
                    // A mirror turns an arc round, so it starts where the other ends.
                    (&Curve::Arc { from, to, .. }, &Curve::Arc { from: f, to: t, .. }) => {
                        out.extend([pair(from, t), pair(to, f)].concat());
                    }
                    _ => return None,
                }
                out
            }
            ((_, Thing::Bent(a)), (_, Thing::Bent(b)))
                if (a.fit, a.closed, a.points.len()) == (b.fit, b.closed, b.points.len()) =>
            {
                // A closed one can start anywhere, so it is taken from the point that is nearest.
                let (closed, a, mut b) = (a.closed, &a.points, b.points.clone());
                if closed {
                    let near = |&k: &usize, &l: &usize| off(a[0], b[k]).total_cmp(&off(a[0], b[l]));
                    let first = (0..b.len()).min_by(near)?;
                    b.rotate_left(first);
                }
                let mut back = b.clone();
                back.reverse();
                if closed {
                    back.rotate_right(1);
                }
                let sum = |b: &[usize]| a.iter().zip(b).map(|(&p, &q)| off(p, q)).sum::<f64>();
                let b = if sum(&back) < sum(&b) { back } else { b };
                a.iter().zip(b).flat_map(|(&p, q)| pair(p, q)).collect()
            }
            _ => return None,
        })
    }
}

/// The law that curve `a` at point `p` on it and curve `b` at point `q` on it have one direction, or
/// opposite ones: as `sense` says with 1 or -1, or as it nearly is now.
fn aligned(
    x: &[f64],
    (a, p): (&Thing, usize),
    (b, q): (&Thing, usize),
    sense: Option<f64>,
) -> Option<Law> {
    // The radius of a circle is square to it.
    let ((from, square), (to, both)) = match (a.way(p)?, b.way(q)?) {
        (a, b) if b.1 && !a.1 => (b, a),
        (a, b) => (a, b),
    };
    let (u, v) = (from.at(x).0, to.at(x).0);
    let by = match square == both {
        true => Vec2::new(sense.unwrap_or(sign(u.dot(v))), 0.0),
        false => Vec2::new(0.0, sense.unwrap_or(sign(u.cross(v)))),
    };
    Some(swing(x, Some(from), to, by))
}

fn on_circle(p: usize, centre: usize, radius: Var) -> Law {
    let parts = vec![
        (1.0, Measure::Length(Way::Span((centre, p)))),
        (-1.0, Measure::Number(radius)),
    ];
    Law::new(parts, 0.0)
}

/// The law that `to` points as `from` does, or the first axis, turned by the angle with cosine and
/// sine `by`.
fn swing(x: &[f64], from: Option<Way>, to: Way, by: Vec2) -> Law {
    let length = |way: &Way| way.at(x).0.norm();
    // One that has no length yet is to have one, so the law does not count for nothing.
    let arm = (length(&to) * length(from.as_ref().unwrap_or(&to)))
        .sqrt()
        .max(1.0);
    let measure = Measure::Swing { from, to, by, arm };
    Law::new(vec![(1.0, measure)], 0.0)
}

pub(super) fn sign(x: f64) -> f64 {
    if x < 0.0 { -1.0 } else { 1.0 }
}

/// The cosine and sine of an angle from 0 to 180 degrees, by their series: a platform's own differ
/// from one to the next in the last bit.
pub(super) fn direction(degrees: f64) -> Vec2 {
    let quarters = (degrees / 90.0).round();
    let x = (degrees - 90.0 * quarters) * (std::f64::consts::PI / 180.0);
    let series = |first: f64, from: i32| {
        (0..9)
            .scan(first, |term, k| {
                let out = *term;
                let n = f64::from(2 * k + from);
                *term *= -x * x / (n * (n + 1.0));
                Some(out)
            })
            .sum::<f64>()
    };
    let u = Vec2::new(series(1.0, 1), series(x, 2));
    match quarters as u8 {
        0 => u,
        1 => u.perp(),
        _ => -u,
    }
}
