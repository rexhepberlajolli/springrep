//! The rules of a sketch as equations. A law says what a sum of measures has to come to, in mm, and
//! gives its slope along every number of the sketch. A new kind of curve brings measures of its own.

use std::rc::Rc;

use super::{
    Axis, Curve, Item, LIMIT, NOTHING, Rule, Sketch,
    spline::{Place, Spline, Spot},
};
use crate::{Result, error::invalid, math::Vec2};

/// A number of a sketch: `2p` and `2p + 1` are the coordinates of point `p`, then comes a radius for
/// each curve that has one.
pub(super) type Var = usize;

/// From one point to another.
pub(super) type Span = (usize, usize);

#[derive(Clone, Debug)]
pub(super) enum Measure {
    Number(Var),
    Length(Span),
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
        from: Option<Span>,
        to: Span,
        by: Vec2,
        arm: f64,
    },
    /// How far a point lies to the left of a spline, or past an end of what that goes on in.
    Off(usize, Rc<Spline>),
    /// How far a point is from the end of a spline, when it is nearest to what is past that, and else
    /// nothing. With 1 or -1, how far it is past that end in the direction there.
    Past(usize, Rc<Spline>, Option<f64>),
}

/// The sum of the measures, each times its factor, is `value`.
#[derive(Clone, Debug)]
pub(super) struct Law {
    pub(super) parts: Vec<(f64, Measure)>,
    pub(super) value: f64,
}

/// What a point can be past the end of a spline, in mm, and count as on it.
const PAST: f64 = 1e-9;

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
fn unit(d: Vec2) -> (Vec2, f64) {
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
            Measure::Number(v) => {
                slope(v, 1.0);
                x[v]
            }
            Measure::Length(span) => {
                let (u, length) = along(x, span);
                pull(span.0, -u);
                pull(span.1, u);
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
            Measure::Swing { from, to, by, arm } => {
                let (u, length) = along(x, to);
                let (v, other) = from.map_or((Vec2::new(1.0, 0.0), 0.0), |s| along(x, s));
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
                let g = u.perp() * lever(length);
                pull(to.0, -g);
                pull(to.1, g);
                if let Some(from) = from {
                    let g = v.perp() * lever(other);
                    pull(from.0, g);
                    pull(from.1, -g);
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
            _ => 0,
        });
        400 + 300 * splines.sum::<usize>()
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
enum Thing {
    Point(usize),
    Line(Span),
    /// A circle or an arc: its centre and its radius.
    Round(usize, Var),
    Bent(Rc<Spline>),
}

impl Thing {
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
            radii.push(radius.map(|r| {
                start.push(r);
                start.len() - 1
            }));
            splines.push(spline.map(Rc::new));
        }
        let mut laws = Laws {
            sketch,
            start,
            radii,
            splines,
            first: (0..sketch.points.len()).collect(),
            on: Vec::new(),
        };
        laws.find_shared()?;
        Ok(laws)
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
            .map(|c| match *c {
                Curve::Line { from, to } | Curve::Arc { from, to, .. } => vec![from, to],
                _ => Vec::new(),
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

    /// A point on both curves, as each of them names it.
    fn shared(&self, a: Item, b: Item) -> Option<Span> {
        let (Item::Curve(a), Item::Curve(b)) = (a, b) else {
            return None;
        };
        self.on[a].iter().find_map(|&p| {
            let same = |q: &&usize| self.first[**q] == self.first[p];
            self.on[b].iter().find(same).map(|&q| (p, q))
        })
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
        Some(swing(&self.start, None, (from, to), by))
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
                    vec![swing(x, Some(a), b, Vec2::new(way, 0.0))]
                }
                _ => return refuse(),
            },
            Rule::Perpendicular(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => {
                    let way = sign(vector(x, a).cross(vector(x, b)));
                    vec![swing(x, Some(a), b, Vec2::new(0.0, way))]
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
                    vec![swing(x, Some(a), b, Vec2::new(by.x, way * by.y))]
                }
                _ => return refuse(),
            },
            Rule::Collinear(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => both(a, b, 0.0),
                _ => return refuse(),
            },
            Rule::Tangent(a, b) => match (of(0)?, of(1)?, self.shared(a, b)) {
                // At a point on both, the radius there is square to the line.
                (Line(l), Round(c, _), Some((_, p))) | (Round(c, _), Line(l), Some((p, _))) => {
                    let way = sign(vector(x, (c, p)).cross(vector(x, l)));
                    vec![swing(x, Some((c, p)), l, Vec2::new(0.0, way))]
                }
                (Line(l), Round(c, r), None) | (Round(c, r), Line(l), None) => {
                    let side = sign(beside(c, l, 0.0).read(x, |_, _| ()));
                    let parts = vec![(1.0, Measure::Beside(c, l)), (-side, Measure::Number(r))];
                    vec![Law::new(parts, 0.0)]
                }
                // And both radii there go the same way, or opposite ways.
                (Round(c, _), Round(d, _), Some((p, q))) => {
                    let way = sign(vector(x, (c, p)).dot(vector(x, (d, q))));
                    vec![swing(x, Some((c, p)), (d, q), Vec2::new(way, 0.0))]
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
                    let mut parts = vec![(1.0, Measure::Length((c, d)))];
                    parts.extend(radii);
                    vec![Law::new(parts, 0.0)]
                }
                _ => return refuse(),
            },
            Rule::Equal(..) => match (of(0)?, of(1)?) {
                (Line(a), Line(b)) => {
                    let parts = vec![(1.0, Measure::Length(a)), (-1.0, Measure::Length(b))];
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
                        vec![(1.0, Measure::Length(span))],
                        dimension(value, NOTHING)?,
                    )]
                }
                (Point(a), Some(Point(b)), None) => {
                    vec![Law::new(
                        vec![(1.0, Measure::Length((a, b)))],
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
            _ => return None,
        })
    }
}

fn on_circle(p: usize, centre: usize, radius: Var) -> Law {
    let parts = vec![
        (1.0, Measure::Length((centre, p))),
        (-1.0, Measure::Number(radius)),
    ];
    Law::new(parts, 0.0)
}

/// The law that `to` points as `from` does, or the first axis, turned by the angle with cosine and
/// sine `by`.
fn swing(x: &[f64], from: Option<Span>, to: Span, by: Vec2) -> Law {
    let length = |span| vector(x, span).norm();
    // One that has no length yet is to have one, so the law does not count for nothing.
    let arm = (length(to) * length(from.unwrap_or(to))).sqrt().max(1.0);
    let measure = Measure::Swing { from, to, by, arm };
    Law::new(vec![(1.0, measure)], 0.0)
}

fn sign(x: f64) -> f64 {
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
