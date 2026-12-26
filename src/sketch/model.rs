//! Finding numbers near those of a sketch for which its laws are true.

use std::{cell::Cell, ops::Range, rc::Rc};

use super::{
    Curve, Item, LIMIT, NOTHING, Rule, Sketch,
    contact::Contact,
    laws::{Law, Laws, Measure, Span, Tie, Var, Way, point, vector},
    sparse::{Plan, Row},
    spline::Spline,
};
use crate::{Error, Result, ctx::Ctx};

/// How much work one call does at most, about one for each multiplication, so that a sketch made to
/// be slow is refused, the same one everywhere, and not after a time.
const MOST_WORK: u64 = 3_000_000_000;

/// How many of those are about as much as one that [`Ctx::spend`] counts.
const ONE: u64 = 2000;

/// A law that rounding keeps from coming nearer to true is true within this many times [`good`].
const ROUND: f64 = 100.0;

/// How strongly a step stays where it is, against 1 for the laws: enough to choose the shortest of
/// the steps that make them true. With ten times as much a rounded plate that gets a hundred times as
/// high rather loses its round corners than to go all that way.
const STAY: f64 = 1e-8;

/// How strongly a size that would be crushed stays what it is: far below the laws, but at least
/// this many times as strongly as a step stays where it is, or it would be the cheapest to change.
const KEEP: f64 = 1e-4;
const KEEP_TIMES: f64 = 100.0;

/// How far a line turns in one step at most, as a tangent, and the least of a turn that is gone
/// round and not straight ahead.
pub(super) const TURN: f64 = 0.25;
const LEAST_TURN: f64 = 0.002;

/// The least of the way that is gone in one step because of that, how strongly it stays where it is,
/// and the most tries to find it.
const LEAST_WAY: f64 = 0.1;
const ROUND_STAY: f64 = 1e-9;
const ROUND_TRIES: usize = 12;

/// The most steps that turn a line.
const MOST_ROUND: usize = 30;

/// The length of a line, in mm, that is as far from nothing as a spline of even speed.
const EVEN: f64 = 2.0;

/// How far a line turns in one step, as a tangent, when it swings about: then a polygon can end up
/// going twice round. What goes less far does not, and [`LEAST_PART`] is the least of the way that is
/// tried for that, and [`MOST_PARTS`] in how many tries it has to get there.
const SWING: f64 = 0.1;
const LEAST_PART: f64 = 0.1;
const MOST_PARTS: usize = 24;

/// What [`Spline::slowest`] is at least for a spline that was not folded and is bent at an end.
const SLOWEST: f64 = 0.1;

/// The most steps towards one set of laws.
const MOST_STEPS: usize = 100;

/// Something a curve has to have, or it is no longer what was drawn.
pub(super) enum Size {
    /// A length, that turns by less than a right angle in one step.
    Line(Span),
    /// How fast a spline goes at a point on it, that turns as little: where it hardly goes it has a
    /// cusp. It is [`EVEN`] where it goes as fast as from the knot before to the one after, which
    /// were so far apart to begin with.
    Speed(Rc<Spline>, usize, f64),
    Radius(Var),
    /// The centre and ends of an arc, which goes neither to nothing nor past a whole turn.
    Sweep(usize, Span),
}

impl Size {
    /// What is left of it at `y`, coming from `x`: at most 0 when it turned inside out.
    pub(super) fn left(&self, x: &[f64], y: &[f64]) -> f64 {
        match *self {
            Size::Line(span) => {
                let new = vector(y, span);
                new.norm().copysign(new.dot(vector(x, span)))
            }
            Size::Speed(ref spline, p, _) => {
                let at = |x| spline.at(x, spline.spot(p));
                at(x).zip(at(y)).map_or(0.0, |(old, new)| {
                    let speed = EVEN * new.ders[1].norm() / new.chord();
                    speed.copysign(new.ders[1].dot(old.ders[1]))
                })
            }
            Size::Radius(v) => y[v],
            Size::Sweep(c, (from, to)) => {
                let turn = |x: &[f64]| {
                    let (a, b) = (point(x, from) - point(x, c), point(x, to) - point(x, c));
                    let size = a.norm() * b.norm();
                    (a.dot(b) / size, a.cross(b))
                };
                let ((cos, sin), (cos_now, sin_now)) = (turn(x), turn(y));
                match sin * sin_now < 0.0 && cos + cos_now > 0.0 {
                    true => 0.0,
                    false => vector(y, (from, to)).norm(),
                }
            }
        }
    }

    /// Whether anything in `net` changes it.
    fn is_in(&self, net: &Net, of_contacts: &Range<usize>) -> bool {
        let moves = |v: usize| net.place[v] != usize::MAX;
        let point = |p: usize| moves(2 * p) || moves(2 * p + 1);
        match *self {
            Size::Line((a, b)) => point(a) || point(b),
            Size::Speed(_, p, _) if of_contacts.contains(&(2 * p)) => point(p),
            Size::Speed(ref s, ..) => s.points.iter().any(|&p| point(p)),
            Size::Radius(v) => moves(v),
            Size::Sweep(c, (a, b)) => point(c) || point(a) || point(b),
        }
    }

    /// The law that keeps it at `value`.
    pub(super) fn held(&self, value: f64) -> Law {
        let (measure, one) = match self {
            Size::Line(span) | Size::Sweep(_, span) => (Measure::Length(Way::Span(*span)), 1.0),
            Size::Speed(spline, p, chord) => (
                Measure::Length(Way::Along(spline.clone(), *p)),
                *chord / EVEN,
            ),
            Size::Radius(v) => (Measure::Number(*v), 1.0),
        };
        Law::new(vec![(1.0, measure)], value * one)
    }
}

/// An end at which a rule bends a spline.
struct Bent {
    rule: usize,
    spline: Rc<Spline>,
    /// Whether that is where it stops.
    stops: bool,
    /// [`Spline::slowest`] as the sketch came.
    slowest: f64,
}

/// The work a call has left.
pub(super) struct Work<'a> {
    pub(super) ctx: &'a Ctx,
    pub(super) left: Cell<u64>,
}

impl Work<'_> {
    pub(super) fn spend(&self, amount: usize) -> Result<()> {
        self.ctx.spend(1 + amount as u64 / ONE)?;
        match self.left.get().checked_sub(amount as u64) {
            Some(left) => {
                self.left.set(left);
                Ok(())
            }
            None => Err(Error::Unsupported("a sketch with so many rules".into())),
        }
    }
}

/// A sketch with its laws.
pub(super) struct Model<'a> {
    pub(super) work: Work<'a>,
    /// Its numbers as it came.
    pub(super) start: Vec<f64>,
    pub(super) radii: Vec<Option<Var>>,
    /// What holds whatever the rules.
    pub(super) own: Vec<Law>,
    /// The laws of each rule.
    pub(super) rules: Vec<Vec<Law>>,
    /// For a rule that makes a line level or upright, the law that turns it there.
    turning: Vec<Option<Law>>,
    pub(super) sizes: Vec<Size>,
    /// The sizes that are lines and arcs, and whether they can turn over: lines of which no rule says
    /// which way they go.
    pub(super) whole: Vec<(usize, bool)>,
    pub(super) contacts: Vec<Contact>,
    /// The ends of splines that are to go on in another curve with the same bend.
    bent: Vec<Bent>,
    /// The numbers that are only of contacts.
    pub(super) of_contacts: Range<usize>,
}

impl<'a> Model<'a> {
    pub(super) fn new(ctx: &'a Ctx, sketch: &Sketch) -> Result<Model<'a>> {
        let work = Work {
            ctx,
            left: Cell::new(MOST_WORK),
        };
        let mut laws = Laws::new(sketch)?;
        laws.touch(&work)?;
        let rules: Vec<Vec<Law>> = sketch
            .rules
            .iter()
            .map(|r| laws.of(r))
            .collect::<Result<_>>()?;
        let (mut sizes, mut whole) = (Vec::new(), Vec::new());
        let directed = |rule: &&Rule| {
            matches!(
                rule,
                Rule::Tangent(..) | Rule::Curvature(..) | Rule::Angle { .. }
            )
        };
        let directed = sketch.rules.iter().filter(directed).flat_map(Rule::items);
        let directed: Vec<Item> = directed.collect();
        for (k, (curve, radius)) in sketch.curves.iter().zip(&laws.radii).enumerate() {
            match *curve {
                Curve::Line { from, to } => {
                    whole.push((sizes.len(), !directed.contains(&Item::Curve(k))));
                    sizes.push(Size::Line((from, to)));
                }
                Curve::Arc { centre, from, to } => {
                    whole.push((sizes.len(), false));
                    sizes.push(Size::Sweep(centre, (from, to)));
                }
                Curve::Circle { .. } => (),
                Curve::Fit { .. } | Curve::Control { .. } => {
                    let spline = Spline::of(curve)?;
                    let steps = spline.iter().flat_map(|s| s.steps());
                    sizes.extend(steps.map(Size::Line));
                }
            }
            sizes.extend(radius.map(Size::Radius));
        }
        // Two circles that touch have two centres, or they would be one circle.
        for (rule, laws_of) in sketch.rules.iter().zip(&rules) {
            if let (Rule::Tangent(..), [law]) = (rule, &laws_of[..])
                && let [(_, Measure::Length(Way::Span(span))), ..] = law.parts[..]
                && vector(&laws.start, span).norm() > NOTHING
            {
                sizes.push(Size::Line(span));
            }
        }
        // And a spline goes on where it has a direction, or it could turn there at once.
        for way in rules.iter().flatten().flat_map(|law| law.ways()) {
            if let (Way::Along(spline, p), (_, Some(place))) = (way, way.at(&laws.start)) {
                sizes.push(Size::Speed(spline.clone(), *p, place.chord()));
            }
        }
        let mut bent = Vec::new();
        for (rule, spline, stops) in laws.bent() {
            bent.push(Bent {
                rule,
                slowest: spline.slowest(&work, &laws.start)?,
                spline,
                stops,
            });
        }
        Ok(Model {
            work,
            bent,
            own: laws.own(),
            rules,
            turning: sketch.rules.iter().map(|r| laws.turning(r)).collect(),
            sizes,
            whole,
            of_contacts: laws.of_contacts(),
            contacts: laws.contacts,
            radii: laws.radii,
            start: laws.start,
        })
    }

    pub(super) fn spend(&self, amount: usize) -> Result<()> {
        self.work.spend(amount)
    }

    /// Whether every rule is true as the sketch came, to `within`. Only where curves touch is no part
    /// of the sketch, so that is looked for.
    pub(super) fn is_true(&self, within: f64) -> Result<bool> {
        let mut x = self.start.clone();
        for contact in &self.contacts {
            let mut ties = Ties::new(x.len());
            for (v, &at) in self.start.iter().enumerate() {
                if v / 2 != contact.p {
                    ties.add(&Tie::Known(v, at));
                }
            }
            let laws = self.rules[contact.rule].iter().collect();
            self.settle(&Net::new(laws, &ties, &x), &mut x, false)?;
        }
        for law in self.own.iter().chain(self.rules.iter().flatten()) {
            self.spend(law.cost())?;
            let off = law.off(&x);
            if off.is_nan() || off > within {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Whether the rule is true at `x`.
    pub(super) fn holds(&self, rule: usize, x: &[f64]) -> bool {
        self.off(rule, x) <= ROUND * good(x)
    }

    pub(super) fn off(&self, rule: usize, x: &[f64]) -> f64 {
        self.rules[rule].iter().fold(0.0, |m, l| l.off(x).max(m))
    }

    /// The numbers near `x` for which the rules `on` are true, or `None` where none were found.
    pub(super) fn attempt(&self, x: &[f64], on: &[usize]) -> Result<Option<Vec<f64>>> {
        let mut x = x.to_vec();
        // Numbers that are to be one become one only once they are nearly so. Until then the law
        // that says it is one of many, or a curve could be crushed at once.
        for all in [false, true] {
            let (ties, open, waiting) = self.gather(&x, on, all);
            self.spend(200 * (x.len() + open.len()))?;
            ties.apply(&mut x);
            for laws in ties.groups(&open) {
                if laws.iter().all(|l| l.off(&x) <= good(&x)) {
                    continue;
                }
                self.spend(1000 * laws.len() + 50 * x.len())?;
                let net = Net::new(laws, &ties, &x);
                self.spend(2 * net.plan.built)?;
                if !self.reach(net, &mut x)? {
                    return Ok(None);
                }
            }
            if !waiting {
                break;
            }
        }
        for contact in self.contacts.iter().filter(|c| !on.contains(&c.rule)) {
            contact.find(&self.work, &mut x, 0)?;
        }
        let sound = within(&x) && self.sizes.iter().all(|s| s.left(&x, &x) > NOTHING);
        // From a centre to a point on no rim yet there can be no direction either.
        let mut ways = on
            .iter()
            .flat_map(|&r| &self.rules[r])
            .flat_map(|l| l.ways());
        let aimed =
            ways.all(|way| !matches!(way, Way::Span(s) if vector(&x, *s).norm() <= NOTHING));
        // Folded back on itself a spline has any bend at its end, but nobody would draw that.
        for bent in self.bent.iter().filter(|b| on.contains(&b.rule)) {
            if bent.spline.slowest(&self.work, &x)? < SLOWEST.min(0.5 * bent.slowest) {
                return Ok(None);
            }
        }
        Ok((sound && aimed).then_some(x))
    }

    /// [`Model::attempt`], and when that finds nothing, from where the splines that `on` bends at an
    /// end are straight there: what bends much gets to any other bend by way of a fold.
    pub(super) fn find(&self, x: &[f64], on: &[usize]) -> Result<Option<Vec<f64>>> {
        if let Some(y) = self.attempt(x, on)? {
            return Ok(Some(y));
        }
        let mut eased = x.to_vec();
        for bent in self.bent.iter().filter(|b| on.contains(&b.rule)) {
            let ends = match (&bent.spline.points[..], bent.stops) {
                (&[a, b, c, ..], false) | (&[.., c, b, a], true) => [a, b, c],
                _ => continue,
            };
            let [a, b, c] = ends.map(|p| point(x, p));
            let at = a.lerp(c, a.dist(b) / (a.dist(b) + b.dist(c)));
            (eased[2 * ends[1]], eased[2 * ends[1] + 1]) = (at.x, at.y);
        }
        match eased == x {
            true => Ok(None),
            false => self.attempt(&eased, on),
        }
    }

    /// The numbers that are one or known by the rules `on`, and the laws that say more than that.
    /// Unless for `all`, those that are not nearly so yet are laws too, and then the last is true.
    pub(super) fn gather(&self, x: &[f64], on: &[usize], all: bool) -> (Ties, Vec<&Law>, bool) {
        let mut ties = Ties::new(x.len());
        let mut open: Vec<&Law> = Vec::new();
        let mut waiting = false;
        let rules = on.iter().map(|&r| (&self.rules[r], &self.turning[r]));
        for (laws, turning) in [(&self.own, &None)].into_iter().chain(rules) {
            for law in laws {
                match law.tie() {
                    Some(tie) if all || law.off(x) <= 1e-6 => {
                        if !ties.add(&tie) {
                            open.push(law);
                        }
                    }
                    Some(_) => {
                        waiting = true;
                        open.push(turning.as_ref().unwrap_or(law));
                    }
                    None => open.push(law),
                }
            }
        }
        (ties, open, waiting)
    }

    /// The sizes that `net` can change.
    pub(super) fn sizes_in(&self, net: &Net) -> Vec<usize> {
        (0..self.sizes.len())
            .filter(|&k| self.sizes[k].is_in(net, &self.of_contacts))
            .collect()
    }

    /// Those of `sizes` that turned inside out from `x` to `y`, or have less left than `least` makes of
    /// what they had.
    pub(super) fn crushed(
        &self,
        sizes: &[usize],
        x: &[f64],
        y: &[f64],
        least: impl Fn(usize, f64) -> f64,
    ) -> Vec<usize> {
        let fails = |&k: &usize| {
            let left = self.sizes[k].left(x, y);
            !(left > 0.0 && left >= least(k, self.sizes[k].left(x, x)))
        };
        sizes.iter().copied().filter(fails).collect()
    }

    /// Moves `x` to where the laws of `net` are true, and says whether it got there. When a line swings
    /// about on the way or a size loses more than nine tenths, it goes a part of the way at a time, if
    /// it gets there like that.
    fn reach(&self, mut net: Net, x: &mut Vec<f64>) -> Result<bool> {
        let sizes = self.sizes_in(&net);
        let (mut at, mut part, mut first) = (x.clone(), 1.0, None);
        for tries in 0..MOST_PARTS {
            net.aside = Vec::new();
            net.aside = net.read(&at).0.iter().map(|g| g * (1.0 - part)).collect();
            let mut next = at.clone();
            let turned = self.relax(&net, &mut next)?;
            let tenth = |_, had| 0.1 * had;
            if turned.is_some_and(|turn| turn <= SWING)
                && self.crushed(&sizes, &at, &next, tenth).is_empty()
            {
                at = next;
                if part == 1.0 {
                    *x = at;
                    return Ok(true);
                }
                part = f64::min(2.0 * part, 1.0);
                continue;
            }
            if tries == 0 {
                first = turned.map(|_| next);
            }
            part *= 0.5;
            if part < LEAST_PART {
                break;
            }
        }
        let there = first.is_some();
        *x = first.unwrap_or(at);
        Ok(there)
    }

    /// Moves `x` to where the laws of `net` are true, and says how far a line turned at most in one step
    /// if it got there. What has to turn for that goes round first, unless that leads nowhere.
    pub(super) fn relax(&self, net: &Net, x: &mut Vec<f64>) -> Result<Option<f64>> {
        let start = x.clone();
        if let Some(there) = self.settle(net, x, true)? {
            return Ok(there);
        }
        let (mut firm, mut kept) = (None::<Net>, Vec::new());
        while let Some(lost) = self.go_round(firm.as_ref().unwrap_or(net), x, &kept)? {
            if lost.is_empty() {
                if let Some(there @ Some(_)) = self.settle(net, x, false)? {
                    return Ok(there);
                }
                break;
            }
            x.copy_from_slice(&start);
            kept.extend(lost);
            firm = Some(self.firmer(net, Vec::new(), &kept, x)?);
        }
        *x = start;
        Ok(self.settle(net, x, false)?.flatten())
    }

    /// Moves `x` by the shortest steps to where the laws of `net` are true (Levenberg and
    /// Marquardt's damped least squares), and says as [`Model::relax`] whether it got there. A size
    /// that would lose more than nine tenths on the way is kept in a second try, as far as the laws
    /// leave a choice.
    /// With `straight` it gives nothing, and leaves `x`, when the first step would turn a line.
    fn settle<'l>(
        &self,
        net: &Net<'l>,
        x: &mut Vec<f64>,
        straight: bool,
    ) -> Result<Option<Option<f64>>> {
        let enough = good(x);
        let (mut gaps, mut rows) = net.read(x);
        let (mut damping, mut slow) = (STAY, 0);
        let start = x.clone();
        let tenth = |k: usize, _| 0.1 * self.sizes[k].left(&start, &start);
        let sizes = self.sizes_in(net);
        let (mut firm, mut kept, mut stuck) = (None::<Net>, Vec::new(), false);
        let mut turned: f64 = 0.0;
        for done in 0..=MOST_STEPS {
            let most = gaps.iter().fold(0.0, |m: f64, g| m.max(g.abs()));
            let net = firm.as_ref().unwrap_or(net);
            if most <= enough || stuck || done == MOST_STEPS {
                let at_the_end = |l: &&'l Law| Some((*l, l.at_the_end(x)?));
                let ended = |l: &&Law| net.ends.iter().any(|e| std::ptr::eq(e.0, *l));
                let new = net.limits.iter().filter(|l| !ended(l));
                let new: Vec<_> = new.filter_map(at_the_end).collect();
                if new.is_empty() {
                    let kept = net.limits.iter().all(|l| l.off(x) == 0.0);
                    return Ok(Some((kept && most <= ROUND * enough).then_some(turned)));
                }
                // From the start again, with what went past the end of a spline held there.
                let ends = net.ends.iter().cloned().chain(new).collect();
                let new = self.firmer(net, ends, &kept, x)?;
                x.copy_from_slice(&start);
                (gaps, rows) = new.read(x);
                (damping, slow, stuck, firm) = (STAY, 0, false, Some(new));
                turned = 0.0;
                continue;
            }
            self.spend(net.cost() + 20 * x.len())?;
            let mut step = net.against(&rows, &gaps);
            net.factor(&rows, damping).solve(&mut step);
            let y = net.moved(x, &step);
            if straight && done == 0 && self.turn(&sizes, x, &y) > LEAST_TURN {
                return Ok(None);
            }
            let lost = self.crushed(&sizes, x, &y, tenth).into_iter();
            let lost: Vec<usize> = lost.filter(|k| !kept.contains(k)).collect();
            if !lost.is_empty() {
                kept.extend(lost);
                let new = self.firmer(net, net.ends.clone(), &kept, x)?;
                x.copy_from_slice(&start);
                (gaps, rows) = new.read(x);
                (damping, slow, firm) = (STAY, 0, Some(new));
                turned = 0.0;
                continue;
            }
            let (new_gaps, new_rows) = net.read(&y);
            let (old, new) = (squares(&gaps), squares(&new_gaps));
            if new < old && self.crushed(&sizes, x, &y, |_, _| 0.0).is_empty() {
                // How much of what the slopes promised came true.
                let promised = old - squares(&net.ahead(&rows, &gaps, &step));
                damping = match (old - new) / promised {
                    r if r > 0.75 => (damping * 0.1).max(STAY),
                    r if r > 0.25 => damping,
                    _ => (damping * 4.0).max(1e-4),
                };
                turned = turned.max(self.turn(&sizes, x, &y));
                (*x, gaps, rows) = (y, new_gaps, new_rows);
                slow = if new > 0.99 * old { slow + 1 } else { 0 };
            } else {
                damping = (damping * 6.0).max(1e-4);
            }
            stuck = damping > 1e6 || slow > 5 || (most <= ROUND * enough && damping > 1e-3);
        }
        Ok(Some(None))
    }

    /// Moves `x` towards where the laws of `net` are true for as long as a step turns a line. Gives the
    /// sizes that would lose more than nine tenths by that, but for those that are `kept` already, or
    /// nothing when it leads nowhere.
    fn go_round(&self, net: &Net, x: &mut Vec<f64>, kept: &[usize]) -> Result<Option<Vec<usize>>> {
        let sizes = self.sizes_in(net);
        let had: Vec<f64> = self.sizes.iter().map(|s| s.left(x, x)).collect();
        for _ in 0..MOST_ROUND {
            self.spend(net.cost() + 20 * x.len())?;
            let (gaps, rows) = net.read(x);
            let mut step = net.against(&rows, &gaps);
            net.factor(&rows, STAY).solve(&mut step);
            let turn = self.turn(&sizes, x, &net.moved(x, &step));
            if turn <= LEAST_TURN {
                return Ok(Some(Vec::new()));
            }
            let share = (TURN / turn).clamp(LEAST_WAY, 1.0);
            let (mut next, mut lost) = (None, Vec::new());
            for less in [1.0, 0.3, 0.1] {
                let Some(y) = self.round(net, x, &gaps, &step, less * share)? else {
                    continue;
                };
                lost = self.crushed(&sizes, x, &y, |k, _| 0.1 * had[k]);
                lost.retain(|k| !kept.contains(k));
                let is_whole =
                    lost.is_empty() && self.crushed(&sizes, x, &y, |_, _| 0.0).is_empty();
                if is_whole && squares(&net.read(&y).0) < squares(&gaps) {
                    next = Some(y);
                    break;
                }
            }
            match next {
                Some(y) => *x = y,
                None => return Ok((!lost.is_empty()).then_some(lost)),
            }
        }
        Ok(None)
    }

    /// How far a line among `sizes` turns at most from `x` straight to `y`, as a tangent.
    pub(super) fn turn(&self, sizes: &[usize], x: &[f64], y: &[f64]) -> f64 {
        let turns = sizes.iter().map(|&k| match self.sizes[k] {
            Size::Line(span) | Size::Sweep(_, span) => {
                let was = vector(x, span);
                was.cross(vector(y, span)).abs() / was.dot(was)
            }
            _ => 0.0,
        });
        turns.fold(0.0, f64::max)
    }

    /// Where a step from `x` leads that goes this share of the way, or `None` where none was found:
    /// by the slopes that there are half way along it, and not by those at `x`, from which `ahead`
    /// is a first guess. That is the implicit midpoint rule, and it keeps every length and every
    /// product of lengths that the laws keep (Hairer, Lubich and Wanner, *Geometric Numerical
    /// Integration*, 2002, IV.2). So what turns does not grow by that, and what was true stays true,
    /// also where it hardly shows in the slopes: the sides of a polygon with many are nearly in line.
    fn round(
        &self,
        net: &Net,
        x: &[f64],
        gaps: &[f64],
        ahead: &[f64],
        share: f64,
    ) -> Result<Option<Vec<f64>>> {
        let part = |all: &[f64], by: f64| all.iter().map(|v| v * by).collect::<Vec<f64>>();
        let (gaps, mut step) = (part(gaps, share), part(ahead, share));
        // The method of multipliers, as for a pointer that is followed.
        let mut push = gaps.clone();
        let mut off = f64::INFINITY;
        for _ in 0..ROUND_TRIES {
            self.spend(net.cost())?;
            let (_, rows) = net.read(&net.moved(x, &part(&step, 0.5)));
            let mut new = net.against(&rows, &push);
            net.factor(&rows, ROUND_STAY).solve(&mut new);
            for (push, left) in push.iter_mut().zip(net.ahead(&rows, &gaps, &new)) {
                *push += left;
            }
            let change: f64 = step.iter().zip(&new).map(|(a, b)| (a - b) * (a - b)).sum();
            step = new;
            off = change / squares(&step);
            if off <= 1e-12 {
                break;
            }
        }
        Ok((off <= 1e-6).then(|| net.moved(x, &step)))
    }

    /// `net` with these ends, and with the sizes `kept`.
    fn firmer<'l>(
        &self,
        net: &Net<'l>,
        ends: Vec<End<'l>>,
        kept: &[usize],
        x: &[f64],
    ) -> Result<Net<'l>> {
        self.spend(net.cost() + 50 * x.len())?;
        let kept = kept.iter().map(|&k| self.sizes[k].held(0.0)).collect();
        let (laws, limits) = (net.laws.clone(), net.limits.clone());
        let new = Net::with(laws, limits, ends, kept, net.ties, x);
        self.spend(2 * new.plan.built)?;
        Ok(Net {
            aside: net.aside.clone(),
            ..new
        })
    }
}

/// Whether no number is past the limit.
pub(super) fn within(x: &[f64]) -> bool {
    x.iter().all(|v| v.abs() <= LIMIT)
}

/// What rounding leaves of a law that is true at `x`, in mm.
pub(super) fn good(x: &[f64]) -> f64 {
    1e-12 + 4e-15 * x.iter().fold(0.0, |m: f64, v| m.max(v.abs()))
}

pub(super) fn squares(v: &[f64]) -> f64 {
    v.iter().map(|g| g * g).sum()
}

/// Which numbers are one, and which are known.
pub(super) struct Ties {
    /// For each number another it is the same as; itself for one of each set.
    same: Vec<usize>,
    known: Vec<Option<f64>>,
}

impl Ties {
    fn new(n: usize) -> Ties {
        Ties {
            same: (0..n).collect(),
            known: vec![None; n],
        }
    }

    /// The one that stands for all that are the same as `v`.
    fn root(&self, mut v: usize) -> usize {
        while self.same[v] != v {
            v = self.same[v];
        }
        v
    }

    /// Adds a tie, unless it says of a number that is known that it is another.
    fn add(&mut self, tie: &Tie) -> bool {
        let (a, b, value) = match *tie {
            Tie::Known(a, value) => (self.root(a), self.root(a), Some(value)),
            Tie::Same(a, b) => (self.root(a), self.root(b), self.known[self.root(b)]),
        };
        match (self.known[a], value) {
            (Some(v), Some(w)) if v != w => return false,
            (None, _) => self.known[a] = value,
            _ => (),
        }
        self.same[b] = a;
        true
    }

    /// Gives all that are the same the value that is known, or else their mean.
    fn apply(&self, x: &mut [f64]) {
        let mut sums = vec![(0.0, 0.0); x.len()];
        for v in 0..x.len() {
            let root = self.root(v);
            sums[root].0 += x[v] - x[root];
            sums[root].1 += 1.0;
        }
        let one: Vec<f64> = (0..x.len())
            .map(|v| {
                let root = self.root(v);
                self.known[root].unwrap_or(x[root] + sums[root].0 / sums[root].1)
            })
            .collect();
        x.copy_from_slice(&one);
    }

    /// The numbers that a law can change, each by the one that stands for it.
    fn free<'l>(&'l self, law: &Law, x: &[f64]) -> impl Iterator<Item = usize> + use<'l> {
        let mut all = Vec::new();
        law.read(x, |v, _| all.push(v));
        all.into_iter()
            .map(|v| self.root(v))
            .filter(|&v| self.known[v].is_none())
    }

    /// The laws in sets that have no number in common.
    pub(super) fn groups<'l>(&self, laws: &[&'l Law]) -> Vec<Vec<&'l Law>> {
        let mut sets = Ties::new(self.same.len());
        let x = vec![0.0; self.same.len()];
        let first: Vec<Option<usize>> = laws
            .iter()
            .map(|law| {
                let mut free = self.free(law, &x);
                let first = free.next()?;
                free.for_each(|v| _ = sets.add(&Tie::Same(first, v)));
                Some(first)
            })
            .collect();
        let mut group = vec![usize::MAX; self.same.len()];
        let mut out: Vec<Vec<&Law>> = Vec::new();
        for (law, first) in laws.iter().zip(first) {
            let Some(first) = first else {
                out.push(vec![law]);
                continue;
            };
            let root = sets.root(first);
            if group[root] == usize::MAX {
                group[root] = out.len();
                out.push(Vec::new());
            }
            out[group[root]].push(law);
        }
        out
    }
}

/// A limit that was passed, and the law that holds at the end.
type End<'l> = (&'l Law, Law);

/// Some laws, and the numbers they can change.
pub(super) struct Net<'l> {
    laws: Vec<&'l Law>,
    /// The limits among the laws it was made for. They are no part of a step until one is passed.
    limits: Vec<&'l Law>,
    ends: Vec<End<'l>>,
    /// Laws whose measure stays what it is where the others leave a choice.
    kept: Vec<Law>,
    /// How far each of `laws` is to be from true, where that is not nothing.
    aside: Vec<f64>,
    ties: &'l Ties,
    /// Where in the plan each number of the sketch is, and `usize::MAX` for one that stays.
    place: Vec<usize>,
    /// By place, how many numbers of the sketch it is.
    weight: Vec<f64>,
    plan: Plan,
}

impl<'l> Net<'l> {
    pub(super) fn new(laws: Vec<&'l Law>, ties: &'l Ties, x: &[f64]) -> Net<'l> {
        let (limits, laws) = laws.into_iter().partition(|l| l.is_limit());
        Net::with(laws, limits, Vec::new(), Vec::new(), ties, x)
    }

    fn with(
        laws: Vec<&'l Law>,
        limits: Vec<&'l Law>,
        ends: Vec<End<'l>>,
        kept: Vec<Law>,
        ties: &'l Ties,
        x: &[f64],
    ) -> Net<'l> {
        let mut index = vec![usize::MAX; x.len()];
        let mut n = 0;
        let all = || laws.iter().copied().chain(ends.iter().map(|e| &e.1));
        for v in all().flat_map(|law| ties.free(law, x)) {
            if index[v] == usize::MAX {
                index[v] = n;
                n += 1;
            }
        }
        // What is kept adds no numbers: those are for other laws to say.
        let row = |law: &Law| {
            let row = ties.free(law, x).map(|v| index[v]);
            let mut row: Vec<usize> = row.filter(|&k| k != usize::MAX).collect();
            row.sort_unstable();
            row.dedup();
            row
        };
        let every = all().chain(&kept);
        let rows: Vec<Vec<usize>> = every.map(row).collect();
        let plan = Plan::new(n, &rows);
        let mut weight = vec![0.0; n];
        let place = (0..x.len())
            .map(|v| match index[ties.root(v)] {
                usize::MAX => usize::MAX,
                k => {
                    weight[plan.place[k]] += 1.0;
                    plan.place[k]
                }
            })
            .collect();
        Net {
            laws,
            limits,
            ends,
            kept,
            aside: Vec::new(),
            ties,
            place,
            weight,
            plan,
        }
    }

    /// About how many multiplications a step takes.
    pub(super) fn cost(&self) -> usize {
        self.plan.cost() + self.laws.iter().map(|l| l.cost()).sum::<usize>()
    }

    /// How far each law is from true at `x`, and its slope along each place. The slopes of what is
    /// kept follow.
    pub(super) fn read(&self, x: &[f64]) -> (Vec<f64>, Vec<Row>) {
        let read = |law: &Law| {
            let mut row = Row::with_capacity(10);
            let gap = law.read(x, |v, g| {
                let place = self.place[v];
                if place == usize::MAX {
                    return;
                }
                match row.iter_mut().find(|e| e.0 == place) {
                    Some(e) => e.1 += g,
                    None => row.push((place, g)),
                }
            });
            row.sort_unstable_by_key(|e| e.0);
            (gap, row)
        };
        let laws = self.laws.iter().copied();
        let laws = laws.chain(self.ends.iter().map(|e| &e.1));
        let (mut gaps, mut rows): (Vec<f64>, Vec<Row>) = laws.map(read).unzip();
        for (gap, aside) in gaps.iter_mut().zip(&self.aside) {
            *gap -= aside;
        }
        rows.extend(self.kept.iter().map(|law| read(law).1));
        (gaps, rows)
    }

    /// `−Jᵀ·gaps`.
    pub(super) fn against(&self, rows: &[Row], gaps: &[f64]) -> Vec<f64> {
        let mut out = vec![0.0; self.weight.len()];
        for (row, gap) in rows.iter().zip(gaps) {
            for &(k, g) in row {
                out[k] -= g * gap;
            }
        }
        out
    }

    /// What the slopes say is left of `gaps` after `step`.
    pub(super) fn ahead(&self, rows: &[Row], gaps: &[f64], step: &[f64]) -> Vec<f64> {
        let along = |row: &Row| row.iter().map(|&(k, g)| g * step[k]).sum::<f64>();
        let both = rows.iter().zip(gaps);
        both.map(|(row, gap)| gap + along(row)).collect()
    }

    pub(super) fn factor(&self, rows: &[Row], damping: f64) -> super::sparse::Factor<'_> {
        let extra: Vec<f64> = self.weight.iter().map(|w| w * damping).collect();
        if self.kept.is_empty() {
            return self.plan.factor(rows, &extra);
        }
        let keep = KEEP.max(KEEP_TIMES * damping).sqrt();
        let mut rows = rows.to_vec();
        for e in rows[self.laws.len() + self.ends.len()..]
            .iter_mut()
            .flatten()
        {
            e.1 *= keep;
        }
        self.plan.factor(&rows, &extra)
    }

    pub(super) fn moved(&self, x: &[f64], step: &[f64]) -> Vec<f64> {
        let by = |k: usize| if k == usize::MAX { 0.0 } else { step[k] };
        x.iter().zip(&self.place).map(|(v, &k)| v + by(k)).collect()
    }
}
