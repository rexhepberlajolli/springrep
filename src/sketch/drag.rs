//! Following a pointer while every rule stays true.

use super::{
    Curve, LIMIT, Pull, Sketch,
    laws::{Law, Measure, point, vector},
    model::{Model, Net, Size, TURN, Ties, good, squares, within},
    placed,
    sparse::Row,
    spline::Spline,
};
use crate::{Error, Result, error::invalid, math::Vec2, tol};

/// How strongly the pointer pulls, against 1 for the laws, and how strongly everything else stays
/// where it is. The laws are true to the end whatever these are, so what matters is that the pull
/// is far above the stay and both are far below 1.
const PULL: f64 = 1e-4;
const STAY: f64 = 1e-9;

/// The most steps after a pointer, and the most tries to take one.
const MOST_STEPS: usize = 40;
const MOST_TRIES: usize = 10;

/// The farthest anything goes, against how far the pointer is from what it holds. More is asked for
/// where the way there leads past infinity, as for an arc that has to become straight first.
const REACH: f64 = 10.0;

/// A step that comes less than this nearer, in mm, is the last.
const CLOSER: f64 = 1e-11;

impl Pull {
    fn to(&self) -> Vec2 {
        match *self {
            Pull::Point { to, .. }
            | Pull::Line { to, .. }
            | Pull::Spline { to, .. }
            | Pull::Rim { to, .. } => to,
        }
    }

    /// The laws that would be true with the pointer reached.
    fn laws(&self, sketch: &Sketch, model: &Model, x: &[f64]) -> Result<Vec<Law>> {
        let to = self.to();
        if !(to.x.abs() <= LIMIT && to.y.abs() <= LIMIT) {
            return invalid(format!("{self:?} goes past {LIMIT} mm"));
        }
        let place = |p: usize, to: Vec2| {
            [(2 * p, to.x), (2 * p + 1, to.y)]
                .map(|(v, to)| Law::new(vec![(1.0, Measure::Number(v))], to))
        };
        let curve = |k: usize| sketch.curves.get(k).zip(model.radii.get(k));
        match *self {
            Pull::Point { point, .. } if point < sketch.points.len() => {
                Ok(place(point, to).to_vec())
            }
            Pull::Line { line, at, .. } if (0.0..=1.0).contains(&at) => match curve(line) {
                Some((&Curve::Line { from, to: end }, _)) => {
                    let d = vector(x, (from, end));
                    let laws = [place(from, to - d * at), place(end, to + d * (1.0 - at))];
                    Ok(laws.concat())
                }
                _ => invalid(format!("{self:?} is not about a line")),
            },
            Pull::Spline { spline: k, at, .. } if (0.0..=1.0).contains(&at) => {
                let spline = sketch.curves.get(k).map(Spline::of).transpose()?.flatten();
                let Some(spline) = spline else {
                    return invalid(format!("{self:?} is not about a spline"));
                };
                // All of it goes along.
                let curve = spline.curve(|p| point(x, p))?;
                let (from, end) = curve.domain();
                let held = curve.eval(from + (end - from) * at);
                let step = to - Vec2::new(held.x, held.y);
                let points = spline.points.iter();
                Ok(points.flat_map(|&p| place(p, point(x, p) + step)).collect())
            }
            Pull::Rim { curve: k, .. } => match curve(k) {
                Some((&(Curve::Circle { centre, .. } | Curve::Arc { centre, .. }), &Some(r))) => {
                    let parts = vec![
                        (1.0, Measure::Reach(to, centre)),
                        (-1.0, Measure::Number(r)),
                    ];
                    Ok(vec![Law::new(parts, 0.0)])
                }
                _ => invalid(format!("{self:?} is not about a circle or an arc")),
            },
            _ => invalid(format!("{self:?} is about something that is not there")),
        }
    }
}

/// An end that moved less than this, in mm, while something else was pulled goes back.
const SLIP: f64 = 1.0;

/// A pointer being followed.
struct Chase<'a> {
    model: &'a Model<'a>,
    ties: &'a Ties,
    laws: &'a [&'a Law],
    pulls: &'a [Law],
}

impl Model<'_> {
    /// The most anything of the sketch moved.
    fn moved(&self, x: &[f64], y: &[f64]) -> f64 {
        let numbers = (0..x.len()).filter(|v| !self.of_contacts.contains(v));
        numbers.map(|v| (x[v] - y[v]).abs()).fold(0.0, f64::max)
    }

    /// Moves `x`, at which every rule is true, as near to where `pull` wants it as the rules allow.
    pub(super) fn follow(&self, sketch: &Sketch, x: &[f64], pull: &Pull) -> Result<Vec<f64>> {
        let mut x = x.to_vec();
        let all: Vec<usize> = (0..self.rules.len()).collect();
        let (ties, laws, _) = self.gather(&x, &all, true);
        // A rim is first pulled with its centre where it is.
        if let Pull::Rim { curve, .. } = *pull
            && let Some(Curve::Circle { centre, .. } | Curve::Arc { centre, .. }) =
                sketch.curves.get(curve)
        {
            let centre = [2 * centre, 2 * centre + 1];
            let stay = centre.map(|v| Law::new(vec![(1.0, Measure::Number(v))], x[v]));
            let laws: Vec<&Law> = laws.iter().copied().chain(&stay).collect();
            x = self
                .chase(&ties, &laws, &x, &pull.laws(sketch, self, &x)?)?
                .0;
        }
        let pulls = pull.laws(sketch, self, &x)?;
        let (y, stopped) = self.chase(&ties, &laws, &x, &pulls)?;
        // What is in the way may be lines that can turn over: from where it all began, or from where
        // it stopped.
        let Some(stopped) = stopped else {
            return Ok(y);
        };
        for from in [&x, &stopped] {
            if let Some(z) = self.turned_over(&ties, &laws, from, &pulls, sketch)?
                && far(&pulls, &z) <= far(&pulls, &y) + CLOSER
            {
                return Ok(z);
            }
        }
        Ok(y)
    }

    /// Moves `x` as near to where `pulls` are true as `laws` allow. A size that would go to nothing is
    /// held at the least there can be while the rest goes on, and then it also gives where the first
    /// of them came to that.
    fn chase(
        &self,
        ties: &Ties,
        laws: &[&Law],
        x: &[f64],
        pulls: &[Law],
    ) -> Result<(Vec<f64>, Option<Vec<f64>>)> {
        let chase = Chase {
            model: self,
            ties,
            laws,
            pulls,
        };
        let (mut y, mut stopped) = (x.to_vec(), None);
        let (mut held, mut stops) = (Vec::new(), Vec::new());
        while let Some(k) = chase.steps(&mut y, &held, &stops)? {
            stops.extend(self.stay(k, x, &y));
            stops.push(self.sizes[k].held(tol::RESOLVED));
            held.push(k);
            stopped.get_or_insert_with(|| y.clone());
        }
        Ok((y, stopped))
    }

    /// The law that a line or an arc at its least length is not pushed along: the end of it that moved
    /// less from `x` to `y` stays where it is, as seen along it.
    fn stay(&self, size: usize, x: &[f64], y: &[f64]) -> Option<Law> {
        let (Size::Line(span) | Size::Sweep(_, span)) = self.sizes[size] else {
            return None;
        };
        self.whole.iter().find(|(k, _)| *k == size)?;
        let way = vector(x, span) / vector(x, span).norm();
        let moved = |p: usize| (point(y, p) - point(x, p)).dot(way).abs();
        let (end, by) = match (moved(span.0), moved(span.1)) {
            (a, b) if a < b => (span.0, a),
            (_, b) => (span.1, b),
        };
        let at = if by < SLIP { x } else { y };
        let parts = [(way.x, 2 * end), (way.y, 2 * end + 1)];
        let parts = parts.map(|(k, v)| (k, Measure::Number(v)));
        Some(Law::new(parts.to_vec(), point(at, end).dot(way)))
    }

    /// Where `x` goes with the pointer when the lines that are in the way turn over: straight past
    /// where they are nothing, and on from there with every rule as it is there. Gives nothing where
    /// that is not lines alone, or when a rule says which way one of them goes.
    fn turned_over(
        &self,
        ties: &Ties,
        laws: &[&Law],
        x: &[f64],
        pulls: &[Law],
        sketch: &Sketch,
    ) -> Result<Option<Vec<f64>>> {
        let chase = Chase {
            model: self,
            ties,
            laws,
            pulls,
        };
        let (_, net, hard) = chase.nets(x, &[]);
        self.spend(net.cost())?;
        let past = net.moved(x, &Slopes::new(&net, x, hard).step(STAY).0);
        let over = self.crushed(&self.sizes_in(&net), x, &past, |_, _| 0.0);
        if over.is_empty() || !over.iter().all(|k| self.whole.contains(&(*k, true))) {
            return Ok(None);
        }
        let past = placed(sketch, self, &past);
        let model = match Model::new(self.work.ctx, &past) {
            Err(Error::InvalidInput(_)) => return Ok(None),
            model => model?,
        };
        model.work.left.set(self.work.left.get());
        let all: Vec<usize> = (0..self.rules.len()).collect();
        let Some(y) = model.attempt(&model.start, &all)? else {
            return Ok(None);
        };
        let (ties, laws, _) = model.gather(&y, &all, true);
        let (y, _) = model.chase(&ties, &laws, &y, pulls)?;
        let is_whole = |s: &Size| s.left(&y, &y) >= least(s.left(x, x));
        Ok(self.sizes.iter().all(is_whole).then_some(y))
    }
}

/// The least of a size that there can be when it was `had`.
fn least(had: f64) -> f64 {
    tol::RESOLVED.min(had) * (1.0 - 1e-6)
}

/// How far `x` is from where all of `pulls` are true.
fn far(pulls: &[Law], x: &[f64]) -> f64 {
    let gaps: Vec<f64> = pulls.iter().map(|l| l.off(x)).collect();
    squares(&gaps).sqrt()
}

impl Chase<'_> {
    /// The rules and `stops`, and those that are no limits with the pulls after them, and how many of
    /// them are no pulls.
    fn nets<'b>(&'b self, x: &[f64], stops: &'b [Law]) -> (Net<'b>, Net<'b>, usize) {
        // Only what is tied to what the pointer holds can move.
        let pulled = |law: &&Law| self.pulls.iter().any(|p| std::ptr::eq(p, *law));
        let mut laws = self.laws.to_vec();
        laws.extend(stops.iter().chain(self.pulls));
        let groups = self.ties.groups(&laws).into_iter();
        let reached = groups.filter(|g| g.iter().any(pulled)).flatten();
        let mut laws: Vec<&Law> = reached.filter(|l| !pulled(l)).collect();
        let rules = Net::new(laws.clone(), self.ties, x);
        laws.retain(|l| !l.is_limit());
        let hard = laws.len();
        laws.extend(self.pulls);
        (rules, Net::new(laws, self.ties, x), hard)
    }

    /// Moves `x` nearer for as long as that works, along the rules and `stops`, which keep the sizes
    /// `held` at the least they can be. Stops early for one more that would go below that.
    fn steps(&self, x: &mut Vec<f64>, held: &[usize], stops: &[Law]) -> Result<Option<usize>> {
        let model = self.model;
        let (start, reach) = (x.clone(), REACH * far(self.pulls, x));
        let (rules, net, hard) = self.nets(x, stops);
        let sizes = model.sizes_in(&net);
        let mut stay = STAY;
        for _ in 0..MOST_STEPS {
            let was = far(self.pulls, x);
            if was <= good(x) {
                break;
            }
            let slopes = Slopes::new(&net, x, hard);
            let (mut closer, mut stop) = (0.0, None);
            let mut part = 1.0;
            for _ in 0..MOST_TRIES {
                model.spend(net.cost())?;
                let (mut step, ahead) = slopes.step(stay);
                let turns = model.turn(&sizes, x, &net.moved(x, &step)) > TURN;
                step.iter_mut().for_each(|s| *s *= part);
                let ahead = (was + part * (ahead.sqrt() - was)).powi(2);
                let aim = net.moved(x, &step);
                let mut crushed = model
                    .crushed(&sizes, x, &aim, |_, had| least(had))
                    .into_iter();
                let new = crushed.find(|k| !held.contains(k));
                stop = new.or(stop);
                let mut y = aim;
                let there = new.is_none()
                    && model.relax(&rules, &mut y)?.is_some()
                    && model.moved(&y, &start) <= reach
                    && within(&y)
                    && model.crushed(&sizes, x, &y, |_, had| least(had)).is_empty();
                let now = far(self.pulls, &y);
                // How much of what the slopes promised came true.
                let share = (was * was - now * now) / (was * was - ahead);
                if there && now < was {
                    stay = match share {
                        r if r > 0.75 => (stay * 0.1).max(STAY),
                        r if r > 0.25 => stay,
                        _ => (stay * 4.0).max(1e-6),
                    };
                    (closer, *x) = (was - now, y);
                    break;
                }
                // What has to turn goes less far first, because it bends when the laws count less.
                if stay <= STAY && turns && part > 0.05 {
                    part *= 0.3;
                    continue;
                }
                part = 1.0;
                stay = (stay * 10.0).max(1e-6);
            }
            // To hold how fast a spline goes at the least changes much, unless it is nearly there.
            let holds = |k: usize| match (&model.sizes[k], model.sizes[k].left(x, x)) {
                (Size::Speed(..), left) => left < 2.0 * tol::RESOLVED,
                (_, left) => left < 10.0 * tol::RESOLVED || closer <= CLOSER,
            };
            if let Some(k) = stop.filter(|&k| holds(k)) {
                return Ok(Some(k));
            }
            if closer <= CLOSER {
                break;
            }
        }
        Ok(None)
    }
}

/// How far some laws and the pulls after them are from true, and their slopes, the pulls as strong
/// as they are.
struct Slopes<'a> {
    net: &'a Net<'a>,
    gaps: Vec<f64>,
    rows: Vec<Row>,
    hard: usize,
}

impl<'a> Slopes<'a> {
    fn new(net: &'a Net, x: &[f64], hard: usize) -> Slopes<'a> {
        let (mut gaps, mut rows) = net.read(x);
        for (gap, row) in gaps[hard..].iter_mut().zip(&mut rows[hard..]) {
            *gap *= PULL.sqrt();
            row.iter_mut().for_each(|e| e.1 *= PULL.sqrt());
        }
        Slopes {
            net,
            gaps,
            rows,
            hard,
        }
    }

    /// The step the pointer wants of those that keep to the laws, by the method of multipliers
    /// (Hestenes, *Multiplier and Gradient Methods*, 1969), and the square of how far the slopes
    /// say it is from there.
    fn step(&self, stay: f64) -> (Vec<f64>, f64) {
        let factor = self.net.factor(&self.rows, stay);
        let mut push = self.gaps.clone();
        let mut out = (Vec::new(), 0.0);
        for _ in 0..4 {
            let mut step = self.net.against(&self.rows, &push);
            factor.solve(&mut step);
            let left = self.net.ahead(&self.rows, &self.gaps, &step);
            for (push, left) in push[..self.hard].iter_mut().zip(&left) {
                *push += left;
            }
            out = (step, squares(&left[self.hard..]) / PULL);
        }
        out
    }
}
