//! Following a pointer while every rule stays true.

use super::{
    Curve, LIMIT, Pull, Sketch,
    laws::{Law, Measure, point, vector},
    model::{Model, Net, Size, TURN, Ties, good, squares, within},
    sparse::Row,
    spline::Spline,
};
use crate::{Result, error::invalid, math::Vec2, tol};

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
    fn to(mut self) -> Vec2 {
        *self.place()
    }

    fn place(&mut self) -> &mut Vec2 {
        match self {
            Pull::Point { to, .. }
            | Pull::Line { to, .. }
            | Pull::Spline { to, .. }
            | Pull::Rim { to, .. } => to,
        }
    }

    /// The same with the pointer elsewhere.
    fn moved(mut self, place: Vec2) -> Pull {
        *self.place() = place;
        self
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

/// A pointer being followed.
struct Chase<'a> {
    model: &'a Model<'a>,
    ties: &'a Ties,
    laws: &'a [&'a Law],
    pulls: Vec<Law>,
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
                .chase(&ties, &laws, &x, pull.laws(sketch, self, &x)?)?
                .0;
        }
        let chase =
            |x: &[f64], pull: &Pull| self.chase(&ties, &laws, x, pull.laws(sketch, self, x)?);
        let (y, held) = chase(&x, pull)?;
        // A line that is in the way of its own end may turn, if the pointer goes round it.
        if let Some(&k) = held.first()
            && let Size::Line(span) = self.sizes[k]
        {
            let pulls = pull.laws(sketch, self, &x)?;
            let aside = vector(&x, span).perp();
            let aside = pull.to() + aside * (far(&pulls, &x) / aside.norm());
            if aside.x.abs() <= LIMIT && aside.y.abs() <= LIMIT {
                let (round, _) = chase(&x, &pull.moved(aside))?;
                let (round, held) = chase(&round, pull)?;
                if held.is_empty() && far(&pulls, &round) <= far(&pulls, &y) + CLOSER {
                    return Ok(round);
                }
            }
        }
        Ok(y)
    }

    /// Moves `x` as near to where `pulls` are true as `laws` allow. A size that would go to nothing
    /// is held at the least there can be while the rest goes on: those are told.
    fn chase(
        &self,
        ties: &Ties,
        laws: &[&Law],
        x: &[f64],
        pulls: Vec<Law>,
    ) -> Result<(Vec<f64>, Vec<usize>)> {
        let chase = Chase {
            model: self,
            ties,
            laws,
            pulls,
        };
        let (mut x, mut held) = (x.to_vec(), Vec::new());
        while let Some(k) = chase.steps(&mut x, &held)? {
            held.push(k);
        }
        Ok((x, held))
    }
}

/// How far `x` is from where all of `pulls` are true.
fn far(pulls: &[Law], x: &[f64]) -> f64 {
    let gaps: Vec<f64> = pulls.iter().map(|l| l.off(x)).collect();
    squares(&gaps).sqrt()
}

impl Chase<'_> {
    /// Moves `x` nearer for as long as that works, along the rules, the sizes `held` at the least
    /// they can be. Stops early for one more that would go below that.
    fn steps(&self, x: &mut Vec<f64>, held: &[usize]) -> Result<Option<usize>> {
        let model = self.model;
        let (start, reach) = (x.clone(), REACH * far(&self.pulls, x));
        let stop = |k: &usize| model.sizes[*k].held(tol::RESOLVED);
        let stops: Vec<Law> = held.iter().map(stop).collect();
        // Only what is tied to what the pointer holds can move.
        let pulled = |law: &&Law| self.pulls.iter().any(|p| std::ptr::eq(p, *law));
        let mut laws = self.laws.to_vec();
        laws.extend(stops.iter().chain(&self.pulls));
        let groups = self.ties.groups(&laws).into_iter();
        let reached = groups.filter(|g| g.iter().any(pulled)).flatten();
        let mut laws: Vec<&Law> = reached.filter(|l| !pulled(l)).collect();
        let rules = Net::new(laws.clone(), self.ties, x);
        laws.retain(|l| !l.is_limit());
        let hard = laws.len();
        laws.extend(&self.pulls);
        let net = Net::new(laws, self.ties, x);
        let sizes = model.sizes_in(&net);
        let least = |_, had: f64| tol::RESOLVED.min(had) * (1.0 - 1e-6);
        let mut stay = STAY;
        for _ in 0..MOST_STEPS {
            let was = far(&self.pulls, x);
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
                let mut crushed = model.crushed(&sizes, x, &aim, least).into_iter();
                let new = crushed.find(|k| !held.contains(k));
                stop = new.or(stop);
                let mut y = aim;
                let there = new.is_none()
                    && model.relax(&rules, &mut y)?
                    && model.moved(&y, &start) <= reach
                    && within(&y)
                    && model.crushed(&sizes, x, &y, least).is_empty();
                let now = far(&self.pulls, &y);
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
