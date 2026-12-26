//! Sketches held by rules: points, and the lines, circles, arcs and splines on them, moved as little
//! as it takes to make every rule true.
//!
//! A sketch is numbers, two for each point and a radius for each circle and arc, and a rule is
//! equations between them. Points that are to be one point are one pair of numbers, so an outline
//! closes to the bit. The rest is solved by damped least squares from where the numbers are, each
//! set of rules with nothing in common on its own, so that a rule keeps the side, the sense and the
//! direction it has and nothing jumps to its mirror image. What has to turn goes round in small steps
//! that keep its size, so a polygon is still regular when one of its sides is level. A step in which a line turns back on
//! itself, a radius goes to nothing, an arc opens past its ends or a spline gets a cusp where it is
//! tangent is not taken, and a sketch that could only be solved that way is not solved.
//!
//! Solving uses only sums, products, quotients and square roots, which are the same to the bit on
//! every platform, and its work is counted, not timed.

mod conflict;
mod contact;
mod drag;
mod laws;
mod model;
mod report;
mod sparse;
mod spline;

use std::f64::consts::TAU;

use crate::{Result, ctx::Ctx, error::invalid, math::Vec2, profile::Segment};
use laws::Laws;
use model::Model;
use spline::Spline;

/// The farthest a point can be from the zero along either axis, and the greatest radius and distance, in mm.
pub const LIMIT: f64 = 1e6;

/// The length or radius, in mm, at or below which a curve is nothing.
pub const NOTHING: f64 = 1e-2;

/// Points and curves in a plane, and the rules they keep to. Points, curves and rules are known by
/// where they are in their list.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Sketch {
    pub points: Vec<Vec2>,
    /// The points that never move, such as an origin. That is no rule, so no answer names it.
    pub still: Vec<usize>,
    pub curves: Vec<Curve>,
    pub rules: Vec<Rule>,
}

/// A curve on points of its sketch.
#[derive(Clone, Debug, PartialEq)]
pub enum Curve {
    Line {
        from: usize,
        to: usize,
    },
    Circle {
        centre: usize,
        radius: f64,
    },
    /// Counter-clockwise. Both ends are kept as far from the centre as each other.
    Arc {
        centre: usize,
        from: usize,
        to: usize,
    },
    /// A spline through points, each named once: [`BSpline::interpolate_bessel`]. When the last is
    /// also the first it is closed and as smooth there as everywhere:
    /// [`BSpline::interpolate_periodic`]. Two points give a line.
    ///
    /// [`BSpline::interpolate_bessel`]: crate::geom::BSpline::interpolate_bessel
    /// [`BSpline::interpolate_periodic`]: crate::geom::BSpline::interpolate_periodic
    Fit {
        through: Vec<usize>,
    },
    /// A cubic spline that points pull at, each named once, or a lower degree with fewer than four:
    /// from the first to the last, [`BSpline::clamped_uniform`]. When the last is also the first it
    /// is closed and smooth all round, and goes through none of them:
    /// [`BSpline::periodic_uniform`].
    ///
    /// [`BSpline::clamped_uniform`]: crate::geom::BSpline::clamped_uniform
    /// [`BSpline::periodic_uniform`]: crate::geom::BSpline::periodic_uniform
    Control {
        points: Vec<usize>,
    },
}

/// What a rule is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Item {
    Point(usize),
    Curve(usize),
}

/// The first or the second axis of the plane.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axis {
    U,
    V,
}

/// Something that has to be true. A rule about a line is about all of it, past its ends too, except
/// where it says otherwise, one about an arc is about its whole circle, and one about a spline only
/// about what is between its ends. Where a rule allows several sides, senses or directions, it means
/// the one the sketch has.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rule {
    /// Two points are one, or a point lies on a curve.
    Coincident(Item, Item),
    /// A line, or two points, along the first axis.
    Horizontal(Item, Option<Item>),
    /// A line, or two points, along the second axis.
    Vertical(Item, Option<Item>),
    /// Two lines.
    Parallel(Item, Item),
    /// Two lines.
    Perpendicular(Item, Item),
    /// Two lines on one line.
    Collinear(Item, Item),
    /// Two curves, not both lines. When a point is on both, as an end they share, they touch there,
    /// and else somewhere. Where they share more points, as two curves that make a loop, it is the one
    /// where they are nearest to that, and each more of these rules about the same two is about the
    /// next nearest: [`Sketch::shared`].
    Tangent(Item, Item),
    /// Two curves, at least one a spline, that go on in each other at an end they share, in one
    /// direction and with one bend. Where they share both ends it is as with [`Rule::Tangent`].
    Curvature(Item, Item),
    /// Two lines as long as each other, or two circles or arcs of one radius.
    Equal(Item, Item),
    /// Two circles or arcs.
    Concentric(Item, Item),
    /// A point halfway between the ends of a line.
    Midpoint { point: Item, of: Item },
    /// Two points, lines, circles or arcs, the mirror image of each other in the line `over`, or two
    /// splines of one kind and as many points. Of lines and arcs the ends are too, and of splines
    /// the points.
    Symmetric { a: Item, b: Item, over: Item },
    /// A point or a curve with its ends stays where it is.
    Fix(Item),
    /// The length of a line, or how far two points, a point and a line or two lines are apart. Two
    /// lines are parallel then. With `along`, of a line or two points, only along that axis.
    Distance {
        a: Item,
        b: Option<Item>,
        along: Option<Axis>,
        value: f64,
    },
    /// Of a circle or an arc.
    Radius { a: Item, value: f64 },
    /// Of a circle or an arc.
    Diameter { a: Item, value: f64 },
    /// Between two lines, from 0 to 180: as seen from the end they share, or else between the
    /// directions they are drawn in.
    Angle { a: Item, b: Item, degrees: f64 },
}

impl Rule {
    /// What it is about.
    fn items(&self) -> Vec<Item> {
        match *self {
            Rule::Coincident(a, b)
            | Rule::Parallel(a, b)
            | Rule::Perpendicular(a, b)
            | Rule::Collinear(a, b)
            | Rule::Tangent(a, b)
            | Rule::Curvature(a, b)
            | Rule::Equal(a, b)
            | Rule::Concentric(a, b)
            | Rule::Midpoint { point: a, of: b }
            | Rule::Angle { a, b, .. } => vec![a, b],
            Rule::Symmetric { a, b, over } => vec![a, b, over],
            Rule::Fix(a) | Rule::Radius { a, .. } | Rule::Diameter { a, .. } => vec![a],
            Rule::Horizontal(a, b) | Rule::Vertical(a, b) | Rule::Distance { a, b, .. } => {
                [Some(a), b].into_iter().flatten().collect()
            }
        }
    }
}

/// What came of solving a sketch.
#[derive(Clone, Debug, PartialEq)]
pub enum Outcome {
    Solved(Solved),
    /// Not every rule can be true near where the sketch is. Each list is rules that cannot be true
    /// together, though they can without any one of them. In a large sketch there can be more in it.
    Conflicting(Vec<Vec<usize>>),
}

/// A sketch in which every rule is true.
#[derive(Clone, Debug, PartialEq)]
pub struct Solved {
    pub sketch: Sketch,
    /// In how many independent ways it can still move.
    pub freedom: usize,
    /// Whether each point can still move.
    pub points_move: Vec<bool>,
    /// Whether each curve can still move or change its size.
    pub curves_move: Vec<bool>,
    /// The rules that add nothing to the others, the last ones where there is a choice.
    pub redundant: Vec<usize>,
}

/// Something a pointer holds, and where the pointer is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pull {
    Point {
        point: usize,
        to: Vec2,
    },
    /// A line, by the place `at` of the way from its start, 0, to its end, 1.
    Line {
        line: usize,
        at: f64,
        to: Vec2,
    },
    /// A spline, by the place `at` of the way along it as its [`Sketch::segment`] counts, 0 to 1. It
    /// goes along as it is, as far as the rules allow.
    Spline {
        spline: usize,
        at: f64,
        to: Vec2,
    },
    /// A circle or an arc by its rim: its radius changes, and only where that cannot, its centre.
    /// By its centre it is a point.
    Rim {
        curve: usize,
        to: Vec2,
    },
}

impl Sketch {
    /// The point that the rule numbered `rule` is about when it is a [`Rule::Tangent`] or a
    /// [`Rule::Curvature`] of two curves that share one, as the first of them names it.
    pub fn shared(&self, rule: usize) -> Result<Option<usize>> {
        let (Some(rule), laws) = (self.rules.get(rule), Laws::new(self)?) else {
            return invalid(format!("there is no rule {rule}"));
        };
        Ok(match *rule {
            Rule::Tangent(a, b) | Rule::Curvature(a, b) => laws.shared(rule, a, b).map(|s| s.0),
            _ => None,
        })
    }

    /// The curve numbered `curve` as it is in a profile: exactly the one the rules are about.
    pub fn segment(&self, curve: usize) -> Result<Segment> {
        let Some(of) = self.curves.get(curve) else {
            return invalid(format!("there is no curve {curve}"));
        };
        let spline = Spline::of(of)?;
        let named = match *of {
            Curve::Line { from, to } => vec![from, to],
            Curve::Circle { centre, .. } => vec![centre],
            Curve::Arc { centre, from, to } => vec![centre, from, to],
            _ => spline.iter().flat_map(|s| s.points.clone()).collect(),
        };
        if let Some(p) = named.iter().find(|&&p| p >= self.points.len()) {
            return invalid(format!("there is no point {p}"));
        }
        let at = |p: usize| self.points[p];
        Ok(match (of, spline) {
            (_, Some(spline)) if spline.points.len() > 2 => Segment::Spline {
                curve: spline.curve(at)?,
                reversed: false,
            },
            (&Curve::Circle { centre, radius }, _) => Segment::Circle {
                center: at(centre),
                radius,
                ccw: true,
            },
            (&Curve::Arc { centre, from, to }, _) => {
                let way = |p| at(p) - at(centre);
                let angle = |d: Vec2| d.y.atan2(d.x);
                let start = angle(way(from));
                Segment::Arc {
                    center: at(centre),
                    radius: 0.5 * (way(from).norm() + way(to).norm()),
                    start,
                    sweep: (angle(way(to)) - start).rem_euclid(TAU),
                }
            }
            _ => Segment::Line {
                a: at(named[0]),
                b: at(named[1]),
            },
        })
    }
}

/// Moves the points of `sketch` as little as it takes to make its rules true.
///
/// What means nothing is [`Error::InvalidInput`](crate::Error::InvalidInput): numbers past
/// [`LIMIT`], points and curves that are not there, a curve without a size, a rule about something
/// it does not fit. A sketch that needs more than a fixed amount of work is
/// [`Error::Unsupported`](crate::Error::Unsupported).
pub fn solve(sketch: &Sketch) -> Result<Outcome> {
    solve_in(&Ctx::NONE, sketch)
}

/// [`solve`], polling `ctx` as it goes.
pub(crate) fn solve_in(ctx: &Ctx, sketch: &Sketch) -> Result<Outcome> {
    let model = Model::new(ctx, sketch)?;
    let all: Vec<usize> = (0..sketch.rules.len()).collect();
    let x = match model.find(&model.start, &all)? {
        Some(x) => x,
        None => match model.one_by_one()? {
            Ok(x) => x,
            Err(conflicts) => return Ok(Outcome::Conflicting(conflicts)),
        },
    };
    model.report(sketch, &x).map(Outcome::Solved)
}

/// Whether every rule of `sketch` is true as it is, to `within`, in mm: how far a point is off a curve, a
/// length is from its value, or an end is beside the direction it is to have. Nothing is moved, so
/// this is far less work than [`solve`].
///
/// Refuses what [`solve`] refuses.
pub fn check(sketch: &Sketch, within: f64) -> Result<bool> {
    check_in(&Ctx::NONE, sketch, within)
}

/// [`check`], polling `ctx` as it goes.
pub(crate) fn check_in(ctx: &Ctx, sketch: &Sketch, within: f64) -> Result<bool> {
    Model::new(ctx, sketch)?.is_true(within)
}

/// Moves `sketch`, whose rules are true, so that what `pull` holds is as near to the pointer as the
/// rules allow, and the rest where it was as far as that leaves it. A line whose end is dragged past
/// the other one turns over, with all that turn over with it. No other curve goes to nothing or
/// inside out: one that would stops at [`tol::RESOLVED`](crate::tol::RESOLVED), as does a line of
/// which a rule says which way it goes, and pushes nothing along.
///
/// Refuses what [`solve`] refuses, and a sketch whose rules are not true and cannot be made so.
pub fn drag(sketch: &Sketch, pull: &Pull) -> Result<Sketch> {
    drag_in(&Ctx::NONE, sketch, pull)
}

/// [`drag`], polling `ctx` as it goes.
pub(crate) fn drag_in(ctx: &Ctx, sketch: &Sketch, pull: &Pull) -> Result<Sketch> {
    let model = Model::new(ctx, sketch)?;
    let all: Vec<usize> = (0..sketch.rules.len()).collect();
    let Some(x) = model.attempt(&model.start, &all)? else {
        return invalid("a sketch whose rules are not true cannot be dragged");
    };
    let x = model.follow(sketch, &x, pull)?;
    Ok(placed(sketch, &model, &x))
}

/// `sketch` with the numbers `x`.
fn placed(sketch: &Sketch, model: &Model, x: &[f64]) -> Sketch {
    let mut out = sketch.clone();
    for (k, p) in out.points.iter_mut().enumerate() {
        *p = laws::point(x, k);
    }
    for (curve, v) in out.curves.iter_mut().zip(&model.radii) {
        if let (Curve::Circle { radius, .. }, Some(v)) = (curve, *v) {
            *radius = x[v];
        }
    }
    out
}

#[cfg(test)]
mod tests;
