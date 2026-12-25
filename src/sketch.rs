//! Sketches held by rules: points, and the lines, circles and arcs on them, moved as little as it
//! takes to make every rule true.
//!
//! A sketch is numbers, two for each point and a radius for each circle and arc, and a rule is
//! equations between them. Points that are to be one point are one pair of numbers, so an outline
//! closes to the bit. The rest is solved by damped least squares from where the numbers are, each
//! set of rules with nothing in common on its own, so that a rule keeps the side, the sense and the
//! direction it has and nothing jumps to its mirror image. A step in which a line turns back on
//! itself, a radius goes to nothing or an arc opens past its ends is not taken, and a sketch that
//! could only be solved that way is not solved.
//!
//! Only sums, products, quotients and square roots are used, which are the same to the bit on every
//! platform, and the work is counted, not timed.

mod conflict;
mod drag;
mod laws;
mod model;
mod report;
mod sparse;

use crate::{Result, ctx::Ctx, error::invalid, math::Vec2};
use model::Model;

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
#[derive(Clone, Copy, Debug, PartialEq)]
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
/// where it says otherwise, and a rule about an arc is about its whole circle. Where a rule allows
/// several sides, senses or directions, it means the one the sketch has.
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
    /// A line and a circle or arc, or two of these. When a point is on both, as an end they share,
    /// they touch there.
    Tangent(Item, Item),
    /// Two lines as long as each other, or two circles or arcs of one radius.
    Equal(Item, Item),
    /// Two circles or arcs.
    Concentric(Item, Item),
    /// A point halfway between the ends of a line.
    Midpoint { point: Item, of: Item },
    /// Two points, lines, circles or arcs, the mirror image of each other in the line `over`. Of
    /// lines and arcs the ends are too.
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
    /// together, though they can without any one of them.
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
    /// A circle or an arc by its rim: its radius changes, and only where that cannot, its centre.
    /// By its centre it is a point.
    Rim {
        curve: usize,
        to: Vec2,
    },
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
    let x = match model.attempt(&model.start, &all)? {
        Some(x) => x,
        None => match model.one_by_one()? {
            Ok(x) => x,
            Err(conflicts) => return Ok(Outcome::Conflicting(conflicts)),
        },
    };
    model.report(sketch, &x).map(Outcome::Solved)
}

/// Moves `sketch`, whose rules are true, so that what `pull` holds is as near to the pointer as the
/// rules allow, and the rest where it was as far as that leaves it. No curve goes to nothing or
/// inside out on the way: one that would stops at [`tol::RESOLVED`](crate::tol::RESOLVED).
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
