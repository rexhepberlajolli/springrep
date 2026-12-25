//! What can still move, and which rules add nothing.

use super::{
    Curve, Sketch, Solved,
    conflict::{NONE, Owned, apart, slopes, sums},
    model::Model,
    placed,
    sparse::reduce,
};
use crate::Result;

impl Model<'_> {
    /// Reports on `x`, at which every rule is true.
    pub(super) fn report(&self, sketch: &Sketch, x: &[f64]) -> Result<Solved> {
        let n = x.len();
        let laws = self.laws(0..self.rules.len());
        self.spend(5000 * laws.len())?;
        let reduced = reduce(laws.iter().map(|(_, l)| slopes(l, x)).collect(), n, NONE);
        let motion = reduced.motion(n);
        let redundant = match reduced.spent.is_empty() {
            true => Vec::new(),
            false => self.redundant(&laws, x, &motion)?,
        };
        let moves = |v: usize| motion[v].abs() > NONE;
        let points_move: Vec<bool> = (0..sketch.points.len())
            .map(|p| moves(2 * p) || moves(2 * p + 1))
            .collect();
        let curve_moves = |(curve, radius): (&Curve, &Option<usize>)| {
            let points = match *curve {
                Curve::Line { from, to } => vec![from, to],
                Curve::Circle { centre, .. } => vec![centre],
                Curve::Arc { centre, from, to } => vec![centre, from, to],
                Curve::Fit { through: ref all } | Curve::Control { points: ref all } => all.clone(),
            };
            points.into_iter().any(|p| points_move[p]) || radius.is_some_and(moves)
        };
        Ok(Solved {
            curves_move: sketch
                .curves
                .iter()
                .zip(&self.radii)
                .map(curve_moves)
                .collect(),
            freedom: n - reduced.own.len(),
            points_move,
            sketch: placed(sketch, self, x),
            redundant,
        })
    }

    /// The rules that add nothing at `x`, where `laws` are all there are and the sketch can move
    /// along `motion`.
    fn redundant(&self, laws: &[Owned], x: &[f64], motion: &[f64]) -> Result<Vec<usize>> {
        let mut sums = sums(laws, x);
        let mut out = Vec::new();
        for rule in (0..self.rules.len()).rev() {
            // It adds nothing if each of its laws can be had from the others. What is left then
            // says how those depend on each other.
            let size: usize = sums.iter().map(Vec::len).sum();
            self.spend(size + 1)?;
            if !sums.iter().flatten().any(|e| laws[e.0].0 == Some(rule)) {
                continue;
            }
            self.spend(100 * size)?;
            let (own, rest) = apart(&sums, laws, rule);
            if own.len() == self.rules[rule].len() {
                sums = rest;
                out.push(rule);
            }
        }
        out.reverse();
        // A rule can be a sum of others where the sketch is and nowhere near it, as a side of a
        // triangle that is as long as the other two. Then the sketch cannot move without it.
        let rest: Vec<usize> = (0..self.rules.len()).filter(|r| !out.contains(r)).collect();
        let most = motion.iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        if most > NONE {
            let moved: Vec<f64> = x.iter().zip(motion).map(|(x, m)| x + m / most).collect();
            if let Some(y) = self.attempt(&moved, &rest)? {
                out.retain(|&r| self.off(r, &y) <= 1e-6);
            }
        }
        Ok(out)
    }
}
