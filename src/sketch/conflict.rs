//! Which rules cannot be true together.

use super::{
    laws::Law,
    model::{Model, Work},
    sparse::{Row, reduce},
};
use crate::{Result, error::invalid};

/// A slope, or what is left of one, that counts as none.
pub(super) const NONE: f64 = 1e-7;

/// At how many places two curves are tried to touch.
const MOST_PLACES: usize = 4;

/// The numbers found, or what is in the way.
type Joined<E> = std::result::Result<Vec<f64>, E>;

/// A law with the rule it is of, or none for what holds whatever the rules.
pub(super) type Owned<'a> = (Option<usize>, &'a Law);

/// The slope of a law at `x` along each number.
pub(super) fn slopes(law: &Law, x: &[f64]) -> Row {
    let mut row = Row::new();
    law.read(x, |v, g| match row.iter_mut().find(|e| e.0 == v) {
        Some(e) => e.1 += g,
        None => row.push((v, g)),
    });
    row
}

/// The part of a row from column `n` on, counted from there, its largest entry 1.
fn past(row: Row, n: usize) -> Row {
    let part = || row.iter().filter(|e| e.0 >= n);
    let most = part().fold(0.0, |m: f64, e| m.max(e.1.abs()));
    part().map(|&(c, v)| (c - n, v / most)).collect()
}

/// The sums of slopes at `x` that come to nothing, each by its laws and how often each is in it.
pub(super) fn sums(work: &Work, laws: &[Owned], x: &[f64]) -> Result<Vec<Row>> {
    // Each row brings a one in a column of its own, so that what is left of one that is a sum of
    // others says of which.
    let named = laws.iter().enumerate().map(|(k, (_, law))| {
        let mut row = slopes(law, x);
        row.push((x.len() + k, 1.0));
        row
    });
    let reduced = reduce(named.collect(), x.len(), NONE);
    work.spend(reduced.cost)?;
    let spent = reduced.spent.into_iter();
    Ok(spent.map(|row| past(row, x.len())).collect())
}

/// The sums reduced until each that has a law of `rule` in it has one of its own. Those are first,
/// with the columns of the other laws moved past the end; the rest has none.
pub(super) fn apart(sums: &[Row], laws: &[Owned], rule: usize) -> (Vec<Row>, Vec<Row>) {
    let n = laws.len();
    let ahead = |row: &Row| -> Row {
        let at = |c: usize| if laws[c].0 == Some(rule) { c } else { c + n };
        row.iter().map(|&(c, v)| (at(c), v)).collect()
    };
    let reduced = reduce(sums.iter().map(ahead).collect(), n, NONE);
    let rest = reduced.spent.into_iter().map(|row| past(row, n)).collect();
    (reduced.own.into_iter().map(|(_, row)| row).collect(), rest)
}

impl Model<'_> {
    /// The laws that hold whatever the rules, and those of the rules `on`.
    pub(super) fn laws(&self, on: impl Iterator<Item = usize>) -> Vec<Owned<'_>> {
        let of_rules = on.flat_map(|r| self.rules[r].iter().map(move |l| (Some(r), l)));
        self.own.iter().map(|l| (None, l)).chain(of_rules).collect()
    }

    /// Takes the rules one after another, those that are true first. Gives the numbers for which
    /// all are true, or for each rule that cannot join the ones before it, which of them it is
    /// against.
    pub(super) fn one_by_one(&self) -> Result<Joined<Vec<Vec<usize>>>> {
        let Some(mut x) = self.attempt(&self.start, &[])? else {
            return invalid("an arc has ends too far from any one circle round its centre");
        };
        let (mut on, mut rest): (Vec<usize>, Vec<usize>) =
            (0..self.rules.len()).partition(|&r| self.holds(r, &x));
        match self.attempt(&x, &on)? {
            Some(y) => x = y,
            None => {
                rest = (0..self.rules.len()).collect();
                on.clear();
            }
        }
        let mut conflicts = Vec::new();
        for rule in rest {
            match self.join(&x, &on, rule)? {
                Ok(y) => {
                    x = y;
                    on.push(rule);
                }
                Err(against) => conflicts.push(against),
            }
        }
        Ok(match conflicts.is_empty() {
            true => Ok(x),
            false => Err(conflicts),
        })
    }

    /// The rule, and those of `on` that at `x` keep it from getting nearer to true.
    fn against(&self, x: &[f64], on: &[usize], rule: usize) -> Result<Vec<usize>> {
        let laws = self.laws(on.iter().copied().chain([rule]));
        self.spend(5000 * laws.len())?;
        let (own, _) = apart(&sums(&self.work, &laws, x)?, &laws, rule);
        let n = laws.len();
        let pull = |row: &Row| {
            let of_rule = row.iter().filter(|e| e.0 < n);
            of_rule
                .map(|&(c, v)| v * laws[c].1.read(x, |_, _| ()))
                .sum::<f64>()
        };
        let mut out = vec![rule];
        if let Some(row) = own
            .iter()
            .max_by(|a, b| pull(a).abs().total_cmp(&pull(b).abs()))
        {
            out.extend(
                row.iter()
                    .filter(|e| e.0 >= n && e.1.abs() > NONE)
                    .filter_map(|e| laws[e.0 - n].0),
            );
            out[1..].sort_unstable();
            out.dedup();
        }
        Ok(out)
    }

    /// The numbers near `x`, at which the rules `on` are true, for which `rule` is too, or the few
    /// of them it cannot be true with.
    fn join(&self, x: &[f64], on: &[usize], rule: usize) -> Result<Joined<Vec<usize>>> {
        let with = |few: &[usize]| self.find(x, few);
        let all = [on, &[rule]].concat();
        for from in [x, &self.start] {
            if let Some(y) = self.find(from, &all)? {
                return Ok(Ok(y));
            }
        }
        if let Some(contact) = self.contacts.iter().find(|c| c.rule == rule) {
            let mut from = x.to_vec();
            for less in 1..MOST_PLACES {
                if contact.find(&self.work, &mut from, less)?.is_none() {
                    break;
                }
                if let Some(y) = self.attempt(&from, &all)? {
                    return Ok(Ok(y));
                }
            }
        }
        // From the rule and those it depends on, take in the one that is broken most until nothing
        // is found.
        let mut few = self.against(x, on, rule)?;
        while let Some(y) = with(&few)? {
            let worst = on
                .iter()
                .map(|&r| (self.off(r, &y), r))
                .filter(|&(_, r)| !few.contains(&r) && !self.holds(r, &y))
                .max_by(|a, b| a.0.total_cmp(&b.0));
            match worst {
                Some((_, r)) => few.push(r),
                None => return Ok(Ok(y)),
            }
        }
        // Then leave out each that is not needed for that.
        let mut k = 1;
        while k < few.len() {
            let mut fewer = few.clone();
            fewer.remove(k);
            match with(&fewer)? {
                Some(_) => k += 1,
                None => few = fewer,
            }
        }
        few.sort_unstable();
        Ok(Err(few))
    }
}
