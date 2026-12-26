//! Linear algebra on matrices that are nearly all zeros.

use std::collections::BTreeSet;

/// A row by the columns it is not zero in, each named once.
pub(super) type Row = Vec<(usize, f64)>;

/// How to factor `JᵀJ + D` for rows `J` with their nonzeros always in the same places: the unknowns
/// in an order that keeps the factor sparse, by least degree (George and Liu, *The Evolution of the
/// Minimum Degree Ordering Algorithm*, 1989).
pub(super) struct Plan {
    /// Where each unknown comes in the order.
    pub(super) place: Vec<usize>,
    /// For each place the later ones its column of the factor reaches, ascending.
    below: Vec<Vec<usize>>,
    /// For each place the earlier columns that reach it, and where in them it is.
    before: Vec<Vec<(usize, usize)>>,
    /// For each place the rows of `J` it is in, and where in them it is.
    rows: Vec<Vec<(usize, usize)>>,
    /// How many numbers were looked at to make it.
    pub(super) built: usize,
}

/// What is in either of two ascending lists, ascending and once.
fn either(a: &[usize], b: &[usize]) -> Vec<usize> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut a, mut b) = (a.iter().copied().peekable(), b.iter().copied().peekable());
    while let (Some(&one), Some(&other)) = (a.peek(), b.peek()) {
        out.push(one.min(other));
        a.next_if(|_| one <= other);
        b.next_if(|_| other <= one);
    }
    out.extend(a.chain(b));
    out
}

impl Plan {
    /// For `n` unknowns, and rows with nonzeros at `rows`.
    pub(super) fn new(n: usize, rows: &[Vec<usize>]) -> Plan {
        let mut of = vec![Vec::new(); n];
        for (r, row) in rows.iter().enumerate() {
            row.iter().for_each(|&a| of[a].push(r));
        }
        // Each once, by the last it was found beside.
        let mut found = vec![usize::MAX; n];
        let beside = |(a, of): (usize, Vec<usize>)| {
            found[a] = a;
            let all = of.into_iter().flat_map(|r| &rows[r]).copied();
            let mut list: Vec<usize> = all
                .filter(|&b| {
                    found[b] != a && {
                        found[b] = a;
                        true
                    }
                })
                .collect();
            list.sort_unstable();
            list
        };
        let mut near: Vec<Vec<usize>> = of.into_iter().enumerate().map(beside).collect();
        let mut built = rows.iter().map(|row| row.len().pow(2)).sum();
        let mut place = vec![usize::MAX; n];
        let mut below: Vec<Vec<usize>> = Vec::with_capacity(n);
        let mut open: BTreeSet<(usize, usize)> =
            near.iter().enumerate().map(|(v, l)| (l.len(), v)).collect();
        while let Some((_, v)) = open.pop_first() {
            place[v] = below.len();
            let list = std::mem::take(&mut near[v]);
            // When it reaches all that is left, what is left all reaches each other.
            if list.len() == open.len() {
                below.push(list);
                while let Some((_, v)) = open.pop_first() {
                    place[v] = below.len();
                    below.push(open.iter().map(|e| e.1).collect());
                }
                break;
            }
            for &a in &list {
                built += near[a].len() + list.len();
                let mut all = either(&near[a], &list);
                all.retain(|&b| b != a && b != v);
                open.remove(&(near[a].len(), a));
                open.insert((all.len(), a));
                near[a] = all;
            }
            below.push(list);
        }
        let mut before = vec![Vec::new(); n];
        for (k, list) in below.iter_mut().enumerate() {
            for p in list.iter_mut() {
                *p = place[*p];
            }
            list.sort_unstable();
            for (at, &p) in list.iter().enumerate() {
                before[p].push((k, at));
            }
        }
        let mut touching = vec![Vec::new(); n];
        for (r, row) in rows.iter().enumerate() {
            let mut places: Vec<usize> = row.iter().map(|&v| place[v]).collect();
            places.sort_unstable();
            for (at, &p) in places.iter().enumerate() {
                touching[p].push((r, at));
            }
        }
        Plan {
            place,
            below,
            before,
            built,
            rows: touching,
        }
    }

    /// About how many multiplications [`Plan::factor`] takes.
    pub(super) fn cost(&self) -> usize {
        self.below.iter().map(|b| (b.len() + 1).pow(2)).sum()
    }

    /// The factor of `JᵀJ + D`, where each row of `J` is by place, ascending, and `D` is `extra`,
    /// by place and above zero.
    pub(super) fn factor(&self, j: &[Row], extra: &[f64]) -> Factor<'_> {
        let n = self.below.len();
        let mut work = vec![0.0; n];
        let mut out = Factor {
            plan: self,
            below: Vec::with_capacity(n),
            diagonal: Vec::with_capacity(n),
        };
        for p in 0..n {
            work[p] = extra[p];
            for &(r, at) in &self.rows[p] {
                let row = &j[r][at..];
                for &(q, v) in row {
                    work[q] += row[0].1 * v;
                }
            }
            for &(k, at) in &self.before[p] {
                let column = &out.below[k][at..];
                let f = column[0] * out.diagonal[k];
                for (&q, v) in self.below[k][at..].iter().zip(column) {
                    work[q] -= f * v;
                }
            }
            // Rounding cannot take away more than what was added, or it would no longer be positive.
            let d = work[p].max(0.5 * extra[p]);
            work[p] = 0.0;
            let column = self.below[p].iter();
            out.below
                .push(column.map(|&q| std::mem::take(&mut work[q]) / d).collect());
            out.diagonal.push(d);
        }
        out
    }
}

/// `JᵀJ + D` as `L·E·Lᵀ`, with ones on the diagonal of `L`.
pub(super) struct Factor<'a> {
    plan: &'a Plan,
    below: Vec<Vec<f64>>,
    diagonal: Vec<f64>,
}

impl Factor<'_> {
    /// Overwrites `b`, by place, with the solution.
    pub(super) fn solve(&self, b: &mut [f64]) {
        for (k, column) in self.below.iter().enumerate() {
            let v = b[k];
            for (&q, l) in self.plan.below[k].iter().zip(column) {
                b[q] -= l * v;
            }
        }
        for (k, column) in self.below.iter().enumerate().rev() {
            let sum: f64 = self.plan.below[k]
                .iter()
                .zip(column)
                .map(|(&q, l)| l * b[q])
                .sum();
            b[k] = b[k] / self.diagonal[k] - sum;
        }
    }
}

/// Rows reduced by one another until each has a column of its own.
pub(super) struct Reduced {
    /// The rows that are left, as they were reduced, each with the column that is its own, which no
    /// later one has.
    pub(super) own: Vec<(usize, Row)>,
    /// What is left of the rows that are sums of others.
    pub(super) spent: Vec<Row>,
    /// How many multiplications it took.
    pub(super) cost: usize,
}

/// Reduces `rows`, looking for their own columns below `n` only. A row in which nothing there is
/// above `least` is a sum of others: what it has from `n` on is then left over from all of them.
pub(super) fn reduce(mut rows: Vec<Row>, n: usize, least: f64) -> Reduced {
    let mut holding: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (r, row) in rows.iter_mut().enumerate() {
        row.sort_unstable_by_key(|e| e.0);
        for e in row.iter().filter(|e| e.0 < n) {
            holding[e.0].push(r);
        }
    }
    let mut out = Reduced {
        own: Vec::new(),
        spent: Vec::new(),
        cost: 0,
    };
    let mut open: BTreeSet<(usize, usize)> =
        rows.iter().enumerate().map(|(r, l)| (l.len(), r)).collect();
    // The shortest row next, and in it the column in the fewest others, keep the rest short
    // (Markowitz, *The Elimination Form of the Inverse*, 1957).
    while let Some((_, r)) = open.pop_first() {
        let row = std::mem::take(&mut rows[r]);
        let inside = || row.iter().filter(|e| e.0 < n);
        let most = inside().fold(0.0, |m: f64, e| m.max(e.1.abs()));
        if most <= least {
            out.spent.push(row);
            continue;
        }
        let Some(&(column, own)) = inside()
            .filter(|e| e.1.abs() >= 0.1 * most)
            .min_by_key(|e| holding[e.0].len())
        else {
            continue;
        };
        for other in std::mem::take(&mut holding[column]) {
            let Ok(at) = rows[other].binary_search_by_key(&column, |e| e.0) else {
                continue;
            };
            let f = rows[other][at].1 / own;
            out.cost += rows[other].len() + row.len();
            let mut sum = Row::with_capacity(rows[other].len() + row.len());
            let mut old = rows[other].iter().copied().peekable();
            for &(c, v) in &row {
                while let Some(e) = old.next_if(|e| e.0 < c) {
                    sum.push(e);
                }
                let had = old.next_if(|e| e.0 == c);
                let v = had.map_or(0.0, |e| e.1) - f * v;
                if c != column && v.abs() > 1e-13 {
                    if had.is_none() && c < n {
                        holding[c].push(other);
                    }
                    sum.push((c, v));
                }
            }
            sum.extend(old);
            open.remove(&(rows[other].len(), other));
            open.insert((sum.len(), other));
            rows[other] = sum;
        }
        out.own.push((column, row));
    }
    out
}

impl Reduced {
    /// A motion of `n` unknowns that every row allows, with a part of each that there is: an
    /// unknown that stays in it stays in all of them.
    pub(super) fn motion(&self, n: usize) -> Vec<f64> {
        // Each unknown that is free goes by a different, odd amount, so that no two cancel.
        let mut out: Vec<f64> = (0..n)
            .map(|k| 1.0 + (k as f64 * 0.618_033_988_749_894_9).fract())
            .collect();
        for &(column, _) in &self.own {
            out[column] = 0.0;
        }
        for (column, row) in self.own.iter().rev() {
            let (mut own, mut sum) = (1.0, 0.0);
            for &(c, v) in row.iter().filter(|e| e.0 < n) {
                match c == *column {
                    true => own = v,
                    false => sum += v * out[c],
                }
            }
            out[*column] = -sum / own;
        }
        out
    }
}
