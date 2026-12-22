//! Likelihood of an alignment on a tree, and branch length optimization.
//!
//! Pruning: Felsenstein J (1981) J Mol Evol 17:368-376.
//! Rate categories: Yang Z (1994) J Mol Evol 39:306-314.

use crate::Error;
use crate::model::{Model, N, Square, Vector};
use crate::msa::{Cell, Msa};
use crate::tree::{Tree, bounded_length};
use std::collections::HashMap;

/// Patterns handled together: small enough to stay in cache, and it bounds memory on large inputs.
const BLOCK: usize = 32;
const TINY: f64 = 1e-100;

/// Distinct alignment columns, so repeated columns are computed once.
pub(crate) struct Patterns {
    /// `cells[sequence][pattern]`
    cells: Vec<Vec<Cell>>,
    weights: Vec<f64>,
    /// Pattern of each alignment column.
    pub of_column: Vec<usize>,
}

impl Patterns {
    pub fn new(msa: &Msa) -> Self {
        let mut seen: HashMap<Vec<Cell>, usize> = HashMap::new();
        let mut cells = vec![Vec::new(); msa.rows().len()];
        let mut weights = Vec::new();
        let mut of_column = Vec::with_capacity(msa.columns());
        for column in 0..msa.columns() {
            let key: Vec<Cell> = msa.rows().iter().map(|row| row[column]).collect();
            let next = weights.len();
            let pattern = *seen.entry(key).or_insert_with_key(|key| {
                for (row, cell) in cells.iter_mut().zip(key) {
                    row.push(*cell);
                }
                weights.push(0.0);
                next
            });
            weights[pattern] += 1.0;
            of_column.push(pattern);
        }
        Self { cells, weights, of_column }
    }

    pub fn len(&self) -> usize {
        self.weights.len()
    }

    fn total(&self, per_pattern: impl Iterator<Item = f64>) -> f64 {
        self.weights.iter().zip(per_pattern).map(|(w, x)| w * x).sum()
    }
}

/// Partial likelihoods for one block of patterns: `values[node * BLOCK + pattern]`.
struct Partials {
    /// Subtree below a node, given the state at the node.
    below: Vec<Vector>,
    /// The same, given the state at the upper end of its branch.
    sent_up: Vec<Vector>,
    /// Everything outside a node's subtree, given the state at the upper end of its branch.
    outside: Vec<Vector>,
}

impl Partials {
    fn new(tree: &Tree) -> Self {
        let blank = vec![[1.0; N]; tree.nodes.len() * BLOCK];
        Self { below: blank.clone(), sent_up: blank.clone(), outside: blank }
    }
}

fn multiply(columns: &Square, v: &Vector) -> Vector {
    let mut out = [0.0; N];
    for (column, x) in columns.iter().zip(v) {
        for (o, p) in out.iter_mut().zip(column) {
            *o += p * x;
        }
    }
    out
}

fn multiply_into(target: &mut Vector, factor: &Vector) {
    for (t, f) in target.iter_mut().zip(factor) {
        *t *= f;
    }
}

/// Rescales a vector that is getting too small and returns the logarithm of what was taken out.
fn rescale(v: &mut Vector) -> f64 {
    let largest = v.iter().copied().fold(0.0, f64::max);
    if largest >= TINY || largest == 0.0 {
        return 0.0;
    }
    for x in v.iter_mut() {
        *x /= largest;
    }
    largest.ln()
}

pub(crate) struct Likelihood<'a> {
    model: &'a Model,
    patterns: &'a Patterns,
}

impl<'a> Likelihood<'a> {
    pub fn new(model: &'a Model, patterns: &'a Patterns) -> Self {
        Self { model, patterns }
    }

    fn transitions(&self, tree: &Tree, rate: f64) -> Vec<Square> {
        tree.nodes.iter().map(|node| self.model.transition_columns(node.length * rate)).collect()
    }

    /// Fills `below` and `sent_up` for patterns `start..start + size`; returns log scaling per pattern.
    fn go_up(&self, tree: &Tree, moves: &[Square], start: usize, size: usize, partials: &mut Partials) -> [f64; BLOCK] {
        let mut scale = [0.0; BLOCK];
        for (index, node) in tree.nodes.iter().enumerate() {
            for p in 0..size {
                let at = index * BLOCK + p;
                let mut below = [1.0; N];
                if let Some(sequence) = node.sequence {
                    let cell = self.patterns.cells[sequence][start + p];
                    if cell.is_missing() {
                        partials.sent_up[at] = below;
                        partials.below[at] = below;
                        continue;
                    }
                    if let Some(state) = cell.amino_acid() {
                        partials.sent_up[at] = moves[index][state];
                        below = [0.0; N];
                        below[state] = 1.0;
                        partials.below[at] = below;
                        continue;
                    }
                    for (state, x) in below.iter_mut().enumerate() {
                        *x = f64::from((cell.mask() >> state) & 1);
                    }
                } else {
                    for &child in &node.children {
                        multiply_into(&mut below, &partials.sent_up[child * BLOCK + p]);
                    }
                    scale[p] += rescale(&mut below);
                }
                partials.below[at] = below;
                if node.parent.is_some() {
                    partials.sent_up[at] = multiply(&moves[index], &below);
                }
            }
        }
        scale
    }

    /// Log likelihood of each pattern at each rate: `result[category][pattern]`.
    pub fn by_rate(&self, tree: &Tree, rates: &[f64]) -> Vec<Vec<f64>> {
        let mut partials = Partials::new(tree);
        let count = self.patterns.len();
        let one_rate = |&rate: &f64| {
            let moves = self.transitions(tree, rate);
            let mut result = Vec::with_capacity(count);
            for start in (0..count).step_by(BLOCK) {
                let size = BLOCK.min(count - start);
                let scale = self.go_up(tree, &moves, start, size, &mut partials);
                for p in 0..size {
                    let root = &partials.below[tree.root() * BLOCK + p];
                    let sum: f64 = root.iter().zip(&self.model.frequencies).map(|(x, f)| x * f).sum();
                    result.push(sum.ln() + scale[p]);
                }
            }
            result
        };
        rates.iter().map(one_rate).collect()
    }

    pub fn total(&self, tree: &Tree, rates: &[f64]) -> Result<f64, Error> {
        let posterior = Posterior::new(&self.by_rate(tree, rates));
        let total = self.patterns.total(posterior.log_likelihood.iter().copied());
        if total.is_finite() { Ok(total) } else { Err(Error::numerical("computing the likelihood", total)) }
    }

    /// First and second derivative of the total log likelihood for each branch.
    fn derivatives(&self, tree: &Tree, rates: &[f64], posterior: &Posterior) -> Vec<(f64, f64)> {
        let count = self.patterns.len();
        let branches = tree.root();
        let mut first = vec![0.0; branches * count];
        let mut second = vec![0.0; branches * count];
        let mut partials = Partials::new(tree);
        for (category, &rate) in rates.iter().enumerate() {
            let moves = self.transitions(tree, rate);
            // Coefficients of exp(value * t) and its derivatives, for each branch.
            let curves: Vec<[Vector; 3]> = tree.nodes[..branches]
                .iter()
                .map(|node| {
                    let speed = self.model.values.map(|v| v * rate);
                    let decay = speed.map(|s| (s * node.length).exp());
                    [decay, std::array::from_fn(|k| decay[k] * speed[k]), std::array::from_fn(|k| decay[k] * speed[k] * speed[k])]
                })
                .collect();
            for start in (0..count).step_by(BLOCK) {
                let size = BLOCK.min(count - start);
                self.go_up(tree, &moves, start, size, &mut partials);
                go_down(tree, &moves, size, &mut partials);
                for branch in 0..branches {
                    for p in 0..size {
                        let at = branch * BLOCK + p;
                        let [value, slope, bend] = self.along_branch(&partials.outside[at], &partials.below[at], &curves[branch]);
                        let weight = posterior.weight[category][start + p] / value;
                        first[branch * count + start + p] += weight * slope;
                        second[branch * count + start + p] += weight * bend;
                    }
                }
            }
        }
        (0..branches)
            .map(|branch| {
                let range = branch * count..(branch + 1) * count;
                let (d1, d2) = (&first[range.clone()], &second[range]);
                let slope = self.patterns.total(d1.iter().copied());
                let bend = self.patterns.total(d1.iter().zip(d2).map(|(a, b)| b - a * a));
                (slope, bend)
            })
            .collect()
    }

    /// Likelihood and its two derivatives in the branch length, from both ends of the branch.
    /// The unknown scaling of the partials is the same in all three and cancels in ratios.
    fn along_branch(&self, outside: &Vector, below: &Vector, curves: &[Vector; 3]) -> [f64; 3] {
        let (from_above, from_below) = (self.model.to_modes(outside), self.model.to_modes(below));
        let mut result = [0.0; 3];
        for k in 0..N {
            let both = from_above[k] * from_below[k];
            for (r, curve) in result.iter_mut().zip(curves) {
                *r += both * curve[k];
            }
        }
        result
    }

    /// Improves all branch lengths together until a step gains less than `tolerance` in log
    /// likelihood. Never returns a worse tree than it was given.
    ///
    /// Newton steps for each branch on its own ignore that neighboring branches trade off, which
    /// makes them short. Momentum makes up for that: Nesterov Y (1983) Soviet Math Dokl 27:372-376,
    /// restarted when it fails, after O'Donoghue B, Candes E (2015) Found Comput Math 15:715-732.
    pub fn optimize_branches(&self, tree: &mut Tree, rates: &[f64], tolerance: f64, on_step: &mut dyn FnMut()) -> Result<f64, Error> {
        const MAX_STEPS: usize = 100;
        const MAX_TRIALS: usize = 12;
        let mut posterior = Posterior::new(&self.by_rate(tree, rates));
        let mut best = self.patterns.total(posterior.log_likelihood.iter().copied());
        let mut current: Vec<f64> = tree.nodes.iter().map(|n| n.length).collect();
        let mut last_move = vec![0.0; current.len()];
        let mut run_length = 0.0;
        for _ in 0..MAX_STEPS {
            on_step();
            let mut step: Vec<f64> = self
                .derivatives(tree, rates, &posterior)
                .iter()
                .zip(&current)
                .map(|(&(slope, bend), &length)| {
                    let newton = if bend < 0.0 { length - slope / bend } else { length * if slope > 0.0 { 2.0 } else { 0.5 } };
                    // Stay within a factor of four: the quadratic is only trusted nearby.
                    newton.max(0.25 * length).min(4.0 * length + 0.01) - length
                })
                .collect();
            step.push(0.0); // The root has no branch.
            let mut momentum = run_length / (run_length + 3.0);
            let mut gain = 0.0;
            for _ in 0..MAX_TRIALS {
                for (index, node) in tree.nodes.iter_mut().enumerate() {
                    node.length = bounded_length(current[index] + step[index] + momentum * last_move[index]);
                }
                let trial = Posterior::new(&self.by_rate(tree, rates));
                let value = self.patterns.total(trial.log_likelihood.iter().copied());
                if value > best {
                    gain = value - best;
                    best = value;
                    posterior = trial;
                    break;
                }
                // First give up the momentum, then shorten the step.
                if momentum > 0.0 {
                    momentum = 0.0;
                    run_length = 0.0;
                } else {
                    step.iter_mut().for_each(|s| *s *= 0.5);
                }
            }
            run_length += 1.0;
            if gain > 0.0 {
                for ((old, last), node) in current.iter_mut().zip(&mut last_move).zip(&tree.nodes) {
                    *last = node.length - *old;
                    *old = node.length;
                }
            } else {
                for (node, old) in tree.nodes.iter_mut().zip(&current) {
                    node.length = *old;
                }
            }
            if gain < tolerance {
                break;
            }
        }
        if best.is_finite() { Ok(best) } else { Err(Error::numerical("optimizing branch lengths", best)) }
    }
}

/// Fills `outside`, from the root towards the leaves.
fn go_down(tree: &Tree, moves: &[Square], size: usize, partials: &mut Partials) {
    for (parent, node) in tree.nodes.iter().enumerate().rev() {
        for p in 0..size {
            let from_above = if node.parent.is_some() && !node.children.is_empty() {
                multiply(&moves[parent], &partials.outside[parent * BLOCK + p])
            } else {
                [1.0; N]
            };
            for &child in &node.children {
                let mut outside = from_above;
                for &sibling in node.children.iter().filter(|&&c| c != child) {
                    multiply_into(&mut outside, &partials.sent_up[sibling * BLOCK + p]);
                }
                rescale(&mut outside);
                partials.outside[child * BLOCK + p] = outside;
            }
        }
    }
}

/// Probability of each rate category given a pattern, with equal prior weights.
pub(crate) struct Posterior {
    /// `weight[category][pattern]`
    pub weight: Vec<Vec<f64>>,
    pub log_likelihood: Vec<f64>,
}

impl Posterior {
    pub fn new(by_rate: &[Vec<f64>]) -> Self {
        let patterns = by_rate.first().map_or(0, Vec::len);
        let mut weight = by_rate.to_vec();
        let mut log_likelihood = Vec::with_capacity(patterns);
        for p in 0..patterns {
            let largest = by_rate.iter().map(|c| c[p]).fold(f64::NEG_INFINITY, f64::max);
            let sum: f64 = by_rate.iter().map(|c| (c[p] - largest).exp()).sum();
            for category in &mut weight {
                category[p] = (category[p] - largest).exp() / sum;
            }
            log_likelihood.push(largest + (sum / by_rate.len() as f64).ln());
        }
        Self { weight, log_likelihood }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{Matrix, gamma_rates};

    const FOUR: &str = ">a\nACDWB-LK\n>b\nACEWDXLR\n>c\nSCDYN-IK\n>d\nTCQWDAVK\n";

    /// Sums over the states of both inner nodes of ((a,b),c,d) directly.
    fn brute_force(msa: &Msa, model: &Model, lengths: [f64; 5], rates: &[f64]) -> f64 {
        let mut total = 0.0;
        for column in 0..msa.columns() {
            let allowed: Vec<Vec<usize>> = msa.rows().iter().map(|r| (0..N).filter(|s| r[column].mask() >> s & 1 == 1).collect()).collect();
            let mut site = 0.0;
            for rate in rates {
                let p: Vec<Square> = lengths.iter().map(|t| model.transition_columns(t * rate)).collect();
                let leaf = |which: usize, from: usize| allowed[which].iter().map(|&to| p[which][to][from]).sum::<f64>();
                for x in 0..N {
                    for y in 0..N {
                        site += model.frequencies[x] * leaf(2, x) * leaf(3, x) * p[4][y][x] * leaf(0, y) * leaf(1, y);
                    }
                }
            }
            total += (site / rates.len() as f64).ln();
        }
        total
    }

    #[test]
    fn matches_brute_force_and_does_not_depend_on_the_root() {
        let msa = Msa::parse(FOUR).unwrap();
        let model = Model::new(Matrix::Lg).unwrap();
        let rates = gamma_rates(0.7, 4).unwrap();
        let patterns = Patterns::new(&msa);
        let likelihood = Likelihood::new(&model, &patterns);
        let expected = brute_force(&msa, &model, [0.1, 0.2, 0.3, 0.4, 0.15], &rates);
        for text in ["((a:0.1,b:0.2):0.15,c:0.3,d:0.4);", "(a:0.1,b:0.2,(c:0.3,d:0.4):0.15);", "(a:0.05,(b:0.2,(c:0.3,d:0.4):0.15):0.05);"] {
            let (tree, _) = Tree::from_newick(text, &msa).unwrap();
            let found = likelihood.total(&tree, &rates).unwrap();
            assert!((found - expected).abs() < 1e-9, "{text}: {found} vs {expected}");
        }
    }

    #[test]
    fn derivatives_match_finite_differences() {
        let msa = Msa::parse(FOUR).unwrap();
        let model = Model::new(Matrix::Wag).unwrap();
        let rates = gamma_rates(0.7, 4).unwrap();
        let patterns = Patterns::new(&msa);
        let likelihood = Likelihood::new(&model, &patterns);
        let (tree, _) = Tree::from_newick("((a:0.1,b:0.2):0.15,c:0.3,d:0.4);", &msa).unwrap();
        let exact = likelihood.derivatives(&tree, &rates, &Posterior::new(&likelihood.by_rate(&tree, &rates)));
        let h = 1e-4;
        for branch in 0..tree.root() {
            let at = |shift: f64| {
                let mut moved = tree.clone();
                moved.nodes[branch].length += shift;
                likelihood.total(&moved, &rates).unwrap()
            };
            let (slope, bend) = ((at(h) - at(-h)) / (2.0 * h), (at(h) - 2.0 * at(0.0) + at(-h)) / (h * h));
            assert!((exact[branch].0 - slope).abs() < 1e-4 * (1.0 + slope.abs()), "slope {slope} vs {}", exact[branch].0);
            assert!((exact[branch].1 - bend).abs() < 1e-3 * (1.0 + bend.abs()), "bend {bend} vs {}", exact[branch].1);
        }
    }

    #[test]
    fn deep_trees_do_not_underflow() {
        // Without rescaling, the product over 600 distant leaves is far below the smallest f64.
        let text: String = (0..600).map(|i| format!(">s{i}\n{}\n", char::from(crate::msa::AMINO_ACIDS[i % 20]))).collect();
        let msa = Msa::parse(&text).unwrap();
        let mut newick = String::from("(s0:3,s1:3)");
        for i in 2..600 {
            newick = format!("({newick}:1,s{i}:3)");
        }
        let (tree, _) = Tree::from_newick(&newick, &msa).unwrap();
        let model = Model::new(Matrix::Jtt).unwrap();
        let patterns = Patterns::new(&msa);
        let total = Likelihood::new(&model, &patterns).total(&tree, &[1.0]).unwrap();
        assert!(total < -1_000.0 && total > -3_000.0, "{total}");
    }
}
