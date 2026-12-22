//! Unrooted trees: Newick text, and neighbor joining on maximum likelihood distances.
//!
//! Neighbor joining: Saitou N, Nei M (1987) Mol Biol Evol 4:406-425, in the form of
//! Studier JA, Keppler KJ (1988) Mol Biol Evol 5:729-731.

use crate::Error;
use crate::model::{Model, N};
use crate::msa::{Cell, Msa};
use crate::optimize::{Search, minimize};
use std::collections::HashMap;
use std::fmt::Write;

pub(crate) const MIN_LENGTH: f64 = 1e-6;
pub(crate) const MAX_LENGTH: f64 = 10.0;
const DEFAULT_LENGTH: f64 = 0.05;
const MAX_NEWICK_BYTES: usize = 4 * 1024 * 1024;

#[derive(Debug, Clone, Default)]
pub(crate) struct Node {
    pub parent: Option<usize>,
    pub children: Vec<usize>,
    /// Length of the branch to the parent. Unused at the root.
    pub length: f64,
    /// Row in the alignment, for leaves.
    pub sequence: Option<usize>,
}

/// Nodes are stored children first, so index order is a valid bottom-up order and the root is last.
#[derive(Debug, Clone)]
pub(crate) struct Tree {
    pub nodes: Vec<Node>,
}

impl Tree {
    pub fn root(&self) -> usize {
        self.nodes.len() - 1
    }

    /// Renumber so that every child comes before its parent.
    fn ordered(nodes: &[Node], root: usize) -> Self {
        let mut order = Vec::with_capacity(nodes.len());
        let mut stack = vec![root];
        while let Some(node) = stack.pop() {
            order.push(node);
            stack.extend(&nodes[node].children);
        }
        order.reverse();
        let mut new_index = vec![0; nodes.len()];
        for (new, &old) in order.iter().enumerate() {
            new_index[old] = new;
        }
        let renumber = |&old: &usize| Node {
            parent: nodes[old].parent.map(|p| new_index[p]),
            children: nodes[old].children.iter().map(|&c| new_index[c]).collect(),
            length: nodes[old].length,
            sequence: nodes[old].sequence,
        };
        Self { nodes: order.iter().map(renumber).collect() }
    }

    pub fn to_newick(&self, names: &[String]) -> String {
        enum Step {
            Open(usize),
            Text(char),
            Length(usize),
        }
        let mut text = String::new();
        let mut stack = vec![Step::Text(';'), Step::Open(self.root())];
        while let Some(step) = stack.pop() {
            match step {
                Step::Text(c) => text.push(c),
                Step::Length(node) => {
                    // Writing to a String cannot fail.
                    let _ = write!(text, ":{:.6}", self.nodes[node].length);
                }
                Step::Open(node) => {
                    let node_ref = &self.nodes[node];
                    if let Some(name) = node_ref.sequence.and_then(|s| names.get(s)) {
                        text.push_str(&quoted(name));
                        continue;
                    }
                    text.push('(');
                    stack.push(Step::Text(')'));
                    for (i, &child) in node_ref.children.iter().enumerate().rev() {
                        stack.push(Step::Length(child));
                        stack.push(Step::Open(child));
                        if i > 0 {
                            stack.push(Step::Text(','));
                        }
                    }
                }
            }
        }
        text
    }

    /// Reads one tree whose leaves are exactly the sequences in `msa`.
    /// The flag is true when branch lengths were missing and a default was used.
    pub fn from_newick(text: &str, msa: &Msa) -> Result<(Self, bool), Error> {
        if text.len() > MAX_NEWICK_BYTES {
            return Err(Error::TooLarge { what: "tree file, in bytes", found: text.len(), limit: MAX_NEWICK_BYTES });
        }
        let mut reader = Newick { bytes: text.as_bytes(), at: 0 };
        let (mut nodes, labels) = reader.read()?;

        let rows: HashMap<&str, usize> = msa.names().iter().enumerate().map(|(i, n)| (n.as_str(), i)).collect();
        let mut found = vec![false; rows.len()];
        for (node, label) in nodes.iter_mut().zip(&labels) {
            if !node.children.is_empty() {
                continue;
            }
            let row = *rows.get(label.as_str()).ok_or_else(|| Error::TreeNameNotInAlignment { name: label.clone() })?;
            if std::mem::replace(&mut found[row], true) {
                return Err(Error::DuplicateName { sequence: label.clone() });
            }
            node.sequence = Some(row);
        }
        if let Some(missing) = found.iter().position(|f| !f) {
            return Err(Error::SequenceNotInTree { name: msa.names()[missing].clone() });
        }

        let mut defaulted = false;
        for node in nodes.iter_mut().skip(1) {
            if node.length.is_nan() {
                node.length = DEFAULT_LENGTH;
                defaulted = true;
            }
            node.length = bounded_length(node.length);
        }
        // The model is reversible, so a root with two children is one branch cut in two.
        let mut root = 0;
        if let [first, second] = nodes[0].children[..] {
            let (inner, other) = if nodes[first].children.is_empty() { (second, first) } else { (first, second) };
            nodes[other].length += nodes[inner].length;
            nodes[other].parent = Some(inner);
            nodes[inner].children.push(other);
            nodes[inner].parent = None;
            root = inner;
        }
        Ok((Self::ordered(&nodes, root), defaulted))
    }

    pub fn neighbor_joining(msa: &Msa, model: &Model, progress: &mut dyn FnMut(f64)) -> Result<Self, Error> {
        let distances = distance_table(msa, model, progress)?;
        Ok(join_neighbors(distances))
    }
}

pub(crate) fn bounded_length(length: f64) -> f64 {
    length.clamp(MIN_LENGTH, MAX_LENGTH)
}

fn quoted(name: &str) -> String {
    if name.contains(|c: char| c.is_whitespace() || "()[]:;,'".contains(c)) { format!("'{}'", name.replace('\'', "''")) } else { name.to_owned() }
}

struct Newick<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl Newick<'_> {
    fn fail<T>(&self, reason: &'static str) -> Result<T, Error> {
        Err(Error::BadTree { position: self.at + 1, reason })
    }

    /// Next byte that is not white space or inside a `[comment]`.
    fn peek(&mut self) -> Option<u8> {
        loop {
            match self.bytes.get(self.at)? {
                b'[' => {
                    while *self.bytes.get(self.at)? != b']' {
                        self.at += 1;
                    }
                    self.at += 1;
                }
                b if b.is_ascii_whitespace() => self.at += 1,
                b => return Some(*b),
            }
        }
    }

    fn label(&mut self) -> Result<String, Error> {
        let mut label = Vec::new();
        if self.peek() == Some(b'\'') {
            self.at += 1;
            loop {
                match (self.bytes.get(self.at), self.bytes.get(self.at + 1)) {
                    (Some(b'\''), Some(b'\'')) => {
                        label.push(b'\'');
                        self.at += 2;
                    }
                    (Some(b'\''), _) => {
                        self.at += 1;
                        break;
                    }
                    (Some(&b), _) => {
                        label.push(b);
                        self.at += 1;
                    }
                    (None, _) => return self.fail("has a quoted name that never ends"),
                }
            }
        } else {
            while let Some(&b) = self.bytes.get(self.at).filter(|b| !b.is_ascii_whitespace() && !b"()[]:;,".contains(b)) {
                label.push(b);
                self.at += 1;
            }
        }
        String::from_utf8(label).or_else(|_| self.fail("has a name that is not text"))
    }

    /// Nodes in reading order (root first) and their labels. A missing length is NaN.
    fn read(&mut self) -> Result<(Vec<Node>, Vec<String>), Error> {
        let mut nodes = vec![Node { length: f64::NAN, ..Node::default() }];
        let mut labels = vec![String::new()];
        let mut current = 0;
        loop {
            // At the start of a node: go down through '(' or read a leaf.
            if self.peek() == Some(b'(') {
                self.at += 1;
                current = add_child(&mut nodes, &mut labels, current);
                continue;
            }
            labels[current] = self.label()?;
            if labels[current].is_empty() {
                return self.fail("has an empty name where a sequence is expected");
            }
            // After a node: read its length, then go to a sibling or up.
            loop {
                nodes[current].length = self.length()?;
                match (self.peek(), nodes[current].parent) {
                    (Some(b','), Some(parent)) => {
                        self.at += 1;
                        current = add_child(&mut nodes, &mut labels, parent);
                        break;
                    }
                    (Some(b')'), Some(parent)) => {
                        self.at += 1;
                        current = parent;
                        labels[current] = self.label()?;
                    }
                    (Some(b';') | None, None) => return Ok((nodes, labels)),
                    (_, Some(_)) => return self.fail("has a '(' that is never closed, or an unexpected character"),
                    (_, None) => return self.fail("has text after its end"),
                }
            }
        }
    }

    fn length(&mut self) -> Result<f64, Error> {
        if self.peek() != Some(b':') {
            return Ok(f64::NAN);
        }
        self.at += 1;
        match self.label()?.parse::<f64>() {
            Ok(length) if length.is_finite() => Ok(length),
            _ => self.fail("has a branch length that is not a number"),
        }
    }
}

fn add_child(nodes: &mut Vec<Node>, labels: &mut Vec<String>, parent: usize) -> usize {
    let child = nodes.len();
    nodes[parent].children.push(child);
    nodes.push(Node { parent: Some(parent), length: f64::NAN, ..Node::default() });
    labels.push(String::new());
    child
}

/// Maximum likelihood distance for each pair, with one rate for all sites.
fn distance_table(msa: &Msa, model: &Model, progress: &mut dyn FnMut(f64)) -> Result<Vec<Vec<f64>>, Error> {
    let rows: Vec<Vec<Option<usize>>> = msa.rows().iter().map(|row| row.iter().map(|cell: &Cell| cell.amino_acid()).collect()).collect();
    // pi_i P_ij(t) = sum_k terms[i][j][k] exp(values[k] t)
    let mut terms = vec![[[0.0; N]; N]; N];
    for i in 0..N {
        for j in 0..N {
            for k in 0..N {
                terms[i][j][k] = model.frequencies[i] * model.left[i][k] * model.right[k][j];
            }
        }
    }
    let count = rows.len();
    let mut table = vec![vec![0.0; count]; count];
    let mut used: Vec<(f64, &[f64; N])> = Vec::with_capacity(N * N);
    for a in 0..count {
        progress(1.0 - ((count - a) as f64 / count as f64).powi(2));
        for b in a + 1..count {
            let mut pairs = [[0_u32; N]; N];
            for (x, y) in rows[a].iter().zip(&rows[b]) {
                if let (Some(x), Some(y)) = (x, y) {
                    pairs[(*x).min(*y)][(*x).max(*y)] += 1;
                }
            }
            used.clear();
            for i in 0..N {
                used.extend((i..N).filter(|&j| pairs[i][j] > 0).map(|j| (f64::from(pairs[i][j]), &terms[i][j])));
            }
            let search = Search { lower: 0.0, upper: 5.0, start: 0.03, tolerance: 1e-3 };
            let (distance, _) = minimize(search, |t| {
                let decay = model.values.map(|v| (v * t).exp());
                Ok(-used.iter().map(|(n, term)| n * positive(dot(term, &decay)).ln()).sum::<f64>())
            })?;
            table[a][b] = distance;
            table[b][a] = distance;
        }
    }
    Ok(table)
}

fn dot(a: &[f64; N], b: &[f64; N]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Keeps rounding noise at very short times out of the logarithm. NaN passes through.
fn positive(p: f64) -> f64 {
    if p < f64::MIN_POSITIVE { f64::MIN_POSITIVE } else { p }
}

fn join_neighbors(mut d: Vec<Vec<f64>>) -> Tree {
    let leaves = d.len();
    let mut nodes: Vec<Node> = (0..leaves).map(|i| Node { sequence: Some(i), ..Node::default() }).collect();
    let mut active: Vec<usize> = (0..leaves).collect();
    let mut sums: Vec<f64> = d.iter().map(|row| row.iter().sum()).collect();
    while active.len() > 3 {
        let spread = (active.len() - 2) as f64;
        let mut best = (f64::INFINITY, 0, 1);
        for i in 0..active.len() {
            for j in i + 1..active.len() {
                let score = d[i][j] - (sums[i] + sums[j]) / spread;
                if score < best.0 {
                    best = (score, i, j);
                }
            }
        }
        let (_, i, j) = best;
        let to_i = 0.5 * d[i][j] + (sums[i] - sums[j]) / (2.0 * spread);
        let joined = nodes.len();
        nodes.push(Node { children: vec![active[i], active[j]], ..Node::default() });
        for (child, length) in [(active[i], to_i), (active[j], d[i][j] - to_i)] {
            nodes[child].parent = Some(joined);
            nodes[child].length = bounded_length(length);
        }
        let mut row: Vec<f64> = (0..active.len()).filter(|k| *k != i && *k != j).map(|k| 0.5 * (d[i][k] + d[j][k] - d[i][j])).collect();
        for gone in [j, i] {
            active.remove(gone);
            d.remove(gone);
            for other in &mut d {
                other.remove(gone);
            }
        }
        for (other, &x) in d.iter_mut().zip(&row) {
            other.push(x);
        }
        row.push(0.0);
        d.push(row);
        active.push(joined);
        // Recomputed, not updated in place, so rounding does not build up.
        sums = d.iter().map(|row| row.iter().sum()).collect();
    }
    let root = nodes.len();
    nodes.push(Node { children: active.clone(), ..Node::default() });
    for (k, &child) in active.iter().enumerate() {
        let (x, y) = ((k + 1) % 3, (k + 2) % 3);
        nodes[child].parent = Some(root);
        nodes[child].length = bounded_length(0.5 * (d[k][x] + d[k][y] - d[x][y]));
    }
    Tree::ordered(&nodes, root)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn msa(names: &[&str]) -> Msa {
        Msa::parse(&names.iter().map(|n| format!(">{n}\nACD\n")).collect::<String>()).unwrap()
    }

    fn path_lengths(tree: &Tree, leaves: usize) -> Vec<Vec<f64>> {
        let to_root = |leaf: usize| {
            let mut node = tree.nodes.iter().position(|n| n.sequence == Some(leaf)).unwrap();
            let mut path = vec![(node, 0.0)];
            let mut sum = 0.0;
            while let Some(parent) = tree.nodes[node].parent {
                sum += tree.nodes[node].length;
                node = parent;
                path.push((node, sum));
            }
            path
        };
        let distance = |a: usize, b: usize| {
            let other = to_root(b);
            to_root(a).iter().find_map(|(n, x)| other.iter().find(|(m, _)| m == n).map(|(_, y)| x + y)).unwrap()
        };
        (0..leaves).map(|a| (0..leaves).map(|b| if a == b { 0.0 } else { distance(a, b) }).collect()).collect()
    }

    #[test]
    fn neighbor_joining_recovers_an_additive_tree() {
        let text = "((a:0.1,b:0.2):0.05,(c:0.3,d:0.15):0.1,(e:0.2,f:0.02):0.3);";
        let (truth, _) = Tree::from_newick(text, &msa(&["a", "b", "c", "d", "e", "f"])).unwrap();
        let expected = path_lengths(&truth, 6);
        let found = path_lengths(&join_neighbors(expected.clone()), 6);
        for (x, y) in expected.iter().flatten().zip(found.iter().flatten()) {
            assert!((x - y).abs() < 1e-12);
        }
    }

    #[test]
    fn newick_round_trip_and_rooted_input() {
        let msa = msa(&["a", "b", "it's:c"]);
        let (tree, defaulted) = Tree::from_newick("((a:0.1,'it''s:c':0.2)95:0.1[note],b:0.3);", &msa).unwrap();
        assert!(!defaulted);
        assert_eq!(tree.to_newick(msa.names()), "(a:0.100000,'it''s:c':0.200000,b:0.400000);");
        let (_, defaulted) = Tree::from_newick("(a,b,'it''s:c')", &msa).unwrap();
        assert!(defaulted);
    }

    #[test]
    fn bad_trees_are_named() {
        let msa = msa(&["a", "b", "c"]);
        let parse = |text: &str| Tree::from_newick(text, &msa).unwrap_err();
        assert_eq!(parse("(a,b,x);"), Error::TreeNameNotInAlignment { name: "x".into() });
        assert_eq!(parse("(a,b);"), Error::SequenceNotInTree { name: "c".into() });
        assert_eq!(parse("(a,b,b);"), Error::DuplicateName { sequence: "b".into() });
        for text in ["", "(", "(a,b,c", "(a,b,c));", "(a:x,b,c);", "(a,,b,c);", "('a,b,c);", "[", "a:1e999;"] {
            assert!(matches!(parse(text), Error::BadTree { .. }), "{text}");
        }
        assert!(matches!(parse(&"(".repeat(100_000)), Error::BadTree { .. }));
    }
}
