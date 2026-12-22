//! Protein chains in PDB files, matched to the query by pairwise alignment.
//!
//! Alignment with affine gaps: Gotoh O (1982) J Mol Biol 162:705-708. Gaps at the ends are free,
//! because structures usually cover part of a sequence.

use crate::{Error, Report};
use serde::Serialize;
use std::fmt::Write;

const MAX_BYTES: usize = 128 * 1024 * 1024;
const MAX_CELLS: usize = 100_000_000;
/// Below this identity the chain is treated as another protein.
const LOWEST_IDENTITY: f64 = 0.3;
const GOOD_IDENTITY: f64 = 0.9;

#[derive(Debug, Clone, PartialEq, Eq)]
struct Residue {
    /// Residue number and insertion code, columns 23-27.
    id: String,
    name: String,
    letter: u8,
}

#[derive(Debug, Clone)]
struct Chain {
    id: char,
    residues: Vec<Residue>,
}

/// The first model of a PDB file.
#[derive(Debug, Clone)]
pub struct Structure {
    text: String,
    chains: Vec<Chain>,
}

/// Residues of one chain matched to sites of the query.
#[derive(Debug, Clone, Serialize)]
pub struct Mapping {
    pub chain: char,
    /// Identical residues among matched ones.
    pub identity: f64,
    pub warnings: Vec<String>,
    pub residues: Vec<MappedResidue>,
}

#[derive(Debug, Clone, Serialize)]
pub struct MappedResidue {
    /// Position in the query.
    pub position: usize,
    pub id: String,
    pub name: String,
    pub grade: u8,
}

struct Atom<'a> {
    chain: char,
    id: &'a str,
    name: &'a str,
}

fn atom(line: &str) -> Option<Atom<'_>> {
    let modified = line.starts_with("HETATM") && line.get(17..20).is_some_and(|name| one_letter(name) != b'X');
    if !(line.starts_with("ATOM  ") || modified) {
        return None;
    }
    let name = line.get(17..20)?.trim();
    // Nucleotides have names of one or two letters.
    if name.len() != 3 {
        return None;
    }
    Some(Atom { chain: line.get(21..22)?.chars().next()?, id: line.get(22..27)?.trim(), name })
}

fn one_letter(name: &str) -> u8 {
    match name {
        "ALA" => b'A',
        "ARG" => b'R',
        "ASN" => b'N',
        "ASP" => b'D',
        "CYS" | "CSO" | "CME" => b'C',
        "GLN" => b'Q',
        "GLU" => b'E',
        "GLY" => b'G',
        "HIS" => b'H',
        "ILE" => b'I',
        "LEU" => b'L',
        "LYS" | "MLY" | "KCX" => b'K',
        "MET" | "MSE" => b'M',
        "PHE" => b'F',
        "PRO" | "HYP" => b'P',
        "SER" | "SEP" => b'S',
        "THR" | "TPO" => b'T',
        "TRP" => b'W',
        "TYR" | "PTR" => b'Y',
        "VAL" => b'V',
        _ => b'X',
    }
}

impl Structure {
    pub fn parse(text: &str) -> Result<Self, Error> {
        if text.len() > MAX_BYTES {
            return Err(Error::TooLarge { what: "structure file, in bytes", found: text.len(), limit: MAX_BYTES });
        }
        let mut chains: Vec<Chain> = Vec::new();
        for atom in text.lines().take_while(|line| !line.starts_with("ENDMDL")).filter_map(atom) {
            let index = chains.iter().position(|c| c.id == atom.chain).unwrap_or_else(|| {
                chains.push(Chain { id: atom.chain, residues: Vec::new() });
                chains.len() - 1
            });
            let residues = &mut chains[index].residues;
            if residues.last().is_none_or(|last| last.id != atom.id) {
                residues.push(Residue { id: atom.id.to_owned(), name: atom.name.to_owned(), letter: one_letter(atom.name) });
            }
        }
        if chains.is_empty() {
            return Err(Error::BadStructure { reason: "has no protein atoms" });
        }
        Ok(Self { text: text.to_owned(), chains })
    }

    pub fn chain_ids(&self) -> Vec<char> {
        self.chains.iter().map(|c| c.id).collect()
    }

    pub fn map(&self, report: &Report, chain: char) -> Result<Mapping, Error> {
        let found = self.chains.iter().find(|c| c.id == chain).ok_or_else(|| Error::UnknownChain {
            chain: chain.to_string(),
            available: self.chain_ids().iter().map(char::to_string).collect::<Vec<_>>().join(", "),
        })?;
        let query: Vec<u8> = report.sites.iter().map(|s| u8::try_from(s.residue).unwrap_or(b'X')).collect();
        let letters: Vec<u8> = found.residues.iter().map(|r| r.letter).collect();
        let pairs = align(&query, &letters)?;
        let identical = pairs.iter().filter(|&&(q, r)| query[q] == letters[r]).count();
        let identity = if pairs.is_empty() { 0.0 } else { identical as f64 / pairs.len() as f64 };
        // Short chance matches at the ends can look identical, so compare with the shorter sequence.
        let coverage = identical as f64 / query.len().min(letters.len()) as f64;
        if coverage < LOWEST_IDENTITY {
            return Err(Error::StructureMismatch { chain: chain.to_string(), identity_percent: (coverage * 100.0) as usize });
        }
        let mut warnings = Vec::new();
        if identity < GOOD_IDENTITY {
            warnings.push(format!("Chain {chain} and the query are {:.0}% identical. Check that they are the same protein.", identity * 100.0));
        }
        let residues = pairs
            .iter()
            .map(|&(q, r)| {
                let (site, residue) = (&report.sites[q], &found.residues[r]);
                MappedResidue { position: site.position, id: residue.id.clone(), name: residue.name.clone(), grade: site.grade }
            })
            .collect();
        Ok(Mapping { chain, identity, warnings, residues })
    }

    /// The PDB file with grades in the B-factor column. Atoms without a grade get 0.
    pub fn with_grades(&self, mapping: &Mapping) -> String {
        let mut text = String::with_capacity(self.text.len());
        for line in self.text.lines() {
            let is_atom = line.starts_with("ATOM  ") || line.starts_with("HETATM");
            let (Some(head), Some(chain), Some(id), true) = (line.get(..60), line.get(21..22), line.get(22..27), is_atom) else {
                text.push_str(line);
                text.push('\n');
                continue;
            };
            let same_chain = chain.starts_with(mapping.chain) && atom(line).is_some();
            let grade = mapping.residues.iter().find(|r| same_chain && r.id == id.trim()).map_or(0, |r| r.grade);
            // Writing to a String cannot fail.
            let _ = writeln!(text, "{head}{:6.2}{}", f64::from(grade), line.get(66..).unwrap_or(""));
        }
        text
    }
}

/// Global alignment with free end gaps. Returns matched index pairs in order.
fn align(a: &[u8], b: &[u8]) -> Result<Vec<(usize, usize)>, Error> {
    const OPEN: i32 = 11;
    const EXTEND: i32 = 1;
    const NEVER: i32 = i32::MIN / 2;
    let width = b.len() + 1;
    let cells = (a.len() + 1).saturating_mul(width);
    if cells > MAX_CELLS {
        return Err(Error::TooLarge { what: "product of query and chain length", found: cells, limit: MAX_CELLS });
    }
    let score = |x: u8, y: u8| {
        if x == b'X' || y == b'X' {
            0
        } else if x == y {
            5
        } else {
            -4
        }
    };
    // States: 0 = matched, 1 = gap in b, 2 = gap in a. `from` packs the previous state of each.
    let mut from = vec![0_u8; cells];
    let mut above = vec![[0, NEVER, NEVER]; width];
    let mut end = (0, a.len(), 0, 0);
    let best_of = |s: [i32; 3]| (0..3).fold(0, |best, k| if s[k] > s[best] { k } else { best });
    for i in 1..=a.len() {
        let mut row = vec![[0, NEVER, NEVER]; width];
        for j in 1..width {
            let diagonal = above[j - 1];
            let matched = best_of(diagonal);
            let up = above[j].map(|s| s - OPEN);
            let up = [up[0], up[1] + OPEN - EXTEND, up[2]];
            let left = row[j - 1].map(|s| s - OPEN);
            let left = [left[0], left[1], left[2] + OPEN - EXTEND];
            let (gap_b, gap_a) = (best_of(up), best_of(left));
            row[j] = [diagonal[matched] + score(a[i - 1], b[j - 1]), up[gap_b], left[gap_a]];
            from[i * width + j] = (matched | gap_b << 2 | gap_a << 4) as u8;
            if (i == a.len() || j == b.len()) && row[j][0] > end.0 {
                end = (row[j][0], i, j, 0);
            }
        }
        above = row;
    }
    let (_, mut i, mut j, mut state) = end;
    let mut pairs = Vec::new();
    while i > 0 && j > 0 {
        let packed = usize::from(from[i * width + j]);
        match state {
            0 => {
                pairs.push((i - 1, j - 1));
                state = packed & 3;
                (i, j) = (i - 1, j - 1);
            }
            1 => {
                state = packed >> 2 & 3;
                i -= 1;
            }
            _ => {
                state = packed >> 4 & 3;
                j -= 1;
            }
        }
    }
    pairs.reverse();
    Ok(pairs)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alignment_handles_missing_loops_and_overhangs() {
        let full = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ";
        // Lacks the first three residues, a loop of five, and has a tag at the end.
        let chain = b"AYIAKQRQISFSRQLEERLGLIEVQHHH";
        let pairs = align(full, chain).unwrap();
        assert_eq!(pairs.first(), Some(&(3, 0)));
        assert_eq!(pairs.last(), Some(&(32, 24)));
        assert_eq!(pairs.len(), 25);
        assert!(pairs.iter().all(|&(x, y)| full[x] == chain[y]));
    }

    #[test]
    fn structure_errors_are_named() {
        assert!(matches!(Structure::parse("HEADER\n"), Err(Error::BadStructure { .. })));
        // Characters of several bytes in fixed columns must not panic.
        assert!(matches!(Structure::parse("ATOM      1  CA  é\u{1F600}ALA A   1"), Err(Error::BadStructure { .. })));
    }
}
