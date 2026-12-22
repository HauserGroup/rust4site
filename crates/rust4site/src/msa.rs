//! Alignment parsing: FASTA, A3M, Clustal and Stockholm, detected from the content.

use crate::Error;
use std::collections::HashMap;

pub const MAX_BYTES: usize = 64 * 1024 * 1024;
pub const MAX_SEQUENCES: usize = 2_000;
pub const MAX_COLUMNS: usize = 20_000;
const MIN_SEQUENCES: usize = 3;

/// Amino acids in the order used by all matrices.
pub const AMINO_ACIDS: &[u8; 20] = b"ARNDCQEGHILKMFPSTWYV";
const ALL: u32 = (1 << 20) - 1;

/// One alignment cell: the letter shown to the user and the amino acids it may stand for.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Cell {
    letter: u8,
    mask: u32,
}

impl Cell {
    fn parse(byte: u8) -> Option<Self> {
        let letter = byte.to_ascii_uppercase();
        let mask = match letter {
            b'-' | b'.' | b'~' => return Some(Self { letter: b'-', mask: ALL }),
            b'?' | b'*' => return Some(Self { letter: b'X', mask: ALL }),
            // Selenocysteine and pyrrolysine are in no matrix: keep the letter, treat as unknown.
            b'X' | b'U' | b'O' => ALL,
            b'B' => mask_of(b"ND"),
            b'Z' => mask_of(b"QE"),
            b'J' => mask_of(b"IL"),
            _ => match mask_of(&[letter]) {
                0 => return None,
                mask => mask,
            },
        };
        Some(Self { letter, mask })
    }

    pub fn letter(self) -> char {
        char::from(self.letter)
    }

    pub fn is_gap(self) -> bool {
        self.letter == b'-'
    }

    /// Gap or unknown residue: carries no information about the site.
    pub fn is_missing(self) -> bool {
        self.mask == ALL
    }

    /// Index of the amino acid when there is no ambiguity.
    pub fn amino_acid(self) -> Option<usize> {
        self.mask.is_power_of_two().then(|| self.mask.trailing_zeros() as usize)
    }

    pub(crate) fn mask(self) -> u32 {
        self.mask
    }
}

fn mask_of(letters: &[u8]) -> u32 {
    AMINO_ACIDS.iter().enumerate().filter(|(_, aa)| letters.contains(aa)).fold(0, |mask, (i, _)| mask | (1 << i))
}

/// A validated alignment: unique names, equal lengths, at least three sequences.
#[derive(Debug, Clone)]
pub struct Msa {
    names: Vec<String>,
    rows: Vec<Vec<Cell>>,
    format: &'static str,
}

impl Msa {
    pub fn parse(text: &str) -> Result<Self, Error> {
        Self::parse_up_to(text, MAX_SEQUENCES)
    }

    pub(crate) fn parse_up_to(text: &str, most: usize) -> Result<Self, Error> {
        if text.len() > MAX_BYTES {
            return Err(Error::TooLarge { what: "alignment file, in bytes", found: text.len(), limit: MAX_BYTES });
        }
        let text = text.trim_start_matches('\u{feff}');
        let first = text.lines().map(str::trim).find(|line| !line.is_empty()).ok_or(Error::EmptyAlignment)?;
        if first.starts_with('>') {
            Self::from_fasta(text, most)
        } else if first.starts_with("# STOCKHOLM") {
            Self::from_blocks(text, most, "Stockholm")
        } else if ["CLUSTAL", "MUSCLE", "PROBCONS", "MAFFT"].iter().any(|tag| first.to_ascii_uppercase().starts_with(tag)) {
            Self::from_blocks(text, most, "Clustal")
        } else {
            Err(Error::BadLine { format: "uploaded", line: 1, reason: "is not the start of FASTA, A3M, Clustal or Stockholm text" })
        }
    }

    fn from_fasta(text: &str, most: usize) -> Result<Self, Error> {
        let mut raw = RawRows { most, ..RawRows::default() };
        for (index, line) in text.lines().enumerate() {
            if let Some(header) = line.strip_prefix('>') {
                let name =
                    header.split_whitespace().next().ok_or(Error::BadLine { format: "FASTA", line: index + 1, reason: "has no sequence name" })?;
                raw.start(name)?;
            } else {
                raw.append_to_last(line, index + 1)?;
            }
        }
        // A3M marks insertions relative to the query in lowercase; dropping them restores the columns.
        let width = |row: &Vec<u8>| row.len();
        let equal = raw.rows.windows(2).all(|pair| width(&pair[0]) == width(&pair[1]));
        if equal {
            return raw.finish("FASTA");
        }
        let kept = |row: &Vec<u8>| row.iter().filter(|b| !b.is_ascii_lowercase() && **b != b'.').count();
        if raw.rows.windows(2).all(|pair| kept(&pair[0]) == kept(&pair[1])) {
            for row in &mut raw.rows {
                row.retain(|b| !b.is_ascii_lowercase() && *b != b'.');
            }
            return raw.finish("A3M");
        }
        raw.finish("FASTA")
    }

    fn from_blocks(text: &str, most: usize, format: &'static str) -> Result<Self, Error> {
        let mut raw = RawRows { most, ..RawRows::default() };
        for (index, line) in text.lines().enumerate().skip_while(|(_, line)| line.trim().is_empty()).skip(1) {
            let conservation_line = line.starts_with(char::is_whitespace);
            if line.trim().is_empty() || conservation_line || line.starts_with('#') {
                continue;
            }
            if line.starts_with("//") {
                break;
            }
            let mut fields = line.split_whitespace();
            let (Some(name), Some(residues)) = (fields.next(), fields.next()) else {
                return Err(Error::BadLine { format, line: index + 1, reason: "needs a name and a sequence" });
            };
            raw.append(name, residues)?;
        }
        raw.finish(format)
    }

    pub fn names(&self) -> &[String] {
        &self.names
    }

    pub fn rows(&self) -> &[Vec<Cell>] {
        &self.rows
    }

    pub fn columns(&self) -> usize {
        self.rows.first().map_or(0, Vec::len)
    }

    pub fn format(&self) -> &'static str {
        self.format
    }

    pub fn index_of(&self, name: &str) -> Option<usize> {
        self.names.iter().position(|n| n == name)
    }
}

#[derive(Default)]
struct RawRows {
    names: Vec<String>,
    rows: Vec<Vec<u8>>,
    index: HashMap<String, usize>,
    /// Number of sequences to accept.
    most: usize,
}

impl RawRows {
    fn start(&mut self, name: &str) -> Result<usize, Error> {
        let next = self.names.len();
        if next == self.most {
            return Err(Error::TooLarge { what: "number of sequences", found: next + 1, limit: self.most });
        }
        if self.index.insert(name.to_owned(), next).is_some() {
            return Err(Error::DuplicateName { sequence: name.to_owned() });
        }
        self.names.push(name.to_owned());
        self.rows.push(Vec::new());
        Ok(next)
    }

    fn append(&mut self, name: &str, residues: &str) -> Result<(), Error> {
        let row = match self.index.get(name) {
            Some(&row) => row,
            None => self.start(name)?,
        };
        self.extend(row, residues);
        Ok(())
    }

    fn append_to_last(&mut self, residues: &str, line: usize) -> Result<(), Error> {
        if residues.trim().is_empty() {
            return Ok(());
        }
        let row = self.rows.len().checked_sub(1).ok_or(Error::BadLine { format: "FASTA", line, reason: "comes before the first '>' line" })?;
        self.extend(row, residues);
        Ok(())
    }

    fn extend(&mut self, row: usize, residues: &str) {
        if let Some(row) = self.rows.get_mut(row) {
            row.extend(residues.bytes().filter(|b| !b.is_ascii_whitespace()));
        }
    }

    fn finish(self, format: &'static str) -> Result<Msa, Error> {
        let expected = self.rows.first().map(Vec::len).ok_or(Error::EmptyAlignment)?;
        if expected == 0 {
            return Err(Error::EmptyAlignment);
        }
        for (name, row) in self.names.iter().zip(&self.rows) {
            if row.len() != expected {
                return Err(Error::UnequalLengths { sequence: name.clone(), found: row.len(), expected });
            }
        }
        if expected > MAX_COLUMNS {
            return Err(Error::TooLarge { what: "number of columns", found: expected, limit: MAX_COLUMNS });
        }
        if self.names.len() < MIN_SEQUENCES {
            return Err(Error::TooFewSequences { found: self.names.len(), required: MIN_SEQUENCES });
        }
        let mut rows = Vec::with_capacity(self.rows.len());
        for (name, row) in self.names.iter().zip(&self.rows) {
            let cells: Result<Vec<Cell>, Error> = row
                .iter()
                .enumerate()
                .map(|(i, &b)| {
                    Cell::parse(b).ok_or_else(|| Error::BadCharacter { sequence: name.clone(), position: i + 1, character: char::from(b) })
                })
                .collect();
            rows.push(cells?);
        }
        Ok(Msa { names: self.names, rows, format })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn letters(msa: &Msa, row: usize) -> String {
        msa.rows()[row].iter().map(|c| c.letter()).collect()
    }

    #[test]
    fn formats_give_the_same_alignment() {
        let fasta = ">a first\nAC-\nD\n>b\nACED\n>c\nAC.D\n";
        let clustal = "CLUSTAL W (1.8)\n\na   AC-  3\nb   ACE  3\nc   AC-  3\n    **\n\na   D\nb   D\nc   D\n";
        let stockholm = "# STOCKHOLM 1.0\n#=GF ID x\na AC-D\nb ACED\nc AC-D\n#=GC RF xxxx\n//\n";
        let a3m = ">a\nAC-D\n>b\nACggED\n>c\nAC-D\n";
        for (text, format) in [(fasta, "FASTA"), (clustal, "Clustal"), (stockholm, "Stockholm"), (a3m, "A3M")] {
            let msa = Msa::parse(text).unwrap();
            assert_eq!(msa.format(), format);
            assert_eq!(msa.names(), ["a", "b", "c"]);
            assert_eq!([letters(&msa, 0), letters(&msa, 1), letters(&msa, 2)], ["AC-D", "ACED", "AC-D"], "{format}");
        }
    }

    #[test]
    fn bad_alignments_are_named() {
        let parse = |text: &str| Msa::parse(text).unwrap_err();
        assert_eq!(parse(" \n"), Error::EmptyAlignment);
        assert_eq!(parse(">a\nAC\n>b\nACD\n>c\nAC\n"), Error::UnequalLengths { sequence: "b".into(), found: 3, expected: 2 });
        assert_eq!(parse(">a\nAC\n>a\nAC\n"), Error::DuplicateName { sequence: "a".into() });
        assert_eq!(parse(">a\nAC\n>b\nA1\n>c\nAC\n"), Error::BadCharacter { sequence: "b".into(), position: 2, character: '1' });
        assert_eq!(parse(">a\nAC\n>b\nAC\n"), Error::TooFewSequences { found: 2, required: 3 });
        assert!(matches!(parse("hello"), Error::BadLine { line: 1, .. }));
        let many: String = (0..=MAX_SEQUENCES).map(|i| format!(">{i}\nA\n")).collect();
        assert_eq!(parse(&many), Error::TooLarge { what: "number of sequences", found: MAX_SEQUENCES + 1, limit: MAX_SEQUENCES });
    }

    #[test]
    fn ambiguity_codes_keep_their_meaning() {
        assert_eq!(Cell::parse(b'b').unwrap().mask().count_ones(), 2);
        assert_eq!(Cell::parse(b'W').unwrap().amino_acid(), Some(17));
        assert!(Cell::parse(b'X').unwrap().is_missing() && !Cell::parse(b'X').unwrap().is_gap());
        assert!(Cell::parse(b'-').unwrap().is_gap());
    }
}
