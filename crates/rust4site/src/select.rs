//! Picks homologs from an alignment that is too deep to calculate with.
//!
//! The rules and limits are those of ConSurf: Ashkenazy H et al. (2016) Nucleic Acids Res 44:W344-W350.

use crate::Error;
use crate::msa::{Cell, Msa};

/// Sequences to keep, the query included.
const KEPT: usize = 150;
/// Sequences to read. Searches of large databases return thousands.
const DEEPEST: usize = 50_000;
const LOWEST_COVERAGE: f64 = 0.60;
const LOWEST_IDENTITY: f64 = 0.35;
/// Above this, a sequence repeats the query or a sequence that was kept before it.
const HIGHEST_IDENTITY: f64 = 0.95;

/// Homologs picked from a deep alignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Selection {
    /// FASTA text, the query first.
    pub alignment: String,
    /// Sequences that were read.
    pub found: usize,
    /// Sequences that passed the limits on coverage, identity and repeats.
    pub suitable: usize,
    pub kept: usize,
}

/// Picks up to 150 sequences. The first sequence is the query, and gets the name `query`. The others
/// should be sorted from the best match to the worst: they are taken evenly over the whole list.
pub fn select_homologs(text: &str, query: &str) -> Result<Selection, Error> {
    let msa = Msa::parse_up_to(text, DEEPEST)?;
    let (Some(first), Some(others)) = (msa.rows().first(), msa.rows().get(1..)) else { return Err(Error::EmptyAlignment) };
    // Columns where the query has a gap say nothing about the query.
    let columns: Vec<usize> = (0..msa.columns()).filter(|&c| !first[c].is_gap()).collect();
    if columns.is_empty() {
        return Err(Error::EmptyQuery { query: query.to_owned() });
    }
    let project = |row: &[Cell]| columns.iter().map(|&c| row[c]).collect::<Vec<_>>();
    let target = project(first);

    let mut suitable: Vec<(&str, Vec<Cell>)> = Vec::new();
    for (name, row) in msa.names().iter().skip(1).zip(others) {
        let row = project(row);
        let covered = residues(&row);
        let same = row.iter().zip(&target).filter(|(a, b)| !a.is_gap() && a == b).count();
        let coverage = covered as f64 / target.len() as f64;
        let identity = if covered == 0 { 0.0 } else { same as f64 / covered as f64 };
        let fits = coverage >= LOWEST_COVERAGE && (LOWEST_IDENTITY..=HIGHEST_IDENTITY).contains(&identity);
        if fits && !suitable.iter().any(|(_, kept)| repeats(&row, kept)) {
            suitable.push((name, row));
        }
    }

    let wanted = suitable.len().min(KEPT - 1);
    let mut alignment = String::new();
    write_fasta(&mut alignment, query, &target);
    for (name, row) in (0..wanted).filter_map(|i| suitable.get(i * suitable.len() / wanted)) {
        write_fasta(&mut alignment, name, row);
    }
    Ok(Selection { alignment, found: msa.rows().len(), suitable: suitable.len() + 1, kept: wanted + 1 })
}

fn residues(row: &[Cell]) -> usize {
    row.iter().filter(|cell| !cell.is_gap()).count()
}

/// Whether more than 95% of the shorter sequence is the same in the longer one.
fn repeats(a: &[Cell], b: &[Cell]) -> bool {
    let (lengths, (short, long)) = {
        let (in_a, in_b) = (residues(a), residues(b));
        if in_a <= in_b { (in_a, (a, b)) } else { (in_b, (b, a)) }
    };
    let allowed = (1.0 - HIGHEST_IDENTITY) * lengths as f64;
    let mut different = 0.0;
    for (x, y) in short.iter().zip(long) {
        if !x.is_gap() && x != y {
            different += 1.0;
            // Most pairs differ early, which keeps thousands of sequences affordable.
            if different >= allowed {
                return false;
            }
        }
    }
    true
}

fn write_fasta(text: &mut String, name: &str, row: &[Cell]) {
    text.push('>');
    text.push_str(name);
    text.push('\n');
    text.extend(row.iter().map(|cell| cell.letter()));
    text.push('\n');
}

#[cfg(test)]
mod tests {
    use super::*;

    const QUERY: &str = "ACDEFGHIKLMNPQRSTVWY";

    /// The query with `changed` residues replaced from position `start`.
    fn relative(start: usize, changed: usize) -> String {
        QUERY.chars().enumerate().map(|(i, c)| if (start..start + changed).contains(&i) { if c == 'W' { 'F' } else { 'W' } } else { c }).collect()
    }

    #[test]
    fn unsuitable_sequences_are_left_out() {
        let text = [
            ("q", QUERY.to_owned()),
            ("same", QUERY.to_owned()),
            ("good", relative(0, 5)),
            ("repeat", relative(0, 5)),
            ("distant", relative(0, 14)),
            ("short", format!("{}{}", relative(0, 4).get(..11).unwrap(), "-".repeat(9))),
            ("covers", format!("{}{}", relative(0, 4).get(..12).unwrap(), "-".repeat(8))),
            ("inserted", relative(9, 5).replacen("KWWW", "KgggWWW", 1).replacen("IW", "IgggW", 1)),
        ]
        .map(|(name, row)| format!(">{name} text\n{row}\n"))
        .concat();
        let selection = select_homologs(&text, "P1").unwrap();
        let names: Vec<&str> = selection.alignment.lines().filter_map(|l| l.strip_prefix('>')).collect();
        assert_eq!(names, ["P1", "good", "covers", "inserted"]);
        assert_eq!((selection.found, selection.suitable, selection.kept), (8, 4, 4));
        assert_eq!(Msa::parse(&selection.alignment).unwrap().columns(), QUERY.len());
    }

    #[test]
    fn many_sequences_are_sampled_evenly() {
        // Each sequence differs from the query at its own scattered quarter of the positions.
        let long = QUERY.repeat(40);
        let mut text = format!(">q\n{long}\n");
        // Xorshift: Marsaglia G (2003) J Stat Softw 8(14).
        let mut state = 1_u64;
        let mut one_in_four = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state.is_multiple_of(4)
        };
        for i in 0..300 {
            let row: String = long
                .chars()
                .map(|c| {
                    if !one_in_four() {
                        c
                    } else if c == 'W' {
                        'F'
                    } else {
                        'W'
                    }
                })
                .collect();
            text.push_str(&format!(">s{i}\n{row}\n"));
        }
        let selection = select_homologs(&text, "q").unwrap();
        assert_eq!((selection.found, selection.kept), (301, KEPT));
        assert!(selection.suitable > KEPT, "{}", selection.suitable);
        let picked: Vec<usize> = selection.alignment.lines().filter_map(|l| l.strip_prefix(">s")?.parse().ok()).collect();
        assert_eq!(picked.len(), KEPT - 1);
        assert!(picked.is_sorted() && picked[0] == 0 && picked[KEPT - 2] > 250, "{picked:?}");
    }

    #[test]
    fn bad_input_is_named() {
        assert_eq!(select_homologs("", "q"), Err(Error::EmptyAlignment));
        assert_eq!(select_homologs(">q\n--\n>a\nAC\n>b\nAC\n", "q"), Err(Error::EmptyQuery { query: "q".into() }));
    }
}
