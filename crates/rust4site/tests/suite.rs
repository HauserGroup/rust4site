//! Checks of the whole calculation against the original rate4site, and of its behavior on odd input.

// Clippy's exemption for tests does not reach helper functions.
#![allow(clippy::unwrap_used)]

use rust4site::{Algorithm, Error, GradeRule, Matrix, Msa, Options, Report, Structure, output, run};
use serde::Deserialize;

const CLUSTAL: &str = include_str!("data/mhc_clustal.aln");
const FASTA: &str = include_str!("data/1lk2.fasta");
const PDB: &str = include_str!("data/1lk2.pdb");
const QUERY: &str = "Input_pdb_SEQRES_A";

#[derive(Deserialize)]
struct Oracle {
    cases: Vec<Case>,
}

#[derive(Deserialize)]
struct Case {
    program: String,
    alignment: String,
    query: String,
    matrix: String,
    alpha: f64,
    tree: String,
    residues: String,
    score: Vec<f64>,
    score_low: Vec<f64>,
    score_high: Vec<f64>,
    sd: Vec<f64>,
    sequences_with_residue: Vec<usize>,
}

fn calculate(text: &str, options: &Options) -> Report {
    run(&Msa::parse(text).unwrap(), options, &mut |_, _| {}).unwrap()
}

fn options(algorithm: Algorithm, matrix: Matrix) -> Options {
    Options { query: Some(QUERY.into()), algorithm, matrix, tree: None, alignment_source: None }
}

fn largest_gap(ours: impl Iterator<Item = f64>, theirs: &[f64]) -> f64 {
    ours.zip(theirs).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)
}

/// The grade rule of ConSurf's `assign_colors_according_to_r4s_layers`, applied to rate4site's scores.
fn upstream_grades(scores: &[f64]) -> Vec<u8> {
    let lowest = scores.iter().copied().fold(f64::INFINITY, f64::min);
    let layer = |i: usize| lowest + i as f64 * -(lowest / 4.5);
    scores.iter().map(|&s| (0..9).find(|&i| s >= layer(i) && s < layer(i + 1)).map_or(1, |i| 9 - i as u8)).collect()
}

#[test]
fn classic_reproduces_rate4site() {
    let oracle: Oracle = serde_json::from_str(include_str!("oracles/rate4site.json")).unwrap();
    std::thread::scope(|scope| {
        for case in &oracle.cases {
            scope.spawn(move || compare(case));
        }
    });
}

fn compare(case: &Case) {
    let label = format!("{} {} {}", case.program, case.alignment, case.matrix);
    let text = if case.alignment == "1lk2.fasta" { FASTA } else { CLUSTAL };
    let own_tree = Options { query: Some(case.query.clone()), ..options(Algorithm::Classic, case.matrix.parse().unwrap()) };
    let same_tree = Options { tree: Some(case.tree.clone()), ..own_tree.clone() };

    // On the same tree everything agrees to the four digits that rate4site prints.
    let report = calculate(text, &same_tree);
    let sites = || report.sites.iter();
    assert_eq!(sites().map(|s| s.residue).collect::<String>(), case.residues, "{label}");
    assert!(sites().map(|s| s.sequences_with_residue).eq(case.sequences_with_residue.iter().copied()), "{label}");
    assert!((report.alpha - case.alpha).abs() < 1e-6, "{label}: alpha {}", report.alpha);
    for (what, ours, theirs) in [
        ("score", sites().map(|s| s.score).collect::<Vec<_>>(), &case.score),
        ("sd", sites().map(|s| s.score_sd).collect(), &case.sd),
        ("high", sites().map(|s| s.score_high).collect(), &case.score_high),
    ] {
        let gap = largest_gap(ours.into_iter(), theirs);
        assert!(gap < 1e-3, "{label}: {what} differs by {gap}");
    }
    // Version 3.0.0 puts the lower end of the interval one rate category below the one that holds the
    // 25% point. The older version does not, and neither do we.
    if case.program == "3.0.0" {
        assert!(sites().zip(&case.score_low).all(|(s, theirs)| *theirs < s.score_low), "{label}: low");
    } else {
        let gap = largest_gap(sites().map(|s| s.score_low), &case.score_low);
        assert!(gap < 1e-3, "{label}: low differs by {gap}");
    }
    assert_eq!(sites().map(|s| s.grade).collect::<Vec<_>>(), upstream_grades(&case.score), "{label}");

    // rate4site stops its search for pairwise distances at a tolerance of 0.01, so its branch lengths
    // are slightly off. That is not copied, and leaves small differences when each builds its own tree.
    let report = calculate(text, &own_tree);
    assert!((report.alpha - case.alpha).abs() < 1e-6, "{label}: own tree, alpha {}", report.alpha);
    let gaps: Vec<f64> = report.sites.iter().zip(&case.score).map(|(s, theirs)| (s.score - theirs).abs()).collect();
    if ["wag", "lg"].contains(&case.matrix.as_str()) {
        // Two ways to join these sequences are nearly tied: the branch between them is 0.0002 long.
        // The programs choose differently, which moves the few sites that tell the two apart.
        let mean = gaps.iter().sum::<f64>() / gaps.len() as f64;
        assert!(mean < 0.005, "{label}: own tree, scores differ by {mean} on average");
    } else {
        let largest = gaps.into_iter().fold(0.0, f64::max);
        assert!(largest < 0.02, "{label}: own tree, score differs by {largest}");
    }
}

#[test]
fn modern_fits_at_least_as_well_as_classic() {
    for matrix in [Matrix::Lg, Matrix::Jtt] {
        let classic = calculate(CLUSTAL, &options(Algorithm::Classic, matrix));
        let modern = calculate(CLUSTAL, &options(Algorithm::Modern, matrix));
        assert!(modern.log_likelihood > classic.log_likelihood, "{matrix:?}");
        assert_eq!(modern.settings.grade_rule, GradeRule::BothExtremes);
        assert_eq!(modern.settings.fit_categories, classic.settings.fit_categories);
        assert!(modern.warnings.is_empty(), "{:?}", modern.warnings);
    }
}

#[test]
fn report_states_what_ran() {
    let mut chosen = options(Algorithm::Classic, Matrix::Wag);
    let built = calculate(CLUSTAL, &chosen);
    assert!(output::tsv(&built).contains("grades set by most conserved site\n"));
    assert!(output::consurf_grades(&built, None).contains("set by: most conserved site.\n"));
    assert_eq!((built.matrix, built.algorithm, built.tree_source.as_str()), (Matrix::Wag, Algorithm::Classic, "neighbor joining"));
    assert!(built.matrix_reference.starts_with("WAG. Whelan S, Goldman N (2001)"));
    assert!(!output::tsv(&built).contains("# Alignment:"));
    chosen.alignment_source = Some("GreenFold,\nP69905".into());
    chosen.tree = Some(built.tree.clone());
    let given = calculate(CLUSTAL, &chosen);
    assert_eq!(given.tree_source, "provided");
    assert!(output::tsv(&given).contains("\n# Alignment: GreenFold, P69905\n"));
    assert!(output::consurf_grades(&given, None).ends_with("\nAlignment: GreenFold, P69905\n"));
    assert!((given.log_likelihood - built.log_likelihood).abs() < 0.01);
}

#[test]
fn odd_alignments() {
    let run_text = |text: &str, query: Option<&str>| {
        let options = Options { query: query.map(str::to_owned), ..Options::default() };
        run(&Msa::parse(text).unwrap(), &options, &mut |_, _| {})
    };
    let same = ">a\nACDEF\n>b\nACDEF\n>c\nACDEF\n";
    assert_eq!(run_text(same, None).unwrap_err(), Error::NoVariation);
    assert_eq!(run_text(same, Some("z")).unwrap_err(), Error::UnknownQuery { query: "z".into() });
    assert_eq!(run_text(">a\n---\n>b\nACD\n>c\nAGD\n", None).unwrap_err(), Error::EmptyQuery { query: "a".into() });

    // An empty column, columns only the query has, unknown letters, and columns the query lacks.
    let report = run_text(">a\nAC-WXK-U\n>b\nAG--DK-A\n>c\nSG--EKRA\n>d\nTC--DR-A\n", None).unwrap();
    assert_eq!(report.sites.iter().map(|s| (s.residue, s.column)).collect::<Vec<_>>(), [('A', 1), ('C', 2), ('W', 4), ('X', 5), ('K', 6), ('U', 8)]);
    assert!(report.sites.iter().all(|s| s.score.is_finite() && s.low_confidence && (1..=9).contains(&s.grade)));
    assert_eq!(report.sites[0].variety, [('A', 2), ('S', 1), ('T', 1)]);
    assert_eq!(report.warnings.len(), 1);
}

#[test]
fn structure_gets_the_grades() {
    let report = calculate(CLUSTAL, &options(Algorithm::Classic, Matrix::Jtt));
    let structure = Structure::parse(PDB).unwrap();
    assert_eq!(structure.chain_ids(), ['A', 'B', 'P']);
    let mapping = structure.map(&report, 'A').unwrap();
    assert_eq!((mapping.residues.len(), mapping.identity), (report.sites.len(), 1.0));
    assert!(matches!(structure.map(&report, 'B'), Err(Error::StructureMismatch { .. })));
    assert_eq!(structure.map(&report, 'Z').unwrap_err(), Error::UnknownChain { chain: "Z".into(), available: "A, B, P".into() });

    let painted = structure.with_grades(&mapping);
    let b_factor = |line: &str| line.get(60..66).unwrap().trim().parse::<f64>().unwrap();
    let atoms = |chain: &'static str| painted.lines().filter(move |l| l.starts_with("ATOM") && l.get(21..22) == Some(chain));
    let first = atoms("A").next().unwrap();
    assert_eq!(b_factor(first), f64::from(report.sites[0].grade));
    assert!(atoms("B").all(|l| b_factor(l) == 0.0));
    assert_eq!(painted.lines().count(), PDB.lines().count());

    let grades = output::consurf_grades(&report, Some(&mapping));
    let row: Vec<&str> = grades.lines().find(|l| l.starts_with("   9\t")).unwrap().split_whitespace().collect();
    let score = format!("{:.3}", report.sites[8].score);
    assert_eq!(row[..5], ["9", "V", "VAL9:A", score.as_str(), "1"]);
    assert_eq!(output::tsv(&report).lines().count(), report.sites.len() + 3);
}
