//! Evolutionary conservation scores for each site of a protein, from an alignment of its homologs.
//!
//! A new implementation of the method behind ConSurf and rate4site. Start with [`run`].

mod error;
mod grades;
mod likelihood;
mod math;
mod model;
mod msa;
mod optimize;
pub mod output;
mod rates;
mod select;
mod structure;
mod tree;

pub use error::Error;
pub use grades::GradeRule;
pub use model::Matrix;
pub use msa::Msa;
pub use optimize::Search;
pub use rates::Settings;
pub use select::{Selection, select_homologs};
pub use structure::{Mapping, Structure};

use likelihood::{Likelihood, Patterns};
use model::Model;
use serde::{Deserialize, Serialize};
use std::str::FromStr;
use tree::Tree;

pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// ConSurf advises against fewer sequences than this.
const FEW_SEQUENCES: usize = 10;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Algorithm {
    Modern,
    Classic,
}

impl Algorithm {
    pub fn settings(self) -> Settings {
        match self {
            Self::Modern => Settings::modern(),
            Self::Classic => Settings::classic(),
        }
    }
}

impl FromStr for Algorithm {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self, Error> {
        match name.to_ascii_lowercase().as_str() {
            "modern" => Ok(Self::Modern),
            "classic" => Ok(Self::Classic),
            _ => Err(Error::UnknownAlgorithm { name: name.to_owned() }),
        }
    }
}

#[derive(Debug, Clone)]
pub struct Options {
    /// Name of the sequence to report on. The first sequence when `None`.
    pub query: Option<String>,
    pub matrix: Matrix,
    pub algorithm: Algorithm,
    /// Newick text. A neighbor joining tree is built when `None`.
    pub tree: Option<String>,
    /// Where the alignment came from, to repeat in the results.
    pub alignment_source: Option<String>,
}

impl Default for Options {
    fn default() -> Self {
        Self { query: None, matrix: Matrix::Lg, algorithm: Algorithm::Modern, tree: None, alignment_source: None }
    }
}

/// What was run and what came out. Every field describes the calculation that took place.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Report {
    pub version: String,
    pub query: String,
    pub matrix: Matrix,
    pub matrix_reference: String,
    pub algorithm: Algorithm,
    pub settings: Settings,
    pub alignment_format: String,
    /// As given in the options.
    pub alignment_source: Option<String>,
    pub sequences: usize,
    pub columns: usize,
    pub tree_source: String,
    /// Tree with the branch lengths that were used, in Newick format.
    pub tree: String,
    pub alpha: f64,
    pub log_likelihood: f64,
    pub mean_rate: f64,
    pub sd_rate: f64,
    pub warnings: Vec<String>,
    pub sites: Vec<Site>,
}

/// One residue of the query.
#[derive(Debug, Clone, Deserialize, Serialize)]
pub struct Site {
    /// Position in the query without gaps, from 1.
    pub position: usize,
    /// Column in the alignment, from 1.
    pub column: usize,
    pub residue: char,
    /// Rate relative to the average column of the alignment.
    pub rate: f64,
    pub rate_sd: f64,
    /// Standardized rate: lower is more conserved.
    pub score: f64,
    pub score_sd: f64,
    /// 25% and 75% posterior quantiles of the score.
    pub score_low: f64,
    pub score_high: f64,
    /// 9 is conserved, 1 is variable.
    pub grade: u8,
    pub grade_low: u8,
    pub grade_high: u8,
    pub low_confidence: bool,
    pub sequences_with_residue: usize,
    /// Residues in this column with their counts, most common first.
    pub variety: Vec<(char, usize)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Stage {
    Tree,
    Fit,
    Rates,
}

/// Runs the whole calculation. `progress` gets the stage and the share of it that is done.
pub fn run(msa: &Msa, options: &Options, progress: &mut dyn FnMut(Stage, f64)) -> Result<Report, Error> {
    let query = match &options.query {
        Some(name) => msa.index_of(name).ok_or_else(|| Error::UnknownQuery { query: name.clone() })?,
        None => 0,
    };
    let query_name = msa.names()[query].clone();
    if msa.rows()[query].iter().all(|cell| cell.is_gap()) {
        return Err(Error::EmptyQuery { query: query_name });
    }
    if !(0..msa.columns()).any(|column| varies(msa, column)) {
        return Err(Error::NoVariation);
    }

    let mut warnings = Vec::new();
    if msa.rows().len() < FEW_SEQUENCES {
        warnings.push(format!("The alignment has only {} sequences. Scores are more reliable with {FEW_SEQUENCES} or more.", msa.rows().len()));
    }
    let settings = options.algorithm.settings();
    let model = Model::new(options.matrix)?;
    let mut tree = match &options.tree {
        Some(text) => {
            let (tree, defaulted) = Tree::from_newick(text, msa)?;
            if defaulted {
                warnings.push("Some branch lengths were missing from the tree. A length of 0.05 was used for them.".to_owned());
            }
            tree
        }
        None => Tree::neighbor_joining(msa, &model, &mut |share| progress(Stage::Tree, share))?,
    };

    let patterns = Patterns::new(msa);
    let likelihood = Likelihood::new(&model, &patterns);
    let fit = rates::fit(&likelihood, &mut tree, &settings, &mut |share| progress(Stage::Fit, share))?;
    if !fit.converged {
        warnings.push("Fitting stopped before it fully converged. Scores may still change slightly.".to_owned());
    }
    progress(Stage::Rates, 0.0);
    let all_rates = rates::site_rates(&likelihood, &patterns, &tree, fit.alpha, settings.rate_categories)?;
    let columns: Vec<usize> = (0..msa.columns()).filter(|&c| !msa.rows()[query][c].is_gap()).collect();
    let (mean, sd) = mean_and_sd(columns.iter().map(|&c| all_rates[c].mean));
    // Relative to the mean, so rounding noise between identical columns does not count as variation.
    if sd.is_nan() || sd <= 1e-9 * mean {
        return Err(Error::NoVariation);
    }
    let sites = describe_sites(msa, query, &columns, &all_rates, (mean, sd), settings.grade_rule);
    progress(Stage::Rates, 1.0);

    Ok(Report {
        version: VERSION.to_owned(),
        query: query_name,
        matrix: options.matrix,
        matrix_reference: options.matrix.reference().to_owned(),
        algorithm: options.algorithm,
        settings,
        alignment_format: msa.format().to_owned(),
        // One line, because the text exports keep it in one.
        alignment_source: options.alignment_source.as_ref().map(|s| s.split_whitespace().collect::<Vec<_>>().join(" ")),
        sequences: msa.rows().len(),
        columns: msa.columns(),
        tree_source: if options.tree.is_some() { "provided" } else { "neighbor joining" }.to_owned(),
        tree: tree.to_newick(msa.names()),
        alpha: fit.alpha,
        log_likelihood: fit.log_likelihood,
        mean_rate: mean,
        sd_rate: sd,
        warnings,
        sites,
    })
}

fn varies(msa: &Msa, column: usize) -> bool {
    let mut seen = msa.rows().iter().filter_map(|row| row[column].amino_acid());
    seen.next().is_some_and(|first| seen.any(|aa| aa != first))
}

fn mean_and_sd(values: impl Iterator<Item = f64> + Clone) -> (f64, f64) {
    let count = values.clone().count() as f64;
    let mean = values.clone().sum::<f64>() / count;
    let squares: f64 = values.map(|x| (x - mean).powi(2)).sum();
    (mean, (squares / (count - 1.0)).sqrt())
}

fn describe_sites(msa: &Msa, query: usize, columns: &[usize], all_rates: &[rates::Rate], (mean, sd): (f64, f64), rule: GradeRule) -> Vec<Site> {
    let standard = |rate: f64| (rate - mean) / sd;
    let scores: Vec<f64> = columns.iter().map(|&c| standard(all_rates[c].mean)).collect();
    let scale = grades::Scale::new(&scores, rule);
    let site = |(index, (&column, &score)): (usize, (&usize, &f64))| {
        let rate = all_rates[column];
        let (score_low, score_high) = (standard(rate.low), standard(rate.high));
        let (grade_low, grade_high) = (scale.grade(score_low), scale.grade(score_high));
        let known = msa.rows().iter().map(|row| row[column]).filter(|cell| !cell.is_missing());
        let mut variety: Vec<(char, usize)> = Vec::new();
        let mut sequences_with_residue = 0;
        for cell in known {
            sequences_with_residue += 1;
            match variety.iter_mut().find(|(letter, _)| *letter == cell.letter()) {
                Some((_, count)) => *count += 1,
                None => variety.push((cell.letter(), 1)),
            }
        }
        variety.sort_by_key(|&(letter, count)| (std::cmp::Reverse(count), letter));
        Site {
            position: index + 1,
            column: column + 1,
            residue: msa.rows()[query][column].letter(),
            rate: rate.mean,
            rate_sd: rate.sd,
            score,
            score_sd: rate.sd / sd,
            score_low,
            score_high,
            grade: scale.grade(score),
            grade_low,
            grade_high,
            low_confidence: grades::is_low_confidence(grade_low, grade_high, sequences_with_residue),
            sequences_with_residue,
            variety,
        }
    };
    columns.iter().zip(&scores).enumerate().map(site).collect()
}
