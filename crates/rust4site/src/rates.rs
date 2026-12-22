//! Fitting the model and estimating the rate of each column.
//!
//! Empirical Bayes site rates: Mayrose I, Graur D, Ben-Tal N, Pupko T (2004) Mol Biol Evol 21:1781-1791.

use crate::Error;
use crate::grades::GradeRule;
use crate::likelihood::{Likelihood, Patterns, Posterior};
use crate::model::gamma_rates;
use crate::optimize::{Search, minimize};
use crate::tree::Tree;
use serde::{Deserialize, Serialize};

/// Settings that differ between algorithms. The engine reads only these, never a preset name.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize)]
pub struct Settings {
    /// Search for the gamma shape parameter alpha.
    pub alpha_search: Search,
    pub optimize_branches: bool,
    /// Rate categories while fitting alpha and branch lengths.
    pub fit_categories: usize,
    /// Rate categories for the final site rates.
    pub rate_categories: usize,
    /// Which sites set the widths of the grades.
    pub grade_rule: GradeRule,
}

impl Settings {
    /// Alpha and branch lengths fitted to convergence, and a fine grid for site rates.
    pub fn modern() -> Self {
        Self {
            alpha_search: Search { lower: 0.05, upper: 20.0, start: 1.0, tolerance: 1e-4 },
            optimize_branches: true,
            fit_categories: 16,
            rate_categories: 64,
            grade_rule: GradeRule::BothExtremes,
        }
    }

    /// The settings with which ConSurf runs rate4site 3.0.0, and the grades that ConSurf gave until
    /// it changed its rule.
    pub fn classic() -> Self {
        Self {
            alpha_search: Search { lower: 0.0, upper: 5.0, start: 1.0, tolerance: 0.1 },
            optimize_branches: false,
            fit_categories: 16,
            rate_categories: 16,
            grade_rule: GradeRule::MostConserved,
        }
    }
}

const LOWEST_ALPHA: f64 = 0.05;
/// A round of alpha and branch lengths that gains less log likelihood than this ends the fit.
const ENOUGH: f64 = 0.01;
const MAX_ROUNDS: usize = 12;
/// Steps of the branch lengths that gain less than this end a round. Early rounds stop sooner,
/// because the next alpha moves the branches again.
const STEP_GAINS: [f64; 4] = [1.0, 0.1, 0.01, 0.001];

pub(crate) struct Fit {
    pub alpha: f64,
    pub log_likelihood: f64,
    pub converged: bool,
}

/// Fits alpha, and branch lengths when asked to.
pub(crate) fn fit(likelihood: &Likelihood<'_>, tree: &mut Tree, settings: &Settings, progress: &mut dyn FnMut(f64)) -> Result<Fit, Error> {
    let rates_at = |alpha: f64| gamma_rates(if alpha < LOWEST_ALPHA { LOWEST_ALPHA } else { alpha }, settings.fit_categories);
    let mut search = settings.alpha_search;
    let mut best = f64::NEG_INFINITY;
    let mut steps = 0.0;
    // The number of steps is not known beforehand, so the share only approaches 1.
    let mut on_step = || {
        steps += 1.0;
        progress(steps / (steps + 20.0));
    };
    for round in 0..MAX_ROUNDS {
        on_step();
        let (found, negative) = minimize(search, |alpha| likelihood.total(tree, &rates_at(alpha)?).map(|x| -x))?;
        let alpha = if found < LOWEST_ALPHA { LOWEST_ALPHA } else { found };
        if !settings.optimize_branches {
            return Ok(Fit { alpha, log_likelihood: -negative, converged: true });
        }
        // Alpha moves little from here on. If it does reach an end, the next round is centered there.
        search.start = alpha;
        search.lower = (0.5 * alpha).max(settings.alpha_search.lower);
        search.upper = (2.0 * alpha).min(settings.alpha_search.upper);
        let step_gain = STEP_GAINS.get(round);
        let value = likelihood.optimize_branches(tree, &rates_at(alpha)?, step_gain.copied().unwrap_or(ENOUGH / 10.0), &mut on_step)?;
        let done = round + 1 >= STEP_GAINS.len() && value - best < ENOUGH;
        best = value;
        if done || round + 1 == MAX_ROUNDS {
            return Ok(Fit { alpha, log_likelihood: value, converged: done });
        }
    }
    Err(Error::numerical("fitting the model", "no rounds were run"))
}

/// Rate estimate for one column: posterior mean, standard deviation and quartiles.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rate {
    pub mean: f64,
    pub sd: f64,
    pub low: f64,
    pub high: f64,
}

pub(crate) fn site_rates(likelihood: &Likelihood<'_>, patterns: &Patterns, tree: &Tree, alpha: f64, categories: usize) -> Result<Vec<Rate>, Error> {
    let rates = gamma_rates(alpha, categories)?;
    let posterior = Posterior::new(&likelihood.by_rate(tree, &rates));
    let per_pattern: Vec<Rate> = (0..patterns.len())
        .map(|p| {
            let weights = || posterior.weight.iter().map(|category| category[p]);
            let mean: f64 = weights().zip(&rates).map(|(w, r)| w * r).sum();
            let variance: f64 = weights().zip(&rates).map(|(w, r)| w * (r - mean).powi(2)).sum();
            Rate { mean, sd: variance.sqrt(), low: quantile(weights(), &rates, 0.25), high: quantile(weights(), &rates, 0.75) }
        })
        .collect();
    let result: Vec<Rate> = patterns.of_column.iter().map(|&p| per_pattern[p]).collect();
    if result.iter().all(|r| r.mean.is_finite() && r.sd.is_finite()) {
        Ok(result)
    } else {
        Err(Error::numerical("estimating site rates", "not finite"))
    }
}

fn quantile(weights: impl Iterator<Item = f64>, rates: &[f64], share: f64) -> f64 {
    let mut sum = 0.0;
    for (weight, rate) in weights.zip(rates) {
        sum += weight;
        if sum > share {
            return *rate;
        }
    }
    rates.last().copied().unwrap_or(f64::NAN)
}
