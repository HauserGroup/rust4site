//! ConSurf grades: 9 is conserved, 1 is variable.
//!
//! Landau M et al. (2005) Nucleic Acids Res 33:W299-W302. The most extreme sites set the widths of
//! the grades. Grades therefore rank sites within one protein and do not compare between proteins.

use serde::{Deserialize, Serialize};

/// Which sites set the widths of the grades.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
pub enum GradeRule {
    /// The most conserved site alone. Grades above the average mirror those below it.
    #[serde(rename = "most conserved site")]
    MostConserved,
    /// The most conserved site below the average and the most variable site above it, as ConSurf
    /// does now.
    #[serde(rename = "most conserved and most variable site")]
    BothExtremes,
}

impl GradeRule {
    pub fn name(self) -> &'static str {
        match self {
            Self::MostConserved => "most conserved site",
            Self::BothExtremes => "most conserved and most variable site",
        }
    }
}

/// Sites whose interval covers more grades than this, or with too few residues, are low confidence.
const WIDEST_INTERVAL: u8 = 3;
const FEWEST_RESIDUES: usize = 6;

pub(crate) struct Scale {
    /// Lowest score of grades 8 to 1. Everything below the first is grade 9.
    edges: [f64; 8],
}

impl Scale {
    /// `scores` are standardized, so the lowest is negative and the highest positive.
    pub fn new(scores: &[f64], rule: GradeRule) -> Self {
        let lowest = scores.iter().copied().fold(f64::INFINITY, f64::min);
        let highest = match rule {
            GradeRule::MostConserved => -lowest,
            GradeRule::BothExtremes => scores.iter().copied().fold(f64::NEG_INFINITY, f64::max),
        };
        // Grade 5 holds the average, and reaches one ninth of the way to either end.
        let below = [7.0, 5.0, 3.0, 1.0].map(|ninths| lowest * ninths / 9.0);
        let above = [1.0, 3.0, 5.0, 7.0].map(|ninths| highest * ninths / 9.0);
        let ([a, b, c, d], [e, f, g, h]) = (below, above);
        Self { edges: [a, b, c, d, e, f, g, h] }
    }

    pub fn grade(&self, score: f64) -> u8 {
        self.edges.iter().fold(9, |grade, &edge| if score >= edge { grade - 1 } else { grade })
    }
}

/// `low` and `high` are the grades at the ends of the interval of the score.
pub(crate) fn is_low_confidence(low: u8, high: u8, residues: usize) -> bool {
    low.abs_diff(high) > WIDEST_INTERVAL || residues < FEWEST_RESIDUES
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grades_cover_the_scale() {
        let grades = |rule, scores: [f64; 9]| {
            let scale = Scale::new(&[-0.9, 0.0, 4.5], rule);
            scores.map(|s| scale.grade(s))
        };
        let scores = [-2.0, -0.9, -0.71, -0.69, 0.0, 0.69, 0.71, 0.9, 4.5];
        assert_eq!(grades(GradeRule::MostConserved, scores), [9, 9, 9, 8, 5, 2, 1, 1, 1]);
        let scores = [-2.0, -0.9, -0.71, -0.69, 0.49, 0.51, 3.49, 3.51, 9.0];
        assert_eq!(grades(GradeRule::BothExtremes, scores), [9, 9, 9, 8, 5, 4, 2, 1, 1]);
    }

    #[test]
    fn both_extremes_match_consurf() {
        let oracle: serde_json::Value = serde_json::from_str(include_str!("../tests/oracles/rate4site.json")).unwrap();
        let mut compared = 0;
        for case in oracle["cases"].as_array().unwrap() {
            let expected = &case["grades_by_both_extremes"];
            if expected.is_null() {
                continue;
            }
            let numbers = |name: &str| case[name].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect::<Vec<_>>();
            let scale = Scale::new(&numbers("score"), GradeRule::BothExtremes);
            let grades = |name: &str| numbers(name).into_iter().map(|s| scale.grade(s)).collect::<Vec<_>>();
            let (low, high) = (grades("score_low"), grades("score_high"));
            let residues = numbers("sequences_with_residue");
            let flags: Vec<bool> = low.iter().zip(&high).zip(residues).map(|((&l, &h), n)| is_low_confidence(l, h, n as usize)).collect();
            assert_eq!(serde_json::json!(grades("score")), expected["score"], "{}", case["matrix"]);
            assert_eq!(serde_json::json!(low), expected["low"], "{}", case["matrix"]);
            assert_eq!(serde_json::json!(high), expected["high"], "{}", case["matrix"]);
            assert_eq!(serde_json::json!(flags), expected["low_confidence"], "{}", case["matrix"]);
            compared += 1;
        }
        assert!(compared > 0);
    }

    #[test]
    fn low_confidence_limits() {
        assert!(!is_low_confidence(9, 6, 6));
        assert!(is_low_confidence(9, 5, 6));
        assert!(is_low_confidence(9, 9, 5));
    }
}
