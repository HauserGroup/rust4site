//! ConSurf grades: 9 is conserved, 1 is variable.
//!
//! Landau M et al. (2005) Nucleic Acids Res 33:W299-W302. The width of a grade follows from the most
//! conserved site, and the grades above the average mirror those below it. Grades therefore rank
//! sites within one protein and do not compare between proteins.

const GRADES: f64 = 9.0;
/// Sites whose interval covers more grades than this, or with too few residues, are low confidence.
const WIDEST_INTERVAL: u8 = 3;
const FEWEST_RESIDUES: usize = 6;

pub(crate) struct Scale {
    lowest: f64,
    width: f64,
}

impl Scale {
    /// `scores` are standardized, so the lowest is negative.
    pub fn new(scores: &[f64]) -> Self {
        let lowest = scores.iter().copied().fold(f64::INFINITY, f64::min);
        Self { lowest, width: -lowest / (GRADES / 2.0) }
    }

    pub fn grade(&self, score: f64) -> u8 {
        let step = ((score - self.lowest) / self.width).floor();
        // `as` saturates, so scores outside the scale get the first or last grade.
        9 - (step as u8).min(8)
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
        let scale = Scale::new(&[-0.9, 0.0, 4.0]);
        let grades = [-2.0, -0.9, -0.71, -0.69, 0.0, 0.69, 0.71, 0.9, 4.0].map(|s| scale.grade(s));
        assert_eq!(grades, [9, 9, 9, 8, 5, 2, 1, 1, 1]);
    }

    #[test]
    fn low_confidence_limits() {
        assert!(!is_low_confidence(9, 6, 6));
        assert!(is_low_confidence(9, 5, 6));
        assert!(is_low_confidence(9, 9, 5));
    }
}
