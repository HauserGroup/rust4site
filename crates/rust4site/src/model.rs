//! Amino acid substitution models and the discrete gamma distribution of site rates.
//!
//! Reversible models: Yang Z (2006) *Computational Molecular Evolution*, section 2.6.
//! Gamma categories by mean rate: Yang Z (1994) J Mol Evol 39:306-314.
//! Each matrix cites its own paper in `data/`.

use crate::Error;
use crate::math::{reg_gamma_p, reg_gamma_p_inv, sym_eigen};
use serde::{Deserialize, Serialize};
use std::str::FromStr;

pub(crate) const N: usize = 20;
pub(crate) type Vector = [f64; N];
pub(crate) type Square = [Vector; N];

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Matrix {
    #[serde(rename = "LG")]
    Lg,
    #[serde(rename = "WAG")]
    Wag,
    #[serde(rename = "JTT")]
    Jtt,
    Dayhoff,
    #[serde(rename = "mtREV")]
    MtRev,
    #[serde(rename = "cpREV")]
    CpRev,
}

impl Matrix {
    pub const ALL: [Self; 6] = [Self::Lg, Self::Wag, Self::Jtt, Self::Dayhoff, Self::MtRev, Self::CpRev];

    pub fn name(self) -> &'static str {
        match self {
            Self::Lg => "LG",
            Self::Wag => "WAG",
            Self::Jtt => "JTT",
            Self::Dayhoff => "Dayhoff",
            Self::MtRev => "mtREV",
            Self::CpRev => "cpREV",
        }
    }

    /// The paper to cite, from the first line of the table.
    pub fn reference(self) -> &'static str {
        self.table().lines().next().map_or("", |line| line.trim_start_matches(['#', ' ']))
    }

    fn table(self) -> &'static str {
        match self {
            Self::Lg => include_str!("../data/lg.dat"),
            Self::Wag => include_str!("../data/wag.dat"),
            Self::Jtt => include_str!("../data/jtt.dat"),
            Self::Dayhoff => include_str!("../data/dayhoff.dat"),
            Self::MtRev => include_str!("../data/mtrev.dat"),
            Self::CpRev => include_str!("../data/cprev.dat"),
        }
    }
}

impl FromStr for Matrix {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self, Error> {
        Self::ALL.into_iter().find(|m| m.name().eq_ignore_ascii_case(name)).ok_or_else(|| Error::UnknownMatrix { name: name.to_owned() })
    }
}

/// Eigendecomposition of a rate matrix scaled to one expected substitution per unit time.
/// `P(t)[i][j] = sum_k left[i][k] * exp(values[k] * t) * right[k][j]`.
#[derive(Debug)]
pub(crate) struct Model {
    pub frequencies: Vector,
    pub values: Vector,
    pub left: Square,
    pub right: Square,
}

impl Model {
    pub fn new(matrix: Matrix) -> Result<Self, Error> {
        let step = "reading the substitution matrix";
        let numbers: Result<Vec<f64>, _> =
            matrix.table().lines().filter(|l| !l.starts_with('#')).flat_map(str::split_whitespace).map(f64::from_str).collect();
        let numbers = numbers.map_err(|e| Error::numerical(step, e))?;
        let triangle = N * (N - 1) / 2;
        if numbers.len() != triangle + N {
            return Err(Error::numerical(step, "wrong number of entries"));
        }
        let total: f64 = numbers[triangle..].iter().sum();
        let mut frequencies = [0.0; N];
        for (f, x) in frequencies.iter_mut().zip(&numbers[triangle..]) {
            *f = x / total;
        }

        let mut exchange = [[0.0; N]; N];
        let mut entries = numbers.iter();
        for i in 1..N {
            for (j, x) in (0..i).zip(&mut entries) {
                exchange[i][j] = *x;
                exchange[j][i] = *x;
            }
        }
        let out_rate = |i: usize| (0..N).map(|j| exchange[i][j] * frequencies[j]).sum::<f64>();
        let mean_rate: f64 = (0..N).map(|i| frequencies[i] * out_rate(i)).sum();
        let mut symmetric = [[0.0; N]; N];
        for i in 0..N {
            for j in 0..N {
                let q = if i == j { -out_rate(i) } else { exchange[i][j] * (frequencies[i] * frequencies[j]).sqrt() };
                symmetric[i][j] = q / mean_rate;
            }
        }
        let (values, vectors) = sym_eigen(&symmetric)?;

        let mut model = Self { frequencies, values, left: [[0.0; N]; N], right: [[0.0; N]; N] };
        for k in 0..N {
            for i in 0..N {
                model.left[i][k] = vectors[i][k] / frequencies[i].sqrt();
                model.right[k][i] = vectors[i][k] * frequencies[i].sqrt();
            }
        }
        Ok(model)
    }

    /// A vector over amino acids, weighted by their frequencies, in terms of the eigenvectors:
    /// `result[k] = sum_i v[i] * frequencies[i] * left[i][k]`, which equals `sum_i right[k][i] * v[i]`.
    pub fn to_modes(&self, v: &Vector) -> Vector {
        let mut modes = [0.0; N];
        for ((x, frequency), row) in v.iter().zip(&self.frequencies).zip(&self.left) {
            // Leaves are zero everywhere but in one place.
            if *x != 0.0 {
                let weight = x * frequency;
                for (mode, l) in modes.iter_mut().zip(row) {
                    *mode += weight * l;
                }
            }
        }
        modes
    }

    /// Transition probabilities, transposed: `result[to][from]`, so products run along columns.
    pub fn transition_columns(&self, time: f64) -> Square {
        let mut columns = [[0.0; N]; N];
        for k in 0..N {
            let decay = (self.values[k] * time).exp();
            for (to, column) in columns.iter_mut().enumerate() {
                let weight = decay * self.right[k][to];
                for (from, p) in column.iter_mut().enumerate() {
                    *p += self.left[from][k] * weight;
                }
            }
        }
        // Rounding can leave tiny negative probabilities at short times. NaN is left visible.
        for p in columns.iter_mut().flatten() {
            if *p < 0.0 {
                *p = 0.0;
            }
        }
        columns
    }
}

/// Mean rate in each of `categories` equally likely slices of a gamma distribution with mean 1.
pub(crate) fn gamma_rates(alpha: f64, categories: usize) -> Result<Vec<f64>, Error> {
    let count = categories as f64;
    let mut below = 0.0;
    let mut rates = Vec::with_capacity(categories);
    for i in 1..=categories {
        let share = if i == categories {
            1.0
        } else {
            let boundary = reg_gamma_p_inv(alpha, i as f64 / count)?;
            reg_gamma_p(alpha + 1.0, boundary)?
        };
        rates.push((share - below) * count);
        below = share;
    }
    Ok(rates)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transition_probabilities_are_proper_and_reversible() {
        for matrix in Matrix::ALL {
            let model = Model::new(matrix).unwrap();
            for time in [0.0, 1e-6, 0.1, 1.0, 50.0] {
                let p = model.transition_columns(time);
                for from in 0..N {
                    let row: f64 = (0..N).map(|to| p[to][from]).sum();
                    assert!((row - 1.0).abs() < 1e-10, "{matrix:?} t={time} row {from} sums to {row}");
                    for to in 0..N {
                        let flow = model.frequencies[from] * p[to][from] - model.frequencies[to] * p[from][to];
                        assert!(flow.abs() < 1e-12, "{matrix:?} is not reversible");
                    }
                }
            }
            // One unit of time is one expected substitution per site.
            let h = 1e-6;
            let p = model.transition_columns(h);
            let changed: f64 = (0..N).map(|i| model.frequencies[i] * (1.0 - p[i][i])).sum();
            assert!((changed / h - 1.0).abs() < 1e-4, "{matrix:?} rate {}", changed / h);
        }
    }

    #[test]
    fn gamma_rates_have_mean_one_and_increase() {
        for alpha in [0.05, 0.381_966, 1.0, 20.0] {
            for categories in [1, 16, 64] {
                let rates = gamma_rates(alpha, categories).unwrap();
                let mean = rates.iter().sum::<f64>() / categories as f64;
                assert!((mean - 1.0).abs() < 1e-10, "alpha {alpha}: mean {mean}");
                assert!(rates.windows(2).all(|w| w[0] <= w[1]));
            }
        }
        // Exponential distribution, two halves: 1 - ln 2 and 1 + ln 2.
        let rates = gamma_rates(1.0, 2).unwrap();
        assert!((rates[0] - (1.0 - 2f64.ln())).abs() < 1e-12);
    }

    #[test]
    fn unknown_matrix_is_an_error() {
        assert_eq!("lg".parse::<Matrix>(), Ok(Matrix::Lg));
        assert_eq!("LGX".parse::<Matrix>(), Err(Error::UnknownMatrix { name: "LGX".into() }));
    }
}
