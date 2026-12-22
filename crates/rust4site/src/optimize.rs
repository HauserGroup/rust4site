//! One-dimensional minimization: Brent RP (1973) *Algorithms for Minimization without Derivatives*, chapter 5.

use crate::Error;
use serde::{Deserialize, Serialize};

/// Where to search and when to stop. `tolerance` is relative to the position of the minimum.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize, Serialize)]
pub struct Search {
    pub lower: f64,
    pub upper: f64,
    pub start: f64,
    pub tolerance: f64,
}

const GOLDEN: f64 = 0.381_966_011_250_105;
const MAX_STEPS: usize = 100;

/// Returns the position and value of a local minimum of `f`.
pub(crate) fn minimize(search: Search, mut f: impl FnMut(f64) -> Result<f64, Error>) -> Result<(f64, f64), Error> {
    let (mut a, mut b) = (search.lower, search.upper);
    let mut x = search.start;
    let mut fx = f(x)?;
    let (mut w, mut v, mut fw, mut fv) = (x, x, fx, fx);
    let (mut step, mut before_last) = (0.0_f64, 0.0_f64);
    for _ in 0..MAX_STEPS {
        let middle = 0.5 * (a + b);
        let tol = search.tolerance * x.abs() + 1e-10;
        if (x - middle).abs() <= 2.0 * tol - 0.5 * (b - a) {
            break;
        }
        let mut golden = true;
        if before_last.abs() > tol {
            let r = (x - w) * (fx - fv);
            let mut q = (x - v) * (fx - fw);
            let mut p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if q > 0.0 {
                p = -p;
            }
            q = q.abs();
            let previous = before_last;
            before_last = step;
            if p.abs() < (0.5 * q * previous).abs() && p > q * (a - x) && p < q * (b - x) {
                golden = false;
                step = p / q;
                let u = x + step;
                if u - a < 2.0 * tol || b - u < 2.0 * tol {
                    step = tol.copysign(middle - x);
                }
            }
        }
        if golden {
            before_last = if x >= middle { a - x } else { b - x };
            step = GOLDEN * before_last;
        }
        let u = if step.abs() >= tol { x + step } else { x + tol.copysign(step) };
        let fu = f(u)?;
        if fu <= fx {
            if u >= x {
                a = x
            } else {
                b = x
            }
            (v, fv, w, fw, x, fx) = (w, fw, x, fx, u, fu);
        } else {
            if u < x {
                a = u
            } else {
                b = u
            }
            if fu <= fw || w == x {
                (v, fv, w, fw) = (w, fw, u, fu);
            } else if fu <= fv || v == x || v == w {
                (v, fv) = (u, fu);
            }
        }
    }
    if fx.is_finite() { Ok((x, fx)) } else { Err(Error::numerical("searching for the best fit", fx)) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_interior_and_boundary_minima() {
        let search = Search { lower: 0.0, upper: 5.0, start: 1.0, tolerance: 1e-6 };
        let (x, _) = minimize(search, |x| Ok(x - x.ln())).unwrap();
        assert!((x - 1.0).abs() < 1e-5);
        let (x, _) = minimize(search, |x| Ok((x - 3.7).powi(2))).unwrap();
        assert!((x - 3.7).abs() < 1e-5);
        let (x, _) = minimize(search, Ok).unwrap();
        assert!(x < 1e-5);
    }

    #[test]
    fn reports_a_function_that_is_not_finite() {
        let search = Search { lower: 0.0, upper: 5.0, start: 1.0, tolerance: 1e-3 };
        assert!(matches!(minimize(search, |_| Ok(f64::NAN)), Err(Error::Numerical { .. })));
    }
}
