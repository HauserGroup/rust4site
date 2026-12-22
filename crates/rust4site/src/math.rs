//! Symmetric eigendecomposition and the regularized incomplete gamma function with its inverse.
//!
//! Adapted from `curvebook-math` (<https://github.com/HauserGroup/curvebook>, commit
//! 561c8d7e623daeb1b7a8182c02bf7c5faa5d41cb), used under its MIT license; see
//! `LICENSE-MIT-curvebook`. Reduced to what the substitution models need: small matrices, gamma
//! shapes up to about 20, and probabilities away from 0 and 1.
//!
//! - Cyclic Jacobi eigenvalues: Forsythe GE, Henrici P (1960) Trans Am Math Soc 94:1-23.
//! - Incomplete gamma series and continued fraction: NIST DLMF sections 8.7 and 8.9.
//! - Log-gamma: NIST DLMF sections 5.7 and 5.11.

use crate::Error;
use std::f64::consts::{EULER_GAMMA, TAU};
use std::sync::OnceLock;

const MAX_SWEEPS: usize = 64;
const MAX_TERMS: usize = 8192;
const MAX_STEPS: usize = 200;
/// `exp` of anything lower is not a normal number.
const MIN_LN_X: f64 = -700.0;

/// Eigenvalues, and eigenvectors in columns, of a symmetric matrix. The order is unspecified.
pub(crate) fn sym_eigen<const N: usize>(symmetric: &[[f64; N]; N]) -> Result<([f64; N], [[f64; N]; N]), Error> {
    let fail = |detail: &str| Error::numerical("decomposing the rate matrix", detail);
    if !symmetric.iter().flatten().all(|x| x.is_finite()) {
        return Err(fail("the matrix has entries that are not finite"));
    }
    let mut d = *symmetric;
    let mut vectors = [[0.0; N]; N];
    for (i, row) in vectors.iter_mut().enumerate() {
        row[i] = 1.0;
    }
    let scale = d.iter().flatten().map(|x| x * x).sum::<f64>().sqrt();
    for _ in 0..MAX_SWEEPS {
        let mut largest = 0.0_f64;
        for p in 0..N {
            for q in (p + 1)..N {
                largest = largest.max(d[p][q].abs());
                if d[p][q].abs() > 0.25 * f64::EPSILON * (d[p][p].abs() + d[q][q].abs()) {
                    rotate(&mut d, &mut vectors, p, q);
                }
            }
        }
        if largest <= 2.0 * f64::EPSILON * scale {
            return Ok((std::array::from_fn(|i| d[i][i]), vectors));
        }
    }
    Err(fail("the eigenvalue iteration did not converge"))
}

/// The rotation that zeroes `d[p][q]`, applied to the matrix and to the eigenvectors so far.
fn rotate<const N: usize>(d: &mut [[f64; N]; N], vectors: &mut [[f64; N]; N], p: usize, q: usize) {
    let off = d[p][q];
    let tau = (d[q][q] - d[p][p]) / (2.0 * off);
    let t = if tau >= 0.0 { 1.0 / (tau + tau.hypot(1.0)) } else { -1.0 / (-tau + tau.hypot(1.0)) };
    let c = 1.0 / t.hypot(1.0);
    let s = t * c;
    d[p][p] -= t * off;
    d[q][q] += t * off;
    d[p][q] = 0.0;
    d[q][p] = 0.0;
    for k in 0..N {
        if k != p && k != q {
            let (kp, kq) = (d[k][p], d[k][q]);
            d[k][p] = c * kp - s * kq;
            d[p][k] = d[k][p];
            d[k][q] = s * kp + c * kq;
            d[q][k] = d[k][q];
        }
        let (kp, kq) = (vectors[k][p], vectors[k][q]);
        vectors[k][p] = c * kp - s * kq;
        vectors[k][q] = s * kp + c * kq;
    }
}

/// `zeta(s) - 1` for `s = 2..34`: direct sum, then an Euler-Maclaurin tail.
fn zeta_minus_one() -> &'static [f64; 32] {
    static TABLE: OnceLock<[f64; 32]> = OnceLock::new();
    TABLE.get_or_init(|| {
        std::array::from_fn(|index| {
            let power = index as i32 + 2;
            let s = f64::from(power);
            let sum: f64 = (2..128_u32).rev().map(|n| f64::from(n).powi(-power)).sum();
            let n = 128.0_f64;
            let last = n.powi(-power);
            let correction = s / 12.0 * last / n - s * (s + 1.0) * (s + 2.0) / 720.0 * last / n.powi(3);
            sum + n * last / (s - 1.0) + 0.5 * last + correction
        })
    })
}

/// `ln Gamma(2 + u)` for `|u| <= 0.5`.
fn ln_gamma_near_two(u: f64) -> f64 {
    let mut sum = (1.0 - EULER_GAMMA) * u;
    let mut power = u * u;
    for (index, zeta) in zeta_minus_one().iter().enumerate() {
        sum += zeta / (index as f64 + 2.0) * power;
        power *= -u;
    }
    sum
}

/// `ln Gamma(x)` for `x >= 1`.
fn ln_gamma(x: f64) -> f64 {
    if x < 1.5 {
        return ln_gamma_near_two(x - 1.0) - (x - 1.0).ln_1p();
    }
    if x < 12.0 {
        let (mut z, mut product) = (x, 1.0);
        while z > 2.5 {
            z -= 1.0;
            product *= z;
        }
        return ln_gamma_near_two(z - 2.0) + product.ln();
    }
    // Stirling's series.
    const COEFFICIENTS: [f64; 8] =
        [1.0 / 12.0, -1.0 / 360.0, 1.0 / 1260.0, -1.0 / 1680.0, 1.0 / 1188.0, -691.0 / 360_360.0, 1.0 / 156.0, -3617.0 / 122_400.0];
    let square = 1.0 / (x * x);
    let remainder = COEFFICIENTS.iter().rev().fold(0.0, |sum, c| sum * square + c) / x;
    (x - 0.5) * x.ln() - x + 0.5 * TAU.ln() + remainder
}

/// Lower regularized incomplete gamma function `P(a, x)`.
pub(crate) fn reg_gamma_p(a: f64, x: f64) -> Result<f64, Error> {
    let fail = |detail: &str| Error::numerical("computing gamma rates", format!("{detail} (shape {a}, x {x})"));
    if !(a.is_finite() && a > 0.0 && x.is_finite() && x >= 0.0) {
        return Err(fail("argument out of range"));
    }
    if x == 0.0 {
        return Ok(0.0);
    }
    // ln(x^a e^-x / Gamma(a + 1))
    let ln_kernel = a * x.ln() - x - ln_gamma(a + 1.0);
    if x < a + 1.0 {
        let (mut term, mut sum) = (1.0, 1.0);
        for k in 1..=MAX_TERMS {
            term *= x / (a + k as f64);
            sum += term;
            if term <= 0.25 * f64::EPSILON * sum {
                return Ok((ln_kernel + sum.ln()).min(0.0).exp());
            }
        }
        return Err(fail("the series did not converge"));
    }
    // Legendre's continued fraction for the upper tail, by the modified Lentz method.
    let tiny = 1e-300_f64;
    let away_from_zero = |v: f64| if v.abs() < tiny { tiny.copysign(v) } else { v };
    let mut b = x + 1.0 - a;
    let (mut fraction, mut c, mut d) = (b, b, 0.0);
    for k in 1..=MAX_TERMS {
        let k = k as f64;
        let numerator = -k * (k - a);
        b += 2.0;
        d = 1.0 / away_from_zero(numerator * d + b);
        c = away_from_zero(b + numerator / c);
        fraction *= c * d;
        if (c * d - 1.0).abs() <= f64::EPSILON {
            let ln_upper = ln_kernel + a.ln() - fraction.ln();
            return Ok(-ln_upper.min(0.0).exp_m1());
        }
    }
    Err(fail("the continued fraction did not converge"))
}

/// Solves `P(a, x) = p` for `x`, with `0 < p < 1`. Zero when the solution is too small to represent.
pub(crate) fn reg_gamma_p_inv(a: f64, p: f64) -> Result<f64, Error> {
    let fail = |detail: &str| Error::numerical("computing gamma rates", format!("{detail} (shape {a}, probability {p})"));
    if !(a.is_finite() && a > 0.0 && p > 0.0 && p < 1.0) {
        return Err(fail("argument out of range"));
    }
    // Work in w = ln x. P(a, x) < x^a / Gamma(a + 1) puts the solution above this point.
    let ln_gamma_a1 = ln_gamma(a + 1.0);
    let mut low = (p.ln() + ln_gamma_a1) / a;
    if low < MIN_LN_X {
        return Ok(0.0);
    }
    let mut width = 1.0;
    let mut high = low + width;
    while reg_gamma_p(a, high.exp())? < p {
        low = high;
        width *= 2.0;
        high += width;
    }
    // Newton steps, replaced by bisection whenever they leave the bracket.
    let mut w = low;
    for _ in 0..MAX_STEPS {
        let x = w.exp();
        let excess = reg_gamma_p(a, x)? - p;
        if excess < 0.0 {
            low = w;
        } else {
            high = w;
        }
        let slope = (a * w - x - ln_gamma_a1).exp() * a;
        let newton = w - excess / slope;
        let next = if newton > low && newton < high { newton } else { 0.5 * (low + high) };
        if (next - w).abs() <= 4.0 * f64::EPSILON * w.abs().max(1.0) {
            return Ok(next.exp());
        }
        w = next;
    }
    Err(fail("the inverse did not converge"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sym_eigen_recovers_spectrum_and_reconstructs() {
        let m = [[2.0, -1.0, 0.0], [-1.0, 2.0, -1.0], [0.0, -1.0, 2.0]];
        let (values, vectors) = sym_eigen(&m).unwrap();
        let mut sorted = values;
        sorted.sort_by(f64::total_cmp);
        let root = std::f64::consts::SQRT_2;
        for (found, expected) in sorted.iter().zip([2.0 - root, 2.0, 2.0 + root]) {
            assert!((found - expected).abs() < 1e-14);
        }
        for i in 0..3 {
            for j in 0..3 {
                let rebuilt: f64 = (0..3).map(|k| vectors[i][k] * values[k] * vectors[j][k]).sum();
                assert!((rebuilt - m[i][j]).abs() < 1e-14);
            }
        }
        assert!(matches!(sym_eigen(&[[f64::NAN]]), Err(Error::Numerical { .. })));
    }

    #[test]
    fn ln_gamma_matches_factorials_and_half_integers() {
        assert_eq!(ln_gamma(1.0), 0.0);
        assert_eq!(ln_gamma(2.0), 0.0);
        let mut factorial = 1.0;
        for n in 1..25 {
            factorial *= f64::from(n);
            assert!((ln_gamma(f64::from(n) + 1.0) - f64::ln(factorial)).abs() < 1e-13 * f64::ln(factorial).max(1.0), "{n}!");
        }
        // Gamma(3/2) = sqrt(pi) / 2
        assert!((ln_gamma(1.5) - (std::f64::consts::PI.sqrt() / 2.0).ln()).abs() < 1e-15);
    }

    #[test]
    fn incomplete_gamma_matches_closed_forms() {
        for x in [1e-10_f64, 0.25, 1.0, 1.99, 2.01, 5.0, 50.0] {
            // P(1, x) = 1 - e^-x
            let expected = -(-x).exp_m1();
            let p = reg_gamma_p(1.0, x).unwrap();
            assert!((p - expected).abs() <= 1e-14 * expected, "x={x}: {p} vs {expected}");
            // P(a, x) - P(a + 1, x) = x^a e^-x / Gamma(a + 1), across series and continued fraction.
            for a in [0.02, 0.5, 2.5, 11.5, 20.0] {
                let step = (a * x.ln() - x - ln_gamma(a + 1.0)).exp();
                let difference = reg_gamma_p(a, x).unwrap() - reg_gamma_p(a + 1.0, x).unwrap();
                assert!((difference - step).abs() < 1e-13, "a={a} x={x}: {difference} vs {step}");
            }
        }
        assert!(matches!(reg_gamma_p(0.0, 1.0), Err(Error::Numerical { .. })));
        assert!(matches!(reg_gamma_p(1.0, f64::NAN), Err(Error::Numerical { .. })));
    }

    #[test]
    fn inverse_incomplete_gamma_roundtrips() {
        for a in [0.05, 0.381_966, 0.5, 1.0, 2.5, 10.0, 20.0, 150.0] {
            for p in [1e-12, 1.0 / 64.0, 0.5, 0.95, 63.0 / 64.0] {
                let x = reg_gamma_p_inv(a, p).unwrap();
                let back = reg_gamma_p(a, x).unwrap();
                assert!((back - p).abs() <= 1e-12 * p, "a={a} p={p}: x={x} gives {back}");
            }
        }
        // The solution is about 1e-1800 here.
        assert_eq!(reg_gamma_p_inv(1e-3, 1.0 / 64.0), Ok(0.0));
        assert!(matches!(reg_gamma_p_inv(1.0, 1.0), Err(Error::Numerical { .. })));
    }
}
