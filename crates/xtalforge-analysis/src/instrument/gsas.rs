//! GSAS-II compatible peak profile evaluators (Task 24.5.12).
//!
//! The functions here implement the equations used by GSAS-II's
//! `PSVOIGT` and `PSVFCJO`/`PROF_VAL` routines in double precision, in the
//! API's degree units:
//!
//! * [`pseudo_voigt_value`] takes the Gaussian standard deviation `sigma` in
//!   degrees and the Lorentzian FWHM `gamma` in degrees and returns the
//!   area-normalised value per degree at a `delta` offset.
//! * [`fcj_voigt_value`] convolves that pseudo-Voigt with the
//!   Finger-Cox-Jephcoat axial-divergence distribution for `shl = S/L + H/L`,
//!   using the same Gauss-Legendre quadrature selection as GSAS-II.
//!
//! The published GSAS-II Python entry point runs the Fortran routines in
//! single precision. Near the axial-divergence endpoint (`delta -> centre`)
//! the `F` factor subtracts two nearly equal squares, so single precision
//! loses about four digits; the double-precision GSAS-II source mode is the
//! reference used by the fixture for that comparison.

/// GSAS-II Gaussian-to-FWHM constant, `2 sqrt(2 ln 2)`.
pub(crate) const STOFW: f64 = 2.354_820_05;
/// GSAS-II Gaussian normalisation constant, `sqrt(2 pi)`.
const SQRT_2PI: f64 = 2.506_628_275;
/// GSAS-II Lorentzian constant (matching `lorentz.for`).
const LORENTZ_PI: f64 = 3.141_529_265_4;
/// GSAS-II TCH FWHM coefficients after the leading Gaussian term.
const TCH_FWHM: [f64; 5] = [2.692_69, 2.428_43, 4.471_63, 0.078_42, 1.0];
/// GSAS-II TCH mixing coefficients.
const TCH_ETA: [f64; 3] = [1.366_03, -0.477_19, 0.111_16];
/// Largest Gauss-Legendre order in [`NTERMS`].
const MAX_ORDER: usize = 400;
/// GSAS-II `GAULEG` stopping tolerance.
const GAULEG_EPS: f64 = 3.0e-7;
/// GSAS-II `GAULEG` initial cosine constant.
const GAULEG_PI: f64 = std::f64::consts::PI;
/// The 34 Gauss-Legendre orders used by GSAS-II.
const NTERMS: [usize; 34] = [
    2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120,
    140, 160, 180, 200, 220, 240, 260, 280, 300, 400,
];
/// Minimum Gaussian sigma accepted by `PSVOIGT` in centidegrees converted to
/// degrees (`0.001 / 100`).
const MIN_SIGMA_DEG: f64 = 1.0e-5;

/// GSAS-II `PSVOIGT`: area-normalised pseudo-Voigt value per degree.
///
/// `sigma` is the Gaussian standard deviation in degrees and `gamma` is the
/// Lorentzian FWHM in degrees. The mixing fraction is derived from the
/// Gaussian and Lorentzian widths with the Thompson-Cox-Hastings
/// coefficients, exactly as in GSAS-II.
#[must_use]
pub fn pseudo_voigt_value(delta: f64, sigma: f64, gamma: f64) -> f64 {
    let sqsg = sigma.abs().max(MIN_SIGMA_DEG);
    let fwhg = STOFW * sqsg;
    let mut pgl = fwhg.powi(5);
    let mut sumhm = pgl;
    for coefficient in TCH_FWHM {
        pgl = pgl / fwhg * gamma;
        sumhm += coefficient * pgl;
    }
    if sumhm <= 0.0 || !sumhm.is_finite() {
        return 0.0;
    }
    let fwhm = (0.2 * sumhm.ln()).exp();
    let frac = gamma / fwhm;
    let [eta0, eta1, eta2] = TCH_ETA;
    let eta = eta0 * frac + eta1 * frac * frac + eta2 * frac.powi(3);
    let lorentz = if fwhm.abs() > 5.0e-6 {
        2.0 * fwhm / LORENTZ_PI / (fwhm * fwhm + 4.0 * delta * delta)
    } else {
        0.0
    };
    let sigma_fwhm = fwhm / STOFW;
    let exponent = (-0.5 * delta * delta / (sigma_fwhm * sigma_fwhm)).max(-20.0);
    let gaussian = STOFW * exponent.exp() / (SQRT_2PI * fwhm);
    eta * lorentz + (1.0 - eta) * gaussian
}

/// Total TCH FWHM and Lorentzian fraction used by GSAS-II's `PSVOIGT`.
pub(crate) fn tch_widths(gaussian_fwhm: f64, lorentzian_fwhm: f64) -> (f64, f64) {
    let mut pgl = gaussian_fwhm.powi(5);
    let mut sumhm = pgl;
    for coefficient in TCH_FWHM {
        pgl = pgl / gaussian_fwhm * lorentzian_fwhm;
        sumhm += coefficient * pgl;
    }
    let fwhm = (0.2 * sumhm.ln()).exp();
    let fraction = if fwhm > 0.0 {
        lorentzian_fwhm / fwhm
    } else {
        0.0
    };
    (fwhm, fraction)
}

/// GSAS-II Finger-Cox-Jephcoat asymmetrised pseudo-Voigt value per degree.
///
/// `center` and `x` are degrees two-theta, `sigma` is the Gaussian standard
/// deviation in degrees, `gamma` is the Lorentzian FWHM in degrees and `shl`
/// is the axial-divergence parameter `S/L + H/L` (`SL = HL = shl / 2`).
/// The convolution uses GSAS-II's positive-endpoint Gauss-Legendre quadrature
/// and its `GAULEG` convergence tolerance so the numerical result matches the
/// reference point by point.
#[must_use]
pub fn fcj_voigt_value(center: f64, x: f64, sigma: f64, gamma: f64, shl: f64) -> f64 {
    if !center.is_finite() || !x.is_finite() || !sigma.is_finite() || !gamma.is_finite() {
        return 0.0;
    }
    if !shl.is_finite() || shl <= 0.0 {
        return pseudo_voigt_value(x - center, sigma, gamma);
    }
    let a = 0.5 * shl;
    let b = 0.5 * shl;
    let apb = a + b;
    let amb = a - b;
    let apb2 = apb * apb;
    let center_rad = center.to_radians();
    let cos2 = center_rad.cos();
    let einfl = if a == 0.0 || b == 0.0 {
        center
    } else {
        ((1.0 + amb * amb).sqrt() * cos2)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees()
    };
    let tmp = (1.0 + apb2).sqrt() * cos2;
    let emin = if tmp.abs() <= 1.0 {
        tmp.acos().to_degrees()
    } else if tmp > 0.0 {
        0.0
    } else {
        180.0
    };
    let span = (center - emin).abs();
    let k = if gamma <= 0.0 {
        (150.0 * span).trunc() as usize
    } else {
        (300.0 * span / (100.0 * gamma)).trunc() as usize
    };
    let mut order = MAX_ORDER;
    for candidate in NTERMS {
        if k <= candidate {
            order = candidate;
            break;
        }
    }
    let (nodes, weights) = gauss_legendre_gsas(order);
    let mut sum_wg = 0.0;
    let mut sum_wrg = 0.0;
    for (&xi, &wi) in nodes.iter().zip(weights.iter()).skip(order / 2) {
        let delta = emin + (center - emin) * xi;
        let delta_rad = delta.to_radians();
        let cos_delta = delta_rad.cos();
        let rcos = if cos_delta.abs() < 1.0e-15 {
            1.0e15
        } else {
            (1.0 / cos_delta).abs()
        };
        let tmp_f = cos_delta * cos_delta - cos2 * cos2;
        let f = if tmp_f > 0.0 {
            cos2.abs() / tmp_f.sqrt()
        } else {
            0.0
        };
        let g = if (delta - emin).abs() > (einfl - emin).abs() {
            2.0 * a.min(b) * f * rcos
        } else {
            (-1.0 + apb * f) * rcos
        };
        let r = pseudo_voigt_value(x - delta, sigma, gamma);
        let weight = wi * g;
        sum_wg += weight;
        sum_wrg += weight * r;
    }
    if sum_wg == 0.0 { 0.0 } else { sum_wrg / sum_wg }
}

/// Computes GSAS-II's Gauss-Legendre nodes and weights on `[-1, 1]`.
///
/// This reproduces `gauleg.for`, including its `3e-7` stopping tolerance and
/// `3.141592654` initial angle constant, because the FCJ quadrature endpoint
/// amplifies node differences beyond `1e-6`.
fn gauss_legendre_gsas(n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut nodes = vec![0.0; n];
    let mut weights = vec![0.0; n];
    if n == 0 {
        return (nodes, weights);
    }
    let m = n.div_ceil(2);
    for i in 1..=m {
        let mut z = (GAULEG_PI * (i as f64 - 0.25) / (n as f64 + 0.5)).cos();
        let mut z1 = 0.0;
        let mut pp = 1.0;
        while (z - z1).abs() > GAULEG_EPS {
            let mut p1 = 1.0;
            let mut p2 = 0.0;
            for j in 1..=n {
                let p3 = p2;
                p2 = p1;
                p1 = ((2.0 * j as f64 - 1.0) * z * p2 - (j as f64 - 1.0) * p3) / j as f64;
            }
            pp = n as f64 * (z * p1 - p2) / (z * z - 1.0);
            z1 = z;
            z = z1 - p1 / pp;
        }
        if let Some(slot) = nodes.get_mut(i - 1) {
            *slot = -z;
        }
        if let Some(slot) = nodes.get_mut(n - i) {
            *slot = z;
        }
        let weight = 2.0 / ((1.0 - z * z) * pp * pp);
        if let Some(slot) = weights.get_mut(i - 1) {
            *slot = weight;
        }
        if let Some(slot) = weights.get_mut(n - i) {
            *slot = weight;
        }
    }
    (nodes, weights)
}
