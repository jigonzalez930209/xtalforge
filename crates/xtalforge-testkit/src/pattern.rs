//! Diffraction-pattern comparison (Task 24.0.3).

/// One peak: position in degrees two-theta and normalized intensity.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PatternPeak {
    /// Position in degrees two-theta.
    pub position: f64,
    /// Normalized intensity (the reference peak must use the same scale).
    pub intensity: f64,
}

impl PatternPeak {
    /// Creates a peak.
    #[must_use]
    pub fn new(position: f64, intensity: f64) -> Self {
        Self {
            position,
            intensity,
        }
    }
}

/// Result of a pattern comparison.
#[derive(Debug, Clone, PartialEq)]
pub struct PatternComparison {
    /// Number of reference peaks with a matched candidate.
    pub matched: usize,
    /// Reference positions without a match.
    pub unmatched: Vec<f64>,
    /// Extra candidate positions.
    pub extra: Vec<f64>,
    /// Intensity-weighted R factor over matched peaks.
    pub rwp: f64,
    /// Pearson correlation of the matched intensities.
    pub pearson: f64,
    /// Largest position difference of a matched peak, in degrees.
    pub worst_position_error: f64,
    /// Largest intensity difference of a matched peak.
    pub worst_intensity_error: f64,
}

/// Compares two peak lists within a position tolerance.
///
/// Matching is one-to-one, nearest first, so duplicate reflections keep their
/// multiplicity. The R factor is `sqrt(sum w (Ic-Ir)^2 / sum w Ir^2)` with
/// `w = 1/max(Ir, floor)`.
///
/// # Errors
///
/// Returns a message for empty lists, non-finite values or a non-positive
/// tolerance.
pub fn compare_patterns(
    reference: &[PatternPeak],
    candidate: &[PatternPeak],
    position_tolerance: f64,
    intensity_floor: f64,
) -> Result<PatternComparison, String> {
    if reference.is_empty() || candidate.is_empty() {
        return Err("pattern comparison needs two non-empty peak lists".to_owned());
    }
    if !position_tolerance.is_finite() || position_tolerance <= 0.0 {
        return Err("position tolerance must be positive and finite".to_owned());
    }
    if !intensity_floor.is_finite() || intensity_floor <= 0.0 {
        return Err("intensity floor must be positive and finite".to_owned());
    }
    for peak in reference.iter().chain(candidate) {
        if !peak.position.is_finite() || !peak.intensity.is_finite() {
            return Err("peak contains a non-finite value".to_owned());
        }
    }
    let mut used = vec![false; candidate.len()];
    let mut matched_reference = Vec::new();
    let mut matched_candidate = Vec::new();
    let mut unmatched = Vec::new();
    let mut worst_position_error = 0.0_f64;
    for peak in reference {
        let mut best: Option<(usize, f64)> = None;
        for (index, other) in candidate.iter().enumerate() {
            if used[index] {
                continue;
            }
            let distance = (peak.position - other.position).abs();
            if distance <= position_tolerance && best.is_none_or(|(_, current)| distance < current)
            {
                best = Some((index, distance));
            }
        }
        match best {
            Some((index, distance)) => {
                used[index] = true;
                worst_position_error = worst_position_error.max(distance);
                matched_reference.push(*peak);
                matched_candidate.push(candidate[index]);
            }
            None => unmatched.push(peak.position),
        }
    }
    let extra = candidate
        .iter()
        .enumerate()
        .filter(|(index, _)| !used[*index])
        .map(|(_, peak)| peak.position)
        .collect::<Vec<_>>();
    let mut numerator = 0.0;
    let mut denominator = 0.0;
    let mut worst_intensity_error = 0.0_f64;
    for (reference_peak, candidate_peak) in matched_reference.iter().zip(&matched_candidate) {
        let weight = 1.0 / reference_peak.intensity.max(intensity_floor);
        let difference = candidate_peak.intensity - reference_peak.intensity;
        numerator += weight * difference * difference;
        denominator += weight * reference_peak.intensity * reference_peak.intensity;
        worst_intensity_error = worst_intensity_error.max(difference.abs());
    }
    let rwp = if denominator > 0.0 {
        (numerator / denominator).sqrt()
    } else {
        0.0
    };
    let pearson = pearson(
        &matched_reference
            .iter()
            .map(|peak| peak.intensity)
            .collect::<Vec<_>>(),
        &matched_candidate
            .iter()
            .map(|peak| peak.intensity)
            .collect::<Vec<_>>(),
    );
    Ok(PatternComparison {
        matched: matched_reference.len(),
        unmatched,
        extra,
        rwp,
        pearson,
        worst_position_error,
        worst_intensity_error,
    })
}

fn pearson(a: &[f64], b: &[f64]) -> f64 {
    if a.len() < 2 || a.len() != b.len() {
        return 1.0;
    }
    let count = a.len() as f64;
    let mean_a = a.iter().sum::<f64>() / count;
    let mean_b = b.iter().sum::<f64>() / count;
    let mut covariance = 0.0;
    let mut variance_a = 0.0;
    let mut variance_b = 0.0;
    for (value_a, value_b) in a.iter().zip(b) {
        let delta_a = value_a - mean_a;
        let delta_b = value_b - mean_b;
        covariance += delta_a * delta_b;
        variance_a += delta_a * delta_a;
        variance_b += delta_b * delta_b;
    }
    if variance_a <= 0.0 || variance_b <= 0.0 {
        return 1.0;
    }
    covariance / (variance_a.sqrt() * variance_b.sqrt())
}

/// Fails the calling test unless every reference peak matched and the R
/// factor and correlation are inside their tolerances.
pub fn assert_pattern_matches(
    reference: &[PatternPeak],
    candidate: &[PatternPeak],
    position_tolerance: f64,
    maximum_rwp: f64,
    minimum_pearson: f64,
) {
    match compare_patterns(reference, candidate, position_tolerance, 1e-6) {
        Ok(comparison) => {
            if comparison.matched != reference.len() {
                crate::fail(format!(
                    "{} reference peaks unmatched: {:?}; extra candidate peaks: {:?}",
                    comparison.unmatched.len(),
                    comparison.unmatched,
                    comparison.extra
                ));
            }
            if comparison.rwp > maximum_rwp {
                crate::fail(format!(
                    "Rwp {:.3e} exceeds {:.3e} (worst position error {:.3e} deg)",
                    comparison.rwp, maximum_rwp, comparison.worst_position_error
                ));
            }
            if comparison.pearson < minimum_pearson {
                crate::fail(format!(
                    "Pearson correlation {:.6} is below {:.6}",
                    comparison.pearson, minimum_pearson
                ));
            }
        }
        Err(message) => crate::fail(message),
    }
}
