//! Statistical comparison with block-average errors (Task 24.0.3 and rule 3).

/// Mean and standard error from contiguous block averages.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BlockAverage {
    /// Mean of the block means.
    pub mean: f64,
    /// Standard error of the mean: standard deviation of the block means
    /// divided by the square root of the number of blocks (Bessel corrected).
    pub standard_error: f64,
    /// Number of complete blocks.
    pub blocks: usize,
}

/// Computes a block average from a time series.
///
/// # Errors
///
/// Returns a message for a zero block length, fewer than two complete blocks
/// or a non-finite sample.
pub fn block_average(samples: &[f64], block_length: usize) -> Result<BlockAverage, String> {
    if block_length == 0 {
        return Err("block length must be positive".to_owned());
    }
    if samples.iter().any(|value| !value.is_finite()) {
        return Err("samples contain a non-finite value".to_owned());
    }
    let blocks = samples.len() / block_length;
    if blocks < 2 {
        return Err(format!(
            "need at least two blocks, got {blocks} from {} samples",
            samples.len()
        ));
    }
    let mut means = Vec::with_capacity(blocks);
    for block in 0..blocks {
        let start = block * block_length;
        let end = start + block_length;
        let slice = samples
            .get(start..end)
            .ok_or_else(|| "block range is out of bounds".to_owned())?;
        let mut sum = 0.0;
        for value in slice {
            sum += value;
        }
        means.push(sum / block_length as f64);
    }
    let count = means.len() as f64;
    let mean = means.iter().sum::<f64>() / count;
    let mut variance = 0.0;
    for value in &means {
        let delta = value - mean;
        variance += delta * delta;
    }
    variance /= count - 1.0;
    Ok(BlockAverage {
        mean,
        standard_error: (variance / count).sqrt(),
        blocks,
    })
}

/// The z-score of a measured value against a reference with the two standard
/// errors combined in quadrature.
///
/// # Errors
///
/// Returns a message for a non-finite value or a negative standard error.
pub fn combined_z_score(
    measured: f64,
    reference: f64,
    measured_error: f64,
    reference_error: f64,
) -> Result<f64, String> {
    if !measured.is_finite() || !reference.is_finite() {
        return Err("values must be finite".to_owned());
    }
    if !measured_error.is_finite() || !reference_error.is_finite() {
        return Err("errors must be finite".to_owned());
    }
    if measured_error < 0.0 || reference_error < 0.0 {
        return Err("standard errors must be non-negative".to_owned());
    }
    let combined = (measured_error * measured_error + reference_error * reference_error).sqrt();
    if combined == 0.0 {
        return if measured == reference {
            Ok(0.0)
        } else {
            Err("no error budget and the values differ".to_owned())
        };
    }
    Ok((measured - reference) / combined)
}

/// Fails the calling test unless `|z| <= sigmas`.
pub fn assert_within_combined_error(
    measured: f64,
    reference: f64,
    measured_error: f64,
    reference_error: f64,
    sigmas: f64,
) {
    match combined_z_score(measured, reference, measured_error, reference_error) {
        Ok(z) if z.abs() <= sigmas => {}
        Ok(z) => crate::fail(format!(
            "z-score {z:.3} exceeds {sigmas:.3} (measured {measured:.6e} +/- {measured_error:.3e}, \
             reference {reference:.6e} +/- {reference_error:.3e})"
        )),
        Err(message) => crate::fail(message),
    }
}

/// Mean and standard deviation of a z-score sample, with the count.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZScoreSummary {
    /// Sample mean.
    pub mean: f64,
    /// Bessel-corrected sample standard deviation.
    pub standard_deviation: f64,
    /// Number of scores.
    pub count: usize,
}

/// Summarizes a z-score sample (rule 3: the distribution itself is checked).
///
/// # Errors
///
/// Returns a message for fewer than two finite scores.
pub fn z_score_summary(scores: &[f64]) -> Result<ZScoreSummary, String> {
    if scores.len() < 2 {
        return Err("need at least two z-scores".to_owned());
    }
    if scores.iter().any(|value| !value.is_finite()) {
        return Err("z-scores contain a non-finite value".to_owned());
    }
    let count = scores.len() as f64;
    let mean = scores.iter().sum::<f64>() / count;
    let mut variance = 0.0;
    for value in scores {
        let delta = value - mean;
        variance += delta * delta;
    }
    variance /= count - 1.0;
    Ok(ZScoreSummary {
        mean,
        standard_deviation: variance.sqrt(),
        count: scores.len(),
    })
}

/// Fails the calling test unless the z-score mean and standard deviation are
/// both inside their tolerances.
pub fn assert_z_distribution(scores: &[f64], mean_tolerance: f64, deviation_tolerance: f64) {
    match z_score_summary(scores) {
        Ok(summary) => {
            if summary.mean.abs() > mean_tolerance {
                crate::fail(format!(
                    "z-score mean {:.4} exceeds +/-{mean_tolerance:.4} over {} scores",
                    summary.mean, summary.count
                ));
            }
            if (summary.standard_deviation - 1.0).abs() > deviation_tolerance {
                crate::fail(format!(
                    "z-score deviation {:.4} is outside 1 +/- {deviation_tolerance:.4} over {} scores",
                    summary.standard_deviation, summary.count
                ));
            }
        }
        Err(message) => crate::fail(message),
    }
}
