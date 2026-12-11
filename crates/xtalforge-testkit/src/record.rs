//! Measurement recorder for the validation report (Task 24.0.3).
//!
//! Tests call [`record`] with the measured error and tolerance; when
//! `XTALFORGE_RECORD_MEASUREMENTS` names a file, each measurement is appended
//! as one JSON line to `target/validation/measurements.jsonl`. Without the
//! variable nothing is written, so ordinary test runs stay hermetic.

use serde::Serialize;
use std::fs::OpenOptions;
use std::io::Write;
use std::path::{Path, PathBuf};

/// One measured comparison.
#[derive(Debug, Clone, Serialize)]
pub struct Measurement {
    /// Capability name from the validation matrix row.
    pub capability: String,
    /// Material or case name.
    pub case: String,
    /// Oracle level: `L0`, `L1`, `L2` or `L3`.
    pub oracle: String,
    /// Reference tool and version, or `analytic`.
    pub reference: String,
    /// Metric name, for example `max_position_A`.
    pub metric: String,
    /// Measured value.
    pub measured: f64,
    /// Tolerance used for the pass decision.
    pub tolerance: f64,
    /// `measured / tolerance`; the report shows the margin.
    pub ratio: f64,
    /// Whether the comparison passed.
    pub passed: bool,
}

impl Measurement {
    /// Creates a measurement and computes its margin ratio.
    #[must_use]
    pub fn new(
        capability: impl Into<String>,
        case: impl Into<String>,
        oracle: impl Into<String>,
        reference: impl Into<String>,
        metric: impl Into<String>,
        measured: f64,
        tolerance: f64,
    ) -> Self {
        let ratio = if tolerance > 0.0 {
            measured / tolerance
        } else if measured == 0.0 {
            0.0
        } else {
            f64::INFINITY
        };
        Self {
            capability: capability.into(),
            case: case.into(),
            oracle: oracle.into(),
            reference: reference.into(),
            metric: metric.into(),
            measured,
            tolerance,
            ratio,
            passed: measured <= tolerance,
        }
    }
}

/// Appends measurements to a JSON Lines file.
#[derive(Debug, Clone)]
pub struct Recorder {
    path: PathBuf,
}

impl Recorder {
    /// Creates a recorder that writes to `path`.
    #[must_use]
    pub fn new(path: impl Into<PathBuf>) -> Self {
        Self { path: path.into() }
    }

    /// Returns a recorder when `XTALFORGE_RECORD_MEASUREMENTS` is set.
    #[must_use]
    pub fn from_env() -> Option<Self> {
        std::env::var_os("XTALFORGE_RECORD_MEASUREMENTS").map(Self::new)
    }

    /// Appends one measurement.
    ///
    /// # Errors
    ///
    /// Returns a message when the parent directory cannot be created or the
    /// line cannot be written.
    pub fn record(&self, measurement: &Measurement) -> Result<(), String> {
        if let Some(parent) = self.path.parent() {
            std::fs::create_dir_all(parent)
                .map_err(|error| format!("cannot create {}: {error}", parent.display()))?;
        }
        let mut line = serde_json::to_string(measurement)
            .map_err(|error| format!("cannot serialise a measurement: {error}"))?;
        line.push('\n');
        let mut file = OpenOptions::new()
            .create(true)
            .append(true)
            .open(&self.path)
            .map_err(|error| format!("cannot open {}: {error}", self.path.display()))?;
        file.write_all(line.as_bytes())
            .map_err(|error| format!("cannot write {}: {error}", self.path.display()))
    }
}

/// Records a measurement when the environment asks for it and returns it,
/// so the caller can assert on `passed` without duplicating the calculation.
#[must_use]
pub fn record(measurement: Measurement) -> Measurement {
    if let Some(recorder) = Recorder::from_env() {
        let _ = recorder.record(&measurement);
    }
    measurement
}

/// Records and fails the calling test when the tolerance is exceeded.
pub fn assert_within(measurement: Measurement) {
    let recorded = record(measurement);
    if !recorded.passed {
        crate::fail(format!(
            "{} on {}: {} = {:.6e} exceeds the tolerance {:.6e}",
            recorded.capability,
            recorded.case,
            recorded.metric,
            recorded.measured,
            recorded.tolerance
        ));
    }
}

/// Convenience: the repository root from a test's `CARGO_MANIFEST_DIR`.
///
/// # Errors
///
/// Returns a message when the manifest directory is not a crate inside the
/// repository.
pub fn repository_root(manifest_dir: &Path) -> Result<PathBuf, String> {
    manifest_dir
        .ancestors()
        .find(|candidate| {
            candidate.join("Cargo.toml").is_file() && candidate.join("crates").is_dir()
        })
        .map(Path::to_path_buf)
        .ok_or_else(|| {
            format!(
                "cannot find the repository root above {}",
                manifest_dir.display()
            )
        })
}
