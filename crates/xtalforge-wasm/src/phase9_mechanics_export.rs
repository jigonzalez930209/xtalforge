//! WebAssembly exports for elasticity and thermodynamics (Task 9.6).

use serde::Deserialize;
use wasm_bindgen::prelude::*;

use crate::phase9_export::{json, load, options};

#[derive(Debug, Deserialize)]
#[serde(default)]
struct ElasticRequest {
    relax_ions: bool,
    symmetry_reduce: bool,
    force_tolerance: f64,
    max_steps: usize,
}

impl Default for ElasticRequest {
    fn default() -> Self {
        Self {
            relax_ions: false,
            symmetry_reduce: true,
            force_tolerance: 1e-3,
            max_steps: 200,
        }
    }
}

/// Elastic tensor from UFF stress finite differences as JSON.
///
/// The optional `options_json` accepts `relax_ions`, `symmetry_reduce`,
/// `force_tolerance` and `max_steps`.
///
/// # Errors
///
/// Returns a JavaScript `Error` for invalid text, strain or options.
#[wasm_bindgen]
pub fn elastic_tensor(
    text: &str,
    format_hint: &str,
    strain: f64,
    options_json: Option<String>,
) -> Result<String, JsValue> {
    let request: ElasticRequest = match options_json.as_deref() {
        Some(text) if !text.trim().is_empty() => serde_json::from_str(text)
            .map_err(|error| JsValue::from_str(&format!("elastic options JSON: {error}")))?,
        _ => ElasticRequest::default(),
    };
    let calculator = xtalforge::ff::UffCalculator::new(xtalforge::ff::CalculatorOptions::default())
        .map_err(|error| JsValue::from_str(&error.to_string()))?;
    let tensor = xtalforge::ff::elastic_tensor_with_options(
        &load(text, format_hint)?,
        &calculator,
        &xtalforge::ff::ElasticTensorOptions {
            strain: if strain > 0.0 { strain } else { 0.005 },
            relax_ions: request.relax_ions,
            symmetry_reduce: request.symmetry_reduce,
            force_tolerance: request.force_tolerance,
            max_steps: request.max_steps,
        },
    )
    .map_err(crate::common::to_js_error)?;
    json(&tensor)
}

#[derive(Debug, Default, Deserialize)]
#[serde(default)]
pub(crate) struct EosOptions {
    pub points: Vec<(f64, f64)>,
    pub model: String,
}

/// Equation-of-state fit as JSON.
///
/// # Errors
///
/// Returns a JavaScript `Error` for an unknown model or too few points.
#[wasm_bindgen]
pub fn eos_fit(options_json: &str) -> Result<String, JsValue> {
    let options: EosOptions = options(options_json)?;
    let kind = match options.model.as_str() {
        "vinet" => xtalforge::core::EosKind::Vinet,
        "murnaghan" => xtalforge::core::EosKind::Murnaghan,
        _ => xtalforge::core::EosKind::BirchMurnaghan,
    };
    let points: Vec<xtalforge::core::EosPoint> = options
        .points
        .into_iter()
        .map(|(volume, energy)| xtalforge::core::EosPoint { volume, energy })
        .collect();
    let fit = xtalforge::core::fit_eos(&points, kind).map_err(crate::common::to_js_error)?;
    json(&fit)
}

/// Convex hull as JSON from a JSON list of phases.
///
/// # Errors
///
/// Returns a JavaScript `Error` for an invalid phase list.
#[wasm_bindgen]
pub fn convex_hull(entries_json: &str) -> Result<String, JsValue> {
    let entries: Vec<xtalforge::core::PhaseEntry> = serde_json::from_str(entries_json)
        .map_err(|error| JsValue::from_str(&format!("invalid phase entries: {error}")))?;
    let hull = xtalforge::core::convex_hull(&entries, None).map_err(crate::common::to_js_error)?;
    json(&hull)
}
