//! WebAssembly export for multicomponent, multi-sublattice SQS.

use serde::Deserialize;
use wasm_bindgen::prelude::*;

use crate::phase9_analysis_export::document_value;
use crate::phase9_export::{json, load, options};

#[derive(Debug, Deserialize)]
#[serde(default)]
struct MulticomponentSqsRequest {
    supercell: [u32; 3],
    seed: u64,
    cutoff: f64,
    iterations: usize,
    max_order: usize,
    distance_tolerance: f64,
    max_clusters: usize,
    pair_weight: f64,
    triplet_weight: f64,
    quadruplet_weight: f64,
    pair_targets: Vec<f64>,
    triplet_targets: Vec<f64>,
    quadruplet_targets: Vec<f64>,
}

impl Default for MulticomponentSqsRequest {
    fn default() -> Self {
        Self {
            supercell: [2, 2, 2],
            seed: 0,
            cutoff: 6.0,
            iterations: 20_000,
            max_order: 4,
            distance_tolerance: 0.1,
            max_clusters: 200_000,
            pair_weight: 1.0,
            triplet_weight: 0.25,
            quadruplet_weight: 0.1,
            pair_targets: Vec::new(),
            triplet_targets: Vec::new(),
            quadruplet_targets: Vec::new(),
        }
    }
}

/// Multicomponent, multi-sublattice SQS as JSON.
///
/// # Errors
///
/// Returns a JavaScript `Error` for invalid text, options or disorder.
#[wasm_bindgen]
pub fn multicomponent_sqs(
    text: &str,
    format_hint: &str,
    options_json: &str,
) -> Result<String, JsValue> {
    let request: MulticomponentSqsRequest = options(options_json)?;
    let result = xtalforge::analysis::multicomponent_sqs(
        &load(text, format_hint)?,
        &xtalforge::analysis::MulticomponentSqsOptions {
            supercell: if request.supercell.contains(&0) {
                [2, 2, 2]
            } else {
                request.supercell
            },
            seed: request.seed,
            cutoff: if request.cutoff > 0.0 {
                request.cutoff
            } else {
                6.0
            },
            iterations: if request.iterations > 0 {
                request.iterations
            } else {
                20_000
            },
            max_order: request.max_order,
            distance_tolerance: if request.distance_tolerance > 0.0 {
                request.distance_tolerance
            } else {
                0.1
            },
            max_clusters: if request.max_clusters > 0 {
                request.max_clusters
            } else {
                200_000
            },
            concentration_tolerance: 1e-6,
            pair_weight: request.pair_weight,
            triplet_weight: request.triplet_weight,
            quadruplet_weight: request.quadruplet_weight,
            pair_targets: request.pair_targets,
            triplet_targets: request.triplet_targets,
            quadruplet_targets: request.quadruplet_targets,
        },
    )
    .map_err(crate::common::to_js_error)?;
    json(&serde_json::json!({
        "assignment": result.assignment,
        "species": result.species,
        "fractions": result.fractions,
        "pair_shells": result.pair_shells,
        "triplet_shells": result.triplet_shells,
        "quadruplet_shells": result.quadruplet_shells,
        "objective": result.objective,
        "accepted": result.accepted,
        "attempted": result.attempted,
        "structure": document_value(&result.structure)?,
    }))
}
