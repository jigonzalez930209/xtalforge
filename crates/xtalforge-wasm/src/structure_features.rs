//! Object-handle Phase 9 feature methods used by the playground (Task 23.3.5).

use serde::Deserialize;
use wasm_bindgen::prelude::*;

use crate::common::to_js_error;
use crate::forcefield::ff_error;
use crate::phase9_analysis_export::WulffOptions;
use crate::phase9_export::{json, options};
use crate::structure_object::Structure;

#[wasm_bindgen]
impl Structure {
    /// Periodic Voronoi cells as JSON.
    #[wasm_bindgen(js_name = voronoiJson)]
    pub fn voronoi_json(&self, cutoff: f64) -> Result<String, JsValue> {
        let report = xtalforge::core::voronoi(&self.inner, cutoff).map_err(to_js_error)?;
        json(&report)
    }

    /// Total and partial radial distribution as JSON.
    #[wasm_bindgen(js_name = radialDistributionJson)]
    pub fn radial_distribution_json(
        &self,
        r_max: f64,
        bin_width: f64,
        smoothing: usize,
    ) -> Result<String, JsValue> {
        let distribution = xtalforge::core::radial_distribution(
            &self.inner,
            &xtalforge::core::RdfOptions {
                r_max,
                bin_width,
                smoothing,
            },
        )
        .map_err(to_js_error)?;
        json(&distribution)
    }

    /// Wulff shape from the `{surfaces: [[h,k,l,energy], ...]}` options JSON.
    #[wasm_bindgen(js_name = wulffJson)]
    pub fn wulff_json(&self, options_json: &str) -> Result<String, JsValue> {
        let request: WulffOptions = options(options_json)?;
        let energies: Vec<xtalforge::core::SurfaceEnergy> = request
            .surfaces
            .into_iter()
            .map(|(h, k, l, energy)| xtalforge::core::SurfaceEnergy {
                hkl: [h, k, l],
                energy,
            })
            .collect();
        let shape = xtalforge::core::wulff(self.inner.lattice(), &energies).map_err(to_js_error)?;
        json(&shape)
    }

    /// UFF elastic tensor as JSON; options follow the `elastic_tensor` export.
    #[wasm_bindgen(js_name = elasticTensorJson)]
    pub fn elastic_tensor_json(&self, strain: f64, options_json: &str) -> Result<String, JsValue> {
        #[derive(Debug, Default, Deserialize)]
        #[serde(default)]
        struct ElasticRequest {
            relax_ions: bool,
            symmetry_reduce: bool,
            force_tolerance: f64,
            max_steps: usize,
        }
        let request: ElasticRequest = if options_json.trim().is_empty() {
            ElasticRequest {
                symmetry_reduce: true,
                force_tolerance: 1e-3,
                max_steps: 200,
                ..Default::default()
            }
        } else {
            serde_json::from_str(options_json)
                .map_err(|error| JsValue::from_str(&format!("elastic options JSON: {error}")))?
        };
        let calculator =
            xtalforge::ff::UffCalculator::new(xtalforge::ff::CalculatorOptions::default())
                .map_err(ff_error)?;
        let tensor = xtalforge::ff::elastic_tensor_with_options(
            &self.inner,
            &calculator,
            &xtalforge::ff::ElasticTensorOptions {
                strain: if strain > 0.0 { strain } else { 0.005 },
                relax_ions: request.relax_ions,
                symmetry_reduce: request.symmetry_reduce,
                force_tolerance: request.force_tolerance,
                max_steps: request.max_steps,
            },
        )
        .map_err(to_js_error)?;
        json(&tensor)
    }
}
