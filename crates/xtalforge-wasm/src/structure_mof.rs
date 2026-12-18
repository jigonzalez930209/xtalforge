//! Object-handle MOF platform methods used by the playground (Task 23.3.5).

use wasm_bindgen::prelude::*;

use crate::common::to_js_error;
use crate::phase9_export::json;
use crate::structure_object::Structure;

#[wasm_bindgen]
impl Structure {
    /// MOF quality report as JSON.
    #[wasm_bindgen(js_name = mofCheckJson)]
    pub fn mof_check_json(&self) -> Result<String, JsValue> {
        json(&xtalforge::mof::check_mof(&self.inner).map_err(to_js_error)?)
    }

    /// Framework pore descriptors as JSON.
    #[wasm_bindgen(js_name = mofPoresJson)]
    pub fn mof_pores_json(&self, spacing: f64, probe: f64) -> Result<String, JsValue> {
        let report = xtalforge::mof::pore_descriptors(
            &self.inner,
            &xtalforge::mof::PoreOptions {
                spacing: if spacing > 0.0 { spacing } else { 0.8 },
                probe_radius: if probe > 0.0 { probe } else { 1.2 },
                channel_probe: if probe > 0.0 { probe } else { 1.2 },
                zeo_radii: false,
            },
        )
        .map_err(to_js_error)?;
        json(&report)
    }

    /// MOFid and MOFkey as JSON.
    #[wasm_bindgen(js_name = mofMofidJson)]
    pub fn mof_mofid_json(&self) -> Result<String, JsValue> {
        json(&xtalforge::mof::mofid(&self.inner).map_err(to_js_error)?)
    }

    /// Deconstruction report as JSON.
    #[wasm_bindgen(js_name = mofDeconstructJson)]
    pub fn mof_deconstruct_json(&self) -> Result<String, JsValue> {
        json(&xtalforge::mof::deconstruct(&self.inner).map_err(to_js_error)?)
    }
}
