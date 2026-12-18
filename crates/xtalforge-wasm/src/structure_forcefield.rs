//! Object-handle force-field methods used by the playground (Task 23.3.5).

use wasm_bindgen::prelude::*;

use crate::common::{set, to_js_error};
use crate::forcefield::{calculator, ff_error};
use crate::structure_object::Structure;

#[wasm_bindgen]
impl Structure {
    /// Calculates QEq, EQeq or EEQ2019 charges.
    #[wasm_bindgen(js_name = ffCharges)]
    pub fn ff_charges(&self, method: &str, total_charge: f64) -> Result<JsValue, JsValue> {
        let options = match method {
            "eqeq" => xtalforge::ff::ChargeOptions {
                total_charge,
                ..xtalforge::ff::ChargeOptions::eqeq()
            },
            _ => xtalforge::ff::ChargeOptions {
                total_charge,
                ..Default::default()
            },
        };
        let charges = match method {
            "qeq" => xtalforge::ff::qeq_charges(&self.inner, &options),
            "eqeq" => xtalforge::ff::eqeq_charges(&self.inner, &options),
            "eeq" => xtalforge::ff::eeq_charges(&self.inner, &options),
            other => {
                return Err(crate::common::invalid_input(&format!(
                    "unknown charge method {other:?}"
                )));
            }
        }
        .map_err(ff_error)?;
        let array = js_sys::Array::new();
        for charge in &charges.per_atom {
            array.push(&JsValue::from_f64(*charge));
        }
        let object = js_sys::Object::new();
        set(&object, "per_atom", array.into());
        set(&object, "total", JsValue::from_f64(charges.total));
        set(
            &object,
            "iterations",
            JsValue::from_f64(charges.iterations as f64),
        );
        Ok(object.into())
    }

    /// UFF atom types with their typing reasons.
    #[wasm_bindgen(js_name = ffTypes)]
    pub fn ff_types(&self) -> Result<js_sys::Array, JsValue> {
        let model =
            xtalforge::ff::UffModel::build(&self.inner, Default::default()).map_err(ff_error)?;
        let array = js_sys::Array::new();
        for (atom, typing) in model.typing().types.iter().enumerate() {
            let item = js_sys::Object::new();
            set(&item, "atom", JsValue::from_f64(atom as f64));
            set(&item, "type", JsValue::from_str(&typing.name));
            set(&item, "reason", JsValue::from_str(&typing.reason));
            array.push(&item.into());
        }
        Ok(array)
    }

    /// Minimizes the structure and returns a new handle.
    #[wasm_bindgen(js_name = ffOptimize)]
    pub fn ff_optimize(
        &self,
        minimizer: &str,
        max_steps: usize,
        force_tolerance: f64,
        cell: bool,
        engine: Option<String>,
    ) -> Result<Structure, JsValue> {
        let minimizer = match minimizer {
            "fire" => xtalforge::ff::Minimizer::Fire,
            "lbfgs" => xtalforge::ff::Minimizer::Lbfgs,
            other => {
                return Err(crate::common::invalid_input(&format!(
                    "unknown minimizer {other:?}"
                )));
            }
        };
        let options = xtalforge::ff::OptimizeOptions {
            max_steps,
            force_tolerance,
            cell,
            ..Default::default()
        };
        let result = xtalforge::ff::minimize(
            &*calculator(engine.as_deref())?,
            &self.inner,
            &options,
            minimizer,
        )
        .map_err(ff_error)?;
        Ok(Structure {
            inner: result.structure,
        })
    }

    /// Gamma-point vibrational modes as an object.
    #[wasm_bindgen(js_name = ffVibrations)]
    pub fn ff_vibrations(&self, step: f64, engine: Option<String>) -> Result<JsValue, JsValue> {
        let p1 = xtalforge::symmetry::to_p1(&self.inner).map_err(to_js_error)?;
        let options = xtalforge::ff::HessianOptions {
            step,
            ..Default::default()
        };
        let matrix = xtalforge::ff::hessian(&*calculator(engine.as_deref())?, &p1, &options)
            .map_err(ff_error)?;
        let modes = xtalforge::ff::vibrational_modes(&matrix, &p1, &options).map_err(ff_error)?;
        let frequencies = js_sys::Array::new();
        for frequency in &modes.frequencies {
            frequencies.push(&JsValue::from_f64(*frequency));
        }
        let imaginary = js_sys::Array::new();
        for mode in &modes.imaginary {
            imaginary.push(&JsValue::from_f64(*mode as f64));
        }
        let zero_modes = js_sys::Array::new();
        for mode in &modes.zero_modes {
            zero_modes.push(&JsValue::from_f64(*mode as f64));
        }
        let object = js_sys::Object::new();
        set(&object, "frequencies", frequencies.into());
        set(&object, "imaginary", imaginary.into());
        set(&object, "zero_modes", zero_modes.into());
        Ok(object.into())
    }
}
