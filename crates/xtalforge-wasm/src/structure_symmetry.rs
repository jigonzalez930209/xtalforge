//! Object-handle symmetry, transform and feature methods (Task 23.3.5).

use serde::Deserialize;
use wasm_bindgen::prelude::*;

use xtalforge::symmetry::{Reduction, SymmetryOptions};

use crate::common::{array3, set, to_js_error};
use crate::phase9_export::{json, options};
use crate::structure_object::Structure;

#[wasm_bindgen]
impl Structure {
    /// Returns Wyckoff assignments as an array.
    #[wasm_bindgen(js_name = wyckoff)]
    pub fn wyckoff_assignments(&self, symprec: f64) -> Result<js_sys::Array, JsValue> {
        let assignments = xtalforge::symmetry::wyckoff_assignments(
            &self.inner,
            SymmetryOptions {
                symprec,
                ..Default::default()
            },
        )
        .map_err(to_js_error)?;
        let array = js_sys::Array::new();
        for assignment in assignments {
            let object = js_sys::Object::new();
            set(&object, "atom", JsValue::from_f64(assignment.atom as f64));
            set(&object, "element", JsValue::from_str(&assignment.element));
            set(&object, "label", JsValue::from_str(&assignment.label));
            set(
                &object,
                "letter",
                JsValue::from_str(&assignment.letter.to_string()),
            );
            set(
                &object,
                "multiplicity",
                JsValue::from_f64(assignment.multiplicity as f64),
            );
            set(
                &object,
                "site_symmetry",
                JsValue::from_str(&assignment.site_symmetry),
            );
            set(
                &object,
                "coordinates",
                JsValue::from_str(&assignment.coordinates),
            );
            array.push(&object.into());
        }
        Ok(array)
    }

    /// Wigner-Seitz Brillouin zone as an object.
    #[wasm_bindgen(js_name = brillouinZone)]
    pub fn brillouin_zone_object(&self) -> Result<JsValue, JsValue> {
        let zone =
            xtalforge::symmetry::brillouin_zone_for_structure(&self.inner).map_err(to_js_error)?;
        let object = js_sys::Object::new();
        let vertices = js_sys::Array::new();
        for vertex in &zone.vertices {
            vertices.push(&array3(*vertex).into());
        }
        set(&object, "vertices", vertices.into());
        let faces = js_sys::Array::new();
        for face in &zone.faces {
            let indices = js_sys::Array::new();
            for index in face {
                indices.push(&JsValue::from_f64(*index as f64));
            }
            faces.push(&indices.into());
        }
        set(&object, "faces", faces.into());
        let edges = js_sys::Array::new();
        for (first, second) in &zone.edges {
            let edge = js_sys::Array::new();
            edge.push(&JsValue::from_f64(*first as f64));
            edge.push(&JsValue::from_f64(*second as f64));
            edges.push(&edge.into());
        }
        set(&object, "edges", edges.into());
        Ok(object.into())
    }

    /// Default tolerance ladder as an array.
    #[wasm_bindgen(js_name = toleranceLadder)]
    pub fn tolerance_ladder_array(&self) -> Result<js_sys::Array, JsValue> {
        let ladder = xtalforge::symmetry::tolerance_ladder(
            &self.inner,
            &xtalforge::symmetry::DEFAULT_LADDER,
        )
        .map_err(to_js_error)?;
        let array = js_sys::Array::new();
        for range in ladder {
            let object = js_sys::Object::new();
            set(&object, "min", JsValue::from_f64(range.min));
            set(&object, "max", JsValue::from_f64(range.max));
            set(
                &object,
                "number",
                JsValue::from_f64(f64::from(range.number)),
            );
            set(
                &object,
                "hall_number",
                JsValue::from_f64(f64::from(range.hall_number)),
            );
            set(&object, "hm_symbol", JsValue::from_str(&range.hm_symbol));
            array.push(&object.into());
        }
        Ok(array)
    }

    /// Per-atom deviations from a space group.
    pub fn diagnose(&self, symbol: &str) -> Result<JsValue, JsValue> {
        let group = xtalforge::symmetry::SpaceGroup::parse(symbol).map_err(to_js_error)?;
        let diagnostics =
            xtalforge::symmetry::diagnose(&self.inner, &group).map_err(to_js_error)?;
        let object = js_sys::Object::new();
        set(
            &object,
            "max_displacement",
            JsValue::from_f64(diagnostics.max_displacement),
        );
        set(
            &object,
            "mean_displacement",
            JsValue::from_f64(diagnostics.mean_displacement),
        );
        let atoms = js_sys::Array::new();
        for atom in diagnostics.atoms {
            let item = js_sys::Object::new();
            set(&item, "atom", JsValue::from_f64(atom.atom as f64));
            set(&item, "element", JsValue::from_str(&atom.element));
            set(&item, "displacement", JsValue::from_f64(atom.displacement));
            atoms.push(&item.into());
        }
        set(&object, "atoms", atoms.into());
        Ok(object.into())
    }

    /// Bravais type and band path of a structure.
    pub fn kpath(&self) -> Result<JsValue, JsValue> {
        let path = xtalforge::symmetry::band_path_for_structure(
            &self.inner,
            SymmetryOptions {
                symprec: 1e-3,
                ..Default::default()
            },
        )
        .map_err(to_js_error)?;
        let vertices = path.vertices(self.inner.lattice()).map_err(to_js_error)?;
        let object = js_sys::Object::new();
        set(&object, "bravais", JsValue::from_str(&path.bravais));
        let special = js_sys::Object::new();
        for (label, point) in &path.special_points {
            set(&special, label, array3(*point).into());
        }
        set(&object, "special_points", special.into());
        let segments = js_sys::Array::new();
        for (start, end) in &path.path {
            let pair = js_sys::Array::new();
            pair.push(&JsValue::from_str(start));
            pair.push(&JsValue::from_str(end));
            segments.push(&pair.into());
        }
        set(&object, "path", segments.into());
        let list = js_sys::Array::new();
        for (label, point, distance) in vertices {
            let item = js_sys::Object::new();
            set(&item, "label", JsValue::from_str(&label));
            set(&item, "cartesian", array3(point).into());
            set(&item, "distance", JsValue::from_f64(distance));
            list.push(&item.into());
        }
        set(&object, "vertices", list.into());
        Ok(object.into())
    }

    /// Returns the asymmetric unit after symmetry reduction.
    pub fn asymmetrize(&self, symprec: f64) -> Result<Structure, JsValue> {
        let reduced = xtalforge::symmetry::asymmetrize(
            &self.inner,
            SymmetryOptions {
                symprec,
                ..Default::default()
            },
        )
        .map_err(to_js_error)?;
        Ok(Structure { inner: reduced })
    }

    /// Returns the standardized conventional cell.
    pub fn standardize(&self, symprec: f64) -> Result<Structure, JsValue> {
        let result = xtalforge::symmetry::standardize(
            &self.inner,
            SymmetryOptions {
                symprec,
                ..Default::default()
            },
        )
        .map_err(to_js_error)?;
        Ok(Structure {
            inner: result.structure,
        })
    }

    /// Returns the primitive cell.
    pub fn primitive(&self, symprec: f64) -> Result<Structure, JsValue> {
        let result = xtalforge::symmetry::primitive_cell(
            &self.inner,
            SymmetryOptions {
                symprec,
                ..Default::default()
            },
        )
        .map_err(to_js_error)?;
        Ok(Structure {
            inner: result.structure,
        })
    }

    /// Returns the Niggli-, Delaunay- or Minkowski-reduced cell.
    #[wasm_bindgen(js_name = reduceStructure)]
    pub fn reduce_structure_object(&self, algorithm: &str) -> Result<Structure, JsValue> {
        let reduction = match algorithm {
            "niggli" => Reduction::Niggli,
            "delaunay" => Reduction::Delaunay,
            "minkowski" => Reduction::Minkowski,
            other => {
                return Err(crate::common::invalid_input(&format!(
                    "unknown reduction {other:?}"
                )));
            }
        };
        let result =
            xtalforge::symmetry::reduce_structure(&self.inner, reduction).map_err(to_js_error)?;
        Ok(Structure {
            inner: result.structure,
        })
    }

    /// Compares two handles with the periodic structure matcher.
    #[wasm_bindgen(js_name = matchStructure)]
    pub fn match_structure(
        &self,
        other: &Structure,
        options_json: &str,
    ) -> Result<String, JsValue> {
        #[derive(Debug, Default, Deserialize)]
        #[serde(default)]
        struct MatcherOptions {
            ltol: f64,
            stol: f64,
            angle_tol: f64,
            allow_supercell: bool,
        }
        let request: MatcherOptions = options(options_json)?;
        let defaults = xtalforge::symmetry::MatcherOptions::default();
        let mut matcher = defaults;
        if request.ltol > 0.0 {
            matcher.ltol = request.ltol;
        }
        if request.stol > 0.0 {
            matcher.stol = request.stol;
        }
        if request.angle_tol > 0.0 {
            matcher.angle_tol = request.angle_tol;
        }
        matcher.allow_supercell = request.allow_supercell;
        let outcome = xtalforge::symmetry::match_structures(&self.inner, &other.inner, &matcher)
            .map_err(to_js_error)?;
        json(&outcome)
    }

    /// Applies strain, gradient, volume or density options to a handle.
    #[wasm_bindgen(js_name = deformStructure)]
    pub fn deform_structure(&self, options_json: &str) -> Result<Structure, JsValue> {
        #[derive(Debug, Default, Deserialize)]
        #[serde(default)]
        struct DeformOptions {
            voigt: Option<[f64; 6]>,
            gradient: Option<[[f64; 3]; 3]>,
            volume: Option<f64>,
            density: Option<f64>,
        }
        let request: DeformOptions = options(options_json)?;
        let mut structure = self.inner.clone();
        if let Some(voigt) = request.voigt {
            let tensor = xtalforge::core::voigt_to_tensor(voigt).map_err(to_js_error)?;
            structure = xtalforge::core::strain(&structure, tensor).map_err(to_js_error)?;
        }
        if let Some(gradient) = request.gradient {
            structure = xtalforge::core::deform(&structure, gradient).map_err(to_js_error)?;
        }
        if let Some(volume) = request.volume {
            structure =
                xtalforge::core::scale_to_volume(&structure, volume).map_err(to_js_error)?;
        }
        if let Some(density) = request.density {
            structure =
                xtalforge::core::scale_to_density(&structure, density).map_err(to_js_error)?;
        }
        Ok(Structure { inner: structure })
    }
}
