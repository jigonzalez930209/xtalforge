//! Object-handle inspection, measurement, scene and analysis methods (Task 23.3.5).
//!
//! Every method works on the parsed Rust structure carried by `Structure`, so
//! the playground can call inspection and scene operations repeatedly without
//! tokenizing the CIF again. Results are the same plain JavaScript objects as
//! the text exports.

use wasm_bindgen::prelude::*;

use crate::common::{array_i32, array_usize, array3, set, to_js_error};
use crate::structure_object::Structure;

pub(crate) fn style(name: &str) -> Result<xtalforge::view::DrawStyle, JsValue> {
    match name {
        "ball-stick" | "ball_stick" => Ok(xtalforge::view::DrawStyle::BallStick),
        "space-fill" | "space_fill" => Ok(xtalforge::view::DrawStyle::SpaceFill),
        "wireframe" => Ok(xtalforge::view::DrawStyle::Wireframe),
        "sticks" => Ok(xtalforge::view::DrawStyle::Sticks),
        other => Err(crate::common::invalid_input(&format!(
            "unknown draw style {other:?}"
        ))),
    }
}

pub(crate) fn radiation(name: &str) -> Result<xtalforge::analysis::Radiation, JsValue> {
    use xtalforge::analysis::Radiation;
    Ok(match name {
        "cu-ka" | "cuka" => Radiation::CuKa,
        "cu-ka1" | "cuka1" => Radiation::CuKa1,
        "mo-ka" | "moka" => Radiation::MoKa,
        "co-ka" | "coka" => Radiation::CoKa,
        "fe-ka" | "feka" => Radiation::FeKa,
        "cr-ka" | "crka" => Radiation::CrKa,
        "ag-ka" | "agka" => Radiation::AgKa,
        other => {
            return Err(crate::common::invalid_input(&format!(
                "unknown radiation {other:?}"
            )));
        }
    })
}

pub(crate) fn reflection_array(result: &xtalforge::analysis::Pattern) -> js_sys::Array {
    let reflections = js_sys::Array::new();
    for reflection in &result.reflections {
        let item = js_sys::Object::new();
        set(&item, "hkl", array_i32(reflection.hkl).into());
        set(&item, "d", JsValue::from_f64(reflection.d));
        set(&item, "two_theta", JsValue::from_f64(reflection.two_theta));
        set(
            &item,
            "multiplicity",
            JsValue::from_f64(reflection.multiplicity as f64),
        );
        set(&item, "intensity", JsValue::from_f64(reflection.intensity));
        reflections.push(&item.into());
    }
    reflections
}

pub(crate) fn point_array(result: &xtalforge::analysis::Pattern) -> js_sys::Array {
    let points = js_sys::Array::new();
    for point in &result.points {
        let pair = js_sys::Array::new();
        pair.push(&JsValue::from_f64(point.two_theta));
        pair.push(&JsValue::from_f64(point.intensity));
        points.push(&pair.into());
    }
    points
}

#[wasm_bindgen]
impl Structure {
    /// Perceived bonds as an array of objects.
    pub fn bonds(&self) -> Result<js_sys::Array, JsValue> {
        let graph = self.inner.bond_graph().map_err(to_js_error)?;
        let array = js_sys::Array::new();
        for bond in &graph.bonds {
            let object = js_sys::Object::new();
            set(&object, "i", JsValue::from_f64(bond.i as f64));
            set(&object, "j", JsValue::from_f64(bond.j as f64));
            set(&object, "image", array_i32(bond.image).into());
            set(&object, "distance", JsValue::from_f64(bond.distance));
            set(&object, "order", JsValue::from_f64(bond.order));
            set(&object, "explicit", JsValue::from_bool(bond.explicit));
            array.push(&object.into());
        }
        Ok(array)
    }

    /// Chordless rings up to `max_size` atoms.
    pub fn rings(&self, max_size: u32) -> Result<js_sys::Array, JsValue> {
        let found = xtalforge::core::rings(&self.inner, max_size as usize).map_err(to_js_error)?;
        let array = js_sys::Array::new();
        for ring in found {
            let object = js_sys::Object::new();
            set(&object, "size", JsValue::from_f64(ring.size() as f64));
            set(&object, "atoms", array_usize(&ring.atoms).into());
            array.push(&object.into());
        }
        Ok(array)
    }

    /// Functional groups as an array of `{kind, atoms}`.
    pub fn groups(&self) -> Result<js_sys::Array, JsValue> {
        let found = xtalforge::core::find_groups(&self.inner).map_err(to_js_error)?;
        let array = js_sys::Array::new();
        for group in found {
            let object = js_sys::Object::new();
            set(&object, "kind", JsValue::from_str(group.kind.name()));
            set(&object, "atoms", array_usize(&group.atoms).into());
            array.push(&object.into());
        }
        Ok(array)
    }

    /// Periodic neighbours inside `cutoff` Angstrom.
    pub fn neighbors(&self, cutoff: f64) -> Result<js_sys::Array, JsValue> {
        let found = xtalforge::core::neighbors(&self.inner, cutoff).map_err(to_js_error)?;
        let array = js_sys::Array::new();
        for neighbor in found {
            let object = js_sys::Object::new();
            set(&object, "i", JsValue::from_f64(neighbor.i as f64));
            set(&object, "j", JsValue::from_f64(neighbor.j as f64));
            set(&object, "image", array_i32(neighbor.image).into());
            set(&object, "distance", JsValue::from_f64(neighbor.distance));
            array.push(&object.into());
        }
        Ok(array)
    }

    /// Minimum-image distance between two P1 atoms.
    pub fn distance(&self, i: u32, j: u32) -> Result<f64, JsValue> {
        xtalforge::core::distance(&self.inner, i as usize, j as usize).map_err(to_js_error)
    }

    /// Minimum-image angle `i-j-k` in degrees.
    pub fn angle(&self, i: u32, j: u32, k: u32) -> Result<f64, JsValue> {
        xtalforge::core::angle(&self.inner, i as usize, j as usize, k as usize).map_err(to_js_error)
    }

    /// Minimum-image torsion `i-j-k-l` in degrees.
    pub fn torsion(&self, i: u32, j: u32, k: u32, l: u32) -> Result<f64, JsValue> {
        xtalforge::core::torsion(&self.inner, i as usize, j as usize, k as usize, l as usize)
            .map_err(to_js_error)
    }
}

#[wasm_bindgen]
impl Structure {
    /// Distance-grid porosity report.
    pub fn porosity(&self, spacing: f64, probe: f64) -> Result<JsValue, JsValue> {
        let radii = xtalforge::analysis::default_radii(&self.inner).map_err(to_js_error)?;
        let grid = xtalforge::analysis::distance_grid(&self.inner, &radii, spacing)
            .map_err(to_js_error)?;
        let report = xtalforge::analysis::PorosityOptions {
            probe_radius: probe,
            spacing,
        }
        .report_grid(&self.inner, &grid)
        .map_err(to_js_error)?;
        let object = js_sys::Object::new();
        set(
            &object,
            "cell_volume",
            JsValue::from_f64(grid.cell_volume()),
        );
        set(
            &object,
            "accessible_volume",
            JsValue::from_f64(grid.accessible_volume(probe).map_err(to_js_error)?),
        );
        set(
            &object,
            "pore_volume",
            JsValue::from_f64(grid.pore_volume()),
        );
        set(
            &object,
            "surface_area",
            JsValue::from_f64(grid.surface_area()),
        );
        set(
            &object,
            "largest_included_diameter",
            JsValue::from_f64(grid.largest_included_diameter()),
        );
        set(
            &object,
            "probe_occupiable_volume",
            JsValue::from_f64(report.probe_occupiable_volume),
        );
        set(
            &object,
            "pov_per_mass",
            JsValue::from_f64(report.pov_per_mass),
        );
        set(
            &object,
            "accessible_surface_area",
            JsValue::from_f64(report.surface_area),
        );
        set(
            &object,
            "asa_per_mass",
            JsValue::from_f64(report.asa_per_mass),
        );
        let directions = js_sys::Array::new();
        for value in report.percolating_directions {
            directions.push(&JsValue::from_bool(value));
        }
        set(&object, "percolating_directions", directions.into());
        set(
            &object,
            "pore_limiting_diameter",
            JsValue::from_f64(report.pore_limiting_diameter),
        );
        set(
            &object,
            "pore_limiting_diameter_voxel",
            JsValue::from_f64(report.pore_limiting_diameter_voxel),
        );
        set(&object, "di", JsValue::from_f64(report.di));
        set(&object, "df", JsValue::from_f64(report.df));
        set(&object, "dif", JsValue::from_f64(report.dif));
        set(
            &object,
            "mc_accessible_surface_area",
            JsValue::from_f64(report.mc_accessible_surface_area),
        );
        set(
            &object,
            "mc_asa_per_mass",
            JsValue::from_f64(report.mc_asa_per_mass),
        );
        set(
            &object,
            "mc_accessible_volume",
            JsValue::from_f64(report.mc_accessible_volume),
        );
        set(
            &object,
            "mc_probe_occupiable_volume",
            JsValue::from_f64(report.mc_probe_occupiable_volume),
        );
        set(
            &object,
            "mc_pov_per_mass",
            JsValue::from_f64(report.mc_pov_per_mass),
        );
        set(
            &object,
            "zeo_channel_dimension",
            JsValue::from_f64(report.zeo_channel_dimension as f64),
        );
        Ok(object.into())
    }

    /// Calculates a PXRD pattern with an explicit radiation and range.
    #[wasm_bindgen(js_name = pxrdPattern)]
    pub fn pxrd_pattern(
        &self,
        radiation_name: &str,
        max_two_theta: f64,
        step: f64,
    ) -> Result<JsValue, JsValue> {
        let pattern = xtalforge::analysis::calculate_pxrd(
            &self.inner,
            &xtalforge::analysis::PxrdOptions {
                radiation: radiation(radiation_name)?,
                two_theta_range: [5.0, max_two_theta],
                step,
                ..Default::default()
            },
        )
        .map_err(to_js_error)?;
        let object = js_sys::Object::new();
        set(&object, "reflections", reflection_array(&pattern).into());
        set(&object, "points", point_array(&pattern).into());
        Ok(object.into())
    }

    /// Full scene geometry for a draw style and atom scale.
    #[wasm_bindgen(js_name = sceneData)]
    pub fn scene_data_object(&self, style_name: &str, scale: f64) -> Result<JsValue, JsValue> {
        let settings = xtalforge::view::ViewSettings {
            style: style(style_name)?,
            atom_scale: scale,
            ..Default::default()
        };
        let scene = xtalforge::view::build_scene(&self.inner, &settings).map_err(to_js_error)?;
        let atoms = js_sys::Array::new();
        for atom in &scene.atoms {
            let object = js_sys::Object::new();
            set(&object, "element", JsValue::from_str(&atom.element));
            set(&object, "position", array3(atom.position).into());
            set(&object, "radius", JsValue::from_f64(atom.radius));
            let color = js_sys::Array::new();
            for channel in atom.color {
                color.push(&JsValue::from_f64(f64::from(channel)));
            }
            set(&object, "color", color.into());
            set(&object, "index", JsValue::from_f64(atom.index as f64));
            set(&object, "hidden", JsValue::from_bool(atom.hidden));
            atoms.push(&object.into());
        }
        let bonds = js_sys::Array::new();
        for bond in &scene.bonds {
            let object = js_sys::Object::new();
            set(&object, "i", JsValue::from_f64(bond.i as f64));
            set(&object, "j", JsValue::from_f64(bond.j as f64));
            set(&object, "start", array3(bond.start).into());
            set(&object, "end", array3(bond.end).into());
            set(&object, "radius", JsValue::from_f64(bond.radius));
            let color = js_sys::Array::new();
            for channel in bond.color {
                color.push(&JsValue::from_f64(f64::from(channel)));
            }
            set(&object, "color", color.into());
            set(&object, "order", JsValue::from_f64(bond.order));
            bonds.push(&object.into());
        }
        let cell_edges = js_sys::Array::new();
        for (start, end) in &scene.cell_edges {
            let pair = js_sys::Array::new();
            pair.push(&array3(*start).into());
            pair.push(&array3(*end).into());
            cell_edges.push(&pair.into());
        }
        let used = scene.settings;
        let style_name = match used.style {
            xtalforge::view::DrawStyle::BallStick => "ball-stick",
            xtalforge::view::DrawStyle::SpaceFill => "space-fill",
            xtalforge::view::DrawStyle::Wireframe => "wireframe",
            xtalforge::view::DrawStyle::Sticks => "sticks",
        };
        let settings = js_sys::Object::new();
        set(&settings, "style", JsValue::from_str(style_name));
        set(&settings, "atom_scale", JsValue::from_f64(used.atom_scale));
        set(
            &settings,
            "bond_radius",
            JsValue::from_f64(used.bond_radius),
        );
        set(&settings, "show_cell", JsValue::from_bool(used.show_cell));
        set(&settings, "show_axes", JsValue::from_bool(used.show_axes));
        let background = js_sys::Array::new();
        for channel in used.background {
            background.push(&JsValue::from_f64(f64::from(channel)));
        }
        set(&settings, "background", background.into());
        let object = js_sys::Object::new();
        set(&object, "atoms", atoms.into());
        set(&object, "bonds", bonds.into());
        set(&object, "cell_edges", cell_edges.into());
        set(&object, "settings", settings.into());
        Ok(object.into())
    }

    /// Writes the structure in `cif`, `poscar`, `xyz` or another writer format.
    #[wasm_bindgen(js_name = writeFormat)]
    pub fn write_format(&self, format: &str) -> Result<String, JsValue> {
        xtalforge::io::write_structure(&self.inner, format).map_err(to_js_error)
    }

    /// Builds the printable ASCII STL mesh.
    #[wasm_bindgen(js_name = meshStl)]
    pub fn mesh_stl_object(&self, style_name: &str, scale: f64) -> Result<String, JsValue> {
        let settings = xtalforge::view::ViewSettings {
            style: style(style_name)?,
            atom_scale: scale,
            ..Default::default()
        };
        let scene = xtalforge::view::build_scene(&self.inner, &settings).map_err(to_js_error)?;
        Ok(xtalforge::view::write_stl(
            &xtalforge::view::build_mesh(&scene),
            self.inner.name(),
        ))
    }
}
