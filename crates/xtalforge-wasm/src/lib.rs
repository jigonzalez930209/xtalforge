//! WebAssembly bindings for `xtalforge`.
//!
//! The crate is built as several packages from one source (Task 15.3.1). The
//! `core` feature is the viewer tier: structure reading and conversion,
//! supercells and slabs, scene and mesh buffers, documents and the `Structure`
//! object handle. `symmetry`, `analysis` and `build` each add one exported
//! surface on top of `core`; `full` (the default) adds force fields, MOF, the
//! workspace and the agent surface. `scripts/build-wasm-packages.sh` builds
//! every tier into `pkg/<tier>` and `scripts/check-wasm-size.sh` enforces the
//! per-package budgets.
//!
//! The wasm-bindgen attributes are compiled only for
//! `wasm32-unknown-unknown`; a host build of this crate is intentionally
//! empty so `cargo test --workspace` stays green.

#[cfg(target_arch = "wasm32")]
use wasm_bindgen::prelude::*;

/// Starts the shared Rayon worker pool in the optional threaded package.
///
/// The generated `initThreadPool(n)` JavaScript export comes from
/// `wasm-bindgen-rayon`; it must be awaited after module initialization on a
/// cross-origin-isolated page before calling parallel operations.
#[cfg(all(target_arch = "wasm32", feature = "threaded"))]
pub use wasm_bindgen_rayon::init_thread_pool;

#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod agent_export;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod analysis_export;
#[cfg(target_arch = "wasm32")]
mod common;
#[cfg(all(target_arch = "wasm32", feature = "engines"))]
mod engine_export;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod forcefield;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod lebail_export;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod mof_export;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod mof_platform_export;
#[cfg(target_arch = "wasm32")]
mod phase1;
#[cfg(all(target_arch = "wasm32", feature = "build"))]
mod phase11_build_export;
#[cfg(target_arch = "wasm32")]
mod phase11_export;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod phase19_export;
#[cfg(all(target_arch = "wasm32", feature = "generation"))]
mod phase20_export;
#[cfg(all(target_arch = "wasm32", feature = "ml"))]
mod phase21_export;
#[cfg(target_arch = "wasm32")]
mod phase3;
#[cfg(all(target_arch = "wasm32", feature = "build"))]
mod phase6_export;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod phase9_analysis_export;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod phase9_bvs_export;
#[cfg(target_arch = "wasm32")]
mod phase9_export;
#[cfg(target_arch = "wasm32")]
mod phase9_local_export;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod phase9_mechanics_export;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod phase9_multicomponent_export;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod powder_export;
#[cfg(target_arch = "wasm32")]
mod remote_export;
#[cfg(target_arch = "wasm32")]
mod scene_export;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod structure_features;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod structure_forcefield;
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
mod structure_inspect;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
mod structure_mof;
#[cfg(target_arch = "wasm32")]
mod structure_object;
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
mod structure_symmetry;
#[cfg(all(target_arch = "wasm32", any(feature = "symmetry", feature = "build")))]
mod structure_text;
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
mod symmetry;
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
mod symmetry_analysis;
#[cfg(target_arch = "wasm32")]
mod typed_export;
#[cfg(all(target_arch = "wasm32", feature = "workflow"))]
mod workflow_export;

#[cfg(target_arch = "wasm32")]
use common::{array3, array6, set, to_js_error};

#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use agent_export::{AgentSession, agent_capabilities, agent_run, agent_verbs};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use analysis_export::{net_invariants_info, porosity_info, zeo_parse_info};
#[cfg(all(target_arch = "wasm32", feature = "engines"))]
pub use engine_export::{
    engine_bands_info, engine_dos_info, engine_failures_info, engine_input_set_info,
    engine_parse_info, engine_presets_info, engine_script_info,
};
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use forcefield::{
    ff_charges_info, ff_energy, ff_ir_info, ff_optimize_info, ff_optimize_text, ff_prepare_info,
    ff_selection_rules_info, ff_thermo_info, ff_types_info, ff_vibrations_info,
};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use lebail_export::powder_lebail_info;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use mof_export::{build_mof_info, mof_blocks_info, mof_topologies_info};
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use mof_platform_export::{
    mof_charge_balance, mof_check, mof_deconstruct, mof_defects, mof_descriptors, mof_disorder,
    mof_energy_grid, mof_forcefield, mof_functionalize, mof_gcmc, mof_guests, mof_interpenetrate,
    mof_mixed, mof_mofid, mof_open_metal_sites, mof_pores, mof_raspa, mof_solvent_remove,
    mof_stack_layers, mof_widom,
};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use phase1::pxrd_info;
#[cfg(target_arch = "wasm32")]
pub use phase1::{
    bonds, convert_structure, groups, mesh_stl, neighbors, read_cif, read_structure, rings,
    scene_summary, slab_info, slab_text, supercell_info, supercell_text,
};
#[cfg(all(target_arch = "wasm32", feature = "build"))]
pub use phase1::{build_c60_info, build_graphene_info, build_nanotube_info};
#[cfg(target_arch = "wasm32")]
pub use phase3::{WasmDocument, param_schema, project_info, project_pack};
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use phase3::{workspace_archive, workspace_read_archive};
#[cfg(all(target_arch = "wasm32", feature = "build"))]
pub use phase6_export::{
    build_c20_info, build_carbon_recipe_info, hydrogens_info, polymer_info, ribbon_info,
    schwarzite_info, twist_info, ztc_info,
};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use phase9_analysis_export::{
    adsorption_sites, interstitials, lattice_matches, orderings, place_molecule, slab_terminations,
    special_quasirandom, stack_slabs, substitutions, unique_miller_indices, vacancies, wulff,
};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use phase9_bvs_export::{bond_valence_sums, oxidation_states};
#[cfg(target_arch = "wasm32")]
pub use phase9_export::{
    deform, edit_structure, kabsch_alignment, optimal_supercell, periodic_rmsd, rattle,
};
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
pub use phase9_export::{group_structures, interpolate, match_structures};
#[cfg(target_arch = "wasm32")]
pub use phase9_local_export::{
    coordination, fingerprint_similarity, radial_distribution, radical_voronoi,
    structure_fingerprint, voronoi,
};
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use phase9_mechanics_export::{convex_hull, elastic_tensor, eos_fit};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use phase9_multicomponent_export::multicomponent_sqs;
#[cfg(all(target_arch = "wasm32", feature = "build"))]
pub use phase11_build_export::{
    fragment_info, fragment_library_info, molecule_from_smiles, place_guest_info, sketch_roundtrip,
    substitute_info,
};
#[cfg(target_arch = "wasm32")]
pub use phase11_export::{deprecation_warning, error_category, read};
#[cfg(all(target_arch = "wasm32", feature = "engines"))]
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use phase19_export::{
    derivative_structures_info, disorder_groups_info, electron_diffraction_info,
    magnetic_orderings_info, magnetic_powder_info, neutron_powder_info, raman_powder_average_info,
};
#[cfg(all(target_arch = "wasm32", feature = "generation"))]
pub use phase20_export::{
    build_prototype_info, evolutionary_search_info, functionalize_sweep_info,
    generate_crystal_info, generate_layer_crystal_info, generate_molecule_crystal_info,
    generate_rod_crystal_info, identify_prototype_info, layer_groups_info, mof_dataset_info,
    prototype_library_info, random_search_info, search_workflow_info, substitution_candidates_info,
};
#[cfg(all(target_arch = "wasm32", feature = "ml"))]
pub use phase21_export::{
    acsf_descriptor_info, crystal_graph_info, mbtr_descriptor_info, ml_active_workflow_info,
    ml_import_info, ml_parquet_read_info, ml_parquet_write_info, ml_predict_info, ml_select_info,
    ml_split_info, mof_ml_features_info, onnx_energy_info, onnx_predict_info, soap_descriptor_info,
};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use powder_export::{
    powder_automatic_info, powder_cells_info, powder_index_agreement_info, powder_index_info,
    powder_pawley_info, powder_pawley_width_info, powder_refine_info, rietx_inventory_info,
};
#[cfg(target_arch = "wasm32")]
pub use remote_export::{fetch_cod, fetch_data_bundle, fetch_optimade};
#[cfg(target_arch = "wasm32")]
pub use scene_export::{mesh_gltf, mesh_obj, scene_data};
#[cfg(target_arch = "wasm32")]
pub use structure_object::Structure;
#[cfg(all(target_arch = "wasm32", feature = "full"))]
pub use structure_text::build_mof_text;
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
pub use structure_text::{
    asymmetrize_text, change_setting_text, lower_to_subgroup_text, primitive_text, reduce_text,
    set_space_group_text, standardize_text, to_p1_text,
};
#[cfg(all(target_arch = "wasm32", feature = "build"))]
pub use structure_text::{
    build_c20_text, build_c60_text, build_carbon_text, build_graphene_text, build_nanotube_text,
    build_polymer_text, build_ribbon_text, build_schwarzite_text, build_twist_text, build_ztc_text,
    hydrogens_text,
};
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
pub use symmetry::{
    angle, asymmetrize_info, detect_symmetry, distance, lower_to_subgroup_info,
    set_space_group_info, subgroups_info, to_p1_info, torsion,
};
#[cfg(all(target_arch = "wasm32", feature = "symmetry"))]
pub use symmetry_analysis::{
    brillouin_zone, change_setting_info, diagnose_info, kpath_info, layer_group_info,
    magnetic_group_info, pointgroup_info, primitive_info, reduce_info, spacegroup_info,
    standardize_info, tolerance_ladder_info, wyckoff_info,
};
#[cfg(all(target_arch = "wasm32", feature = "analysis"))]
pub use typed_export::pxrd_buffers;
#[cfg(target_arch = "wasm32")]
pub use typed_export::{mesh_buffers, scene_buffers};
#[cfg(all(target_arch = "wasm32", feature = "workflow"))]
pub use workflow_export::run_workflow_memory;

/// Installs the panic hook in debug builds only.
#[cfg(all(target_arch = "wasm32", debug_assertions))]
#[wasm_bindgen(start)]
pub fn install_panic_hook() {
    console_error_panic_hook::set_once();
}

/// Version of the workspace.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn version() -> String {
    xtalforge::core::version().to_owned()
}

/// Volume of a cell in cubic Angstrom.
///
/// # Errors
///
/// Returns a JavaScript `Error` whose `code` property is the stable error
/// code from the Rust core.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn cell_volume(
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
) -> Result<f64, JsValue> {
    xtalforge::core::cell_volume(a, b, c, alpha, beta, gamma).map_err(to_js_error)
}

/// Unit-cell information from the six parameters.
///
/// # Errors
///
/// Returns a JavaScript `Error` with a stable `code` property for an invalid
/// cell.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn lattice_info(
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
) -> Result<JsValue, JsValue> {
    let lattice =
        xtalforge::core::lattice_info(a, b, c, alpha, beta, gamma).map_err(to_js_error)?;
    let object = js_sys::Object::new();
    set(&object, "parameters", array6(lattice.parameters()).into());
    set(&object, "volume", JsValue::from_f64(lattice.volume()));
    let matrix = js_sys::Array::new();
    for row in lattice.matrix() {
        matrix.push(&array3(row).into());
    }
    set(&object, "matrix", matrix.into());
    set(
        &object,
        "right_handed",
        JsValue::from_bool(lattice.is_right_handed()),
    );
    Ok(object.into())
}

/// Minimum-image fractional vector and distance.
///
/// # Errors
///
/// Returns a JavaScript `Error` with a stable `code` property for an invalid
/// cell or a delta that is not three numbers.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn lattice_minimum_image(
    a: f64,
    b: f64,
    c: f64,
    alpha: f64,
    beta: f64,
    gamma: f64,
    delta: Vec<f64>,
) -> Result<JsValue, JsValue> {
    let [dx, dy, dz] = delta.as_slice() else {
        return Err(crate::common::invalid_input(
            "delta must contain three fractional coordinates",
        ));
    };
    let (vector, distance) =
        xtalforge::core::lattice_minimum_image(a, b, c, alpha, beta, gamma, [*dx, *dy, *dz])
            .map_err(to_js_error)?;
    let object = js_sys::Object::new();
    set(&object, "delta", array3(vector).into());
    set(&object, "distance", JsValue::from_f64(distance));
    Ok(object.into())
}

/// Soft and hard bounds for a profile and budget.
///
/// # Errors
///
/// Returns a JavaScript `Error` for an unknown budget.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn limits_bounds(profile: &str, budget: &str) -> Result<js_sys::Array, JsValue> {
    let (soft, hard) = xtalforge::core::limits_bounds(profile, budget).map_err(to_js_error)?;
    let array = js_sys::Array::new();
    array.push(&JsValue::from_f64(soft as f64));
    array.push(&hard.map_or(JsValue::NULL, |value| JsValue::from_f64(value as f64)));
    Ok(array)
}

/// Generic limit check for a profile, budget and estimate.
///
/// # Errors
///
/// Returns a JavaScript `Error` for an unknown budget.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn limits_check(profile: &str, budget: &str, estimate: f64) -> Result<JsValue, JsValue> {
    let estimate = if estimate.is_finite() && estimate > 0.0 {
        estimate.round() as u64
    } else {
        0
    };
    let verdict = xtalforge::core::limits_check(profile, budget, estimate).map_err(to_js_error)?;
    let object = js_sys::Object::new();
    set(&object, "level", JsValue::from_str(verdict.level.name()));
    set(
        &object,
        "estimate",
        JsValue::from_f64(verdict.estimate as f64),
    );
    set(&object, "sentence", JsValue::from_str(&verdict.sentence));
    set(&object, "refused", JsValue::from_bool(verdict.refused()));
    set(&object, "warned", JsValue::from_bool(verdict.warned()));
    Ok(object.into())
}

/// Summary of a structure JSON document.
///
/// # Errors
///
/// Returns a JavaScript `Error` with a stable `code` property for invalid
/// input.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn structure_info(text: &str) -> Result<JsValue, JsValue> {
    let summary = xtalforge::core::structure_info(text).map_err(to_js_error)?;
    let structure = json_structure(text).map_err(to_js_error)?;
    let object = js_sys::Object::new();
    set(&object, "name", JsValue::from_str(&summary.name));
    set(&object, "formula", JsValue::from_str(&summary.formula));
    set(&object, "hall", JsValue::from_str(&summary.hall));
    set(
        &object,
        "n_sites",
        JsValue::from_f64(summary.n_sites as f64),
    );
    set(
        &object,
        "n_atoms",
        JsValue::from_f64(structure.p1().map_err(to_js_error)?.n_atoms() as f64),
    );
    set(&object, "volume", JsValue::from_f64(summary.volume));
    set(&object, "density", JsValue::from_f64(summary.density));
    set(
        &object,
        "total_charge",
        JsValue::from_f64(summary.total_charge),
    );
    set(&object, "is_p1", JsValue::from_bool(summary.is_p1));
    Ok(object.into())
}

/// Parses the bare or versioned structure JSON that `structure_info` accepts.
#[cfg(target_arch = "wasm32")]
fn json_structure(text: &str) -> Result<xtalforge::core::Structure, xtalforge::core::Error> {
    if text.contains("\"schema_version\"") {
        Ok(xtalforge::core::StructureDocument::from_json(text)?.structure)
    } else {
        serde_json::from_str(text).map_err(|error| {
            xtalforge::core::Error::InvalidInput(format!("invalid structure JSON: {error}"))
        })
    }
}

/// Reference data for an element by symbol or atomic number.
///
/// # Errors
///
/// Returns a JavaScript `Error` with a stable `code` property when the input
/// is not a known element.
#[cfg(target_arch = "wasm32")]
#[wasm_bindgen]
pub fn element_info(input: &str) -> Result<JsValue, JsValue> {
    let element = xtalforge::core::element_info(input).map_err(to_js_error)?;
    let object = js_sys::Object::new();
    set(&object, "z", JsValue::from_f64(f64::from(element.z)));
    set(&object, "symbol", JsValue::from_str(&element.symbol));
    set(&object, "name", JsValue::from_str(&element.name));
    set(&object, "mass", JsValue::from_f64(element.mass));
    set(
        &object,
        "covalent_radius",
        JsValue::from_f64(element.covalent_radius),
    );
    set(&object, "vdw_radius", JsValue::from_f64(element.vdw_radius));
    let color = js_sys::Array::new();
    for channel in element.color {
        color.push(&JsValue::from_f64(f64::from(channel)));
    }
    set(&object, "color", color.into());
    set(&object, "is_metal", JsValue::from_bool(element.is_metal));
    set(
        &object,
        "valence",
        element
            .valence
            .map_or(JsValue::NULL, |value| JsValue::from_f64(f64::from(value))),
    );
    set(
        &object,
        "electronegativity",
        element
            .electronegativity
            .map_or(JsValue::NULL, JsValue::from_f64),
    );
    set(
        &object,
        "pyykko_single",
        element
            .pyykko_single
            .map_or(JsValue::NULL, JsValue::from_f64),
    );
    set(
        &object,
        "pyykko_double",
        element
            .pyykko_double
            .map_or(JsValue::NULL, JsValue::from_f64),
    );
    set(
        &object,
        "pyykko_aromatic",
        element
            .pyykko_aromatic
            .map_or(JsValue::NULL, JsValue::from_f64),
    );
    Ok(object.into())
}
