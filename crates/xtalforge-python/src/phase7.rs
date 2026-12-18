//! Powder refinement bindings (Tasks 7.1-7.11).

use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use xtalforge::analysis::{
    AutomaticOptions, IndexingOptions, PeakOptions, RefineOptions, RietveldOptions,
    extinction_symbol, find_peaks, free_cell_parameters, index_pattern, indexing_agreement,
    pawley_refine_with_control, refine_phase_with_control, rietx_inventory,
    run_automatic_with_control,
};

use crate::structures::load_structure;

fn pattern(text: &str) -> PyResult<Vec<xtalforge::io::PatternPoint>> {
    xtalforge::io::read_xy(text).map_err(crate::map_error)
}

/// Runs the automatic peak/index/Le Bail/Rietveld pipeline.
///
/// ``progress`` is an optional callback, ``tqdm`` bar/updater or ``True`` (a
/// ``tqdm`` bar is created when ``tqdm`` is installed). ``KeyboardInterrupt``
/// cancels the run and is re-raised.
#[pyfunction]
#[pyo3(signature = (text, pattern_text, format_hint = None, progress = None))]
pub(crate) fn powder_automatic<'py>(
    py: Python<'py>,
    text: &str,
    pattern_text: &str,
    format_hint: Option<&str>,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let structure = load_structure(text, format_hint)?;
    let observed = pattern(pattern_text)?;
    let sink = crate::progress::progress_sink(py, progress, "powder_automatic")?;
    let control = crate::progress::analysis_control(&sink);
    let result = py.detach(move || {
        run_automatic_with_control(
            &structure,
            &observed,
            &AutomaticOptions::default(),
            &control,
        )
    });
    crate::progress::take_error(&sink, py)?;
    let result = result.map_err(crate::map_error)?;
    let dict = PyDict::new(py);
    dict.set_item("peaks", result.peaks.len())?;
    dict.set_item("steps", result.steps)?;
    dict.set_item("index", result.index.as_ref().map(|index| index.cell.a))?;
    dict.set_item(
        "system",
        result.index.as_ref().map(|index| index.system.name()),
    )?;
    dict.set_item(
        "pawley_rwp",
        result.pawley.as_ref().map(|pawley| pawley.rwp),
    )?;
    // `index` is only the quick cubic-index edge; `best_cell` is the
    // Pawley-refined cell of the leading candidate (as in WASM).
    let best_cell = result
        .pawley
        .as_ref()
        .map(|pawley| pawley.cell.to_vec())
        .or_else(|| {
            result.leading_cells.first().map(|row| {
                let cell = &row.index.cell;
                vec![cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma]
            })
        });
    dict.set_item("best_cell", best_cell)?;
    let leading = PyList::empty(py);
    for row in &result.leading_cells {
        let item = PyDict::new(py);
        item.set_item("system", row.index.system.name())?;
        item.set_item("cell_rank", row.cell_rank)?;
        item.set_item("class_rank", row.class_rank)?;
        item.set_item("class_symbol", &row.class_symbol)?;
        item.set_item("delta_bic", row.delta_bic)?;
        item.set_item("a", row.index.cell.a)?;
        item.set_item("b", row.index.cell.b)?;
        item.set_item("c", row.index.cell.c)?;
        item.set_item("alpha", row.index.cell.alpha)?;
        item.set_item("beta", row.index.cell.beta)?;
        item.set_item("gamma", row.index.cell.gamma)?;
        item.set_item("m20", row.index.m20)?;
        item.set_item("f_n", row.index.f_n)?;
        item.set_item("coverage", row.index.coverage)?;
        item.set_item("pawley_rwp", row.pawley_rwp)?;
        item.set_item(
            "pawley_cell_esds",
            row.pawley_cell_esds.map(|esds| esds.to_vec()),
        )?;
        let groups = PyList::empty(py);
        for group in &row.space_groups {
            let entry = PyDict::new(py);
            entry.set_item("number", group.number)?;
            entry.set_item("symbol", &group.symbol)?;
            entry.set_item("centering", group.centering.to_string())?;
            entry.set_item("point_group", &group.point_group)?;
            entry.set_item("order", group.order)?;
            entry.set_item("unexplained_peaks", group.unexplained_peaks)?;
            groups.append(entry)?;
        }
        item.set_item("space_groups", groups)?;
        leading.append(item)?;
    }
    dict.set_item("leading_cells", leading)?;
    dict.set_item("lebail", result.lebail.map(|lebail| lebail.r_factor))?;
    dict.set_item("rwp", result.phase.map(|phase| phase.rwp))?;
    Ok(dict)
}

/// Refines a phase with the McCusker stages.
///
/// Returns `rwp`, `converged`, `iterations`, `stages`, `parameters` and
/// `parameter_esds`; the stage order is background/scale, zero/cell, width,
/// then structure.
#[pyfunction]
#[allow(clippy::too_many_arguments)] // one keyword per documented stage switch
#[pyo3(signature = (text, pattern_text, refine_positions = true, refine_adps = false, refine_occupancies = false, refine_zero = false, refine_cell = false, refine_width = false, refine_texture = false, texture_axis = (0.0, 0.0, 1.0), doublet = false, format_hint = None, progress = None))]
pub(crate) fn powder_refine<'py>(
    py: Python<'py>,
    text: &str,
    pattern_text: &str,
    refine_positions: bool,
    refine_adps: bool,
    refine_occupancies: bool,
    refine_zero: bool,
    refine_cell: bool,
    refine_width: bool,
    refine_texture: bool,
    texture_axis: (f64, f64, f64),
    doublet: bool,
    format_hint: Option<&str>,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let structure = load_structure(text, format_hint)?;
    let observed = pattern(pattern_text)?;
    let refine_options = RefineOptions {
        refine_positions,
        refine_adps,
        refine_occupancies,
        refine_zero,
        refine_cell,
        refine_width,
        refine_texture,
        texture_axis: [texture_axis.0, texture_axis.1, texture_axis.2],
        doublet,
        ..RefineOptions::default()
    };
    let sink = crate::progress::progress_sink(py, progress, "powder_refine")?;
    let control = crate::progress::analysis_control(&sink);
    let result = py.detach(move || {
        refine_phase_with_control(
            &structure,
            &observed,
            &RietveldOptions::default(),
            &refine_options,
            &control,
        )
    });
    crate::progress::take_error(&sink, py)?;
    let result = result.map_err(crate::map_error)?;
    let dict = PyDict::new(py);
    dict.set_item("rwp", result.rwp)?;
    dict.set_item("converged", result.converged)?;
    dict.set_item("iterations", result.iterations)?;
    dict.set_item("stages", result.stages)?;
    dict.set_item("parameters", result.parameters)?;
    dict.set_item("parameter_esds", result.parameter_esds)?;
    Ok(dict)
}

/// Returns the free cell parameters and the extinction symbol.
#[pyfunction]
pub(crate) fn powder_cells<'py>(py: Python<'py>, number: u32) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item(
        "free_parameters",
        free_cell_parameters(number).map_err(crate::map_error)?,
    )?;
    dict.set_item(
        "extinction",
        extinction_symbol(number).map_err(crate::map_error)?,
    )?;
    Ok(dict)
}

/// Returns the rietx bridge inventory.
#[pyfunction]
pub(crate) fn rietx<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
    let bridge = rietx_inventory();
    let dict = PyDict::new(py);
    dict.set_item("name", bridge.name)?;
    dict.set_item("capabilities", bridge.capabilities)?;
    dict.set_item("license", bridge.license)?;
    dict.set_item("source", bridge.source)?;
    Ok(dict)
}

/// Returns the RCSR names (kept here for the powder page's cross-links).
#[pyfunction]
pub(crate) fn powder_supported_groups<'py>(py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
    let list = PyList::empty(py);
    for number in [1u32, 2, 3, 4, 14, 15, 16, 75, 143, 168, 195, 225] {
        list.append(number)?;
    }
    Ok(list)
}

/// Finds peaks and indexes the metric families of a measured pattern.
///
/// Returns ``peaks`` and the ranked ``candidates`` with the M20 and F_N
/// figures of merit.
#[pyfunction]
#[pyo3(signature = (pattern_text, wavelength = 1.54184, max_index = 3, tolerance = 0.05, background = false, refine = false))]
pub(crate) fn powder_index<'py>(
    py: Python<'py>,
    pattern_text: &str,
    wavelength: f64,
    max_index: i32,
    tolerance: f64,
    background: bool,
    refine: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let observed = pattern(pattern_text)?;
    let peaks = find_peaks(
        &observed,
        &PeakOptions {
            background,
            refine,
            ..PeakOptions::default()
        },
    )
    .map_err(crate::map_error)?;
    let result = index_pattern(
        &peaks,
        wavelength,
        &IndexingOptions {
            max_index,
            tolerance,
            ..IndexingOptions::default()
        },
    )
    .map_err(crate::map_error)?;
    let dict = PyDict::new(py);
    let peak_list = PyList::empty(py);
    for peak in &peaks {
        let item = PyDict::new(py);
        item.set_item("two_theta", peak.two_theta)?;
        item.set_item("intensity", peak.intensity)?;
        item.set_item("fwhm", peak.fwhm)?;
        peak_list.append(item)?;
    }
    dict.set_item("peaks", peak_list)?;
    let candidates = PyList::empty(py);
    for candidate in &result.candidates {
        let item = PyDict::new(py);
        item.set_item("system", candidate.system.name())?;
        item.set_item("a", candidate.cell.a)?;
        item.set_item("b", candidate.cell.b)?;
        item.set_item("c", candidate.cell.c)?;
        item.set_item("alpha", candidate.cell.alpha)?;
        item.set_item("beta", candidate.cell.beta)?;
        item.set_item("gamma", candidate.cell.gamma)?;
        item.set_item("m20", candidate.m20)?;
        item.set_item("f_n", candidate.f_n)?;
        item.set_item("coverage", candidate.coverage)?;
        item.set_item("completeness", candidate.completeness)?;
        candidates.append(item)?;
    }
    dict.set_item("candidates", candidates)?;
    Ok(dict)
}

/// Compares the cubic and general indexing engines on a measured pattern.
///
/// Returns the verdict with both cubic parameters, the absolute and relative
/// differences, the completeness of each engine and a human-readable reason.
#[pyfunction]
#[allow(clippy::too_many_arguments)] // one keyword per documented search switch
#[pyo3(signature = (pattern_text, wavelength = 1.54184, max_index = 3, tolerance = 0.05, relative_tolerance = 0.01, background = false, refine = false))]
pub(crate) fn powder_index_agreement<'py>(
    py: Python<'py>,
    pattern_text: &str,
    wavelength: f64,
    max_index: i32,
    tolerance: f64,
    relative_tolerance: f64,
    background: bool,
    refine: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let observed = pattern(pattern_text)?;
    let peaks = find_peaks(
        &observed,
        &PeakOptions {
            background,
            refine,
            ..PeakOptions::default()
        },
    )
    .map_err(crate::map_error)?;
    let result = indexing_agreement(
        &peaks,
        wavelength,
        &IndexingOptions {
            max_index,
            tolerance,
            ..IndexingOptions::default()
        },
        relative_tolerance,
    )
    .map_err(crate::map_error)?;
    let dict = PyDict::new(py);
    dict.set_item("agree", result.agree)?;
    dict.set_item("cubic_a", result.cubic_a)?;
    dict.set_item("general_a", result.general_a)?;
    dict.set_item("delta_a", result.delta_a)?;
    dict.set_item("relative_delta", result.relative_delta)?;
    dict.set_item("relative_tolerance", result.relative_tolerance)?;
    dict.set_item("cubic_completeness", result.cubic_completeness)?;
    dict.set_item("general_completeness", result.general_completeness)?;
    dict.set_item("n_peaks", result.n_peaks)?;
    dict.set_item("message", result.message)?;
    Ok(dict)
}

/// Fits a Pawley model: free intensities, cell, zero shift and width model.
///
/// Returns the reflections with their esds and the refined cell/instrument
/// parameters.
#[pyfunction]
#[allow(clippy::too_many_arguments)] // one keyword per documented fit switch
#[pyo3(signature = (text, pattern_text, format_hint = None, refine_cell = true, refine_zero = true, refine_size = false, refine_strain = false, profile = "pseudo_voigt", progress = None))]
pub(crate) fn powder_pawley<'py>(
    py: Python<'py>,
    text: &str,
    pattern_text: &str,
    format_hint: Option<&str>,
    refine_cell: bool,
    refine_zero: bool,
    refine_size: bool,
    refine_strain: bool,
    profile: &str,
    progress: Option<Py<PyAny>>,
) -> PyResult<Bound<'py, PyDict>> {
    let structure = load_structure(text, format_hint)?;
    let observed = pattern(pattern_text)?;
    let kind = match profile.to_ascii_lowercase().as_str() {
        "gaussian" => xtalforge::analysis::ProfileKind::Gaussian,
        "lorentzian" => xtalforge::analysis::ProfileKind::Lorentzian,
        "pseudo_voigt" | "pseudovoigt" | "pseudo-voigt" => {
            xtalforge::analysis::ProfileKind::PseudoVoigt
        }
        other => {
            return Err(crate::invalid_input(format!(
                "unknown profile {other:?}; use gaussian, lorentzian or pseudo_voigt"
            )));
        }
    };
    let options = xtalforge::analysis::PawleyOptions {
        kind,
        refine_cell,
        refine_zero,
        refine_size,
        refine_strain,
        ..xtalforge::analysis::PawleyOptions::default()
    };
    let sink = crate::progress::progress_sink(py, progress, "powder_pawley")?;
    let control = crate::progress::analysis_control(&sink);
    let result =
        py.detach(move || pawley_refine_with_control(&structure, &observed, &options, &control));
    crate::progress::take_error(&sink, py)?;
    let result = result.map_err(crate::map_error)?;
    let dict = PyDict::new(py);
    let reflections = PyList::empty(py);
    for reflection in &result.reflections {
        let item = PyDict::new(py);
        item.set_item("hkl", reflection.hkl.to_vec())?;
        item.set_item("d", reflection.d)?;
        item.set_item("two_theta", reflection.two_theta)?;
        item.set_item("intensity", reflection.intensity)?;
        item.set_item("esd", reflection.esd)?;
        reflections.append(item)?;
    }
    dict.set_item("reflections", reflections)?;
    dict.set_item("cell", result.cell.to_vec())?;
    dict.set_item("cell_esds", result.cell_esds.to_vec())?;
    dict.set_item("zero_shift", result.zero_shift)?;
    dict.set_item("zero_shift_esd", result.zero_shift_esd)?;
    dict.set_item("size", result.size)?;
    dict.set_item("strain", result.strain)?;
    dict.set_item("rp", result.rp)?;
    dict.set_item("rwp", result.rwp)?;
    dict.set_item("rexp", result.rexp)?;
    dict.set_item("chi_squared", result.chi_squared)?;
    dict.set_item("converged", result.converged)?;
    dict.set_item("iterations", result.iterations)?;
    Ok(dict)
}
