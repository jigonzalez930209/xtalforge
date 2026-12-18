//! Python error mapping and the stable error-code categories.

use pyo3::prelude::*;

use crate::{InputError, XtalforgeError};

/// Machine-readable category for a stable error code.
#[pyfunction]
pub(crate) fn error_category(code: &str) -> &'static str {
    match code {
        "invalid_input" | "invalid_argument" | "unknown_verb" | "unknown_document"
        | "no_document" | "io" | "typing" | "unknown_element" | "unknown_type" | "topology"
        | "unknown_calculator" | "unknown_topology" | "unknown_block" | "unknown_preset"
        | "unknown_override" | "workflow_parse" | "workflow_invalid" | "workflow_version"
        | "inputs" | "checkpoint" => "input",
        "limit_exceeded" => "limit",
        "quantum" | "engine_parse" | "engine_missing" | "engine_job" | "engine_unavailable" => {
            "engine"
        }
        "symmetry" => "numerical",
        "unsupported" => "unsupported",
        _ => "internal",
    }
}

pub(crate) fn map_error(error: xtalforge::core::Error) -> PyErr {
    let args = (error.code(), error.message());
    match error {
        xtalforge::core::Error::InvalidInput(_) => InputError::new_err(args),
        _ => XtalforgeError::new_err(args),
    }
}

pub(crate) fn map_mof_error(error: xtalforge::mof::Error) -> PyErr {
    let args = (error.code(), error.message());
    match error {
        xtalforge::mof::Error::InvalidInput(_) => InputError::new_err(args),
        _ => XtalforgeError::new_err(args),
    }
}

pub(crate) fn map_agent_error(error: xtalforge::agent::Error) -> PyErr {
    let args = (error.code(), error.to_string());
    match error {
        xtalforge::agent::Error::Argument { .. } => InputError::new_err(args),
        _ => XtalforgeError::new_err(args),
    }
}

pub(crate) fn map_ff_error(error: xtalforge::ff::Error) -> PyErr {
    let args = (error.code(), error.message());
    match error {
        xtalforge::ff::Error::InvalidInput(_) => InputError::new_err(args),
        _ => XtalforgeError::new_err(args),
    }
}

pub(crate) fn invalid_input(message: impl Into<String>) -> PyErr {
    InputError::new_err(("invalid_input", message.into()))
}
