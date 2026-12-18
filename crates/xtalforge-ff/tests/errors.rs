//! Stable error codes and categories for the force-field crate (Task 24.14.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::Error as CoreError;
use xtalforge_ff::Error;

#[test]
fn every_force_field_error_has_a_code_and_category() {
    let cases = [
        (
            Error::InvalidInput("x".to_owned()),
            "invalid_input",
            "input",
        ),
        (Error::Typing("x".to_owned()), "typing", "input"),
        (
            Error::UnknownElement("Xx".to_owned()),
            "unknown_element",
            "input",
        ),
        (
            Error::UnknownType("C_x".to_owned()),
            "unknown_type",
            "input",
        ),
        (Error::Topology("x".to_owned()), "topology", "input"),
        (Error::Data("x".to_owned()), "data", "internal"),
        (
            Error::UnknownCalculator("nope".to_owned()),
            "unknown_calculator",
            "input",
        ),
        (Error::Quantum("x".to_owned()), "quantum", "engine"),
        (Error::Json("x".to_owned()), "json", "internal"),
        (
            Error::Core(CoreError::Symmetry("x".to_owned())),
            "symmetry",
            "numerical",
        ),
    ];
    for (error, code, category) in cases {
        assert_eq!(error.code(), code);
        assert_eq!(error.category(), category, "{code}");
        assert!(!error.message().is_empty(), "{code}");
    }
}
