//! Stable error codes and categories for the engine bridge (Task 24.14.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::Error as CoreError;
use xtalforge_engines::Error;

#[test]
fn every_engine_error_has_a_code_and_category() {
    let cases = [
        (
            Error::Core(CoreError::InvalidInput("x".to_owned())),
            "invalid_input",
            "input",
        ),
        (
            Error::UnknownPreset("nope".to_owned()),
            "unknown_preset",
            "input",
        ),
        (
            Error::UnknownOverride("x".to_owned()),
            "unknown_override",
            "input",
        ),
        (Error::Parse("x".to_owned()), "engine_parse", "engine"),
        (Error::Missing("x".to_owned()), "engine_missing", "engine"),
        (Error::Job("x".to_owned()), "engine_job", "engine"),
        (
            Error::Unavailable("x".to_owned()),
            "engine_unavailable",
            "engine",
        ),
    ];
    for (error, code, category) in cases {
        assert_eq!(error.code(), code);
        assert_eq!(error.category(), category, "{code}");
        assert!(!error.to_string().is_empty(), "{code}");
    }
}
