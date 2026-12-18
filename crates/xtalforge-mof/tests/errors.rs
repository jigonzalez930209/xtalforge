//! Stable error codes and categories for the MOF crate (Task 24.14.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::Error as CoreError;
use xtalforge_mof::Error;

#[test]
fn every_mof_error_has_a_code_and_category() {
    let cases = [
        (
            Error::InvalidInput("x".to_owned()),
            "invalid_input",
            "input",
        ),
        (Error::Data("x".to_owned()), "data", "internal"),
        (
            Error::UnknownTopology("nope".to_owned()),
            "unknown_topology",
            "input",
        ),
        (
            Error::UnknownBlock("nope".to_owned()),
            "unknown_block",
            "input",
        ),
        (Error::Json("x".to_owned()), "json", "internal"),
        (
            Error::Core(CoreError::InvalidInput("x".to_owned())),
            "invalid_input",
            "input",
        ),
    ];
    for (error, code, category) in cases {
        assert_eq!(error.code(), code);
        assert_eq!(error.category(), category, "{code}");
        assert!(!error.message().is_empty(), "{code}");
    }
}
