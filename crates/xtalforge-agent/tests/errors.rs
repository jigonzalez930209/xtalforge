//! Stable error codes and categories for the agent crate (Task 24.14.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_agent::Error;
use xtalforge_agent::workflow::WorkflowError;
use xtalforge_core::Error as CoreError;
use xtalforge_ff::Error as FfError;

#[test]
fn every_agent_error_has_a_code_and_category() {
    let cases = [
        (Error::UnknownVerb("x".to_owned()), "unknown_verb", "input"),
        (
            Error::Argument {
                name: "x".to_owned(),
                reason: "bad".to_owned(),
            },
            "invalid_argument",
            "input",
        ),
        (
            Error::UnknownDocument("x".to_owned()),
            "unknown_document",
            "input",
        ),
        (Error::NoDocument, "no_document", "input"),
        (Error::Io("x".to_owned()), "io", "input"),
        (
            Error::Core(CoreError::InvalidInput("x".to_owned())),
            "invalid_input",
            "input",
        ),
        (Error::Analysis("x".to_owned()), "analysis", "internal"),
        (
            Error::ForceField(FfError::Quantum("x".to_owned())),
            "quantum",
            "engine",
        ),
        (Error::Json("x".to_owned()), "json", "internal"),
    ];
    for (error, code, category) in cases {
        assert_eq!(error.code(), code);
        assert_eq!(error.category(), category, "{code}");
        assert!(!error.to_string().is_empty(), "{code}");
    }
}

#[test]
fn every_workflow_error_has_a_code_and_category() {
    let cases = [
        (
            WorkflowError::Parse {
                reason: "bad".to_owned(),
            },
            "workflow_parse",
            "input",
            None,
        ),
        (
            WorkflowError::Invalid {
                path: "$.steps".to_owned(),
                reason: "bad".to_owned(),
            },
            "workflow_invalid",
            "input",
            Some("$.steps"),
        ),
        (
            WorkflowError::Version {
                found: 99,
                supported: 1,
            },
            "workflow_version",
            "input",
            None,
        ),
        (
            WorkflowError::Inputs {
                pattern: "x".to_owned(),
                reason: "bad".to_owned(),
            },
            "inputs",
            "input",
            Some("x"),
        ),
        (
            WorkflowError::Checkpoint {
                path: "x".to_owned(),
                reason: "bad".to_owned(),
            },
            "checkpoint",
            "io",
            Some("x"),
        ),
        (
            WorkflowError::Io {
                path: "x".to_owned(),
                reason: "bad".to_owned(),
            },
            "io",
            "io",
            Some("x"),
        ),
    ];
    for (error, code, category, expected_path) in cases {
        assert_eq!(error.code(), code);
        assert_eq!(error.category(), category, "{code}");
        assert_eq!(error.path(), expected_path, "{code}");
    }
}
