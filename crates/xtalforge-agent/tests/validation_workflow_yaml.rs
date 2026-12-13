//! yaml-test-suite conformance for the workflow reader (Task 24.13.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_agent::workflow::parse_yaml_value;

const FIXTURE: &str = include_str!("../../../tests/reference/workflow/yaml_test_suite.json");

#[test]
fn supported_suite_cases_match_the_json_expectation() {
    let fixture: serde_json::Value = serde_json::from_str(FIXTURE).expect("fixture");
    let supported = fixture["supported"].as_array().expect("supported");
    assert_eq!(supported.len(), 31);
    for case in supported {
        let id = case["id"].as_str().expect("id");
        let yaml = case["yaml"].as_str().expect("yaml");
        let expected_text = case["json"].as_str().expect("json");
        let expected: serde_json::Value = if expected_text.trim().is_empty() {
            serde_json::Value::Null
        } else {
            serde_json::from_str(expected_text).expect("expected JSON")
        };
        let actual = parse_yaml_value(yaml)
            .unwrap_or_else(|error| panic!("suite case {id} failed: {error}"));
        assert_eq!(actual, expected, "suite case {id} differs");
    }
}

#[test]
fn every_skipped_case_is_listed_with_a_reason() {
    let fixture: serde_json::Value = serde_json::from_str(FIXTURE).expect("fixture");
    let skipped = fixture["skipped"].as_array().expect("skipped");
    assert_eq!(skipped.len(), 375);
    assert_eq!(fixture["summary"]["total"], 406);
    assert_eq!(fixture["suite_commit"].as_str().expect("commit").len(), 40);
    for case in skipped {
        assert!(!case["id"].as_str().expect("id").is_empty());
        assert!(!case["reason"].as_str().expect("reason").is_empty());
    }
}
