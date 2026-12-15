//! Remote fetcher responses against catalogue structures (Task 24.12.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fs;
use std::path::{Path, PathBuf};

use xtalforge::io::read_cif;
use xtalforge::remote::{cod_from_cif, materials_project_from_json, optimade_from_json};
use xtalforge::symmetry::{MatcherOptions, match_structures};
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn recorded_remote_responses_match_catalogue_structures() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/remote_fetchers.json"))
            .expect("fixture");
    reference.verify_inputs(&repository).expect("input digests");
    let tolerance = reference.tolerance("angstrom").expect("angstrom tolerance");
    assert_eq!(
        reference.tolerance("relative").expect("relative tolerance"),
        1e-6
    );
    assert_eq!(reference.cases.len(), 4);
    let options = MatcherOptions {
        ltol: 0.01,
        stol: 0.3,
        angle_tol: 1.0,
        allow_supercell: true,
        ..MatcherOptions::default()
    };
    let mut providers = 0usize;
    for case in &reference.cases {
        let provider = case["provider"].as_str().expect("provider");
        let identifier = case["id"].as_str().expect("id");
        let response =
            fs::read_to_string(repository.join(case["response"].as_str().expect("response path")))
                .expect("response text");
        let catalogue = fs::read_to_string(
            repository.join(case["catalogue"].as_str().expect("catalogue path")),
        )
        .expect("catalogue text");
        let catalogue = read_cif(&catalogue).expect("catalogue structure");
        let remote = match provider {
            "cod" => {
                let parsed = cod_from_cif(&response, identifier).expect("COD parse");
                assert_eq!(parsed.id, format!("cod:{identifier}"));
                assert_eq!(parsed.source, "cod");
                assert_eq!(parsed.license.as_deref(), Some("CC0"));
                parsed
            }
            "optimade" => {
                let page = optimade_from_json(&response).expect("OPTIMADE parse");
                assert_eq!(page.structures.len(), 1);
                let parsed = page.structures.into_iter().next().expect("structure");
                assert_eq!(parsed.id, identifier);
                parsed
            }
            "materials-project" => {
                let parsed =
                    materials_project_from_json(&response).expect("Materials Project parse");
                assert_eq!(parsed.id, identifier);
                assert_eq!(parsed.source, "materials-project");
                parsed
            }
            other => panic!("unknown provider {other}"),
        };
        let matched = match_structures(&remote.structure, &catalogue, &options).unwrap();
        assert!(
            matched.matched,
            "{provider} {identifier}: fetched structure does not match catalogue"
        );
        assert!(
            matched.rms <= tolerance,
            "{provider} {identifier}: RMS {} exceeds {tolerance}",
            matched.rms
        );
        assert_eq!(case["matched"], serde_json::Value::Bool(true));
        providers += 1;
    }
    assert_eq!(providers, 4);
}
