//! CoRE MOF 2019 open-metal-site validation (Task 24.8.3).
//!
//! The committed subset fixture records the published CoRE `Has_OMS` /
//! `Open_Metal_Sites` columns for the 18 CoRE frameworks together with
//! mofchecker 0.9.6's `no_oms` check. The campaign summary records the full
//! 19,081-file CoRE MOF 2019 public v2 comparison produced by
//! `scripts/reference/mof/open_metal_sites.py --campaign`.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, Site, StructureBuilder};
use xtalforge_io::read_structure;
use xtalforge_mof::{OpenMetalCriterion, OpenMetalOptions, open_metal_sites};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn strings(value: &serde_json::Value) -> Vec<String> {
    value
        .as_array()
        .expect("element list")
        .iter()
        .map(|item| item.as_str().expect("element string").to_owned())
        .collect()
}

#[test]
fn core_criterion_matches_the_committed_core_subset_and_lists_mofchecker_differences() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/mof/open_metal_sites.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("disagreement_fraction").unwrap();
    assert_eq!(reference.cases.len(), 18);
    let recorded_disagreements = reference
        .extra
        .get("mofchecker_disagreements")
        .and_then(serde_json::Value::as_array)
        .expect("mofchecker_disagreements array");
    assert_eq!(recorded_disagreements.len(), 3);

    let mut mismatches = 0usize;
    let mut listed_names = BTreeSet::new();
    let mut computed_names = BTreeSet::new();
    for case in &reference.cases {
        let file = case["file"].as_str().expect("case file");
        let expected_has = case["core_has_oms"].as_bool().expect("core_has_oms");
        let expected_elements = strings(&case["core_open_metal_sites"]);
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_structure(&text, "cif").unwrap();
        let sites = open_metal_sites(
            &structure,
            &OpenMetalOptions {
                criterion: OpenMetalCriterion::Core,
                ..OpenMetalOptions::default()
            },
        )
        .unwrap();
        let mut elements: Vec<String> = sites.iter().map(|site| site.element.clone()).collect();
        elements.sort();
        elements.dedup();
        assert_eq!(
            !elements.is_empty(),
            expected_has,
            "{file}: Has_OMS differs from the CoRE table"
        );
        assert_eq!(elements, expected_elements, "{file}: OMS elements differ");
        for site in &sites {
            assert!(site.accessible, "{file}: CoRE sites are open by definition");
            assert_eq!(site.clearance, 0.0, "{file}: CoRE clearance is zero");
            assert!(site.direction.iter().all(|value| value.is_finite()));
        }
        if (!elements.is_empty()) != expected_has || elements != expected_elements {
            mismatches += 1;
        }

        let mofchecker_has = case["mofchecker_has_oms"]
            .as_bool()
            .expect("mofchecker_has_oms");
        let mofchecker_elements = strings(&case["mofchecker_open_metal_sites"]);
        if mofchecker_has != expected_has || mofchecker_elements != expected_elements {
            let name = Path::new(file)
                .file_name()
                .and_then(|name| name.to_str())
                .expect("file name")
                .to_owned();
            computed_names.insert(name);
        }
    }
    assert_eq!(mismatches, 0, "CoRE subset disagreements");
    for entry in recorded_disagreements {
        let file = entry["file"].as_str().expect("disagreement file");
        assert!(computed_names.contains(file), "{file}: stale discrepancy");
        let core_has = entry["core_has_oms"].as_bool().expect("core_has_oms");
        let core_elements = strings(&entry["core_open_metal_sites"]);
        let mof_has = entry["mofchecker_has_oms"]
            .as_bool()
            .expect("mofchecker_has_oms");
        let mof_elements = strings(&entry["mofchecker_open_metal_sites"]);
        assert_eq!(
            entry["presence_differs"].as_bool(),
            Some(core_has != mof_has),
            "{file}: presence_differs"
        );
        assert_eq!(
            entry["elements_differ"].as_bool(),
            Some(core_elements != mof_elements),
            "{file}: elements_differ"
        );
        listed_names.insert(file.to_owned());
    }
    assert_eq!(listed_names, computed_names);

    let disagreement_fraction = mismatches as f64 / reference.cases.len() as f64;
    let _ = record(Measurement::new(
        "mof_open_metal_sites",
        "18 CoRE MOF 2019 subset frameworks",
        "L3",
        "CoRE MOF 2019 ASR_20241119 Has_OMS/Open_Metal_Sites columns",
        "disagreement_fraction",
        disagreement_fraction,
        tolerance,
    ));
    assert!(disagreement_fraction <= tolerance);
}

#[test]
fn core_mof_oms_campaign_records_full_archive_agreement_and_every_disagreement() {
    let repository = root();
    let text =
        std::fs::read_to_string(repository.join("tests/reference/campaign/core_mof_oms.json"))
            .unwrap();
    let summary: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(summary["dataset"], "core_mof_oms");
    assert_eq!(summary["criterion"], "core");
    assert_eq!(summary["files"], 19_081);
    assert_eq!(summary["compared"], 19_081);
    assert_eq!(summary["errors"], 0);
    assert_eq!(summary["error_cases"].as_array().map(Vec::len), Some(0));
    assert_eq!(summary["tool_versions"]["open-metal-detector"], "2018.12.3");
    for table in ["ASR_20241119.csv", "FSR_20241119.csv"] {
        assert_eq!(
            summary["tables"][table].as_str().map(str::len),
            Some(64),
            "{table}: SHA-256"
        );
    }
    let tolerance = summary["tolerance"].as_f64().expect("tolerance");
    let presence = &summary["presence"];
    let true_positive = presence["true_positive"].as_u64().unwrap();
    let true_negative = presence["true_negative"].as_u64().unwrap();
    let false_positive = presence["false_positive"].as_u64().unwrap();
    let false_negative = presence["false_negative"].as_u64().unwrap();
    assert_eq!(
        true_positive + true_negative + false_positive + false_negative,
        19_081
    );
    let compared = summary["compared"].as_f64().unwrap();
    let presence_agreement = (true_positive + true_negative) as f64 / compared;
    let exact_matches = summary["elements"]["exact_matches"].as_u64().unwrap();
    let exact_agreement = exact_matches as f64 / compared;
    assert!((presence_agreement - presence["agreement"].as_f64().unwrap()).abs() < 1e-12);
    assert!(
        (exact_agreement - summary["elements"]["exact_agreement"].as_f64().unwrap()).abs() < 1e-12
    );
    assert!(
        presence_agreement >= 1.0 - tolerance,
        "presence agreement below the 99% acceptance threshold"
    );
    assert!(
        exact_agreement >= 1.0 - tolerance,
        "element agreement below the 99% acceptance threshold"
    );
    assert_eq!(presence_agreement, 19_077.0 / 19_081.0);
    assert_eq!(exact_matches, 19_075);

    let disagreements = summary["disagreements"].as_array().unwrap();
    assert_eq!(
        disagreements.len(),
        summary["disagreement_count"].as_u64().unwrap() as usize
    );
    assert_eq!(disagreements.len(), 6);
    let presence_mismatches = disagreements
        .iter()
        .filter(|entry| entry["presence_differs"].as_bool() == Some(true))
        .count();
    let element_mismatches = disagreements
        .iter()
        .filter(|entry| entry["elements_differ"].as_bool() == Some(true))
        .count();
    assert_eq!(presence_mismatches as u64, false_positive + false_negative);
    assert_eq!(element_mismatches as u64, 19_081 - exact_matches);
    let mut files = BTreeSet::new();
    for entry in disagreements {
        let file = entry["file"].as_str().expect("disagreement file");
        assert!(files.insert(file.to_owned()), "{file}: listed twice");
        let table = entry["table"].as_str().expect("table");
        assert!(matches!(table, "ASR_20241119.csv" | "FSR_20241119.csv"));
        assert!(entry["expected_has_oms"].is_boolean());
        assert!(entry["actual_has_oms"].is_boolean());
        assert!(entry["expected_open_metal_sites"].is_array());
        assert!(entry["actual_open_metal_sites"].is_array());
    }
    assert!(
        files
            .iter()
            .any(|file| file.ends_with("c6cc00589f_c6cc00589f2_clean_pacman.cif")),
        "expected table/archive mismatch listed"
    );
}

#[test]
fn core_criterion_exposes_aliases_and_reports_unsupported_elements() {
    assert_eq!(
        "core".parse::<OpenMetalCriterion>().unwrap(),
        OpenMetalCriterion::Core
    );
    assert_eq!(
        "core_mof".parse::<OpenMetalCriterion>().unwrap(),
        OpenMetalCriterion::Core
    );
    assert_eq!(
        "geometric".parse::<OpenMetalCriterion>().unwrap(),
        OpenMetalCriterion::Voronoi
    );
    let invalid = "unknown".parse::<OpenMetalCriterion>().unwrap_err();
    assert_eq!(invalid.code(), "invalid_input");

    let structure = StructureBuilder::new("unsupported", Lattice::cubic(10.0).unwrap())
        .site(Site::new("Og1", "Og", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap();
    let error = open_metal_sites(
        &structure,
        &OpenMetalOptions {
            criterion: OpenMetalCriterion::Core,
            ..OpenMetalOptions::default()
        },
    )
    .unwrap_err();
    assert!(matches!(error, xtalforge_core::Error::InvalidInput(_)));
    assert!(error.message().contains("Og"));
}
