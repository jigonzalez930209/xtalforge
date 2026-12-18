//! Adsorption sites against pymatgen AdsorbateSiteFinder (Task 24.6.10).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_core::{
    AdsorptionKind, Lattice, Site, Structure, StructureBuilder, adsorption_sites,
};
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn slab_from_case(case: &serde_json::Value) -> Structure {
    let rows = case["slab"]["matrix"].as_array().unwrap();
    let mut matrix = [[0.0; 3]; 3];
    for (row, values) in matrix.iter_mut().zip(rows) {
        for (value, item) in row.iter_mut().zip(values.as_array().unwrap()) {
            *value = item.as_f64().unwrap();
        }
    }
    let lattice = Lattice::new(matrix).unwrap();
    let mut builder = StructureBuilder::new("slab", lattice);
    for (index, site) in case["slab"]["sites"].as_array().unwrap().iter().enumerate() {
        let element = site["element"].as_str().unwrap();
        let frac = [
            site["frac"][0].as_f64().unwrap(),
            site["frac"][1].as_f64().unwrap(),
            site["frac"][2].as_f64().unwrap(),
        ];
        builder = builder.site(Site::new(format!("{element}{index}"), element, frac).unwrap());
    }
    builder.build().unwrap()
}

fn kind_name(kind: AdsorptionKind) -> &'static str {
    match kind {
        AdsorptionKind::Top => "top",
        AdsorptionKind::Bridge => "bridge",
        AdsorptionKind::Hollow => "hollow",
    }
}

#[test]
fn adsorption_sites_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/adsorption.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let position_tolerance = reference.tolerance("position_A").unwrap();
    let mut failures = Vec::new();
    let mut compared = 0usize;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let slab = slab_from_case(case);
        let found = adsorption_sites(&slab, 0.01).unwrap();
        let dataset = detect_symmetry(
            &slab,
            SymmetryOptions {
                symprec: 0.1,
                ..SymmetryOptions::default()
            },
        )
        .unwrap();
        let mut actual_positions: BTreeMap<&str, Vec<[f64; 3]>> = BTreeMap::new();
        for site in &found {
            actual_positions
                .entry(kind_name(site.kind))
                .or_default()
                .push(site.position);
        }
        for kind in ["top", "bridge", "hollow"] {
            let expected = &case["sites"][kind];
            let expected_count = expected.as_array().unwrap().len();
            let actual = actual_positions.get(kind).map_or(&[][..], Vec::as_slice);
            if actual.len() != expected_count {
                failures.push(format!(
                    "{name} {kind}: {} sites vs {expected_count}",
                    actual.len()
                ));
                continue;
            }
            for position in expected.as_array().unwrap() {
                let cart = [
                    position[0].as_f64().unwrap(),
                    position[1].as_f64().unwrap(),
                    position[2].as_f64().unwrap(),
                ];
                let frac = slab.lattice().to_frac(cart);
                let matched = actual.iter().any(|site| {
                    let site_frac = slab.lattice().to_frac(*site);
                    dataset.operations.iter().any(|operation| {
                        let image = operation.apply(site_frac);
                        slab.lattice().distance(image, frac) <= position_tolerance
                    })
                });
                if !matched {
                    failures.push(format!(
                        "{name} {kind}: no match for {position}; actual {actual:?}"
                    ));
                }
            }
        }
        compared += 1;
    }
    let _ = record(Measurement::new(
        "adsorption_sites",
        "fcc(111)/(100), hcp(0001), bcc(110) and rutile(110) slabs",
        "L2",
        "pymatgen 2026.10.24 AdsorbateSiteFinder",
        "mismatched_cases",
        failures.len() as f64,
        position_tolerance,
    ));
    assert!(
        failures.is_empty(),
        "{} adsorption differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 5);
}
