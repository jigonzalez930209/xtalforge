//! RDF, fingerprint and descriptor invariance (Task 24.4.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::descriptors::{
    SoapLikeOptions, composition_features, rdf_descriptor, soap_like_descriptor,
};
use xtalforge_core::{RdfOptions, fingerprint};
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, record};

const MATERIALS: [&str; 12] = [
    "si",
    "nacl",
    "anatase",
    "rutile",
    "quartz",
    "al2o3",
    "gypsum",
    "paracetamol",
    "catio3",
    "fe",
    "cscl",
    "graphite",
];
const KINDS: [&str; 7] = [
    "primitive",
    "conventional",
    "origin_shift",
    "rotated_frame",
    "supercell_2_1_3",
    "axis_permutation_1",
    "axis_permutation_2",
];

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn read(repository: &Path, relative: &str) -> xtalforge_core::Structure {
    let text = std::fs::read_to_string(repository.join(relative)).unwrap();
    read_cif(&text).unwrap()
}

#[test]
fn fingerprints_and_descriptors_survive_the_cell_choice() {
    let repository = root();
    let options = RdfOptions {
        r_max: 6.0,
        bin_width: 0.1,
        smoothing: 3,
    };
    let soap_options = SoapLikeOptions {
        cutoff: 4.0,
        n_radial: 2,
        sigma: 0.5,
        l_max: 1,
        max_neighbors: 64,
    };
    let mut worst_similarity = 1.0_f64;
    let mut worst_rdf = 0.0_f64;
    let mut worst_composition = 0.0_f64;
    let mut worst_soap = 0.0_f64;
    let mut compared = 0usize;
    for slug in MATERIALS {
        let base = format!("tests/materials/variants/{slug}/source.cif");
        let source = read(&repository, &base);
        let reference = fingerprint(&source, &options).unwrap();
        let composition = composition_features(&source).unwrap();
        let rdf = rdf_descriptor(&source, &options).unwrap();
        let soap = soap_like_descriptor(&source, &soap_options).unwrap();
        for kind in KINDS {
            let relative = format!("tests/materials/variants/{slug}/{kind}.cif");
            if !repository.join(&relative).is_file() {
                continue;
            }
            compared += 1;
            let variant = read(&repository, &relative);
            let candidate = fingerprint(&variant, &options).unwrap();
            worst_similarity = worst_similarity.min(candidate.similarity(&reference));
            let candidate_rdf = rdf_descriptor(&variant, &options).unwrap();
            for (actual, expected) in candidate_rdf.total.iter().zip(&rdf.total) {
                worst_rdf = worst_rdf.max((actual - expected).abs());
            }
            let candidate_composition = composition_features(&variant).unwrap();
            for (actual, expected) in candidate_composition
                .to_vector()
                .iter()
                .zip(composition.to_vector())
            {
                worst_composition = worst_composition.max((actual - expected).abs());
            }
            let candidate_soap = soap_like_descriptor(&variant, &soap_options).unwrap();
            for (actual, expected) in candidate_soap.to_vector().iter().zip(soap.to_vector()) {
                worst_soap = worst_soap.max((actual - expected).abs());
            }
        }
    }
    let polymorphs = [
        ("tests/materials/anatase.cif", "tests/materials/rutile.cif"),
        ("tests/materials/rutile.cif", "tests/materials/brookite.cif"),
        (
            "tests/materials/quartz.cif",
            "tests/reference/symmetry/matcher/cristobalite.cif",
        ),
    ];
    let mut worst_polymorph = 0.0_f64;
    for (first, second) in polymorphs {
        let first = fingerprint(&read(&repository, first), &options).unwrap();
        let second = fingerprint(&read(&repository, second), &options).unwrap();
        worst_polymorph = worst_polymorph.max(first.similarity(&second));
    }
    let _ = record(Measurement::new(
        "structure_fingerprint",
        "12 materials and 74 cell variants",
        "L1",
        "self-consistency",
        "minimum variant similarity",
        worst_similarity,
        0.001,
    ));
    let _ = record(Measurement::new(
        "structure_fingerprint",
        "anatase/rutile/brookite and quartz/cristobalite",
        "L1",
        "polymorph separation",
        "maximum polymorph similarity",
        worst_polymorph,
        0.95,
    ));
    let _ = record(Measurement::new(
        "ml_descriptors",
        "12 materials and 74 cell variants",
        "L1",
        "self-consistency",
        "max RDF descriptor error",
        worst_rdf,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "ml_descriptors",
        "12 materials and 74 cell variants",
        "L1",
        "self-consistency",
        "max composition fraction error",
        worst_composition,
        1e-12,
    ));
    let _ = record(Measurement::new(
        "ml_descriptors",
        "12 materials and 74 cell variants",
        "L1",
        "self-consistency",
        "max SOAP mean error",
        worst_soap,
        1e-6,
    ));
    assert!(compared >= 60, "only {compared} variants found");
    assert!(
        worst_similarity >= 0.999,
        "variant similarity {worst_similarity}"
    );
    assert!(
        worst_polymorph < 0.95,
        "polymorph similarity {worst_polymorph}"
    );
    assert!(worst_rdf <= 1e-6, "RDF descriptor error {worst_rdf}");
    assert!(
        worst_composition <= 1e-12,
        "composition error {worst_composition}"
    );
    assert!(worst_soap <= 1e-6, "SOAP mean error {worst_soap}");
}
