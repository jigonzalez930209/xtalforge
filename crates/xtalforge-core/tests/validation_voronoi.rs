//! Ordinary and radical Voronoi validation against Voro++ (Task 24.4.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, Site, Structure, StructureBuilder, radical_voronoi, voronoi};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

const CUTOFF: f64 = 10.0;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn value(value: &serde_json::Value) -> f64 {
    value.as_f64().expect("number")
}

fn structure(case: &serde_json::Value) -> Structure {
    let matrix = case["lattice"]
        .as_array()
        .unwrap()
        .iter()
        .map(|row| {
            let row = row.as_array().unwrap();
            [value(&row[0]), value(&row[1]), value(&row[2])]
        })
        .collect::<Vec<_>>();
    let lattice = Lattice::new([
        [matrix[0][0], matrix[0][1], matrix[0][2]],
        [matrix[1][0], matrix[1][1], matrix[1][2]],
        [matrix[2][0], matrix[2][1], matrix[2][2]],
    ])
    .unwrap();
    let mut builder = StructureBuilder::new(case["slug"].as_str().unwrap(), lattice);
    for site in case["sites"].as_array().unwrap() {
        let frac = site["frac"].as_array().unwrap();
        builder = builder.site(
            Site::new(
                site["element"].as_str().unwrap(),
                site["element"].as_str().unwrap(),
                [value(&frac[0]), value(&frac[1]), value(&frac[2])],
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

fn areas(cell: &serde_json::Value) -> Vec<(usize, f64)> {
    cell["faces"]
        .as_array()
        .unwrap()
        .iter()
        .map(|face| {
            let face = face.as_array().unwrap();
            (face[0].as_u64().unwrap() as usize, value(&face[1]))
        })
        .collect()
}

fn compare(report: &xtalforge_core::VoronoiReport, expected: &serde_json::Value) -> (f64, f64) {
    let mut worst_volume = 0.0_f64;
    let mut worst_area = 0.0_f64;
    for (cell, reference) in report.cells.iter().zip(expected.as_array().unwrap()) {
        worst_volume = worst_volume.max((cell.volume - value(&reference["volume"])).abs());
        let mut actual = std::collections::BTreeMap::new();
        for face in &cell.neighbors {
            *actual.entry(face.index).or_insert(0.0) += face.area;
        }
        let expected = areas(reference);
        assert_eq!(
            actual.keys().copied().collect::<Vec<_>>(),
            expected.iter().map(|face| face.0).collect::<Vec<_>>(),
            "neighbour set"
        );
        for (index, area) in expected {
            worst_area = worst_area.max((actual[&index] - area).abs());
        }
    }
    (worst_volume, worst_area)
}

#[test]
fn voronoi_matches_voro_for_the_catalogue() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/local/voronoi.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let case = &reference.cases[0];
    let materials = case["materials"].as_array().unwrap();
    assert_eq!(materials.len(), 35);
    let mut worst_volume = 0.0_f64;
    let mut worst_area = 0.0_f64;
    let mut worst_radical_volume = 0.0_f64;
    let mut worst_radical_area = 0.0_f64;
    let mut worst_total = 0.0_f64;
    for material in materials {
        let structure = structure(material);
        let report = voronoi(&structure, CUTOFF).unwrap();
        assert_eq!(
            report.cells.len(),
            material["sites"].as_array().unwrap().len()
        );
        let (volume, area) = compare(&report, &material["ordinary"]);
        worst_volume = worst_volume.max(volume);
        worst_area = worst_area.max(area);
        let expected_total = value(&material["volume"]);
        worst_total =
            worst_total.max((report.total_volume - expected_total).abs() / expected_total);
        let radii = material["sites"]
            .as_array()
            .unwrap()
            .iter()
            .map(|site| value(&site["radius"]))
            .collect::<Vec<_>>();
        let radical = radical_voronoi(&structure, CUTOFF, &radii).unwrap();
        let (volume, area) = compare(&radical, &material["radical"]);
        worst_radical_volume = worst_radical_volume.max(volume);
        worst_radical_area = worst_radical_area.max(area);
        let radical_total = (radical.total_volume - expected_total).abs() / expected_total;
        worst_total = worst_total.max(radical_total);
    }
    let _ = record(Measurement::new(
        "voronoi",
        "35 catalogue materials",
        "L1",
        "Voro++ 0.4.5",
        "max cell volume error A^3",
        worst_volume,
        1e-4,
    ));
    let _ = record(Measurement::new(
        "voronoi",
        "35 catalogue materials",
        "L2",
        "Voro++ 0.4.5",
        "max face area error A^2",
        worst_area,
        1e-3,
    ));
    let _ = record(Measurement::new(
        "radical_voronoi",
        "35 catalogue materials",
        "L2",
        "Voro++ 0.4.5",
        "max cell volume error A^3",
        worst_radical_volume,
        1e-4,
    ));
    let _ = record(Measurement::new(
        "radical_voronoi",
        "35 catalogue materials",
        "L2",
        "Voro++ 0.4.5",
        "max face area error A^2",
        worst_radical_area,
        1e-3,
    ));
    let _ = record(Measurement::new(
        "voronoi",
        "35 catalogue materials, ordinary and radical",
        "L1",
        "cell volume",
        "max relative total-volume error",
        worst_total,
        1e-9,
    ));
    assert!(worst_volume <= 1e-4, "worst volume error {worst_volume}");
    assert!(worst_area <= 1e-3, "worst face area error {worst_area}");
    assert!(
        worst_radical_volume <= 1e-4,
        "worst radical volume error {worst_radical_volume}"
    );
    assert!(
        worst_radical_area <= 1e-3,
        "worst radical face area error {worst_radical_area}"
    );
    assert!(
        worst_total <= 1e-9,
        "worst total-volume error {worst_total}"
    );
}
