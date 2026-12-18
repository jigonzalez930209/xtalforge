//! Graphene and nanotube builders against ASE (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use xtalforge_build::{graphene, nanotube};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

const LAYER_TOLERANCE: f64 = 1e-6;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/carbon_ase.json")).unwrap()
}

fn circular_distance(first: f64, second: f64, period: f64) -> f64 {
    let difference = (first - second).abs() % period;
    difference.min(period - difference)
}

fn circular_angle(angle: f64) -> f64 {
    let two_pi = 2.0 * PI;
    let wrapped = angle.rem_euclid(two_pi);
    if wrapped > PI {
        wrapped - two_pi
    } else {
        wrapped
    }
}

struct Layer {
    y: f64,
    points: Vec<[f64; 3]>,
}

fn layers(points: &[[f64; 3]], period: f64) -> Vec<Layer> {
    let mut sorted = points.to_vec();
    sorted.sort_by(|first, second| first[1].total_cmp(&second[1]));
    let mut layers: Vec<Layer> = Vec::new();
    for point in sorted {
        let y = point[1].rem_euclid(period);
        if let Some(last) = layers.last_mut()
            && circular_distance(last.y, y, period) <= LAYER_TOLERANCE
        {
            last.points.push(point);
            continue;
        }
        layers.push(Layer {
            y,
            points: vec![point],
        });
    }
    if layers.len() > 1 {
        let first = layers.first().unwrap().y;
        let last = layers.last().unwrap().y;
        if circular_distance(first, last, period) <= LAYER_TOLERANCE {
            let mut tail = layers.pop().unwrap().points;
            layers.first_mut().unwrap().points.append(&mut tail);
        }
    }
    layers
}

fn radius(point: [f64; 3]) -> f64 {
    (point[0] * point[0] + point[2] * point[2]).sqrt()
}

fn angle(point: [f64; 3]) -> f64 {
    point[0].atan2(point[2])
}

fn angle_error(ase: &[f64], ours: &[f64], offset: f64) -> f64 {
    let count = ase.len();
    (0..count)
        .map(|shift| {
            (0..count)
                .map(|index| {
                    circular_angle(ase[(index + shift) % count] + offset - ours[index]).abs()
                })
                .fold(0.0_f64, f64::max)
        })
        .fold(f64::INFINITY, f64::min)
}

fn best_offset(ase: &[f64], ours: &[f64]) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for first in ase {
        for second in ours {
            let offset = second - first;
            let error = angle_error(ase, ours, offset);
            if error < best.0 {
                best = (error, offset);
            }
        }
    }
    best.1
}

fn sorted_radii(layer: &Layer) -> Vec<f64> {
    let mut radii = layer
        .points
        .iter()
        .map(|point| radius(*point))
        .collect::<Vec<_>>();
    radii.sort_by(f64::total_cmp);
    radii
}

fn sorted_angles(layer: &Layer) -> Vec<f64> {
    let mut angles = layer
        .points
        .iter()
        .map(|point| angle(*point))
        .collect::<Vec<_>>();
    angles.sort_by(f64::total_cmp);
    angles
}

fn nanotube_case(case: &serde_json::Value, diameter_tolerance: f64) -> f64 {
    let n = case["n"].as_i64().unwrap() as i32;
    let m = case["m"].as_i64().unwrap() as i32;
    let count = case["count"].as_u64().unwrap() as usize;
    let translation = case["translation"].as_f64().unwrap();
    let diameter = case["diameter"].as_f64().unwrap();
    let angle = case["chiral_angle"].as_f64().unwrap();
    let tube = nanotube(n, m, 1, 0.0).unwrap();
    assert_eq!(tube.sites().len(), count, "({n},{m}) atom count");
    let matrix = tube.lattice().matrix();
    let width = matrix[0][0];
    assert!(
        circular_distance(matrix[1][1], translation, translation) <= LAYER_TOLERANCE,
        "({n},{m}) translation {} vs {translation}",
        matrix[1][1]
    );
    let centered = tube
        .cart_sites()
        .into_iter()
        .map(|point| [point[0] - width / 2.0, point[1], point[2] - width / 2.0])
        .collect::<Vec<_>>();
    let mapped = case["positions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|position| {
            [
                position[1].as_f64().unwrap(),
                position[2].as_f64().unwrap(),
                position[0].as_f64().unwrap(),
            ]
        })
        .collect::<Vec<_>>();
    let ours = layers(&centered, translation);
    let reference = layers(&mapped, translation);
    assert_eq!(ours.len(), reference.len(), "({n},{m}) layer count");
    let reference_layer = reference
        .iter()
        .enumerate()
        .max_by_key(|(_, layer)| layer.points.len())
        .map(|(index, _)| index)
        .unwrap();
    let offset = best_offset(
        &sorted_angles(&reference[reference_layer]),
        &sorted_angles(&ours[reference_layer]),
    );
    let mut worst = 0.0_f64;
    let mut maximum_radius: f64 = 0.0;
    for (actual, expected) in ours.iter().zip(&reference) {
        worst = worst.max(circular_distance(actual.y, expected.y, translation));
        let radii_actual = sorted_radii(actual);
        let radii_expected = sorted_radii(expected);
        assert_eq!(
            radii_actual.len(),
            radii_expected.len(),
            "({n},{m}) layer size"
        );
        let layer_radius = radii_actual
            .iter()
            .chain(&radii_expected)
            .fold(0.0_f64, |value, radius| value.max(*radius));
        maximum_radius = maximum_radius.max(layer_radius);
        for (first, second) in radii_actual.iter().zip(&radii_expected) {
            worst = worst.max((first - second).abs());
        }
        let error = angle_error(&sorted_angles(expected), &sorted_angles(actual), offset);
        worst = worst.max(error * layer_radius);
    }
    let mean_radius = ours
        .iter()
        .flat_map(|layer| layer.points.iter())
        .map(|point| radius(*point))
        .sum::<f64>()
        / count as f64;
    assert!(
        (2.0 * mean_radius - diameter).abs() <= diameter_tolerance,
        "({n},{m}) diameter {} vs {diameter}",
        2.0 * mean_radius
    );
    let formula = (3.0_f64.sqrt() * f64::from(n) / (2.0 * f64::from(m) + f64::from(n)))
        .atan()
        .to_degrees();
    assert!(
        (formula - angle).abs() <= 1e-6,
        "({n},{m}) chiral angle {formula} vs {angle}"
    );
    worst
}

fn graphene_case(case: &serde_json::Value) -> f64 {
    let nx = case["nx"].as_u64().unwrap() as u32;
    let ny = case["ny"].as_u64().unwrap() as u32;
    let count = case["count"].as_u64().unwrap() as usize;
    let lattice = case["lattice"].as_f64().unwrap();
    let bond = case["bond"].as_f64().unwrap();
    let sheet = graphene(nx, ny, 1, 3.35, 0.0).unwrap();
    assert_eq!(sheet.sites().len(), count, "{nx}x{ny} atom count");
    let matrix = sheet.lattice().matrix();
    let measured = matrix[0][0] / f64::from(nx);
    assert!(
        (measured - lattice).abs() <= 1e-9,
        "{nx}x{ny} lattice {measured} vs {lattice}"
    );
    let graph = sheet.bond_graph().unwrap();
    assert_eq!(graph.bonds.len(), 3 * count / 2, "{nx}x{ny} bonds");
    let mut worst = 0.0_f64;
    for current in &graph.bonds {
        worst = worst.max((current.distance - bond).abs());
        assert!(
            (current.distance - bond).abs() <= 1e-6,
            "{nx}x{ny} bond {} vs {bond}",
            current.distance
        );
    }
    worst
}

#[test]
fn nanotubes_match_ase_positions_and_graphene_matches_its_lattice() {
    let reference = fixture();
    let position_tolerance = reference.tolerance("position_angstrom").unwrap();
    let diameter_tolerance = reference.tolerance("diameter_angstrom").unwrap();
    let mut worst_nanotube = 0.0_f64;
    let mut worst_graphene = 0.0_f64;
    let mut nanotubes = 0_usize;
    let mut sheets = 0_usize;
    for case in &reference.cases {
        match case["kind"].as_str().unwrap() {
            "nanotube" => {
                worst_nanotube = worst_nanotube.max(nanotube_case(case, diameter_tolerance));
                nanotubes += 1;
            }
            "graphene" => {
                worst_graphene = worst_graphene.max(graphene_case(case));
                sheets += 1;
            }
            other => panic!("unknown case kind {other}"),
        }
    }
    assert_eq!(nanotubes, 230);
    assert_eq!(sheets, 4);
    assert!(worst_nanotube <= position_tolerance);
    let _ = record(Measurement::new(
        "build_nanotube",
        "230 (n,m) pairs up to (20,20)",
        "L2",
        "ASE 3.29.0 nanotube",
        "max_position_error_angstrom",
        worst_nanotube,
        position_tolerance,
    ));
    let _ = record(Measurement::new(
        "build_graphene",
        "4 graphene supercells",
        "L2",
        "ASE 3.29.0 graphene",
        "max_bond_error_angstrom",
        worst_graphene,
        1e-6,
    ));
}
