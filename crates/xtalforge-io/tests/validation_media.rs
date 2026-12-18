//! Gaussian cube, XDATCAR and trajectory validation against reference tools
//! (Task 24.2.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::{
    read_cube, read_trajectory, read_trajectory_xyz, read_xdatcar, write_cube,
    write_trajectory_xyz, write_xdatcar,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn matrix(value: &serde_json::Value) -> [[f64; 3]; 3] {
    let rows = value.as_array().unwrap();
    std::array::from_fn(|row| std::array::from_fn(|axis| rows[row][axis].as_f64().unwrap()))
}

fn check_cube_case(reference: &ReferenceFile, case: &serde_json::Value) {
    let name = case["name"].as_str().unwrap();
    let (grid, atoms) = read_cube(case["content"].as_str().unwrap()).unwrap();
    let geometry = reference.tolerance("cube_geometry_A").unwrap();
    let shape: Vec<usize> = case["shape"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap() as usize)
        .collect();
    assert_eq!(grid.shape, [shape[0], shape[1], shape[2]], "{name}: shape");
    let origin: Vec<f64> = case["origin"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_f64().unwrap())
        .collect();
    let expected_step = matrix(&case["step"]);
    let mut geometry_error = 0.0_f64;
    for (axis, origin_value) in origin.iter().enumerate() {
        geometry_error = geometry_error.max((grid.origin[axis] - origin_value).abs());
    }
    for (actual_row, expected_row) in grid.step.iter().zip(&expected_step) {
        for (actual_value, expected_value) in actual_row.iter().zip(expected_row) {
            geometry_error = geometry_error.max((actual_value - expected_value).abs());
        }
    }
    let expected_atoms = case["atoms"].as_array().unwrap();
    assert_eq!(atoms.len(), expected_atoms.len(), "{name}: atom count");
    for (actual, expected) in atoms.iter().zip(expected_atoms) {
        assert_eq!(u64::from(actual.0), expected["z"].as_u64().unwrap());
        for axis in 0..3 {
            geometry_error = geometry_error
                .max((actual.1[axis] - expected["position"][axis].as_f64().unwrap()).abs());
        }
    }
    let _ = record(Measurement::new(
        "interop_formats",
        name,
        "L2",
        "ASE 3.29.0",
        "cube_geometry_A",
        geometry_error,
        geometry,
    ));
    assert!(
        geometry_error <= geometry,
        "{name}: cube geometry error {geometry_error:.3e}"
    );
    let expected_values: Vec<f64> = case["values_x_fastest"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_f64().unwrap())
        .collect();
    assert_eq!(
        grid.data.len(),
        expected_values.len(),
        "{name}: value count"
    );
    let mut mismatches = 0.0_f64;
    for (actual, expected) in grid.data.iter().zip(&expected_values) {
        if actual.to_bits() != expected.to_bits() {
            mismatches += 1.0;
        }
    }
    let _ = record(Measurement::new(
        "interop_formats",
        name,
        "L2",
        "ASE 3.29.0",
        "data_bit_mismatches",
        mismatches,
        reference.tolerance("cube_value_bits").unwrap(),
    ));
    assert_eq!(mismatches, 0.0, "{name}: cube values are not bitwise equal");
    let written = write_cube(&grid, &atoms).unwrap();
    let (back, back_atoms) = read_cube(&written).unwrap();
    assert_eq!(back.shape, grid.shape, "{name}: written shape");
    assert!(
        back.data
            .iter()
            .zip(&grid.data)
            .all(|(left, right)| left.to_bits() == right.to_bits()),
        "{name}: write/read bits"
    );
    assert_eq!(back_atoms.len(), atoms.len());
    let lines: Vec<&str> = written.lines().collect();
    let header = 2 + 1 + 3 + atoms.len();
    let raw: Vec<f64> = lines[header..]
        .iter()
        .flat_map(|line| line.split_whitespace())
        .map(|value| value.parse::<f64>().unwrap())
        .collect();
    let [nx, ny, nz] = grid.shape;
    assert_eq!(raw.len(), nx * ny * nz, "{name}: written value count");
    for x in 0..nx {
        for y in 0..ny {
            for z in 0..nz {
                let file_index = (x * ny + y) * nz + z;
                let value = grid.get(x, y, z).unwrap();
                assert_eq!(
                    raw[file_index].to_bits(),
                    value.to_bits(),
                    "{name}: ASE data order at ({x},{y},{z})"
                );
            }
        }
    }
}

fn check_xdatcar_case(reference: &ReferenceFile, case: &serde_json::Value) {
    let content = case["content"].as_str().unwrap();
    let trajectory = read_xdatcar(content).unwrap();
    let expected_elements: Vec<String> = case["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_str().unwrap().to_owned())
        .collect();
    assert_eq!(trajectory.elements, expected_elements);
    let expected_lattice = matrix(&case["lattice"]);
    let lattice_error = trajectory
        .lattice
        .unwrap()
        .iter()
        .flatten()
        .zip(expected_lattice.iter().flatten())
        .map(|(left, right)| (left - right).abs())
        .fold(0.0_f64, f64::max);
    let tolerance = reference
        .tolerance(case["tolerance_key"].as_str().unwrap())
        .unwrap();
    let _ = record(Measurement::new(
        "trajectory",
        case["name"].as_str().unwrap(),
        "L2",
        "ASE 3.29.0",
        "lattice_A",
        lattice_error,
        reference.tolerance("lattice_A").unwrap(),
    ));
    assert!(lattice_error <= reference.tolerance("lattice_A").unwrap());
    let frames = case["frames"].as_array().unwrap();
    assert_eq!(trajectory.frames.len(), frames.len());
    let lattice = xtalforge_core::Lattice::new(expected_lattice).unwrap();
    let mut worst = 0.0_f64;
    for (frame, expected) in trajectory.frames.iter().zip(frames) {
        for (index, point) in expected.as_array().unwrap().iter().enumerate() {
            let expected_point = [
                point[0].as_f64().unwrap(),
                point[1].as_f64().unwrap(),
                point[2].as_f64().unwrap(),
            ];
            worst = worst.max(lattice.distance(frame.frac[index], expected_point));
        }
    }
    let _ = record(Measurement::new(
        "trajectory",
        case["name"].as_str().unwrap(),
        "L2",
        "ASE 3.29.0",
        "max_position_A",
        worst,
        tolerance,
    ));
    assert!(worst <= tolerance, "XDATCAR position error {worst:.3e}");
    let written = write_xdatcar(&trajectory).unwrap();
    let round = read_xdatcar(&written).unwrap();
    assert_eq!(round.elements, trajectory.elements);
    assert_eq!(round.frames.len(), trajectory.frames.len());
    for (left, right) in round.frames.iter().zip(&trajectory.frames) {
        for (a, b) in left.frac.iter().zip(&right.frac) {
            for axis in 0..3 {
                assert!((a[axis] - b[axis]).abs() <= 1e-8);
            }
        }
    }
    assert_eq!(
        read_trajectory(content).unwrap().frames.len(),
        trajectory.frames.len()
    );
}

fn check_trajectory_case(reference: &ReferenceFile, case: &serde_json::Value) {
    let content = case["content"].as_str().unwrap();
    let trajectory = read_trajectory_xyz(content).unwrap();
    let expected_elements: Vec<String> = case["elements"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_str().unwrap().to_owned())
        .collect();
    assert_eq!(trajectory.elements, expected_elements);
    let expected_lattice = matrix(&case["lattice"]);
    let lattice = xtalforge_core::Lattice::new(expected_lattice).unwrap();
    let frames = case["frames"].as_array().unwrap();
    assert_eq!(trajectory.frames.len(), frames.len());
    let tolerance = reference
        .tolerance(case["tolerance_key"].as_str().unwrap())
        .unwrap();
    let mut worst = 0.0_f64;
    for (frame, expected) in trajectory.frames.iter().zip(frames) {
        for (index, point) in expected.as_array().unwrap().iter().enumerate() {
            let expected_point = [
                point[0].as_f64().unwrap(),
                point[1].as_f64().unwrap(),
                point[2].as_f64().unwrap(),
            ];
            let actual = lattice.to_cart(frame.frac[index]);
            for axis in 0..3 {
                worst = worst.max((actual[axis] - expected_point[axis]).abs());
            }
        }
    }
    let _ = record(Measurement::new(
        "trajectory",
        case["name"].as_str().unwrap(),
        "L2",
        "ASE 3.29.0",
        "max_position_A",
        worst,
        tolerance,
    ));
    assert!(worst <= tolerance, "trajectory position error {worst:.3e}");
    let written = write_trajectory_xyz(&trajectory).unwrap();
    let round = read_trajectory_xyz(&written).unwrap();
    assert_eq!(round.elements, trajectory.elements);
    assert_eq!(round.frames.len(), trajectory.frames.len());
    for (left, right) in round.frames.iter().zip(&trajectory.frames) {
        assert_eq!(left.energy, right.energy);
        assert_eq!(left.step, right.step);
        for (a, b) in left.frac.iter().zip(&right.frac) {
            for axis in 0..3 {
                assert!((a[axis] - b[axis]).abs() <= 1e-8);
            }
        }
    }
    assert_eq!(
        read_trajectory(content).unwrap().frames.len(),
        trajectory.frames.len()
    );
}

#[test]
fn cube_xdatcar_and_trajectory_cases_match_the_reference_tools() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/formats.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut cube_cases = 0usize;
    let mut xdatcar_cases = 0usize;
    let mut trajectory_cases = 0usize;
    for case in &reference.cases {
        match case["kind"].as_str().unwrap() {
            "structure" => {}
            "cube" => {
                check_cube_case(&reference, case);
                cube_cases += 1;
            }
            "xdatcar" => {
                check_xdatcar_case(&reference, case);
                xdatcar_cases += 1;
            }
            "trajectory" => {
                check_trajectory_case(&reference, case);
                trajectory_cases += 1;
            }
            other => panic!("unknown format case kind {other}"),
        }
    }
    assert_eq!(cube_cases, 1);
    assert_eq!(xdatcar_cases, 1);
    assert_eq!(trajectory_cases, 1);
}

#[test]
fn cube_writer_keeps_arbitrary_f64_bits_and_reads_unit_and_dataset_flags() {
    let values = vec![
        0.1,
        1.0 / 3.0,
        -1.234_567_890_123_456_7e-200,
        f64::MIN_POSITIVE,
        1.0e300,
        -7.5e-9,
    ];
    let grid = xtalforge_io::Grid3::new(
        [0.1, -0.2, 0.3],
        [[0.5, 0.0, 0.0], [0.0, 0.25, 0.0], [0.0, 0.0, 0.125]],
        [2, 1, 3],
        values,
        false,
    )
    .unwrap();
    let written = write_cube(&grid, &[(11, [0.0, 0.0, 0.0])]).unwrap();
    let (back, atoms) = read_cube(&written).unwrap();
    assert_eq!(atoms, vec![(11, [0.0, 0.0, 0.0])]);
    for (actual, expected) in back.data.iter().zip(&grid.data) {
        assert_eq!(actual.to_bits(), expected.to_bits());
    }
    let lines: Vec<&str> = written.lines().collect();
    let raw: Vec<f64> = lines[2 + 1 + 3 + 1..]
        .iter()
        .flat_map(|line| line.split_whitespace())
        .map(|value| value.parse().unwrap())
        .collect();
    assert_eq!(raw.len(), 6);
    for x in 0..2 {
        for z in 0..3 {
            let file_index = x * 3 + z;
            let expected = grid.get(x, 0, z).unwrap();
            assert_eq!(raw[file_index].to_bits(), expected.to_bits());
        }
    }
    let negative_count = "\
comment
comment
1 0 0 0
-2 1 0 0
1 0 2 0
3 0 0 3
11 0 0 0 0
1 2 3 4 5 6
";
    let (grid, _) = read_cube(negative_count).unwrap();
    assert_eq!(grid.shape, [2, 1, 3]);
    assert_eq!(grid.origin, [0.0, 0.0, 0.0]);
    assert_eq!(
        grid.step,
        [[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]]
    );
    for (x, z, expected) in [
        (0, 0, 1.0),
        (1, 0, 4.0),
        (0, 1, 2.0),
        (1, 1, 5.0),
        (0, 2, 3.0),
        (1, 2, 6.0),
    ] {
        assert_eq!(grid.get(x, 0, z).unwrap(), expected);
    }
    let negative_atoms = "\
comment
comment
-1 0 0 0
1 1 0 0
1 0 1 0
1 0 0 1
11 0 0 0 0
1 7
2.5
";
    let (grid, atoms) = read_cube(negative_atoms).unwrap();
    assert_eq!(atoms.len(), 1);
    assert_eq!(grid.data, vec![2.5]);
}
