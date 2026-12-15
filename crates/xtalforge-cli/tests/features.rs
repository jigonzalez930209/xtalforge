//! Integration tests for the Phase 9 CLI commands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

const SILICON: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/silicon.poscar");
const SILICON_CIF: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Si.cif"
);
const SILICON_CONVENTIONAL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/variants/si/conventional.cif"
);
const ANATASE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/anatase.cif"
);
const RUTILE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/rutile.cif"
);
const NACL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/nacl.cif"
);
const IRON: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Fe.cif"
);
const MAGNETITE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/fe3o4.cif"
);
const MAGNESIUM: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/materials/mg.cif");
const EDIT_SCRIPT: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/edit_script.json"
);
const SI_PRIMITIVE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/variants/si/primitive.cif"
);
const SI_ORIGIN: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/variants/si/origin_shift.cif"
);

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn json(output: Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("stdout must be JSON")
}

fn first_json(output: Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).expect("stdout text");
    let line = text.lines().next().expect("a JSON line");
    serde_json::from_str(line).expect("the first line must be JSON")
}

#[test]
fn compare_reports_a_match() {
    let value = json(run(&["--json", "compare", SILICON, SILICON]));
    assert_eq!(value["matched"], true);
    assert!(value["rms"].as_f64().unwrap_or(1.0) < 1e-6);
}

#[test]
fn compare_accepts_a_conventional_variant() {
    let value = json(run(&[
        "--json",
        "compare",
        SILICON_CIF,
        SILICON_CONVENTIONAL,
    ]));
    assert_eq!(value["matched"], true);
    assert!(value["rms"].as_f64().unwrap_or(1.0) < 1e-6);
}

#[test]
fn compare_rejects_a_polymorph() {
    let value = json(run(&["--json", "compare", ANATASE, RUTILE]));
    assert_eq!(value["matched"], false);
}

#[test]
fn group_puts_equal_structures_in_one_class() {
    let value = json(run(&["--json", "group", SILICON, SILICON]));
    assert_eq!(value["n_groups"], 1);
    assert_eq!(value["n_structures"], 2);
}

#[test]
fn group_separates_silicon_from_salt() {
    let value = json(run(&[
        "--json",
        "group",
        SILICON_CIF,
        SILICON_CONVENTIONAL,
        NACL,
    ]));
    assert_eq!(value["n_groups"], 2);
    assert_eq!(value["groups"], serde_json::json!([[0, 1], [2]]));
}

#[test]
fn deform_scales_the_cell() {
    let value = json(run(&["--json", "deform", SILICON, "--volume", "200"]));
    assert_eq!(value["schema_version"], 1);
    assert_eq!(
        value["structure"]["sites"].as_array().map(Vec::len),
        Some(2)
    );
    let matrix = value["structure"]["lattice"].as_array().unwrap();
    let rows = matrix
        .iter()
        .map(|row| {
            let row = row.as_array().unwrap();
            [
                row[0].as_f64().unwrap(),
                row[1].as_f64().unwrap(),
                row[2].as_f64().unwrap(),
            ]
        })
        .collect::<Vec<_>>();
    let volume = rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
        - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
        + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0]);
    assert!((volume - 200.0).abs() <= 1e-9, "volume {volume}");
}

#[test]
fn features_rattle_is_deterministic_and_reports_the_rms() {
    let first = first_json(run(&[
        "--json",
        "features",
        "rattle",
        SILICON,
        "--amplitude",
        "0.02",
        "--seed",
        "11",
    ]));
    let second = first_json(run(&[
        "--json",
        "features",
        "rattle",
        SILICON,
        "--amplitude",
        "0.02",
        "--seed",
        "11",
    ]));
    assert_eq!(first["n_atoms"], 2);
    assert_eq!(first["rms_displacement"], second["rms_displacement"]);
    assert_eq!(first["max_displacement"], second["max_displacement"]);
    let rms = first["rms_displacement"].as_f64().unwrap();
    let max = first["max_displacement"].as_f64().unwrap();
    assert!(rms <= max);
}

fn interpolate_fixture() -> serde_json::Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../tests/reference/core/interpolate.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn cif_from_case(case: &serde_json::Value, coordinates: &serde_json::Value) -> String {
    let parameters = case["parameters"].as_array().unwrap();
    let mut lines = vec![
        "data_case".to_owned(),
        format!("_cell_length_a {}", parameters[0]),
        format!("_cell_length_b {}", parameters[1]),
        format!("_cell_length_c {}", parameters[2]),
        format!("_cell_angle_alpha {}", parameters[3]),
        format!("_cell_angle_beta {}", parameters[4]),
        format!("_cell_angle_gamma {}", parameters[5]),
        "_symmetry_space_group_name_H-M 'P 1'".to_owned(),
        "loop_".to_owned(),
        "_atom_site_label".to_owned(),
        "_atom_site_type_symbol".to_owned(),
        "_atom_site_fract_x".to_owned(),
        "_atom_site_fract_y".to_owned(),
        "_atom_site_fract_z".to_owned(),
    ];
    for (index, (element, frac)) in case["elements"]
        .as_array()
        .unwrap()
        .iter()
        .zip(coordinates.as_array().unwrap())
        .enumerate()
    {
        let element = element.as_str().unwrap();
        let frac = frac.as_array().unwrap();
        lines.push(format!(
            "{element}{index} {element} {} {} {}",
            frac[0], frac[1], frac[2]
        ));
    }
    lines.join("\n") + "\n"
}

fn expected_cartesian(case: &serde_json::Value, frame: &serde_json::Value) -> Vec<[f64; 3]> {
    let lattice = case["lattice"].as_array().unwrap();
    let mut matrix = [[0.0; 3]; 3];
    for (row, values) in matrix.iter_mut().zip(lattice) {
        for (value, item) in row.iter_mut().zip(values.as_array().unwrap()) {
            *value = item.as_f64().unwrap();
        }
    }
    frame
        .as_array()
        .unwrap()
        .iter()
        .map(|frac| {
            let frac = frac.as_array().unwrap();
            let frac = [
                frac[0].as_f64().unwrap(),
                frac[1].as_f64().unwrap(),
                frac[2].as_f64().unwrap(),
            ];
            let mut cart = [0.0; 3];
            for (column, value) in cart.iter_mut().enumerate() {
                for (row, point) in frac.iter().enumerate() {
                    *value += point * matrix[row][column];
                }
            }
            cart
        })
        .collect()
}

fn parse_xyz_frames(text: &str) -> Vec<Vec<[f64; 3]>> {
    let mut frames = Vec::new();
    let mut lines = text.lines().peekable();
    while let Some(count) = lines.next() {
        let count: usize = count.trim().parse().unwrap();
        let _comment = lines.next().unwrap();
        let mut frame = Vec::with_capacity(count);
        for _ in 0..count {
            let parts = lines.next().unwrap().split_whitespace().collect::<Vec<_>>();
            frame.push([
                parts[1].parse().unwrap(),
                parts[2].parse().unwrap(),
                parts[3].parse().unwrap(),
            ]);
        }
        frames.push(frame);
    }
    frames
}

#[test]
fn features_interpolate_matches_the_pymatgen_frames() {
    let fixture = interpolate_fixture();
    let case = &fixture["cases"][0];
    let directory =
        std::env::temp_dir().join(format!("xtalforge-interpolate-{}", std::process::id()));
    std::fs::create_dir_all(&directory).unwrap();
    let first = directory.join("start.cif");
    let second = directory.join("end.cif");
    let output = directory.join("frames.xyz");
    std::fs::write(&first, cif_from_case(case, &case["start"])).unwrap();
    std::fs::write(&second, cif_from_case(case, &case["end"])).unwrap();
    let value = json(run(&[
        "--json",
        "features",
        "interpolate",
        &first.to_string_lossy(),
        &second.to_string_lossy(),
        "--images",
        &case["images"].as_u64().unwrap().to_string(),
        "--out",
        &output.to_string_lossy(),
        "--quiet",
    ]));
    assert_eq!(
        value["n_frames"].as_u64().unwrap(),
        case["frames"].as_array().unwrap().len() as u64
    );
    let frames = parse_xyz_frames(&std::fs::read_to_string(&output).unwrap());
    let expected = case["frames"].as_array().unwrap();
    assert_eq!(frames.len(), expected.len());
    let mut worst = 0.0_f64;
    for (frame, expected) in frames.iter().zip(expected) {
        let target = expected_cartesian(case, expected);
        for (atom, target) in frame.iter().zip(target) {
            for (value, target) in atom.iter().zip(target) {
                worst = worst.max((value - target).abs());
            }
        }
    }
    std::fs::remove_dir_all(&directory).unwrap();
    assert!(worst <= 1e-9, "worst Cartesian error {worst}");
}

#[test]
fn features_miller_lists_the_cubic_families() {
    let value = json(run(&[
        "--json",
        "features",
        "miller",
        SILICON_CIF,
        "--max-index",
        "1",
    ]));
    let indices = value.as_array().expect("list");
    assert_eq!(indices.len(), 3);
    assert!(
        indices
            .iter()
            .any(|index| index["hkl"] == serde_json::json!([1, 0, 0]))
    );
}

#[test]
fn features_miller_uses_the_reciprocal_lattice_holohedry() {
    let value = json(run(&[
        "--json",
        "features",
        "miller",
        MAGNESIUM,
        "--max-index",
        "3",
        "--symprec",
        "0.01",
    ]));
    let indices = value.as_array().expect("list");
    assert_eq!(indices.len(), 29);
    assert!(indices.iter().any(|index| {
        index["hkl"] == serde_json::json!([1, 0, 0]) && index["multiplicity"] == 6
    }));
    assert!(
        !indices
            .iter()
            .any(|index| index["hkl"] == serde_json::json!([0, 1, 0]))
    );
}

#[test]
fn features_voronoi_radii_select_the_radical_cells() {
    let value = json(run(&[
        "--json", "features", "voronoi", IRON, "--cutoff", "4", "--radii", "0.8,0.4",
    ]));
    assert_eq!(value["cells"].as_array().map(Vec::len), Some(2));
    assert!((value["total_volume"].as_f64().unwrap() - 23.526_415_870_264).abs() <= 1e-9);
    assert!(
        value["cells"]
            .as_array()
            .unwrap()
            .iter()
            .all(|cell| cell["neighbors"].as_array().map(Vec::len) == Some(14))
    );
}

#[test]
fn features_oxidation_resolves_magnetite_iron() {
    let value = json(run(&["--json", "features", "oxidation", MAGNETITE]));
    assert_eq!(value["sites"].as_array().map(Vec::len), Some(56));
    let mut ferrous = 0;
    let mut ferric = 0;
    for site in value["sites"].as_array().unwrap() {
        if site["element"] == "Fe" {
            match site["state"].as_i64() {
                Some(2) => ferrous += 1,
                Some(3) => ferric += 1,
                _ => panic!("unexpected iron state"),
            }
        }
    }
    assert_eq!(ferrous, 8);
    assert_eq!(ferric, 16);
    assert!((value["average_by_element"]["Fe"].as_f64().unwrap() - 8.0 / 3.0).abs() <= 1e-3);
}

#[test]
fn script_applies_the_declarative_command_list() {
    let value = json(run(&["--json", "script", EDIT_SCRIPT]));
    let sites = value["structure"]["sites"].as_array().expect("sites");
    assert_eq!(sites[0]["element"], "Ge");
    assert_eq!(sites[0]["frac"], serde_json::json!([0.0, 0.0, 0.0]));
    assert_eq!(sites[1]["element"], "Si");
    assert_eq!(sites[1]["frac"], serde_json::json!([0.35, 0.25, 0.25]));
}

#[test]
fn features_interpolate_returns_the_requested_frames() {
    let value = json(run(&[
        "--json",
        "features",
        "interpolate",
        SI_PRIMITIVE,
        SI_ORIGIN,
        "--images",
        "3",
    ]));
    assert_eq!(value["n_frames"], 3);
    let frames = value["frames"].as_array().expect("frames");
    assert_eq!(frames.len(), 3);
    assert_eq!(frames[0]["n_atoms"], 2);
}

#[test]
fn features_eos_fits_the_points() {
    let value = json(run(&[
        "--json", "features", "eos", "--point", "18,1", "--point", "19,0.4", "--point", "20,0",
        "--point", "21,0.5", "--point", "22,1.6",
    ]));
    let v0 = value["v0"].as_f64().expect("v0");
    assert!((18.0..22.0).contains(&v0));
}
