//! Integration tests for the symmetry command surface (Task 2.1-2.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::io::Write;
use std::path::Path;
use std::process::{Command, Output, Stdio};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn run_with_stdin(args: &[&str], input: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("the CLI binary must start");
    child
        .stdin
        .take()
        .expect("stdin must be piped")
        .write_all(input.as_bytes())
        .expect("stdin must accept the input");
    child.wait_with_output().expect("the CLI binary must run")
}

#[test]
fn symmetry_detect_reports_the_space_group() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&[
        "--json",
        "symmetry",
        "detect",
        &path.to_string_lossy(),
        "--symprec",
        "0.001",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert_eq!(value["number"], 227);
    assert_eq!(value["hall_number"], 525);
    assert_eq!(
        value["operations"].as_array().expect("operations").len(),
        192
    );
}

#[test]
fn spacegroup_show_and_list() {
    let output = run(&["--json", "spacegroup", "show", "225"]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert_eq!(value["number"], 225);
    assert_eq!(value["point_group"], "m-3m");
    assert_eq!(value["bravais"], "cF");
    assert_eq!(
        value["operations"].as_array().expect("operations").len(),
        192
    );
    assert_eq!(value["wyckoffs"].as_array().expect("wyckoffs").len(), 12);
    assert!(
        !value["reflection_conditions"]["absent"]
            .as_array()
            .expect("absences")
            .is_empty()
    );

    let output = run(&[
        "--json",
        "spacegroup",
        "list",
        "--system",
        "cubic",
        "--centering",
        "F",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    let items = value.as_array().expect("array");
    assert!(!items.is_empty());
    assert!(items.iter().all(|item| item["centering"] == "F"));

    let output = run(&["--json", "spacegroup", "search", "Fd"]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert!(
        value
            .as_array()
            .expect("array")
            .iter()
            .any(|item| item["number"] == 227)
    );
}

#[test]
fn symmetry_p1_and_asymmetrize() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&["--json", "symmetry", "p1", &path.to_string_lossy()]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        8
    );
    assert_eq!(value["structure"]["hall"], "P 1");

    let output = run(&[
        "--json",
        "symmetry",
        "asymmetrize",
        &path.to_string_lossy(),
        "--symprec",
        "0.001",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        1
    );
    assert_eq!(value["structure"]["hall"], "F 4d 2 3 -1d");
}

#[test]
fn symmetry_set_impose() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&[
        "--json",
        "symmetry",
        "asymmetrize",
        &path.to_string_lossy(),
        "--symprec",
        "0.001",
    ]);
    assert!(output.status.success());
    let asymmetric = String::from_utf8(output.stdout).expect("UTF-8");
    let document: serde_json::Value = serde_json::from_str(&asymmetric).expect("JSON");
    let structure = serde_json::to_string(&document["structure"]).expect("structure");
    let output = run_with_stdin(
        &[
            "--json",
            "symmetry",
            "set",
            "-",
            "227",
            "--mode",
            "reinterpret",
        ],
        &structure,
    );
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert_eq!(value["sites"].as_array().expect("sites").len(), 1);
}

#[test]
fn symmetry_subgroups_and_lowering() {
    let output = run(&["--json", "symmetry", "subgroups", "525"]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    let groups = value.as_array().expect("array");
    let maximal = groups
        .iter()
        .filter(|group| group["depth"] == 1 && group["index"].as_u64().unwrap_or(0) > 1)
        .collect::<Vec<_>>();
    let mut indices = maximal
        .iter()
        .map(|group| group["index"].as_u64().unwrap())
        .collect::<Vec<_>>();
    indices.sort_unstable();
    assert_eq!(indices, vec![2, 2, 2, 3, 4]);
    let mut numbers = maximal
        .iter()
        .map(|group| group["subgroup_number"].as_u64().unwrap())
        .collect::<Vec<_>>();
    numbers.sort_unstable();
    assert_eq!(numbers, vec![141, 166, 203, 210, 216]);

    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&[
        "--json",
        "symmetry",
        "lower",
        &path.to_string_lossy(),
        "216",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("stdout must be JSON");
    assert_eq!(value["structure"]["hall"], "F -4 2 3");

    let tetragonal = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/reference/symmetry/lowering/tetragonal.cif"),
    )
    .expect("tetragonal fixture");
    let detected = run_with_stdin(
        &["--json", "symmetry", "detect", "-", "--symprec", "0.001"],
        &tetragonal,
    );
    assert!(detected.status.success());
    let detected: serde_json::Value =
        serde_json::from_slice(&detected.stdout).expect("stdout must be JSON");
    assert_eq!(detected["number"], 123);
    let lowered = run_with_stdin(
        &[
            "--json",
            "symmetry",
            "lower",
            "-",
            "123",
            "--tolerance",
            "0.001",
        ],
        &tetragonal,
    );
    assert!(lowered.status.success());
    let lowered: serde_json::Value =
        serde_json::from_slice(&lowered.stdout).expect("stdout must be JSON");
    assert_eq!(lowered["structure"]["hall"], "-P 4 2");
}

#[test]
fn symmetry_analysis_commands() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let path = path.to_string_lossy();

    let output = run(&[
        "--json",
        "symmetry",
        "standardize",
        &path,
        "--symprec",
        "0.001",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        1
    );

    let output = run(&["--json", "symmetry", "primitive", &path]);
    assert!(output.status.success());

    let output = run(&[
        "--json",
        "symmetry",
        "reduce",
        &path,
        "--algorithm",
        "niggli",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(value["structure"]["lattice"].is_array());

    let output = run(&["--json", "symmetry", "wyckoff", &path, "--symprec", "0.001"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(
        value
            .as_array()
            .expect("array")
            .iter()
            .all(|item| item["letter"] == "a")
    );

    let output = run(&["--json", "symmetry", "brillouin", &path]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["faces"].as_array().expect("faces").len(), 14);
    assert_eq!(value["vertices"].as_array().expect("vertices").len(), 24);

    let alumina = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/materials/al2o3.cif")
        .to_string_lossy()
        .to_string();
    let output = run(&["--json", "symmetry", "brillouin", &alumina]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["faces"].as_array().expect("faces").len(), 14);
    assert_eq!(value["vertices"].as_array().expect("vertices").len(), 24);
    let output = run(&["--json", "symmetry", "kpath", &alumina]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["bravais"], "hR");
    assert!(value["special_points"]["B"].is_array());

    let centered = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/reference/symmetry/brillouin/oC.cif")
        .to_string_lossy()
        .to_string();
    let output = run(&["--json", "symmetry", "kpath", &centered]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["bravais"], "oC");

    let output = run(&["--json", "symmetry", "scan", &path]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    let ranges = value.as_array().expect("array");
    assert_eq!(ranges.len(), 1);
    assert_eq!(ranges[0]["number"], 227);
    assert_eq!(ranges[0]["hall_number"], 525);

    let output = run(&["--json", "symmetry", "diagnose", &path, "227"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(value["max_displacement"].as_f64().expect("max") < 1e-6);
    assert_eq!(value["atoms"].as_array().expect("atoms").len(), 8);

    let magnetic = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/external/magndata/0.1000.mcif")
        .to_string_lossy()
        .to_string();
    let output = run(&["--json", "symmetry", "magnetic", &magnetic]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["bns_number"], "4.9");
    assert_eq!(value["uni_number"], 16);
    assert_eq!(value["operations"].as_array().expect("operations").len(), 4);
}

#[test]
fn layer_and_molecular_commands() {
    let repository = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let hbn = repository
        .join("tests/reference/symmetry/layers/hbn.cif")
        .to_string_lossy()
        .to_string();
    let output = run(&["--json", "symmetry", "layer", &hbn]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["number"], 78);

    let c60 = repository
        .join("tests/materials/molecules/c60.xyz")
        .to_string_lossy()
        .to_string();
    let output = run(&[
        "--json",
        "symmetry",
        "pointgroup",
        &c60,
        "--tolerance",
        "0.3",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["schoenflies"], "Ih");
    assert_eq!(value["order"], 120);

    for (name, symbol, inversion) in [("co2", "D*h", true), ("hcn", "C*v", false)] {
        let path = repository
            .join(format!("tests/materials/molecules/cccbdb/{name}.xyz"))
            .to_string_lossy()
            .to_string();
        let output = run(&[
            "--json",
            "symmetry",
            "pointgroup",
            &path,
            "--tolerance",
            "0.3",
        ]);
        assert!(output.status.success());
        let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
        assert_eq!(value["schoenflies"], symbol);
        assert_eq!(value["order"], 0);
        assert_eq!(value["has_inversion"], inversion);
    }

    let output = run(&["--json", "generate", "layer-groups"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value.as_array().expect("array").len(), 80);
}

#[test]
fn the_angle_tol_alias_warns_once_on_stderr() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let path_text = path.to_string_lossy().to_string();
    for alias in ["--angle-tol", "--angle-tol=1.0"] {
        let output = if alias == "--angle-tol" {
            run(&[
                "symmetry",
                "detect",
                &path_text,
                "--symprec",
                "0.001",
                "--angle-tol",
                "1.0",
            ])
        } else {
            run(&[
                "symmetry",
                "detect",
                &path_text,
                "--symprec",
                "0.001",
                alias,
            ])
        };
        assert!(
            output.status.success(),
            "stderr: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(
            stderr.matches("warning[deprecated_angle_tol]").count(),
            1,
            "stderr: {stderr}"
        );
    }
}

#[test]
fn the_angle_tolerance_name_does_not_warn() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&[
        "symmetry",
        "detect",
        &path.to_string_lossy(),
        "--symprec",
        "0.001",
        "--angle-tolerance",
        "1.0",
    ]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        !stderr.contains("deprecated"),
        "unexpected deprecation warning: {stderr}"
    );
}
