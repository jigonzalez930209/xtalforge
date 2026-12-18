//! CLI feature validation commands (Phase 24).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

const SI: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Si.cif"
);
const ZNO: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/materials/zno.cif");
const QUARTZ: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/quartz.cif"
);
const ALLOY: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/alloy_fcc_binary.cif"
);

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn first_json(output: Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).expect("stdout");
    serde_json::from_str(text.lines().next().expect("first line")).expect("first JSON")
}

fn json(output: Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("stdout must be JSON")
}

#[test]
fn feature_validation_commands_run() {
    let rdf = json(run(&[
        "--json", "features", "rdf", SI, "--rmax", "5", "--bin", "0.1",
    ]));
    assert!(rdf["rdf"].is_object());
    assert!(rdf["angles"].is_object());

    let fingerprint = json(run(&["--json", "features", "fingerprint", SI, SI]));
    assert!(
        fingerprint["similarity"]
            .as_f64()
            .is_some_and(|value| value > 0.999)
    );

    let terminations = first_json(run(&[
        "--json",
        "features",
        "terminations",
        SI,
        "--hkl",
        "1,0,0",
    ]));
    assert!(terminations["n_terminations"].as_u64().unwrap_or(0) > 0);
    assert!(terminations["terminations"].is_array());

    let zno_terminations = first_json(run(&[
        "--json",
        "features",
        "terminations",
        ZNO,
        "--hkl",
        "1,1,0",
    ]));
    assert_eq!(zno_terminations["n_terminations"], 1);
    let zno_shift = zno_terminations["terminations"][0]["shift"]
        .as_f64()
        .unwrap_or(0.0);
    assert!((zno_shift - 0.5).abs() < 1e-3, "{zno_shift}");
    let quartz_terminations = first_json(run(&[
        "--json",
        "features",
        "terminations",
        QUARTZ,
        "--hkl",
        "1,0,0",
    ]));
    assert_eq!(quartz_terminations["n_terminations"], 9);

    let matches = json(run(&[
        "--json",
        "features",
        "lattice-match",
        SI,
        SI,
        "--max-index",
        "1",
    ]));
    assert!(matches.as_array().is_some_and(|items| !items.is_empty()));

    let edited = json(run(&[
        "--json",
        "features",
        "edit",
        SI,
        "--replace",
        "0:Ge",
    ]));
    assert!(edited["structure"]["sites"].is_array());

    let directory = std::env::temp_dir().join(format!("xtalforge-features-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir_all(&directory).expect("temp dir");
    let slab = directory.join("slab.cif");
    std::fs::write(
        &slab,
        "data_slab\n_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
         Pt1 Pt 0.1 0.1 0.6 1\nPt2 Pt 0.6 0.1 0.6 1\nO1 O 0.1 0.1 0.3 1\n",
    )
    .expect("slab");
    let adsorption = json(run(&[
        "--json",
        "features",
        "adsorption",
        slab.to_str().expect("utf8"),
    ]));
    let sites = adsorption.as_array().expect("adsorption sites");
    assert_eq!(sites.len(), 6);
    let top = sites.iter().filter(|site| site["kind"] == "top").count();
    let bridge = sites.iter().filter(|site| site["kind"] == "bridge").count();
    let hollow = sites.iter().filter(|site| site["kind"] == "hollow").count();
    assert_eq!((top, bridge, hollow), (2, 4, 0));

    let stacked = first_json(run(&[
        "--json",
        "features",
        "stack",
        slab.to_str().expect("utf8"),
        slab.to_str().expect("utf8"),
    ]));
    assert_eq!(stacked["n_atoms"], 6);
    assert_eq!(stacked["gap"], 2.0);
    assert_eq!(stacked["strain"], 0.0);
    assert_eq!(stacked["vacuum"], 15.0);

    let sqs = directory.join("sqs.cif");
    std::fs::write(
        &sqs,
        "data_sqs\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
         Zn1 Zn 0 0 0 0.5\nO1 O 0 0 0 0.5\n",
    )
    .expect("sqs");
    let sqs = first_json(run(&[
        "--json",
        "features",
        "sqs",
        sqs.to_str().expect("utf8"),
        "--supercell",
        "2,2,2",
    ]));
    assert_eq!(sqs["n_atoms"], 8);

    let multi_sqs = directory.join("multi-sqs.cif");
    std::fs::write(
        &multi_sqs,
        "data_sqs\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n\
         _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n\
         Na1 Na 0 0 0 0.5\nK1 K 0 0 0 0.5\nCli Cl 0.5 0.5 0.5 0.5\n\
         Br1 Br 0.5 0.5 0.5 0.5\n",
    )
    .expect("multi sqs");
    let multi = first_json(run(&[
        "--json",
        "features",
        "sqs",
        multi_sqs.to_str().expect("utf8"),
        "--multicomponent",
        "--supercell",
        "2,1,1",
        "--seed",
        "17",
        "--iterations",
        "200",
    ]));
    assert_eq!(multi["n_atoms"], 4);
    assert_eq!(multi["assignment"].as_array().map(Vec::len), Some(4));
    assert_eq!(multi["species"].as_array().map(Vec::len), Some(4));
    assert!(
        multi["pair_shells"]
            .as_array()
            .is_some_and(|items| !items.is_empty())
    );

    let hull = directory.join("hull.json");
    std::fs::write(
        &hull,
        r#"[{"name":"a","composition":{"Si":1},"energy":0.0},
           {"name":"b","composition":{"Si":2},"energy":0.5}]"#,
    )
    .expect("hull");
    let hull = json(run(&[
        "--json",
        "features",
        "hull",
        hull.to_str().expect("utf8"),
    ]));
    assert_eq!(hull["points"].as_array().map(Vec::len), Some(2));

    let vacancies = first_json(run(&[
        "--json",
        "features",
        "vacancies",
        SI,
        "--min-image",
        "8",
    ]));
    assert_eq!(vacancies["defects"].as_array().map(Vec::len), Some(1));
    let substitutions = first_json(run(&[
        "--json",
        "features",
        "substitutions",
        SI,
        "Ge",
        "--min-image",
        "8",
    ]));
    assert_eq!(substitutions["defects"].as_array().map(Vec::len), Some(1));
    let interstitials = json(run(&[
        "--json",
        "features",
        "interstitials",
        SI,
        "H",
        "--min-image",
        "8",
    ]));
    assert_eq!(interstitials.as_array().map(Vec::len), Some(2));

    let orderings = first_json(run(&[
        "--json",
        "features",
        "orderings",
        directory.join("sqs.cif").to_str().expect("utf8"),
        "--supercell",
        "2,1,1",
        "--max-orderings",
        "8",
    ]));
    assert_eq!(orderings["n_orderings"], 1);

    let part_derivatives = json(run(&[
        "--json",
        "features",
        "derivatives",
        ALLOY,
        "--max-index",
        "3",
        "--max",
        "100",
        "--mode",
        "part",
    ]));
    assert_eq!(
        part_derivatives.as_array().map(Vec::len),
        Some(5),
        "fcc binary part counts 0+2+3"
    );
    assert!(
        !run(&["features", "derivatives", ALLOY, "--mode", "unknown",])
            .status
            .success()
    );

    let elastic = json(run(&["--json", "features", "elastic", SI]));
    assert_eq!(elastic["stiffness"].as_array().map(Vec::len), Some(6));
    assert_eq!(elastic["evaluations"], 4);
    assert_eq!(elastic["born_stability"]["stable"], true);
    assert!(elastic["universal_anisotropy"].as_f64().is_some());
    let full = json(run(&[
        "--json",
        "features",
        "elastic",
        SI,
        "--no-symmetry-reduce",
    ]));
    assert_eq!(full["evaluations"], 12);
    let relaxed = json(run(&[
        "--json",
        "features",
        "elastic",
        SI,
        "--relax-ions",
        "--max-steps",
        "5",
        "--force-tolerance",
        "0.5",
    ]));
    assert_eq!(relaxed["evaluations"], 4);
    let _ = std::fs::remove_dir_all(&directory);
}
