//! CLI IR, Born-charge IR and Raman spectra (Tasks 24.10.5/24.10.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::io::Write;
use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, record};

const WATER: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/molecules/water.xyz"
);

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn document(output: &Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

fn write_temp(name: &str, text: &str) -> std::path::PathBuf {
    let path = std::env::temp_dir().join(format!(
        "xtalforge-spectra-{name}-{}.txt",
        std::process::id()
    ));
    let mut file = std::fs::File::create(&path).unwrap();
    file.write_all(text.as_bytes()).unwrap();
    path
}

#[test]
fn cli_ir_born_and_raman_spectra_are_physical() {
    let ir = document(&run(&["--json", "ff", "ir", WATER]));
    let peaks = ir["peaks"].as_array().unwrap();
    assert_eq!(peaks.len(), 3);
    for peak in peaks {
        assert!(peak["frequency"].as_f64().unwrap().is_finite());
        assert!(peak["intensity"].as_f64().unwrap() >= 0.0);
    }
    assert!(!ir["points"].as_array().unwrap().is_empty());

    let born_path = write_temp(
        "born",
        "1 -0.8 0 0 0 -0.8 0 0 0 -0.8\n\
         2 0.4 0 0 0 0.4 0 0 0 0.4\n\
         3 0.4 0 0 0 0.4 0 0 0 0.4\n",
    );
    let born = document(&run(&[
        "--json",
        "ff",
        "ir-born",
        WATER,
        "--born",
        born_path.to_str().unwrap(),
    ]));
    let born_peaks = born["peaks"].as_array().unwrap();
    assert_eq!(born_peaks.len(), 3);
    for peak in born_peaks {
        assert!(peak["intensity"].as_f64().unwrap() >= 0.0);
    }
    assert!(!born["points"].as_array().unwrap().is_empty());

    let raman_path = write_temp(
        "raman",
        "1 1 0 0 0 1 0 0 0 1\n\
         2 2 0 0 0 2 0 0 0 2\n\
         3 3 0 0 0 3 0 0 0 3\n",
    );
    let raman = document(&run(&[
        "--json",
        "ff",
        "raman",
        WATER,
        "--tensors",
        raman_path.to_str().unwrap(),
    ]));
    let raman_peaks = raman["peaks"].as_array().unwrap();
    assert_eq!(raman_peaks.len(), 3);
    for peak in raman_peaks {
        assert!(peak["activity"].as_f64().unwrap() > 0.0);
    }
    assert!(!raman["points"].as_array().unwrap().is_empty());

    let selection = document(&run(&["--json", "ff", "selection", WATER]));
    assert_eq!(selection["point_group"], "C2v");
    assert_eq!(selection["ir_active"].as_f64(), Some(3.0));
    assert_eq!(selection["raman_active"].as_f64(), Some(3.0));
    assert_eq!(selection["activities"].as_array().unwrap().len(), 3);
    assert_eq!(selection["mutual_exclusion"].as_bool(), Some(false));

    let _ = std::fs::remove_file(born_path);
    let _ = std::fs::remove_file(raman_path);
    let _ = record(Measurement::new(
        "ff_ir",
        "water IR through the CLI",
        "L0",
        "three positive-intensity modes",
        "mode_count_error",
        0.0,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "ff_ir-born",
        "water Born-charge IR through the CLI",
        "L0",
        "three positive-intensity modes",
        "mode_count_error",
        0.0,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "ff_selection",
        "water selection rules through the CLI",
        "L1",
        "C2v 3 IR and 3 Raman modes",
        "mode_count_error",
        0.0,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "ff_raman",
        "water Raman through the CLI",
        "L0",
        "three positive-activity modes",
        "mode_count_error",
        0.0,
        1e-6,
    ));
}
