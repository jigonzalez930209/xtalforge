//! Integration tests for the Phase 10 MOF commands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

const SILICON: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Si.cif"
);
const MOF5: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/prepared/MOF-5.cif"
);
const ADATOQ: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/external/core_mof/ADATOQ_clean_pacman.cif"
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
fn mof_check_reports_findings() {
    let value = json(run(&["--json", "mof", "check", SILICON]));
    assert!(value["findings"].is_array());
    assert!(value["counts"].is_object());
}

#[test]
fn mof_pores_returns_native_descriptors() {
    let value = json(run(&[
        "--json",
        "mof",
        "pores",
        SILICON,
        "--spacing",
        "1.5",
    ]));
    assert!(value["descriptors"]["pld"].is_number());
    assert_eq!(
        value["descriptors"]["pld"],
        value["descriptors"]["pld_voxel"]
    );
    assert!(value["descriptors"]["lcd"].is_number());
    for field in ["di", "df", "dif"] {
        assert!(value["descriptors"][field].is_number(), "missing {field}");
    }
    for field in [
        "mc_asa_m2_g",
        "mc_asa_m2_cm3",
        "mc_accessible_volume",
        "mc_void_fraction",
        "mc_probe_occupiable_volume",
        "mc_pov_per_mass",
    ] {
        assert!(
            value["descriptors"][field]
                .as_f64()
                .is_some_and(f64::is_finite),
            "missing {field}"
        );
    }
    assert!(
        (0..=3).contains(
            &value["descriptors"]["zeo_channel_dimension"]
                .as_u64()
                .expect("zeo channel dimension")
        )
    );
    assert!(value["descriptors"]["channel_dimension"].is_number());
}

#[test]
fn mof_deconstruct_returns_a_net() {
    let value = json(run(&["--json", "mof", "deconstruct", SILICON]));
    assert!(value["units"].is_array());
    assert!(value["net"]["nodes"].is_array());
}

#[test]
fn mof_adsorption_guests_are_listed() {
    let value = json(run(&["--json", "mof", "adsorption", "guests"]));
    let names: Vec<&str> = value
        .as_array()
        .expect("list")
        .iter()
        .filter_map(|entry| entry["name"].as_str())
        .collect();
    assert!(names.contains(&"CO2"));
    assert!(names.contains(&"H2O"));
}

#[test]
fn mof_widom_is_finite() {
    let value = json(run(&[
        "--json",
        "mof",
        "adsorption",
        "widom",
        SILICON,
        "--samples",
        "20",
        "--guest",
        "CO2",
    ]));
    assert!(value["henry"].as_f64().is_some_and(f64::is_finite));
}

#[test]
fn mof_identity_descriptors_and_edits_run() {
    let descriptors = json(run(&["--json", "mof", "descriptors", SILICON]));
    assert_eq!(descriptors["formula"], "Si8");
    let balance = json(run(&["--json", "mof", "charge-balance", MOF5]));
    assert!(balance["metals"].as_array().is_some());
    let disorder = first_json(run(&["--json", "mof", "disorder-resolve", SILICON]));
    assert_eq!(disorder["formula"], "Si8");
    let identity = json(run(&["--json", "mof", "mofid", SILICON]));
    assert!(
        identity["mofid"]
            .as_str()
            .is_some_and(|value| value.starts_with("MOFid:"))
    );
    let open = json(run(&["--json", "mof", "open-metal-sites", MOF5]));
    assert!(open.as_array().is_some());
    let core = json(run(&[
        "--json",
        "mof",
        "open-metal-sites",
        ADATOQ,
        "--criterion",
        "core",
    ]));
    assert!(
        core.as_array()
            .is_some_and(|sites| sites.iter().any(|site| site["element"] == "Ag"))
    );
    let invalid = run(&[
        "--json",
        "mof",
        "open-metal-sites",
        ADATOQ,
        "--criterion",
        "unknown",
    ]);
    assert!(!invalid.status.success());
    let cleaned = first_json(run(&["--json", "mof", "solvent-remove", SILICON]));
    assert!(cleaned["structure"]["sites"].is_array());
}

#[test]
fn mof_database_fetch_uses_cached_archives_and_checks_digests() {
    let root = std::env::temp_dir().join(format!("xtalforge-mof-fetch-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("cache directory");
    let path = root.to_string_lossy().into_owned();
    let digest = "0eb3e36bfb24dcd9bb1d1bece1531216b59539a8fde17ee80224af0653c92aa3";
    std::fs::write(root.join("core-mof.zip"), b"archive").expect("core cache");

    let value = json(run(&[
        "--json",
        "mof",
        "database",
        "fetch",
        "https://example.invalid/core.zip",
        "--cache",
        &path,
        "--offline",
        "--sha256",
        digest,
    ]));
    assert_eq!(value["from_cache"], true);
    assert_eq!(value["bytes"], 7);
    assert_eq!(value["sha256"], digest);
    assert!(
        value["path"]
            .as_str()
            .is_some_and(|target| target.ends_with("core-mof.zip"))
    );

    std::fs::write(root.join("qmof.zip"), b"archive").expect("qmof cache");
    let value = json(run(&[
        "--json",
        "mof",
        "database",
        "fetch",
        "https://example.invalid/qmof.zip",
        "--cache",
        &path,
        "--offline",
        "--sha256",
        digest,
        "--kind",
        "qmof",
    ]));
    assert_eq!(value["from_cache"], true);
    assert!(
        value["path"]
            .as_str()
            .is_some_and(|target| target.ends_with("qmof.zip"))
    );

    let output = run(&[
        "--json",
        "mof",
        "database",
        "fetch",
        "https://example.invalid/core.zip",
        "--cache",
        &path,
        "--offline",
        "--sha256",
        &"0".repeat(64),
    ]);
    assert!(!output.status.success());
    let error: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert_eq!(error["error"]["code"], "invalid_input");
    assert_eq!(error["error"]["category"], "input");
    assert!(
        error["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("SHA-256 mismatch")),
        "{error}"
    );
    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn mof_modifications_adsorption_and_deduplication_run() {
    let root = std::env::temp_dir().join(format!("xtalforge-mof-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("temp dir");
    let path = |name: &str| root.join(name).to_string_lossy().to_string();

    for (name, args) in [
        (
            "functionalized.cif",
            vec![
                "--json",
                "mof",
                "modify",
                "functionalize",
                MOF5,
                "--group",
                "amino",
                "--fraction",
                "0.1",
                "--out",
            ],
        ),
        (
            "interpenetrated.cif",
            vec![
                "--json",
                "mof",
                "modify",
                "interpenetrate",
                MOF5,
                "--folds",
                "2",
                "--out",
            ],
        ),
        (
            "stacked.cif",
            vec![
                "--json",
                "mof",
                "modify",
                "stack-layers",
                MOF5,
                "--layers",
                "2",
                "--out",
            ],
        ),
        (
            "mixed.cif",
            vec![
                "--json",
                "mof",
                "modify",
                "mixed",
                MOF5,
                "--map",
                "Zn:Co",
                "--ordered",
                "--out",
            ],
        ),
        (
            "defects.cif",
            vec![
                "--json",
                "mof",
                "modify",
                "defects",
                MOF5,
                "--linker-fraction",
                "0",
                "--cluster-fraction",
                "0",
                "--out",
            ],
        ),
    ] {
        let target = path(name);
        let mut command = args;
        command.push(&target);
        let output = run(&command);
        assert!(
            output.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&output.stderr)
        );
        assert!(root.join(name).exists(), "{name} was not written");
    }

    let force_field = json(run(&["--json", "mof", "adsorption", "force-field", MOF5]));
    assert!(
        force_field["hosts"]
            .as_array()
            .is_some_and(|hosts| !hosts.is_empty())
    );
    let raspa_dir = path("raspa");
    let raspa = run(&[
        "--json",
        "mof",
        "adsorption",
        "raspa",
        MOF5,
        "--dir",
        &raspa_dir,
    ]);
    assert!(raspa.status.success());
    assert!(root.join("raspa").exists());

    let groups = json(run(&[
        "--json",
        "mof",
        "database",
        "deduplicate",
        MOF5,
        MOF5,
    ]));
    assert_eq!(groups, serde_json::json!([[0, 1]]));
    let _ = std::fs::remove_dir_all(&root);
}
