//! Job-script syntax and failure-output validation (Task 24.12.3).

#![cfg(unix)]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use xtalforge_engines::job::{JobOptions, Scheduler, detect_failure, scheduler_script};
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn scheduler(name: &str) -> Scheduler {
    match name {
        "slurm" => Scheduler::Slurm,
        "pbs" => Scheduler::Pbs,
        other => panic!("unknown scheduler {other}"),
    }
}

fn bash_syntax(script: &str, name: &str) -> i32 {
    let path = std::env::temp_dir().join(format!("xtalforge-job-{}-{name}.sh", std::process::id()));
    fs::write(&path, script).unwrap();
    let status = Command::new("bash")
        .arg("-n")
        .arg(&path)
        .status()
        .expect("bash -n");
    let _ = fs::remove_file(&path);
    status.code().unwrap_or(-1)
}

#[test]
fn scheduler_scripts_pass_shellcheck_and_parse_as_bash() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/engine_jobs.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let shellcheck = repository.join(".venv/bin/shellcheck");
    let mut scripts = 0usize;
    let mut failures = 0usize;
    for case in &reference.cases {
        match case["kind"].as_str().unwrap() {
            "script" => {
                let name = case["name"].as_str().unwrap();
                let scheduler = scheduler(case["scheduler"].as_str().unwrap());
                let command = case["command"].as_str().unwrap();
                let options = JobOptions {
                    queue: case["queue"].as_str().unwrap().to_owned(),
                    nodes: case["nodes"].as_u64().unwrap() as usize,
                    walltime: case["walltime"].as_str().unwrap().to_owned(),
                    ..JobOptions::new(scheduler, command)
                };
                let script = scheduler_script(&options).unwrap();
                assert_eq!(
                    script,
                    case["script"].as_str().unwrap(),
                    "{name}: script text"
                );
                assert_eq!(
                    case["shellcheck_exit"].as_i64(),
                    Some(0),
                    "{name}: fixture shellcheck"
                );
                assert_eq!(
                    case["bash_syntax_exit"].as_i64(),
                    Some(0),
                    "{name}: fixture bash -n"
                );
                assert_eq!(
                    case["shellcheck_output"].as_str(),
                    Some(""),
                    "{name}: fixture shellcheck output"
                );
                assert_eq!(bash_syntax(&script, name), 0, "{name}: bash -n");
                if shellcheck.is_file() {
                    let path = std::env::temp_dir().join(format!(
                        "xtalforge-job-{}-{name}-check.sh",
                        std::process::id()
                    ));
                    fs::write(&path, &script).unwrap();
                    let output = Command::new(&shellcheck)
                        .args(["-s", "bash"])
                        .arg(&path)
                        .output()
                        .expect("shellcheck");
                    let _ = fs::remove_file(&path);
                    assert!(
                        output.status.success(),
                        "{name}: shellcheck failed: {}",
                        String::from_utf8_lossy(&output.stderr)
                    );
                    assert!(
                        output.stdout.is_empty() && output.stderr.is_empty(),
                        "{name}: shellcheck produced diagnostics"
                    );
                }
                scripts += 1;
            }
            "failure" => {
                let name = case["name"].as_str().unwrap();
                let detected = detect_failure(case["text"].as_str().unwrap());
                match case["expected_code"].as_str() {
                    Some(expected) => {
                        let pattern = detected.unwrap_or_else(|| panic!("{name}: not detected"));
                        assert_eq!(pattern.code, expected, "{name}: failure code");
                        assert!(!pattern.action.is_empty(), "{name}: corrective action");
                    }
                    None => assert!(detected.is_none(), "{name}: false positive {detected:?}"),
                }
                let input = repository.join(case["input"].as_str().unwrap());
                assert_eq!(
                    fs::read_to_string(input).unwrap(),
                    case["text"].as_str().unwrap(),
                    "{name}: recorded input text"
                );
                failures += 1;
            }
            other => panic!("unknown engine-job case {other}"),
        }
    }
    assert_eq!(scripts, 2);
    assert_eq!(failures, 6);
}
