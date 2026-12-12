//! Johnson-Zollweg-Gubbins Lennard-Jones equation of state (Task 24.7.14).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_testkit::{Measurement, ReferenceFile, record};

const X: [f64; 32] = [
    0.8623085097507421,
    2.976218765822098,
    -8.402230115796038,
    0.1054136629203555,
    -0.8564583828174598,
    1.582759470107601,
    0.7639421948305453,
    1.753173414312048,
    2798.291772190376,
    -0.048394220260857657,
    0.9963265197721935,
    -36.98000291272493,
    20.84012299434647,
    83.05402124717285,
    -957.4799715203068,
    -147.7746229234994,
    63.98607852471505,
    16.03993673294834,
    68.05916615864377,
    -2791.293578795945,
    -6.245128304568454,
    -8116.836104958410,
    14.88735559561229,
    -10593.46754655084,
    -113.1607632802822,
    -8867.771540418822,
    -39.86982844450543,
    -4689.270299917261,
    259.3535277438717,
    -2694.523589434903,
    -721.8487631550215,
    172.1802063863269,
];
const A_TERMS: [(usize, usize, f64); 19] = [
    (0, 0, 1.0),
    (0, 1, 0.5),
    (0, 2, 0.0),
    (0, 3, -1.0),
    (0, 4, -2.0),
    (1, 5, 1.0),
    (1, 6, 0.0),
    (1, 7, -1.0),
    (1, 8, -2.0),
    (2, 9, 1.0),
    (2, 10, 0.0),
    (2, 11, -1.0),
    (3, 12, 0.0),
    (4, 13, -1.0),
    (4, 14, -2.0),
    (5, 15, -1.0),
    (6, 16, -1.0),
    (6, 17, -2.0),
    (7, 18, -2.0),
];
const B_TERMS: [(usize, usize, f64); 13] = [
    (0, 19, -2.0),
    (0, 20, -3.0),
    (1, 21, -2.0),
    (1, 22, -4.0),
    (2, 23, -2.0),
    (2, 24, -3.0),
    (3, 25, -2.0),
    (3, 26, -4.0),
    (4, 27, -2.0),
    (4, 28, -3.0),
    (5, 29, -2.0),
    (5, 30, -3.0),
    (5, 31, -4.0),
];
const GAMMA: f64 = 3.0;

fn coefficients(terms: &[(usize, usize, f64)], count: usize, temperature: f64) -> Vec<f64> {
    let mut values = vec![0.0; count];
    for (index, coefficient, power) in terms {
        values[*index] += X[*coefficient] * temperature.powf(*power);
    }
    values
}

fn pressure(density: f64, temperature: f64) -> f64 {
    let a = coefficients(&A_TERMS, 8, temperature);
    let b = coefficients(&B_TERMS, 6, temperature);
    let exp = (-GAMMA * density * density).exp();
    let mut g = vec![(1.0 - exp) / (2.0 * GAMMA)];
    for index in 1..6 {
        g.push(
            -(exp * density.powf(2.0 * index as f64) - 2.0 * index as f64 * g[index - 1])
                / (2.0 * GAMMA),
        );
    }
    let mut dg = vec![-(-2.0 * GAMMA * density * exp) / (2.0 * GAMMA)];
    for index in 1..6 {
        let power = 2.0 * index as f64;
        dg.push(
            -((-2.0 * GAMMA * density * exp) * density.powf(power)
                + power * exp * density.powf(power - 1.0)
                - power * dg[index - 1])
                / (2.0 * GAMMA),
        );
    }
    let derivative = (0..8)
        .map(|index| a[index] * density.powi(index as i32))
        .sum::<f64>()
        + (0..6).map(|index| b[index] * dg[index]).sum::<f64>();
    density * temperature + density * density * derivative
}

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/lj_eos.json")).unwrap()
}

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

#[test]
fn johnson_eos_pressures_and_critical_point_match_the_reference() {
    let reference = fixture();
    let pressure_tolerance = reference.tolerance("pressure_relative").unwrap();
    let critical_tolerance = reference.tolerance("critical_absolute").unwrap();
    let case = &reference.cases[0];
    let mut worst = 0.0_f64;
    for point in case["points"].as_array().unwrap() {
        let density = point["density"].as_f64().unwrap();
        let temperature = point["temperature"].as_f64().unwrap();
        let expected = point["pressure"].as_f64().unwrap();
        let actual = pressure(density, temperature);
        let error = relative(actual, expected);
        worst = worst.max(error);
        assert!(
            error <= pressure_tolerance,
            "T* {temperature} rho* {density}: {actual} vs {expected} ({error})"
        );
    }
    let critical = &case["critical"];
    let density = critical["density"].as_f64().unwrap();
    let temperature = critical["temperature"].as_f64().unwrap();
    let expected_pressure = critical["pressure"].as_f64().unwrap();
    let pressure_error = relative(pressure(density, temperature), expected_pressure);
    assert!(pressure_error <= pressure_tolerance);
    let step = 1e-5;
    let first = (pressure(density + step, temperature) - pressure(density - step, temperature))
        / (2.0 * step);
    let second = (pressure(density + step, temperature) - 2.0 * pressure(density, temperature)
        + pressure(density - step, temperature))
        / (step * step);
    assert!(
        first.abs() <= critical_tolerance,
        "critical dP/drho {first}"
    );
    assert!(
        second.abs() <= critical_tolerance,
        "critical d2P/drho2 {second}"
    );
    assert!((density - 0.310).abs() < 1e-3);
    assert!((temperature - 1.313).abs() < 1e-3);
    let _ = record(Measurement::new(
        "lj_eos",
        "Johnson 1993 state points",
        "L3",
        "Johnson, Zollweg and Gubbins 1993 Table 10",
        "max_relative_pressure_error",
        worst,
        pressure_tolerance,
    ));
    let _ = record(Measurement::new(
        "lj_eos",
        "Johnson 1993 critical point",
        "L3",
        "Johnson, Zollweg and Gubbins 1993",
        "max_critical_derivative",
        first.abs().max(second.abs()),
        critical_tolerance,
    ));
}
