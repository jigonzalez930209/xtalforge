//! Elastic completeness: symmetry reduction, Born criteria, universal
//! anisotropy, ion relaxation and the analytic Lennard-Jones fcc limit
//! (Task 23.2.7 / 24.7.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::{Error as CoreError, Lattice, Site, Structure, StructureBuilder};
use xtalforge_ff::{
    Calculator, CalculatorOptions, ElasticOptions, ElasticTensor, ElasticTensorOptions,
    Error as FfError, UffCalculator, elastic_tensor, elastic_tensor_with_options,
    reduced_deformation_set, symmetry_reduced_deformation_set,
};

fn conventional_silicon() -> Structure {
    let a = 5.430941;
    let mut builder = StructureBuilder::new("Si-conventional", Lattice::cubic(a).unwrap());
    for (index, position) in [
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
    ]
    .iter()
    .enumerate()
    {
        builder = builder.site(Site::new(format!("Si{index}"), "Si", *position).unwrap());
        let shifted = [position[0] + 0.25, position[1] + 0.25, position[2] + 0.25];
        builder = builder.site(Site::new(format!("Si{index}b"), "Si", shifted).unwrap());
    }
    builder.build().unwrap()
}

const SIGMA: f64 = 3.4;
const EPSILON: f64 = 0.0104;
const GPA_FACTOR: f64 = 160.217_663_4;

struct FccLennardJones {
    cutoff: f64,
}

impl FccLennardJones {
    fn evaluate(&self, structure: &Structure) -> Result<(f64, [[f64; 3]; 3]), FfError> {
        let p1 = structure.p1().map_err(map_core)?;
        let positions: Vec<[f64; 3]> = p1
            .atoms
            .iter()
            .map(|atom| p1.lattice.to_cart(atom.frac))
            .collect();
        let volume = p1.lattice.volume();
        let mut energy = 0.0_f64;
        let mut stress = [[0.0_f64; 3]; 3];
        for i in 0..positions.len() {
            for j in 0..positions.len() {
                for sx in -1..=1 {
                    for sy in -1..=1 {
                        for sz in -1..=1 {
                            let shift =
                                p1.lattice
                                    .to_cart([f64::from(sx), f64::from(sy), f64::from(sz)]);
                            let delta = [
                                positions[j][0] + shift[0] - positions[i][0],
                                positions[j][1] + shift[1] - positions[i][1],
                                positions[j][2] + shift[2] - positions[i][2],
                            ];
                            let distance =
                                (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2])
                                    .sqrt();
                            if distance < 1e-12 || distance >= self.cutoff {
                                continue;
                            }
                            let ratio6 = (SIGMA / distance).powi(6);
                            let ratio12 = ratio6 * ratio6;
                            energy += 0.5 * 4.0 * EPSILON * (ratio12 - ratio6);
                            let derivative = 24.0 * EPSILON * (ratio6 - 2.0 * ratio12) / distance;
                            let factor = 0.5 * derivative / distance;
                            for a in 0..3 {
                                for b in 0..3 {
                                    stress[a][b] += factor * delta[a] * delta[b];
                                }
                            }
                        }
                    }
                }
            }
        }
        for row in &mut stress {
            for value in row.iter_mut() {
                *value = *value / volume * GPA_FACTOR;
            }
        }
        Ok((energy, stress))
    }
}

impl Calculator for FccLennardJones {
    fn name(&self) -> &'static str {
        "lj-fcc"
    }

    fn energy(&self, structure: &Structure) -> Result<f64, FfError> {
        Ok(self.evaluate(structure)?.0)
    }

    fn energy_forces(&self, structure: &Structure) -> Result<(f64, Vec<[f64; 3]>), FfError> {
        let (energy, _) = self.evaluate(structure)?;
        let count = structure.p1().map_err(map_core)?.atoms.len();
        Ok((energy, vec![[0.0; 3]; count]))
    }

    fn provides_forces(&self) -> bool {
        false
    }

    fn provides_stress(&self) -> bool {
        true
    }

    fn stress(&self, structure: &Structure) -> Result<Option<[[f64; 3]; 3]>, FfError> {
        Ok(Some(self.evaluate(structure)?.1))
    }
}

fn map_core(error: CoreError) -> FfError {
    FfError::InvalidInput(error.to_string())
}

#[test]
fn symmetry_reduction_matches_the_full_tensor() {
    let structure = conventional_silicon();
    let calculator = UffCalculator::new(CalculatorOptions::default()).unwrap();
    let reduced =
        elastic_tensor_with_options(&structure, &calculator, &ElasticTensorOptions::default())
            .unwrap();
    let full = elastic_tensor_with_options(
        &structure,
        &calculator,
        &ElasticTensorOptions {
            symmetry_reduce: false,
            ..ElasticTensorOptions::default()
        },
    )
    .unwrap();
    assert_eq!(reduced.evaluations, 4);
    assert_eq!(full.evaluations, 12);
    assert_eq!(reduced.born_stability.lattice_system, "cubic");
    assert!(reduced.born_stability.stable);
    assert!(!reduced.born_stability.criteria.is_empty());
    for row in 0..6 {
        for column in 0..6 {
            assert!(
                (reduced.stiffness[row][column] - full.stiffness[row][column]).abs() < 1e-3,
                "C[{row}][{column}] {} vs {}",
                reduced.stiffness[row][column],
                full.stiffness[row][column]
            );
        }
    }
    assert_eq!(
        symmetry_reduced_deformation_set(&structure, 0.01)
            .unwrap()
            .len(),
        2
    );
    assert_eq!(reduced_deformation_set(&structure, 0.01).unwrap().len(), 2);
    assert!(symmetry_reduced_deformation_set(&structure, 0.0).is_err());
}

#[test]
fn born_criteria_and_universal_anisotropy() {
    let isotropic = ElasticTensor::from_stiffness([
        [120.0, 40.0, 40.0, 0.0, 0.0, 0.0],
        [40.0, 120.0, 40.0, 0.0, 0.0, 0.0],
        [40.0, 40.0, 120.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 40.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 40.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 40.0],
    ])
    .unwrap();
    assert!(isotropic.anisotropy_index().abs() < 1e-12);
    assert!(isotropic.born_stability_for("cubic").unwrap().stable);
    let unstable = ElasticTensor::from_stiffness([
        [100.0, 120.0, 120.0, 0.0, 0.0, 0.0],
        [120.0, 100.0, 120.0, 0.0, 0.0, 0.0],
        [120.0, 120.0, 100.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 20.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 20.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 20.0],
    ])
    .unwrap();
    assert!(!unstable.born_stability_for("cubic").unwrap().stable);
    assert!(unstable.born_stability_for("nope").is_err());
    let anisotropic = ElasticTensor::from_stiffness([
        [200.0, 80.0, 80.0, 0.0, 0.0, 0.0],
        [80.0, 200.0, 80.0, 0.0, 0.0, 0.0],
        [80.0, 80.0, 200.0, 0.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 50.0, 0.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 50.0, 0.0],
        [0.0, 0.0, 0.0, 0.0, 0.0, 50.0],
    ])
    .unwrap();
    let expected = 5.0 * anisotropic.shear_modulus_voigt / anisotropic.shear_modulus_reuss
        + anisotropic.bulk_modulus_voigt / anisotropic.bulk_modulus_reuss
        - 6.0;
    assert!((anisotropic.anisotropy_index() - expected).abs() < 1e-12);
    assert!(anisotropic.anisotropy_index() > 0.0);
}

#[test]
fn relaxed_ion_tensor_is_available() {
    let structure = conventional_silicon();
    let calculator = UffCalculator::new(CalculatorOptions::default()).unwrap();
    assert!(
        elastic_tensor_with_options(
            &structure,
            &calculator,
            &ElasticTensorOptions {
                relax_ions: true,
                max_steps: 0,
                ..ElasticTensorOptions::default()
            },
        )
        .is_err()
    );
    let tensor = elastic_tensor_with_options(
        &structure,
        &calculator,
        &ElasticTensorOptions {
            strain: 0.002,
            relax_ions: true,
            max_steps: 20,
            force_tolerance: 0.05,
            ..ElasticTensorOptions::default()
        },
    )
    .unwrap();
    assert_eq!(tensor.evaluations, 4);
    assert!(
        tensor
            .stiffness
            .iter()
            .flatten()
            .all(|value| value.is_finite())
    );
    assert!(tensor.born_stability.stable);
    let clamped =
        elastic_tensor(&structure, &calculator, &ElasticOptions { strain: 0.002 }).unwrap();
    assert_eq!(clamped.evaluations, 4);
}

#[test]
fn lj_fcc_analytic_elastic_constants_and_cauchy_relation() {
    let r0 = 2.0_f64.powf(1.0 / 6.0) * SIGMA;
    let a = 2.0_f64.sqrt() * r0;
    let mut builder = StructureBuilder::new("fcc-LJ", Lattice::cubic(a).unwrap());
    for (index, position) in [
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
    ]
    .iter()
    .enumerate()
    {
        builder = builder.site(Site::new(format!("Ar{index}"), "Ar", *position).unwrap());
    }
    let structure = builder.build().unwrap();
    let calculator = FccLennardJones {
        cutoff: 1.35 * SIGMA,
    };
    let tensor = elastic_tensor_with_options(
        &structure,
        &calculator,
        &ElasticTensorOptions {
            strain: 1e-4,
            ..ElasticTensorOptions::default()
        },
    )
    .unwrap();
    let volume = a.powi(3);
    let scale = GPA_FACTOR / volume;
    let k = 72.0 * EPSILON;
    let expected_c11 = 4.0 * k * scale;
    let expected_c12 = 2.0 * k * scale;
    let expected_c44 = expected_c12;
    let c11 = tensor.stiffness[0][0];
    let c12 = tensor.stiffness[0][1];
    let c44 = tensor.stiffness[3][3];
    assert!(
        ((c11 - expected_c11) / expected_c11).abs() < 1e-6,
        "C11 {c11} vs {expected_c11}"
    );
    assert!(
        ((c12 - expected_c12) / expected_c12).abs() < 1e-6,
        "C12 {c12} vs {expected_c12}"
    );
    assert!(
        ((c44 - expected_c44) / expected_c44).abs() < 1e-6,
        "C44 {c44} vs {expected_c44}"
    );
    assert!(
        ((c12 - c44) / c12).abs() < 1e-6,
        "Cauchy relation C12={c12} C44={c44}"
    );
    assert_eq!(tensor.evaluations, 4);
    assert_eq!(tensor.born_stability.lattice_system, "cubic");
    assert!(tensor.born_stability.stable);
}

#[test]
fn symmetry_reduction_matches_full_for_hexagonal_and_tetragonal() {
    let calculator = UffCalculator::new(CalculatorOptions::default()).unwrap();
    for (name, text, evaluations) in [
        (
            "hexagonal",
            include_str!("../../../tests/materials/mg.cif"),
            6,
        ),
        (
            "tetragonal",
            include_str!("../../../tests/materials/rutile.cif"),
            8,
        ),
    ] {
        let structure = xtalforge_io::read_cif(text).unwrap();
        let reduced = elastic_tensor_with_options(
            &structure,
            &calculator,
            &ElasticTensorOptions {
                strain: 0.002,
                ..ElasticTensorOptions::default()
            },
        )
        .unwrap();
        let full = elastic_tensor_with_options(
            &structure,
            &calculator,
            &ElasticTensorOptions {
                strain: 0.002,
                symmetry_reduce: false,
                ..ElasticTensorOptions::default()
            },
        )
        .unwrap();
        assert_eq!(reduced.evaluations, evaluations, "{name}");
        assert_eq!(full.evaluations, 12, "{name}");
        assert_eq!(reduced.born_stability.lattice_system, name);
        for row in 0..6 {
            for column in 0..6 {
                assert!(
                    (reduced.stiffness[row][column] - full.stiffness[row][column]).abs() < 1e-2,
                    "{name} C[{row}][{column}] {} vs {}",
                    reduced.stiffness[row][column],
                    full.stiffness[row][column]
                );
            }
        }
    }
}
