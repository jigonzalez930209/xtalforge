//! Determinism across repeated runs and worker counts (Task 24.14.4).

#![cfg(all(feature = "analysis", feature = "ff", feature = "ml"))]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge::analysis::{PxrdOptions, Radiation, calculate_pxrd, default_radii, distance_grid};
use xtalforge::core::ParallelOptions;
use xtalforge::ff::charges::{EwaldOptions, ewald_energy_forces};
use xtalforge::ff::{CalculatorOptions, ChargeOptions, UffModel, qeq_charges};
use xtalforge::io::{read_cif, write_structure};
use xtalforge::ml::{GraphOptions, SoapOptions, crystal_graph_arrays, soap_power_spectrum};
use xtalforge::symmetry::{
    Reduction, SymmetryOptions, detect_symmetry, reduce_structure, wyckoff_assignments,
};

const NACL: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");
const SI: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const MOF5: &str = include_str!("../../../tests/corpus/prepared/MOF-5.cif");

fn push_vec(floats: &mut Vec<u64>, values: &[f64]) {
    floats.extend(values.iter().map(|value| value.to_bits()));
}

fn workload(threads: usize) -> (Vec<u64>, Vec<String>) {
    ParallelOptions::new(Some(threads))
        .install(|| {
            let mut floats = Vec::new();
            let mut strings = Vec::new();
            let nacl = read_cif(NACL).unwrap();
            let si = read_cif(SI).unwrap();
            let mof5 = read_cif(MOF5).unwrap();
            for structure in [&nacl, &si, &mof5] {
                let dataset = detect_symmetry(structure, SymmetryOptions::default()).unwrap();
                floats.push(u64::from(dataset.number));
                floats.push(u64::from(dataset.hall_number));
                floats.push(dataset.operations.len() as u64);
                push_vec(
                    &mut floats,
                    &dataset
                        .std_positions
                        .iter()
                        .flat_map(|point| *point)
                        .collect::<Vec<_>>(),
                );
                strings.push(dataset.hm_symbol.clone());
                let assignments =
                    wyckoff_assignments(structure, SymmetryOptions::default()).unwrap();
                for assignment in assignments {
                    strings.push(format!(
                        "{}:{}:{}",
                        assignment.letter, assignment.multiplicity, assignment.coordinates
                    ));
                }
            }
            let reduced = reduce_structure(&si, Reduction::Niggli).unwrap();
            push_vec(
                &mut floats,
                &reduced
                    .structure
                    .lattice()
                    .matrix()
                    .iter()
                    .flat_map(|row| *row)
                    .collect::<Vec<_>>(),
            );
            let pattern = calculate_pxrd(
                &nacl,
                &PxrdOptions {
                    radiation: Radiation::CuKa1,
                    two_theta_range: [5.0, 40.0],
                    step: 0.05,
                    fwhm: 0.1,
                },
            )
            .unwrap();
            for reflection in &pattern.reflections {
                floats.push(reflection.multiplicity as u64);
                floats.push(reflection.two_theta.to_bits());
                floats.push(reflection.intensity.to_bits());
            }
            for point in &pattern.points {
                floats.push(point.two_theta.to_bits());
                floats.push(point.intensity.to_bits());
            }
            let model = UffModel::build(&mof5, CalculatorOptions::default()).unwrap();
            assert!(
                model.n_vdw_pairs() > 256,
                "the workload must cross parallel blocks"
            );
            let (energy, forces) = model.energy_forces().unwrap();
            floats.push(energy.to_bits());
            for force in &forces {
                push_vec(&mut floats, force);
            }
            let stress = model.stress().unwrap();
            push_vec(
                &mut floats,
                &stress.iter().flat_map(|row| *row).collect::<Vec<_>>(),
            );
            let charges = qeq_charges(&nacl, &ChargeOptions::default()).unwrap();
            floats.push(charges.total.to_bits());
            push_vec(&mut floats, &charges.per_atom);
            let ewald =
                ewald_energy_forces(&nacl, &charges.per_atom, &EwaldOptions::default()).unwrap();
            floats.push(ewald.energy.to_bits());
            for force in &ewald.forces {
                push_vec(&mut floats, force);
            }
            let radii = default_radii(&nacl).unwrap();
            let grid = distance_grid(&nacl, &radii, 0.5).unwrap();
            floats.push(grid.cell_volume().to_bits());
            floats.push(grid.accessible_volume(1.2).unwrap().to_bits());
            floats.push(grid.surface_area().to_bits());
            floats.push(grid.largest_included_diameter().to_bits());
            let graph = crystal_graph_arrays(
                &si,
                &GraphOptions {
                    cutoff: 5.0,
                    max_neighbors: Some(32),
                },
            )
            .unwrap();
            floats.push(graph.edge_index.len() as u64);
            for edge in &graph.edge_index {
                floats.push(edge[0] as u64);
                floats.push(edge[1] as u64);
            }
            for vector in &graph.edge_vectors {
                push_vec(&mut floats, vector);
            }
            push_vec(&mut floats, &graph.distances);
            let soap = soap_power_spectrum(
                &si,
                &SoapOptions {
                    cutoff: 4.0,
                    n_max: 2,
                    l_max: 2,
                    sigma: 0.5,
                    average: false,
                },
            )
            .unwrap();
            for row in &soap.rows {
                push_vec(&mut floats, row);
            }
            strings.push(write_structure(&si, "cif").unwrap());
            strings.push(write_structure(&mof5, "poscar").unwrap());
            (floats, strings)
        })
        .unwrap()
}

#[test]
fn repeated_runs_and_thread_counts_are_bit_identical() {
    let one_first = workload(1);
    let one_second = workload(1);
    let four_first = workload(4);
    let four_second = workload(4);
    assert_eq!(one_first, one_second, "1-thread repeat differs");
    assert_eq!(four_first, four_second, "4-thread repeat differs");
    assert_eq!(one_first, four_first, "1-thread vs 4-thread differs");
    assert!(!one_first.0.is_empty());
    assert!(!one_first.1.is_empty());
}
