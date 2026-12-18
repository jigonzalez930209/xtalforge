//! Monte-Carlo accessible surface area, volume and probe-occupiable volume
//! following Zeo++ 0.3 `-sa`, `-vol` and `-volpo` (Task 23.2.4).
//!
//! Each atom contributes `surface_samples_per_atom` uniform directions on its
//! probe-expanded sphere; a direction is accessible when no atom sphere
//! contains the probe centre. Uniform cell samples classify accessible, shell
//! and interior points, and a shell point is probe-occupiable when it lies
//! within the clearance radius of an accessible sample. Every random decision
//! comes from the seeded SplitMix64 stream, so the result is independent of
//! threads and platform.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use xtalforge_core::{Error, Structure};

mod access;
mod bvh;
mod metric;

use access::AccessNetwork;
use bvh::PeriodicBvh;
use metric::{Metric, add, scale, sub};

const OVERLAP_TOLERANCE: f64 = 1.0e-8;
const TWO_PI: f64 = std::f64::consts::TAU;
const PI: f64 = std::f64::consts::PI;

/// Options for [`monte_carlo_porosity`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MonteCarloPorosityOptions {
    /// Probe radius in Angstrom.
    pub probe_radius: f64,
    /// Uniform probe directions per atom for the ASA estimate (Zeo++ `-sa`).
    pub surface_samples_per_atom: u32,
    /// Uniform cell samples for AV and POAV (Zeo++ `-vol`/`-volpo`).
    pub volume_samples: u32,
    /// Explicit random seed for the sampling stream.
    pub seed: u64,
}

impl Default for MonteCarloPorosityOptions {
    fn default() -> Self {
        Self {
            probe_radius: 1.2,
            surface_samples_per_atom: 1000,
            volume_samples: 100_000,
            seed: 1,
        }
    }
}

/// Monte-Carlo porosity estimates in primitive Zeo++ units.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MonteCarloPorosity {
    /// Accessible surface area in square Angstrom per cell.
    pub accessible_surface_area: f64,
    /// Accessible volume in cubic Angstrom per cell.
    pub accessible_volume: f64,
    /// Probe-occupiable volume in cubic Angstrom per cell.
    pub probe_occupiable_volume: f64,
    /// Largest Zeo++ channel dimensionality (0 to 3) at the probe radius.
    pub channel_dimension: usize,
}

/// Computes Monte-Carlo ASA, AV and POAV with Zeo++ sphere-union semantics.
///
/// `radii` maps each element symbol to its sphere radius in Angstrom. The
/// result uses the same radius for channel and probe sampling (`-sa r r`,
/// `-vol r r`, `-volpo r r`).
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-finite or negative probe radius,
/// zero samples, an invalid or missing radius, an empty occupied P1 cell, or
/// a P1 expansion failure.
pub fn monte_carlo_porosity(
    structure: &Structure,
    radii: &BTreeMap<String, f64>,
    options: &MonteCarloPorosityOptions,
) -> Result<MonteCarloPorosity, Error> {
    if !options.probe_radius.is_finite() || options.probe_radius < 0.0 {
        return Err(Error::InvalidInput(format!(
            "probe radius must be non-negative and finite, got {}",
            options.probe_radius
        )));
    }
    if options.surface_samples_per_atom == 0 {
        return Err(Error::InvalidInput(
            "surface_samples_per_atom must be positive".to_owned(),
        ));
    }
    if options.volume_samples == 0 {
        return Err(Error::InvalidInput(
            "volume_samples must be positive".to_owned(),
        ));
    }
    let p1 = structure.p1()?;
    let atoms = collect_atoms(&p1, radii)?;
    let metric = Metric::new(p1.lattice);
    let cell_volume = p1.lattice.volume().abs();
    let probe = options.probe_radius;
    let has_zero_occupancy = p1.atoms.iter().any(|atom| atom.occupancy <= 0.0);
    let access = if p1.atoms.len() >= 2 && !has_zero_occupancy {
        Some(AccessNetwork::build(structure, &p1, radii, probe)?)
    } else {
        None
    };
    let mut rng = SplitMix64::new(options.seed);
    let accessible_surface_area = sample_surface(
        &atoms,
        &metric,
        probe,
        options.surface_samples_per_atom,
        access.as_ref(),
        &mut rng,
    );
    let (accessible_fraction, poav_fraction) = sample_volume(
        &atoms,
        &metric,
        probe,
        options.volume_samples,
        access.as_ref(),
        &mut rng,
    );
    let channel_dimension = access.as_ref().map_or(0, AccessNetwork::channel_dimension);
    Ok(MonteCarloPorosity {
        accessible_surface_area,
        accessible_volume: accessible_fraction * cell_volume,
        probe_occupiable_volume: poav_fraction * cell_volume,
        channel_dimension,
    })
}

#[derive(Debug, Clone, Copy)]
struct Atom {
    frac: [f64; 3],
    radius: f64,
}

fn collect_atoms(
    p1: &xtalforge_core::P1Cell,
    radii: &BTreeMap<String, f64>,
) -> Result<Vec<Atom>, Error> {
    let mut atoms = Vec::with_capacity(p1.atoms.len());
    for atom in &p1.atoms {
        if atom.occupancy <= 0.0 {
            continue;
        }
        let radius = radii.get(&atom.element).copied().ok_or_else(|| {
            Error::InvalidInput(format!("no radius supplied for element {:?}", atom.element))
        })?;
        if !radius.is_finite() || radius < 0.0 {
            return Err(Error::InvalidInput(format!(
                "radius for element {:?} must be finite and non-negative, got {radius}",
                atom.element
            )));
        }
        atoms.push(Atom {
            frac: atom.frac,
            radius,
        });
    }
    if atoms.is_empty() {
        return Err(Error::InvalidInput(
            "Monte-Carlo porosity needs at least one occupied P1 atom".to_owned(),
        ));
    }
    Ok(atoms)
}

fn sample_surface(
    atoms: &[Atom],
    metric: &Metric,
    probe: f64,
    samples_per_atom: u32,
    access: Option<&AccessNetwork>,
    rng: &mut SplitMix64,
) -> f64 {
    let mut area = 0.0_f64;
    for (i, atom) in atoms.iter().enumerate() {
        let first_radius = atom.radius + probe;
        let rotation = random_rotation(rng);
        let neighbours: Vec<usize> = (0..atoms.len())
            .filter(|j| {
                let Some(other) = atoms.get(*j) else {
                    return false;
                };
                *j == i
                    || metric.distance(sub(other.frac, atom.frac))
                        <= first_radius + other.radius + probe + OVERLAP_TOLERANCE
            })
            .collect();
        let mut accessible = 0u32;
        for index in 0..samples_per_atom {
            let direction = rotate(rotation, fibonacci_direction(index, samples_per_atom));
            let frac_disp = metric.to_frac(scale(direction, first_radius));
            let sample = add(atom.frac, frac_disp);
            let mut free = true;
            for &j in &neighbours {
                let Some(other) = atoms.get(j) else {
                    continue;
                };
                let clearance = metric.distance(sub(sample, other.frac)) - other.radius;
                if clearance < probe - OVERLAP_TOLERANCE {
                    free = false;
                    break;
                }
            }
            if free && let Some(network) = access {
                let (delta_cart, sampling_radius) = metric.nearest_vector(frac_disp);
                if !network.accessible(i, delta_cart, sampling_radius) {
                    free = false;
                }
            }
            if free {
                accessible += 1;
            }
        }
        area += 4.0 * PI * first_radius * first_radius * f64::from(accessible)
            / f64::from(samples_per_atom);
    }
    area
}

fn sample_volume(
    atoms: &[Atom],
    metric: &Metric,
    probe: f64,
    samples: u32,
    access: Option<&AccessNetwork>,
    rng: &mut SplitMix64,
) -> (f64, f64) {
    let mut accessible_points: Vec<([f64; 3], f64)> = Vec::new();
    let mut shell_points: Vec<[f64; 3]> = Vec::new();
    for _ in 0..samples {
        let point = [rng.uniform(), rng.uniform(), rng.uniform()];
        let mut clearance = f64::INFINITY;
        let mut power_best = f64::INFINITY;
        let mut owner = 0usize;
        for (index, atom) in atoms.iter().enumerate() {
            let delta = sub(point, atom.frac);
            let lower = metric.lower_bound(delta);
            let need_clearance = lower - atom.radius < clearance;
            let inflated_sq = access.map_or(0.0, |network| network.inflated_radius_sq(index));
            let need_power = access.is_some() && lower * lower - inflated_sq < power_best;
            if !need_clearance && !need_power {
                continue;
            }
            let distance = metric.distance(delta);
            if need_clearance {
                clearance = clearance.min(distance - atom.radius);
            }
            if need_power {
                let power = distance * distance - inflated_sq;
                if power < power_best {
                    power_best = power;
                    owner = index;
                }
            }
        }
        if clearance >= probe - OVERLAP_TOLERANCE {
            let channel_accessible = match access {
                Some(network) => match atoms.get(owner) {
                    Some(atom) => {
                        let (delta_cart, sampling_radius) =
                            metric.nearest_vector(sub(point, atom.frac));
                        network.accessible(owner, delta_cart, sampling_radius)
                    }
                    None => true,
                },
                None => true,
            };
            if channel_accessible {
                accessible_points.push((point, clearance));
            }
        } else if clearance > 0.0 {
            shell_points.push(point);
        }
    }
    let count = f64::from(samples);
    let accessible_fraction = accessible_points.len() as f64 / count;
    if probe <= 0.0 || shell_points.is_empty() || accessible_points.is_empty() {
        return (accessible_fraction, accessible_fraction);
    }
    let promoted = promote_shell_points(&accessible_points, &shell_points, metric);
    let poav_fraction = (accessible_points.len() + promoted) as f64 / count;
    (accessible_fraction, poav_fraction)
}

fn promote_shell_points(
    accessible: &[([f64; 3], f64)],
    shell: &[[f64; 3]],
    metric: &Metric,
) -> usize {
    let max_radius = accessible
        .iter()
        .map(|(_, radius)| *radius)
        .fold(0.0_f64, f64::max);
    let Some(tree) = PeriodicBvh::new(accessible, metric, max_radius) else {
        return 0;
    };
    shell
        .iter()
        .filter(|point| tree.covers(metric.to_cart(**point)))
        .count()
}

const GOLDEN_ANGLE: f64 = PI * (3.0 - 2.236_067_977_499_79_f64);

fn fibonacci_direction(index: u32, total: u32) -> [f64; 3] {
    let z = 1.0 - 2.0 * (f64::from(index) + 0.5) / f64::from(total);
    let phi = GOLDEN_ANGLE * f64::from(index);
    let radial = (1.0 - z * z).max(0.0).sqrt();
    [radial * phi.cos(), radial * phi.sin(), z]
}

fn random_rotation(rng: &mut SplitMix64) -> [[f64; 3]; 3] {
    let u1 = rng.uniform();
    let u2 = TWO_PI * rng.uniform();
    let u3 = TWO_PI * rng.uniform();
    let root_1 = (1.0 - u1).sqrt();
    let root_2 = u1.sqrt();
    let (x, y, z, w) = (
        root_1 * u2.sin(),
        root_1 * u2.cos(),
        root_2 * u3.sin(),
        root_2 * u3.cos(),
    );
    [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - z * w),
            2.0 * (x * z + y * w),
        ],
        [
            2.0 * (x * y + z * w),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - x * w),
        ],
        [
            2.0 * (x * z - y * w),
            2.0 * (y * z + x * w),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ]
}

fn rotate(matrix: [[f64; 3]; 3], vector: [f64; 3]) -> [f64; 3] {
    let [x, y, z] = vector;
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    [
        x * a + y * d + z * g,
        x * b + y * e + z * h,
        x * c + y * f + z * i,
    ]
}

struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut value = self.state;
        value = (value ^ (value >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        value = (value ^ (value >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        value ^ (value >> 31)
    }

    fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}
