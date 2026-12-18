//! CoRE MOF 2019 open-metal-site criterion.
//!
//! Ported from `open_metal_detector` 2018.12.3
//! (`omsdetector/atomic_parameters.py` and `omsdetector/mof.py`, MIT,
//! Copyright (c) 2018 Emmanuel Haldoupis). The covalent radii are Cordero et
//! al. (2008); the plane-based open-site test is the criterion used for the
//! `Has_OMS` and `Open_Metal_Sites` columns of the CoRE MOF 2019 tables.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::Deserialize;
use xtalforge_core::{Error, P1Cell};

const RADII_JSON: &str = include_str!("../../data/open_metal_radii.json");
const ON_PLANE_TOLERANCE_DEGREES: f64 = 15.0;

#[derive(Debug, Deserialize)]
struct RadiusData {
    radii: BTreeMap<String, f64>,
    non_metals: Vec<String>,
}

static RADII: OnceLock<Result<RadiusData, String>> = OnceLock::new();

fn radius_data() -> Result<&'static RadiusData, Error> {
    RADII
        .get_or_init(|| {
            serde_json::from_str::<RadiusData>(RADII_JSON).map_err(|error| error.to_string())
        })
        .as_ref()
        .map_err(|message| {
            Error::InvalidInput(format!("invalid open-metal radii table: {message}"))
        })
}

fn is_metal(data: &RadiusData, element: &str) -> bool {
    !data.non_metals.iter().any(|non_metal| non_metal == element)
}

fn bond_tolerance(first: f64, second: f64) -> f64 {
    if first > 1.95 || second > 1.95 {
        0.2
    } else {
        0.5
    }
}

fn subtract(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = first;
    let [d, e, f] = second;
    [a - d, b - e, c - f]
}

fn add(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = first;
    let [d, e, f] = second;
    [a + d, b + e, c + f]
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    let [a, b, c] = first;
    let [d, e, f] = second;
    a * d + b * e + c * f
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = first;
    let [d, e, f] = second;
    [b * f - c * e, c * d - a * f, a * e - b * d]
}

fn norm(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}

fn cart(matrix: [[f64; 3]; 3], frac: [f64; 3]) -> [f64; 3] {
    let [row_a, row_b, row_c] = matrix;
    let [fa, fb, fc] = frac;
    let [ax, ay, az] = row_a;
    let [bx, by, bz] = row_b;
    let [cx, cy, cz] = row_c;
    [
        fa * ax + fb * bx + fc * cx,
        fa * ay + fb * by + fc * cy,
        fa * az + fb * bz + fc * cz,
    ]
}

struct Geometry<'a> {
    cell: &'a P1Cell,
    matrix: [[f64; 3]; 3],
    inverse_norm: f64,
    data: &'a RadiusData,
    shell_elements: Vec<String>,
    shell_radii: Vec<f64>,
}

impl<'a> Geometry<'a> {
    fn new(cell: &'a P1Cell, data: &'a RadiusData) -> Result<Self, Error> {
        let inverse = cell.lattice.inverse();
        let inverse_norm = inverse
            .iter()
            .flatten()
            .map(|value| value * value)
            .sum::<f64>()
            .sqrt();
        let mut shell_elements = Vec::with_capacity(cell.atoms.len());
        let mut shell_radii = Vec::with_capacity(cell.atoms.len());
        for (index, atom) in cell.atoms.iter().enumerate() {
            let radius = data.radii.get(&atom.element).copied().ok_or_else(|| {
                Error::InvalidInput(format!(
                    "no covalent radius for open-metal element {} at atom {index}",
                    atom.element
                ))
            })?;
            shell_elements.push(atom.element.clone());
            shell_radii.push(radius);
        }
        Ok(Self {
            cell,
            matrix: cell.lattice.matrix(),
            inverse_norm,
            data,
            shell_elements,
            shell_radii,
        })
    }

    fn distance(&self, first: usize, second: usize) -> f64 {
        let (Some(first_atom), Some(second_atom)) =
            (self.cell.atoms.get(first), self.cell.atoms.get(second))
        else {
            return f64::INFINITY;
        };
        let delta = subtract(first_atom.frac, second_atom.frac);
        let [dx, dy, dz] = delta;
        let rounded = [
            dx.round_ties_even(),
            dy.round_ties_even(),
            dz.round_ties_even(),
        ];
        let wrapped = subtract(delta, rounded);
        let mut best = norm(cart(self.matrix, wrapped));
        if best == 0.0 {
            return 0.0;
        }
        let radius = best * self.inverse_norm;
        let x_min = (dx - radius).floor() as i64;
        let x_max = (dx + radius).ceil() as i64;
        let y_min = (dy - radius).floor() as i64;
        let y_max = (dy + radius).ceil() as i64;
        let z_min = (dz - radius).floor() as i64;
        let z_max = (dz + radius).ceil() as i64;
        for i in x_min..=x_max {
            for j in y_min..=y_max {
                for k in z_min..=z_max {
                    let candidate = [dx - i as f64, dy - j as f64, dz - k as f64];
                    let distance = norm(cart(self.matrix, candidate));
                    if distance < best {
                        best = distance;
                    }
                }
            }
        }
        best
    }

    fn maximum_bond(&self, first: usize, second: usize) -> f64 {
        let radius_first = self.shell_radii.get(first).copied().unwrap_or(0.0);
        let radius_second = self.shell_radii.get(second).copied().unwrap_or(0.0);
        radius_first + radius_second + bond_tolerance(radius_first, radius_second)
    }

    fn bonded(&self, first: usize, second: usize, distance: f64) -> bool {
        distance < self.maximum_bond(first, second)
    }

    fn element(&self, index: usize) -> &str {
        self.shell_elements
            .get(index)
            .map(String::as_str)
            .unwrap_or("")
    }

    fn valid_pair(&self, atom: usize, first: usize, second: usize) -> bool {
        let first_element = self.element(first);
        let second_element = self.element(second);
        let center_element = self.element(atom);
        let distance = self.distance(first, second);
        let bond = self.bonded(first, second, distance);
        let same_center_metal = first_element == second_element
            && first_element == center_element
            && is_metal(self.data, first_element)
            && is_metal(self.data, second_element);
        let both_carbon = first_element == "C" && second_element == "C";
        !bond || same_center_metal || both_carbon
    }

    fn keep_valid_bonds(&self, atom: usize, sphere: &mut Vec<usize>) {
        while sphere.len() > 1 {
            let mut removed = false;
            let mut first_index = 1_usize;
            while first_index < sphere.len() {
                let mut second_index = first_index + 1;
                while second_index < sphere.len() {
                    let (Some(first), Some(second)) = (
                        sphere.get(first_index).copied(),
                        sphere.get(second_index).copied(),
                    ) else {
                        break;
                    };
                    if !self.valid_pair(atom, first, second) {
                        let first_distance = self.distance(atom, first);
                        let second_distance = self.distance(atom, second);
                        let remove = if first_distance >= second_distance {
                            first_index
                        } else {
                            second_index
                        };
                        sphere.remove(remove);
                        removed = true;
                        break;
                    }
                    second_index += 1;
                }
                if removed {
                    break;
                }
                first_index += 1;
            }
            if !removed {
                break;
            }
        }
    }

    fn coordination_sphere(&self, center: usize) -> Vec<usize> {
        let mut sphere = vec![center];
        for index in 0..self.cell.atoms.len() {
            if index == center {
                continue;
            }
            let radius_center = self.shell_radii.get(center).copied().unwrap_or(0.0);
            let radius_other = self.shell_radii.get(index).copied().unwrap_or(0.0);
            let maximum =
                radius_center + radius_other + bond_tolerance(radius_center, radius_other);
            if self.distance(center, index) < maximum {
                sphere.push(index);
            }
        }
        self.keep_valid_bonds(center, &mut sphere);
        sphere
    }

    fn centered_coordinates(&self, sphere: &[usize]) -> Vec<[f64; 3]> {
        let Some(center) = sphere.first().copied() else {
            return Vec::new();
        };
        let Some(center_frac) = self.cell.atoms.get(center).map(|atom| atom.frac) else {
            return Vec::new();
        };
        let center_cart = cart(self.matrix, center_frac);
        let mut centered = Vec::with_capacity(sphere.len());
        centered.push(center_cart);
        for &index in sphere.iter().skip(1) {
            let frac = self
                .cell
                .atoms
                .get(index)
                .map(|atom| atom.frac)
                .unwrap_or(center_frac);
            let vector = subtract(center_frac, frac);
            let [vx, vy, vz] = vector;
            let shifted = add(
                frac,
                [
                    vx.round_ties_even(),
                    vy.round_ties_even(),
                    vz.round_ties_even(),
                ],
            );
            let candidate_cart = cart(self.matrix, shifted);
            let original_cart = cart(self.matrix, frac);
            let before = norm(subtract(center_cart, original_cart));
            let after = norm(subtract(center_cart, candidate_cart));
            let chosen = if after > before {
                original_cart
            } else {
                candidate_cart
            };
            centered.push(chosen);
        }
        centered
    }

    fn angle(first: [f64; 3], second: [f64; 3], third: [f64; 3]) -> f64 {
        let vector_one = subtract(first, second);
        let vector_two = subtract(third, second);
        let dot_product = dot(vector_one, vector_two);
        if dot_product == 0.0 {
            return 0.0;
        }
        let denominator = norm(vector_one) * norm(vector_two);
        if denominator == 0.0 {
            return 0.0;
        }
        let cosine = (dot_product / denominator).clamp(-1.0, 1.0);
        cosine.acos().to_degrees()
    }

    fn project_onto_plane(point: [f64; 3], normal: [f64; 3], constant: f64) -> [f64; 3] {
        let numerator = dot(normal, point) - constant;
        let denominator = dot(normal, normal);
        let factor = if denominator == 0.0 {
            0.0
        } else {
            numerator / denominator
        };
        let [px, py, pz] = point;
        let [nx, ny, nz] = normal;
        [px - nx * factor, py - ny * factor, pz - nz * factor]
    }

    fn point_on_plane(
        point: [f64; 3],
        indices: [usize; 3],
        normal: [f64; 3],
        constant: f64,
        coordinates: &[[f64; 3]],
    ) -> bool {
        let projected = Self::project_onto_plane(point, normal, constant);
        indices.iter().all(|&index| {
            let atom = coordinates.get(index).copied().unwrap_or(point);
            Self::angle(projected, atom, point) < ON_PLANE_TOLERANCE_DEGREES
        })
    }

    fn check_planes(&self, coordinates: &[[f64; 3]]) -> bool {
        let count = coordinates.len();
        for first in 0..count {
            for second in (first + 1)..count {
                for third in (second + 1)..count {
                    let first_point = coordinates.get(first).copied().unwrap_or([0.0; 3]);
                    let second_point = coordinates.get(second).copied().unwrap_or([0.0; 3]);
                    let third_point = coordinates.get(third).copied().unwrap_or([0.0; 3]);
                    let normal = cross(
                        subtract(first_point, second_point),
                        subtract(third_point, second_point),
                    );
                    let constant = dot(first_point, normal);
                    let [nx, ny, nz] = normal;
                    if nx.abs() < 1e-5
                        && ny.abs() < 1e-5
                        && nz.abs() < 1e-5
                        && constant.abs() < 1e-5
                    {
                        continue;
                    }
                    let normal_norm = norm(normal);
                    if normal_norm == 0.0 {
                        continue;
                    }
                    let triple = [first, second, third];
                    let mut sides = Vec::with_capacity(count);
                    for (index, point) in coordinates.iter().copied().enumerate() {
                        let on_plane = triple.contains(&index)
                            || Self::point_on_plane(point, triple, normal, constant, coordinates);
                        let signed_distance = (dot(normal, point) - constant) / normal_norm;
                        let side = if on_plane || signed_distance == 0.0 {
                            0_i8
                        } else if signed_distance > 0.0 {
                            1_i8
                        } else {
                            -1_i8
                        };
                        sides.push(side);
                    }
                    let site_side = sides.first().copied().unwrap_or(0);
                    let mut other_sides: Vec<i8> = sides
                        .iter()
                        .enumerate()
                        .skip(1)
                        .filter_map(|(_, side)| (*side != 0).then_some(*side))
                        .collect();
                    other_sides.sort_unstable();
                    other_sides.dedup();
                    let first_other = other_sides.first().copied().unwrap_or(0);
                    if other_sides.is_empty()
                        || (other_sides.len() == 1 && site_side != first_other)
                    {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn is_open(&self, sphere: &[usize]) -> bool {
        let linkers = sphere.len().saturating_sub(1);
        if linkers <= 3 {
            return true;
        }
        let coordinates = self.centered_coordinates(sphere);
        self.check_planes(&coordinates)
    }
}

pub(crate) struct CoreOpenSite {
    pub(crate) atom: usize,
    pub(crate) element: String,
    pub(crate) coordination: usize,
    pub(crate) direction: [f64; 3],
}

pub(crate) fn find_core_open_sites(cell: &P1Cell) -> Result<Vec<CoreOpenSite>, Error> {
    let data = radius_data()?;
    let geometry = Geometry::new(cell, data)?;
    let mut results = Vec::new();
    for (index, atom) in cell.atoms.iter().enumerate() {
        if !is_metal(data, &atom.element) {
            continue;
        }
        let sphere = geometry.coordination_sphere(index);
        if !geometry.is_open(&sphere) {
            continue;
        }
        let centered = geometry.centered_coordinates(&sphere);
        let mut sum = [0.0_f64; 3];
        let center = centered.first().copied().unwrap_or([0.0; 3]);
        for point in centered.iter().skip(1) {
            let delta = subtract(*point, center);
            sum = add(sum, delta);
        }
        let length = norm(sum);
        let [sum_x, sum_y, sum_z] = sum;
        let direction = if length > 1e-9 {
            [-sum_x / length, -sum_y / length, -sum_z / length]
        } else {
            [0.0; 3]
        };
        results.push(CoreOpenSite {
            atom: index,
            element: atom.element.clone(),
            coordination: sphere.len().saturating_sub(1),
            direction,
        });
    }
    Ok(results)
}
