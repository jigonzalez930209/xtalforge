//! Periodic bounding-volume tree for Zeo++ POAV shell promotion (Task 23.2.4).

use super::metric::{Metric, sub};

#[derive(Debug, Clone, Copy)]
struct AccessSample {
    position: [f64; 3],
    radius: f64,
}

#[derive(Debug)]
enum BvhNode {
    Leaf(Vec<AccessSample>),
    Branch {
        min: [f64; 3],
        max: [f64; 3],
        max_radius: f64,
        left: Box<BvhNode>,
        right: Box<BvhNode>,
    },
}

impl BvhNode {
    fn new(mut samples: Vec<AccessSample>) -> Self {
        if samples.len() <= 8 {
            return Self::Leaf(samples);
        }
        let (mut min_x, mut min_y, mut min_z) = (f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let (mut max_x, mut max_y, mut max_z) =
            (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        let mut max_radius = 0.0_f64;
        for sample in &samples {
            let [x, y, z] = sample.position;
            min_x = min_x.min(x);
            min_y = min_y.min(y);
            min_z = min_z.min(z);
            max_x = max_x.max(x);
            max_y = max_y.max(y);
            max_z = max_z.max(z);
            max_radius = max_radius.max(sample.radius);
        }
        let widths = [max_x - min_x, max_y - min_y, max_z - min_z];
        let [width_x, width_y, width_z] = widths;
        let axis = if width_x >= width_y && width_x >= width_z {
            0
        } else if width_y >= width_z {
            1
        } else {
            2
        };
        let middle = samples.len() / 2;
        match axis {
            0 => samples.select_nth_unstable_by(middle, |left, right| {
                left.position[0].total_cmp(&right.position[0])
            }),
            1 => samples.select_nth_unstable_by(middle, |left, right| {
                left.position[1].total_cmp(&right.position[1])
            }),
            _ => samples.select_nth_unstable_by(middle, |left, right| {
                left.position[2].total_cmp(&right.position[2])
            }),
        };
        let right_samples = samples.split_off(middle);
        let left = Box::new(Self::new(samples));
        let right = Box::new(Self::new(right_samples));
        Self::Branch {
            min: [min_x, min_y, min_z],
            max: [max_x, max_y, max_z],
            max_radius,
            left,
            right,
        }
    }

    fn covers(&self, point: [f64; 3]) -> bool {
        match self {
            Self::Leaf(samples) => samples.iter().any(|sample| {
                squared_distance(point, sample.position) <= sample.radius * sample.radius
            }),
            Self::Branch {
                min,
                max,
                max_radius,
                left,
                right,
            } => {
                let [min_x, min_y, min_z] = *min;
                let [max_x, max_y, max_z] = *max;
                let [x, y, z] = point;
                let dx = if x < min_x {
                    min_x - x
                } else if x > max_x {
                    x - max_x
                } else {
                    0.0
                };
                let dy = if y < min_y {
                    min_y - y
                } else if y > max_y {
                    y - max_y
                } else {
                    0.0
                };
                let dz = if z < min_z {
                    min_z - z
                } else if z > max_z {
                    z - max_z
                } else {
                    0.0
                };
                if dx * dx + dy * dy + dz * dz > max_radius * max_radius + 1.0e-12 {
                    return false;
                }
                left.covers(point) || right.covers(point)
            }
        }
    }
}

/// A BVH over the cell-fractional accessible samples together with the lattice
/// translations that can bring an image within its clearance radius.
pub(super) struct PeriodicBvh {
    tree: BvhNode,
    translations: Vec<[f64; 3]>,
}

impl PeriodicBvh {
    pub(super) fn new(
        accessible: &[([f64; 3], f64)],
        metric: &Metric,
        max_radius: f64,
    ) -> Option<Self> {
        if accessible.is_empty() {
            return None;
        }
        let samples: Vec<AccessSample> = accessible
            .iter()
            .map(|(frac, radius)| AccessSample {
                position: metric.to_cart(*frac),
                radius: *radius,
            })
            .collect();
        let (mut cell_min_x, mut cell_min_y, mut cell_min_z) =
            (f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let (mut cell_max_x, mut cell_max_y, mut cell_max_z) =
            (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for corner in 0..8usize {
            let cart = metric.to_cart([
                if corner & 1 == 0 { 0.0 } else { 1.0 },
                if corner & 2 == 0 { 0.0 } else { 1.0 },
                if corner & 4 == 0 { 0.0 } else { 1.0 },
            ]);
            let [x, y, z] = cart;
            cell_min_x = cell_min_x.min(x);
            cell_min_y = cell_min_y.min(y);
            cell_min_z = cell_min_z.min(z);
            cell_max_x = cell_max_x.max(x);
            cell_max_y = cell_max_y.max(y);
            cell_max_z = cell_max_z.max(z);
        }
        let expanded_min = [
            cell_min_x - max_radius,
            cell_min_y - max_radius,
            cell_min_z - max_radius,
        ];
        let expanded_max = [
            cell_max_x + max_radius,
            cell_max_y + max_radius,
            cell_max_z + max_radius,
        ];
        let [expanded_min_x, expanded_min_y, expanded_min_z] = expanded_min;
        let [expanded_max_x, expanded_max_y, expanded_max_z] = expanded_max;
        let (mut frac_min_x, mut frac_min_y, mut frac_min_z) =
            (f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let (mut frac_max_x, mut frac_max_y, mut frac_max_z) =
            (f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for corner in 0..8usize {
            let cart = [
                if corner & 1 == 0 {
                    expanded_min_x
                } else {
                    expanded_max_x
                },
                if corner & 2 == 0 {
                    expanded_min_y
                } else {
                    expanded_max_y
                },
                if corner & 4 == 0 {
                    expanded_min_z
                } else {
                    expanded_max_z
                },
            ];
            let frac = metric.to_frac(cart);
            let [x, y, z] = frac;
            frac_min_x = frac_min_x.min(x);
            frac_min_y = frac_min_y.min(y);
            frac_min_z = frac_min_z.min(z);
            frac_max_x = frac_max_x.max(x);
            frac_max_y = frac_max_y.max(y);
            frac_max_z = frac_max_z.max(z);
        }
        let x_min = frac_min_x.floor() as i64 - 1;
        let x_max = frac_max_x.ceil() as i64 + 1;
        let y_min = frac_min_y.floor() as i64 - 1;
        let y_max = frac_max_y.ceil() as i64 + 1;
        let z_min = frac_min_z.floor() as i64 - 1;
        let z_max = frac_max_z.ceil() as i64 + 1;
        let mut translations = Vec::new();
        for nx in x_min..=x_max {
            for ny in y_min..=y_max {
                for nz in z_min..=z_max {
                    let translation = metric.to_cart([nx as f64, ny as f64, nz as f64]);
                    let [tx, ty, tz] = translation;
                    let overlaps = cell_max_x + tx >= expanded_min_x - 1.0e-9
                        && cell_min_x + tx <= expanded_max_x + 1.0e-9
                        && cell_max_y + ty >= expanded_min_y - 1.0e-9
                        && cell_min_y + ty <= expanded_max_y + 1.0e-9
                        && cell_max_z + tz >= expanded_min_z - 1.0e-9
                        && cell_min_z + tz <= expanded_max_z + 1.0e-9;
                    if overlaps {
                        translations.push(translation);
                    }
                }
            }
        }
        translations.sort_by(|left, right| {
            let [lx, ly, lz] = *left;
            let [rx, ry, rz] = *right;
            let left_sq = lx * lx + ly * ly + lz * lz;
            let right_sq = rx * rx + ry * ry + rz * rz;
            left_sq.total_cmp(&right_sq)
        });
        Some(Self {
            tree: BvhNode::new(samples),
            translations,
        })
    }

    pub(super) fn covers(&self, point: [f64; 3]) -> bool {
        self.translations
            .iter()
            .any(|translation| self.tree.covers(sub(point, *translation)))
    }
}

fn squared_distance(first: [f64; 3], second: [f64; 3]) -> f64 {
    let [ax, ay, az] = first;
    let [bx, by, bz] = second;
    let dx = ax - bx;
    let dy = ay - by;
    let dz = az - bz;
    dx * dx + dy * dy + dz * dz
}
