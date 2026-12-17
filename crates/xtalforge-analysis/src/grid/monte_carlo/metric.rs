//! Fast periodic distance for Monte-Carlo sampling (Task 23.2.4).
//!
//! The exact closest-image problem is solved on the fractional difference by
//! completing the square in the Gram quadratic form. Diagonal cells reduce to
//! componentwise rounding; general cells enumerate only the integer offsets
//! admitted by the remaining positive-definite terms.

use xtalforge_core::Lattice;

pub(super) struct Metric {
    lattice: Lattice,
    matrix: [[f64; 3]; 3],
    inverse: [[f64; 3]; 3],
    diagonal: bool,
    g00: f64,
    g11: f64,
    g22: f64,
    g01: f64,
    g02: f64,
    g12: f64,
    a: f64,
    b: f64,
    c: f64,
    sigma_min: f64,
}

impl Metric {
    pub(super) fn new(lattice: Lattice) -> Self {
        let matrix = lattice.matrix();
        let inverse = lattice.inverse();
        let [row_x, row_y, row_z] = matrix;
        let g00 = dot(row_x, row_x);
        let g11 = dot(row_y, row_y);
        let g22 = dot(row_z, row_z);
        let g01 = dot(row_x, row_y);
        let g02 = dot(row_x, row_z);
        let g12 = dot(row_y, row_z);
        let scale = (g00.abs() + g11.abs() + g22.abs()).max(1.0);
        let diagonal = g01.abs() <= 1.0e-14 * scale
            && g02.abs() <= 1.0e-14 * scale
            && g12.abs() <= 1.0e-14 * scale;
        let a = g11 - g12 * g12 / g22;
        let p = g01 - g02 * g12 / g22;
        let b = p / a;
        let c = (g00 - g02 * g02 / g22) - p * p / a;
        let sigma_min = smallest_singular_value(g00, g11, g22, g01, g02, g12);
        Self {
            lattice,
            matrix,
            inverse,
            diagonal,
            g00,
            g11,
            g22,
            g01,
            g02,
            g12,
            a,
            b,
            c,
            sigma_min,
        }
    }

    /// Lower bound on the periodic distance from the Frobenius norm of the
    /// fractional displacement (`min_k ||(delta - k) M||`).
    pub(super) fn lower_bound(&self, delta: [f64; 3]) -> f64 {
        let [dx, dy, dz] = delta;
        let rx = dx - dx.round();
        let ry = dy - dy.round();
        let rz = dz - dz.round();
        self.sigma_min * (rx * rx + ry * ry + rz * rz).sqrt()
    }

    pub(super) fn to_cart(&self, frac: [f64; 3]) -> [f64; 3] {
        multiply_row(frac, self.matrix)
    }

    pub(super) fn to_frac(&self, cart: [f64; 3]) -> [f64; 3] {
        multiply_row(cart, self.inverse)
    }

    /// Fractional nearest-image vector (as Cartesian) and distance.
    pub(super) fn nearest_vector(&self, delta: [f64; 3]) -> ([f64; 3], f64) {
        let [dx, dy, dz] = delta;
        let (x0, y0, z0) = (dx - dx.round(), dy - dy.round(), dz - dz.round());
        if self.diagonal {
            let squared = self.g00 * x0 * x0 + self.g11 * y0 * y0 + self.g22 * z0 * z0;
            return (self.to_cart([x0, y0, z0]), squared.max(0.0).sqrt());
        }
        if !(self.a > 1.0e-12 && self.c > 1.0e-12 && self.g22 > 1.0e-12) {
            let (fractional, distance) = self.lattice.minimum_image(delta);
            return (self.to_cart(fractional), distance);
        }
        let mut best = self.quadratic(x0, y0, z0).max(0.0);
        let mut best_vector = [x0, y0, z0];
        if best <= 1.0e-30 {
            return ([0.0; 3], 0.0);
        }
        let radius_x = (best / self.c).sqrt();
        if !radius_x.is_finite() || radius_x > 128.0 {
            let (fractional, distance) = self.lattice.minimum_image(delta);
            return (self.to_cart(fractional), distance);
        }
        let kx_min = (x0 - radius_x).ceil() as i64;
        let kx_max = (x0 + radius_x).floor() as i64;
        for kx in kx_min..=kx_max {
            let x = x0 - kx as f64;
            let remaining = best - self.c * x * x;
            if remaining < -1.0e-18 {
                continue;
            }
            let remaining = remaining.max(0.0);
            let radius_y = (remaining / self.a).sqrt();
            if !radius_y.is_finite() || radius_y > 1.0e6 {
                let (fractional, distance) = self.lattice.minimum_image(delta);
                return (self.to_cart(fractional), distance);
            }
            let center_y = y0 + self.b * x;
            let ky_min = (center_y - radius_y).ceil() as i64;
            let ky_max = (center_y + radius_y).floor() as i64;
            for ky in ky_min..=ky_max {
                let y = y0 - ky as f64;
                let residual_y = y + self.b * x;
                let remaining_y = remaining - self.a * residual_y * residual_y;
                if remaining_y < -1.0e-18 {
                    continue;
                }
                let coupling_z = (self.g02 * x + self.g12 * y) / self.g22;
                let kz = (z0 + coupling_z).round();
                let residual_z = (z0 - kz) + coupling_z;
                let value = self.g22 * residual_z * residual_z
                    + self.a * residual_y * residual_y
                    + self.c * x * x;
                if value < best {
                    best = value;
                    best_vector = [x, y, z0 - kz];
                    if best <= 1.0e-30 {
                        return ([0.0; 3], 0.0);
                    }
                }
            }
        }
        (self.to_cart(best_vector), best.max(0.0).sqrt())
    }

    pub(super) fn distance(&self, delta: [f64; 3]) -> f64 {
        let [dx, dy, dz] = delta;
        let (x0, y0, z0) = (dx - dx.round(), dy - dy.round(), dz - dz.round());
        if self.diagonal {
            let squared = self.g00 * x0 * x0 + self.g11 * y0 * y0 + self.g22 * z0 * z0;
            return squared.max(0.0).sqrt();
        }
        if !(self.a > 1.0e-12 && self.c > 1.0e-12 && self.g22 > 1.0e-12) {
            return self.lattice.minimum_image(delta).1;
        }
        let mut best = self.quadratic(x0, y0, z0).max(0.0);
        if best <= 1.0e-30 {
            return 0.0;
        }
        let radius_x = (best / self.c).sqrt();
        if !radius_x.is_finite() || radius_x > 128.0 {
            return self.lattice.minimum_image(delta).1;
        }
        let kx_min = (x0 - radius_x).ceil() as i64;
        let kx_max = (x0 + radius_x).floor() as i64;
        for kx in kx_min..=kx_max {
            let x = x0 - kx as f64;
            let remaining = best - self.c * x * x;
            if remaining < -1.0e-18 {
                continue;
            }
            let remaining = remaining.max(0.0);
            let radius_y = (remaining / self.a).sqrt();
            if !radius_y.is_finite() || radius_y > 1.0e6 {
                return self.lattice.minimum_image(delta).1;
            }
            let center_y = y0 + self.b * x;
            let ky_min = (center_y - radius_y).ceil() as i64;
            let ky_max = (center_y + radius_y).floor() as i64;
            for ky in ky_min..=ky_max {
                let y = y0 - ky as f64;
                let residual_y = y + self.b * x;
                let remaining_y = remaining - self.a * residual_y * residual_y;
                if remaining_y < -1.0e-18 {
                    continue;
                }
                let coupling_z = (self.g02 * x + self.g12 * y) / self.g22;
                let kz = (z0 + coupling_z).round();
                let residual_z = (z0 - kz) + coupling_z;
                let value = self.g22 * residual_z * residual_z
                    + self.a * residual_y * residual_y
                    + self.c * x * x;
                if value < best {
                    best = value;
                    if best <= 1.0e-30 {
                        return 0.0;
                    }
                }
            }
        }
        best.max(0.0).sqrt()
    }

    fn quadratic(&self, x: f64, y: f64, z: f64) -> f64 {
        self.g00 * x * x
            + self.g11 * y * y
            + self.g22 * z * z
            + 2.0 * self.g01 * x * y
            + 2.0 * self.g02 * x * z
            + 2.0 * self.g12 * y * z
    }
}

fn smallest_singular_value(a: f64, d: f64, f: f64, b: f64, c: f64, e: f64) -> f64 {
    let p1 = b * b + c * c + e * e;
    if p1 <= 1.0e-30 {
        return a.min(d).min(f).max(0.0).sqrt();
    }
    let q = (a + d + f) / 3.0;
    let p2 = (a - q) * (a - q) + (d - q) * (d - q) + (f - q) * (f - q) + 2.0 * p1;
    let p = (p2 / 6.0).sqrt();
    let (b00, b11, b22) = ((a - q) / p, (d - q) / p, (f - q) / p);
    let (b01, b02, b12) = (b / p, c / p, e / p);
    let determinant = b00 * (b11 * b22 - b12 * b12) - b01 * (b01 * b22 - b12 * b02)
        + b02 * (b01 * b12 - b11 * b02);
    let r = (determinant / 2.0).clamp(-1.0, 1.0);
    let phi = r.acos() / 3.0;
    let third = 2.0 * std::f64::consts::PI / 3.0;
    let first = q + 2.0 * p * phi.cos();
    let second = q + 2.0 * p * (phi + third).cos();
    let third_value = q + 2.0 * p * (phi + 2.0 * third).cos();
    first.min(second).min(third_value).max(0.0).sqrt()
}

fn multiply_row(vector: [f64; 3], matrix: [[f64; 3]; 3]) -> [f64; 3] {
    let [x, y, z] = vector;
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    [
        x * a + y * d + z * g,
        x * b + y * e + z * h,
        x * c + y * f + z * i,
    ]
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    let [a, b, c] = first;
    let [d, e, f] = second;
    a * d + b * e + c * f
}

pub(super) fn add(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = first;
    let [d, e, f] = second;
    [a + d, b + e, c + f]
}

pub(super) fn sub(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = first;
    let [d, e, f] = second;
    [a - d, b - e, c - f]
}

pub(super) fn scale(vector: [f64; 3], factor: f64) -> [f64; 3] {
    let [x, y, z] = vector;
    [x * factor, y * factor, z * factor]
}
