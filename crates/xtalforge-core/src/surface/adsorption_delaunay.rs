//! Two-dimensional Delaunay triangulation for surface adsorption sites.
//!
//! The implementation is a small Bowyer-Watson triangulation. Ties between
//! cocircular points are broken with a deterministic, sub-nanometre
//! perturbation of the triangulation input; the returned triangles index the
//! original, unperturbed point list.

/// Returns counter-clockwise triangles from the 2D Delaunay triangulation.
pub(crate) fn triangulate(points: &[[f64; 2]]) -> Vec<[usize; 3]> {
    if points.len() < 3 {
        return Vec::new();
    }
    let jittered = jittered_points(points);
    let (min_x, max_x, min_y, max_y) = bounds(&jittered);
    let extent = (max_x - min_x).max(max_y - min_y).max(1.0);
    let center = [(min_x + max_x) / 2.0, (min_y + max_y) / 2.0];
    let margin = extent * 32.0;
    let super_points = [
        [center[0] - margin, center[1] - margin],
        [center[0] + margin, center[1] - margin],
        [center[0], center[1] + margin],
    ];
    let mut all_points = jittered;
    all_points.extend(super_points);
    let n = points.len();
    let super_start = n;
    let mut triangles: Vec<[usize; 3]> = vec![[super_start, super_start + 1, super_start + 2]];
    for point_index in 0..n {
        let point = all_points[point_index];
        let mut bad = Vec::new();
        for (triangle_index, triangle) in triangles.iter().enumerate() {
            if in_circumcircle(
                all_points[triangle[0]],
                all_points[triangle[1]],
                all_points[triangle[2]],
                point,
            ) {
                bad.push(triangle_index);
            }
        }
        if bad.is_empty() {
            continue;
        }
        let mut edges: Vec<(usize, usize)> = Vec::new();
        for &triangle_index in &bad {
            let [a, b, c] = triangles[triangle_index];
            for (first, second) in [(a, b), (b, c), (c, a)] {
                let edge = if first < second {
                    (first, second)
                } else {
                    (second, first)
                };
                if let Some(position) = edges.iter().position(|candidate| *candidate == edge) {
                    edges.swap_remove(position);
                } else {
                    edges.push(edge);
                }
            }
        }
        let mut next_triangles = Vec::with_capacity(triangles.len() + edges.len());
        for (index, triangle) in triangles.iter().enumerate() {
            if !bad.contains(&index) {
                next_triangles.push(*triangle);
            }
        }
        for (first, second) in edges {
            let mut triangle = [first, second, point_index];
            if orientation(
                all_points[triangle[0]],
                all_points[triangle[1]],
                all_points[triangle[2]],
            ) < 0.0
            {
                triangle.swap(0, 1);
            }
            if orientation(
                all_points[triangle[0]],
                all_points[triangle[1]],
                all_points[triangle[2]],
            )
            .abs()
                > 1e-18
            {
                next_triangles.push(triangle);
            }
        }
        triangles = next_triangles;
    }
    triangles
        .into_iter()
        .filter(|triangle| triangle.iter().all(|index| *index < n))
        .collect()
}

fn jittered_points(points: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let (min_x, max_x, min_y, max_y) = bounds(points);
    let extent = (max_x - min_x).max(max_y - min_y).max(1.0);
    let epsilon = extent * 1e-8;
    points
        .iter()
        .enumerate()
        .map(|(index, point)| {
            let hash_x = ((index * 73 + 19) % 97) as f64 / 97.0 - 0.5;
            let hash_y = ((index * 41 + 7) % 89) as f64 / 89.0 - 0.5;
            [point[0] + epsilon * hash_x, point[1] + epsilon * hash_y]
        })
        .collect()
}

fn bounds(points: &[[f64; 2]]) -> (f64, f64, f64, f64) {
    let mut min_x = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for point in points {
        min_x = min_x.min(point[0]);
        max_x = max_x.max(point[0]);
        min_y = min_y.min(point[1]);
        max_y = max_y.max(point[1]);
    }
    (min_x, max_x, min_y, max_y)
}

fn orientation(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn in_circumcircle(a: [f64; 2], b: [f64; 2], c: [f64; 2], point: [f64; 2]) -> bool {
    let ax = a[0] - point[0];
    let ay = a[1] - point[1];
    let bx = b[0] - point[0];
    let by = b[1] - point[1];
    let cx = c[0] - point[0];
    let cy = c[1] - point[1];
    let determinant = (ax * ax + ay * ay) * (bx * cy - cx * by)
        - (bx * bx + by * by) * (ax * cy - cx * ay)
        + (cx * cx + cy * cy) * (ax * by - bx * ay);
    let orient = orientation(a, b, c);
    if orient > 0.0 {
        determinant > 0.0
    } else {
        determinant < 0.0
    }
}
