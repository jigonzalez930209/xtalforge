//! Face construction and vector helpers for convex polyhedra.

pub(crate) fn cap_face(
    vertices: &[[f64; 3]],
    points: &[[f64; 3]],
    normal: [f64; 3],
) -> Option<Vec<usize>> {
    if points.len() < 3 {
        return None;
    }
    let mut total = [0.0; 3];
    for point in points {
        total = add(total, *point);
    }
    let count = points.len() as f64;
    let centre = [total[0] / count, total[1] / count, total[2] / count];
    let (u, v) = plane_basis(normal);
    let mut ordered: Vec<(f64, [f64; 3])> = points
        .iter()
        .map(|point| {
            let delta = subtract(*point, centre);
            (dot(delta, v).atan2(dot(delta, u)), *point)
        })
        .collect();
    ordered.sort_by(|first, second| {
        first
            .0
            .partial_cmp(&second.0)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut face = Vec::with_capacity(ordered.len());
    for (_, point) in ordered {
        let mut index = None;
        for (candidate, vertex) in vertices.iter().enumerate() {
            if norm(subtract(*vertex, point)) < 1e-8 {
                index = Some(candidate);
                break;
            }
        }
        if let Some(index) = index {
            face.push(index);
        }
    }
    if face.len() < 3 {
        return None;
    }
    let area_normal = polygon_normal(vertices, &face);
    if dot(area_normal, normal) < 0.0 {
        face.reverse();
    }
    Some(face)
}

fn polygon_normal(vertices: &[[f64; 3]], face: &[usize]) -> [f64; 3] {
    let mut normal = [0.0; 3];
    for (position, &index) in face.iter().enumerate() {
        let Some(&next) = face.get((position + 1) % face.len()) else {
            continue;
        };
        let (Some(a), Some(b)) = (vertices.get(index), vertices.get(next)) else {
            continue;
        };
        normal[0] += (a[1] - b[1]) * (a[2] + b[2]);
        normal[1] += (a[2] - b[2]) * (a[0] + b[0]);
        normal[2] += (a[0] - b[0]) * (a[1] + b[1]);
    }
    normal
}

fn plane_basis(normal: [f64; 3]) -> ([f64; 3], [f64; 3]) {
    let reference = if normal[0].abs() < 0.9 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 1.0, 0.0]
    };
    let u = normalize(cross(normal, reference));
    let v = normalize(cross(normal, u));
    (u, v)
}

pub(crate) fn push_vertex(vertices: &mut Vec<[f64; 3]>, polygon: &mut Vec<usize>, point: [f64; 3]) {
    for (index, vertex) in vertices.iter().enumerate() {
        if norm(subtract(*vertex, point)) < 1e-9 {
            polygon.push(index);
            return;
        }
    }
    let index = vertices.len();
    vertices.push(point);
    polygon.push(index);
}

pub(crate) fn add(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] + second[0],
        first[1] + second[1],
        first[2] + second[2],
    ]
}

pub(crate) fn subtract(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ]
}

pub(crate) fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

pub(crate) fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

pub(crate) fn norm(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}

pub(crate) fn normalize(vector: [f64; 3]) -> [f64; 3] {
    let length = norm(vector);
    if length < 1e-12 {
        [0.0; 3]
    } else {
        [vector[0] / length, vector[1] / length, vector[2] / length]
    }
}
