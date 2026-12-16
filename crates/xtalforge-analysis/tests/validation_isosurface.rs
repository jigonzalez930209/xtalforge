//! Marching-cubes isosurfaces against scikit-image (Task 24.9.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{TriangleMesh, isosurface};
use xtalforge_io::grid::Grid3;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn grid(case: &serde_json::Value) -> Grid3 {
    let shape = case["shape"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap() as usize)
        .collect::<Vec<_>>();
    let shape = [shape[0], shape[1], shape[2]];
    let step = case["step"].as_f64().unwrap();
    let origin = [
        case["origin"][0].as_f64().unwrap(),
        case["origin"][1].as_f64().unwrap(),
        case["origin"][2].as_f64().unwrap(),
    ];
    let center = [
        case["center"][0].as_f64().unwrap(),
        case["center"][1].as_f64().unwrap(),
        case["center"][2].as_f64().unwrap(),
    ];
    let mut data = Vec::with_capacity(shape[0] * shape[1] * shape[2]);
    for z in 0..shape[2] {
        for y in 0..shape[1] {
            for x in 0..shape[0] {
                let position = [
                    origin[0] + x as f64 * step,
                    origin[1] + y as f64 * step,
                    origin[2] + z as f64 * step,
                ];
                let distance = ((position[0] - center[0]).powi(2)
                    + (position[1] - center[1]).powi(2)
                    + (position[2] - center[2]).powi(2))
                .sqrt();
                data.push(distance);
            }
        }
    }
    Grid3::new(
        origin,
        [[step, 0.0, 0.0], [0.0, step, 0.0], [0.0, 0.0, step]],
        shape,
        data,
        false,
    )
    .unwrap()
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn subtract(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ]
}

fn geometry(mesh: &TriangleMesh) -> (f64, f64) {
    let count = mesh.vertices.len() as f64;
    let centroid = mesh.vertices.iter().fold([0.0; 3], |sum, vertex| {
        [sum[0] + vertex[0], sum[1] + vertex[1], sum[2] + vertex[2]]
    });
    let centroid = [
        centroid[0] / count,
        centroid[1] / count,
        centroid[2] / count,
    ];
    let mut area = 0.0;
    let mut signed_volume = 0.0;
    for triangle in &mesh.triangles {
        let a = mesh.vertices[triangle[0]];
        let b = mesh.vertices[triangle[1]];
        let c = mesh.vertices[triangle[2]];
        let normal = cross(subtract(b, a), subtract(c, a));
        area += 0.5 * dot(normal, normal).sqrt();
        let shifted_a = subtract(a, centroid);
        let shifted_b = subtract(b, centroid);
        let shifted_c = subtract(c, centroid);
        signed_volume += dot(shifted_a, cross(shifted_b, shifted_c)) / 6.0;
    }
    (area, signed_volume.abs())
}

#[test]
fn marching_cubes_matches_scikit_image_area_and_volume() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/isosurfaces.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let area_tolerance = reference.tolerance("area_relative").unwrap();
    let volume_tolerance = reference.tolerance("volume_relative").unwrap();
    let mut worst_area = 0.0_f64;
    let mut worst_volume = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let grid = grid(case);
        let mesh = isosurface(&grid, case["isovalue"].as_f64().unwrap()).unwrap();
        assert_eq!(mesh.triangles.len(), mesh.vertices.len() / 3, "{name}");
        let (area, volume) = geometry(&mesh);
        let expected_area = case["area"].as_f64().unwrap();
        let expected_volume = case["enclosed_volume"].as_f64().unwrap();
        let area_error = (area - expected_area).abs() / expected_area;
        let volume_error = (volume - expected_volume).abs() / expected_volume;
        worst_area = worst_area.max(area_error);
        worst_volume = worst_volume.max(volume_error);
        assert!(
            area_error <= area_tolerance,
            "{name}: area {area} vs {expected_area} ({area_error})"
        );
        assert!(
            volume_error <= volume_tolerance,
            "{name}: volume {volume} vs {expected_volume} ({volume_error})"
        );
    }
    let version = reference
        .tool_versions
        .get("scikit-image")
        .map_or("unknown", String::as_str);
    let oracle = format!("scikit-image {version} marching cubes");
    let _ = record(Measurement::new(
        "isosurface_skimage",
        "sphere, shifted sphere and coarse sphere grids",
        "L2",
        &oracle,
        "max_relative_area_error",
        worst_area,
        area_tolerance,
    ));
    let _ = record(Measurement::new(
        "isosurface_skimage",
        "sphere, shifted sphere and coarse sphere grids",
        "L2",
        &oracle,
        "max_relative_enclosed_volume_error",
        worst_volume,
        volume_tolerance,
    ));
}
