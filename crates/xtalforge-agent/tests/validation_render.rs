//! SVG/PNG determinism and committed render goldens (Task 24.2.10).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_agent::render::{RenderOptions, render_png, render_svg};
use xtalforge_io::registry::read_with;

const NACL: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn svg_and_png_are_deterministic_and_match_the_goldens() {
    let structure = read_with(NACL, "cif").expect("NaCl");
    let options = RenderOptions {
        width: 320,
        height: 240,
        ..Default::default()
    };
    let svg = render_svg(&structure, &options).expect("svg");
    assert_eq!(svg, render_svg(&structure, &options).expect("svg again"));
    let png = render_png(&structure, &options).expect("png");
    assert_eq!(png, render_png(&structure, &options).expect("png again"));
    let repository = root();
    let expected_svg =
        std::fs::read_to_string(repository.join("tests/reference/core/render/nacl.svg")).unwrap();
    let expected_png =
        std::fs::read(repository.join("tests/reference/core/render/nacl.png")).unwrap();
    assert_eq!(svg, expected_svg);
    assert_eq!(png, expected_png);
}
