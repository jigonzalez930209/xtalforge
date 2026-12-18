//! Symmetry-triplet parsing accepts uppercase axes (Task 24.2.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::SymOp;

#[test]
fn uppercase_and_lowercase_axes_are_equivalent() {
    let lower = SymOp::parse("1/2-x,1/2+y,1/2-z").unwrap();
    let upper = SymOp::parse("1/2-X,1/2+Y,1/2-Z").unwrap();
    assert_eq!(lower, upper);
    let spaced = SymOp::parse("1/2 - X, 1/2 + Y, 1/2 - Z").unwrap();
    assert_eq!(lower, spaced);
}

#[test]
fn malformed_components_are_still_rejected() {
    assert!(SymOp::parse("x,y").is_err());
    assert!(SymOp::parse("x,y,?").is_err());
    assert!(SymOp::parse("2x,y,z").is_err());
}
