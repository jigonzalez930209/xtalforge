//! Instrument L1 checks: Caglioti, Lorentz-polarization and presets (Task 24.5.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use xtalforge_analysis::{
    Caglioti, Geometry, InstrumentProfile, LineShape, Monochromator, RadiationKind,
    RadiationSource, instrument_presets, preset_by_name,
};

fn analytic_lorentz_polarization(kind: RadiationKind, polarization: f64, two_theta: f64) -> f64 {
    let theta = 0.5 * two_theta.to_radians();
    let denominator = theta.sin() * theta.sin() * theta.cos();
    match kind {
        RadiationKind::XRay => {
            let cosine = two_theta.to_radians().cos();
            2.0 * (1.0 - polarization + polarization * cosine * cosine) / denominator
        }
        RadiationKind::Neutron | RadiationKind::Electron => 1.0 / denominator,
    }
}

#[test]
fn caglioti_fwhm_matches_the_analytic_law() {
    let caglioti = Caglioti {
        u: 0.004,
        v: -0.002,
        w: 0.012,
    };
    for step in 1..=160 {
        let two_theta = f64::from(step);
        let theta = 0.5 * two_theta.to_radians();
        let tangent = theta.tan();
        let expected = (caglioti.u * tangent * tangent + caglioti.v * tangent + caglioti.w)
            .max(1e-8)
            .sqrt()
            .max(1e-4);
        let actual = caglioti.fwhm(two_theta);
        let error = ((actual - expected) / expected).abs();
        assert!(error <= 1e-12, "{two_theta}: {actual} vs {expected}");
    }
    assert_eq!(caglioti.fwhm(f64::NAN), 1e-4);
}

#[test]
fn lorentz_polarization_matches_the_analytic_factor() {
    let mut profile = InstrumentProfile {
        radiation: RadiationSource::xray(1.54184).unwrap(),
        ..InstrumentProfile::default()
    };
    for polarization in [0.0, 0.5, 1.0] {
        profile.monochromator = Monochromator { polarization };
        for step in 1..=160 {
            let two_theta = f64::from(step);
            let expected =
                analytic_lorentz_polarization(RadiationKind::XRay, polarization, two_theta);
            let actual = profile.lorentz_polarization(two_theta);
            let error = ((actual - expected) / expected).abs();
            assert!(
                error <= 1e-12,
                "p={polarization} {two_theta}: {actual} vs {expected}"
            );
        }
    }
    profile.radiation = RadiationSource::neutron(1.909).unwrap();
    for step in 1..=160 {
        let two_theta = f64::from(step);
        let expected = analytic_lorentz_polarization(RadiationKind::Neutron, 0.5, two_theta);
        let actual = profile.lorentz_polarization(two_theta);
        let error = ((actual - expected) / expected).abs();
        assert!(error <= 1e-12, "{two_theta}: {actual} vs {expected}");
    }
}

#[test]
fn presets_are_unique_valid_and_documented() {
    let presets = instrument_presets();
    assert_eq!(presets.len(), 7);
    let mut names = BTreeSet::new();
    for preset in &presets {
        preset.validate().unwrap();
        assert!(names.insert(preset.name), "duplicate {}", preset.name);
        assert!(!preset.label.is_empty());
        assert!(preset.profile.radiation.wavelength > 0.0);
    }
    let lab = preset_by_name("lab-cu-ka").unwrap();
    assert_eq!(lab.geometry, Geometry::BraggBrentano);
    assert!((lab.profile.radiation.wavelength - 1.54184).abs() <= 1e-12);
    let caglioti = lab.profile.caglioti.unwrap();
    assert!((caglioti.u - 0.004).abs() <= 1e-12);
    assert!((caglioti.v + 0.002).abs() <= 1e-12);
    assert!((caglioti.w - 0.012).abs() <= 1e-12);
    let synchrotron = preset_by_name("synchrotron").unwrap();
    assert_eq!(synchrotron.geometry, Geometry::DebyeScherrer);
    assert!((synchrotron.profile.radiation.wavelength - 0.5).abs() <= 1e-12);
    assert_eq!(synchrotron.profile.shape, LineShape::PseudoVoigt);
    assert!((synchrotron.profile.eta - 0.7).abs() <= 1e-12);
    assert!((synchrotron.profile.monochromator.polarization - 0.95).abs() <= 1e-12);
    assert!(preset_by_name("missing").is_err());
    assert!(
        Caglioti {
            u: f64::NAN,
            v: 0.0,
            w: 0.0
        }
        .validate()
        .is_err()
    );
}
