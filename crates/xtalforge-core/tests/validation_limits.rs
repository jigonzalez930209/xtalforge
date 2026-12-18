//! Limit budgets exactly at, below and above every boundary (Task 24.2.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::limits::{Budget, LimitLevel, Limits, Profile};
use xtalforge_core::{limits_bounds, limits_check};

const PROFILES: &[(&str, Profile)] = &[
    ("standard", Profile::Standard),
    ("generous", Profile::Generous),
    ("warn_only", Profile::WarnOnly),
    ("huge", Profile::Huge),
];
const BUDGETS: &[&str] = &[
    "drawn",
    "supercell",
    "grid",
    "carbon",
    "nanotube",
    "graphene",
    "phonons",
    "hessian",
];

fn level(profile: &str, budget: &str, estimate: u64) -> LimitLevel {
    limits_check(profile, budget, estimate).unwrap().level
}

#[test]
fn every_budget_boundary_has_the_expected_level() {
    for (name, profile) in PROFILES {
        let limits = Limits::new(*profile);
        for budget in BUDGETS {
            let (soft, hard) = limits_bounds(name, budget).unwrap();
            let parsed = Budget::parse(budget).unwrap();
            assert_eq!((soft, hard), limits.bounds(parsed));
            assert_eq!(level(name, budget, 0), LimitLevel::Ok);
            assert_eq!(level(name, budget, soft.saturating_sub(1)), LimitLevel::Ok);
            assert_eq!(level(name, budget, soft), LimitLevel::Ok);
            match hard {
                Some(hard) => {
                    assert!(
                        hard > soft,
                        "{name}/{budget}: hard {hard} must exceed soft {soft}"
                    );
                    assert_eq!(level(name, budget, soft + 1), LimitLevel::Warn);
                    assert_eq!(level(name, budget, hard - 1), LimitLevel::Warn);
                    assert_eq!(level(name, budget, hard), LimitLevel::Warn);
                    assert_eq!(level(name, budget, hard + 1), LimitLevel::Refuse);
                }
                None => {
                    assert_eq!(level(name, budget, soft + 1), LimitLevel::Warn);
                    assert_eq!(level(name, budget, u64::MAX), LimitLevel::Warn);
                }
            }
        }
    }
}

#[test]
fn unknown_budgets_are_errors_and_unknown_profiles_fall_back() {
    assert!(limits_bounds("standard", "nope").is_err());
    assert!(limits_check("standard", "nope", 1).is_err());
    assert!(Budget::parse("nope").is_err());
    assert_eq!(
        limits_bounds("standard", "supercell").unwrap(),
        limits_bounds("unknown-profile", "supercell").unwrap()
    );
}
