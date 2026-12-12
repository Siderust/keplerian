# Changelog

All notable changes to this project will be documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
This project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.5.2] - 2026-12-12
### Fix
- **docs**: resolve the license link on docs.rs (#12)
- **docs**: resolve the license link on docs.rs

## [0.5.1] - 2026-10-21

### Added
- `KeplerianElements::to_geometry()` projects into validated affn conic geometry
  without a stored duplicate. Document signed hyperbolic axes, degree/radian
  conversion and exact-vs-tolerant parabolic classification.

### Changed
- Reuse affn's ZXZ rotation for Cartesian conversion, removing the independent
  orbital rotation implementation and computing its coefficients only once.
- Require the published affn 0.12.1 release.
- Keep public fields, constructors, `CartesianState`, Serde and anomaly wrapping
  unchanged. Regression tests cover singularities and large/negative anomalies.

## [0.5.0] - 2026-10-18

### Changed

- **Breaking:** upgrade `affn` to `0.12`, preserving existing features. Public
  geometry types now share affn 0.12; downstream callers must use a compatible
  version. No compatibility wrappers or geometry algorithms are added.

## [0.4.0] - 2026-10-11

### Changed

- **Breaking:** upgrade `affn` to `0.11`. Public geometry types and traits now
  use this version; downstream crates must use the same compatible `affn` version.

## [0.3.0] - 2026-09-29

### Changed

- Bump `affn` to `0.10` for first-class `no_std` support (closes [#5](https://github.com/Siderust/keplerian/issues/5)).
- Forward `affn`/`qtty` features explicitly: `std` implies `alloc` and enables
  `qtty/std` + `affn/std`; `alloc` enables `qtty/alloc` + `affn/alloc`.
- `serde` now implies `alloc` (matching `affn` 0.10).
- Use `qtty::{Real, Scalar, Transcendental}` for float math so `no_std` builds
  compile without pulling `std` through dependencies.
- Refresh transitive dependency lockfile (`thiserror`, `serde`, proc-macro stack).

## [0.2.1] - 2026-06-21

### Changed

- Update affn version 0.8.0

## [0.2.0] - 2026-05-26

### Added

- `MeanAnomaly`, `TrueAnomaly`, `EccentricAnomaly`, `HyperbolicAnomaly`,
  `ParabolicAnomaly` typed anomaly newtypes; all anomaly solver functions now
  accept and return these typed values instead of raw `Radians` or `f64`.
- `AnomalyOptions::try_new(max_iter, tol)` fallible constructor; fields are now
  private; `max_iter()` and `tol()` accessors added.
- `AnomalyError::InvalidOptions` variant for invalid solver configuration.
- `ConicRegime` and `EccentricityError` moved to `eccentricity` module;
  `elements::ConicRegime` is a re-export for backwards compatibility.
- `Eccentricity::try_new`, `new_elliptic`, `new_hyperbolic`, `parabolic`,
  `classify` constructors.
- `parabolic_from_mean`, `true_from_parabolic`, `parabolic_from_true` parabolic
  anomaly helpers (replaces the old `kepler_parabolic` raw-f64 function).
- `KeplerianElements::try_to_cartesian` fallible Cartesian conversion (replaces
  infallible `to_cartesian`).
- `ConversionError::IncoherentRegime` — returned when the semi-major axis sign
  is inconsistent with the eccentricity regime.
- `a`/`e` coherence check in `KeplerianElements::new`: elliptic requires `a > 0`;
  hyperbolic requires `a < 0`.
- `TransferError` enum for fallible transfer helpers.
- `try_orbital_period`, `try_hohmann_delta_v`, `try_vis_viva_speed`,
  `try_escape_speed` fallible variants of transfer functions.
- `prelude` module re-exporting the most commonly used public items.
- `#![cfg_attr(not(feature = "std"), no_std)]` — crate is now no-std capable
  with `alloc` feature for heap-using APIs.
- `Clone` derive on `LambertError`; `PartialEq` and serde derives on
  `LambertDiagnostics`, `LambertBranch`, `NRevBranch`, `TypedLambertSolution`.
- CI: additional checks for `--features serde` and `--features alloc,serde`
  no-default-features combinations.

### Changed

- `KeplerProblem.mu` field is now private; use `mu()` accessor.
- `TransferCandidate.total_dv` renamed to `endpoint_speed_sum`.
- `kepler_parabolic` renamed to `parabolic_from_mean`; accepts and returns
  `ParabolicAnomaly` instead of raw `f64`.

### Removed

- Infallible `KeplerianElements::to_cartesian`; replaced by
  `try_to_cartesian`.
- `AnomalyOptions` struct literal construction (fields privatised); use
  `AnomalyOptions::try_new`.

## [0.1.0] - 2026-05-22

### Added

- `Eccentricity` newtype with `new_unchecked` constructor; compile-time
  validation enforced.
- `AnomalyOptions` control struct and `AnomalyError` for all iterative solvers.
- Elliptic anomaly solvers: `eccentric_from_mean`, `true_from_eccentric`,
  `eccentric_from_true`, `mean_from_eccentric`.
- Hyperbolic anomaly solvers: `hyperbolic_from_mean`, `true_from_hyperbolic`.
- `KeplerianElements<F>` — six classical elements typed over an `affn` frame;
  conversions `from_cartesian`.
- `KeplerProblem<C, F>` — two-body IVP solver; `new` + `propagate`.
- Lambert boundary-value solver (`lambert`, `lambert_n_rev`) with multi-rev
  support.
- Transfer invariants: `specific_orbital_energy`, `specific_angular_momentum`,
  `vis_viva_speed`, `orbital_period`, `escape_speed`, `hohmann_delta_v`.
- `CartesianState` Cartesian state type.
- `KeplerError` crate-level error family.
- `alloc`-gated `search` module: Lambert transfer-search grids.
- Optional `serde` feature for public data types.
- CI workflow with fmt, Clippy, no-std/alloc checks, tests, and doc-test jobs.
- Audit, deny, coverage (llvm-cov ≥ 90 % line rate), and Miri jobs.
- Publish workflow triggered on `v*.*.*` tags.

[0.2.0]: https://github.com/siderust/keplerian/releases/tag/v0.2.0
[0.1.0]: https://github.com/siderust/keplerian/releases/tag/v0.1.0
