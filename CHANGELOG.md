# Changelog

All notable changes to this project are documented in this file, following
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `LateralGrid` and `Sample3D` with magnetization maps per layer and per layer index,
  sublattices, and several structures by labels, aligned at their bottom.
- `ColumnApproximation` in reflection and transmission for any azimuth and an optional probe.
- `DWBA` in reflection after Flewett et al., PRB 103, 184401 (2021).
- `FarField` with intensities, exit angles, deflection, analyzer, and asymmetries.
- `textures`: magnons, stripe domains with chiral walls, skyrmions, AFM sublattices.
- `imaging`: Fourier-transform holography and the ptychography forward model.
- `DWBA.far_field` takes a list of polarizations, which share the reciprocal fields.
- `wl` property of the column and DWBA simulations.

### Fixed

- The DWBA depth integral is a composite Gauss-Legendre quadrature with segments of at most
  `max_phase` (2 rad), which resolves thick films at short wavelengths, e.g. at the L edges.
