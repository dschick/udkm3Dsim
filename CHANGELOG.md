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
- Example `01-kerber2020_chiral_domain_walls.ipynb`: circular dichroism of chiral Néel and
  Bloch walls after Kerber et al., Nat. Commun. 11, 6304 (2020), with the beam rotated by the
  azimuth and the comparison of the kinematic model, the column approximation, and the DWBA.
- Example `02-eisebitt2004_holography_maze_domains.ipynb`: Fourier-transform holography of
  maze domains of a Co/Pt multilayer in transmission at the Co L3 edge after Eisebitt et al.,
  Nature 432, 885 (2004), with the Co L2,3 form factors `examples/data/Co_L23.cf` and
  `Co_L23.mf` of Kumberg et al., PRB 108, 054439 (2023), from udkm1Dsim.
- Credits in the README and on the start page of the docs to Samuel Flewett's 3D_XRMS package
  and his publications on the DWBA.
- `textures.spin_spiral`: homogeneous Néel (cycloid) and Bloch (helix) spin spirals.
- Example `03-leveille2021_saf_spin_spiral.ipynb`: circular dichroism of the satellites of chiral
  Néel spin spirals in Pt/CoFeB/Ru synthetic antiferromagnets at the half-order Bragg peaks at the
  Fe L3 edge after Léveillé et al., PRB 104, L060402 (2021), with the DWBA.
- Sphinx documentation for Read the Docs with the API and the example gallery, built as in
  udkm1Dsim by `uv run --extra docs make -C docs html`.
- Example `04-nevot1980_structural_roughness.ipynb`: specular reflectivity of perfect columns
  with Gaussian distributions of heights or strains compared to the Névot-Croce roughness of
  udkm1Dsim, i.e. the Debye-Waller and the Névot-Croce limits, for a Pt surface and a Mo/Si
  multilayer, with the diffuse scattering of the columns.

### Fixed

- The DWBA depth integral is a composite Gauss-Legendre quadrature with segments of at most
  `max_phase` (2 rad), which resolves thick films at short wavelengths, e.g. at the L edges.
