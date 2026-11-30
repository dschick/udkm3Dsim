# Roadmap

udkm3Dsim grows out of notebooks on the chiral domain walls of Kerber et al. 2020. udkm1Dsim stays
the 1D engine: dielectric tensors, multilayer Jones matrices, and fields. udkm3Dsim only adds the
lateral dimensions, the far field, and the imaging methods. Anything that is really a 1D feature
goes upstream into udkm1Dsim.

## Architecture

```
udkm1Dsim (>=3.0)                 udkm3Dsim
-----------------                 ---------------------------------------------------------
Layer, Structure, Dielectric  ->  Sample3D = structures x LateralGrid x magnetization maps
Elzo / Berreman*:                 textures: magnons, domains, skyrmions, AFM Néel vectors
  inhomogeneous_jones_matrices -> ColumnApproximation: R(r), T(r) -> near field -> orders
  calc_stack_fields (E, E_phi) -> DWBA: <E~_out(-m)| d_eps_q |E_in(m)> -> orders
  calc_layer_dielectric_tensor -> DWBA: d_eps_q(z) by lateral FFT
                                  FarField: intensity, theta_out, psi, analyzer
                                  imaging: FTH, ptychography, (laminography)
```

All methods return a `FarField` on the reciprocal grid of the sample, so that they can be compared
order by order.

## Milestones

### 0.1: draft (this commit)

- [x] package skeleton, CI, ruff, pytest against udkm1Dsim 3.0.0b1 from PyPI
- [x] `LateralGrid`, `Sample3D` with layer and depth maps, sublattices, and labels
- [x] `ColumnApproximation` in reflection and transmission, any azimuth, optional probe
- [x] `DWBA` in reflection, validated against the derivative of the Berreman reflection and
  against the column approximation for λ/Λ → 0
- [x] textures: magnons, stripe domains with chiral walls, skyrmions, AFM sublattices
- [x] FTH (hologram, reconstruction) and the ptychography forward model
- [x] XMLD of antiferromagnetic domains in transmission (Berreman formalism)

### 0.2: port the science and harden the API

- [x] compare the in-plane orders of the column approximation with the DWBA: the column
  approximation overestimates them at grazing incidence by up to ~15x (M edges) and ~400x
  (L edges)
- [x] port `kerber2020_chiral_domain_walls.ipynb` into `examples/01-...` with the DWBA: it
  confirms the dichroism profiles, removes the psi dependence of the sum signal (a flux-factor
  artifact of the column approximation), and distinguishes the chiralities of Néel walls
  (~21 % vs ~18 %), which the column approximation cannot
- [ ] speed up the Kerber example (~5 min): reuse the Jones matrices of equal wall directions
  instead of recalculating all columns for every azimuth
- [ ] run the example notebooks in CI (nbconvert or nbmake)
- [ ] `Result`-like output with metadata and HDF5 save/load, following udkm1Dsim conventions
- [ ] detector mapping: orders to pixels of a flat detector at a given distance and orientation,
  incl. finite beam size and coherence (convolution in q)
- [ ] docs (Sphinx + myst-nb gallery as in udkm1Dsim), Read the Docs
- [ ] release 0.2.0 on PyPI after udkm1Dsim 3.0.0 is final; pin `udkm1Dsim>=3.0,<4`

### 0.3: DWBA extensions

- [ ] transmission DWBA: reciprocal fields for waves incident from below the membrane (needs
  fields for incidence from the substrate side in udkm1Dsim, or a flipped structure)
- [ ] vectorize the reciprocal fields over energies/angles for orders in the plane of incidence
  (the azimuth is constant there), and cache them per exit direction
- [ ] memory: compute `Δε_q` only for the requested orders instead of the full FFT
- [ ] laterally varying structures in the DWBA (labels), i.e. topography and masks, by the
  layer-wise contrast against an averaged reference
- [ ] second-order DWBA (diffuse multiple scattering) as an option for strong contrast

### 0.4: antiferromagnets and XMLD

- [ ] examples: AFM domains (NiO, CoO-like) with the Néel vector textures in reflection and
  transmission, XMLD vs. azimuth, and linear-polarization scans
- [ ] AFM magnons: the two precessing sublattices from a Néel vector and net-moment texture
- [ ] MLD form factors per sublattice from literature data in udkm1Dsim (upstream)

### 0.5: imaging

- [ ] holography: example with an Au mask, object aperture, and several reference holes,
  extended references (HERALDO), and helicity difference images
- [ ] ptychography: ePIE/rPIE reconstruction (or an interface to PtyPy / PtychoShelves data
  formats), position errors, partial coherence by probe modes, and polarization-resolved
  (vectorial) ptychography with the Jones matrices of the columns
- [ ] laminography: 3D magnetization volumes `m(x, y, z)` as depth-resolved columns; projection
  along tilted rays by shearing every layer by `z cot(theta)` along the beam (multislice), sample
  rotation about the normal via the azimuth, and a simple filtered back-projection / iterative
  reconstruction for validation
- [ ] reflection imaging: coherent diffractive imaging in reflection with the DWBA forward model

### Later

- [ ] time dependence: magnetization movies from micromagnetics (mumax3/OOMMF readers) and
  udkm1Dsim `Magnetization` results as columns, pump-probe delay scans
- [ ] strain and temperature maps per column, as udkm1Dsim supports them
- [ ] GPU (CuPy) backend for the FFTs and the depth integrals

## Open questions

- Package name: `udkm3Dsim` for now. "3D" means "laterally resolved multilayer", which may be
  confused with full 3D FDTD solvers. Alternatives: `udkm2Dsim`, `udkmLateral`.
- Geometry conventions follow udkm1Dsim: z out of the sample, the beam along +y at azimuth 0,
  grazing angles. Ptychography and holography use normal incidence (theta = 90 deg).
- The column approximation uses one Jones matrix per column at the angle of incidence. Is a
  per-order evaluation at the exit angle worth adding as a cheap intermediate between the column
  approximation and the DWBA?
