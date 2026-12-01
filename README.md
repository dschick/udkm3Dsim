# udkm3Dsim

Laterally inhomogeneous ("3D") resonant X-ray and XUV scattering built on the
[udkm1Dsim](https://github.com/dschick/udkm1Dsim) toolbox (version 3).

The sample is pixelated laterally into columns. Every column is a udkm1Dsim multilayer with its
own magnetization per layer, so that depth profiles, several sublattices, and several structures
(e.g. holography masks) are possible. The multilayer formalisms of udkm1Dsim provide the
dielectric tensors, Jones matrices, and fields, from which udkm3Dsim calculates the near field
and the diffraction orders.

> **Status:** pre-alpha draft. The API will change. See [ROADMAP.md](ROADMAP.md).

## Features

- `LateralGrid`, `Sample3D`: periodic grid of columns; magnetization maps per layer (all
  repetitions) or per layer index (depth profiles); `(Ny, Nx, P, 3)` maps for `P` sublattices;
  several structures placed by an integer `labels` map and aligned at their bottom.
- `textures`: plane-wave magnons and their superpositions, stripe domains with chiral Néel or
  Bloch walls, chiral spin spirals, skyrmions, two-sublattice antiferromagnets from a Néel
  vector.
- `ColumnApproximation`: local (Kirchhoff) approximation in **reflection** and **transmission**
  (projection approximation of membranes), any azimuth, optional complex probe. Columns of equal
  magnetization share one udkm1Dsim calculation.
- `DWBA`: distorted-wave Born approximation in reflection after
  [Flewett et al., PRB 103, 184401 (2021)](https://doi.org/10.1103/PhysRevB.103.184401). It uses
  the exact fields of the laterally averaged multilayer for the incoming wave and, by reciprocity
  with reversed magnetization, for every exit direction. Different angles of incidence and exit,
  refraction, absorption, and multiple reflections are therefore included.
- `FarField`: intensities relative to the incoming flux, exit angles `theta_out`, deflection
  `psi`, evanescent orders as `nan`, analyzer, asymmetries.
- `imaging`: Fourier-transform holography with reference holes and the ptychography forward model
  in transmission.

## Credits

The DWBA of udkm3Dsim follows the work of Samuel Flewett, whose Python package
[3D_XRMS](https://github.com/sflewett/3D_XRMS) simulates the X-ray resonant magnetic scattering
of 3D magnetization distributions, e.g. from micromagnetic simulations. Please also cite his
publications when using the DWBA:

- S. Flewett, E. Burgos-Parra, M. Garrido Strelow, Y. Sassi, C. Léveillé, F. Ajejas, N. Reyren,
  and N. Jaouen, *General treatment of off-specular resonant soft x-ray magnetic scattering using
  the distorted-wave Born approximation: Numerical algorithm and experimental studies with hybrid
  chiral domain structures*,
  [Phys. Rev. B 103, 184401 (2021)](https://doi.org/10.1103/PhysRevB.103.184401).
- C. Léveillé, S. Flewett, E. Burgos-Parra, Y. Sassi, W. Legrand, F. Ajejas, V. Cros, N. Reyren,
  and N. Jaouen, *Chiral spin spiral in synthetic antiferromagnets probed by circular dichroism in
  x-ray resonant magnetic scattering*,
  [Phys. Rev. B 104, L060402 (2021)](https://doi.org/10.1103/PhysRevB.104.L060402).
- E. Burgos-Parra, Y. Sassi, W. Legrand, F. Ajejas, C. Léveillé, P. Gargiani, M. Valvidares,
  N. Reyren, V. Cros, N. Jaouen, and S. Flewett, *Probing of three-dimensional spin textures in
  multilayers by field dependent X-ray resonant magnetic scattering*,
  [Sci. Rep. 13, 11711 (2023)](https://doi.org/10.1038/s41598-023-38029-5).

## Validation

The tests check that

- uniform samples reproduce the Jones matrices of udkm1Dsim exactly in reflection and
  transmission,
- the DWBA agrees with the column approximation in intensity and amplitude for λ/Λ → 0, being the
  exact first-order derivative of the Berreman reflection,
- the DWBA deviates strongly from the column approximation for orders in the plane of incidence at
  λ/Λ ≈ 0.1, where incidence and exit angles differ,
- FTH reconstructs the object with its XMCD contrast at the reference separation,
- antiferromagnetic domains give XMLD contrast with linear polarization, but no XMCD.

**Elzo vs. Berreman:** `ud.Elzo` (the default) is linear in the magnetization. It is fast and
accurate for the first-order magnetic orders. Use `formalism=ud.BerremanStepanov` for XMLD, for
second-order terms, and for quantitative comparisons with the DWBA.

## Quick start

```python
import numpy as np
import udkm1Dsim as ud
import udkm3Dsim as u3

u = ud.u
Fe = ud.Atom(
    "Fe",
    atomic_form_factor_path="examples/data/Fe_XUV.cf",
    magnetic_form_factor_path="examples/data/Fe_XUV.mf",
)
film = ud.Layer(
    "Fe",
    "Fe",
    structural=ud.StructuralParameters(thickness=5 * u.nm, density=7874 * u.kg / u.m**3),
    optical=ud.OpticalParameters(dielectric=ud.Dielectric.from_atoms(Fe)),
)
S = ud.Structure("Fe film")
S.add_sub_structure(film, 1)

grid = u3.LateralGrid(128, 100 / 32 * u.nm)  # 4 periods of a 100 nm magnon
X, Y = grid.meshgrid()
sample = u3.Sample3D(S, grid)
sample.set_magnetization(
    film, u3.textures.magnons(X, Y, [1, 0, 0], [0, 2 * np.pi / 100e-9], np.deg2rad(10), 0.5)
)

cols = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[45] * u.deg)
ff = cols.far_field("circ +")
print(ff.order((4, 0)), ff.order((4, 0), "theta_out"))  # +1 order: 3.2e-7 at 20.5 deg

dwba = u3.DWBA(sample, 54 * u.eV, np.r_[45] * u.deg)
print(dwba.far_field("circ +", orders=[(4, 0), (-4, 0)]).order((4, 0)))  # 1.4e-6
```

## Documentation

The documentation with the API and the examples is built by Sphinx:

```bash
uv run --extra docs make -C docs html
```

## Development

```bash
uv sync --group test
uv run --group test python -m pytest tests/
uvx ruff check . && uvx ruff format --check .
```

udkm1Dsim 3.0.0 is not released yet, so the dependency `udkm1Dsim>=3.0.0b1,<4` takes its
pre-releases from PyPI. For co-development, uncomment the `[tool.uv.sources]` entry in
`pyproject.toml` to use a neighboring editable checkout.
