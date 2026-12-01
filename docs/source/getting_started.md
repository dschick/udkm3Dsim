# Getting Started

**udkm3Dsim** calculates the resonant X-ray and XUV scattering of laterally inhomogeneous
samples, e.g. magnetic domains, domain walls, skyrmions, and spin waves.
It builds on the multilayer formalisms of [udkm1Dsim](https://udkm1dsim.readthedocs.io), which
provide the dielectric tensors, Jones matrices, and fields of every lateral column of the sample.

## Installation

**udkm3Dsim** is not released yet and is installed from its repository.
It requires **udkm1Dsim** 3, whose pre-releases are installed from PyPI.

::::{tab-set}

:::{tab-item} pip

    pip install git+https://github.com/dschick/udkm3Dsim.git

:::

:::{tab-item} development

    git clone https://github.com/dschick/udkm3Dsim.git
    cd udkm3Dsim
    pip install -e .

:::

::::

## Design

A {py:class}`LateralGrid <udkm3Dsim.grid.LateralGrid>` defines the periodic lateral grid of
columns.
A {py:class}`Sample3D <udkm3Dsim.sample.Sample3D>` places one or several udkm1Dsim
{py:class}`Structure <udkm1Dsim.structures.structure.Structure>`s on this grid and holds the
magnetization maps of their layers, either for all repetitions of a layer or per layer index for
depth profiles, also with several sublattices.
The {py:mod}`textures <udkm3Dsim.textures>` provide common magnetization maps, e.g. plane-wave
magnons, stripe domains with chiral Néel or Bloch walls, chiral spin spirals, and skyrmions.

Two simulations calculate the scattering of such a sample:

- The {py:class}`ColumnApproximation <udkm3Dsim.columns.ColumnApproximation>` treats every
  column as a laterally homogeneous multilayer, whose Jones matrix gives the local near field in
  reflection or transmission.
  Its lateral Fourier transform gives the diffraction orders.
  Columns of equal magnetization share one udkm1Dsim calculation.
- The {py:class}`DWBA <udkm3Dsim.dwba.DWBA>` treats the lateral inhomogeneity as a perturbation
  of the laterally averaged multilayer {cite:p}`flewett2021`.
  It includes the different angles of incidence and exit, refraction, absorption, and multiple
  reflections of every diffraction order.

Both return a {py:class}`FarField <udkm3Dsim.farfield.FarField>` with the intensities of the
orders relative to the incoming flux, their exit angles, and their deflection out of the plane of
incidence.
The {py:mod}`imaging <udkm3Dsim.imaging>` module adds Fourier-transform holography and the
ptychography forward model.

## Conventions

The conventions follow **udkm1Dsim**:

- The surface normal $z$ points out of the sample, the beam propagates along $+y$ at azimuth 0,
  and the $\sigma$ polarization is along $x$. Angles are grazing angles.
- User inputs with units are [pint](https://pint.readthedocs.io) quantities, e.g. `u.nm`,
  `u.deg`, and `u.eV`. Plain arrays are in SI units (m, 1/m, rad), also for the coordinates and
  angles of the textures.
- Arrays are shaped `(Ny, Nx, M energies, N angles, ...)`. Jones vectors and matrices use the
  $(\sigma, \pi)$ basis.
- The default formalism `ud.Elzo` is linear in the magnetization. X-ray magnetic linear dichroism
  and exact second-order terms require `ud.BerremanStepanov`.

## Quick Start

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
print(ff.order((4, 0)), ff.order((4, 0), "theta_out"))  # +1 order at 20.5 deg

dwba = u3.DWBA(sample, 54 * u.eV, np.r_[45] * u.deg)
print(dwba.far_field("circ +", orders=[(4, 0), (-4, 0)]).order((4, 0)))
```

The [examples](examples/index) show these steps in detail.
