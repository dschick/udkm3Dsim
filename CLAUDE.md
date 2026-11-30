# udkm3Dsim

Laterally inhomogeneous resonant X-ray/XUV scattering on top of udkm1Dsim 3 (see README.md and
ROADMAP.md). udkm1Dsim is the 1D engine. Features that are really 1D belong upstream there.

## Commands

- tests: `uv run --group test python -m pytest tests/`
- lint: `uvx ruff check . && uvx ruff format --check .` (line length 99)

## Conventions (as in udkm1Dsim)

- Frame: z out of the sample, beam along +y at azimuth 0, sigma along x, grazing angles.
- User inputs with units are pint Quantities (`u.nm`, `u.deg`, `u.eV`). Plain arrays inside are SI
  (m, 1/m, rad). Texture functions take coordinates in m and angles in rad.
- Arrays: (Ny, Nx, M energies, N angles, ...). Jones vectors and matrices use the (sigma, pi) basis.
- `ud.Elzo` is linear in the magnetization. XMLD and exact second-order terms need
  `ud.BerremanStepanov`.
- Google-style docstrings, units in round brackets, `CHANGELOG.md` under `[Unreleased]`.
- New physics needs a test against an analytical limit or udkm1Dsim (e.g. uniform samples, the
  DWBA derivative identity, q -> 0 limits).
