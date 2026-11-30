# udkm3Dsim

Laterally inhomogeneous resonant X-ray/XUV scattering on top of udkm1Dsim 3 (see README.md and
ROADMAP.md). udkm1Dsim is the 1D engine. Features that are really 1D belong upstream there.

## Commands

- tests: `uv run --group test python -m pytest tests/`
- lint: `uvx ruff check . && uvx ruff format --check .` (line length 99)
- docs: `uv run --extra docs make -C docs html` (Read the Docs config in `.readthedocs.yaml`)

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

## Physics lessons (keep in mind)

- The DWBA reciprocal field uses the *reversed* magnetization (`E_phi`, Onsager) and a flipped
  sigma component, so that amplitudes are in the (sigma, pi) basis of udkm1Dsim. It is verified
  as the exact first-order derivative of the Berreman reflection (tests/test_dwba.py).
- Validate DWBA changes against exact limits and symmetries, not against the column
  approximation alone: q -> 0 limit (Berreman), the mirror x -> -x (CL <-> CR, +q <-> -q,
  Néel chirality kept, Bloch reversed), and thick films at short wavelengths (depth phase).
- The column approximation is wrong where incidence and exit angles differ (in-plane orders at
  grazing incidence, up to ~400x at the Fe L edges) and in the psi dependence of sums (flux
  factor). It cannot distinguish chiralities that only differ by exchanging +q and -q.
- Structures of a Sample3D are aligned at their bottom; udkm1Dsim references T to 1 nm of
  vacuum substrate below each structure.

## Examples

- `examples/NN-name.ipynb`, run by
  `cd examples && uv run --group examples jupyter nbconvert --to notebook --execute --inplace NN-name.ipynb`.
- Style of the udkm1Dsim examples: procedural code, one literature reference per notebook, MBI
  styles with fallback, one sentence per line in markdown, numbers in the prose must match the
  outputs (re-check after any physics change).
