from pathlib import Path

import numpy as np
import pytest
import udkm1Dsim as ud

import udkm3Dsim as u3

u = ud.u
DATA = Path(__file__).parent / "data"


@pytest.fixture(scope="session")
def Fe():
    return ud.Atom(
        "Fe",
        atomic_form_factor_path=str(DATA / "Fe_XUV.cf"),
        magnetic_form_factor_path=str(DATA / "Fe_XUV.mf"),
    )


@pytest.fixture(scope="session")
def Co():
    return ud.Atom(
        "Co",
        atomic_form_factor_path=str(DATA / "Co_L23.cf"),
        magnetic_form_factor_path=str(DATA / "Co_L23.mf"),
        mld_form_factor_path=str(DATA / "Co_L3.mf2"),
    )


def layer(name, atom, thickness, density):
    return ud.Layer(
        name,
        name,
        structural=ud.StructuralParameters(
            thickness=thickness * u.nm, density=density * u.kg / u.m**3
        ),
        optical=ud.OpticalParameters(dielectric=ud.Dielectric.from_atoms(atom)),
    )


@pytest.fixture
def fe_film(Fe):
    """thin Fe film on Si for reflection at the Fe M edges"""
    film = layer("Fe", Fe, 5, 7874)
    S = ud.Structure("Fe film")
    S.add_sub_structure(film, 1)
    S.add_substrate(layer("Si", ud.Atom("Si", atomic_form_factor_source="henke"), 1, 2330))
    return S, film


@pytest.fixture
def fe_membrane(Fe):
    """free-standing Fe membrane in vacuum for transmission"""
    film = layer("Fe", Fe, 10, 7874)
    S = ud.Structure("Fe membrane")
    S.add_sub_structure(film, 1)
    return S, film


@pytest.fixture
def magnon_grid():
    """grid of one period of a long-wavelength magnon of 2 µm"""
    return u3.LateralGrid(32, 2000 / 32 * u.nm)


def magnon_map(grid, field, k_dir, cone_deg=10, ellipticity=0.5):
    X, Y = grid.meshgrid()
    k = 2 * np.pi / (grid.shape[1] * grid.pixel_size.to("m").magnitude)
    return u3.textures.magnons(
        X, Y, field, np.asarray(k_dir) * k, np.deg2rad(cone_deg), ellipticity
    )
