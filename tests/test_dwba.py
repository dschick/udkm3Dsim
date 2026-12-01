import numpy as np
import pytest
from conftest import layer, magnon_map

import udkm1Dsim as ud
import udkm3Dsim as u3

u = ud.u


def test_dwba_specular_equals_column(fe_film, magnon_grid):
    S, film = fe_film
    sample = u3.Sample3D(S, magnon_grid)
    sample.set_magnetization(film, [0, 1, 0])
    args = (sample, 54 * u.eV, np.r_[20, 45] * u.deg)
    ff_col = u3.ColumnApproximation(*args).far_field("circ +")
    ff_dwba = u3.DWBA(*args).far_field("circ +")
    np.testing.assert_allclose(ff_dwba.order((0, 0)), ff_col.order((0, 0)), rtol=1e-10)
    assert ff_dwba.computed.sum() == 1


@pytest.mark.parametrize(
    ("field", "k_dir", "order", "period", "rtol"),
    [
        ([1, 0, 0], [0, 1], (1, 0), 20000, 0.02),
        ([0, 0, 1], [1, 0], (0, 1), 2000, 0.005),
    ],
    ids=["T-MOKE in plane", "forward volume sideways"],
)
def test_dwba_matches_column_for_small_q(fe_film, field, k_dir, order, period, rtol):
    """the DWBA is the exact first order in the lateral contrast, so that it agrees with
    the column approximation, if the angles of incidence and exit hardly differ, i.e. for
    lambda/Lambda -> 0 in the plane of incidence and for small deflections sideways, with
    the exact Berreman formalism for both, as Elzo approximates the magneto-optical terms"""
    S, film = fe_film
    grid = u3.LateralGrid(32, period / 32 * u.nm)
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(film, magnon_map(grid, field, k_dir, ellipticity=1))
    args = (sample, 54 * u.eV, np.r_[45] * u.deg, 0 * u.deg, ud.BerremanStepanov)
    orders = [order, (-order[0], -order[1])]
    for pol in ["sigma", "pi", "circ +"]:
        ff_col = u3.ColumnApproximation(*args).far_field(pol)
        ff_dwba = u3.DWBA(*args).far_field(pol, orders=orders)
        for o in orders:
            assert ff_dwba.order(o).item() == pytest.approx(ff_col.order(o).item(), rel=rtol)
            # also the amplitudes in the (sigma, pi) basis of the exit direction, which is
            # rotated by the deflection psi of about 0.7 deg sideways
            A_col = ff_col.order(o, "amplitude")
            np.testing.assert_allclose(
                ff_dwba.order(o, "amplitude"), A_col, atol=0.02 * np.abs(A_col).max()
            )


def test_dwba_in_plane_orders_differ_for_short_magnons(fe_film):
    """for lambda/Lambda ~ 0.1, the in-plane orders leave the sample at very different
    angles, where the column approximation fails"""
    S, film = fe_film
    grid = u3.LateralGrid(32, 200 / 32 * u.nm)
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(film, magnon_map(grid, [1, 0, 0], [0, 1], ellipticity=1))
    args = (sample, 54 * u.eV, np.r_[45] * u.deg, 0 * u.deg, ud.BerremanStepanov)
    ff_col = u3.ColumnApproximation(*args).far_field("sigma")
    ff_dwba = u3.DWBA(*args).far_field("sigma", orders=[(1, 0), (-1, 0)])
    ratio = ff_dwba.order((1, 0)).item() / ff_col.order((1, 0)).item()
    assert ratio > 1.3


def test_dwba_order_selection(fe_film, magnon_grid):
    S, film = fe_film
    sample = u3.Sample3D(S, magnon_grid)
    sample.set_magnetization(film, magnon_map(magnon_grid, [1, 0, 0], [0, 1]))
    ff = u3.DWBA(sample, 54 * u.eV, np.r_[45] * u.deg).far_field("sigma", threshold=1e-2)
    computed = {tuple(o) for o in np.argwhere(ff.computed) - np.array(magnon_grid.center)}
    assert {(0, 0), (1, 0), (-1, 0)} <= computed
    assert len(computed) < 10


def test_dwba_several_polarizations(fe_film, magnon_grid):
    S, film = fe_film
    sample = u3.Sample3D(S, magnon_grid)
    sample.set_magnetization(film, magnon_map(magnon_grid, [0, 1, 0], [1, 0]))
    dwba = u3.DWBA(sample, 54 * u.eV, np.r_[30, 45] * u.deg)
    orders = [(0, 1), (0, -1)]
    pols = ["sigma", "circ +", np.array([1, 1j]) / np.sqrt(2)]
    several = dwba.far_field(pols, orders=orders)
    for pol, ff in zip(pols, several, strict=True):
        np.testing.assert_allclose(ff.amplitude, dwba.far_field(pol, orders=orders).amplitude)
    single = dwba.far_field([1, 0], orders=orders)  # a list of numbers is a Jones vector
    np.testing.assert_allclose(single.amplitude, several[0].amplitude)


def test_dwba_thick_film_at_short_wavelength(Fe, magnon_grid):
    """the depth integral resolves the phase 2 k d of about 70 rad of a 20 nm film at
    700 eV, so that the sideways orders agree with the column approximation"""
    film = layer("Fe", ud.Atom("Fe"), 20, 7874)
    S = ud.Structure("thick Fe film")
    S.add_sub_structure(film, 1)
    sample = u3.Sample3D(S, magnon_grid)
    sample.set_magnetization(film, magnon_map(magnon_grid, [0, 0, 1], [1, 0], ellipticity=1))
    args = (sample, 700 * u.eV, np.r_[10, 30] * u.deg, 0 * u.deg, ud.BerremanStepanov)
    ff_col = u3.ColumnApproximation(*args).far_field("circ +")
    ff_dwba = u3.DWBA(*args).far_field("circ +", orders=[(0, 1)])
    np.testing.assert_allclose(ff_dwba.order((0, 1)), ff_col.order((0, 1)), rtol=0.02)


@pytest.mark.parametrize(("wall", "mirrored_chirality"), [("neel", 1), ("bloch", -1)])
def test_dwba_mirror_symmetry(fe_film, wall, mirrored_chirality):
    """the mirror x -> -x of the plane of incidence maps +q to -q and CL to CR, and keeps
    the chirality of Néel walls, but reverses the one of Bloch walls (m_y -> -m_y)"""
    S, film = fe_film
    d = 450e-9
    grid = u3.LateralGrid((1, 90), d / 90 * u.m)
    X, Y = grid.meshgrid()
    sample = u3.Sample3D(S, grid)
    intensities = {}
    for c in (1, -1):
        sample.set_magnetization(
            film, u3.textures.stripe_domains(X, Y, d, 20e-9, np.pi / 2, wall, c)
        )
        dwba = u3.DWBA(sample, 54 * u.eV, np.r_[44] * u.deg)
        intensities[c] = dwba.far_field(["circ +", "circ -"], orders=[(0, 1), (0, -1)])
    for c in (1, -1):
        CL, _ = intensities[c]
        _, CR = intensities[c * mirrored_chirality]
        assert CL.order((0, 1)).item() == pytest.approx(CR.order((0, -1)).item(), rel=1e-10)


@pytest.mark.parametrize("chirality", [1, -1])
def test_dwba_cycloid_dichroism(chirality):
    """the satellites of a Néel cycloid with q perpendicular to the plane of incidence are
    purely magnetic, so that their circular dichroism follows from the kinematic amplitudes
    m_z sin(theta) (sigma-pi) and -m_x sin(2 theta) (pi-pi) as
    2 cos(theta) / (1 + 2 cos^2(theta)), independent of the form factors"""
    film = layer("Fe", ud.Atom("Fe"), 2, 7874)
    S = ud.Structure("Fe film")
    S.add_sub_structure(film, 1)
    S.add_substrate(layer("Si", ud.Atom("Si", atomic_form_factor_source="henke"), 1, 2330))
    d = 200e-9
    grid = u3.LateralGrid((1, 40), d / 40 * u.m)
    X, Y = grid.meshgrid()
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(film, u3.textures.spin_spiral(X, Y, d, np.pi / 2, "neel", chirality))
    theta = np.r_[10, 30, 50]
    expected = 2 * np.cos(np.deg2rad(theta)) / (1 + 2 * np.cos(np.deg2rad(theta)) ** 2)
    dwba = u3.DWBA(sample, 708 * u.eV, theta * u.deg)
    CL, CR = dwba.far_field(["circ +", "circ -"], orders=[(0, 1), (0, -1)])
    for n in (1, -1):
        asym = u3.FarField.asymmetry(CL.order((0, n))[0], CR.order((0, n))[0])
        np.testing.assert_allclose(asym, n * chirality * expected, rtol=0.01)
