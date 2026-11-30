import warnings

import numpy as np
import pytest
import udkm1Dsim as ud
from conftest import magnon_map

import udkm3Dsim as u3

u = ud.u


def test_grid():
    grid = u3.LateralGrid((4, 8), 10 * u.nm)
    assert grid.center == (2, 4)
    assert grid.qx.shape == (8,) and grid.qx[grid.center[1]].magnitude == 0
    f = np.ones(grid.shape)
    F = grid.fft(f)
    assert F[grid.center] == pytest.approx(1)
    assert np.sum(np.abs(F)) == pytest.approx(1)
    with pytest.raises(TypeError):
        u3.LateralGrid(4, 10)


def test_uniform_reflection_matches_udkm1Dsim(fe_film, magnon_grid):
    S, film = fe_film
    sample = u3.Sample3D(S, magnon_grid)
    sample.set_magnetization(film, [1, 0, 0])
    cols = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[30, 45] * u.deg)
    ff = cols.far_field("circ +")

    sim = ud.Elzo(S, True)
    sim.save_data = sim.disp_messages = sim.progress_bar = False
    sim.energy, sim.theta = 54 * u.eV, np.r_[30, 45] * u.deg
    m = np.zeros((1, S.num_layers, 3))
    m[0, 0] = [1, 0, 0]
    R = sim.inhomogeneous_jones_matrices(np.zeros(m.shape[:2]), m).jones_reflection[0]
    expected = np.sum(np.abs(R @ u3.polarization("circ +")) ** 2, axis=-1)

    np.testing.assert_allclose(ff.order((0, 0)), expected, rtol=1e-12)
    others = ff.intensity.copy()
    others[magnon_grid.center] = 0
    assert np.nanmax(others) < 1e-20


def test_magnon_orders_and_geometry(fe_film):
    S, film = fe_film
    grid = u3.LateralGrid(64, 100 / 32 * u.nm)  # two periods of 100 nm
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(film, magnon_map(grid, [1, 0, 0], [0, 2]))  # T-MOKE, k along y
    cols = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[45] * u.deg)
    ff = cols.far_field("sigma")

    I_plus, I_minus = ff.order((2, 0)), ff.order((-2, 0))
    assert 1e-9 < I_plus.item() < ff.order((0, 0)).item()
    assert 1e-9 < I_minus.item()
    # exit angles in the plane of incidence: cos(theta_out) = cos(theta) +- lambda/Lambda
    ratio = cols.sims[0].wl[0].to("m").magnitude / 100e-9
    for order, sign in [((2, 0), 1), ((-2, 0), -1)]:
        theta_out = np.deg2rad(ff.order(order, "theta_out").magnitude.item())
        assert np.cos(theta_out) == pytest.approx(np.cos(np.pi / 4) + sign * ratio)
        assert ff.order(order, "psi").magnitude.item() == pytest.approx(0, abs=1e-9)
    # the orders beyond the horizon are evanescent
    assert np.isnan(ff.order((16, 0))).all()


def test_azimuth_rotates_sideways_orders(fe_film):
    S, film = fe_film
    grid = u3.LateralGrid(64, 100 / 32 * u.nm)
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(film, magnon_map(grid, [0, 0, 1], [2, 0], ellipticity=1))
    ff0 = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[45] * u.deg).far_field("sigma")
    # rotating the beam by 90 deg puts the k vector along the beam
    ff90 = u3.ColumnApproximation(
        sample, 54 * u.eV, np.r_[45] * u.deg, azimuth=-90 * u.deg
    ).far_field("sigma")
    assert abs(ff0.order((0, 2), "psi").magnitude.item()) > 1
    assert ff90.order((0, 2), "psi").magnitude.item() == pytest.approx(0, abs=1e-9)


def test_transmission_membrane(fe_membrane, magnon_grid):
    S, film = fe_membrane
    sample = u3.Sample3D(S, magnon_grid)
    sample.set_magnetization(film, [0, 0, 1])
    cols = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[90] * u.deg)
    jones = cols.jones()
    T = jones["transmission"][0, 0, 0, 0]
    ff = cols.far_field("circ +", "transmission", jones=jones)
    expected = np.sum(np.abs(T @ u3.polarization("circ +")) ** 2)
    assert ff.order((0, 0)).item() == pytest.approx(expected, rel=1e-12)
    assert 0 < expected < 1
    # XMCD of the transmission
    ff_m = cols.far_field("circ -", "transmission", jones=jones)
    assert abs(u3.FarField.asymmetry(ff.order((0, 0)), ff_m.order((0, 0))).item()) > 1e-3


def test_transmission_warns_for_substrate(fe_film, magnon_grid):
    S, film = fe_film
    cols = u3.ColumnApproximation(u3.Sample3D(S, magnon_grid), 54 * u.eV, np.r_[90] * u.deg)
    with pytest.warns(UserWarning, match="substrate"):
        cols.far_field("sigma", "transmission")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        cols.far_field("sigma", "reflection")


def test_labels_and_depth_profile(fe_membrane, magnon_grid):
    S, film = fe_membrane
    S_empty = ud.Structure("hole")
    labels = np.zeros(magnon_grid.shape, int)
    labels[:, :16] = 1
    sample = u3.Sample3D({0: S, 1: S_empty}, magnon_grid, labels)
    cols = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[90] * u.deg)
    T = cols.jones()["transmission"]
    # the open hole propagates through vacuum over the thickness of the film, as both
    # structures are aligned at their bottom, plus 1 nm of the vacuum substrate
    k = cols.k[0]
    np.testing.assert_allclose(T[0, 0, 0, 0], np.exp(1j * k * 11e-9) * np.eye(2), atol=1e-12)
    assert np.abs(T[0, -1, 0, 0, 0, 0]) < 0.9  # absorbing film
    with pytest.raises(ValueError):
        u3.Sample3D({0: S, 1: S_empty}, magnon_grid)
    sample.set_layer_magnetization(0, [0, 0, 1], label=0)
    assert sample.layer_maps(0)[0][0, 0, 2] == 1
