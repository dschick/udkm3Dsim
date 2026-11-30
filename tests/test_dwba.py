import numpy as np
import pytest
import udkm1Dsim as ud
from conftest import magnon_map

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
