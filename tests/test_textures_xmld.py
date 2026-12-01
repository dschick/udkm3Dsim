import numpy as np
import pytest

import udkm1Dsim as ud
import udkm3Dsim as u3

u = ud.u


def test_textures():
    """unit magnetization of the textures and the limits of the spin spiral"""
    grid = u3.LateralGrid(64, 5 * u.nm)
    X, Y = grid.meshgrid()
    m = u3.textures.stripe_domains(X, Y, 160e-9, 8e-9, azimuth=np.pi / 2)
    np.testing.assert_allclose(np.linalg.norm(m, axis=-1), 1)
    assert m[..., 1].max() < 1e-12  # Néel walls along x have no m_y
    spiral = u3.textures.spin_spiral(X, Y, 160e-9, np.pi / 2)
    np.testing.assert_allclose(np.linalg.norm(spiral, axis=-1), 1)
    np.testing.assert_allclose(spiral[..., 2], np.cos(2 * np.pi * X / 160e-9), atol=1e-12)
    np.testing.assert_allclose(spiral[..., 0], np.sin(2 * np.pi * X / 160e-9), atol=1e-12)
    helix = u3.textures.spin_spiral(X, Y, 160e-9, 0.0, "bloch", -1)
    np.testing.assert_allclose(helix[..., 0], -np.sin(2 * np.pi * Y / 160e-9), atol=1e-12)
    assert np.abs(helix[..., 1]).max() < 1e-12
    sk = u3.textures.skyrmion(X, Y, (160e-9, 160e-9), 50e-9, 10e-9, polarity=-1)
    assert sk[32, 32, 2] == pytest.approx(-1, abs=1e-3)
    assert sk[0, 0, 2] == pytest.approx(1, abs=1e-3)
    sub = u3.textures.sublattices_from_neel_vector(np.broadcast_to([1.0, 0, 0], X.shape + (3,)))
    assert sub.shape == X.shape + (2, 3)
    np.testing.assert_allclose(sub.sum(axis=-2), 0)


def test_antiferromagnetic_domains_xmld(Co):
    """two antiferromagnetic domains with the Néel vector along x and y are distinguished by
    the XMLD of linear polarization, while the circular dichroism vanishes"""
    afm = ud.Layer(
        "Co",
        "Co AFM",
        structural=ud.StructuralParameters(thickness=20 * u.nm, density=8900 * u.kg / u.m**3),
        optical=ud.OpticalParameters(
            dielectric=ud.Dielectric.from_atoms([(Co, 0.5), (Co, 0.5)], sublattices=[0, 1])
        ),
        magnetic=ud.MagneticParameters(magnetization=[[1, 0, 0], [-1, 0, 0]]),
    )
    S = ud.Structure("AFM membrane")
    S.add_sub_structure(afm, 1)
    grid = u3.LateralGrid((1, 2), 100 * u.nm)
    neel = np.array([[[1.0, 0, 0], [0, 1.0, 0]]])  # domain along x and along y
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(afm, u3.textures.sublattices_from_neel_vector(neel))
    # Elzo is linear in the magnetization, so that XMLD needs the Berreman formalism
    cols = u3.ColumnApproximation(
        sample, 778 * u.eV, np.r_[90] * u.deg, formalism=ud.BerremanStepanov
    )
    jones = cols.jones()

    def transmitted(pol):
        E = cols.near_field(pol, "transmission", jones=jones)[0, :, 0, 0]
        return np.sum(np.abs(E) ** 2, axis=-1)

    T_sigma, T_pi = transmitted("sigma"), transmitted("pi")
    T_plus, T_minus = transmitted("circ +"), transmitted("circ -")
    xmld = u3.FarField.asymmetry(T_sigma, T_pi)
    assert abs(xmld[0]) > 1e-4
    assert xmld[0] == pytest.approx(-xmld[1], rel=1e-6)
    np.testing.assert_allclose(T_plus, T_minus, rtol=1e-10)
