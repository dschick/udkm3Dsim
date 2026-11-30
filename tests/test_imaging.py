import numpy as np
import udkm1Dsim as ud

import udkm3Dsim as u3

u = ud.u


def test_fourier_transform_holography(Fe):
    """an opaque mask with an object aperture over a magnetic membrane and a reference
    hole yields the image of the object at the separation of both"""
    grid = u3.LateralGrid(128, 20 * u.nm)
    gold = ud.Layer(
        "Au",
        "Au mask",
        structural=ud.StructuralParameters(thickness=200 * u.nm, density=19300 * u.kg / u.m**3),
        optical=ud.OpticalParameters(
            dielectric=ud.Dielectric.from_atoms(ud.Atom("Au", atomic_form_factor_source="henke"))
        ),
    )
    film = ud.Layer(
        "Fe",
        "Fe",
        structural=ud.StructuralParameters(thickness=10 * u.nm, density=7874 * u.kg / u.m**3),
        optical=ud.OpticalParameters(dielectric=ud.Dielectric.from_atoms(Fe)),
    )
    S_mask, S_object, S_reference = (ud.Structure(n) for n in ["mask", "object", "reference"])
    S_mask.add_sub_structure(gold, 1)
    S_mask.add_sub_structure(film, 1)
    S_object.add_sub_structure(film, 1)

    obj = u3.imaging.circular_mask(grid, [0.8, 1.28] * u.um, 300 * u.nm)
    ref = u3.imaging.circular_mask(grid, [1.8, 1.28] * u.um, 40 * u.nm)
    labels = np.where(obj, 1, np.where(ref, 2, 0))
    sample = u3.Sample3D({0: S_mask, 1: S_object, 2: S_reference}, grid, labels)
    X, _ = grid.meshgrid()
    sample.set_magnetization(film, np.where((X < 0.8e-6)[..., None], 1.0, -1.0) * [0, 0, 1])

    cols = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[90] * u.deg)
    jones = cols.jones()
    recon = {}
    for pol in ["circ +", "circ -"]:
        E = cols.near_field(pol, "transmission", jones=jones)[:, :, 0, 0]
        recon[pol] = u3.imaging.reconstruct_hologram(u3.imaging.hologram(E))
    # the cross-correlation of the object appears 1 µm = 50 pixels off the center, while
    # the autocorrelation of the object of 15 pixels radius ends at 30 pixels
    cy, cx = grid.center
    image = np.abs(recon["circ +"])
    assert image[cy, cx + 50] > 10 * image[cy + 40, cx]
    # the XMCD contrast of the two domains is mirrored in the image
    diff = np.abs(recon["circ +"]) - np.abs(recon["circ -"])
    left, right = diff[cy, cx + 50 - 8], diff[cy, cx + 50 + 8]
    assert np.sign(left) == -np.sign(right) and abs(left) > 0


def test_ptychography_patterns(fe_membrane):
    S, film = fe_membrane
    grid = u3.LateralGrid(64, 20 * u.nm)
    sample = u3.Sample3D(S, grid)
    sample.set_magnetization(film, [0, 0, 1])
    T = u3.ColumnApproximation(sample, 54 * u.eV, np.r_[90] * u.deg).jones()["transmission"]
    probe = np.ones((16, 16))
    positions = u3.imaging.raster_positions(grid.shape, probe.shape, 8)
    patterns = u3.imaging.ptychography_patterns(
        T[:, :, 0, 0], u3.polarization("sigma"), probe, positions
    )
    assert patterns.shape == (49, 16, 16)
    # uniform object: all intensity in the zero order, the same for all positions
    np.testing.assert_allclose(patterns[:, 8, 8], patterns[0, 8, 8])
    assert patterns[0, 8, 8] > 0.999 * patterns[0].sum()
