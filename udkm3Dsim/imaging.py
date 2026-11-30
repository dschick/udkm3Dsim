r"""Coherent imaging in transmission: Fourier-transform holography and ptychography.

The exit field of the sample follows from the :class:`.ColumnApproximation` in transmission,
i.e. the projection approximation of a thin membrane, with the Jones matrices of all columns,
so that the magnetic contrast of XMCD and XMLD is included for any polarization.
"""

import numpy as np

__all__ = [
    "circular_mask",
    "hologram",
    "reconstruct_hologram",
    "ptychography_patterns",
    "raster_positions",
]


def circular_mask(grid, center, radius):
    """circular_mask

    Boolean map of a circular aperture, e.g. for the ``labels`` of a
    :class:`.Sample3D`.

    Args:
        grid (LateralGrid): lateral grid.
        center (Quantity): center :math:`(x, y)`.
        radius (Quantity): radius.

    Returns:
        mask (ndarray[bool]): of shape (Ny, Nx).

    """
    X, Y = grid.meshgrid()
    c = center.to("m").magnitude
    return np.hypot(X - c[0], Y - c[1]) <= radius.to("m").magnitude


def hologram(exit_field):
    r"""hologram

    Far-field intensity :math:`H(\vec{q}) = \sum_p |\mathcal{F}[E_p](\vec{q})|^2`
    of the exit field summed over both polarization components without
    analyzer, with the zero order in the center.

    Args:
        exit_field (ndarray[complex]): exit field of shape (Ny, Nx, 2) or
            (Ny, Nx, ..., 2), e.g. of :meth:`.ColumnApproximation.near_field`.

    Returns:
        H (ndarray[float]): hologram of shape (Ny, Nx, ...).

    """
    F = np.fft.fftshift(np.fft.fft2(exit_field, axes=(0, 1)), axes=(0, 1))
    return np.sum(np.abs(F) ** 2, axis=-1)


def reconstruct_hologram(H):
    r"""reconstruct_hologram

    Reconstruction of Fourier-transform holography by the inverse Fourier
    transform of the hologram, i.e. the autocorrelation of the exit field,
    which contains the cross-correlations of the object and the reference
    holes at their separation, with the zero separation in the center.

    Args:
        H (ndarray[float]): hologram of shape (Ny, Nx, ...).

    Returns:
        P (ndarray[complex]): reconstruction of shape (Ny, Nx, ...).

    """
    P = np.fft.ifft2(np.fft.ifftshift(H, axes=(0, 1)), axes=(0, 1))
    return np.fft.fftshift(P, axes=(0, 1))


def raster_positions(grid_shape, window, step):
    """raster_positions

    Scan positions of a rectangular raster scan, which keeps the window inside
    the grid.

    Args:
        grid_shape (tuple[int]): shape (Ny, Nx) of the grid.
        window (tuple[int]): shape (py, px) of the probe.
        step (int): step size in columns.

    Returns:
        positions (ndarray[int]): top-left corners (iy, ix) of shape (K, 2).

    """
    ys = np.arange(0, grid_shape[0] - window[0] + 1, step)
    xs = np.arange(0, grid_shape[1] - window[1] + 1, step)
    return np.stack(np.meshgrid(ys, xs, indexing="ij"), axis=-1).reshape(-1, 2)


def ptychography_patterns(jones, pol_in, probe, positions):
    r"""ptychography_patterns

    Forward model of ptychography in transmission. The exit field of every
    scan position is :math:`E(\vec{r}) = T(\vec{r}) P(\vec{r} - \vec{r}_j)
    \vec{e}_\mathrm{in}` with the Jones matrices :math:`T` of the columns and
    the complex probe :math:`P`, and its far-field intensity is recorded
    without analyzer.

    Args:
        jones (ndarray[complex]): Jones matrices of the transmission of shape
            (Ny, Nx, 2, 2), e.g. of :meth:`.ColumnApproximation.jones` at a
            single energy and angle.
        pol_in (ndarray[complex]): incoming Jones vector, see
            :func:`.polarization`.
        probe (ndarray[complex]): probe of shape (py, px).
        positions (ndarray[int]): top-left corners (iy, ix) of shape (K, 2).

    Returns:
        patterns (ndarray[float]): diffraction patterns of shape (K, py, px)
        with the zero order in the center.

    """
    probe = np.asarray(probe)
    py, px = probe.shape
    E_obj = jones @ np.asarray(pol_in)
    patterns = np.empty((len(positions), py, px))
    for j, (iy, ix) in enumerate(positions):
        E = E_obj[iy : iy + py, ix : ix + px] * probe[..., None]
        patterns[j] = hologram(E)
    return patterns
