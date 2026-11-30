"""Lateral grid of the columns of a 3D sample and its reciprocal space."""

import numpy as np

from udkm1Dsim import u

__all__ = ["LateralGrid"]


def _to_meter(value, name):
    """plain float in m of a length Quantity"""
    if not isinstance(value, u.Quantity):
        raise TypeError(f"The {name} must be a pint Quantity with a length unit, e.g. 5 * u.nm!")
    return float(value.to("m").magnitude)


class LateralGrid:
    r"""LateralGrid

    Periodic grid of :math:`N_y \times N_x` square columns in the sample plane
    :math:`xy`. The surface normal :math:`z` points out of the sample, as in
    **udkm1Dsim**. The box is periodic, so that it should contain an integer
    number of periods of all lateral textures to avoid leakage in the Fourier
    transform.

    Args:
        shape (tuple[int]): number of columns :math:`(N_y, N_x)`, or a single
            int for a square grid.
        pixel_size (Quantity): lateral size of a column, e.g. ``5 * u.nm``.

    Attributes:
        shape (tuple[int]): number of columns :math:`(N_y, N_x)`.
        pixel_size (Quantity): lateral size of a column.
        x (Quantity): coordinates of the columns along :math:`x`.
        y (Quantity): coordinates of the columns along :math:`y`.
        qx (Quantity): reciprocal coordinates :math:`q_x` with the zero
            order in the center, see :attr:`center`.
        qy (Quantity): reciprocal coordinates :math:`q_y`.
        center (tuple[int]): index :math:`(i_y, i_x)` of :math:`\vec{q} = 0`.

    """

    def __init__(self, shape, pixel_size):
        shape = (int(shape), int(shape)) if np.ndim(shape) == 0 else tuple(int(n) for n in shape)
        if len(shape) != 2 or min(shape) < 1:
            raise ValueError("The shape of the grid must be (Ny, Nx) with positive numbers!")
        self.shape = shape
        self._pixel = _to_meter(pixel_size, "pixel_size")

    def __repr__(self):
        return f"LateralGrid(shape={self.shape}, pixel_size={self.pixel_size:~P})"

    @property
    def pixel_size(self):
        """Quantity: lateral size of a column."""
        return u.Quantity(self._pixel, u.m).to("nm")

    @property
    def size(self):
        """Quantity: size of the box :math:`(L_y, L_x)`."""
        return u.Quantity(np.array(self.shape) * self._pixel, u.m).to("nm")

    @property
    def x(self):
        """Quantity: coordinates of the columns along :math:`x`."""
        return u.Quantity(self._x, u.m).to("nm")

    @property
    def y(self):
        """Quantity: coordinates of the columns along :math:`y`."""
        return u.Quantity(self._y, u.m).to("nm")

    @property
    def _x(self):
        return np.arange(self.shape[1]) * self._pixel

    @property
    def _y(self):
        return np.arange(self.shape[0]) * self._pixel

    def meshgrid(self):
        """meshgrid

        Returns:
            (tuple):
            - *X (ndarray[float])* - :math:`x` of all columns (m) of shape (Ny, Nx).
            - *Y (ndarray[float])* - :math:`y` of all columns (m).

        """
        return np.meshgrid(self._x, self._y)

    @property
    def qx(self):
        """Quantity: reciprocal coordinates :math:`q_x` (1/µm), zero order in the center."""
        return u.Quantity(self._qx, 1 / u.m).to("1/um")

    @property
    def qy(self):
        """Quantity: reciprocal coordinates :math:`q_y` (1/µm), zero order in the center."""
        return u.Quantity(self._qy, 1 / u.m).to("1/um")

    @property
    def _qx(self):
        return 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(self.shape[1], self._pixel))

    @property
    def _qy(self):
        return 2 * np.pi * np.fft.fftshift(np.fft.fftfreq(self.shape[0], self._pixel))

    @property
    def center(self):
        """tuple[int]: index :math:`(i_y, i_x)` of :math:`\\vec{q} = 0`."""
        return self.shape[0] // 2, self.shape[1] // 2

    def q_extent(self, unit="1/um"):
        """extent of the reciprocal grid for ``plt.imshow(..., origin="lower")``"""
        qx = u.Quantity(self._qx, 1 / u.m).to(unit).magnitude
        qy = u.Quantity(self._qy, 1 / u.m).to(unit).magnitude
        dqx = qx[1] - qx[0] if len(qx) > 1 else 1
        dqy = qy[1] - qy[0] if len(qy) > 1 else 1
        return [qx[0] - dqx / 2, qx[-1] + dqx / 2, qy[0] - dqy / 2, qy[-1] + dqy / 2]

    def extent(self, unit="um"):
        """extent of the real-space grid for ``plt.imshow(..., origin="lower")``"""
        p = u.Quantity(self._pixel, u.m).to(unit).magnitude
        return [-p / 2, (self.shape[1] - 0.5) * p, -p / 2, (self.shape[0] - 0.5) * p]

    def fft(self, field):
        """fft

        Lateral Fourier transform :math:`\\frac{1}{N_x N_y} \\sum_{\\vec{r}}
        f(\\vec{r}) e^{-i \\vec{q} \\cdot \\vec{r}}` over the first two axes
        with the zero order in the :attr:`center`.

        Args:
            field (ndarray): field of shape (Ny, Nx, ...).

        Returns:
            F (ndarray[complex]): Fourier components of the same shape.

        """
        F = np.fft.fft2(field, axes=(0, 1)) / (self.shape[0] * self.shape[1])
        return np.fft.fftshift(F, axes=(0, 1))

    def order_index(self, order):
        """order_index

        Index of a diffraction order on the reciprocal grid.

        Args:
            order (tuple[int]): order :math:`(n_y, n_x)` in units of the
                reciprocal grid spacing :math:`2\\pi / L`.

        Returns:
            index (tuple[int]): index :math:`(i_y, i_x)`.

        """
        return self.center[0] + int(order[0]), self.center[1] + int(order[1])
