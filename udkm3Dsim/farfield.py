"""Far field of the diffraction orders on the reciprocal grid of the sample."""

import numpy as np

from udkm1Dsim import u

__all__ = ["FarField", "polarization", "order_geometry"]

#: incoming polarization states of udkm1Dsim by name
POLARIZATION_STATES = {"circ +": 1, "circ -": 2, "sigma": 3, "pi": 4}
_VECTORS = {
    1: np.array([-np.sqrt(0.5), -1j * np.sqrt(0.5)]),
    2: np.array([np.sqrt(0.5), -1j * np.sqrt(0.5)]),
    3: np.array([1, 0], dtype=complex),
    4: np.array([0, 1], dtype=complex),
}


def polarization(state):
    r"""polarization

    Jones vector of the incoming polarization in the linear :math:`(\sigma,
    \pi)` basis of **udkm1Dsim**, see
    :meth:`~udkm1Dsim.simulations.scattering.multilayer.MultilayerScattering.calc_incoming_polarization`.

    Args:
        state (str, int, array_like): ``"sigma"``, ``"pi"``, ``"circ +"``,
            ``"circ -"``, the state number of **udkm1Dsim**, or a Jones vector.

    Returns:
        e (ndarray[complex]): Jones vector of shape (2,).

    """
    if isinstance(state, str):
        state = POLARIZATION_STATES[state]
    if np.ndim(state) == 0:
        return _VECTORS[int(state)].copy()
    e = np.asarray(state, dtype=complex)
    if e.shape != (2,):
        raise ValueError("A Jones vector must have the shape (2,)!")
    return e


def _beam_direction(azimuth):
    """in-plane direction of the incoming beam in the sample frame for the azimuth (rad) of the
    plane of incidence, which is +y for 0 and rotates counterclockwise about z"""
    return np.array([-np.sin(azimuth), np.cos(azimuth)])


def order_geometry(grid, k, theta, azimuth=0.0):
    r"""order_geometry

    Wave vectors of the diffraction orders :math:`\vec{k}_\parallel + \vec{q}`
    for an incoming beam with the in-plane wave vector
    :math:`\vec{k}_\parallel = k \cos\theta \hat{b}` along the beam direction
    :math:`\hat{b} = (-\sin\Phi, \cos\Phi, 0)` of the azimuth :math:`\Phi`.

    Args:
        grid (LateralGrid): lateral grid.
        k (ndarray[float]): vacuum wave numbers (1/m) of shape (M,).
        theta (ndarray[float]): grazing incidence angles (rad) of shape (N,)
            or (M, N).
        azimuth (float, optional): azimuth :math:`\Phi` (rad). Defaults to 0.

    Returns:
        (tuple):
        - *k_x, k_y (ndarray[float])* - in-plane wave vector (1/m) of shape
          (Ny, Nx, M, N).
        - *k_z (ndarray[float])* - normal component (1/m), nan for
          evanescent orders.
        - *theta_out (ndarray[float])* - grazing exit angle (rad).
        - *psi (ndarray[float])* - deflection out of the plane of incidence
          (rad), positive counterclockwise about :math:`z`.

    """
    k = np.asarray(k, dtype=float)[:, None]
    theta = np.broadcast_to(np.atleast_2d(theta), (k.shape[0], np.shape(np.atleast_2d(theta))[-1]))
    b = _beam_direction(azimuth)
    k_par = (k * np.cos(theta))[None, None]
    k_x = grid._qx[None, :, None, None] + k_par * b[0]
    k_y = grid._qy[:, None, None, None] + k_par * b[1]
    k_x, k_y = np.broadcast_arrays(k_x, k_y)
    k_z2 = k[None, None] ** 2 - k_x**2 - k_y**2
    k_z = np.sqrt(np.where(k_z2 > 0, k_z2, np.nan))
    theta_out = np.arcsin(k_z / k[None, None])
    psi = np.arctan2(b[0] * k_y - b[1] * k_x, b[0] * k_x + b[1] * k_y)
    return k_x, k_y, k_z, theta_out, psi


class FarField:
    r"""FarField

    Amplitudes and intensities of the diffraction orders on the reciprocal
    grid of the sample, see :class:`.ColumnApproximation` and :class:`.DWBA`.
    The intensity relative to the incoming flux is

    .. math:: I(\vec{q}) = |\vec{A}(\vec{q})|^2 \frac{k_z(\vec{q})}{k \sin\theta}

    summed over both outgoing polarizations without analyzer, where
    evanescent orders are nan.

    Args:
        grid (LateralGrid): lateral grid.
        amplitude (ndarray[complex]): amplitudes of the orders of shape
            (Ny, Nx, M, N, 2) in the :math:`(\sigma, \pi)` basis.
        energy (Quantity): photon energies of shape (M,).
        theta (Quantity): grazing incidence angles of shape (N,) or (M, N).
        k_z (ndarray[float]): normal wave-vector components (1/m).
        theta_out (ndarray[float]): exit angles (rad).
        psi (ndarray[float]): deflection out of the plane of incidence (rad).
        mode (str): ``"reflection"`` or ``"transmission"``.
        method (str): name of the approximation.

    """

    def __init__(self, grid, amplitude, energy, theta, k, k_z, theta_out, psi, mode, method):
        self.grid = grid
        self.amplitude = amplitude
        self.energy = energy
        self.theta = theta
        self.mode = mode
        self.method = method
        self.k_z = k_z
        self._theta_out = theta_out
        self._psi = psi
        sin_in = np.sin(np.broadcast_to(np.atleast_2d(theta.to("rad").magnitude), k_z.shape[2:]))
        self.flux_factor = k_z / (np.asarray(k)[:, None] * sin_in)[None, None]
        self.intensity = np.sum(np.abs(amplitude) ** 2, axis=-1) * self.flux_factor

    def __repr__(self):
        return (
            f"FarField({self.method}, {self.mode}, grid={self.grid.shape}, "
            f"energies={len(self.energy)}, angles={self.k_z.shape[-1]})"
        )

    @property
    def theta_out(self):
        """Quantity: grazing exit angle of the orders (deg)."""
        return u.Quantity(np.rad2deg(self._theta_out), u.deg)

    @property
    def psi(self):
        """Quantity: deflection of the orders out of the plane of incidence (deg)."""
        return u.Quantity(np.rad2deg(self._psi), u.deg)

    def order(self, order, key="intensity"):
        """order

        Values of a single diffraction order.

        Args:
            order (tuple[int]): order :math:`(n_y, n_x)` in units of the
                reciprocal grid spacing, (0, 0) is the specular reflection or
                the direct beam.
            key (str, optional): ``"intensity"``, ``"amplitude"``,
                ``"theta_out"``, or ``"psi"``. Defaults to ``"intensity"``.

        Returns:
            values (ndarray, Quantity): of shape (M, N) or (M, N, 2).

        """
        return getattr(self, key)[self.grid.order_index(order)]

    def intensity_with_analyzer(self, pol_out):
        """intensity_with_analyzer

        Intensity behind an analyzer, which is ideal in the
        :math:`(\\sigma, \\pi)` basis of the exit direction of every order.

        Args:
            pol_out (str, int, array_like): analyzer polarization, see
                :func:`polarization`.

        Returns:
            intensity (ndarray[float]): of shape (Ny, Nx, M, N).

        """
        e = polarization(pol_out)
        return np.abs(self.amplitude @ e.conj()) ** 2 * self.flux_factor

    @staticmethod
    def asymmetry(a, b):
        """asymmetry :math:`(a - b)/(a + b)`, e.g. of two helicities"""
        a, b = np.asarray(a), np.asarray(b)
        return (a - b) / (a + b)
