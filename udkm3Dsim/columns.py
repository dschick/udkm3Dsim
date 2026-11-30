"""Column (local, Kirchhoff, or projection) approximation of the scattering of a 3D sample."""

import warnings

import numpy as np

import udkm1Dsim as ud
from udkm1Dsim import u
from udkm1Dsim.structures.layers import Vacuum

from .farfield import FarField, order_geometry, polarization

__all__ = ["ColumnApproximation"]


def _thickness(S):
    """total thickness (m) of a structure without substrate"""
    return float(S.layer_distances[1][-1].to("m").magnitude) if S.num_layers else 0.0


def _angle_rad(angle, name):
    if not isinstance(angle, u.Quantity):
        raise TypeError(
            f"The {name} must be a pint Quantity with an angular unit, e.g. 45 * u.deg!"
        )
    return angle.to("rad").magnitude


class _Simulations:
    """one udkm1Dsim multilayer simulation per structure of a Sample3D with common settings"""

    def __init__(self, sample, energy, theta, azimuth=0 * u.deg, formalism=None):
        self.sample = sample
        self.formalism = ud.Elzo if formalism is None else formalism
        self.sims = {}
        for label, S in sample.structures.items():
            sim = self.formalism(S, True)
            sim.save_data = False
            sim.disp_messages = False
            sim.progress_bar = False
            self.sims[label] = sim
        self.energy = energy
        self.theta = theta
        self.azimuth = azimuth

    @property
    def _sim(self):
        return next(iter(self.sims.values()))

    @property
    def energy(self):
        """Quantity: photon energies (eV)."""
        return self._sim.energy

    @energy.setter
    def energy(self, energy):
        energy = np.atleast_1d(energy.to("eV").magnitude) * u.eV
        for sim in self.sims.values():
            sim.energy = energy

    @property
    def theta(self):
        """Quantity: grazing incidence angles (deg)."""
        return self._sim.theta

    @theta.setter
    def theta(self, theta):
        _angle_rad(theta, "theta")
        theta = np.atleast_1d(theta.magnitude) * theta.units
        for sim in self.sims.values():
            sim.theta = theta

    @property
    def azimuth(self):
        """Quantity: azimuth of the plane of incidence, counterclockwise about z (deg)."""
        return self._sim.azimuth

    @azimuth.setter
    def azimuth(self, azimuth):
        _angle_rad(azimuth, "azimuth")
        for sim in self.sims.values():
            sim.azimuth = azimuth

    @property
    def k(self):
        """ndarray[float]: vacuum wave numbers (1/m)."""
        return np.atleast_1d(self._sim.k.to("1/m").magnitude)

    @property
    def wl(self):
        """Quantity: vacuum wavelengths (nm)."""
        return np.atleast_1d(self._sim.wl.to("nm").magnitude) * u.nm

    @property
    def _theta_rad(self):
        return self.theta.to("rad").magnitude

    @property
    def _azimuth_rad(self):
        return float(self.azimuth.to("rad").magnitude)


class ColumnApproximation(_Simulations):
    r"""ColumnApproximation

    Every lateral column of a :class:`.Sample3D` is treated as a laterally
    homogeneous multilayer with its local magnetization. Its :math:`2 \times
    2` Jones matrices of the reflection :math:`R(\vec{r})` and transmission
    :math:`T(\vec{r})` are calculated by a multilayer formalism of
    **udkm1Dsim**, e.g. :class:`~udkm1Dsim.Elzo`, where columns of the same
    magnetization share one calculation.

    The near field of an incoming plane wave with the Jones vector
    :math:`\vec{e}_\mathrm{in}` is :math:`\vec{E}(\vec{r}) = J(\vec{r})
    \vec{e}_\mathrm{in}` and its lateral Fourier transform gives the
    amplitudes :math:`\vec{A}(\vec{q})` of the orders, which leave the sample
    with the in-plane wave vector :math:`\vec{k}_\parallel + \vec{q}`, see
    :class:`.FarField`.

    The approximation requires lateral textures much larger than the
    wavelength and the attenuation length. It evaluates the Jones matrices at
    the incidence angle also for the orders, which leave the sample at a
    different angle. In transmission, it is the projection approximation of
    a thin membrane, which needs a vacuum below the structure.

    Several structures of the ``labels`` of the sample are aligned at their
    bottom, e.g. a mask on a common membrane or substrate, so that thinner
    structures get the vacuum propagation of the height difference
    :math:`\Delta h` to the thickest one, i.e. the phase :math:`e^{i k_z
    \Delta h}` in transmission and :math:`e^{2 i k_z \Delta h}` in
    reflection.

    Args:
        sample (Sample3D): sample.
        energy (Quantity): photon energies.
        theta (Quantity): grazing incidence angles, e.g. ``90 * u.deg`` for
            normal incidence in transmission.
        azimuth (Quantity, optional): azimuth of the plane of incidence.
            Defaults to 0 deg, i.e. the beam along :math:`+y`.
        formalism (type, optional): multilayer formalism of **udkm1Dsim**.
            Defaults to :class:`~udkm1Dsim.Elzo`.
        decimals (int, optional): decimals of the magnetization to identify
            equal columns. Defaults to 10.

    """

    def __init__(self, sample, energy, theta, azimuth=0 * u.deg, formalism=None, decimals=10):
        super().__init__(sample, energy, theta, azimuth, formalism)
        self.decimals = decimals

    def jones(self):
        """jones

        Jones matrices of all columns.

        Returns:
            jones (dict[str, ndarray[complex]]): ``"reflection"`` and
            ``"transmission"`` of shape (Ny, Nx, M, N, 2, 2).

        """
        grid = self.sample.grid
        out = None
        for label, sim in self.sims.items():
            columns, index = self.sample.magnetization_columns(label)
            if len(index) == 0:
                continue
            if columns.shape[1] == 0:  # structure without layers, e.g. an open hole
                unique, inverse = columns[:1], np.zeros(len(columns), dtype=int)
            else:
                flat = np.round(columns.reshape(len(columns), -1), self.decimals)
                unique, inverse = np.unique(flat, axis=0, return_inverse=True)
                unique = unique.reshape((-1,) + columns.shape[1:])
            res = sim.inhomogeneous_jones_matrices(np.zeros(unique.shape[:2]), unique)
            R = np.asarray(res.jones_reflection)
            T = np.asarray(res.jones_transmission)
            if out is None:
                shape = (self.sample.num_columns,) + R.shape[1:]
                out = {
                    "reflection": np.zeros(shape, complex),
                    "transmission": np.zeros(shape, complex),
                }
            # vacuum propagation of the height difference to the thickest structure
            phase = np.exp(1j * self._k_z * (self._max_thickness - _thickness(sim.S)))
            out["reflection"][index] = (R * (phase**2)[..., None, None])[inverse.ravel()]
            out["transmission"][index] = (T * phase[..., None, None])[inverse.ravel()]
        return {key: value.reshape(grid.shape + value.shape[1:]) for key, value in out.items()}

    @property
    def _k_z(self):
        """normal wave-vector component k sin(theta) (1/m) of shape (M, N) in vacuum"""
        return self.k[:, None] * np.sin(np.atleast_2d(self._theta_rad))

    @property
    def _max_thickness(self):
        return max(_thickness(S) for S in self.sample.structures.values())

    def near_field(self, pol_in, mode="reflection", jones=None):
        """near_field

        Reflected or transmitted near field at the surface or below the
        sample.

        Args:
            pol_in (str, int, array_like): incoming polarization, see
                :func:`.polarization`.
            mode (str, optional): ``"reflection"`` or ``"transmission"``.
            jones (dict, optional): result of :meth:`jones` to reuse.

        Returns:
            E (ndarray[complex]): near field of shape (Ny, Nx, M, N, 2) in the
            :math:`(\\sigma, \\pi)` basis.

        """
        jones = self.jones() if jones is None else jones
        return jones[mode] @ polarization(pol_in)

    def far_field(self, pol_in, mode="reflection", jones=None, probe=None):
        """far_field

        Diffraction orders of the reflected or transmitted near field.

        Args:
            pol_in (str, int, array_like): incoming polarization, see
                :func:`.polarization`.
            mode (str, optional): ``"reflection"`` or ``"transmission"``.
            jones (dict, optional): result of :meth:`jones` to reuse.
            probe (ndarray[complex], optional): complex illumination of shape
                (Ny, Nx), e.g. a focused or apertured beam. Defaults to a
                plane wave.

        Returns:
            far_field (FarField): diffraction orders.

        """
        if mode not in ("reflection", "transmission"):
            raise ValueError("The mode must be 'reflection' or 'transmission'!")
        if mode == "transmission":
            self._check_vacuum_substrate()
        E = self.near_field(pol_in, mode, jones)
        if probe is not None:
            E = E * np.asarray(probe)[:, :, None, None, None]
        A = self.sample.grid.fft(E)
        _, _, k_z, theta_out, psi = order_geometry(
            self.sample.grid, self.k, self._theta_rad, self._azimuth_rad
        )
        return FarField(
            self.sample.grid,
            A,
            self.energy,
            self.theta,
            self.k,
            k_z,
            theta_out,
            psi,
            mode,
            "column approximation",
        )

    def _check_vacuum_substrate(self):
        for S in self.sample.structures.values():
            substrate = S.substrate[0] if S.substrate else None
            if substrate is not None and not isinstance(substrate, Vacuum):
                warnings.warn(
                    f"The structure '{S.name}' has the substrate '{substrate.id}', so that the "
                    "transmitted orders propagate in the substrate, while their flux factor "
                    "assumes a vacuum below the sample!",
                    stacklevel=3,
                )
