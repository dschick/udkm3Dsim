r"""Distorted-wave Born approximation (DWBA) of the off-specular resonant magnetic scattering.

The sample is split into a laterally averaged reference multilayer and the lateral fluctuation
:math:`\Delta\varepsilon(\vec{r}, z)` of its dielectric tensor. The diffracted orders are the
first-order (Born) scattering of :math:`\Delta\varepsilon` between the exact fields of the
reference multilayer for the incoming and the outgoing direction, following the DWBA of
resonant magnetic X-ray scattering of Flewett et al., which uses the full dielectric tensor.

References:
    S. Flewett et al., General treatment of off-specular resonant soft X-ray magnetic
    scattering using the distorted-wave Born approximation: Numerical algorithm and
    experimental studies with hybrid chiral domain structures, Phys. Rev. B 103, 184401
    (2021), https://doi.org/10.1103/PhysRevB.103.184401
"""

import numpy as np

from udkm1Dsim import u

from .columns import _Simulations
from .farfield import FarField, order_geometry, polarization

__all__ = ["DWBA"]


class DWBA(_Simulations):
    r"""DWBA

    Distorted-wave Born approximation of the diffraction orders of a
    :class:`.Sample3D` in reflection.

    The reference structure has the laterally averaged magnetization of every
    layer, which yields the specular reflection. For the order
    :math:`\vec{q} \neq 0`, the amplitude of the outgoing wave with the
    in-plane wave vector :math:`\vec{k}_\parallel + \vec{q}` and the normal
    component :math:`k_z(\vec{q})` is

    .. math::

        A_b(\vec{q}) = \frac{i k^2}{2 k_z(\vec{q})} \int \mathrm{d}z\,
        \tilde{\vec{E}}_b(z) \cdot \Delta\varepsilon_{\vec{q}}(z) \cdot
        \vec{E}_\mathrm{in}(z),

    with the lateral Fourier component :math:`\Delta\varepsilon_{\vec{q}}(z)`
    of the dielectric tensor, the field :math:`\vec{E}_\mathrm{in}` of the
    incoming wave in the reference structure, and the reciprocal field
    :math:`\tilde{\vec{E}}_b` of a wave of the polarization :math:`b`, which is
    incident from the exit direction of the order, i.e. along
    :math:`-(\vec{k}_\parallel + \vec{q}, k_z)`, onto the reference structure
    with the reversed magnetization, as :math:`\varepsilon^T(\vec{m}) =
    \varepsilon(-\vec{m})` by the Onsager reciprocity. Both fields are
    calculated exactly by the multilayer formalism, so that refraction,
    absorption, multiple reflections, and the different angles of incidence
    and exit are included, while multiple scattering by
    :math:`\Delta\varepsilon` is neglected. In the limit of a thin film and
    :math:`\vec{q} \to 0`, it agrees with the :class:`.ColumnApproximation`.

    The depth integral is evaluated by a composite Gauss-Legendre quadrature
    within every laterally inhomogeneous layer, whose segments span a phase
    :math:`2 k \\Delta z` of at most ``max_phase``, as the fields of the
    incoming and the reciprocal wave oscillate with up to :math:`e^{-2ikz}`.
    Only a single structure without ``labels`` is supported.

    Args:
        sample (Sample3D): sample with a single structure.
        energy (Quantity): photon energies.
        theta (Quantity): grazing incidence angles.
        azimuth (Quantity, optional): azimuth of the plane of incidence.
            Defaults to 0 deg.
        formalism (type, optional): multilayer formalism of **udkm1Dsim**.
            Defaults to :class:`~udkm1Dsim.Elzo`.
        num_z (int, optional): Gauss-Legendre points per segment of the
            depth integral. Defaults to 8.
        max_phase (float, optional): largest phase :math:`2 k \\Delta z`
            (rad) of a segment. Defaults to 2.

    """

    def __init__(
        self, sample, energy, theta, azimuth=0 * u.deg, formalism=None, num_z=8, max_phase=2.0
    ):
        if len(sample.structures) != 1:
            raise NotImplementedError("The DWBA supports a single structure only so far!")
        super().__init__(sample, energy, theta, azimuth, formalism)
        self.num_z = num_z
        self.max_phase = max_phase

    @property
    def sim(self):
        """the udkm1Dsim simulation of the reference structure"""
        return self._sim

    @property
    def structure(self):
        return next(iter(self.sample.structures.values()))

    def reference_layers(self):
        """layers of the reference structure with the averaged magnetization"""
        m_mean = self.sample.mean_magnetization()
        N = self.structure.num_layers
        return self.sim.calc_inhomogeneous_layers(np.zeros(N), m_mean), m_mean

    def _inhomogeneous_layers(self):
        """indices of the laterally inhomogeneous layers and their magnetization maps"""
        maps = self.sample.layer_maps()
        return [
            (i, m)
            for i, m in enumerate(maps)
            if np.any(np.ptp(m.reshape(-1, *m.shape[2:]), axis=0))
        ]

    def _quadrature(self, indices):
        """depths (m), weights (m), and layer of the quadrature points"""
        d_start, d_end, _ = (d.to("m").magnitude for d in self.structure.layer_distances)
        x, w = np.polynomial.legendre.leggauss(self.num_z)
        k_max = np.max(self.k)
        z, weights, owner = [], [], []
        for j, i in enumerate(indices):
            thickness = d_end[i] - d_start[i]
            num_segments = max(1, int(np.ceil(2 * k_max * thickness / self.max_phase)))
            edges = np.linspace(d_start[i], d_end[i], num_segments + 1)
            half = np.diff(edges)[:, None] / 2
            z.append((edges[:-1, None] + half * (x + 1)).ravel())
            weights.append((half * w).ravel())
            owner.append(np.full(num_segments * self.num_z, j))
        return np.concatenate(z), np.concatenate(weights), np.concatenate(owner)

    def delta_epsilon(self, inhomogeneous=None):
        r"""delta_epsilon

        Lateral Fourier components :math:`\Delta\varepsilon_{\vec{q}}` of the
        dielectric tensor of the inhomogeneous layers at the photon energies,
        where the zero order is the averaged tensor.

        Returns:
            (tuple):
            - *indices (list[int])* - indices of the inhomogeneous layers.
            - *deps (ndarray[complex])* - Fourier components of shape
              (L, Ny, Nx, M, 3, 3) for the L inhomogeneous layers.

        """
        inhomogeneous = self._inhomogeneous_layers() if inhomogeneous is None else inhomogeneous
        handles = self.structure.layer_vectors[2]
        grid = self.sample.grid
        deps = []
        for i, m in inhomogeneous:
            flat = m.reshape((-1,) + m.shape[2:])
            unique, inverse = np.unique(
                np.round(flat.reshape(len(flat), -1), 10), axis=0, return_inverse=True
            )
            unique = unique.reshape((-1,) + m.shape[2:])
            eps = np.stack(
                [self.sim.calc_layer_dielectric_tensor(handles[i], 0.0, mu) for mu in unique]
            )
            eps = eps[inverse.ravel()].reshape(grid.shape + eps.shape[1:])
            deps.append(grid.fft(eps))
        return [i for i, _ in inhomogeneous], np.stack(deps)

    def far_field(self, pol_in, orders=None, threshold=1e-3):
        """far_field

        Specular reflection and diffraction orders in reflection.

        Args:
            pol_in (str, int, array_like, list): incoming polarization, see
                :func:`.polarization`, or a list of names or Jones vectors,
                which share the reciprocal fields of the exit directions.
            orders (list[tuple[int]], optional): orders :math:`(n_y, n_x)` to
                calculate. Defaults to all orders, whose
                :math:`|\\Delta\\varepsilon_{\\vec{q}}|` exceeds the
                ``threshold`` relative to the strongest order.
            threshold (float, optional): relative threshold of the orders.
                Defaults to 1e-3, i.e. about 1e-6 in intensity.

        Returns:
            far_field (FarField, list[FarField]): for every polarization with
            the attribute ``computed`` of the calculated orders, all others
            are 0.

        """
        # a list of plain numbers is a Jones vector
        several = isinstance(pol_in, list) and not all(
            np.isscalar(p) and not isinstance(p, str) for p in pol_in
        )
        e_in = np.stack([polarization(p) for p in (pol_in if several else [pol_in])], axis=-1)
        P = e_in.shape[-1]
        grid = self.sample.grid
        energy, theta, azimuth = self.energy, self.theta, self.azimuth
        M, N = len(np.atleast_1d(energy)), np.shape(np.atleast_1d(theta.magnitude))[-1]
        k = self.k
        k_x, k_y, k_z, theta_out, psi = order_geometry(grid, k, self._theta_rad, self._azimuth_rad)
        layers, m_mean = self.reference_layers()

        amplitude = np.zeros(grid.shape + (M, N, 2, P), dtype=complex)
        # specular reflection of the reference structure
        ref = self.sim.inhomogeneous_jones_matrices(
            np.zeros((1, self.structure.num_layers)), m_mean[None]
        )
        amplitude[grid.center] = np.asarray(ref.jones_reflection)[0] @ e_in
        computed = np.zeros(grid.shape, dtype=bool)
        computed[grid.center] = True

        inhomogeneous = self._inhomogeneous_layers()
        if inhomogeneous:
            indices, deps = self.delta_epsilon(inhomogeneous)
            z, weights, owner = self._quadrature(indices)
            if orders is None:
                strength = np.max(np.abs(deps), axis=(0, 3, 4, 5))
                strength[grid.center] = 0
                orders = (
                    np.argwhere(strength > threshold * strength.max()) if strength.max() else []
                )
                orders = [tuple(o - np.array(grid.center)) for o in orders]
            # incoming fields in the reference structure (M, N, Z, 3, P)
            E_in = self.sim.calc_stack_fields(layers, z)["E"] @ e_in
            try:
                for order in orders:
                    iy, ix = grid.order_index(order)
                    if (iy, ix) == grid.center:
                        continue
                    computed[iy, ix] = True
                    d_q = deps[:, iy, ix][owner]  # (Z, M, 3, 3)
                    for m in range(M):
                        for n in range(N):
                            kz = k_z[iy, ix, m, n]
                            if not np.isfinite(kz):
                                continue
                            E_rec = self._reciprocal_field(
                                layers,
                                z,
                                energy[m],
                                theta_out[iy, ix, m, n],
                                k_x[iy, ix, m, n],
                                k_y[iy, ix, m, n],
                            )  # (Z, 3, 2)
                            integrand = np.einsum(
                                "z,zib,zij,zjp->bp", weights, E_rec, d_q[:, m], E_in[m, n]
                            )
                            amplitude[iy, ix, m, n] = 1j * k[m] ** 2 / (2 * kz) * integrand
            finally:
                self.energy, self.theta, self.azimuth = energy, theta, azimuth
        results = [
            self._result(amplitude[..., p], k, k_z, theta_out, psi, computed) for p in range(P)
        ]
        return results if several else results[0]

    def _reciprocal_field(self, layers, z, energy, theta_out, k_x, k_y):
        """field (Z, 3, 2) of a wave incident from the exit direction onto the reference
        structure with the reversed magnetization for sigma and pi polarization"""
        # the reciprocal wave travels along -(k_x, k_y), i.e. the beam direction
        # (-sin(phi), cos(phi)) of the azimuth phi
        phi = np.arctan2(k_x, -k_y)
        self.sim.energy = np.atleast_1d(energy.to("eV").magnitude) * u.eV
        self.sim.theta = np.r_[np.rad2deg(theta_out)] * u.deg
        self.sim.azimuth = np.rad2deg(phi) * u.deg
        E = self.sim.calc_stack_fields(layers, z, dichroic=True)["E_phi"][0, 0].copy()
        # the sigma vector of the reversed beam is opposite to the one of the exit
        # direction in udkm1Dsim, while the pi vectors agree, so that the amplitudes
        # are given in the (sigma, pi) basis of the Jones matrices of the reflection
        E[..., 0] *= -1
        return E

    def _result(self, amplitude, k, k_z, theta_out, psi, computed):
        result = FarField(
            self.sample.grid,
            amplitude,
            self.energy,
            self.theta,
            k,
            k_z,
            theta_out,
            psi,
            "reflection",
            "DWBA",
        )
        result.computed = computed
        return result
