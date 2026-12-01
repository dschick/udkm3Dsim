"""Lateral magnetization textures: magnons, chiral domains and spirals, and antiferromagnets.

All functions take the coordinates in m, e.g. from :meth:`.LateralGrid.meshgrid`, and
return cartesian magnetization maps of shape (Ny, Nx, 3).
"""

import numpy as np

__all__ = [
    "uniform",
    "magnons",
    "wall_angle",
    "stripe_domains",
    "spin_spiral",
    "skyrmion",
    "sublattices_from_neel_vector",
]


def uniform(X, direction, amplitude=1.0):
    """uniform

    Uniform magnetization.

    Args:
        X (ndarray[float]): any coordinate map of shape (Ny, Nx).
        direction (array_like): cartesian direction ``(x, y, z)``.
        amplitude (float, optional): amplitude. Defaults to 1.

    Returns:
        m (ndarray[float]): magnetization of shape (Ny, Nx, 3).

    """
    d = np.asarray(direction, dtype=float)
    return amplitude * np.broadcast_to(d / np.linalg.norm(d), np.shape(X) + (3,)).copy()


def magnons(X, Y, field_direction, k_vectors, cone_angle, ellipticity=1.0, phases=None):
    r"""magnons

    Snapshot at :math:`t = 0` of a superposition of plane-wave magnons, which
    precess about the static magnetization along the field direction
    :math:`\hat{h}`. With :math:`\hat{e}_1 = \hat{z} \times \hat{h} / |\hat{z}
    \times \hat{h}|` and :math:`\hat{e}_2 = \hat{h} \times \hat{e}_1`,

    .. math::

        \vec{m}(\vec{r}) = \cos\vartheta \hat{h} + \sin\vartheta \sum_j \left[
        \cos(\vec{k}_j \cdot \vec{r} + \varphi_j) \hat{e}_1
        - \epsilon \sin(\vec{k}_j \cdot \vec{r} + \varphi_j) \hat{e}_2 \right],

    normalized to :math:`|\vec{m}| = 1`, with the counterclockwise precession
    of the Landau-Lifshitz equation.

    Args:
        X (ndarray[float]): :math:`x` of the columns (m).
        Y (ndarray[float]): :math:`y` of the columns (m).
        field_direction (array_like): direction :math:`\hat{h}` of the field.
        k_vectors (array_like): in-plane wave vectors :math:`(k_x, k_y)` (1/m)
            of shape (2,) or (K, 2).
        cone_angle (float): cone angle :math:`\vartheta` (rad).
        ellipticity (float, optional): ellipticity :math:`\epsilon`, which is
            below 1 for in-plane magnetized films. Defaults to 1.
        phases (array_like, optional): phases :math:`\varphi_j` (rad).
            Defaults to 0.

    Returns:
        m (ndarray[float]): normalized magnetization of shape (Ny, Nx, 3).

    """
    h = np.asarray(field_direction, dtype=float)
    h = h / np.linalg.norm(h)
    e1 = np.cross([0, 0, 1], h)
    e1 = np.array([1.0, 0, 0]) if np.linalg.norm(e1) < 1e-12 else e1 / np.linalg.norm(e1)
    e2 = np.cross(h, e1)
    k_vectors = np.atleast_2d(k_vectors)
    phases = np.zeros(len(k_vectors)) if phases is None else np.asarray(phases)

    m = np.cos(cone_angle) * h * np.ones(np.shape(X) + (3,))
    for (k_x, k_y), phase in zip(k_vectors, phases, strict=True):
        phi = k_x * X + k_y * Y + phase
        m += np.sin(cone_angle) * (
            np.cos(phi)[..., None] * e1 - ellipticity * np.sin(phi)[..., None] * e2
        )
    return m / np.linalg.norm(m, axis=-1, keepdims=True)


def wall_angle(s, period, width):
    r"""wall_angle

    Rotation angle :math:`\phi(s) = \sum_i 2 \arctan(\exp((s - s_i)/w))` of
    up and down domains of the ``period`` with walls of the ``width``
    :math:`w` at :math:`s_i = d/4 + i d/2`, so that :math:`m_z = \cos\phi`
    has the profile :math:`\mp\tanh((s - s_i)/w)` of every wall.

    Args:
        s (ndarray[float]): coordinate along the domain period (m).
        period (float): domain period :math:`d` (m).
        width (float): wall width :math:`w` (m).

    Returns:
        phi (ndarray[float]): rotation angle (rad).

    """
    s = np.mod(s, period)
    walls = period / 4 + np.arange(-2, 4) * period / 2
    return sum(2 * np.arctan(np.exp((s - s_i) / width)) for s_i in walls)


def stripe_domains(X, Y, period, width, azimuth=0.0, wall="neel", chirality=1):
    r"""stripe_domains

    Out-of-plane stripe domains with chiral walls. The stripes are periodic
    along :math:`\hat{s} = (\sin\psi, \cos\psi, 0)` with the azimuth
    :math:`\psi` measured from :math:`y` towards :math:`x`, as the scattering
    vector of Kerber et al., Nat. Commun. 11, 6304 (2020). Néel walls rotate
    the magnetization in the plane of :math:`\hat{s}` and :math:`z`, Bloch
    walls in the plane perpendicular to :math:`\hat{s}`.

    Args:
        X (ndarray[float]): :math:`x` of the columns (m).
        Y (ndarray[float]): :math:`y` of the columns (m).
        period (float): domain period (m).
        width (float): wall width (m).
        azimuth (float, optional): azimuth :math:`\psi` of the stripes (rad).
            Defaults to 0.
        wall (str, optional): ``"neel"`` or ``"bloch"``. Defaults to ``"neel"``.
        chirality (int, optional): winding sense :math:`\pm 1`. Defaults to 1.

    Returns:
        m (ndarray[float]): magnetization of shape (Ny, Nx, 3).

    """
    s = X * np.sin(azimuth) + Y * np.cos(azimuth)
    return _rotate(wall_angle(s, period, width), azimuth, wall, chirality)


def spin_spiral(X, Y, period, azimuth=0.0, wall="neel", chirality=1, phase=0.0):
    r"""spin_spiral

    Homogeneous spin spiral, whose magnetization rotates by the angle
    :math:`\phi(s) = 2\pi s / d + \phi_0` along
    :math:`\hat{s} = (\sin\psi, \cos\psi, 0)`, with the same conventions
    as :func:`stripe_domains`, i.e. its limit of walls as wide as the period.
    A Néel spiral is a cycloid in the plane of :math:`\hat{s}` and :math:`z`,
    a Bloch spiral a helix in the plane perpendicular to :math:`\hat{s}`.
    For the chirality 1 and :math:`\phi_0 = 0`, the Néel spiral is
    :math:`\vec{m} = \sin\phi\,\hat{s} + \cos\phi\,\hat{z}`.

    Args:
        X (ndarray[float]): :math:`x` of the columns (m).
        Y (ndarray[float]): :math:`y` of the columns (m).
        period (float): spiral period :math:`d` (m).
        azimuth (float, optional): azimuth :math:`\psi` of the propagation
            direction (rad). Defaults to 0.
        wall (str, optional): ``"neel"`` or ``"bloch"``. Defaults to ``"neel"``.
        chirality (int, optional): winding sense :math:`\pm 1`. Defaults to 1.
        phase (float, optional): phase :math:`\phi_0` (rad). Defaults to 0.

    Returns:
        m (ndarray[float]): magnetization of shape (Ny, Nx, 3).

    """
    s = X * np.sin(azimuth) + Y * np.cos(azimuth)
    return _rotate(2 * np.pi * s / period + phase, azimuth, wall, chirality)


def _rotate(phi, azimuth, wall, chirality):
    """rotates the magnetization from z by phi towards the in-plane direction of the walls"""
    alpha = azimuth + {"neel": 0.0, "bloch": np.pi / 2}[wall.lower()]
    if chirality < 0:
        alpha += np.pi
    return np.stack(
        [np.sin(phi) * np.sin(alpha), np.sin(phi) * np.cos(alpha), np.cos(phi)], axis=-1
    )


def skyrmion(X, Y, center, radius, width, helicity=0.0, polarity=-1):
    r"""skyrmion

    Single skyrmion in a uniformly magnetized film with the profile
    :math:`\theta(\rho) = 2 \arctan(\exp((R - \rho)/w))` of a 360° domain
    wall, so that :math:`m_z` equals the ``polarity`` :math:`p` in the core
    and :math:`-p` outside.

    Args:
        X (ndarray[float]): :math:`x` of the columns (m).
        Y (ndarray[float]): :math:`y` of the columns (m).
        center (tuple[float]): center :math:`(x_0, y_0)` (m).
        radius (float): radius :math:`R` (m).
        width (float): wall width :math:`w` (m).
        helicity (float, optional): helicity :math:`\gamma` (rad), 0 for
            Néel and :math:`\pi/2` for Bloch skyrmions. Defaults to 0.
        polarity (int, optional): :math:`m_z` of the core. Defaults to -1.

    Returns:
        m (ndarray[float]): magnetization of shape (Ny, Nx, 3).

    """
    dx, dy = X - center[0], Y - center[1]
    rho = np.hypot(dx, dy)
    theta = 2 * np.arctan(np.exp((radius - rho) / width))  # pi in the core, 0 outside
    azimuth = np.arctan2(dy, dx) + helicity
    p = -polarity
    return np.stack(
        [np.sin(theta) * np.cos(azimuth), np.sin(theta) * np.sin(azimuth), p * np.cos(theta)],
        axis=-1,
    )


def sublattices_from_neel_vector(neel, net=None):
    r"""sublattices_from_neel_vector

    Magnetization of the two sublattices :math:`\vec{m}_{1,2} = \vec{m} \pm
    \vec{l}` of a collinear antiferromagnet from its Néel vector
    :math:`\vec{l}` and net magnetization :math:`\vec{m}`, e.g. for the
    magnetic linear dichroism of a layer with two sublattices, see
    :meth:`.Sample3D.set_magnetization`.

    Args:
        neel (ndarray[float]): Néel vector of shape (..., 3).
        net (ndarray[float], optional): net magnetization. Defaults to 0.

    Returns:
        m (ndarray[float]): sublattice magnetization of shape (..., 2, 3).

    """
    neel = np.asarray(neel, dtype=float)
    net = np.zeros_like(neel) if net is None else np.broadcast_to(net, neel.shape)
    return np.stack([net + neel, net - neel], axis=-2)
