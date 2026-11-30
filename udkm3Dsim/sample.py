"""3D sample: udkm1Dsim structures on a lateral grid of columns with magnetization maps."""

import numpy as np

from udkm1Dsim import Structure

from .grid import LateralGrid

__all__ = ["Sample3D"]


class Sample3D:
    r"""Sample3D

    A laterally inhomogeneous sample, which is pixelated into the columns of a
    :class:`.LateralGrid`. Every column is a laterally homogeneous
    **udkm1Dsim** :class:`~udkm1Dsim.structures.structure.Structure` with its
    own magnetization of every layer, so that depth profiles are possible.

    Several structures can be placed on the grid by an integer ``labels``
    map, e.g. an opaque mask with an object aperture and a reference hole for
    Fourier-transform holography. All structures share the magnetization
    maps of their common layers.

    The magnetization of a layer is given in cartesian sample coordinates
    ``(x, y, z)`` as in **udkm1Dsim**. Its amplitude scales the magnetic part
    of the dielectric tensor. Layers with :math:`P` magnetic sublattices,
    e.g. antiferromagnets with magnetic linear dichroism, take one vector per
    sublattice, i.e. maps of shape (Ny, Nx, P, 3), see
    :func:`.sublattices_from_neel_vector`. Layers without a map keep their
    own magnetization.

    Args:
        structures (Structure, dict[int, Structure]): structure of all
            columns or the structures of the ``labels``.
        grid (LateralGrid): lateral grid of the columns.
        labels (ndarray[int], optional): label of the structure of every
            column of shape (Ny, Nx). Defaults to 0 for a single structure.

    """

    def __init__(self, structures, grid, labels=None):
        if not isinstance(grid, LateralGrid):
            raise TypeError("The grid must be a LateralGrid!")
        self.grid = grid
        if isinstance(structures, Structure):
            structures = {0: structures}
        if not structures or not all(isinstance(S, Structure) for S in structures.values()):
            raise TypeError("The structures must be a Structure or a dict of Structures!")
        self.structures = dict(structures)
        if labels is None:
            if len(self.structures) != 1:
                raise ValueError("Several structures need a labels map!")
            labels = np.full(grid.shape, next(iter(self.structures)), dtype=int)
        labels = np.asarray(labels)
        if labels.shape != grid.shape:
            raise ValueError(f"The labels must have the shape {grid.shape} of the grid!")
        unknown = set(np.unique(labels).tolist()) - set(self.structures)
        if unknown:
            raise ValueError(f"The labels {sorted(unknown)} have no structure!")
        self.labels = labels
        # magnetization maps of the layers, by the id of the layer handle
        self._layer_maps = {}
        # magnetization maps of single layers of a structure, by (label, index)
        self._index_maps = {}

    def __repr__(self):
        names = {label: S.name for label, S in self.structures.items()}
        return f"Sample3D(structures={names}, grid={self.grid})"

    @property
    def num_columns(self):
        """int: number of columns of the grid."""
        return self.labels.size

    def _check_map(self, magnetization):
        """magnetization map broadcast to (Ny, Nx, ..., 3)"""
        m = np.asarray(magnetization, dtype=float)
        if m.shape[-1] != 3:
            raise ValueError("The magnetization must have the cartesian components (x, y, z)!")
        if m.ndim == 1:  # uniform
            m = np.broadcast_to(m, self.grid.shape + (3,))
        if m.shape[:2] != self.grid.shape or m.ndim not in (3, 4):
            raise ValueError(
                f"The magnetization map must have the shape {self.grid.shape} + (3,) or "
                f"{self.grid.shape} + (P, 3) for P sublattices!"
            )
        return m

    def set_magnetization(self, layer, magnetization):
        """set_magnetization

        Sets the magnetization map of all occurrences of a layer in all
        structures, e.g. of all repetitions of a multilayer.

        Args:
            layer (Layer): layer handle of **udkm1Dsim**.
            magnetization (ndarray[float]): cartesian magnetization of shape
                (3,) for a uniform layer, (Ny, Nx, 3), or (Ny, Nx, P, 3) for
                :math:`P` sublattices.

        """
        if not any(layer in S.layer_vectors[2] for S in self.structures.values()):
            raise ValueError(f"The layer '{layer.id}' is in none of the structures!")
        self._layer_maps[id(layer)] = (layer, self._check_map(magnetization))

    def set_layer_magnetization(self, index, magnetization, label=None):
        """set_layer_magnetization

        Sets the magnetization map of a single layer of a structure by its
        index from the surface, e.g. for depth profiles of spin waves.
        It takes precedence over :meth:`set_magnetization`.

        Args:
            index (int): index of the layer in the structure, see
                :attr:`Structure.layer_vectors`.
            magnetization (ndarray[float]): magnetization, see
                :meth:`set_magnetization`.
            label (int, optional): label of the structure. Defaults to the
                only structure.

        """
        label = self._default_label(label)
        if not 0 <= index < self.structures[label].num_layers:
            raise IndexError(f"The structure {label} has no layer {index}!")
        self._index_maps[label, int(index)] = self._check_map(magnetization)

    def _default_label(self, label):
        if label is None:
            if len(self.structures) != 1:
                raise ValueError("Give the label of the structure!")
            return next(iter(self.structures))
        if label not in self.structures:
            raise KeyError(f"No structure with the label {label}!")
        return label

    def layer_maps(self, label=None):
        """layer_maps

        Magnetization maps of all layers of a structure, where layers
        without map get their own uniform magnetization.

        Args:
            label (int, optional): label of the structure. Defaults to the
                only structure.

        Returns:
            maps (list[ndarray[float]]): magnetization of every layer of
            shape (Ny, Nx, 3) or (Ny, Nx, P, 3).

        """
        label = self._default_label(label)
        handles = self.structures[label].layer_vectors[2]
        maps = []
        for i, layer in enumerate(handles):
            if (label, i) in self._index_maps:
                maps.append(self._index_maps[label, i])
            elif id(layer) in self._layer_maps:
                maps.append(self._layer_maps[id(layer)][1])
            else:
                m = layer.magnetization
                m = np.asarray(getattr(m, "magnitude", m), dtype=float)
                maps.append(np.broadcast_to(m, self.grid.shape + m.shape))
        return maps

    def magnetization_columns(self, label=None):
        """magnetization_columns

        Magnetization of all layers of the columns of a structure as the
        ``magnetization_map`` of **udkm1Dsim** with the columns as delays.

        Args:
            label (int, optional): label of the structure. Defaults to the
                only structure.

        Returns:
            (tuple):
            - *columns (ndarray[float])* - magnetization of shape (C, N, 3)
              or (C, N, P, 3) for the C columns of the structure with its N
              layers, where layers with less than P sublattices are padded by
              zeros.
            - *index (ndarray[int])* - flat indices of the C columns on the
              grid.

        """
        label = self._default_label(label)
        index = np.flatnonzero(self.labels.ravel() == label)
        maps = self.layer_maps(label)
        P = max((1 if m.ndim == 3 else m.shape[2] for m in maps), default=1)
        shape = (len(index), len(maps)) + ((3,) if P == 1 else (P, 3))
        columns = np.zeros(shape)
        for i, m in enumerate(maps):
            m = m.reshape((-1,) + m.shape[2:])[index]
            if P == 1:
                columns[:, i] = m
            elif m.ndim == 2:
                columns[:, i, 0] = m
            else:
                columns[:, i, : m.shape[1]] = m
        return columns, index

    def mean_magnetization(self, label=None):
        """mean_magnetization

        Laterally averaged magnetization of every layer, e.g. for the
        reference structure of the :class:`.DWBA`.

        Args:
            label (int, optional): label of the structure.

        Returns:
            m (ndarray[float]): magnetization of shape (N, 3) or (N, P, 3).

        """
        columns, _ = self.magnetization_columns(label)
        return columns.mean(axis=0)
