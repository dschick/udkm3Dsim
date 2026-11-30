"""udkm3Dsim: laterally inhomogeneous (3D) resonant X-ray and XUV scattering with udkm1Dsim.

Every lateral column of a 3D sample is a multilayer of the udkm1Dsim toolbox, whose
dielectric tensors and Jones matrices give the near field and the diffraction orders in
reflection and transmission by the column approximation or the DWBA.
"""

from udkm1Dsim import u

from . import imaging, textures
from .columns import ColumnApproximation
from .dwba import DWBA
from .farfield import FarField, order_geometry, polarization
from .grid import LateralGrid
from .sample import Sample3D

__version__ = "0.1.0.dev0"

__all__ = [
    "u",
    "LateralGrid",
    "Sample3D",
    "ColumnApproximation",
    "DWBA",
    "FarField",
    "order_geometry",
    "polarization",
    "imaging",
    "textures",
]
