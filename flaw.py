from dataclasses import dataclass
from enum import Enum
from bs7910.model.geometry import CylinderGeometry

class CrackLocation(Enum):
    INTERNAL = "internal"
    EXTERNAL = "external"

class CrackOrientation(Enum):
    AXIAL = "axial"
    CIRCUMFERENTIAL = "circumferential"

@dataclass(frozen=True)
class Flaw:
    """
    Semi-elliptical surface flaw definition.

    a = depth, c = half-length along surface.

    References:
    - Annex M, Figures M.14 / M.16 define a and 2c for axial surface flaws. 
    """
    a_mm: float
    c_mm: float
    geom: CylinderGeometry
    location: CrackLocation
    orientation: CrackOrientation
