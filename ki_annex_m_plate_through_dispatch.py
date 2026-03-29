from dataclasses import dataclass
from typing import Tuple

from bs7910.model.loading import StressState
from bs7910.fracture.ki_annex_m_plate_through import (
    ThroughThicknessCentreCrack,
    ThroughThicknessEdgeCrack,
    KI_M31_centre_fracture,
    KI_M32_edge_fracture,
    KI_centre_infinite_plate,
    KI_edge_infinite_plate_approx,
)

@dataclass(frozen=True)
class PlateThroughGeom:
    """
    Common geometry carrier for Case 3.

    For centre crack:
      a_mm = half crack length used in M.3.1
      W_mm = half-width used in M.3.1 fw = [sec(πa/W)]^0.5

    For edge crack:
      a_mm = edge crack length used in M.3.2
      W_mm = full width used in M.3.2 (a/W validity)

    For infinite plate:
      W_mm can be None or any large value; the model uses explicit limits.
    """
    a_mm: float
    W_mm: float | None
    B_mm: float

def KI_func_case3_centre(geom: PlateThroughGeom, stress: StressState, units: str = "MPa*sqrt(mm)") -> Tuple[float, float]:
    """
    KI_p, KI_s for through-thickness centre crack per Annex M.3.1. :contentReference[oaicite:4]{index=4}
    """
    if geom.W_mm is None:
        raise ValueError("Centre crack requires W_mm (Annex M.3.1).")
    g = ThroughThicknessCentreCrack(a=geom.a_mm, W=geom.W_mm, B=geom.B_mm)
    _, KI_p, KI_s = KI_M31_centre_fracture(
        g,
        Pm=stress.Pm_MPa, Pb=stress.Pb_MPa,
        Qm=stress.Qm_MPa, Qb=stress.Qb_MPa,
    )
    return KI_p, KI_s

def KI_func_case3_edge(geom: PlateThroughGeom, stress: StressState, units: str = "MPa*sqrt(mm)") -> Tuple[float, float]:
    """
    KI_p, KI_s for through-thickness edge crack per Annex M.3.2 and Eq (M.8). :contentReference[oaicite:5]{index=5}
    """
    if geom.W_mm is None:
        raise ValueError("Edge crack requires W_mm (Annex M.3.2).")
    g = ThroughThicknessEdgeCrack(a=geom.a_mm, W=geom.W_mm, B=geom.B_mm)
    _, KI_p, KI_s = KI_M32_edge_fracture(
        g,
        Pm=stress.Pm_MPa, Pb=stress.Pb_MPa,
        Qm=stress.Qm_MPa, Qb=stress.Qb_MPa,
    )
    return KI_p, KI_s

def KI_func_case3_infinite_centre(geom: PlateThroughGeom, stress: StressState, units: str = "MPa*sqrt(mm)") -> Tuple[float, float]:
    """
    KI_p, KI_s for infinite-plate limit of a centre crack (fw -> 1).
    Implemented as the M.3.1 limiting case. :contentReference[oaicite:6]{index=6}
    """
    # Treat primary (Pm+Pb) and secondary (Qm+Qb) separately to preserve Clause 7 Kr handling.
    KI_p = (stress.Pm_MPa + stress.Pb_MPa) * (3.141592653589793 * geom.a_mm) ** 0.5
    KI_s = (stress.Qm_MPa + stress.Qb_MPa) * (3.141592653589793 * geom.a_mm) ** 0.5
    return KI_p, KI_s

def KI_func_case3_infinite_edge_approx(geom: PlateThroughGeom, stress: StressState, units: str = "MPa*sqrt(mm)") -> Tuple[float, float]:
    """
    KI_p, KI_s for infinite-plate approximation of a single-edge crack:
      KI ≈ 1.12 * σ * sqrt(pi*a)

    This corresponds to the a/W->0 limit of Eq (M.8): Mm -> 1.12. :contentReference[oaicite:7]{index=7}
    """
    root = (3.141592653589793 * geom.a_mm) ** 0.5
    KI_p = 1.12 * (stress.Pm_MPa + stress.Pb_MPa) * root
    KI_s = 1.12 * (stress.Qm_MPa + stress.Qb_MPa) * root
    return KI_p, KI_s
