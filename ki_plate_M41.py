import math
from math import pi
from typing import Tuple

from bs7910.model.flaw import Flaw, CrackOrientation
from bs7910.model.loading import StressState

# Import the Annex M.4.1 implementation you added previously
from bs7910_annex_m_plate_surface import PlateSurfaceFlaw, ki_fracture


def KI_M41_plate_surface_flaw(
    flaw: Flaw,
    stress: StressState,
    point: str,
    units: str = "MPa*sqrt(mm)",
) -> Tuple[float, float]:
    """
    Annex M.4.1: plate semi-elliptical surface flaw KI.

    Returns (KI_p, KI_s) at the requested crack-front point:
      - point="d": deepest point -> theta = π/2
      - point="s": surface intersection -> theta = 0

    References:
    - BS 7910:2013+A1:2015, Annex M, M.4.1 (plate surface flaw), Fig M.3 and Eq (M.9)-(M.11). 
    - Annex M general superposition Eq (M.1)-(M.5). :contentReference[oaicite:4]{index=4}
    """
    if flaw.orientation != CrackOrientation.CIRCUMFERENTIAL and flaw.orientation != CrackOrientation.AXIAL:
        raise ValueError("Plate M.4.1 solver is used via cylinder routing; orientation is not used directly here.")

    theta = (pi / 2.0) if point.lower() == "d" else 0.0

    # Mapping: use flaw geom thickness B and a,c; width W is taken from flaw.geom.W_mm.
    # This is consistent with your CylinderGeometry carrying W_mm for validity control.
    psf = PlateSurfaceFlaw(
        a=flaw.a_mm,
        c=flaw.c_mm,
        B=flaw.geom.B_mm,
        W=flaw.geom.W_mm,
    )

    # Split primary (Pm,Pb) and secondary (Qm,Qb) by calling ki_fracture twice.
    KI_p = ki_fracture(psf, theta, Pm=stress.Pm_MPa, Pb=stress.Pb_MPa, Qm=0.0, Qb=0.0)
    KI_s = ki_fracture(psf, theta, Pm=0.0, Pb=0.0, Qm=stress.Qm_MPa, Qb=stress.Qb_MPa)
    return KI_p, KI_s
