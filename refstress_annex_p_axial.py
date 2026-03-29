import math
from bs7910.model.flaw import Flaw, CrackLocation, CrackOrientation
from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

def sigma_ref_P18_axial_surface_flaw(flaw: Flaw, stress: StressState, mat: MaterialFracture) -> float:
    """
    Reference stress for axial surface flaws in thin- and thick-walled pipe/cylinder under
    membrane stress and through-wall bending.

    Implements:
    - P.9.2 Internal surface flaw: Eq (P.18)
    - P.9.4 External surface flaw: apply Eq (P.18) with radius substitution per note

    Equation (P.18):
      σref = 1.2 * Ms * Pm + 2*Pb / (3*(1-α'')^2)

    where:
      Ms = [1 - a/(B*MT)] / [1 - (a/B)]
      MT = sqrt(1 + 1.6 * c^2/(r*B))
      α'' = (a/B)/(1 + B/c)   for W ≥ 2(c+B)
           = (a/B)*(2c/W)     for W < 2(c+B)

    Notes:
    - Pm is hoop (membrane) stress; Pb is bending stress transverse to the flaw.
    - The multiplier 1.2 is specified in P.9.2.

    References:
    - BS 7910:2013+A1:2015, Annex P, P.9.2, Eq (P.18). :contentReference[oaicite:7]{index=7}
    - BS 7910:2013+A1:2015, Annex P, P.9.4 note on radius substitution for external flaws. :contentReference[oaicite:8]{index=8}
    """
    if flaw.orientation != CrackOrientation.AXIAL:
        raise ValueError("sigma_ref_P18_axial_surface_flaw is for AXIAL flaws only (Annex P P.9.2/P.9.4).")

    a = flaw.a_mm
    c = flaw.c_mm
    B = flaw.geom.B_mm
    W = flaw.geom.W_mm

    # Use ri for internal flaw; use ro for external flaw per P.9.4 substitution guidance
    r = flaw.geom.ri_mm if flaw.location == CrackLocation.INTERNAL else flaw.geom.ro_mm

    alpha = a / B
    MT = math.sqrt(1.0 + 1.6 * (c * c) / (r * B))  # P.9.2 definition :contentReference[oaicite:9]{index=9}
    Ms = (1.0 - a / (B * MT)) / (1.0 - alpha)      # P.9.2 definition :contentReference[oaicite:10]{index=10}

    # α'' piecewise definition :contentReference[oaicite:11]{index=11}
    if W >= 2.0 * (c + B):
        alpha_dd = (a / B) / (1.0 + (B / c))
    else:
        alpha_dd = (a / B) * (2.0 * c / W)

    Pm = stress.Pm_MPa   # hoop membrane stress per P.9.2 :contentReference[oaicite:12]{index=12}
    Pb = stress.Pb_MPa   # through-wall bending stress per P.9.2 :contentReference[oaicite:13]{index=13}

    return 1.2 * Ms * Pm + (2.0 * Pb) / (3.0 * (1.0 - alpha_dd) ** 2)
