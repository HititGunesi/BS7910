import math
from bs7910.model.flaw import Flaw, CrackLocation, CrackOrientation
from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

def sigma_ref_P23_circ_surface_flaw(flaw: Flaw, stress: StressState, mat: MaterialFracture) -> float:
    """
    Reference stress for circumferential surface flaws in thin-walled pipe/cylinder
    under combined tension, bending and pressure.

    Implements:
    - P.10.2 Internal surface flaw: Eq (P.23)
    - P.10.4 External surface flaw: apply Eq (P.23) substituting outer radius ro for inner radius ri

    Eq (P.23):
      σref =  Pm * [ π(1-a/B) + 2(a/B) sin(c/ri) ] / [ (1-a/B)[ π - (c/ri)(a/B) ] ]
            +  2 Pb / [ 3 (1-α'')^2 ]

    α'' (piecewise):
      α'' = (a/B) [1 + (B/c)]           for πri ≥ c + B
      α'' = (a/B) (c/πri)              for πri <  c + B

    Definitions:
    - Pm is total membrane stress due to external bending, axial loads and pressure.
    - Pb is total through-wall bending stress due to external bending and/or local misalignment.

    Range:
    - c/(πri) ≤ 0.8

    References:
    - BS 7910:2013+A1:2015, Annex P, P.10.2, Eq (P.23). :contentReference[oaicite:3]{index=3}
    - BS 7910:2013+A1:2015, Annex P, P.10.4 (outer radius substitution for external flaws). 
    """
    if flaw.orientation != CrackOrientation.CIRCUMFERENTIAL:
        raise ValueError("sigma_ref_P23_circ_surface_flaw is for CIRCUMFERENTIAL flaws only (Annex P P.10).")

    a = flaw.a_mm
    c = flaw.c_mm
    B = flaw.geom.B_mm

    # ri for internal; ro for external per P.10.4
    r = flaw.geom.ri_mm if flaw.location == CrackLocation.INTERNAL else flaw.geom.ro_mm

    a_over_B = a / B

    # α'' piecewise per Eq P.23
    if math.pi * r >= (c + B):
        alpha_dd = a_over_B * (1.0 + (B / c))
    else:
        alpha_dd = a_over_B * (c / (math.pi * r))

    Pm = stress.Pm_MPa
    Pb = stress.Pb_MPa

    # First term (membrane) of Eq (P.23)
    num = math.pi * (1.0 - a_over_B) + 2.0 * a_over_B * math.sin(c / r)
    den = (1.0 - a_over_B) * (math.pi - (c / r) * a_over_B)
    term_mem = Pm * (num / den)

    # Second term (bending) of Eq (P.23)
    term_ben = (2.0 * Pb) / (3.0 * (1.0 - alpha_dd) ** 2)

    return term_mem + term_ben
