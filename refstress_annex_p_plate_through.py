import math
from bs7910.model.loading import StressState

def sigma_ref_P3_centre(Pm_MPa: float, Pb_MPa: float, a_mm: float, W_mm: float) -> float:
    """
    Reference stress for through-thickness centre crack in a plate under combined tension and bending.

    Implements:
      - Annex P, P.5.1, Eq (P.3)

    Eq (P.3):
      σref = [ Pb + sqrt( Pb^2 + 9 Pm^2 ) ] / [ 3 ( 1 - 2a/W ) ]

    Geometry:
      - See Figure M.1 (centre crack in a plate), where 2a is crack length and W is half-width
        consistent with the Annex M.3.1/M.3.1 fw definition. (Your KI module already uses the same a and W.)

    References:
    - BS 7910:2013+A1:2015, Annex P, P.5.1, Eq (P.3). :contentReference[oaicite:2]{index=2}
    """
    if W_mm <= 0 or a_mm <= 0:
        raise ValueError("a and W must be positive.")
    alpha = 2.0 * a_mm / W_mm
    if alpha >= 1.0:
        raise ValueError("Invalid geometry: requires 2a/W < 1 for Eq (P.3).")

    num = Pb_MPa + math.sqrt(Pb_MPa**2 + 9.0 * (Pm_MPa**2))
    den = 3.0 * (1.0 - alpha)
    return num / den


def sigma_ref_P4_edge(Pm_MPa: float, Pb_MPa: float, a_mm: float, W_mm: float) -> float:
    """
    Reference stress for a single edge cracked plate under combined tension and out-of-plane bending.

    Implements:
      - Annex P, P.5.2, Eq (P.4)

    Eq (P.4):
      σref = [ Pb + sqrt( Pb^2 + 9 Pm^2 ) ] / [ 3 ( 1 - α″ ) ]
    where:
      α″ = a/W

    References:
    - BS 7910:2013+A1:2015, Annex P, P.5.2, Eq (P.4) and α″ definition. :contentReference[oaicite:3]{index=3}
    """
    if W_mm <= 0 or a_mm <= 0:
        raise ValueError("a and W must be positive.")
    alpha_dd = a_mm / W_mm
    if alpha_dd >= 1.0:
        raise ValueError("Invalid geometry: requires a/W < 1 for Eq (P.4).")

    num = Pb_MPa + math.sqrt(Pb_MPa**2 + 9.0 * (Pm_MPa**2))
    den = 3.0 * (1.0 - alpha_dd)
    return num / den


# Optional convenience wrappers using your StressState object
def sigma_ref_P3_centre_from_stress(stress: StressState, a_mm: float, W_mm: float) -> float:
    """
    Convenience wrapper (uses stress.Pm_MPa and stress.Pb_MPa).
    Reference: Eq (P.3). :contentReference[oaicite:4]{index=4}
    """
    return sigma_ref_P3_centre(stress.Pm_MPa, stress.Pb_MPa, a_mm=a_mm, W_mm=W_mm)


def sigma_ref_P4_edge_from_stress(stress: StressState, a_mm: float, W_mm: float) -> float:
    """
    Convenience wrapper (uses stress.Pm_MPa and stress.Pb_MPa).
    Reference: Eq (P.4). :contentReference[oaicite:5]{index=5}
    """
    return sigma_ref_P4_edge(stress.Pm_MPa, stress.Pb_MPa, a_mm=a_mm, W_mm=W_mm)


def sigma_ref_P_infinite_plate(Pm_MPa: float, Pb_MPa: float) -> float:
    """
    Reference stress for the 'extended/infinite plate' limit under combined tension and bending.

    This is the limiting case of:
      - Eq (P.3) as (2a/W) -> 0, and
      - Eq (P.4) as (a/W)  -> 0

    Limit:
      σref,∞ = [ Pb + sqrt(Pb^2 + 9 Pm^2) ] / 3

    References:
    - BS 7910:2013+A1:2015, Annex P, Eq (P.3) and Eq (P.4) (denominator tends to 3). :contentReference[oaicite:1]{index=1}
    """
    return (Pb_MPa + math.sqrt(Pb_MPa**2 + 9.0 * (Pm_MPa**2))) / 3.0


def sigma_ref_P_infinite_plate_from_stress(stress: StressState) -> float:
    """
    Convenience wrapper for σref,∞ using StressState.
    Reference: limit of Eq (P.3)/(P.4). :contentReference[oaicite:2]{index=2}
    """
    return sigma_ref_P_infinite_plate(stress.Pm_MPa, stress.Pb_MPa)
