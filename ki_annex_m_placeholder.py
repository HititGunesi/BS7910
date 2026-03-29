import math
from bs7910.model.flaw import Flaw
from bs7910.model.loading import StressState

def KI_plate_surface_flaw_placeholder(flaw: Flaw, stress: StressState, units: str = "MPa*sqrt(m)"):
    """
    Placeholder KI for a surface flaw under membrane+bending.

    Normative target:
    - BS 7910:2013+A1:2015, Annex M (normative), Eq (M.1) and geometry functions. :contentReference[oaicite:24]{index=24}

    Here we use:
      KI = Y * σ * sqrt(pi*a)
    with crude Y values; replace with Annex M Mm/Mb solutions for your geometry.
    """
    a_m = flaw.a_mm / 1000.0
    sigma_p = stress.Pm_MPa + stress.Pb_MPa
    sigma_s = stress.Qm_MPa + stress.Qb_MPa

    Y = 1.12  # placeholder
    KI_p = Y * sigma_p * math.sqrt(math.pi * a_m)
    KI_s = Y * sigma_s * math.sqrt(math.pi * a_m)
    return KI_p, KI_s
