from bs7910.model.flaw import Flaw
from bs7910.model.loading import StressState

def KI_M41_plate_surface_flaw(flaw: Flaw, stress: StressState, point: str, units: str = "MPa*sqrt(m)"):
    """
    Stub for M.4.1 plate semi-elliptical surface flaw KI.

    Required for:
    - Circumferential EXTERNAL surface flaw in cylinder, per M.7.3.4.

    References:
    - BS 7910:2013+A1:2015, Annex M, M.7.3.4 (route to M.4.1). :contentReference[oaicite:12]{index=12}
    - Implement M.4.1 (plate surface flaw) next; then Case 2 external becomes fully compliant.
    """
    raise NotImplementedError("Implement Annex M.4.1 plate surface flaw solution, then call it from M.7.3.4 routing.")
