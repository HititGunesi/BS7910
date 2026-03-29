from bs7910.model.flaw import Flaw, CrackLocation, CrackOrientation
from bs7910.model.loading import StressState

from bs7910.fracture.ki_annex_m_axial import KI_M7_axial_surface_flaw
from bs7910.fracture.ki_annex_m_circ_internal import KI_M7_circ_internal_surface_flaw
from bs7910.fracture.ki_plate_M41 import KI_M41_plate_surface_flaw


def KI_BS7910_surface_flaw(flaw: Flaw, stress: StressState, point: str, units: str = "MPa*sqrt(m)"):
    """
    Unified KI selector for surface flaws in cylinders (Cases 1 and 2).

    References:
    - Axial surface flaws: Annex M.7.2.2 / M.7.2.4 (Tables M.2 / M.4). 
    - Circumferential internal surface flaws: Annex M.7.3.2 (Table M.7). :contentReference[oaicite:14]{index=14}
    - Circumferential external surface flaws: Annex M.7.3.4 routes to M.4.1 (plate). :contentReference[oaicite:15]{index=15}
    """
    if flaw.orientation == CrackOrientation.AXIAL:
        return KI_M7_axial_surface_flaw(flaw, stress, point=point, units=units)

    if flaw.orientation == CrackOrientation.CIRCUMFERENTIAL:
        if flaw.location == CrackLocation.INTERNAL:
            return KI_M7_circ_internal_surface_flaw(flaw, stress, point=point, units=units)
        # External circumferential surface flaw: use plate solution per M.7.3.4
        return KI_M41_plate_surface_flaw(flaw, stress, point=point, units=units)

    raise ValueError("Unsupported flaw orientation.")
