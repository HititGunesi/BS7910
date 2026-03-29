from dataclasses import dataclass
from enum import Enum

from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture
from bs7910.fracture.clause7_driver import assess_fracture_clause7_option1

from bs7910.fracture.refstress_annex_p_plate_through import (
    sigma_ref_P3_centre_from_stress,
    sigma_ref_P4_edge_from_stress,
    sigma_ref_P_infinite_plate_from_stress,
)

from bs7910.fracture.ki_annex_m_plate_through_dispatch import (
    PlateThroughGeom,
    KI_func_case3_centre,
    KI_func_case3_edge,
    KI_func_case3_infinite_centre,
    KI_func_case3_infinite_edge_approx,
)

class ThroughPlateCase(str, Enum):
    CENTRE = "centre"
    EDGE = "edge"
    INFINITE_CENTRE = "infinite_centre"
    INFINITE_EDGE_APPROX = "infinite_edge_approx"

@dataclass(frozen=True)
class Case3Input:
    case: ThroughPlateCase
    geom: PlateThroughGeom

def assess_case3_plate_through_option1(
    inp: Case3Input,
    stress: StressState,
    mat: MaterialFracture,
):
    """
    End-to-end Clause 7 Option 1 assessment for Case 3 plate through-thickness flaws.

    References:
    - KI: Annex M.3.1 (centre), M.3.2 (edge), and limits (a/W->0) from fw and Eq (M.8). :contentReference[oaicite:8]{index=8}
    - σref: Annex P.5.1 Eq (P.3), P.5.2 Eq (P.4), and infinite limit. :contentReference[oaicite:9]{index=9}
    - Option 1 FAD: Clause 7.3.2–7.3.3 and Kr/Lr definitions. 
    """
    # Select KI function
    if inp.case == ThroughPlateCase.CENTRE:
        KI_func = lambda flaw, s, units: KI_func_case3_centre(inp.geom, s, units)
        sigma_ref_func = lambda flaw, s, m: sigma_ref_P3_centre_from_stress(s, a_mm=inp.geom.a_mm, W_mm=inp.geom.W_mm)
    elif inp.case == ThroughPlateCase.EDGE:
        KI_func = lambda flaw, s, units: KI_func_case3_edge(inp.geom, s, units)
        sigma_ref_func = lambda flaw, s, m: sigma_ref_P4_edge_from_stress(s, a_mm=inp.geom.a_mm, W_mm=inp.geom.W_mm)
    elif inp.case == ThroughPlateCase.INFINITE_CENTRE:
        KI_func = lambda flaw, s, units: KI_func_case3_infinite_centre(inp.geom, s, units)
        sigma_ref_func = lambda flaw, s, m: sigma_ref_P_infinite_plate_from_stress(s)
    elif inp.case == ThroughPlateCase.INFINITE_EDGE_APPROX:
        KI_func = lambda flaw, s, units: KI_func_case3_infinite_edge_approx(inp.geom, s, units)
        sigma_ref_func = lambda flaw, s, m: sigma_ref_P_infinite_plate_from_stress(s)
    else:
        raise ValueError("Unsupported Case 3 type.")

    # Clause 7 driver expects a flaw object; Case 3 uses only geom inputs. We pass a dummy.
    dummy_flaw = object()

    return assess_fracture_clause7_option1(
        flaw=dummy_flaw,
        stress=stress,
        mat=mat,
        KI_func=KI_func,
        sigma_ref_func=sigma_ref_func,
        disc=None,
        K_units=mat.K_units,
    )
