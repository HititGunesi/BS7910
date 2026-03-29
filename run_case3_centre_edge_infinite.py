from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

from bs7910.fracture.case3_plate_through_driver import (
    Case3Input, ThroughPlateCase
)
from bs7910.fracture.ki_annex_m_plate_through_dispatch import PlateThroughGeom
from bs7910.fracture.case3_plate_through_driver import assess_case3_plate_through_option1

stress = StressState(Pm_MPa=120.0, Pb_MPa=40.0, Qm_MPa=0.0, Qb_MPa=0.0)

mat = MaterialFracture(
    name="Example steel",
    E_MPa=210000.0,
    sigma_y_MPa=450.0,
    sigma_u_MPa=550.0,
    Kmat=120.0,
    K_units="MPa*sqrt(mm)"
)

# Centre crack (finite width)
inp_centre = Case3Input(
    case=ThroughPlateCase.CENTRE,
    geom=PlateThroughGeom(a_mm=10.0, W_mm=100.0, B_mm=20.0)
)
res_centre = assess_case3_plate_through_option1(inp_centre, stress, mat)
print("Centre:", res_centre.point, "OK:", res_centre.acceptable)

# Edge crack (finite width)
inp_edge = Case3Input(
    case=ThroughPlateCase.EDGE,
    geom=PlateThroughGeom(a_mm=15.0, W_mm=200.0, B_mm=20.0)
)
res_edge = assess_case3_plate_through_option1(inp_edge, stress, mat)
print("Edge:", res_edge.point, "OK:", res_edge.acceptable)

# Infinite centre limit
inp_inf_c = Case3Input(
    case=ThroughPlateCase.INFINITE_CENTRE,
    geom=PlateThroughGeom(a_mm=10.0, W_mm=None, B_mm=20.0)
)
res_inf_c = assess_case3_plate_through_option1(inp_inf_c, stress, mat)
print("Infinite centre:", res_inf_c.point, "OK:", res_inf_c.acceptable)

# Infinite edge approximation
inp_inf_e = Case3Input(
    case=ThroughPlateCase.INFINITE_EDGE_APPROX,
    geom=PlateThroughGeom(a_mm=10.0, W_mm=None, B_mm=20.0)
)
res_inf_e = assess_case3_plate_through_option1(inp_inf_e, stress, mat)
print("Infinite edge approx:", res_inf_e.point, "OK:", res_inf_e.acceptable)
