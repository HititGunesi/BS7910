from bs7910.model.flaw import Flaw, FlawType
from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

from bs7910.fracture.clause7_driver import assess_fracture_clause7_option1
from bs7910.fracture.ki_annex_m_placeholder import KI_plate_surface_flaw_placeholder
from bs7910.fracture.refstress_annex_p_placeholder import sigma_ref_placeholder

flaw = Flaw(flaw_type=FlawType.SURFACE, a_mm=3.0, c_mm=9.0, B_mm=20.0)
stress = StressState(Pm_MPa=200.0, Pb_MPa=50.0, Qm_MPa=0.0, Qb_MPa=0.0)

mat = MaterialFracture(
    name="Example steel",
    E_MPa=210000.0,
    sigma_y_MPa=450.0,
    sigma_u_MPa=550.0,
    Kmat=120.0,
    K_units="MPa*sqrt(m)"
)

res = assess_fracture_clause7_option1(
    flaw=flaw,
    stress=stress,
    mat=mat,
    KI_func=KI_plate_surface_flaw_placeholder,
    sigma_ref_func=sigma_ref_placeholder
)

print(f"(Kr,Lr)=({res.point.Kr:.3f},{res.point.Lr:.3f}); Lr,max={res.Lr_max:.3f}; acceptable={res.acceptable}")
