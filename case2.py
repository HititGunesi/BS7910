from bs7910.fracture.clause7_driver import assess_fracture_clause7_option1
from bs7910.fracture.ki_dispatch import KI_BS7910_surface_flaw
from bs7910.fracture.refstress_annex_p_circ import sigma_ref_P23_circ_surface_flaw

def KI_func_governing(flaw, stress, units):
    KI_p_d, KI_s_d = KI_BS7910_surface_flaw(flaw, stress, point="d", units=units)
    KI_p_s, KI_s_s = KI_BS7910_surface_flaw(flaw, stress, point="s", units=units)
    if abs(KI_p_d + KI_s_d) >= abs(KI_p_s + KI_s_s):
        return KI_p_d, KI_s_d
    return KI_p_s, KI_s_s

res = assess_fracture_clause7_option1(
    flaw=flaw,                          # orientation=CIRCUMFERENTIAL, location=INTERNAL
    stress=stress,
    mat=mat,
    KI_func=KI_func_governing,
    sigma_ref_func=sigma_ref_P23_circ_surface_flaw
)
print(res.point, res.acceptable)
