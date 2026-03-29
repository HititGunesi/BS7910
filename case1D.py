from bs7910.fracture.clause7_driver import assess_fracture_clause7_option1
from bs7910.fracture.ki_annex_m_axial import KI_M7_axial_surface_flaw
from bs7910.fracture.refstress_annex_p_axial import sigma_ref_P18_axial_surface_flaw

def KI_func_governing(flaw, stress, units):
    KI_p_d, KI_s_d = KI_M7_axial_surface_flaw(flaw, stress, point="d", units=units)
    KI_p_s, KI_s_s = KI_M7_axial_surface_flaw(flaw, stress, point="s", units=units)
    # governing by total KI magnitude
    if abs((KI_p_d + KI_s_d)) >= abs((KI_p_s + KI_s_s)):
        return KI_p_d, KI_s_d
    return KI_p_s, KI_s_s

res = assess_fracture_clause7_option1(
    flaw=flaw,
    stress=stress,
    mat=mat,
    KI_func=KI_func_governing,
    sigma_ref_func=sigma_ref_P18_axial_surface_flaw
)
print(res)
