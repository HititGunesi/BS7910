from bs7910.fracture.ki_annex_m_plate_through import ThroughThicknessEdgeCrack, KI_M32_edge_fracture

def KI_func_M32_edge(flaw_geom, stress, units):
    g = ThroughThicknessEdgeCrack(a=flaw_geom.a_mm, W=flaw_geom.W_mm, B=flaw_geom.B_mm)
    KI_total, KI_p, KI_s = KI_M32_edge_fracture(
        g,
        Pm=stress.Pm_MPa, Pb=stress.Pb_MPa,
        Qm=stress.Qm_MPa, Qb=stress.Qb_MPa
    )
    return KI_p, KI_s
