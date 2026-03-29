from math import pi
from bs7910_annex_m_plate_surface import PlateSurfaceFlaw, ki_fracture

flaw = PlateSurfaceFlaw(a=5.0, c=15.0, B=20.0, W=200.0)  # mm

# Example stresses (MPa) — adjust to your case definition:
Pm = 100.0   # primary membrane
Pb = 50.0    # primary bending (linear through-wall)
Qm = 0.0     # secondary membrane
Qb = 0.0     # secondary bending

KI_deep = ki_fracture(flaw, theta=pi/2, Pm=Pm, Pb=Pb, Qm=Qm, Qb=Qb)
KI_surf = ki_fracture(flaw, theta=0.0,  Pm=Pm, Pb=Pb, Qm=Qm, Qb=Qb)

print("KI (deepest, θ=π/2) =", KI_deep)
print("KI (surface,  θ=0)  =", KI_surf)
