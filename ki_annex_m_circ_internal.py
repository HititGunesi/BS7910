import math
from dataclasses import dataclass
from typing import Dict, Tuple

from bs7910.model.flaw import Flaw, CrackLocation, CrackOrientation
from bs7910.model.loading import StressState

# -----------------------------
# Interpolation utilities
# -----------------------------
def _lin_interp(x: float, x0: float, x1: float, y0: float, y1: float) -> float:
    if abs(x1 - x0) < 1e-14:
        return y0
    t = (x - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)

def _bracket(x: float, grid) -> Tuple[float, float]:
    xs = sorted(grid)
    if x <= xs[0]:
        return xs[0], xs[0]
    if x >= xs[-1]:
        return xs[-1], xs[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]:
            return xs[i], xs[i + 1]
    return xs[-1], xs[-1]

def _interp_1d(x: float, table: Dict[float, float]) -> float:
    x0, x1 = _bracket(x, table.keys())
    return _lin_interp(x, x0, x1, table[x0], table[x1])

@dataclass(frozen=True)
class MmMbPoint:
    Mm_d: float
    Mb_d: float
    Mm_s: float
    Mb_s: float

# -------------------------------------------------------------------
# Table M.7: circumferential INTERNAL surface flaw in cylinder (M.7.3.2)
# -------------------------------------------------------------------
# Structure: tables[a_over_c][B_over_ri][a_over_B] -> MmMbPoint
#
# References:
# - BS 7910:2013+A1:2015, Annex M, M.7.3.2 and Table M.7; geometry Figure M.19. :contentReference[oaicite:5]{index=5}
#
# Range of application (M.7.3.2):
# 0 ≤ a/B ≤ 0.8
# 0.1 ≤ a/c ≤ 1
# 0.1 ≤ B/ri ≤ 0.2 :contentReference[oaicite:6]{index=6}

TABLE_M7_INTERNAL: Dict[float, Dict[float, Dict[float, MmMbPoint]]] = {
    1.0: {
        0.1: {
            0.0: MmMbPoint(0.663, 0.663, 0.729, 0.729),
            0.2: MmMbPoint(0.667, 0.574, 0.681, 0.623),
            0.4: MmMbPoint(0.670, 0.327, 0.706, 0.528),
            0.6: MmMbPoint(0.686, 0.140, 0.733, 0.431),
            0.8: MmMbPoint(0.702, -0.105, 0.764, 0.332),
        },
        0.2: {
            0.0: MmMbPoint(0.663, 0.663, 0.729, 0.729),
            0.2: MmMbPoint(0.667, 0.582, 0.681, 0.623),
            0.4: MmMbPoint(0.670, 0.334, 0.706, 0.528),
            0.6: MmMbPoint(0.686, 0.117, 0.733, 0.431),
            0.8: MmMbPoint(0.702, -0.099, 0.764, 0.332),
        },
    },
    0.5: {
        0.1: {
            0.0: MmMbPoint(0.896, 0.896, 0.697, 0.697),
            0.2: MmMbPoint(0.999, 0.731, 0.731, 0.628),
            0.4: MmMbPoint(1.031, 0.504, 0.801, 0.563),
            0.6: MmMbPoint(1.121, 0.306, 0.889, 0.502),
            0.8: MmMbPoint(1.148, 0.014, 0.993, 0.445),
        },
        0.2: {
            0.0: MmMbPoint(0.896, 0.896, 0.697, 0.697),
            0.2: MmMbPoint(1.004, 0.735, 0.731, 0.628),
            0.4: MmMbPoint(1.030, 0.503, 0.801, 0.563),
            0.6: MmMbPoint(1.124, 0.305, 0.889, 0.502),
            0.8: MmMbPoint(1.192, 0.027, 0.993, 0.445),
        },
    },
    0.2: {
        0.1: {
            0.0: MmMbPoint(1.059, 1.059, 0.521, 0.521),
            0.2: MmMbPoint(1.168, 0.870, 0.617, 0.623),
            0.4: MmMbPoint(1.375, 0.736, 0.835, 0.591),
            0.6: MmMbPoint(1.599, 0.561, 1.048, 0.556),
            0.8: MmMbPoint(1.803, 0.269, 1.255, 0.519),
        },
        0.2: {
            0.0: MmMbPoint(1.059, 1.059, 0.521, 0.521),
            0.2: MmMbPoint(1.144, 0.851, 0.617, 0.623),
            0.4: MmMbPoint(1.318, 0.698, 0.835, 0.591),
            0.6: MmMbPoint(1.517, 0.515, 1.048, 0.556),
            0.8: MmMbPoint(1.782, 0.253, 1.255, 0.519),
        },
    },
    0.1: {
        0.1: {
            0.0: MmMbPoint(1.103, 1.103, 0.384, 0.384),
            0.2: MmMbPoint(1.219, 0.921, 0.482, 0.487),
            0.4: MmMbPoint(1.529, 0.829, 0.700, 0.498),
            0.6: MmMbPoint(1.939, 0.677, 0.981, 0.525),
            0.8: MmMbPoint(2.411, 0.479, 1.363, 0.570),
        },
        0.2: {
            0.0: MmMbPoint(1.103, 1.103, 0.384, 0.384),
            0.2: MmMbPoint(1.214, 0.903, 0.482, 0.487),
            0.4: MmMbPoint(1.382, 0.776, 0.700, 0.498),
            0.6: MmMbPoint(1.661, 0.624, 0.981, 0.525),
            0.8: MmMbPoint(2.031, 0.386, 1.363, 0.570),
        },
    },
}

def _interp_MmMb(a_over_B: float, a_over_c: float, B_over_ri: float) -> MmMbPoint:
    # Interpolation permitted within the table ranges (Annex M.7.1). :contentReference[oaicite:7]{index=7}
    ac0, ac1 = _bracket(a_over_c, TABLE_M7_INTERNAL.keys())

    def at_ac(ac_val: float) -> MmMbPoint:
        band = TABLE_M7_INTERNAL[ac_val]
        br0, br1 = _bracket(B_over_ri, band.keys())

        def at_br(br_val: float) -> MmMbPoint:
            row = band[br_val]
            Mm_d = _interp_1d(a_over_B, {k: v.Mm_d for k, v in row.items()})
            Mb_d = _interp_1d(a_over_B, {k: v.Mb_d for k, v in row.items()})
            Mm_s = _interp_1d(a_over_B, {k: v.Mm_s for k, v in row.items()})
            Mb_s = _interp_1d(a_over_B, {k: v.Mb_s for k, v in row.items()})
            return MmMbPoint(Mm_d, Mb_d, Mm_s, Mb_s)

        p0 = at_br(br0)
        p1 = at_br(br1)
        if br0 == br1:
            return p0

        return MmMbPoint(
            _lin_interp(B_over_ri, br0, br1, p0.Mm_d, p1.Mm_d),
            _lin_interp(B_over_ri, br0, br1, p0.Mb_d, p1.Mb_d),
            _lin_interp(B_over_ri, br0, br1, p0.Mm_s, p1.Mm_s),
            _lin_interp(B_over_ri, br0, br1, p0.Mb_s, p1.Mb_s),
        )

    p_ac0 = at_ac(ac0)
    p_ac1 = at_ac(ac1)
    if ac0 == ac1:
        return p_ac0

    return MmMbPoint(
        _lin_interp(a_over_c, ac0, ac1, p_ac0.Mm_d, p_ac1.Mm_d),
        _lin_interp(a_over_c, ac0, ac1, p_ac0.Mb_d, p_ac1.Mb_d),
        _lin_interp(a_over_c, ac0, ac1, p_ac0.Mm_s, p_ac1.Mm_s),
        _lin_interp(a_over_c, ac0, ac1, p_ac0.Mb_s, p_ac1.Mb_s),
    )


def KI_M7_circ_internal_surface_flaw(
    flaw: Flaw,
    stress: StressState,
    point: str = "d",
    units: str = "MPa*sqrt(m)",
) -> Tuple[float, float]:
    """
    Compute (KI_p, KI_s) for circumferential INTERNAL surface flaws in cylinders using Table M.7.

    Uses Annex M general equations (M.1–M.6) with M = fw = 1 and tabulated Mm, Mb.
    (For these tables, bulging is already included; general bulging factor from M.2 is taken as 1.)

    Stress combination implemented (consistent with earlier Case 1 simplification):
      (Yσ)p = Mm*Pm + Mb*Pb
      (Yσ)s = Mm*Qm + Mb*Qb

    References:
    - BS 7910:2013+A1:2015, Annex M, M.7.3.2; Table M.7; Figure M.19. :contentReference[oaicite:8]{index=8}
    - Annex M.7.1: use of tables and interpolation; M = 1 for circumferential flaws. :contentReference[oaicite:9]{index=9}
    """
    if flaw.orientation != CrackOrientation.CIRCUMFERENTIAL:
        raise ValueError("KI_M7_circ_internal_surface_flaw is for CIRCUMFERENTIAL flaws only (Annex M.7.3.2).")
    if flaw.location != CrackLocation.INTERNAL:
        raise ValueError("Use the external circumferential route (M.7.3.4 / M.4.1) for external surface flaws.")

    a = flaw.a_mm
    c = flaw.c_mm
    B = flaw.geom.B_mm

    a_over_B = a / B
    a_over_c = a / c
    B_over_ri = flaw.geom.B_over_ri()

    MmMb = _interp_MmMb(a_over_B=a_over_B, a_over_c=a_over_c, B_over_ri=B_over_ri)

    if point.lower() == "d":
        Mm, Mb = MmMb.Mm_d, MmMb.Mb_d
    elif point.lower() == "s":
        Mm, Mb = MmMb.Mm_s, MmMb.Mb_s
    else:
        raise ValueError("point must be 'd' (deepest) or 's' (surface) per Table M.7.")

    Ysig_p = Mm * stress.Pm_MPa + Mb * stress.Pb_MPa
    Ysig_s = Mm * stress.Qm_MPa + Mb * stress.Qb_MPa

    a_m = a / 1000.0
    KI_p = Ysig_p * math.sqrt(math.pi * a_m)
    KI_s = Ysig_s * math.sqrt(math.pi * a_m)
    return KI_p, KI_s
