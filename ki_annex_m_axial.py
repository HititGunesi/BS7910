import math
from dataclasses import dataclass
from typing import Dict, Tuple

from bs7910.model.flaw import Flaw, CrackLocation, CrackOrientation
from bs7910.model.loading import StressState

# -----------------------------
# Utilities: interpolation
# -----------------------------
def _lin_interp(x: float, x0: float, x1: float, y0: float, y1: float) -> float:
    if abs(x1 - x0) < 1e-14:
        return y0
    t = (x - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)

def _bracket(x: float, grid) -> Tuple[float, float]:
    """
    Return (x_lo, x_hi) in grid such that x_lo <= x <= x_hi.
    Clamps to ends if outside.
    """
    xs = sorted(grid)
    if x <= xs[0]:
        return xs[0], xs[0]
    if x >= xs[-1]:
        return xs[-1], xs[-1]
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i+1]:
            return xs[i], xs[i+1]
    return xs[-1], xs[-1]

def _interp_1d(x: float, table: Dict[float, float]) -> float:
    x0, x1 = _bracket(x, table.keys())
    return _lin_interp(x, x0, x1, table[x0], table[x1])

# -----------------------------
# Annex M Tables (partial bands)
# -----------------------------
@dataclass(frozen=True)
class MmMbPoint:
    Mm_d: float
    Mb_d: float
    Mm_s: float
    Mb_s: float

# Table format:
# tables[ac_ratio][B_over_ri][a_over_B] = MmMbPoint(...)
#
# IMPORTANT:
# The PDF contains additional a/c bands beyond those shown in the extracted snippets.
# Below I have populated the bands explicitly visible in the snippets for auditability,
# and the structure is ready to complete by adding the remaining rows/bands.
#
# References:
# - Axial INTERNAL surface flaw: M.7.2.2, Table M.2. :contentReference[oaicite:22]{index=22}
# - Axial EXTERNAL surface flaw: M.7.2.4, Table M.4. :contentReference[oaicite:23]{index=23}

TABLE_M2_INTERNAL: Dict[float, Dict[float, Dict[float, MmMbPoint]]] = {
    # a/c = 1.0  (Table M.2 segment shown)
    1.0: {
        0.1: {
            0.0: MmMbPoint(0.663, 0.663, 0.729, 0.729),
            0.2: MmMbPoint(0.647, 0.464, 0.726, 0.676),
            0.4: MmMbPoint(0.661, 0.291, 0.760, 0.649),
            0.6: MmMbPoint(0.677, 0.110, 0.804, 0.623),
            0.8: MmMbPoint(0.694, -0.080, 0.859, 0.599),
        },
        0.25: {
            0.0: MmMbPoint(0.663, 0.663, 0.729, 0.729),
            0.2: MmMbPoint(0.643, 0.461, 0.719, 0.669),
            0.4: MmMbPoint(0.656, 0.288, 0.745, 0.638),
            0.6: MmMbPoint(0.677, 0.107, 0.785, 0.610),
            0.8: MmMbPoint(0.704, -0.079, 0.838, 0.585),
        },
    },
    # a/c = 0.4 (Table M.2 segment shown)
    0.4: {
        0.1: {
            0.0: MmMbPoint(0.951, 0.951, 0.662, 0.662),
            0.2: MmMbPoint(0.932, 0.698, 0.676, 0.632),
            0.4: MmMbPoint(1.016, 0.519, 0.768, 0.651),
            0.6: MmMbPoint(1.109, 0.316, 0.896, 0.674),
            0.8: MmMbPoint(1.211, 0.090, 1.060, 0.700),
        },
        0.25: {
            0.0: MmMbPoint(0.951, 0.951, 0.662, 0.662),
            0.2: MmMbPoint(0.919, 0.688, 0.669, 0.627),
            0.4: MmMbPoint(0.998, 0.506, 0.759, 0.644),
            0.6: MmMbPoint(1.110, 0.311, 0.889, 0.666),
            0.8: MmMbPoint(1.255, 0.103, 1.060, 0.694),
        },
    },
}

TABLE_M4_EXTERNAL: Dict[float, Dict[float, Dict[float, MmMbPoint]]] = {
    # a/c = 1.0 (Table M.4 segment shown)
    1.0: {
        0.1: {
            0.0: MmMbPoint(0.663, 0.663, 0.729, 0.729),
            0.2: MmMbPoint(0.653, 0.470, 0.736, 0.685),
            0.4: MmMbPoint(0.675, 0.301, 0.783, 0.666),
            0.6: MmMbPoint(0.695, 0.122, 0.846, 0.649),
            0.8: MmMbPoint(0.712, -0.068, 0.926, 0.634),
        },
        0.25: {
            0.0: MmMbPoint(0.663, 0.663, 0.729, 0.729),
            0.2: MmMbPoint(0.656, 0.473, 0.741, 0.689),
            0.4: MmMbPoint(0.683, 0.307, 0.793, 0.673),
            0.6: MmMbPoint(0.710, 0.131, 0.864, 0.659),
            0.8: MmMbPoint(0.736, -0.055, 0.954, 0.647),
        },
    },
    # a/c = 0.4 (Table M.4 segment shown)
    0.4: {
        0.1: {
            0.0: MmMbPoint(0.951, 0.951, 0.662, 0.662),
            0.2: MmMbPoint(0.953, 0.716, 0.685, 0.641),
            0.4: MmMbPoint(1.077, 0.561, 0.799, 0.673),
            0.6: MmMbPoint(1.213, 0.377, 0.970, 0.715),
            0.8: MmMbPoint(1.361, 0.167, 1.198, 0.769),
        },
        0.25: {
            0.0: MmMbPoint(0.951, 0.951, 0.662, 0.662),
            0.2: MmMbPoint(0.964, 0.726, 0.689, 0.644),
            0.4: MmMbPoint(1.110, 0.582, 0.806, 0.678),
            0.6: MmMbPoint(1.289, 0.417, 0.982, 0.721),
            0.8: MmMbPoint(1.502, 0.230, 1.217, 0.775),
        },
    },
}

def _interp_MmMb(
    a_over_B: float,
    a_over_c: float,
    B_over_ri: float,
    tables: Dict[float, Dict[float, Dict[float, MmMbPoint]]]
) -> MmMbPoint:
    """
    3D interpolation: (a/c) band -> (B/ri) band -> (a/B) points.

    Interpolation is explicitly permitted in Annex M for intermediate values.
    Reference:
    - Annex M.7.1: interpolation permitted within stated ranges. :contentReference[oaicite:24]{index=24}
    """
    # 1) bracket a/c
    ac0, ac1 = _bracket(a_over_c, tables.keys())
    # 2) for each a/c band, bracket B/ri
    def interp_at_ac(ac_val: float) -> MmMbPoint:
        band = tables[ac_val]
        br0, br1 = _bracket(B_over_ri, band.keys())

        def interp_at_br(br_val: float) -> MmMbPoint:
            # interpolate in a/B for each component
            row = band[br_val]  # a/B -> MmMbPoint

            # Make scalar tables for each component
            Mm_d = _interp_1d(a_over_B, {k: v.Mm_d for k, v in row.items()})
            Mb_d = _interp_1d(a_over_B, {k: v.Mb_d for k, v in row.items()})
            Mm_s = _interp_1d(a_over_B, {k: v.Mm_s for k, v in row.items()})
            Mb_s = _interp_1d(a_over_B, {k: v.Mb_s for k, v in row.items()})
            return MmMbPoint(Mm_d, Mb_d, Mm_s, Mb_s)

        p0 = interp_at_br(br0)
        p1 = interp_at_br(br1)

        if br0 == br1:
            return p0

        # linear interpolate between B/ri bands
        Mm_d = _lin_interp(B_over_ri, br0, br1, p0.Mm_d, p1.Mm_d)
        Mb_d = _lin_interp(B_over_ri, br0, br1, p0.Mb_d, p1.Mb_d)
        Mm_s = _lin_interp(B_over_ri, br0, br1, p0.Mm_s, p1.Mm_s)
        Mb_s = _lin_interp(B_over_ri, br0, br1, p0.Mb_s, p1.Mb_s)
        return MmMbPoint(Mm_d, Mb_d, Mm_s, Mb_s)

    p_ac0 = interp_at_ac(ac0)
    p_ac1 = interp_at_ac(ac1)

    if ac0 == ac1:
        return p_ac0

    # linear interpolate between a/c bands
    Mm_d = _lin_interp(a_over_c, ac0, ac1, p_ac0.Mm_d, p_ac1.Mm_d)
    Mb_d = _lin_interp(a_over_c, ac0, ac1, p_ac0.Mb_d, p_ac1.Mb_d)
    Mm_s = _lin_interp(a_over_c, ac0, ac1, p_ac0.Mm_s, p_ac1.Mm_s)
    Mb_s = _lin_interp(a_over_c, ac0, ac1, p_ac0.Mb_s, p_ac1.Mb_s)
    return MmMbPoint(Mm_d, Mb_d, Mm_s, Mb_s)


def KI_M7_axial_surface_flaw(
    flaw: Flaw,
    stress: StressState,
    point: str = "d",
    units: str = "MPa*sqrt(m)",
) -> Tuple[float, float]:
    """
    Compute (KI_p, KI_s) for axial surface flaws in cylinders using Annex M.7.2.2 / M.7.2.4.

    Implements Annex M equations:
      KI = (Yσ) * sqrt(pi*a)                         (Eq M.1)
      (Yσ)p = Mm*Pm + Mb*(Pb + (km-1)Pm) etc.        (Eq M.4 simplified here)
      (Yσ)s = Mm*Qm + Mb*Qb                          (Eq M.5)

    For these curved-shell tables:
      M = fw = 1, and the tabulated Mm and Mb already include bulging (Annex M.7.1).

    Practical simplification used here (common in BS7910 implementations):
      - We take ktm=ktb=Mkm=Mkb=km=1 (i.e., no local notch magnification).
        This is appropriate when stresses are already “structural” at the flaw location
        (Clause 6 stress classification), and notch effects are handled elsewhere.

    References:
    - BS 7910:2013+A1:2015, Annex M general equations M.1–M.6. :contentReference[oaicite:25]{index=25}
    - Axial internal surface flaw: M.7.2.2, Table M.2, Fig M.14. :contentReference[oaicite:26]{index=26}
    - Axial external surface flaw: M.7.2.4, Table M.4, Fig M.16. :contentReference[oaicite:27]{index=27}
    - Interpolation permitted in Annex M.7.1. :contentReference[oaicite:28]{index=28}

    Returns:
      (KI_p, KI_s)
    """
    if flaw.orientation != CrackOrientation.AXIAL:
        raise ValueError("KI_M7_axial_surface_flaw is for AXIAL flaws only (Annex M.7.2).")

    a = flaw.a_mm
    c = flaw.c_mm
    B = flaw.geom.B_mm
    B_over_ri = flaw.geom.B_over_ri()
    a_over_B = a / B
    a_over_c = a / c

    if flaw.location == CrackLocation.INTERNAL:
        tables = TABLE_M2_INTERNAL
    else:
        tables = TABLE_M4_EXTERNAL

    MmMb = _interp_MmMb(a_over_B=a_over_B, a_over_c=a_over_c, B_over_ri=B_over_ri, tables=tables)

    if point.lower() == "d":
        Mm, Mb = MmMb.Mm_d, MmMb.Mb_d
    elif point.lower() == "s":
        Mm, Mb = MmMb.Mm_s, MmMb.Mb_s
    else:
        raise ValueError("point must be 'd' (deepest) or 's' (surface) per Annex M tables.")

    # Annex M primary/secondary stress combination (Eq M.4–M.5).
    # With ktm=ktb=Mkm=Mkb=km=1 and M=fw=1:
    #   (Yσ)p = Mm*Pm + Mb*Pb
    #   (Yσ)s = Mm*Qm + Mb*Qb
    Ysig_p = Mm * stress.Pm_MPa + Mb * stress.Pb_MPa
    Ysig_s = Mm * stress.Qm_MPa + Mb * stress.Qb_MPa

    a_m = a / 1000.0
    KI_p = Ysig_p * math.sqrt(math.pi * a_m)
    KI_s = Ysig_s * math.sqrt(math.pi * a_m)
    return KI_p, KI_s
