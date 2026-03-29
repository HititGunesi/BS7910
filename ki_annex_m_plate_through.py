import math
from dataclasses import dataclass
from typing import Tuple

# References:
# - Annex M general: Eq (M.1)–(M.6) for KI / ΔKI and primary/secondary split. :contentReference[oaicite:1]{index=1}
# - Through-thickness flaws in plates: M.3.1 (Fig M.1), fw = [sec(πa/W)]^0.5, M=Mm=Mb=1. :contentReference[oaicite:2]{index=2}
# - Edge flaws in plates: M.3.2 (Fig M.2), Mm=Mb polynomial Eq (M.8), M=1, fw=1, valid for a/W ≤ 0.6. :contentReference[oaicite:3]{index=3}


@dataclass(frozen=True)
class ThroughThicknessCentreCrack:
    """
    Through-thickness centre crack in a plate.

    Geometry definition: Figure M.1. :contentReference[oaicite:4]{index=4}

    Parameters:
      a : crack half-length (as used in fw = [sec(πa/W)]^0.5)
      W : half-width (consistent with the fw form in M.3.1)
      B : plate thickness (used only if you later add net-section checks)

    Note:
      Annex M.3.1 provides KI via Eq (M.1)–(M.6) with:
        M = Mm = Mb = 1
        fw = [sec(πa/W)]^0.5
    """
    a: float
    W: float
    B: float

    def validate(self) -> None:
        if self.a <= 0 or self.W <= 0 or self.B <= 0:
            raise ValueError("a, W, B must be positive.")
        if self.a >= self.W:
            raise ValueError("Require a < W for M.3.1 centre-crack width correction (sec term).")


@dataclass(frozen=True)
class ThroughThicknessEdgeCrack:
    """
    Through-thickness single-edge crack in a plate.

    Geometry definition: Figure M.2. :contentReference[oaicite:5]{index=5}

    Parameters:
      a : crack depth/length from the edge (as used in a/W)
      W : plate width (as used in a/W)
      B : plate thickness

    Annex M.3.2 provides:
      M = 1, fw = 1,
      Mm = Mb = polynomial in (a/W) given by Eq (M.8), valid for a/W ≤ 0.6.
    """
    a: float
    W: float
    B: float

    def validate(self) -> None:
        if self.a <= 0 or self.W <= 0 or self.B <= 0:
            raise ValueError("a, W, B must be positive.")
        if (self.a / self.W) > 0.6:
            raise ValueError("Annex M.3.2 validity: requires a/W ≤ 0.6 (Eq M.8).")


def _sec(x: float) -> float:
    return 1.0 / math.cos(x)


# -----------------------------
# M.3.1 Centre crack (through-thickness)
# -----------------------------
def fw_M31_centre(a: float, W: float) -> float:
    """
    Finite-width correction fw for M.3.1.

      fw = [ sec(πa/W) ]^0.5

    References:
    - Annex M.3.1 (through-thickness flaw in plate), Fig M.1. :contentReference[oaicite:6]{index=6}
    """
    return math.sqrt(_sec(math.pi * a / W))


def KI_M31_centre_fracture(
    geom: ThroughThicknessCentreCrack,
    *,
    Pm: float = 0.0,
    Pb: float = 0.0,
    Qm: float = 0.0,
    Qb: float = 0.0,
    # correction factors (default 1.0 unless you explicitly model them):
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> Tuple[float, float, float]:
    """
    Returns (KI_total, KI_p, KI_s) for M.3.1 centre crack (fracture form).

    Annex M.3.1 defines:
      M = Mm = Mb = 1
      fw = [sec(πa/W)]^0.5
    and uses Eq (M.1)–(M.6). 

    With Mm=Mb=1:
      (Yσ)p = fw * ktm*Mkm*Pm + ktb*Mkb*(Pb + (km-1)Pm)          (from Eq M.4)
      (Yσ)s = Qm + Qb                                           (from Eq M.5)
      KI_p  = (Yσ)p * sqrt(pi*a)                                (from Eq M.1, M.3)
      KI_s  = (Yσ)s * sqrt(pi*a)

    Notes:
    - a is the half-length used in fw; KI uses sqrt(pi*a) with the same a.
    - Units: if a is in mm, KI is MPa*sqrt(mm).
    """
    geom.validate()

    a = geom.a
    fw = fw_M31_centre(a, geom.W)

    # Primary (Eq M.4) with M=Mm=Mb=1 :contentReference[oaicite:8]{index=8}
    Ysig_p = fw * ktm * Mkm * Pm + ktb * Mkb * (Pb + (km - 1.0) * Pm)

    # Secondary (Eq M.5) with Mm=Mb=1 :contentReference[oaicite:9]{index=9}
    Ysig_s = Qm + Qb

    root = math.sqrt(math.pi * a)
    KI_p = Ysig_p * root
    KI_s = Ysig_s * root
    return (KI_p + KI_s), KI_p, KI_s


def dKI_M31_centre_fatigue(
    geom: ThroughThicknessCentreCrack,
    *,
    d_sigma_m: float = 0.0,
    d_sigma_b: float = 0.0,
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> float:
    """
    ΔKI for fatigue for M.3.1 centre crack.

    Uses Eq (M.2) and Eq (M.6) with M=Mm=Mb=1 and fw as defined in M.3.1. 
    """
    geom.validate()
    fw = fw_M31_centre(geom.a, geom.W)

    # Eq (M.6) with M=Mm=Mb=1 :contentReference[oaicite:11]{index=11}
    Yd = fw * ktm * Mkm * d_sigma_m + ktb * Mkb * (d_sigma_b + (km - 1.0) * d_sigma_m)
    return Yd * math.sqrt(math.pi * geom.a)


# -----------------------------
# M.3.2 Edge crack (through-thickness)
# -----------------------------
def MmMb_M32_edge(a_over_W: float) -> float:
    """
    Mm = Mb polynomial for M.3.2 single edge crack, Eq (M.8), valid for a/W ≤ 0.6.

      Mm = Mb = 1.12 − 0.23(a/W) + 10.6(a/W)^2 − 21.7(a/W)^3 + 30.4(a/W)^4

    References:
    - Annex M.3.2, Eq (M.8). :contentReference[oaicite:12]{index=12}
    """
    x = a_over_W
    return 1.12 - 0.23 * x + 10.6 * x**2 - 21.7 * x**3 + 30.4 * x**4


def KI_M32_edge_fracture(
    geom: ThroughThicknessEdgeCrack,
    *,
    Pm: float = 0.0,
    Pb: float = 0.0,
    Qm: float = 0.0,
    Qb: float = 0.0,
    # correction factors:
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> Tuple[float, float, float]:
    """
    Returns (KI_total, KI_p, KI_s) for M.3.2 edge crack (fracture form).

    Annex M.3.2 defines:
      M = 1, fw = 1
      Mm = Mb given by Eq (M.8) for a/W ≤ 0.6
    and uses Eq (M.1)–(M.6). 

    With fw=1 and Mm=Mb:
      (Yσ)p = ktm*Mkm*Mm*Pm + ktb*Mkb*Mb*(Pb + (km-1)Pm)         (Eq M.4)
      (Yσ)s = Mm*Qm + Mb*Qb                                      (Eq M.5)
      KI_p  = (Yσ)p * sqrt(pi*a)                                 (Eq M.1/M.3)
      KI_s  = (Yσ)s * sqrt(pi*a)
    """
    geom.validate()

    a = geom.a
    x = a / geom.W
    Mm = Mb = MmMb_M32_edge(x)

    # Eq (M.4) with M=1, fw=1 :contentReference[oaicite:14]{index=14}
    Ysig_p = ktm * Mkm * Mm * Pm + ktb * Mkb * Mb * (Pb + (km - 1.0) * Pm)

    # Eq (M.5) :contentReference[oaicite:15]{index=15}
    Ysig_s = Mm * Qm + Mb * Qb

    root = math.sqrt(math.pi * a)
    KI_p = Ysig_p * root
    KI_s = Ysig_s * root
    return (KI_p + KI_s), KI_p, KI_s


def dKI_M32_edge_fatigue(
    geom: ThroughThicknessEdgeCrack,
    *,
    d_sigma_m: float = 0.0,
    d_sigma_b: float = 0.0,
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> float:
    """
    ΔKI for fatigue for M.3.2 edge crack.

    Uses Eq (M.2) and Eq (M.6) with M=1, fw=1 and Mm=Mb from Eq (M.8). 
    """
    geom.validate()
    x = geom.a / geom.W
    Mm = Mb = MmMb_M32_edge(x)

    # Eq (M.6) with M=1, fw=1 :contentReference[oaicite:17]{index=17}
    Yd = ktm * Mkm * Mm * d_sigma_m + ktb * Mkb * Mb * (d_sigma_b + (km - 1.0) * d_sigma_m)
    return Yd * math.sqrt(math.pi * geom.a)


# -----------------------------
# “Extended / infinite” limits
# -----------------------------
def KI_centre_infinite_plate(
    *,
    a: float,
    Pm: float = 0.0,
    Pb: float = 0.0,
    Qm: float = 0.0,
    Qb: float = 0.0
) -> float:
    """
    Engineering infinite-plate limit for centre crack:
      W → ∞ => fw → 1 (since sec(πa/W) → 1)

    With M=Mm=Mb=1:
      KI = (Pm + Pb + Qm + Qb) * sqrt(pi*a)   (if you keep kt, km etc. = 1)

    This is simply the M.3.1 form with fw=1.
    References:
    - M.3.1 fw definition implies fw→1 as a/W→0. :contentReference[oaicite:18]{index=18}
    """
    return (Pm + Pb + Qm + Qb) * math.sqrt(math.pi * a)


def KI_edge_infinite_plate_approx(
    *,
    a: float,
    sigma: float
) -> float:
    """
    Engineering approximation for single-edge crack in an infinite plate under remote tension:
      KI ≈ 1.12 * σ * sqrt(pi*a)

    This is the a/W→0 limit of Eq (M.8), where Mm=Mb→1.12. :contentReference[oaicite:19]{index=19}
    """
    return 1.12 * sigma * math.sqrt(math.pi * a)
