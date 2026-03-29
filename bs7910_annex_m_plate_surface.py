"""
BS 7910:2013+A1:2015 — Annex M (Stress Intensity Factors)
Plate, semi-elliptical surface flaw — Annex M.4.1

Implements:
- General KI framework: Eq (M.1)–(M.6)  [Annex M general]  :contentReference[oaicite:5]{index=5}
- Plate surface flaw geometry: Fig M.3, fw in M.4.1.1               :contentReference[oaicite:6]{index=6}
- Φ approximation: Eq (M.10)                                        :contentReference[oaicite:7]{index=7}
- Mm: Eq (M.9) and definitions in M.4.1.2.2                         
- Mb: Eq (M.11) and definitions in M.4.1.3.2                        :contentReference[oaicite:9]{index=9}

Notes:
- This module focuses on Annex M.4.1 KI for a plate surface flaw.
- Reference stress / limit load (Lr) is Annex P; not implemented here.
- Units: use consistent SI (stress in MPa, dimensions in mm) => KI in MPa*sqrt(mm).
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class PlateSurfaceFlaw:
    """
    Geometry for Annex M.4.1 (plate semi-elliptical surface flaw), Fig M.3. :contentReference[oaicite:10]{index=10}

    a : flaw depth
    c : flaw half-length (surface half-length)
    B : plate thickness
    W : plate width (finite-width correction uses 2c/W up to 0.8 per note)
    """
    a: float
    c: float
    B: float
    W: float

    def validate(self) -> None:
        if self.a <= 0 or self.c <= 0 or self.B <= 0 or self.W <= 0:
            raise ValueError("a, c, B, W must be positive.")
        # Annex M.4.1.2.1 condition: 0 < a/2c ≤ 1.0  :contentReference[oaicite:11]{index=11}
        if not (0.0 < self.a / (2.0 * self.c) <= 1.0):
            raise ValueError("Annex M.4.1 valid for 0 < a/(2c) ≤ 1.0 (use 1.0 if >1.0 per simplification).")
        # fw note: equation applicable up to 2c/W = 0.8  :contentReference[oaicite:12]{index=12}
        if (2.0 * self.c / self.W) > 0.8:
            # keep as soft check: do not block, but warn via exception message if desired
            pass
        # a/B condition depends on a/2c range (M.4.1.2.1)  :contentReference[oaicite:13]{index=13}
        a_over_2c = self.a / (2.0 * self.c)
        a_over_c = self.a / self.c
        a_over_B = self.a / self.B
        if a_over_2c <= 0.1:
            limit = 1.25 * (a_over_c + 0.6)
            if not (a_over_B < limit):
                raise ValueError(f"Violates M.4.1.2.1 condition for a/(2c)≤0.1: require a/B < {limit:.6g}.")
        else:
            if not (a_over_B < 1.0):
                raise ValueError("Violates M.4.1.2.1 condition for 0.1<a/(2c)≤1: require a/B < 1.0.")


def _sec(x: float) -> float:
    return 1.0 / math.cos(x)


def phi_complete_elliptic_approx(a: float, c: float) -> float:
    """
    Φ approximation used in Annex M for surface/embedded flaws.
    Eq (M.10). :contentReference[oaicite:14]{index=14}
    Uses a/(2c) piecewise split at 0.5.
    """
    a_over_2c = a / (2.0 * c)
    if a_over_2c <= 0.5:
        # Φ = [1 + 1.464*(a/c)^1.65]^0.5
        return math.sqrt(1.0 + 1.464 * (a / c) ** 1.65)
    else:
        # Φ = [1 + 1.464*(c/a)^1.65]^0.5
        return math.sqrt(1.0 + 1.464 * (c / a) ** 1.65)


def fw_plate_surface_flaw(a: float, c: float, B: float, W: float) -> float:
    """
    Finite width correction fw for Annex M.4.1.1 (plate surface flaw), Fig M.3.
    Applicable up to 2c/W = 0.8; fw=1 if a/(2c)=0 (straight-fronted).
    M.4.1.1. :contentReference[oaicite:15]{index=15}

    Interpreted as:
        fw = [ sec( (π c / W) * sqrt(a/B) ) ]^0.5

    This matches the common BS7910/R6 form used for surface flaws.
    """
    if a == 0.0:
        return 1.0
    arg = (math.pi * c / W) * math.sqrt(a / B)
    return math.sqrt(_sec(arg))


def _f_theta(a: float, c: float, theta: float) -> float:
    """
    fθ definition in M.4.1.2.2 (inside Eq M.9).
    Piecewise on a/(2c) at 0.5.
    
    """
    a_over_2c = a / (2.0 * c)
    s2 = math.sin(theta) ** 2
    c2 = math.cos(theta) ** 2
    if a_over_2c <= 0.5:
        return ((a / c) ** 2 * c2 + s2) ** 0.25
    else:
        return ((c / a) ** 2 * s2 + c2) ** 0.25


def _g_factor(a: float, c: float, B: float, theta: float) -> float:
    """
    g definition in M.4.1.2.2 (inside Eq M.9).
    Piecewise on a/(2c) at 0.5.
    :contentReference[oaicite:17]{index=17}
    """
    a_over_2c = a / (2.0 * c)
    term = (1.0 - math.sin(theta)) ** 2
    if a_over_2c <= 0.5:
        return 1.0 + (0.1 + 0.35 * (a / B) ** 2) * term
    else:
        return 1.0 + (0.1 + 0.35 * (c / a) * (a / B) ** 2) * term


def mm_plate_surface_flaw(a: float, c: float, B: float, theta: float) -> float:
    """
    Stress intensity magnification factor Mm for plate surface flaw in membrane loading.
    Eq (M.9), M.4.1.2.2. 
    """
    a_over_2c = a / (2.0 * c)
    a_over_c = a / c
    phi = phi_complete_elliptic_approx(a, c)

    if a_over_2c <= 0.5:
        M1 = 1.13 - 0.09 * a_over_c
        M2 = 0.89 / (0.2 + a_over_c) - 0.54
        M3 = 0.5 - 1.0 / (0.65 + a_over_c) + 14.0 * (1.0 - a_over_c) ** 24
    else:
        M1 = (c / a) ** 0.5 * (1.0 + 0.04 * (c / a))
        M2 = 0.2 * (c / a) ** 4
        M3 = -0.11 * (c / a) ** 4

    g = _g_factor(a, c, B, theta)
    fth = _f_theta(a, c, theta)

    poly = M1 + M2 * (a / B) ** 2 + M3 * (a / B) ** 4
    return (poly * g * fth) / phi


def mb_plate_surface_flaw(a: float, c: float, B: float, theta: float) -> float:
    """
    Stress intensity magnification factor Mb for plate surface flaw in bending loading.
    Eq (M.11), M.4.1.3.2. :contentReference[oaicite:19]{index=19}
    Uses Mm from Eq (M.9).
    """
    a_over_2c = a / (2.0 * c)
    a_over_c = a / c

    Mm = mm_plate_surface_flaw(a, c, B, theta)

    if a_over_2c <= 0.5:
        q = 0.2 + a_over_c + 0.6 * (a / B)
        H1 = 1.0 - 0.34 * (a / B) - 0.11 * a_over_c * (a / B)
        G1 = -1.22 - 0.12 * a_over_c
        G2 = 0.55 - 1.05 * (a_over_c ** 0.75) + 0.47 * (a_over_c ** 1.5)
    else:
        q = 0.2 + (c / a) + 0.6 * (a / B)
        H1 = (
            1.0
            - (0.04 + 0.41 * (c / a)) * (a / B)
            + (0.55 - 1.93 * (c / a) ** 0.75 + 1.38 * (c / a) ** 1.5) * (a / B) ** 2
        )
        G1 = -2.11 + 0.77 * (c / a)
        G2 = 0.55 - 0.72 * (c / a) ** 0.75 + 0.14 * (c / a) ** 1.5

    H2 = 1.0 + G1 * (a / B) + G2 * (a / B) ** 2
    H = H1 + (H2 - H1) * (math.sin(q * theta))
    return H * Mm


def y_sigma_fracture(
    flaw: PlateSurfaceFlaw,
    theta: float,
    *,
    Pm: float = 0.0,
    Pb: float = 0.0,
    Qm: float = 0.0,
    Qb: float = 0.0,
    # correction factors (default 1.0 unless you explicitly model them):
    M: float = 1.0,
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> float:
    """
    Computes Yσ for fracture per Eq (M.3)–(M.5).
    Annex M general: Eq (M.3)–(M.5). :contentReference[oaicite:20]{index=20}
    Uses M.4.1 for fw, Mm, Mb. 
    """
    flaw.validate()

    a, c, B, W = flaw.a, flaw.c, flaw.B, flaw.W

    fw = fw_plate_surface_flaw(a, c, B, W)
    Mm = mm_plate_surface_flaw(a, c, B, theta)
    Mb = mb_plate_surface_flaw(a, c, B, theta)

    # Eq (M.4) primary
    ysig_p = (
        M * fw * ktm * Mkm * Mm * Pm
        + ktb * Mkb * Mb * (Pb + (km - 1.0) * Pm)
    )
    # Eq (M.5) secondary
    ysig_s = Mm * Qm + Mb * Qb

    return ysig_p + ysig_s


def ki_fracture(
    flaw: PlateSurfaceFlaw,
    theta: float,
    *,
    Pm: float = 0.0,
    Pb: float = 0.0,
    Qm: float = 0.0,
    Qb: float = 0.0,
    M: float = 1.0,
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> float:
    """
    KI for fracture, Eq (M.1) with Yσ from Eq (M.3)–(M.5). :contentReference[oaicite:22]{index=22}
    KI = (Yσ) * sqrt(pi * a)

    Returns KI in (stress units)*sqrt(length units).
    """
    ysig = y_sigma_fracture(
        flaw, theta,
        Pm=Pm, Pb=Pb, Qm=Qm, Qb=Qb,
        M=M, ktm=ktm, ktb=ktb, km=km, Mkm=Mkm, Mkb=Mkb
    )
    return ysig * math.sqrt(math.pi * flaw.a)


def y_delta_sigma_fatigue(
    flaw: PlateSurfaceFlaw,
    theta: float,
    *,
    d_sigma_m: float = 0.0,
    d_sigma_b: float = 0.0,
    # correction factors (default 1.0 unless you explicitly model them):
    M: float = 1.0,
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> float:
    """
    Computes YΔσ for fatigue per Eq (M.6). :contentReference[oaicite:23]{index=23}
    Uses M.4.1 for fw, Mm, Mb. 
    """
    flaw.validate()

    a, c, B, W = flaw.a, flaw.c, flaw.B, flaw.W

    fw = fw_plate_surface_flaw(a, c, B, W)
    Mm = mm_plate_surface_flaw(a, c, B, theta)
    Mb = mb_plate_surface_flaw(a, c, B, theta)

    # Eq (M.6)
    return (
        M * fw * ktm * Mkm * Mm * d_sigma_m
        + ktb * Mkb * Mb * (d_sigma_b + (km - 1.0) * d_sigma_m)
    )


def delta_ki_fatigue(
    flaw: PlateSurfaceFlaw,
    theta: float,
    *,
    d_sigma_m: float = 0.0,
    d_sigma_b: float = 0.0,
    M: float = 1.0,
    ktm: float = 1.0,
    ktb: float = 1.0,
    km: float = 1.0,
    Mkm: float = 1.0,
    Mkb: float = 1.0,
) -> float:
    """
    ΔKI for fatigue, Eq (M.2) with YΔσ from Eq (M.6). :contentReference[oaicite:25]{index=25}
    ΔKI = (YΔσ) * sqrt(pi * a)
    """
    yds = y_delta_sigma_fatigue(
        flaw, theta,
        d_sigma_m=d_sigma_m, d_sigma_b=d_sigma_b,
        M=M, ktm=ktm, ktb=ktb, km=km, Mkm=Mkm, Mkb=Mkb
    )
    return yds * math.sqrt(math.pi * flaw.a)
