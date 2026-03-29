from dataclasses import dataclass
from typing import Callable, Optional, Tuple

from bs7910.model.flaw import Flaw
from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture
from bs7910.fracture.fad_option1 import (
    DiscontinuousYielding,
    FADPoint,
    TensileProps,
    is_acceptable_option1,
)


@dataclass(frozen=True)
class Clause7Result:
    """
    Clause 7 fracture assessment result.

    References:
    - BS 7910:2013+A1:2015, 7.3.6 (Kr), Eq (38)–(39). :contentReference[oaicite:10]{index=10}
    - BS 7910:2013+A1:2015, 7.3.7 (Lr), Eq (40). :contentReference[oaicite:11]{index=11}
    - BS 7910:2013+A1:2015, 7.3.2–7.3.3 (Option 1 FAD and Lr,max), Eq (25)–(28). 
    """
    point: FADPoint
    acceptable: bool
    KI_total: float
    KI_p: float
    KI_s: float
    Kmat: float
    sigma_ref_MPa: float
    Lr_max: float


# Interface types
KIFunc = Callable[[Flaw, StressState, str], Tuple[float, float]]          # returns (KI_p, KI_s)
SigmaRefFunc = Callable[[Flaw, StressState, MaterialFracture], float]     # returns σref (Annex P)


def _compute_Kr_option1(
    KI_p: float,
    KI_s: float,
    Kmat: float,
    use_interaction: bool = False,
    V: Optional[float] = None,
    rho: Optional[float] = None,
) -> float:
    """
    Compute Kr according to Clause 7.3.6.

    Two primary forms:
      Kr = (KI_p + V*KI_s)/Kmat                                           (Eq 38)
      Kr = (KI_p + KI_s)/Kmat + ρ                                         (Eq 39)

    Interaction terms V and ρ are defined in Annex R.

    Implementation policy:
    - If KI_s is negative, set KI_s and ρ to zero (conservative) per Clause 7.3.6. :contentReference[oaicite:13]{index=13}
    - If use_interaction=False, default to the simple linear addition (Eq 39 with ρ=0).

    References:
    - BS 7910:2013+A1:2015, 7.3.6, Eq (38)–(39). :contentReference[oaicite:14]{index=14}
    - Annex R provides V and ρ (not implemented here yet). :contentReference[oaicite:15]{index=15}
    """
    if KI_s < 0.0:
        KI_s = 0.0
        rho = 0.0

    if not use_interaction:
        return (KI_p + KI_s) / Kmat

    # Interaction route
    if V is not None:
        return (KI_p + V * KI_s) / Kmat
    if rho is not None:
        return (KI_p + KI_s) / Kmat + rho

    # If user asked for interaction but didn't supply V or rho, fail fast
    raise ValueError("use_interaction=True requires V or rho (Annex R).")


def assess_fracture_clause7_option1(
    flaw: Flaw,
    stress: StressState,
    mat: MaterialFracture,
    KI_func: KIFunc,
    sigma_ref_func: SigmaRefFunc,
    disc: Optional[DiscontinuousYielding] = None,
    K_units: str = "MPa*sqrt(m)",
) -> Clause7Result:
    """
    Clause 7 Option 1 fracture assessment.

    Steps:
    1) Compute KI_p and KI_s (Annex M)                                   (7.3.6)
    2) Compute σref (Annex P) and Lr=σref/σY                             (7.3.7, Eq 40)
    3) Compute Kr from KI and Kmat                                      (7.3.6)
    4) Check (Kr,Lr) against Option 1 curve and Lr,max                  (7.3.2–7.3.3)

    References:
    - Clause 7.3.6: Kr via Eq (38)–(39). :contentReference[oaicite:16]{index=16}
    - Clause 7.3.7: Lr via Eq (40); σref from Annex P. 
    - Clause 7.3.2: Lr,max via Eq (25). :contentReference[oaicite:18]{index=18}
    - Clause 7.3.3: Option 1 curve via Eq (26)–(28) or Eq (29)–(32). 
    """
    # (1) KI from Annex M (normative, implemented per-geometry later)
    KI_p, KI_s = KI_func(flaw, stress, K_units)
    KI_total = KI_p + KI_s

    # (2) σref from Annex P (normative)
    sigma_ref = sigma_ref_func(flaw, stress, mat)

    # Eq (40): Lr = σref/σY
    Lr = sigma_ref / mat.sigma_y_MPa  # BS 7910 7.3.7, Eq (40) :contentReference[oaicite:20]{index=20}

    # (3) Kr per 7.3.6
    Kr = _compute_Kr_option1(KI_p=KI_p, KI_s=KI_s, Kmat=mat.Kmat)

    point = FADPoint(Kr=Kr, Lr=Lr)

    # (4) Option 1 acceptability
    props = TensileProps(E_MPa=mat.E_MPa, sigma_y_MPa=mat.sigma_y_MPa, sigma_u_MPa=mat.sigma_u_MPa)
    acceptable = is_acceptable_option1(point, props, disc)

    return Clause7Result(
        point=point,
        acceptable=acceptable,
        KI_total=KI_total,
        KI_p=KI_p,
        KI_s=KI_s,
        Kmat=mat.Kmat,
        sigma_ref_MPa=sigma_ref,
        Lr_max=(props.sigma_y_MPa + props.sigma_u_MPa) / (2.0 * props.sigma_y_MPa),
    )
