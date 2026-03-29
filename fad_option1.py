import math
from dataclasses import dataclass
from typing import Optional


@dataclass(frozen=True)
class TensileProps:
    """
    Tensile properties needed to construct Option 1 FAD.

    References:
    - BS 7910:2013+A1:2015, 7.3.2 (Lr,max uses mean tensile properties), Eq (25). :contentReference[oaicite:2]{index=2}
    - BS 7910:2013+A1:2015, 7.3.3 (Option 1 curve parameters μ and N). :contentReference[oaicite:3]{index=3}
    """
    E_MPa: float
    sigma_y_MPa: float
    sigma_u_MPa: float


@dataclass(frozen=True)
class DiscontinuousYielding:
    """
    Parameters required only if discontinuous yielding (Lüders plateau) is present.

    Option 1 discontinuous yielding curve uses λ (lambda) at Lr = 1.

    References:
    - BS 7910:2013+A1:2015, 7.3.3, Eq (29)–(33). 
    """
    lambda_val: float  # λ > 1 (Eq 33)


@dataclass(frozen=True)
class FADPoint:
    Kr: float
    Lr: float


def lr_max(props: TensileProps) -> float:
    """
    Lr,max cut-off to prevent plastic collapse.

    Lr,max = (σY + σu) / (2 σY)

    References:
    - BS 7910:2013+A1:2015, 7.3.2, Eq (25). :contentReference[oaicite:5]{index=5}
    """
    return (props.sigma_y_MPa + props.sigma_u_MPa) / (2.0 * props.sigma_y_MPa)


def _mu(props: TensileProps) -> float:
    """
    μ = min(0.001 * E/σY, 0.6)

    References:
    - BS 7910:2013+A1:2015, 7.3.3 (Option 1), definition beneath Eq (26)–(28). :contentReference[oaicite:6]{index=6}
    """
    return min(0.001 * props.E_MPa / props.sigma_y_MPa, 0.6)


def _N(props: TensileProps) -> float:
    """
    N = 0.3 * (1 - σY/σu)

    References:
    - BS 7910:2013+A1:2015, 7.3.3 (Option 1), definition beneath Eq (26)–(28). :contentReference[oaicite:7]{index=7}
    """
    return 0.3 * (1.0 - props.sigma_y_MPa / props.sigma_u_MPa)


def option1_fad_f(Lr: float, props: TensileProps, disc: Optional[DiscontinuousYielding] = None) -> float:
    """
    Option 1 failure assessment curve f(Lr) (a.k.a. allowable Kr for a given Lr).

    Continuous yielding (no yield discontinuity):
    - For Lr ≤ 1:
        f(Lr) = (1 + 0.5*Lr^2)^(-1/2) * [0.3 + 0.7*exp(-μ*Lr^6)]          (Eq 26)
      For 1 < Lr < Lr,max:
        f(Lr) = f(1) * Lr^((N-1)/(2N))                                    (Eq 27)
      For Lr ≥ Lr,max:
        f(Lr) = 0                                                        (Eq 28)

    Discontinuous yielding (Lüders plateau):
    - For Lr < 1:
        f(Lr) = (1 + 0.5*Lr^2)^(-1/2)                                     (Eq 29)
      For Lr = 1:
        f(1)  = (λ + 1/(2λ))^(-1/2)                                       (Eq 30)
      For 1 < Lr < Lr,max:
        f(Lr) = f(1) * Lr^((N-1)/(2N))                                    (Eq 31)
      For Lr ≥ Lr,max:
        f(Lr) = 0                                                        (Eq 32)

    References:
    - BS 7910:2013+A1:2015, 7.3.3 Option 1, Eq (26)–(28) and Eq (29)–(32). 
    """
    if Lr < 0:
        return 0.0

    Lrmax = lr_max(props)
    if Lr >= Lrmax:
        return 0.0

    N = _N(props)

    # helper exponent for the post-yield branch (Eq 27 / Eq 31)
    exp_post = (N - 1.0) / (2.0 * N) if N != 0 else 0.0

    if disc is None:
        # Continuous yielding: Eq (26) for Lr <= 1
        mu = _mu(props)
        if Lr <= 1.0:
            return (1.0 + 0.5 * (Lr ** 2.0)) ** (-0.5) * (0.3 + 0.7 * math.exp(-mu * (Lr ** 6.0)))
        # Eq (27) for 1 < Lr < Lr,max
        f1 = (1.0 + 0.5 * (1.0 ** 2.0)) ** (-0.5) * (0.3 + 0.7 * math.exp(-mu * (1.0 ** 6.0)))
        return f1 * (Lr ** exp_post)

    # Discontinuous yielding: Eq (29) for Lr < 1
    if Lr < 1.0:
        return (1.0 + 0.5 * (Lr ** 2.0)) ** (-0.5)

    # Eq (30) defines f(1) using λ
    lam = disc.lambda_val
    if lam <= 1.0:
        raise ValueError("Discontinuous yielding requires lambda_val > 1 (BS 7910 Eq 33).")
    f1 = (lam + 1.0 / (2.0 * lam)) ** (-0.5)

    # Eq (31) for 1 < Lr < Lr,max. For Lr==1 return f1.
    if abs(Lr - 1.0) < 1e-12:
        return f1
    return f1 * (Lr ** exp_post)


def is_acceptable_option1(point: FADPoint, props: TensileProps, disc: Optional[DiscontinuousYielding] = None) -> bool:
    """
    Acceptability check for Option 1.

    Condition:
      Kr <= f(Lr) and Lr < Lr,max

    References:
    - BS 7910:2013+A1:2015, 7.3.2–7.3.3, Eq (25)–(28) (and Eq (29)–(32) if discontinuous). 
    """
    Lrmax = lr_max(props)
    if point.Lr >= Lrmax:
        return False
    return point.Kr <= option1_fad_f(point.Lr, props, disc)
