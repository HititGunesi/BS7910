from dataclasses import dataclass
from typing import Optional

@dataclass(frozen=True)
class MaterialFracture:
    """
    Fracture assessment material definition.

    Required for Option 1:
    - E (elastic modulus) to compute μ
    - σY (yield strength) and σu (UTS) to compute N and Lr,max
    - Kmat (fracture toughness)

    References:
    - BS 7910:2013+A1:2015, 7.3.2 (Lr,max uses σY and σu), Eq (25). :contentReference[oaicite:21]{index=21}
    - BS 7910:2013+A1:2015, 7.3.3 (Option 1 curve μ and N). :contentReference[oaicite:22]{index=22}
    """
    name: str
    E_MPa: float
    sigma_y_MPa: float
    sigma_u_MPa: float
    Kmat: float
    K_units: str = "MPa*sqrt(m)"
    notes: Optional[str] = None
