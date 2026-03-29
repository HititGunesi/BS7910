from dataclasses import dataclass

@dataclass(frozen=True)
class StressState:
    """
    Stress components for fracture assessment.

    Typical decomposition:
      - Primary: Pm (membrane), Pb (bending)
      - Secondary: Qm (membrane), Qb (bending) e.g. thermal/residual

    References:
    - BS 7910:2013+A1:2015, Clause 6 (Information required for assessment) and
      Clause 7 (stress treatment within fracture assessment). :contentReference[oaicite:8]{index=8}
    """
    Pm_MPa: float
    Pb_MPa: float = 0.0
    Qm_MPa: float = 0.0
    Qb_MPa: float = 0.0
