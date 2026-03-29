from dataclasses import dataclass

@dataclass(frozen=True)
class CylinderGeometry:
    """
    Cylinder / pipe geometry for Annex M and Annex P solutions.

    Definitions follow Annex M figures (e.g., Figure M.14 and M.16 for axial surface flaws).
    References:
    - BS 7910:2013+A1:2015, Annex M, Figures M.14 and M.16. 
    """
    ri_mm: float   # inner radius
    B_mm: float    # wall thickness
    W_mm: float    # characteristic width (used in the Annex M/P definitions; for a pipe this is often the
                   # developed circumference segment used in the solution validity, see 2c/W ≤ 0.15 etc.)

    @property
    def ro_mm(self) -> float:
        return self.ri_mm + self.B_mm

    @property
    def rm_mm(self) -> float:
        return self.ri_mm + 0.5 * self.B_mm

    def B_over_ri(self) -> float:
        return self.B_mm / self.ri_mm
