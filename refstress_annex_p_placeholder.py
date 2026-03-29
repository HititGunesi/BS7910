from bs7910.model.flaw import Flaw
from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

def sigma_ref_placeholder(flaw: Flaw, stress: StressState, mat: MaterialFracture) -> float:
    """
    Placeholder reference stress σref.

    Normative target:
    - BS 7910:2013+A1:2015, Clause 7.3.7 Eq (40) defines Lr=σref/σY, and Annex P
      provides σref/limit-load compendia. 

    For now, use primary membrane + bending as a crude σref.
    Replace with an Annex P solution family for your selected geometry.
    """
    return abs(stress.Pm_MPa) + abs(stress.Pb_MPa)
