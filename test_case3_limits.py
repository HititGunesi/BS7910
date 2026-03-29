import math
import pytest

from bs7910.fracture.ki_annex_m_plate_through import (
    fw_M31_centre,
    MmMb_M32_edge,
)

from bs7910.fracture.refstress_annex_p_plate_through import (
    sigma_ref_P3_centre,
    sigma_ref_P4_edge,
    sigma_ref_P_infinite_plate,
)


@pytest.mark.parametrize("ratio", [1e-6, 1e-5, 1e-4, 1e-3])
def test_fw_M31_centre_tends_to_1_as_a_over_W_to_0(ratio):
    """
    Check: fw -> 1 as a/W -> 0 for centre crack.
    Annex M.3.1: fw = [sec(pi*a/W)]^0.5. :contentReference[oaicite:3]{index=3}
    """
    W = 1000.0
    a = ratio * W
    fw = fw_M31_centre(a, W)

    # For very small ratios, fw should be extremely close to 1.
    # Expected deviation ~ O((a/W)^2). We use a modest tolerance.
    assert fw >= 1.0
    assert abs(fw - 1.0) < 1e-8 if ratio <= 1e-5 else abs(fw - 1.0) < 1e-6


def test_fw_M31_centre_monotonic_increasing_small_range():
    """
    Regression guard: fw should increase with a/W (at least over a modest range).
    This follows from sec(pi*a/W) increasing on (0, pi/2).

    Not a normative BS 7910 requirement, but useful to detect accidental sign/unit bugs.
    """
    W = 1000.0
    ratios = [0.0, 0.01, 0.05, 0.10, 0.20]
    fws = [fw_M31_centre(r * W if r > 0 else 1e-12, W) for r in ratios]  # avoid a=0 singular guard
    # Ensure strictly increasing for these points
    assert all(fws[i] < fws[i + 1] for i in range(len(fws) - 1))


@pytest.mark.parametrize("ratio", [0.0, 1e-6, 1e-5, 1e-4, 1e-3])
def test_M32_edge_polynomial_tends_to_112_as_a_over_W_to_0(ratio):
    """
    Check: Mm=Mb polynomial -> 1.12 as a/W -> 0.
    Annex M.3.2 Eq (M.8). :contentReference[oaicite:4]{index=4}
    """
    Mm = MmMb_M32_edge(ratio)
    assert abs(Mm - 1.12) < 1e-12 if ratio == 0.0 else abs(Mm - 1.12) < 1e-6


@pytest.mark.parametrize("ratio", [1e-6, 1e-5, 1e-4, 1e-3])
def test_sigma_ref_P3_converges_to_infinite_limit_as_2a_over_W_to_0(ratio):
    """
    Eq (P.3): σref = [Pb + sqrt(Pb^2 + 9Pm^2)] / [3(1 - 2a/W)]
    As 2a/W -> 0 => denominator -> 3, so σref -> σref,∞.

    References:
    - Annex P P.5.1 Eq (P.3). :contentReference[oaicite:5]{index=5}
    """
    Pm = 120.0
    Pb = 40.0

    W = 1.0e6  # large to drive ratio small
    a = 0.5 * ratio * W  # ratio = 2a/W => a = ratio*W/2

    finite = sigma_ref_P3_centre(Pm, Pb, a_mm=a, W_mm=W)
    infinite = sigma_ref_P_infinite_plate(Pm, Pb)

    # Relative difference should shrink with ratio
    rel_err = abs(finite - infinite) / (abs(infinite) + 1e-12)
    assert rel_err < (10 * ratio)  # loose but scaling-based guard


@pytest.mark.parametrize("ratio", [1e-6, 1e-5, 1e-4, 1e-3])
def test_sigma_ref_P4_converges_to_infinite_limit_as_a_over_W_to_0(ratio):
    """
    Eq (P.4): σref = [Pb + sqrt(Pb^2 + 9Pm^2)] / [3(1 - a/W)]
    As a/W -> 0 => denominator -> 3, so σref -> σref,∞.

    References:
    - Annex P P.5.2 Eq (P.4). :contentReference[oaicite:6]{index=6}
    """
    Pm = 120.0
    Pb = 40.0

    W = 1.0e6
    a = ratio * W

    finite = sigma_ref_P4_edge(Pm, Pb, a_mm=a, W_mm=W)
    infinite = sigma_ref_P_infinite_plate(Pm, Pb)

    rel_err = abs(finite - infinite) / (abs(infinite) + 1e-12)
    assert rel_err < (10 * ratio)


def test_sigma_ref_infinite_plate_matches_closed_form():
    """
    Sanity check: σref,∞ = [Pb + sqrt(Pb^2 + 9Pm^2)] / 3.
    """
    Pm = 120.0
    Pb = 40.0
    expected = (Pb + math.sqrt(Pb**2 + 9.0 * Pm**2)) / 3.0
    assert abs(sigma_ref_P_infinite_plate(Pm, Pb) - expected) < 1e-12
