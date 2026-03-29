import json
import os
from pathlib import Path

import pytest

from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

from bs7910.fracture.case3_plate_through_driver import (
    Case3Input,
    ThroughPlateCase,
    assess_case3_plate_through_option1,
)
from bs7910.fracture.ki_annex_m_plate_through_dispatch import PlateThroughGeom


GOLDEN_PATH = Path(__file__).resolve().parent / "golden" / "case3_option1_goldens.json"


def _load_goldens():
    with open(GOLDEN_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def _maybe_update_goldens(data):
    if os.getenv("UPDATE_GOLDEN", "").strip() == "1":
        GOLDEN_PATH.parent.mkdir(parents=True, exist_ok=True)
        with open(GOLDEN_PATH, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2, sort_keys=True)
        pytest.skip("Golden file updated (UPDATE_GOLDEN=1). Re-run tests without UPDATE_GOLDEN.")


def _assert_close(a, b, rel=1e-12, abs_=1e-12):
    # Robust float compare for deterministic math
    if a == b:
        return
    diff = abs(a - b)
    tol = max(abs_, rel * max(abs(a), abs(b)))
    assert diff <= tol, f"{a} != {b} (diff={diff}, tol={tol})"


@pytest.mark.parametrize("case_key", ["centre_finite", "edge_finite", "centre_infinite"])
def test_case3_option1_golden(case_key):
    gold = _load_goldens()

    meta = gold["meta"]
    mat_meta = meta["material"]
    stress_meta = meta["stress"]

    stress = StressState(
        Pm_MPa=stress_meta["Pm_MPa"],
        Pb_MPa=stress_meta["Pb_MPa"],
        Qm_MPa=stress_meta["Qm_MPa"],
        Qb_MPa=stress_meta["Qb_MPa"],
    )

    mat = MaterialFracture(
        name="GoldenMaterial",
        E_MPa=mat_meta["E_MPa"],
        sigma_y_MPa=mat_meta["sigma_y_MPa"],
        sigma_u_MPa=mat_meta["sigma_u_MPa"],
        Kmat=mat_meta["Kmat"],
        K_units=meta["units"]["K"],
    )

    case = gold["cases"][case_key]
    geom = case["geom"]
    expected = case["expected"]

    tp_case = ThroughPlateCase(case["case"])

    plate_geom = PlateThroughGeom(
        a_mm=geom["a_mm"],
        W_mm=geom["W_mm"],
        B_mm=geom["B_mm"],
    )

    inp = Case3Input(case=tp_case, geom=plate_geom)
    res = assess_case3_plate_through_option1(inp, stress, mat)

    # Current results to record/compare
    current = {
        "Kr": float(res.point.Kr),
        "Lr": float(res.point.Lr),
        "acceptable": bool(res.acceptable),
        "sigma_ref_MPa": float(res.sigma_ref_MPa),
        "KI_total": float(res.KI_total),
    }

    # If you explicitly request an update, rewrite file and exit
    gold_updated = dict(gold)
    gold_updated["cases"] = dict(gold["cases"])
    gold_updated["cases"][case_key] = dict(case)
    gold_updated["cases"][case_key]["expected"] = current
    _maybe_update_goldens(gold_updated)

    # Golden comparisons
    _assert_close(current["Kr"], expected["Kr"], rel=1e-12, abs_=1e-12)
    _assert_close(current["Lr"], expected["Lr"], rel=1e-12, abs_=1e-12)
    _assert_close(current["sigma_ref_MPa"], expected["sigma_ref_MPa"], rel=1e-12, abs_=1e-12)
    _assert_close(current["KI_total"], expected["KI_total"], rel=1e-12, abs_=1e-12)
    assert current["acceptable"] == expected["acceptable"]
