import json
import os
from pathlib import Path

import pytest

from bs7910.model.geometry import CylinderGeometry
from bs7910.model.flaw import Flaw, CrackLocation, CrackOrientation
from bs7910.model.loading import StressState
from bs7910.model.material import MaterialFracture

from bs7910.fracture.clause7_driver import assess_fracture_clause7_option1
from bs7910.fracture.ki_dispatch import KI_BS7910_surface_flaw
from bs7910.fracture.refstress_annex_p_axial import sigma_ref_P18_axial_surface_flaw
from bs7910.fracture.refstress_annex_p_circ import sigma_ref_P23_circ_surface_flaw

GOLDEN_PATH = Path(__file__).resolve().parent / "golden" / "cylinder_option1_goldens.json"


def _load_or_init():
    if not GOLDEN_PATH.exists():
        GOLDEN_PATH.parent.mkdir(parents=True, exist_ok=True)
        data = {
            "meta": {
                "units": {"stress": "MPa", "length": "mm", "K": "MPa*sqrt(mm)"},
                "material": {"E_MPa": 210000.0, "sigma_y_MPa": 450.0, "sigma_u_MPa": 550.0, "Kmat": 120.0},
                "stress": {"Pm_MPa": 120.0, "Pb_MPa": 40.0, "Qm_MPa": 0.0, "Qb_MPa": 0.0},
            },
            "cases": {},
        }
        with open(GOLDEN_PATH, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2, sort_keys=True)
    with open(GOLDEN_PATH, "r", encoding="utf-8") as f:
        return json.load(f)


def _save(data):
    GOLDEN_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(GOLDEN_PATH, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, sort_keys=True)


def _assert_close(a, b, rel=1e-10, abs_=1e-10):
    if a == b:
        return
    diff = abs(a - b)
    tol = max(abs_, rel * max(abs(a), abs(b)))
    assert diff <= tol, f"{a} != {b} (diff={diff}, tol={tol})"


def _KI_func_governing(flaw: Flaw, stress: StressState, units: str):
    # Evaluate deepest and surface points; take governing by |KI_total|
    KI_p_d, KI_s_d = KI_BS7910_surface_flaw(flaw, stress, point="d", units=units)
    KI_p_s, KI_s_s = KI_BS7910_surface_flaw(flaw, stress, point="s", units=units)
    if abs(KI_p_d + KI_s_d) >= abs(KI_p_s + KI_s_s):
        return KI_p_d, KI_s_d
    return KI_p_s, KI_s_s


def _run_case(case_def, stress, mat):
    # Build flaw + select σref function by orientation
    geom = CylinderGeometry(
        ri_mm=case_def["geom"]["ri_mm"],
        B_mm=case_def["geom"]["B_mm"],
        W_mm=case_def["geom"]["W_mm"],
    )
    flaw = Flaw(
        a_mm=case_def["flaw"]["a_mm"],
        c_mm=case_def["flaw"]["c_mm"],
        geom=geom,
        location=CrackLocation(case_def["flaw"]["location"]),
        orientation=CrackOrientation(case_def["flaw"]["orientation"]),
    )

    if flaw.orientation == CrackOrientation.AXIAL:
        sigma_ref_func = sigma_ref_P18_axial_surface_flaw
    else:
        sigma_ref_func = sigma_ref_P23_circ_surface_flaw

    res = assess_fracture_clause7_option1(
        flaw=flaw,
        stress=stress,
        mat=mat,
        KI_func=_KI_func_governing,
        sigma_ref_func=sigma_ref_func,
    )

    return {
        "Kr": float(res.point.Kr),
        "Lr": float(res.point.Lr),
        "acceptable": bool(res.acceptable),
        "sigma_ref_MPa": float(res.sigma_ref_MPa),
        "KI_total": float(res.KI_total),
    }


@pytest.mark.parametrize("case_key,case_def", [
    # Case 2: circumferential INTERNAL surface flaw (Table M.7 + Eq P.23)
    ("case2_circ_internal", {
        "geom": {"ri_mm": 400.0, "B_mm": 40.0, "W_mm": 2_500.0},
        "flaw": {"a_mm": 8.0, "c_mm": 40.0, "location": "internal", "orientation": "circumferential"},
        "notes": "Annex M.7.3.2 Table M.7 + Annex P.10.2 Eq P.23"
    }),
    # Case 2: circumferential EXTERNAL surface flaw (M.7.3.4 => M.4.1 + Eq P.23 with ro substitution)
    ("case2_circ_external", {
        "geom": {"ri_mm": 400.0, "B_mm": 40.0, "W_mm": 2_500.0},
        "flaw": {"a_mm": 8.0, "c_mm": 40.0, "location": "external", "orientation": "circumferential"},
        "notes": "Annex M.7.3.4 routes to M.4.1 + Annex P.10.2 Eq P.23 (P.10.4 ro substitution)"
    }),
    # Case 1: axial INTERNAL surface flaw (Table M.2 + Eq P.18) — choose a/c within digitised bands
    ("case1_axial_internal", {
        "geom": {"ri_mm": 400.0, "B_mm": 40.0, "W_mm": 2_500.0},
        "flaw": {"a_mm": 16.0, "c_mm": 40.0, "location": "internal", "orientation": "axial"},  # a/c=0.4 band exists
        "notes": "Annex M.7.2.2 Table M.2 + Annex P.9.2 Eq P.18"
    }),
])
def test_cylinder_option1_golden(case_key, case_def):
    data = _load_or_init()

    meta = data["meta"]
    stress = StressState(**meta["stress"])
    mat_meta = meta["material"]
    mat = MaterialFracture(
        name="GoldenMaterial",
        E_MPa=mat_meta["E_MPa"],
        sigma_y_MPa=mat_meta["sigma_y_MPa"],
        sigma_u_MPa=mat_meta["sigma_u_MPa"],
        Kmat=mat_meta["Kmat"],
        K_units=meta["units"]["K"],
    )

    current = _run_case(case_def, stress, mat)

    # Bootstrap or update behaviour
    update = os.getenv("UPDATE_GOLDEN", "").strip() == "1"
    cases = data.setdefault("cases", {})

    if case_key not in cases or update:
        cases[case_key] = {"definition": case_def, "expected": current}
        _save(data)
        pytest.skip("Golden case written/updated. Re-run without UPDATE_GOLDEN to enforce regression.")

    expected = cases[case_key]["expected"]

    _assert_close(current["Kr"], expected["Kr"])
    _assert_close(current["Lr"], expected["Lr"])
    _assert_close(current["sigma_ref_MPa"], expected["sigma_ref_MPa"])
    _assert_close(current["KI_total"], expected["KI_total"])
    assert current["acceptable"] == expected["acceptable"]
