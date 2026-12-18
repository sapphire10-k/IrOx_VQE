"""The planner must reproduce the 3 November 2026 costing and the ledger checks."""
import json
import math

from oxivqe import planner as P

CORE_TASKS, CORE_SHOTS = 1500, 3_000_000      # 60 runs x 25 tasks x 2,000 shots


def _dev(name, route):
    snap = P.load_snapshot()
    return next(d for d in snap["devices"] if d["name"] == name and d["route"] == route)


def test_braket_core_plan_matches_costing():
    expected = {"IQM Garnet": 4800.0, "IQM Emerald": 5250.0, "Rigetti Cepheus-1-108Q": 1725.0,
                "AQT IBEX-Q1": 70950.0, "IonQ Forte": 240450.0}
    for name, usd in expected.items():
        b = _dev(name, "Amazon Braket")["billing"]
        assert math.isclose(P.braket_cost(CORE_TASKS, CORE_SHOTS, b["usd_per_task"], b["usd_per_shot"]), usd)


def test_one_run_on_garnet_and_emerald():
    g = _dev("IQM Garnet", "Amazon Braket")["billing"]
    e = _dev("IQM Emerald", "Amazon Braket")["billing"]
    assert math.isclose(P.braket_cost(25, 50_000, g["usd_per_task"], g["usd_per_shot"]), 80.0)
    assert math.isclose(P.braket_cost(25, 50_000, e["usd_per_task"], e["usd_per_shot"]), 87.5)


def test_ibm_core_plan_bounds():
    # one job per run (60 jobs) and one job per task (1,500 jobs)
    assert math.isclose(P.ibm_cost(P.ibm_seconds(60, CORE_SHOTS), 96.0), 1872.0)
    assert math.isclose(P.ibm_cost(P.ibm_seconds(1500, CORE_SHOTS), 96.0), 6480.0)


def test_ceiling_separates_the_run_that_worked_from_the_run_that_did_not():
    # paired campaign, 30 to 44 routed CZ: usable energies came back
    assert round(P.fidelity_ceiling(0.995, 30), 3) == 0.860
    assert round(P.fidelity_ceiling(0.995, 44), 3) == 0.802
    # direct 14-qubit run, about 418 routed CZ: maximally mixed output, halted
    assert P.fidelity_ceiling(0.995, 418) < 0.13


def test_calibration_file_adds_up_and_sits_below_the_ceiling():
    rows = P.calibration_report()
    assert len(rows) == 16
    assert all(r["retention"] < r["ceiling"] for r in rows)
    with open(P.DEFAULT_CALIBRATION) as f:
        cal = json.load(f)
    # 47,616 campaign shots less the 2,048-shot calibration circuit
    assert sum(c["shots"] for c in cal["circuits"]) == 47_616 - 2_048


def test_shot_upper_bound_is_the_square_of_norm_over_precision():
    assert P.shot_upper_bound(1.6, 1.6e-3) == 1_000_000
