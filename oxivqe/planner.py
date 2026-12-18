"""OxiVQE campaign planner.

Answers three questions before any hardware credits are spent:

1. Can these circuits survive on this device?   -> fidelity ceiling
2. How many shots can the energy need at most?   -> shot upper bound
3. What will the run cost on each billing model? -> cash cost from a dated
   price snapshot

Standard library only. Every price comes from a snapshot file that records
the source URL and the date it was read. Nothing here predicts accuracy.

Terms used below
----------------
task        one circuit submitted with a number of shots (Amazon Braket unit)
execution   one shot of one circuit (IBM unit); executions = circuits x shots
routed CZ   two-qubit gates left after the circuit is mapped to the device
ceiling     two-qubit fidelity raised to the number of two-qubit gates. It
            ignores single-qubit, readout and crosstalk errors, so it is an
            upper limit for ranking devices and never a prediction.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

DATA_DIR = Path(__file__).parent / "data"
DEFAULT_SNAPSHOT = DATA_DIR / "price_snapshot_2026-11-03.json"
DEFAULT_CALIBRATION = DATA_DIR / "calibration_garnet_2026-07-30.json"

CHEMICAL_ACCURACY_HA = 1.6e-3


# ---------------------------------------------------------------- Hamiltonian
def hamiltonian_summary(path: str | Path) -> dict:
    """Summarise a qubit Hamiltonian JSON written by
    scripts/export_qubit_hamiltonian_json.py.

    Returns the number of qubits, the number of Pauli terms without the
    identity, the identity coefficient, and the sum of absolute coefficients
    without the identity (the LCU normalisation, in hartree).
    """
    with open(path) as f:
        ham = json.load(f)
    identity = 0.0
    norm = 0.0
    n_terms = 0
    for term in ham["terms"]:
        coeff = float(term["coeff_real"])
        if abs(float(term.get("coeff_imag", 0.0))) > 1e-9:
            raise ValueError("Hamiltonian has a non-real coefficient")
        if not term["paulis"]:
            identity += coeff
        else:
            norm += abs(coeff)
            n_terms += 1
    return {
        "n_qubits": int(ham["n_qubits"]),
        "n_terms": n_terms,
        "identity_ha": identity,
        "lcu_norm_ha": norm,
        # qubits needed to index the terms in a linear combination of unitaries
        "lcu_index_qubits": math.ceil(math.log2(n_terms)) if n_terms > 1 else 0,
    }


def shot_upper_bound(lcu_norm_ha: float, precision_ha: float = CHEMICAL_ACCURACY_HA) -> int:
    """Upper bound on total shots for one energy at the given precision.

    (sum of absolute Pauli coefficients / precision) squared, Eq. 1 of
    Huggins et al., arXiv 1907.13117. The bound is for Pauli strings measured
    independently with an optimal split of shots. Grouping can move the real
    number either way, so read this as a ceiling on effort, not an estimate.
    """
    return math.ceil((lcu_norm_ha / precision_ha) ** 2)


# -------------------------------------------------------------------- devices
def load_snapshot(path: str | Path = DEFAULT_SNAPSHOT) -> dict:
    with open(path) as f:
        return json.load(f)


def fidelity_ceiling(two_qubit_fidelity: float, n_two_qubit: int) -> float:
    """Two-qubit fidelity raised to the gate count. A ceiling, not a prediction."""
    return two_qubit_fidelity ** n_two_qubit


def braket_cost(tasks: int, shots: int, usd_per_task: float, usd_per_shot: float) -> float:
    """Amazon Braket on-demand cost: a flat fee per task plus a price per shot."""
    return tasks * usd_per_task + shots * usd_per_shot


def ibm_seconds(jobs: int, executions: int, seconds_per_execution: float = 0.00035,
                overhead_s: float = 2.0) -> float:
    """IBM billable seconds from IBM's published rule of thumb.

    overhead per job + time per execution x executions. The default 0.00035 s
    is IBM's quick figure for the default repetition delay without advanced
    error mitigation. One sub-job per job is assumed.
    """
    return jobs * overhead_s + seconds_per_execution * executions


def ibm_cost(seconds: float, usd_per_minute: float) -> float:
    return seconds / 60.0 * usd_per_minute


def plan(tasks: int, shots: int, n_two_qubit: tuple[int, int], jobs: tuple[int, int],
         snapshot: dict, margin: float = 0.5, logical_two_qubit: int | None = None) -> list[dict]:
    """Cost and ceiling for one workload on every device in the snapshot.

    n_two_qubit  (low, high) routed two-qubit gate counts for the circuits
    jobs         (fewest, most) IBM jobs the workload could be packed into
    logical_two_qubit  gate count before routing, used for all-to-all devices
    """
    if logical_two_qubit is None:
        logical_two_qubit = n_two_qubit[0]
    rows = []
    for dev in snapshot["devices"]:
        billing = dev["billing"]
        row = {"device": dev["name"], "route": dev["route"], "billing": billing["model"]}
        if billing["model"] == "braket_task_shot":
            cost = braket_cost(tasks, shots, billing["usd_per_task"], billing["usd_per_shot"])
            row["cost_usd"] = (cost, cost)
        elif billing["model"] == "ibm_per_second":
            low = ibm_cost(ibm_seconds(jobs[0], shots), billing["usd_per_minute"])
            high = ibm_cost(ibm_seconds(jobs[1], shots), billing["usd_per_minute"])
            row["cost_usd"] = (low, high)
        else:
            row["cost_usd"] = None          # no published price: a quote is needed
        if row["cost_usd"] is not None:
            row["cost_with_margin_usd"] = tuple(c * (1 + margin) for c in row["cost_usd"])
        gates = n_two_qubit if dev.get("needs_routing", True) else (logical_two_qubit,) * 2
        f = dev.get("two_qubit_fidelity")
        row["ceiling"] = None if f is None else (fidelity_ceiling(f, gates[1]),
                                                 fidelity_ceiling(f, gates[0]))
        row["price_source"] = billing.get("source")
        row["accessed"] = snapshot["accessed"]
        rows.append(row)
    return rows


# ---------------------------------------------------------------- calibration
def calibration_report(path: str | Path = DEFAULT_CALIBRATION) -> list[dict]:
    """Measured retention beside the fidelity ceiling for every circuit on record.

    Retention is the share of shots kept by particle-number post-selection.
    The gap between the two columns is what a ceiling cannot see.
    """
    with open(path) as f:
        cal = json.load(f)
    f2q = cal["two_qubit_fidelity_assumed"]
    out = []
    for c in cal["circuits"]:
        ceiling = fidelity_ceiling(f2q, c["routed_two_qubit"])
        out.append({**c, "ceiling": ceiling, "retention_over_ceiling": c["retention"] / ceiling})
    return out


# ------------------------------------------------------------------------ CLI
def _fmt_range(pair, fmt="{:,.2f}"):
    if pair is None:
        return "quote needed"
    lo, hi = pair
    return fmt.format(lo) if abs(lo - hi) < 1e-9 else f"{fmt.format(lo)} to {fmt.format(hi)}"


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="OxiVQE campaign planner")
    p.add_argument("--tasks", type=int, required=True, help="circuits submitted")
    p.add_argument("--shots", type=int, required=True, help="total shots over all tasks")
    p.add_argument("--routed-cz", type=int, nargs=2, metavar=("LOW", "HIGH"), required=True,
                   help="routed two-qubit gate count, lowest and highest circuit")
    p.add_argument("--logical-cz", type=int, default=None,
                   help="two-qubit gates before routing, for all-to-all devices")
    p.add_argument("--jobs", type=int, nargs=2, metavar=("FEWEST", "MOST"), default=None,
                   help="IBM jobs the workload could be packed into (default 1 and TASKS)")
    p.add_argument("--hamiltonian", help="qubit Hamiltonian JSON, for the shot upper bound")
    p.add_argument("--precision-ha", type=float, default=CHEMICAL_ACCURACY_HA)
    p.add_argument("--margin", type=float, default=0.5)
    p.add_argument("--snapshot", default=str(DEFAULT_SNAPSHOT))
    p.add_argument("--calibration", action="store_true",
                   help="also print measured retention against the ceiling")
    a = p.parse_args(argv)

    snap = load_snapshot(a.snapshot)
    jobs = tuple(a.jobs) if a.jobs else (1, a.tasks)
    print(f"Workload: {a.tasks:,} tasks, {a.shots:,} shots, "
          f"{a.routed_cz[0]} to {a.routed_cz[1]} routed two-qubit gates")
    print(f"Prices read {snap['accessed']}. VAT excluded. Margin {a.margin:.0%}.\n")
    print(f"{'device':<34}{'cost USD':>24}{'with margin USD':>26}{'ceiling':>18}")
    for r in plan(a.tasks, a.shots, tuple(a.routed_cz), jobs, snap, a.margin, a.logical_cz):
        ceil = "not published" if r["ceiling"] is None else _fmt_range(r["ceiling"], "{:.3f}")
        print(f"{r['device']:<34}{_fmt_range(r['cost_usd']):>24}"
              f"{_fmt_range(r.get('cost_with_margin_usd')):>26}{ceil:>18}")
    print("\nThe ceiling is two-qubit fidelity raised to the gate count. "
          "It is an upper limit, not a prediction.")

    if a.hamiltonian:
        s = hamiltonian_summary(a.hamiltonian)
        bound = shot_upper_bound(s["lcu_norm_ha"], a.precision_ha)
        print(f"\nHamiltonian: {s['n_qubits']} qubits, {s['n_terms']} Pauli terms, "
              f"sum of absolute coefficients {s['lcu_norm_ha']:.6f} Ha")
        print(f"Shot upper bound at {a.precision_ha * 1000:.1f} mHa: {bound:,} "
              "(Huggins et al., arXiv 1907.13117, Eq. 1)")

    if a.calibration:
        print("\nMeasured on IQM Garnet, 30 July 2026 (see docs/hardware_ledger.md)")
        print(f"{'circuit':<34}{'routed 2q':>10}{'retention':>11}{'ceiling':>9}{'ratio':>7}")
        for c in calibration_report():
            print(f"{c['label']:<34}{c['routed_two_qubit']:>10}{c['retention']:>11.3f}"
                  f"{c['ceiling']:>9.3f}{c['retention_over_ceiling']:>7.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
