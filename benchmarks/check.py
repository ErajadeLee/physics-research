# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Compare four illustrative dispatch examples with the references in docs/benchmarks.md."""
import json
import math
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parents[1]
ABS_TOL = 1e-12
REL_TOL = 1e-11


def gauge(report):
    yield "normalization", report["normalization"], "(4 pi)^2 d/d ln mu"
    yield "coefficients", report["coefficients"], {"color": "-7", "weak": "-19/6", "Y": "41/6"}


def evidence(report):
    checks = report["anomalies"]["checks"]
    current = report["currents"]["selected"]
    yield "gauge_status", report["anomaly_status"], "passed"
    yield "gauge_channels", sorted("/".join([c["kind"], *c["factors"]]) for c in checks), [
        "G2_U1/color/Y", "G2_U1/weak/Y", "G3/color", "G3/weak", "SU2_Witten/weak",
        "U1_U1_U1/Y/Y/Y", "gravity2_U1/Y"
    ]
    yield "gauge_residuals", [c["value"] for c in checks], ["0"] * 7
    yield "current_status", report["current_status"], "failed"
    yield "current", current["coefficients"], {"B": "-3", "L": "3"}
    yield "target", report["currents"]["target"], ["uc", "dc", "dc"] * 2
    yield "target_charge", current["target_charge"], "6"
    yield "mixed", sorted(["/".join([c["kind"], *c["factors"]]), c["value"]] for c in current["checks"]), [
        ["G2_X/color", "0"], ["G2_X/weak", "0"], ["U1_U1_X/Y/Y", "0"], ["gravity2_X", "9"]
    ]


def vacuum(report):
    minimum, = report["minima"]
    yield "bounded_from_below", report["bounded_from_below"], True
    yield "continuum", report["continuum"], False
    yield "phase", report["phase"], "inert"
    yield "parity", report["parity"], "preserved"
    yield "x", minimum["x"], 0.5
    yield "y", minimum["y"], 0.0
    yield "energy", report["minimum"], -0.25


def loop(report):
    # Analytic spectrum at h=2 and eta=0, independent of the reported eigenvalues.
    # Each tuple contains the signed multiplicity, mass squared and subtraction constant.
    modes = [(1, 2, 1.5), (1, 17/8, 1.5), (1, 19/8, 1.5), (2, 5/2, 1.5),
             (6, 0.65**2, 5/6), (3, 0.65**2 + 0.36**2, 5/6),
             (-12, 2 * 0.94**2, 1.5), (-2, 16, 1.5)]
    correction = math.fsum(n * x**2 * (math.log(x / 4) - c) for n, x, c in modes) / (64 * math.pi**2)
    point, plus, minus, _ = report["points"]
    yield "mu", report["mu"], 2.0
    yield "scheme", report["scheme"], "MS-bar"
    yield "gauge", report["gauge"], "Landau"
    yield "temperature", report["temperature"], 0.0
    yield "loop_order", report["loop_order"], 1
    yield "h", point["background"]["h"], 2.0
    yield "eta", point["background"]["eta"], 0.0
    yield "eta_im", point["background"]["eta_im"], 0.0
    yield "tree", point["tree"], -1.0
    yield "one_loop", point["loop_real"], correction
    yield "imaginary", point["loop_imag"], 0.0
    yield "eta_plus", plus["background"]["eta"], 0.5
    yield "eta_minus", minus["background"]["eta"], -0.5
    for sign, row in (("plus", plus), ("minus", minus)):
        yield f"h_{sign}", row["background"]["h"], 2.0
        yield f"eta_im_{sign}", row["background"]["eta_im"], 0.0
    yield "reflected_difference", plus["total_real"] - minus["total_real"], 0.0


CASES = (
    ("sm-gauge", "gauge", "rge.gauge", gauge),
    ("sm-evidence", "evidence", "quantum.evidence", evidence),
    ("two-doublets", "inert-vacuum", "model.inert", vacuum),
    ("cw-ma", "coleman-weinberg", "quantum.cw", loop),
)


def check(example, task, stage, measurements):
    from physics_dispatch import invoke

    inputs = {"example": example}
    plan = invoke("physics_plan", {"goal": task, "inputs": inputs})
    if plan["status"] != "ready":
        raise ValueError(f"Plan incomplete: {plan}")
    result = invoke("physics_run", {"task": task, "inputs": inputs, "detail": "full"})
    if result["status"] != "complete" or result["input_id"] != plan["input_id"]:
        raise ValueError(f"Execution failed or inputs changed: {result['summary']}")
    report = result["reports"][stage]
    if report["status"] != "complete" or report.get("diagnostics"):
        raise ValueError(f"Check {stage}: {report.get('diagnostics')}")
    values = {}
    for label, actual, expected in measurements(report):
        if isinstance(expected, float):
            matches = type(actual) in (int, float) and math.isclose(
                actual, expected, abs_tol=ABS_TOL, rel_tol=REL_TOL)
        else:
            matches = type(actual) is type(expected) and actual == expected
        if not matches:
            raise ValueError(f"{label} expected {expected!r}, got {actual!r}")
        values[label] = actual
    return {"status": "passed", "input_id": plan["input_id"], "values": values}


def main():
    sys.path.insert(0, str(ROOT))
    cases = {}
    for params in CASES:
        try:
            cases[params[0]] = check(*params)
        except Exception as exc:
            cases[params[0]] = {"status": "failed", "error": f"{type(exc).__name__}: {exc}"}
    passed = bool(cases) and all(case["status"] == "passed" for case in cases.values())
    print(json.dumps({"status": "passed" if passed else "failed", "cases": cases,
                      "abs_tol": ABS_TOL, "rel_tol": REL_TOL}, indent=2, allow_nan=False))
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main())
