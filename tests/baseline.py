"""Non-regression baselines for cases without an original reference.

These baselines freeze the current local output of a case so that later changes are detected.
They are a non-regression baseline, not a scientific validation (baseline de não regressão,
não validação científica). Freeze with PCSAFT_FREEZE_BASELINE=1; otherwise compare.
"""
import json
import math
import os
from pathlib import Path

REFERENCES = Path(__file__).resolve().parent / "references"
LABEL = "baseline de não regressão, não validação científica"
TOLERANCES = {"abs": 1e-8, "rel": 1e-6}


# Flatten labelled rows into a {key: value} map so each number is compared by name.
def flatten(prefix, rows):
    values = {}
    for i, row in enumerate(rows):
        for j, value in enumerate(row):
            values[f"{prefix}[{i}][{j}]"] = float(value)
    return values


# Freeze the values on request, otherwise compare them with the saved baseline.
def compare_or_freeze(name, values):
    if not all(math.isfinite(v) for v in values.values()):
        raise ValueError(f"{name}: non-finite value in the output to be compared")
    path = REFERENCES / f"baseline_{name}.json"
    if os.environ.get("PCSAFT_FREEZE_BASELINE") == "1":
        record = {"name": name, "label": LABEL, "tolerances": TOLERANCES,
                  "note": "Local output of the Release build on 2026-12-05; it is not an independent reference.",
                  "values": values}
        path.write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
        print(f"Baseline frozen: {path.name} ({len(values)} values)")
        return
    saved = json.loads(path.read_text())
    if set(saved["values"]) != set(values):
        raise ValueError(f"{name}: output structure differs from the baseline "
                         f"(missing={sorted(set(saved['values']) - set(values))[:5]}, "
                         f"extra={sorted(set(values) - set(saved['values']))[:5]})")
    tol = saved["tolerances"]
    errors, worst = [], 0.0
    for key, old in saved["values"].items():
        diff = abs(values[key] - old)
        scaled = diff / max(1.0, abs(values[key]), abs(old))
        worst = max(worst, scaled)
        if diff > tol["abs"] and scaled > tol["rel"]:
            errors.append(f"{key}: baseline={old!r}, run={values[key]!r}")
    print(f"Non-regression baseline {name} ({LABEL}): {len(values)} values, "
          f"largest scaled difference {worst:.3e}, tolerance abs {tol['abs']} / rel {tol['rel']}")
    if errors:
        raise ValueError(f"{name}: {len(errors)} values outside the baseline tolerance:\n" + "\n".join(errors[:20]))
