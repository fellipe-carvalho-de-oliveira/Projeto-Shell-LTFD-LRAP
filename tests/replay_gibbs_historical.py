"""Replay a migrated Gibbs executable with its exact original input.

The original feed is bundled and verified by SHA-256.
Report regression equivalence separately from the existing scientific checks.
Replay uses the saved metrics and acceptance tolerances.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from check_gibbs_kno3 import CONFIG, parse_report
from check_pabsch_nacl import ROOT, input_conditions


def compare_metrics(actual, expected, tolerances):
    """Apply the same original absolute/scaled-relative rule as the flash."""
    if actual.keys() != expected.keys():
        raise ValueError("historical metric case coverage differs")
    abs_tol, rel_tol = (tolerances[k] for k in ("abs", "rel"))
    errors = []
    maxima = {}
    for n, row in actual.items():
        saved = expected[n]
        if row.keys() != saved.keys():
            raise ValueError(f"case {n}: metric schema differs")
        for key, value in row.items():
            baseline = saved[key]
            if not math.isfinite(value) or not math.isfinite(baseline):
                raise ValueError(f"case {n}: non-finite {key}")
            diff = abs(value - baseline)
            maxima[key] = max(maxima.get(key, 0.0), diff)
            # Conditions and counts are exact; continuous metrics use the
            # original regression rule, not the scientific stopping criterion.
            if key in ("temperature_K", "pressure_Pa", "pressure_bar", "delta_count"):
                bad = value != baseline
            else:
                bad = diff > abs_tol and diff / max(1.0, abs(value), abs(baseline)) > rel_tol
            if bad:
                errors.append(f"case {n}: {key}: actual={value} historical={baseline} difference={diff}")
    return errors, maxima


# Run the same checked historical input for comparison or regeneration.
def replay(salt, gibbs, historical_input=None, *, out_residuals=None):
    config = json.loads(CONFIG.read_text())[salt]
    reference = json.loads((ROOT / "tests/references" / f"gibbs_{salt}.historical.json").read_text())
    path = Path(reference["case_path"])
    if path.is_absolute() or ".." in path.parts:
        raise ValueError("invalid case path")
    conditions = input_conditions((ROOT / path / "main.cpp").read_text())
    input_path = historical_input or ROOT / "tests/fixtures/gibbs" / salt / "molFracEquilibrium.dat"
    raw = input_path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    if digest != config["input_sha256"]:
        raise ValueError("historical input hash mismatch")
    rows = [list(map(float, line.split())) for line in raw.decode().splitlines() if line.strip()]
    if len(rows) != len(conditions) or len(rows) != reference["metrics"]["case_count"]:
        raise ValueError("historical input coverage differs")
    if any(len(row) != 6 or not all(math.isfinite(v) for v in row) for row in rows):
        raise ValueError("invalid historical input")
    print("Historical input SHA-256:", digest, flush=True)
    with tempfile.TemporaryDirectory(prefix="gibbs-historical-") as tmp:
        scratch = Path(tmp)
        case = scratch / path
        case.mkdir(parents=True)
        db = scratch / "databases/pcsaft"
        db.mkdir(parents=True)
        shutil.copy2(ROOT / "databases/pcsaft/pabsch_et_al.yml", db)
        # Older consumers may still load the external standard-state data; provide it when available.
        std_props = ROOT / "databases/pcsaft/standardProps.yaml"
        if std_props.is_file():
            shutil.copy2(std_props, db)
        # Reproduce the input bytes exactly, including the original precision.
        (case / "molFracEquilibrium.dat").write_bytes(raw)
        run = subprocess.run([str(gibbs.resolve())], cwd=case, capture_output=True,
                             text=True, timeout=config["consumer_timeout_s"])
        if run.returncode != reference["return_code"] or run.returncode != 0:
            raise ValueError(f"Gibbs execution failed: {run.returncode}: {run.stderr}")
        reports = list(case.glob("otimizacao_*.txt"))
        if len(reports) != 1:
            raise ValueError("missing or ambiguous fresh report")
        metrics, scientific = parse_report(
            reports[0].read_text(), conditions, rows, reference["tolerances"]["abs"],
            config["species"], config["valence"], out_residuals=out_residuals,
        )
    return reference, metrics, scientific


def main():
    configs = json.loads(CONFIG.read_text())
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", required=True, choices=configs)
    parser.add_argument("--historical-input", type=Path,
                        help="optional exact original input; defaults to the bundled fixture")
    parser.add_argument("gibbs", type=Path)
    args = parser.parse_args()
    reference, metrics, scientific = replay(args.case, args.gibbs, args.historical_input)
    regression, maxima = compare_metrics(metrics, reference["metrics"]["cases"], reference["tolerances"])
    print("Maximum metric differences:", json.dumps(maxima, sort_keys=True))
    print("Same-input numeric regression:", "FAIL" if regression else "PASS")
    print("Original scientific criteria:", "FAIL" if scientific else "PASS")
    for error in regression:
        print("REGRESSION:", error)
    for error in scientific:
        print("SCIENTIFIC:", error)
    # Preserve failures, while making their origin explicit in the report.
    return 1 if regression or scientific else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        print(error, file=sys.stderr)
        sys.exit(2)
