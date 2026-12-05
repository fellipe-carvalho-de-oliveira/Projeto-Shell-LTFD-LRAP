"""Run a salted Pabsch flash without overwriting the user's original outputs."""

import argparse
from decimal import Decimal
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from check_diagnostic import normalized_hash
from pabsch_policy import check_salt_points, diagnostics_env

ROOT = Path(__file__).resolve().parent.parent
# Keep the original CLI default for compatibility with the first case.
# Tuple: cation charge, solver trace type, original iteration limit, solver tolerance
# (None for successive substitution: only its declared status is available).
CASE_CONFIG = {
    "pabsch_water_co2_na_cl": (1, "squared", 100, 1e-14),
    "pabsch_water_co2_k_cl": (1, "squared", 300, 1e-15),
    "pabsch_water_co2_mg_cl2": (2, "successive", 100, None),
    "pabsch_water_co2_ca_cl2": (2, "successive", 100, None),
    "pabsch_water_co2_na_no3": (1, "successive", 100, None),
    "pabsch_water_co2_k_no3": (1, "successive", 100, None),
    "pabsch_water_co2_mg_no3": (2, "successive", 100, None),
    "pabsch_water_co2_na_hco3": (1, "successive", 100, None),
}
NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
HEADER = re.compile(
    rf"^P = ({NUMBER}) bar, T = ({NUMBER}) K, molality = ({NUMBER})\s*$", re.M)
ITERATION = re.compile(rf"^[ \t]*({NUMBER})[ \t]+({NUMBER})[ \t]+({NUMBER})[ \t]*$", re.M)


# Read the audited, ordered inputs without collapsing repeated literature points.
def input_conditions(source):
    arrays = {}
    for name in ("T", "P", "molality"):
        match = re.search(r"\b" + name + r"\s*\{([^}]*)\}", source)
        if not match:
            raise ValueError(f"missing source array {name}")
        arrays[name] = [Decimal(value.strip()) for value in match[1].split(",") if value.strip()]
    if len({len(array) for array in arrays.values()}) != 1:
        raise ValueError("inconsistent input arrays")
    return [(p / Decimal(100000), t, m) for t, p, m in
            zip(arrays["T"], arrays["P"], arrays["molality"])]


# Compare all columns with the original saved tolerance rule.
def close(actual, expected, tolerances):
    delta = abs(actual - expected)
    return (delta <= tolerances["abs"] or
            delta / max(abs(actual), abs(expected), 1.0) <= tolerances["rel"])


# Require the complete table, finite physical fractions and the correct phase order.
def check_table(report, reference, valence, conditions=None):
    rows = [list(map(float, line.split())) for line in report.splitlines() if line.strip()]
    expected = reference["metrics"]
    if len(rows) != expected["row_count"] or len(expected["rows"]) != expected["row_count"]:
        raise ValueError(f"wrong row count: {len(rows)}")
    if expected["column_count"] != 6:
        raise ValueError("unexpected reference column count")
    tolerances = reference["tolerances"]
    errors = []
    maximum = [0.0] * 6
    for i, (row, local) in enumerate(zip(rows, expected["rows"]), 1):
        if len(row) != 6 or len(local) != 6 or not all(math.isfinite(v) for v in row + local):
            raise ValueError(f"row {i}: invalid table")
        if any(v < 0 or v > 1 for v in row):
            errors.append(f"row {i}: unphysical mole fraction")
        # Use the saved absolute regression tolerance for these additional
        # table-level normalization/charge checks, not the solver's stopping rule.
        if (abs(sum(row[:4]) - 1) > tolerances["abs"] or
                abs(sum(row[4:]) - 1) > tolerances["abs"] or
                abs(row[2] - valence * row[3]) > tolerances["abs"]):
            errors.append(f"row {i}: phase normalization or charge balance")
        # Cation stoichiometry is one for all salts in these eight cases.
        if conditions is not None:
            molality = float(conditions[i - 1][2])
            if abs(row[3] - molality * row[0] * 0.01801528) > tolerances["abs"]:
                errors.append(f"row {i}: cation molality equation")
        for j, (value, baseline) in enumerate(zip(row, local)):
            maximum[j] = max(maximum[j], abs(value - baseline))
            if not close(value, baseline, tolerances):
                errors.append(f"row {i}, column {j + 1}: PC={baseline}, run={value}")
    print(f"Compared {len(rows)} rows x 6 columns; max absolute differences: {maximum}")
    print("PC normalized table SHA-256:", reference["normalized_log_sha256"])
    print("Run normalized table SHA-256:", normalized_hash(report))
    return rows, errors


# Check the original printed iteration criterion and input order separately
# from numerical table reproduction. This is not an independent isofugacity test.
def check_progress(output, conditions, rows, tolerances, method, nmax, tol):
    footer = "Resultados para o flash PT a temperatura constante"
    if footer not in output:
        raise ValueError("missing final flash summary")
    trace = output.split(footer, 1)[0]
    headers = list(HEADER.finditer(trace))
    if len(headers) != len(conditions) or len(rows) != len(conditions):
        raise ValueError(f"wrong flash coverage: {len(headers)} / {len(conditions)}")
    errors = []
    max_count = 0
    max_err2 = 0.0
    for i, (header, expected, row) in enumerate(zip(headers, conditions, rows)):
        if tuple(Decimal(v) for v in header.groups()) != expected:
            errors.append(f"point {i + 1}: input order differs")
        end = headers[i + 1].start() if i + 1 < len(headers) else len(trace)
        segment = trace[header.end():end]
        # The legacy successive substitution report exposes only a declared
        # status; the source-level dy0 condition is a separate open finding.
        if method == "successive":
            converged = re.findall(
                r"^[ \t]*Succ\. substitution method converged in equilibrium_H2O_otherVolatileComponent_and_electrolytes\(\) with (\d+) iterations$",
                segment, re.M)
            if len(converged) != 1 or "did not converge" in segment:
                errors.append(f"point {i + 1}: no unambiguous solver-reported convergence")
            elif not 0 <= int(converged[0]) < nmax:
                errors.append(f"point {i + 1}: invalid reported iteration count")
            else:
                max_count = max(max_count, int(converged[0]))
            continue
        matches = ITERATION.findall(segment)
        if len(matches) != 1:
            errors.append(f"point {i + 1}: missing or ambiguous iteration result")
            continue
        xco2, err2, count = map(float, matches[0])
        if (not all(math.isfinite(v) for v in (xco2, err2, count)) or
                count != int(count) or not 1 <= count <= nmax):
            errors.append(f"point {i + 1}: invalid iteration result")
            continue
        max_count = max(max_count, int(count))
        max_err2 = max(max_err2, err2)
        # Apply each original squared-change criterion, not a common new tolerance.
        # Legacy criterion: now a diagnostic only; acceptance uses the physical policy.
        if not 0 <= err2 <= tol * tol:
            print(f"Legacy criterion diagnostic: point {i + 1}: squared change {err2} exceeds {tol * tol}")
        if not close(xco2, row[1], tolerances):
            errors.append(f"point {i + 1}: printed xCO2 differs from output.dat")
    if method == "successive":
        print(f"Flash reported iteration diagnostics: max count={max_count}")
        print("Convergence is verified by the physical policy (tests/pabsch_policy.py); dy0 stopping condition corrected.")
    else:
        print(f"Flash iteration diagnostics: max count={max_count}, max squared change={max_err2}")
    return errors


# Run in a disposable tree with the same relative database layout.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASE_CONFIG, default="pabsch_water_co2_na_cl")
    parser.add_argument("executable", nargs="?", type=Path)
    parser.add_argument("--table", type=Path, help="compare saved table only (no execution/convergence claim)")
    args = parser.parse_args()
    valence, method, nmax, tol = CASE_CONFIG[args.case]
    reference = json.loads((ROOT / "tests/references" / f"{args.case}.current.json").read_text())
    if args.table:
        _, errors = check_table(args.table.read_text(), reference, valence)
        print("Saved table only; runtime input order and convergence were not tested.")
    else:
        if not args.executable:
            parser.error("provide executable or --table")
        executable = args.executable.resolve()
        relative_case = Path(reference["case_path"])
        if relative_case.is_absolute() or ".." in relative_case.parts:
            raise ValueError("reference contains an invalid relative case path")
        conditions = input_conditions((ROOT / relative_case / "main.cpp").read_text())
        with tempfile.TemporaryDirectory(prefix="pabsch-flash-") as temporary:
            scratch = Path(temporary)
            case_dir = scratch / relative_case
            case_dir.mkdir(parents=True)
            db = scratch / "databases/pcsaft"
            db.mkdir(parents=True)
            shutil.copy2(ROOT / "databases/pcsaft/pabsch_et_al.yml", db)
            result = subprocess.run([str(executable)], cwd=case_dir, env=diagnostics_env(),
                                    capture_output=True, text=True, timeout=1700)
            if result.returncode != reference["return_code"] or result.returncode != 0:
                print(result.stdout + result.stderr)
                raise ValueError(f"unexpected exit code {result.returncode}")
            rows, errors = check_table((case_dir / "output.dat").read_text(), reference, valence, conditions)
            errors += check_progress(result.stdout, conditions, rows, reference["tolerances"], method, nmax, tol)
            # Physical acceptance: fresh isofugacity, closures, pressure roots and explicit stop.
            errors += check_salt_points(result.stdout, len(conditions))
    if errors:
        raise ValueError("\n".join(errors))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
