"""Run the water + toluene + acetic acid case and compare its report with the original output."""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent.parent
REFERENCE = ROOT / "tests/references/water_toluene_acetic_acid.current.json"
NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?"


# Read the numeric results table (14 columns) of a report.
def parse_rows(report):
    rows = []
    for line in report.splitlines():
        fields = line.split()
        if len(fields) == 14 and fields[0].isdigit() and all(re.fullmatch(NUMBER, f) for f in fields[1:]):
            rows.append([int(fields[0])] + [float(f) for f in fields[1:]])
    return rows


# Read the summary fields of a report, without the execution time.
def parse_summary(report):
    start = report.index("**Summary**")
    values = {}
    for line in report[start:].splitlines()[1:]:
        match = re.match(rf"^\s+(\w+)\s*=\s*({NUMBER})\s*$", line)
        if match and match[1] != "execution_time_seconds":
            values[match[1]] = float(match[2])
    return values


# Compare against the original table and summary with the saved scaled tolerance.
def compare(report, reference):
    tol = reference["tolerances"]
    rows, expected = parse_rows(report), reference["rows"]
    errors = []
    if len(rows) != len(expected):
        raise ValueError(f"incomplete table: {len(rows)} of {len(expected)} points")
    maximum = 0.0
    for row, saved in zip(rows, expected):
        for column, (a, b) in zip(reference["columns"], zip(row, saved)):
            if not math.isfinite(a):
                errors.append(f"point {row[0]}: {column} not finite")
                continue
            scaled = abs(a - b) / max(1.0, abs(a), abs(b))
            maximum = max(maximum, scaled)
            if scaled > tol["rel"] and abs(a - b) > tol["abs"]:
                errors.append(f"point {row[0]}: {column}: original={b!r}, run={a!r}")
    summary = parse_summary(report)
    for key, value in reference["summary_excluding_time"].items():
        if key not in summary:
            errors.append(f"summary field missing: {key}")
            continue
        scaled = abs(summary[key] - value) / max(1.0, abs(summary[key]), abs(value))
        maximum = max(maximum, scaled)
        if scaled > tol["rel"] and abs(summary[key] - value) > tol["abs"]:
            errors.append(f"summary {key}: original={value!r}, run={summary[key]!r}")
    print(f"Compared {len(rows)} points x {len(reference['columns']) - 1} columns and "
          f"{len(reference['summary_excluding_time'])} summary fields; largest scaled difference {maximum:.3e}")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", nargs="?", type=Path)
    parser.add_argument("--report", type=Path, help="compare an existing report only")
    args = parser.parse_args()
    reference = json.loads(REFERENCE.read_text())
    if args.report:
        errors = compare(args.report.read_text(), reference)
    else:
        if not args.executable:
            parser.error("provide an executable or --report")
        before = set(Path.cwd().glob("main_*.out"))
        result = subprocess.run([str(args.executable.resolve())], capture_output=True, text=True, timeout=3300)
        reports = set(Path.cwd().glob("main_*.out")) - before
        if result.returncode != 0:
            print(result.stdout[-2000:] + result.stderr[-2000:])
            raise ValueError(f"unexpected exit status {result.returncode}")
        if len(reports) != 1:
            raise ValueError(f"expected one fresh report, found {len(reports)}")
        errors = compare(reports.pop().read_text(), reference)
    if errors:
        raise ValueError("\n".join(errors))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
