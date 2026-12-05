#!/usr/bin/env python3
"""Summarize a CTest JUnit file into the per-test JSON format used under docs/evidence/."""
import argparse
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path


# Parse a JUnit report and return one record per test, keeping the last result of repeated names.
def read_junit(paths):
    tests = {}
    for path in paths:
        for case in ET.parse(path).getroot().iter("testcase"):
            tests[case.get("name")] = {
                "status": "Passed" if case.get("status") == "run" else "Failed",
                "duration_s": round(float(case.get("time")), 2),
            }
    return tests


# Map test names to their CTest label using the CTest configuration of the build directory.
def read_labels(build):
    out = {}
    text = (build / "CTestTestfile.cmake").read_text()
    for line in text.splitlines():
        match = re.match(r"set_tests_properties\(\[=\[([^\]]+)\]=\] PROPERTIES.*? LABELS \"([^\";]+)", line)
        if match:
            out[match[1]] = match[2]
    return out


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--junit", nargs="+", required=True, type=Path)
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--commit", required=True)
    parser.add_argument("--date", required=True)
    parser.add_argument("--note", default="")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    tests = read_junit(args.junit)
    labels = read_labels(args.build)
    rows = []
    for i, (name, rec) in enumerate(tests.items(), 1):
        rows.append({"id": i, "name": name, "category": labels.get(name, "unknown"), **rec})
    by_cat = {}
    for row in rows:
        cat = by_cat.setdefault(row["category"], {"total": 0, "passed": 0, "failed": 0})
        cat["total"] += 1
        cat["passed" if row["status"] == "Passed" else "failed"] += 1
    passed = sum(r["status"] == "Passed" for r in rows)
    report = {
        "audit_date": args.date,
        "base_commit": args.commit,
        "note": args.note,
        "summary": {"total": len(rows), "passed": passed, "failed": len(rows) - passed, "by_category": by_cat},
        "tests": rows,
    }
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["summary"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
