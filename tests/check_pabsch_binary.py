"""Check a binary flash output against the physical policy and a partial historical worksheet.

The worksheet has no beta reference, verified source revision or acceptance tolerance, so the
xCO2 comparison is informative; acceptance rests on the physical criteria (tests/pabsch_policy.py).
"""
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from check_diagnostic import ROOT
from baseline import compare_or_freeze, flatten
from pabsch_policy import check_binary_points, diagnostics_env


def check_output(output, reference):
    lines = output.splitlines()
    headers = [i for i, line in enumerate(lines) if line.split() == ["P(bar)", "T(K)", "Beta", "xCO2"]]
    if len(headers) != 1:
        raise ValueError("missing or repeated binary flash table")
    rows = []
    for line in lines[headers[0] + 1:]:
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 4:
            raise ValueError("unexpected binary flash table row")
        rows.append([float(v) for v in fields])
    saved = reference["rows"]
    if len(rows) != len(saved) or len(rows) != 18:
        raise ValueError("incomplete binary flash series")
    diffs = []
    for i, ((p, t, beta, x), (p_pc, t_pc, x_pc)) in enumerate(zip(rows, saved), 1):
        if not all(math.isfinite(v) for v in (p, t, beta, x)):
            raise ValueError(f"case {i}: non-finite values")
        if p != p_pc / 100000 or t != t_pc:
            raise ValueError(f"case {i}: wrong conditions")
        if not 0 <= beta <= 1 or not 0 <= x <= 1:
            raise ValueError(f"case {i}: unphysical beta or liquid composition")
        delta = abs(x - x_pc)
        diffs.append(delta)
        print(f"case {i}: beta={beta}, xCO2={x}, worksheet={x_pc}, |difference|={delta}")
    print(f"Maximum absolute xCO2 difference against historical worksheet: {max(diffs)}")
    # Freeze the P, T, beta and xCO2 table as a local non-regression baseline.
    compare_or_freeze("pabsch_water_co2", flatten("table", rows))
    print("No historical beta, acceptance tolerance or solver status: comparison only.")


def main():
    executable = Path(sys.argv[1]).resolve()
    reference = json.loads((ROOT / "tests/references/pabsch_water_co2.partial.json").read_text())
    case = Path(reference["case_path"])
    if case.is_absolute() or ".." in case.parts:
        raise ValueError("invalid reference path")
    with tempfile.TemporaryDirectory(prefix="pabsch-binary-") as tmp:
        root = Path(tmp)
        cwd = root / case
        cwd.mkdir(parents=True)
        db = root / "databases/pcsaft"
        db.mkdir(parents=True)
        shutil.copy2(ROOT / "databases/pcsaft/pabsch_et_al.yml", db)
        result = subprocess.run([str(executable)], cwd=cwd, env=diagnostics_env(),
                                capture_output=True, text=True, timeout=1700)
        if result.returncode != 0:
            raise ValueError(f"binary flash exit {result.returncode}: {result.stderr}")
        check_output(result.stdout, reference)
        # Physical acceptance of every binary flash point (historical comparison stays separate).
        policy_errors = check_binary_points(result.stdout, 18)
        if policy_errors:
            raise ValueError("\n".join(policy_errors))


if __name__ == "__main__":
    main()
