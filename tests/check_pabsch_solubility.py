"""Check the original 20-point NaCl pressure sweep; output.dat is intentionally empty."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

from check_diagnostic import ROOT, normalized_hash
from pabsch_policy import check_salt_points, diagnostics_env

REF = ROOT / "tests/references/pabsch_co2_solubility.current.json"


def check_output(output, reference):
    lines = output.splitlines()
    header = "P(bar)\txCO2"
    if lines.count(header) != 1:
        raise ValueError("missing or repeated pressure/composition table")
    rows = []
    for line in lines[lines.index(header) + 1:]:
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 2:
            raise ValueError("unexpected table row")
        rows.append([float(v) for v in fields])
    expected = reference["metrics"]["rows"]
    if len(rows) != len(expected) or len(rows) != 20:
        raise ValueError("incomplete pressure sweep")
    abs_tol, rel_tol = (reference["tolerances"][k] for k in ("abs", "rel"))
    errors = []
    max_diff = 0.0
    for i, (row, saved) in enumerate(zip(rows, expected)):
        if not all(math.isfinite(v) for v in row) or not 0 <= row[1] <= 1:
            raise ValueError(f"case {i+1}: invalid fraction or pressure")
        p = float(f"{5 + i * (400-5)/19:.8g}")
        if row[0] != p:
            errors.append(f"case {i+1}: unexpected pressure {row[0]} != {p}")
        for actual, prior in zip(row, saved):
            diff = abs(actual - prior)
            max_diff = max(max_diff, diff)
            if diff > abs_tol and diff / max(1.0, abs(actual), abs(prior)) > rel_tol:
                errors.append(f"case {i+1}: actual {actual}, reference {prior}")
    progress = re.findall(r"^P = (\S+) bar, T = (\S+) K, molality = (\S+)\s*$", output, re.M)
    statuses = re.findall(r"Succ\. substitution method converged in equilibrium_H2O_otherVolatileComponent_and_electrolytes\(\) with (\d+) iterations", output)
    if len(progress) != 20 or len(statuses) != 20:
        errors.append("missing conditions or declared convergence")
    else:
        for i, (conditions, count) in enumerate(zip(progress, statuses)):
            p, t, m = map(float, conditions)
            if (p, t, m) != (float(f"{5 + i*(400-5)/19:.6g}"), 400.0, 5.0):
                errors.append(f"case {i+1}: unexpected progress conditions")
            if not 0 < int(count) <= 100:
                errors.append(f"case {i+1}: unexpected iteration count")
    print(f"{len(rows)} rows, {len(rows)*2} values, maximum absolute difference {max_diff}")
    print("Convergence is verified by the physical policy (tests/pabsch_policy.py); dy0 stopping condition corrected.")
    if errors:
        raise ValueError("\n".join(errors))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", nargs="?", type=Path)
    parser.add_argument("--historical-log", type=Path)
    args = parser.parse_args()
    reference = json.loads(REF.read_text())
    if args.historical_log:
        if args.executable:
            parser.error("choose historical audit or executable")
        raw = args.historical_log.read_bytes()
        if hashlib.sha256(raw).hexdigest() != "1c80d14469cbe648394e572abe5c0006eee318c14d766a6232fc5171d26ed8df":
            raise ValueError("historical raw log hash mismatch")
        output = raw.decode()
        if normalized_hash(output) != reference["normalized_log_sha256"]:
            raise ValueError("historical normalized hash mismatch")
        if check_output(output, reference) != reference["metrics"]["rows"]:
            raise ValueError("historical table differs from reference")
        return
    if not args.executable:
        parser.error("provide an executable")
    case = Path(reference["case_path"])
    if case.is_absolute() or ".." in case.parts:
        raise ValueError("unsafe case path")
    with tempfile.TemporaryDirectory(prefix="pabsch-solubility-") as tmp:
        root = Path(tmp)
        cwd = root / case
        cwd.mkdir(parents=True)
        db = root / "databases/pcsaft"
        db.mkdir(parents=True)
        shutil.copy2(ROOT / "databases/pcsaft/pabsch_et_al.yml", db)
        run = subprocess.run([str(args.executable.resolve())], cwd=cwd, env=diagnostics_env(),
                             capture_output=True, text=True, timeout=1700)
        if run.returncode != 0:
            raise ValueError(f"executable failed: {run.returncode}: {run.stderr}")
        check_output(run.stdout, reference)
        # Physical acceptance of every sweep point.
        policy_errors = check_salt_points(run.stdout, 20)
        if policy_errors:
            raise ValueError("\n".join(policy_errors))


if __name__ == "__main__":
    main()
