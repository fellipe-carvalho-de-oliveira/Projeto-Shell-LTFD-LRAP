"""Run the original standard-property examples using a user-supplied database."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from baseline import compare_or_freeze, flatten  # noqa: E402
BASE = Path("examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium")
DB = Path("databases/pcsaft/pabsch_et_al.yml")
REF = json.loads((ROOT / "tests/references/gibbs_binary.partial.json").read_text())


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", choices=["standard", "binary"], required=True)
    parser.add_argument("--database", type=Path, default=Path(os.environ.get("LTFD_STANDARD_PROPS") or ROOT / "databases/pcsaft/standardProps.yaml"))
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    # Skip only when the external input is absent; retain numerical checks for supplied data.
    if not args.database.is_file():
        print("Missing standardProps.yaml. Obtain Leal et al. (2024), Table 3; see docs/USAGE.md.")
        sys.exit(77)
    digest = hashlib.sha256(args.database.read_bytes()).hexdigest()
    print("External database SHA-256:", digest)
    # Use the staged copy, including when --database overrides the environment.
    env = os.environ.copy()
    env.pop("LTFD_STANDARD_PROPS", None)
    directory = "CO2_H2O_G_standard_at_T_and_P" if args.case == "standard" else "CO2_H2O_minimization"
    with tempfile.TemporaryDirectory(prefix="standard properties ") as tmp:
        root = Path(tmp)
        case = root / BASE / directory
        case.mkdir(parents=True)
        (root / DB).parent.mkdir(parents=True)
        shutil.copy2(ROOT / DB, root / DB)
        shutil.copy2(args.database, (root / DB).parent / "standardProps.yaml")
        result = subprocess.run([str(args.executable.resolve())], cwd=case, capture_output=True,
                                text=True, timeout=3500, env=env)
        print(result.stdout)
        if result.returncode:
            raise ValueError(f"exit {result.returncode}: {result.stderr[-3000:]}")
        if args.case == "standard":
            matches = re.findall(r"^Gibbs padrão de (.+?) em T=(\S+) K e P=(\S+) Pa = (\S+) J/mol$", result.stdout, re.M)
            expected = {"Water2B(l)", "CO2_induced(l)", "Water2B(g)", "CO2_induced(g)"}
            if len(matches) != 4 or {m[0] for m in matches} != expected:
                raise ValueError("missing or duplicate standard Gibbs property")
            if any(float(t) != 300 or float(p) != 1e6 or not math.isfinite(float(g)) for _, t, p, g in matches):
                raise ValueError("wrong standard property conditions or nonfinite value")
            # Freeze the four standard Gibbs energies as a local non-regression baseline.
            compare_or_freeze("gibbs_standard_tp", {f"{m[0]}": float(m[3]) for m in matches})
            print("No historical output available; local non-regression baseline compared.")
        else:
            if "NLOPT failed" in result.stdout:
                raise ValueError("optimizer reported failure")
            lines = (case / "output.txt").read_text().splitlines()
            rows = [[float(v) for v in line.split()] for line in lines[1:] if line.strip()]
            if len(rows) != 18 or any(len(row) != 8 for row in rows):
                raise ValueError("incomplete binary Gibbs output")
            for row, old in zip(rows, REF["rows"]):
                if not all(math.isfinite(v) for v in row) or row[1:3] != old[1:3] or row[0] <= 0:
                    raise ValueError("invalid binary Gibbs conditions")
                if any(not 0 <= v <= 1 for v in row[3:7]):
                    raise ValueError("invalid binary Gibbs phase fractions")
            print("Historical max absolute differences per column:",
                  [max(abs(row[i]-old[i]) for row, old in zip(rows, REF["rows"])) for i in range(8)])
            # Freeze the 18x8 output table as a local non-regression baseline.
            compare_or_freeze("gibbs_binary", flatten("output", rows))
            print("Source version of historical output and acceptance tolerances not established.")
        print("Structural investigation only; no scientific validation of the supplied database.")


if __name__ == "__main__":
    main()
