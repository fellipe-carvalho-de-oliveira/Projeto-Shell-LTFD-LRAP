"""Execute the original derivative diagnostics; no historical numerical baseline exists."""

import argparse
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from baseline import compare_or_freeze, flatten  # noqa: E402
CASES = {
    "gibbs_total_derivatives": ("test_derivatives_of_Gtotal", ["n[0]", "n[1]", "n[2]", "n[3]"], "Var"),
    "chemical_potential_derivatives": ("teste_derivatives_of_chemical_potencial", ["0", "0", "1", "1"], "Componente"),
}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASES, required=True)
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    directory, labels, header = CASES[args.case]
    relative = Path("examples/pcsaft/cpp/minimizationGibbsEnergyTest_Phase_Equilibrium") / directory
    with tempfile.TemporaryDirectory(prefix="gibbs-derivatives-") as tmp:
        scratch = Path(tmp)
        cwd = scratch / relative
        cwd.mkdir(parents=True)
        database = scratch / "databases/pcsaft"
        database.mkdir(parents=True)
        shutil.copy2(ROOT / "databases/pcsaft/pabsch_et_al.yml", database)
        # Preserve the declared original standard-property input in the isolated tree.
        shutil.copy2(ROOT / "databases/pcsaft/standardProps.yaml", database)
        run = subprocess.run([str(args.executable.resolve())], cwd=cwd, capture_output=True,
                             text=True, timeout=280)
        print(run.stdout)
        if run.returncode:
            raise ValueError(f"diagnostic exited with {run.returncode}: {run.stderr}")
        lines = run.stdout.splitlines()
        heads = [i for i, line in enumerate(lines) if line.split("\t")[0] == header]
        if len(heads) != 1:
            raise ValueError("missing or ambiguous derivative table")
        rows = [line.split() for line in lines[heads[0]+1:] if line.strip()]
        if len(rows) != len(labels) or [r[0] for r in rows] != labels:
            raise ValueError("wrong derivative coverage or order")
        if any(len(r) != 4 for r in rows):
            raise ValueError("incomplete derivative row")
        values = [list(map(float, r[1:])) for r in rows]
        if not all(math.isfinite(v) for r in values for v in r):
            raise ValueError("nonfinite derivative or reported error")
        if any(r[2] < 0 for r in values):
            raise ValueError("negative reported relative error")
        print("Maximum reported relative error:", max(r[2] for r in values))
        # Compare with the frozen local output (non-regression baseline, not a scientific validation).
        compare_or_freeze(args.case, flatten("derivatives", values))
        print("Structural diagnostic plus local non-regression baseline; no original acceptance tolerance.")


if __name__ == "__main__":
    main()
