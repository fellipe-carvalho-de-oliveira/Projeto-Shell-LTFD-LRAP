"""Run the original H2O/CO2 case and compare its 37 points against the PC."""

import json
import math
import re
import subprocess
import sys
from pathlib import Path

from check_diagnostic import normalized_hash

NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
METRICS = {
    "temperature_K": r"^  T = (\S+) K",
    "pressure_Pa": r"^  P = (\S+) Pa",
    "pressure_bar": r"^  P = \S+ Pa \((\S+) bar\)",
    "norm_equations": r"^Norma das equacoes: (\S+)",
    "ph_final": r"^[ \t]*pH final: (\S+)",
}


# Reject incomplete runs even when the original executable returns zero.
def parse_report(report):
    if "COMPARAÇÃO FINAL DE TODOS OS pH" not in report or "[ERRO]" in report:
        raise ValueError("missing final table or error reported by solver")
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    cases = {}
    for i in range(1, len(parts), 2):
        case, block = parts[i:i + 2]
        if case in cases:
            raise ValueError(f"duplicate case {case}")
        if not re.search(r"^Convergencia: Sim$", block, re.M):
            raise ValueError(f"case {case}: no convergence")
        if not re.search(r"^\[ELETRONEUTRALIDADE\] OK:", block, re.M):
            raise ValueError(f"case {case}: no electroneutrality approval")
        if not re.search(r"^\[Conservação\] Diferença \(final - inicial\):", block, re.M):
            raise ValueError(f"case {case}: no elemental balance report")
        # The source already checks conservation using its own tolerance.
        # Check that all eight phase fractions were reported and are finite.
        fractions = block.split("Frações molares por especie:", 1)
        if len(fractions) != 2:
            raise ValueError(f"case {case}: missing phase fractions")
        values = re.findall(r"^[ \t]+(?:H2O|CO2|H\+|OH-|HCO3-|CO3-2) = (\S+)$",
                            fractions[1].split("==========", 1)[0], re.M)
        if len(values) != 8 or not all(math.isfinite(float(x)) for x in values):
            raise ValueError(f"case {case}: invalid phase fractions")
        metrics = {}
        for key, pattern in METRICS.items():
            matches = re.findall(pattern, block, re.M)
            if len(matches) != 1:
                raise ValueError(f"case {case}: missing or repeated {key}")
            metrics[key] = float(matches[0])
            if not math.isfinite(metrics[key]):
                raise ValueError(f"case {case}: non-finite {key}")
        cases[case] = metrics
    return cases


# Preserve the established absolute-or-scaled regression rule and PC tolerances.
def compare(report, reference):
    actual = parse_report(report)
    expected = reference["metrics"]["cases"]
    if list(actual) != [str(i) for i in range(1, reference["metrics"]["case_count"] + 1)]:
        raise ValueError(f"incomplete or reordered cases: {list(actual)}")
    if set(actual) != set(expected):
        raise ValueError("case IDs differ from PC")
    errors = []
    maximum = {key: 0.0 for key in METRICS}
    for case, local in expected.items():
        for key, value in local.items():
            remote = actual[case][key]
            diff = abs(value - remote)
            maximum[key] = max(maximum[key], diff)
            scaled = diff / max(abs(value), abs(remote), 1.0)
            if not (diff <= reference["tolerances"]["abs"] or scaled <= reference["tolerances"]["rel"]):
                errors.append(f"case {case}: {key}: PC={value!r}, GitHub={remote!r}")
    print(f"Compared {len(actual)} cases; maximum absolute differences: {maximum}")
    print("PC normalized report SHA-256:", reference["normalized_log_sha256"])
    print("GitHub normalized report SHA-256:", normalized_hash(report))
    if errors:
        raise ValueError("\n".join(errors))


# Require a new report and never compare an old output from another invocation.
def main():
    reference = json.loads((Path(__file__).resolve().parent /
                            "references/water_co2.current.json").read_text())
    if sys.argv[1:2] == ["--report"]:
        compare(Path(sys.argv[2]).read_text(), reference)
        return
    before = set(Path.cwd().glob("otimizacao_*.txt"))
    result = subprocess.run([sys.argv[1]], capture_output=True, text=True)
    print(result.stdout + result.stderr, end="")
    reports = set(Path.cwd().glob("otimizacao_*.txt")) - before
    if result.returncode != reference["return_code"] or result.returncode != 0:
        raise ValueError(f"unexpected exit status {result.returncode}")
    if len(reports) != 1:
        raise ValueError(f"expected one fresh report, found {len(reports)}")
    compare(reports.pop().read_text(), reference)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
