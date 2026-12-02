"""Run the original H2O/CO2 reactive equilibrium cases and compare against the PC."""

import argparse
import json
import math
import re
import subprocess
import sys
import time
from pathlib import Path

from check_diagnostic import normalized_hash

# Salt concentrations follow the verified local report and published input order.
CASE_CONFIG = {
    "water_co2": (None, []),
    "water_co2_NaCl": ("NaCl", [1.0, 3.0, 5.0]),
    "water_co2_KCl": ("KCl", [2.0, 4.0]),
}
METRICS = {
    "temperature_K": r"^  T = (\S+) K",
    "pressure_Pa": r"^  P = (\S+) Pa",
    "pressure_bar": r"^  P = \S+ Pa \((\S+) bar\)",
    "norm_equations": r"^Norma das equacoes: (\S+)",
    "ph_final": r"^[ \t]*pH final: (\S+)",
}


# Reject incomplete runs even when the original executable returns zero.
def parse_report(report, case_name):
    salt, molalities = CASE_CONFIG[case_name]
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
        # Confirm the molality for salted cases, including repeated T/P points.
        if salt:
            molality = re.search(r"^  m\(" + re.escape(salt) + r"\) = (\S+) mol/kg_H2O", block, re.M)
            index = int(case) - 1
            if not molality or index < 0 or index >= len(molalities) or float(molality[1]) != molalities[index]:
                raise ValueError(f"case {case}: wrong salt molality")
        # Check all phase fractions were reported and are finite.
        fractions = block.split("Frações molares por especie:", 1)
        if len(fractions) != 2:
            raise ValueError(f"case {case}: missing phase fractions")
        values = re.findall(r"^[ \t]+(?:H2O|CO2|H\+|OH-|HCO3-|CO3-2|Na\+|K\+|Cl-) = (\S+)$",
                            fractions[1].split("==========", 1)[0], re.M)
        if len(values) != (10 if salt else 8) or not all(math.isfinite(float(x)) for x in values):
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
def compare(report, reference, case_name):
    actual = parse_report(report, case_name)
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


# Monitor the original output file while it runs without editing the solver.
def run_monitored(executable, case_name):
    deadline = time.monotonic() + (3500 if case_name == "water_co2" else 1700)
    before = set(Path.cwd().glob("otimizacao_*.txt"))
    last_progress = None
    # Use inherited stdout/stderr; never buffer the entire run until termination.
    with subprocess.Popen([executable]) as process:
        try:
            while process.poll() is None:
                reports = set(Path.cwd().glob("otimizacao_*.txt")) - before
                if len(reports) == 1:
                    report = next(iter(reports))
                    # Original files contain a footer after each completed point.
                    content = report.read_bytes()
                    completed = len(re.findall(rb"^Elapsed Time:", content, re.M))
                    started = len(re.findall(rb"^Caso \d+[ \t]*$", content, re.M))
                    progress = (started, completed)
                    if progress != last_progress:
                        print(f"{case_name}: points started={started}, completed={completed}", flush=True)
                        last_progress = progress
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise TimeoutError(f"{case_name}: operational limit exceeded; last progress={last_progress}")
                time.sleep(min(5, remaining))
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()
        status = process.returncode
    reports = set(Path.cwd().glob("otimizacao_*.txt")) - before
    if len(reports) != 1:
        raise ValueError(f"expected one fresh report, found {len(reports)}")
    return status, reports.pop()


# Require a new report and never compare an old output from another invocation.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=CASE_CONFIG, default="water_co2")
    parser.add_argument("--report", type=Path)
    parser.add_argument("executable", nargs="?")
    args = parser.parse_args()
    reference = json.loads((Path(__file__).resolve().parent /
                            f"references/{args.case}.current.json").read_text())
    if args.report:
        compare(args.report.read_text(), reference, args.case)
        return
    if not args.executable:
        parser.error("provide an executable or --report")
    status, report = run_monitored(args.executable, args.case)
    if status != reference["return_code"] or status != 0:
        raise ValueError(f"unexpected exit status {status}")
    compare(report.read_text(), reference, args.case)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
