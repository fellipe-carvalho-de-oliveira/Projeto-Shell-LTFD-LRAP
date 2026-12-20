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
from check_water_co2_minG_polish import check_salted_case

# Salt concentrations follow the verified local report and published input order.
CASE_CONFIG = {
    "water_co2": (None, []),
    "water_co2_minG": (None, []),
    "water_co2_NaCl": ("NaCl", [1.0, 3.0, 5.0]),
    "water_co2_KCl": ("KCl", [2.0, 4.0]),
    "water_co2_NaHCO3": ("NaHCO3", [0, .01, .1, 1, .01, .1, 1, 0, .01, .1, 1] + [.01, .1, 1] * 6),
    "water_co2_NaHCO3_minG": ("NaHCO3", [0, .01, .1, 1, .01, .1, 1, 0, .01, .1, 1] + [.01, .1, 1] * 6),
    # 84 experimental conditions embedded in the source: 28 each at 1.0, 0.1 and 0.01 mol/kg NaHCO3.
    "water_co2_NaHCO3_expe_data": ("NaHCO3", [1.0] * 28 + [0.1] * 28 + [0.01] * 28),
}
METRICS = {
    "temperature_K": r"^  T = (\S+) K",
    "pressure_Pa": r"^  P = (\S+) Pa",
    "pressure_bar": r"^  P = \S+ Pa \((\S+) bar\)",
    "norm_equations": r"^Norma das equacoes: (\S+)",
    "ph_final": r"^[ \t]*pH final: (\S+)",
}

# The bicarbonate reference also records charge and CO2 phase properties.
BICARBONATE_METRICS = {
    "liquid_charge_solver": r"^Carga liquida no solver: (\S+)",
    "m_co2_liq": r"^  m_CO2_liq = (\S+)",
    "x_co2_liq": r"^  x_CO2_liq = (\S+)",
    "y_co2_vap": r"^  y_CO2_vap = (\S+)",
}


# Preserve the original summary key norm_equations, which in this variant
# stores the Gibbs objective (not a residual norm).
BICARBONATE_GIBBS_METRICS = {
    "norm_equations": r"^Valor da funcao objetivo G: (\S+)",
    "liquid_charge_solver": r"^Carga liquida na solucao final: (\S+)",
    "max_abs_constraint": r"^Max \|restricao\|: (\S+)",
    "nlopt_numevals": r"^Numero de avaliacoes: (\S+)",
    "nlopt_status": r"^Status NLopt: (\S+)",
}


# Reject incomplete runs even when the original executable returns zero.
def parse_report(report, case_name):
    salt, molalities = CASE_CONFIG[case_name]
    if "COMPARAÇÃO FINAL DE TODOS OS pH" not in report or "[ERRO]" in report:
        raise ValueError("missing final table or error reported by solver")
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    cases = {}
    quality_errors = []
    bicarbonate = salt == "NaHCO3"
    patterns = METRICS | (BICARBONATE_METRICS if bicarbonate else {})
    gibbs = case_name in ("water_co2_minG", "water_co2_NaHCO3_minG")
    salted_gibbs = gibbs and bicarbonate
    if salted_gibbs:
        patterns = patterns | BICARBONATE_GIBBS_METRICS
    elif gibbs:
        # The original Gibbs summary does not contain a Newton residual norm.
        patterns = {key: value for key, value in patterns.items() if key != "norm_equations"}
    reaction_max = 0.0
    fugacity_max = 0.0
    # The bicarbonate report records salt molality in its final table, not in each header.
    if bicarbonate:
        table = report.split("COMPARAÇÃO FINAL DE TODOS OS pH", 1)[1]
        rows = [line.split() for line in table.splitlines() if re.match(r"^\s*\d+\s", line)]
        if len(rows) != len(molalities):
            raise ValueError("incomplete bicarbonate final table")
        for i, row in enumerate(rows):
            # The experimental-data variant has no pH_adv column (8 columns instead of 9).
            columns = 8 if case_name == "water_co2_NaHCO3_expe_data" else 9
            if len(row) != columns or int(row[0]) != i + 1 or float(row[3]) != molalities[i]:
                raise ValueError(f"wrong bicarbonate table row {i + 1}")
    for i in range(1, len(parts), 2):
        case, block = parts[i:i + 2]
        if case in cases:
            raise ValueError(f"duplicate case {case}")
        if not re.search(r"^Convergencia: Sim$", block, re.M):
            raise ValueError(f"case {case}: no convergence")
        if not re.search(r"^\[ELETRONEUTRALIDADE\] OK:", block, re.M):
            quality_errors.append(f"case {case}: no electroneutrality approval")
        if not re.search(r"^\[Conservação\] Diferença \(final - inicial\):", block, re.M):
            raise ValueError(f"case {case}: no elemental balance report")
        # The source already checks conservation using its own tolerance.
        # Confirm the molality for salted cases, including repeated T/P points.
        if salt and not bicarbonate:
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
        if len(values) != (9 if bicarbonate else 10 if salt else 8) or not all(math.isfinite(float(x)) for x in values):
            raise ValueError(f"case {case}: invalid phase fractions")
        # Record thermodynamic consistency separately from the saved pH regression.
        if gibbs:
            residuals = re.findall(r"^[ \t]*Reação \d+: (\S+)$", block, re.M)
            fugacity = re.findall(r"^ln\(fug_Liq/fug_Vap\) para (?:H2O|CO2): (\S+)$", block, re.M)
            energy_pattern = (BICARBONATE_GIBBS_METRICS["norm_equations"]
                              if salted_gibbs else r"^G final \(J\): (\S+)$")
            energy = re.findall(energy_pattern, block, re.M)
            if len(residuals) != 3 or len(fugacity) != 2 or len(energy) != 1:
                raise ValueError(f"case {case}: incomplete Gibbs consistency diagnostics")
            if not all(math.isfinite(float(x)) for x in residuals + fugacity + energy):
                raise ValueError(f"case {case}: non-finite Gibbs diagnostics")
            reaction_max = max(reaction_max, *(abs(float(x)) for x in residuals))
            fugacity_max = max(fugacity_max, *(abs(float(x)) for x in fugacity))
        metrics = {}
        for key, pattern in patterns.items():
            matches = re.findall(pattern, block, re.M)
            if len(matches) != 1:
                raise ValueError(f"case {case}: missing or repeated {key}")
            metrics[key] = float(matches[0])
            if not math.isfinite(metrics[key]):
                raise ValueError(f"case {case}: non-finite {key}")
        # Check physical acceptance against the configured feed and allow only roundoff recovery.
        if salted_gibbs:
            index = int(case) - 1
            if not 0 <= index < len(molalities):
                raise ValueError(f"case {case}: no configured feed")
            try:
                check_salted_case(block, molalities[index])
            except ValueError as error:
                quality_errors.append(f"case {case}: {error}")
            # Cross-check the optimizer's raw code against the final summary.
            raw_status = re.findall(r"^\[REACTIVE_POLISH\] nlopt_status=(-?\d+) ", block, re.M)
            status = metrics["nlopt_status"]
            if len(raw_status) != 1 or int(raw_status[0]) != status:
                quality_errors.append(f"case {case}: inconsistent NLopt status")
            if status <= 0 and status != -4:
                quality_errors.append(f"case {case}: non-success NLopt status {status:.0f}")
        cases[case] = metrics
    if salted_gibbs:
        print("Reference field norm_equations denotes the Gibbs objective, not a norm.")
    if gibbs:
        print(f"Gibbs consistency diagnostics: max |lnQ-lnK|={reaction_max}; max |ln(fL/fV)|={fugacity_max}")
        print("Gibbs pH regression is not a certification of thermodynamic consistency.")
    return cases, quality_errors


# Preserve the established absolute-or-scaled regression rule and PC tolerances.
def compare(report, reference, case_name):
    actual, quality_errors = parse_report(report, case_name)
    expected = reference["metrics"]["cases"]
    if list(actual) != [str(i) for i in range(1, reference["metrics"]["case_count"] + 1)]:
        raise ValueError(f"incomplete or reordered cases: {list(actual)}")
    if set(actual) != set(expected):
        raise ValueError("case IDs differ from PC")
    errors = []
    maximum = {key: 0.0 for key in next(iter(expected.values()))}
    for case, local in expected.items():
        for key, value in local.items():
            remote = actual[case][key]
            diff = abs(value - remote)
            maximum[key] = max(maximum[key], diff)
            # A verified roundoff recovery may have a different code from the saved run.
            if key == "nlopt_status" and case_name == "water_co2_NaHCO3_minG" and remote == -4:
                continue
            scaled = diff / max(abs(value), abs(remote), 1.0)
            if not (diff <= reference["tolerances"]["abs"] or scaled <= reference["tolerances"]["rel"]):
                errors.append(f"case {case}: {key}: PC={value!r}, GitHub={remote!r}")
    print(f"Compared {len(actual)} cases; maximum absolute differences: {maximum}")
    print("PC normalized report SHA-256:", reference["normalized_log_sha256"])
    print("GitHub normalized report SHA-256:", normalized_hash(report))
    if errors or quality_errors:
        raise ValueError("\n".join(errors + quality_errors))


# Monitor the original output file while it runs without editing the solver.
def run_monitored(executable, case_name):
    deadline = time.monotonic() + (3500 if case_name in ("water_co2", "water_co2_NaHCO3_minG", "water_co2_NaHCO3_expe_data") else 1700)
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
