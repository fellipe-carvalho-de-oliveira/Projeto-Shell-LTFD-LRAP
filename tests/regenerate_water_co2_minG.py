"""Cross-check salt-free water/CO2 reports before regenerating the minG pH baseline."""

import argparse
from datetime import date
import json
from pathlib import Path
import re
import subprocess

from check_diagnostic import normalized_hash
from check_water_co2 import parse_report
from check_water_co2_minG_polish import check_case, fields, numbers

ROOT = Path(__file__).resolve().parents[1]
REFERENCE = ROOT / "tests/references/water_co2_minG.current.json"
MODELS = ("DebyeHuckelOnly", "DebyeHuckelBorn")
CASE_IDS = list(map(str, range(1, 38)))
FEED = (0.1, 1.8, 1.1)
PH_LIMIT = 1e-6


# Verify the reported model, feed, convergence, and physical quality of each point.
def read_report(path, case_name, model):
    report = path.read_text(encoding="utf-8")
    if fields(report, r"^Ionic model: (\w+)$") != model:
        raise ValueError(f"{path.name}: incorrect ionic model")
    cases, errors = parse_report(report, case_name)
    if list(cases) != CASE_IDS or errors:
        raise ValueError(f"{path.name}: incomplete cases or physical errors: {errors}")
    if "[WARN] calculate_pH falhou" in report:
        raise ValueError(f"{path.name}: pH fallback invoked")
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    residuals = []
    for case, block in zip(parts[1::2], parts[2::2]):
        feed = numbers(fields(block, r"^\[Balanço\] Totais pós-flash inicial \(mol\):[ \t]+"
                              r"C = (\S+), H = (\S+), O = (\S+)$"))
        if feed != FEED:
            raise ValueError(f"{path.name} case {case}: unexpected feed {feed}")
        # Check the original polisher acceptance, or the Newton equation convergence.
        if case_name == "water_co2_minG":
            check_case(block)
        elif not 0.0 <= cases[case]["norm_equations"] <= 1e-8:
            raise ValueError(f"{path.name} case {case}: Newton equation norm exceeds 1e-8")
        # Independently check the final reaction and phase residuals printed by both drivers.
        chemical = numbers(re.findall(r"^[ \t]*Reação \d+: (\S+)$", block, re.M))
        phase = numbers(re.findall(r"^ln\(fug_Liq/fug_Vap\) para (?:H2O|CO2): (\S+)$", block, re.M))
        if len(chemical) != 3 or len(phase) != 2:
            raise ValueError(f"{path.name} case {case}: incomplete equilibrium residuals")
        residuals.append((max(map(abs, chemical)), max(map(abs, phase))))
        if max(residuals[-1]) > 1e-6:
            raise ValueError(f"{path.name} case {case}: equilibrium residuals exceed 1e-6")
    print(f"{case_name} {model}: 37/37; max reaction={max(r[0] for r in residuals):.9e}; "
          f"max phase={max(r[1] for r in residuals):.9e}")
    return cases, report


# Compare identical conditions against the legacy reference and each independent Newton solution.
def cross_validate(reports, reference):
    legacy = reference.get("legacy_metrics", reference["metrics"])
    maxima = {}
    for model in MODELS:
        gibbs, newton = reports[model]
        differences = {}
        print(f"\n### {model}\n\n| Case | T (K) | P (bar) | pH minG | pH Newton | abs(ΔpH) |")
        print("|---:|---:|---:|---:|---:|---:|")
        for case in CASE_IDS:
            actual, expected = gibbs[case], newton[case]
            for field in ("temperature_K", "pressure_Pa", "pressure_bar"):
                if actual[field] != expected[field] or actual[field] != legacy["cases"][case][field]:
                    raise ValueError(f"{model} case {case}: changed {field}")
            diff = abs(actual["ph_final"] - expected["ph_final"])
            differences[case] = diff
            print(f"| {case} | {actual['temperature_K']:.1f} | {actual['pressure_bar']:.1f} | "
                  f"{actual['ph_final']:.12f} | {expected['ph_final']:.12f} | {diff:.9e} |")
        worst = max(differences, key=differences.get)
        maxima[model] = differences[worst]
        print(f"\nMaximum abs(ΔpH) = {maxima[model]:.9e} (case {worst}).")
    if max(maxima.values()) > PH_LIMIT:
        raise ValueError(f"cross-validation exceeds {PH_LIMIT}: {maxima}")
    return maxima


# Preserve the archived metadata and metrics, updating only the accepted pH values.
def regenerate(reference, cases, report, source, maxima, run_date):
    legacy = reference.get("legacy_metrics", reference["metrics"])
    reference["legacy_metrics"] = legacy
    reference["metrics"] = {**legacy, "cases": {
        case: {**old, "ph_final": cases[case]["ph_final"]}
        for case, old in legacy["cases"].items()
    }}
    reference["regenerated"] = {
        "date": run_date.isoformat(),
        "base_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "reason": "Use physically accepted post-SLSQP Newton-polished pH after same-model cross-validation.",
        "ionic_model": MODELS[0],
        "command": ["<BUILD>/water_co2_minG"],
        "source": source.name,
        "normalized_log_sha256": normalized_hash(report),
        "max_abs_ph_difference_by_model": maxima,
    }
    REFERENCE.write_text(json.dumps(reference, indent=2, sort_keys=True, allow_nan=False) + "\n")


# Validate all four complete reports before any write to the reference.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ming_only", type=Path)
    parser.add_argument("newton_only", type=Path)
    parser.add_argument("ming_born", type=Path)
    parser.add_argument("newton_born", type=Path)
    parser.add_argument("--date", type=date.fromisoformat, required=True)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    reference = json.loads(REFERENCE.read_text())
    ming_only, report = read_report(args.ming_only, "water_co2_minG", MODELS[0])
    newton_only, _ = read_report(args.newton_only, "water_co2", MODELS[0])
    ming_born, _ = read_report(args.ming_born, "water_co2_minG", MODELS[1])
    newton_born, _ = read_report(args.newton_born, "water_co2", MODELS[1])
    maxima = cross_validate({MODELS[0]: (ming_only, newton_only), MODELS[1]: (ming_born, newton_born)}, reference)
    if args.regenerate:
        regenerate(reference, ming_only, report, args.ming_only, maxima, args.date)


if __name__ == "__main__":
    main()
