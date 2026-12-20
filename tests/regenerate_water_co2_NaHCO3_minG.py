"""Validate the bicarbonate minG solution against independent Born-model Newton reports."""

import argparse
from datetime import date
import json
from pathlib import Path
import re
import subprocess

from check_diagnostic import normalized_hash
from check_water_co2 import CASE_CONFIG, parse_report, compare
from check_water_co2_minG_polish import check_summary_gibbs, fields, numbers

ROOT = Path(__file__).resolve().parents[1]
CASE = "water_co2_NaHCO3_minG"
REFERENCE = ROOT / "tests/references" / f"{CASE}.current.json"
CASE_IDS = list(map(str, range(1, 30)))
LIMIT = 1.e-8


# Load a complete report and check the common feed and every final equilibrium residual.
def read_report(path, case_name):
    report = path.read_text(encoding="utf-8")
    cases, errors = parse_report(report, case_name)
    if list(cases) != CASE_IDS or errors or "[WARN] calculate_pH falhou" in report:
        raise ValueError(f"{path.name}: incomplete or physically invalid report: {errors}")
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    details = {}
    for case, block in zip(parts[1::2], parts[2::2]):
        # Both drivers use the same feed molality on a 0.9 mol water basis.
        feed = numbers(fields(block, r"^\[Feed\] Inventario alimentado por especie \(mol\):\n"
                              r"  H2O = (\S+)\n  CO2 = (\S+)\n(?:[^\n]+\n){4}  Na\+ = (\S+)$"))
        salt = CASE_CONFIG[CASE][1][int(case) - 1]
        expected = (0.9, 0.1, salt * (0.9 * 0.01801528))
        if any(abs(a - b) > 1.e-15 for a, b in zip(feed, expected)):
            raise ValueError(f"{path.name} case {case}: unexpected feed {feed}")
        if case_name != CASE and not 0 <= cases[case]["norm_equations"] <= LIMIT:
            raise ValueError(f"{path.name} case {case}: Newton equation norm too large")
        reaction = numbers(re.findall(r"^[ \t]*Reação \d+: (\S+)$", block, re.M))
        phase = numbers(re.findall(r"^ln\(fug_Liq/fug_Vap\) para (?:H2O|CO2): (\S+)$", block, re.M))
        fractions = numbers(re.findall(r"^[ \t]+(?:H2O|CO2|H\+|OH-|HCO3-|CO3-2|Na\+) = (\S+)$",
                                       block.split("Frações molares por especie:", 1)[1].split("==========", 1)[0], re.M))
        if len(reaction) != 3 or len(phase) != 2 or len(fractions) != 9:
            raise ValueError(f"{path.name} case {case}: incomplete diagnostics")
        if max(map(abs, reaction + phase)) > LIMIT:
            raise ValueError(f"{path.name} case {case}: equilibrium residual above {LIMIT}")
        details[case] = (max(map(abs, reaction)), max(map(abs, phase)), fractions)
    return cases, details, report


# Compare all nine phase mole fractions and pH before allowing any reference write.
def cross_validate(gibbs, newton, reference):
    gcases, gdetails, _ = gibbs
    ncases, ndetails, _ = newton
    legacy = reference.get("legacy_metrics", reference["metrics"])
    differences = {}
    print("| Ponto | T (K) | P (bar) | m NaHCO3 (mol/kg) | pH minG | pH Newton | abs(ΔpH) | max abs(Δx,Δy) |")
    print("|---:|---:|---:|---:|---:|---:|---:|---:|")
    for case in CASE_IDS:
        g, n = gcases[case], ncases[case]
        for field in ("temperature_K", "pressure_Pa", "pressure_bar"):
            if g[field] != n[field] or g[field] != legacy["cases"][case][field]:
                raise ValueError(f"case {case}: mismatched {field}")
        ph = abs(g["ph_final"] - n["ph_final"])
        fraction = max(abs(a - b) for a, b in zip(gdetails[case][2], ndetails[case][2]))
        differences[case] = (ph, fraction)
        salt = CASE_CONFIG[CASE][1][int(case) - 1]
        print(f"| {case} | {g['temperature_K']:.1f} | {g['pressure_bar']:.1f} | {salt:g} | "
              f"{g['ph_final']:.12f} | {n['ph_final']:.12f} | {ph:.9e} | {fraction:.9e} |")
    maxima = tuple(map(max, zip(*differences.values())))
    for name, index in (("pH", 0), ("fractions", 1)):
        worst = max(differences, key=lambda c: differences[c][index])
        print(f"Maximum abs difference ({name}) = {maxima[index]:.9e}, case {worst}")
    if max(maxima) > LIMIT:
        raise ValueError(f"same-model cross-validation exceeds {LIMIT}: {maxima}")
    return maxima


# Preserve the original metrics and tolerances; refresh every field from accepted final reports.
def regenerate(reference, gibbs, source, maxima, run_date):
    cases, _, report = gibbs
    # Refuse to write unless every saved Gibbs objective equals R*T*G/RT_raw of its polished state.
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    for case, block in zip(parts[1::2], parts[2::2]):
        if check_summary_gibbs(block) != cases[case]["norm_equations"]:
            raise ValueError(f"case {case}: saved Gibbs objective differs from the summary")
    legacy = reference.get("legacy_metrics", reference["metrics"])
    reference["legacy_metrics"] = legacy
    # Preserve metadata from the original report across repeated regenerations.
    if "legacy_report" not in reference:
        reference["legacy_report"] = {
            key: reference[key] for key in ("source", "normalized_log_sha256", "commands", "note")
        }
    reference["metrics"] = {**legacy, "cases": cases}
    reference["source"] = source.name
    reference["normalized_log_sha256"] = normalized_hash(report)
    reference["commands"] = {
        "build": ["cmake", "--build", "<BUILD>", "--target", CASE],
        "run": ["<BUILD>/water_co2_NaHCO3_minG"],
    }
    reference["note"] = "Regenerated after physical acceptance and same-model Newton cross-validation."
    base_commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    # Record only a commit object that belongs to the history of this checkout.
    for command in (["git", "cat-file", "-e", f"{base_commit}^{{commit}}"],
                    ["git", "merge-base", "--is-ancestor", base_commit, "HEAD"]):
        if subprocess.run(command, cwd=ROOT, capture_output=True).returncode != 0:
            raise ValueError(f"base commit {base_commit} is not in the repository history")
    reference["regenerated"] = {
        "date": run_date.isoformat(),
        "base_commit": base_commit,
        "reason": "Complete sodium Gibbs contribution and physically accepted analytical post-SLSQP polish.",
        "ionic_model": "DebyeHuckelBorn",
        "max_abs_ph_difference": maxima[0],
        "max_abs_phase_fraction_difference": maxima[1],
    }
    compare(report, reference, CASE)
    REFERENCE.write_text(json.dumps(reference, indent=1, sort_keys=True, allow_nan=False) + "\n")


# Validate both reports before touching the saved reference.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ming", type=Path)
    parser.add_argument("newton", type=Path)
    parser.add_argument("--date", type=date.fromisoformat, required=True)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    reference = json.loads(REFERENCE.read_text())
    gibbs = read_report(args.ming, CASE)
    newton = read_report(args.newton, "water_co2_NaHCO3")
    # Verify the effective ionic model and the independent analytical Newton mode.
    for name, report in ((CASE, gibbs[2]), ("water_co2_NaHCO3", newton[2])):
        if fields(report, r"^\[Config\] LIQ_RXN_IONIC_MODEL = (\w+)$") != "DebyeHuckelBorn":
            raise ValueError(f"{name}: wrong ionic model")
    if fields(newton[2], r"^\[Config\] SOLVER_EXECUTION_MODE = (\w+)$") != "solver_only_analytical":
        raise ValueError("Newton must use its analytical Jacobian")
    maxima = cross_validate(gibbs, newton, reference)
    if args.regenerate:
        regenerate(reference, gibbs, args.ming, maxima, args.date)


if __name__ == "__main__":
    main()
