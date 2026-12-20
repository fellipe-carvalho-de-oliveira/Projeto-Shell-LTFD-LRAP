"""Run a salted Gibbs example using newly computed flash compositions.

Historical and integrated cases are deliberately distinct: the original Gibbs
report used a different molFracEquilibrium.dat. Do not assert its metrics
against a newly generated feed.
"""

import argparse
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

from check_diagnostic import normalized_hash
from check_pabsch_nacl import CASE_CONFIG, ROOT, check_progress, check_table, input_conditions

CONFIG = ROOT / "tests/gibbs_case_config.json"
# The C++ reports still print the original 1e-12 mole-fraction tolerance; it is kept as a diagnostic.
ORIGINAL_FRACTION_TOL = 1e-12
# Acceptance criterion adopted on 2026-12-05: max_i |ln f_i^L - ln f_i^V| <= 1e-6 at the local solution.
LOG_FUGACITY_TOL = 1e-6


# Require a unique finite scalar for each report field.
def scalar(pattern, block):
    matches = re.findall(pattern, block, re.M)
    if len(matches) != 1:
        raise ValueError(f"missing or ambiguous report field: {pattern}")
    value = float(matches[0])
    if not math.isfinite(value):
        raise ValueError(f"non-finite report field: {pattern}")
    return value


# Read all case blocks and the exact reported isofugacity input row.
def parse_report(report, conditions, input_rows, abs_tol, species, valence, *, out_residuals=None):
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    if (len(parts) != 1 + 2 * len(conditions) or
            parts[1::2] != [str(i) for i in range(1, len(conditions) + 1)]):
        raise ValueError("incomplete or unordered Gibbs report")
    if "[ERRO]" in report:
        raise ValueError("Gibbs report contains a solver error")
    metrics = {}
    errors = []
    for n, block, condition, row in zip(parts[1::2], parts[2::2], conditions, input_rows):
        if "==================== FIM DO RELATORIO" not in block:
            raise ValueError(f"case {n}: incomplete report")
        t = scalar(r"^  T = (\S+) K$", block)
        p = scalar(r"^  P = (\S+) Pa", block)
        pb = scalar(r"^  P = \S+ Pa \((\S+) bar\)$", block)
        m = scalar(r"^  Molalidade \(KCl\) = (\S+) mol/kg$", block)
        # The legacy report label says KCl even for KNO3. Verify actual species.
        if ("Componentes (Liq): Water2B, CO2_induced, " + ", ".join(species) not in block or
                "Componentes (Vap): Water2B, CO2_induced" not in block):
            raise ValueError(f"case {n}: unexpected liquid species")
        if (Decimal(str(pb)), Decimal(str(t)), Decimal(str(m))) != condition or Decimal(str(p)) != condition[0] * Decimal(100000):
            raise ValueError(f"case {n}: input conditions differ")
        g_global = scalar(r"^G\(global\): (\S+)$", block)
        g_local = scalar(r"^G\(local\): (\S+)$", block)
        beta = scalar(r"\| beta = (\S+)$", block)
        deltas = [float(v) for v in re.findall(r"Δ = (\S+)", block)]
        if len(deltas) != 2 or not all(math.isfinite(v) for v in deltas) or not 0 <= beta <= 1:
            raise ValueError(f"case {n}: invalid molality or vapor fraction")
        table = {}
        for tag in ("Global", "Local", "Isofug"):
            matches = re.findall(r"^" + tag + r"[ \t]+(.+)$", block, re.M)
            if len(matches) != 1:
                raise ValueError(f"case {n}: missing comparison row {tag}")
            a = list(map(float, matches[0].split()))
            if len(a) != 11 or not all(math.isfinite(v) for v in a):
                raise ValueError(f"case {n}: invalid comparison row {tag}")
            if (any(v < 0 or v > 1 for v in a[:6]) or
                    abs(sum(a[:4]) - 1) > abs_tol or
                    abs(sum(a[4:6]) - 1) > abs_tol or
                    abs(a[2] - valence * a[3]) > abs_tol):
                errors.append(f"case {n}: unphysical {tag} fractions")
            table[tag] = a
        # The C++ matrix prints scientific notation at precision 10.
        expected_printed = [float(f"{v:.10e}") for v in row]
        if table["Isofug"][:6] != expected_printed:
            raise ValueError(f"case {n}: report does not use the supplied flash row")
        if table["Global"][10] != g_global or table["Local"][10] != g_local:
            raise ValueError(f"case {n}: inconsistent reported objectives")
        difference = scalar(r"^Valor máximo das diferenças entre as frações molares \(local vs isofugacidade\): (\S+)$", block)
        tol = scalar(r"^Tolerância = (\S+)$", block)
        if tol != ORIGINAL_FRACTION_TOL or difference < 0:
            raise ValueError(f"case {n}: changed or invalid original criterion")
        # Legacy criterion (mole-fraction difference local vs isofugacity <= 1e-12): diagnostic only.
        if difference > tol or "Método local não convergiu" in block:
            print(f"Legacy criterion diagnostic: case {n}: local vs flash difference {difference} exceeds {tol}")
        elif "Método local convergiu" not in block:
            errors.append(f"case {n}: missing local convergence declaration")
        mu = table["Local"]
        mu_diff = max(abs(mu[6] - mu[7]), abs(mu[8] - mu[9]))
        # Capture the per-point physical residual for regeneration evidence.
        if out_residuals is not None:
            out_residuals[n] = mu_diff
        # Acceptance: log-fugacity difference between phases of both volatiles at the local solution.
        if not math.isfinite(mu_diff) or mu_diff > LOG_FUGACITY_TOL:
            errors.append(f"case {n}: max |ln f^L - ln f^V| = {mu_diff} exceeds {LOG_FUGACITY_TOL}")
        print(f"case {n}: G global={g_global}, G local={g_local}, beta={beta}, "
              f"max |delta x,y|={difference}, max |muL-muV|={mu_diff}, "
              f"max |delta molality|={max(map(abs, deltas))}")
        metrics[n] = dict(temperature_K=t, pressure_Pa=p, pressure_bar=pb,
                          beta=beta, g_global=g_global, g_local=g_local,
                          delta_count=len(deltas), max_abs_delta=max(map(abs, deltas)))
    return metrics, errors


# Ensure the historical audit uses the exact saved files, not a new producer run.
def audit_historical(report_path, input_path, reference, conditions, config):
    for path, digest in ((report_path, config["report_sha256"]), (input_path, config["input_sha256"])):
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"historical file hash mismatch: {path.name}")
    report = report_path.read_text()
    if normalized_hash(report) != reference["normalized_log_sha256"]:
        raise ValueError("historical normalized report hash mismatch")
    rows = [list(map(float, line.split())) for line in input_path.read_text().splitlines() if line.strip()]
    if len(rows) != len(conditions) or any(len(row) != 6 for row in rows):
        raise ValueError("invalid historical input table")
    metrics, errors = parse_report(report, conditions, rows, reference["tolerances"]["abs"], config["species"], config["valence"])
    if metrics != reference.get("legacy_metrics", reference["metrics"])["cases"]:
        raise ValueError("historical summary differs from original report")
    print(f"Historical audit: {len(metrics) * 8} exact metrics; {len(rows) * 6} exact input values.")
    return errors


# Generate an isolated feed from the actual producer executable.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    configs = json.loads(CONFIG.read_text())
    parser.add_argument("--case", choices=configs, default="k_no3")
    parser.add_argument("flash", nargs="?", type=Path)
    parser.add_argument("gibbs", nargs="?", type=Path)
    parser.add_argument("--historical-report", type=Path)
    parser.add_argument("--historical-input", type=Path)
    args = parser.parse_args()
    config = configs[args.case]
    flash_name = f"pabsch_water_co2_{args.case}"
    reference = json.loads((ROOT / "tests/references" / f"gibbs_{args.case}.historical.json").read_text())
    flash_ref = json.loads((ROOT / "tests/references" / f"{flash_name}.current.json").read_text())
    consumer = Path(reference["case_path"])
    producer = Path(flash_ref["case_path"])
    for path in (consumer, producer):
        if path.is_absolute() or ".." in path.parts:
            raise ValueError("invalid reference case path")
    conditions = input_conditions((ROOT / consumer / "main.cpp").read_text())
    if conditions != input_conditions((ROOT / producer / "main.cpp").read_text()):
        raise ValueError("producer and consumer condition arrays differ")
    if len(conditions) != reference["metrics"]["case_count"]:
        raise ValueError("wrong Gibbs case count")
    if args.historical_report or args.historical_input:
        if not (args.historical_report and args.historical_input) or args.flash or args.gibbs:
            parser.error("historical audit requires both historical paths and no executables")
        errors = audit_historical(args.historical_report, args.historical_input, reference, conditions, config)
    else:
        if not args.flash or not args.gibbs:
            parser.error("provide producer and consumer executables")
        flash, gibbs = args.flash.resolve(), args.gibbs.resolve()
        with tempfile.TemporaryDirectory(prefix="pabsch-gibbs-") as tmp:
            scratch = Path(tmp)
            for path in (producer, consumer):
                (scratch / path).mkdir(parents=True)
            db = scratch / "databases/pcsaft"
            db.mkdir(parents=True)
            shutil.copy2(ROOT / "databases/pcsaft/pabsch_et_al.yml", db)
            # Preserve the original runtime data layout, including the bundled standard properties.
            shutil.copy2(ROOT / "databases/pcsaft/standardProps.yaml", db)
            result = subprocess.run([str(flash)], cwd=scratch / producer,
                                    capture_output=True, text=True, timeout=1700)
            if result.returncode != 0:
                raise ValueError(f"flash exit code {result.returncode}")
            table_path = scratch / producer / "output.dat"
            valence, method, nmax, tol = CASE_CONFIG[flash_name]
            if valence != config["valence"]:
                raise ValueError("producer and consumer valence differ")
            rows, errors = check_table(table_path.read_text(), flash_ref, valence, conditions)
            if errors:
                raise ValueError("producer table failed checks:\n" + "\n".join(errors))
            producer_errors = check_progress(result.stdout, conditions, rows, flash_ref["tolerances"], method, nmax, tol)
            if producer_errors:
                if method != "squared" or any("squared change" not in e for e in producer_errors):
                    raise ValueError("producer trace failed checks:\n" + "\n".join(producer_errors))
                print("Producer missed squared-change criterion; feed for investigation only.", flush=True)
                print("\n".join(producer_errors), flush=True)
            # No historical table substitution, normalization, or rounding.
            target = scratch / consumer / "molFracEquilibrium.dat"
            shutil.copyfile(table_path, target)
            digest = hashlib.sha256(target.read_bytes()).hexdigest()
            print("Generated input SHA-256:", digest, flush=True)
            print("Historical input SHA-256:", config["input_sha256"], flush=True)
            if method == "successive":
                print("Producer declared convergence; its dy0 stopping-condition caveat remains open.", flush=True)
            result = subprocess.run([str(gibbs)], cwd=scratch / consumer,
                                    capture_output=True, text=True, timeout=config["consumer_timeout_s"])
            if result.returncode != 0:
                raise ValueError(f"Gibbs exit code {result.returncode}: {result.stderr}")
            reports = list((scratch / consumer).glob("otimizacao_*.txt"))
            if len(reports) != 1:
                raise ValueError("missing or ambiguous fresh Gibbs report")
            metrics, errors = parse_report(reports[0].read_text(), conditions, rows, reference["tolerances"]["abs"], config["species"], valence)
            errors = producer_errors + errors
            print("Fresh feed: historical metrics are contextual only, not acceptance baselines.")
    if errors:
        raise ValueError("\n".join(errors))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.TimeoutExpired) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
