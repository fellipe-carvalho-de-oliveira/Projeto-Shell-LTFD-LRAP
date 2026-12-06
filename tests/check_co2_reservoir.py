"""Structural investigation of the open CO2 reservoir, without a historical baseline."""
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
CASE = Path("examples/pcsaft/cpp/Chemical_and_Phase_Equilibrium/water_co2_NaHCO3")
DB = Path("databases/pcsaft/pabsch_et_al.yml")


def finite_one(pattern, block):
    values = re.findall(pattern, block, re.M)
    if len(values) != 1:
        raise ValueError(f"missing or repeated metric: {pattern}")
    value = float(values[0])
    if not math.isfinite(value):
        raise ValueError(f"non-finite metric: {pattern}")
    return value


def check(report):
    # The closed-system summary is used ONLY for input T/P, not its outputs.
    inputs = json.loads((ROOT / "tests/references/water_co2_NaHCO3.current.json").read_text())["metrics"]["cases"]
    if "[Config] CO2 reservoir mode = pure_vapor_fixed_fugacity" not in report:
        raise ValueError("not the open CO2 reservoir mode")
    if "[ERRO]" in report or "COMPARAÇÃO FINAL DE TODOS OS pH" not in report:
        raise ValueError("incomplete run or solver error")
    parts = re.split(r"^Caso (\d+)[ \t]*$", report, flags=re.M)
    cases = list(zip(parts[1::2], parts[2::2]))
    if [key for key, _ in cases] != [str(i) for i in range(1, 30)]:
        raise ValueError("incomplete or reordered case IDs")
    maxima = [0.0] * 3
    for key, block in cases:
        if "FIM DO RELATORIO" not in block or not re.search(r"^Convergencia: Sim$", block, re.M):
            raise ValueError(f"case {key}: incomplete or unconverged")
        if "[ELETRONEUTRALIDADE] OK:" not in block:
            raise ValueError(f"case {key}: no electroneutrality approval")
        if "[Conservação] Sistema aberto ao CO2: balanços globais de C e O nao sao impostos." not in block:
            raise ValueError(f"case {key}: missing open-system balance")
        finite_one(r"^\[Conservação\] Diferença \(final - inicial\) apenas para H: H = (\S+)", block)
        for metric, pattern in (("temperature_K", r"^  T = (\S+) K"), ("pressure_Pa", r"^  P = (\S+) Pa")):
            if finite_one(pattern, block) != inputs[key][metric]:
                raise ValueError(f"case {key}: wrong {metric}")
        finite_one(r"^pH ePC-SAFT flash reativo \(revised\):\s+(\S+)", block)
        norm = finite_one(r"^Norma das equacoes: (\S+)", block)
        residuals = re.findall(r"^[ \t]*Reação \d+: (\S+)$", block, re.M)
        fugacity = re.findall(r"^ln\(fug_Liq/fug_Vap\) para (?:H2O|CO2): (\S+)$", block, re.M)
        if len(residuals) != 3 or len(fugacity) != 2 or not all(math.isfinite(float(v)) for v in residuals + fugacity):
            raise ValueError(f"case {key}: invalid consistency report")
        maxima = [max(maxima[0], abs(norm)), max(maxima[1], *(abs(float(v)) for v in residuals)),
                  max(maxima[2], *(abs(float(v)) for v in fugacity))]
    table = report.split("COMPARAÇÃO FINAL DE TODOS OS pH", 1)[1]
    rows = [line.split() for line in table.splitlines() if re.match(r"^\s*\d+\s", line)]
    if len(rows) != 29 or any(len(row) != 8 or int(row[0]) != i+1 or
                              not all(math.isfinite(float(v)) for v in row)
                              for i, row in enumerate(rows)):
        raise ValueError("invalid final pH table")
    # Freeze the final pH table and the diagnostic maxima as a local non-regression baseline.
    values = flatten("table", [[float(v) for v in row] for row in rows])
    values.update({"max_equation_norm": maxima[0], "max_reaction_residual": maxima[1], "max_fugacity_residual": maxima[2]})
    compare_or_freeze("water_co2_NaHCO3_reservoir", values)
    print("29 cases: solver status, open-system balance, finite pH and diagnostics checked")
    print("Max equation norm, reaction residual, fugacity residual:", maxima)
    print("No matching historical open-system output or independent numerical acceptance threshold.")


def main():
    exe = Path(sys.argv[1]).resolve()
    with tempfile.TemporaryDirectory(prefix="co2 reservoir ") as tmp:
        root = Path(tmp)
        case = root / CASE
        case.mkdir(parents=True)
        (root / DB).parent.mkdir(parents=True)
        shutil.copy2(ROOT / DB, root / DB)
        shutil.copy2(ROOT / CASE / "WaterCo2Equilibrium.json", case / "WaterCo2Equilibrium.json")
        env = dict(os.environ, CASE_START="0", CASE_COUNT="29", USE_NUMERICAL_JACOBIAN="0",
                   COMPARE_JACOBIANS="0", ENABLE_THERMO_DEBUG="0", MAX_OUTER_ITER="100",
                   MAX_INNER_ITER="100", Z_CO2_OVERALL="0.1")
        run = subprocess.run([str(exe)], cwd=case, env=env, capture_output=True, text=True, timeout=3500)
        logs = list(case.glob("otimizacao*.txt"))
        if len(logs) != 1:
            raise ValueError(f"expected one report, got {len(logs)}; stderr={run.stderr[-2000:]}")
        report = logs[0].read_text(encoding="utf-8")
        if run.returncode:
            raise ValueError(f"solver exit {run.returncode}: {report[-4000:]}")
        check(report)


if __name__ == "__main__":
    main()
