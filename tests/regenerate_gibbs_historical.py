"""Regenerate the five authorized Gibbs references from a Release build."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import date
import json
from pathlib import Path
import re
import subprocess

from replay_gibbs_historical import ROOT, compare_metrics, replay

SALTS = ("na_cl", "k_cl", "na_no3", "k_no3", "mg_no3")
FIELDS = ("beta", "max_abs_delta", "g_global", "g_local")
EVIDENCE = ROOT / "docs/evidence/phase10/gibbs-historical-regeneration.md"


# Verify every point against the archived metrics before preparing any writes.
def regenerate(salt, build, metadata):
    residuals = {}
    reference, current, scientific = replay(
        salt, build / f"gibbs_{salt}", out_residuals=residuals
    )
    if scientific:
        raise ValueError(f"{salt}: " + "\n".join(scientific))
    legacy = reference.get("legacy_metrics", reference["metrics"])
    compare_metrics(current, legacy["cases"], reference["tolerances"])
    max_increase = 0.0
    for case, row in current.items():
        old = legacy["cases"][case]
        for field in ("temperature_K", "pressure_Pa", "pressure_bar", "delta_count"):
            if row[field] != old[field]:
                raise ValueError(f"{salt} case {case}: changed {field}")
        for field in ("g_global", "g_local"):
            increase = row[field] - old[field]
            if increase > 1e-9 * abs(old[field]):
                raise ValueError(f"{salt} case {case}: {field} increased "
                                 f"from {old[field]} to {row[field]}")
            if old[field]:
                max_increase = max(max_increase, increase / abs(old[field]))

    # Keep the original metrics and the provenance of the polished baseline.
    reference["legacy_metrics"] = legacy
    reference["metrics"] = {**legacy, "cases": current}
    reference["regenerated"] = metadata
    return reference, residuals, max_increase


# Report every changed row at the original report precision.
def evidence(results, metadata):
    old_log = (ROOT / "docs/evidence/final-2026-12-06/ctest.log").read_text()
    blocks = re.split(r"^\s*\d+/49 Test #\d+: (\w+) [^\n]*\n", old_log, flags=re.M)
    old_runs = dict(zip(blocks[1::2], blocks[2::2]))
    lines = [
        "# Regeneração das referências históricas de Gibbs", "",
        f"Execução de {metadata['date']} sobre `{metadata['base_commit']}` com os binários Release.",
        "O SLSQP podia encerrar por variação de G sem atingir isofugacidade. "
        "O polimento de Newton resolve a diferença de fugacidade entre as fases.", "",
        "O replay verificou os hashes das entradas originais. O maior aumento relativo de G "
        "usa `(G novo − G antigo) / |G antigo|` para ambos os valores de G de cada ponto. "
        "O limite é `1e-9` e o resíduo novo de cada ponto deve ser no máximo `1e-6`.", "",
        "Os resíduos antigos vêm do [replay pré-polimento de 2026-12-06]"
        "(../final-2026-12-06/ctest.log), com os mesmos hashes das entradas. "
        "As métricas antigas de referência vêm dos JSONs originais, cujos relatórios "
        "brutos estão indisponíveis. O resíduo é `max |ln fᴸ − ln fⱽ|`.", "",
    ]
    for salt, (reference, residuals, increase) in results.items():
        current = reference["metrics"]["cases"]
        previous = reference["legacy_metrics"]["cases"]
        old_residuals = dict(re.findall(
            r"^case (\d+): .*?, max \|muL-muV\|=([^,]+),",
            old_runs[f"gibbs_{salt}_historical"], flags=re.M,
        ))
        if old_residuals.keys() != current.keys():
            raise ValueError(f"{salt}: incomplete pre-polish residual evidence")
        old_values = list(map(float, old_residuals.values()))
        lines.extend([
            f"## {salt}", "",
            f"{len(current)} pontos. Maior aumento relativo de G = `{increase:.10g}`.",
            f"Resíduo máximo no replay pré-polimento = `{max(old_values):.10g}` "
            f"({sum(value > 1e-6 for value in old_values)} pontos acima de `1e-6`). "
            f"Após o polimento = `{max(residuals.values()):.10g}`.", "",
            "| Caso | `beta` antigo → novo | `max_abs_delta` antigo → novo | "
            "`g_global` antigo → novo | `g_local` antigo → novo | Resíduo antigo | Resíduo novo |",
            "|---:|---:|---:|---:|---:|---:|---:|",
        ])
        for case in sorted(current, key=int):
            if previous[case] != current[case]:
                values = [f"{previous[case][field]} → {current[case][field]}" for field in FIELDS]
                lines.append("| " + " | ".join([case, *values, old_residuals[case], str(residuals[case])]) + " |")
        lines.append("")
    return "\n".join(lines)


# Run all five replays before publishing the batch and its evidence.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("build", type=Path)
    parser.add_argument("--date", required=True, type=date.fromisoformat)
    args = parser.parse_args()
    metadata = {
        "date": args.date.isoformat(),
        "base_commit": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip(),
        "reason": "Use the post-SLSQP Newton-polished points that satisfy isofugacity.",
    }
    with ThreadPoolExecutor(max_workers=len(SALTS)) as pool:
        jobs = {salt: pool.submit(regenerate, salt, args.build, metadata) for salt in SALTS}
        results = {salt: job.result() for salt, job in jobs.items()}
    report = evidence(results, metadata)
    for salt, (reference, _, _) in results.items():
        path = ROOT / "tests/references" / f"gibbs_{salt}.historical.json"
        path.write_text(json.dumps(reference, indent=2, sort_keys=True, allow_nan=False) + "\n")
    EVIDENCE.write_text(report)


if __name__ == "__main__":
    main()
