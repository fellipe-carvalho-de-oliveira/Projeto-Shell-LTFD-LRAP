"""Structural CCE and logK diagnostics; historical outputs have no saved tolerances."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))
from baseline import compare_or_freeze, flatten  # noqa: E402

REFERENCE = json.loads((ROOT / "tests/references/cce_logk.partial.json").read_text())
LOGK = Path("examples/pcsaft/cpp/Chemical_potencial_from_logK")
CCE = Path("examples/pcsaft/cpp/Implementation_tests/CCE")


def run(exe, cwd):
    result = subprocess.run([str(exe)], cwd=cwd, capture_output=True, text=True, timeout=240)
    print(result.stdout)
    if result.returncode:
        raise ValueError(f"exit {result.returncode}: {result.stderr[-2000:]}")
    return result.stdout


def logk(exe, root):
    case = root / LOGK
    case.mkdir(parents=True)
    shutil.copy2(ROOT / LOGK / "reactions_ex3.json", case / "reactions_ex3.json")
    stdout = run(exe, case)
    report = (case / "mu_aparentes.txt").read_text()
    print(report)
    ref = REFERENCE["logk"]
    if "M = 9 reacoes, N = 16 especies" not in report:
        raise ValueError("wrong reaction or species count")
    left, right = report.split("[mu_hat]", 1)
    rows = re.findall(r"^\s*(\d+)\s+(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", left, re.M)
    if len(rows) != 9:
        raise ValueError("wrong reconstruction table size")
    for i, row in enumerate(rows):
        if int(row[0]) != i or int(row[1]) != i+1:
            raise ValueError("wrong reaction order")
        provided, reconstructed, delta = map(float, row[2:])
        # The historical constants are decimal logarithms (PHREEQC log_k); the executable
        # converts them to natural logarithms, printed with six decimals.
        expected_ln = round(ref["reported_input"][i] * math.log(10.0), 6)
        if abs(provided - expected_ln) > 1.5e-6:
            raise ValueError(f"reaction {i+1}: input is not log10 K * ln(10): {provided} vs {expected_ln}")
        if provided != reconstructed or delta != 0.0:
            raise ValueError(f"reaction {i+1}: reconstruction differs at printed precision")
    # The current C++ labels encode charge as sign then magnitude; the
    # historical report used a caret and magnitude then sign. Restrict aliases
    # to the eleven verified species; preserve the phase and charge identity.
    aliases = {
        "H+(aq)": "H^+(aq)", "OH-(aq)": "OH^-(aq)",
        "CO3-2(aq)": "CO3^2-(aq)", "SO4-2(aq)": "SO4^2-(aq)",
        "Mg+2(aq)": "Mg^2+(aq)", "H2SiO4-2(aq)": "H2SiO4^2-(aq)",
        "Ca+2(aq)": "Ca^2+(aq)", "HCO3-(aq)": "HCO3^-(aq)",
        "HSO4-(aq)": "HSO4^-(aq)", "MgOH+(aq)": "MgOH^+(aq)",
        "H3SiO4-(aq)": "H3SiO4^-(aq)",
    }
    mu = {}
    for name, value in re.findall(r"^\s*(\S+)\s+:\s+(\S+)\s*$", right, re.M):
        key = aliases.get(name, name)
        if key in mu:
            raise ValueError(f"duplicate species after label mapping: {key}")
        mu[key] = float(value)
    expected = set(ref["species_mu_J_mol"])
    if set(mu) != expected or not all(math.isfinite(v) for v in mu.values()):
        raise ValueError(f"wrong species or non-finite chemical potentials: "
                         f"missing={sorted(expected-set(mu))}, extra={sorted(set(mu)-expected)}")
    match = re.search(r"max \|d\| = (\S+)\s+rms = (\S+)", report)
    if not match or not all(math.isfinite(float(v)) and float(v) >= 0 for v in match.groups()):
        raise ValueError("invalid residual report")
    print("Reported reconstruction max/rms:", match.groups(), "historical:", ref["max_abs_residual"], ref["rms"])
    print("Max difference in printed potentials (J/mol):", max(abs(mu[k]-v) for k, v in ref["species_mu_J_mol"].items()))
    print("Norm of printed potentials (J/mol):", math.hypot(*mu.values()))
    print("Historical norm (J/mol):", math.hypot(*ref["species_mu_J_mol"].values()))
    print("Reconstruction is algebraic; inputs are log10 K converted to ln K (convention unified).")
    # Check the rank bound: a 9 x 16 matrix has at most 9 nonzero singular values. The solver
    # uses a relative cutoff on the eigenvalues of A^T A and reports the rank it applied.
    spectrum = re.search(r"^Singular values \(desc\): (.+)$", stdout, re.M)
    if not spectrum:
        raise ValueError("missing singular-value diagnostic")
    singular = [float(v) for v in spectrum.group(1).split()]
    if len(singular) != 16 or not all(math.isfinite(v) and v >= 0 for v in singular):
        raise ValueError("invalid singular-value diagnostic")
    reported = re.search(r"^Numerical rank: (\d+) of (\d+)", stdout, re.M)
    if not reported:
        raise ValueError("missing numerical-rank diagnostic")
    rank = int(reported[1])
    # Independent count: singular values above 1e-6 of the largest (noise sits near 1e-8).
    expected_rank = sum(v > 1e-6 * singular[0] for v in singular)
    if rank > 9 or rank != expected_rank:
        raise ValueError(f"pseudoinverse rank {rank} (expected {expected_rank}, bound 9 for 9 reactions)")


def cce(exe, root):
    case = root / CCE
    case.mkdir(parents=True)
    db = Path("databases/pcsaft/params-pcsaft.yml")
    (root / db).parent.mkdir(parents=True)
    shutil.copy2(ROOT / db, root / db)
    ref = REFERENCE["cce"]
    bubble = case.parent / "Bubble P"
    bubble.mkdir()
    # Copy the full original calculated input, rather than reconstructing a partial file.
    original = ROOT / CCE.parent / "Bubble P" / "Bubble_P_met_isob.dat"
    data = original.read_bytes()
    if hashlib.sha256(data).hexdigest() != ref["input_sha256"]:
        raise ValueError("CCE original bubble-point input hash mismatch")
    if data.decode().splitlines()[4].split() != ref["input_first_row"]:
        raise ValueError("CCE original first input row differs")
    (bubble / "Bubble_P_met_isob.dat").write_bytes(data)
    run(exe, case)
    lines = (case / "cce.out").read_text().splitlines()
    if not lines or lines[0].split() != ["T(K)", "P(Pa)", "betaMol", "betaVol", "Vrel", "Vtotal(m3/mol)", "rhoTotal(mol/m3)"]:
        raise ValueError("unexpected CCE header")
    rows = [[float(v) for v in line.split()] for line in lines[1:] if line.strip()]
    if len(rows) != 6 or any(len(row) != 7 for row in rows):
        raise ValueError("incomplete CCE table")
    T, P = map(float, ref["input_first_row"][-2:])
    for row, multiplier in zip(rows, (1.03, 1.01, 1.0, .99, .97, .95)):
        if not all(math.isfinite(v) for v in row) or row[0] != T or not math.isclose(row[1], P*multiplier, rel_tol=1e-14):
            raise ValueError("invalid conditions or non-finite values")
        if not (0 <= row[2] <= 1 and 0 <= row[3] <= 1 and min(row[4:]) > 0):
            raise ValueError("unphysical CCE value")
    print("Historical max absolute difference per column:", [
        max(abs(row[i]-old[i]) for row, old in zip(rows, ref["rows"])) for i in range(7)])
    # Freeze the CCE table as a local non-regression baseline (the historical comparison above is informative).
    compare_or_freeze("cce_methanol_isobutane", flatten("cce", rows))
    print("No saved numerical tolerance; the historical near-zero beta below P_ref also requires investigation.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--case", choices=["cce", "logk"], required=True)
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="cce logk ") as tmp:
        {"cce": cce, "logk": logk}[args.case](args.executable.resolve(), Path(tmp))
