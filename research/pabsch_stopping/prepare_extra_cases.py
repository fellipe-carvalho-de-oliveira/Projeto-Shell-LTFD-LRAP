"""Extend the disposable final-state audit to the Pabsch sweep and binary flash."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
BINARY = ROOT / "examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2/main.cpp"
BINARY_CHECK = ROOT / "tests/check_pabsch_binary.py"
SWEEP_CHECK = ROOT / "tests/check_pabsch_solubility.py"
BLOBS = {
    BINARY: "d9ac1500877b2c06c908d444a03c82e732226793",
    BINARY_CHECK: "f9d7412873ae016779d5164206f32834a215620d",
    SWEEP_CHECK: "5938bb90d9877ee518b57cdd5be4f323cb28888d",
}


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"unexpected anchor: {old!r}")
    return text.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=["legacy", "corrected"], required=True)
    args = parser.parse_args()
    for path, expected in BLOBS.items():
        raw = path.read_bytes()
        actual = hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest()
        if actual != expected:
            raise RuntimeError(f"unexpected blob: {path.relative_to(ROOT)}")
    subprocess.run([sys.executable, str(Path(__file__).with_name("prepare_isofugacity.py")),
                    "--backend", args.backend, "--apply-to-disposable-checkout"], check=True)

    # Evaluate the binary final state independently of the flash iteration.
    source = BINARY.read_text()
    anchor = "    beta[i] = betaAux;"
    source = replace_once(source, anchor, """
    auto check_x = x_liq;
    auto check_y = x_vap;
    auto check_pl = parameters;
    auto check_pv = parameters;
    Vec<double> lp, vp, ldp, ldt, ldx, vdp, vdt, vdx;
    bool liquid_root = false, vapor_root = false;
    getlnFugAndDerivfromTP(0, lp, ldp, ldt, ldx, T[i], P[i], check_x, check_pl,
      true, false, liquid_root, sigma_function_of_T, SigmaComponents, kij_function_of_T, species_names);
    getlnFugAndDerivfromTP(1, vp, vdp, vdt, vdx, T[i], P[i], check_y, check_pv,
      true, false, vapor_root, sigma_function_of_T, SigmaComponents, kij_function_of_T, species_names);
    std::ostringstream diagnostic;
    diagnostic << std::scientific << std::setprecision(17)
      << "PABSCH_BINARY " << i+1 << ' ' << nIterNewton << ' ' << opts.MaxNewtonIter << ' '
      << opts.NewtonTol << ' ' << liquid_root << ' ' << vapor_root << ' ' << betaAux;
    for (int j=0;j<2;++j) {
      diagnostic << ' ' << x_liq[j] << ' ' << x_vap[j]
        << ' ' << std::log(x_liq[j])+lp[j]-std::log(x_vap[j])-vp[j]
        << ' ' << (1.0-betaAux)*x_liq[j]+betaAux*x_vap[j]-z[j];
    }
    std::cout << diagnostic.str() << '\\n';
""" + anchor)
    BINARY.write_text("#include <sstream>\n#include <iomanip>\n" + source)

    # Print the 20 pressure-sweep residuals before the unchanged historical check.
    sweep = replace_once(SWEEP_CHECK.read_text(), '        check_output(run.stdout, reference)', """        diagnostics = [line for line in run.stdout.splitlines() if line.startswith("PABSCH_FUG ")]
        if len(diagnostics) != 20:
            raise ValueError("missing pressure sweep final-state diagnostics")
        for i, line in enumerate(diagnostics, 1):
            print(f"point {i}: {line}")
            values = list(map(float, line.split()[1:]))
            if len(values) != 9 or values[:2] != [1, 1] or not all(math.isfinite(v) for v in values):
                raise ValueError(f"point {i}: invalid final-state diagnostics")
        check_output(run.stdout, reference)""")
    SWEEP_CHECK.write_text(sweep)

    # Require fresh finite roots, physical compositions and iteration-limit status;
    # preserve the existing worksheet comparison and report all material residuals.
    binary = replace_once(BINARY_CHECK.read_text(), '        check_output(result.stdout, reference)', """        diagnostics = [line for line in result.stdout.splitlines() if line.startswith("PABSCH_BINARY ")]
        if len(diagnostics) != 18:
            raise ValueError("missing binary final-state diagnostics")
        errors = []
        maxima = [0.0]*4
        for i, line in enumerate(diagnostics, 1):
            print(line)
            v = list(map(float, line.split()[1:]))
            if len(v) != 15 or not all(math.isfinite(a) for a in v):
                errors.append(f"point {i}: invalid diagnostic")
                continue
            if v[0] != i or not 0 <= v[1] < v[2] or v[4:6] != [1,1] or not 0 <= v[6] <= 1:
                errors.append(f"point {i}: iteration limit, phase-root or beta failure")
            if not all(0 <= v[j] <= 1 for j in (7,8,11,12)):
                errors.append(f"point {i}: unphysical composition")
            maxima = [max(a, abs(b)) for a,b in zip(maxima, (v[9],v[13],v[10],v[14]))]
        print("Maximum binary residuals [water ln f ratio, CO2 ln f ratio, water balance, CO2 balance]:", maxima)
        check_output(result.stdout, reference)
        if errors:
            raise ValueError("\\n".join(errors))""")
    BINARY_CHECK.write_text(binary)
    print("Prepared extra Pabsch checks in disposable checkout only.")


if __name__ == "__main__":
    main()
