"""Recompute final phase fugacities for all eight salted Pabsch cases.

Apply only in a clean disposable checkout; no source edits are committed.
The EOS is the original PC-SAFT implementation, independent of the flash's
last iteration. Keep the original comparator and record separate residuals.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Utilities/equilibrium/equilibrium.cpp"
CHECKER = ROOT / "tests/check_pabsch_nacl.py"
SOURCE_BLOB = "9cb904950ec472416c6241133e5e14049af04fbc"
CHECKER_BLOB = "9c467aabb0ba074a1f6c82856cd567f064947e1d"


def blob_sha(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"expected unique anchor: {old!r}")
    return text.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=["legacy", "corrected"], required=True)
    parser.add_argument("--apply-to-disposable-checkout", action="store_true")
    args = parser.parse_args()
    if subprocess.check_output(["git", "status", "--porcelain"], cwd=ROOT, text=True).strip():
        raise RuntimeError("experimental checkout must be clean")
    if blob_sha(SOURCE.read_bytes()) != SOURCE_BLOB or blob_sha(CHECKER.read_bytes()) != CHECKER_BLOB:
        raise RuntimeError("unexpected source or comparator revision")
    source = SOURCE.read_text()
    checker = CHECKER.read_text()
    # Re-evaluate both phases from copies of the final state. This tests the
    # final compositions, not the stale K-values used for the preceding update.
    diagnostic = """
  {
    auto check_x = x;
    auto check_y = y;
    auto check_pl = parameters_Liq;
    auto check_pv = parameters_Vap;
    Vec<double> lp, vp, ldp, ldt, ldx, vdp, vdt, vdx;
    bool liquid_root = false, vapor_root = false;
    getlnFugAndDerivfromTP(0, lp, ldp, ldt, ldx, T, P, check_x, check_pl,
      true, false, liquid_root, sigma_function_of_T, SigmaComponents_Liq, kij_function_of_T, components_Liq);
    getlnFugAndDerivfromTP(1, vp, vdp, vdt, vdx, T, P, check_y, check_pv,
      true, false, vapor_root, sigma_function_of_T, SigmaComponents_Vap, kij_function_of_T, components_Vap);
    const auto residual = [&](int il, int iv) {
      return std::log(x[il]) + lp[il] - std::log(y[iv]) - vp[iv];
    };
    double sl=0.0, sv=0.0;
    for(double z:x) sl += z;
    for(double z:y) sv += z;
    std::ostringstream diagnostic;
    diagnostic << std::scientific << std::setprecision(17)
      << "PABSCH_FUG " << liquid_root << ' ' << vapor_root << ' ' << tol << ' '
      << residual(idxH2O_L, idxH2O_V) << ' ' << residual(idxCO2_L, idxCO2_V) << ' '
      << sl-1.0 << ' ' << sv-1.0 << ' '
      << x[idxCation_L]-ElecEstechiCoeff[0]*molality*x[idxH2O_L]*0.01801528 << ' '
      << x[idxAnion_L]-ElecEstechiCoeff[1]*molality*x[idxH2O_L]*0.01801528;
    std::cout << diagnostic.str() << '\\n';
  }
"""
    # The scalar Newton-like case prints the original squared-step diagnostic.
    squared = '  std::cout << xco2 << "\\t\\t" << err2 << "\\t\\t" << count << std::endl;'
    source = replace_once(source, squared, squared + "\n" + diagnostic)
    # The successive-substitution case has a separate convergence predicate.
    stop = "if ((std::fabs(dx0) < tol) && (std::fabs(dy0)) && (norm(diffElec,0) < tol)) break;"
    i = source.index(stop)
    end = source.index("  if (verbose)\n  {", i)
    source = source[:end] + diagnostic + source[end:]
    if args.backend == "corrected":
        source = replace_once(source, stop + "   ", stop.replace("(std::fabs(dy0))", "(std::fabs(dy0) < tol)"))
    source = "#include <sstream>\n#include <iomanip>\n" + source
    anchor = '            rows, errors = check_table((case_dir / "output.dat").read_text(), reference, valence, conditions)'
    checker = replace_once(checker, anchor, """            fugacity_rows = [line for line in result.stdout.splitlines()
                             if line.startswith("PABSCH_FUG ")]
            if len(fugacity_rows) != len(conditions):
                raise ValueError(f"missing fugacity checks: {len(fugacity_rows)}")
            fugacity_errors = []
            maximum = [0.0]*6
            for i, line in enumerate(fugacity_rows, 1):
                print(f"point {i}: {line}")
                values = list(map(float, line.split()[1:]))
                if len(values) != 9 or values[:2] != [1, 1] or not all(math.isfinite(v) for v in values) or values[2] <= 0:
                    fugacity_errors.append(f"point {i}: no finite phase-root/fugacity evaluation")
                    continue
                maximum = [max(a,abs(b)) for a,b in zip(maximum,values[3:])]
            print("Maximum final residuals [ln fH2O ratio, ln fCO2 ratio, sum x-1, sum y-1, cation molality equation, anion molality equation]:", maximum)
            print("No historical isofugacity acceptance threshold: residuals reported, not promoted.")
""" + anchor + "\n            errors += fugacity_errors")
    print("Verified legacy blobs; backend:", args.backend)
    if args.apply_to_disposable_checkout:
        SOURCE.write_text(source)
        CHECKER.write_text(checker)
    else:
        print("Dry run only; no files changed.")


if __name__ == "__main__":
    main()
