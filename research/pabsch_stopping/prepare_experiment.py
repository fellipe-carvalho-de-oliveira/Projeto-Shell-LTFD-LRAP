"""Instrument the Pabsch successive-substitution exit in a disposable checkout."""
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
        raise RuntimeError("unexpected legacy source or comparator revision")
    source = SOURCE.read_text()
    checker = CHECKER.read_text()
    stop = "if ((std::fabs(dx0) < tol) && (std::fabs(dy0)) && (norm(diffElec,0) < tol)) break;"
    i = source.index(stop)
    # Restrict instrumentation to the single audited successive-substitution loop.
    start = source.rindex("  auto countSuccSubs = 0;", 0, i)
    end = source.index("  if (verbose)\n  {", i)
    block = source[start:end]
    block = replace_once(block, "  auto countSuccSubs = 0;",
                         """  auto countSuccSubs = 0;
  double diagnostic_dx = 0.0, diagnostic_dy = 0.0;
  int diagnostic_evaluations = 0;""")
    stop_new = stop if args.backend == "legacy" else stop.replace("(std::fabs(dy0))", "(std::fabs(dy0) < tol)")
    block = replace_once(block, stop + "   ", """// Capture the actual last changes without modifying the iterates.
    diagnostic_dx = std::fabs(dx0);
    diagnostic_dy = std::fabs(dy0);
    ++diagnostic_evaluations;
    """ + stop_new)
    # Evaluate the electrolyte max norm only after the last iteration.
    diagnostic = """
  if (verbose && diagnostic_evaluations > 0)
  {
    std::ostringstream diagnostic;
    diagnostic << std::scientific << std::setprecision(17)
               << "PABSCH_DIAG " << diagnostic_evaluations << ' '
               << (countSuccSubs < nMaxIter) << ' ' << tol << ' '
               << diagnostic_dx << ' ' << diagnostic_dy << ' '
               << norm(diffElec,0);
    std::cout << diagnostic.str() << '\\n';
  }
"""
    source = '#include <sstream>\n#include <iomanip>\n' + source[:start] + block + diagnostic + source[end:]
    # Print the new diagnostic independently of legacy table and status checks.
    anchor = '            rows, errors = check_table((case_dir / "output.dat").read_text(), reference, valence, conditions)'
    checker = replace_once(checker, anchor, """            diagnostics = [line for line in result.stdout.splitlines()
                           if line.startswith("PABSCH_DIAG ")]
            if len(diagnostics) != len(conditions):
                raise ValueError(f"missing diagnostic rows: {len(diagnostics)}")
            diagnostic_errors = []
            for i, line in enumerate(diagnostics, 1):
                print(f"point {i}: {line}")
                evaluations, declared, tolerance, dx, dy, de = map(float, line.split()[1:])
                if not all(math.isfinite(v) for v in (evaluations, declared, tolerance, dx, dy, de)):
                    diagnostic_errors.append(f"point {i}: non-finite exit diagnostic")
                elif declared not in (0, 1) or evaluations != int(evaluations) or not 1 <= evaluations <= nmax or tolerance <= 0 or min(dx, dy, de) < 0:
                    diagnostic_errors.append(f"point {i}: invalid exit diagnostic")
                elif declared == 1 and not max(dx, dy, de) < tolerance:
                    diagnostic_errors.append(f"point {i}: declared convergence violates full change criterion")
            print(f"Full change criterion violations: {len(diagnostic_errors)}")
""" + anchor + "\n            errors += diagnostic_errors")
    print("Verified legacy files; experimental backend:", args.backend)
    if args.apply_to_disposable_checkout:
        SOURCE.write_text(source)
        CHECKER.write_text(checker)
        print("Applied temporary instrumentation; do not commit generated modifications.")
    else:
        print("Dry run only; no files changed.")


if __name__ == "__main__":
    main()
