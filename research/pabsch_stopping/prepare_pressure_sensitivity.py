"""Isolate the inner pressure-root tolerance from the outer flash tolerance.

This is an exploratory sensitivity study, not a production tolerance change.
Run after prepare_isofugacity.py in the same disposable checkout.
"""
import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "PCSAFT/math_algorithms.cpp"
SOURCE_BLOB = "e441f246d2a745c0c0e1d13808b770c70578e6d3"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pressure-tolerance", choices=["1e-9", "1e-12", "1e-14"], required=True)
    parser.add_argument("--apply-to-disposable-checkout", action="store_true")
    args = parser.parse_args()
    raw = SOURCE.read_bytes()
    if hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() != SOURCE_BLOB:
        raise RuntimeError("unexpected pressure-root source revision")
    source = raw.decode()
    start = source.index("auto newton_bissection(")
    end = source.index("auto newton_bissectionD(", start)
    block = source[start:end]
    if block.count("tol_new_bissec") != 4:
        raise RuntimeError("unexpected pressure-root tolerance anchors")
    # Do not change the derivative-root tolerances or outer flash algorithm.
    # Keep the existing 50-iteration pressure-root limit and diagnostics.
    if args.pressure_tolerance != "1e-9":
        anchor = "  bool testP_equals_0, testP_infty;"
        if block.count(anchor) != 1:
            raise RuntimeError("unexpected pressure-root declaration")
        block = block.replace("tol_new_bissec", "experimental_pressure_tol")
        block = block.replace(anchor, "  constexpr double experimental_pressure_tol = " +
                              args.pressure_tolerance + ";\n" + anchor)
        source = source[:start] + block + source[end:]
    print("Pressure-root tolerance:", args.pressure_tolerance,
          "; outer criteria and all other root tolerances unchanged")
    if args.apply_to_disposable_checkout and args.pressure_tolerance != "1e-9":
        SOURCE.write_text(source)


if __name__ == "__main__":
    main()
