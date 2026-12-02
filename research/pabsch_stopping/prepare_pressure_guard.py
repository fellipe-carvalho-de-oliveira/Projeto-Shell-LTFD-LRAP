"""Experiment on pressure-root Newton-step admission, not a production change.

Unlike the pressure-tolerance-only study, this permits small representable
Newton steps inside the contracted bracket. Derivative root solvers remain
unchanged. Apply after the Pabsch diagnostic overlay in a disposable checkout.
"""
import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "PCSAFT/math_algorithms.cpp"
SOURCE_BLOB = "e441f246d2a745c0c0e1d13808b770c70578e6d3"


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"unexpected anchor: {old!r}")
    return text.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["guard-only", "guard-refined"], required=True)
    args = parser.parse_args()
    raw = SOURCE.read_bytes()
    if hashlib.sha1(b"blob " + str(len(raw)).encode() + b"\0" + raw).hexdigest() != SOURCE_BLOB:
        raise RuntimeError("unexpected pressure-root source revision")
    source = raw.decode()
    start = source.index("auto newton_bissection(")
    end = source.index("auto newton_bissectionD(", start)
    block = source[start:end]
    # Preserve the contracted bracket, but allow any representable, finite
    # Newton step in its interior, rather than a sqrt(epsilon) step cutoff.
    block = replace_once(block, "    bissection(rho_c,rho_a,rho_b,rho_new,fa,fb,fc);",
        """    if (fc*fa > 0.0) {
      rho_a=rho_c; fa=fc;
    } else {
      rho_b=rho_c; fb=fc;
    }
    if (std::isfinite(rho_new) && rho_new>rho_a && rho_new<rho_b && rho_new!=rho_c)
      rho_c=rho_new;
    else
      rho_c=rho_a+(rho_b-rho_a)/2.0;""")
    # Refined mode is a separate experimental pressure-root accuracy policy;
    # it does not touch the flash tolerances or derivative-root policies.
    if args.mode == "guard-refined":
        if block.count("tol_new_bissec") != 4:
            raise RuntimeError("unexpected pressure tolerance anchors")
        block=block.replace("tol_new_bissec","experimental_pressure_tol")
        block=replace_once(block,"  bool testP_equals_0, testP_infty;",
            "  constexpr double experimental_pressure_tol=1e-13;\n  bool testP_equals_0, testP_infty;")
        block=replace_once(block,"  auto tol = dbl_epsilon*dbl_epsilon*1000;",
            "  auto tol = std::numeric_limits<double>::epsilon();")
    # Return immediately if the initial midpoint already satisfies the
    # pressure condition; do not move away from an already acceptable root.
    threshold = "tol_new_bissec" if args.mode == "guard-only" else "experimental_pressure_tol"
    block=replace_once(block,"  auto fc = thermoProps.P/P - 1.;  ",
        "  auto fc = thermoProps.P/P - 1.;\n  if (std::isfinite(fc) && std::abs(fc) <= "+threshold+") return;")
    source="#include <limits>\n"+source[:start]+block+source[end:]
    SOURCE.write_text(source)
    print("Experimental pressure guard mode:",args.mode,
          "; derivative-root helper and outer flash criteria unchanged.")


if __name__=="__main__":
    main()
