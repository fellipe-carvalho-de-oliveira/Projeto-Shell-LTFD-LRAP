"""Refine the pressure-transport experiment without changing its historical gates.

Apply after the existing isofugacity and pressure-transport overlays.
"""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Utilities/equilibrium/equilibrium.cpp"
CHECKER = ROOT / "tests/check_pabsch_nacl.py"


def once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"unexpected anchor {old!r}")
    return text.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["unchanged", "stable-scalar"], required=True)
    args = parser.parse_args()
    source, checker = SOURCE.read_text(), CHECKER.read_text()
    if source.count('"PABSCH_ITER"') != 1 or "trace_errors = []" not in checker:
        raise RuntimeError("expected pressure-transport overlay")
    # The final summary has three-number rows that must not enter the
    # last point's iteration trace. Use the same footer as check_progress.
    checker = once(checker, "            headers = list(HEADER.finditer(result.stdout))",
        """            trace_text = result.stdout.split("Resultados para o flash PT a temperatura constante", 1)[0]
            headers = list(HEADER.finditer(trace_text))""")
    checker = once(checker,
        "                end = headers[i+1].start() if i+1<len(headers) else len(result.stdout)\n                segment = result.stdout[header.end():end]",
        "                end = headers[i+1].start() if i+1<len(headers) else len(trace_text)\n                segment = trace_text[header.end():end]")
    # Verify ordered trace indices against the original count.
    checker = once(checker, "                for line in trace:\n                    values = list(map(float,line.split()[1:]))",
        """                count = int(float(iteration[0][2]))
                for expected_index, line in enumerate(trace, max(1,count-4)):
                    values = list(map(float,line.split()[1:]))
                    if len(values)!=15 or values[0]!=expected_index:
                        trace_errors.append(f"point {i+1}: unordered iteration trace")""")
    if args.mode == "stable-scalar":
        start = source.index("auto equilibrium_H2O_otherVolatileComponent_and_electrolytes3(")
        end = source.index("auto equilibrium_H2O_otherVolatileComponent_and_electrolytes2(", start)
        fn = source[start:end]
        # Algebraically equivalent original F, evaluated in extended
        # precision to reduce cancellation between the O(Kco2) terms.
        fn = once(fn, "    F = xh2o*aux - Kco2 + 1.;",
            """    const long double a = 1.0L + static_cast<long double>(molality)*M_H2O*
      (ElecEstechiCoeff[0]+ElecEstechiCoeff[1]);
    const long double h = static_cast<long double>(xh2o);
    F = static_cast<double>(1.0L-static_cast<long double>(Kh2o)*h-
      static_cast<long double>(Kco2)*(1.0L-a*h));""")
        # Compute the complementary vapor fraction directly; identical
        # algebra in exact arithmetic, no damping or altered stopping test.
        fn = once(fn, "    yco2 = y[idxCO2_V] = Kco2*xco2; ",
            "    yco2 = y[idxCO2_V] = 1.-yh2o;")
        source = source[:start]+fn+source[end:]
    SOURCE.write_text(source)
    CHECKER.write_text(checker)
    print("Refinement overlay:", args.mode, "; original tolerances and count unchanged.")


if __name__ == "__main__":
    main()
