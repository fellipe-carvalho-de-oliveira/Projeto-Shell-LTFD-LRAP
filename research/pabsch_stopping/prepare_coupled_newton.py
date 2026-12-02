"""Test a coupled analytical Newton flash without changing the legacy tree."""
import hashlib
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Utilities/equilibrium/equilibrium.cpp"
CHECKER = ROOT / "tests/check_pabsch_nacl.py"


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"unexpected anchor: {old!r}")
    return text.replace(old,new,1)


def main():
    subprocess.run([sys.executable,str(Path(__file__).with_name("prepare_isofugacity.py")),
                    "--backend","legacy","--apply-to-disposable-checkout"],check=True)
    source=SOURCE.read_text()
    begin=source.index("auto equilibrium_H2O_otherVolatileComponent_and_electrolytes3(")
    start=source.index("  static bool convergeDensity;",begin)
    end=source.index('  std::cout << xco2 << "\\t\\t" << err2 << "\\t\\t" << count << std::endl;',start)
    candidate=Path(__file__).with_name("coupled_newton.inc").read_text()
    source="#include <limits>\n"+source[:start]+candidate+"\n"+source[end:]
    SOURCE.write_text(source)
    checker=CHECKER.read_text()
    anchor='            rows, errors = check_table((case_dir / "output.dat").read_text(), reference, valence, conditions)'
    checker=replace_once(checker,anchor,"""            coupled = [line for line in result.stdout.splitlines()
                       if line.startswith("PABSCH_COUPLED ")]
            if len(coupled) != len(conditions):
                raise ValueError("missing coupled Newton diagnostics")
            coupled_errors = []
            for i,line in enumerate(coupled,1):
                print(f"point {i}: {line}")
                v=list(map(float,line.split()[1:]))
                if len(v)!=7 or not all(math.isfinite(a) for a in v):
                    coupled_errors.append(f"point {i}: nonfinite or incomplete coupled status")
                    continue
                if v[0]!=1 or not 1<=v[1]<=nmax or max(v[3:5])>tol*tol:
                    coupled_errors.append(f"point {i}: coupled Newton failed original full-step criterion")
            print(f"Coupled Newton failed points: {len(coupled_errors)}")
"""+anchor+"\n            errors += coupled_errors")
    CHECKER.write_text(checker)
    print("Temporary coupled Newton source sha256:",hashlib.sha256(SOURCE.read_bytes()).hexdigest())


if __name__=="__main__":
    main()
