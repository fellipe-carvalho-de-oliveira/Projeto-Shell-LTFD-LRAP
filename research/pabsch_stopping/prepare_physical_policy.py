"""Experimental physical stopping for the nine salted Pabsch cases.

Apply only after prepare_extra_cases.py --backend corrected in a disposable
checkout. The production source, reference JSON, and legacy CTest remain intact.
"""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Utilities/equilibrium/equilibrium.cpp"
SALTS = ROOT / "tests/check_pabsch_nacl.py"
SWEEP = ROOT / "tests/check_pabsch_solubility.py"


def once(s, old, new):
    if s.count(old) != 1:
        raise RuntimeError(f"unexpected anchor: {old!r}")
    return s.replace(old, new, 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["control", "physical"], required=True)
    args = parser.parse_args()
    source = SOURCE.read_text()
    if source.count('"PABSCH_FUG "') != 2:
        raise RuntimeError("expected corrected final-state overlay")
    physical = args.mode == "physical"

    # Reuse the EOS state already evaluated at the selected density.
    support = """
namespace {
// Disposable single-threaded diagnostic state (not a production API).
bool pabsch_capture_roots = false;
bool pabsch_root_ok[2] = {};
double pabsch_pressure_error[2] = {}, pabsch_pd[2] = {};
double pabsch_density[2] = {};

// Test the current composition using fresh fugacities and actual root quality.
bool pabsch_physical_state(const Vec<double>& x, const Vec<double>& y,
    const Vec<double>& lp, const Vec<double>& vp, int h, int c, int cat,
    int an, int vh, int vc, double m, const Vec<double>& nu)
{
  for (int phase=0; phase<2; ++phase) {
    if (!pabsch_root_ok[phase] || !std::isfinite(pabsch_pressure_error[phase]) ||
        std::abs(pabsch_pressure_error[phase])>1e-9 ||
        !std::isfinite(pabsch_density[phase]) || pabsch_density[phase]<=0.0 ||
        !std::isfinite(pabsch_pd[phase]) || pabsch_pd[phase]<=0.0) return false;
  }
  double sx=0.0, sy=0.0;
  for (double value:x) {
    if (!std::isfinite(value) || value<0.0 || value>1.0) return false;
    sx+=value;
  }
  for (double value:y) {
    if (!std::isfinite(value) || value<0.0 || value>1.0) return false;
    sy+=value;
  }
  if (x[h]<=0.0 || x[c]<=0.0 || y[vh]<=0.0 || y[vc]<=0.0 ||
      !std::isfinite(m) || m<0.0 || nu[0]!=1.0 ||
      !(nu[1]==1.0 || nu[1]==2.0)) return false;
  const double rh=std::log(x[h])+lp[h]-std::log(y[vh])-vp[vh];
  const double rc=std::log(x[c])+lp[c]-std::log(y[vc])-vp[vc];
  return std::isfinite(rh) && std::isfinite(rc) &&
    std::abs(rh)<=1e-10 && std::abs(rc)<=1e-10 &&
    std::abs(sx-1.0)<=1e-12 && std::abs(sy-1.0)<=1e-12 &&
    std::abs(nu[1]*x[cat]-x[an])<=1e-12 &&
    std::abs(x[cat]-nu[0]*m*0.01801528*x[h])<=1e-12 &&
    std::abs(x[an]-nu[1]*m*0.01801528*x[h])<=1e-12;
}
}
"""
    source = once(source, '#include "equilibrium.hpp"\n',
                  '#include "equilibrium.hpp"\n'+support)
    start = source.index("auto getlnFugAndDerivfromTP(")
    end = source.index("auto directObjFuncPhaseStability(", start)
    fn = source[start:end]
    fn = once(fn, "  convergeDensity = true;",
              "  if (pabsch_capture_roots) pabsch_root_ok[flagPhase]=false;\n  convergeDensity = true;")
    root = "    auto rho = propsTP.rho[idx];"
    if fn.count(root)!=2:
        raise RuntimeError("unexpected phase selection")
    fn = fn.replace(root, root+"\n    if (pabsch_capture_roots) pabsch_density[flagPhase]=rho;")
    fn = once(fn, "  if (calc_lnFug)\n", """  // Capture root quality at the same state used for fugacity.
  if (pabsch_capture_roots) {
    pabsch_root_ok[flagPhase]=true;
    pabsch_pressure_error[flagPhase]=propsTrho.P/P-1.0;
    pabsch_pd[flagPhase]=propsTrho.PD;
  }
  if (calc_lnFug)
""")
    source = source[:start]+fn+source[end:]

    # Instrument both scalar and successive solvers; preserve equations.
    for name, next_name, count, anchor in [
        ("equilibrium_H2O_otherVolatileComponent_and_electrolytes3",
         "equilibrium_H2O_otherVolatileComponent_and_electrolytes2",
         "count", "  auto tol2 = tol*tol; // tolerance squared"),
        ("equilibrium_H2O_otherVolatileComponent_and_electrolytes",
         "directObjFuncTrackinCriticalPoint",
         "countSuccSubs", "  auto countSuccSubs = 0;"),
    ]:
        start=source.index("auto "+name+"(")
        end=source.index("auto "+next_name+"(",start)
        fn=source[start:end]
        fn=once(fn,anchor,anchor+"""
  bool physical_stop=false;
  bool legacy_step=false;
  pabsch_capture_roots=true;""")
        if name.endswith("3"):
            legacy_end="  }while ((count < nMaxIter) && (err2 > tol2)); "
            fn=once(fn,legacy_end,("  }while (count < nMaxIter);" if physical else legacy_end.rstrip())+
                    "\n  legacy_step=std::isfinite(err2) && err2<=tol2;")
        else:
            old="if ((std::fabs(dx0) < tol) && (std::fabs(dy0) < tol) && (norm(diffElec,0) < tol)) break;"
            fn=once(fn,old,"legacy_step = (std::fabs(dx0) < tol) && (std::fabs(dy0) < tol) && (norm(diffElec,0) < tol);"+
                    ("" if physical else "\n    if (legacy_step) break;"))
        if physical:
            # Evaluate before updating x/y: the two EOS calls refer to this state.
            k="    Kh2o = exp(" if name.endswith("3") else "    K0 = std::exp("
            prefix="""    // Stop on freshly evaluated physical equations, not a tiny change.
    if (COUNT>0 && pabsch_physical_state(x,y,ln_fug_coeff_Liq,ln_fug_coeff_Vap,
          idxH2O_L,idxCO2_L,idxCation_L,idxAnion_L,idxH2O_V,idxCO2_V,molality,ElecEstechiCoeff)) {
      physical_stop=true;
      break;
    }
""".replace("COUNT",count)
            fn=once(fn,k,prefix+k)
        # Independently re-evaluate the returned state using the existing audit.
        a="    std::cout << diagnostic.str() << '\\n';"
        fn=once(fn,a,a+"""
    const bool final_pass=pabsch_physical_state(x,y,lp,vp,idxH2O_L,idxCO2_L,
      idxCation_L,idxAnion_L,idxH2O_V,idxCO2_V,molality,ElecEstechiCoeff);
    std::ostringstream physical_line;
    physical_line << std::scientific << std::setprecision(17)
      << "PABSCH_PHYS " << physical_stop << ' ' << legacy_step << ' '
      << final_pass << ' ' << COUNT << ' ' << nMaxIter << ' '
      << pabsch_root_ok[0] << ' ' << pabsch_root_ok[1] << ' '
      << pabsch_pressure_error[0] << ' ' << pabsch_pressure_error[1] << ' '
      << pabsch_density[0] << ' ' << pabsch_density[1] << ' '
      << pabsch_pd[0] << ' ' << pabsch_pd[1] << ' '
      << ElecEstechiCoeff[1]*x[idxCation_L]-x[idxAnion_L];
    std::cout << physical_line.str() << '\\n';
    pabsch_capture_roots=false;
""".replace("COUNT",count))
        source=source[:start]+fn+source[end:]

    # Use an explicit separate physical comparator; never suppress invalid data,
    # reference differences, input-order failures, or missing phase diagnostics.
    check_code="""            final_rows = [line for line in result.stdout.splitlines()
                          if line.startswith("PABSCH_FUG ")]
            physical_rows = [line for line in result.stdout.splitlines()
                             if line.startswith("PABSCH_PHYS ")]
            if len(physical_rows)!=len(conditions) or len(final_rows)!=len(conditions):
                raise ValueError("missing physical diagnostics")
            policy_errors=[]
            for i,line in enumerate(physical_rows,1):
                print(f"point {i}: {line}")
                v=list(map(float,line.split()[1:]))
                residual=list(map(float,final_rows[i-1].split()[1:]))
                if len(residual)!=9 or not all(math.isfinite(a) for a in residual) or residual[:2]!=[1,1]:
                    policy_errors.append(f"point {i}: invalid independent fugacity diagnostic")
                elif max(map(abs,residual[3:5]))>1e-10 or max(map(abs,residual[5:9]))>1e-12:
                    policy_errors.append(f"point {i}: independent residual criterion failed")
                if len(v)!=14 or not all(math.isfinite(a) for a in v):
                    policy_errors.append(f"point {i}: invalid physical diagnostics")
                    continue
                if v[2]!=1 or v[5:7]!=[1,1] or max(abs(v[7]),abs(v[8]))>1e-9 or min(v[9:13])<=0 or abs(v[13])>1e-12:
                    policy_errors.append(f"point {i}: physical state criterion failed")
                if PHYSICAL and (v[0]!=1 or not 0<v[3]<v[4]):
                    policy_errors.append(f"point {i}: no explicit physical stopping before iteration limit")
            print(f"Physical-policy failures: {len(policy_errors)}")
""".replace("PHYSICAL",str(physical))
    checker=SALTS.read_text()
    a='            rows, errors = check_table((case_dir / "output.dat").read_text(), reference, valence, conditions)'
    checker=once(checker,a,check_code+a+"\n            errors += policy_errors")
    # Original squared-change condition remains a printed diagnostic; retain
    # the original comparator in the repository and preserve other errors.
    if physical:
        a='            errors += check_progress(result.stdout, conditions, rows, reference["tolerances"], method, nmax, tol)'
        checker=once(checker,a,"""            for error in check_progress(result.stdout, conditions, rows, reference["tolerances"], method, nmax, tol):
                if "squared change" in error and "exceeds original criterion" in error and float(error.split("squared change ",1)[1].split()[0]) >= 0:
                    print("Legacy criterion diagnostic:",error)
                else:
                    errors.append(error)""")
    sweep=SWEEP.read_text()
    a="        check_output(run.stdout, reference)"
    sweep_code=check_code.replace("result.stdout","run.stdout").replace("len(conditions)","20")
    sweep_code="\n".join(line[4:] if line.startswith("    ") else line for line in sweep_code.splitlines())+"\n"
    sweep=once(sweep,a,sweep_code+a+"\n        if policy_errors:\n            raise ValueError('\\n'.join(policy_errors))")
    SOURCE.write_text(source)
    SALTS.write_text(checker)
    SWEEP.write_text(sweep)
    print("Physical-policy experiment:",args.mode)


if __name__=="__main__":
    main()
