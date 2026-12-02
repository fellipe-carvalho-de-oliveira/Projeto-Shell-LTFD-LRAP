"""Trace pressure error and test analytic pressure transport in disposable Pabsch runs."""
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
    parser.add_argument("--mode", choices=["trace-only", "pressure-transport"], required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    source, checker = SOURCE.read_text(), CHECKER.read_text()
    # The workflow verifies source blobs and applies the existing final audit first.
    if source.count('"PABSCH_FUG "') != 2 or "fugacity_rows" not in checker:
        raise RuntimeError("expected final-state overlay")
    transport = "true" if args.mode == "pressure-transport" else "false"
    start = source.index("auto getlnFugAndDerivfromTP(")
    end = source.index("auto directObjFuncPhaseStability(", start)
    fn = source[start:end]
    declarations = """// Experimental state, activated only in the scalar Pabsch solver.
static bool pabsch_trace_active = false;
static double pabsch_pe[2], pabsch_rho[2], pabsch_corr[2];
static int pabsch_roots[2];
"""
    anchor = "    auto rho = propsTP.rho[idx];"
    if fn.count(anchor) != 2:
        raise RuntimeError("unexpected phase root anchors")
    fn = fn.replace(anchor, anchor + """
    // Record the selected root, not merely its existence.
    if (pabsch_trace_active) {
      pabsch_rho[flagPhase] = rho;
      pabsch_roots[flagPhase] = static_cast<int>(propsTP.rho.size());
    }""")
    fn = once(fn, "  if (calc_DlnFug)\n", """  // Measure pressure at the actual root and test a first-order analytic
  // transport of ln(phi) to the specified pressure, without changing root tolerances.
  if (pabsch_trace_active) {
    pabsch_pe[flagPhase] = propsTrho.P/P-1.0;
    pabsch_corr[flagPhase] = 0.0;
    if (calc_lnFug) {
      for (auto i=0; i<dim; ++i) {
        const double c = propsTrho.D_ln_fugacity_coefficients_DP[i]*(P-propsTrho.P);
        if (!std::isfinite(c)) {
          pabsch_corr[flagPhase] = c;
          continue;
        }
        if (std::isfinite(pabsch_corr[flagPhase]))
          pabsch_corr[flagPhase] = std::max(pabsch_corr[flagPhase],std::abs(c));
        if (""" + transport + """) lnFug[i] += c;
      }
    }
  }
  if (calc_DlnFug)
""")
    # The scalar solver precedes the fugacity helper definition in this file.
    source = declarations+source[:start]+fn+source[end:]
    start = source.index("auto equilibrium_H2O_otherVolatileComponent_and_electrolytes3(")
    end = source.index("auto equilibrium_H2O_otherVolatileComponent_and_electrolytes2(", start)
    fn = source[start:end]
    fn = once(fn, "  auto tol2 = tol*tol; // tolerance squared", """  auto tol2 = tol*tol; // tolerance squared
  // Retain only the last five steps; no extra allocation in the loop.
  double trace[5][15] = {};
  double previous_log_kh = 0.0, previous_log_kc = 0.0;
  pabsch_trace_active = true;""")
    fn = once(fn, "    // Newton displacement", """    // Measure input normalization and reset phase-root status.
    const double sum_before = xh2o+xco2+xcat+xani-1.0;
    pabsch_roots[0]=pabsch_roots[1]=0;
    // Newton displacement""")
    anchor = "    getlnFugAndDerivfromTP(0, ln_fug_coeff_Liq"
    fn = once(fn, anchor, "    const bool vapor_found = convergeDensity;\n"+anchor)
    fn = once(fn, "    //ln_xh2o_aux = ln_xh2o;", """    // Capture the original squared step and associated EOS quantities.
    const double log_kh=std::log(Kh2o), log_kc=std::log(Kco2);
    auto &entry=trace[static_cast<int>(count)%5];
    entry[0]=count+1; entry[1]=sum_before;
    entry[2]=pabsch_pe[0]; entry[3]=pabsch_pe[1];
    entry[4]=pabsch_rho[0]; entry[5]=pabsch_rho[1];
    entry[6]=pabsch_corr[0]; entry[7]=pabsch_corr[1];
    entry[8]=log_kh-previous_log_kh; entry[9]=log_kc-previous_log_kc;
    entry[10]=F; entry[11]=delta; entry[12]=err2;
    entry[13]=convergeDensity ? pabsch_roots[0] : 0;
    entry[14]=vapor_found ? pabsch_roots[1] : 0;
    previous_log_kh=log_kh; previous_log_kc=log_kc;
    //ln_xh2o_aux = ln_xh2o;""")
    anchor = '  std::cout << xco2 << "\\t\\t" << err2 << "\\t\\t" << count << std::endl;'
    fn = once(fn, anchor, """  // The final fugacity audit always evaluates the untransported EOS.
  pabsch_trace_active=false;
  const int trace_count=static_cast<int>(count);
  for (int i=std::max(0,trace_count-5); i<trace_count; ++i) {
    std::ostringstream line;
    line << std::scientific << std::setprecision(17) << "PABSCH_ITER";
    for (double value:trace[i%5]) line << ' ' << value;
    std::cout << line.str() << '\\n';
  }
""" + anchor)
    source = source[:start]+fn+source[end:]
    anchor = '            rows, errors = check_table((case_dir / "output.dat").read_text(), reference, valence, conditions)'
    checker = once(checker, anchor, """            # Verify trace coverage and finitude separately from original criteria.
            trace_errors = []
            headers = list(HEADER.finditer(result.stdout))
            for i, header in enumerate(headers):
                end = headers[i+1].start() if i+1<len(headers) else len(result.stdout)
                segment = result.stdout[header.end():end]
                trace = [line for line in segment.splitlines() if line.startswith("PABSCH_ITER ")]
                iteration = ITERATION.findall(segment)
                if len(iteration)!=1 or len(trace)!=min(5,int(float(iteration[0][2]))):
                    trace_errors.append(f"point {i+1}: incomplete iteration trace")
                    continue
                for line in trace:
                    values = list(map(float,line.split()[1:]))
                    print(f"point {i+1}: {line}")
                    if len(values)!=15 or not all(math.isfinite(v) for v in values) or min(values[-2:])<1:
                        trace_errors.append(f"point {i+1}: nonfinite trace or missing phase root")
            print("Trace columns: iteration sum_x_minus_1 pressure_error_L pressure_error_V rho_L rho_V max_transport_L max_transport_V change_log_KH2O change_log_KCO2 scalar_F delta err2 root_count_L root_count_V")
""" + anchor + "\n            errors += trace_errors")
    if args.apply:
        SOURCE.write_text(source)
        CHECKER.write_text(checker)
    print("Prepared trace variant:", args.mode, "applied:", args.apply)


if __name__ == "__main__":
    main()
