"""Apply the authorized physical policy to the binary Pabsch flash.

This overlay affects a disposable checkout only. The original worksheet
comparison and 50-iteration caps are preserved. Apply after the salted
physical policy overlay and optionally the local root polish.
"""
import argparse
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/"Utilities/equilibrium/equilibrium.cpp"
BINARY=ROOT/"examples/pcsaft/cpp/electrolytes_pabsch_et_al/water_co2/main.cpp"
CHECK=ROOT/"tests/check_pabsch_binary.py"


def once(s,old,new):
    if s.count(old)!=1:
        raise RuntimeError(f"unexpected anchor: {old!r}")
    return s.replace(old,new,1)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode",choices=["control","physical"],required=True)
    args=parser.parse_args()
    physical=args.mode=="physical"
    s=SOURCE.read_text()
    if s.count("bool pabsch_capture_roots = false;")!=1:
        raise RuntimeError("expected physical root capture overlay")
    start=s.index("auto flashAtConst_T_and_P_finding_beta(")
    end=s.index("auto Bubble_P(",start)
    f=s[start:end]
    # Capture both selected roots for every EOS call in this isolated flash.
    f=once(f,"  beta = 0.5;","  pabsch_capture_roots=true;\n  bool physical_stop=false;\n  beta = 0.5;")
    if physical:
        # Tighten the independent Rachford-Rice solve and actually apply its
        # last accepted step. Interior bracket handling uses the analytic
        # monotone RR derivative, preserving the legacy outer update.
        old="""      count_newton++;
      rachford_rice(F, F_prime, beta);
      dbeta = -F / F_prime;
      beta_new = beta + dbeta;
      if (beta_new > 1. || beta_new < 0.)
        beta_new = beta * 0.5; // original line
      errorbeta = abs(beta_new / beta - 1.);
      if (errorbeta < tol) break;
      beta = beta_new;"""
        f=once(f,"    count_newton = 0;","    count_newton = 0;\n    double beta_lo=0.0,beta_hi=1.0;")
        f=once(f,old,"""      count_newton++;
      rachford_rice(F, F_prime, beta);
      // A residual criterion controls the material balance, not step size.
      if (std::isfinite(F) && std::abs(F)<=1e-13) {
        errorbeta=0.0;
        break;
      }
      if (!std::isfinite(F) || !std::isfinite(F_prime) || F_prime>=0.0) break;
      if (F>0.0) beta_lo=beta; else beta_hi=beta;
      dbeta=-F/F_prime;
      beta_new=beta+dbeta;
      if (!std::isfinite(beta_new) || beta_new<=beta_lo || beta_new>=beta_hi)
        beta_new=beta_lo+(beta_hi-beta_lo)/2.0;
      errorbeta=std::abs(beta_new-beta);
      beta=beta_new;""")
        # EOS evaluation is now made before the stopping decision.
        f=once(f,"    if ((maxlnErrLiq < tol) && (maxlnErrVap < tol)) break;",
               "    // Legacy composition-step criterion remains diagnostic only.")
        old="""    for (i = 0; i < dim; i++)
    {
      K[i] = std::exp(ln_fug_coeff_liq[i] - ln_fug_coeff_vap[i]);"""
        new="""    // Verify the current material balance, normalization, fresh
    // isofugacity, and local pressure-root quality before accepting.
    bool ok=std::isfinite(beta) && beta>=0.0 && beta<=1.0 &&
      count_newton<max_iter_newton;
    double sx=0.0,sy=0.0;
    for (int phase=0;phase<2;++phase) {
      ok=ok && pabsch_root_ok[phase] &&
        std::isfinite(pabsch_pressure_error[phase]) &&
        std::abs(pabsch_pressure_error[phase])<=1e-9 &&
        std::isfinite(pabsch_pd[phase]) && pabsch_pd[phase]>0.0 &&
        std::isfinite(pabsch_density[phase]) && pabsch_density[phase]>0.0;
    }
    for (i=0;i<dim;++i) {
      sx+=x_liq[i]; sy+=x_vap[i];
      const double fug=std::log(x_liq[i])+ln_fug_coeff_liq[i]-
        std::log(x_vap[i])-ln_fug_coeff_vap[i];
      const double balance=(1.0-beta)*x_liq[i]+beta*x_vap[i]-z[i];
      ok=ok && x_liq[i]>0.0 && x_liq[i]<=1.0 &&
        x_vap[i]>0.0 && x_vap[i]<=1.0 && std::isfinite(fug) &&
        std::abs(fug)<=1e-10 && std::isfinite(balance) && std::abs(balance)<=1e-12;
    }
    if (ok && std::abs(sx-1.0)<=1e-12 && std::abs(sy-1.0)<=1e-12) {
      physical_stop=true;
      break;
    }
"""+old
        f=once(f,old,new)
    # Independently evaluate final roots again at the returned state. No
    # extrapolated fugacity, stale flags, or false success on iteration limit.
    f=once(f,"  niterNewton = k;", """  niterNewton = k;
  getlnFugAndDerivfromTP(1, ln_fug_coeff_vap, DlnFugDP, DlnFugDT, DlnFugDx,
    T,P,x_vap,parameters,true,false,convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  getlnFugAndDerivfromTP(0, ln_fug_coeff_liq, DlnFugDP, DlnFugDT, DlnFugDx,
    T,P,x_liq,parameters,true,false,convergeDensity,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
  std::ostringstream physical_line;
  physical_line << std::scientific << std::setprecision(17)
    << "PABSCH_BINARY_PHYS " << physical_stop << ' ' << k << ' ' << max_iter << ' '
    << pabsch_root_ok[0] << ' ' << pabsch_root_ok[1] << ' '
    << pabsch_pressure_error[0] << ' ' << pabsch_pressure_error[1] << ' '
    << pabsch_density[0] << ' ' << pabsch_density[1] << ' '
    << pabsch_pd[0] << ' ' << pabsch_pd[1];
  for (i=0;i<dim;++i)
    physical_line << ' ' << std::log(x_liq[i])+ln_fug_coeff_liq[i]-
      std::log(x_vap[i])-ln_fug_coeff_vap[i];
  std::cout << physical_line.str() << '\\n';
  pabsch_capture_roots=false;""")
    s=s[:start]+f+s[end:]
    # The final independent main-level audit is retained unchanged. The
    # extra root check uses the same EOS policy as the flash itself.
    checker=CHECK.read_text()
    a='        diagnostics = [line for line in result.stdout.splitlines() if line.startswith("PABSCH_BINARY ")]'
    checker=once(checker,a,'''        root_rows = [line for line in result.stdout.splitlines() if line.startswith("PABSCH_BINARY_PHYS ")]
        if len(root_rows)!=18:
            raise ValueError("missing binary pressure-root diagnostics")
        policy_errors=[]
        for i,line in enumerate(root_rows,1):
            print(f"point {i}: {line}")
            v=list(map(float,line.split()[1:]))
            if len(v)!=13 or not all(math.isfinite(a) for a in v):
                policy_errors.append(f"point {i}: invalid pressure diagnostic")
                continue
            if v[3:5]!=[1,1] or max(map(abs,v[5:7]))>1e-9 or min(v[7:11])<=0 or max(map(abs,v[11:13]))>1e-10:
                policy_errors.append(f"point {i}: root or fugacity criterion failed")
            if PHYSICAL and (v[0]!=1 or not 0<=v[1]<v[2]):
                policy_errors.append(f"point {i}: physical stop not attained")
'''.replace("PHYSICAL",str(physical))+a)
    a='            maxima = [max(a, abs(b)) for a,b in zip(maxima, (v[9],v[13],v[10],v[14]))]'
    checker=once(checker,a,a+'''
            if max(abs(v[10]),abs(v[14]),abs(v[7]+v[11]-1.0),abs(v[8]+v[12]-1.0))>1e-12:
                policy_errors.append(f"point {i}: material balance or normalization failed")
''')
    a='        check_output(result.stdout, reference)\n        if errors:'
    checker=once(checker,a,'        check_output(result.stdout, reference)\n        errors += policy_errors\n        if errors:')
    SOURCE.write_text(s)
    CHECK.write_text(checker)
    print("Binary physical policy overlay:",args.mode)


if __name__=="__main__":
    main()
