"""Sample the tangent-plane distance on physically admissible Pabsch trial phases.

Run after the physical salt/binary policy and local root polish overlays.
A finite grid is a falsification screen, not a proof of global stability.
No source or reference modification is promoted to production.
"""
from pathlib import Path

ROOT=Path(__file__).resolve().parents[2]
SOURCE=ROOT/"Utilities/equilibrium/equilibrium.cpp"
CHECKS=[ROOT/"tests"/name for name in ("check_pabsch_nacl.py","check_pabsch_solubility.py","check_pabsch_binary.py")]


def once(s,old,new):
    if s.count(old)!=1:
        raise RuntimeError(f"unexpected anchor: {old!r}")
    return s.replace(old,new,1)


def main():
    s=SOURCE.read_text()
    if s.count('"PABSCH_BINARY_PHYS "')!=1 or s.count('"PABSCH_PHYS "')!=2:
        raise RuntimeError("expected physical salt and binary overlays")
    # Reuse the actual EOS and independently checked phase roots for trial
    # compositions; reference chemical potentials are from the liquid state.
    helper="""
namespace {
// Track minimum TPD and invalid evaluations without treating them as stable.
struct PabschTpdScreen {
  int tried=0, valid=0;
  double minimum=1e100, wco2=0.0, salt=0.0;
  int phase=-1;
};

void pabsch_tpd_trial(PabschTpdScreen& out, Vec<double>& w,
    const Vec<double>& h, int branch, double T, double P,
    param& par, pcsaft_par_as_func_of_T sf,
    const Vec<Pair<String,int>>& sc, kij_as_func_of_T kf,
    const Vec<String>& names, double co2, double m,
    Vec<double>& lp,Vec<double>& dp,Vec<double>& dt,Vec<double>& dx)
{
  ++out.tried;
  bool root=false;
  getlnFugAndDerivfromTP(branch,lp,dp,dt,dx,T,P,w,par,true,false,root,sf,sc,kf,names);
  if (!root || !pabsch_root_ok[branch] ||
      !std::isfinite(pabsch_pressure_error[branch]) ||
      std::abs(pabsch_pressure_error[branch])>1e-9 ||
      !std::isfinite(pabsch_pd[branch]) || pabsch_pd[branch]<=0.0 ||
      !std::isfinite(pabsch_density[branch]) || pabsch_density[branch]<=0.0) return;
  double tpd=0.0;
  for (unsigned j=0;j<w.size();++j) {
    if (!std::isfinite(w[j]) || w[j]<=0.0 || !std::isfinite(lp[j]) ||
        !std::isfinite(h[j])) return;
    tpd+=w[j]*(std::log(w[j])+lp[j]-h[j]);
  }
  if (!std::isfinite(tpd)) return;
  ++out.valid;
  if (tpd<out.minimum) {
    out.minimum=tpd; out.phase=branch; out.wco2=co2; out.salt=m;
  }
}

// Include actual composition and its neighborhood, plus a pre-fixed grid
// of salt-free compositions on both density branches.
void pabsch_tpd_binary(PabschTpdScreen& out, const Vec<double>& h,
    const Vec<double>& liquid, const Vec<double>& vapor, int c,
    double T,double P,param& par,pcsaft_par_as_func_of_T sf,
    const Vec<Pair<String,int>>& sc,kij_as_func_of_T kf,const Vec<String>& names)
{
  Vec<double> w(2),lp,dp,dt,dx;
  auto sample=[&](double u) {
    if (!(u>0.0 && u<1.0)) return;
    w[c]=u; w[1-c]=1.0-u;
    for (int branch=0;branch<2;++branch)
      pabsch_tpd_trial(out,w,h,branch,T,P,par,sf,sc,kf,names,u,0.0,lp,dp,dt,dx);
  };
  // The endpoints are approached, not evaluated at log(0).
  for (double u:{1e-8,1e-6,1e-4,0.001,0.005,0.01,0.02,0.05,0.1,0.2,0.3,
                0.4,0.5,0.6,0.7,0.8,0.9,0.95,0.98,0.99,0.995,0.999,
                0.9999,0.999999,0.99999999}) sample(u);
  for (double u:{liquid[c],vapor[c]}) {
    sample(u);
    for (double factor:{0.001,0.01,0.1}) {
      const double d=factor*std::min(u,1.0-u);
      sample(u-d); sample(u+d);
    }
  }
}

// Parameterize the aqueous trial by molality and CO2/H2O mole ratio;
// both electrolyte stoichiometry and normalization are enforced exactly.
void pabsch_tpd_salt(PabschTpdScreen& out,const Vec<double>& h,
    const Vec<double>& liquid,int wh,int wc,int cat,int an,
    double m,const Vec<double>& nu,double T,double P,param& par,
    pcsaft_par_as_func_of_T sf,const Vec<Pair<String,int>>& sc,
    kij_as_func_of_T kf,const Vec<String>& names)
{
  Vec<double> w(4),lp,dp,dt,dx;
  auto sample=[&](double salt,double u) {
    if (!(salt>0.0 && u>0.0 && u<1.0)) return;
    const double ratio=u/(1.0-u);
    const double water=1.0/(1.0+ratio+(nu[0]+nu[1])*salt*0.01801528);
    w[wh]=water; w[wc]=ratio*water;
    w[cat]=nu[0]*salt*0.01801528*water;
    w[an]=nu[1]*salt*0.01801528*water;
    // Ions are nonvolatile in the Pabsch phase model: aqueous branch only.
    pabsch_tpd_trial(out,w,h,0,T,P,par,sf,sc,kf,names,u,salt,lp,dp,dt,dx);
  };
  for (double salt:{0.001,0.01,0.1,0.5,1.0,2.0,4.0,6.0,8.0,10.0})
    for (double u:{1e-6,1e-4,0.001,0.01,0.05,0.1,0.25,0.5,0.75,0.9,0.99})
      sample(salt,u);
  const double u=liquid[wc]/(liquid[wh]+liquid[wc]);
  for (double factor:{0.9,0.99,1.0,1.01,1.1})
    for (double delta:{-0.1,-0.01,0.0,0.01,0.1})
      sample(m*factor,u+delta*std::min(u,1.0-u));
}

// A negative TPD is evidence against stability; a finite grid cannot
// certify absence of unsampled minima. Report every invalid trial.
void pabsch_tpd_report(const char* tag,const PabschTpdScreen& q)
{
  std::ostringstream line;
  line<<std::scientific<<std::setprecision(17)<<tag<<' '<<q.tried<<' '
    <<q.valid<<' '<<q.minimum<<' '<<q.phase<<' '<<q.wco2<<' '<<q.salt;
  std::cout<<line.str()<<'\\n';
}
}
"""
    s=once(s,"// inicio funções novas a partir de 1/12/2025",helper+"\n// inicio funções novas a partir de 1/12/2025")
    # Insert the screen after the final physical diagnostic, before capture
    # is disabled. Use copies of parameters to avoid modifying the solution.
    for name,next_name in [
        ("equilibrium_H2O_otherVolatileComponent_and_electrolytes3",
         "equilibrium_H2O_otherVolatileComponent_and_electrolytes2"),
        ("equilibrium_H2O_otherVolatileComponent_and_electrolytes",
         "directObjFuncTrackinCriticalPoint")]:
        start=s.index("auto "+name+"(")
        end=s.index("auto "+next_name+"(",start)
        fn=s[start:end]
        a="    pabsch_capture_roots=false;"
        fn=once(fn,a,"""    // Use a common liquid tangent plane and a neutral trial manifold.
    if (final_pass) {
      Vec<double> h(x.size()),hv(y.size()),liquid_binary(2);
      for (unsigned j=0;j<x.size();++j) h[j]=std::log(x[j])+lp[j];
      hv[idxH2O_V]=h[idxH2O_L]; hv[idxCO2_V]=h[idxCO2_L];
      liquid_binary[idxH2O_V]=x[idxH2O_L]/(x[idxH2O_L]+x[idxCO2_L]);
      liquid_binary[idxCO2_V]=1.0-liquid_binary[idxH2O_V];
      PabschTpdScreen aqueous,saltfree;
      pabsch_tpd_salt(aqueous,h,x,idxH2O_L,idxCO2_L,idxCation_L,idxAnion_L,
        molality,ElecEstechiCoeff,T,P,check_pl,sigma_function_of_T,
        SigmaComponents_Liq,kij_function_of_T,components_Liq);
      pabsch_tpd_binary(saltfree,hv,liquid_binary,y,idxCO2_V,T,P,
        check_pv,sigma_function_of_T,SigmaComponents_Vap,kij_function_of_T,components_Vap);
      pabsch_tpd_report("PABSCH_TPD_AQUEOUS",aqueous);
      pabsch_tpd_report("PABSCH_TPD_SALTFREE",saltfree);
    }
"""+a)
        s=s[:start]+fn+s[end:]
    start=s.index("auto flashAtConst_T_and_P_finding_beta(")
    end=s.index("auto Bubble_P(",start)
    fn=s[start:end]
    a="  pabsch_capture_roots=false;"
    fn=once(fn,a,"""  // Binary Pabsch trials span both density branches at fixed T and P.
  if (physical_stop) {
    Vec<double> h(x_liq.size());
    for (unsigned j=0;j<x_liq.size();++j)
      h[j]=std::log(x_liq[j])+ln_fug_coeff_liq[j];
    auto copy=parameters;
    PabschTpdScreen saltfree;
    pabsch_tpd_binary(saltfree,h,x_liq,x_vap,1,T,P,copy,
      sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    pabsch_tpd_report("PABSCH_TPD_SALTFREE",saltfree);
  }
"""+a)
    s=s[:start]+fn+s[end:]
    SOURCE.write_text(s)
    # Print the diagnostic only, retaining original and physical comparators.
    # Invalid and negative trials are explicitly visible, not silently passed.
    for path in CHECKS:
        text=path.read_text()
        if path.name=="check_pabsch_nacl.py":
            a='            final_rows = [line for line in result.stdout.splitlines()'
            indent="            "; var="result"; expected="2*len(conditions)"
        elif path.name=="check_pabsch_solubility.py":
            a='        final_rows = [line for line in run.stdout.splitlines()'
            indent="        "; var="run"; expected="40"
        else:
            a='        root_rows = [line for line in result.stdout.splitlines()'
            indent="        "; var="result"; expected="18"
        block=f"""tpd_rows=[line for line in {var}.stdout.splitlines() if line.startswith("PABSCH_TPD_")]
if len(tpd_rows)!={expected}:
    raise ValueError(f"missing TPD screen records: {{len(tpd_rows)}}")
for i,line in enumerate(tpd_rows,1):
    print(f"screen {{i}}: {{line}}")
"""
        block="".join(indent+line+"\n" for line in block.splitlines())
        text=once(text,a,block+a)
        path.write_text(text)
    print("Applied bounded TPD diagnostic screen; no global certificate.")


if __name__=="__main__":
    main()
