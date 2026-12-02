// Experimental coupled Newton in the two independent composition variables.
// Included only in a disposable checkout; the original EOS is unchanged.
  const auto idxCO2_L = liq_indx[0];
  const auto idxH2O_L = liq_indx[1];
  const auto idxCation_L = liq_indx[2];
  const auto idxAnion_L = liq_indx[3];
  const auto idxCO2_V = vap_indx[0];
  const auto idxH2O_V = vap_indx[1];
  const double ac = ElecEstechiCoeff[0]*molality*0.01801528;
  const double aa = ElecEstechiCoeff[1]*molality*0.01801528;
  const double scale = 1.0+ac+aa;
  const double tol2 = tol*tol;
  Vec<double> lx(ncomp_Liq), vy(ncomp_Vap), lp, vp, ldp, ldt, ldx, vdp, vdt, vdx;
  Vec<double> dxdu(ncomp_Liq, 0.0);
  dxdu[idxCO2_L] = 1.0;
  dxdu[idxH2O_L] = -1.0/scale;
  dxdu[idxCation_L] = -ac/scale;
  dxdu[idxAnion_L] = -aa/scale;
  struct State { double f0{}, f1{}, a{}, b{}, c{}, d{}; };
  // Eliminate both normalization equations and the two salt molality constraints.
  auto composition = [&](double u, double v) {
    lx[idxCO2_L] = u;
    lx[idxH2O_L] = (1.0-u)/scale;
    lx[idxCation_L] = ac*lx[idxH2O_L];
    lx[idxAnion_L] = aa*lx[idxH2O_L];
    vy[idxH2O_V] = v;
    vy[idxCO2_V] = 1.0-v;
  };
  // The fugacity coefficient derivatives are analytic, at fixed T and P.
  auto evaluate = [&](double u, double v, State& st) -> bool {
    if (!(u>0.0 && u<1.0 && v>0.0 && v<1.0)) return false;
    composition(u,v);
    bool ok_l=false, ok_v=false;
    getlnFugAndDerivfromTP(0,lp,ldp,ldt,ldx,T,P,lx,parameters_Liq,true,true,ok_l,
      sigma_function_of_T,SigmaComponents_Liq,kij_function_of_T,components_Liq);
    getlnFugAndDerivfromTP(1,vp,vdp,vdt,vdx,T,P,vy,parameters_Vap,true,true,ok_v,
      sigma_function_of_T,SigmaComponents_Vap,kij_function_of_T,components_Vap);
    if (!ok_l || !ok_v) return false;
    st.f0 = std::log(lx[idxH2O_L])+lp[idxH2O_L]-std::log(v)-vp[idxH2O_V];
    st.f1 = std::log(u)+lp[idxCO2_L]-std::log(1.0-v)-vp[idxCO2_V];
    st.a = -1.0/(1.0-u);
    st.c = 1.0/u;
    for(int j=0;j<ncomp_Liq;++j) {
      st.a += ldx[j+idxH2O_L*ncomp_Liq]*dxdu[j];
      st.c += ldx[j+idxCO2_L*ncomp_Liq]*dxdu[j];
    }
    st.b = -1.0/v-vdx[idxH2O_V+idxH2O_V*ncomp_Vap]+vdx[idxCO2_V+idxH2O_V*ncomp_Vap];
    st.d = 1.0/(1.0-v)-vdx[idxH2O_V+idxCO2_V*ncomp_Vap]+vdx[idxCO2_V+idxCO2_V*ncomp_Vap];
    return std::isfinite(st.f0)&&std::isfinite(st.f1)&&std::isfinite(st.a)&&
      std::isfinite(st.b)&&std::isfinite(st.c)&&std::isfinite(st.d);
  };
  // The norm is the original squared change over all six mole fractions.
  const double uweight=1.0+(1.0+ac*ac+aa*aa)/(scale*scale);
  const auto step2 = [&](double du,double dv) { return uweight*du*du+2.0*dv*dv; };
  double u=x[idxCO2_L], v=y[idxH2O_V];
  State current{};
  int count=0, backtracks=0;
  bool accepted_convergence=false;
  double err2=std::numeric_limits<double>::infinity();
  double raw2=err2;
  if (evaluate(u,v,current)) {
    // Keep every accepted composition physical and reduce the actual residual.
    for (int iter=0;iter<nMaxIter;++iter) {
      ++count;
      const double det=current.a*current.d-current.b*current.c;
      if (!std::isfinite(det) || det==0.0) break;
      const double du=(-current.d*current.f0+current.b*current.f1)/det;
      const double dv=(current.c*current.f0-current.a*current.f1)/det;
      raw2=step2(du,dv);
      if (!std::isfinite(raw2)) break;
      const double merit=std::max(std::abs(current.f0),std::abs(current.f1));
      bool accepted=false;
      for(int ls=0;ls<20;++ls) {
        const double alpha=std::ldexp(1.0,-ls);
        const double un=u+alpha*du, vn=v+alpha*dv;
        State trial{};
        if (evaluate(un,vn,trial)) {
          const double trial_merit=std::max(std::abs(trial.f0),std::abs(trial.f1));
          // Near the requested step precision, perform the full step even if
          // reevaluation is dominated by floating-point noise. No tiny line
          // search step can masquerade as convergence.
          if (trial_merit<merit || (ls==0 && raw2<=tol2)) {
            // Use actual rounded compositions, not only their linearized change.
            const double old_water=(1.0-u)/scale;
            const auto sq=[](double value) { return value*value; };
            err2=sq(lx[idxCO2_L]-u)+sq(lx[idxH2O_L]-old_water)+
              sq(lx[idxCation_L]-ac*old_water)+sq(lx[idxAnion_L]-aa*old_water)+
              sq(vy[idxH2O_V]-v)+sq(vy[idxCO2_V]-(1.0-v));
            u=un; v=vn; current=trial;
            accepted=true;
            accepted_convergence=(ls==0 && raw2<=tol2 && err2<=tol2);
            break;
          }
        }
        ++backtracks;
      }
      if (!accepted || accepted_convergence) break;
    }
  }
  // Emit the final accepted state and the true convergence status separately.
  composition(u,v);
  x=lx; y=vy;
  const double xco2=x[idxCO2_L];
  {
    std::ostringstream diagnostic;
    diagnostic << std::scientific << std::setprecision(17)
      << "PABSCH_COUPLED " << accepted_convergence << ' ' << count << ' '
      << backtracks << ' ' << raw2 << ' ' << err2 << ' '
      << current.f0 << ' ' << current.f1;
    std::cout << diagnostic.str() << '\n';
  }
