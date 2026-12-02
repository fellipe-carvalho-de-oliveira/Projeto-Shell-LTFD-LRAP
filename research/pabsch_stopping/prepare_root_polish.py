"""Isolate local Newton polishing of a selected inaccurate phase root.

Run after prepare_physical_policy.py --mode physical in a disposable checkout.
No change to tolerance, equations, phase selection, or production sources.
"""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "Utilities/equilibrium/equilibrium.cpp"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply-to-disposable-checkout", action="store_true", required=True)
    parser.parse_args()
    source = SOURCE.read_text()
    anchor = "  // Capture root quality at the same state used for fugacity."
    if source.count(anchor) != 1:
        raise RuntimeError("expected physical policy overlay")
    # Polish only inaccurate stable roots of the Pabsch experimental solver.
    # Keep the selected density branch and evaluate the actual EOS at each trial.
    block = """
  // Experimental local root polish, using the analytic pressure derivative.
  if (pabsch_capture_roots && P>0.0 && std::isfinite(propsTrho.P) &&
      std::isfinite(propsTrho.PD) && propsTrho.PD>0.0 &&
      std::abs(propsTrho.P/P-1.0)>1e-9) {
    const double original_rho=pabsch_density[flagPhase];
    double best_rho=original_rho;
    double best_error=std::abs(propsTrho.P/P-1.0);
    double trial_rho=original_rho;
    // The tiny trust region prevents moving to a different density branch.
    for (int step=0;step<8 && best_error>1e-9;++step) {
      if (!std::isfinite(propsTrho.PD) || propsTrho.PD<=0.0 ||
          !std::isfinite(propsTrho.P)) break;
      const double delta=(P-propsTrho.P)/propsTrho.PD;
      const double next=trial_rho+delta;
      if (!std::isfinite(next) || next<=0.0 || next==trial_rho ||
          std::abs(next-original_rho)>1e-5*original_rho) break;
      trial_rho=next;
      pcsaft_T_rho(propsTrho,T,trial_rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
      const double error=std::abs(propsTrho.P/P-1.0);
      if (std::isfinite(error) && std::isfinite(propsTrho.PD) &&
          propsTrho.PD>0.0 && error<best_error) {
        best_error=error;
        best_rho=trial_rho;
      }
    }
    // Restore the best actual EOS evaluation, not an extrapolated fugacity.
    if (trial_rho!=best_rho)
      pcsaft_T_rho(propsTrho,T,best_rho,x,parameters,sigma_function_of_T,SigmaComponents,kij_function_of_T,components);
    pabsch_density[flagPhase]=best_rho;
  }

"""
    source=source.replace(anchor,block+anchor,1)
    SOURCE.write_text(source)
    print("Applied targeted analytic pressure-root polish; unchanged policy.")


if __name__=="__main__":
    main()
