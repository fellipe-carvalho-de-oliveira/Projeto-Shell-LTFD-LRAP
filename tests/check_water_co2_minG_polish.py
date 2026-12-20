"""Verify physical acceptance in a complete water_co2_minG polish report."""

import argparse
from fractions import Fraction
import math
from pathlib import Path
import re
import sys


ROUNDOFF = 64 * sys.float_info.epsilon
SPECIES = ("H2O(L)", "CO2(L)", "H+(L)", "OH-(L)", "HCO3-(L)", "CO3--(L)", "H2O(V)", "CO2(V)")


# Require exactly one matching record in the case and reject nonfinite input.
def fields(block, pattern):
    matches = re.findall(pattern, block, re.M)
    if len(matches) != 1:
        raise ValueError(f"expected one record matching {pattern}, found {len(matches)}")
    return matches[0]


def numbers(values):
    """Read the original binary64 values printed with round-trip precision."""
    result = tuple(map(float, values))
    if not all(map(math.isfinite, result)):
        raise ValueError("nonfinite report value")
    return result


# Calculate signed balances using exact arithmetic on the reported binary64 inputs.
def balances(moles, feed):
    w, co2, h, oh, hco3, co3, w_vap, co2_vap = moles
    carbon, hydrogen, oxygen = feed
    water = w + w_vap
    carbon_dioxide = co2 + co2_vap
    return (carbon_dioxide + hco3 + co3 - carbon,
            2 * water + h + oh + hco3 - hydrogen,
            water + 2 * carbon_dioxide + oh + 3 * hco3 + 3 * co3 - oxygen,
            h - oh - hco3 - 2 * co3)


# Read each state and retain the reported mole bounds for the acceptance check.
def read_state(block, tag):
    prefix = re.escape(f"[REACTIVE_POLISH {tag}] ")
    energy, chemical, phase, scale = numbers(fields(
        block, rf"^{prefix}G/RT=(\S+) reaction_max=(\S+) phase_max=(\S+) G/RT_raw=\S+ gibbs_scale=(\S+)$"))
    rows = [numbers(fields(block, rf"^{prefix}{re.escape(species)} "
                           r"moles=(\S+) lower=(\S+) upper=(\S+) active=\S+$")) for species in SPECIES]
    return energy, chemical, phase, scale, rows


# Verify the candidate against the feed, original bounds and production tolerances.
def check_case(block):
    status = fields(block, r"^\[REACTIVE_POLISH\] .* status=(\w+) ")
    if status not in ("converged", "already_converged"):
        raise ValueError(f"polish status {status}")
    feed = numbers(fields(block, r"^\[Balanço\] Totais pós-flash inicial \(mol\):[ \t]+"
                         r"C = (\S+), H = (\S+), O = (\S+)$"))
    if min(feed) <= 0.0:
        raise ValueError("nonpositive feed")
    before_energy, _, _, before_scale, before_rows = read_state(block, "before")
    after_energy, chemical, phase, after_scale, after_rows = read_state(block, "after")

    # Use the corrected energies and absolute term sums exported by the solver.
    delta = after_energy - before_energy
    energy_tolerance = ROUNDOFF * max(1.0, before_scale, after_scale)
    if not delta <= energy_tolerance:
        raise ValueError(f"ΔG/RT = {delta:.9e} exceeds {energy_tolerance:.9e}")
    if not (0.0 <= chemical <= 1.e-8 and 0.0 <= phase <= 1.e-6):
        raise ValueError(f"residuals exceed tolerances ({chemical:.9e}, {phase:.9e})")

    # Check the two selected density roots from the report.
    roots = numbers(fields(block, r"^\[REACTIVE_POLISH after\] roots \(rho,Pcalc/P-1,dP/drho\)="
                           r" (\S+) (\S+) (\S+) (\S+) (\S+) (\S+)$"))
    for density, pressure_error, derivative in (roots[:3], roots[3:]):
        if not (density > 0.0 and abs(pressure_error) <= 1.e-9 and derivative > 0.0):
            raise ValueError("invalid phase root")

    # Recompute water richness and all four balances from the eight mole amounts.
    for species, (moles, lower, upper) in zip(SPECIES, after_rows):
        if not (moles > 0.0 and lower <= moles <= upper):
            raise ValueError(f"{species} outside original mole bounds")
    before = tuple(Fraction(row[0]) for row in before_rows)
    after = tuple(Fraction(row[0]) for row in after_rows)
    if after[0] < sum(after[1:6]):
        raise ValueError("liquid is below 50 mol% H2O")
    exact_feed = tuple(map(Fraction, feed))
    old_balance = balances(before, exact_feed)
    new_balance = balances(after, exact_feed)
    charge_scale = sum(after[2:5]) + 2 * after[5]
    for label, old, new, scale in zip(("C", "H", "O", "charge"), old_balance, new_balance,
                                      (*exact_feed, charge_scale)):
        limit = max(abs(old), Fraction(ROUNDOFF) * scale)
        if abs(new) > limit:
            raise ValueError(f"{label} balance {float(new):.9e} exceeds ±{float(limit):.9e}")
    return chemical, phase, delta


# Require all 37 cases once, in order, and identify the case on a validation error.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("report", type=Path)
    parts = re.split(r"^Caso (\d+)[ \t]*$", parser.parse_args().report.read_text(encoding="utf-8"), flags=re.M)
    if parts[1::2] != list(map(str, range(1, 38))):
        raise SystemExit("expected exactly cases 1–37 in order")
    metrics = []
    for case, block in zip(parts[1::2], parts[2::2]):
        try:
            metrics.append(check_case(block))
        except ValueError as error:
            raise SystemExit(f"case {case}: {error}") from error
    chemical, phase, delta = map(max, zip(*metrics))
    print(f"37/37 physically accepted; chemical max={chemical:.9e}; phase max={phase:.9e}; "
          f"max ΔG/RT={delta:+.9e}")


if __name__ == "__main__":
    main()
