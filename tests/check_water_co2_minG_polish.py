"""Verify physical acceptance in a complete water_co2_minG polish report."""

import argparse
from fractions import Fraction
import math
from pathlib import Path
import re
import sys


ROUNDOFF = 64 * sys.float_info.epsilon
SPECIES = ("H2O(L)", "CO2(L)", "H+(L)", "OH-(L)", "HCO3-(L)", "CO3--(L)", "H2O(V)", "CO2(V)")
# Constants used by the bicarbonate driver: R from PCSAFT/definitions.hpp, water molar mass in kg/mol.
GAS_CONSTANT = 8.314462618
# kb*NA from PCSAFT/definitions.hpp, used by the polisher's pressure-work correction.
EOS_GAS_CONSTANT = 1.380648465952442093e-23 * 6.02214076e+23
WATER_MOLAR_MASS = 0.01801528
# The final summary prints 13 significant digits, i.e. a relative rounding error below 5e-13.
SUMMARY_RTOL = 1.e-12
SALTED_LIQUID = ("H2O", "CO2", "H+", "OH-", "HCO3-", "CO3-2", "Na+")
SALTED_VAPOR = ("H2O", "CO2")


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


# Read the corrected and raw energies, their scale and the two density roots of one salted state.
def salted_energy(block, tag):
    prefix = re.escape(f"[REACTIVE_POLISH {tag}] ")
    energy, raw, scale = numbers(fields(
        block, rf"^{prefix}G/RT=(\S+) reaction_max=\S+ phase_max=\S+ G/RT_raw=(\S+) gibbs_scale=(\S+)$"))
    roots = numbers(fields(block, rf"^{prefix}roots \(rho,Pcalc/P-1,dP/drho\)="
                                  r" (\S+) (\S+) (\S+) (\S+) (\S+) (\S+)$"))
    return energy, raw, scale, roots


# Recompute G/RT - G/RT_raw from the printed roots and phase totals, as the polisher does.
def check_pressure_correction(tag, block, moles, energy, raw, scale, roots):
    temperature, pressure = numbers(fields(block, r"^  T = (\S+) K\n  P = (\S+) Pa"))
    eos_rt = EOS_GAS_CONSTANT * temperature
    correction = 0.0
    for total, (density, error, _) in ((math.fsum(moles[:7]), roots[:3]), (math.fsum(moles[7:]), roots[3:])):
        correction += total * (math.log1p(error) - error * pressure / (density * eos_rt))
    if not abs(energy - raw - correction) <= ROUNDOFF * max(1.0, scale):
        raise ValueError(f"{tag}: G/RT is not G/RT_raw plus the pressure-work correction")


# Bind the energy reference to the SLSQP state it was projected from.
# Without projection the reference is a copy of "before", so every printed energy must be identical.
# With projection only the dependent amounts move. Per phase, Gibbs-Duhem gives dG/RT = sum(mu_i/RT dn_i),
# and |mu_i/RT| n_i is one term of gibbs_scale, so |dG/RT| <= max_i(|dn_i|/n_i) * gibbs_scale to first order.
# A factor of two covers the second-order term; the scaled roundoff floor covers the printed precision.
def check_energy_reference(block, before_rows, reference_rows):
    before = salted_energy(block, "before")
    reference = salted_energy(block, "energy_reference")
    old = tuple(row[0] for row in before_rows)
    new = tuple(row[0] for row in reference_rows)
    if old == new:
        if before != reference:
            raise ValueError("energy reference copies the SLSQP state but reports a different energy")
        return
    shift = max(abs(b - a) / a for a, b in zip(old, new) if a > 0.0)
    scale = max(before[2], reference[2])
    limit = 2.0 * shift * scale + ROUNDOFF * max(1.0, scale)
    for label, index in (("G/RT", 0), ("G/RT_raw", 1)):
        if not abs(reference[index] - before[index]) <= limit:
            raise ValueError(f"energy reference {label} moved by {reference[index] - before[index]:.9e}, "
                             f"beyond {limit:.9e} implied by the projection")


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
def read_state(block, tag, species_labels=SPECIES):
    prefix = re.escape(f"[REACTIVE_POLISH {tag}] ")
    energy, chemical, phase, scale = numbers(fields(
        block, rf"^{prefix}G/RT=(\S+) reaction_max=(\S+) phase_max=(\S+) G/RT_raw=\S+ gibbs_scale=(\S+)$"))
    rows = [numbers(fields(block, rf"^{prefix}{re.escape(species)} "
                           r"moles=(\S+) lower=(\S+) upper=(\S+) active=\S+$")) for species in species_labels]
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


# Derive the CTest feed and SLSQP bounds from the original one-mole input.
def salted_feed_and_bounds(molality):
    water, co2 = 0.9, 0.1
    sodium = molality * (water * 0.01801528)
    carbon = co2 + sodium
    hydrogen = 2.0 * water + sodium
    oxygen = water + 2.0 * co2 + 3.0 * sodium
    water_cap = min(hydrogen / 2.0, oxygen)
    co2_cap = min(carbon, oxygen / 2.0)
    ion_cap = max(1.e-18, 1.e-2 * (2.0 * water_cap))
    lower = (1.e-30,) * 6 + (sodium, 1.e-30, 1.e-30)
    upper = (water_cap, co2_cap, min(hydrogen, ion_cap), min(hydrogen, oxygen, ion_cap),
             min(carbon, hydrogen, oxygen / 3.0), min(carbon, oxygen / 3.0),
             sodium, water_cap, co2_cap)
    return (carbon, hydrogen, oxygen, sodium), tuple(zip(lower, upper))


# Accept a printed summary value only if it rounds the exact value to the printed precision.
def same_printed(label, printed, exact):
    if not abs(printed - exact) <= SUMMARY_RTOL * abs(exact):
        raise ValueError(f"summary {label} = {printed!r} does not match the polished state ({exact!r})")


# Read one liquid/vapor section of the final summary in the fixed species order.
def summary_section(block, header, with_ph):
    liquid = "".join(rf"\t{re.escape(name)} = (\S+)\n" for name in SALTED_LIQUID)
    vapor = "".join(rf"\t{re.escape(name)} = (\S+)\n" for name in SALTED_VAPOR)
    ph = r"\tpH final: (\S+)\n" if with_ph else ""
    values = numbers(fields(block, rf"^{re.escape(header)}\n\tLíquido:\n{liquid}{ph}\tVapor:\n{vapor}"))
    if with_ph:
        return values[:7] + values[8:], values[7]
    return values, None


# Compare the summary Gibbs energy in J with R*T*G/RT_raw of the published polished state.
def check_summary_gibbs(block):
    # Single-group patterns return one string, so wrap each in a tuple before conversion.
    temperature, raw, summary = numbers((
        fields(block, r"^  T = (\S+) K$"),
        fields(block, r"^\[REACTIVE_POLISH after\] G/RT=\S+ reaction_max=\S+ phase_max=\S+ "
                      r"G/RT_raw=(\S+) gibbs_scale=\S+$"),
        fields(block, r"^Valor da funcao objetivo G: (\S+)$")))
    same_printed("Gibbs energy (J)", summary, GAS_CONSTANT * temperature * raw)
    return summary


# Tie the final summary to the reported "after" amounts, so the final diagnostics describe that state.
def check_summary_state(block, after_moles):
    moles, ph = summary_section(block, "Moles por especie:", True)
    fractions, _ = summary_section(block, "Frações molares por especie:", False)
    liquid_total, vapor_total = math.fsum(after_moles[:7]), math.fsum(after_moles[7:])
    # Every printed amount and phase fraction must be the rounding of the after state.
    for i, (name, printed, exact) in enumerate(zip((*SALTED_LIQUID, *SALTED_VAPOR), moles, after_moles)):
        phase = "L" if i < 7 else "V"
        same_printed(f"{name}({phase}) moles", printed, exact)
        same_printed(f"{name}({phase}) fraction", fractions[i], exact / (liquid_total if i < 7 else vapor_total))
    totals = numbers(fields(block, r"^Moles totais: (\S+)\nMoles totais fase liquida: (\S+)\n"
                                   r"Moles totais fase vapor: +(\S+)$"))
    for label, printed, exact in zip(("total", "liquid total", "vapor total"), totals,
                                     (liquid_total + vapor_total, liquid_total, vapor_total)):
        same_printed(f"{label} moles", printed, exact)
    # The molal activity diagnostic and the pH must use the same water basis and H+ amount.
    water_kg = after_moles[0] * WATER_MOLAR_MASS
    for name, index in (("H+", 2), ("HCO3-", 4), ("CO2", 1)):
        molality, activity, gamma = numbers(fields(
            block, rf"^  {re.escape(name)}: molality = (\S+), activity = (\S+), gamma_m = (\S+)$"))
        same_printed(f"{name} molality", molality, after_moles[index] / water_kg)
        if not (activity > 0.0 and gamma > 0.0):
            raise ValueError(f"nonpositive {name} activity diagnostic")
        if name == "H+":
            proton_activity = activity
    if not abs(ph + math.log10(proton_activity)) <= 1.e-11 * max(1.0, abs(ph)):
        raise ValueError(f"pH {ph!r} differs from -log10(a_H+) of the polished state")


# Independently verify the complete nine-species state, including fixed sodium.
def check_salted_case(block, molality):
    status = fields(block, r"^\[REACTIVE_POLISH\] .* status=(\w+) ")
    if status not in ("converged", "already_converged"):
        raise ValueError(f"polish status {status}")
    feed, bounds = salted_feed_and_bounds(molality)
    reported_feed = numbers(fields(block, r"^\[REACTIVE_POLISH\] feed \(C,H,O,Na\)= (\S+) (\S+) (\S+) (\S+)$"))
    if feed != reported_feed:
        raise ValueError("reported feed differs from original case feed")
    species = (*SPECIES[:6], "Na+(L)", *SPECIES[6:])
    _, old_chemical, old_phase, _, before_rows = read_state(block, "before", species)
    reference_energy, _, _, reference_scale, reference_rows = read_state(block, "energy_reference", species)
    energy, chemical, phase, scale, rows = read_state(block, "after", species)
    # A feasible energy reference preserves all independent SLSQP coordinates.
    independent = (2, 3, 5, 7, 1) if feed[3] > 0 else (3, 4, 5, 7, 1)
    if any(before_rows[i][0] != reference_rows[i][0] for i in independent):
        raise ValueError("energy reference changed an independent amount")
    # Tie each reported G/RT to its raw objective and the energy reference to the SLSQP state.
    for tag, state_rows in (("before", before_rows), ("energy_reference", reference_rows), ("after", rows)):
        check_pressure_correction(tag, block, tuple(row[0] for row in state_rows), *salted_energy(block, tag))
    check_energy_reference(block, before_rows, reference_rows)
    delta = energy - reference_energy
    if delta > ROUNDOFF * max(1.0, reference_scale, scale):
        raise ValueError(f"Gibbs energy increased by {delta:.9e}")
    if not (0 <= chemical <= 1.e-8 and 0 <= phase <= 1.e-8):
        raise ValueError(f"polish residuals exceed tolerances: {chemical:.9e}, {phase:.9e}")
    # Verify density roots, original bounds and exact balances on both comparable states.
    exact_feed = tuple(map(Fraction, feed))
    for tag, state_rows in (("energy_reference", reference_rows), ("after", rows)):
        roots = numbers(fields(block, rf"^\[REACTIVE_POLISH {tag}\] roots \(rho,Pcalc/P-1,dP/drho\)="
                               r" (\S+) (\S+) (\S+) (\S+) (\S+) (\S+)$"))
        for density, pressure_error, derivative in (roots[:3], roots[3:]):
            if not (density > 0.0 and abs(pressure_error) <= 1.e-9 and derivative > 0.0):
                raise ValueError("invalid phase root")
        for label, (moles, reported_lower, reported_upper), (lower, upper) in zip(species, state_rows, bounds):
            if (reported_lower, reported_upper) != (lower, upper):
                raise ValueError(f"{tag}: {label} bounds differ from original case bounds")
            if not ((moles > 0 or label == "Na+(L)" and moles == 0) and lower <= moles <= upper):
                raise ValueError(f"{label} outside original mole bounds")
        # Compute C/H/O/charge/Na using the exact round-trip mole values.
        n = tuple(Fraction(row[0]) for row in state_rows)
        if n[0] < sum(n[1:7]):
            raise ValueError("liquid is below 50 mol% H2O")
        c, h, o, charge = balances((*n[:6], *n[7:]), exact_feed[:3])
        charge_scale = sum(n[2:5]) + 2 * n[5] + n[6]
        scales = (*exact_feed[:3], charge_scale, exact_feed[3])
        residuals = (c, h, o, charge + n[6], n[6] - exact_feed[3])
        for label, current, balance_scale in zip(("C", "H", "O", "charge", "Na"), residuals, scales):
            if abs(current) > Fraction(ROUNDOFF) * balance_scale:
                raise ValueError(f"{tag}: {label} outside roundoff: {float(current):.9e}")
    # Bind the summary, its Gibbs energy and the consistency test to the after amounts checked above.
    check_summary_state(block, tuple(row[0] for row in rows))
    check_summary_gibbs(block)
    # The final consistency test is recomputed by the driver from the summary state bound above.
    reactions = numbers(re.findall(r"^[ \t]*Reação \d+: (\S+)$", block, re.M))
    fugacities = numbers(re.findall(r"^ln\(fug_Liq/fug_Vap\) para (?:H2O|CO2): (\S+)$", block, re.M))
    if len(reactions) != 3 or len(fugacities) != 2:
        raise ValueError("incomplete final consistency diagnostics")
    final_chemical, final_phase = max(map(abs, reactions)), max(map(abs, fugacities))
    if max(final_chemical, final_phase) > 1.e-8:
        raise ValueError(f"final residuals exceed 1e-8: {final_chemical:.9e}, {final_phase:.9e}")
    return old_chemical, old_phase, final_chemical, final_phase, delta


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
