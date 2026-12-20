"""Adversarial checks: tampered water_co2_NaHCO3_minG reports must be rejected.

Usage: python3 -B tests/check_water_co2_NaHCO3_minG_tamper.py <otimizacao_*.txt from water_co2_NaHCO3_minG>

The genuine report must pass; each mutation must be rejected by the CTest checker
(check_water_co2.parse_report) and, for the Gibbs mutation, also by the reference
regeneration gate without writing any file.
"""

import argparse
import contextlib
from datetime import date
import io
import hashlib
from pathlib import Path
import re
import sys
import tempfile

import check_water_co2
import regenerate_water_co2_NaHCO3_minG as regenerate_module

CASE = "water_co2_NaHCO3_minG"
NUMBER = r"[-+]?\d\.\d+e[-+]\d+"


# Split the report into its preamble and case blocks so one case can be edited alone.
def split_cases(report):
    parts = re.split(r"(^Caso \d+[ \t]*\n)", report, flags=re.M)
    return parts[0], [(parts[i], parts[i + 1]) for i in range(1, len(parts), 2)]


# Reassemble the report with one replaced case block.
def replace_case(report, index, block):
    head, cases = split_cases(report)
    cases[index] = (cases[index][0], block)
    return head + "".join(header + body for header, body in cases)


# Return the mole column of one REACTIVE_POLISH state, in the printed species order.
def state_moles(block, tag):
    return re.findall(rf"^\[REACTIVE_POLISH {re.escape(tag)}\] \S+ moles=(\S+) ", block, re.M)


# Accept a report only if the CTest parser finds no structural or physical error.
def verdict(report):
    # Silence the parser's informational summary lines; only the verdict is reported.
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            _, errors = check_water_co2.parse_report(report, CASE)
    except ValueError as error:
        return str(error)
    return "; ".join(errors)


# Swap every "after" amount for the corresponding "energy_reference" amount.
def swap_after_for_reference(block):
    reference = iter(state_moles(block, "energy_reference"))
    return re.sub(r"^(\[REACTIVE_POLISH after\] \S+ moles=)(\S+)",
                  lambda m: m[1] + next(reference), block, flags=re.M)


# Change only the summary Gibbs energy (J).
def tamper_gibbs(block):
    return re.sub(r"^(Valor da funcao objetivo G: )\S+$", r"\g<1>1.234567890000e+08", block, flags=re.M)


# Add a constant to the printed G/RT (and optionally G/RT_raw) of one REACTIVE_POLISH state.
def shift_energy(block, tag, delta, raw=False):
    def shifted(match):
        value = f"{float(match[2]) + delta:.16e}"
        if raw:
            return f"{match[1]}{value}{match[3]}{float(match[4]) + delta:.16e}"
        return f"{match[1]}{value}{match[3]}{match[4]}"
    return re.sub(rf"^(\[REACTIVE_POLISH {re.escape(tag)}\] G/RT=)(\S+)( .* G/RT_raw=)(\S+)",
                  shifted, block, count=1, flags=re.M)


# Double the declared feed and every reported amount and bound, keeping all balances self-consistent.
def duplicate_feed(block):
    def double(match):
        return f"{2.0 * float(match[0]):.16e}"
    block = re.sub(rf"^(\[REACTIVE_POLISH\] feed \(C,H,O,Na\)=)(.*)$",
                   lambda m: m[1] + re.sub(NUMBER, double, m[2]), block, flags=re.M)
    return re.sub(rf"^(\[REACTIVE_POLISH \w+\] \S+ )(moles=\S+ lower=\S+ upper=\S+)",
                  lambda m: m[1] + re.sub(NUMBER, double, m[2]), block, flags=re.M)


# Replace the raw and the summarized NLopt status codes together.
def set_status(block, status):
    block = re.sub(r"^(\[REACTIVE_POLISH\] nlopt_status=)-?\d+", rf"\g<1>{status}", block, flags=re.M)
    return re.sub(r"^(Status NLopt: )\S+$", rf"\g<1>{status}", block, flags=re.M)


# Mark the polish as failed while leaving the states untouched.
def fail_polish(block):
    return re.sub(r"^(\[REACTIVE_POLISH\] .* status=)\w+ ", r"\g<1>no_progress ", block, flags=re.M)


# Run the regeneration gate against a scratch reference path and require that nothing is written.
def regeneration_rejected(report, tamper_metrics):
    with contextlib.redirect_stdout(io.StringIO()):
        cases, _ = check_water_co2.parse_report(report, CASE)
    if tamper_metrics:
        cases["1"]["norm_equations"] = 123456789.0
    reference = regenerate_module.json.loads(regenerate_module.REFERENCE.read_text())
    saved = regenerate_module.REFERENCE
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp) / "reference.json"
        regenerate_module.REFERENCE = target
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                    regenerate_module.regenerate(reference, (cases, {}, report), Path("tampered.txt"), (0.0, 0.0),
                                             date(2026, 12, 20))
        except ValueError as error:
            return str(error), target.exists()
        finally:
            regenerate_module.REFERENCE = saved
        return "", target.exists()


# Apply every mutation to the first case whose after state differs from its energy reference.
def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("report", type=Path)
    report = parser.parse_args().report.read_text(encoding="utf-8")
    reference_hash = hashlib.sha256(regenerate_module.REFERENCE.read_bytes()).hexdigest()
    failures = []

    # The genuine report is the control and must pass the same checker.
    genuine = verdict(report)
    print(f"genuine report: {'ACCEPTED' if not genuine else 'REJECTED: ' + genuine}")
    if genuine:
        failures.append("genuine report rejected")

    _, cases = split_cases(report)
    index = next(i for i, (_, block) in enumerate(cases)
                 if state_moles(block, "after") != state_moles(block, "energy_reference"))
    block = cases[index][1]
    label = cases[index][0].strip()
    # Also exercise a point whose energy reference is an exact copy of the SLSQP state.
    copy_index = next(i for i, (_, b) in enumerate(cases)
                      if state_moles(b, "before") == state_moles(b, "energy_reference"))
    copy_block = cases[copy_index][1]
    copy_label = cases[copy_index][0].strip()
    mutations = {
        "after mols replaced by energy_reference mols": swap_after_for_reference(block),
        "summary Gibbs set to 123456789 J": tamper_gibbs(block),
        "feed, mols and bounds duplicated": duplicate_feed(block),
        "after G/RT +1e-3 and energy_reference G/RT +2e-3":
            shift_energy(shift_energy(block, "after", 1.e-3), "energy_reference", 2.e-3),
        "after G/RT and G/RT_raw +1e-3, energy_reference G/RT and G/RT_raw +2e-3":
            shift_energy(shift_energy(block, "after", 1.e-3, True), "energy_reference", 2.e-3, True),
        "energy_reference G/RT and G/RT_raw +2e-3 (projected reference)":
            shift_energy(block, "energy_reference", 2.e-3, True),
        "NLopt status -1": set_status(block, -1),
        "NLopt status 0": set_status(block, 0),
        "NLopt status -4 with failed polish": fail_polish(set_status(block, -4)),
    }
    # Each mutation must be rejected with a diagnostic naming the tampered case.
    for name, mutated in mutations.items():
        if mutated == block:
            failures.append(f"mutation did not change the report: {name}")
            continue
        message = verdict(replace_case(report, index, mutated))
        print(f"{label}, {name}: {'REJECTED: ' + message.splitlines()[0] if message else 'ACCEPTED'}")
        if not message:
            failures.append(name)

    # A copied reference must report exactly the energy of the SLSQP state.
    name = "energy_reference G/RT and G/RT_raw +1e-12 (copied reference)"
    mutated = shift_energy(copy_block, "energy_reference", 1.e-12, True)
    message = verdict(replace_case(report, copy_index, mutated)) if mutated != copy_block else ""
    print(f"{copy_label}, {name}: {'REJECTED: ' + message.splitlines()[0] if message else 'ACCEPTED'}")
    if not message:
        failures.append(name)

    # Roundoff termination (-4) remains acceptable when the validated polish approved the point.
    message = verdict(replace_case(report, index, set_status(block, -4)))
    print(f"{label}, NLopt status -4 with validated polish: {'ACCEPTED' if not message else 'REJECTED: ' + message}")
    if message:
        failures.append("validated -4 recovery rejected")

    # The regeneration gate must refuse a mismatched Gibbs objective in the report or in the metrics.
    first = cases[0][1]
    for name, mutated, tamper_metrics in (("report summary Gibbs", replace_case(report, 0, tamper_gibbs(first)), False),
                                          ("saved Gibbs metric", report, True)):
        try:
            message, written = regeneration_rejected(mutated, tamper_metrics)
        except ValueError as error:
            message, written = f"parse_report: {error}", False
        print(f"regeneration with tampered {name}: {'REFUSED: ' + message.splitlines()[0] if message else 'WRITTEN'}"
              f"{' (file written!)' if written else ''}")
        if not message or written:
            failures.append(f"regeneration accepted tampered {name}")
    if hashlib.sha256(regenerate_module.REFERENCE.read_bytes()).hexdigest() != reference_hash:
        failures.append("saved reference changed")

    if failures:
        raise SystemExit("FAILED: " + "; ".join(failures))
    print("All tampered reports rejected; genuine report and validated -4 recovery accepted.")


if __name__ == "__main__":
    sys.exit(main())
