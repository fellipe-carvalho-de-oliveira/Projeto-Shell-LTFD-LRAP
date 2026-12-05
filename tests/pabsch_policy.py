"""Physical convergence policy for the Pabsch flash checkers (docs/pabsch-convergence-policy.md).

The solvers print PABSCH_FUG / PABSCH_PHYS (salted cases) and PABSCH_BINARY_PHYS (binary flash)
diagnostic lines when PCSAFT_PABSCH_DIAGNOSTICS is set. The legacy squared-step criteria stay as
printed diagnostics; acceptance uses the physical criteria below.
"""
import math
import os

FUGACITY_TOL = 1e-10   # max |ln(x_i phi_i^L / (y_i phi_i^V))| of the volatiles
CLOSURE_TOL = 1e-12    # normalization, molality, stoichiometry/charge and material balance
PRESSURE_TOL = 1e-9    # |Pcalc/P - 1| of both density roots


# Environment that makes the solvers print the physical diagnostics.
def diagnostics_env():
    return {**os.environ, "PCSAFT_PABSCH_DIAGNOSTICS": "1"}


# Collect the numeric payload of every output line starting with the given tag.
def tagged_rows(stdout, tag):
    prefix = tag + " "
    return [list(map(float, line[len(prefix):].split())) for line in stdout.splitlines()
            if line.startswith(prefix)]


# Check all salted-case points; returns error messages (empty when every point conforms).
def check_salt_points(stdout, expected_points):
    fugacity = tagged_rows(stdout, "PABSCH_FUG")
    physical = tagged_rows(stdout, "PABSCH_PHYS")
    if len(fugacity) != expected_points or len(physical) != expected_points:
        raise ValueError(f"missing physical diagnostics: {len(fugacity)}/{len(physical)} of {expected_points}")
    errors = []
    maxima = {"fugacity": 0.0, "closure": 0.0, "pressure": 0.0, "charge": 0.0}
    iterations = 0
    for i, (f, v) in enumerate(zip(fugacity, physical), 1):
        if len(f) != 9 or len(v) != 14 or not all(math.isfinite(a) for a in f + v):
            errors.append(f"point {i}: invalid physical diagnostics")
            continue
        # Fresh roots of both phases exist and the volatile fugacities are equal.
        if f[:2] != [1, 1] or f[2] <= 0:
            errors.append(f"point {i}: no finite phase-root/fugacity evaluation")
        if max(map(abs, f[3:5])) > FUGACITY_TOL:
            errors.append(f"point {i}: isofugacity residual {max(map(abs, f[3:5]))} > {FUGACITY_TOL}")
        if max(map(abs, f[5:9])) > CLOSURE_TOL:
            errors.append(f"point {i}: normalization/molality residual {max(map(abs, f[5:9]))} > {CLOSURE_TOL}")
        # Roots reproduce the pressure, are positive and mechanically stable; charge closes.
        if v[2] != 1 or v[5:7] != [1, 1]:
            errors.append(f"point {i}: final state does not satisfy the physical policy")
        if max(map(abs, v[7:9])) > PRESSURE_TOL:
            errors.append(f"point {i}: pressure error {max(map(abs, v[7:9]))} > {PRESSURE_TOL}")
        if min(v[9:13]) <= 0:
            errors.append(f"point {i}: non-positive density or dP/drho")
        if abs(v[13]) > CLOSURE_TOL:
            errors.append(f"point {i}: charge residual {v[13]} > {CLOSURE_TOL}")
        # The solver must have stopped on the physical test before the iteration cap.
        if v[0] != 1 or not 0 < v[3] < v[4]:
            errors.append(f"point {i}: no explicit physical stop before the iteration limit")
        iterations = max(iterations, int(v[3]))
        maxima["fugacity"] = max(maxima["fugacity"], *map(abs, f[3:5]))
        maxima["closure"] = max(maxima["closure"], *map(abs, f[5:9]))
        maxima["pressure"] = max(maxima["pressure"], *map(abs, v[7:9]))
        maxima["charge"] = max(maxima["charge"], abs(v[13]))
    print(f"Physical policy: {expected_points} points, max iterations={iterations}, maxima={maxima}")
    print(f"Physical-policy failures: {len(errors)}")
    return errors


# Check the 18 binary flash points; returns error messages.
def check_binary_points(stdout, expected_points):
    rows = tagged_rows(stdout, "PABSCH_BINARY_PHYS")
    if len(rows) != expected_points:
        raise ValueError(f"missing binary physical diagnostics: {len(rows)} of {expected_points}")
    errors = []
    maxima = {"fugacity": 0.0, "pressure": 0.0, "balance": 0.0}
    iterations = 0
    for i, v in enumerate(rows, 1):
        if len(v) != 22 or not all(math.isfinite(a) for a in v):
            errors.append(f"point {i}: invalid binary diagnostics")
            continue
        if v[0] != 1 or not 0 <= v[1] < v[2]:
            errors.append(f"point {i}: no explicit physical stop before the iteration limit")
        if v[3:5] != [1, 1] or max(map(abs, v[5:7])) > PRESSURE_TOL or min(v[7:11]) <= 0:
            errors.append(f"point {i}: density root or pressure criterion failed")
        if not 0 <= v[11] <= 1 or max(abs(v[12]), abs(v[13])) > CLOSURE_TOL:
            errors.append(f"point {i}: beta or normalization failed")
        for j in range(2):
            x_l, x_v, fug, balance = v[14 + 4 * j: 18 + 4 * j]
            if not (0 < x_l <= 1 and 0 < x_v <= 1):
                errors.append(f"point {i}: unphysical composition")
            if abs(fug) > FUGACITY_TOL:
                errors.append(f"point {i}: isofugacity residual {fug} > {FUGACITY_TOL}")
            if abs(balance) > CLOSURE_TOL:
                errors.append(f"point {i}: material balance {balance} > {CLOSURE_TOL}")
            maxima["fugacity"] = max(maxima["fugacity"], abs(fug))
            maxima["balance"] = max(maxima["balance"], abs(balance))
        maxima["pressure"] = max(maxima["pressure"], *map(abs, v[5:7]))
        iterations = max(iterations, int(v[1]))
    print(f"Binary physical policy: {expected_points} points, max iterations={iterations}, maxima={maxima}")
    print(f"Physical-policy failures: {len(errors)}")
    return errors
