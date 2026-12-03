"""Controlled Gibbs replay matrix; never modify the production checkout.

Run from a clean Git clone. The default comparisons require only the bundled
NLopt and a C/C++/Fortran toolchain. System variants are optional historical
controls and must be explicitly selected.
"""
import argparse
import ctypes
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
CASES = ("na_cl", "k_cl", "na_no3", "k_no3", "mg_no3")
VARIANTS = {
    "bundled-o3": (False, False, False),
    "bundled-o2": (False, True, False),
    "restored-bundled-o2": (False, True, True),
    "system-o3": (True, False, False),
    "system-o2": (True, True, False),
    "restored-system-o2": (True, True, True),
}


# Run commands with a persistent log, preserving their actual exit codes.
def run_logged(command, cwd, logfile):
    with logfile.open("w", encoding="utf-8") as log:
        log.write("$ " + repr([str(x) for x in command]) + "\n")
        log.flush()
        result = subprocess.run([str(x) for x in command], cwd=cwd, stdout=log,
                                stderr=subprocess.STDOUT, check=False)
    return result.returncode


# Reconstruct the five exact original sources in a disposable worktree only.
def restore_sources(worktree):
    spec = json.loads((worktree / "research/gibbs_replay/original-reads.json").read_text())
    for salt, entry in spec["cases"].items():
        path = worktree / entry["path"]
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != entry["migrated_sha256"]:
            raise ValueError(f"{salt}: migrated source hash differs")
        lines = data.decode("utf-8").split("\n")
        for edit in reversed(entry["edits"]):
            start = edit["line"]
            stop = start + len(edit["remove"])
            if lines[start:stop] != edit["remove"]:
                raise ValueError(f"{salt}: source patch context differs")
            lines[start:stop] = edit["insert"]
        restored = "\n".join(lines).encode("utf-8")
        if hashlib.sha256(restored).hexdigest() != entry["original_sha256"]:
            raise ValueError(f"{salt}: reconstructed source differs from original hash")
        path.write_bytes(restored)


# Expose library resolution and compiler information without changing the optimizer.
def binary_metadata(executable, outfile, bundled, build):
    if sys.platform != "linux":
        outfile.write_text("ELF linkage checks only supported on Linux.\n")
        return
    result = subprocess.run(["ldd", str(executable)], capture_output=True, text=True, check=False)
    outfile.write_text(result.stdout + result.stderr)
    if result.returncode:
        raise ValueError("ldd failed")
    match = re.search(r"libnlopt[^\s]*\s+=>\s+(.+?)\s+\(0x[0-9a-fA-F]+\)", result.stdout)
    if not match or match.group(1) == "not":
        raise ValueError("NLopt shared library is not resolved")
    library = Path(match.group(1)).resolve()
    inside_build = library.is_relative_to(build.resolve())
    if bundled != inside_build:
        raise ValueError(f"wrong NLopt provider: {library}")
    handle = ctypes.CDLL(str(library))
    version = [ctypes.c_int() for _ in range(3)]
    handle.nlopt_version.argtypes = [ctypes.POINTER(ctypes.c_int)] * 3
    handle.nlopt_version.restype = None
    handle.nlopt_version(*(ctypes.byref(v) for v in version))
    numbers = tuple(v.value for v in version)
    if bundled and numbers != (2, 7, 1):
        raise ValueError(f"unexpected bundled NLopt version: {numbers}")
    with outfile.open("a") as log:
        log.write(f"\nNLopt version: {numbers}\nSHA-256: {hashlib.sha256(library.read_bytes()).hexdigest()}\n")


# Preserve numeric-regression and scientific statuses independently of process exit.
def replay_status(logfile):
    content = logfile.read_text(errors="replace")
    regression = re.search(r"^Same-input numeric regression: (PASS|FAIL)$", content, re.M)
    scientific = re.search(r"^Original scientific criteria: (PASS|FAIL)$", content, re.M)
    maxima = re.search(r"^Maximum metric differences: (.+)$", content, re.M)
    return {
        "numeric_regression": regression.group(1) if regression else "NOT_EVALUATED",
        "scientific_criteria": scientific.group(1) if scientific else "NOT_EVALUATED",
        "maximum_metric_differences": json.loads(maxima.group(1)) if maxima else None,
        "regression_failures": re.findall(r"^REGRESSION: (.+)$", content, re.M),
    }


# Compile one profile, then replay only the five originally divergent series.
def run_variant(name, commit, output, jobs, compiler, c_compiler, fortran_compiler):
    system, o2, restored = VARIANTS[name]
    dest = output / name
    dest.mkdir()
    result = {"variant": name, "commit": commit, "cases": {}}
    with tempfile.TemporaryDirectory(prefix="gibbs comparison ") as tmp:
        worktree = Path(tmp) / "checkout"
        subprocess.run(["git", "worktree", "add", "--detach", str(worktree), commit],
                       cwd=ROOT, check=True)
        try:
            if restored:
                restore_sources(worktree)
            build = worktree / "build"
            args = ["cmake", "-S", worktree, "-B", build, "-DCMAKE_BUILD_TYPE=Release",
                    f"-DPCSAFT_USE_SYSTEM_NLOPT={'ON' if system else 'OFF'}"]
            for lang, value in (("CXX", compiler), ("C", c_compiler), ("Fortran", fortran_compiler)):
                if value:
                    args.append(f"-DCMAKE_{lang}_COMPILER={value}")
            if o2:
                # The five original Makefiles use -O2 for C, C++ and Fortran, without NDEBUG.
                args.extend(["-DCMAKE_C_FLAGS_RELEASE=-O2", "-DCMAKE_CXX_FLAGS_RELEASE=-O2",
                             "-DCMAKE_Fortran_FLAGS_RELEASE=-O2", "-DCMAKE_CXX_EXTENSIONS=OFF"])
            result["configure_exit"] = run_logged(args, worktree, dest / "configure.log")
            if result["configure_exit"]:
                return result
            targets = [f"gibbs_{case}" for case in CASES]
            result["build_exit"] = run_logged(
                ["cmake", "--build", build, "--parallel", jobs, "--target", *targets],
                worktree, dest / "build.log")
            if result["build_exit"]:
                return result
            cache = build / "CMakeCache.txt"
            (dest / "CMakeCache.txt").write_bytes(cache.read_bytes())
            for case in CASES:
                executable = build / f"gibbs_{case}"
                logfile = dest / f"{case}.log"
                binary_metadata(executable, dest / f"{case}.linkage.txt", not system, build)
                status = run_logged([sys.executable, worktree / "tests/replay_gibbs_historical.py",
                                     "--case", case, executable], worktree, logfile)
                entry = replay_status(logfile)
                entry["exit_code"] = status
                result["cases"][case] = entry
                print(f"{name} {case}: {entry['numeric_regression']} / "
                      f"{entry['scientific_criteria']} (exit {status})", flush=True)
            return result
        finally:
            subprocess.run(["git", "worktree", "remove", "--force", str(worktree)],
                           cwd=ROOT, check=True)


# Write the matrix summary after each completed variant, with no success masking.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--variant", choices=VARIANTS, action="append")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--cxx")
    parser.add_argument("--cc")
    parser.add_argument("--fortran")
    args = parser.parse_args()
    variants = args.variant or ["bundled-o3", "bundled-o2", "restored-bundled-o2"]
    if len(set(variants)) != len(variants) or args.jobs < 1:
        parser.error("variants must be unique and jobs positive")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    results = []
    for variant in variants:
        try:
            result = run_variant(variant, commit, output, args.jobs, args.cxx, args.cc, args.fortran)
        except (OSError, ValueError, subprocess.SubprocessError) as error:
            result = {"variant": variant, "commit": commit, "cases": {}, "operational_error": str(error)}
            print(f"{variant}: operational error: {error}", file=sys.stderr, flush=True)
        results.append(result)
        (output / "summary.json").write_text(json.dumps(results, indent=2) + "\n")
    complete = all(len(x["cases"]) == len(CASES) for x in results)
    passed = complete and all(c["exit_code"] == 0 for x in results for c in x["cases"].values())
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
