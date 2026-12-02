"""Prepare an opt-in, disposable checkout to test the direct-SVD backend.

Never use on a working copy containing local edits. This script makes no
persistent changes to the imported files in Git. The ordinary build is
untouched. The experimental workflow runs the original strict comparators.
"""
import argparse
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]
REACTION = ROOT / "Utilities/equilibrium/reaction.cpp"
CMAKE = ROOT / "CMakeLists.txt"
CANDIDATE = ROOT / "research/logk_svd/candidate.cpp"
HEADER = ROOT / "research/logk_svd/integration_generated.hpp"
REACTION_BLOB = "c3b91477e2893aed161e826ebb42348d2311bc8e"


def blob_sha(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest()


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise RuntimeError(f"expected unique anchor: {old!r}")
    return text.replace(old, new, 1)


def prepare():
    # Refuse to patch a changed source or an existing generated header.
    status = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=normal"], cwd=ROOT, text=True)
    if status.strip():
        raise RuntimeError("experimental checkout must be clean")
    raw = REACTION.read_bytes()
    if blob_sha(raw) != REACTION_BLOB or HEADER.exists():
        raise RuntimeError("unexpected legacy source revision or existing overlay")
    reaction = raw.decode()
    cmake = CMAKE.read_text()
    candidate = CANDIDATE.read_text()

    # Reuse the exact tested direct-SVD implementation, not a new copy of it.
    includes = candidate[candidate.index("#include <algorithm>"):candidate.index('extern "C"')]
    body = candidate[candidate.index('extern "C"'):candidate.index("\nvoid require(")]
    if "candidate_gelss(" not in body or "Result solve(" not in body:
        raise RuntimeError("candidate layout changed")
    header = "#pragma once\n" + includes + "\nnamespace experimental_logk_svd {\n" + body + "\n}\n"
    start = reaction.index("DVec solve_linear_svd(const DMat& A, const DVec& C, bool verbose, std::ostream& os)\n{")
    end = reaction.index("    if (verbose) {\n        os << \"\\n[SVD] solve A x = C", start)
    opening_end = reaction.index("\n{", start) + 2
    # Replace only the numerical kernel, retaining the original verbose examples.
    kernel = """
    const size_t m = A.size();
    const size_t n = (m ? A[0].size() : 0);
    const auto result = experimental_logk_svd::solve(A, C);
    DVec x = result.x;
    DVec s = result.s;
    // The legacy report prints n singular values, including structural zeros.
    s.resize(n, 0.0);
    if (verbose)
        os << "[experimental DGELSS] numerical rank=" << result.rank << '\\n';

"""
    reaction = reaction[:opening_end] + kernel + reaction[end:]
    reaction = '#include "../../research/logk_svd/integration_generated.hpp"\n' + reaction
    # Configure LAPACK only inside the disposable candidate checkout.
    anchor = "target_link_libraries(equilibrium PUBLIC pcsaft direct quadrature odrpack)"
    cmake = replace_once(cmake, anchor, anchor + """
# Experimental overlay only: LP64 direct SVD.
set(BLA_SIZEOF_INTEGER 4)
find_package(LAPACK REQUIRED)
target_sources(equilibrium PRIVATE research/logk_svd/bridge.f90)
target_link_libraries(equilibrium PUBLIC LAPACK::LAPACK)
""")
    return reaction, cmake, header


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--apply-to-disposable-checkout", action="store_true")
    args = parser.parse_args()
    reaction, cmake, header = prepare()
    print("Verified original reaction.cpp Git blob:", REACTION_BLOB)
    if not args.apply_to_disposable_checkout:
        print("Dry run: overlay generated in memory; no files changed.")
        return
    REACTION.write_text(reaction)
    CMAKE.write_text(cmake)
    HEADER.write_text(header)
    print("Experimental overlay applied; never commit the generated changes.")
    for path in (REACTION, CMAKE, HEADER):
        print(path.relative_to(ROOT), hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    main()
