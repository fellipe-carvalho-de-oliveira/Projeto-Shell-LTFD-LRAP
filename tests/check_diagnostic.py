"""Check a GitHub Actions run against the saved local regression reference."""

import hashlib
import json
import math
import re
import subprocess
import sys
from pathlib import Path

TESTS = Path(__file__).resolve().parent
ROOT = TESTS.parent


# Match the normalization in the original project's regression runner.
def normalized_hash(text):
    text = text.replace(str(ROOT), "<REPO_ROOT>")
    for pattern, replacement in (
        (r"otimizacao_\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2}\.txt", "otimizacao_TIMESTAMP.txt"),
        (r"\b\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2}\b", "TIMESTAMP"),
        (r"\b\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2}\b", "TIMESTAMP"),
    ):
        text = re.sub(pattern, replacement, text)
    excluded = ("Inicio:", "Termino:", "Elapsed Time:", "Tempo:")
    filtered = [line.rstrip() for line in text.splitlines() if not line.strip().startswith(excluded)]
    normalized = "\n".join(filtered).strip() + "\n"
    return hashlib.sha256(normalized.encode()).hexdigest()


# Check the Born report against the saved analytic derivatives. The finite-difference columns
# depend on step size and platform, so they are reported as information only.
def check_born(report, reference):
    saved = json.loads((TESTS / "references" / "born_analytic.json").read_text())
    expected = saved["analytic"]
    rows = {}
    for line in report.splitlines():
        match = re.match(r"^(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$", line)
        if match and match[1] not in ("Quantidade",):
            try:
                rows[match[1]] = tuple(float(match[k]) for k in (2, 3, 4, 5))
            except ValueError:
                continue
    count = re.search(r"^Comparacoes realizadas = (\S+)$", report, re.M)
    errors = []
    if not count or int(float(count[1])) != len(expected) or set(rows) != set(expected):
        errors.append(f"unexpected set of derivative rows: {len(rows)} read, {len(expected)} expected")
    worst = ("", 0.0)
    for label, value in expected.items():
        if label not in rows:
            continue
        analytic = rows[label][0]
        scaled = abs(analytic - value) / max(1.0, abs(analytic), abs(value))
        if not math.isfinite(analytic) or scaled > saved["tolerance_scaled"]:
            errors.append(f"{label}: analytic={analytic!r}, saved={value!r}, scaled difference={scaled:.3e}")
        if scaled > worst[1]:
            worst = (label, scaled)
    print(f"Born analytic criterion: {len(rows)} derivatives, largest scaled difference {worst[1]:.3e} ({worst[0]}), "
          f"tolerance {saved['tolerance_scaled']:.0e}")
    # Finite differences: informative diagnostic only (historical metrics kept for context).
    fd_abs = max((abs(v[2]) for v in rows.values()), default=float("nan"))
    fd_rel = max((abs(v[3]) for v in rows.values()), default=float("nan"))
    print(f"Finite-difference diagnostic (not an acceptance criterion): max abs error={fd_abs:.6e}, "
          f"max rel error={fd_rel:.6e}; historical PC metrics {reference['metrics']}")
    if errors:
        raise ValueError("\n".join(errors))


# Verify the transferred source bytes separately from the runtime baseline.
def check_sources():
    manifest = json.loads((TESTS / "local-source-sha256.json").read_text())
    for filename, checksums in manifest.items():
        actual = hashlib.sha256((ROOT / filename).read_bytes()).hexdigest()
        if actual != checksums["transferred"]:
            raise ValueError(f"source checksum differs: {filename}")
    print(f"Verified {len(manifest)} transferred source and data files.")
    # Verify the approved candidate inventory against the source checksum manifest.
    inventory = json.loads((ROOT / "docs/import-manifest.json").read_text())
    candidates = [name for group in inventory["source_files_by_group"].values() for name in group]
    if len(candidates) != inventory["candidate_file_count"] or len(set(candidates)) != len(candidates):
        raise ValueError("duplicate or inconsistent original candidate inventory")
    missing = set(candidates) - manifest.keys()
    if missing:
        raise ValueError(f"original candidate absent from checksum manifest: {sorted(missing)}")
    print(f"Verified coverage of all {len(candidates)} original candidates.")
    # Verify the byte identity and complete selection of the bundled NLopt source.
    vendor = ROOT / "third_party/nlopt"
    upstream = json.loads((vendor / "upstream-blob-sha1.json").read_text())
    expected = set(upstream["files"])
    metadata = {"IMPORT.md", "LGPL-2.1.txt", "upstream-blob-sha1.json"}
    actual = {p.relative_to(vendor).as_posix() for p in vendor.rglob("*") if p.is_file()}
    if actual != expected | metadata:
        raise ValueError(f"vendor inventory mismatch: missing={expected-actual}, extra={actual-expected-metadata}")
    for filename, blob in upstream["files"].items():
        data = (vendor / filename).read_bytes()
        digest = hashlib.sha1(f"blob {len(data)}".encode() + bytes([0]) + data).hexdigest()
        if digest != blob:
            raise ValueError(f"upstream blob mismatch: {filename}")
    print(f"Verified {len(expected)} bundled NLopt upstream blobs.")
    # Remove web URLs before matching filesystem paths; require a drive-letter boundary.
    url = re.compile(r"\b(?:https?|ftp)://[^\s\"'<>]+", re.I)
    absolute_literal = re.compile(
        r'''(?:["']/(?=[\w.~+-])|(?<!\w)[A-Za-z]:(?:\\{2}|/|\\(?=[\w.-]+[\\/]))|#\s*include\s*[<"]/|["']\\{2,}[A-Za-z0-9])'''
    )
    machine_path = re.compile(
        r"/(?:home|Users|root|mnt|media|opt|usr|tmp|var|run|workspace)/"
    )
    # Exercise representative URL, Unix, Windows and checkout-relative cases before scanning.
    def contains_fixed_path(line):
        candidate = url.sub("", line)
        return bool(absolute_literal.search(candidate) or machine_path.search(candidate))

    for sample, expected in (
        ("// https://example.org/home/reference", False),
        ('#include "../../header.hpp"', False),
        ('#include "/some/header.hpp"', True),
        (r'path = "C:\\Users\\name"', True),
        ('path = "C:/Users/name"', True),
        (r'path = "\\\\server\\share"', True),
        ('path = "${PROJECT_SOURCE_DIR}/examples"', False),
        (r'os << "Active rules at T=" << T << " K:\n";', False),
        (r'path = "C:\Users\name"', True),
    ):
        if contains_fixed_path(sample) != expected:
            raise ValueError("fixed-path detector self-test failed")

    portability_files = set(manifest) | {
        "CMakeLists.txt",
        ".github/workflows/validate.yml",
        ".github/workflows/scientific-investigations.yml",
    }
    for filename in sorted(portability_files):
        for number, line in enumerate((ROOT / filename).read_text().splitlines(), 1):
            if contains_fixed_path(line):
                raise ValueError(f"possible fixed absolute path: {filename}:{number}")
    print(f"Checked {len(portability_files)} files for fixed absolute path patterns.")
    return 0


# Run the executable and compare against the latest saved local reference.
def main():
    if sys.argv[1:] == ["--check-sources"]:
        return check_sources()
    case, executable = sys.argv[1:]
    reference = json.loads((TESTS / "local-results.json").read_text())[case]["current"]
    # Never accept a stale Born report from an earlier execution.
    born_report = Path("verificacao_termo_born.log")
    is_born = reference["parser"] == "born_verification"
    if is_born:
        born_report.unlink(missing_ok=True)
    result = subprocess.run([executable], capture_output=True, text=True)
    output = result.stdout + result.stderr
    if result.returncode != reference["return_code"] or result.returncode != 0:
        print(output, end="")
        raise ValueError(f"exit status: PC={reference['return_code']}, GitHub={result.returncode}")
    if is_born:
        # Expose the diagnostic report; acceptance compares the analytic derivatives (check_born).
        print(output, end="")
        report = born_report.read_text()
        print("\n--- Born diagnostic report ---")
        print(report, end="\n" if not report.endswith("\n") else "")
        print("--- End Born diagnostic report ---")
        check_born(report, reference)
    else:
        digest = normalized_hash(output)
        print("PC output SHA-256:    ", reference["normalized_log_sha256"])
        print("GitHub output SHA-256:", digest)
        if digest != reference["normalized_log_sha256"]:
            print(output, end="")
            raise ValueError("normalized output differs from the latest saved local reference")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError) as error:
        print(error, file=sys.stderr)
        sys.exit(1)
