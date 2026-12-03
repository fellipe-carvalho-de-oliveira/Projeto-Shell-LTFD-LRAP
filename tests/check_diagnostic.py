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


# Check the Born report with the same metrics and tolerance rule as the original.
def check_born(report, reference):
    count = re.search(r"^Comparacoes realizadas = (\S+)$", report, re.M)
    current = {"comparisons": float(count[1])} if count else {}
    for key, label in (("max_abs_error", "absoluto"), ("max_rel_error", "relativo")):
        match = re.search(r"^Maior erro " + label + r" = (\S+) em ([^\n]+)", report, re.M)
        if match:
            current[key] = float(match[1])
            current[key + "_label"] = match[2].strip()
    error_messages = []
    for key, expected in reference["metrics"].items():
        actual = current.get(key)
        if isinstance(expected, (int, float)):
            equal = isinstance(actual, (int, float)) and math.isfinite(actual)
            if equal:
                difference = abs(actual - expected)
                scaled = difference / max(abs(actual), abs(expected), 1.0)
                equal = difference <= reference["tolerances"]["abs"] or scaled <= reference["tolerances"]["rel"]
        else:
            equal = actual == expected
        if not equal:
            error_messages.append(f"{key}: PC={expected!r}, GitHub={actual!r}")
    print("Born metrics:", json.dumps(current, sort_keys=True))
    if error_messages:
        raise ValueError("\n".join(error_messages))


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
        r'''(?:["']/(?=[\w.~+-])|(?<!\w)[A-Za-z]:[\\/]|#\s*include\s*[<"]/|["']\\{2,}[A-Za-z0-9])'''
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
        # Expose the original diagnostic evidence without changing its regression rule.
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
