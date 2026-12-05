#!/usr/bin/env python3
"""Refresh the transferred SHA-256 of a source in tests/local-source-sha256.json and record the edit."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "tests" / "local-source-sha256.json"


# Update one manifest entry for an intentional, documented change to a transferred file.
def main():
    if len(sys.argv) != 3:
        print("usage: update_source_hash.py PATH 'description of the edit'", file=sys.stderr)
        return 2
    rel, note = sys.argv[1], sys.argv[2]
    manifest = json.loads(MANIFEST.read_text())
    entry = manifest[rel]
    entry["transferred"] = hashlib.sha256((ROOT / rel).read_bytes()).hexdigest()
    if note not in entry["edits"]:
        entry["edits"].append(note)
    MANIFEST.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
