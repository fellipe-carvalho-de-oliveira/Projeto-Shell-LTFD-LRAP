"""Run an existing regression checker or executable in an isolated case tree."""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

# Keep the source checkout free of Python cache artifacts from this launcher.
sys.dont_write_bytecode = True
from run_example import ROOT, gibbs_inputs, stage, verify_inputs


# Preserve the original command, environment and exit status; only its cwd changes.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    source = args.source
    command = args.command
    if command and command[0] == "--":
        command = command[1:]
    if (source.is_absolute() or ".." in source.parts or
            not (ROOT / source).is_file() or not command):
        parser.error("provide a repository-relative source and command after --")
    feeds = gibbs_inputs()
    with tempfile.TemporaryDirectory(prefix="pcsaft test ") as tmp:
        case = stage(source, Path(tmp), feeds)
        verify_inputs(source, case, feeds)
        return subprocess.run(command, cwd=case, check=False).returncode


if __name__ == "__main__":
    raise SystemExit(main())
