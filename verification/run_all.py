"""Run every numerical check and save the output to verification/results/.

    python3 verification/run_all.py           # full run (a few minutes)
    python3 verification/run_all.py --quick   # CI run (under a minute)

Needs Python >= 3.10 and numpy.  Exit status is non-zero if any check fails.
"""
from __future__ import annotations

import argparse
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
SCRIPTS = ["check_identities.py", "check_euler.py", "check_prime_sum.py", "check_moments.py",
           "check_typical.py"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    outdir = HERE / "results"
    outdir.mkdir(exist_ok=True)
    status = 0
    for script in SCRIPTS:
        cmd = [sys.executable, str(HERE / script)] + (["--quick"] if args.quick else [])
        print(f"== {script}", flush=True)
        proc = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
        print(proc.stdout, end="")
        if proc.stderr:
            print(proc.stderr, end="", file=sys.stderr)
        if not args.quick:
            (outdir / (script.replace(".py", ".txt"))).write_text(proc.stdout)
        status |= proc.returncode
    print("ALL CHECKS PASSED" if status == 0 else "SOME CHECKS FAILED")
    sys.exit(status)


if __name__ == "__main__":
    main()
