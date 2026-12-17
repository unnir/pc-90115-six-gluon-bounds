#!/usr/bin/env python3
"""Check both arithmetic certificates and audit the formulas and the tangent data."""

import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
PYTHON = (sys.executable, "-IBS")
CXX = os.environ.get("CXX", "c++")


def run(*cmd, **kwargs):
    return subprocess.run(cmd, check=True, cwd=ROOT, **kwargs)


def build(source, folder):
    binary = folder / Path(source).stem
    run(CXX, "-std=c++17", "-O3", "-Wall", "-Wextra", "-pedantic", source, "-o", binary)
    return binary


def verify():
    with tempfile.TemporaryDirectory(prefix="pc90115-") as folder:
        scratch = Path(folder).resolve()

        print("1. Multiplication and division certificate", flush=True)
        run(*PYTHON, "submission/directions.py")

        print("\n2. Addition and subtraction certificate", flush=True)
        run(build("submission/additions.cpp", scratch))

        print("\n3. Physical line and cubic audit", flush=True)
        run(*PYTHON, "audit/lines.py")

        print("\n4. Supplementary integer and rational oracle checks", flush=True)
        run(*PYTHON, "audit/six_space.py")
        run(*PYTHON, "audit/oracle.py")

        print("\n5. Logarithmic differential audit", flush=True)
        tangent_data = run(build("audit/tangents.cpp", scratch), stdout=subprocess.PIPE)
        run(*PYTHON, "audit/tangents.py", input=tangent_data.stdout)

    print("\nPASS  PC-90115 lower-bound certificates and audits.")
    print("Each tier: mul_div >= 10, add_sub >= 6, total >= 16.")
    print("Disjoint sum: mul_div >= 20, add_sub >= 12, total >= 32.")


if __name__ == "__main__":
    verify()
