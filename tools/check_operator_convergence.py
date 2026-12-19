#!/usr/bin/env python3
"""Check the convergence rates written by operator_verify (used by CI).

usage: python3 tools/check_operator_convergence.py output/verification/data/convergence.csv

- 2nd-order operators on uniform grids: observed rate between the two finest grids >= 1.9
- Laplacian on a stretched mesh: 1st order, rate in [0.9, 1.3] (documented limitation)
- algebraic identities (discrete adjointness, symmetry, ...): error < 1e-9
Exit code 1 if any check fails.
"""
import csv
import math
import sys
from collections import defaultdict

SECOND_ORDER = {"Laplace_uniform", "Gradient_dpx", "Gradient_dpy", "Divergence", "Diffusion_U", "Diffusion_V"}
FIRST_ORDER = {"Laplace_stretched"}
IDENTITY = {"DGL_identity", "Diffusion_linear_BC", "Adjoint_GD", "SPD_symmetry"}


def main(path):
    data = defaultdict(list)
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            data[row["suite"]].append((int(row["N"]), float(row["error_linf"])))
    ok = True
    for suite, pts in data.items():
        (n1, e1), (n2, e2) = pts[-2], pts[-1]
        if suite in SECOND_ORDER or suite in FIRST_ORDER:
            rate = math.log(e1 / e2) / math.log(n2 / n1)
            lo, hi = (1.9, 2.2) if suite in SECOND_ORDER else (0.9, 1.3)
            good = lo <= rate <= hi
            print(f"{'OK  ' if good else 'FAIL'} {suite:22s} rate {rate:.2f} (expected {lo}-{hi})")
        elif suite in IDENTITY:
            worst = max(e for _, e in pts)
            good = worst < 1e-9
            print(f"{'OK  ' if good else 'FAIL'} {suite:22s} max error {worst:.1e} (expected < 1e-9)")
        else:
            print(f"SKIP {suite} (no criterion)")
            continue
        ok &= good
    unknown = (SECOND_ORDER | FIRST_ORDER | IDENTITY) - set(data)
    if unknown:
        print("FAIL missing suites:", ", ".join(sorted(unknown)))
        ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
