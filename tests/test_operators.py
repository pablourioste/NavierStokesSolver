"""Convergence rates of the discrete operators (needs build/operator_verify)."""
import csv
import math
import subprocess
from collections import defaultdict
from pathlib import Path

import pytest

EXE = Path(__file__).resolve().parents[1] / "build" / "operator_verify"
SECOND = ("Laplace_uniform", "Gradient_dpx", "Gradient_dpy", "Divergence", "Diffusion_U", "Diffusion_V")
EXACT = ("Adjoint_GD", "DGL_identity", "Diffusion_linear_BC", "SPD_symmetry")


@pytest.mark.skipif(not EXE.exists(), reason="build operator_verify first")
def test_operator_convergence(tmp_path):
    subprocess.run([EXE], cwd=tmp_path, check=True, capture_output=True, timeout=60)
    errors = defaultdict(list)
    with open(tmp_path / "output/verification/data/convergence.csv") as f:
        for row in csv.DictReader(f):
            errors[row["suite"]].append(float(row["error_linf"]))
    for s in SECOND:
        assert math.log2(errors[s][-2] / errors[s][-1]) > 1.8, s
    for s in EXACT:
        assert max(errors[s]) < 1e-10, s
    assert math.log2(errors["Laplace_stretched"][-2] / errors["Laplace_stretched"][-1]) > 0.8
