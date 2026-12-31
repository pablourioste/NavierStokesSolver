import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))


def pytest_addoption(parser):
    parser.addoption("--exact", action="store_true",
                     help="regression: demand 1e-10, for the compiler and machine that made the baseline")
