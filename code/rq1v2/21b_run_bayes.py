"""Windows-safe launcher for 21_round3_bayes.py (PyMC multiprocessing needs a main guard)."""
import runpy
from pathlib import Path

if __name__ == "__main__":
    runpy.run_path(str(Path(__file__).with_name("21_round3_bayes.py")), run_name="__main__")
