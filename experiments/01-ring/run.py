"""Recompute all CSV tables in this folder."""
from pathlib import Path
import subprocess,sys
for name in ('experiment.py','follow.py','threshold.py','robustness.py','replay.py','verify.py'):
    subprocess.run([sys.executable,name],cwd=Path(__file__).resolve().parent,check=True)
