"""Times configs/parallel_scaling.nml with different numbers of threads and compares the fields with the first run.

    python3 scripts/scaling.py           1, 2 and 4 threads
    python3 scripts/scaling.py 1 8       other numbers of threads
"""
import os
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parents[1]
command = [root / "build/convection_solver", root / "configs/parallel_scaling.nml"]
print("threads  seconds  speed-up  largest relative difference")
for threads in sys.argv[1:] or ["1", "2", "4"]:
    seconds = []
    for _ in range(2):  # keep the faster of two runs
        start = time.perf_counter()
        subprocess.run(command, env=os.environ | {"OMP_NUM_THREADS": threads}, stdout=subprocess.DEVNULL, check=True)
        seconds.append(time.perf_counter() - start)
    fields = [np.loadtxt(name) for name in ("Tfinal.dat", "Wfinal.dat", "S.dat")]
    if threads == (sys.argv[1:] or ["1"])[0]:
        first, first_seconds = fields, min(seconds)
    difference = max(np.abs(f - f1).max() / np.abs(f1).max() for f, f1 in zip(fields, first))
    print(f"{threads:>7}  {min(seconds):7.2f}  {first_seconds / min(seconds):8.2f}  {difference:.1e}")
