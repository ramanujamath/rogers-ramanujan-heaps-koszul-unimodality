"""Run every verification script (about 10 seconds)."""

import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCRIPTS = ["check_heaps.py", "check_expansions.py", "check_support.py", "check_algebra.py",
           "check_differences.py", "check_graph_schur.py"]

if __name__ == "__main__":
    failed = []
    for name in SCRIPTS:
        print(f"== {name}", flush=True)
        start = time.time()
        res = subprocess.run([sys.executable, str(HERE / name)], cwd=HERE)
        print(f"   ({time.time() - start:.1f} s)\n", flush=True)
        if res.returncode:
            failed.append(name)
    if failed:
        print("FAILED:", ", ".join(failed))
        sys.exit(1)
    print("All checks passed.")
