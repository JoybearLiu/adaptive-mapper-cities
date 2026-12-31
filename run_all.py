"""Rebuild the results from the paper inputs or check the archived calculations."""
import argparse
import os
from prepare_data import MANIFEST
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
MAIN = [
    ("reproduce.py",),
    ("summarize.py",),
    ("peer_reversals.py",),
    ("triangles.py",),
    ("layout.py",),
]
REFITS = [
    ("sensitivity/refit.py",),
    ("sensitivity/filtration.py",),
    ("sensitivity/permutation.py", "--n", "1999"),
    ("sensitivity/analyze.py",),
    ("sensitivity/transition_fits.py",),
    ("sensitivity/transitions.py",),
    ("sensitivity/peer_checks.py",),
    ("sensitivity/transition_permutations.py",),
    ("sensitivity/service_cases.py",),
    ("sensitivity/transition_robustness.py",),
    ("sensitivity/spatial.py",),
]
CHECKS = [("sensitivity/cuts.py",), ("sensitivity/verify.py",),
          ("sensitivity/verify_extensions.py",), ("sensitivity/verify_service.py",)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="Check the staged results without repeating clustering or permutations.")
    args = parser.parse_args()
    needed = list(MANIFEST["inputs"])
    if args.check:
        needed.extend(MANIFEST["results"])
    missing = [name for name in needed if not (ROOT / name).is_file()]
    if missing:
        option = " --with-results" if args.check else ""
        parser.error(f"Missing {len(missing)} files including {missing[0]}. "
                     f"Run python prepare_data.py PATH_TO_SUPPLEMENT{option} "
                     "or try python demo.py without paper data.")
    env = os.environ.copy()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "LOKY_MAX_CPU_COUNT"):
        env[key] = "1"
    # The analysis uses assertions to cross-check the reference results.
    env.pop("PYTHONOPTIMIZE", None)
    steps = [("check_inputs.py",)] + (CHECKS if args.check else MAIN + REFITS + CHECKS)
    for index, step in enumerate(steps, 1):
        print(f"[{index}/{len(steps)}] {' '.join(step)}", flush=True)
        subprocess.run([sys.executable, "-B", "-X", "utf8", *step], cwd=ROOT,
                       env=env, check=True)
    print("All checks passed.", flush=True)


if __name__ == "__main__":
    main()
