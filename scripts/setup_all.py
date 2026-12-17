"""One-step setup: download every public data file and build everything the benchmarks and website use.

  py scripts/setup_all.py            # core + extras + variant and disease data (~400 MB download, ~1 GB on disk)
  py scripts/setup_all.py --core     # only what the benchmarks need (~140 MB)

Each step is an ordinary script in scripts/, run in order; a step that fails stops the setup, and
running it again redoes only what's missing for the download steps. Then run the tests.
"""
import os
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CORE = [["download_data.py", "--extras"], ["build_knowledge.py"]]
FULL = [["download_variant_data.py"], ["download_disease_info.py"],
        ["build_variant_db.py"], ["build_disease_info.py"]]


def main():
    steps = CORE + ([] if "--core" in sys.argv else FULL)
    for i, step in enumerate(steps, 1):
        print(f"\n=== [{i}/{len(steps)}] {' '.join(step)}", flush=True)
        if subprocess.call([sys.executable, os.path.join(ROOT, "scripts", step[0]), *step[1:]], cwd=ROOT):
            sys.exit(f"step failed: {' '.join(step)}. Fix the problem above and run setup_all.py again.")
    print("\nSetup done. Check it with: py tests/test_twentygenes.py   Start the website with: py web/server.py")


if __name__ == "__main__":
    main()
