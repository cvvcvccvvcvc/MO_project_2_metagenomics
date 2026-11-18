"""Rebuild stages in dependency order, stopping at incomplete review decisions."""

import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--through', type=int, choices=(1, 2, 3), default=3,
                        help='Last stage to run; default: all three.')
    args = parser.parse_args()
    scripts = ('01_candidates.py', '02_verified_mags.py', '03_cohort_selection.py')
    for script in scripts[:args.through]:
        result = subprocess.run([sys.executable, str(Path(__file__).with_name(script))])
        if result.returncode:
            raise SystemExit(result.returncode)


if __name__ == '__main__':
    main()
