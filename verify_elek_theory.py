#!/usr/bin/env python3
"""Checks the statements of our experiments by numbers with the tests of the experiments (study/code/test_*.py). About a minute after the search is built.

1 every method gives the same set of alloys as a complete listing, for random limits of all kinds
2 the closed form for uncertain tables is right: the worst and the best table reach it, random tables never go beyond it, and the search counts accordingly
3 limits with every published digit are decided like whole numbers of any size
4 limits with a logarithm are decided like 50 digits, for alloys that lie next to the limit
5 the bounds on trees that are taken from published ideas lose no alloy"""
import os
import re
import subprocess
import sys
import tempfile

import elek

ROOT = os.path.dirname(os.path.abspath(__file__))
JOBS = [("1 all methods against a complete listing", "test_agree.py", "2", "40"), ("2 answers for every table and for some table", "test_tables.py", "7", "8"), ("3 limits with every digit", "test_wide.py", "7", "25"),
        ("4 limits with a logarithm", "test_logs.py", "7", "20"), ("5 metric tree against a complete listing", "test_rival.py", "7", "25")]


def main():
    bad = 0
    code = os.path.join(ROOT, "study", "code")
    env = dict(os.environ, MAT_SRC=code, MAT_TABLES=os.path.join(os.path.dirname(elek.__file__), "tables"), CJ=elek.engine(), PYTHONDONTWRITEBYTECODE="1")
    with tempfile.TemporaryDirectory() as d:
        for name, *cmd in JOBS:
            r = subprocess.run([sys.executable, "-B", os.path.join(code, cmd[0]), *cmd[1:]], cwd=d, env=env, capture_output=True, text=True)
            line = r.stdout.strip().split("\n")[-1]
            m = re.search(r"'?bad'?:? (\d+)", line)
            good = r.returncode == 0 and m and int(m.group(1)) == 0
            bad += not good
            print(f"{'PASS' if good else 'FAIL'}  {name}: {line[:260]}" + ("" if good else r.stderr[-800:]), flush=True)
    print(f"{len(JOBS) - bad} of {len(JOBS)} statements hold")
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
