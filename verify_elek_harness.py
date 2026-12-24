#!/usr/bin/env python3
"""Checks the software: self test, sources equal to those of the experiments, stored counts of our experiments made again, tables and figures from the result files. A minute or two."""
import csv
import importlib
import json
import os
import pkgutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.abspath(__file__))
DONE = []


def check(name, good, more=""):
    DONE.append(bool(good))
    print(f"{'PASS' if good else 'FAIL'}  {name} {more}", flush=True)


def run(*cmd, cwd=ROOT):
    return subprocess.run([sys.executable, "-B", *cmd], cwd=cwd, capture_output=True, text=True, env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))


def text(*p):
    with open(os.path.join(ROOT, *p), encoding="utf-8") as f:
        return f.read()


def main():
    r = run("-m", "elek.selftest")
    check("self test", r.returncode == 0, r.stdout.strip().split("\n")[-1] + r.stderr[-400:])
    r = run("sync_metadata.py", "--check")
    check("name, author, version and addresses are the same in all files", r.returncode == 0, r.stdout.strip())
    import elek as package
    names = [m.name for m in pkgutil.walk_packages(package.__path__, "elek.") if not m.name.endswith("selftest")]
    check("every module of the package can be loaded", all(importlib.import_module(n) for n in names), f"{len(names)} modules")
    same = [f for f in ("main.cpp", "cj.hpp", "simd.hpp", "enumr.hpp", "rival.hpp") if text("elek", "engine", f) == text("study", "code", f)]
    check("C++ sources equal those of the experiments", len(same) == 5, ", ".join(same))
    n = far = 0
    for x in json.loads(text("study", "results", "recounts_engine10.json"))["rows"]:
        if x["library"] > 1.1e9 or x["question"] not in {**package.RULES, **package.DESIGN}:
            continue
        N = round(100 / x["step_percent"])
        parts = next((p for p in (3, 4, 5, 6) if _size(len(x["metals"]), p, N) == x["library"]), None)
        if parts:
            n += 1
            far += package.Screen(x["metals"], parts, N).where(x["question"]).count().count != x["recount"]
    check("counts that other programs of our experiments confirmed come out again", n > 0 and far == 0, f"{n - far} of {n}")
    with open(os.path.join(ROOT, "results_elek", "tables", "library_shares.csv"), encoding="utf-8") as f:
        shares = {x["rule"]: int(x["answers"]) for x in csv.DictReader(f)}
    lib = package.Screen(package.metals(14), 5, 50)
    asked = {"solid-solution window": (("hmix", ">=-22", "<=7"), ("delta", None, "<=8.5"), ("entropy", f">={11 / 8.314462618:.17g}", None)), "Omega and mismatch": ("omega rule",), "enthalpy window": ("enthalpy window",),
             "packing parameter": ("packing rule",), "entropy over mismatch": ("Lambda rule",)}
    now = {k: lib.where(*q).count().count for k, q in asked.items()}
    check("published rules on 14 metals counted again", now == shares, f"{len(now)} rules, {lib.where('omega rule').count().library:,} alloys")
    with tempfile.TemporaryDirectory() as d:
        r = run("study/analysis/make_tables.py", f"OUT={d}")
        made = sorted(f for f in os.listdir(d) if f.endswith(".csv"))
        same = [f for f in made if open(os.path.join(d, f), encoding="utf-8").read() == text("results_elek", "tables", f)]
        check("tables made again from the results of the runs", r.returncode == 0 and len(made) == len(same) >= 7, f"{len(same)} of {len(made)} files equal the stored ones" + (r.stdout[-400:] + r.stderr[-400:] if r.returncode else ""))
    with tempfile.TemporaryDirectory() as d:
        r = run("export_elek_tables.py", "--out", d)
        check("tables", r.returncode == 0 and os.path.getsize(os.path.join(d, "tables.md")) > 300, r.stdout.strip())
        check("tables equal the stored ones", open(os.path.join(d, "tables.md"), encoding="utf-8").read() == text("results_elek", "tables", "tables.md"))
        r = run("plot_elek_figures.py", "--out", d)
        check("figures", r.returncode == 0, f"{sum(f.endswith('.pdf') for f in os.listdir(d))} drawn" + (r.stdout[-600:] if r.returncode else ""))
    print(f"{sum(DONE)} of {len(DONE)} checks passed")
    return 0 if all(DONE) else 1


def _size(E, m, N):
    from math import comb
    return comb(E, m) * comb(N - 1, m - 1)


if __name__ == "__main__":
    sys.exit(main())
