#!/usr/bin/env python3
"""Checks the software: self test, sources equal to those of the experiments, stored counts of our experiments made again, tables and figures from the result files. A minute or two."""
import csv
import importlib
import json
import os
import pkgutil
import shutil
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
    r = run("-m", "pytest", "-q", "-p", "no:cacheprovider", "tests")
    check("counts and lists against a plain loop, for libraries and limits that hypothesis draws", r.returncode == 0, r.stdout.strip().split("\n")[-1] + (r.stdout[-800:] if r.returncode else ""))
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
    with tempfile.TemporaryDirectory() as d:                              # the prefix search with a test on the entropy (run F1), on a small library: three methods, one count
        r = run("study/code/prefix_entropy.py", os.path.join(d, "patched"), "quick")
        rows = json.loads(text(d, "patched", "result.json"))["rows"] if r.returncode == 0 else []
        check("first trial of the test on the entropy: made with the patch from the engine of the first runs, same counts", len(rows) == 6 and all(len({v["count"] for k, v in x.items() if k != "question"}) == 1 for x in rows), f"{len(rows)} queries" + (r.stderr[-600:] if r.returncode else ""))
    with tempfile.TemporaryDirectory() as d:                              # the test on the entropy as it is in the engine now: every method with and without it against a plain listing
        for f in ("main.cpp", "cj.hpp", "simd.hpp", "enumr.hpp", "rival.hpp"):
            shutil.copy(os.path.join(ROOT, "study", "code", f), d)
        subprocess.run("g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w -o cj main.cpp".split(), cwd=d, check=True)
        r = subprocess.run([sys.executable, "-B", "test_entropy.py", "7", "40"], cwd=os.path.join(ROOT, "study", "code"), capture_output=True, text=True, env=dict(os.environ, CJ=os.path.join(d, "cj"), MAT_TABLES=os.path.join(ROOT, "elek", "tables")))
        check("prefix search, corner test, boxes and scan with and without the test on the entropy, against a plain listing", r.returncode == 0 and " bad 0 " in r.stdout, (r.stdout.strip().split("\n") or [""])[-1][:120] + r.stderr[-400:])
        for f in ("mkquery.py", "questions.py", "eltab.py", "test_proved.py"):      # Screen(..., proved=True): bounds again with 33 digits, limits planted on an alloy, and an error in a bound that the test has to find
            shutil.copy(os.path.join(ROOT, "study", "code", f), d)
        flags = "-O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w".split()
        built = [subprocess.Popen(["g++", *flags, *more, "-o", name, "main.cpp", *last], cwd=d) for name, more, last in (("cj_err", ["-std=gnu++17", "-DCJ_ERR"], ["-lquadmath"]), ("cj_audit", ["-DCJ_AUDIT"], []), ("cj_mutant", ["-DCJ_MUTANT"], []))]
        x = {}
        if not any([p.wait() for p in built]):
            r = subprocess.run([sys.executable, "-B", "test_proved.py", "2", "12"], cwd=d, capture_output=True, text=True, env=dict(os.environ, MAT_TABLES=os.path.join(ROOT, "elek", "tables")))
            x = json.loads(r.stdout) if r.returncode == 0 else {}
        check("margins against rounding that a proof covers, with limits planted on alloys", bool(x) and x["border"]["counts"] >= 30 and x["border"]["wrong_counts"] == x["border"]["wrong_boxes"] == 0 and x["digits"]["largest_difference_of_the_pair_sum"] == 0
              and max(x["digits"]["largest_error_over_margin_omega"], x["digits"]["largest_error_over_margin_entropy_over_mismatch"]) < 0.1 and x["mutant"]["found"] >= 1,
              f"{x['border']['counts']} counts, {x['border']['boxes']:,} boxes, planted error found {x['mutant']['found']} times" if x else r.stderr[-400:])
    with tempfile.TemporaryDirectory() as d:                              # the final files: cells that a later session measured again replace the older ones
        r = run("study/analysis/merge_runs.py", f"OUT={d}")
        names = sorted(f for f in os.listdir(d) if f.startswith("final_") and f.endswith((".csv", ".json")))
        same = [f for f in names if _same_file(os.path.join(d, f), os.path.join(ROOT, "study", "results", f))]
        check("final files made again from the raw results of all sessions", r.returncode == 0 and len(names) == len(same) >= 14, f"{len(same)} of {len(names)} files equal the stored ones" + ("" if len(same) == len(names) else " " + str([f for f in names if f not in same])) + (r.stderr[-600:] if r.returncode else ""))
    with tempfile.TemporaryDirectory() as d:
        r = run("study/analysis/make_tables.py", f"OUT={d}")
        r = run("study/analysis/proved_results.py", f"OUT={d}") if r.returncode == 0 else r
        r = run("study/analysis/make_tables_2.py", f"OUT={d}") if r.returncode == 0 else r
        r = run("study/analysis/later_numbers.py", f"OUT={d}") if r.returncode == 0 else r
        r = run("study/analysis/radii_tables.py", f"OUT={d}") if r.returncode == 0 else r
        made = sorted(f for f in os.listdir(d) if f.endswith((".csv", ".json")))
        same = [f for f in made if (_near(json.loads(text(d, f)), json.loads(text("results_elek", "tables", f))) if f.endswith(".json") else text(d, f) == text("results_elek", "tables", f))]
        check("tables and numbers made again from the results of the runs", r.returncode == 0 and len(made) == len(same) >= 16, f"{len(same)} of {len(made)} files equal the stored ones" + (r.stdout[-400:] + r.stderr[-400:] if r.returncode else ""))
    with tempfile.TemporaryDirectory() as d:                              # the later runs U1 to U3: tables and numbers from their stored raw results
        r = run("study/analysis/upgrade_tables.py", f"OUT={d}")
        r = run("study/analysis/upgrade_numbers.py", f"OUT={d}") if r.returncode == 0 else r
        made = sorted(f for f in os.listdir(d) if f.endswith((".csv", ".json")))
        same = [f for f in made if (_near(json.loads(text(d, f)), json.loads(text("results_elek", "tables", f))) if f.endswith(".json") else _near(_cells(os.path.join(d, f)), _cells(os.path.join(ROOT, "results_elek", "tables", f))))]
        check("tables and numbers of the later runs made again", r.returncode == 0 and len(made) == len(same) >= 7, f"{len(same)} of {len(made)} files equal the stored ones" + (r.stdout[-400:] + r.stderr[-400:] if r.returncode else ""))
    with tempfile.TemporaryDirectory() as d:
        r = run("export_elek_tables.py", "--out", d)
        check("tables", r.returncode == 0 and os.path.getsize(os.path.join(d, "tables.md")) > 300, r.stdout.strip())
        check("tables equal the stored ones", open(os.path.join(d, "tables.md"), encoding="utf-8").read() == text("results_elek", "tables", "tables.md"))
        r = run("plot_elek_figures.py", "--out", d)
        check("figures", r.returncode == 0, f"{sum(f.endswith('.pdf') for f in os.listdir(d))} drawn" + (r.stdout[-600:] if r.returncode else ""))
    print(f"{sum(DONE)} of {len(DONE)} checks passed")
    return 0 if all(DONE) else 1


def _cells(path):
    """a CSV file as rows of cells, with numbers as numbers"""
    def value(s):
        try:
            return float(s)
        except ValueError:
            return s
    with open(path, encoding="utf-8", newline="") as f:
        return [[value(s) for s in row] for row in csv.reader(f)]


def _same_file(a, b):
    with open(a, encoding="utf-8") as x, open(b, encoding="utf-8") as y:
        return _near(_sorted(json.load(x)), _sorted(json.load(y))) if a.endswith(".json") else x.read() == y.read()


def _sorted(x):
    """the order of the names in a dictionary says nothing"""
    return {k: _sorted(x[k]) for k in sorted(x)} if isinstance(x, dict) else [_sorted(v) for v in x] if isinstance(x, list) else x


def _near(a, b):
    """the same content; numbers may differ in the last digits, because sum() of Python 3.12 and later rounds in another way"""
    if isinstance(a, dict):
        return isinstance(b, dict) and list(a) == list(b) and all(_near(a[k], b[k]) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(map(_near, a, b))
    if isinstance(a, float) or isinstance(b, float):
        return abs(a - b) <= 1e-9 * max(1, abs(a))
    return a == b


def _size(E, m, N):
    from math import comb
    return comb(E, m) * comb(N - 1, m - 1)


if __name__ == "__main__":
    sys.exit(main())
