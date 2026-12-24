"""The recounts of the manuscript in one go. mat3_recount.cpp and mat5_masses.cpp visit every alloy in physical units, full_recount.cpp leaves alloys out only where one weighted sum rules them out; they share no code with the search. The search then answers the same query.
usage, in this folder: MAT_TABLES=folder with the element tables (../code/run_job.py unpacks them) python3 run_recounts.py [path of the compiled search, default ../code/cj]      needs g++, about a minute on two processors
FULL=1 adds the main library of 2,476,989,523,008 alloys (about a quarter of an hour on eight processors)"""
import json, os, re, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.join(HERE, "..", "code"); sys.path.insert(0, CODE); CJ = os.path.abspath(sys.argv[1] if len(sys.argv) > 1 else os.path.join(CODE, "cj")); W = tempfile.mkdtemp(); NT = len(os.sched_getaffinity(0))
from mkquery import build
from questions import OMEGA, RUNNING, pool
for f, lib in (("mat3_recount", ["-lquadmath"]), ("mat5_masses", []), ("full_recount", [])): subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-w", "-o", f"{W}/{f}", f"{HERE}/{f}.cpp", *lib], check=True)
TEN = "Mg Ca Sc Cu Ge Y Zr Rh Ag Cd".split(); bad = 0
for metals, N, name, cons, want in ((TEN, 100, "Omega and size", OMEGA, 24253352), (TEN[:7], 100, "Omega and size", OMEGA, 2034675), (TEN[:8], 200, "Omega and size", OMEGA, 67247406), ("Ti V Zr Nb Mo Hf Al Cr".split(), 100, "six limits of the designer", RUNNING, 23600434)):
    six = cons is RUNNING; t = subprocess.run([sys.executable, "-B", f"{HERE}/mat{5 if six else 3}_tables.py", ",".join(metals)], capture_output=True, text=True, check=True).stdout; open(f"{W}/t.txt", "w").write(t)
    o = subprocess.run([f"{W}/mat5_masses", f"{W}/t.txt", str(N)] if six else [f"{W}/mat3_recount", f"{W}/t.txt", str(N), "1", str(NT), "0"], capture_output=True, text=True, check=True).stdout
    own = int(re.search(r"with the masses of the table (\d+)" if six else r"answers (\d+)", o).group(1)); lib = int(re.search(r"library (\d+)", o).group(1))
    build(f"{W}/q.txt", metals, 5, N, cons, order="vec", strict=True); j = json.loads(subprocess.run([CJ, "ours", f"{W}/q.txt", str(NT), "0", "0"], capture_output=True, text=True, check=True).stdout)
    ok = own == want == int(j["count"]) and lib == int(j["library"]); bad += not ok; print("PASS" if ok else "FAIL", f"{len(metals)} metals, steps of {100 / N:g} percent, {name}: {lib:,} alloys, recount {own:,}, search {int(j['count']):,}", flush=True)
for metals, want in ((pool(14), 2983586), (pool(40), 2740276679)) if os.environ.get("FULL") else ((pool(14), 2983586),):
    open(f"{W}/t.txt", "w").write(subprocess.run([sys.executable, "-B", f"{HERE}/full_tables.py", ",".join(metals)], capture_output=True, text=True, check=True).stdout)
    o = json.loads(subprocess.run([f"{W}/full_recount", f"{W}/t.txt", "100", str(NT), "1", "0", "1e9"], capture_output=True, text=True, check=True).stdout); build(f"{W}/q.txt", metals, 5, 100, RUNNING, order="vec", strict=True)
    j = json.loads(subprocess.run([CJ, "ours", f"{W}/q.txt", str(NT), "0", "0"], capture_output=True, text=True, check=True).stdout); ok = o["answers"] == want == int(j["count"]) and o["library"] == int(j["library"]); bad += not ok
    print("PASS" if ok else "FAIL", f"{len(metals)} metals, steps of 1 percent, six limits of the designer: {o['library']:,} alloys, recount {o['answers']:,}, search {int(j['count']):,}", flush=True)
print("all equal" if not bad else f"{bad} different"); sys.exit(bad)
