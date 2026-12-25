"""prefix_entropy.py: does the prefix search lose time because it checks a limit on the entropy on complete alloys only? Written 2026-12-24 before the run.
Change of the rival: entropy_test.patch beside this file, two additions to cj.hpp: a pair of amounts is also given up when even the largest entropy of the rest (table restE, which our corner test uses) misses the limit. Switched on by CJ_ENTPREFIX.
Rule fixed before the run: program of this folder with this patch, one thread, small library (14 metals, steps of one percent); the five queries of our list there that hold a limit on the entropy, then the drawn query with the largest speedup (number 10);
methods in turn: our search, prefix search as in all other runs, prefix search with the added test; one run of each; no new run is started after 60 processor seconds in all; counts must agree. The machine is shared and is not the one of the other runs, so only ratios of processor seconds are used.
Usage: python3 -B prefix_entropy.py FOLDER [quick]      FOLDER: a new folder; the program with the patch is made there (g++, patch), and the result is written to FOLDER/result.json.
quick: steps of two percent, a second of processor time. The stored result of the run is ../results/F1_entropy_test. The lines that make the program were added for this repository."""
import shutil
import os, sys, json, subprocess, hashlib, time
B = os.path.abspath(sys.argv[1]); HERE = os.path.dirname(os.path.abspath(__file__)); OUT = B + '/result.json'; os.environ.setdefault('MAT_TABLES', os.path.join(HERE, '..', '..', 'elek', 'tables')); LIB = 'G50' if 'quick' in sys.argv else 'G100'; sys.path.insert(0, B); sys.dont_write_bytecode = True
if not os.path.exists(B + '/cj'):
    os.makedirs(B, exist_ok=True); [shutil.copy(os.path.join(HERE, f), B) for f in ('timed/main.cpp', 'first_session/cj.hpp', 'simd.hpp', 'enumr.hpp', 'rival.hpp', 'mkquery.py', 'eltab.py', 'questions.py')]
    subprocess.run(['patch', '-s', '-p0', '-i', os.path.join(HERE, 'entropy_test.patch')], cwd=B, check=True); subprocess.run('g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -o cj main.cpp'.split(), cwd=B, check=True)
from mkquery import *; from questions import *
sha = lambda p: hashlib.sha256(open(p, 'rb').read()).hexdigest(); now = lambda: time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()); E, m, N = LIBS[LIB]; F = B + '/q.txt'; rows = []; t0 = now(); used = 0.
D = drawn(450180062, 28); Q = [(q, ALL[q]) for q in ('high entropy', 'light fcc', 'light bcc', 'narrow refractory', 'glass region')] + [('drawn 10', D[9])]
print(D[9], flush=True)
for q, c in Q:
    build(F, pool(E), m, N, c, nmin=1, nmax=None, topk=None, order='vec', strict=True); R = {}
    for w, mode, env in (('ours', 'ours', {}), ('prefix', 'kprefix', {}), ('prefix_with_entropy_test', 'kprefix', {'CJ_ENTPREFIX': '1'})):
        if used > 60: R[w] = None; continue
        r = subprocess.run(['nice', '-n', '10', B + '/cj', mode, F, '1', '0', '0'], capture_output=True, text=True, env={**os.environ, **env}, check=True); j = json.loads(r.stdout); R[w] = {k: j[k] for k in ('cpu', 'wall', 'count', 'candidates_evaluated', 'library')}; used += j['cpu']
    got = {v['count'] for v in R.values() if v}; assert len(got) == 1, (q, got); rows.append(dict(question=q, **R)); print(now(), q, int(got.pop()), {w: (round(v['cpu'], 3), round(v['candidates_evaluated'] / v['library'], 4)) if v else None for w, v in R.items()}, 'used', round(used, 1), flush=True)
json.dump(dict(job='F1, local', started_utc=t0, finished_utc=now(), cpu=[l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1], threads=1, library=LIB, processor_seconds=used, engine_sha256=sha(B + '/cj.hpp'), engine_before_the_patch=sha(HERE + '/first_session/cj.hpp'), rows=rows), open(OUT, 'w'), indent=1)
