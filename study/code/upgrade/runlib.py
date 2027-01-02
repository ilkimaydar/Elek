# runlib.py: one query, one method, one run. Records wall and processor seconds, peak memory and the load of the machine. Used by the later runs u1.py to u3b.py (plan ../../plans/PLAN_U.md).
# The engine of these runs is built at the first use: first_session/cj.hpp (its prefix search does not test the entropy of parts of alloys), timed/main.cpp and the headers of code/.
# Environment: OUT folder for results and the build (default study/out/upgrade; the stored results in study/results are not touched), CJ a program built before, MAT_TABLES the element tables.
import os, sys, json, time, shutil, subprocess, threading
HERE = os.path.dirname(os.path.abspath(__file__)); CODE = os.path.dirname(HERE); STUDY = os.path.dirname(CODE); ROOT = os.path.dirname(STUDY)
sys.dont_write_bytecode = True; sys.path.insert(0, CODE); os.environ.setdefault('MAT_TABLES', os.path.join(ROOT, 'elek', 'tables'))
OUT_DIR = os.path.abspath(os.environ.get('OUT', os.path.join(STUDY, 'out', 'upgrade'))); os.makedirs(OUT_DIR, exist_ok=True)
CJ = os.environ.get('CJ', os.path.join(OUT_DIR, 'build', 'cj'))
def build():
    if os.path.exists(CJ): return
    b = os.path.dirname(CJ); os.makedirs(b, exist_ok=True)
    for f in ('first_session/cj.hpp', 'timed/main.cpp', 'simd.hpp', 'enumr.hpp', 'rival.hpp'): shutil.copy(os.path.join(CODE, f), b)
    subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', '-fopenmp', '-ffp-contract=off', '-w', '-o', CJ, 'main.cpp'], cwd=b, check=True)
build()
import mkquery, questions
ENV = {'ours': ({}, ['ours', 0, 0]), 'ours plain intervals': ({}, ['ours', 0, 0, 1]), 'boxes only': ({'CJ_SETPTS': '0'}, ['sets', 0, 0]),
       'corner': ({'CJ_SETPTS': '1e12'}, ['sets', 0, 0]), 'prefix': ({}, ['kprefix', 0, 0]), 'scan': ({}, ['kscan', 0, 0])}
def qfile(path, lib, cons, topk=None, span=(1, None), names=None, tables=None):
    E, m, N = questions.LIBS[lib]
    mkquery.build(path, names or questions.pool(E), m, N, cons, nmin=span[0], nmax=span[1], topk=topk, order='vec', strict=True, tables=tables)
def run(q, method, threads=2, limit=900):
    env, a = ENV[method]
    cmd = [CJ, a[0], q, str(threads)] + [str(x) for x in a[1:]]
    load = os.getloadavg()[0]; t = time.time(); cut = []
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env={**os.environ, **env})
    k = threading.Timer(limit, lambda: (cut.append(1), p.kill())); k.start()
    out = p.stdout.read(); err = p.stderr.read(); _, st, ru = os.wait4(p.pid, 0); k.cancel(); p.returncode = os.waitstatus_to_exitcode(st)
    r = dict(method=method, threads=threads, process_wall=round(time.time() - t, 4), process_cpu=round(ru.ru_utime + ru.ru_stime, 4), memory_kb=ru.ru_maxrss, load_before=load, utc=time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()))
    if cut: return dict(r, finished=0, limit_s=limit)
    if p.returncode: return dict(r, finished=0, error=p.returncode, text=err.decode()[:300])
    j = json.loads(out); r.update(finished=1, count=j.get('count'), hash=j.get('hash'), wall=j.get('wall'), cpu=j.get('cpu'), library=j.get('library'), candidates=j.get('candidates_evaluated'), top=j.get('top'))
    return r
