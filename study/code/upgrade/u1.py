# u1.py: PLAN_UPGRADE U1. DuckDB counts the selective queries by computing every alloy of a library of 14 metals (grid N); the search and its baselines run on the same machine.
# usage: python3 u1.py            all runs        python3 u1.py duck N FORM NAME     one DuckDB run, prints one JSON line
import os, sys, json, time, itertools, subprocess, resource, math
from fractions import Fraction as Fr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import runlib
import numpy as np, questions
from eltab import tab, miedemaH, idx
OUT = os.path.join(runlib.OUT_DIR, 'u1.jsonl'); M = 5; R = 8.314462618
NAMES = [k for k in questions.DESIGN]   # the five selective queries without a ranking
def tables(con, N):
    import pandas as pd
    pool = questions.pool(14); I = idx(pool); v = tab('Column'); vec = np.where(v > 12, v - 10, v); vec[56] = 3
    col = dict(r=np.rint(tab('MiracleRadius')[I]).astype(int), t=np.rint(tab('MeltingT')[I] * 100).astype(int), v=np.rint(vec[I]).astype(int), c=np.rint(tab('Electronegativity')[I] * 100).astype(int),
               a=np.rint(tab('AtomicWeight')[I] * 1e8).astype(np.int64), w=np.rint(tab('MolarVolume')[I] * 1e8).astype(np.int64), z=np.rint(tab('HHIp')[I]).astype(int))
    H = np.rint(miedemaH()[np.ix_(I, I)] * 10).astype(int)
    sets = list(itertools.combinations(range(len(pool)), M))
    S = {f'{k}{i+1}': np.array([col[k][s[i]] for s in sets], np.int64) for k in col for i in range(M)}
    for i, j in itertools.combinations(range(M), 2): S[f'h{i+1}{j+1}'] = np.array([H[s[i], s[j]] for s in sets], np.int64)
    A = np.array([(a, b, c, d, N - a - b - c - d) for a in range(1, N) for b in range(1, N - a) for c in range(1, N - a - b) for d in range(1, N - a - b - c)], np.int64)
    p = A / N; T = {f'n{i+1}': A[:, i] for i in range(M)}; T['se'] = -(p * np.log(p)).sum(1)
    for name, d in (('sets', pd.DataFrame(S)), ('amounts', pd.DataFrame(T))):
        con.register('df', d); con.execute(f'create table {name} as select * from df'); con.unregister('df')
    return len(sets) * len(A)
def S_(k): return '(' + '+'.join(f'n{i}*{k}{i}' for i in range(1, M + 1)) + ')'
def V_(k, N): return f"({N}*(" + '+'.join(f'n{i}*{k}{i}*{k}{i}' for i in range(1, M + 1)) + f") - {S_(k)}*{S_(k)})"
Q_ = '(' + '+'.join(f'h{i}{j}*n{i}*n{j}' for i, j in itertools.combinations(range(1, M + 1), 2)) + ')'
def split(x):
    t = x.strip(); op = ''.join(ch for ch in t[:2] if ch in '<>='); return op, Fr(t[len(op):].strip())
def whole(expr, op, q): return f'{expr}*{q.denominator} {op} {q.numerator}'
def clause(c, N):
    k = c[0]
    if k == 'mean':
        key, s = {'vec': ('v', 1), 'tm': ('t', 100)}[c[1]]; return [whole(S_(key), op, q * s * N) for op, q in (split(x) for x in c[2:4] if x)]
    if k == 'density':
        out = []
        for x in c[1:3]:
            if x: op, q = split(x); out.append('(' + '+'.join(f'n{i}*({q.denominator}*a{i}-({q.numerator})*w{i})' for i in range(1, M + 1)) + f') {op} 0')
        return out
    if k == 'hhi':
        op, q = split(c[1]); return ['(' + '+'.join(f'n{i}*a{i}*({q.denominator}*z{i}-{q.numerator})' for i in range(1, M + 1)) + f') {op} 0']
    if k in ('delta', 'rstd'):
        key = 'r' if k == 'delta' else 'c'; return [whole(V_(key, N), op, (q / 100) ** 2).replace(f'{op} {((q / 100) ** 2).numerator}', f'{op} {((q / 100) ** 2).numerator}*{S_(key)}*{S_(key)}') for op, q in (split(x) for x in (c[1:3] if k == 'delta' else c[2:4]) if x)]
    if k == 'std':
        return [whole(V_('c', N), op, (q * 100 * N) ** 2) for op, q in (split(x) for x in c[2:4] if x)]
    if k == 'entropy':
        x = c[1]; op, q = split(x) if isinstance(x, str) else ('>=', Fr(repr(x))); return [f'se {op} {float(q)!r}']
    if k == 'hmix':
        return [f'4*{Q_}*{q.denominator} {op} {q.numerator * 10 * N * N}' for op, q in (split(x) for x in c[1:3] if x)]
    if k == 'omega':
        op, q = split(c[1]); return [f'{S_("t")}/100.0/{N} * {R} * se {op} {float(q)!r} * abs(4.0*{Q_}/(10.0*{N}*{N})*1000.0)']
    if k == 'lambda':
        op, q = split(c[1]); return [f'{R} * se * {S_("r")}*{S_("r")} {op} {float(q * 10000)!r} * {V_("r", N)}']
    if k == 'gamma':
        op, q = split(c[2]); m = f'({S_("r")}*1.0/{N})'; lo = 'least(r1,r2,r3,r4,r5)'; hi = 'greatest(r1,r2,r3,r4,r5)'
        g = lambda s: f'(1-sqrt((({s}+{m})*({s}+{m}) - {m}*{m}) / (({s}+{m})*({s}+{m}))))'
        return [f'{g(lo)} / {g(hi)} {op} {float(q)!r}']
    raise ValueError(k)
def sql(cons, N, form):
    cheap = [x for c in cons if c[0] in ('mean', 'density', 'hhi', 'entropy') for x in clause(c, N)]; dear = [x for c in cons if c[0] not in ('mean', 'density', 'hhi', 'entropy') for x in clause(c, N)]
    if form == 'flat' or not cheap: return 'select count(*) from sets, amounts where ' + ' and '.join(cheap + dear)
    return 'select count(*) from (select * from sets, amounts where ' + ' and '.join(cheap) + ') t where ' + ' and '.join(dear)
def duck(N, form, name):
    import duckdb
    con = duckdb.connect(); con.execute("set threads=2"); con.execute("set memory_limit='2GB'"); t = time.time(); lib = tables(con, N); build = time.time() - t
    q = sql(questions.DESIGN[name], N, form); load = os.getloadavg()[0]; c0 = time.process_time(); t = time.time(); n = con.execute(q).fetchone()[0]; wall = time.time() - t
    print(json.dumps(dict(method='duckdb', form=form, question=name, N=N, library=lib, count=n, wall=round(wall, 3), cpu=round(time.process_time() - c0, 3), build_s=round(build, 2), memory_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, load_before=load, version=duckdb.__version__, threads=2, finished=1, sql=q)))
def main():
    done = set()
    if os.path.exists(OUT):
        for l in open(OUT): j = json.loads(l); done.add((j['method'], j['question'], j['N'], j.get('form')))
    def add(j): open(OUT, 'a').write(json.dumps(j) + '\n'); print(j['method'], j.get('form') or '', j['question'], j['N'], j.get('count'), j.get('wall'), j.get('cpu'), flush=True)
    def D(N, form, name):
        if ('duckdb', name, N, form) in done: return
        try: r = subprocess.run([sys.executable, '-B', os.path.abspath(__file__), 'duck', str(N), form, name], capture_output=True, text=True, timeout=1000)
        except subprocess.TimeoutExpired: add(dict(method='duckdb', form=form, question=name, N=N, finished=0, limit_s=1000)); return
        if r.returncode: add(dict(method='duckdb', form=form, question=name, N=N, finished=0, text=r.stderr[-600:])); return
        add(json.loads(r.stdout.strip().split('\n')[-1]))
    q = os.path.join(runlib.OUT_DIR, 'u1.txt')
    def E(lib, N, name, methods):
        runlib.qfile(q, lib, questions.DESIGN[name])
        for m in methods:
            if (m, name, N, None) in done: continue
            j = runlib.run(q, m, limit=900); j.update(question=name, N=N); add(j)
    D(50, 'flat', 'running question'); D(50, 'nested', 'running question')
    rows = [json.loads(l) for l in open(OUT)]; best = min((r for r in rows if r['method'] == 'duckdb' and r['N'] == 50 and r['question'] == 'running question' and r.get('finished')), key=lambda r: r['wall'])['form']
    for name in NAMES:
        D(50, best, name); E('G50', 50, name, ('ours', 'corner', 'prefix', 'scan'))
    first = next(r for r in (json.loads(l) for l in open(OUT)) if r['method'] == 'duckdb' and r['N'] == 50 and r['form'] == best and r['question'] == 'running question')
    if first['wall'] * 20 < 900: D(100, best, 'running question'); E('G100', 100, 'running question', ('ours', 'corner', 'prefix', 'scan'))
if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'duck': duck(int(sys.argv[2]), sys.argv[3], sys.argv[4])
    else: main()
