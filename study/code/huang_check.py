"""huang_check.py: runs huang_recount.cpp in parts, adds them up and compares every count with the counts of the search (job MAT-47d, result of two_tables.py). Tables are read as text here. usage: huang_check.py PROGRAM OUT.json [threads] [parts]"""
import csv, json, math, os, subprocess, sys, time
from fractions import Fraction as F
from full_tables import SYM, tab, H
H15 = 'Fe Ni Mn Al Cr Cu Co Mo Ti Nb Ta W V Zr Hf'.split(); prog, out = sys.argv[1:3]; NT = sys.argv[3] if len(sys.argv) > 3 else '2'; PARTS = int(sys.argv[4]) if len(sys.argv) > 4 else 40; NB = 2001; B = 1000
R, T, G = tab('MiracleRadius'), tab('MeltingT'), tab('Column'); GL = {r[0]: F(r[1]) for r in csv.reader(l for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'guo_liu_2011_radii.csv')) if not l.startswith('#')) if r[0] != 'element'}
def whole(x): assert F(x).denominator == 1; return int(x)
rows = [[whole(10 * F(R[SYM.index(s)])), whole(1000 * GL[s]), whole(100 * F(T[SYM.index(s)])), (lambda g: g - 10 if g > 12 else g)(whole(F(G[SYM.index(s)])))] for s in H15]
open('huang.txt', 'w').write('\n'.join(' '.join(map(str, r)) for r in rows) + '\n' + '\n'.join(' '.join(str(0 if a == b else whole(10 * H[a, b])) for b in H15) for a in H15) + '\n')
st = json.load(open(out)) if os.path.exists(out) else dict(parts=PARTS, done=[], library=0, omega=0, close=0, sets=0, bins={})
t0 = time.time()
for p in range(PARTS):
    if p in st['done']: continue
    a = json.loads(subprocess.run([prog, 'huang.txt', NT, str(PARTS), str(p)], capture_output=True, text=True, check=True).stdout)
    for k in ('library', 'omega', 'close', 'sets'): st[k] += a[k]
    for i, n in a['bins']: st['bins'][str(i)] = st['bins'].get(str(i), 0) + n
    st['done'].append(p); json.dump(st, open(out + '.tmp', 'w')); os.replace(out + '.tmp', out)
    if p % 8 == 0: print('part', p, f"{st['library']:,}", round(time.time() - t0), 's', flush=True)
r1 = math.sqrt(1 + .066 ** 2) / .066; shift = lambda e: math.ceil(10 * e * r1 - 1e-9) # units of 0.1 pm, rounded up as in the search
b = {int(k): n for k, n in st['bins'].items()}
def count(tb, bcc, other, D): return sum(n for i, n in b.items() if i // (4 * NB) == tb and (not bcc or i // (2 * NB) % 2) and (not other or i // NB % 2) and i % NB - B >= D)
W = json.load(open(sys.argv[5] if len(sys.argv) > 5 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', '47_two_tables_of_radii', 'result.json'))); W = W.get('result', W); same = diff = 0; bad = []
for r in W['rows']:
    tb = 0 if r['in_use'].startswith('Miracle') else 1; bcc = 'VEC' in r['question']
    if 'eps' not in r: pr = [(r['accepted'], count(tb, bcc, 0, 0)), (r['accepted_then'], count(1 - tb, bcc, 0, 0)), (r['both'], count(tb, bcc, 1, 0))]
    else: D = shift(r['eps']); pr = [(r['every_table'], count(tb, bcc, 0, D)), (r['every_table_still_pass'], count(tb, bcc, 1, D)), (r['some_table'], count(tb, bcc, 0, -D)), (r['some_table_and_then'], count(tb, bcc, 1, -D))]
    for x, y in pr:
        if x == y: same += 1
        else: diff += 1; bad.append((r['in_use'], r['question'], r.get('eps'), x, y))
c = {k: int(v) for k, v in dict(library=st['library'], omega=st['omega'], close=st['close'], same=same, different=diff).items()}; print(c, bad[:5]); json.dump(dict(st, compared=c, bad=bad), open(out, 'w'))
