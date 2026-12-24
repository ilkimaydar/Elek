"""Which alloys that people have made meet the designer's question? Reads the public MPEA collection (Borg et al. 2020) and the public element tables of matminer 0.10.1.
Exact limits with the signs of LIMITS_MAT.csv; ties are listed. Plain Python, no engine code. Usage: python3 -B known_case.py"""
import os, sys, re, math, csv, json, collections, hashlib
os.environ.setdefault('MAT_TABLES', os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "elek", "tables"))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "study", "code"))
import numpy as np
from mkquery import P, SYM, POOL40, miedemaH
H = miedemaH(); RG = 8.314462618
SRC = os.environ.get("MPEA_DATASET", "MPEA_dataset.csv")
def desc(c):
    I = {a: SYM.index(a) for a in c}
    m = lambda p: sum(x * P[p][0][I[a]] for a, x in c.items())
    r = m('r'); d = 100 * math.sqrt(sum(x * (1 - P['r'][0][I[a]] / r) ** 2 for a, x in c.items()))
    X = m('chi'); sx = math.sqrt(sum(x * (P['chi'][0][I[a]] - X) ** 2 for a, x in c.items()))
    S = -RG * sum(x * math.log(x) for x in c.values()); e = list(c)
    Hm = sum(4 * H[I[e[i]], I[e[j]]] * c[e[i]] * c[e[j]] for i in range(len(e)) for j in range(i + 1, len(e)))
    T = m('tm'); M = m('mass'); V = m('vol')
    hhi = sum(x * P['mass'][0][I[a]] * P['hhi'][0][I[a]] for a, x in c.items()) / M
    return dict(vec=m('vec'), delta=d, hmix=Hm, smix=S, tm=T, omega=(T * S / (1000 * abs(Hm)) if abs(Hm) > 1e-12 else float('inf')), dchi=sx, chi=X, density=M / V, hhi=hhi)
LIMITS = [('Omega >= 1.1', lambda q: q['omega'] >= 1.1), ('delta <= 6.6', lambda q: q['delta'] <= 6.6), ('VEC < 6.87', lambda q: q['vec'] < 6.87),
          ('density <= 9', lambda q: q['density'] <= 9.0), ('Tm >= 2200', lambda q: q['tm'] >= 2200), ('HHI <= 4000', lambda q: q['hhi'] <= 4000)]
def known():
    rows = list(csv.DictReader(open(SRC, encoding='utf-8')))
    pc = [k for k in rows[0] if 'BCC/FCC' in k][0]; mc = [k for k in rows[0] if k.startswith('PROPERTY: Microstructure')][0]
    A = {}
    for r in rows:
        t = re.findall(r'([A-Z][a-z]?)\s*([\d.]*)', r['FORMULA']); c = collections.OrderedDict()
        for a, b in t: c[a] = c.get(a, 0) + (float(b) if b else 1.0)
        s = sum(c.values()); c = {a: x / s for a, x in c.items() if x > 0}
        if any(a not in SYM or not all(np.isfinite(P[k][0][SYM.index(a)]) and P[k][0][SYM.index(a)] > 0 for k in ('r', 'tm', 'chi', 'mass', 'vol', 'vec', 'hhi')) for a in c): continue
        if any(np.isnan(H[SYM.index(a), SYM.index(b)]) for a in c for b in c): continue
        key = tuple(sorted((a, round(x, 4)) for a, x in c.items()))
        A.setdefault(key, (c, set(), set(), set()))
        A[key][1].add(r[mc].strip()); A[key][2].add(r['IDENTIFIER: Reference ID'].strip()); A[key][3].add(r['FORMULA'].strip())
    return rows, A
if __name__ == '__main__':
    rows, A = known()
    print('sha256', hashlib.sha256(open(SRC, 'rb').read()).hexdigest()); print(len(rows), 'records', len(A), 'compositions with complete tables')
    five = [(k, v) for k, v in A.items() if len(v[0]) == 5]; print('five elements', len(five), 'inside the pool of 40', sum(all(a in POOL40 for a in v[0]) for k, v in five))
    out = []
    for k, (c, ph, ref, f) in sorted(five):
        q = desc(c); ok = [n for n, t in LIMITS if t(q)]
        out.append((len(ok) == 6, sorted(ph), sorted(f), {a: round(100 * x, 2) for a, x in c.items()}, {a: round(b, 3) for a, b in q.items()}, sorted(ref), [n for n, t in LIMITS if n not in ok]))
    print('five-element alloys that pass all six limits:', sum(o[0] for o in out))
    for o in out:
        if o[0]: print(o[1], o[2], o[3], o[4], 'refs', o[5])
    print('fail exactly one limit and are single BCC:')
    for o in out:
        if len(o[6]) == 1 and o[1] == ['BCC']: print(o[2], o[6], {k: o[4][k] for k in ('omega', 'delta', 'vec', 'density', 'tm', 'hhi')})
