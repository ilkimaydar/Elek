"""Vectorised form of slices2.py: for every made five-element alloy that meets the designer's question, which limits cut which two-dimensional slice through it?"""
import itertools, math, numpy as np
from known_case import desc, known, LIMITS, P, SYM, H
from mkquery import POOL40
RG = 8.314462618
def rnd(c):
    f = {a: math.floor(100 * x + 1e-9) for a, x in c.items()}; r = sorted(c, key=lambda a: -(100 * c[a] - f[a]))
    for a in r[:100 - sum(f.values())]: f[a] += 1
    return f
def descv(els, X):
    """els: five symbols, X: array (k, 5) of whole amounts in at.%"""
    I = [SYM.index(a) for a in els]; c = X / 100.0; m = lambda p: c @ P[p][0][I]
    r = m('r'); d = 100 * np.sqrt((c * (1 - P['r'][0][I][None, :] / r[:, None]) ** 2).sum(1)); S = -RG * (c * np.log(c)).sum(1)
    h = np.zeros(len(X))
    for i in range(5):
        for j in range(i + 1, 5): h += 4 * H[I[i], I[j]] * c[:, i] * c[:, j]
    T = m('tm'); M = m('mass'); om = np.where(np.abs(h) > 1e-12, T * S / (1000 * np.maximum(np.abs(h), 1e-300)), np.inf)
    return dict(omega=om, delta=d, vec=m('vec'), density=M / m('vol'), tm=T, hhi=(c * P['mass'][0][I] * P['hhi'][0][I]).sum(1) / M, hmix=h, smix=S)
def ok(q): return dict(omega=q['omega'] >= 1.1, delta=q['delta'] <= 6.6, vec=q['vec'] < 6.87, density=q['density'] <= 9, tm=q['tm'] >= 2200, hhi=q['hhi'] <= 4000)
if __name__ == '__main__':
    rows, A = known(); done = set()
    for k, (c, ph, ref, f) in sorted(A.items()):
        if len(c) != 5 or any(a not in POOL40 for a in c): continue
        n = rnd(c)
        if min(n.values()) < 1: continue
        q = desc({a: x / 100 for a, x in n.items()})
        if not all(t(q) for _, t in LIMITS): continue
        key = tuple(sorted(n.items()))
        if key in done: continue
        done.add(key)
        for fix in itertools.combinations(sorted(c), 2):
            fr = [s for s in c if s not in fix]; M = sum(n[s] for s in fr); ab = np.array([(a, b, M - a - b) for a in range(1, M - 1) for b in range(1, M - a)])
            els = list(fix) + fr; X = np.column_stack([np.full(len(ab), n[fix[0]]), np.full(len(ab), n[fix[1]]), ab]).astype(float)
            o = ok(descv(els, X)); g = np.logical_and.reduce(list(o.values())); s = {a: round(float((~b).mean()), 2) for a, b in o.items() if (~b).any()}
            nl = [a for a in s if a in ('omega', 'delta') and s[a] >= .05]
            if nl and sum(x >= .04 for x in s.values()) >= 2 and .1 < g.mean() < .75: print(sorted(ph), sorted(f), dict(n), 'fixed', fix, 'share', M, 'alloys', len(ab), 'pass', round(float(g.mean()), 2), s, 'refs', sorted(ref))
