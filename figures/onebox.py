"""One box of 256 alloys around MoNbTiVZr: true range of the size mismatch and of Omega, our bounds, and interval arithmetic. Everything in physical units."""
import itertools, math, json, sys, numpy as np
from boxsearch import Search, RG
Q = dict(omega=1.1, delta=6.6, vec_lt=6.87, density=9., tm=2273., hhi=4500.)
def ranges(order, l, s, Q=Q, N=100):
    S = Search(order, N, Q); X = S.members(l, s); V = [S.values(x) for x in X]; out = {'order': order, 'l': list(l), 's': list(s), 'alloys': len(X)}
    d = [v['delta'] for v in V]; o = [v['omega'] for v in V]; out['delta_true'] = (min(d), max(d)); out['omega_true'] = (min(o), max(o))
    # ours for the mismatch: smallest and largest k for which the box is still undecided (Proposition 2), found by bisection
    def edge(side):
        a, b = 0., .25
        for _ in range(80):
            m = (a + b) / 2; lo, hi = S.mismatch(l, s, m * m)
            if side == 'hi': (a, b) = (a, m) if hi <= 0 else (m, b)      # W <= 0 everywhere: all alloys below m
            else: (a, b) = (m, b) if lo > 0 else (a, m)                  # W > 0 everywhere: all alloys above m
        return 100 * (b if side == 'hi' else a)
    out['delta_ours'] = (edge('lo'), edge('hi'))
    # plain intervals of the two sums relative to the balance element
    a = S.r[:-1] - S.r[-1]; lo = np.array(l, float); hi = lo + np.array(s) - 1; s1 = (np.minimum(a * lo, a * hi).sum(), np.maximum(a * lo, a * hi).sum()); s2 = ((a * a * lo).sum(), (a * a * hi).sum())
    sq = (0 if s1[0] <= 0 <= s1[1] else min(s1[0] ** 2, s1[1] ** 2), max(s1[0] ** 2, s1[1] ** 2)); SS = (N * S.r[-1] + s1[0], N * S.r[-1] + s1[1]); v = (max(0, N * s2[0] - sq[1]), N * s2[1] - sq[0]); out['delta_plain'] = (100 * math.sqrt(v[0]) / SS[1], 100 * math.sqrt(v[1]) / SS[0])
    # interval arithmetic on the printed formula: mean radius first, then sum c_i (1 - r_i / mean)^2, amounts of all five elements as intervals
    nb = (N - hi.sum(), N - lo.sum()); L = np.append(lo, nb[0]) / N; U = np.append(hi, nb[1]) / N; m = (float((L * S.r).sum()), float((U * S.r).sum())); t = [(1 - r / m[0], 1 - r / m[1]) for r in S.r]; q = [(0 if a <= 0 <= b else min(a * a, b * b), max(a * a, b * b)) for a, b in t]; out['delta_printed'] = (100 * math.sqrt(sum(x * y[0] for x, y in zip(L, q))), 100 * math.sqrt(sum(x * y[1] for x, y in zip(U, q))))
    out['decide'] = S.decide(tuple(l), tuple(s), True); return out
if __name__ == '__main__':
    for order in (['Nb', 'Zr', 'Ti', 'V', 'Mo'], ['Mo', 'Zr', 'Ti', 'V', 'Nb'], ['Mo', 'Nb', 'V', 'Zr', 'Ti']):
        for l in ((17,) * 4, (18,) * 4, (19,) * 4, (20,) * 4, (21,) * 4, (17, 21, 17, 21), (21, 21, 17, 17), (17, 25, 17, 17)):
            r = ranges(order, l, (4,) * 4); print(order, l, r['alloys'], {k: tuple(round(x, 2) for x in v) for k, v in r.items() if k.startswith(('delta', 'omega'))}, r['decide'])
