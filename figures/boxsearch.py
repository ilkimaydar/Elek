"""The search of the paper on one element set, written from MATH.md (balance form, Propositions 1 to 5) in plain double arithmetic for drawings and for the worked example.
It is NOT the engine: the engine works on whole libraries in integers. Every decision made here is checked against a complete listing (check()).
A box has a lower corner l and sides s for the free amounts; the balance element takes the rest. Limits: see Q below."""
import math, itertools, numpy as np
from mkquery import P, SYM, miedemaH
H = miedemaH(); RG = 8.314462618
def phi(n, N): return -(n / N) * math.log(n / N)
def dphi(n, N): return -(math.log(n / N) + 1) / N
class Search:
    """els: symbols, the last one is the balance; Q: dict with any of omega, delta (percent), vec_lt, density, tm, hhi, hmix=(lo,hi), entropy"""
    def __init__(self, els, N, Q):
        self.els, self.N, self.Q = els, N, Q; I = [SYM.index(a) for a in els]; g = lambda k: P[k][0][I].astype(float)
        self.r, self.tm, self.vec, self.mass, self.vol, self.hhi = g('r'), g('tm'), g('vec'), g('mass'), g('vol'), g('hhi'); self.H = H[np.ix_(I, I)]; self.d = len(els) - 1
        self.lin = [('amounts', np.array([1.] * self.d + [0.]), 1. * self.d, N - 1.)]                       # the balance amount stays at least 1
        if 'vec_lt' in Q: self.lin.append(('electron count', self.vec, -math.inf, Q['vec_lt'] * N - 1e-9))   # strict limit
        if 'tm' in Q: self.lin.append(('melting temperature', self.tm, Q['tm'] * N, math.inf))
        if 'density' in Q: self.lin.append(('density', self.mass - Q['density'] * self.vol, -math.inf, 0.))
        if 'hhi' in Q: self.lin.append(('supply', self.mass * (self.hhi - Q['hhi']), -math.inf, 0.))
    # exact values of one alloy
    def values(self, x):
        n = np.append(np.asarray(x, float), self.N - sum(x)); c = n / self.N; m = c @ self.r; S = -RG * float((c * np.log(c)).sum()) if (c > 0).all() else float('nan')
        h = 4 * sum(self.H[i, j] * c[i] * c[j] for i in range(len(n)) for j in range(i + 1, len(n))); T = c @ self.tm
        return dict(delta=100 * math.sqrt(float((c * (1 - self.r / m) ** 2).sum())), hmix=float(h), smix=S, tm=float(T), omega=(T * S / (1000 * abs(h)) if abs(h) > 1e-12 else math.inf), vec=float(c @ self.vec), density=float(c @ self.mass / (c @ self.vol)), hhi=float((c * self.mass * self.hhi).sum() / (c @ self.mass)))
    def passes(self, x):
        if self.N - sum(x) < 1: return False
        v, Q = self.values(x), self.Q; e = 1e-9
        return all([v['omega'] >= Q.get('omega', -math.inf), v['delta'] <= Q.get('delta', math.inf) + e, v['vec'] < Q.get('vec_lt', math.inf) - e, v['density'] <= Q.get('density', math.inf) + e, v['tm'] >= Q.get('tm', -math.inf) - e, v['hhi'] <= Q.get('hhi', math.inf) + e])
    # Proposition 1
    def linrange(self, a, l, s):
        b = a[:-1] - a[-1]; lo = self.N * a[-1]; hi = lo
        for bi, li, si in zip(b, l, s): u, v = bi * li, bi * (li + si - 1); lo += min(u, v); hi += max(u, v)
        return lo, hi
    # Proposition 2: W = V - k S^2, delta <= d is W <= 0 with k = (d/100)^2; returns the range of W, ours and the relaxed truth is computed elsewhere
    def mismatch(self, l, s, k):
        N, y = self.N, self.r; a = y[:-1] - y[-1]; r = (np.array(s) - 1) / 2; c = np.array(l) + r; s1 = a @ c; s2 = (a * a) @ c; S = N * y[-1] + s1; W = N * s2 - s1 ** 2 - k * S * S
        g = a * (N * a - 2 * k * N * y[-1] - 2 * (1 + k) * s1); D = np.abs(g) @ r; Z = np.abs(a) @ r
        return W - D - (1 + k) * Z * Z, W + D
    # Proposition 3
    def pair(self, l, s):
        N = self.N; h = self.H[:-1, -1]; M = self.H[:-1, :-1] - h[:, None] - h[None, :]; r = (np.array(s) - 1) / 2; c = np.array(l) + r; d = self.d
        q = -float((h * c * c).sum()) + N * float(h @ c); g = N * h - 2 * h * c; B = 0.
        for i in range(d):
            for j in range(d):
                if i != j: g[i] += M[i, j] * c[j]
                if j > i: q += M[i, j] * c[i] * c[j]; B += abs(M[i, j]) * r[i] * r[j]
        D = np.abs(g) @ r; return q, g, B + float((np.maximum(h, 0) * r * r).sum()), B + float((np.maximum(-h, 0) * r * r).sum()), D
    # Propositions 4 and 5: sign of K S_T S_e - |Q| in units kJ/mol; returns lower and upper bounds of U-Q and U+Q
    def omega(self, l, s, lim):
        N = self.N; r = (np.array(s) - 1) / 2; c = np.array(l) + r; np0 = N - c.sum(); u = np0 - r.sum()
        if u <= 0: return None
        Sc = sum(phi(x, N) for x in c) + phi(np0, N); gS = np.array([dphi(x, N) - dphi(np0, N) for x in c]); DS = np.abs(gS) @ r; R = ((r * r / np.array(l, float)).sum() + r.sum() ** 2 / u) / (2 * N)
        aT = self.tm[:-1] - self.tm[-1]; ST = N * self.tm[-1] + aT @ c; t1 = np.abs(aT) @ r; K = RG / (N * lim * 1000 * 4 / N ** 2)             # U = K S_T S_e, |Q| = sum H n n
        q, g, A, A2, _ = self.pair(l, s); U = K * ST * Sc; gu = K * (ST * gS + Sc * aT); r1 = K * t1 * (DS + R); out = {}
        for nm, sg in (('U-Q', -1), ('U+Q', 1)):
            D = np.abs(gu + sg * g) @ r; up, dn = (A, A2) if sg < 0 else (A2, A)                                                                  # U-Q: Q can be lower by A and higher by A2
            out[nm] = (U + sg * q - D - r1 - K * ST * R - dn, U + sg * q + D + r1 + up)
        return out
    def decide(self, l, s, why=False):
        """1 accept, -1 drop, 0 undecided"""
        Q = self.Q; ok = True; open_ = []
        for nm, a, lo, hi in self.lin:
            u, v = self.linrange(a, l, s)
            if u > hi + 1e-6 or v < lo - 1e-6: return (-1, [nm]) if why else -1
            if not (u >= lo - 1e-6 and v <= hi + 1e-6): ok = False; open_.append(nm)
        if 'delta' in Q:
            u, v = self.mismatch(l, s, (Q['delta'] / 100) ** 2)
            if u > 1e-6: return (-1, ['mismatch']) if why else -1
            if v > 1e-6: ok = False; open_.append('mismatch')
        if 'omega' in Q:
            b = self.omega(l, s, Q['omega'])
            if b is None: ok = False; open_.append('omega')
            else:
                if min(b['U-Q'][1], b['U+Q'][1]) < 0: return (-1, ['omega']) if why else -1
                if min(b['U-Q'][0], b['U+Q'][0]) < 0: ok = False; open_.append('omega')
        r = 1 if ok else 0
        return (r, open_) if why else r
    def run(self, l, s):
        """splits until every box is settled; returns lists of (l, s, decision, reason) and the number of boxes tested"""
        out, tested, st = [], 0, [(tuple(l), tuple(s))]
        while st:
            l, s = st.pop(); tested += 1; r, why = self.decide(l, s, True)
            if max(s) == 1: r = 1 if self.passes(l) else -1
            if r: out.append((l, s, r, why)); continue
            for k in itertools.product(*[((a, b // 2), (a + b // 2, b // 2)) if b > 1 else ((a, 1),) for a, b in zip(l, s)]): st.append((tuple(a for a, _ in k), tuple(b for _, b in k)))
        return out, tested
    def members(self, l, s): return [x for x in itertools.product(*[range(a, a + b) for a, b in zip(l, s)]) if sum(x) <= self.N - 1]
    def check(self, boxes):
        bad = n = 0
        for l, s, r, _ in boxes:
            for x in self.members(l, s): n += 1; bad += self.passes(x) != (r == 1)
        return n, bad
