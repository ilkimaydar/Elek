# Check of our count of the rounding errors for the comparisons outside the main loop, 2026-12-25: rows and groups of rows (test16 in cj.hpp), corner test (wholeSet), first test of a single alloy (varFail), entropy of rows.
# The operations of the program in 32-bit floats against exact whole numbers in 64 bits (or 80-bit floats). Units: u = 2^-24. Printed: largest error of each side, and the number of wrong decisions.
import numpy as np, sys, os
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); os.environ.setdefault('MAT_TABLES', os.path.join(HERE, '..', '..', 'elek', 'tables')); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
from mkquery import P as T, SYM, POOL40
f, D, L, u = np.float32, np.float64, np.longdouble, 2.0 ** -24; rng = np.random.default_rng(20261225); n = 1500000
I = np.array([SYM.index(e) for e in POOL40]); RAD = np.rint(T['r'][0][I]).astype(np.int64); CHI = np.rint(T['chi'][0][I] * 100).astype(np.int64)
dn = lambda x: (lambda y: y - np.abs(y) * f(2e-7))(np.asarray(x, D).astype(f)); up = lambda x: (lambda y: y + np.abs(y) * f(2e-7))(np.asarray(x, D).astype(f))
print('constants in units of u: 1+4e-6f', round((D(f(1) + f(4e-6)) - 1) / u, 1), '1-4e-6f', round((1 - D(f(1) - f(4e-6))) / u, 1), '1+8e-7f', round((D(f(1) + f(8e-7)) - 1) / u, 1), '1-8e-7f', round((1 - D(f(1) - f(8e-7))) / u, 1), '1+1e-6f', round((D(f(1) + f(1e-6)) - 1) / u, 1), '1-1e-6f', round((1 - D(f(1) - f(1e-6))) / u, 1), '1.00001f', round((D(f(1.00001)) - 1) / u, 1))
def blocks(N, g, group):  # random row or group of rows of one side: two metals, two ranges of amounts
    s = 2 ** rng.integers(0, int(np.log2(g)) + 1, (n, 2)); lo = 1 + s * (rng.integers(0, N, (n, 2)) // s); hi = lo + s - 1
    if group: lo2 = np.maximum(1, lo - rng.integers(0, g, (n, 2))); hi = np.minimum(N, hi + rng.integers(0, g, (n, 2))); lo = lo2
    return lo, hi
W = {}
for prop, unit, Y0, KS in (('radius', 1, RAD, (.02, .05, .066, .15, .3)), ('radius', 4, RAD * 4, (.05, .066, .3)), ('radius', 10, RAD * 10, (.05, .066, .3)), ('electronegativity', 1, CHI, (.1, -.15, -.2))):
    for N, g in ((20, 4), (50, 8), (100, 16)):
        for t in KS:
            for group in (0, 1):
                k = rng.permuted(np.tile(np.arange(40), (n, 1)), axis=1)[:, :5]; y = Y0[k]; p = y[:, 2]; a = y - p[:, None]; e1, e2, e3, e4 = 0, 1, 3, 4
                lA, hA = blocks(N, g, group); lB, hB = blocks(N, g, group); keep = lA.sum(1) + lB.sum(1) <= N - 1; lA, hA, lB, hB, a, p = (z[keep] for z in (lA, hA, lB, hB, a, p))
                if len(p) < 1000: continue
                def ends(c, l, h): v1, v2 = c * l, c * h; return np.minimum(v1, v2).sum(1), np.maximum(v1, v2).sum(1)
                aA, aB = a[:, [0, 1]], a[:, [3, 4]]; A1, A2, B1, B2 = ends(aA, lA, hA), ends(aA * aA, lA, hA), ends(aB, lB, hB), ends(aB * aB, lB, hB)
                Y = N * p; Yf = Y.astype(f); K = t * t if t > 0 else None; H = np.floor((-t * 100 * N) ** 2) if t < 0 else None
                sl = dn(dn(A1[0])) + dn(B1[0]); sh = up(up(A1[1])) + up(B1[1]); l2 = f(N) * (dn(dn(A2[0])) + dn(B2[0])); h2 = f(N) * (up(up(A2[1])) + up(B2[1]))
                S1l, S1h, S2l, S2h = A1[0] + B1[0], A1[1] + B1[1], N * (A2[0] + B2[0]), N * (A2[1] + B2[1]); out = int(((sl.astype(D) > S1l) | (sh.astype(D) < S1h)).sum())
                kf = f(K) if K else f(0); ka = f(0) if K else f(H); G = lambda x: (x.astype(L) ** 2 + L(K) * (Y + x.astype(L)) ** 2) if K else x.astype(L) ** 2 + L(H)
                ul, uh = Yf + sl, Yf + sh; mg = np.maximum(sl * sl + kf * ul * ul, sh * sh + kf * uh * uh) + ka; vx = (-K * Y.astype(D) / (1 + K)).astype(f) if K else np.zeros(len(p), f); vv = np.minimum(np.maximum(vx, sl), sh); uv = Yf + vv; mn = vv * vv + kf * uv * uv + ka
                Gx = np.maximum(G(sl), G(sh)); ex = np.abs(mg.astype(L) - Gx) / Gx / u; Gv = G(vv); en = np.abs(mn.astype(L) - Gv) / np.maximum(Gv, L(1e-300)) / u; en = en[Gv > 0]
                c1, c2 = f(1) + f(4e-6), f(1) - f(4e-6); dead = l2 * c2 > mg * c1; full = h2 * c1 <= mn * c2
                Gt = np.maximum(G(S1l.astype(D)), G(S1h.astype(D))); v_ = np.minimum(np.maximum(-K * Y / (1 + K) if K else np.zeros(len(p)), S1l), S1h); Gm = G(v_); wrong = int((dead & (S2l.astype(L) <= Gt)).sum() + (full & (S2h.astype(L) > Gm * (1 + L(1e-15)))).sum())
                le = np.max((l2.astype(D) - S2l) / np.maximum(S2l, 1)) / u; q = W.setdefault('rows' if K else 'rows, variance itself', [0, 0, 0, 0, 0, 0]); q[0] += len(p); q[1] = max(q[1], float(ex.max())); q[2] = max(q[2], float(en.max()) if len(en) else 0); q[3] = max(q[3], le); q[4] += out; q[5] += wrong
for k_, q in W.items(): print(k_, '| cases', q[0], '| error of the right side: largest value', round(q[1], 2), 'u, smallest value', round(q[2], 2), 'u | left side above its exact lower end by at most', round(q[3], 2), 'u | ends inside the exact range', q[4], '| wrong decisions', q[5])
# single alloys and corner test: V and S exact whole numbers in 32 bits, V placed next to the limit
for unit, Y0, KS in ((1, RAD, (.05, .066, .085, .3)), (4, RAD * 4, (.05, .066, .3)), (10, RAD * 10, (.05, .066, .3))):
    for N in (20, 50, 100):
        for t in KS:
            y = Y0[rng.integers(0, 40, (n, 5))]; S = np.rint(N * y.mean(1) * rng.uniform(.8, 1.2, n)).astype(np.int64); ok = S * 1.0 <= 1.6e7; S = S[ok]; K = t * t; V = np.rint(K * S.astype(D) ** 2 * (1 + rng.uniform(-60, 60, len(S)) * u)).astype(np.int64); ok = V < 2 ** 31; S, V = S[ok], V[ok]
            if len(S) < 1000: continue
            Vf, g = V.astype(f), S.astype(f); X = L(K) * S.astype(L) ** 2; kf = f(K); g2 = g * g; hi = g2 * (kf * (f(1) + f(8e-7))); lo = g2 * (kf * (f(1) - f(8e-7))); r = np.abs((g2 * kf).astype(L) - X) / X / u; fail = Vf > hi; sure = ~(Vf > lo); w1 = int((fail & (V.astype(L) <= X)).sum() + (sure & (V.astype(L) > X)).sum())
            kc = f(K * (1 + 2e-6)); drop = Vf > kc * g * g; w2 = int((drop & (V.astype(L) <= X)).sum()); q = W.setdefault('single', [0, 0, 0, 0, 0]); q[0] += len(S); q[1] = max(q[1], float(r.max()), float((np.abs(Vf.astype(L) - V) / V / u).max())); q[2] += w1; q[3] += w2; q[4] = max(q[4], float((np.abs((kc * g * g).astype(L) - X * (1 + L(2e-6))) / X / u).max()))
q = W['single']; print('single alloys | cases', q[0], '| largest error of one side', round(q[1], 2), 'u | wrong decisions of the first test', q[2], '| corner test: error of the right side', round(q[4], 2), 'u, wrong decisions', q[3])
# entropy of rows: sum of three ends (left, right, balance), each a sum of rounded table entries
w3 = 0; big = 0
for N in (20, 50, 100, 200):
    x = np.arange(1, N) / N; E = np.zeros(N + 1, np.int64); E[1:N] = np.rint(-x * np.log(x) * 1e8).astype(np.int64)
    for _ in range(3):
        i = rng.integers(1, N, (n, 5)); eA, eB, eP = E[i[:, 0]] + E[i[:, 1]], E[i[:, 2]] + E[i[:, 3]], E[i[:, 4]]; T_ = eA + eB + eP
        lo = ((dn(dn(eA)) + dn(eB)) + eP.astype(f)) * (f(1) - f(1e-6)); hi = ((up(up(eA)) + up(eB)) + eP.astype(f)) * (f(1) + f(1e-6)); w3 += int((lo.astype(D) > T_).sum() + (hi.astype(D) < T_).sum()); plain = ((eA.astype(f) + eB.astype(f)) + eP.astype(f)); big = max(big, float((np.abs(plain.astype(D) - T_) / T_ / u).max()))
print('entropy of rows | cases', 12 * n, '| largest error of the sum', round(big, 2), 'u | ends inside the exact range', w3)
