"""test_proved.py: the switch CJ_PROVED of the search (proved rounding margins) under test. the writing step, 2026-12-25.
(1) digits: the bounds of the switch computed again with 33 digits from the same stored numbers (build CJ_ERR). The pair sum has to agree without any difference, for Omega and the entropy over squared mismatch the largest difference is given as a share of the margin.
(2) border: random small libraries with a limit planted on an alloy: an enthalpy limit exactly at the value of the alloy, with a sign that takes it or leaves it, or a limit on Omega or on the entropy over squared mismatch that differs from the value of the alloy
    by a relative 1e-9 to 1e-16; also for all tables or some table within an error of the enthalpies. The audit build compares every decided box with all of its alloys; the counts are compared with a plain listing (mode oracle).
(3) mutant: a build in which the lower bound of the pair sum forgets its remainder, asked for upper enthalpy limits exactly at an alloy; the test has to find it.
usage: python3 -B test_proved.py SEED CASES     needs MAT_TABLES and the builds cj, cj_err, cj_audit, cj_mutant in the folder BIN (default .)"""
import json, math, os, random, subprocess, sys
from decimal import Decimal as D, getcontext
import numpy as np
from mkquery import *
from questions import ALL, CONTROLS, pool
getcontext().prec = 50; seed, n = int(sys.argv[1]), int(sys.argv[2]); random.seed(seed); BIN = os.environ.get('BIN', '.').rstrip('/') + '/'; T = f'q_proved_{seed}.txt'; RD = D('8.314462618')
def run(b, mode, *a, **e):
    p = subprocess.run([BIN + b, mode, T, *map(str, a)], capture_output=True, text=True, env={**os.environ, **{k: str(v) for k, v in e.items()}})
    if p.returncode: raise SystemExit(f'{b} {mode} {a}: {p.returncode} {p.stderr[:300]}')
    return json.loads(p.stdout)
R = dict(seed=seed, cases=0, digits={}, border=dict(cases=0, counts=0, wrong_counts=0, boxes=0, alloys=0, wrong_boxes=0, kinds={}, ties=0), mutant=dict(cases=0, found=0))
# (1)
pr = dict(err_pair=0.0, err_omega=0.0, err_lambda=0.0); nn = dict.fromkeys(('err_pair_n', 'err_omega_n', 'err_lambda_n'), 0)
def digits(j):
    for k in pr: pr[k] = max(pr[k], j[k])
    for k in nn: nn[k] += j[k]
for q in [q for q in ALL if q not in CONTROLS and q not in ('packing rule', 'mismatch only')] if seed % 4 == 1 else []:
    build(T, pool(14), 5, 100, ALL[q], order='vec', strict=True); digits(run('cj_err', 'ours', 2, 0, CJ_PROVED=1))
# (2), (3)
for it in range(n):
    m = random.choice([4, 5, 5, 5, 6]); N = random.choice([40, 60, 100]) if m < 6 else 30; E = m + (random.choice([0, 1, 1]) if m > 4 else random.choice([1, 2])); nm = random.sample(POOL40, E); kind = random.choice(['hmix', 'hmix', 'omega', 'omega', 'lambda']); tb = random.choice([None, None, ('all', 0, 2), ('some', 0, 2)]) if kind != 'lambda' else None
    I = idx(nm); r = [int(x) for x in P['r'][0][I]]; Tm = [int(x) for x in np.rint(P['tm'][0][I] * 100)]; H = [[int(x) for x in z] for z in np.rint(miedemaH()[np.ix_(I, I)] * 10)]; eta = 0 if tb is None else (20 if tb[0] == 'all' else -20)
    e = sorted(random.sample(range(E), m)); c = sorted(random.sample(range(1, N), m - 1)); k = [b - a for a, b in zip([0] + c, c + [N])] # the planted alloy
    if random.random() < .5: k = [max(1, round(x)) for x in np.random.default_rng(seed * 1000 + it).dirichlet([4] * m) * N]; k[k.index(max(k))] += N - sum(k)
    if min(k) < 1: continue
    q = sum(H[e[i]][e[j]] * k[i] * k[j] for i in range(m) for j in range(i)); p = sum(k[i] * k[j] for i in range(m) for j in range(i)); S = -sum(D(x) / N * (D(x) / N).ln() for x in k); s2 = Fr(4, 10 * N * N)
    if kind == 'hmix':
        up = random.random() < .5; v = s2 * (q + eta * p) if up else s2 * (q - eta * p); sign = random.choice(['=', '']); t = f'{D(v.numerator) / D(v.denominator)}'
        if Fr(t) != v or (tb and tb[0] == 'some' and False): continue
        cons = [('hmix', None, '<' + sign + t) if up else ('hmix', '>' + sign + t, None)]; R['border']['ties'] += 1
    elif kind == 'omega':
        rhs = D(4 * (abs(q) + eta * p)) / (10 * N * N) * 1000
        if rhs <= 0: continue
        w = D(sum(Tm[i] * x for i, x in zip(e, k))) / (100 * N) * RD * S / rhs; w = w * (1 + random.choice([-1, 1]) * D(10) ** -random.choice([9, 11, 13, 14, 15, 16])); cons = [('omega', '>=' + format(D(str(w.quantize(D(1).scaleb(w.adjusted() - 22)))), 'f'))]
        if not D('0.001') < w < 1000: continue
    else:
        s1 = sum(r[i] * x for i, x in zip(e, k)); v = N * sum(r[i] ** 2 * x for i, x in zip(e, k)) - s1 * s1
        if v == 0: continue
        w = RD * S * D(s1) * s1 / (D(v) * 10000); w = w * (1 + random.choice([-1, 1]) * D(10) ** -random.choice([9, 11, 13, 14, 15, 16])); w = format(D(str(w.quantize(D(1).scaleb(w.adjusted() - 22)))), 'f'); cons = [('lambda', '>=' + w, None) if random.random() < .6 else ('lambda', None, '<=' + w)]
    try: build(T, nm, m, N, cons, order=random.choice([None, 'vec', 'r']), tables=tb)
    except ValueError: continue
    b = R['border']; b['cases'] += 1; b['kinds'][kind] = b['kinds'].get(kind, 0) + 1; truth = run('cj', 'oracle')['count']; g = random.choice([8, 16])
    ms = [('join', 2, g), ('ours', 2, 0)] + ([('boxes', 2, 8)] if m < 6 else [])
    for a in ms: j = run('cj', *a, CJ_PROVED=1); b['counts'] += 1; b['wrong_counts'] += j['count'] != truth
    j = run('cj_audit', *random.choice(ms[::2] if m < 6 else ms[:1]), CJ_PROVED=1, CJ_EVERY=1); b['boxes'] += j['audited_boxes']; b['alloys'] += j['audited_candidates']; b['wrong_boxes'] += j['audit_errors']; b['wrong_counts'] += j['count'] != truth; b['counts'] += 1
    if it % 3 == 0: digits(run('cj_err', ms[0][0], 2, g, CJ_PROVED=1))
    if kind == 'hmix' and tb is None and m < 6:
        build(T, nm, m, N, [('hmix', None, '<=' + t)]); R['mutant']['cases'] += 1; R['mutant']['found'] += run('cj_mutant', 'boxes', 2, 8, CJ_PROVED=1)['count'] != run('cj', 'boxes', 2, 8, CJ_PROVED=1)['count']
R['digits'] = dict(largest_difference_of_the_pair_sum=pr['err_pair'], largest_error_over_margin_omega=pr['err_omega'], largest_error_over_margin_entropy_over_mismatch=pr['err_lambda'], **{k[4:]: int(v) for k, v in nn.items()}); R['cases'] = R['border']['cases']
for k in ('boxes', 'alloys', 'wrong_boxes'): R['border'][k] = int(R['border'][k])
print(json.dumps(R)); os.remove(T)
