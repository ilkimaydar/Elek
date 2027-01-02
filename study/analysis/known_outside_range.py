"""known_outside_range.py: counts, with its own parser and its own formulas, how many known five-metal alloys of the collection of Borg et al. lie outside 5 to 35 percent of every metal and how the rule on Omega and size treats them.
Amounts are read from the formula strings as exact fractions. A share within BOUNDARY of 5 or 35 percent is listed with its formula, so that rounded decimals in a formula can be told apart from real exceedance.
Takes from the study only the element tables (radius, melting temperature, mixing enthalpy) through code/mkquery.py. The data set is not part of this repository (address in ../DATA_SOURCES.md).
Usage: python3 -B known_outside_range.py MPEA_dataset.csv"""

import csv, math, os, re, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True
os.environ.setdefault('MAT_TABLES', os.path.join(HERE, '..', '..', 'elek', 'tables')); sys.path.insert(0, os.path.join(HERE, '..', 'code'))
if len(sys.argv) != 2: sys.exit(__doc__)
import numpy as np
from mkquery import P, SYM, miedemaH
H = miedemaH(); R = 8.314462618e-3                                    # kJ/(mol K)
BOUNDARY = Fraction(5, 1000)                                          # 0.5 percentage points: everything this close to a limit is printed

rows = list(csv.DictReader(open(sys.argv[1], encoding='utf-8')))
phase_col = [k for k in rows[0] if k.startswith('PROPERTY: Microstructure')][0]      # the column of known_case.py: FCC, BCC, FCC+Laves, ...
comp = {}
for row in rows:
    amounts = {}
    for el, num in re.findall(r'([A-Z][a-z]?)\s*([\d.]*)', row['FORMULA']):
        amounts[el] = amounts.get(el, Fraction(0)) + (Fraction(num) if num else Fraction(1))
    total = sum(amounts.values()); c = {a: x / total for a, x in amounts.items() if x > 0}
    if any(a not in SYM or not all(np.isfinite(P[k][0][SYM.index(a)]) and P[k][0][SYM.index(a)] > 0 for k in ('r', 'tm', 'chi', 'mass', 'vol', 'vec', 'hhi')) for a in c):
        continue
    if any(np.isnan(H[SYM.index(a), SYM.index(b)]) for a in c for b in c):
        continue
    key = tuple(sorted((a, round(float(x), 4)) for a, x in c.items()))
    entry = comp.setdefault(key, dict(c=c, phases=set(), formulas=set()))
    entry['phases'].add(row[phase_col].strip()); entry['formulas'].add(row['FORMULA'].strip())

five = [v for v in comp.values() if len(v['c']) == 5 and v['phases'] != {''}]
single = [v for v in five if v['phases'] in ({'FCC'}, {'BCC'})]; other = [v for v in five if v not in single]
print('five-metal alloys with a reported phase:', len(five), '| one phase:', len(single), '| others:', len(other))


def omega_size(c):
    idx = {a: SYM.index(a) for a in c}; w = {a: float(x) for a, x in c.items()}
    r = sum(w[a] * float(P['r'][0][idx[a]]) for a in c)
    delta = 100 * math.sqrt(sum(w[a] * (1 - float(P['r'][0][idx[a]]) / r) ** 2 for a in c))
    tm = sum(w[a] * float(P['tm'][0][idx[a]]) for a in c)
    smix = -R * sum(x * math.log(x) for x in w.values())
    els = list(c); hmix = sum(4 * float(H[idx[els[i]], idx[els[j]]]) * w[els[i]] * w[els[j]] for i in range(5) for j in range(i + 1, 5))
    omega = math.inf if abs(hmix) < 1e-12 else tm * smix / abs(hmix)
    return omega >= 1.1 and delta <= 6.6 + 1e-9, omega, delta


def count(tol):
    """tol: how far a share may pass 5 or 35 percent and still count as inside"""
    inside = lambda c: all(Fraction(5, 100) - tol <= x <= Fraction(35, 100) + tol for x in c.values())
    out = {}
    for name, group in (('single', single), ('other', other)):
        for where in (True, False):
            X = [v for v in group if inside(v['c']) == where]
            out[(name, 'inside' if where else 'outside')] = (sum(omega_size(v['c'])[0] for v in X), len(X))
    n_out = out[('single', 'outside')][1] + out[('other', 'outside')][1]
    return n_out, out


print('\nshares within 0.5 percentage points of a limit:')
for v in five:
    near = [(a, x) for a, x in v['c'].items() if abs(x - Fraction(35, 100)) <= BOUNDARY or abs(x - Fraction(5, 100)) <= BOUNDARY]
    if near:
        print('  ', sorted(v['formulas'])[0], '|', ', '.join(f'{a} {float(100 * x):.5f} %' for a, x in near), '| max', f"{float(100 * max(v['c'].values())):.5f}", 'min', f"{float(100 * min(v['c'].values())):.5f}")

for tol in (Fraction(0), Fraction(1, 10**8), Fraction(1, 10**4), Fraction(5, 10**4), Fraction(1, 10**3)):
    n, o = count(tol)
    print(f'\ntolerance {float(100 * tol):g} percentage points: {n} of {len(five)} outside;',
          '; '.join(f'{g} {w}: {k} of {m} accepted' for (g, w), (k, m) in o.items()))
print('\nshare outside:', round(100 * count(Fraction(5, 10**4))[0] / len(five), 2), 'percent')
