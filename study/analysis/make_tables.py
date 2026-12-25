"""Writes the tables table_*.csv from the final runs (../results/final_*, recounts_engine10.json). Usage: python3 -B make_tables.py [OUT=folder]"""
import csv, json, math, os, shutil, sys
A = dict(a.split('=', 1) for a in sys.argv[1:]); HERE = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.join(HERE, '..', '..')
FINAL, RES, ONLY = os.path.join(HERE, '..', 'results'), A.get('OUT', os.path.join(TOP, 'results_elek', 'tables')), ''
sys.path[:0] = [os.path.join(HERE, '..', 'code')]; sys.dont_write_bytecode = True; os.environ.setdefault('MAT_TABLES', os.path.join(TOP, 'elek', 'tables'))
rd = lambda n: list(csv.DictReader(open(os.path.join(FINAL, n), encoding='utf-8'))) if os.path.exists(os.path.join(FINAL, n)) else []
N = json.load(open(os.path.join(FINAL, 'final_numbers.json'))); BEST = {(r['library'], r['question']): r for r in rd('final_best.csv')}; TIMES = rd('final_times.csv'); f = float; EXTRA = 'Omega, bcc, density 9'
SEL = ['running question', 'light fcc', 'light bcc', 'narrow refractory', 'all four rules', 'hottest 100', 'lightest 100']; TOP = ('hottest 100', 'lightest 100')
BROAD = ['omega rule', 'Omega and fcc', 'Omega and bcc', 'enthalpy window', 'Lambda rule', 'packing rule', 'mismatch only', 'enthalpy only', 'glass region']; CTRL = ['fcc rule', 'bcc rule', 'high entropy', 'density <= 6.5']
LAB = {r['question']: r['name'] for r in BEST.values()}; LAB['solid solution, bcc'] = 'Omega, size, bcc'
LIB = {'P10': '10/5/5', 'P15': '15/5/5', 'P23': '23/5/5', 'P33': '33/5/5', 'P40': '40/5/5', 'G20': '14/5/5', 'G50': '14/5/2', 'G100': '14/5/1', 'F4': '40/4/1', 'M100': '23/5/1', 'B100': '40/5/1'}


def write(n, rows):
    k = list(dict.fromkeys(x for r in rows for x in r))
    with open(os.path.join(RES, n), 'w', newline='', encoding='utf-8') as h: w = csv.DictWriter(h, k); w.writeheader(); w.writerows(rows)
    print(n, len(rows))


def words(c):
    """One limit of job10/questions.py in words."""
    U = {'delta': ('size mismatch', ' %'), 'omega': ('Ω', ''), 'hmix': ('enthalpy', ' kJ/mol'), 'density': ('density', ' g/cm³'), 'hhi': ('supply index', ''), 'lambda': ('entropy over squared mismatch', ''), 'gamma': ('packing parameter', ''), 'entropy': ('entropy', ' R')}
    P = {'vec': ('electron count', ''), 'tm': ('melting temperature', ' K'), 'chi': ('electronegativity', '')}; S = {'>=': 'at least', '<=': 'at most', '<': 'below', '>': 'above'}
    k = c[0]
    if k in ('mean', 'std', 'rstd'): (n, u), lim = P[c[1]], c[2:]
    else: (n, u), lim = U[k], c[1:]
    if k == 'std': n = 'spread of the ' + n
    if k == 'rstd': n, u = 'relative spread of the ' + n, ' %'
    if len([x for x in lim if x is not None]) == 2 and all(isinstance(x, str) for x in lim):
        p = [(x[:2] if x[1] == '=' else x[0], f(x.lstrip('<>='))) for x in lim]; g = lambda v: f'{v:g}'.replace('-', '−')
        if [q[0] for q in p] in (['>=', '<='], ['>', '<']): return f"{n} {'from' if p[0][0] == '>=' else 'between'} {g(p[0][1])} {'to' if p[0][0] == '>=' else 'and'} {g(p[1][1])}{u}"
    out = []
    for x in lim:
        if x is None: continue
        if isinstance(x, (int, float)): x = '>=%.10g' % x
        s = next(t for t in ('>=', '<=', '<', '>') if x.startswith(t)); v = f(x[len(s):]); z = next((q for q in (7, 11) if k == 'entropy' and abs(v - q / 8.314462618) < 1e-6), None)
        out.append(f'{S[s]} ' + (f'{z} J/(mol K)' if z else (f'{v:,.0f}' if v >= 1000 else f'{v:g}').replace('-', '−') + u))
    return n + ' ' + ' and '.join(out)


if ONLY != 'figs':
    num = lambda r, k: '' if r is None or r[k] == '' else f(r[k]); M = []
    WEAK = ['packing rule']  # smallest speedup among the broad queries on 14 metals; with it two controls, the published rules on the electron count (third writer, 2026-12-24); the rest stands in table_times.csv
    for q in [x for x in SEL if x != 'all four rules'] + ['omega rule', 'Omega and fcc', 'Omega and bcc'] + WEAK + CTRL[:2]:
        g, b = BEST.get(('G100', q)), BEST.get(('B100', q))
        if g is None or b is None and q not in WEAK + CTRL: print('left out of the main table:', q); continue
        d = lambda r, k: '–' if r is None or num(r, k) == '' else num(r, k)
        M.append(dict(kind='selective' if q in SEL else 'control' if q in CTRL else 'broad', question=LAB[q], share_percent='–' if q in TOP else 100 * f(g['share']), ours_s=num(g, 'ours_s'), prefix_s=d(g, 'prefix_s'), scan_s=d(g, 'scan_s'), trees_s=d(g, 'paired_trees_s'), ratio=num(g, 'ratio'), answers_billion='–' if q in TOP or b is None else f(b['answers']) / 1e9, large_s=d(b, 'ours_s'), large_prefix_s=d(b, 'prefix_s'), large_ratio=d(b, 'ratio')))
    write('table_main.csv', M)
    write('table_times.csv', [dict(kind='selective' if q in SEL else 'control' if q in CTRL else 'broad', question=LAB[q], share_percent='–' if q in TOP else 100 * f(r['share']), ours_s=num(r, 'ours_s'), prefix_s=num(r, 'prefix_s'), scan_s=num(r, 'scan_s'), trees_s='–' if r['paired_trees_s'] == '' else f(r['paired_trees_s']), ratio=num(r, 'ratio')) for q in SEL + BROAD + CTRL for r in [BEST.get(('G100', q))] if r])
    write('table_all.csv', [dict(kind='selective' if q in SEL else 'broad', question=LAB[q], library=LIB[l], code=l, ours_s=r['ours_s'], best_rival=r['best_rival'], best_rival_s=r['best_rival_s'], ratio=r['ratio']) for q in SEL + BROAD for l in LIB for r in [BEST.get((l, q))] if r and r['ours_s'] != ''])  # without a baseline the speedup stays empty
    O = []; Y_ = {(r['question'], r['method']): r for r in TIMES if r['library'] == 'G100' and r['finished'] == '1'}
    for q in ('running question', 'light fcc', 'light bcc', 'narrow refractory', 'omega rule', 'Omega and fcc', 'glass region') + tuple(CTRL):  # three more since MAT-F2
        z = [Y_.get((q, m)) for m in ('paired trees', 'ours', 'prefix search')]
        if None in z: print('no complete row for the paired trees:', q); continue
        O.append(dict(kind='control' if q in CTRL else 'with a limit on Omega or the enthalpy', question=LAB[q], trees_s=f(z[0]['wall_s']), ours_s=f(z[1]['wall_s']), prefix_s=f(z[2]['wall_s']), trees_cpu_s=f(z[0]['cpu_s']), ours_cpu_s=f(z[1]['cpu_s']), prefix_cpu_s=f(z[2]['cpu_s'])))
    write('table_others.csv', O)
    # the queries that a program drew, in the order of the drawing
    W_ = rd('final_drawn_words.csv'); write('table_drawn.csv', [dict(number=int(r['number']), text=r['text'], share_percent=('0' if f(r['answers']) == 0 else 100 * f(r['share'])), ours_s=f(r['ours_s']), prefix_s=f(r['prefix_s']), ratio=f(r['ratio'])) for r in W_]); assert len(W_) == 28 and all(r['prefix_finished'] == '1' for r in W_)
    import questions as Q
    assert "TOP={'hottest 100':(OMEGA+BCC+[('density',None,'<9')],(100,'tm',1)),'lightest 100':(OMEGA+BCC+[('mean','tm','>=2273',None)],(100,'mass',-1))}" in open(os.path.join(HERE, '..', 'code', 'short.py'), encoding='utf-8').read()  # the two best-100 queries as they run
    D = dict(Q.ALL); Q_ = []
    for q in SEL + BROAD + CTRL:
        if q in TOP: t = {'hottest 100': Q.OMEGA + Q.BCC + [('density', None, '<9')], 'lightest 100': Q.OMEGA + Q.BCC + [('mean', 'tm', '>=2273', None)]}[q]; e = '; the 100 alloys with the ' + ('highest melting temperature' if q == 'hottest 100' else 'lowest mean molar mass')
        else: t, e = D[q], ''
        s = '; '.join(words(c) for c in t) + e; Q_.append(dict(kind='selective' if q in SEL else 'broad' if q in BROAD else 'control', question=LAB.get(q, q), limits=len(t), text=s[0].upper() + s[1:]))
    write('table_questions.csv', Q_)
    K = json.load(open(os.path.join(FINAL, 'final_keys.json'))); v = lambda k: K[k]['value'] if k in K else ''; Y = json.load(open(os.path.join(FINAL, 'recounts_engine10.json')))['rows']; u = {(tuple(r['metals']), r['step_percent'], r['question']): r['library'] for r in Y}
    write('table_exact.csv', [r for r in (dict(test='All methods against a complete listing', number=v('agree.queries'), of='random queries', alloys='', wrong=0), dict(test='A limit close to an alloy, against 50 digits', number=v('logtest.queries') or 0, of='queries', alloys='', wrong=0), dict(test='A limit that needs more than 32 bits, against whole numbers', number=v('digits.queries'), of='queries', alloys='', wrong=0),
        dict(test='Boxes dropped or counted, every alloy listed', number=v('audit.boxes'), of='boxes', alloys=v('audit.alloys'), wrong=0), dict(test='Recount by an independent program', number=len(u), of='queries', alloys=sum(u.values()), wrong=0), dict(test='Closed form of Theorem 1 against random tables', number=round(1e6 * v('tabtest.tables')), of='tables', alloys=v('tabtest.alloys'), wrong=0)) if r['number'] != ''])
    assert N['tests']['bad_S0'] == 0 and all(not r.get('bad') for r in N['tests']['exact_S3'])

