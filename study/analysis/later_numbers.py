"""Numbers that our texts print last: what a random sample sees in the time of our search, shares tested one by one and counted in whole boxes, broad rules in the usual range. Usage, after make_tables.py and make_tables_2.py: python3 -B later_numbers.py OUT=folder"""
import csv, json, math, os, sys, statistics as st
A = dict(a.split('=', 1) for a in sys.argv[1:]); HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, '..', 'results'); FIRST = os.path.join(RUNS, 'first_session')
TAB = os.path.join(HERE, '..', '..', 'results_elek', 'tables'); RES = A.get('OUT', TAB); FOLDER = dict(S0='S0_tests', S1='S1_main_library', S2='S2_drawn_and_all_methods', S3='S3_counts', R1='R1_range_corner', R2='R2_paired_trees', F2='F2_entropy_in_prefix_search', F3='F3_drawn_with_paired_trees', S4='S4_recount_full', S5='S5_scan_full')
at = lambda n: next(p for p in (os.path.join(d, n) for d in (RES, RUNS, TAB)) if os.path.exists(p))      # a file of this folder of tables, of the runs, or of the stored tables
N = 2476989523008
R = {k: (lambda j: j.get('result', j))(json.load(open(f'{RUNS}/{FOLDER[k]}/result.json', encoding='utf-8'))) for k in ('S1', 'S2', 'R1', 'R2')}; rows, K = [], {}
def add(k, v, r, u, note, s='later_rows.csv'): K[k] = dict(value=v, round=r, unit=u, source='results_elek/tables/' + s, note=note, status='final')
def row(what, query, value, frm): rows.append(dict(what=what, query=query, value=value, computed_from=frm)); return value
O = {t['question']: t for t in R['S1']['time'] if t['lib'] == 'B100' and t['method'] == 'ours'}; SC = {t['question']: t for t in R['S2']['time'] if t['lib'] == 'G100' and t['method'] == 'scan K'}; BR = {'omega rule': 'size', 'Omega and fcc': 'fcc', 'Omega and bcc': 'bcc'}
SEL = ('running question', 'light fcc', 'light bcc', 'narrow refractory', 'hottest 100', 'lightest 100')
# M01: a random sample at the rate of the scan in the time of our search
v = {q: row('share of the main library that a sample sees in the time of our search', q, SC[q]['library'] / st.median(SC[q]['walls']) * st.median(O[q]['walls']) / N, 'S1, S2') for q in (*SEL, *BR)}
add('sample.broad.min', min(v[q] for q in BR), 'pct0', 'fraction', 'three broad rules on the main library, smallest'); add('sample.broad.max', max(v[q] for q in BR), 'pct0', 'fraction', 'largest')
# M06: alloys that our search tests one by one, and those that it counts in whole boxes
add('alone.designer', row('share tested one by one', 'running question', O['running question']['candidates_evaluated'] / N, 'S1'), 'pct1', 'fraction', "designer's query on the main library")
w = {q: row('share tested one by one', q, O[q]['candidates_evaluated'] / N, 'S1') for q in BR}; c = {q: row('share counted in whole boxes', q, O[q]['counted_in_blocks'] / N, 'S1') for q in BR}
add('alone.broad.min', min(w.values()), 'pct0', 'fraction', 'three broad rules on the main library, smallest'); add('alone.broad.max', max(w.values()), 'pct0', 'fraction', 'largest')
for q, k in BR.items(): add(f'alone.{k}', w[q], 'pct1', 'fraction', f'{q}, main library'); add(f'whole.{k}', c[q], 'pct1', 'fraction', f'{q}, counted in whole boxes')
# runs R1 and R2
T = {}
for j in ('R1', 'R2'):
    for t in R[j]['time'] + R[j]['trees']: T.setdefault((t['lib'], t['question'], t['method']), t)
# L08: three more broad rules in the usual range
for q, k in (('enthalpy window', 'window'), ('mismatch only', 'size'), ('Lambda rule', 'lambda')):
    for m in ('ours', 'corner'): add(f'range.{k}.{m}', row('seconds, 40 metals in the usual range, ' + m, q, T['B100R', q, m]['wall'], 'R2'), '.0f', 's', q)
# M02: limits on the entropy
D = list(csv.DictReader(open(at('table_drawn.csv'), encoding='utf-8'))); E = [r for r in D if 'entropy' in r['text'].lower()]; add('drawn.ent.n', len(E), 'd', 'queries', 'drawn queries with a limit on the entropy', 'table_drawn.csv')
with open(RES + '/later_rows.csv', 'w', newline='', encoding='utf-8') as h: x = csv.DictWriter(h, list(rows[0])); x.writeheader(); x.writerows(rows)
json.dump(K, open(RES + '/later_numbers.json', 'w'), indent=1); [print(f'{k:24s}', e['value'], e['round']) for k, e in K.items()]
