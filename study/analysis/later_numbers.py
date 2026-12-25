"""Numbers that our texts print last: what a random sample sees in the time of our search, shares tested one by one and counted in whole boxes, paired trees, limits on the entropy (run F1_entropy_test). Usage, after make_tables.py and make_tables_2.py: python3 -B later_numbers.py OUT=folder"""
import csv, json, math, os, shutil, sys, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__)); A = dict(a.split('=', 1) for a in sys.argv[1:]); RUNS = os.path.join(HERE, '..', 'results'); TAB = os.path.join(HERE, '..', '..', 'results_elek', 'tables'); OUT = A.get('OUT', TAB)
at = lambda n: next(p for p in (os.path.join(d, n) for d in (OUT, RUNS, TAB)) if os.path.exists(p))      # a file of this folder of tables, of the runs, or of the stored tables
FOLDER = dict(S1='S1_main_library', S2='S2_drawn_and_all_methods', R1='R1_range_corner', R2='R2_paired_trees'); N = 2476989523008
R = {k: (lambda j: j.get('result', j))(json.load(open(f'{RUNS}/{FOLDER[k]}/result.json', encoding='utf-8'))) for k in ('S1', 'S2', 'R1', 'R2')}; rows, K = [], {}
def add(k, v, r, u, note, s='later_rows.csv'): K[k] = dict(value=v, round=r, unit=u, source='results_elek/tables/' + s, note=note, status='final')
def row(what, query, value, frm): rows.append(dict(what=what, query=query, value=value, computed_from=frm)); return value
O = {t['question']: t for t in R['S1']['time'] if t['lib'] == 'B100' and t['method'] == 'ours'}; SC = {t['question']: t for t in R['S2']['time'] if t['lib'] == 'G100' and t['method'] == 'scan K'}; BR = {'omega rule': 'size', 'Omega and fcc': 'fcc', 'Omega and bcc': 'bcc'}
SEL = ('running question', 'light fcc', 'light bcc', 'narrow refractory', 'hottest 100', 'lightest 100')
# M01: a random sample at the rate of the scan in the time of our search
v = {q: row('share of the main library that a sample sees in the time of our search', q, SC[q]['library'] / st.median(SC[q]['walls']) * st.median(O[q]['walls']) / N, 'S1, S2') for q in (*SEL, *BR)}
add('sample.broad.min', min(v[q] for q in BR), 'pct0', 'fraction', 'three broad rules on the main library, smallest'); add('sample.broad.max', max(v[q] for q in BR), 'pct0', 'fraction', 'largest'); assert abs(max(v[q] for q in SEL) / json.load(open(at('final_keys.json')))['sample.max']['value'] - 1) < 1e-9
# M06: alloys that our search tests one by one, and those that it counts in whole boxes
add('alone.designer', row('share tested one by one', 'running question', O['running question']['candidates_evaluated'] / N, 'S1'), 'pct1', 'fraction', "designer's query on the main library")
w = {q: row('share tested one by one', q, O[q]['candidates_evaluated'] / N, 'S1') for q in BR}; c = {q: row('share counted in whole boxes', q, O[q]['counted_in_blocks'] / N, 'S1') for q in BR}
add('alone.broad.min', min(w.values()), 'pct0', 'fraction', 'three broad rules on the main library, smallest'); add('alone.broad.max', max(w.values()), 'pct0', 'fraction', 'largest')
for q, k in BR.items(): add(f'alone.{k}', w[q], 'pct1', 'fraction', f'{q}, main library'); add(f'whole.{k}', c[q], 'pct1', 'fraction', f'{q}, counted in whole boxes')
# M03, M04: paired trees
T = {}
for j in ('R1', 'R2'):
    for t in R[j]['time'] + R[j]['trees']: T.setdefault((t['lib'], t['question'], t['method']), t)
v = [row('processor time of the paired trees over ours, usual range, 40 metals', q, T['B100R', q, 'paired trees']['cpu'] / T['B100R', q, 'ours']['cpu'], 'R1, R2') for q in SEL[:4]]; add('trees.range.cpu.floor', math.floor(min(v)), 'word', 'ratio', 'smallest of four queries, rounded down')
v = [row('share of the wall-clock time in which the paired trees are built, main library', q, T['B100', q, 'paired trees']['wall_build'] / T['B100', q, 'paired trees']['wall'], 'R1, R2') for q in SEL[:4]]; add('trees.build.min', min(v), 'pct0', 'fraction', 'four selective counts, smallest'); add('trees.build.max', max(v), 'pct0', 'fraction', 'largest')
# L08: three more broad rules in the usual range
for q, k in (('enthalpy window', 'window'), ('mismatch only', 'size'), ('Lambda rule', 'lambda')):
    for m in ('ours', 'corner'): add(f'range.{k}.{m}', row('seconds, 40 metals in the usual range, ' + m, q, T['B100R', q, m]['wall'], 'R2'), '.0f', 's', q)
# the factor of the boxes from the cells of Table 3 (two sessions)
M = [r for r in csv.DictReader(open(at('table_main.csv'), encoding='utf-8')) if r['block'] == 'Allselective']; v = [row('corner test over ours by the cells of table_main.csv', r['question'], float(r['corner_s']) / float(r['ours_s']), 'table_main.csv') for r in M]; assert len(v) == 6
add('boxes.cells.min', min(v), '.1f', 'ratio', 'our time from the first session, corner test from a later one, smallest', 'table_main.csv'); add('boxes.cells.max', max(v), '.0f', 'ratio', 'largest', 'table_main.csv')
# M02: limits on the entropy
D = list(csv.DictReader(open(at('table_drawn.csv'), encoding='utf-8'))); E = [r for r in D if 'entropy' in r['text'].lower()]; add('drawn.ent.n', len(E), 'd', 'queries', 'drawn queries with a limit on the entropy', 'table_drawn.csv'); assert max(D, key=lambda r: float(r['ratio']))['number'] == '10' and '10' in [r['number'] for r in E]
shutil.copyfile(RUNS + '/F1_entropy_test/result.json', OUT + '/prefix_entropy.json'); F = {r['question']: r for r in json.load(open(OUT + '/prefix_entropy.json'))['rows']}; g = {q: row('processor seconds of the prefix search without over with the entropy test, small library', q, r['prefix']['cpu'] / r['prefix_with_entropy_test']['cpu'], 'F1') for q, r in F.items()}
add('enttest.control', g['high entropy'], '.1f', 'ratio', 'control High entropy', 'prefix_entropy.json'); add('enttest.drawn', g['drawn 10'], '.1f', 'ratio', 'drawn query 10', 'prefix_entropy.json'); o = [g[q] for q in F if q not in ('high entropy', 'drawn 10')]; add('enttest.other.min', min(o), '.1f', 'ratio', 'the four other queries with a limit on the entropy, smallest', 'prefix_entropy.json'); add('enttest.other.max', max(o), '.1f', 'ratio', 'largest', 'prefix_entropy.json')
add('enttest.control.ours', row('processor seconds of our search over the prefix search with the entropy test', 'high entropy', F['high entropy']['ours']['cpu'] / F['high entropy']['prefix_with_entropy_test']['cpu'], 'F1'), '.1f', 'ratio', 'control High entropy, our search over the prefix search with the test', 'prefix_entropy.json')
add('enttest.drawn.ours', row('processor seconds of the prefix search with the entropy test over ours', 'drawn 10', F['drawn 10']['prefix_with_entropy_test']['cpu'] / F['drawn 10']['ours']['cpu'], 'F1'), '.0f', 'ratio', 'drawn query 10, prefix search with the test over ours', 'prefix_entropy.json')
add('enttest.drawn.before', row('processor seconds of the prefix search without the test over ours', 'drawn 10', F['drawn 10']['prefix']['cpu'] / F['drawn 10']['ours']['cpu'], 'F1'), '.0f', 'ratio', 'drawn query 10, prefix search without the test over ours', 'prefix_entropy.json')
with open(OUT + '/later_rows.csv', 'w', newline='', encoding='utf-8') as h: x = csv.DictWriter(h, list(rows[0])); x.writeheader(); x.writerows(rows)
json.dump(K, open(OUT + '/later_numbers.json', 'w'), indent=1); [print(f'{k:24s}', e['value'], e['round']) for k, e in K.items()]
