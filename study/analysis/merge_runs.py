"""Final files of the runs: a row comes from the newest session that measured it with all methods that the row shows, so the cells that F2 and F3 measured again replace those of S1 and S2; then final_tables.py and final_keys.py run on them.
The final files of the first session stand in ../results/first_session, the merged ones in ../results. Usage: python3 -B merge_runs.py [OUT=folder]"""
import csv, json, math, os, shutil, statistics as st, subprocess, sys, tempfile
import numpy as np
A = dict(a.split('=', 1) for a in sys.argv[1:]); HERE = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(HERE, '..', 'results'); FIRST = L + '/first_session'; OUT = A.get('OUT', os.path.join(HERE, '..', '..', 'results_elek', 'merged')); FOLDER = dict(S0='S0_tests', S1='S1_main_library', S2='S2_drawn_and_all_methods', S3='S3_counts', R1='R1_range_corner', R2='R2_paired_trees', F2='F2_entropy_in_prefix_search', F3='F3_drawn_with_paired_trees', S4='S4_recount_full', S5='S5_scan_full'); os.makedirs(OUT, exist_ok=True); PY = [sys.executable, '-B']
load = lambda p: json.load(open(p + '/result.json', encoding='utf-8')); F2, F3 = load(A.get('F2', L + '/' + FOLDER['F2'])), load(A.get('F3', L + '/' + FOLDER['F3']))
NAME = {'ours': 'ours', 'prefix': 'prefix K', 'scan': 'scan K', 'trees': 'ideas C', 'plain': 'ours, plain intervals'}; NEW = {}
for j in (F2, F3):
    if j is None: continue
    r = j['result']; assert j['return_code'] == 0 and not r.get('disagree') and not r.get('failed') and r['env']['cpu'] == ['AMD EPYC 7B12'] and r['threads'] == 8 and r.get('compared')
    for t in r['time']:
        if t.get('finished', 1) and 'error' not in t: NEW[t['lib'], t['question'], t['method']] = t
drawn = sorted({q for l, q, _ in NEW if l == 'M100' and q.startswith('450180062/')}, key=lambda q: int(q.split('/')[1].split()[0])); ALL = len(drawn) == 28 and all(('M100', q, m) in NEW for q in drawn for m in ('ours', 'prefix', 'corner', 'trees'))
ENT = [q for q in drawn if "'entropy'" in q]; assert len(ENT) == 11; use = drawn if ALL else ENT; print('drawn queries taken from the new runs:', len(use), '| all 28 with the paired trees:', ALL)
tmp = tempfile.mkdtemp(prefix='f2_merge_')
for n in ('S0', 'S1', 'S2', 'S3'):
    j = load(f'{L}/{FOLDER[n]}'); r = j.get('result', j); k = 0
    if n in ('S1', 'S2'):
        for i, t in enumerate(r['time']):
            for a, b in NAME.items():
                c = NEW.get((t['lib'], t['question'], a))
                if b == t['method'] and c and (t['lib'], t['question'], 'ours') in NEW: r['time'][i] = {**t, **c, 'method': b, 'tables': t.get('tables')}; assert t.get('best') or t['count'] == c['count']; k += 1
        have = {(t['lib'], t['question'], t['method']) for t in r['time']}
        for (l, q, a), c in NEW.items():                                                       # methods that did not run there before
            if a not in NAME or (l, q, NAME[a]) in have or (l, q, 'ours') not in have or l == 'B100' and a == 'trees': continue  # paired trees on the main library: f2_tables.py
            r['time'].append({**c, 'method': NAME[a], 'tables': None}); k += 1
        old = [t for t in r['time'] if t['method'] == 'ideas A' and (t['lib'], t['question'], 'trees') in NEW]; r['time'] = [t for t in r['time'] if t not in old]; k += len(old)  # the same trees with the other weight of the pair coordinates, older session
        if n == 'S1': [r['time'].append({**c, 'method': NAME[a], 'tables': None}) for (l, q, a), c in NEW.items() if (l, q) == ('B100', 'high entropy') and a in NAME]
        for i, t in enumerate(r.get('drawn', [])):
            a = {v: z for z, v in NAME.items()}[t['method']]
            if t['question'] in use: c = NEW['M100', t['question'], a]; assert c['count'] == t['count']; r['drawn'][i] = {**t, **c, 'method': t['method']}; k += 1
    os.makedirs(f'{tmp}/{n}'); json.dump(j, open(f'{tmp}/{n}/result.json', 'w')); print(n, 'cells replaced or added:', k)
for f in ('queries_asked.jsonl', 'recounts_engine10.json', 'pair_recount.json', 'final_questions.csv'): shutil.copyfile(f'{L}/{f}', f'{OUT}/{f}')
subprocess.run(PY + [HERE + '/final_tables.py', *(f'{n}={tmp}/{n}' for n in ('S0', 'S1', 'S2', 'S3')), 'OUT=' + OUT], check=True, stdout=open(OUT + '/final_tables.log', 'w'))
# drawn queries: the better of prefix search and paired trees
rd = lambda p: list(csv.DictReader(open(p, encoding='utf-8')))
def wr(p, rows):
    with open(p, 'w', newline='', encoding='utf-8') as h: w = csv.DictWriter(h, list(rows[0])); w.writeheader(); w.writerows(rows)
D = rd(OUT + '/final_drawn.csv'); assert len(D) == 28
for r in D:
    q = next((q for q in use if q.split(' ', 1)[1] == r['question']), None); t = NEW.get(('M100', q, 'trees')) if q else None; r['trees_s'] = t['wall'] if t else ''; r['trees_cpu_s'] = t['cpu'] if t else ''; b = min([(float(r['prefix_s']), 'prefix search')] + ([(t['wall'], 'paired trees')] if t and ALL else [])); r['best_baseline'], r['ratio'] = b[1], b[0] / float(r['ours_s']); r['prefix_ratio'] = float(r['prefix_s']) / float(r['ours_s'])
wr(OUT + '/final_drawn.csv', D); W = rd(FIRST + '/final_drawn_words.csv')
for a, b in zip(W, D):
    assert a['question'] == b['question'] if 'question' in a else a['number'] == b['number']
    for k in a:
        if k in b and k not in ('number', 'question', 'text'): a[k] = b[k]
wr(OUT + '/final_drawn_words.csv', W)
def law(rows):  # the function of short.py, unchanged: ratio = a share^b over the queries with answers, interval from 2,000 resamples of the queries
    x = np.array([math.log10(s) for s, _ in rows if s > 0]); y = np.array([math.log10(v) for s, v in rows if s > 0]); g = np.random.default_rng(1); at = [-1, -2, -3, -4, -5, -6]; f = lambda i: np.polyval(np.polyfit(x[i], y[i], 1), at); z = f(np.arange(len(x))); w = []
    while len(w) < 2000:
        i = g.integers(0, len(x), len(x))
        if len(set(i)) > 3: w.append(f(i))
    w = np.percentile(np.array(w), [2.5, 97.5], 0); b = np.polyfit(x, y, 1)
    return dict(lib='M100', questions=len(rows), with_answers=len(x), slope=float(b[0]), factor=float(10 ** b[1]), r=float(np.corrcoef(x, y)[0, 1]), smallest_share=float(10 ** x.min()), fitted={f'1e{a}': [float(10 ** p), float(10 ** q_), float(10 ** u)] for a, p, q_, u in zip(at, z, w[0], w[1])}, median=float(st.median(v for _, v in rows)), below_one=sum(v < 1 for _, v in rows))
O, N = json.load(open(FIRST + '/final_numbers.json')), json.load(open(OUT + '/final_numbers.json')); R = [float(r['ratio']) for r in D]; S = [float(r['share']) for r in D]
old = law([(float(r['share']), float(r['ratio'])) for r in rd(FIRST + '/final_drawn.csv')]); assert abs(old['fitted']['1e-3'][0] / O['law']['fitted']['1e-3'][0] - 1) < 1e-9 and abs(old['fitted']['1e-3'][1] / O['law']['fitted']['1e-3'][1] - 1) < 1e-6  # the same function gives the stored line of the first session
N['law'] = dict(law(list(zip(S, R))), narrow=sum(0 < s <= .01 for s in S), asked=28); N['law_of_the_plan'] = O['law']; N['S-R5a'] = O['S-R5a']; N['S-R9_first_session'] = O['S-R9']; N['S-R10'] = O['S-R10']; shutil.copyfile(FIRST + '/final_certain_cost.csv', OUT + '/final_certain_cost.csv')
N['drawn'] = dict(asked=28, with_answers=sum(s > 0 for s in S), more_than_one_percent=sum(s > .01 for s in S), median_ratio=st.median(R), smallest=min(R), largest=max(R), empty=[r for r, s in zip(R, S) if not s], longest_ours_s=max(float(r['ours_s']) for r in D), longest_prefix_s=max(float(r['prefix_s']) for r in D), best_baseline={b: sum(r['best_baseline'] == b for r in D) for b in ('prefix search', 'paired trees')})
N['new_runs'] = {n: {k: j[k] for k in ('job', 'started_utc', 'machine', 'return_code', 'seconds', 'archive_sha256')} for n, j in (('F2', F2), ('F3', F3)) if j}; N['merged'] = dict(drawn_from_the_new_runs=len(use), trees_on_all_28=ALL); json.dump(N, open(OUT + '/final_numbers.json', 'w'), indent=1)
[shutil.copytree(f'{L}/{FOLDER[n]}', f'{OUT}/{FOLDER[n]}', dirs_exist_ok=True) for n in ('S4', 'S5')]      # final_keys.py reads them beside the final files
subprocess.run(PY + [HERE + '/final_keys.py', 'RESULTS=' + OUT], check=True, stdout=open(OUT + '/final_keys.log', 'w')); shutil.rmtree(tmp)
a, b = json.load(open(FIRST + '/final_keys.json')), json.load(open(OUT + '/final_keys.json')); print('keys', len(a), len(b), 'missing now', [k for k in a if k not in b]); print('changed:', {k: (round(a[k]['value'], 3), round(b[k]['value'], 3)) for k in b if k in a and a[k]['value'] != b[k]['value'] and isinstance(b[k]['value'], (int, float))})
