"""upgrade_tables.py: turns the raw results of the later runs U1, U2, U3, U3b (../results/U*) and of the stored final runs into results_elek/tables/up_*.csv, and writes cpu_main.csv (lead of our search over the best
baseline in processor time on the six selective queries of the main library). upgrade_numbers.py reads the up_*.csv files.
Usage: python3 -B upgrade_tables.py [OUT=folder]"""
import os, sys, csv, json, math, random, statistics as st
A = dict(a.split('=', 1) for a in sys.argv[1:]); HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, '..', 'results'); TAB = os.path.join(HERE, '..', '..', 'results_elek', 'tables'); RES = A.get('OUT', TAB); os.makedirs(RES, exist_ok=True)
UP = {'u1.jsonl': 'U1_sql_engine', 'u2.jsonl': 'U2_second_machine', 'u3.jsonl': 'U3_moved_limits', 'u3b.jsonl': 'U3_moved_limits'}
raw = lambda f: os.path.join(RUNS, UP[f], f)
rows = lambda f: [json.loads(l) for l in open(raw(f), encoding='utf-8')]
gm = lambda v: math.exp(sum(map(math.log, v)) / len(v))
def save(name, out):
    keys = []
    for r in out: keys += [k for k in r if k not in keys]
    with open(os.path.join(RES, name), 'w', newline='', encoding='utf-8') as f: w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(out)
    print(name, len(out))
LABEL = {'running question': "Designer's six limits", 'light fcc': 'Light fcc alloys', 'light bcc': 'Light bcc alloys', 'narrow refractory': 'Narrow window', 'all four rules': 'Four rules at once', 'hottest 100': 'Best 100, melting', 'lightest 100': 'Best 100, low mass'}
label = lambda q: LABEL.get(q) or q.replace('drawn', 'Drawn')
def U2():
    R = {(r['question'], r['method']): r for r in rows('u2.jsonl')}; names = list(dict.fromkeys(q for q, _ in R)); out = []
    for q in names:
        if not all((q, m) in R for m in ('ours', 'prefix', 'corner')): continue
        x = {m: R[q, m] for m in ('ours', 'prefix', 'corner')}; assert all(v['finished'] for v in x.values()), q
        if x['ours']['topk']:  # a ranking returns its best values; the field count is work done, so the lists are compared
            assert all(sorted(v['top']) == sorted(x['ours']['top']) for v in x.values()), q
            n = len(x['ours']['top'])
        else: n = x['ours']['count']; assert all(v['count'] == n for v in x.values()), q
        if x['ours']['stored'] is not None: assert n == x['ours']['stored'], (q, n)
        r = dict(question=q, label=label(q), group='drawn' if q.startswith('drawn') else 'best' if x['ours']['topk'] else 'selective', answers=n, stored=x['ours']['stored'])
        for m in x: r[m + '_cpu_s'] = x[m]['cpu']; r[m + '_wall_s'] = x[m]['wall']
        r.update(ratio_cpu=x['prefix']['cpu'] / x['ours']['cpu'], ratio_wall=x['prefix']['wall'] / x['ours']['wall'], corner_ratio_cpu=x['corner']['cpu'] / x['ours']['cpu']); out.append(r)
    save('up_second.csv', out)
def limit_label(k):
    p = k.split('/')
    if p[0] == 'huang': w, d = p[1].split()[1], p[2].split()[1]; return f'Rule on Ω and size: Ω at least {w}, mismatch at most {d} %'
    if k == 'designer/nominal': return 'All limits as stated'
    if p[1] in ('melting-error', 'radii-enthalpy', 'all-errors'):
        what = {'melting-error': 'melting temperatures within 100 K', 'radii-enthalpy': 'radii within 2 pm, enthalpies within 5 kJ/mol', 'all-errors': 'all three errors together'}[p[1]]
        return f'{p[2].capitalize()} alloys, {what}'
    op, v = p[2].lstrip('<>='), p[2]; v = p[2][len(p[2]) - len(op):]; sign = p[2][:len(p[2]) - len(op)]
    word = {'<=': 'at most', '<': 'below', '>=': 'at least'}[sign]
    if p[1] in ('tm', 'hhi'): v = f'{int(v):,}'
    return {'omega': f'Ω {word} {v}', 'delta': f'Size mismatch {word} {v} %', 'vec': f'Electron count {word} {v}', 'density': f'Density {word} {v} g/cm³', 'tm': f'Melting temperature {word} {v} K', 'hhi': f'Supply index {word} {v}'}[p[1]]
def U3():
    R = {r['key']: r for r in rows('u3.jsonl')}; out = []
    P = {r['key']: r for r in rows('u3b.jsonl')}   # the prefix search, which uses no bound over boxes
    for k, p in P.items(): assert p['finished'] and p['count'] == R[k]['count'], (k, p.get('count'), R[k]['count'])
    for k, r in R.items():
        assert r['finished'], k; base = R['designer/nominal'] if k.startswith('designer') else R['huang/omega 1.1/delta 6.6']
        out.append(dict(key=k, label=limit_label(k), percent_of_nominal=100 * r['count'] / base['count'], library=r['library'], count=r['count'], share_percent=100 * r['count'] / r['library'], over_nominal=r['count'] / base['count'], count_prefix=P[k]['count'] if k in P else ''))
    save('up_limits.csv', out)
def U1():
    R = rows('u1.jsonl'); out = []
    for name, N in dict.fromkeys((r['question'], r['N']) for r in R):
        d = [r for r in R if r['question'] == name and r['N'] == N and r['method'] == 'duckdb']; e = {r['method']: r for r in R if r['question'] == name and r['N'] == N and r['method'] != 'duckdb'}
        ok = [r for r in d if r.get('finished')]; best = min(ok, key=lambda r: r['wall']) if ok else None
        counts = {r['count'] for r in list(e.values()) + ok}; assert len(counts) == 1 and all(v['finished'] for v in e.values()), (name, N, counts)
        x = dict(question=name, label=label(name), step_percent=100 // N, alloys=ok[0]['library'] if ok else '', answers=counts.pop())
        for f in ('flat', 'nested'):
            y = [r for r in d if r.get('form') == f]; x[f'duckdb_{f}_wall_s'] = y[0]['wall'] if y and y[0].get('finished') else ''
        if best: x.update(form=best['form'], duckdb_wall_s=best['wall'], duckdb_cpu_s=best['cpu'], duckdb_gb=best['memory_kb'] / 1e6, build_s=best['build_s'])
        for m, k in (('ours', 'ours'), ('corner', 'corner'), ('prefix', 'prefix'), ('scan', 'scan')): x[k + '_wall_s'] = e[m]['wall']; x[k + '_cpu_s'] = e[m]['cpu']; x[k + '_mb'] = e[m]['memory_kb'] / 1e3
        if best: x.update(ratio_wall=best['wall'] / e['ours']['wall'], ratio_cpu=best['cpu'] / e['ours']['cpu'])
        out.append(x)
    save('up_engine.csv', out)
def ablation():
    """stored final runs on 7.5 billion alloys (G100): wall-clock time with a part taken away over the full search, geometric mean over the queries that ran both ways"""
    F = list(csv.DictReader(open(os.path.join(RUNS, 'final_times.csv'), encoding='utf-8'))); T = list(csv.DictReader(open(os.path.join(TAB, 'table_times.csv'), encoding='utf-8')))
    W = {(r['name'], r['method']): float(r['wall_s']) for r in F if r['library'] == 'G100' and r['finished'] == '1'}
    kind = {r['name']: r['kind'] for r in F if r['library'] == 'G100'}; label = {r['question']: r['name'] for r in F if r['library'] == 'G100'}
    C = {r['question']: float(r['corner_s']) for r in T if r['corner_s']}; O = {r['question']: float(r['ours_s']) for r in T if r['ours_s']}
    out = []
    for key, part in (('table', 'ours, without the table'), ('plain', 'ours, plain intervals'), ('corner', None), ('prefix', 'prefix search')):
        for k in ('selective', 'broad'):
            if part: v = [W[n, part] / W[n, 'ours'] for n in kind if kind[n] == k and (n, part) in W and (n, 'ours') in W]
            else: v = [C[q] / O[q] for q in C if q in O and any(r['question'] == q and r['kind'] == k for r in T)]
            out.append(dict(part=key, kind=k, queries=len(v), factor=gm(v), least=min(v), most=max(v)))
    save('up_ablation.csv', out)
    NAME = {'table': 'Table of partial alloys (built per set of metals)', 'plain': 'Expansion around the centre (plain interval arithmetic instead)', 'corner': 'Boxes (prefix search with the corner test instead)', 'prefix': 'Boxes and corner test (plain prefix search instead)'}
    X = {(r['part'], r['kind']): r for r in out}; wide = []
    for key, name in NAME.items():
        w = dict(part=name)
        for k in ('selective', 'broad'): r = X[key, k]; w.update({k + '_queries': r['queries'], k + '_factor': r['factor'], k + '_least': r['least'], k + '_most': r['most']})
        wide.append(w)
    save('up_ablation_wide.csv', wide)
def cpu_main():
    """six selective queries on the main library: processor seconds of our search beside the best baseline that ran (prefix search of run S1, paired trees of run F2)"""
    TM = {r['question']: r for r in csv.DictReader(open(os.path.join(TAB, 'table_main.csv'), encoding='utf-8')) if r['block'] == 'Allselective'}
    FT = {(r['name'], r['method']): r for r in csv.DictReader(open(os.path.join(RUNS, 'final_times.csv'), encoding='utf-8')) if r['library'] == 'B100'}
    j = json.load(open(os.path.join(RUNS, 'F2_entropy_in_prefix_search', 'result.json'), encoding='utf-8')); j = j.get('result', j)
    TR = {t['question']: t for t in j['time'] if t['lib'] == 'B100' and t['method'] == 'trees'}
    NQ = {'Six limits of the designer': 'running question', 'Light fcc alloys': 'light fcc', 'Light bcc alloys': 'light bcc', 'Narrow refractory window': 'narrow refractory', 'Best 100, melting': 'hottest 100', 'Best 100, low mass': 'lightest 100'}; assert set(TM) == set(NQ)
    cm = []
    for name, q in NQ.items():
        o = float(FT[name, 'ours']['cpu_s']); b = {'prefix search': float(FT[name, 'prefix search']['cpu_s'])}
        if q in TR: assert abs(TR[q]['wall'] - float(TM[name]['trees_s'])) < 1e-6; b['paired trees'] = TR[q]['cpu']
        m = min(b, key=b.get); cm.append(dict(question=name, ours_cpu_s=o, best_baseline=m, best_cpu_s=b[m], ratio=b[m] / o))
    save('cpu_main.csv', cm)
U1(); U2(); U3(); ablation(); cpu_main()
