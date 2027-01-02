"""upgrade_numbers.py: the single numbers that our texts print for the later runs U1, U2 and U3, read from results_elek/tables/up_*.csv (upgrade_tables.py) and from stored results of the main runs; writes up_numbers.json.
Usage, after upgrade_tables.py: python3 -B upgrade_numbers.py [OUT=folder]"""
import csv, json, math, os, random, sys
A = dict(a.split('=', 1) for a in sys.argv[1:]); HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, '..', 'results'); TAB = os.path.join(HERE, '..', '..', 'results_elek', 'tables'); RES = A.get('OUT', TAB); os.makedirs(RES, exist_ok=True)
at = lambda n: os.path.join(RUNS if n.startswith('final_') else TAB if n.startswith('table_') else RES, n)      # stored final runs, stored tables, or the up_*.csv of this call
read = lambda n: list(csv.DictReader(open(at(n), encoding='utf-8')))
K = {}
def add_(k, v, r, u, f): K[k] = dict(value=v, round=r, unit=u, source=os.path.relpath(at(f), os.path.join(HERE, '..', '..')) if f.startswith(('final_', 'table_')) else 'results_elek/tables/' + f)
gm_ = lambda v: math.exp(sum(map(math.log, v)) / len(v))
# U2: drawn queries on a second processor
F_ = 'up_second.csv'; X_ = read(F_); D_ = [r for r in X_ if r['group'] == 'drawn']; cpu_ = [float(r['ratio_cpu']) for r in D_]; wall_ = [float(r['ratio_wall']) for r in D_]; cor_ = [float(r['corner_ratio_cpu']) for r in D_]
rnd_ = random.Random(1); boot_ = sorted(gm_([cpu_[rnd_.randrange(len(cpu_))] for _ in cpu_]) for _ in range(10000))
add_('up.second.n', len(D_), 'd', 'queries', F_); add_('up.second.wins', sum(v > 1 for v in cpu_), 'd', 'queries', F_); add_('up.second.gm', gm_(cpu_), '.1f', 'ratio', F_); add_('up.second.lo', boot_[249], '.1f', 'ratio', F_); add_('up.second.hi', boot_[9749], '.1f', 'ratio', F_)
add_('up.second.min', min(cpu_), '.1f', 'ratio', F_); add_('up.second.max', max(cpu_), '.0f', 'ratio', F_); add_('up.second.wall.gm', gm_(wall_), '.1f', 'ratio', F_); add_('up.second.corner.wins', sum(v > 1 for v in cor_), 'd', 'queries', F_); add_('up.second.corner.gm', gm_(cor_), '.1f', 'ratio', F_); add_('up.second.corner.min', min(cor_), '.1f', 'ratio', F_)
S_ = [float(r['ratio_cpu']) for r in X_ if r['group'] != 'drawn']; add_('up.second.own.n', len(S_), 'd', 'queries', F_); add_('up.second.own.min', min(S_), '.1f', 'ratio', F_); add_('up.second.own.max', max(S_), '.0f', 'ratio', F_)
O_ = read('final_drawn.csv'); assert len(O_) == len(D_); add_('up.second.stored.cpu', gm_([float(r['prefix_cpu_s']) / float(r['ours_cpu_s']) for r in O_]), '.1f', 'ratio', 'final_drawn.csv'); add_('up.second.stored.wall', gm_([float(r['prefix_s']) / float(r['ours_s']) for r in O_]), '.1f', 'ratio', 'final_drawn.csv')
# U3: the limits moved one at a time, and errors in the melting temperatures
F_ = 'up_limits.csv'; L_ = {r['key']: r for r in read(F_)}; q_ = lambda k: float(L_[k]['over_nominal'])
assert int(L_['designer/nominal']['count']) == json.load(open(os.path.join(RUNS, 'S4_recount_full', 'result.json'), encoding='utf-8'))['result']['total']['answers']
add_('up.lim.size.down', 1 - q_('designer/delta/<=6.2'), 'pct0', 'fraction', F_); add_('up.lim.size.up', q_('designer/delta/<=7.0') - 1, 'pct0', 'fraction', F_)
add_('up.lim.melt.more', q_('designer/tm/>=2173') - 1, 'pct0', 'fraction', F_); add_('up.lim.melt.less', 1 - q_('designer/tm/>=2373'), 'pct0', 'fraction', F_)
add_('up.lim.dens.less', 1 - q_('designer/density/<8.5'), 'pct0', 'fraction', F_); add_('up.lim.dens.more', q_('designer/density/<9.5') - 1, 'pct0', 'fraction', F_)
add_('up.lim.small', max(abs(q_(k) - 1) for k in L_ if k.startswith(('designer/omega/', 'designer/vec/'))), 'pct1', 'fraction', F_)
ks_ = lambda p: sorted(float(k.split('<=')[1]) for k in L_ if k.startswith(p)); d_ = ks_('designer/delta/<='); assert len(d_) == 3 and round(d_[0] + d_[-1], 2) == 13.2
add_('up.lim.step', (d_[-1] - d_[0]) / 2, '.1f', 'percent', F_)
# the selective queries: those timed on the main library (table_main.csv) and all of them (final_times.csv, small library)
n_t = sum(r['block'] == 'Allselective' for r in read('table_main.csv')); n_a = len({r['name'] for r in read('final_times.csv') if r['kind'] == 'selective' and r['library'] == 'G100'}); assert (n_t, n_a) == (6, 7)
add_('up.sel.timed', n_t, 'word', 'queries', 'table_main.csv'); add_('up.sel.n', n_a, 'word', 'queries', 'final_times.csv')
# referee of 2027-01-01 (second report, M4): the counts under a moved density or melting limit, as shares of the nominal count, and the steps
y_ = sorted(float(k.split('<')[1]) for k in L_ if k.startswith('designer/density/<')); assert y_ == [8.5, 9.5]; add_('up.lim.dens.step', (y_[-1] - y_[0]) / 2, '.1f', 'g/cm3', F_)
y_ = sorted(int(k.split('>=')[1]) for k in L_ if k.startswith('designer/tm/>=')); assert y_ == [2173, 2223, 2323, 2373]; add_('up.lim.melt.step', (y_[-1] - y_[0]) // 2, 'd', 'K', F_)
add_('up.lim.dens.lo', q_('designer/density/<8.5'), 'pct0', 'fraction', F_); add_('up.lim.dens.hi', q_('designer/density/<9.5'), 'pct0', 'fraction', F_)
add_('up.lim.melt.lo', q_('designer/tm/>=2373'), 'pct0', 'fraction', F_); add_('up.lim.melt.hi', q_('designer/tm/>=2173'), 'pct0', 'fraction', F_)
o_ = sorted(float(k.split('>=')[1]) for k in L_ if k.startswith('designer/omega/>=')); assert len(o_) == 2; add_('up.lim.omega.step', (o_[1] - o_[0]) / 2, '.1f', 'ratio', F_)
e_ = sorted(float(k.split('<')[1]) for k in L_ if k.startswith('designer/vec/<') and '=' not in k); assert len(e_) == 2; add_('up.lim.vec.lo', e_[0], '.1f', 'electrons', F_); add_('up.lim.vec.hi', e_[1], '.1f', 'electrons', F_)
import re as re_
add_('up.melt.eps', int(re_.search(r'within (\d+) K', L_['designer/melting-error/certain']['label']).group(1)), 'd', 'K', F_)
add_('up.lim.huang.size', 1 - q_('huang/omega 1.1/delta 6.2'), 'pct0', 'fraction', F_); add_('up.lim.huang.omega', max(abs(q_(f'huang/omega {w}/delta 6.6') - 1) for w in ('1.0', '1.2')), 'pct0', 'fraction', F_)
add_('up.melt.certain', q_('designer/melting-error/certain'), 'pct0', 'fraction', F_); add_('up.melt.possible', q_('designer/melting-error/possible'), '.1f', 'ratio', F_)
add_('up.three.certain', q_('designer/all-errors/certain'), 'pct0', 'fraction', F_); add_('up.three.possible', q_('designer/all-errors/possible'), '.1f', 'ratio', F_)
# U1: an SQL engine that computes every row, and the search on the same machine
F_ = 'up_engine.csv'; E_ = read(F_); C_ = [r for r in E_ if r['step_percent'] == '2']; B_ = [r for r in E_ if r['step_percent'] == '1']; assert len(C_) == 5 and len(B_) == 1
ra_ = [float(r['ratio_wall']) for r in C_]; add_('up.engine.ratio.min', min(ra_), 'sig2', 'ratio', F_); add_('up.engine.ratio.max', max(ra_), 'sig2', 'ratio', F_)
add_('up.engine.big.ratio', float(B_[0]['ratio_wall']), 'sig2', 'ratio', F_); add_('up.engine.big.duck', float(B_[0]['duckdb_wall_s']), '.0f', 's', F_); add_('up.engine.big.ours', float(B_[0]['ours_wall_s']), '.3f', 's', F_)
assert all(float(r['corner_wall_s']) < float(r['ours_wall_s']) for r in C_)
add_('up.engine.corner.faster', sum(float(r['corner_wall_s']) < float(r['ours_wall_s']) for r in C_), 'word', 'queries', F_); add_('up.engine.prefix.faster', sum(float(r['prefix_wall_s']) < float(r['ours_wall_s']) for r in C_), 'word', 'queries', F_)
add_('up.engine.memory', max(float(r['duckdb_gb']) for r in E_), '.1f', 'GB', F_); add_('up.engine.ours.memory', max(float(r['ours_mb']) for r in E_), '.0f', 'MB', F_)
add_('up.engine.slowest', max(float(r['ours_wall_s']) for r in C_), '.2f', 's', F_)
add_('up.lim.size.max', max(1 - float(L_['designer/delta/<=6.2']['over_nominal']), float(L_['designer/delta/<=7.0']['over_nominal']) - 1), 'pct0', 'fraction', 'up_limits.csv')
json.dump(K, open(os.path.join(RES, 'up_numbers.json'), 'w'), indent=1); print(len(K), 'numbers')
