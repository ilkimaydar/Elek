# u3.py: PLAN_UPGRADE U3. Counts of the designer's query (2.48 trillion) and of the rule on Omega and size (library of Huang et al.) as one limit at a time moves. Counts only.
import os, json, runlib, questions
OUT = os.path.join(runlib.OUT_DIR, 'u3.jsonl'); q = os.path.join(runlib.OUT_DIR, 'u3.txt')
BASE = {'omega': ('omega', '>=1.1'), 'delta': ('delta', None, '<=6.6'), 'vec': ('mean', 'vec', None, '<6.87'), 'density': ('density', None, '<9'), 'tm': ('mean', 'tm', '>=2273', None), 'hhi': ('hhi', '<=4500')}
assert list(BASE.values()) == questions.RUNNING
MOVES = {'omega': [('omega', '>=1.0'), ('omega', '>=1.2')], 'delta': [('delta', None, f'<={v}') for v in ('6.2', '6.5', '7.0')],
         'vec': [('mean', 'vec', None, v) for v in ('<6.8', '<=6.87', '<7.0')], 'density': [('density', None, v) for v in ('<8.5', '<9.5')],
         'tm': [('mean', 'tm', f'>={v}', None) for v in (2173, 2223, 2323, 2373)], 'hhi': [('hhi', f'<={v}') for v in (4000, 5000)]}
done = set()
if os.path.exists(OUT):
    for l in open(OUT): j = json.loads(l); done.add(j['key'])
def go(key, lib, cons, **kw):  # kw goes to runlib.qfile
    if key in done: return
    runlib.qfile(q, lib, cons, **kw); r = runlib.run(q, 'ours', limit=600); r.update(key=key, library_name=lib, limits=[list(c) for c in cons])
    open(OUT, 'a').write(json.dumps(r) + '\n'); print(key, r.get('count'), r.get('wall'), flush=True)
go('designer/nominal', 'B100', list(BASE.values()))
for name, vs in MOVES.items():
    for v in vs: go(f'designer/{name}/{v[-1] or v[-2]}', 'B100', [v if k == name else c for k, c in BASE.items()])
H = dict(span=(5, 35), names=questions.H15)
for d in ('6.2', '6.5', '6.6', '7.0'):
    for w in ('1.0', '1.1', '1.2'): go(f'huang/omega {w}/delta {d}', 'H6', [('omega', f'>={w}'), ('delta', None, f'<={d}')], **H)
# addendum of the plan: errors of 100 K in every melting temperature (certain: all lowered; possible: all raised), alone and with 2 pm and 5 kJ/mol
import mkquery
_tab = mkquery.tab
def run_shift(d, tables, key):
    if key in done: return
    mkquery.tab = lambda name: _tab(name) + d if name == 'MeltingT' else _tab(name); old = mkquery.P['tm']; mkquery.P['tm'] = (_tab('MeltingT') + d, 100)
    try: go(key, 'B100', list(BASE.values()), tables=tables)
    finally: mkquery.tab = _tab; mkquery.P['tm'] = old
run_shift(-100, None, 'designer/melting-error/certain'); run_shift(100, None, 'designer/melting-error/possible')
run_shift(0, ('all', 2, 5), 'designer/radii-enthalpy/certain'); run_shift(-100, ('all', 2, 5), 'designer/all-errors/certain'); run_shift(100, ('some', 2, 5), 'designer/all-errors/possible')
