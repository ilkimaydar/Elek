# u3b.py: PLAN_UPGRADE addendum. The prefix search (no bound over boxes) counts four query files of U3 again.
import os, json, runlib, questions, mkquery
OUT = os.path.join(runlib.OUT_DIR, 'u3b.jsonl'); q = os.path.join(runlib.OUT_DIR, 'u3b.txt')
R = {r['key']: r for r in map(json.loads, open(os.path.join(runlib.OUT_DIR, 'u3.jsonl')))}
BASE = list(questions.RUNNING); _tab = mkquery.tab
done = set()
if os.path.exists(OUT):
    for l in open(OUT): done.add(json.loads(l)['key'])
def delta(v): return [('delta', None, f'<={v}') if c[0] == 'delta' else c for c in BASE]
for key, cons, shift, tables in (('designer/melting-error/certain', BASE, -100, None), ('designer/all-errors/certain', BASE, -100, ('all', 2, 5)), ('designer/delta/<=6.2', delta('6.2'), 0, None), ('designer/delta/<=7.0', delta('7.0'), 0, None)):
    if key in done: continue
    old = mkquery.P['tm']
    if shift: mkquery.tab = lambda name: _tab(name) + shift if name == 'MeltingT' else _tab(name); mkquery.P['tm'] = (_tab('MeltingT') + shift, 100)
    try: runlib.qfile(q, 'B100', cons, tables=tables)
    finally: mkquery.tab = _tab; mkquery.P['tm'] = old
    r = runlib.run(q, 'prefix', limit=900); r.update(key=key, ours_count=R[key]['count']); open(OUT, 'a').write(json.dumps(r) + '\n'); print(key, r.get('count'), R[key]['count'], r.get('wall'), r.get('text'), flush=True)
