# u2.py: PLAN_UPGRADE U2. The 28 drawn queries (limits read from study/results/final_drawn.csv) and the seven selective queries, 127 billion alloys of 23 metals; ours, prefix, corner interleaved.
import os, sys, csv, ast, json
import runlib, questions
OUT = os.path.join(runlib.OUT_DIR, 'u2.jsonl'); q = os.path.join(runlib.OUT_DIR, 'u2.txt')
OMEGA, BCC = questions.OMEGA, questions.BCC
TOP = {'hottest 100': (OMEGA + BCC + [('density', None, '<9')], (100, 'tm', 1)), 'lightest 100': (OMEGA + BCC + [('mean', 'tm', '>=2273', None)], (100, 'mass', -1))}
work = []
for r in csv.DictReader(open(os.path.join(runlib.STUDY, 'results', 'final_drawn.csv'), encoding='utf-8')):
    work.append((f"drawn {r['number']}", [ast.literal_eval(x) for x in r['question'].split(' & ')], None, int(float(r['answers']))))
for name, cons in questions.DESIGN.items(): work.append((name, cons, None, None))
for name, (cons, top) in TOP.items(): work.append((name, cons, top, None))
done = set()
if os.path.exists(OUT):
    for l in open(OUT):
        j = json.loads(l); done.add((j['question'], j['method']))
for name, cons, top, stored in work:
    runlib.qfile(q, 'M100', cons, topk=top)
    for m in ('ours', 'prefix', 'corner'):
        if (name, m) in done: continue
        r = runlib.run(q, m, limit=900); r.update(question=name, library='M100', stored=stored, topk=bool(top))
        open(OUT, 'a').write(json.dumps(r) + '\n'); print(name, m, r.get('count'), stored, r.get('wall'), r.get('cpu'), flush=True)
