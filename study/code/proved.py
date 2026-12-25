"""proved.py: job MAT-52_proved_margins (PLAN_P.md). usage: python3 run_job.py proved.py P     MAT_QUICK=1: the same code on tiny libraries (test of the driver, no result)
A  every query of Table 3 counted again by the search with the switch CJ_PROVED=1 (rounding margins that are proved) and, where it takes seconds, also without it; the same for the certain and possible answers of Section 6.5
B  the certain and possible answers of the four selective counts on the whole main library, counted once by certain_recount.cpp, which shares no code and no bound with the search
C  Omega and size alone on the whole main library, counted once by a complete scan, which tests every alloy
D  tests of the switch on this processor; then the other queries of the manuscript with the switch, as long as the time lasts
Counts only; no time is used, so the machine may be shared. Every part is saved at once; what does not fit is named in "skipped". Any count that differs is written into "different" and printed."""
import os, sys, subprocess, json, time, hashlib
QK = bool(os.environ.get('MAT_QUICK')); T0 = time.time(); LIMIT = float(os.environ.get('MAT_SHORT_S', 3420)); os.makedirs('out', exist_ok=True)
from mkquery import *; from questions import *; from certain_check import recount, compile_, NAMES
NT = int(os.environ.get('MAT_THREADS', len(os.sched_getaffinity(0)))); K = json.load(open('known_P.json')); D = dict(counted=[], recount=[], different=[], skipped=[], tests=[])
left = lambda: LIMIT - (time.time() - T0)
def say(*a): print(time.strftime('%H:%M:%S'), *a, flush=True)
def save():
    json.dump(dict(job='MAT-52', quick=QK, env=ENV, seconds=round(time.time() - T0, 1), **D), open('out/result.tmp', 'w')); os.replace('out/result.tmp', 'out/result.json')
CPU = [l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1]
ENV = dict(cpu=CPU, threads=NT, load_at_start=os.getloadavg(), python=sys.version.split()[0], gcc=subprocess.run(['g++', '--version'], capture_output=True, text=True).stdout.split('\n')[0], sources={f: hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in sorted(os.listdir('.')) if f.endswith(('.hpp', '.cpp', '.py', '.md', '.json'))})
FL = '-O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w'.split()
def comp(names):
    B = {'cj': [], 'cj_err': ['-std=gnu++17', '-DCJ_ERR'], 'cj_audit': ['-DCJ_AUDIT'], 'cj_mutant': ['-DCJ_MUTANT']}; ps = [subprocess.Popen(['g++', *FL, *B[n], '-o', n, 'main.cpp', *(['-lquadmath'] if n == 'cj_err' else [])]) for n in names]
    if any([p.wait() for p in ps]): raise SystemExit('build failed')
comp(['cj']); compile_('recount'); say({k: v for k, v in ENV.items() if k != 'sources'}, 'compiled in', round(time.time() - T0, 1), 's')
LIBS.update({'B100R': LIBS['B100'], 'G100R': LIBS['G100'], 'M100R': LIBS['M100']})
if QK: LIBS.update({'B100': (12, 5, 24), 'B100R': (12, 5, 24), 'G100': (9, 5, 30), 'G100R': (9, 5, 30), 'M100': (11, 5, 24), 'M100R': (11, 5, 24), 'F4': (10, 4, 40)})
span = lambda lib: ((5, 35) if not QK else (2, 10)) if lib.endswith('R') else (1, None)
def cj(lib, cons, topk=None, tables=None, proved=1, mode='ours', limit=None, pl=None):
    E, m, N = LIBS[lib]; lo, hi = span(lib); f = f'q_{mode}.txt'; build(f, pl or pool(E), m, N, cons, nmin=lo, nmax=hi, topk=topk, order='vec', strict=True, tables=tables)
    p = subprocess.run(['./cj', mode, f, str(NT), '0'], capture_output=True, text=True, timeout=limit or max(5, left() - 10), env={**os.environ, 'CJ_PROVED': str(proved)})
    if p.returncode: raise RuntimeError(p.stderr[:300])
    return json.loads(p.stdout)
def note(kind, lib, q, j, want, **e):
    a = j.get('top') or int(j['count']); ok = None if QK or want is None else a == want; D['counted'].append(dict(kind=kind, library=lib, question=q, answers=int(j['count']) if 'top' not in j else None, best=j.get('top'), wanted=want if 'top' not in j else None, equal=ok, wall=j['wall'], box_steps=j.get('box_steps'), log_closest=j.get('log_closest'), **e))
    if ok is False: D['different'].append(dict(kind=kind, library=lib, question=q, got=str(a)[:300], wanted=str(want)[:300], **e))
    say(kind, lib, q[:70], *[f'{k}={v}' for k, v in e.items()], '|', f"{int(j['count']):,}" if 'top' not in j else 'best 100', 'of', f"{int(j['library']):,}", {True: 'EQUAL', False: 'DIFFERENT', None: 'not compared'}[ok], f"{j['wall']:.2f} s", f'[{left():.0f} s left]'); save()
def part(f, *a):
    t = time.time(); say('---', f.__name__, *a)
    try: f(*a)
    except Exception as e: D['skipped'].append(dict(part=f.__name__, args=str(a), error=repr(e)[:300])); say('PART STOPPED', f.__name__, repr(e)[:300])
    save()
SEL = ('running question', 'light fcc', 'light bcc', 'narrow refractory'); TOP = {'hottest 100': (OMEGA + BCC + [('density', None, '<9')], (100, 'tm', 1)), 'lightest 100': (OMEGA + BCC + [('mean', 'tm', '>=2273', None)], (100, 'mass', -1))}
C = lambda lib, q: K['counts'].get(f'{lib}|{q}')
def selective():
    for lib in ('B100', 'B100R'):
        for pr in (1, 0):
            for q in SEL: note('search, proved margins' if pr else 'search, timed margins', lib, q, cj(lib, ALL[q], proved=pr), C(lib, q))
            for q, (c, tk) in TOP.items(): note('search, proved margins' if pr else 'search, timed margins', lib, q, cj(lib, c, topk=tk, proved=pr), K['top'].get(f'{lib}|{q}'))
    for r in K['certain']:
        if r['kind'] != 'nominal' and r['question'] in SEL: note('search, proved margins, tables', 'B100', r['question'], cj('B100', ALL[r['question']], tables=(r['kind'], r['eps'], r['eta'])), r['answers'], tables=f"{r['kind']} {r['eps']:g} pm {r['eta']:g} kJ/mol")
def again(): # B: the nominal table and all tables within three errors; the sets of metals are dealt out to parts
    E, m, N = LIBS['B100']; WANT = {(r['question'], r['kind'], r['eps'], r['eta']): r['answers'] for r in K['certain']}
    for k, parts, rows in ((0, 16, 4), (2, 12, 4), (3, 6, 4), (1, 16, 4)):
        if QK: parts = 2
        S = None; t = time.time()
        for p in range(parts):
            if left() < 40 + (time.time() - t) / max(1, p) * 1.4: D['skipped'].append(dict(part='recount', question=NAMES[k], parts=f'{p} to {parts - 1}')); say('time limit', NAMES[k], p); S = None; break
            a = recount('./recount', pool(E), N, k, NT, parts, p, env=dict(ROWS=str(rows)))
            if S is None: S = a
            else:
                for f in ('sets', 'sets_done', 'library', 'computed', 'close'): S[f] += a[f]
                for x, y in zip(S['rows'], a['rows']): x['answers'] += y['answers']; x['answers_shift_not_rounded'] += y['answers_shift_not_rounded']
            if p % 4 == 3: say(NAMES[k], 'part', p + 1, 'of', parts, f"{S['rows'][0]['answers']:,}", f"{S['computed']:,} computed", f'[{left():.0f} s left]')
        if S:
            S.update(seconds=round(time.time() - t, 1), parts=parts); S.pop('part', None); D['recount'].append(S)
            for x in S['rows']:
                x['wanted'] = WANT.get((NAMES[k], x['kind'], x['eps'], x['eta'])); x['equal'] = None if QK or x['wanted'] is None else x['wanted'] == x['answers']
                if x['equal'] is False: D['different'].append(dict(kind='recount', question=NAMES[k], **x))
                say('RECOUNT', NAMES[k], x['kind'], x['eps'], x['eta'], f"{x['answers']:,}", {True: 'EQUAL', False: 'DIFFERENT', None: 'not compared'}[x['equal']], '| shift not rounded', f"{x['answers_shift_not_rounded']:,}", '| close', S['close'])
        save()
def broad():
    for lib, qs in (('B100', ('Omega and fcc', 'Omega and bcc', 'omega rule')), ('B100R', ('Omega and fcc', 'Omega and bcc', 'omega rule', 'Lambda rule', 'enthalpy window', 'mismatch only'))):
        for q in qs: note('search, proved margins', lib, q, cj(lib, ALL[q]), C(lib, q))
def scan(): note('complete scan', 'B100', 'omega rule', cj('B100', ALL['omega rule'], mode='kscan', proved=0), C('B100', 'omega rule'))
def tests():
    comp(['cj_err', 'cj_audit', 'cj_mutant']); n = 3 if QK else 25; ps = [subprocess.Popen([sys.executable, '-B', 'test_proved.py', str(s), str(n)], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env={**os.environ, 'OMP_NUM_THREADS': '1'}) for s in ((1, 11) if QK else (1, 11, 12, 13))]
    for p in ps:
        o, e = p.communicate(timeout=max(10, left()))
        if p.returncode: D['skipped'].append(dict(part='test_proved', error=e[-300:]))
        else: j = json.loads(o); D['tests'].append(j); say(json.dumps(j)); D['different'] += [dict(kind='test', **j)] if j['border']['wrong_counts'] or j['border']['wrong_boxes'] or j['digits']['largest_difference_of_the_pair_sum'] else []
def others():
    for lib in ('G100', 'G100R'):
        for q in ALL: note('search, proved margins', lib, q, cj(lib, ALL[q]), C(lib, q))
    dr = drawn(450180062, 28)
    for lib in ('M100', 'M100R'):
        for i, c in enumerate(dr):
            if left() < 45: D['skipped'].append(dict(part='drawn', library=lib, first=i)); return
            note('search, proved margins', lib, f'drawn {i}', cj(lib, c), C(lib, f'drawn {i}'))
    for q in ALL:
        if left() < 45 or q in CONTROLS: continue
        note('search, proved margins', 'F4', q, cj('F4', ALL[q]), C('F4', q))
save(); part(selective); part(broad); part(again); part(scan); part(tests); part(others)
say('FINISHED: counted', len(D['counted']), 'recounted queries', len(D['recount']), 'DIFFERENT', len(D['different']), 'skipped', len(D['skipped']), 'tests', len(D['tests']), 'in', round(time.time() - T0, 1), 's; load', os.getloadavg()); save(); sys.exit(4 if D['different'] else 0)
