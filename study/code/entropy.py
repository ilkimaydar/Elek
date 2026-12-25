# entropy.py - MAT-F2 and MAT-F3 (PLAN_F2.md): the prefix search now also gives a pair of amounts up when even the largest entropy of the rest misses a limit on the entropy. The queries that hold such a limit are timed again with all methods side by side.
# Engine: cj.hpp of MAT-R1 with this test (CJ_NOENT=1 switches it off, the form of all runs before). Questions and query builder unchanged. The most important part comes first, every cell is saved at once, what does not fit into the time is named in "skipped".
# usage: python3 run_job.py entropy.py F2|F3     MAT_QUICK=1: the same code on tiny libraries (test of the driver, no result)
import os,sys,subprocess,json,time,hashlib,math,threading,statistics as st
MODE=sys.argv[1];QK=bool(os.environ.get('MAT_QUICK'));T0=time.time();LIMIT=float(os.environ.get('MAT_SHORT_S',3240 if MODE=='F2' else 1740));os.makedirs('out',exist_ok=True)
from mkquery import *;from questions import *
NT=int(os.environ.get('MAT_THREADS',os.cpu_count()));DATA={};KNOWN=json.load(open('known_counts.json')) # counts of the runs S1, S2 and R1
def left(): return LIMIT-(time.time()-T0)
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
def jl(n): return DATA.setdefault(n,[])
def sh(c): r=subprocess.run(c,capture_output=True,text=True);return r.stdout+r.stderr
def collect(): json.dump(dict(notebook='MAT-'+MODE,env=ENV,threads=NT,seconds=round(time.time()-T0,1),**DATA),open('out/result.tmp','w'));os.replace('out/result.tmp','out/result.json')
def put(n,j): jl(n).append(j);open(f'out/{n}.jsonl','a').write(json.dumps(j)+'\n')
def skip(what): put('skipped',dict(what=what,left_s=round(left())));say('time limit, skipped:',what)
CPU=[l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1]
if CPU!=['AMD EPYC 7B12'] and not QK and not os.environ.get('MAT_ANY_CPU'): print('WRONG MACHINE:',CPU,'- the printed times come from an AMD EPYC 7B12. Nothing was measured. Start the job on another machine.');sys.exit(3)
if not os.environ.get('MAT_BIN'):
    p=subprocess.run('g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w -o cj main.cpp'.split(),capture_output=True,text=True)
    if p.returncode: raise SystemExit('build failed\n'+p.stderr[:3000])
BIN=os.environ.get('MAT_BIN','.').rstrip('/')+'/'
ENV=dict(cpu=CPU,lscpu=sh(['lscpu']).split('\n')[:24],threads=NT,mem_kb=int(open('/proc/meminfo').readline().split()[1]),gcc=sh(['g++','--version']).split('\n')[0],python=sys.version.split()[0],numpy=np.__version__,quick=QK,load_at_start=os.getloadavg(),sources={f:hashlib.sha256(open(f,'rb').read()).hexdigest() for f in sorted(os.listdir('.')) if f.endswith(('.hpp','.cpp','.py','.md','.csv','.json'))})
say({k:v for k,v in ENV.items() if k!='sources'},'compiled in',round(time.time()-T0,1),'s')
LIBS.update({'P10':(10,5,20),'P15':(15,5,20),'P33':(33,5,20),'B100R':LIBS['B100'],'G100R':LIBS['G100'],'M100R':LIBS['M100']}) # the same pools as before; R: 5 to 35 percent of each metal
if QK: LIBS.update({'G100':(9,5,30),'G100R':(9,5,30),'B100':(12,5,20),'B100R':(12,5,24),'M100':(11,5,24),'M100R':(11,5,24),'F4':(10,4,40),'P40':(12,5,20),'P33':(11,5,20),'P23':(10,5,20),'P15':(9,5,20),'P10':(8,5,20),'G50':(10,5,20),'G20':(9,5,20)})
def span(lib): return ((5,35) if not QK else (2,10)) if lib.endswith('R') else (1,None)
def query(lib,cons,topk=None): E,m,N=LIBS[lib];lo,hi=span(lib);return build('q.txt',pool(E),m,N,cons,nmin=lo,nmax=hi,topk=topk,order='vec',strict=True)
WHOLE={'CJ_SETPTS':'1e12'};OLD={'CJ_NOENT':'1'}
A={'ours':('ours',{}),'prefix':('kprefix',{}),'corner':('sets',WHOLE),'scan':('kscan',{}),'trees':('moore',{}),'plain':('ours',{}),'prefix, old':('kprefix',OLD),'corner, old':('sets',{**WHOLE,**OLD}),'ours, old':('ours',OLD)}
# corner: the prefix search with the corner test, every set of metals tested whole, no box. plain: our search with plain interval arithmetic. old: without the test of the entropy on pairs of amounts
def run(x,lim):
    mode,env=A[x];a=[BIN+'cj',mode,'q.txt',NT,*({'trees':[32,3,.3,lim],'plain':[0,0,1]}.get(x,[0]))];t=time.time();cut=[];lim=lim+(60 if x=='trees' else 0)
    p=subprocess.Popen([*map(str,a)],stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,env={**os.environ,**env});k=threading.Timer(lim,lambda:(cut.append(1),p.kill()));k.start()
    o=p.stdout.read();_,s,u=os.wait4(p.pid,0);k.cancel();p.returncode=os.waitstatus_to_exitcode(s);r=dict(process_wall=round(time.time()-t,5),process_cpu=round(u.ru_utime+u.ru_stime,4),memory_kb=u.ru_maxrss)
    if cut: return dict(r,finished=0,wall=lim)
    return dict(r,finished=0,wall=0,error=p.returncode) if p.returncode else dict(r,**json.loads(o))
def ok(j): return j.get('finished',1) and 'error' not in j
def cell(lib,q,cons,ms,lim=300,again=3,topk=None,known=None):
    '''one query, methods in turn; a second and a third run only where the first took less than "again" seconds; median. All counts must agree with each other and with the count of the earlier runs'''
    query(lib,cons,topk);R={};msg=[]
    for r in range(3):
        for x in ms:
            z=min(lim if x!='trees' else 150,left()-15)
            if r and (x not in R or not ok(R[x][0]) or R[x][0]['wall']>again): continue
            if z<(3 if x!='trees' else 75) and not QK: skip(f'{lib} {q} {x} run {r+1}') if not r else None;continue
            R.setdefault(x,[]).append(run(x,z))
    for x in R:
        j=dict(R[x][0]);j.update(lib=lib,question=q,method=x,limits=len(cons),best=topk[1:] if topk else None);g=[a for a in R[x] if ok(a)]
        if g and ok(j): j.update(runs=len(g),walls=[a['wall'] for a in g],cpus=[a['cpu'] for a in g],wall=st.median(a['wall'] for a in g),cpu=st.median(a['cpu'] for a in g),memory_kb=max(a['memory_kb'] for a in g));msg.append(f"{x} {j['wall']:.3f}")
        else: msg.append(f"{x} >{j['wall']:.0f}" if 'error' not in j else f"{x} ERROR {j['error']}")
        put('time',j)
    B=[r for r in jl('time') if r['lib']==lib and r['question']==q and ok(r) and 'count' in r];c={tuple(r['top']) if topk else r['count'] for r in B};e=KNOWN.get(f'{lib}|{known or q}')
    if e is not None and not QK and not topk: c.add(e);put('compared',dict(lib=lib,question=q,count=e))
    if len(c)>1: put('disagree',dict(lib=lib,question=q,values=[str(v)[:200] for v in c]));msg.append('DISAGREEMENT')
    w={r['method']:r['wall'] for r in B};riv=[w[x] for x in ('prefix','scan','trees') if x in w]
    say(lib,q[:100],'|',(f"{int(B[0]['count']):,} of {int(B[0]['library']):,}" if not topk else 'best '+str(topk[0])) if B else '-','|',' | '.join(msg),f"| best baseline / ours {min(riv)/max(1e-5,w['ours']):.2f}" if riv and 'ours' in w else '',f'[{left():.0f} s left]');collect()
def part(f,*a):
    say('---',f.__name__,a,round(left()),'s left');t=time.time()
    try: f(*a)
    except Exception as e: put('failed',dict(part=f.__name__,args=str(a)[:200],error=repr(e)[:400]));say('PART FAILED',f.__name__,repr(e)[:300])
    put('parts',dict(part=f.__name__,args=str(a),seconds=round(time.time()-t,1)));collect()
SEL=('light bcc','light fcc','narrow refractory','running question');TOP={'hottest 100':(OMEGA+BCC+[('density',None,'<9')],(100,'tm',1)),'lightest 100':(OMEGA+BCC+[('mean','tm','>=2273',None)],(100,'mass',-1))} # as in short.py
SEED=450180062;DRAWN=drawn(SEED,28);ENT=[i for i,c in enumerate(DRAWN) if any(z[0]=='entropy' for z in c)];REST=[i for i in range(28) if i not in ENT];FIVE=('light bcc','light fcc','narrow refractory','glass region','high entropy') # FIVE: our own queries with a limit on the entropy
def drawn_part(lib,ids,ms):
    for i in ids:
        if left()<40 and not QK: skip(f'drawn {lib} from {i}');return
        c=DRAWN[i];cell(lib,f'{SEED}/{i} '+' & '.join(str(z) for z in c),c,ms,150,known=f'drawn {i}')
def main_library(): # all six selective queries, so that these rows of the main table come from one session
    for q in SEL: cell('B100',q,ALL[q],['ours','prefix','corner','trees'],600,12)
    for q,(c,tk) in TOP.items(): cell('B100',q,c,['ours','prefix','corner'],600,12,tk)
def control(): cell('B100','high entropy',HIGHS,['ours','prefix','trees'],600,12) # no limit on a spread: the corner test is the prefix search here
def usual():
    for q in SEL: cell('B100R',q,ALL[q],['ours','prefix','corner','trees'])
    for q,(c,tk) in TOP.items(): cell('B100R',q,c,['ours','prefix','corner'],topk=tk)
def small():
    for q in FIVE: cell('G100',q,ALL[q],['ours','prefix','corner','scan','trees','prefix, old','corner, old']+(['plain'] if q!='high entropy' else []),again=2)
    for q in FIVE: cell('G100R',q,ALL[q],['ours','prefix','corner','prefix, old','corner, old'])
def coarse():
    for lib in ('P40','P23','G20','P33','G50','P15','P10','F4'):
        for q in FIVE[:4]:
            if left()<40 and not QK: skip(f'{lib} {q}');continue
            cell(lib,q,ALL[q],['ours','prefix']+(['scan'] if lib!='F4' else [])+['prefix, old','ours, old'],60)
    for q in FIVE[:3]: cell('M100',q,ALL[q],['ours','prefix','corner'],60)
if MODE=='F2':
    part(drawn_part,'M100',ENT,['ours','prefix','corner','trees']);part(main_library);part(control);part(small);part(usual);part(drawn_part,'M100R',ENT,['ours','prefix','corner','prefix, old']);part(coarse);part(drawn_part,'M100',ENT,['prefix, old'])
else: part(drawn_part,'M100',REST,['ours','prefix','corner','trees'])
collect();say('disagreements',len(jl('disagree')),'failed',len(jl('failed')),'skipped',len(jl('skipped')),'counts equal to earlier runs',len(jl('compared')),'| finished in',round(time.time()-T0,1),'s; load at the end',os.getloadavg());collect()
