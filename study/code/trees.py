# trees.py - completes MAT-R1 (PLAN_R2.md): the paired trees on the selective counts of the main library that R1 left out, and in the usual range of 5 to 35 percent.
# Engine, questions and builder are the frozen ones (cj.hpp 48183c0a..., builder with the repair of 12:15Z). The most important part comes first, every cell is saved at once, what does not fit into the time is named in "skipped".
# usage: python3 run_job.py trees.py R2     MAT_QUICK=1: the same code on tiny libraries (test of the driver, no result)
import os,sys,subprocess,json,time,hashlib,math,threading,statistics as st
QK=bool(os.environ.get('MAT_QUICK'));T0=time.time();LIMIT=float(os.environ.get('MAT_SHORT_S',840));os.makedirs('out',exist_ok=True)
from mkquery import *;from questions import *
NT=int(os.environ.get('MAT_THREADS',os.cpu_count()));DATA={}
def left(): return LIMIT-(time.time()-T0)
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
def jl(n): return DATA.setdefault(n,[])
def sh(c): r=subprocess.run(c,capture_output=True,text=True);return r.stdout+r.stderr
def collect(): json.dump(dict(notebook='MAT-R2',env=ENV,threads=NT,seconds=round(time.time()-T0,1),**DATA),open('out/result.tmp','w'));os.replace('out/result.tmp','out/result.json')
def put(n,j): jl(n).append(j);open(f'out/{n}.jsonl','a').write(json.dumps(j)+'\n')
def skip(what): put('skipped',dict(what=what,left_s=round(left())));say('time limit, skipped:',what)
def part(f,*a):
    say('---',f.__name__,a,round(left()),'s left');t=time.time()
    try: f(*a)
    except Exception as e: put('failed',dict(part=f.__name__,args=str(a)[:200],error=repr(e)[:400]));say('PART FAILED',f.__name__,repr(e)[:300])
    put('parts',dict(part=f.__name__,args=str(a),seconds=round(time.time()-t,1)));collect()
W='g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w'
if not os.environ.get('MAT_BIN'):
    ps=[(c,subprocess.Popen((W+c).split(),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)) for c in (' -o cj main.cpp',)]
    for c,p in ps:
        o=p.communicate()[0]
        if p.returncode: raise SystemExit('build failed: '+c+'\n'+o[:3000])
BIN=os.environ.get('MAT_BIN','.').rstrip('/')+'/'
ENV=dict(cpu=[l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1],lscpu=sh(['lscpu']).split('\n')[:24],threads=NT,mem_kb=int(open('/proc/meminfo').readline().split()[1]),gcc=sh(['g++','--version']).split('\n')[0],python=sys.version.split()[0],numpy=np.__version__,quick=QK,load_at_start=os.getloadavg(),sources={f:hashlib.sha256(open(f,'rb').read()).hexdigest() for f in sorted(os.listdir('.')) if f.endswith(('.hpp','.cpp','.py','.md','.csv'))})
say({k:v for k,v in ENV.items() if k!='sources'},'compiled in',round(time.time()-T0,1),'s')
LIBS.update({'B100R':LIBS['B100'],'G100R':LIBS['G100'],'M100R':LIBS['M100']}) # the same pools; R: 5 to 35 percent of each metal
if QK: LIBS.update({'G100':(9,5,30),'G100R':(9,5,30),'B100':(14,5,20),'B100R':(12,5,24),'M100':(11,5,24),'M100R':(11,5,24),'H7':(9,7,24)})
def span(lib): return ((5,35) if not QK else (2,10) if lib!='H7' else (1,10)) if lib.endswith('R') or lib in LIMITED else (1,None)
def names(lib): return (H15 if not QK else H15[3:12]) if lib in LIMITED else pool(LIBS[lib][0])
def query(lib,cons,topk=None,f='q.txt'): E,m,N=LIBS[lib];lo,hi=span(lib);return build(f,names(lib),m,N,cons,nmin=lo,nmax=hi,topk=topk,order='vec',strict=True)
A={'ours':['ours','q.txt',NT,0],'prefix':['kprefix','q.txt',NT,0],'corner':['sets','q.txt',NT,0],'scan':['kscan','q.txt',NT,0]}   # corner: the prefix search with the corner test, every set of metals tested whole, no box
def run(x,lim,extra=(),env=None,file=None,program='cj'):
    a=[BIN+program,*map(str,(A[x] if isinstance(x,str) else x)),*map(str,extra)];e={**os.environ,**({'CJ_SETPTS':'1e12'} if x=='corner' else {}),**(env or {})};t=time.time();cut=[]
    p=subprocess.Popen(a,stdout=open(file,'wb') if file else subprocess.PIPE,stderr=subprocess.DEVNULL,env=e);k=threading.Timer(lim,lambda:(cut.append(1),p.kill()));k.start()
    o=b'' if file else p.stdout.read();_,s,u=os.wait4(p.pid,0);k.cancel();p.returncode=os.waitstatus_to_exitcode(s);r=dict(process_wall=round(time.time()-t,5),process_cpu=round(u.ru_utime+u.ru_stime,4),memory_kb=u.ru_maxrss)
    if cut: return dict(r,finished=0,wall=lim)
    if p.returncode: return dict(r,finished=0,wall=0,error=p.returncode)
    return dict(r,**(json.loads(o) if not file else {}))
def ok(j): return j.get('finished',1) and 'error' not in j
def cell(res,lib,q,cons,ms,lim=300,reps=3,again=2.5,topk=None):
    '''one question, methods in turn; a second and a third run only where the first took less than "again" seconds; median'''
    query(lib,cons,topk);R={};msg=[]
    for r in range(reps):
        for x in ms:
            z=min(lim,left()-15)
            if r and (x not in R or not ok(R[x][0]) or R[x][0]['wall']>again): continue
            if z<3: skip(f'{lib} {q} {x} run {r+1}') if not r else None;continue
            R.setdefault(x,[]).append(run(x,z))
    for x in R:
        j=dict(R[x][0]);j.update(lib=lib,question=q,method=x,limits=len(cons),best=topk[1:] if topk else None);g=[a for a in R[x] if ok(a)]
        if g and ok(j): j.update(runs=len(g),walls=[a['wall'] for a in g],cpus=[a['cpu'] for a in g],wall=st.median(a['wall'] for a in g),cpu=st.median(a['cpu'] for a in g),memory_kb=max(a['memory_kb'] for a in g));msg.append(f"{x} {j['wall']:.3f}")
        else: msg.append(f"{x} >{j['wall']:.0f}" if 'error' not in j else f"{x} ERROR {j['error']}")
        put(res,j)
    B=[r for r in jl(res) if r['lib']==lib and r['question']==q and ok(r) and 'count' in r];c={tuple(r['top']) if topk else r['count'] for r in B}
    if len(c)>1: put('disagree',dict(lib=lib,question=q,values=[str(v)[:200] for v in c]));msg.append('DISAGREEMENT')
    w={r['method']:r['wall'] for r in B};say(lib,q[:90],'|',(f"{int(B[0]['count']):,} of {int(B[0]['library']):,}" if not topk else 'best '+str(topk[0])) if B else '-','|',' | '.join(msg),*(f"| {x} / ours {w[x]/max(1e-5,w['ours']):.2f}" for x in ('prefix','corner') if x in w and 'ours' in w),f'[{left():.0f} s left]');collect();return B[0] if B else None
SEL=('running question','light bcc','light fcc','narrow refractory');TOP={'hottest 100':(OMEGA+BCC+[('density',None,'<9')],(100,'tm',1)),'lightest 100':(OMEGA+BCC+[('mean','tm','>=2273',None)],(100,'mass',-1))} # as in short.py
ALL20=[*DESIGN,*RULES,*SINGLE,*CONTROLS]
def cell_trees(lib,q,limit): # paired trees beside our search, the corner test and the prefix search where asked; the program stops itself at the limit
    if left()<limit+30 and not QK: skip(f'paired trees {lib} {q}');return
    query(lib,ALL[q]);j=run(['moore','q.txt',NT,32,3,.3,limit],limit+60);j.update(lib=lib,question=q,method='paired trees');put('trees',j);say('paired trees',lib,q,{k:j.get(k) for k in ('finished','count','wall','cpu','wall_build','node_pairs','candidates_evaluated','memory_kb')},f'[{left():.0f} s left]')
    z=[r['count'] for r in jl('time') if r['lib']==lib and r['question']==q and ok(r)]
    if z and j.get('finished') and j.get('count')!=z[0]: put('disagree',dict(lib=lib,question='trees '+q,values=[j['count'],z[0]]))
def full():
    for q in ('light fcc','narrow refractory'): cell('time','B100',q,ALL[q],['ours']);cell_trees('B100',q,120 if not QK else 5)
def usual():
    for q in SEL: cell('time','B100R',q,ALL[q],['ours','corner']);cell_trees('B100R',q,60 if not QK else 5)
def broad():
    for q in ('Omega and bcc','enthalpy window','mismatch only','Lambda rule'):
        if left()<150 and not QK: skip('B100R '+q);continue
        cell('time','B100R',q,ALL[q],['ours','corner'],reps=1)
part(full);part(usual);part(broad)
collect();say('disagreements',len(jl('disagree')),'failed',len(jl('failed')),'skipped',len(jl('skipped')),'| finished in',round(time.time()-T0,1),'s; load at the end',os.getloadavg());collect()
