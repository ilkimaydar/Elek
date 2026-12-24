# range.py - runs asked for by the blind reader of 24 December 2026 (PLAN_R1.md): what the boxes add to the corner test, and what is left of the speedup when every metal holds 5 to 35 percent.
# Engine, questions and builder are the frozen ones (cj.hpp 48183c0a..., builder with the repair of 12:15Z). The most important part comes first, every cell is saved at once, what does not fit into the time is named in "skipped".
# usage: python3 run_job.py range.py R1     MAT_QUICK=1: the same code on tiny libraries (test of the driver, no result)
import os,sys,subprocess,json,time,hashlib,math,threading,statistics as st
QK=bool(os.environ.get('MAT_QUICK'));T0=time.time();LIMIT=float(os.environ.get('MAT_SHORT_S',1410));os.makedirs('out',exist_ok=True)
from mkquery import *;from questions import *
NT=int(os.environ.get('MAT_THREADS',os.cpu_count()));DATA={}
def left(): return LIMIT-(time.time()-T0)
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
def jl(n): return DATA.setdefault(n,[])
def sh(c): r=subprocess.run(c,capture_output=True,text=True);return r.stdout+r.stderr
def collect(): json.dump(dict(notebook='MAT-R1',env=ENV,threads=NT,seconds=round(time.time()-T0,1),**DATA),open('out/result.tmp','w'));os.replace('out/result.tmp','out/result.json')
def put(n,j): jl(n).append(j);open(f'out/{n}.jsonl','a').write(json.dumps(j)+'\n')
def skip(what): put('skipped',dict(what=what,left_s=round(left())));say('time limit, skipped:',what)
def part(f,*a):
    say('---',f.__name__,a,round(left()),'s left');t=time.time()
    try: f(*a)
    except Exception as e: put('failed',dict(part=f.__name__,args=str(a)[:200],error=repr(e)[:400]));say('PART FAILED',f.__name__,repr(e)[:300])
    put('parts',dict(part=f.__name__,args=str(a),seconds=round(time.time()-t,1)));collect()
W='g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w'
if not os.environ.get('MAT_BIN'):
    ps=[(c,subprocess.Popen((W+c).split(),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)) for c in (' -o cj main.cpp',' -o persets persets.cpp')]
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
def twenty(lib): # B2 on the small library, later the same with 5 to 35 percent
    for q in ALL20:
        if left()<30 and not QK: skip(lib+' from '+q);return
        cell('time',lib,q,ALL[q],['ours','prefix','corner'],60)
    for q,(c,tk) in TOP.items(): cell('time',lib,q,c,['ours','prefix','corner'],60,topk=tk)
def usual(): # B1: 40 metals, 5 to 35 percent of each
    for q in SEL: cell('time','B100R',q,ALL[q],['ours','corner','prefix'])
    for q,(c,tk) in TOP.items(): cell('time','B100R',q,c,['ours','corner','prefix'],topk=tk)
    for q in ('Omega and fcc','omega rule'): cell('time','B100R',q,ALL[q],['ours','corner','prefix'],reps=1)
def main_library(): # B2 at full size; the prefix search again on two queries, to compare this machine with that of MAT-S1
    for q in SEL: cell('time','B100',q,ALL[q],['ours','corner']+(['prefix'] if q in('narrow refractory','light fcc') else []),again=6)
    for q,(c,tk) in TOP.items(): cell('time','B100',q,c,['ours','corner'],again=6,topk=tk)
T_=lambda e:P['tm'][0][SYM.index(e)]
def useful(): # B6: sets of metals with an answer, and the best 100 of the designer's query, both with 5 to 35 percent, then the sets of the whole library
    for lib in ('B100R','B100'):
        nm=query(lib,RUNNING);j=run(['q.txt',NT,('out/' if lib=='B100R' else '')+'sets_'+lib+'.u32'],200,program='persets');j.update(lib=lib,question='running question',metals=nm);put('sets',j) # the counts per set come back for the usual range only, the summary for both
        say('sets',lib,{k:j.get(k) for k in ('sets','with_answers','count','wall','quantiles')},[[t[0],*(nm[i] for i in t[1:])] for t in j.get('top',[])[:5]])
        z=[r['count'] for r in jl('time') if r['lib']==lib and r['question']=='running question' and ok(r)]
        if z and 'count' in j and j['count']!=z[0]: put('disagree',dict(lib=lib,question='sets of metals',values=[j['count'],z[0]]))
        s=P['tm'][1];N=LIBS[lib][2];query(lib,RUNNING,topk=(100,'tm',1));t=run('ours',200).get('top',[])
        if t:
            nm=query(lib,[c for c in RUNNING if c[:2]!=('mean','tm')]+[('mean','tm',f'>={t[-1]/(s*N):.4f}',None)]);l=run('ours',200,extra=(1,),env={'CJ_PRINT':'1000'});al=[sorted(((nm[a[i]],a[i+1]) for i in range(0,len(a),2)),key=lambda z:-z[1]) for a in l.get('alloys',[])]
            al.sort(key=lambda a:-sum(T_(e)*n for e,n in a));put('best',dict(lib=lib,first=t[0]/(s*N),kth=t[-1]/(s*N),answers=l.get('count'),alloys=[' '.join(f'{e}{n}' for e,n in a) for a in al]));say('best 100 by melting temperature',lib,t[0]/(s*N),'to',t[-1]/(s*N),jl('best')[-1]['alloys'][:4])
        collect()
def memory(): # largest resident memory of the search itself (VmHWM, read 50 times a second), apart from the timed runs
    for lib,q,x in (('B100','running question','ours'),('B100','light bcc','ours'),('B100R','running question','ours'),('B100R','running question','corner'),('B100R','running question','prefix')):
        query(lib,ALL[q]);e={**os.environ,**({'CJ_SETPTS':'1e12'} if x=='corner' else {})};p=subprocess.Popen([BIN+'cj',*map(str,A[x])],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,env=e);m=n=0
        while p.poll() is None:
            try: m=max([m]+[int(l.split()[1]) for l in open(f'/proc/{p.pid}/status') if l.startswith('VmHWM')]);n+=1
            except OSError: pass
            time.sleep(.02)
        put('memory',dict(lib=lib,question=q,method=x,peak_kb=m,readings=n));say('memory',jl('memory')[-1])
def seven(): cell('time','H7','running question',RUNNING,['prefix','ours','corner'],400,reps=1) # B9
def listed(): # B7: the narrow window as a list, written to a file; the whole process is timed
    lib='B100';cons=ALL['narrow refractory'];nm=query(lib,cons)
    for r in range(3):
        if left()<20 and not QK: skip('list');return
        j=run('ours',200,extra=(1,),env={'CJ_PRINT':'3000000'},file='list.json');z=json.load(open('list.json')) if r==0 else None;b=os.path.getsize('list.json')
        if z: first=dict(count=z['count'],rows=len(z['alloys']),distinct=len({tuple(sorted(zip(a[::2],a[1::2]))) for a in z['alloys']}),search_wall=z['wall'])
        put('list',dict(j,**first,lib=lib,question='narrow refractory',bytes=b,run=r));say('list',jl('list')[-1])
def trees(limit): # B3: paired trees with the setting that was best before; the program stops itself at the limit
    for q in ('running question','light bcc'):
        if left()<limit+20 and not QK: skip('paired trees '+q);continue
        query('B100',ALL[q]);j=run(['moore','q.txt',NT,32,3,.3,limit],limit+60);j.update(lib='B100',question=q,method='paired trees');put('trees',j);say('paired trees',q,{k:j.get(k) for k in ('finished','count','wall','cpu','wall_build','node_pairs','candidates_evaluated','counted_in_blocks','memory_kb')},f'[{left():.0f} s left]')
        z=[r['count'] for r in jl('time') if r['lib']=='B100' and r['question']==q and ok(r)]
        if z and j.get('finished') and j.get('count')!=z[0]: put('disagree',dict(lib='B100',question='trees '+q,values=[j['count'],z[0]]))
def drawn_part(lib,ms): # the 28 drawn conjunctions of the manuscript (seed 450180062), here with 5 to 35 percent of each metal, then with the corner test on the library of the manuscript
    s=450180061+1
    for i,c in enumerate(drawn(s,28 if not QK else 4)):
        if left()<45 and not QK: skip(f'drawn {lib} from {i}');return
        cell('drawn',lib,f'{s}/{i} '+' & '.join(str(z) for z in c),c,ms,60,reps=1 if lib=='M100' else 3,again=1)
def more():
    for q in ('Omega and bcc','mismatch only','enthalpy window','Lambda rule','packing rule','glass region','enthalpy only'):
        if left()<120 and not QK: skip('B100R '+q);continue
        cell('time','B100R',q,ALL[q],['ours','corner','prefix'],reps=1)
part(twenty,'G100');part(usual);part(main_library);part(useful);part(memory);part(seven);part(listed);part(trees,75 if not QK else 5);part(drawn_part,'M100R',['ours','corner','prefix']);part(twenty,'G100R');part(drawn_part,'M100',['ours','corner']);part(more)
collect();say('disagreements',len(jl('disagree')),'failed',len(jl('failed')),'skipped',len(jl('skipped')),'| finished in',round(time.time()-T0,1),'s; load at the end',os.getloadavg());collect()
