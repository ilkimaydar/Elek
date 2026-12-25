# short.py - the SHORT set of the materials paper (PLAN_MAT_S.md). S1: main table on 2.48e12 alloys. S2: drawn questions, all methods, coarse grids, the published store, a second implementation of the rivals. S3: counts, no time is used.
# Engine and query builder of 2026-12-24T08:40Z (patch 10: molar masses and melting temperatures with every published digit), questions of 06:53Z. The most important part comes first, every cell is saved at once, what does not fit into the time is named in "skipped".
# usage: python3 run_job.py short.py S1|S2|S3     MAT_QUICK=1: the same code on tiny libraries (test of the driver, no result)
import os,sys,subprocess,json,time,hashlib,math,itertools,csv,statistics as st
MODE=sys.argv[1];QK=bool(os.environ.get('MAT_QUICK'));T0=time.time();LIMIT=float(os.environ.get('MAT_SHORT_S',1640));os.makedirs('out',exist_ok=True)
os.environ['MAT_SRC']=os.getcwd();os.environ['CJ']=os.path.abspath('cj')
from mkquery import *;from questions import *
NT=int(os.environ.get('MAT_THREADS',os.cpu_count()));DATA={}
def left(): return LIMIT-(time.time()-T0)
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
def jl(n): return DATA.setdefault(n,[])
def put(n,j): jl(n).append(j);open(f'out/{n}.jsonl','a').write(json.dumps(j)+'\n')
def sh(c,**k): r=subprocess.run(c,capture_output=True,text=True,**k);return r.stdout+r.stderr
def part(f,*a):
    say('---',f.__name__,a if len(str(a))<200 else '',round(left()),'s left')
    try: f(*a)
    except Exception as e: put('failed',dict(part=f.__name__,args=str(a)[:200],error=repr(e)[:400]));say('PART FAILED',f.__name__,repr(e)[:300])
    collect()
def skip(what): put('skipped',dict(what=what,left_s=round(left())));say('time limit, skipped:',what)
W='g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w';K='g++ -std=c++17 -march=native -w '
KITC=[K+'-O2 -ffp-contract=off -c kit/canon.cpp -o canon.o',K+'-O3 -c kit/space.cpp -o space.o',K+'-O3 -c kit/engine.cpp -o engine.o',K+'-O3 -c kit/kit_main.cpp -o kit_main.o'] # programs of the separate baseline session, unchanged
CM=[W+' -o cj main.cpp']+([W+' -DCJ_COUNT -o cj_count main.cpp',W+' -DCJ_AUDIT -o cj_audit main.cpp'] if MODE=='S3' else [])+(KITC if MODE=='S2' else []);ps=[]
for c in CM:
    if os.environ.get('MAT_BIN'): # test on the small machine: programs that are compiled already
        import shutil;t=c.split(' -o ')[1].split()[0];shutil.copy(os.path.join(os.environ['MAT_BIN'],t),t);continue
    ps.append((c,subprocess.Popen(c.split(),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)))
    if os.cpu_count()<4: ps[-1][1].wait()
KIT_OK=MODE=='S2'
for c,p in ps:
    o=p.communicate()[0]
    if p.returncode:
        if c in KITC: KIT_OK=False;put('skipped',dict(what='second implementation: '+o[:300]));continue
        raise SystemExit('build failed: '+c+'\n'+o[:3000])
if KIT_OK: KIT_OK=subprocess.run('g++ -pthread -o kitbin canon.o space.o engine.o kit_main.o'.split()).returncode==0
ENV=dict(cpu=[l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1],threads=NT,mem_kb=int(open('/proc/meminfo').readline().split()[1]),gcc=sh(['g++','--version']).split('\n')[0],python=sys.version.split()[0],numpy=np.__version__,mode=MODE,quick=QK,load_at_start=os.getloadavg(),sources={f:hashlib.sha256(open(f,'rb').read()).hexdigest() for d in ('.','kit') for f in [os.path.normpath(os.path.join(d,x)) for x in sorted(os.listdir(d))] if f.endswith(('.hpp','.cpp','.py','.md','.csv'))})
say({k:v for k,v in ENV.items() if k!='sources'},'compiled in',round(time.time()-T0,1),'s')
LIBS.update({'P10':(10,5,20),'P15':(15,5,20),'P33':(33,5,20)})
NARROW=5 # narrow questions with answers that the test on drawn questions needs (PLAN_MAT_R4.md, R5a)
if QK: LIBS.update({'G100':(9,5,30),'F4':(10,4,40),'P40':(12,5,20),'P33':(11,5,20),'P23':(10,5,20),'P15':(9,5,20),'P10':(8,5,20),'B50':(11,5,30),'B100':(14,5,20),'M100':(11,5,24),'M50':(10,5,20),'G50':(10,5,20),'G20':(9,5,20),'H6':(9,6,24),'H7':(9,7,24),'H8':(9,8,24)})
def span(lib): return ((5,35) if not QK else (1,10)) if lib in LIMITED else (1,None)
def names(lib): return (H15 if not QK else H15[3:12]) if lib in LIMITED else pool(LIBS[lib][0])
IDEAS={'ideas A':(32,3,1),'ideas B':(32,2,1),'ideas C':(32,3,.3)}
def query(lib,cons,topk=None,tables=None,f='q.txt'): E,m,N=LIBS[lib];lo,hi=span(lib);return build(f,names(lib),m,N,cons,nmin=lo,nmax=hi,topk=topk,order='vec',tables=tables,strict=True)
def run(x,lim,l=0,f='q.txt',binary='./cj',env=None):
    if x in IDEAS: a=['moore',f,NT,*IDEAS[x],lim]
    else: a={'ours':['ours',f,NT,0,l],'ours, plain intervals':['ours',f,NT,0,l,1],'boxes only':['sets',f,NT,0,l],'scan K':['kscan',f,NT,0,l],'prefix K':['kprefix',f,NT,0,l],'prefix':['prefix',f,NT,0,l],'range join':['kdjoin',f,NT,0,l]}[x]
    try: r=subprocess.run([binary,*map(str,a)],capture_output=True,text=True,timeout=lim*(1.3 if x in IDEAS else 1),env={**os.environ,**({'CJ_SETPTS':'0'} if x=='boxes only' else {}),**(env or {})})
    except subprocess.TimeoutExpired: return dict(finished=0,wall=lim)
    return json.loads(r.stdout) if r.returncode==0 else dict(finished=0,wall=0,error=r.returncode,text=r.stderr[:200])
def ok(j): return j.get('finished',1) and 'error' not in j
def cell(res,lib,q,cons,ms,lim=600,reps=3,again=3,topk=None,tables=None):
    '''one question, methods in turn; a second and a third run only where the first took less than "again" seconds; median. A run that its limit cuts counts as a lower limit'''
    try: query(lib,cons,topk,tables)
    except ValueError as e: put('not_asked',dict(lib=lib,question=q,tables=tables,why=str(e)));say(lib,q,'| not asked:',e);return None
    R={};msg=[]
    for r in range(reps):
        for x in ms:
            z=min(lim,left()-15)
            if r and (not ok(R.get(x,[{}])[0]) or x not in R or R[x][0]['wall']>again): continue
            if z<3: skip(f'{lib} {q} {x} run {r+1}') if not r else None;continue
            R.setdefault(x,[]).append(run(x,z))
    for x in R:
        j=dict(R[x][0]);j.update(lib=lib,question=q,method=x,limits=len(cons),tables=tables,best=topk[1:] if topk else None)
        if ok(j): g=[a for a in R[x] if ok(a)];j.update(runs=len(g),walls=[a['wall'] for a in g],cpus=[a['cpu'] for a in g],wall=st.median(a['wall'] for a in g),cpu=st.median(a['cpu'] for a in g));msg.append(f"{x} {j['wall']:.3f}")
        else: msg.append(f"{x} >{j['wall']:.0f}" if 'error' not in j else f"{x} ERROR {j['error']} {j['text'][:60]}")
        put(res,j)
    A=[r for r in jl(res) if r['lib']==lib and r['question']==q and r['tables']==tables and 'count' in r and ok(r)];c={tuple(r['top']) if topk else r['count'] for r in A}
    if len(c)>1: put('disagree',dict(lib=lib,question=q,tables=tables,values=[str(v)[:200] for v in c]));msg.append('DISAGREEMENT')
    o=[r['wall'] for r in A if r['method']=='ours'];v=[(r['wall'],r['method']) for r in A if not r['method'].startswith(('ours','boxes'))]
    say(lib,q,(' '.join(map(str,tables)) if tables else ''),'|',(f"{int(list(c)[0]):,}" if not topk else 'best '+str(topk[0])) if c else '-','|',' | '.join(msg),(f"| best rival {min(v)[1]} / ours = {min(v)[0]/max(1e-5,o[0]):.2f}" if o and v else ''),f'[{left():.0f} s left]');collect();return A[0] if A else None
def second(c): return any(z[0] in('delta','std','rstd','omega','hmix','lambda') for z in c)
MAIN=[*RULES,*DESIGN,*SINGLE];TOP={'hottest 100':(OMEGA+BCC+[('density',None,'<9')],(100,'tm',1)),'lightest 100':(OMEGA+BCC+[('mean','tm','>=2273',None)],(100,'mass',-1))} # as in rivals.py
IDEAQ=('omega rule','Omega and fcc','running question','light bcc')
def seed_of_plan(): return 450180061 # first 8 hex digits of sha256(cj.hpp + questions.py + PLAN_MAT_R4.md) as frozen before the runs (checksums in plans/); a number here, so that a changed comment cannot change the drawn queries
def law(lib,rows): # ratio = a share^b over the questions with answers; interval from 2,000 resamples of the questions (as in rivals.py)
    x=np.array([math.log10(s) for s,_ in rows if s>0]);y=np.array([math.log10(v) for s,v in rows if s>0]);g=np.random.default_rng(1);at=[-1,-2,-3,-4,-5,-6];f=lambda i:np.polyval(np.polyfit(x[i],y[i],1),at);z=f(np.arange(len(x)));w=[]
    while len(w)<2000:
        i=g.integers(0,len(x),len(x))
        if len(set(i))>3: w.append(f(i))
    w=np.percentile(np.array(w),[2.5,97.5],0);b=np.polyfit(x,y,1);return dict(lib=lib,questions=len(rows),with_answers=len(x),slope=float(b[0]),factor=float(10**b[1]),r=float(np.corrcoef(x,y)[0,1]),smallest_share=float(10**x.min()),fitted={f'1e{a}':[float(10**p),float(10**q_),float(10**u)] for a,p,q_,u in zip(at,z,w[0],w[1])},median=float(st.median(v for _,v in rows)),below_one=sum(v<1 for _,v in rows))
def dp(nm,N,m,lo=1,hi=None):
    v=[int(x) for x in P['vec'][0][idx(nm)]];M=N*max(v);D=np.zeros((m+1,N+1,M+1),np.int64);D[0,0,0]=1
    for e in v:
        for k in range(m-1,-1,-1):
            for n in range(lo,min(hi or N,N-lo*(m-1))+1): D[k+1,n:,e*n:]+=D[k,:N+1-n,:M+1-e*n]
    return D[m,N]
# ---------------------------------------------------------------- S1
def s1():
    lib='B100';D=('running question','light bcc','light fcc','narrow refractory')
    for q in D: cell('time',lib,q,ALL[q],['ours','prefix K'],600,again=12)
    for q,(c,tk) in TOP.items(): cell('time',lib,q,c,['ours','prefix K'],600,again=12,topk=tk)
    for tb in (('all',1,2),('all',2,5),('some',1,2)): cell('tables',lib,'running question',RUNNING,['ours'],300,again=12,tables=tb)
    cell('time',lib,'Omega and fcc',ALL['Omega and fcc'],['ours','prefix K'],900,reps=1)
    for q in ('omega rule','Omega and bcc'):
        if left()>200 or QK: cell('time',lib,q,ALL[q],['ours'],900,reps=1)
        else: skip(lib+' '+q)
    # what is left of the time: the rival on a second published rule (a cut run is a lower limit), then more rules, ours only
    if left()>420 or QK: cell('time',lib,'Omega and bcc',ALL['Omega and bcc'],['prefix K'],900,reps=1)
    for q in ('packing rule','enthalpy window','Lambda rule','glass region'):
        if left()>240 or QK: cell('time',lib,q,ALL[q],['ours'],900,reps=1)
        else: skip(lib+' '+q)
# ---------------------------------------------------------------- S2
def drawn_part(lib,n,most,budget):
    # nobody chooses the questions: the sequence of the plan (seed: checksum of engine, questions and plan, plus one), in order; the first n, then more of it until NARROW questions with answers keep at most one alloy in a hundred, then more while the part has time
    s=seed_of_plan()+1;t1=time.time()+budget;k=0;say('drawn questions, seed',s,'on',lib)
    for i,c in enumerate(drawn(s,most)):
        if (i>=n and k>=NARROW and time.time()>t1) or time.time()>t1+300: break
        z=cell('drawn',lib,f'{s}/{i} '+' & '.join(str(z) for z in c),c,['ours','prefix K'],240);k+=bool(z) and 0<z['count']<=.01*z['library']
    v=[]
    for q in dict.fromkeys(x['question'] for x in jl('drawn')):
        g={x['method']:x for x in jl('drawn') if x['question']==q}
        if ok(g.get('ours',dict(finished=0))) and len(g)>1: v.append((g['ours']['count']/g['ours']['library'],max(1e-5,min(x['wall'] for m,x in g.items() if m!='ours'))/max(1e-5,g['ours']['wall'])))
    if len([1 for a in v if a[0]>0])>3: w=dict(law(lib,v),narrow=sum(0<a[0]<=.01 for a in v),asked=len(v),needed=n,needed_narrow=NARROW);put('law',w);say('law',{a:b for a,b in w.items()})
def all_methods():
    lib='G100'
    for q in [*DESIGN,*RULES,*SINGLE]:
        if left()<60 and not QK: skip(lib+' from '+q);return
        c=ALL[q];cell('time',lib,q,c,['ours','prefix K','scan K','boxes only']+(['ours, plain intervals'] if second(c) else []),60,again=2)
        if q=='Omega and bcc': cell('time',lib,'Omega, bcc, density 9',OMEGA+BCC+[('density',None,'<9')],['ours','prefix K','scan K'],60,again=2)
    for q,(c,tk) in TOP.items(): cell('time',lib,q,c,['ours','prefix K','scan K','boxes only'],60,again=2,topk=tk)
def certain_cost():
    for q in ('omega rule','Omega and fcc','Omega and bcc','running question'):
        if left()<30 and not QK: skip('certain, G100');return
        for tb in (None,('all',1,2),('all',2,5),('some',1,2)): cell('tables','G100',q,ALL[q],['ours'],60,tables=tb)
def coarse():
    for lib in ('P40','P23','G20','P33','G50','P15','P10'):
        if left()<40 and not QK: skip('coarse grid '+lib);continue
        for q in MAIN: cell('time',lib,q,ALL[q],['ours','prefix K','scan K'],45)
        for q,(c,tk) in TOP.items(): cell('time',lib,q,c,['ours','prefix K','scan K'],45,topk=tk)
def store():
    for q in ('solid solution, bcc','running question'): cell('time','H6',q,HUANGQ[q],['ours','scan K','prefix K'],200)
    for lib,q in (('H7','running question'),('H7','solid solution, bcc'),('H8','running question')):
        if left()<120 and not QK: skip(lib+' '+q);continue
        cell('time',lib,q,HUANGQ[q],['ours'],240,reps=1)
KQ={'refractory, no enthalpy':[('mean','vec',None,'<6.87'),('delta',None,'<=6.6'),('mean','tm','>=2273',None),('entropy','>=1.35')],'size and fcc':[('delta',None,'<=6.6'),('mean','vec','>=8',None)]} # as in kit_run.py
KIT={'refractory, no enthalpy':[(0,0,'-inf','6.8650000001'),(2,1,'-inf','0.06600000000001'),(0,2,'2272.99995','inf'),(15,-1,'1.35','inf')],'size and fcc':[(2,1,'-inf','0.06600000000001'),(0,0,'7.995','inf')]}
def second_team():
    if not KIT_OK: return
    if QK: KIT['refractory, no enthalpy'][0]=(0,0,'-inf','6.8699999')
    for lib,q,ms,lim in (('G100','refractory, no enthalpy',5,60),('G100','size and fcc',5,60),('M100','refractory, no enthalpy',4,120),('M100','size and fcc',4,120)):
        if left()<100 and not QK: skip(f'second implementation {lib} {q}');continue
        E,m,N=LIBS[lib];p=pool(E);I=idx(p);rows=[P['vec'][0][I],P['r'][0][I],np.rint(P['tm'][0][I]*100)/100];query(lib,KQ[q]);hi=KIT[q];res={}
        open('kq.txt','w').write(f'3 {E} '+' '.join(str(SYM.index(s)+1) for s in p)+'\n'+'\n'.join(' '.join(repr(float(x)) for x in r) for r in rows)+f'\n{m} {N} {len(hi)}\n'+'\n'.join(' '.join(map(str,c)) for c in hi)+'\n')
        A={'ours':['./cj','ours','q.txt',str(NT),'0'],'prefix K':['./cj','kprefix','q.txt',str(NT),'0'],'loops (other team)':['./kitbin','kq.txt','3',str(NT)],'enum (other team)':['./kitbin','kq.txt','0',str(NT)],'scan K':['./cj','kscan','q.txt',str(NT),'0']}
        for rep in range(3):
            for x in list(A)[:ms]:
                if rep and (res[x][0].get('error') or res[x][0]['wall']>3): continue
                z=min(lim,left()-15)
                if z<5: continue
                try: r=subprocess.run(A[x],capture_output=True,text=True,timeout=z);j=json.loads(r.stdout) if r.returncode==0 else dict(error=(r.stdout+r.stderr)[:200],wall=0)
                except subprocess.TimeoutExpired: j=dict(error='not finished',wall=z)
                res.setdefault(x,[]).append(j)
        cs={int(v[0]['count']) for v in res.values() if 'count' in v[0]}
        if len(cs)>1: put('disagree',dict(lib=lib,question=q,values=[str(x) for x in cs]))
        for x,v in res.items(): put('rows',dict(lib=lib,question=q,method=x,count=v[0].get('count'),library=v[0].get('library'),wall=st.median(j['wall'] for j in v),walls=[j['wall'] for j in v],error=v[0].get('error'),tested=v[0].get('tested')))
        say(lib,q,'|',f'{max(cs):,}' if cs else '-','' if len(cs)<2 else 'DISAGREEMENT '+str(cs),'|',' | '.join(f"{x} {st.median(j['wall'] for j in v):.3f}{' ('+v[0]['error']+')' if v[0].get('error') else ''}" for x,v in res.items()),f'[{left():.0f} s left]');collect()
def larger_pool():
    for q in ('running question','light bcc','light fcc','narrow refractory'):
        if left()<45 and not QK: skip('M100 '+q);continue
        cell('time','M100',q,ALL[q],['ours','prefix K'],60)
    for q,(c,tk) in TOP.items():
        if left()>30 or QK: cell('time','M100',q,c,['ours','prefix K'],60,topk=tk)
def published_ideas(): # scalar products and pairs of tree nodes; two settings; limit 20 s per run
    for q in (*IDEAQ,*CONTROLS):
        if left()<60 and not QK: skip('published ideas '+q);continue
        cell('time','G100',q,ALL[q],['ideas C' if q in IDEAQ else 'ideas A']+(['ours','prefix K','scan K'] if q in CONTROLS else []),20,again=2)
    for q in (*IDEAQ,'fcc rule'):
        if left()>45 or QK: cell('time','P23',q,ALL[q],['range join']+(['ours','prefix K','scan K'] if q=='fcc rule' else []),20,reps=1)
def four_metals():
    for q in MAIN:
        if left()<20 and not QK: skip('F4 '+q);return
        cell('time','F4',q,ALL[q],['ours','prefix K'],45,again=2)
    for q,(c,tk) in TOP.items():
        if left()>10 or QK: cell('time','F4',q,c,['ours','prefix K'],45,again=2,topk=tk)
def s2():
    for f,a in ((drawn_part,('M100',16 if not QK else 6,28 if not QK else 8,600)),(all_methods,()),(coarse,()),(store,()),(second_team,()),(certain_cost,()),(larger_pool,()),(published_ideas,()),(four_metals,())): part(f,*a)
# ---------------------------------------------------------------- S3
def ask(cons,lib='H6',tables=None,mode='ours',binary='./cj',topk=None,l=0,env=None,lim=900):
    query(lib,cons,topk,tables);r=subprocess.run([binary,mode,'q.txt',str(NT),'0',str(l)],capture_output=True,text=True,timeout=lim,env={**os.environ,**(env or {})})
    if r.returncode: raise RuntimeError(r.stderr[:300])
    return json.loads(r.stdout)
def count(*a,**k): return int(ask(*a,**k)['count'])
B={r[0]:float(r[1]) for r in csv.reader(l for l in open('guo_liu_2011_radii.csv') if not l.startswith('#')) if r[0]!='element'};v_=np.full(118,np.nan)
for e_,x_ in B.items(): v_[SYM.index(e_)]=100*x_
MIR=(P['r'][0].copy(),1,1);GUO=(v_,10,10);TB={'Miracle 2010':MIR,'Guo and Liu 2011':GUO} # values in pm, units per pm in the query, factor for the error given to the builder (as in two_tables.py)
SIZEQ=[('delta',None,'<=6.6')];OTHER=[('rstd','r_b',None,'<=6.6')];OM=[('omega','>=1.1')]
def two(a_,b_,errors,first):
    P['r']=TB[a_][:2];P['r_b']=TB[b_][:2];F=TB[a_][2];nm='Omega and mismatch'
    try:
        z=[r for r in jl('rows') if 'eps' not in r and r['in_use']==a_ and r['question']==nm]
        if first or not z:
            L=ask(SIZEQ+OM);a=int(L['count']);b=count(OTHER+OM);ab=count(SIZEQ+OTHER+OM);put('rows',dict(in_use=a_,then=b_,question=nm,library=int(L['library']),accepted=a,accepted_then=b,both=ab));say('in use',a_,'then',b_,'| accepted',f'{a:,}','then',f'{b:,}','both',f'{ab:,}','| still pass',round(ab/a,4),'| new ones already known',round(ab/b,4),f'[{left():.0f} s left]')
        else: a,b,ab=z[0]['accepted'],z[0]['accepted_then'],z[0]['both']
        for eps in errors:
            if left()<100 and not QK: skip(f'two tables {a_} {eps}');continue
            al=count(SIZEQ+OM,tables=('all',F*eps,0));alb=count(SIZEQ+OTHER+OM,tables=('all',F*eps,0)) if al else 0;so=count(SIZEQ+OM,tables=('some',F*eps,0));sob=count(SIZEQ+OTHER+OM,tables=('some',F*eps,0))
            put('rows',dict(in_use=a_,then=b_,question=nm,eps=eps,every_table=al,every_table_still_pass=alb,some_table=so,some_table_and_then=sob,share_every=al/a,still_pass=alb/al if al else None,some_over_accepted=so/a,new_ones_known=sob/b))
            say('   ',eps,'pm | every table',f'{al:,}',round(al/a,4),'of the answers, still pass',round(alb/al,5) if al else '-','| some table',f'{so:,}',round(so/a,3),'times the answers, holds',round(sob/b,6),'of the new ones',f'[{left():.0f} s left]');collect()
    finally: P['r']=MIR[:2]
def two_checks():
    for a_,b_ in (('Miracle 2010','Guo and Liu 2011'),('Guo and Liu 2011','Miracle 2010')):
        P['r']=TB[a_][:2];P['r_b']=TB[b_][:2];F=TB[a_][2]
        try:
            for nm,cons,tb in (('both tables',SIZEQ+OTHER+OM,None),('every table 2 pm and the other',SIZEQ+OTHER+OM,('all',2*F,0))):
                if left()<150 and not QK: skip('check '+a_+' '+nm);continue
                c={m:count(cons,tables=tb,mode=m) for m in ('ours','kscan')+(('kprefix',) if tb is None or QK else ())+(('oracle',) if QK else ())};put('checks',dict(in_use=a_,question=nm,counts=c,equal=len(set(c.values()))==1));say('check',a_,nm,c,'equal' if len(set(c.values()))==1 else 'DIFFERENT',f'[{left():.0f} s left]')
        finally: P['r']=MIR[:2]
def certain(lib,qs,tbs):
    for q in qs:
        for tb in (None,*tbs):
            if left()<60 and not QK: skip(f'certain {lib} {q} {tb}');continue
            cell('tables',lib,q,ALL[q],['ours'],900,reps=1,tables=tb)
def path():
    lib='B100';query(lib,RUNNING);j=run('ours',600,binary='./cj_count');put('counters',dict(j,lib=lib,question='running question'));say('counters',{k:v for k,v in j.items() if k.startswith(('open','drop','whole','tested','count','library','super','group','tile','box','cand'))})
    T=lambda e:P['tm'][0][SYM.index(e)];show=lambda nm,a:' '.join(f'{nm[a[i]]}{a[i+1]}' for i in sorted(range(0,len(a),2),key=lambda i:-a[i+1]))
    query(lib,RUNNING,topk=(100,'tm',1));top=run('ours',600).get('top',[])
    if top:
        s=P['tm'][1];N=LIBS[lib][2];nm=query(lib,[c for c in RUNNING if c[:2]!=('mean','tm')]+[('mean','tm',f'>={top[-1]/(s*N):.4f}',None)]);j=run('ours',600,l=1,env={'CJ_PRINT':'400'})
        al=sorted((show(nm,a) for a in j.get('alloys',[])),key=lambda z:-sum(T(''.join(c for c in w if c.isalpha()))*int(''.join(c for c in w if c.isdigit())) for w in z.split()));put('best',dict(lib=lib,by='melting temperature',first=top[0]/(s*N),kth=top[-1]/(s*N),answers=j.get('count'),alloys=al));say('hottest',top[0]/(s*N),'to',top[-1]/(s*N),al[:3])
    for al in ('Mo Nb Ti V Zr'.split(),'Hf Mo Nb Ti Zr'.split()):
        t=sum(T(e) for e in al)/5;query(lib,[c for c in RUNNING if c[:2]!=('mean','tm')]+[('mean','tm',f'>{t:.6f}',None)]);n1=run('ours',600).get('count');put('best',dict(lib=lib,by='rank of equimolar '+''.join(al)+' by melting temperature',value=t,better=n1));say(''.join(al),t,'K, answers that melt higher',n1)
        if set(al)<=set(pool(LIBS[lib][0])): build('q1.txt',al,5,LIBS[lib][2],RUNNING,order='vec');n2=int(json.loads(sh(['./cj','ours','q1.txt','1']))['count']);put('best',dict(lib='one set',by='answers inside '+''.join(al),answers=n2));say('answers inside',''.join(al),n2)
def pairs():
    n=list(PAIRS)
    for lib in ('P40','M50'):
        for t in [(a,) for a in n]+list(itertools.combinations(n,2)):
            if left()<60 and not QK: skip(f'pairs {lib} {t}');continue
            cell('pairs' if lib=='P40' else 'pairs_'+lib,lib,' & '.join(t),sum((PAIRS[a] for a in t),[]),['ours'],300,reps=1)
def truth(*libs):
    for lib in libs:
        E,m,N=LIBS[lib];h=dp(names(lib),N,m)
        for q,t in (('fcc rule',int(h[8*N:].sum())),('bcc rule',int(h[:math.ceil(687*N/100)].sum()))):
            if left()<150 and not QK: skip('truth '+lib+' '+q);continue
            z=cell('counts',lib,q,ALL[q],['ours'],600,reps=1);c=z['count'] if z else None;put('truth',dict(lib=lib,question=q,dynamic_program=t,engine=c,equal=c is not None and int(c)==t));say('truth',lib,q,f'{t:,}',c is not None and int(c)==t)
def exact():
    import re
    jobs=[('audit',s,['audit_run.py',str(s),'40' if not QK else '4']) for s in (11,12,13,14)]+[('limits with a logarithm',s,['test_logs.py',str(s),'60' if not QK else '6']) for s in (71,72)]+[('agree',s,['test_agree.py',str(s),'60' if not QK else '5']) for s in (701,702)]+[('limits with every digit',s,['test_wide.py',str(s),'80' if not QK else '5']) for s in (81,82)]
    pr=[(n,s,subprocess.Popen([sys.executable,'-B',*a],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)) for n,s,a in jobs[:None if os.cpu_count()>3 else 2]]
    for n,s,p in pr:
        try: o=p.communicate(timeout=max(20,left()-20))[0].strip()
        except subprocess.TimeoutExpired: p.kill();skip(f'{n} seed {s}');continue
        w=o.split();g=lambda k:int(w[w.index(k)+1]);r=dict(test=n,seed=s,text=o[-500:])
        try: r.update(boxes=g('boxes'),candidates=g('candidates'),bad=g('errors')) if n=='audit' else r.update(checks=g('checks'),bad=g('bad'))
        except ValueError: r.update(bad=1)
        put('exact',r);say(n,s,{k:v for k,v in r.items() if k!='text'},o[-200:].replace('\n',' '));collect()
def s3():
    M_,G_='Miracle 2010','Guo and Liu 2011'
    for f,a in ((two,(M_,G_,(1,2),True)),(path,()),(certain,('B100',('running question',),TABLES)),(pairs,()),(two,(G_,M_,(1,2),True)),(two,(M_,G_,(6,3),False)),(truth,('B100',)),(exact,()),(certain,('B100',('light bcc','light fcc','narrow refractory'),(('all',1,2),('all',2,5)))),(two_checks,()),(certain,('B100',('Omega and fcc',),(('all',1,2),))),(two,(M_,G_,(.5,1.5,4,5),False)),(truth,('M100',)),(two,(G_,M_,(6,3),False)),(certain,('B100',('omega rule','Omega and bcc'),(('all',1,2),)))): part(f,*a)
def collect():
    R=dict(notebook='MAT-'+MODE,mode=MODE,env=ENV,threads=NT,seconds=round(time.time()-T0,1),**{k:v for k,v in DATA.items()})
    if MODE=='S2' and jl('rows'): R.update(kit_source='archive of the independent baselines, sha256 a1ebc90685f2a2ed215f5f1510f7f4e1d124a1788384c83c82504601cd15ade1',disagreements=len(jl('disagree')))
    if MODE=='S3': d=v_[idx(H15)]-MIR[0][idx(H15)];R.update(difference_pm={e:round(float(x),1) for e,x in zip(H15,d)},rms=float(np.sqrt((d*d).mean())),mean=float(d.mean()),largest=float(np.abs(d).max()));R.setdefault('checks',[]);R.setdefault('rows',[])
    R['summary']=dict(cells=sum(len(DATA.get(k,[])) for k in ('time','tables','drawn','pairs','counts')),disagreements=len(jl('disagree')),errors_in_tests=sum(x['bad'] for x in jl('exact')),truth=f"{sum(x['equal'] for x in jl('truth'))} of {len(jl('truth'))} equal",skipped=len(jl('skipped')),failed=len(jl('failed')));json.dump(R,open('out/result.tmp','w'));os.replace('out/result.tmp','out/result.json');return R
{'S1':lambda:part(s1),'S2':s2,'S3':s3}[MODE]();R=collect();say(json.dumps(R['summary']));say('finished in',R['seconds'],'s; load at the end',os.getloadavg())
