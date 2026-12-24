# random agreement test: every method against the independent oracle (counts, set hashes, top-k values)
import sys,subprocess,json,random,os
sys.path.insert(0,os.environ['MAT_SRC'])
from mkquery import *
B=os.environ.get('CJ','./cj'); seed=int(sys.argv[1]); n=int(sys.argv[2]); T=os.path.join(__import__('tempfile').gettempdir(),f'mat_ag_{seed}.txt')
def run(mode,*a):
    r=subprocess.run([B,mode,T,*map(str,a)],capture_output=True,text=True)
    try: return json.loads(r.stdout)
    except Exception: print('FAIL',mode,a,r.returncode,r.stderr[:300]); return {'count':-1,'hash':'x','top':[]}
random.seed(seed); bad=0; tot=0; nz=0; refused=0; ntb=0; fam={}
REAL=['vec','r','tm','chi','mass','vol','hhi','cov','ip','ea','hf','tb','kappa']   # every property of the tables, small and large integers
def rows(pool,p):
    I=idx(pool); v,s_=P[p]; return [int(x) for x in np.rint(v[I]*s_)]
def attained(pool,m,N,p):   # integer values of a random member of the library: limits that are hit exactly
    y=rows(pool,p); e=random.sample(range(len(pool)),m); c=sorted(random.sample(range(1,N),m-1)); n=[b-a for a,b in zip([0]+c,c+[N])]
    S=sum(y[i]*k for i,k in zip(e,n)); V=N*sum(y[i]**2*k for i,k in zip(e,n))-S*S; return S,V,max(y[i] for i in e)-min(y[i] for i in e)
def limit(pool,m,N):
    k=random.choice(['mean','mean','std','std','rstd','range','delta','density','hhi','entropy','hmix','omega','lambda','lambda','gamma'])
    if k in('mean','std','rstd','range'):
        p=random.choice(REAL+['synth_small','synth_mid','synth_big','synth_neg']); s_=P[p][1]; a=attained(pool,m,N,p); b=attained(pool,m,N,p); side=random.choice(['lo','hi','two']); u=random.choice([1.0,1.0,1.0000001,0.9999999])
        if k=='rstd' and p=='synth_neg': p='mass'; s_=P[p][1]; a=attained(pool,m,N,p); b=attained(pool,m,N,p)
        f={'mean':lambda t:t[0]/(s_*N),'std':lambda t:math.sqrt(t[1])/(s_*N),'range':lambda t:t[2]/s_,'rstd':lambda t:100*math.sqrt(t[1])/max(1,abs(t[0]))}[k]; x,y=sorted((f(a)*u,f(b)*u)); return (k,p,x if side!='hi' else None,y if side!='lo' else None)
    if k=='lambda':
        a,b=sorted((random.uniform(.05,1.2),random.uniform(.1,3))); return ('lambda',f'>{a:.3f}' if random.random()<.8 else None,f'<={b:.3f}' if random.random()<.4 else None) if random.random()<.9 else ('lambda',None,f'<{b:.3f}')
    if k=='gamma': a=random.uniform(1.05,1.35); return ('gamma',None,f'<{a:.3f}') if random.random()<.7 else ('gamma',f'>={a-random.uniform(.02,.2):.3f}',f'<={a:.3f}')
    if k=='delta': return ('delta',None,random.uniform(2,12)) if random.random()<.6 else ('delta',random.uniform(2,5),random.uniform(6,12))
    if k=='density': return ('density',None,round(random.uniform(5,13),1)) if random.random()<.5 else ('density',round(random.uniform(3,8),1),None)
    return {'hhi':('hhi',100*random.randint(20,60)),'entropy':('entropy',random.uniform(.8,1.4)),'hmix':('hmix',random.uniform(-40,-5),random.uniform(-5,10)),'omega':('omega',random.uniform(.6,3))}[k]
for it in range(n):
    for nm,lo,hi in (('synth_small',1,50),('synth_mid',1,20000),('synth_big',1,random.choice([10**6,4*10**6,3*10**7])),('synth_neg',-300000,300000)): P[nm]=(np.array([random.randint(lo,hi) for _ in range(118)],float),1)
    m=random.choice([3,4,5,6,6,7,8]) if not os.environ.get('MAT_M') else random.choice([int(x) for x in os.environ['MAT_M'].split(',')]); E=random.choice([7,9,11,13]) if m<6 else (random.choice([7,8,9]) if m==6 else random.choice([m,m+1])); N={3:random.choice([12,20,33,50,100]),4:random.choice([10,15,20,24,30]),5:random.choice([10,14,20]),6:random.choice([10,13,16,18]),7:random.choice([10,13,15]),8:random.choice([11,13,14])}[m]; pool=random.sample(POOL40,E)
    def sign(c):
        if c[0] in('density','hhi','entropy','omega','lambda','gamma') or random.random()<.5: return c
        lo,hi=c[-2:]; return c[:-2]+(None if lo is None else f'>{lo!r}',None if hi is None else f'<{hi!r}')
    cons=[sign(limit(pool,m,N)) for _ in range(random.choice([0,1,1,2,2,3,4,5,6]))]
    if sum(c[0]=='gamma' for c in cons)>1: continue
    if sum(c[0] in('std','rstd','delta','lambda') for c in cons)>3 or sum(c[0]=='range' for c in cons)>4: continue
    tk=random.choice([None,(random.choice([1,10,50]),random.choice(['tm','vec','mass','synth_big','synth_neg']),random.choice([1,-1]))])
    nmin=random.choice([1,1,1,2]) if m*2<N//2 else (random.choice([1,2]) if m>5 and 2*m<=N else 1); nmax=random.choice([None,None,max(nmin+1,N//2),max(nmin+1,int(N*.35)),max(nmin+1,-(-N//m)+random.choice([0,1,2]))])
    if nmax and nmax*m<N: nmax=None
    tb=None
    if any(c[0] in('hmix','omega','delta') for c in cons) and random.random()<.6: tb=(random.choice(['all','some']),0 if any(c[0] in('lambda','gamma') for c in cons) or random.random()<.3 else random.choice([.5,1,2]),random.choice([0,.2,1,2,5,9]))
    ntb+=tb is not None
    order=random.choice([None,'vec','r','mass'])
    try: build(T,pool,m,N,cons,nmin=nmin,nmax=nmax,topk=tk,order=order,tables=tb)
    except ValueError: tb=None;ntb-=1;build(T,pool,m,N,cons,nmin=nmin,nmax=nmax,topk=tk,order=order)
    g=random.choice([1,2,4,8,16])
    ms=['ours','join','enum','prefix','sets','kprefix','kscan']+(['boxes','kdjoin'] if m<6 else [])
    def go(md,*a):
        r=subprocess.run([B,md,T,*map(str,a)],capture_output=True,text=True)
        if r.returncode==4: return 'refused'
        try: return json.loads(r.stdout)
        except Exception: print('FAIL',md,a,r.returncode,r.stderr[:300]); return {'count':-1,'hash':'x','top':[]}
    for c in cons: fam[c[0]]=fam.get(c[0],0)+1
    SETP=random.choice(['0','30000','1e18']); os.environ['CJ_SETPTS']=SETP; K=('kprefix','kscan') # these two refuse values that do not fit their 32-bit kernel
    o=go('oracle')
    if o=='refused':
        refused+=1; w=[go(md,2,g) for md in ms]; tot+=len(ms); k=sum(x!='refused' for x in w); bad+=k
        if k: print('NOT REFUSED BY ALL',it,cons)
        continue
    if tk:
        for md in ms:
            j=go(md,2,g)
            if j=='refused' and md in K: continue
            ok=(j!='refused' and j['top']==o['top']); tot+=1; bad+=(not ok)
            if not ok: print('TOPK',it,md,g,E,m,N,nmin,nmax,cons,tk)
        x=open(T).read().split('\n'); open(T,'w').write('\n'.join(y for y in x if not y.startswith('topk'))); o=go('oracle')
    nz+=o['count']>0
    if m<6 and not any(c[0]=='range' for c in cons) and not(tb and tb[2]):
        for bt in (1,2,3):
            j=go('moore',2,random.choice([4,16,32,64]),bt,random.choice([.3,1,3])); ok=(j!='refused' and j['count']==o['count']); tot+=1; bad+=(not ok)
            if not ok: print('RIVAL',it,'bound',bt,E,m,N,nmin,nmax,cons,o['count'],j if j=='refused' else j['count'])
    for md,pl in [(x,0) for x in ms]+[('join',1)]:
        for l in (0,1):
            j=go(md,2,g,l,pl)
            if j=='refused' and md in K: continue
            ok=(j!='refused' and j['count']==o['count'] and (l==0 or j['hash']==o['hash'])); tot+=1; bad+=(not ok)
            if not ok: print('MISMATCH',tb,it,md,'plain' if pl else '','list' if l else 'count','g',g,E,m,N,nmin,nmax,cons,o['count'],j if j=='refused' else j['count'])
print('seed',seed,'cases',n,'nonempty',nz,'with table tolerance',ntb,'refused',refused,'checks',tot,'bad',bad,'limits',sum(fam.values()),fam)
