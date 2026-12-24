# Limits with a logarithm, tested where rounding can hurt: every question is set so that at least one alloy of the library lies within a relative 1e-9 to 1e-13 of the limit.
# Truth: 50 digits (Python decimal), physical units, public tables, no code shared with the engine. The third number says how many of these questions the table of rounded entropies alone would answer wrongly.
import sys,os,json,random,itertools,subprocess,math,re
from decimal import Decimal as D,getcontext
import numpy as np
sys.path.insert(0,os.environ['MAT_SRC'])
from mkquery import *
getcontext().prec=50;B=os.environ['CJ'];seed,n=int(sys.argv[1]),int(sys.argv[2]);random.seed(seed);T=os.path.join(__import__('tempfile').gettempdir(),f'mat_lg_{seed}.txt');RD=D('8.314462618')
P['one']=(np.ones(118),1);bad=checks=old=near=settled=0;clo=1.0;kinds={}
def exact(L,Rr): return L/Rr-1 if Rr>0 else D(1)
for it in range(n):
    m=random.choice([3,4,5,6]);E=m+random.choice([1,2]);N=random.choice([14,20,33,50] if m<5 else ([14,20,24] if m==5 else [12,15]));nm=random.sample(POOL40,E);kind=random.choice(['omega','omega','lambda','entropy']);tb=random.choice([None,None,('all',0,2),('some',0,2)]) if kind=='omega' else None
    I=idx(nm);r=[int(x) for x in P['r'][0][I]];Tm=[int(x) for x in np.rint(P['tm'][0][I]*100)];H=[[int(x) for x in z] for z in np.rint(miedemaH()[np.ix_(I,I)]*10)];phi=[D(0)]+[-(D(k)/N)*(D(k)/N).ln() for k in range(1,N)]+[D(0)];rnd=[int((p*10**8).to_integral_value()) for p in phi]
    al=[(e,tuple(b-a for a,b in zip((0,)+c,c+(N,)))) for e in itertools.combinations(range(E),m) for c in itertools.combinations(range(1,N),m-1)]
    if len(al)>60000: continue
    eta=0 if tb is None else (20 if tb[0]=='all' else -20)
    def parts(a): # (left without the entropy, entropy, rounded entropy, right): the limit holds if left * S >= w * right
        e,k=a;S=sum(phi[x] for x in k);z=sum(rnd[x] for x in k)
        if kind=='omega':
            t=sum(Tm[i]*x for i,x in zip(e,k));q=sum(H[e[i]][e[j]]*k[i]*k[j] for i in range(m) for j in range(i));p=sum(k[i]*k[j] for i in range(m) for j in range(i));return D(t)/(100*N)*RD,S,z,D(4*(abs(q)+eta*p))/(10*N*N)*1000
        if kind=='lambda': s1=sum(r[i]*x for i,x in zip(e,k));v=N*sum(r[i]**2*x for i,x in zip(e,k))-s1*s1;return RD,S,z,D(v)*10000/(D(s1)*s1)
        return D(1),S,z,D(1)
    X=[parts(a) for a in al];pick=random.choice([x for x in X if x[3]>0] or [None])
    if pick is None: continue
    w=pick[0]*pick[1]/pick[3];w=D(str((w*(1+random.choice([-1,1])*D(10)**(-random.choice([D('8.6'),9,10,11,12,13])))).quantize(D(1).scaleb(w.adjusted()-22))));kinds[kind]=kinds.get(kind,0)+1
    if not(D('0.001')<w<D(1000)): continue
    f=lambda x:x[0]*x[1]>=w*x[3] if x[3]>0 else True;truth=sum(map(f,X));tab_=sum((x[0]*x[2]/10**8>=w*x[3] if x[3]>0 else True) for x in X);old+=tab_!=truth;near+=sum(abs(x[0]*x[1]/(w*x[3])-1)<D('1e-8') for x in X if x[3]>0)
    s=format(w,'f');cons=[(kind,'>='+s)] if kind!='lambda' else [('lambda','>='+s,None)]
    build(T,nm,m,N,cons,order=random.choice([None,'vec','r']),tables=tb);res={}
    ms=[('oracle',[],{}),('ours',['2','0'],{}),('join',['2','4'],{}),('join',['2','8','1'],{}),('join',['1','4','0','1'],{}),('join',['1','2'],{'CJ_NOKERNEL':'1'}),('sets',['1','4'],{'CJ_SETPTS':'0'}),('sets',['1','4'],{'CJ_SETPTS':'1e18'}),('kprefix',['1','4'],{}),('kscan',['1','4'],{}),('prefix',['1'],{}),('enum',['1'],{})]
    if m<6: ms+=[('boxes',['1'],{}),('kdjoin',['1'],{})]+([('moore',['1','16',str(b)],{}) for b in (1,2,3)] if tb is None else [])
    for md,a,env in ms:
        p=subprocess.run([B,md,T,*a],capture_output=True,text=True,env={**os.environ,**env})
        if p.returncode==4 and md in('sets','kprefix','kscan'): continue
        j=json.loads(p.stdout) if p.returncode==0 else {'count':-1,'text':p.stderr[:200]};checks+=1;ok=int(j['count'])==truth;bad+=not ok
        if not ok: print('WRONG',it,kind,tb,md,a,env,m,E,N,nm,'limit',s,'truth',truth,'got',j)
        settled+=j.get('log_settled',0) or 0;clo=min(clo,j.get('log_closest',1) or 1)
print('seed',seed,'questions',sum(kinds.values()),kinds,'| checks',checks,'bad',bad,'| alloys within 1e-8 of the limit',near,'| settled with 19 digits',int(settled),'closest %.1e'%clo,'| questions that the rounded table alone gets wrong',old)
