# Limits whose coefficients need more than 32 bits (density and supply index with every published digit of the molar masses): each question is set so that alloys of the library lie inside the band
# that the rounded coefficients leave open. Truth: whole numbers of any size in Python, own formulas, no code shared with the engine. "rounded wrong": questions that the rounded coefficients alone would answer wrongly.
import sys,os,json,random,itertools,subprocess,math
from fractions import Fraction as F
from decimal import Decimal as D
import numpy as np
sys.path.insert(0,os.environ['MAT_SRC'])
from mkquery import *
B=os.environ['CJ'];seed,n=int(sys.argv[1]),int(sys.argv[2]);random.seed(seed);T=os.path.join(__import__('tempfile').gettempdir(),f'mat_wd_{seed}.txt');bad=checks=0;old=band=settled=wides=0;kinds={}
DIR=os.environ['MAT_TABLES'].rstrip('/')+'/';col=lambda f:[D(l.split()[0]) if l.split() and l.split()[0][0].isdigit() else None for l in open(DIR+f+'.table')]
MASS,VOL,HHI=col('AtomicWeight'),col('MolarVolume'),col('HHIp') # the digits of the files, as decimals
for it in range(n):
    m=random.choice([3,4,5,6]);E=m+random.choice([1,2,3]);N=random.choice([14,20,33,50] if m<5 else ([14,20,24] if m==5 else [12,15]));nm=random.sample(POOL40,E);ix=[SYM.index(s) for s in nm]
    al=[(e,tuple(b-a for a,b in zip((0,)+c,c+(N,)))) for e in itertools.combinations(range(E),m) for c in itertools.combinations(range(1,N),m-1)]
    if len(al)>40000: continue
    M=[int(MASS[i]*10**8) for i in ix];V=[int(VOL[i]*10**8) for i in ix];H=[int(HHI[i]) for i in ix];assert all(D(a)==MASS[i]*10**8 for a,i in zip(M,ix))
    den=[(sum(M[i]*x for i,x in zip(*a)),sum(V[i]*x for i,x in zip(*a))) for a in al];sup=[(sum(M[i]*H[i]*x for i,x in zip(*a)),sum(M[i]*x for i,x in zip(*a))) for a in al]
    cons=[];tests=[]
    for k in random.choice([('density',),('hhi',),('density','hhi'),('density','hhi')]):
        L_=den if k=='density' else sup;d=random.choice([3,4,5,6] if k=='density' else [0,1,2,3]);fl=np.array([a_/b_ for a_,b_ in L_])*10.0**d;off=np.abs(fl-np.rint(fl));near=np.argsort(np.where(off<1e-7,9,off));p,q=L_[int(near[min(len(near)-1,int(random.expovariate(.3)))])] if random.random()<.85 else random.choice(L_);w=F(round(F(p,q)*10**d),10**d);s=str(D(w.numerator)/D(w.denominator));op=random.choice(['<=','<'])
        if k=='density' and random.random()<.4: # a window or a lower limit
            lo=F(round(F(*random.choice(den))*10**d),10**d);lo=min(lo,w);cons.append(('density','>='+str(D(lo.numerator)/D(lo.denominator)),op+s));tests.append(lambda j,lo=lo,w=w,op=op:F(*den[j])>=lo and (F(*den[j])<w or op=='<=' and F(*den[j])==w))
        else: cons.append(('density',None,op+s) if k=='density' else ('hhi',op+s));L=den if k=='density' else sup;tests.append(lambda j,L=L,w=w,op=op:L[j][0]*w.denominator<L[j][1]*w.numerator or op=='<=' and L[j][0]*w.denominator==L[j][1]*w.numerator)
        kinds[k]=kinds.get(k,0)+1
    if random.random()<.5: # another limit beside it; its truth comes from the exhaustive mode of the engine
        extra=random.choice([('delta',None,'<=6.6'),('omega','>=1.1'),('entropy','>=1.2'),('mean','vec',None,'<6.87'),('hmix','>=-15','<=5')])
    else: extra=None
    truth=None
    if extra is None: truth=sum(all(t(j) for t in tests) for j in range(len(al)))
    build(T,nm,m,N,cons+([extra] if extra else []),order=random.choice([None,'vec','r']));txt=open(T).read();wides+=txt.count('linx');res={}
    # what the rounded coefficients alone would say (outer limits, no exact line)
    open(T+'r','w').write('\n'.join(l for l in txt.split('\n') if not l.startswith('linx')))
    ms=[('oracle',[],{}),('ours',['2','0'],{}),('join',['2','4'],{}),('join',['1','4','0','1'],{}),('join',['1','2'],{'CJ_NOKERNEL':'1'}),('sets',['1','4'],{'CJ_SETPTS':'0'}),('sets',['1','4'],{'CJ_SETPTS':'1e18'}),('kprefix',['1','4'],{}),('kscan',['1','4'],{}),('prefix',['1'],{}),('enum',['1'],{})]
    if m<6: ms+=[('boxes',['1'],{}),('kdjoin',['1'],{})]+[('moore',['1','16',str(b)],{}) for b in (1,2,3)]
    for md,a,env in ms:
        p=subprocess.run([B,md,T,*a],capture_output=True,text=True,env={**os.environ,**env})
        if p.returncode==4 and md in('sets','kprefix','kscan'): continue
        j=json.loads(p.stdout) if p.returncode==0 else {'count':-1,'text':p.stderr[:200]}
        if truth is None and md=='oracle': truth=int(j['count']);continue
        checks+=1;ok=int(j['count'])==truth;bad+=not ok;settled+=j.get('log_settled',0) or 0
        if not ok: print('WRONG',it,md,a,env,m,E,N,nm,cons,extra,'truth',truth,'got',j)
    r=subprocess.run([B,'oracle',T+'r'],capture_output=True,text=True);old+=r.returncode==0 and int(json.loads(r.stdout)['count'])!=truth
print('seed',seed,'questions',n,kinds,'limits with more than 32 bits',wides,'| checks',checks,'bad',bad,'| settled exactly',int(settled),'| questions that the rounded coefficients alone get wrong',old)
