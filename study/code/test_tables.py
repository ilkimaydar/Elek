# The two identities behind answers that hold for every table (or for some table), tested without the engine and then against it.
# For every alloy of a small library: (1) the closed form; (2) the worst (best) table written down in the proof, which must reach exactly the closed form; (3) random tables, which must never go beyond it;
# (4) all 2^m corners of the box "every radius within eps", which lies inside the set of the theorem. Then the counts of the engine for the same questions.
import sys,os,json,random,itertools,subprocess,math
import numpy as np
sys.path.insert(0,os.environ['MAT_SRC'])
from mkquery import *
B=os.environ['CJ'];seed,n=int(sys.argv[1]),int(sys.argv[2]);random.seed(seed);rng=np.random.default_rng(seed);T=os.path.join(__import__('tempfile').gettempdir(),f'mat_tb_{seed}.txt');Rg=8.314462618
tot=dict(alloys=0,forms=0,random_tables=0,corners=0,engine=0,bad=0,certain=0,possible=0,plain=0,near=0)
def flag(ok,what,*a):
    k=int(np.sum(~ok)) if isinstance(ok,np.ndarray) else int(not ok);tot['bad']+=k
    if k: print('BAD',what,k,*a)
for it in range(n):
    m=random.choice([3,4,5]);E=random.choice([6,7,8]) if m<5 else random.choice([6,7]);N=random.choice([10,14,20] if m<5 else [10,12]);nm=random.sample(POOL40,E);I=idx(nm)
    r=P['r'][0][I];H=np.rint(miedemaH()[np.ix_(I,I)]*10)/10;Tm=np.rint(P['tm'][0][I]*100)/100;eps=random.choice([.5,1,2,3]);eta=random.choice([.4,1,2,5])
    sets=np.array(list(itertools.combinations(range(E),m)));cuts=np.array(list(itertools.combinations(range(1,N),m-1)));am=np.diff(np.concatenate([np.zeros((len(cuts),1),int),cuts,np.full((len(cuts),1),N)],1),axis=1)
    e=np.repeat(sets,len(am),0);c=np.tile(am,(len(sets),1))/N;R=r[e];mean=(c*R).sum(1);sd=np.sqrt(np.maximum((c*R*R).sum(1)-mean**2,0));S=-Rg*(c*np.log(c)).sum(1);tm=(c*Tm[e]).sum(1)
    pr=list(itertools.combinations(range(m),2));w=np.stack([4*c[:,a]*c[:,b] for a,b in pr],1);h=np.stack([H[e[:,a],e[:,b]] for a,b in pr],1);Q=(w*h).sum(1);W=w.sum(1);n_=len(e);tot['alloys']+=n_
    t=random.choice([3,5,6.6,6.6,9])/100;low=random.random()<.25;om=random.choice([.8,1.1,1.1,2]);u=fine(r,N);D=shift_units(Fr(str(round(100*t,3)))/100,Fr(str(eps)),u);ex=D/u*t/math.sqrt(1+t*t) # the error that the rounded shift stands for
    assert ex>=eps-1e-12 and ex<eps+1.0/u
    f=sd-t*mean;s=-1 if low else 1;worst=s*f+ex*math.sqrt(1+t*t);best=s*f-ex*math.sqrt(1+t*t) # limit holds if s f <= 0
    U=np.where(sd[:,None]>1e-9,(R-mean[:,None])/np.maximum(sd,1e-9)[:,None],0);ct,st_=1/math.sqrt(1+t*t),t/math.sqrt(1+t*t)
    def val(x): a=(c*x).sum(1);return s*(np.sqrt(np.maximum((c*x*x).sum(1)-a*a,0))-t*a)
    ok=sd>ex*ct+1e-9 # below that the spread can be made zero and the upper limit holds for some table anyway
    e1=ex*(ct*U-st_)*s;v1=val(R+e1);v0=val(R-e1);flag(np.abs((v1-worst))[ok]<1e-6,'worst table');flag(np.abs((v0-best))[ok]<1e-6,'best table');tot['forms']+=2*int(ok.sum())
    flag((c*e1*e1).sum(1)<=ex*ex*(1+1e-9),'size of the worst error')
    if not low: flag((best<=0)[~ok],'small spread')
    for _ in range(20):
        z=rng.normal(size=R.shape)*rng.choice([.2,1,5],size=(1,m));z*=(ex/np.sqrt((c*z*z).sum(1)))[:,None];v=val(R+z);flag((v<=worst+1e-7),'random radii above the worst');flag((v>=best-1e-7)[ok],'random radii below the best');tot['random_tables']+=2*n_
    cw=np.full(n_,-1e9);cb=np.full(n_,1e9)
    for z in itertools.product((-1,1),repeat=m): v=val(R+eps*np.array(z));cw=np.maximum(cw,v);cb=np.minimum(cb,v);tot['corners']+=n_
    flag(cw<=worst+1e-7,'corner above the worst');flag((cb>=best-1e-7)[ok],'corner below the best')
    kts=tm*S/(om*1000);qa,qs=np.abs(Q)+eta*W,np.abs(Q)-eta*W
    for _ in range(10):
        z=rng.uniform(-eta,eta,size=h.shape);q=np.abs((w*(h+z)).sum(1));flag((q<=qa+1e-9)&(q>=qs-1e-9),'random pair table');tot['random_tables']+=n_
    x=np.abs((w*(h+eta*np.where(Q>=0,1,-1)[:,None])).sum(1));flag(np.abs(x-qa)<1e-9,'worst pair table')
    lam=np.clip(np.where(W>0,np.abs(Q)/(np.maximum(eta*W,1e-12)),0),0,1);x=np.abs((w*(h-eta*(lam*np.sign(Q))[:,None])).sum(1));flag(np.abs(x-np.maximum(qs,0))<1e-9,'best pair table')
    base=(s*f<=0)&(kts>=np.abs(Q));al=(worst<=0)&(kts>=qa);so=(best<=0)&(kts>=qs);near=(np.abs(worst)<1e-9)|(np.abs(best)<1e-9)|(np.abs(kts-qa)<1e-9)|(np.abs(kts-qs)<1e-9)|(np.abs(f)<1e-9);tot['near']+=int(near.sum())
    lim=f'{100*t:.3f}'.rstrip('0').rstrip('.');cons=[('delta',f'>={lim}',None) if low else ('delta',None,f'<={lim}'),('omega',f'>={om}')]
    for name,want,tb in (('plain',base,None),('certain',al,('all',eps,eta)),('possible',so,('some',eps,eta))):
        tot[name]+=int(want.sum())
        if min(fine(r,N)*r)-D<=0: continue
        build(T,nm,m,N,cons,tables=tb,order=random.choice([None,'vec','r']))
        for md in ('oracle','ours','sets','join','kprefix','prefix'):
            j=json.loads(subprocess.run([B,md,T,'1','4'],capture_output=True,text=True).stdout);tot['engine']+=1;ok_=abs(j['count']-want.sum())<=near.sum();flag(ok_,'engine '+name+' '+md,m,E,N,cons,tb,j['count'],int(want.sum()))
print('seed',seed,'cases',n,tot)
