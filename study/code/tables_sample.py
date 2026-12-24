# How much of an exact answer hangs on the tables? Random sample of the library of 40 metals (five components, 1 at.%), rule Omega >= 1.1 and mismatch <= 6.6 %, alone and with the electron count.
# all / some: for every radius table and every pair table within (eps pm, eta kJ/mol) / for at least one. "mean error": eps is the root mean square over the atoms (closed form, as the engine asks it);
# "largest error": every single radius within eps (all corners of the box for "all"; for "some" the best radii, clipped towards one level that is found by bisection). Also other published tables of radii.
import sys,os,json,itertools,math
import numpy as np
sys.path.insert(0,os.environ.get('MAT_SRC','.'))
from mkquery import *
n=int(sys.argv[1]);rng=np.random.default_rng(20261225);I=idx(POOL40);Rg=8.314462618;t=.066
E=np.argsort(rng.random((n,40)),axis=1)[:,:5];cut=np.sort(np.argsort(rng.random((n,99)),axis=1)[:,:4]+1,axis=1);c=np.diff(np.concatenate([np.zeros((n,1),int),cut,np.full((n,1),100)],1),axis=1)/100
tabs={'Miracle':tab('MiracleRadius')[I],'Slater':tab('AtomicRadius')[I]*100,'covalent':tab('CovalentRadius')[I]};T=(c*P['tm'][0][I][E]).sum(1);H=np.rint(miedemaH()[np.ix_(I,I)]*10)/10;ve=(c*P['vec'][0][I][E]).sum(1);S=-Rg*(c*np.log(c)).sum(1);Q=np.zeros(n);W=np.zeros(n)
for i,j in itertools.combinations(range(5),2): Q+=4*H[E[:,i],E[:,j]]*c[:,i]*c[:,j];W+=4*c[:,i]*c[:,j]
def g(R): m=(c*R).sum(1);return np.sqrt(np.maximum((c*R*R).sum(1)-m*m,0))-t*m   # <= 0: the rule holds
R0=tabs['Miracle'][E];k=T*S/1100;om=lambda e:k>=np.abs(Q)+e*W;f0=g(R0);base=(f0<=1e-9)&om(0);V={'rule':np.ones(n,bool),'rule and VEC < 6.87':ve<6.87-1e-9,'rule and VEC >= 8':ve>=8-1e-9};out=dict(sample=n,accepted=float(base.mean()),radii={},errors=[])
for a in ('Slater','covalent'): b=(g(tabs[a][E])<=1e-9)&om(0);out['radii'][a]=dict(accepted=float(b.mean()),kept=float((b&base).sum()/base.sum()),jaccard=float((b&base).sum()/(b|base).sum()),largest_difference_pm=float(np.abs(tabs[a]-tabs['Miracle']).max()),mean_difference_pm=float(np.abs(tabs[a]-tabs['Miracle']).mean()));print(a,out['radii'][a])
def lowest(eps): # min over the box of the convex function std - t mean: radii clipped to one level z
    a=R0-eps;b=R0+eps;lo,hi=a.min(1),b.max(1)+60
    for _ in range(60):
        z=(lo+hi)/2;x=np.clip(z[:,None],a,b);m=(c*x).sum(1);s=np.sqrt(np.maximum((c*x*x).sum(1)-m*m,0));up=z<m+t*s;lo=np.where(up,z,lo);hi=np.where(up,hi,z)
    return np.minimum(g(np.clip(lo[:,None],a,b)),g(np.clip(hi[:,None],a,b)))
for eps,eta in ((1,0),(0,2),(1,2),(2,2),(2,5),(3,5),(4,0),(6,0),(6,2),(6,5)): # 6 pm: precision stated by Miracle et al. 2010
    d=eps*math.sqrt(1+t*t);mx=np.full(n,-1e9)
    for s in itertools.product((-1,1),repeat=5) if eps else [(0,)*5]: mx=np.maximum(mx,g(R0+eps*np.array(s)))
    lw=lowest(eps) if eps else f0;r=dict(eps=eps,eta=eta)
    for nm,v in V.items():
        b=(base&v).sum();r[nm]=dict(all_mean=float(((f0+d<=1e-9)&om(eta)&v).sum()/b),all_largest=float(((mx<=1e-9)&om(eta)&v).sum()/b),some_mean=float(((f0-d<=1e-9)&om(-eta)&v).sum()/b),some_largest=float(((lw<=1e-9)&om(-eta)&v).sum()/b))
    assert not ((f0+d<=0)&(mx>1e-9)).any() and not ((lw<=0)&(f0-d>1e-9)).any()
    out['errors'].append(r);print(eps,eta,{a:({x:round(y,3) for x,y in b.items()} if isinstance(b,dict) else b) for a,b in r.items()})
print(json.dumps(out))
