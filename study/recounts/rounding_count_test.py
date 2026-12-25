# check of our count of the rounding errors: the bound W(c) -+ D as the engine computes it (32-bit floats, ../code/cj.hpp), against the same in 80-bit floats
import numpy as np, sys, os
sys.dont_write_bytecode=True
HERE=os.path.dirname(os.path.abspath(__file__)); os.environ.setdefault('MAT_TABLES',os.path.join(HERE,'..','..','elek','tables')); sys.path.insert(0,os.path.join(HERE,'..','code'))
from mkquery import P as T, SYM, POOL40
rng=np.random.default_rng(20261224); f=np.float32; L_=np.longdouble; u=2.0**-24; n=400000
r=np.array([T['r'][0][SYM.index(e)] for e in POOL40]).astype(np.int64); worst={}
for unit in (1,4,10):
  for N,g in ((20,4),(50,8),(100,16)):
    for t in (0.05,0.066,0.15,0.3):
        Y0=r*unit; k=rng.permuted(np.tile(np.arange(40),(n,1)),axis=1)[:,:5]; y=Y0[k]; p=y[:,4]; a=y[:,:4]-p[:,None]
        side=2**rng.integers(1,int(np.log2(g))+1,n); lo=1+side[:,None]*rng.integers(0,max(1,N//2),(n,4))
        lo=1+((lo-1)%(N)); lo=1+((lo-1)//side[:,None])*side[:,None]; keep=lo.sum(1)<=N-1; a,lo,side,p=a[keep],lo[keep],side[keep],p[keep]; h=side//2
        if len(a)==0: continue
        # sub-box 'lane': parent of side 'side' at lo, part j with half side h
        j=rng.integers(0,2,a.shape); w=h-1; rr=0.5*w[:,None]*np.ones((1,4)); l=lo; off=a*j*h[:,None]; c=l+j*h[:,None]+rr; alive=(l+j*h[:,None]).sum(1)<=N-1
        a,l,off,c,rr,p,j,h=(z[alive] for z in (a,l,off,c,rr,p,j,h))
        o1=off.sum(1); S1=(a*(l+rr)).sum(1); o2=(a*a*j*h[:,None]).sum(1).astype(float); S2=(a.astype(float)**2*(l+rr)).sum(1); Y=N*p.astype(float); K=t*t; kf=f(K)
        s=(o1.astype(f)+S1.astype(f)).astype(f); q=(o2.astype(f)+S2.astype(f)).astype(f); A=f(N)*q; gg=(s+Y.astype(f)).astype(f); S=s*s+kf*gg*gg; W=A-S; kY=(2*np.float64(kf)*Y).astype(f); s2=f(2*(f(1)+kf))*s; vr=np.abs(a.astype(f))*rr.astype(f); d=np.zeros(len(s),f)
        for i in range(4): d=d+np.abs((f(N)*a[:,i].astype(f)-kY)-s2)*vr[:,i]
        z=vr[:,0]+vr[:,1]+vr[:,2]+vr[:,3]; Z2=((f(1)+kf)*z*z*f(1.00001)); mg=f(2e-6)*(A+S)+f(1)+f(1e-6)*d; lowc=(W-d-Z2)  # without the margin, so that the error of the bound is seen
        upc=W+d
        aL=a.astype(L_); cL=c.astype(L_); sL=(aL*cL).sum(1); AL=N*(aL*aL*cL).sum(1); KL=L_(t)*L_(t) if False else L_(K); vL=N*p.astype(L_)+sL; SL=sL*sL+KL*vL*vL; WL=AL-SL; dL=(np.abs(N*aL-2*KL*N*p[:,None].astype(L_)-2*(1+KL)*sL[:,None])*np.abs(aL)*rr).sum(1); ZL=(np.abs(aL)*rr).sum(1); lowt=WL-dL-(1+KL)*ZL*ZL; upt=WL+dL
        e=np.maximum((lowc.astype(L_)-lowt).astype(float),0); e2=np.maximum((upt-upc.astype(L_)).astype(float),0); B=u*((31+24*K)*AL+24*SL).astype(float)+11*u*dL.astype(float); L2=((np.abs(aL)*cL).sum(1)**2).astype(float); mine=u*(9*AL.astype(float)+(16+24*K)*L2+18*SL.astype(float)+9*dL.astype(float)); M=33.5*u*(AL+SL).astype(float)+1+16.8*u*dL.astype(float); ok=AL>0
        th=(c.sum(1)/N).max(); worst[unit,N,t]=(max((e/B)[ok].max(),(e2/B)[ok].max()),max((e/mine)[ok].max(),(e2/mine)[ok].max()),(mine/B)[ok].max(),(B/M)[ok].max(),th,(L2/AL.astype(float))[ok].max())
for k_,v in worst.items(): print(k_,'error/printed %.3f error/count %.3f count/printed %.3f printed/margin %.3f theta %.3f L2/A %.3f'%v)
