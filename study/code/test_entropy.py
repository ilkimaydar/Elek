# test_entropy.py - the entropy test on pairs of left amounts (cj.hpp of MAT-F2) against the oracle: every random query holds a limit on the entropy, half of them exactly at or next to the entropy of an alloy of the library.
# usage: MAT_TABLES=... CJ=./cj python3 -B test_entropy.py SEED CASES
import sys,os,subprocess,json,random,math
from mkquery import *
B=os.environ.get('CJ','./cj');seed=int(sys.argv[1]);n=int(sys.argv[2]);T=os.path.join(__import__('tempfile').gettempdir(),f'mat_ent_{seed}_{os.getpid()}.txt');random.seed(seed);bad=tot=nz=0;less=[0,0]
def go(md,*a,**e):
    r=subprocess.run([B,md,T,*map(str,a)],capture_output=True,text=True,env={**os.environ,**e});return json.loads(r.stdout) if r.returncode==0 else 'refused' if r.returncode==4 else {'count':-1,'hash':'x','error':r.stderr[:200]}
OTHER=[('mean','vec','>=8',None),('mean','vec',None,'<6.87'),('mean','tm','>=1800',None),('density',None,'<=9'),('delta',None,'<=6.6'),('hmix','>=-15','<=5'),('omega','>=1.1'),('std','chi',None,'<=0.15'),('lambda','>0.96',None),('gamma',None,'<1.175'),('hhi','<=4500')]
for it in range(n):
    m=random.choice([3,4,5,5,5,6,7]);E=random.choice([7,9,11]) if m<6 else random.choice([m+1,m+2]) if m==6 else m+1;N={3:random.choice([20,50,100]),4:random.choice([15,20,30,40]),5:random.choice([12,16,20,25]),6:random.choice([13,16,18]),7:random.choice([13,15])}[m]
    nmin=random.choice([1,1,1,2]) if 2*m<=N else 1;nmax=random.choice([None,None,max(nmin+1,N//2),max(nmin+1,int(N*.35))]);nmax=None if nmax and nmax*m<N else nmax;pool=random.sample(POOL40,E)
    while 1: # the entropy of a random alloy of the library
        c=sorted(random.sample(range(1,N),m-1));k=[b-a for a,b in zip([0]+c,c+[N])]
        if min(k)>=nmin and max(k)<=(nmax or N): break
    h=-math.fsum(x/N*math.log(x/N) for x in k);u=random.choice([0,0,1e-12,-1e-12,1e-9,-1e-9,1e-7,-1e-7]) if random.random()<.5 else random.uniform(-.2,.2);cons=[('entropy',max(.01,h+u))]+random.sample(OTHER,random.choice([0,1,1,2,3]))
    build(T,pool,m,N,cons,nmin=nmin,nmax=nmax,order=random.choice([None,'vec','r']));o=go('oracle');nz+=o['count']>0
    for md,e in (('kprefix',{}),('kprefix',{'CJ_NOENT':'1'}),('sets',{'CJ_SETPTS':'1e18'}),('sets',{'CJ_SETPTS':'1e18','CJ_NOENT':'1'}),('ours',{}),('ours',{'CJ_NOENT':'1'}),('kscan',{})):
        for l in (0,1):
            j=go(md,2,0,l,**e);tot+=1;ok=j!='refused' and j['count']==o['count'] and (not l or j['hash']==o['hash'])
            if not ok: bad+=1;print('MISMATCH',it,md,e,l,E,m,N,nmin,nmax,cons,o['count'],j if j=='refused' else (j['count'],j.get('error')))
            elif md=='kprefix' and not l: less['CJ_NOENT' in e]+=j['candidates_evaluated']
os.remove(T);print('seed',seed,'cases',n,'with answers',nz,'checks',tot,'bad',bad,'| alloys tested by the prefix search with the entropy test',int(less[0]),'without',int(less[1]))
sys.exit(bad>0)
