# the published-ideas baseline (mode moore) against the independent oracle: counts must be equal for every bound type, leaf size and thread number
import sys,subprocess,json,random,os
sys.path.insert(0,os.environ['MAT_SRC'])
from mkquery import *
B=os.environ['CJ'];seed=int(sys.argv[1]);n=int(sys.argv[2]);T=os.path.join(__import__('tempfile').gettempdir(),f'mat_rv_{seed}.txt');random.seed(seed);bad=tot=nz=0
REAL=['vec','r','tm','chi','mass','vol','hhi','cov','ip']
def run(*a):
    r=subprocess.run([B,*map(str,a)],capture_output=True,text=True)
    if r.returncode==4: return 'refused'
    try: return json.loads(r.stdout)
    except Exception: print('FAIL',a,r.returncode,r.stderr[:300]);return {'count':-1}
for it in range(n):
    m=random.choice([3,4,5]);E=random.choice([7,9,11,13]);N={3:random.choice([20,33,50,100]),4:random.choice([12,20,30]),5:random.choice([10,14,20])}[m];pool=random.sample(POOL40,E);cons=[]
    y=lambda p:[int(x) for x in np.rint(P[p][0][idx(pool)]*P[p][1])]
    def att(p):
        v=y(p);e=random.sample(range(E),m);c=sorted(random.sample(range(1,N),m-1));k=[b-a for a,b in zip([0]+c,c+[N])];S=sum(v[i]*j for i,j in zip(e,k));return S/(P[p][1]*N),math.sqrt(N*sum(v[i]**2*j for i,j in zip(e,k))-S*S)/(P[p][1]*N)
    for _ in range(random.choice([1,1,2,2,3,4,5])):
        k=random.choice(['mean','std','rstd','delta','density','entropy','hmix','omega']);p=random.choice(REAL);a,b=sorted([random.uniform(.9,1.1)*att(p)[0] if random.random()<.3 else att(p)[0] for _ in 'ab']);s=random.choice(['lo','hi','two'])
        if k=='mean':cons.append(('mean',p,a if s!='hi' else None,b if s!='lo' else None))
        elif k in('std','rstd'):
            a,b=sorted([att(p)[1],att(p)[1]]);f=1 if k=='std' else 100/att(p)[0];cons.append((k,p,a*f if s!='hi' else None,b*f if s!='lo' else None))
        elif k=='delta':cons.append(('delta',None,random.uniform(2,12)) if random.random()<.6 else ('delta',random.uniform(2,5),random.uniform(6,12)))
        elif k=='density':cons.append(('density',None,round(random.uniform(5,13),1)))
        elif k=='entropy':cons.append(('entropy',random.uniform(.6,1.4)))
        elif k=='hmix':cons.append(('hmix',random.uniform(-40,-5),random.uniform(-5,10)))
        else:cons.append(('omega',random.uniform(.6,3)))
    one={};[one.__setitem__(c[0] if c[0] in('entropy','hmix','omega','density') else (c[0],c[1]),c) for c in cons];cons=list(one.values())
    if sum(c[0] in('std','rstd','delta') for c in cons)>4: continue
    nmin=random.choice([1,1,2]) if m*2<N//2 else 1;nmax=random.choice([None,None,N//2]);nmax=None if nmax and nmax*m<N else nmax
    build(T,pool,m,N,cons,nmin=nmin,nmax=nmax,order=random.choice([None,'vec','r','mass']));o=run('oracle',T)
    if o=='refused': continue
    nz+=o['count']>0
    for bt in (1,2,3):
        j=run('moore',T,random.choice([1,2]),random.choice([4,16,32,64]),bt,random.choice([.3,1,3]));tot+=1;ok=j!='refused' and j['count']==o['count'];bad+=not ok
        if not ok: print('MISMATCH',it,'bound',bt,E,m,N,nmin,nmax,cons,o['count'],j if j=='refused' else j['count'])
os.path.exists(T) and open(T,'w').close()
print('seed',seed,'queries',n,'nonempty',nz,'checks',tot,'bad',bad)
