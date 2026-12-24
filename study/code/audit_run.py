# runs the audit build on random queries over the 1 at.% and 2 at.% grids, where boxes are large
import sys,subprocess,json,random
from mkquery import *
seed,n=int(sys.argv[1]),int(sys.argv[2]); random.seed(seed); tot=[0,0,0]; T=f'q_audit_{seed}.txt'; fam={}
for it in range(n):
    m=random.choice([4,5,5,5,6]); N=random.choice([50,100,100]) if m<6 else 50; E={4:9,5:7,6:7}[m]; pl=random.sample(POOL40,E)
    opts=[('mean','vec',random.uniform(3,7),random.uniform(6,11)),('delta',None,random.uniform(3,12)),('delta',random.uniform(2,5),random.uniform(6,12)),('mean','tm',random.uniform(900,2000),None),('density',None,round(random.uniform(5,13),1)),('std','chi',None,random.uniform(.1,.5)),('std','chi',random.uniform(.05,.2),random.uniform(.2,.5)),('range','chi',None,random.uniform(.6,1.4)),('entropy',random.uniform(.8,1.5)),('hmix',random.uniform(-40,-5),random.uniform(-5,10)),('omega',random.uniform(.6,3)),('hhi',100*random.randint(20,60)),('lambda',random.uniform(.05,1.2),None),('lambda',random.uniform(.1,.4),random.uniform(.5,1.5)),('gamma',None,random.uniform(1.05,1.35)),('lambda',random.uniform(.05,1.2),None),('std','mass',None,random.uniform(15,60)),('rstd','tm',None,random.uniform(10,40)),('std','tm',random.uniform(100,300),random.uniform(400,900)),('range','mass',None,random.uniform(40,150))]
    cons=random.sample(opts,random.choice([1,1,2,3])); build(T,pl,m,N,cons,order=random.choice([None,'vec','r']))
    r=subprocess.run(['./cj_audit',random.choice(['join','boxes']) if m<6 else 'join',T,'2',random.choice(['8','16'])],capture_output=True,text=True)
    j=json.loads(r.stdout); tot[0]+=j['audited_boxes'];tot[1]+=j['audited_candidates'];tot[2]+=j['audit_errors']
    for c in cons: fam[c[0]]=fam.get(c[0],0)+j['audited_boxes']
    if j['audit_errors']: print('ERROR',it,m,N,cons,j['audit_errors'])
print('seed',seed,'queries',n,'audited boxes %d candidates %d errors %d'%tuple(tot),{k:int(v) for k,v in fam.items()})
