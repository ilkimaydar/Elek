# two_tables.py - does an answer that holds for every table of radii within eps survive a real change of the table? Exact counts on the 53,867,048,235 six-metal alloys of Huang et al.
# Tables: Miracle et al. 2010 (matminer 0.10.1, whole pm) and Guo and Liu 2011, Table 1 (0.1 pm). Each is once the table in use and once the one that replaces it. Rule: Omega >= 1.1 and mismatch <= 6.6 percent, alone and with VEC < 6.87. Modes QUICK, FULL. Counts only, no times.
import os,sys,json,subprocess,time,csv,hashlib
MODE=sys.argv[1];QK=MODE=='QUICK';T0=time.time();os.makedirs('out',exist_ok=True)
import mkquery as Q
from mkquery import *
from questions import *
NT=str(os.environ.get('MAT_THREADS',os.cpu_count()))
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
if not os.path.exists('cj'):
    r=subprocess.run('g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w -o cj main.cpp'.split(),capture_output=True,text=True)
    if r.returncode: raise SystemExit(r.stderr[:2000])
B={r[0]:float(r[1]) for r in csv.reader(l for l in open('guo_liu_2011_radii.csv') if not l.startswith('#')) if r[0]!='element'};v=np.full(118,np.nan)
for e,x in B.items(): v[SYM.index(e)]=100*x
MIR=(P['r'][0].copy(),1,1);GUO=(v,10,10) # values in pm, units per pm in the query, factor for the error given to the builder
I=idx(H15);d=v[I]-MIR[0][I];TB={'Miracle 2010':MIR,'Guo and Liu 2011':GUO}
R=dict(mode=MODE,difference_pm={e:round(float(x),1) for e,x in zip(H15,d)},rms=float(np.sqrt((d*d).mean())),mean=float(d.mean()),largest=float(np.abs(d).max()),rows=[],checks=[],sources={f:hashlib.sha256(open(f,'rb').read()).hexdigest() for f in sorted(os.listdir('.')) if f.endswith(('.hpp','.cpp','.py','.md','.csv'))});say('tables differ by',{k:(round(x,2) if isinstance(x,float) else x) for k,x in R.items() if k in('rms','mean','largest','difference_pm')})
OTHER=[('rstd','r_b',None,'<=6.6')];A=[('delta',None,'<=6.6')];OM=[('omega','>=1.1')]
pl,N,lo,hi=(H15,100,5,35) if not QK else (H15[3:12],24,1,10)
def ask(cons,tables=None,mode='ours'):
    build('q.txt',pl,6,N,cons,nmin=lo,nmax=hi,order='vec',tables=tables,strict=True);r=subprocess.run(['./cj',mode,'q.txt',NT,'0'],capture_output=True,text=True)
    if r.returncode: raise SystemExit(r.stderr[:300])
    j=json.loads(r.stdout);return int(j['count']),int(j['library'])
for a_,b_ in (('Miracle 2010','Guo and Liu 2011'),('Guo and Liu 2011','Miracle 2010')): # table in use, table that replaces it
    P['r']=TB[a_][:2];P['r_b']=TB[b_][:2];F=TB[a_][2]
    for nm,x in (('Omega and mismatch',OM),('Omega, mismatch, VEC < 6.87',OM+BCC)):
        a,L=ask(A+x);b,_=ask(OTHER+x);ab,_=ask(A+OTHER+x);R['rows'].append(dict(in_use=a_,then=b_,question=nm,library=L,accepted=a,accepted_then=b,both=ab));say('in use',a_,'then',b_,'|',nm,'| library',f'{L:,}','| accepted',f'{a:,}','then',f'{b:,}','both',f'{ab:,}','| still pass',round(ab/a,4),'| new ones already known',round(ab/b,4))
        for eps in (.5,1,1.5,2,2.5,3,4,5,6): # 6 pm: the precision that Miracle et al. 2010 state
            al,_=ask(A+x,('all',F*eps,0));alb,_=ask(A+OTHER+x,('all',F*eps,0));so,_=ask(A+x,('some',F*eps,0));sob,_=ask(A+OTHER+x,('some',F*eps,0))
            R['rows'].append(dict(in_use=a_,then=b_,question=nm,eps=eps,every_table=al,every_table_still_pass=alb,some_table=so,some_table_and_then=sob,share_every=al/a,still_pass=alb/al if al else None,some_over_accepted=so/a,new_ones_known=sob/b))
            say('   ',eps,'pm | every table',f'{al:,}',round(al/a,4),'of the answers, still pass',round(alb/al,5) if al else '-','| some table',f'{so:,}',round(so/a,3),'times the answers, holds',round(sob/b,6),'of the new ones');json.dump(R,open('out/result.json','w'))
    # some of the numbers by a full scan and by the prefix search, in the small mode also by the exhaustive test of one candidate at a time
    for nm,x,tb in (('both tables',A+OTHER+OM,None),('every table 2 pm and the other',A+OTHER+OM,('all',2*F,0)),('some table 1 pm and the other',A+OTHER+OM,('some',F,0))):
        c={m:ask(x,tb,m)[0] for m in ('ours','kscan','kprefix')+(('oracle',) if QK else ())};R['checks'].append(dict(in_use=a_,question=nm,counts=c,equal=len(set(c.values()))==1));say('check',a_,nm,c,'equal' if len(set(c.values()))==1 else 'DIFFERENT')
R['seconds']=round(time.time()-T0,1);json.dump(R,open('out/result.json','w'));say('finished in',R['seconds'],'s; checks equal',sum(c['equal'] for c in R['checks']),'of',len(R['checks']))
