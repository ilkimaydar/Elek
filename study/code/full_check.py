# full_check.py - two checks of the designer's query on the whole main library (40 metals, five per alloy, steps of one percent, 2,476,989,523,008 alloys). Plan: PLAN_MAT_S4.md
# RECOUNT: full_recount.cpp, a program that shares no code with the search, goes through all 658,008 sets of metals in physical units; the sets are dealt out to 24 parts, every part is saved at once, no time is used
# SCAN: our search, the prefix search and the scan, which tests every alloy, one after the other on a machine of their own; seconds are measured, the scan runs once
# usage: python3 run_job.py full_check.py RECOUNT|SCAN     MAT_QUICK=1: the same on 14 metals in steps of five percent
import os,sys,json,subprocess,time,hashlib
MODE=sys.argv[1];QK=bool(os.environ.get('MAT_QUICK'));T0=time.time();LIMIT=float(os.environ.get('MAT_SHORT_S',1640));os.makedirs('out',exist_ok=True);os.environ['MAT_SRC']=os.getcwd()
from mkquery import build
from questions import pool,RUNNING
NT=int(os.environ.get('MAT_THREADS',len(os.sched_getaffinity(0))));left=lambda:LIMIT-(time.time()-T0);E,N,P=(14,20,3) if QK else (40,100,24);WANT=2740276679 # count of the search on another machine, results/local_counts_engine10.jsonl
R=dict(mode=MODE,quick=QK,cpu=[l.split(':')[1].strip() for l in open('/proc/cpuinfo') if l.startswith('model name')][:1],threads=NT,load_at_start=os.getloadavg(),sources={f:hashlib.sha256(open(f,'rb').read()).hexdigest() for f in sorted(os.listdir('.')) if f.endswith(('.hpp','.cpp','.py','.md'))})
def save(): R['seconds']=round(time.time()-T0,1);json.dump(R,open('out/result.tmp','w'));os.replace('out/result.tmp','out/result.json')
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
if MODE=='RECOUNT':
    subprocess.run('g++ -O3 -march=native -fopenmp -w -o full_recount full_recount.cpp'.split(),check=True)
    def run(metals,n,parts,part,env=None):
        open('t.txt','w').write(subprocess.run([sys.executable,'-B','full_tables.py',','.join(metals)],capture_output=True,text=True,check=True).stdout)
        return json.loads(subprocess.run(['./full_recount','t.txt',str(n),str(NT),str(parts),str(part),'9999'],capture_output=True,text=True,check=True,env={**os.environ,**(env or {})}).stdout)
    s='Ti V Zr Nb Mo Hf Al Cr'.split();R['eight_metals']=[run(s,100,1,0),run(s,100,1,0,dict(SKIP='0'))];say('eight metals, with and without leaving alloys out',[x['answers'] for x in R['eight_metals']],'expected 23,600,434');assert {x['answers'] for x in R['eight_metals']}=={23600434}
    R['parts']=[]
    for p in range(P):
        if left()<(1.3*max([x['seconds'] for x in R['parts']] or [60])) and not QK: say('time limit, parts left',list(range(p,P)));break
        R['parts'].append(run(pool(E),N,P,p));x=R['parts'][-1];say('part',p,f"{x['answers']:,}",'of',f"{x['library']:,}",x['seconds'],'s');save()
    a=sum(x['answers'] for x in R['parts']);l=sum(x['library'] for x in R['parts']);c=sum(x['computed'] for x in R['parts']);R['total']=dict(answers=a,library=l,computed=c,parts_done=len(R['parts']),parts=P,close=sum(x['closer_than_1e-10_to_the_limit_on_omega'] for x in R['parts']),search=WANT if not QK else None,equal=(a==WANT and l==2476989523008) if len(R['parts'])==P and not QK else None)
    say('TOTAL',f'{a:,}','answers of',f'{l:,}','alloys,',f'{c:,}','computed; search',f'{WANT:,}','equal' if R['total']['equal'] else 'NOT COMPARED' if R['total']['equal'] is None else 'DIFFERENT')
else:
    subprocess.run('g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w -o cj main.cpp'.split(),check=True);build('q.txt',pool(E),5,N,RUNNING,order='vec',strict=True);R['runs']=[]
    for m,k in (('ours',3),('kprefix',1),('kscan',1)):
        for i in range(k):
            if left()<30: say('time limit, not run:',m);continue
            t=time.time()
            try: r=subprocess.run(['./cj',m,'q.txt',str(NT),'0','0'],capture_output=True,text=True,timeout=left()-15);j=json.loads(r.stdout) if r.returncode==0 else dict(error=r.stderr[:300])
            except subprocess.TimeoutExpired: j=dict(finished=0,wall=time.time()-t)
            j.update(method=m,run=i+1);R['runs'].append(j);say(m,f"{int(j.get('count',-1)):,}",'wall',j.get('wall'),'cpu',j.get('cpu'));save()
    c={int(j['count']) for j in R['runs'] if 'count' in j};R['total']=dict(counts=sorted(c),equal=len(c)==1 and (QK or c=={WANT}));say('counts',R['total'])
save()
