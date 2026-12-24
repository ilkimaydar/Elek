# MAT-S0, test of the repaired engine (patch 10) before its times are used: random tests of every method, then the driver of the short set once in each mode on tiny libraries. No time is taken from it.
import os,sys,subprocess,json,shutil,time,re
from concurrent.futures import ThreadPoolExecutor
T0=time.time();H=os.getcwd();os.makedirs('out',exist_ok=True)
def say(*a): print(time.strftime('%H:%M:%S'),*a,flush=True)
W='g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -w'.split();ps=[subprocess.Popen(W+x) for x in (['-o','cj','main.cpp'],['-DCJ_AUDIT','-o','cj_audit','main.cpp'],['-DCJ_COUNT','-o','cj_count','main.cpp'])]
if any(p.wait() for p in ps): raise SystemExit('build failed')
say('compiled');E={**os.environ,'MAT_SRC':H,'CJ':H+'/cj','OPENBLAS_NUM_THREADS':'1'};R={}
jobs=[('every digit',s,['test_wide.py',str(s),'60'],{}) for s in (1,2,3,4,5,6)]+[('logarithms',s,['test_logs.py',str(s),'50'],{}) for s in (1,2,3,4)]+[('tables',s,['test_tables.py',str(s),'12'],{}) for s in (5,6)]+[('agree',s,['test_agree.py',str(s),'70'],{}) for s in (901,902,903)]+[('agree 6 to 8',s,['test_agree.py',str(s),'25'],{'MAT_M':'6,7,8'}) for s in (911,912)]+[('published ideas',41,['test_rival.py','41','60'],{})]+[('audit',s,['audit_run.py',str(s),'25'],{}) for s in (21,22)]
def go(j): n,s,a,e=j;r=subprocess.run([sys.executable,'-B',*a],capture_output=True,text=True,env={**E,**e});return n,s,(r.stdout+r.stderr).strip()
bad=checks=0
with ThreadPoolExecutor(6) as ex:
    for n,s,t in ex.map(go,jobs):
        l=t.split('\n');[say(n,s,x[:420]) for x in l[-3:]]
        if n=='tables' and '{' in l[-1]: z=eval(l[-1][l[-1].index('{'):]);bad+=z['bad'];checks+=sum(z[k] for k in ('forms','random_tables','corners','engine'));R[f'{n} {s}']=z;continue
        m=re.search(r'candidates (\d+) errors (\d+)' if n=='audit' else r'checks (\d+) bad (\d+)',l[-1]);R[f'{n} {s}']=l[-1][:600];bad+=int(m[2]) if m else 1;checks+=int(m[1]) if m else 0
say('random tests: checks',checks,'bad',bad)
def driver(a):
    d=os.path.join(H,'run_'+a);shutil.copytree(H,d,ignore=shutil.ignore_patterns('run_*','out','whl','tables','*.o'),dirs_exist_ok=True)
    r=subprocess.run([sys.executable,'-B','-u','short.py',a],cwd=d,env={**os.environ,'MAT_THREADS':'3','MAT_QUICK':'1','MAT_SHORT_S':'600'},capture_output=True,text=True);return a,d,r
with ThreadPoolExecutor(3) as ex:
    for a,d,r in ex.map(driver,('S1','S2','S3')):
        t=(r.stdout+r.stderr).strip().split('\n');print('=====',a,'return code',r.returncode);print('\n'.join(x[:330] for x in t if any(w in x for w in ('ERROR','DISAGREE','Traceback','DIFFERENT','FAILED','NOT'))));print('\n'.join(x[:260] for x in t[-14:]),flush=True)
        try: j=json.load(open(d+'/out/result.json'));R[a]=dict(return_code=r.returncode,seconds=j['seconds'],summary=j['summary'],failed=j.get('failed'),truth=j.get('truth'));json.dump(j,open(f'out/{a}_quick.json','w'))
        except Exception as e: R[a]=dict(return_code=r.returncode,error=str(e))
json.dump(dict(checks=checks,bad=bad,runs=R,seconds=round(time.time()-T0,1)),open('out/result.json','w'));say('checks',checks,'bad',bad,{k:v for k,v in R.items() if k in('S1','S2','S3')},'finished in',round(time.time()-T0,1),'s')
