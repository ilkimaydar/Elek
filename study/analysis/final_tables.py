# final_tables.py - turns the results of MAT-S0 to MAT-S3 into the files of results/final_*. No number is typed by hand.
# usage: python3 -B final_tables.py S0=FOLDER S1=FOLDER S2=FOLDER S3=FOLDER [OUT=FOLDER]     (whatever is there; a folder of a file of ours or a result.json)
# Column names of final_times, final_best, final_large, final_pairs are those of the writer's pilot_*.csv and draft_pairs.csv.
import json,sys,os,csv,math,statistics as st,tarfile,hashlib,re
A=dict(a.split('=',1) for a in sys.argv[1:]);OUT=A.pop('OUT',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','results'));os.makedirs(OUT,exist_ok=True)
def load(p):
    j=json.load(open(os.path.join(p,'result.json') if os.path.isdir(p) else p))
    if 'archive_sha256' not in j: return j,{}
    m=dict(job=j['job'],started_utc=j['started_utc'],machine=j['machine'],return_code=j.get('return_code'),seconds=j.get('seconds'),out_sha256=j.get('out_sha256'))
    if j.get('result') is None:
        with tarfile.open(os.path.join(p,'out.bin'),'r:xz') as z: j['result']=json.load(z.extractfile([x for x in z.getmembers() if x.name.endswith('/result.json')][0]))
    return j['result'],m
R={k:load(v) for k,v in A.items()};J={k:v[0] for k,v in R.items()};META={k:v[1] for k,v in R.items()}
NAME={'running question':'Six limits of the designer','light fcc':'Light fcc alloys','light bcc':'Light bcc alloys','narrow refractory':'Narrow refractory window','all four rules':'Four solid-solution rules','hottest 100':'Best 100, melting','lightest 100':'Best 100, low mass',
 'omega rule':'Omega, size','Omega and fcc':'Omega, size, fcc','Omega and bcc':'Omega, size, bcc','enthalpy window':'Enthalpy, size','Lambda rule':'Entropy over size','packing rule':'Packing','glass region':'Metallic glasses','mismatch only':'Size alone','enthalpy only':'Enthalpy alone',
 'fcc rule':'Electrons, fcc','bcc rule':'Electrons, bcc','high entropy':'High entropy','density <= 6.5':'Density 6.5','Omega, bcc, density 9':'Omega, size, bcc, density 9','solid solution, bcc':'Omega, size, bcc'}
SEL=['running question','light fcc','light bcc','narrow refractory','all four rules','hottest 100','lightest 100'];CTRL=['fcc rule','bcc rule','high entropy','density <= 6.5']
kind=lambda q:'selective' if q in SEL else 'control' if q in CTRL else 'broad'
METHOD={'ours':'ours','boxes only':'ours, without the table','ours, plain intervals':'ours, plain intervals','prefix K':'prefix search','scan K':'scan','range join':'range join','ideas A':'paired trees','ideas C':'paired trees'}
ok=lambda r:r.get('finished',1) and 'error' not in r
def write(n,rows):
    if not rows: print('-',n,'no rows');return
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with open(os.path.join(OUT,n),'w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)
    print(n,len(rows))
def rowof(r,job):
    best=r.get('best');d=dict(library=r['lib'],elements=r.get('E',''),parts=r.get('m',''),steps=r.get('N',''),alloys=int(r['library']) if 'library' in r else '',question=r['question'],name=NAME.get(r['question'],r['question']),kind=kind(r['question']),limits=r['limits'],method=METHOD.get(r['method'],r['method']),
        answers=(100 if best else int(r['count'])) if 'count' in r and ok(r) else '',wall_s=r['wall'],wall_min_s=min(r.get('walls',[r['wall']])),wall_max_s=max(r.get('walls',[r['wall']])),runs=r.get('runs',1),cpu_s=r.get('cpu',''),box_steps=int(r.get('box_steps',0)),kernel_boxes=int(r.get('kernel_boxes',0)),tested_alone=int(r.get('candidates_evaluated',0)),counted_in_boxes=int(r.get('counted_in_blocks',0)),finished=int(bool(ok(r))),job=job)
    return d
T=[rowof(r,k) for k in ('S1','S2') if k in J for r in J[k].get('time',[]) if 'error' not in r];write('final_times.csv',T)
SIZE={r['library']:(r['elements'],r['parts'],r['steps'],r['alloys']) for r in T if r['alloys']!=''};K={}
for r in T: K.setdefault((r['library'],r['question']),{}).setdefault(r['method'],r)
B=[]
for (l,q),m in K.items():
    if 'ours' not in m or not m['ours']['finished']: continue
    o=m['ours'];riv=[r for n,r in m.items() if not n.startswith('ours')];done=[r for r in riv if r['finished']];b=min(done or riv,key=lambda r:r['wall_s']) if riv else None;g=lambda n:m[n]['wall_s'] if n in m and m[n]['finished'] else ''
    B.append(dict(library=l,elements=o['elements'],parts=o['parts'],steps=o['steps'],alloys=o['alloys'],question=q,name=o['name'],kind=o['kind'],limits=o['limits'],answers=o['answers'],share=o['answers']/o['alloys'] if q not in('hottest 100','lightest 100') else '',ours_s=o['wall_s'],ours_cpu_s=o['cpu_s'],prefix_s=g('prefix search'),prefix_cpu_s=m['prefix search']['cpu_s'] if g('prefix search')!='' else '',scan_s=g('scan'),range_join_s=g('range join'),paired_trees_s=g('paired trees'),
        plain_cpu_ratio=m['ours, plain intervals']['cpu_s']/o['cpu_s'] if 'ours, plain intervals' in m and o['cpu_s'] else '',without_table_cpu_ratio=m['ours, without the table']['cpu_s']/o['cpu_s'] if 'ours, without the table' in m and o['cpu_s'] else '',best_rival=b['method'] if b else '',best_rival_s=b['wall_s'] if b else '',rival_finished=int(bool(done)) if riv else '',ratio=b['wall_s']/o['wall_s'] if b else '',scan_ratio=g('scan')/o['wall_s'] if g('scan')!='' else ''))
write('final_best.csv',B);write('final_large.csv',[b for b in B if b['library']=='B100'])
gm=lambda v:math.exp(sum(map(math.log,v))/len(v)) if v else None
N=dict(machines={k:v.get('machine') for k,v in META.items()},runs=META,cpu={k:j['env']['cpu'] for k,j in J.items() if 'env' in j},seconds={k:j.get('seconds') for k,j in J.items()})
N['by_library']={}
for l in dict.fromkeys(b['library'] for b in B):
    for kd in ('selective','broad','control'):
        v=[b['ratio'] for b in B if b['library']==l and b['kind']==kd and b['ratio']!='' and b['question']!='Omega, bcc, density 9']
        if v: N['by_library'][f'{l} {kd}']=dict(n=len(v),geometric_mean=gm(v),median=st.median(v),smallest=min(v),largest=max(v),below_one=sum(x<1 for x in v),best_rival={n:sum(b['best_rival']==n for b in B if b['library']==l and b['kind']==kd) for n in {b['best_rival'] for b in B if b['library']==l and b['kind']==kd}})
r9=[b for l in ('P40','P23','G20') for b in B if b['library']==l and b['kind']!='control' and b['ratio']!=''];long=[b for b in r9 if max(b['ours_s'],b['best_rival_s'])>.02]
if r9: N['S-R9']=dict(questions=len(long),worst=min((b['ratio'] for b in long),default=None),slower_than_1_15=sum(1/b['ratio']>1.15 for b in long),verdict='PASS' if all(1/b['ratio']<=1.15 for b in long) else 'FAIL',geometric_mean_all=gm([b['ratio'] for b in r9]),at_most_20_ms=len(r9)-len(long),list=[(b['library'],b['question'],round(b['ratio'],3)) for b in sorted(long,key=lambda b:b['ratio'])[:8]])
D=[b for b in B if b['library']=='B100' and b['kind']=='selective']
if D: N['S-R8']=dict(seconds={b['question']:b['ours_s'] for b in D},verdict='PASS' if max(b['ours_s'] for b in D if b['question']!='all four rules')<30 else 'FAIL')
# steps of the grid and pools of metals: speedup per question
G={q:{l:next((b['ratio'] for b in B if b['library']==l and b['question']==q),None) for l in ('G20','G50','G100')} for q in dict.fromkeys(b['question'] for b in B if b['library']=='G100' and b['kind']!='control' and b['question']!='Omega, bcc, density 9')}
G={q:v for q,v in G.items() if all(v.values())}
if G: N['finer_grid']=dict(questions=len(G),grows_from_5_to_1_percent=sum(v['G100']>v['G20'] for v in G.values()),grows_in_both_steps=sum(v['G100']>v['G50']>v['G20'] for v in G.values()),library_factor=SIZE['G100'][3]/SIZE['G20'][3])
g1=[b for b in B if b['library']=='G100']
if g1: N['parts_at_one_percent']=dict(plain_intervals_cpu_median=st.median([b['plain_cpu_ratio'] for b in g1 if b['plain_cpu_ratio']!=''] or [0]),plain_n=sum(b['plain_cpu_ratio']!='' for b in g1),without_table_cpu_median=st.median([b['without_table_cpu_ratio'] for b in g1 if b['without_table_cpu_ratio']!=''] or [0]),without_table_n=sum(b['without_table_cpu_ratio']!='' for b in g1))
t_={(r['question'],r['method']):r for r in T if r['library']=='G100'};v=[(t_[q,'ours']['cpu_s']/t_[q,'ours']['box_steps'])/(t_[q,'scan']['cpu_s']/t_[q,'scan']['alloys']) for q,_ in {(a,0) for a,_ in t_} if (q,'ours') in t_ and (q,'scan') in t_ and t_[q,'ours']['box_steps']>1e4]
if v: N['one_step_in_alloys_of_the_scan']=dict(median=st.median(v),questions=len(v))
b4=[b for b in B if b['library']=='G100' and b['question'] in('omega rule','Omega and bcc','Omega, bcc, density 9','running question')]
if len(b4)==4: N['more_limits']={k:next(b[k] for b in b4 if b['question']=='omega rule')/next(b[k] for b in b4 if b['question']=='running question') for k in ('ours_s','prefix_s','scan_s')}
j=J.get('S2',{})
if j.get('drawn'):
    L=j['law'][-1] if j.get('law') else None;rows=[]
    for q in dict.fromkeys(x['question'] for x in j['drawn']):
        m={x['method']:x for x in j['drawn'] if x['question']==q}
        if 'ours' in m and 'prefix K' in m and ok(m['ours']): rows.append(dict(number=len(rows)+1,question=q.split(' ',1)[1],limits=m['ours']['limits'],alloys=int(m['ours']['library']),answers=int(m['ours']['count']),share=m['ours']['count']/m['ours']['library'],ours_s=m['ours']['wall'],prefix_s=m['prefix K']['wall'],prefix_finished=int(bool(ok(m['prefix K']))),ratio=m['prefix K']['wall']/m['ours']['wall'],ours_cpu_s=m['ours']['cpu'],prefix_cpu_s=m['prefix K'].get('cpu','')))
    write('final_drawn.csv',rows)
    if L:
        f=L['fitted']['1e-3'];enough=L['questions']>=16 and L['narrow']>=5;N['law']=L;N['S-R5a']=dict(at_1e_3=f,questions=L['questions'],narrow=L['narrow'],verdict='NOT DECIDED' if not enough else 'PASS' if f[0]>=7 and f[1]>4 else 'FAIL')
        s=[r for r in rows];N['drawn']=dict(asked=len(s),with_answers=sum(r['answers']>0 for r in s),more_than_one_percent=sum(r['share']>.01 for r in s),median_ratio=st.median(r['ratio'] for r in s),smallest=min(r['ratio'] for r in s),largest=max(r['ratio'] for r in s),empty=[r['ratio'] for r in s if not r['answers']],longest_ours_s=max(r['ours_s'] for r in s),longest_prefix_s=max(r['prefix_s'] for r in s))
c=[r for k in ('S1','S2') for r in J.get(k,{}).get('tables',[])];cost=[]
for r in c:
    if not r.get('tables'): continue
    p=next((x for x in c+[y for y in J.get('S1',{}).get('time',[]) if y['method']=='ours'] if not x.get('tables') and x['lib']==r['lib'] and x['question']==r['question']),None)
    if p and ok(r): cost.append(dict(library=r['lib'],question=r['question'],kind=r['tables'][0],eps_pm=r['tables'][1],eta_kJ=r['tables'][2],answers=int(r['count']),plain=int(p['count']),share=r['count']/p['count'] if p['count'] else '',wall_s=r['wall'],plain_wall_s=p['wall'],time_ratio=r['wall']/p['wall']))
write('final_certain_cost.csv',cost);h=[r['time_ratio'] for r in cost if r['library']=='G100' and r['kind']=='all']
if h: N['S-R10']=dict(median=st.median(h),cells=len(h),verdict='PASS' if st.median(h)<=1.5 else 'FAIL',possible_median=st.median([r['time_ratio'] for r in cost if r['library']=='G100' and r['kind']=='some']))
write('final_second_team.csv',[dict(library=r['lib'],alloys=int(r['library']) if r['library'] else '',question=r['question'],method=METHOD.get(r['method'],r['method']),answers=int(r['count']) if r['count'] is not None else '',wall_s=r['wall'],runs=len(r['walls']),error=r['error'] or '') for r in j.get('rows',[])])
s3=J.get('S3',{});W=[];X={}
def allc(s): return [(r['lib'],r['question'],json.dumps(r.get('tables')),json.dumps(r.get('best')),int(r['count'])) for k in ('time','tables','drawn','pairs','pairs_M50','counts') for r in s.get(k,[]) if ok(r) and 'count' in r and not r.get('best')]
for k,s in J.items():
    for l,q,t,b,n in allc(s): X.setdefault((l,q,t),{}).setdefault(n,[]).append(k)
N['counts_compared']=dict(questions=len(X),in_two_jobs=sum(len({z for v in d.values() for z in v})>1 for d in X.values()),different=[(k,{str(a):sorted(set(b)) for a,b in d.items()}) for k,d in X.items() if len(d)>1]);N['disagreements']={k:s.get('disagree',[]) for k,s in J.items()};N['truth']=[r for s in J.values() for r in s.get('truth',[])];N['skipped']={k:s.get('skipped',[]) for k,s in J.items() if s.get('skipped')};N['failed']={k:s.get('failed') for k,s in J.items() if s.get('failed')}
lc=[(r['log_closest'],r['lib'],r['question'],r['method']) for s in J.values() for k in ('time','tables','drawn','pairs','pairs_M50') for r in s.get(k,[]) if r.get('log_closest')];N['log_closest']=min(lc) if lc else None
for a in ('pairs','pairs_M50'):
    p={r['question']:(int(r['count']),int(r['library'])) for r in s3.get(a,[]) if ok(r)};S=[q for q in p if ' & ' not in q];rows=[]
    # the frozen builder kept only the last of two enthalpy windows in one query (found after the runs, 2026-12-24): one pair is concerned. The strict window lies inside the closed one, so the right count is that of the same pair without the second window; counted again with the repaired builder (results/pair_recount.json)
    d_,w_='enthalpy window & packing and enthalpy','enthalpy window & packing'
    if d_ in p and w_ in p:
        rc_=os.path.join(OUT,'pair_recount.json');rc_=rc_ if os.path.exists(rc_) else os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','results','pair_recount.json')
        z_={r['count'] for r in json.load(open(rc_))['rows'] if r['library']==s3[a][0]['lib'] and r['builder'].startswith('repaired') and r['alloys']==p[w_][1]} if os.path.exists(rc_) else set();assert not z_ or z_=={p[w_][0]},(z_,p[w_])
        N.setdefault('pair_corrected',{})[s3[a][0]['lib']]=dict(as_run=p[d_][0],right=p[w_][0],confirmed_by_recount=bool(z_));p[d_]=p[w_]
    for u in S:
        for w in S:
            both=p.get(f'{u} & {w}',p.get(f'{w} & {u}',(p[u][0],)))[0] if u!=w else p[u][0];rows.append(dict(library=s3[a][0]['lib'],alloys=p[u][1],accepts=u,other=w,first=p[u][0],second=p[w][0],both=both,rejected_share=1-both/p[u][0] if p[u][0] else ''))
    write('final_pairs.csv' if a=='pairs' else 'final_pairs_23_metals.csv',rows)
    if rows:
        five=[q for q in ('Omega','enthalpy window','Lambda','packing','size 6.5') if q in S];o=[r['rejected_share'] for r in rows if r['accepts'] in five and r['other'] in five and r['accepts']!=r['other']];N[a]=dict(library=rows[0]['library'],alloys=rows[0]['alloys'],share={u:p[u][0]/p[u][1] for u in S},five=len(o),five_over_half=sum(x>.5 for x in o))
tt=[]
for r in s3.get('rows',[]):
    if 'eps' in r: tt.append(dict(in_use=r['in_use'],then=r['then'],eps_pm=r['eps'],certain=r['every_table'],certain_share=r['share_every'],certain_still_pass=r['still_pass'],possible=r['some_table'],possible_over_accepted=r['some_over_accepted'],possible_holds_of_the_new=r['new_ones_known']))
    else: tt.append(dict(in_use=r['in_use'],then=r['then'],eps_pm=0,certain=r['accepted'],certain_share=1,certain_still_pass=r['both']/r['accepted'],possible=r['accepted'],possible_over_accepted=1,possible_holds_of_the_new=r['both']/r['accepted_then'],accepted=r['accepted'],accepted_then=r['accepted_then'],both=r['both'],library=r['library']))
tt.sort(key=lambda r:(r['in_use']!='Miracle 2010',r['eps_pm']));write('final_two_tables.csv',tt)
if s3.get('rms'): N['two_tables']=dict(rms_pm=s3['rms'],largest_pm=s3['largest'],checks_equal=sum(z['equal'] for z in s3.get('checks',[])),checks=len(s3.get('checks',[])))
cr={}
for k_,rows_ in (('S3',s3.get('tables',[])),('S1',J.get('S1',{}).get('tables',[])+[x for x in J.get('S1',{}).get('time',[]) if x['method']=='ours' and x['question']=='running question'])): # S1 fills what S3 did not reach
    for r in rows_:
        if ok(r) and not r.get('best'): tb=r.get('tables') or ['nominal',0,0];cr.setdefault((r['lib'],r['question'],*tb),dict(library=r['lib'],question=r['question'],kind=tb[0],eps_pm=tb[1],eta_kJ=tb[2],answers=int(r['count']),alloys=int(r['library']),run=k_))
write('final_certain.csv',list(cr.values()))
if s3.get('counters'): N['path']={k:v for k,v in s3['counters'][0].items() if not isinstance(v,(list,dict))}
if s3.get('best'): N['best']=[{k:(v[:5] if isinstance(v,list) else v) for k,v in b.items()} for b in s3['best']]
ex=[dict(job=k,**r) for k in ('S3',) for r in J.get(k,{}).get('exact',[])];s0=J.get('S0',{});N['tests']=dict(checks_S0=s0.get('checks'),bad_S0=s0.get('bad'),runs_S0={k:v for k,v in s0.get('runs',{}).items() if k not in('S1','S2','S3')} if s0 else None,drivers_S0={k:v for k,v in s0.get('runs',{}).items() if k in('S1','S2','S3')} if s0 else None,exact_S3=ex)
json.dump(N,open(os.path.join(OUT,'final_numbers.json'),'w'),indent=1);print('final_numbers.json');[print(k,json.dumps(N[k])[:900]) for k in ('S-R5a','S-R8','S-R9','S-R10','counts_compared','disagreements','truth','skipped','failed','log_closest') if k in N]
