# A published count against ours, and what another table of radii does to it.
# Gabski, Peterlechner, Wilde, Entropy 22(3):292, 2020, Fig. 7: Ti-Zr-Cu-Ni, enthalpy -35 to -8.5 kJ/mol, entropy 7 to 14 J/(mol K), mismatch at least 9 percent: "70,803 data points".
# Their radii: Guo and Liu 2011 (Prog. Nat. Sci. 21, 433-446), Table 1, read in an open copy on 2026-12-24: Ti 1.462, Zr 1.603, Cu 1.278, Ni 1.246 angstrom. Their pair enthalpies: Entall database (not used here).
# Ours: pair enthalpies of matminer 0.10.1. Grid: 1 at.%, amounts of zero allowed (176,851 points); the page does not say whether zeros are included, so both sizes are printed.
import sys,os,json,subprocess,itertools,math
sys.path.insert(0,os.environ['MAT_SRC'])
import mkquery as Q
from mkquery import *
S=['Ti','Zr','Cu','Ni'];C=[('delta','>=9',None),('hmix','>=-35','<=-8.5'),('entropy','>='+repr(7/8.314462618))];T=os.path.join(__import__('tempfile').gettempdir(),'mat_gb.txt');I=idx(S);mir=P['r'][0].copy();out=[]
def table(v): r=mir.copy();r[I]=v;return (r,10)
TB={'Miracle (matminer 0.10.1)':table(mir[I]),'Guo and Liu 2011, Table 1':table([146.2,160.3,127.8,124.6]),'AtomicRadius of matminer 0.10.1 (its README: from pymatgen, which used the Wikipedia data page)':table(tab('AtomicRadius')[I]*100),'CovalentRadius of matminer 0.10.1':table(tab('CovalentRadius')[I])}
def count(cons,m,s,tables=None):
    build(T,s,m,100,cons,tables=tables);r=[subprocess.run([os.environ['CJ'],md,T,'1'],capture_output=True,text=True) for md in ('oracle','join','kscan','kprefix')];r=[json.loads(x.stdout) for x in r if x.returncode!=4] # 4: values too large for the 32-bit kernel
    assert len(r)>1 and len({x['count'] for x in r})==1;return int(r[0]['count']),int(r[0]['library'])
for name,t in TB.items():
    P['r']=t;n={};pts=0
    for m in (4,3):
        for s in itertools.combinations(S,m): n[''.join(s)],l=count(C,m,list(s));pts+=l
    # two metals reach at most ln 2 = 0.69 R = 5.8 J/(mol K), below the entropy limit of 7, so no pair and no pure metal can pass
    four,all_=n['TiZrCuNi'],sum(n.values());out.append(dict(radii=name,Ti_Zr_Cu_Ni=[float(x) for x in t[0][I]],four_metals=four,with_zeros=all_,against_print=round(100*(all_/70803-1),2)));print(name,[float(x) for x in t[0][I]],'| four metals',f'{four:,}','| with amounts of zero',f'{all_:,}','| printed 70,803, difference %.2f percent'%(100*(all_/70803-1)))
# the same region for every table and for some table near the one of Guo and Liu and near Miracle's (radii of this script are in 0.1 pm, so the error is given in these units)
for name in list(TB)[:2]:
    P['r']=TB[name]
    for eps,eta in ((1,0),(1,2),(2,5)):
        a={k:sum(count(C,m,list(s),(k,10*eps,eta))[0] for m in (4,3) for s in itertools.combinations(S,m)) for k in ('all','some')};out.append(dict(radii=name,eps=eps,eta=eta,**a));print(name,'| radii within',eps,'pm, enthalpies within',eta,'kJ/mol: for every table',f"{a['all']:,}",'for some table',f"{a['some']:,}")
P['r']=(mir,1);print('points of the grid with zeros',pts+math.comb(4,2)*99+4);json.dump(out,open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'gabski.json'),'w'),indent=1)
