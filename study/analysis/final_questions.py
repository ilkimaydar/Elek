# final_questions.py - the queries of the manuscript in words, from job10/questions.py (no limit is typed here) -> results/final_questions.csv; with final_drawn.csv present its limits are put into words too (final_drawn_words.csv)
# usage: python3 -B final_questions.py [RESULTS=folder] [CODE=folder with questions.py]
import sys,os,csv,ast
A=dict(a.split('=',1) for a in sys.argv[1:]);RES=A.get('RESULTS',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','results'));CODE=A.get('CODE',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','code'))
os.environ.setdefault('MAT_TABLES',os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','code','tables'));sys.path.insert(0,CODE)
import questions as Q
PROP={'vec':('electron count',''),'tm':('melting temperature',' K'),'chi':('electronegativity',''),'mass':('molar mass',' g/mol')}
def side(s): # '<=6.6' -> ('at most', 6.6); a bare number is a limit that is met with equality
    if isinstance(s,(int,float)): return '=',float(s)
    for o in ('<=','>=','<','>'):
        if s.startswith(o): return o,float(s[len(o):])
    raise ValueError(s)
num=lambda x:(f'{x:,.0f}' if x>=1000 else f'{x:g}').replace('-','\u2212')
def limit(name,lo,hi,u=''):
    if lo is not None and hi is not None:
        a,x=side(lo);b,y=side(hi)
        return f'{name} above {num(x)} and below {num(y)}{u}' if (a,b)==('>','<') else f'{name} from {num(x)} to {num(y)}{u}' if a in('>=','=') and b in('<=','=') else f"{name} {'above' if a=='>' else 'at least'} {num(x)} and {'below' if b=='<' else 'at most'} {num(y)}{u}"
    o,x=side(lo if lo is not None else hi);return f"{name} {({'>':'above','>=':'at least','=':'at least'} if lo is not None else {'<':'below','<=':'at most','=':'at most'})[o]} {num(x)}{u}"
def words(c):
    k=c[0]
    if k=='omega': return limit('\u03a9',c[1],None)
    if k=='delta': return limit('size mismatch',c[1],c[2],' %')
    if k=='hmix': return limit('enthalpy',c[1],c[2],' kJ/mol')
    if k=='lambda': return limit('entropy over squared mismatch',c[1],c[2])
    if k=='gamma': return limit('packing parameter',c[1],c[2])
    if k=='density': return limit('density',c[1],c[2],' g/cm\u00b3')
    if k=='hhi': return limit('supply index',None,c[1])
    if k=='mean': return limit(PROP[c[1]][0],c[2],c[3],PROP[c[1]][1])
    if k=='std': return limit('spread of '+PROP[c[1]][0],c[2],c[3])
    if k=='rstd': return limit('relative spread of '+PROP[c[1]][0],c[2],c[3],' %')
    if k=='entropy':
        o,x=side(c[1]);j=x*8.314462618
        if abs(j-round(j))<1e-9 and abs(100*x-round(100*x))>1e-6: return f"entropy {'above' if o=='>' else 'at least'} {round(j)} J/(mol K)" # the sources of two rules print J/(mol K)
        return limit('entropy',c[1],None,' R')
    raise ValueError(k)
def sentence(cons,top=None):
    t='; '.join(words(c) for c in cons)+(f"; the {top[0]} alloys with the {'highest' if top[2]>0 else 'lowest'} {PROP[top[1]][0]}" if top else '');return t[0].upper()+t[1:]
if __name__=='__main__':
    src=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'final_tables.py'),encoding='utf-8').read();ns={}
    for l in ('NAME=','SEL='): i=src.index('\n'+l)+1;j=src.index('\nkind=',i) if l=='SEL=' else src.index('\nSEL=',i);exec(src[i:j],ns) # the same names and kinds as in the tables of results
    NAME,SEL,CTRL=ns['NAME'],ns['SEL'],ns['CTRL']
    t=open(os.path.join(CODE,'short.py'),encoding='utf-8').read();i=t.index("TOP={'hottest 100'");L=t[i:t.index('\n',i)].split('} #')[0]+'}';e=dict(OMEGA=Q.OMEGA,BCC=Q.BCC);exec(L.split(';IDEAQ')[0],e);TOP=e['TOP']
    rows=[]
    for q in SEL: c,top=TOP[q] if q in TOP else (Q.ALL[q],None);rows.append(dict(kind='selective',question=NAME[q],limits=len(c),text=sentence(c,top),key=q))
    for q in ('omega rule','Omega and fcc','Omega and bcc','enthalpy window','Lambda rule','packing rule','glass region','mismatch only','enthalpy only'): rows.append(dict(kind='broad',question=NAME[q],limits=len(Q.ALL[q]),text=sentence(Q.ALL[q]),key=q))
    for q in CTRL: rows.append(dict(kind='control',question=NAME[q],limits=len(Q.ALL[q]),text=sentence(Q.ALL[q]),key=q))
    with open(os.path.join(RES,'final_questions.csv'),'w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    for r in rows: print(r['kind'],'|',r['question'],'|',r['limits'],'|',r['text'])
    p=os.path.join(RES,'final_drawn.csv')
    if os.path.exists(p):
        D=list(csv.DictReader(open(p,encoding='utf-8')))
        for r in D: c=[ast.literal_eval(z) for z in r['question'].split(' & ')];r['text']=sentence(c)
        with open(os.path.join(RES,'final_drawn_words.csv'),'w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,list(D[0]));w.writeheader();w.writerows(D)
        for r in D: print(r['number'],'|',r['text'],'|',r['share'])
    print('drawn: limits in words of all families');[print('  ',k,'|',' | '.join(words(c) for c in v)) for k,v in Q.FAMILIES.items()]
