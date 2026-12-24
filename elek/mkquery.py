# builds query files for the engine from public element tables and plain descriptions of limits
# A limit is a number (closed) or a string with its sign as printed in the source: '>=1.1', '>0.96', '<=6.6', '<6.6'.
# All limits on integer aggregates are turned into integers by exact rational arithmetic, so a composition that lies exactly on a limit is decided by the sign.
import numpy as np, math
from fractions import Fraction as Fr
from .eltab import tab, miedemaH, idx, SYM, POOL40
R=8.314462618; RF=Fr('8.314462618'); INF=1e18 # gas constant in J/(mol K); this decimal belongs to the question
def dec(q,n=25):
    '''a fraction as a decimal with n significant digits: limits with a logarithm are compared in long double (19 digits)'''
    import decimal
    with decimal.localcontext() as c: c.prec=n; return str(decimal.Decimal(q.numerator)/decimal.Decimal(q.denominator))
def vec_table():
    # valence electrons counted as in the alloy literature: group number for groups 1-12, group number - 10 for groups 13-16
    g=tab('Column'); v=np.where(g>12,g-10,g); v[56]=3; return v
P={'vec':(vec_table(),1),'r':(tab('MiracleRadius'),1),'tm':(tab('MeltingT'),100),'chi':(tab('Electronegativity'),100),
   'mass':(tab('AtomicWeight'),1000),'vol':(tab('MolarVolume'),1000),'hhi':(tab('HHIp'),1),'col':(tab('Column'),1),'cov':(tab('CovalentRadius'),1),
   'ip':(tab('FirstIonizationEnergy'),1000),'ea':(tab('ElectronAffinity'),100),'hf':(tab('HeatFusion'),1000),'tb':(tab('BoilingT'),1),'kappa':(tab('ThermalConductivity'),1)}
def ints(name,I): v,s=P[name]; x=np.rint(v[I]*s).astype(np.int64); return x,s
def lim(x,side):
    """-> (exact value, strict) or None"""
    if x is None: return None
    if isinstance(x,str):
        t=x.strip(); op=''.join(ch for ch in t[:2] if ch in '<>='); want={'lo':('>','>='),'hi':('<','<=')}[side]
        if op not in want: raise ValueError(f'limit {x!r}: expected one of {want}')
        return Fr(t[len(op):].strip()),op in('<','>')
    return Fr(repr(float(x))),False
def imin(q,strict): c=math.ceil(q); return c+1 if strict and c==q else c      # smallest integer that meets S >= q or S > q
def imax(q,strict): f=math.floor(q); return f-1 if strict and f==q else f     # largest integer that meets S <= q or S < q
def ratio(k,strict,side):
    """limit V <= k S^2 with a decimal k: the double next to k that puts ties on the side the sign asks for (4 units in the last place; no other value of V/S^2 lies that close while numerator(k) S^2 < 1e14)"""
    f=float(k); up=(side=='hi')!=strict; return f*(1+(1 if up else -1)*8.9e-16)
def shift_units(t,eps,u):
    """smallest whole D with D/u >= eps sqrt(1+t^2)/t: all radii moved by D units of 1/u pm answer the relative spread limit t for every radius table (or for some table) within eps pm"""
    q=(Fr(u)*eps)**2*(1+t*t)/(t*t); D=math.isqrt(math.floor(q)); return D if Fr(D*D)>=q else D+1
def wide(N,x,lo,hi):
    """the limit lo <= sum n_i x_i <= hi (whole numbers of any size, sum n_i = N) for a search with 32-bit coefficients c_i = round(x_i/s): -> c, LO, HI, D and the exact limit.
    A sum of c outside of LO..HI fails for sure, one inside of LO+D..HI-D passes for sure, everything in between is decided with the exact coefficients. Small coefficients: s = 1, D = 0"""
    x=[int(v) for v in x];g=math.gcd(*x) or 1;x=[v//g for v in x];lo=None if lo is None else -((-int(lo))//g);hi=None if hi is None else int(hi)//g
    s=max(1,-(-(max(x)-min(x))*2*N//1900000000));c=[(2*v+s)//(2*s) for v in x];r=[v-s*k for v,k in zip(x,c)];a,b=N*min(r),N*max(r) # exact sum = s * (sum of c) + e with a <= e <= b
    HI,HJ=(None,None) if hi is None else ((hi-a)//s,(hi-b)//s);LO,LJ=(None,None) if lo is None else (-((b-lo)//s),-((a-lo)//s));D=max(0 if hi is None else HI-HJ,0 if lo is None else LJ-LO)
    if N*max(abs(v) for v in x)>=4e18: raise ValueError('limit with too many digits')
    return c,LO,HI,D,x,lo,hi
def masses(I): v=P['mass'][0][I]*1e8;x=np.rint(v);assert abs(v-x).max()<1e-3;return [int(z) for z in x] # units of 1e-8 g/mol, as published
def strongest(cons):
    """a query file holds one window on the enthalpy and one limit each on the entropy, Omega and the packing parameter: several of a kind are merged into the strongest one (repair of 2026-12-24, after the runs:
    before it the last one counted and the others were lost without a word; this touched one count, two enthalpy windows in one pair of rules)"""
    out=[]
    for c in cons:
        k=c[0];i=next((i for i,d in enumerate(out) if d[0]==k),None) if k in('hmix','entropy','omega','gamma') else None
        if i is None: out.append(tuple(c));continue
        d=list(out[i])
        for j,side in ((1,'lo'),(2,'hi'))[:1 if k in('entropy','omega') else 2]:
            x,y=(z[j] if len(z)>j else None for z in (d,c));u,v=lim(x,side),lim(y,side)
            if u is None or v is not None and ((v[0],v[1])>(u[0],u[1]) if side=='lo' else (v[0],not v[1])<(u[0],not u[1])): d[j]=y
        out[i]=tuple(d)
    return out
def fine(x,N):
    """finest unit 1/u pm for which the radii of the pool still fit the 32-bit kernel"""
    return max(u for u in (1,2,4,5,10) if ((int(max(x))-int(min(x)))*u*N)**2<=2.0e9 and int(max(x))*u*N<=1.6e7 or u==1)
def build(path,pool,m,N,cons,nmin=1,nmax=None,topk=None,order=None,props=None,H=None,tables=None,strict=False):
    """cons: list of tuples (lo and hi may be None, a number, or a string with a sign)
      ('mean',prop,lo,hi)      window of the atomic-fraction weighted mean
      ('density',lo,hi)        g/cm3 = sum c A / sum c V (rule of mixtures)
      ('hhi',hi)               mass-weighted scarcity index
      ('delta',lo,hi)          relative radius mismatch in percent;  ('rstd',prop,lo,hi) the same for another property;  ('std',prop,lo,hi) weighted standard deviation
      ('range',prop,lo,hi)     max-min over the present elements
      ('entropy',lo)           in units of R ;  ('hmix',lo,hi) kJ/mol ;  ('omega',lo)
      ('lambda',lo,hi)         mixing entropy in J/(mol K) over the squared mismatch in percent ;  ('gamma',lo,hi) packing parameter
    tables: ('all',eps,eta) answers that hold for every table, ('some',eps,eta) for at least one table, whose radii are off by at most eps pm (root mean square over the atoms of the alloy)
            and whose pair enthalpies are off by at most eta kJ/mol each; the other tables are taken as exact
    topk: (k, property, sign); the ranking uses the property in the unit of P (molar masses: 0.001 g/mol)
    strict: refuse a table value that the unit of P would round, and refuse a limit on a relative spread whose comparison V <= k S^2 in doubles is not proven exact (k = p/q needs p S^2 < 1e14, the proof check); all limits of the manuscript are far below
    pool: element symbols, or any names if props gives the tables {name: (values of the pool in this order, scale)}"""
    pool=list(pool);cons=strongest(cons)
    if props is None:
        if order: v=P[order][0]; pool=sorted(pool,key=lambda s:(v[SYM.index(s)],SYM.index(s)))
        I=idx(pool)
        def get(n):
            if strict and abs(P[n][0][I]*P[n][1]-np.rint(P[n][0][I]*P[n][1])).max()>1e-6: raise ValueError(f'{n}: the table has more digits than the program would use') # nothing is rounded without a word
            return ints(n,I)
    else: get=lambda n: (np.rint(np.asarray(props[n][0],float)*props[n][1]).astype(np.int64),props[n][1])
    E=len(pool); nmax=nmax or N; L=[f'lib {E} {m} {N} {nmin} {nmax}']; f=lambda a:' '.join(str(int(x)) for x in a); needH=False; g17=lambda x:f'{x:.17g}'
    def lin(x,lo,hi):
        c,a,b,D,x,lo,hi=wide(N,x,lo,hi);L.append(f'lin {-INF if a is None else a:.17g} {INF if b is None else b:.17g} '+f(c))
        if D: L.append(f'linx {D} {-4*10**18 if lo is None else lo} {4*10**18 if hi is None else hi} '+f(x))
    def var(x,s,lo,hi,rel):
        a,b=lim(lo,'lo'),lim(hi,'hi')
        if rel and strict:
            for z in (a,b):
                if z is not None and (z[0]**2/10000).numerator*(N*max(abs(int(y)) for y in x))**2>=1e14: raise ValueError('relative spread: comparison not proven exact, use a limit with fewer digits')
        if rel: u=-INF if a is None else ratio(a[0]**2/10000,a[1],'lo'); w=INF if b is None else ratio(b[0]**2/10000,b[1],'hi')
        else: u=-INF if a is None else imin((a[0]*s*N)**2,a[1]); w=INF if b is None else imax((b[0]*s*N)**2,b[1])
        L.append(f'var {rel} {u:.17g} {w:.17g} '+f(x))
    sg,eps,eta=(0,Fr(0),Fr(0)) if tables is None else ({'all':1,'some':-1}[tables[0]],Fr(str(tables[1])),Fr(str(tables[2])))
    if eta: L.append(f'tol {sg*int(eta*10)}'); assert (eta*10).denominator==1 and int(eta*10)%2==0
    if sg<0 and eta and any(c[0]=='omega' for c in cons): # some table: an enthalpy window without 0 and Omega could each be met by a different table only (Theorem 3 (e))
        for c in cons:
            if c[0]=='hmix' and ((lim(c[1],'lo') or (Fr(-1),0))[0]>0 or (lim(c[2],'hi') or (Fr(1),0))[0]<0): raise ValueError('some table: Omega together with an enthalpy window that does not contain 0')
    for c in cons:
        k=c[0]
        if eps and (k in('lambda','gamma') or k in('mean','std','rstd','range') and c[1]=='r'): raise ValueError('table tolerance of the radii: only for limits on the mismatch')
        if k=='mean': x,s=get(c[1]); a,b=lim(c[2],'lo'),lim(c[3],'hi'); lin(x,None if a is None else imin(a[0]*s*N,a[1]),None if b is None else imax(b[0]*s*N,b[1]))
        elif k=='density':
            A=masses(I); v=P['vol'][0][I]*1e8; Vv=[int(z) for z in np.rint(v)]
            for z,side in ((c[2],'hi'),(c[1],'lo')):
                b=lim(z,side)
                if b is None: continue
                p,q=b[0].numerator,b[0].denominator;x=[q*a-p*w for a,w in zip(A,Vv)]
                lin(x,*((None,imax(Fr(0),b[1])) if side=='hi' else (imin(Fr(0),b[1]),None)))
        elif k=='hhi':
            h,_=get('hhi'); b=lim(c[1],'hi'); p,q=b[0].numerator,b[0].denominator; lin([a*(q*int(z)-p) for a,z in zip(masses(I),h)],None,imax(Fr(0),b[1]))
        elif k=='delta' and eps:
            x,_=get('r'); u=fine(x,N)
            for lo,hi in ((c[1],None),(None,c[2])):
                w=lim(lo,'lo') if lo is not None else lim(hi,'hi')
                if w is None: continue
                y=u*x+(1 if lo is not None else -1)*sg*shift_units(w[0]/100,eps,u)
                if min(y)<=0: raise ValueError('table tolerance too large for this limit')
                var(y,u,lo,hi,1)
        elif k=='delta': x,s=get('r'); var(x,s,c[1],c[2],1)
        elif k=='rstd': x,s=get(c[1]); var(x,s,c[2],c[3],1)
        elif k=='std': x,s=get(c[1]); var(x,s,c[2],c[3],0)
        elif k=='lambda':
            x,s=get('r'); a,b=lim(c[1],'lo'),lim(c[2],'hi'); L.append(f'var 2 {-INF if b is None else dec(RF/(b[0]*10**12))} {INF if a is None else dec(RF/(a[0]*10**12))} '+f(x))
        elif k=='gamma': x,s=get('r'); a,b=lim(c[1],'lo'),lim(c[2],'hi'); L.append(f'gam {-INF if a is None else dec(a[0])} {INF if b is None else dec(b[0])} '+f(x))
        elif k=='range': x,s=get(c[1]); a,b=lim(c[2],'lo'),lim(c[3],'hi'); L.append(f'rng {0 if a is None else imin(a[0]*s,a[1])} {10**9 if b is None else imax(b[0]*s,b[1])} '+f(x))
        elif k=='entropy': a=lim(c[1],'lo'); L.append(f'ent {imin(a[0]*10**8,a[1])}'); L.append('entx '+dec(a[0]*10**8))
        elif k=='hmix': needH=True; a,b=lim(c[1],'lo'),lim(c[2],'hi'); s=Fr(10*N*N,4); L.append(f'pair {-INF if a is None else imin(a[0]*s,a[1]):.17g} {INF if b is None else imax(b[0]*s,b[1]):.17g}')
        elif k=='omega': # Tm*dS/|dH|>=w ; Tm=T/(sN) K, dS=R*ent/1e8 J/molK, dH=4Q/(10N^2)*1000 J/mol
            needH=True; a=lim(c[1],'lo'); s=100; x=np.rint(P['tm'][0][I]*s).astype(np.int64); K=dec(Fr(1,s*N)*(RF/10**8)/(a[0]*4000/Fr(10*N*N))) # 0.01 K, as published
            L.append(f'omega {K} '+f(x))
        else: raise ValueError(k)
    if needH:
        h=np.rint((miedemaH()[np.ix_(I,I)] if H is None else np.asarray(H,float))*10).astype(np.int64); L.insert(1,'H '+' '.join(f(r) for r in h))
    if topk: k,prop,sign=topk; x,s=ints(prop,I) if props is None else get(prop); L.append(f'topk {k} '+f(sign*x))
    open(path,'w').write('\n'.join(L)+'\n'); return pool
