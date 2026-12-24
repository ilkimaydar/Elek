# loads the public element tables (matminer 0.10.1) for a pool of elements; used by the pilots
import numpy as np,os
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'tables','') # folder with the extracted matminer tables
SYM=('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split()
def tab(name):
    v=[]
    for l in open(D+name+'.table'):
        t=l.split()
        try: v.append(float(t[0]))
        except Exception: v.append(np.nan)
    v=np.array(v+[np.nan]*(118-len(v)))[:118]; return v
def miedemaH():
    H=np.full((118,118),np.nan); ix={s:i for i,s in enumerate(SYM)}
    for l in open(D+'MiedemaLiquidDeltaHf.tsv'):
        t=l.split()
        if len(t)!=3 or t[0] not in ix or t[1] not in ix: continue
        a,b=ix[t[0]],ix[t[1]]; H[a,b]=H[b,a]=float(t[2])
    np.fill_diagonal(H,0); return H
POOL40='Be Mg Al Si Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge Y Zr Nb Mo Ru Rh Pd Ag Cd In Sn La Hf Ta W Re Os Ir Pt Au Pb Bi Sb'.split()
def idx(pool): return np.array([SYM.index(s) for s in pool])
