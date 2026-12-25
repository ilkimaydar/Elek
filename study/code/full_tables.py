"""Writes the raw public tables of the elements (matminer 0.10.1, read as text from the folder MAT_TABLES, all digits) for full_recount.cpp. usage: full_tables.py Ti,V,Zr,...   shares no code with the builder of the search"""
import os, sys
from fractions import Fraction as F
D = os.environ["MAT_TABLES"].rstrip("/") + "/"; SYM = ('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi').split()
def tab(n): return [l.split()[0] if l.split() else "nan" for l in open(D + n + ".table")]
R, T, G, M, V, HH = (tab(n) for n in ("MiracleRadius", "MeltingT", "Column", "AtomicWeight", "MolarVolume", "HHIp")); H = {}
for l in open(D + "MiedemaLiquidDeltaHf.tsv"):
    t = l.split()
    if len(t) == 3:
        try: H[t[0], t[1]] = H[t[1], t[0]] = F(t[2])
        except ValueError: pass
def whole(x, name): assert F(x).denominator == 1, name; return int(x)
if __name__ == "__main__":
    el = sys.argv[1].split(","); print(len(el))
    for s in el:
        i = SYM.index(s); g = whole(F(G[i]), s); g = 3 if s == "La" else g - 10 if g > 12 else g; h = whole(F(HH[i]), s); assert h % 100 == 0
        print(s, whole(F(R[i]), s), whole(100 * F(T[i]), s), g, whole(10**8 * F(M[i]), s), whole(10**8 * F(V[i]), s), h)
    for a in el: print(*[0 if a == b else whole(10 * H[a, b], a + b) for b in el])
