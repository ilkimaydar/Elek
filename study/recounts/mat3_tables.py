"""Writes the raw public tables of the elements (matminer 0.10.1, read as text from the folder MAT_TABLES) for a list of metals in the form of mat3_recount.cpp. usage: mat3_tables.py Ti,V,Zr,..."""
import os, sys
D = os.environ["MAT_TABLES"].rstrip("/") + "/"; SYM = ('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi').split()
def tab(n): return [l.split()[0] if l.split() else "nan" for l in open(D + n + ".table")]
R, T, G, X, M, V, HH = (tab(n) for n in ("MiracleRadius", "MeltingT", "Column", "Electronegativity", "AtomicWeight", "MolarVolume", "HHIp")); H = {}
for l in open(D + "MiedemaLiquidDeltaHf.tsv"):
    t = l.split()
    if len(t) == 3:
        try: H[t[0], t[1]] = H[t[1], t[0]] = float(t[2])
        except ValueError: pass
el = sys.argv[1].split(","); print(len(el))
for s in el:
    i = SYM.index(s); g = int(float(G[i])); g = 3 if s == "La" else g - 10 if g > 12 else g
    print(s, round(float(R[i])), round(100 * float(T[i])), g, round(100 * float(X[i])), round(1000 * float(M[i])), round(1000 * float(V[i])), round(float(HH[i])))
for a in el: print(*[0 if a == b else round(10 * H[a, b]) for b in el])
