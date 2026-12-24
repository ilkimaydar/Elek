"""The same tables for mat5_masses.cpp, with molar masses and volumes in all published digits. usage: mat5_tables.py Ti,V,Zr,..."""
import os, sys
from fractions import Fraction as F
EL = sys.argv[1].split(","); sys.argv = ["x", "Ti"]
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()): exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mat3_tables.py")).read().replace("el = sys.argv[1].split(\",\")", "el = ['Ti']"))
def main(el):
    print(len(el))
    for s in el:
        i = SYM.index(s); g = int(float(G[i])); g = g - 10 if g > 12 else g; m = F(M[i]); v = F(V[i]); assert (m * 10 ** 7).denominator == 1 and (v * 10 ** 7).denominator == 1
        print(s, int(float(R[i])), round(100 * float(T[i])), g, int(m * 10 ** 7), int(v * 10 ** 7), int(float(HH[i])), round(1000 * float(M[i])), round(10 * float(M[i])))
    for a in el: print(*[0 if a == b else round(10 * H[a, b]) for b in el])
main(EL)
