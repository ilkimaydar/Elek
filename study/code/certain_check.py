"""certain_check.py: runs certain_recount.cpp. Tables of the elements are read as text by full_tables.py and here; no code of the search is used. usage (from another program): recount(metals, N, query 0..3, parts, part)"""
import json, os, subprocess, sys
from fractions import Fraction as F
from full_tables import SYM
HERE = os.path.dirname(os.path.abspath(__file__)); NAMES = ('running question', 'light bcc', 'light fcc', 'narrow refractory')
def compile_(out): subprocess.run(['g++', '-O3', '-march=native', '-fopenmp', '-w', '-o', out, os.path.join(HERE, 'certain_recount.cpp')], check=True)
def recount(prog, metals, N, query, threads, parts=1, part=0, seconds=99999, env=None):
    t = f'rc_{os.getpid()}'; open(t + '.txt', 'w').write(subprocess.run([sys.executable, '-B', os.path.join(HERE, 'full_tables.py'), ','.join(metals)], capture_output=True, text=True, check=True).stdout)
    chi = [l.split()[0] if l.split() else 'nan' for l in open(os.environ['MAT_TABLES'].rstrip('/') + '/Electronegativity.table')]; c = [100 * F(chi[SYM.index(s)]) for s in metals]; assert all(x.denominator == 1 for x in c); open(t + '.chi', 'w').write(' '.join(str(int(x)) for x in c))
    p = subprocess.run([prog, t + '.txt', t + '.chi', str(query), str(N), str(threads), str(parts), str(part), str(seconds)], capture_output=True, text=True, env={**os.environ, **(env or {})}); os.remove(t + '.txt'); os.remove(t + '.chi')
    if p.returncode: raise RuntimeError(p.stderr[:500])
    return json.loads(p.stdout)
