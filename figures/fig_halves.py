"""Fig. 2: why a limit on the size mismatch cannot be checked on two halves. Four real halves of two metals, all metals in equal parts; values from the public tables, atoms drawn to scale (Miracle radii)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('MAT_TABLES', os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "elek", "tables")); sys.path[:0] = [HERE, os.path.join(HERE, "..", "study", "code")]
import figstyle as fs, diagram as dg, case_def as C
from matplotlib.patches import Circle, Rectangle
from known_case import desc, P, SYM
FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE)); rad = lambda a: float(P['r'][0][SYM.index(a)]); K = 0.105 / 158
LEFT, RIGHT = [('Fe', 'Co'), ('Zr', 'Hf')], [('Ni', 'Cu'), ('Nb', 'Ta')]; V = {(l, r): desc({a: .25 for a in l + r}) for l in LEFT for r in RIGHT}
c = dg.Canvas('column', 1.74); W, H = 0.49, 0.38; data = []
def atoms(x, y, pair):
    for i, a in enumerate(pair): s = K * rad(a); cx = x + (i - .5) * 0.235; c.ax.add_patch(Circle((cx, y), s, facecolor='#f1f1f1', edgecolor=fs.SOFT, linewidth=0.7, zorder=3)); c.text(cx, y, a, size=8)
for x0, let, title, key, lim, unit, f in ((0.0, 'a', 'Density below 9', 'density', C.LIMITS['density'], 'g/cm³', '{:.1f}'), (1.77, 'b', 'Mismatch at most 6.6', 'delta', C.LIMITS['delta'], '%', '{:.1f}')):
    c.text(x0 + 0.05, 1.65, f'({let}) {title} {unit}', ha='left', size=8, bold=True)
    for j, r in enumerate(RIGHT): atoms(x0 + 0.89 + j * (W + 0.05), 1.34, r)
    for i, l in enumerate(LEFT):
        y = 0.96 - i * (H + 0.05); atoms(x0 + 0.32, y, l)
        for j, r in enumerate(RIGHT):
            v = V[l, r][key]; ok = v < lim if key == 'density' else v <= lim; x = x0 + 0.89 + j * (W + 0.05)
            c.ax.add_patch(Rectangle((x - W / 2, y - H / 2), W, H, facecolor=fs.TINT[0] if ok else '#ececec', edgecolor=fs.SLOTS[0]['color'] if ok else '#b9b9b9', linewidth=1.1 if ok else 0.6, zorder=2)); c.text(x, y + 0.07, f.format(v), size=8, bold=ok); c.text(x, y - 0.10, 'passes' if ok else 'fails', size=8, soft=True); data.append(dict(limit=title, left='-'.join(l), right='-'.join(r), value=v, passes=bool(ok)))
c.text(0.05, 0.12, 'left half Fe-Co is always easier', ha='left', size=8, soft=True); c.text(1.82, 0.12, 'each left half needs its own kind', ha='left', size=8, soft=True)
print(data); c.save(os.path.join(FIG, 'halves'), data=data, alt='Two small tables. Rows are the left halves iron with cobalt and zirconium with hafnium, columns the right halves nickel with copper and niobium with tantalum, drawn as circles to scale. For the density limit only iron, cobalt, nickel, copper passes. For the size limit the two alloys on the diagonal pass and the two others fail, so neither left half is easier than the other.', status='final')
