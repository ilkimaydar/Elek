"""Fig. 1: one slice of the library (20 at.% Ti, 20 at.% V, the rest Mo, Nb, Zr) as the search settles it. Real element data, real limits; every decision is checked by listing.
Usage: python3 -B fig1_slice.py  (writes paper/figs/slice.* and paper/results/slice.json)"""
import sys, os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('MAT_TABLES', os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "elek", "tables")); sys.path[:0] = [HERE, os.path.join(HERE, "..", "study", "code")]
import figstyle as fs
from boxsearch import Search
import case_def as C
EPS = 1.; from known_case import P as TAB_, SYM; S_r = {a: TAB_['r'][0][SYM.index(a)] * (1. if TAB_['r'][0][SYM.index('Fe')] > 50 else 100.) for a in list(C.SLICE['fixed']) + [C.SLICE['right'], C.SLICE['top'], C.SLICE['balance']]}
FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE)); RES = os.path.join(HERE, "..", "results_elek", "tables")
bal, fx, fy = C.SLICE['balance'], C.SLICE['right'], C.SLICE['top']; fix = C.SLICE['fixed']; M = 100 - sum(fix.values())
S = Search(list(fix) + [fx, fy, bal], 100, C.LIMITS); boxes, tests = [], 0
for i in range(1, M, 16):
    for j in range(1, M, 16): b, t = S.run(tuple(fix.values()) + (i, j), (1, 1, 16, 16)); boxes += b; tests += t
alloys, wrong = S.check(boxes); assert wrong == 0
inside = [b for b in boxes if S.members(b[0], b[1])]; big = lambda r: [b for b in inside if b[2] == r and max(b[1]) > 1]; n = lambda L: sum(len(S.members(b[0], b[1])) for b in L)
out = dict(fixed=fix, corners=dict(left=bal, right=fx, top=fy), alloys=alloys, answers=n([b for b in inside if b[2] == 1]), tests=tests, boxes_counted=len(big(1)), alloys_counted_in_boxes=n(big(1)), boxes_dropped=len(big(-1)), alloys_dropped_in_boxes=n(big(-1)), tested_alone=len([b for b in inside if max(b[1]) == 1]), wrong=wrong, limits=C.LIMITS)
json.dump(out, open(os.path.join(FIG, 'slice.json'), 'w'), indent=1); print(out)
h = np.sqrt(3) / 2; P = lambda x, y: (np.asarray(x) + np.asarray(y) / 2, h * np.asarray(y))
fig, ax = fs.new('column', 2.62)
from matplotlib.patches import Polygon; from matplotlib.lines import Line2D; from matplotlib.patches import Patch
tri = Polygon(np.c_[P([0, M, 0], [0, 0, M])], closed=True, fc='none', ec=fs.INK, lw=0.8, zorder=6); ax.add_patch(tri)
COL = {1: fs.RAMP[2], -1: '#f4f4f4'}; ONE = {1: fs.SLOTS[0]['color'], -1: '#8c8c8c'}
for l, s, r, _ in inside:
    a, b = l[2] - .5, l[3] - .5; X, Y = P([a, a + s[2], a + s[2], a], [b, b, b + s[3], b + s[3]]); q = Polygon(np.c_[X, Y], closed=True, fc=COL[r] if max(s) > 1 else ONE[r], ec='#ffffff' if max(s) == 1 else '#9a9a9a', lw=0.35 if max(s) > 1 else 0.2, zorder=2 if max(s) > 1 else 3); ax.add_patch(q); q.set_clip_path(tri)
# the true borders of the limits, from the formulas at real amounts
g = np.linspace(0.02, M - 0.02, 260); A, B = np.meshgrid(g, g); ok = A + B < M - 0.02
from slices3 import descv
X5 = np.column_stack([np.full(A.size, v) for v in fix.values()] + [np.where(ok, A, 1).ravel(), np.where(ok, B, 1).ravel(), np.where(ok, M - A - B, 1).ravel()]).astype(float); V = descv(list(fix) + [fx, fy, bal], X5)
for key, lim in (('delta', C.LIMITS['delta']), ('hhi', C.LIMITS['hhi']), ('tm', C.LIMITS['tm'])):
    Z = np.where(ok, V[key].reshape(A.shape), np.nan)
    if np.nanmin(Z) < lim < np.nanmax(Z): x, y = P(A, B); ax.contour(x, y, Z, levels=[lim], colors=[fs.INK], linewidths=1.3, zorder=5)
# the size border when every radius may err by 1 pm (Theorem on uncertain tables): sigma + eps sqrt(1 + t^2) = t M inside, minus outside
rm = np.array([S_r[a] for a in list(fix) + [fx, fy, bal]]); mean = (X5 @ rm / 100.).reshape(A.shape); tt = C.LIMITS['delta'] / 100.; sd = V['delta'].reshape(A.shape) / 100. * mean
for sg in (1., -1.): x, y = P(A, B); ax.contour(x, y, np.where(ok, sd + sg * EPS * np.sqrt(1 + tt * tt) - tt * mean, np.nan), levels=[0.], colors=[fs.INK], linewidths=0.9, linestyles=[(0, (3, 2))], zorder=5)
ax.text(P(0, 0)[0] + 51.0, h * 23.8, 'size border for\nerrors of 1 pm', fontsize=8, ha='left', va='center', linespacing=1.12, zorder=9)
star = [C.ALLOY[fx], C.ALLOY[fy]]; sx, sy = P(*star); ax.plot(sx, sy, marker='*', ms=9, color=fs.INK, mec='#ffffff', mew=0.6, zorder=8)
T = lambda x, y, t, **k: ax.text(*P(x, y), t, fontsize=k.pop('fontsize', 8), zorder=9, linespacing=1.1, **k)
ax.text(0, -1.4, f'60 % {bal}', ha='center', va='top', fontsize=8); ax.text(M, -1.4, f'60 % {fx}', ha='center', va='top', fontsize=8); ax.text(*(np.array(P(0, M)) + np.array([0, 1.0])), f'60 % {fy}', ha='center', va='bottom', fontsize=8)
ax.set_aspect('equal'); ax.axis('off')
C.annotate(ax, P, fs)
ax.set_xlim(-19.0, M + 14.9); ax.set_ylim(-13.5, h * M + 4.8)
y0 = -9.6
for x, w, c, e, t in ((-18.7, 3.2, COL[1], '#9a9a9a', 'counted whole'), (8.2, 3.2, COL[-1], '#9a9a9a', 'dropped whole'), (35.6, 1.5, None, None, 'tested alone, blue passes')):
    if c: ax.add_patch(Polygon([(x, y0 - 1.5), (x + w, y0 - 1.5), (x + w + 1.7, y0 + 1.5), (x + 1.7, y0 + 1.5)], closed=True, fc=c, ec=e, lw=0.5)); ax.text(x + w + 2.9, y0, t, fontsize=8, va='center')
    else:
        for k, r in ((0, 1), (1, -1)): ax.add_patch(Polygon([(x + k * 1.9, y0 - .8), (x + k * 1.9 + 1.5, y0 - .8), (x + k * 1.9 + 2.3, y0 + .8), (x + k * 1.9 + .8, y0 + .8)], closed=True, fc=ONE[r], ec='none'))
        ax.text(x + 5.3, y0, t, fontsize=8, va='center')
fs.save(fig, os.path.join(FIG, 'slice'), data=[dict(corner_percent=M, x_right=b[0][2], x_top=b[0][3], side_right=b[1][2], side_top=b[1][3], settled={1: 'counted', -1: 'dropped'}[b[2]]) for b in inside], alt=C.ALT, status='final')
