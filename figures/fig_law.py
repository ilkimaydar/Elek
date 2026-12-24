"""Fig. law: speedup over the prefix search of 28 drawn queries, with 1 to 96 percent of a metal and with 5 to 35 percent."""
import csv, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); TAB = os.path.join(HERE, '..', 'results_elek', 'tables'); sys.path.insert(0, HERE); import figstyle as fs
rd = lambda n: list(csv.DictReader(open(os.path.join(TAB, n), encoding='utf-8'))); f = float; own, soft = fs.SLOTS[0]['color'], '#5c5c5c'; LO = 1e-7
D = [dict(number=int(a['number']), share=f(b['share_percent']) / 100, ratio=f(b['ratio']), rshare=f(b['range_share_percent']) / 100, ours=f(b['range_ratio']), corner=f(b['range_prefix_s']) / f(b['range_corner_s'])) for a, b in zip(rd('final_drawn.csv'), rd('table_drawn.csv')) if a['number'] == b['number']]; assert len(D) == 28
B = {(r['library'], r['question']): r for r in rd('final_best.csv')}; S = [B['B100', q] for q in ('running question', 'light bcc', 'light fcc', 'narrow refractory')]; X = sorted((f(k), v) for k, v in json.load(open(os.path.join(TAB, 'final_numbers.json')))['law']['fitted'].items())
fig, (a, b) = fs.new('column', 1.62, 1, 2, sharey=True); g10 = np.log10
for ax in (a, b): ax.set_xscale('log'); ax.set_yscale('log'); ax.axhline(1, color=fs.INK, lw=0.9, zorder=2)
e = g10([z[0] for z in X]); k = (g10(X[-1][1][0]) - g10(X[0][1][0])) / (e[-1] - e[0]); c = g10(X[-1][1][0]) - k * e[-1]; x = np.linspace(-6, math.log10(.6), 60)
def ext(i): v = g10([z[1][i] for z in X]); return 10 ** np.where(x <= e[-1], np.interp(x, e, v), v[-1] + (x - e[-1]) * (v[-1] - v[-2]) / (e[-1] - e[-2]))
a.fill_between(10 ** x, ext(1), ext(2), color=fs.TINT[0], lw=0, zorder=1); a.plot(10 ** x, 10 ** (c + k * x), color=fs.SOFT, lw=1.1, ls=(0, (4, 2.6)), zorder=2)
P = [d for d in D if d['share'] >= LO]; R = [d for d in D if d['rshare'] >= LO]; assert len(P) == 25 and len(R) == 25
l1 = a.plot([d['share'] for d in P], [d['ratio'] for d in P], ls='none', marker='o', ms=4.2, mfc='#ffffff', mec=own, mew=1.0, zorder=3, label='our search')[0]
l2 = a.plot([f(r['answers']) / f(r['alloys']) for r in S], [f(r['prefix_s']) / f(r['ours_s']) if 'prefix_s' in r and r['prefix_s'] else f(r['ratio']) for r in S], ls='none', marker='D', ms=4.4, mfc=own, mec=own, zorder=4, label='our search, main library')[0]
l3 = b.plot([d['rshare'] for d in R], [d['corner'] for d in R], ls='none', marker='^', ms=4.2, mfc='#b9b9b9', mec=soft, mew=0.8, zorder=3, label='prefix search with corner test')[0]
l4 = b.plot([d['rshare'] for d in R], [d['ours'] for d in R], ls='none', marker='o', ms=4.2, mfc='#ffffff', mec=own, mew=1.0, zorder=4, label='_b: our search')[0]
fs._reg(a)['lines'] += [('drawn queries, 1 to 96 percent of a metal', l1), ('designer queries, main library', l2)]; fs._reg(b)['lines'] += [('_b: corner test, drawn queries, 5 to 35 percent', l3), ('_b: our search, drawn queries, 5 to 35 percent', l4)]
t = [-1, -3, -5, -7]
for ax, l, h in ((a, 'a', '1 to 96 % of a metal'), (b, 'b', '5 to 35 % of a metal')):
    ax.set_xlim(1.2, LO); ax.set_xticks([10. ** z for z in t], [f'{10. ** (z + 2):g}' if z > -5 else f'$10^{{{z + 2}}}$' for z in t]); ax.minorticks_off(); fs.grid(ax); fs.panel(ax, l, h); ax.set_xlabel('Alloys that pass (%)')
w = [0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]; a.set_ylim(0.2, 420); a.set_yticks(w, [f'{z:g}' for z in w]); a.set_ylabel('Speedup over\nthe prefix search')
T = dict(fontsize=8, linespacing=1.05, zorder=8, bbox=dict(facecolor='#ffffff', edgecolor='none', pad=0.5))
a.legend([l2, l1], ['main library', 'drawn queries'], loc='upper left', handletextpad=0.1, borderpad=0.15, labelspacing=0.25, fontsize=8, frameon=True, facecolor='#ffffff', edgecolor='none', framealpha=1.0); b.legend([l4, l3], ['our search', 'corner test'], loc='upper left', handletextpad=0.1, borderpad=0.15, labelspacing=0.25, fontsize=8, frameon=True, facecolor='#ffffff', edgecolor='none', framealpha=1.0)
data = [dict(panel='a', query=d['number'], library='23 metals, 1 to 96 percent', method='our search', share=d['share'], speedup_over_prefix=d['ratio']) for d in D] + [dict(panel='a', query=r['question'], library='main library', method='our search', share=f(r['answers']) / f(r['alloys']), speedup_over_prefix=f(r['ratio'])) for r in S] + [dict(panel='b', query=d['number'], library='23 metals, 5 to 35 percent', method=m, share=d['rshare'], speedup_over_prefix=d[z]) for m, z in (('our search', 'ours'), ('prefix search with corner test', 'corner')) for d in D]
for r in data: r.update(smallest_amount_percent=1 if r['panel'] == 'a' else 5, largest_amount_percent=96 if r['panel'] == 'a' else 35)
fs.save(fig, os.path.join(os.environ.get('FIGURE_FOLDER', HERE), 'law'), data=data, alt='Two scatter plots on logarithmic axes with the speedup over the prefix search against the share of the alloys that pass, which falls from left to right. Left, with one to ninety-six percent of a metal, all circles lie above one and rise to the right, inside a band around a dashed line, and filled marks of the main library lie on the line or above it. Right, with five to thirty-five percent of each metal, the circles of our search scatter between a quarter and nine, and most triangles of the prefix search with the corner test lie at or above the circles.', status='final')
print(len(P), 'and', len(R), 'drawn queries shown')
