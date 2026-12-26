"""f2_fig_law.py: Fig. 4, drawn anew after the figure check (findings MAT-G01, G02, G12) with the runs MAT-F2 and MAT-F3; takes the place of r1_figure.py. (a) speedup over the best baseline against the share of the alloys that pass: the 28 drawn queries on 127 billion alloys of 23 metals,
and the six queries of the main table with all amounts for which a share and a baseline exist (four selective counts, two broad rules); dashed: least-squares line through the drawn queries with an answer. (b) the same drawn queries when every metal holds 5 to 35 percent:
our search and the prefix search with the corner test, both against the prefix search, the only baseline there; a thin line ties the two marks of a query. Usage: python3 -B f2_fig_law.py"""
import csv, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import figstyle as fs
rd = lambda n: list(csv.DictReader(open(os.path.join(HERE, "..", "results_elek", "tables", n), encoding='utf-8'))); f = float; own, brown = fs.SLOTS[0]['color'], fs.SLOTS[3]['color']; LO = 1e-7
D = [dict(number=int(a['number']), share=f(a['share']), ratio=f(b['ratio']), rshare=f(b['range_share_percent']) / 100, ours=f(b['range_ratio']), corner=f(b['range_prefix_s']) / f(b['range_corner_s'])) for a, b in zip(rd('final_drawn.csv'), rd('table_drawn.csv')) if a['number'] == b['number'] and abs(f(a['ratio']) / f(b['ratio']) - 1) < 1e-9]; assert len(D) == 28
Q = {r['question']: r for r in rd('table_passes.csv')}; S = [dict(query=r['question'], share=f(Q[r['question']]['all_percent']) / 100, ratio=f(r['ratio'])) for r in rd('table_main.csv') if r['amounts'] == 'All' and r['question'] in Q and r['ratio'] != '\u2013']; assert len(S) == 6
L = json.load(open(os.path.join(HERE, "..", "results_elek", "tables", 'final_numbers.json')))['law']; k, c = L['slope'], math.log10(L['factor']); P = [d for d in D if d['share'] >= LO]; R = [d for d in D if d['rshare'] >= LO]; print(len(P), 'and', len(R), 'drawn queries shown'); assert len(P) == len(R) == 25
fig, (a, b) = fs.new('column', 2.15, 1, 2, sharey=True)
for ax in (a, b): ax.set_xscale('log'); ax.set_yscale('log'); ax.axhline(1, color=fs.INK, lw=0.9, zorder=2)
x = np.linspace(-6.3, math.log10(.6), 40); a.plot(10 ** x, 10 ** (c + k * x), color=fs.SOFT, lw=1.1, ls=(0, (4, 2.6)), zorder=2)
drawn = dict(ls='none', marker='o', ms=4.2, mfc='#ffffff', mec=own, mew=1.0)
l1 = a.plot([d['share'] for d in P], [d['ratio'] for d in P], zorder=3, **drawn)[0]; l2 = a.plot([d['share'] for d in S], [d['ratio'] for d in S], ls='none', marker='D', ms=4.4, mfc=own, mec='#ffffff', mew=0.5, zorder=4)[0]
for d in R: b.plot([d['rshare']] * 2, [d['ours'], d['corner']], color='#a9a9a9', lw=0.8, zorder=2.5, solid_capstyle='butt')
l3 = b.plot([d['rshare'] for d in R], [d['corner'] for d in R], ls='none', marker='^', ms=4.3, mfc=brown, mec='#ffffff', mew=0.5, zorder=4)[0]; l4 = b.plot([d['rshare'] for d in R], [d['ours'] for d in R], zorder=3, **drawn)[0]
fs._reg(a)['lines'] += [('drawn queries, 1 to 96 percent of a metal', l1), ('six queries on the main library', l2)]; fs._reg(b)['lines'] += [('_b: corner test, drawn queries, 5 to 35 percent', l3), ('_b: our search, drawn queries, 5 to 35 percent', l4)]
for ax, l, h in ((a, 'a', '1 to 96 % of a metal'), (b, 'b', '5 to 35 % of a metal')):
    ax.set_xlim(1.4, LO / 1.5); t = [-1, -4, -7]; ax.set_xticks([10. ** z for z in t], [f'{10. ** (z + 2):.5f}'.rstrip('0').rstrip('.') for z in t]); ax.minorticks_off(); fs.grid(ax); fs.panel(ax, l, h)
fig.supxlabel('Alloys that pass (percent, log scale)', fontsize=8.5); w = [0.2, 0.5, 1, 2, 5, 10, 20, 50, 100]; a.set_ylim(0.16, 130); a.set_yticks(w, [f'{z:g}' for z in w]); a.set_ylabel('Speedup over the best baseline'); b.set_ylabel('Speedup over the prefix search')
T = dict(fontsize=8, color=fs.SOFT, ha='right', zorder=8); b.text(LO / 1.2, 1.12, 'ours faster', va='bottom', **T); b.text(LO / 1.2, 0.86, 'ours slower', va='top', **T)
fig.legend([l2, l1, l3], ['main library', 'drawn queries', 'corner test'], loc='outside upper center', ncols=3, columnspacing=0.9, handletextpad=0.1, borderpad=0.0, fontsize=8)
data = [dict(panel='a', query=d['number'], library='23 metals, 1 to 96 percent', method='our search', share=d['share'], speedup=d['ratio']) for d in D] + [dict(panel='a', query=d['query'], library='main library', method='our search', share=d['share'], speedup=d['ratio']) for d in S] + [dict(panel='b', query=d['number'], library='23 metals, 5 to 35 percent', method=m, share=d['rshare'], speedup=d[z]) for m, z in (('our search', 'ours'), ('prefix search with corner test', 'corner')) for d in D]
for r in data: r.update(smallest_amount_percent=1 if r['panel'] == 'a' else 5, largest_amount_percent=96 if r['panel'] == 'a' else 35)
fs.save(fig, os.path.join(os.environ.get("FIGURE_FOLDER", HERE), 'law'), data=data, alt=open(os.path.join(HERE, 'fig_law_alt.txt'), encoding='utf-8').read().strip(), status='final')
