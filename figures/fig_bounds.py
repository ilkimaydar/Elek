"""f2_fig_bounds.py: Fig. 2, drawn anew after the figure check (finding MAT-G06), same data as fig2_bounds.py. (a) one box of 256 alloys next to MoNbTiVZr, three ranges of its size mismatch; (b), (c) share of random boxes that stay open, by the side of the box (run MAT-33, final).
The share that no bound can settle is a pale field under the curves. Usage: python3 -B f2_fig_bounds.py"""
import sys, os, json, csv
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
import figstyle as fs
FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE)); RES = os.path.join(HERE, "..", "results_elek", "tables")
one = json.load(open(os.path.join(RES, 'onebox.json'))); B = list(csv.DictReader(open(os.path.join(RES, 'bounds_undecided.csv')))); own, amber = fs.SLOTS[0]['color'], fs.SLOTS[1]['color']; FIELD = '#dedede'
fs.register('intervals, published formula', 'intervals, exact means', 'plain'); fig, ax = fs.new('page', 1.95, 1, 3, gridspec_kw=dict(width_ratios=[1.12, 1, 1]))
a = ax[0]; rows = [('true range', 'true', fs.INK), ('our bound', 'ours', own), ('interval\narithmetic', 'printed', amber)]
for i, (t, k, c) in enumerate(rows):
    lo, hi = one[k + '_lo'], one[k + '_hi']; a.barh(-i, hi - lo, left=lo, height=0.44, color=c, zorder=3)
    if k == 'printed': a.text(9.0, -i, f'{lo:.0f} to {hi:.0f}: stays open', va='center', ha='center', color='#ffffff', fontsize=8, zorder=6)
    else: a.text(one['limit'] + 0.55, -i, f'{lo:.2f} to {hi:.2f}' + (': settled' if k == 'ours' else ''), va='center', fontsize=8)
a.set_yticks([-i for i in range(3)], [t for t, *_ in rows]); a.tick_params(axis='y', length=0); a.set_ylim(-2.55, 0.95); a.set_xlim(0, 18.6); a.set_xticks([0, 5, 10, 15]); a.set_xlabel('Size mismatch (percent)')
a.axvline(one['limit'], color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=2); a.text(one['limit'] + 0.4, 0.68, 'limit 6.6', fontsize=8, color=fs.SOFT, va='center'); fs.panel(a, 'a', f"One box of {one['alloys']} alloys")
drawn = [dict(panel='a', alloys_in_the_box=one['alloys'], bound=k, lo=one[k + '_lo'], hi=one[k + '_hi']) for _, k, _ in rows]
for j, (lim, t) in enumerate((('size mismatch <= 6.6 %', 'Mismatch at most 6.6 %'), ('Omega >= 1.1', '$\\Omega$ at least 1.1'))):
    x = ax[j + 1]; S = sorted((b for b in B if b['limit'] == lim), key=lambda b: int(b['side'])); s = [int(b['side']) for b in S]; tr = [100 * float(b['truth']) for b in S]; n0 = '' if j == 0 else '_c: '
    x.fill_between(s, 0, tr, color=FIELD, lw=0, zorder=1); fs._reg(x)['lines'].append((n0 + 'truth', x.plot(s, tr, color=fs.AXIS, lw=0.9, zorder=2)[0]))
    for nm, k in (('intervals, published formula', 'printed'), ('intervals, exact means', 'printed_exact_means'), ('ours', 'ours')): fs.line(x, s, [100 * float(b[k]) for b in S], name=nm)
    x.set_xscale('log', base=2); x.set_xticks(s, [str(v) for v in s]); x.minorticks_off(); x.set_ylim(0, 104); x.set_yticks([0, 20, 40, 60, 80, 100]); x.set_xlim(1.8, 17.8); fs.grid(x); x.set_xlabel('Side of the box (steps of 1 %)'); fs.panel(x, 'bc'[j], t)
    drawn += [dict(panel='bc'[j], side=int(b['side']), limit=lim, truth=float(b['truth']), ours=float(b['ours']), printed=float(b['printed']), exact_means=float(b['printed_exact_means'])) for b in S]
fs._reg(ax[2])['lines'][:] = [(n if n.startswith('_c: ') else f'_c: {n}', l) for n, l in fs._reg(ax[2])['lines']]  # names for the audit's sidecar: the same four series as in panel (b)
ax[1].set_ylabel('Open boxes (percent)'); T = dict(fontsize=8, linespacing=1.05, zorder=8, color=fs.INK)
ax[1].text(4.55, 77, 'interval\narithmetic', ha='left', va='center', **T); ax[1].text(3.55, 35, 'with exact\nmeans', ha='right', va='center', **T); ax[1].text(12.1, 54.6, 'ours', ha='center', va='center', fontweight='bold', **T)
ax[2].text(15.6, 13, 'cannot be settled\nby any bound', ha='right', va='center', **T)
fs.save(fig, os.path.join(FIG, 'bounds'), data=drawn, alt='Three panels. Left: the size mismatch of 256 alloys around MoNbTiVZr lies between 5.6 and 6.0 percent; our bound gives the same range and settles the limit of 6.6, interval arithmetic on the published formula gives 0 to 18 percent and leaves it open. Middle and right: share of open boxes for sides 2, 4, 8 and 16; a pale field shows the boxes that no bound can settle, our bound stays close to it, interval arithmetic leaves most boxes open, and interval arithmetic with exact means lies between.', status='final')
