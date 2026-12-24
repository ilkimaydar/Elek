"""Fig. 2: (a) one box of 256 alloys next to MoNbTiVZr, four ways to bound its size mismatch; (b, c) share of random boxes that stay undecided, by the side of the box (run MAT-33, final)."""
import sys, os, json, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('MAT_TABLES', os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "elek", "tables")); sys.path[:0] = [HERE, os.path.join(HERE, "..", "study", "code")]
import figstyle as fs, case_def as C
from onebox import ranges
FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE)); RES = os.path.join(HERE, "..", "results_elek", "tables")
r = ranges(['Mo', 'V', 'Nb', 'Zr', 'Ti'], (20, 20, 20, 20), (4, 4, 4, 4), C.LIMITS)
one = dict(free=['Mo', 'V', 'Nb', 'Zr'], balance='Ti', lower=20, side=4, alloys=r['alloys'], true_lo=r['delta_true'][0], true_hi=r['delta_true'][1], ours_lo=r['delta_ours'][0], ours_hi=r['delta_ours'][1], plain_lo=float(r['delta_plain'][0]), plain_hi=float(r['delta_plain'][1]), printed_lo=float(r['delta_printed'][0]), printed_hi=float(r['delta_printed'][1]), decision=r['decide'][0], limit=C.LIMITS['delta'])
json.dump(one, open(os.path.join(FIG, 'onebox.json'), 'w'), indent=1); print(one)
B = list(csv.DictReader(open(os.path.join(RES, 'bounds_undecided.csv'))))
fs.register('intervals, published formula', 'intervals, exact means', 'plain')
fig, ax = fs.new('page', 1.62, 1, 3, gridspec_kw=dict(width_ratios=[1.3, 0.92, 1.28]))
a = ax[0]; rows = [('all alloys listed', 'true', fs.INK, 1.0), ('our bound', 'ours', fs.SLOTS[0]['color'], 1.0), ('published formula', 'printed', fs.SLOTS[1]['color'], 1.0)]
for i, (t, k, c, _) in enumerate(rows):
    y = -i; a.barh(y, one[k + '_hi'] - one[k + '_lo'], left=one[k + '_lo'], height=0.42, color=c, zorder=3); a.text(C.LIMITS['delta'] + 0.5, y, f"{one[k + '_lo']:.2f} to {one[k + '_hi']:.2f}", va='center', fontsize=8) if k != 'printed' else a.text(12.4, y, f"{one[k + '_lo']:.0f} to {one[k + '_hi']:.0f}", va='center', ha='center', color='#ffffff', fontsize=8, zorder=6)
a.set_yticks([-i for i in range(len(rows))], [t for t, *_ in rows]); a.tick_params(axis='y', length=0); a.set_ylim(-2.5, 0.95); a.set_xlim(0, 18.6); a.set_xlabel('Size mismatch (percent)'); a.axvline(C.LIMITS['delta'], color=fs.SOFT, lw=1.0, ls=(0, (4, 2.6)), zorder=2); a.text(C.LIMITS['delta'] + 0.35, 0.68, 'limit', fontsize=8, color=fs.SOFT, va='center')
fs.panel(a, 'a', f"One box of {one['alloys']} alloys")
drawn = [dict(panel='a', alloys_in_the_box=one['alloys'], bound=k, lo=one[k + '_lo'], hi=one[k + '_hi']) for _, k, *_ in rows]
for j, (lim, t) in enumerate((('size mismatch <= 6.6 %', 'Mismatch at most 6.6 %'), ('Omega >= 1.1', '$\\Omega$ at least 1.1'))):
    x = ax[j + 1]; S = sorted((b for b in B if b['limit'] == lim), key=lambda b: int(b['side'])); s = [int(b['side']) for b in S]
    for nm, k in (('intervals, published formula', 'printed'), ('intervals, exact means', 'printed_exact_means'), ('ours', 'ours')): fs.line(x, s, [100 * float(b[k]) for b in S], name=nm)
    fs.line(x, s, [100 * float(b['truth']) for b in S], name='truth', context=True)
    x.set_xscale('log', base=2); x.set_xticks(s, [str(v) for v in s]); x.minorticks_off(); x.set_ylim(0, 104); x.set_yticks([0, 20, 40, 60, 80, 100]); x.set_xlim(1.8, 17.8); [x.plot([1.8, 16], [v, v], color=fs.GRID, lw=0.6, zorder=0) for v in (20, 40, 60, 80, 100)]; x.set_xlabel('Side of the box'); fs.panel(x, 'bc'[j], t)
    drawn += [dict(panel='bc'[j], side=int(b['side']), limit=lim, truth=float(b['truth']), ours=float(b['ours']), printed=float(b['printed']), exact_means=float(b['printed_exact_means'])) for b in S]
ax[1].set_ylabel('Undecided boxes (percent)')
ax[2].set_xlim(1.8, 74); ax[2].spines['bottom'].set_bounds(1.8, 16); ax[2].set_xlabel('Side of the box', x=0.3)
fs.label_ends(ax[2], names={'intervals, published formula': 'published formula', 'intervals, exact means': 'exact means', 'ours': 'our bound', 'truth': 'all alloys listed'})
fs._reg(ax[2])['lines'][:] = [(f'_c: {n_}', l_) for n_, l_ in fs._reg(ax[2])['lines']]  # names for the audit's sidecar: the same four lines as in panel (b)
fs.save(fig, os.path.join(FIG, 'bounds'), data=drawn, alt='Three panels. Left: the size mismatch of 256 alloys around MoNbTiVZr lies between 5.6 and 6.0 percent; our bound gives the same range, interval arithmetic on the published formula gives 0 to 18 percent, which crosses the limit of 6.6. Middle and right: share of undecided boxes for sides 2, 4, 8 and 16; our bound stays close to the truly mixed boxes, interval arithmetic leaves most boxes undecided.', status='final')
