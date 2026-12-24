"""Fig. 7: what published rules let through. Known five-metal alloys (Borg et al. 2020) with one phase, with several phases, and the share of the generated library. Wilson 95 percent intervals for the known alloys. Library shares are exact counts over 14 metals in steps of two percent."""
import sys, os, csv
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
import figstyle as fs
RES = os.path.join(HERE, "..", "results_elek", "tables"); FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE))
K = {(r['group'], r['rule']): r for r in csv.DictReader(open(os.path.join(RES, 'known_rules.csv')))}; D = {r['rule']: int(r['answers']) / int(r['alloys']) for r in csv.DictReader(open(os.path.join(RES, 'library_shares.csv')))}
N = [(k, t, D[k]) for k, t in (('solid-solution window', 'enthalpy, size, entropy'), ('Omega and mismatch', '$\\Omega$ and size'), ('enthalpy window', 'enthalpy and size'), ('packing parameter', 'packing'), ('entropy over mismatch', 'entropy over size'))]
fig, ax = fs.new('column', 1.95); out = []
for i, (r, t, lib) in enumerate(N):
    y = len(N) - 1 - i
    for g, dy, mk, fc, lab in (('single phase', .16, 'o', fs.INK, 'one phase'), ('several phases or other', -.16, 'o', '#ffffff', 'several phases')):
        q = K[g, r]; s, a, b = 100 * float(q['share']), 100 * float(q['lo']), 100 * float(q['hi']); ax.plot([a, b], [y + dy] * 2, color=fs.SOFT, lw=0.9, zorder=2, solid_capstyle='butt'); ax.plot([s], [y + dy], marker=mk, ms=5, mfc=fc, mec=fs.INK, mew=0.9, ls='none', zorder=3, label=lab if not i else None); out.append(dict(rule=r, group=g, percent=s, lo=a, hi=b, alloys=int(q['alloys']), passed=int(q['passed'])))
    ax.plot([100 * lib], [y], marker='|', ms=12, mew=2.2, color=fs.SLOTS[0]['color'], ls='none', zorder=4, label='whole library' if not i else None); out.append(dict(rule=r, group='library', percent=100 * lib, lo='', hi='', alloys='', passed=''))
ax.set_yticks(range(len(N)), [t for _, t, _ in N][::-1]); ax.set_ylim(-.55, len(N) - .45); ax.set_xlim(-2, 103); ax.set_xlabel('Percent of the alloys that the rule accepts'); fs.grid(ax, 'x'); ax.tick_params(axis='y', length=0)
h, l = ax.get_legend_handles_labels(); fig.legend(h, l, loc='outside upper left', ncols=3, columnspacing=1.4, handletextpad=0.2, fontsize=8)
fs.save(fig, os.path.join(FIG, 'known'), data=out, alt='Five published rules, one row each. Known alloys with one phase pass the three broad rules with 84 to 100 percent, known alloys with several phases with 68 to 93 percent. Of all generated alloys the same rules accept only a few percent.', status='final')
