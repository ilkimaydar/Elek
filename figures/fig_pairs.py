"""f2_fig_pairs.py: Fig. 6, drawn anew after the figure check (finding MAT-G07): rules against rules, with the share of the library that each rule accepts beside its name, and a gap after the five rules that predict a solid solution.
Cell = share of the alloys that the rule of the row accepts and the rule of the column rejects. Exact counts over all 40 metals in steps of five percent (2,550,439,008 alloys). Usage: python3 -B f2_fig_pairs.py"""
import csv, json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import figstyle as fs
from matplotlib.patches import Rectangle
RES = os.path.join(HERE, "..", "results_elek", "tables"); FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE)); R = list(csv.DictReader(open(os.path.join(RES, 'pairs_40_metals.csv')))); ALL = 2550439008
N = [('Omega', '$\\Omega$ and size'), ('enthalpy window', 'enthalpy and size'), ('Lambda', 'entropy over size'), ('packing', 'packing'), ('size 6.5', 'size alone, 6.5 %'), ('high entropy', 'high entropy'), ('fcc', 'electrons, fcc'), ('bcc', 'electrons, bcc')]
v = {(r['accepts'], r['other']): 100 * float(r['rejected_share']) for r in R}; first = {r['accepts']: int(r['first']) for r in R}; assert all(int(r['alloys']) == ALL and int(r['first']) == first[r['accepts']] for r in R); k = len(N); acc = {a: 100 * first[a] / ALL for a, _ in N}
STEP = fs.RAMP[0::2]; step = lambda x: min(int(x // 20), 4)  # five steps of one hue, a step for every twenty percent, so that they stay apart in grey print
at = [i + (0.32 if i > 4 else 0) for i in range(k)]; fig, ax = fs.new('column', 2.38); cells = {}
for i, (a, _) in enumerate(N):
    ax.text(-1.12, at[i], f'{acc[a]:.0f}', ha='center', va='center', fontsize=8, color=fs.INK)
    for j, (b, _) in enumerate(N):
        if i == j: ax.text(at[j], at[i], '\u2013', ha='center', va='center', fontsize=8, color=fs.SOFT); continue
        cells[a, b] = v[a, b]; ax.add_patch(Rectangle((at[j] - .5, at[i] - .5), 1, 1, facecolor=STEP[step(v[a, b])], edgecolor='#ffffff', lw=1.2, zorder=2)); ax.text(at[j], at[i], f'{v[a, b]:.0f}', ha='center', va='center', fontsize=8, color='#ffffff' if step(v[a, b]) > 2 else fs.INK, zorder=3)
ax.set_xlim(-1.62, at[-1] + .5); ax.set_ylim(at[-1] + .5, -.5); ax.set_yticks(at, [t for _, t in N]); ax.set_xticks([-1.12] + at, ['accepts'] + [t for _, t in N], rotation=38, ha='left', rotation_mode='anchor'); ax.xaxis.tick_top(); ax.tick_params(length=0, pad=2); ax.get_xticklabels()[0].set_fontweight('bold')
for s in ax.spines.values(): s.set_visible(False)
ax.set_xlabel('... but rejected by this rule (percent)', x=0.58); ax.xaxis.set_label_position('bottom'); ax.set_ylabel('Accepted by this rule ...')
fs.save(fig, os.path.join(FIG, 'pairs'), data=[dict(accepted_by=a, rejected_by=b, percent=v[a, b], accepts_percent_of_the_library=acc[a]) for a, _ in N for b, _ in N if a != b], alt='Matrix of eight published rules with one more column for the share of all alloys that each rule accepts, from three percent for the rule on entropy over size to 67 percent for the bcc rule. The rule on size alone takes at most 6.5 percent. Each cell gives the percentage of the alloys accepted by the rule of the row that the rule of the column rejects. Most cells are above fifty percent; the rule for entropy over size rejects 84 percent of the alloys that the rule for Omega and size accepts. A gap separates the five rules that predict a solid solution from the three others.', status='final')
p = os.path.join(FIG, 'pairs.audit.json'); d = json.load(open(p, encoding='utf-8'))  # the audit's sidecar gets the values of the drawn cells, one series for each row
d['artists'] = {'series': [dict(name=a, kind='cells of one row', x=[b for b, _ in N if b != a], y=[cells[a, b] for b, _ in N if b != a]) for a, _ in N] + [dict(name='accepts', kind='column of numbers', x=[a for a, _ in N], y=[acc[a] for a, _ in N])]}
json.dump(d, open(p, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
