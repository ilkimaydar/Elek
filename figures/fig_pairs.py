"""Fig. 6: rules against rules. Cell = share of the alloys that the rule of the row accepts and the rule of the column rejects. Exact counts over all 40 metals in steps of five percent (2,550,439,008 alloys), final engine."""
import sys, os, csv, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE]
import figstyle as fs
RES = os.path.join(HERE, "..", "results_elek", "tables"); FIG = os.path.join(os.environ.get("FIGURE_FOLDER", HERE))
R = list(csv.DictReader(open(os.path.join(RES, 'pairs_40_metals.csv'))))
N = [('Omega', '$\\Omega$ and size'), ('enthalpy window', 'enthalpy and size'), ('Lambda', 'entropy over size'), ('packing', 'packing'), ('size 6.5', 'size alone'), ('high entropy', 'high entropy'), ('fcc', 'electrons, fcc'), ('bcc', 'electrons, bcc')]
v = {(r['accepts'], r['other']): 100 * float(r['rejected_share']) for r in R}; k = len(N)
from matplotlib.colors import LinearSegmentedColormap
cm = LinearSegmentedColormap.from_list('ramp', fs.RAMP); fig, ax = fs.new('column', 2.26); Z = np.array([[np.nan if a == b else v[a, b] for b, _ in N] for a, _ in N]); mesh = ax.pcolormesh(np.arange(len(N) + 1) - .5, np.arange(len(N) + 1) - .5, np.ma.masked_invalid(Z), cmap=cm, vmin=0, vmax=100, edgecolors='#ffffff', linewidth=1.2); ax.set_xlim(-.5, len(N) - .5); ax.set_ylim(len(N) - .5, -.5)
for i in range(k):
    for j in range(k):
        if i != j: ax.text(j, i, f'{Z[i, j]:.0f}', ha='center', va='center', fontsize=8, color='#ffffff' if Z[i, j] > 55 else fs.INK)
        else: ax.text(j, i, '\u2013', ha='center', va='center', fontsize=8, color=fs.SOFT)
ax.set_yticks(range(k), [t for _, t in N]); ax.set_xticks(range(k), [t for _, t in N], rotation=38, ha='left', rotation_mode='anchor'); ax.xaxis.tick_top(); ax.tick_params(length=0, pad=2)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xticks(np.arange(-.5, k), minor=True); ax.set_yticks(np.arange(-.5, k), minor=True); ax.grid(which='minor', color='#ffffff', lw=1.2); ax.tick_params(which='minor', length=0)
ax.set_xlabel('... but rejected by this rule (percent)'); ax.xaxis.set_label_position('bottom'); ax.set_ylabel('Accepted by this rule ...')
fs.save(fig, os.path.join(FIG, 'pairs'), data=[dict(accepted_by=a, rejected_by=b, percent=v[a, b]) for a, _ in N for b, _ in N if a != b], alt='Matrix of eight published rules. Each cell gives the percentage of the alloys accepted by the rule of the row that the rule of the column rejects. Most cells are above fifty percent; the rule for entropy over size rejects 84 percent of the alloys that the rule for Omega and size accepts.', status='final')
# the audit's sidecar gets the values of the drawn cells, one series for each row
import json
p = os.path.join(FIG, 'pairs.audit.json'); d = json.load(open(p, encoding='utf-8')); A = np.ma.filled(np.ma.asarray(mesh.get_array(), float).reshape(k, k), np.nan)
d['artists'] = {'series': [dict(name=N[i][0], kind='cells of one row', x=[N[j][0] for j in range(k) if j != i], y=[float(A[i, j]) for j in range(k) if j != i]) for i in range(k)]}
json.dump(d, open(p, 'w', encoding='utf-8'), indent=1, ensure_ascii=False)
