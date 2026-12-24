"""Draws the figures law, ratio, uncertain, growth and limits from the final runs (study/results/final_*)."""
import csv, json, math, os, shutil, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FINAL, FIG, ONLY = os.path.join(HERE, '..', 'study', 'results'), os.environ.get('FIGURE_FOLDER', HERE), ''
sys.path[:0] = [HERE]; sys.dont_write_bytecode = True; os.environ.setdefault('MAT_TABLES', os.path.join(HERE, '..', 'elek', 'tables'))
rd = lambda n: list(csv.DictReader(open(os.path.join(FINAL, n), encoding='utf-8'))) if os.path.exists(os.path.join(FINAL, n)) else []
N = json.load(open(os.path.join(FINAL, 'final_numbers.json'))); BEST = {(r['library'], r['question']): r for r in rd('final_best.csv')}; TIMES = rd('final_times.csv'); f = float; EXTRA = 'Omega, bcc, density 9'
SEL = ['running question', 'light fcc', 'light bcc', 'narrow refractory', 'all four rules', 'hottest 100', 'lightest 100']; TOP = ('hottest 100', 'lightest 100')
BROAD = ['omega rule', 'Omega and fcc', 'Omega and bcc', 'enthalpy window', 'Lambda rule', 'packing rule', 'mismatch only', 'enthalpy only', 'glass region']; CTRL = ['fcc rule', 'bcc rule', 'high entropy', 'density <= 6.5']
LAB = {r['question']: r['name'] for r in BEST.values()}; LAB['solid solution, bcc'] = 'Omega, size, bcc'
LIB = {'P10': '10/5/5', 'P15': '15/5/5', 'P23': '23/5/5', 'P33': '33/5/5', 'P40': '40/5/5', 'G20': '14/5/5', 'G50': '14/5/2', 'G100': '14/5/1', 'F4': '40/4/1', 'M100': '23/5/1', 'B100': '40/5/1'}


def write(n, rows):
    k = list(dict.fromkeys(x for r in rows for x in r))
    with open(os.path.join(RES, n), 'w', newline='', encoding='utf-8') as h: w = csv.DictWriter(h, k); w.writeheader(); w.writerows(rows)
    print(n, len(rows))


def words(c):
    """One limit of job10/questions.py in words."""
    U = {'delta': ('size mismatch', ' %'), 'omega': ('Ω', ''), 'hmix': ('enthalpy', ' kJ/mol'), 'density': ('density', ' g/cm³'), 'hhi': ('supply index', ''), 'lambda': ('entropy over squared mismatch', ''), 'gamma': ('packing parameter', ''), 'entropy': ('entropy', ' R')}
    P = {'vec': ('electron count', ''), 'tm': ('melting temperature', ' K'), 'chi': ('electronegativity', '')}; S = {'>=': 'at least', '<=': 'at most', '<': 'below', '>': 'above'}
    k = c[0]
    if k in ('mean', 'std', 'rstd'): (n, u), lim = P[c[1]], c[2:]
    else: (n, u), lim = U[k], c[1:]
    if k == 'std': n = 'spread of the ' + n
    if k == 'rstd': n, u = 'relative spread of the ' + n, ' %'
    if len([x for x in lim if x is not None]) == 2 and all(isinstance(x, str) for x in lim):
        p = [(x[:2] if x[1] == '=' else x[0], f(x.lstrip('<>='))) for x in lim]; g = lambda v: f'{v:g}'.replace('-', '−')
        if [q[0] for q in p] in (['>=', '<='], ['>', '<']): return f"{n} {'from' if p[0][0] == '>=' else 'between'} {g(p[0][1])} {'to' if p[0][0] == '>=' else 'and'} {g(p[1][1])}{u}"
    out = []
    for x in lim:
        if x is None: continue
        if isinstance(x, (int, float)): x = '>=%.10g' % x
        s = next(t for t in ('>=', '<=', '<', '>') if x.startswith(t)); v = f(x[len(s):]); z = next((q for q in (7, 11) if k == 'entropy' and abs(v - q / 8.314462618) < 1e-6), None)
        out.append(f'{S[s]} ' + (f'{z} J/(mol K)' if z else (f'{v:,.0f}' if v >= 1000 else f'{v:g}').replace('-', '−') + u))
    return n + ' ' + ' and '.join(out)


if ONLY != 'tables':
    import numpy as np, figstyle as fs, diagram as dg
    from matplotlib.patches import Rectangle
    own, soft = fs.SLOTS[0]['color'], fs.SOFT; save = lambda fig, n, data, alt: fs.save(fig, os.path.join(FIG, n), data=data, alt=alt, status='final')
    # Fig. law: drawn queries on 127 billion alloys, second mark the selective queries on the main library
    LO_ = 1e-7; R0 = [r for r in rd('final_drawn.csv') if f(r['answers']) > 0 and r['prefix_finished'] == '1']; R = [r for r in R0 if f(r['share']) >= LO_]; assert len(R0) - len(R) == 1; L = N.get('law'); S = [BEST['B100', q] for q in SEL if ('B100', q) in BEST and q not in TOP and BEST['B100', q]['ratio'] and f(BEST['B100', q]['share']) > 0]
    fig, ax = fs.new('column', 1.75); ax.set_xscale('log'); ax.set_yscale('log')
    if L and len(R) >= 16:
        X = sorted((f(k), v) for k, v in L['fitted'].items()); lo = 1e-6; a = np.log10([z[0] for z in X]); x = np.linspace(math.log10(lo), math.log10(.6), 60); g = lambda i: 10 ** np.interp(x, a, np.log10([z[1][i] for z in X])) if len(a) > 1 else None
        k = (np.log10(X[-1][1][0]) - np.log10(X[0][1][0])) / (a[-1] - a[0]); c = np.log10(X[-1][1][0]) - k * a[-1]; ext = lambda i: 10 ** np.where(x <= a[-1], np.interp(x, a, np.log10([z[1][i] for z in X])), np.log10(X[-1][1][i]) + (x - a[-1]) * ((np.log10(X[-1][1][i]) - np.log10(X[-2][1][i])) / (a[-1] - a[-2])))
        ax.fill_between(10 ** x, ext(1), ext(2), color=fs.TINT[0], lw=0, zorder=1); ax.plot(10 ** x, 10 ** (c + k * x), color=soft, lw=1.1, ls=(0, (4, 2.6)), zorder=2)
    ax.plot([f(r['share']) for r in R], [f(r['ratio']) for r in R], ls='none', marker='o', ms=4.4, mfc='#ffffff', mec=own, mew=1.0, zorder=3, label='drawn queries, 127 billion alloys'); ax.plot([f(r['share']) for r in S], [f(r['ratio']) for r in S], ls='none', marker='D', ms=4.8, mfc=own, mec=own, zorder=4, label='designer queries, 2.5 trillion alloys')
    for l_ in ax.get_lines():  # names for the audit's sidecar: nothing visible
        if l_.get_label() in ('drawn queries, 127 billion alloys', 'designer queries, 2.5 trillion alloys'): fs._reg(ax)['lines'].append((l_.get_label(), l_))
    al = [f(r['share']) for r in R + S]; y = [f(r['ratio']) for r in R + S]; ax.set_xlim(max(al) * 1.9, LO_); ax.set_ylim(min(.8, min(y) / 1.4), max(y) * 5.5); t = [-1, -3, -5, -7]; ax.set_xticks([10. ** k for k in t], [f'{10. ** (k + 2):g}' if k > -7 else f'$10^{{{k + 2}}}$' for k in t]); w = [k for k in (1, 2, 5, 10, 20, 50, 100, 200) if ax.get_ylim()[0] <= k <= ax.get_ylim()[1]]; ax.set_yticks(w, [str(k) for k in w]); ax.minorticks_off(); fs.grid(ax)
    ax.set_xlabel('Alloys that pass (percent of the library)'); ax.set_ylabel('Speedup\n(higher is better)'); ax.legend(loc='upper left', ncols=1, handletextpad=0.2, fontsize=8, frameon=True, facecolor='#ffffff', edgecolor='none', framealpha=1.0, borderpad=0.2)
    save(fig, 'law', [dict(query=r['question'], library='23 metals', library_billion=127, library_trillion='', share=f(r['share']), ratio=f(r['ratio'])) for r in R0] + [dict(query=r['question'], library='main library', library_billion='', library_trillion=2.5, share=f(r['share']), ratio=f(r['ratio'])) for r in S], 'Scatter plot on logarithmic axes. The share of the alloys that pass falls from left to right, and the time of the best baseline divided by ours rises along a straight line with its band. Filled marks show the designer queries on the main library.')
    # Fig. ratio
    fig, axs = fs.new('column', 1.72, 1, 2, sharey=True, gridspec_kw=dict(width_ratios=[1, 1.05])); out = []; LOOK = {'selective': dict(color=own, ls='-', marker='o'), 'broad': dict(color='#6f6f6f', ls=(0, (4, 1.6)), marker='s')}; QQ = {'selective': SEL, 'broad': BROAD}; hi = 1
    for ax, l, t, libs, xl in ((axs[0], 'a', 'Finer steps', ('G20', 'G50', 'G100'), 'Step of the grid (percent)'), (axs[1], 'b', 'More metals', ('P10', 'P15', 'P23', 'P33', 'P40'), 'Metals in the pool')):
        libs = [b for b in libs if any(k[0] == b for k in BEST)]; size = [f(next(r['alloys'] for k, r in BEST.items() if k[0] == b)) for b in libs]; ax.axhline(1, color=fs.INK, lw=0.9, zorder=2)
        for kd, s in LOOK.items():
            V = np.array([[f(BEST[b, q]['ratio']) if (b, q) in BEST and BEST[b, q]['ratio'] else np.nan for b in libs] for q in QQ[kd]]); T_ = [LAB[q] for q, z_ in zip(QQ[kd], ~np.isnan(V).all(1)) if z_]; V = V[~np.isnan(V).all(1)]; hi = max(hi, np.nanmax(V)); m = np.exp(np.nanmean(np.log(V), axis=0))
            for t_, v_ in zip(T_, V): fs._reg(ax)['lines'].append((f'_{l}: {t_}', ax.plot(size, v_, color=s['color'], lw=0.6, alpha=0.45, zorder=3)[0]))
            fs._reg(ax)['lines'].append((('' if l == 'a' else '_b: ') + f'mean of the {kd} queries', ax.plot(size, m, lw=2.0 if kd == 'selective' else 1.6, ms=4.6, mec='white', mew=0.6, zorder=5, **s)[0])); out += [dict(panel=l, library=b, kind=kd, questions=len(V), geometric_mean=round(float(z), 3), lowest=round(float(np.nanmin(V[:, i])), 3), highest=round(float(np.nanmax(V[:, i])), 3)) for i, (b, z) in enumerate(zip(libs, m))]
        ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xticks(size, [str(BEST[next(k for k in BEST if k[0] == b)]['elements']) if l == 'b' else f"{100 // int(BEST[next(k for k in BEST if k[0] == b)]['steps'])}" for b in libs]); ax.minorticks_off(); ax.set_xlim(size[0] / 1.8, size[-1] * 1.8); fs.grid(ax); fs.panel(ax, l, t); ax.set_xlabel(xl)
    T = [0.25, 0.5, 1, 2, 5, 10, 20, 50, 100]; axs[0].set_yticks(T, ['1/4', '1/2', '1', '2', '5', '10', '20', '50', '100']); axs[0].set_ylim(0.3, max(12, hi * 1.7)); axs[0].set_ylabel('Speedup'); Z = dict(fontsize=8, linespacing=1.05, zorder=8, bbox=dict(facecolor='#ffffff', edgecolor='none', pad=0.8))
    axs[0].text(0.05, 0.93, f'{len(SEL)} selective\nqueries', color=own, ha='left', va='top', transform=axs[0].transAxes, **Z); axs[0].text(0.95, 0.05, f'{len(BROAD)} broad\nqueries', color=soft, ha='right', va='bottom', transform=axs[0].transAxes, **Z); axs[1].text(0.95, 0.93, 'above the black line\nour search is faster', color=fs.INK, ha='right', va='top', transform=axs[1].transAxes, **Z)
    save(fig, 'ratio', out, 'Two panels with the time of the best baseline divided by ours on a logarithmic axis, one thin line for each query and two thick lines for the means of selective and broad queries. The first panel shows finer steps of the grid with 14 metals, the second one more metals at steps of five percent.')
    # Fig. uncertain
    R = rd('final_two_tables.csv')
    if R:
        P, G = [r for r in R if r['in_use'].startswith('Miracle')], [r for r in R if not r['in_use'].startswith('Miracle')]; col = lambda Q, k: [100 * f(r[k]) for r in Q]; x, z = [f(r['eps_pm']) for r in P], [f(r['eps_pm']) for r in G]; fig, (a, b) = fs.new('column', 1.68, 1, 2, sharex=True); T = dict(fontsize=8, linespacing=1.08); H = dict(bbox=dict(facecolor='#ffffff', edgecolor='none', pad=0.6))
        c, p, s, k = col(P, 'certain_share'), col(P, 'possible_over_accepted'), col(P, 'certain_still_pass'), col(G, 'possible_holds_of_the_new'); a.fill_between(x, c, p, color=fs.TINT[0], lw=0, zorder=1); a.axhline(100, color=fs.AXIS, lw=0.7, zorder=2); one = dict(color=own, lw=1.8, marker='o', ms=4.2, mec='#ffffff', mew=0.6, zorder=4); two = dict(color=soft, lw=1.3, ls=(0, (5, 1.6)), marker='s', ms=3.9, mec='#ffffff', mew=0.6, zorder=5)
        l1, l2 = a.plot(x, c, **one)[0], a.plot(x, p, **two)[0]; fs._reg(a)['lines'] += [('certain', l1), ('possible', l2)]; a.set_ylim(0, 215); a.set_yticks([0, 50, 100, 150, 200]); a.set_ylabel('Percent of nominal'); a.text(1.55, 188, 'possible', color=soft, ha='center', **T); a.text(0.10, 32, 'certain', color=own, ha='left', va='center', fontweight='bold', **T)
        l3, l4 = b.plot(x, s, **one)[0], b.plot(z, k, **two)[0]; fs._reg(b)['lines'] += [('_b: certain alloys that still pass', l3), ('_b: new answers among the possible alloys', l4)]; b.set_ylim(80, 100.9); b.set_yticks([80, 85, 90, 95, 100]); b.set_ylabel('Percent correct'); b.text(1.75, 92.2, 'certain alloys\nthat still pass', color=own, ha='left', va='top', fontweight='bold', **T, **H); b.text(1.75, 86.6, 'new answers\namong the\npossible alloys', color=soft, ha='left', va='top', **T, **H)
        for ax, l, t in ((a, 'a', 'Within an error'), (b, 'b', 'After a change of table')): ax.set_xlim(-0.2, 6.2); ax.set_xticks(range(7)); fs.grid(ax); fs.panel(ax, l, t); ax.set_xlabel('Error of the radii (pm)')
        save(fig, 'uncertain', [dict(table_in_use=r['in_use'], error_radii_pm=r['eps_pm'], every_table=r['certain_share'], some_table=r['possible_over_accepted'], still_pass=r['certain_still_pass'], new_answers_known=r['possible_holds_of_the_new']) for r in R], 'Two panels over the error of the radii from zero to six picometres. Left, the alloys that pass the rule on Omega and size for every table within the error fall from all of the nominal count to almost none, and those that pass for at least one table grow to about twice the count. Right, after one published table of radii replaces another, the share of the certain alloys that still pass and the share of the new answers that the possible alloys contain both rise towards one hundred percent.')
    # Fig. growth and Fig. limits (supplement)
    def series(q, libs, m): return [(int(f(r['alloys'])), f(r['wall_s']), f(r['wall_min_s']), f(r['wall_max_s']), int(r['elements']), int(r['steps'])) for l in libs for r in TIMES if r['library'] == l and r['question'] == q and r['method'] == m and r['finished'] == '1']
    fs.register('prefix search', 'scan', 'range join'); fig, ax = fs.new('page', 2.15, 1, 4, sharey=True); drawn = []; PL, GL = ('P10', 'P15', 'P23', 'P33', 'P40'), ('G20', 'G50', 'G100'); low = []
    for k, (q, t, libs, x) in enumerate((('running question', 'Six limits', PL, 'more metals'), ('running question', 'Six limits', GL, 'finer steps'), ('omega rule', '$\\Omega$ and mismatch alone', PL, 'more metals'), ('omega rule', '$\\Omega$ and mismatch alone', GL, 'finer steps'))):
        a = ax[k]; a.set_xscale('log'); a.set_yscale('log')
        for m in ('range join', 'scan', 'prefix search', 'ours'):
            s = series(q, libs, m)
            if len(s) < 2: continue
            fs.line(a, [v[0] for v in s], [v[1] for v in s], [v[2] for v in s], [v[3] for v in s], name=m, bars=True); low += [v[2] for v in s]; drawn += [dict(panel='abcd'[k], question=q, growth=x, method=m, alloys=v[0], seconds=v[1], fastest=v[2], slowest=v[3], metals=v[4], steps=v[5]) for v in s]
        s = series(q, libs, 'ours'); fs.grid(a); fs.panel(a, 'abcd'[k], t); a.minorticks_off(); a.set_xticks([v[0] for v in s], [f'{v[4]}' if x == 'more metals' else f'{100 // v[5]} %' for v in s]); a.set_xlabel('Metals in the pool (5 % steps)' if x == 'more metals' else 'Step of the grid (14 metals)'); a.set_xlim(s[0][0] / 1.7, s[-1][0] * 1.7)
    ax[0].set_ylabel('Seconds per query\n(lower is better)'); ax[0].set_ylim(min(low) / 1.6, 20); h, l = ax[0].get_legend_handles_labels(); o = [l.index(n) for n in ('ours', 'prefix search', 'scan', 'range join') if n in l]; fig.legend([h[i] for i in o], [l[i] for i in o], loc='outside upper left', ncols=4, columnspacing=1.6, handletextpad=0.5)
    save(fig, 'growth', drawn, 'Four panels with seconds per query on logarithmic axes for our search, the prefix search and the scan: more metals at steps of five percent and finer steps with 14 metals, for the query of the designer and for the rule on Omega and size alone.')
    QL = [('omega rule', '$\\Omega$, size\nmismatch'), ('Omega and bcc', '+ electron\ncount'), (EXTRA, '+ density'), ('running question', '+ melting,\nsupply')]; QL = [(q, t) for q, t in QL if ('G100', q) in BEST]; fig, ax = fs.new('column', 1.95); drawn = []; low = []
    for m in ('scan', 'prefix search', 'ours'):
        s = [(i,) + v for i, (q, _) in enumerate(QL) for v in series(q, ('G100',), m)]
        fs.line(ax, [v[0] for v in s], [v[2] for v in s], [v[3] for v in s], [v[4] for v in s], name=m, bars=True); low += [v[3] for v in s]; drawn += [dict(added=QL[v[0]][1].replace('\n', ' '), method=m, seconds=v[2], fastest=v[3], slowest=v[4]) for v in s]
    ax.set_yscale('log'); fs.grid(ax); ax.minorticks_off(); ax.set_xticks(range(len(QL)), [t for _, t in QL]); ax.set_xlim(-0.35, len(QL) + 0.45); ax.set_ylabel('Seconds per query\n(lower is better)'); ax.set_ylim(min(low) / 1.6, 14); fs.label_ends(ax)
    save(fig, 'limits', drawn, 'Seconds per query on a logarithmic axis for two, three, four and six limits on 7.5 billion alloys, for our search, the prefix search and the scan. All times fall as limits are added, ours most.')
    print('figures drawn')
