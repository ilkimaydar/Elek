"""The running case in one place. If the design step keeps the supply limit at 4000, change LIMITS, ALLOY and SLICE here (HfMoNbTiZr) and run the scripts again."""
LIMITS = dict(omega=1.1, delta=6.6, vec_lt=6.87, density=9., tm=2273., hhi=4500.)
ALLOY = dict(Mo=20, Nb=20, Ti=20, V=20, Zr=20); NAME = 'MoNbTiVZr'
SLICE = dict(fixed=dict(Mo=20, V=20), balance='Ti', right='Nb', top='Zr')
ALT = ('Triangle of alloys with 20 percent molybdenum and 20 percent vanadium; its corners are 60 percent titanium, niobium and zirconium. A band in the middle is covered by boxes that are counted whole. '
       'The zirconium corner is dropped because the atoms differ too much in size, the titanium corner because the alloy melts too low, the niobium corner because of the supply limit. '
       'Single alloys are tested only along the three borders. A star marks MoNbTiVZr inside the counted band.')
def annotate(ax, P, fs):
    def put(x, y, s, c='#f4f4f4', **k): ax.text(*P(x, y), s, fontsize=8, ha='center', va='center', zorder=9, linespacing=1.12, bbox=dict(facecolor=c, edgecolor='none', pad=0.7), **k)
    put(9.6, 40.6, 'sizes too\ndifferent'); fs.note(ax, 'melts\ntoo low', P(2.6, 12), (5.2, 26), ha='center').set_fontsize(8); put(42.5, 7.4, 'too few\nsuppliers'); put(16.9, 15.2, 'MoNbTiVZr', fs.RAMP[2], fontweight='bold')
