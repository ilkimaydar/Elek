"""Fig. path: the way of the designer's query through the main library: pairs of partial alloys, boxes, single alloys, and how many alloys each step settles (study/results/final_numbers.json)."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import diagram as dg
import figstyle as fs
from matplotlib.patches import Rectangle
z = json.load(open(os.path.join(HERE, "..", "study", "results", "final_numbers.json")))["path"]
al, wh, on = float(z["library"]), float(z["counted_in_blocks"]), float(z["candidates_evaluated"])
N = dict(alloys=al, counted_in_boxes=wh, tested_alone=on)
whole, alone = N["counted_in_boxes"] / N["alloys"], N["tested_alone"] / N["alloys"]
COUNT, DROP = fs.RAMP[2], "#ffffff"
own = fs.SLOTS[0]["color"]
c = dg.Canvas("page", 1.72)


def head(x, t, s):
    c.text(x, 1.62, t, ha="left", bold=True)
    c.text(x, 1.46, s, ha="left", size=8, soft=True)


def sq(x, y, a, kind):
    c.ax.add_patch(Rectangle((x, y), a, a, facecolor={"count": COUNT, "drop": DROP, "again": "#ffffff"}[kind], edgecolor="#777777", linewidth=0.7, zorder=2, hatch="////" if kind == "drop" else ""))


head(0.05, "(a) Pairs of partial alloys", "blocks of 16 amounts per metal")
c.box(0.07, 0.86, 0.86, 0.42, "Ti  17 to 32\nZr  17 to 32")
c.box(1.09, 0.86, 0.58, 0.42, "V takes\nthe rest", kind=0, dashed=True)
c.box(1.83, 0.86, 0.86, 0.42, "Nb  17 to 32\nMo  17 to 32")
head(3.10, "(b) Boxes of one set of five metals", "16 smaller boxes per step")
A, bx, by = 0.74, 3.12, 0.58
for i in range(2):
    for j in range(2):
        k = (i, j)
        if k in ((0, 0), (1, 1)):
            sq(bx + i * A / 2, by + j * A / 2, A / 2, "count" if k == (0, 0) else "drop")
        else:
            for u in range(2):
                for v in range(2):
                    sq(bx + i * A / 2 + u * A / 4, by + j * A / 2 + v * A / 4, A / 4, ("count", "again", "drop")[u + v])
lx = bx + A + 0.14
for k, (kind, t) in enumerate((("count", "counted whole"), ("drop", "dropped whole"), ("again", "divided again"))):
    y = by + A - 0.10 - 0.23 * k
    sq(lx, y - 0.055, 0.12, kind)
    c.text(lx + 0.18, y, t, ha="left", size=8)
head(5.52, "(c) Single alloys", "only at the borders")
g, x1, y1 = 0.115, 5.62, 0.62
for i in range(8):
    for j in range(6):
        if abs(j + 0.45 * i - 4.4) < 1.0:                      # only alloys that are tested are drawn
            inside = j + 0.45 * i < 4.4
            c.ax.plot([x1 + g * i], [y1 + g * j], marker="o" if inside else "x", ms=3.0, color=own if inside else "#6f6f6f", mew=0.9, zorder=4)
c.text(x1 + g * 8 + 0.06, 1.12, "passes", ha="left", size=8)
c.ax.plot([x1 + g * 8], [1.12], marker="o", ms=3.0, color=own)
c.text(x1 + g * 8 + 0.06, 0.95, "fails", ha="left", size=8)
c.ax.plot([x1 + g * 8], [0.95], marker="x", ms=3.0, color="#6f6f6f", mew=0.9)
c.arrow((2.72, 1.07), (3.08, 1.07))
c.route([(bx + A * 0.875, by), (bx + A * 0.875, 0.44), (5.40, 0.44), (5.40, 0.86), (5.56, 0.86)])
c.text(4.72, 0.52, "at the last level", size=8, soft=True)
c.ax.plot([0.05, 7.11], [0.315, 0.315], color=fs.AXIS, lw=0.6)
for x, big, small in ((0.05, f"{100 * (1 - whole - alone):.2f} % dropped", f"in (a) and (b), of {N['alloys'] / 1e12:.2f} trillion alloys"), (3.10, f"{100 * whole:.2f} % counted whole", f"{N['counted_in_boxes'] / 1e9:.1f} billion"), (5.52, f"{100 * alone:.2f} % tested alone", f"{N['tested_alone'] / 1e9:.1f} billion")):
    c.text(x, 0.20, big, ha="left", bold=True)
    c.text(x, 0.065, small, ha="left", size=8, soft=True)
c.save(os.path.join(os.environ.get('FIGURE_FOLDER', HERE), 'path'), data=dict(query="designer's query, final limits", amounts_per_block=16, block_from=17, block_to=32, smaller_boxes_per_step=16, alloys=al, counted_whole=wh, tested_alone=on, dropped_percent=round(100 * (1 - (wh + on) / al), 2), counted_whole_percent=round(100 * wh / al, 2), tested_alone_percent=round(100 * on / al, 2), library_trillion=round(al / 1e12, 2), counted_whole_billion=round(wh / 1e9, 1), tested_alone_billion=round(on / 1e9, 1)), alt='Three drawings from left to right: two pairs of metals with blocks of amounts and a balance metal, a square divided into boxes that are counted, dropped or divided again, and single alloys at a border. A line below gives the shares of the 2.48 trillion alloys that are dropped without being looked at, counted in whole boxes and tested alone.', status='final')
