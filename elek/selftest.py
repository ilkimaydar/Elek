"""python -m elek.selftest: builds the search (once, about half a minute), then compares it with a plain loop in Python and with its rivals."""
import itertools
import math
import sys

import numpy as np

from . import METHODS, RULES, Screen, __version__, engine
from .mkquery import P, SYM, miedemaH


def loop(metals, parts, grid):
    """the omega rule by the formulas of the literature, alloy by alloy: Omega >= 1.1 and spread of the radii <= 6.6 percent"""
    H, r, tm, n = miedemaH(), P["r"][0], P["tm"][0], 0
    for some in itertools.combinations([SYM.index(s) for s in metals], parts):
        for cut in itertools.combinations(range(1, grid), parts - 1):
            c = np.diff([0, *cut, grid]) / grid
            i = list(some)
            hmix = sum(4 * H[i[a], i[b]] * c[a] * c[b] for a in range(parts) for b in range(a))
            smix = -8.314462618e-3 * sum(x * math.log(x) for x in c)
            mean = float(c @ r[i])
            spread = 100 * math.sqrt(float(c @ (1 - r[i] / mean) ** 2))
            n += spread <= 6.6 and (hmix == 0 or float(c @ tm[i]) * smix / abs(hmix) >= 1.1)
    return n


def main():
    ok = []

    def check(name, good):
        ok.append(bool(good))
        print(f"{'PASS' if good else 'FAIL'}  {name}", flush=True)
    check(f"search built: {engine()[-24:]}", True)
    few = ["Ti", "Cr", "Fe", "Co", "Ni", "Nb", "Mo"]
    s = Screen(few, parts=3, grid=12).where("omega rule")
    a, b = s.count().count, loop(few, 3, 12)
    check(f"plain loop in Python: {b} alloys, search: {a}", a == b > 0)
    s = Screen(12, parts=5, grid=20).where("omega rule", ("mean", "vec", None, "<6.87"))
    c = {m: s.count(m).count for m in METHODS}
    check(f"all methods agree on {s.count().library:,} alloys: {c}", len(set(c.values())) == 1 and c["search"] > 0)
    lo, mid, hi = s.certain().count, s.count().count, s.possible().count
    check(f"certain {lo} <= pass {mid} <= possible {hi}", lo <= mid <= hi and lo < hi)
    r = s.list(5)
    check("listed alloys add up to 100 percent", len(r.alloys) == 5 and all(abs(sum(x.values()) - 100) < 1e-9 for x in r.alloys))
    check("the same alloys are listed again", r.alloys == s.list(5).alloys)
    said, w = 0, lambda *q: s.where(q)      # noqa: E731
    for bad in (lambda: s.where("omega rules"), lambda: s.count("prefix"), lambda: Screen(["Ti", "Xx", "Fe"], parts=3), lambda: Screen(12, parts=9), lambda: Screen(12, grid=0), lambda: w("density", "light"), lambda: w("hardness", ">=300"),
                lambda: w("density", ">9", "<5"), lambda: w("mean", "weight", None, "<6"), lambda: w("delta", None, None), lambda: Screen(12, grid=20, largest=3)):
        try:
            bad()
        except ValueError as e:
            said += len(str(e)) > 20
    check(f"a wrong rule, method, metal, size or limit is refused in words, {said} of 11", said == 11)
    check("published rules are at hand: " + ", ".join(list(RULES)[:5]), len(RULES) >= 10)
    print(f"elek {__version__}: {sum(ok)} of {len(ok)} checks passed")
    return 0 if all(ok) else 1


if __name__ == "__main__":
    sys.exit(main())
