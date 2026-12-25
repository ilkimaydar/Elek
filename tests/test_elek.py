"""python -m pytest tests: counts and lists against a plain loop in Python over every alloy, for small libraries and limits that hypothesis draws."""
import itertools
import math
import subprocess
from fractions import Fraction

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from elek import METHODS, RULES, Screen, metals
from elek.mkquery import P, SYM, masses, miedemaH

H, GAS = miedemaH(), 8.314462618e-3


def quantities(metals_, amounts):
    """the quantities by the formulas of the literature, in double precision"""
    i, c = [SYM.index(s) for s in metals_], np.array(amounts, float)
    r, tm = P["r"][0][i], P["tm"][0][i]
    hmix = sum(4 * H[a, b] * x * y for (a, x), (b, y) in itertools.combinations(list(zip(i, c)), 2))
    entropy = -sum(x * math.log(x) for x in c)
    return {"hmix": hmix, "entropy": entropy, "delta": 100 * math.sqrt(float(c @ (1 - r / float(c @ r)) ** 2)), "omega": float(c @ tm) * GAS * entropy / abs(hmix) if hmix else math.inf,
            **{f"mean {k}": float(c @ P[k][0][i]) for k in ("vec", "tm", "chi")}}


def brute_force(pool, parts, grid, limits):
    """every alloy of the library that meets every limit: {metal: percent}, in a set"""
    found = set()
    for some in itertools.combinations(pool, parts):
        for cut in itertools.combinations(range(1, grid), parts - 1):
            steps = np.diff([0, *cut, grid])
            q = quantities(some, steps / grid)
            if all((low is None or q[name] >= low) and (high is None or q[name] <= high) for name, low, high in limits):
                found.add(frozenset(zip(some, (100 * steps / grid).round(9))))
    return found


SPAN = {"hmix": (-40, 10), "entropy": (0, 1.4), "delta": (0, 16), "omega": (0, 12), "mean vec": (3, 11), "mean tm": (900, 3300), "mean chi": (1.2, 2.4)}


@st.composite
def questions(draw):
    """a few metals, small steps, one to three limits. Every limit ends in the digit 7, which no alloy with these steps can hit exactly, so that rounding does not decide in the plain loop"""
    pool = draw(st.lists(st.sampled_from(metals(40)), min_size=4, max_size=6, unique=True))
    parts, grid = draw(st.integers(3, 4)), draw(st.integers(5, 10))
    limits = []
    for name in draw(st.lists(st.sampled_from(sorted(SPAN)), min_size=1, max_size=3, unique=True)):
        a, b = SPAN[name]
        digits = {"delta": 2, "mean chi": 4, "mean tm": 4}.get(name, 3)   # a mean of values with two digits has three in steps of ten percent; the package refuses a spread with more digits than it can compare without rounding
        low, high = sorted(round(math.floor((a + (b - a) * k / 60) * 10 ** (digits - 1)) / 10 ** (digits - 1) + 7 / 10**digits, digits) for k in draw(st.tuples(st.integers(0, 59), st.integers(0, 59))))
        side = "low" if name in ("omega", "entropy") else draw(st.sampled_from(("low", "high", "both")))      # these two rules exist as lower limits only
        limits.append((name, None if side == "high" else low, None if side == "low" else high))
    return pool, parts, grid, limits


def screen(pool, parts, grid, limits):
    return Screen(pool, parts=parts, grid=grid).where(*[(*name.split(), low, high) for name, low, high in limits])


@settings(max_examples=60, deadline=None)
@given(questions())
def test_count_and_list_equal_brute_force(case):
    expected = brute_force(*case)
    answer = screen(*case).list(10_000)
    assert answer.count == len(expected)
    assert {frozenset((m, round(x, 9)) for m, x in a.items()) for a in answer.alloys} == expected


@settings(max_examples=25, deadline=None)
@given(questions())
def test_every_method_gives_the_count_of_brute_force(case):
    expected = len(brute_force(*case))
    assert {m: screen(*case).count(m).count for m in METHODS} == dict.fromkeys(METHODS, expected)


@settings(max_examples=25, deadline=None)
@given(questions())
def test_the_proved_margins_give_the_count_of_brute_force(case):
    s = screen(*case)
    assert Screen(s.metals, s.parts, s.grid, limits=s.limits, proved=True).count().count == len(brute_force(*case))


def test_the_proved_margins_decide_boxes_and_change_no_answer(monkeypatch):
    """five of 8 metals in steps of 2.5 percent: large enough for boxes. The switch has to reach the search, also through where()"""
    seen, real = [], subprocess.run
    monkeypatch.setattr(subprocess, "run", lambda *a, **k: (seen.append(k.get("env", {}).get("CJ_PROVED")), real(*a, **k))[1])
    timed, proved = (Screen(8, parts=5, grid=40, proved=p) for p in (False, True))
    for rule, count in (("omega rule", 1263586), ("enthalpy window", 1032371), ("Lambda rule", 61911), ("Omega and bcc", 290745)):
        assert timed.where(rule).count().count == proved.where(rule).count().count == count
    for rule in ("omega rule", "enthalpy window"):                       # the same margins for tables that are not exact
        assert timed.where(rule).certain().count == proved.where(rule).certain().count and timed.where(rule).possible().count == proved.where(rule).possible().count
    assert seen == ["0", "1"] * 8


@pytest.mark.parametrize("rule", ["omega rule", "enthalpy window"])
def test_answers_for_inexact_tables_enclose_the_count(rule):
    s = Screen(10, parts=4, grid=12).where(rule)
    assert s.certain().count <= s.count().count <= s.possible().count


def test_a_library_without_a_limit_is_refused():
    assert len(RULES) >= 10
    with pytest.raises(ValueError):
        Screen(5, parts=3, grid=10).count()


@settings(max_examples=60, deadline=None)
@given(st.lists(st.sampled_from(metals(40)), min_size=3, max_size=6, unique=True), st.sampled_from([4, 5, 8, 10]), st.data())
def test_limits_that_alloys_hit_exactly_equal_brute_force(pool, grid, data):
    """the valence electrons of the metals are whole numbers, so the mean of an alloy can be equal to a limit: the sign decides, and a number without a sign is a closed limit"""
    level = data.draw(st.integers(3 * grid, 11 * grid))
    whole = [sum(int(P["vec"][0][SYM.index(m)]) * n for m, n in zip(some, np.diff([0, *cut, grid]))) for some in itertools.combinations(pool, 3) for cut in itertools.combinations(range(1, grid), 2)]
    at, library = level / grid, Screen(pool, parts=3, grid=grid)
    for low, high, want in ((f">{at}", None, [w > level for w in whole]), (f">={at}", None, [w >= level for w in whole]), (at, None, [w >= level for w in whole]),
                            (None, f"<{at}", [w < level for w in whole]), (None, f"<={at}", [w <= level for w in whole]), (at, at, [w == level for w in whole])):
        assert library.where(("mean", "vec", low, high)).count().count == sum(want), (low, high)


@settings(max_examples=40, deadline=None)
@given(st.lists(st.sampled_from(metals(40)), min_size=3, max_size=6, unique=True), st.integers(6, 14), st.data(), st.integers(3, 12))
def test_a_density_limit_with_many_digits_equals_brute_force(pool, grid, data, digits):
    """whole numbers of any size: the search works with rounded coefficients first and decides what they leave open with the exact ones"""
    i = [SYM.index(m) for m in pool]
    mass, volume = dict(zip(pool, map(int, masses(i)))), dict(zip(pool, (int(round(v)) for v in P["vol"][0][i] * 1e8)))
    all_ = sorted(Fraction(sum(mass[m] * int(n) for m, n in zip(some, steps)), sum(volume[m] * int(n) for m, n in zip(some, steps)))
                  for some in itertools.combinations(pool, 3) for cut in itertools.combinations(range(1, grid), 2) for steps in [np.diff([0, *cut, grid])])
    limit = f"{float(data.draw(st.sampled_from(all_))):.{digits}f}"
    library = Screen(pool, parts=3, grid=grid)
    assert library.where(("density", None, "<=" + limit)).count().count == sum(d <= Fraction(limit) for d in all_)
    assert library.where(("density", ">" + limit, None)).count().count == sum(d > Fraction(limit) for d in all_)


COUNTS = {"omega rule": 482496, "enthalpy window": 365077, "Lambda rule": 118934, "packing rule": 550392, "glass region": 3839923, "Omega and bcc": 280296, "Omega and fcc": 132100, "mismatch only": 1224584,
          "enthalpy only": 1505061, "fcc rule": 1373610, "bcc rule": 5126507, "high entropy": 1213212, "density <= 6.5": 2834739}


def test_the_published_rules_give_the_stored_counts():
    """five of 14 metals in steps of 5 percent. A changed limit, a changed value of an element or a changed formula shows here"""
    library = Screen(14, parts=5, grid=20)
    assert {rule: library.where(rule).count().count for rule in RULES} == COUNTS
    assert [(library.where(rule).certain(1, 2).count, library.where(rule).possible(1, 2).count) for rule in ("omega rule", "enthalpy window", "glass region")] == [(301698, 736858), (180886, 616333), (3192664, 4493308)]
    first = library.where("omega rule").list(3)
    assert (first.library, first.fingerprint, len(first.alloys)) == (7759752, "ed8df9dbca4d0561", 3)


def test_the_smallest_and_the_largest_library():
    assert Screen(3, parts=3, grid=3).where(("mean", "vec", None, 20)).count().library == 1
    eight = Screen(8, parts=8, grid=9).where(("mean", "vec", None, 20)).count()
    assert (eight.library, eight.count) == (8, 8)                          # one of the metals takes the ninth step
    for parts in (2, 9):
        with pytest.raises(ValueError):
            Screen(12, parts=parts, grid=20)



def test_limits_that_have_no_exact_answer_are_refused():
    library = Screen(6, parts=3, grid=10)
    for limit in (("mean",), ("mean", "weight", 1, 2), ("price", 1), ("density", 1, 2, 3), "best rule", ("rstd", "chi", None, 10.123456789)):
        with pytest.raises(ValueError):
            library.where(limit).count()
    for limits, how in ((["omega rule", ("hmix", -15, -5)], "possible"), (["omega rule", ("hmix", 2, None)], "possible"), (["Lambda rule"], "certain"), ([("mean", "r", 1, 2)], "certain")):
        with pytest.raises(ValueError):                                    # two limits that different tables could meet; radii in a rule that has no bound for uncertain tables
            getattr(library.where(*limits), how)()
    assert library.where("omega rule", ("hmix", -15, 5)).possible().count >= library.where("omega rule", ("hmix", -15, 5)).count().count


def test_the_self_test_passes():
    from elek import selftest
    assert selftest.main() == 0
