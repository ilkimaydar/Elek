"""python -m pytest tests: counts and lists against a plain loop in Python over every alloy, for small libraries and limits that hypothesis draws."""
import itertools
import math

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from elek import METHODS, RULES, Screen, metals
from elek.mkquery import P, SYM, miedemaH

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


@pytest.mark.parametrize("rule", ["omega rule", "enthalpy window"])
def test_answers_for_inexact_tables_enclose_the_count(rule):
    s = Screen(10, parts=4, grid=12).where(rule)
    assert s.certain().count <= s.count().count <= s.possible().count


def test_a_library_without_a_limit_is_refused():
    assert len(RULES) >= 10
    with pytest.raises(ValueError):
        Screen(5, parts=3, grid=10).count()
