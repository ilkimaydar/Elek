"""One library of alloys, its limits, and exact answers.

Limits are tuples; a number is a closed limit, a string carries its sign as printed in the source:
    ("omega", ">=1.1")                      melting temperature times mixing entropy over mixing enthalpy
    ("delta", None, "<=6.6")                spread of the atomic radii in percent
    ("hmix", ">-11.6", "<3.2")              enthalpy of mixing in kJ/mol
    ("entropy", ">=1.5")                    entropy of mixing in units of R
    ("lambda", ">0.96", None), ("gamma", None, "<1.175")       entropy over squared spread; packing parameter
    ("mean", "vec", None, "<6.87")          mean over the atoms of a property: vec (valence electrons), tm (melting temperature, K), chi, mass, ...
    ("density", None, "<9")                 g/cm3 by the rule of mixtures
    ("hhi", "<=4500")                       supply index, weighted by mass
    ("std", "chi", None, "<=0.2")           standard deviation of a property over the atoms;  ("rstd", ...) the same in percent of the mean;  ("range", ...) largest minus smallest"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from typing import Sequence

from . import questions
from .mkquery import P, SYM, build, lim

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = ["-O3", "-march=native", "-std=c++17", "-fopenmp", "-ffp-contract=off", "-w"]
RULES = {k: list(v) for k, v in {**questions.RULES, **questions.SINGLE, **questions.CONTROLS}.items()}      # published rules, single limits, limits on means alone
DESIGN = {k: list(v) for k, v in questions.DESIGN.items()}                                                  # questions of a designer, several limits each
METHODS = {"search": "ours", "scan": "kscan", "prefix search": "kprefix", "corner test": "sets", "paired trees": "kdjoin", "metric tree": "moore", "listing": "oracle"}
"""search: our method. The others are its rivals: scan (every composition, with the vector kernel of the search), prefix search (a depth-first listing that gives up
partial alloys by bounds), corner test (the prefix search with one of our bounds, no boxes), paired trees (two halves of the alloy in two trees), metric tree (bounds from published ideas on such trees), listing (the plain loop, for small libraries)."""


FORMS = {"omega": 1, "entropy": 1, "hhi": 1, "delta": 2, "hmix": 2, "lambda": 2, "gamma": 2, "density": 2, "mean": 3, "std": 3, "rstd": 3, "range": 3}      # how many entries follow the name of a limit


def _checked(q) -> tuple:
    """a limit in the form of the help text above; a slip comes back in words and never as an empty answer"""
    if not isinstance(q, (tuple, list)) or not q or q[0] not in FORMS:
        raise ValueError(f"unknown limit {q!r}; a limit is a tuple that begins with one of: {', '.join(FORMS)} (help(elek.screen) shows each)")
    q, n = tuple(q), FORMS[q[0]]
    if n == 3 and (len(q) < 2 or q[1] not in P):
        raise ValueError(f"{q!r}: name a property after {q[0]!r}, one of: {', '.join(P)}")
    q = q + (None,) * (n + 1 - len(q)) if n > 1 else q                   # ("density", ">5") has no upper end
    while len(q) > n + 1 and q[-1] is None:                              # ("entropy", ">=1.5", None) has one end only
        q = q[:-1]
    if len(q) != n + 1:
        raise ValueError(f"{q!r}: {q[0]!r} takes {n} entries, for example {('mean', 'vec', None, '<6.87') if n == 3 else ('density', None, '<8') if n == 2 else ('omega', '>=1.1') if q[0] != 'hhi' else ('hhi', '<=4500')}")
    ends = {1: ((None, q[1]) if q[0] == "hhi" else (q[1], None)), 2: q[1:], 3: q[2:]}[n]
    try:
        lo, hi = lim(ends[0], "lo"), lim(ends[1], "hi")
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"{q!r}: a lower end is a number or a text like '>=1.1', an upper end a number or a text like '<6.6', None for no end") from None
    if lo is None and hi is None:
        raise ValueError(f"{q!r} limits nothing")
    if lo is not None and hi is not None and lo[0] > hi[0]:
        raise ValueError(f"{q!r}: the lower end lies above the upper one, no alloy can pass")
    return q


def engine() -> str:
    """path of the compiled search; built once per version of the sources and per processor"""
    src = os.path.join(HERE, "engine")
    h = hashlib.sha256(" ".join(FLAGS).encode())
    for f in sorted(os.listdir(src)):
        with open(os.path.join(src, f), "rb") as g:
            h.update(f.encode() + g.read())
    if os.path.isfile("/proc/cpuinfo"):
        with open("/proc/cpuinfo", encoding="utf-8", errors="ignore") as g:
            h.update(next((x for x in g if x.startswith("flags")), "").encode())
    folder = os.path.join(os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache"), "elek", h.hexdigest()[:16])
    exe = os.path.join(folder, "search")
    if not os.path.isfile(exe):
        cxx = os.environ.get("CXX") or shutil.which("g++")
        if not cxx:
            raise RuntimeError("elek needs a C++17 compiler with OpenMP (g++) to build its search once; none was found")
        os.makedirs(folder, exist_ok=True)
        part = f"{exe}.{os.getpid()}"
        r = subprocess.run([cxx, *FLAGS, "-o", part, os.path.join(src, "main.cpp")], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError("the search could not be built:\n" + r.stderr[-2000:])
        os.replace(part, exe)
    return exe


def metals(n: int = 40) -> list[str]:
    """the first n metals of our order of 40 (drawn once), sorted by atomic number"""
    return questions.pool(n)


@dataclass(frozen=True)
class Answer:
    count: int                 # alloys that meet every limit
    library: int               # alloys in the library
    seconds: float             # wall time of the search, without its start
    method: str
    fingerprint: str = ""      # hash of the set of answers, if it was asked for
    alloys: tuple = ()         # some answers: {metal: percent}


class Screen:
    """All alloys of `parts` metals out of `metals` (symbols, or a number: the first n of our order of 40), with amounts in steps of one `grid`-th;
    every metal takes at least `smallest` and at most `largest` steps. parts: 3 to 8.
    proved: the bounds of a box are computed in numbers of 64 bits, with margins against rounding that a proof covers, for every kind of limit and for the tables and grids of our study. Without it the margins for limits on the enthalpy,
    on Omega and on the entropy over squared mismatch are those of the timed runs, which were tested and not proved. It costs a little time; we know of no count that it changes."""

    def __init__(self, metals: Sequence[str] | int = 40, parts: int = 5, grid: int = 20, smallest: int = 1, largest: int | None = None, limits: Sequence[tuple] = (), proved: bool = False):
        if isinstance(metals, int) and not 1 <= metals <= 40:
            raise ValueError(f"metals = {metals}: a list of symbols, or a number from 1 to 40")
        pool = questions.pool(metals) if isinstance(metals, int) else list(metals)
        bad = [x for x in pool if x not in SYM]
        if bad or len(set(pool)) < len(pool):
            raise ValueError(f"no data for {', '.join(map(repr, bad))}; symbols are written like 'Ti'" if bad else "every metal once, please")
        if not 3 <= parts <= 8 or parts > len(pool):
            raise ValueError(f"parts = {parts}: an alloy has 3 to 8 metals, and not more than the library names ({len(pool)})")
        if not (isinstance(grid, int) and isinstance(smallest, int) and smallest >= 1 and grid >= parts * smallest) or largest is not None and largest * parts < grid:
            raise ValueError(f"no alloy of {parts} metals adds up to {grid} steps with {smallest} to {largest or grid} steps of each")
        self.metals = sorted(pool, key=lambda s: (P["vec"][0][SYM.index(s)], SYM.index(s)))
        self.parts, self.grid, self.smallest, self.largest, self.limits, self.proved = parts, grid, smallest, largest, list(limits), bool(proved)

    def where(self, *limits: tuple | str) -> "Screen":
        """The same library with further limits; a string names a rule of RULES or DESIGN"""
        named = RULES | DESIGN
        for q in limits:
            if isinstance(q, str) and q not in named:
                raise ValueError(f"unknown rule {q!r}; choose one of: {', '.join(named)}")
        more = [x for q in limits for x in (named[q] if isinstance(q, str) else [_checked(q)])]
        return Screen(self.metals, self.parts, self.grid, self.smallest, self.largest, self.limits + more, self.proved)

    def _run(self, method: str, threads: int | None, show: int, tables: tuple | None) -> Answer:
        if not self.limits:
            raise ValueError("give at least one limit, for example where('omega rule')")
        if method not in METHODS:
            raise ValueError(f"unknown method {method!r}; choose one of: {', '.join(METHODS)}")
        exe, threads = engine(), threads or os.cpu_count() or 1
        fd, path = tempfile.mkstemp(suffix=".txt", prefix="elek_")
        os.close(fd)
        try:
            build(path, self.metals, self.parts, self.grid, self.limits, nmin=self.smallest, nmax=self.largest, order="vec", tables=tables, strict=True)
            cmd = [exe, METHODS[method], path, str(threads)] + (["0", "1"] if method == "search" and show else [])
            r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, **({"CJ_PRINT": str(show)} if show else {}), **({"CJ_SETPTS": "1e12"} if method == "corner test" else {}), "CJ_PROVED": str(int(self.proved and method == "search"))})
            if r.returncode or not r.stdout.startswith("{"):
                raise RuntimeError((r.stderr or r.stdout)[-800:] or "the search failed")
            d = json.loads(r.stdout)
        finally:
            os.remove(path)
        some = tuple({self.metals[a[i]]: 100 * a[i + 1] / self.grid for i in range(0, len(a), 2)} for a in d.get("alloys", []))
        return Answer(int(d["count"]), int(d["library"]), float(d["wall"]), method, d["hash"] if show else "", some)

    def count(self, method: str = "search", threads: int | None = None) -> Answer:
        """How many alloys meet every limit? Exact for the tables of the elements in elek/tables, used with all their digits"""
        return self._run(method, threads, 0, None)

    def list(self, n: int = 10, threads: int | None = None) -> Answer:
        """The same with n of the answers, always the same ones, and a fingerprint of the whole set. More threads are faster, but which answers are listed then changes from run to run"""
        return self._run("search", threads or 1, max(1, n), None)

    def certain(self, radii: float = 1.0, enthalpies: float = 2.0, threads: int | None = None) -> Answer:
        """Alloys that meet every limit for each table whose radii are off by at most `radii` pm (root mean square over the atoms) and whose pair enthalpies are off by
        at most `enthalpies` kJ/mol"""
        return self._run("search", threads, 0, ("all", radii, enthalpies))

    def possible(self, radii: float = 1.0, enthalpies: float = 2.0, threads: int | None = None) -> Answer:
        """Alloys that meet every limit for at least one such table"""
        return self._run("search", threads, 0, ("some", radii, enthalpies))
