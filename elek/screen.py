"""One library of alloys, its limits, and exact answers.

Limits are tuples as in the manuscript; a number is a closed limit, a string carries its sign as printed in the source:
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
from .mkquery import P, SYM, build

HERE = os.path.dirname(os.path.abspath(__file__))
FLAGS = ["-O3", "-march=native", "-std=c++17", "-fopenmp", "-ffp-contract=off", "-w"]
RULES = {k: list(v) for k, v in {**questions.RULES, **questions.SINGLE, **questions.CONTROLS}.items()}      # published rules, single limits, limits on means alone
DESIGN = {k: list(v) for k, v in questions.DESIGN.items()}                                                  # questions of a designer, several limits each
METHODS = {"search": "ours", "scan": "kscan", "prefix search": "kprefix", "corner test": "sets", "paired trees": "kdjoin", "metric tree": "moore", "listing": "oracle"}
"""search: the method of our experiments. The others are its rivals: scan (every composition, with the vector kernel of the search), prefix search (a depth-first listing that gives up
partial alloys by bounds), corner test (the prefix search with one of our bounds, no boxes), paired trees (two halves of the alloy in two trees), metric tree (bounds from published ideas on such trees), listing (the plain loop, for small libraries)."""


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
    """All alloys of `parts` metals out of `metals` (symbols, or a number: the first n of the manuscript), with amounts in steps of one `grid`-th;
    every metal takes at least `smallest` and at most `largest` steps."""

    def __init__(self, metals: Sequence[str] | int = 40, parts: int = 5, grid: int = 20, smallest: int = 1, largest: int | None = None, limits: Sequence[tuple] = ()):
        pool = questions.pool(metals) if isinstance(metals, int) else list(metals)
        self.metals = sorted(pool, key=lambda s: (P["vec"][0][SYM.index(s)], SYM.index(s)))
        self.parts, self.grid, self.smallest, self.largest, self.limits = parts, grid, smallest, largest, list(limits)

    def where(self, *limits: tuple | str) -> "Screen":
        """The same library with further limits; a string names a rule of RULES or DESIGN"""
        more = [x for q in limits for x in ((RULES | DESIGN)[q] if isinstance(q, str) else [q])]
        return Screen(self.metals, self.parts, self.grid, self.smallest, self.largest, self.limits + more)

    def _run(self, method: str, threads: int | None, show: int, tables: tuple | None) -> Answer:
        if not self.limits:
            raise ValueError("give at least one limit, for example where('omega rule')")
        exe, threads = engine(), threads or os.cpu_count() or 1
        fd, path = tempfile.mkstemp(suffix=".txt", prefix="elek_")
        os.close(fd)
        try:
            build(path, self.metals, self.parts, self.grid, self.limits, nmin=self.smallest, nmax=self.largest, order="vec", tables=tables, strict=True)
            cmd = [exe, METHODS[method], path, str(threads)] + (["0", "1"] if method == "search" and show else [])
            r = subprocess.run(cmd, capture_output=True, text=True, env={**os.environ, **({"CJ_PRINT": str(show)} if show else {}), **({"CJ_SETPTS": "1e12"} if method == "corner test" else {})})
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
        """The same with the first n answers and a fingerprint of the whole set"""
        return self._run("search", threads, max(1, n), None)

    def certain(self, radii: float = 1.0, enthalpies: float = 2.0, threads: int | None = None) -> Answer:
        """Alloys that meet every limit for each table whose radii are off by at most `radii` pm (root mean square over the atoms) and whose pair enthalpies are off by
        at most `enthalpies` kJ/mol"""
        return self._run("search", threads, 0, ("all", radii, enthalpies))

    def possible(self, radii: float = 1.0, enthalpies: float = 2.0, threads: int | None = None) -> Answer:
        """Alloys that meet every limit for at least one such table"""
        return self._run("search", threads, 0, ("some", radii, enthalpies))
