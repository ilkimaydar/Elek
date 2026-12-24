"""Elek: counts and lists the alloys that meet published rules, in libraries of billions and trillions of compositions, without listing the library.

    from elek import Screen, RULES        a library, its limits, exact counts, single alloys
    from elek import METHODS               the search of the manuscript and the methods that it is compared with
Needs numpy and, at the first use, g++ (the search is one C++17 header, built for the processor at hand)."""
from .screen import DESIGN, METHODS, RULES, Answer, Screen, engine, metals

__version__ = "0.1.0"
__all__ = ["Screen", "Answer", "RULES", "DESIGN", "METHODS", "metals", "engine"]
