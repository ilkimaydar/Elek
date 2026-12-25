# Elek

**Counts and lists the alloys that meet your design rules, in libraries that are too large to go through one by one, and gives the exact number.**

Kept by Ilkim Aydar, University of the District of Columbia. A manuscript that describes the method is in preparation.

<!-- project: badges -->
[![Code: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![verification](https://github.com/ilkimaydar/Elek/actions/workflows/ci.yml/badge.svg)](https://github.com/ilkimaydar/Elek/actions/workflows/ci.yml)
[![Quickstart in Colab](https://img.shields.io/badge/Colab-Quickstart-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Elek/blob/main/Elek_Quickstart.ipynb)
[![Benchmarks in Colab](https://img.shields.io/badge/Colab-Benchmarks-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Elek/blob/main/Elek_Benchmarks.ipynb)
[![Demo](https://img.shields.io/badge/Hugging_Face-Demo-FFD21E)](https://huggingface.co/spaces/ilkimaydar/Elek-demo)
<!-- end -->

**Elek** (Turkish for "sieve") counts and lists the alloys that meet published design rules in libraries of up to trillions of compositions, exactly and without listing the library. A library holds every alloy of, for example, five out of forty metals with amounts in steps of one percent. Many rules compare every atom with the average of the alloy, so they cannot be added up from two halves, and a plain search has to touch every composition.

1. **An exact search over boxes** (`Screen.count`, `Screen.list`). Similar compositions form a box, every rule is bounded on the whole box, and a box that the bounds decide is counted or dropped as a whole. Only the others are divided. The answer is the same as that of a complete listing, whatever the limits are.
2. **Alloys that pass for sure** (`Screen.certain`, `Screen.possible`). Tables of atomic radii and mixing enthalpies differ from source to source. The same search counts the alloys that pass for every table within stated errors, and those that pass for at least one.

## Installation and quick start

```bash
pip install git+https://github.com/ilkimaydar/Elek      # Python 3.10 or newer, numpy, and g++ on Linux
python -m elek.selftest  # builds the search at the first use (half a minute), then seconds
```

```python
from elek import Screen, metals

library = Screen(metals(14), parts=5, grid=50)                           # five of 14 metals, steps of 2 percent
light_bcc = library.where("omega rule", ("mean", "vec", None, "<6.87"), ("density", None, "<8"))

a = light_bcc.count()
print(f"{a.count:,} of {a.library:,} alloys meet all limits ({a.seconds:.2f} s)")
print(f"{light_bcc.certain(radii=1, enthalpies=2).count:,} of them for every table within 1 pm and 2 kJ/mol")
for alloy in light_bcc.list(3).alloys:
    print(" ".join(f"{m}{p:g}" for m, p in alloy.items()))
```

### In place of a loop over all compositions

`RULES` holds the published rules with their signs as printed, `DESIGN` the longer queries of our experiments; your own limits are tuples (`help(elek.screen)` lists all of them). The methods that we compared with are part of the package, so you can run them on your own question:

```python
from elek import METHODS, Screen, metals

query = Screen(metals(12), parts=5, grid=40).where("omega rule", "bcc rule")
for method in METHODS:
    if method != "listing":                                              # the plain loop is for small libraries
        a = query.count(method)
        print(f"{method:14s} {a.count:,} alloys in {a.seconds:.2f} s")
```

## Notebooks for Google Colab

`Elek_Quickstart.ipynb` screens a library of a hundred million alloys in half a minute. `Elek_Benchmarks.ipynb` repeats our measurements: it counts the alloys of its main queries again, among them one on a library of trillions, and compares each count, one line each, PASS or FAIL. A processor is enough for both, and no sign-in to any service is needed.

## Reproducing the experiments

### Hardware

| part | machine | time |
|---|---|---|
| package, verification, tables, figures | any Linux computer with two processors, AVX2 and g++ | minutes |
| all runs | Google Colab, high-memory runtime without a graphics processor: 8 virtual processors (AMD EPYC 7B12), 51 GB of memory, Python 3.13, g++ 13.3 | see the table below |

No graphics processor was used. The times that we measured depend on the vector unit of the processor (AVX2 or AVX-512); the counts do not.

### 1. Set-up and verification

```bash
git clone https://github.com/ilkimaydar/Elek && cd Elek
pip install ".[dev]"
python verify_elek_theory.py       # every method against complete listings, uncertain tables, limits next to an alloy
python verify_elek_harness.py      # sources, counts that other programs confirmed, tables, figures
```

### 2. The runs

`python run_elek_benchmarks.py --list` names every run with its command, `--run NAME` starts one inside `study/`, the complete archive of the experiments.

| run | what | minutes |
|---|---|---|
| S0 | random tests of every method before the runs | 4.7 |
| S1 | main library of 2.48 trillion alloys | 26.8 |
| S2 | drawn questions, all methods, coarse grids, published library | 24.3 |
| S3 | counts for uncertain tables, rules in pairs, tests | 26.5 |
| R1 | amounts of 5 to 35 percent of a metal, the prefix search with the corner test, paired trees, memory, a written list | 21.8 |
| R2 | paired trees on the selective counts, all amounts and the usual range | 5.7 |
| F1 | a test on the entropy added to the prefix search: six queries on 14 metals, one thread of another machine (Intel Xeon, 2.1 GHz) | 1.0 |

### 3. Tables and figures from the stored results

```bash
python export_elek_tables.py       # results_elek/tables/tables.md
python plot_elek_figures.py        # results_elek/figures/*.pdf and *.png
```

## Results in this repository

* `results_elek/tables/`: the numbers behind our tables and figures as CSV and JSON, `tables.json` (how each table is printed), `tables.md`.
* `results_elek/figures/`: our figures.
* `study/results/`: what every run wrote, with one row per query, method and repetition (not only means).
* `study/recounts/`: programs that count by other means and share no code with the search.

## What we measured

The main library holds every alloy of five out of 40 metals in steps of one percent, 2.48 trillion in all. The machine has eight virtual processors.

* **Selective queries take seconds.** Six queries that few alloys meet need 0.2 to 4.3 seconds, 10 to 129 times less than the faster of a prefix search and a join of two halves (paired trees). The boxes alone give a factor of 8.5 to 70 over a prefix search that already uses one of our bounds. A published rule on its own takes minutes. The search needs 37 MB of memory.
* **Without small amounts the gain is small.** Many high-entropy alloys hold 5 to 35 percent of each metal. In this range the same six queries run 1.9 to 16 times as fast as the faster of these two, and most of this comes from the one bound. Of 28 queries that we had drawn at random, the prefix search with this bound was the fastest in more than half: it beat our search in 22 of them.

## Structure

* `elek/`: the package. `screen.py` (libraries, limits, answers), `engine/` (the search `cj.hpp` and its rivals, C++17), `mkquery.py` (limits into whole numbers), `eltab.py` and `tables/` (properties of the elements), `questions.py` (all queries and libraries of the experiments), `selftest.py`.
* `study/`: programs, plans, tests and results of the experiments; start with `study/README.md` and `study/DATA_SOURCES.md` (addresses, versions, checksums and licences of all public data).
* `project.json` with name, author, version and addresses; `sync_metadata.py` writes them into all other files.
* `verify_elek_theory.py`, `verify_elek_harness.py`, `run_elek_benchmarks.py`, `export_elek_tables.py`, `plot_elek_figures.py`, `figures/` (one program per figure), `tests/` (counts and lists against a plain loop, for small libraries and limits that hypothesis draws, `python -m pytest tests`).

## Where it does not help

* **Libraries in which every metal holds at least five percent.** There the boxes often cost more than they save. Try `count("corner test")` first, the prefix search with one of our bounds; even the plain prefix search was faster than our boxes in 12 of the 28 drawn queries.
* **Coarse grids and queries that many alloys meet.** The search gains most where few alloys pass. In steps of five percent there is little to gain: every set of metals is then tested whole, and the search differs from a plain prefix search by one added bound only.
* **Limits on the entropy, against a better prefix search.** Our prefix search checks such a limit on complete alloys only. With a test on parts of alloys (`study/code/entropy_test.patch`, tried after the other runs, once, on 14 metals) it is 2.1 times as fast on our query *high entropy*, where our search then takes 1.2 times as long as the prefix search. On the drawn query with the largest speedup our lead falls from 44 to 19. The package and all tables hold the form without this test.
* **Limits on sums alone.** Older joins of two halves answer them as well or better.
* **The rules themselves.** The search is exact for the rule and the table of the elements that you name. Whether an alloy that passes is a good one is a question for the laboratory, and another table of radii gives other answers.
* A query whose numbers would leave the exact range of the program is refused, never answered wrongly.

## Citation

<!-- project: citation -->
```bibtex
@software{aydar2026elek,
  author = {Aydar, Ilkim},
  title = {Elek: counts and lists the alloys that meet design rules, exactly and without going through them one by one},
  year = {2026},
  version = {0.1.0},
  url = {https://github.com/ilkimaydar/Elek},
  note = {a manuscript that describes the method is in preparation}
}
```
<!-- end -->

## Licence

Programs: [MIT](LICENSE). Texts, plans, figures and results: [CC BY 4.0](LICENSE-TEXTS.md). The tables of the elements in `elek/tables/` come from matminer 0.10.1 and keep its licence, which lies beside them. `THIRD_PARTY.md` lists all parts that follow the work of others.

## How it was made

Claude (Anthropic), a generative artificial intelligence system, wrote and ran the programs under the direction of the authors, who take full responsibility for the content.
