# Elek

**Counts and lists the alloys that meet your design rules in large libraries without going through them one by one, and gives the exact number.**

Maintained by Ilkim Aydar, University of the District of Columbia. A manuscript that describes the method is in preparation.

<!-- project: badges -->
[![Website](https://img.shields.io/badge/Website-open-1f4b7a)](https://ilkimaydar.github.io/Elek/)
[![Code: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)
[![verification](https://github.com/ilkimaydar/Elek/actions/workflows/ci.yml/badge.svg)](https://github.com/ilkimaydar/Elek/actions/workflows/ci.yml)
[![Quickstart in Colab](https://img.shields.io/badge/Colab-Quickstart-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Elek/blob/main/Elek_Quickstart.ipynb)
[![Benchmarks in Colab](https://img.shields.io/badge/Colab-Benchmarks-F9AB00)](https://colab.research.google.com/github/ilkimaydar/Elek/blob/main/Elek_Benchmarks.ipynb)
[![Demo](https://img.shields.io/badge/Hugging_Face-Demo-FFD21E)](https://huggingface.co/spaces/ilkimaydar/Elek-demo)
<!-- end -->

**Elek** (Turkish for "sieve") counts and lists the alloys that meet published design rules in libraries of up to trillions of compositions, exactly and without listing the library. A library holds every alloy of, for example, five out of forty metals with amounts in steps of one percent. Many rules compare every atom with the average of the alloy, so they cannot be added up from two halves, and a plain search has to touch every composition.

<p align="center"><img src="results_elek/figures/slice.png" width="520" alt="A triangle of alloys of titanium, zirconium and niobium with fixed molybdenum and vanadium. Large boxes inside the allowed region are counted whole, boxes outside are dropped whole, and only small boxes along the three borders are tested alloy by alloy."></p>

1. **An exact search over boxes** (`Screen.count`, `Screen.list`). Similar compositions form a box, every rule is bounded on the whole box, and a box that the bounds decide is counted or dropped as a whole. Only the others are divided. The answer equals that of a complete listing as long as rounding stays inside the safety margins of the program. For the entropy and the measures of spread these margins are proved for the libraries of our study. For limits on the enthalpy, on Omega and on entropy over squared mismatch the quick version was checked on 2.9 million random boxes; with `Screen(..., proved=True)` the margins of these limits are proved as well, for the same libraries. Both versions gave the same count, or the same best values, for every query of the study that we asked twice.
2. **Alloys that pass for sure** (`Screen.certain`, `Screen.possible`). Tables of atomic radii and mixing enthalpies differ from source to source. The same search counts the alloys that pass for every table within stated errors, and those that pass for at least one. It rounds the error of the radii up, so the first count is never too large and the second never too small; on the main library the first was 0.1 to 1.3 percent below the exact one in eight counts, and 1.3 and 1.8 percent in two more that only a second program made.

**Older work.** One test for a whole group of candidates is old. Kifer, Gehrke, Bucila and White did it in 2003 for sets of items and a limit on their variance ([doi 10.1145/773153.773180](https://doi.org/10.1145/773153.773180)), and Xiang, Ceberio and Kreinovich gave the exact range of the entropy of a mixture in 2007 ([doi 10.1007/s11155-007-9045-6](https://doi.org/10.1007/s11155-007-9045-6)). New in Elek are the tests for the size mismatch and for Omega, complete counts and lists under several such rules, and answers that hold for a whole range of element tables.

## Installation and quick start

```bash
# Python 3.10 or newer, numpy, and g++ on Linux
pip install git+https://github.com/ilkimaydar/Elek
python -m elek.selftest  # builds the search at the first use (half a minute), then seconds
```

```python
from elek import Screen

# name your own
metals = ["Al", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zr",
          "Nb", "Mo", "Hf", "Ta", "W"]
# five of them, 6 to 34 percent of each, steps of 2 percent
library = Screen(metals, parts=5, grid=50, smallest=3, largest=17)
# a published rule for solid solutions
light_bcc = library.where("omega rule",
                          # valence electrons per atom, a rule for bcc
                          ("mean", "vec", None, "<6.87"),
                          # g/cm3
                          ("density", None, "<8"))

a = light_bcc.count()
print(f"{a.count:,} of {a.library:,} alloys meet all limits ({a.seconds:.2f} s)")
sure = light_bcc.certain(radii=1, enthalpies=2)
print(f"{sure.count:,} of them for every table within 1 pm and 2 kJ/mol")
for alloy in light_bcc.list(3).alloys:
    print(" ".join(f"{m}{p:g}" for m, p in alloy.items()))
```

prints

```text
9,489,344 of 91,234,143 alloys meet all limits (0.09 s)
7,238,484 of them for every table within 1 pm and 2 kJ/mol
Al20 Ti14 V20 Nb12 Zr34
Al18 Ti16 V20 Nb12 Zr34
Al20 Ti16 V20 Nb10 Zr34
```

An alloy may have three to eight metals. The search is exact for the rule and the tables that you name; whether an alloy that passes is a good one is a question for the laboratory.

### In place of a loop over all compositions

`RULES` holds the published rules with their signs as printed, `DESIGN` the longer queries of our experiments; your own limits are tuples (`help(elek.screen)` lists all of them). The methods that we compared with are part of the package, so you can run them on your own question:

```python
from elek import Screen, metals

# five of 14 metals in steps of 1 percent, eight limits
query = Screen(metals(14), parts=5, grid=100).where("light bcc")
# elek.METHODS has four more
for method in ("search", "corner test", "prefix search"):
    a = query.count(method)
    print(f"{method:14s} {a.count:,} of {a.library:,} alloys in {a.seconds:.2f} s")
```

prints, on two processors,

```text
search         207,093 of 7,536,280,752 alloys in 0.03 s
corner test    207,093 of 7,536,280,752 alloys in 0.28 s
prefix search  207,093 of 7,536,280,752 alloys in 0.50 s
```

"Prefix search" is a depth-first listing that gives up partial alloys by bounds, and "corner test" the same with one of our bounds. On coarse grids and with broad rules other methods are often level or faster, see [Where it does not help](#where-it-does-not-help).

## What we measured

The main library holds every alloy of five out of 40 metals in steps of one percent, 2.48 trillion in all. Seconds on eight virtual processors, for queries that few alloys meet:

| query | amounts of each metal | Elek | prefix search with one of our bounds | prefix search | join of two halves (paired trees) |
|---|---|---|---|---|---|
| Six limits of the designer | 1 to 96 percent | **4.1** | 44 | 83 | 46 |
| Light fcc alloys | 1 to 96 percent | **1.9** | 14 | 28 | 31 |
| Light bcc alloys | 1 to 96 percent | **2.5** | 20 | 86 | 53 |
| Narrow refractory window | 1 to 96 percent | **0.26** | 4.4 | 20 | 22 |
| Best 100, melting | 1 to 96 percent | **0.21** | 14 | 23 | – |
| Best 100, low mass | 1 to 96 percent | **0.38** | 8.7 | 19 | – |
| Six limits of the designer | 5 to 35 percent | **0.82** | 2.0 | 5.9 | 6.3 |
| Light fcc alloys | 5 to 35 percent | 0.61 | **0.38** | 1.1 | 4.4 |
| Light bcc alloys | 5 to 35 percent | 0.77 | **0.70** | 11 | 6.8 |
| Narrow refractory window | 5 to 35 percent | **0.071** | 0.13 | 1.1 | 3.6 |
| Best 100, melting | 5 to 35 percent | **0.071** | 0.23 | 0.50 | – |
| Best 100, low mass | 5 to 35 percent | **0.11** | 0.14 | 0.50 | – |

* **Selective queries take seconds.** On the six queries of the table with all amounts, Elek needs less than a seventh of the time of the best method without our bounds: it is 11 to 110 times as fast as the faster of the prefix search and the paired trees in elapsed time, and at least 7 times in processor time. This is said of these six only. Four rules at once, a seventh query that few alloys pass, was not timed on this library and gained least on a small one, 4.7 times. The paired trees are the only join that ran on trillions of alloys; a join over ranges ran on coarse grids. The boxes alone give a factor of 7.4 to 65 over a prefix search that already uses one of our bounds. On 28 queries that we had drawn at random, on 127 billion alloys, it is 1.5 to 23 times as fast. Each of the three broad rules that we ran takes one to three minutes. Counting the query with the six limits of the designer takes less than 37 MB of memory; a list of alloys takes more, as much as it is long.
* **Without small amounts the gain is small.** Many high-entropy alloys hold 5 to 35 percent of each metal. With such amounts the same queries run 1.9 to 15 times as fast as the faster of these two. Most of this comes from the one bound, and the prefix search with this bound beat our search in 22 of the 28 drawn queries. With seven of 15 metals per alloy, each 5 to 35 percent, the first query takes 22 seconds, the prefix search with this bound 34 and without it 43.

Every method gave the same counts. With all amounts and the element tables as published, each of our numbers of answers for the main library was also found without our bounds: a second program of the same AI system, which shares no code with the search, counted the four selective queries again, 2,740,276,679 answers for the first of them, and for each of the others a complete scan, a rival or an exact summation gave the same number. For tables with errors, the second program confirmed nine counts of alloys that pass for every table; five other counts for this library in [`final_certain.csv`](results_elek/tables/final_certain.csv) rest on our search alone. One complete scan, which tests every alloy, took 5 minutes. All tables: [`results_elek/tables/tables.md`](results_elek/tables/tables.md).

## Where it does not help

* **Libraries with 5 to 35 percent of every metal.** There the boxes often cost more than they save. Try `count("corner test")` first, the prefix search with one of our bounds; even the plain prefix search was faster than our boxes in 12 of the 28 drawn queries.
* **Coarse grids and queries that many alloys meet.** In steps of five percent there is little to gain: every set of metals is then tested whole, and the search differs from a plain prefix search by one added bound only. In one comparison at steps of two percent the prefix search with one bound was faster on all five queries ([later runs](#4-later-runs)).
* **Limits on sums alone**, such as the entropy or the number of valence electrons. A join of two halves can be faster there: for the rule of high entropy on the main library it takes 21 seconds, the prefix search 88 and our search 114. On the three drawn queries of this kind our search still led, by a factor of 1.8 to 3.3.
* **Four metals per alloy.** Selective queries gain only a factor of 2.0 to 3.9 over the best rival there.
* **Broad rules.** Each of the three broad rules that we ran takes minutes. A graphics processor that simply tests every alloy may be the better tool for it: from a count of operations we estimate 8 to 25 seconds for the whole main library, but we have not run one.
* A query whose numbers would leave the exact range of the program is refused, never answered wrongly. Another table of the atomic radii gives other answers.

## Notebooks for Google Colab

[`Elek_Quickstart.ipynb`](Elek_Quickstart.ipynb) screens a library of a hundred million alloys in half a minute. [`Elek_Benchmarks.ipynb`](Elek_Benchmarks.ipynb) repeats our measurements: it counts the alloys of its main queries again, among them one on a library of trillions, and compares each count, one line each, PASS or FAIL. A processor is enough for both, and no sign-in to any service is needed.

## Reproducing the experiments

### Hardware

| part | machine | time |
|---|---|---|
| package, verification, tables, figures | any Linux computer with two processors, AVX2 and g++ | minutes |
| main runs | Google Colab, high-memory runtime without a graphics processor: 8 virtual processors (AMD EPYC 7B12), 51 GB of memory, Python 3.13, g++ 13.3 | 247 minutes together |
| later runs (section 4) | 2 virtual processors (Intel Xeon 2.3 GHz with AVX-512), 7 GB of memory, shared with other jobs, Python 3.13, g++ 13.3 | about 50 minutes together |

No graphics processor was used. The times that we measured depend on the vector unit of the processor (AVX2 or AVX-512); the counts do not.

### 1. Set-up and verification

```bash
git clone https://github.com/ilkimaydar/Elek && cd Elek
pip install ".[dev]"
# every method against complete listings, uncertain tables, limits next to an alloy
python verify_elek_theory.py
# sources, counts that other programs confirmed, tables, figures
python verify_elek_harness.py
```

### 2. The runs

[`results_elek/runs.md`](results_elek/runs.md) is the table of the 13 runs with their commands and minutes. `python run_elek_benchmarks.py --run NAME` starts one inside [`study/`](study), the complete archive of the experiments.

### 3. Tables and figures from the stored results

```bash
python export_elek_tables.py       # results_elek/tables/tables.md
python plot_elek_figures.py        # results_elek/figures/*.pdf and *.png
```

### 4. Later runs

Four more runs, on a second machine, under a plan written before them ([`study/plans/PLAN_U.md`](study/plans/PLAN_U.md), a cleaned copy). Their programs are in [`study/code/upgrade/`](study/code/upgrade), their results in `study/results/U*`.

| program | what it computes | needs |
|---|---|---|
| `u1.py` | the selective queries without a ranking as SQL in DuckDB, which computes every alloy, beside our search and three other methods; 14 metals | `pip install duckdb==2.0.1 pandas` |
| `u2.py` | the 28 drawn queries and seven selective queries on 23 metals, 127 billion alloys, on another processor: our search, the prefix search, the corner test | - |
| `u3.py` | how the counts move when one limit of a rule, or the element values, move | - |
| `u3b.py` | four counts of `u3.py` once more by the prefix search, which uses no bound over boxes | run `u3.py` first |

```bash
cd study/code/upgrade
python3 -B u1.py
OMP_WAIT_POLICY=passive python3 -B u2.py
python3 -B u3.py
OMP_WAIT_POLICY=passive python3 -B u3b.py
```

All need numpy, g++ and Linux. They build the engine at the first use, write into `study/out/upgrade/` (set `OUT=` for another folder) and skip what is already there. Counts should equal the stored ones; times depend on the machine.

**Read the times of `u2.py` with care.** These runs use the engine of the first session, whose prefix search does not test the entropy of parts of alloys. The main tables above use a prefix search that does. The limit on the entropy is part of 11 of the 28 drawn queries and of three of the seven selective ones, and on those the lead over the prefix search in these runs cannot be set beside the lead in the main tables.

From the stored results, without a new run:

```bash
python3 -B study/analysis/upgrade_tables.py      # results_elek/tables/up_*.csv, and cpu_main.csv: our lead in processor time on the main library
python3 -B study/analysis/upgrade_numbers.py     # results_elek/tables/up_numbers.json
```

[`study/analysis/known_outside_range.py`](study/analysis/known_outside_range.py) counts how many known five-metal alloys lie outside 5 to 35 percent of some metal, and how the rule on Omega and size treats them (stored counts: `study/results/K_known_outside_range/`). It needs the data set of Borg and others, which is not part of this repository: download `MPEA_dataset.csv` from the address in [`study/data/data_files.csv`](study/data/data_files.csv) and give its path as the argument.

A general interval solver (RealPaver) was named in the plan and was not run. The Colab notebooks do not repeat the later runs.

## Results in this repository

* [`results_elek/tables/`](results_elek/tables): the numbers behind our tables and figures as CSV and JSON, `tables.json` (how each table is printed), `tables.md`.
* [`results_elek/figures/`](results_elek/figures): our figures.
* [`study/results/`](study/results): what every run wrote, with one row per query, method and repetition (not only means).
* [`study/recounts/`](study/recounts): programs that count by other means, share no code with the search and were written with the same AI system.

## Structure

* [`elek/`](elek): the package. `screen.py` (libraries, limits, answers), `engine/` (the search `cj.hpp` and its rivals, C++17), `mkquery.py` (limits into whole numbers), `eltab.py` and `tables/` (properties of the elements), `questions.py` (all queries and libraries of the experiments), `selftest.py`.
* [`study/`](study): programs, plans, tests and results of the experiments; start with [`study/README.md`](study/README.md) and [`study/DATA_SOURCES.md`](study/DATA_SOURCES.md) (addresses, versions, checksums and licences of all public data).
* [`project.json`](project.json) with name, author, version and addresses; [`sync_metadata.py`](sync_metadata.py) writes them into all other files.
* [`verify_elek_theory.py`](verify_elek_theory.py), [`verify_elek_harness.py`](verify_elek_harness.py), [`run_elek_benchmarks.py`](run_elek_benchmarks.py), [`export_elek_tables.py`](export_elek_tables.py), [`plot_elek_figures.py`](plot_elek_figures.py), [`figures/`](figures) (one program per figure), [`tests/`](tests) (counts and lists against a plain loop, for small libraries and limits that hypothesis draws, `python -m pytest tests`).

## Questions and faults

Open an issue at https://github.com/ilkimaydar/Elek/issues with the query, the output and the versions of Python, numpy and g++, or write to ilkim.aydar@udc.edu.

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

Programs: [MIT](LICENSE). Texts, plans, figures and results: [CC BY 4.0](LICENSE-TEXTS.md). The tables of the elements in [`elek/tables/`](elek/tables) come from matminer 0.10.1 and keep its licence, which lies beside them. [`THIRD_PARTY.md`](THIRD_PARTY.md) lists all parts that follow the work of others.

## How it was made

Claude (Anthropic), a generative artificial intelligence system, wrote and ran the programs under the direction of the authors, who take full responsibility for the content.
