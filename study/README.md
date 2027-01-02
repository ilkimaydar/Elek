# The experiments behind Elek: programs, data sources, results

Maintained by Ilkim Aydar, University of the District of Columbia. A manuscript that describes the method is in preparation. Contact: ilkim.aydar@udc.edu

This archive holds everything behind the numbers of our experiments: the C++ search and all baselines, the queries, the plans that were fixed before the runs, the raw result of every run, the programs that recount by other means, and one notebook that checks the main numbers.

## Start here
The notebook `Elek_Benchmarks.ipynb` at the top of the repository repeats the main measurements and says PASS or FAIL for each number.

## Folders
| folder | content |
|---|---|
| `code/` | `cj.hpp` the search (one header, C++17, AVX2 or AVX-512); `simd.hpp` vector types; `enumr.hpp`, `rival.hpp` baselines: older prefix search and scan, paired trees; the prefix search and the scan of the manuscript are modes `kprefix` and `kscan` of `cj.hpp` and share its kernel; `main.cpp` command line; `mkquery.py` turns limits into whole numbers; `questions.py` all queries; `eltab.py` reads the element tables; `short.py` the runs of our experiments; `range.py`, `trees.py` the later runs in the usual range of 5 to 35 percent and with the paired trees on the main library; `persets.cpp` counts the answers in every set of metals; `kit/` a second implementation of two baselines, by a separate program written with the same AI system, unchanged; `entropy.py` with `known_counts.json` (runs F2 and F3), `full_check.py` (S4 and S5, with two programs of `recounts/`), `two_tables.py` (47); `proved.py` (run P) with `test_proved.py`, and `certain_recount.cpp` with `certain_check.py`, which count the certain and the possible answers without the search; `huang_recount.cpp` with `huang_check.py`, a third program of this kind, for the published library of 15 metals; `timed/` holds the search as the timed runs used it, before it had the switch `CJ_PROVED`; `upgrade/` the later runs U1, U2, U3 and U3b on a second machine (`runlib.py` builds their engine from `first_session/cj.hpp` and `timed/main.cpp`); `first_session/cj.hpp` is the search of all runs before F2 and of the runs U1 to U3, whose prefix search does not test the entropy of parts of alloys (`CJ_NOENT=1` gives that form with `cj.hpp` too) |
| `code/test_*.py`, `code/audit_run.py` | tests: every method against a complete listing, limits beside an alloy against 50 digits, limits with every published digit against whole numbers of any size, the theorem on errors in the tables against random tables and corners, content of dropped and counted boxes |
| `plans/` | hypotheses, limits and stop rules, each fixed (SHA-256) before the run it governs |
| `results/` | one folder per run with `result.json` (all rows) and the log: `S0_tests`, `S1_main_library`, `S2_drawn_and_all_methods`, `S3_counts`, `R1_range_corner` (corner test alone, usual range, list, memory, sets of metals with an answer), `R2_paired_trees`, `F2_entropy_in_prefix_search` and `F3_drawn_with_paired_trees` (the prefix search with a test on the entropy, all methods side by side), `S4_recount_full` and `S5_scan_full` (the whole main library), `P_proved_margins` (the counts once more with margins against rounding that a proof covers; on the main library the four selective queries and their certain alloys by a second program, the rule on Omega and size by a complete scan; `two_processors/`: longer tests, and every alloy of the published library of 15 metals computed by a third program), `47_two_tables_of_radii`, `U1_sql_engine` (DuckDB 2.0.1 beside our methods), `U2_second_machine` (drawn and selective queries on another processor), `U3_moved_limits` (moved limits; `u3b.jsonl` four counts again by the prefix search), `K_known_outside_range` (known alloys outside 5 to 35 percent of a metal), and `pilot`, the run before the final one (tightness of the bounds); `final_*.csv`, `final_numbers.json` and `final_keys.json` the numbers of the tables, figures and sentences |
| `recounts/` | programs that count by other means, share no code with the search and were written with the same AI system; `run_recounts.py` runs them all beside the search in about a minute; `gabski.py` compares a published count for two tables of radii; `without_boxes/` solves each limit for the last amount and visits no alloy (`g++ -O3 -march=native -ffast-math -o line2 line2.cpp`, `./line2 g14.txt 0`, `1` or `2`; stored result `results/line_counts.json`) |
| `analysis/` | `merge_runs.py` makes the files `results/final_*` from the raw results of all sessions: cells that F2 and F3 measured again replace the older ones, then `final_tables.py` and `final_keys.py` (the single numbers of the text) run on them; `results/first_session/` holds the files before that; `final_questions.py` the queries in words; `upgrade_tables.py` and `upgrade_numbers.py` the tables and numbers of the later runs; `known_outside_range.py` the count on known alloys (needs the data set, see `DATA_SOURCES.md`) |
| `data/` | list of the data files with sizes and checksums; the second table of radii as read |

## By hand
```
cd code
python3 -m pip download --no-deps matminer==0.10.1 -d whl          # element tables; run_job.py does this step and tests the checksum
g++ -O3 -march=native -std=c++17 -fopenmp -ffp-contract=off -o cj main.cpp
MAT_QUICK=1 python3 run_job.py short.py S1                         # every step of the main run on tiny libraries, a minute
python3 run_job.py short.py S1                                     # main table on 2.48 trillion alloys, 8 processors, 30 minutes
python3 run_job.py short.py S2                                     # drawn queries, all methods, coarse grids, published library
python3 run_job.py short.py S3                                     # counts for uncertain tables, rules in pairs, tests
python3 run_job.py range.py R1                                     # corner test and usual range, 22 minutes
python3 run_job.py proved.py P                                      # counts with proved margins and by a second method, 52 minutes
MAT_ANY_CPU=1 python3 run_job.py entropy.py F2                     # queries with a limit on the entropy once more, 26 minutes; F3: the other drawn queries, 18 minutes
python3 run_job.py trees.py R2                                     # paired trees on 40 metals, 6 minutes
```
One query from Python (tables unpacked into `tables/`, `MAT_TABLES` set to that folder):
```
from mkquery import build; from questions import *
build("q.txt", pool(40), 5, 100, [("omega", ">=1.1"), ("delta", None, "<=6.6"), ("mean", "vec", None, "<6.87")], order="vec", strict=True)
# ./cj ours q.txt 8          count with 8 threads; kprefix, kscan, join, boxes, prefix, enum, oracle are the other methods
# ./cj ours q.txt 8 0 1      the same with the set of answers (hash); CJ_PRINT=100 prints alloys
```
`tables=("all", 1, 2)` asks for the alloys that pass for every table of radii within 1 pm (root mean square over the atoms) and of pair enthalpies within 2 kJ/mol, `("some", 1, 2)` for those that pass for at least one. Limits carry their sign ("<", "<="), because billions of alloys lie exactly on some of them.
The files of `analysis/` run without a new measurement, for example `python3 analysis/merge_runs.py OUT=folder`.
Labels such as `loops (other team)` in the result files mean the second implementation of the baselines in `code/kit/`, written with the same AI system.
Tested with g++ 13.3, Python 3.13, numpy 2.4 on Ubuntu 24.04. A query whose numbers would leave the exact range of the program is refused, never answered wrongly.

The runs U1 to U3 on a second machine: see section 4 of the front page. In `U2_second_machine` the prefix search is that of `first_session/cj.hpp`, without the test on the entropy of parts of alloys.

## Which method to use
`ours` divides boxes. That pays where few alloys pass, the steps are fine and small amounts are allowed. With 5 to 35 percent of every metal (`build(..., nmin=5, nmax=35)`), or on coarse grids, the prefix search with the corner test is usually faster, except for most selective queries on 40 metals: `CJ_SETPTS=1e12 ./cj sets q.txt 8`. On 28 drawn queries in that range it was the faster one of the two in 22, and `ours` was slower than the plain prefix search (`kprefix`) in 12. All of them return the same alloys.

## What "exact" means here
Every count is exact for the element tables that it names, used with all digits in which they are published. Sums are whole numbers; limits with a logarithm are decided with 19 digits where the rounded table of entropies could decide wrongly. Another table of the elements gives another count.

## One repair after the runs
The runs in `results/` used a version of `mkquery.py` that kept only the last of two enthalpy windows in one query. One count is concerned, the published rules "enthalpy window" and "packing and enthalpy" together: 90,132,099 alloys instead of 90,246,348 on 40 metals. `results/final_pairs.csv` and the figure hold the right count (`results/pair_recount.json`, raw value in `results/S3_counts`). The version here merges several limits of one kind into the strongest one. For every other query of the manuscript both versions write the same file, byte for byte (`results/builder_compare.json`). In `short.py` the seed of the drawn queries stands as a number (450180061, the rule of `plans/PLAN_MAT_R4.md` applied to the frozen files), so that a changed comment cannot change the queries. All other programs are the ones that ran.

## Data
All data are public. See `DATA_SOURCES.md` and `data/data_files.csv`.

## Licence
Programs: MIT. Texts, plans and results: CC BY 4.0. See the front page of the repository; the data keep the licences of their owners.

## How this archive was made
Claude (Anthropic), a generative artificial intelligence system, wrote and ran the code under the direction of the authors, who take full responsibility for it.
