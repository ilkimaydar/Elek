# Our runs
`python3 run_elek_benchmarks.py --run NAME` starts one of them inside [`study/`](../study); `--dry` only prints its command. The minutes are those of our machine: Google Colab, high-memory runtime without a graphics processor: 8 virtual processors (AMD EPYC 7B12), 51 GB of memory, Python 3.13, g++ 13.3.

| name | what | minutes | command |
|---|---|---|---|
| S0 | random tests of every method before the runs | 4.7 | `` cd code; python3 run_job.py quick_short.py S0 `` |
| S1 | main library of 2.48 trillion alloys | 26.8 | `` cd code; python3 run_job.py short.py S1 `` |
| S2 | drawn questions, all methods, coarse grids, published library | 24.3 | `` cd code; python3 run_job.py short.py S2 `` |
| S3 | counts for uncertain tables, rules in pairs, tests | 26.5 | `` cd code; python3 run_job.py short.py S3 `` |
| R1 | amounts of 5 to 35 percent of a metal, the prefix search with the corner test, paired trees, memory, a written list | 21.8 | `` cd code; python3 run_job.py range.py R1 `` |
| R2 | paired trees on the selective counts, all amounts and the usual range | 5.7 | `` cd code; python3 run_job.py trees.py R2 `` |
| F2 | every query with a limit on the entropy once more, all methods side by side: the prefix search now tests the entropy too | 25.9 | `` cd code; MAT_ANY_CPU=1 python3 run_job.py entropy.py F2 `` |
| F3 | the 17 other drawn queries on 127 billion alloys, with the paired trees | 17.8 | `` cd code; MAT_ANY_CPU=1 python3 run_job.py entropy.py F3 `` |
| S4 | the designer's query on all 2.48 trillion alloys, counted by a program that shares no code with the search | 5.4 | `` cd code; cp ../recounts/full_recount.cpp ../recounts/full_tables.py .; python3 run_job.py full_check.py RECOUNT `` |
| S5 | one complete scan of the main library for the same query | 6.9 | `` cd code; cp ../recounts/full_recount.cpp ../recounts/full_tables.py .; python3 run_job.py full_check.py SCAN `` |
| P | the counts once more with margins against rounding that a proof covers; on the main library the four selective queries and their certain alloys by a second program, the rule on Omega and size by a complete scan | 51.9 | `` cd code; python3 run_job.py proved.py P `` |
| 47 | two rules under a change of the table of radii, ten sizes of the error | 28.4 | `` cd code; python3 run_job.py two_tables.py FULL `` |
| F1 | first trial of the test on the entropy, before F2: six queries on 14 metals, one thread of another machine (Intel Xeon, 2.1 GHz) | 1.0 | `` cd code; python3 -B prefix_entropy.py ../entropy_test `` |
