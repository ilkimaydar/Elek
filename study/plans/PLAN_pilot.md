# PLAN of the MAT pilot, version 3 (hashed before the Colab run; the local part ran under version 2)

Change against version 2: the engine was repaired after the proof check found a 32-bit overflow for spread limits on properties with large integers. Queries, libraries, methods and limits are unchanged. None of the pilot queries is affected: the repaired engine gives the same counts in 124 of 124 cells of the local pilot that were run again. The correctness part now uses the stronger random test (all properties, limits hit exactly, refusals).

Change against version 1, which never ran: entropy and Omega got first-order exact bounds after a separate test of the bounds (decide_test.cpp) showed the old ones to be loose; the machine is very busy, so the local pilot keeps only what fits, and the complete table runs in Colab (notebook MAT-01) under the same limits.

Question: does the join of partial compositions answer conjunctive screening queries exactly and with far less work than enumeration, and from which library size on?
Everything not listed here (runs named add3n, light_strict, ER*, seeds 1 to 8 of the agreement test) was development and is not evidence.

Local part: libraries P10, P23, P40, G20, G50, G100, B100 with the queries Q12, Q13, Q16, C1 to C6, T1, T2; kdjoin on P10 and P23 only. Colab part: everything below.

Libraries: five components unless noted; pools are the first E elements of one fixed random order of 40 metals (seed 2026).
 growing pool, 5 at.% grid: E = 10, 15, 23, 33, 40; growing grid, E = 14: N = 20, 50, 100; four components E = 40, N = 100; large: E = 40, N = 50 (1.39e11) and N = 100 (2.48e12).
Queries: pilot_defs.py: nine published rules, six campaigns with 2 to 8 limits, two top-100 queries. Element data: matminer 0.10.1 tables, values rounded as in mkquery.py.
Methods: join (ours), boxes (box splitting for every element set by itself), prefix (enumeration with suffix bounds), enum (vectorised enumeration), kdjoin (k-d-tree range join of the two partial tables, linear limits in the tree, the rest tested per match).
 enum on all libraries up to 1.43e10; kdjoin on libraries up to 1.3e8 for all queries and on P33 for the campaigns; on the two large libraries only join, and only the campaigns and top-100 queries (the wide rules go to Colab).
Metric: process CPU seconds, one thread, because the machine is shared; median of three runs for libraries below 2e8, one run otherwise. Also: share of candidates evaluated one by one, box steps, answers.
Correctness: every method must return the same count (top-100: the same 100 values) in every cell of the design; an independent program (tests/recount.c, physical units, double arithmetic, no shared code) recounts at least four of the queries on libraries between 7e6 and 1.1e9.

What counts as success or failure, fixed now:
 H1 exactness: zero disagreements. Any disagreement stops the pilot.
 H2 speed: on G100 and F4 the median ratio enum/join over the queries with selectivity below 1e-3 is at least 50. Below 10 is a failure of the direction.
 H3 scaling: along G20, G50, G100 the CPU time of join grows with exponent at most 0.7 in the library size (median over the campaigns), that of enum with about 1.
 H4 honest loss: enum or prefix is expected to win at 1e6 to 1e7 candidates; the crossover is reported.
 H5 size: every campaign and top-100 query on 2.48e12 candidates takes at most 60 CPU s and evaluates less than 1 percent of the library one by one.
 H6 what the join adds: at least 1.5 times faster than boxes (median over campaigns) on P40; if not, the join is reported as a refinement and not as the main idea.
 H7 database baseline: join at least 5 times faster than kdjoin (median over the queries with a non-additive limit) on P23.
Decision: go if H1, H2 and H5 hold. If H2 fails, use the fallback of DIRECTIONS.md.
Not tested here: wall-clock time on an idle machine, several threads, GPU enumeration, DuckDB (all in Colab).
