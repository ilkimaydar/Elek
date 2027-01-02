# Plan of the later runs U1 to U4

This is a cleaned copy of the plan written before these runs (1 January 2027). Paths and the machine's job queue were taken out, folder names are those of this repository, and wording about the manuscript's text was shortened. Hypotheses, measures and criteria are unchanged.

Machine: 2 virtual processors, Intel Xeon 2.3 GHz with AVX-512, 7 GB, shared with other jobs. Programs in `../code/upgrade/`, results in `../results/U*`. The engine `cj.hpp` is the frozen one of the first session (`../code/first_session/cj.hpp`). Data: element tables of matminer 0.10.1.
Seen before this plan: one calibration of the designer's query (our search and the corner test, libraries of 14 and 40 metals).
A fixed criterion is not changed after results are seen. Every run is reported.

## U1. An SQL database engine that computes every row (DuckDB 2.0.1, PyPI, MIT licence)
Question: can a database engine answer the queries from the tables of the elements, and how long does it take?
Run: the selective queries of our own without a ranking, on 14 metals in steps of two percent (424 million alloys); the designer's query also in steps of one percent (7.5 billion) if it ends within 900 s. DuckDB gets 2 threads, 2 GB, the tables joined in advance (one row per set of metals with its values, one row per grid point of amounts with the entropy), and the limits written as whole-number sums. Two forms of the query are tried (one flat WHERE; cheap sum limits in a subquery first) and the faster one is kept. Ours, corner test, prefix search and scan run on the same machine with 2 threads. Measures: count, wall-clock, processor time, peak memory.
Criterion: counts must be equal. The conclusion that an SQL engine is no substitute for selective queries is drawn only if our search is at least 10 times as fast in wall-clock time on every one of these queries; below 3 times on any of them, the engine counts as a practical alternative at that size.

## U2. The drawn queries on a second processor
Question: does the order of the methods on queries that nobody chose hold on another type of processor?
Run: the 28 drawn queries (seed 450180061) and the seven selective queries of our own on 23 metals in steps of one percent (127 billion alloys); our search, the prefix search and the corner test, 2 threads, OMP_WAIT_POLICY=passive, one run each, methods interleaved query by query, limit 900 s.
Measures: processor seconds (primary, because the machine is shared), wall-clock (secondary), speedup = prefix search over ours, geometric mean with a 95 percent percentile bootstrap over queries (10,000 resamples, seed 1). Counts must equal the stored ones.
Criterion: the claim that our search is the fastest on each of the 28 drawn queries holds on this machine if the speedup in processor time is above 1 on all 28; otherwise the number lost is named.

## U3. Sensitivity of the answers to the limits of the rules
Question: how much do the counts move when a limit moves within the values that the literature or an error allows, against the move from another table of radii?
Run: the designer's query on the main library (2,476,989,523,008 alloys), one limit moved at a time: Omega {1.0, 1.2}; mismatch {6.2, 6.5, 7.0} percent; electron count {<6.8, <=6.87, <7.0}; density {<8.5, <9.5}; melting temperature {>=2173, >=2223, >=2323, >=2373} K; supply index {<=4000, <=5000}. And the rule on Omega and size on the library of Huang et al. (53,867,048,235 alloys) with mismatch {6.2, 6.5, 6.6, 7.0} and Omega {1.0, 1.1, 1.2}. Our search only; counts only, no time is used.
Descriptive; no claim depends on the direction. A limit of a mean moved by a is also the set of certain (tightened) or possible (loosened) alloys when every element value errs by at most a.

## U4. A general interval solver (RealPaver, source from github.com/realpaver/realpaver)
Question: how long does a general solver for all solutions take for one set of five metals, beside CP-SAT and our search?
Run: the query for light bcc alloys on Mo, Nb, Ti, V, Zr in steps of two percent (1,540 answers), one thread, limit 600 s. If it does not build or cannot state the query within 45 minutes of work, it stays "not run". Reported whatever it is; RealPaver works with real arithmetic, so its result counts only if it returns the same alloys.
Outcome: U4 was not run.

## Addendum 2027-01-01T15:17Z, before run U3 started
U3 also counts the designer's query with all melting temperatures lowered and raised by 100 K (every limit that uses them asks for a high mean, so these are the certain and the possible alloys under such errors), alone and together with errors of 2 pm in the radii and 5 kJ/mol in the pair enthalpies. Descriptive, as the rest of U3.

## Addendum 2027-01-01T16:38Z, after U3, before run U3b
Four counts of U3 are to be quoted (certain answers with melting temperatures within 100 K; certain answers with all three errors; size mismatch at most 6.2 and 7.0 percent). So far only our search has counted them. U3b counts the same four query files with the prefix search, which uses no bound over boxes, 2 threads, limit 900 s each. It changes no criterion.
Rule: a count that differs is reported and not quoted until the difference is explained; a run that does not finish leaves the count marked as from our search alone.
