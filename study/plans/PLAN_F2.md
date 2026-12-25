# PLAN_F2: the prefix search with a test of the entropy (jobs MAT-F2_entropy_rival and MAT-F3_drawn_trees)
Written on 25 December 2026 before the jobs were filed; the hash in PLAN_HASH_F2.txt belongs to the file as it was then. Names of our working steps and remarks on our text were left out here later. The plans of S0 to S3, R1 and R2 stay as they are.

## 1. Why
The prefix search of all runs so far gives a pair of amounts up when the best rest misses a limit on a mean or on a ratio of sums. The entropy is a sum as well, but it was checked on complete alloys only, which makes this baseline weaker than it has to be. MAT-F1 tried the missing test once, on 14 metals, with one thread of another machine: the prefix search then beats our search on the control for high entropy, and the design step on drawn query 10 falls from 44 to 19. The printed speedups must be those against the stronger form.

## 2. Program
cj.hpp of S1 to R2 (48183c0a...) with four changed lines: for every pair of left amounts the largest entropy that the rest can still add is computed once per right pair of metals, and the pair is given up when the sum misses the limit. The test costs one vector comparison per sixteen pairs. It works in the prefix search, in the prefix search with the corner test, and in our search where a set of metals is tested whole (steps of five percent). The box search, the scan and the paired trees are unchanged; the paired trees bound the entropy already. CJ_NOENT=1 gives the old form. Questions, query builder, seed of the drawn queries, settings of all methods: unchanged. test_entropy.py compares all forms with a plain listing on random small libraries (150 cases, 2,100 checks, none wrong, before this plan was written).

## 3. Runs, eight threads, alone on the machine
Machine: the job stops at once if the processor is not the AMD EPYC 7B12 of all printed times. Methods of one query run in turn; a second and a third run only where the first took less than 12 s (main library), 2 s (14 metals, one percent) or 3 s (elsewhere); median. All counts must agree between the methods and with the counts of S1, S2 and R1; one difference stops the use of the job.

**MAT-F2** (`python3 -B -u run_job.py entropy.py F2`, at most 54 minutes), in this order:
1. the eleven drawn queries with a limit on the entropy, 23 metals, all amounts: ours, prefix search, prefix search with corner test, paired trees;
2. main library, the six selective queries: the same four methods (no trees for the best 100). Three of them have a limit on the entropy; the others run too, so that these rows of the main table come from one session;
3. main library, the control for high entropy: ours, prefix search, paired trees;
4. small library, the five queries of our own with a limit on the entropy: all methods, old forms, plain intervals; the same five with 5 to 35 percent of each metal;
5. 40 metals with 5 to 35 percent: the six selective queries, four methods;
6. the eleven drawn queries with 5 to 35 percent: ours, prefix, corner, prefix old;
7. the four selective or broad queries with a limit on the entropy on the coarse grids and with four metals per alloy, ours, prefix, scan, old forms; the three selective ones on 23 metals;
8. the eleven drawn queries once more with the old form of the prefix search.

**MAT-F3** (`... entropy.py F3`, at most 29 minutes): the 17 other drawn queries on 23 metals: ours, prefix, corner, paired trees. Their prefix search does not change. The job asks whether the paired trees, which never ran on these queries, are the stronger baseline there.

## 4. Seen before writing
All results of S0 to R2 and MAT-F1; the new form on 14 metals with one thread of a shared machine (high entropy, light bcc, drawn 10), and a run of the driver on tiny libraries.

## 5. What I expect
- Drawn queries, 23 metals: the prefix search gains up to a factor of two and a half where the limit is 1.5 or 1.35 R, nothing at 7 J/(mol K). Largest speedup over the prefix search 41 before, 15 to 30 now. The paired trees beat the prefix search on some of the narrow queries.
- Main library: light bcc 112 s before, 70 to 100 s now; the trees stay the best baseline there. Control: prefix search and trees 100 to 160 s, ours 110 to 140 s, so no lead.
- 5 to 35 percent: every alloy of five metals has an entropy of at least 1.356 R there, so only the limit of 1.5 R can prune, and the counts of who is faster change by at most two queries.
- Steps of five percent: differences below 30 percent.

## 6. What is printed, fixed now
1. **The prefix search that we report is the form with the test.** Every speedup of a query with a limit on the entropy, in every table, figure and sentence, is taken against it. The old form is mentioned once, with what the test changes.
2. A row of a table is taken from the newest session that measured it with all methods that the row shows. Speedup: best baseline of that session over ours of that session.
3. Drawn queries on 23 metals: if the paired trees ran on all 28 (F2 and F3 complete), the speedup is taken against the better of prefix search and paired trees, and the 17 rows of F3 replace the old ones. If F3 is missing or incomplete, the 17 rows stay, the trees are shown only for the eleven, and the text says that they did not run on the others.
4. "Faster in all 28 queries": stays only if our search beats every baseline of the table on all 28; otherwise the number of queries is printed.
5. "At least ten times as fast as the best baseline" (six selective queries, main library): the smallest speedup of this job, rounded down.
6. Usual range: number of the 28 queries on which our search beats the prefix search and the corner test, counted anew. The advice (prefix search with the corner test) stays unless our search wins more than half against the corner test.
7. Controls: if a baseline is faster on the main library or on the small one, the text says so by name.
8. The fitted line: the verdict of the test fixed before S2 stays what it was (6.9, needed 7, missed). The line of the figure is fitted to the new speedups, and its value at one alloy in a thousand is printed beside the old one.
9. If the median of our own times on the six selective queries differs from S1 by more than 15 percent, the text says that the sessions differ.
