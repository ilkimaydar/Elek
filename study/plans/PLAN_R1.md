# PLAN_R1: runs after a blind reader, one Colab job, MAT-R1_range_corner
Written by the writing step before the job was filed; the hash stands in STATUS.md. The plan of the short set (PLAN_MAT_S.md) stays as it is, and no number of S0 to S3 is replaced.

## 1. Questions
- **B2** What do the boxes add to the corner test? The corner test (Section 5.2 of the manuscript) is one added line in the prefix search. The manuscript never timed it alone at steps of one percent.
- **B1** What is left of the speedup when every metal holds 5 to 35 percent, the usual range of high-entropy alloys? The main library allows 1 to 96 percent, and 85 percent of its alloys lie outside of the usual range.
- **B6** In how many sets of metals does the designer's query have an answer, and what are the best 100 alloys in the usual range?
- **B9** Prefix search on seven metals. **B7** Time to write a list. **B3** Paired trees on the main library, with a time limit.

## 2. Program and commands
Frozen engine cj.hpp 48183c0a..., main.cpp 0ecac292..., questions.py 20348ab0... (all as in S1 and S2), query builder with the repair of 12:15Z (9c3a31ec..., equal files for every query used here). New: the driver range.py and the counter persets.cpp, which loops over the sets of metals and calls the unchanged functions of the engine.
One command, eight threads, alone on the machine: `python3 -B -u run_job.py range.py R1`; it stops itself after 1,410 s, and the notebook after 26 minutes.

| Method | Command |
|---|---|
| our search | `cj ours q.txt 8 0` |
| prefix search | `cj kprefix q.txt 8 0` |
| prefix search with corner test | `CJ_SETPTS=1e12 cj sets q.txt 8 0` (every set of metals tested whole, no box) |
| paired trees | `cj moore q.txt 8 32 3 0.3 75` (limit 75 s) |
| list | `CJ_PRINT=3000000 cj ours q.txt 8 0 1 > list.json` |
| answers per set of metals | `persets q.txt 8 file` |

Order, most important first; what does not fit is named in "skipped":
1. small library (14 metals, 1 to 96 percent), 20 queries of the manuscript, three methods, three runs;
2. 40 metals with 5 to 35 percent of each (364 billion alloys): four selective counts and two best-100 queries, then Omega with size and fcc, Omega with size; three methods;
3. main library: the same six selective queries, our search and the corner test; the prefix search again on two of them, to compare this machine with that of S1;
4. sets of metals with an answer, best 100 of the designer's query, in both ranges;
5. peak memory (five runs of their own, no time is taken from them);
6. seven of 15 metals, 5 to 35 percent: designer's query, three methods, one run;
7. narrow window on the main library as a list written to a file, three runs, whole process timed, bytes and rows counted;
8. paired trees on the main library: designer's query and light bcc alloys, 75 s each;
9. the 28 drawn queries of the manuscript (same seed, 450180062) on the 23 metals with 5 to 35 percent of each (18.6 billion alloys), three methods. Nobody chose these queries;
10. small library with 5 to 35 percent of each metal (1.1 billion alloys), 20 queries, three methods;
11. the 28 drawn queries on the library of the manuscript (127 billion alloys) with the corner test beside our search;
12. more broad rules with 40 metals and 5 to 35 percent.
A second and a third run only where the first took less than 2.5 s (part 3: 6 s; parts 9 and 11: 1 s); median. Counts of one query must agree between all methods and with S1, S2 and S3; one difference stops the use of all counts.

## 3. What is read off
Wall-clock seconds, processor seconds, counts. Ratios only between runs of this job. "Speedup over the prefix search" = prefix / ours, "factor of the boxes" = corner / ours. Groups: selective = the seven (six at 40 metals) of the manuscript, broad = its nine published rules, controls apart; geometric means over the queries of a group; for the drawn queries median, smallest, largest, and in how many our search is the faster one.

## 4. Seen before writing
The blind reader's runs on one thread of another machine (a file of ours, section 4), all results of S0 to S3, and a run of this driver on tiny libraries (no time of it is used).

## 5. What I expect
- Factor of the boxes, small library: 5 to 18 on selective queries, 1.5 to 4 on broad ones. Main library, selective: 5 to 20.
- Usual range, 40 metals, selective: 5 to 18 over the prefix search and 1 to 3 over the corner test. Broad: 1.5 to 4 over the prefix search, and the corner test alone is faster than our search.
- Usual range, 14 metals: 1.5 to 11 over the prefix search; the corner test alone is faster on most queries.
- Seven metals: the prefix search takes two to four times as long as our search. List: a few seconds, mostly writing. Paired trees: slower than our search; on the designer's query they may beat the prefix search.

## 6. What each outcome means for the manuscript, fixed now
- **Title.** It speaks of trillions of compositions that are screened exactly and not listed. The library with 2.48 trillion alloys and its times stay true whatever comes out here. The title stays, but Sections 1 and 3 say that 15 percent of this library lie in the usual range. If the factor of the boxes on the main library has a geometric mean below 1.5 (six selective queries), the manuscript names the corner test as its method and the abstract does the same.
- **Abstract, introduction, conclusion.** That the speedup shrinks when every metal holds at least five percent is said in all three in any case. The introduction gives the speedup in the usual range as a number.
- **Which method is named for the usual range** (abstract, Section 7, conclusion), by the geometric mean of corner / ours, separately for 40 metals selective, 40 metals broad, 14 metals, and the drawn queries on 23 metals: at least 1.25: our search; from 0.8 to 1.25: no clear difference, the simpler corner test is enough; below 0.8: the prefix search with the corner test is the better choice, and the manuscript says so by name.
- **"The faster one in all 28 drawn queries"** stays for the library of the manuscript and the prefix search. Beside it stands in how many of the 28 our search is the faster one with 5 to 35 percent of each metal, against both the prefix search and the corner test.
- **Table of running times.** The corner test becomes a column. The column "Speedup" stays the time of the best published baseline over ours.
- **Seven metals:** the speedup is printed, also if it is below one. **List:** the time is printed beside the count. **Paired trees:** if they finish and need less wall-clock time than the prefix search on a query, the speedup of this query is taken against them; if they need less processor time than our search, the manuscript says so where it speaks of scale. A run that the limit cuts is a lower limit.
- **Machine.** If the processor is not the AMD EPYC 7B12 of S1, or if our search on the main library differs from S1 by more than 15 percent in the median, the manuscript forms ratios only within this job and says that the two runs came from different machines.
- A part that does not fit into the time is not announced.
