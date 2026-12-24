# PLAN_R2: a small job that completes MAT-R1, MAT-R2_trees
Written by the writing step after MAT-R1 was read and before this job was filed. Program, builder and setting of every method as in PLAN_R1.md (engine 48183c0a...); new driver trees.py, made from range.py.

**Seen before writing:** all of MAT-R1. There the paired trees finished on the main library and were faster than the prefix search on both queries that they got (designer's query 45.9 s, light bcc alloys 53.1 s). The speedup of the manuscript is taken against the best baseline, so the trees must also get the other two selective counts, and the usual range.

**Runs, in this order**, alone on the machine with eight threads, at most 14 minutes: (1) main library, light fcc alloys and narrow window: our search (three runs) and the paired trees (one run, limit 120 s). (2) 40 metals with 5 to 35 percent of each: the four selective counts by our search, the corner test and the paired trees (limit 60 s). (3) With the time that is left: four more broad rules in the usual range, our search and the corner test.
Command: `python3 -B -u run_job.py trees.py R2`.

**What I expect:** main library, 30 to 60 s for the trees, faster than the prefix search on light fcc alloys (31 s in R1) or not, and slower on the narrow window (23 s); usual range, 5 to 30 s, slower than the corner test.

**What it means:** the speedup of a query is the time of the fastest of prefix search, scan and paired trees over ours; the trees do not answer queries for the best k. A run that its limit cuts is a lower limit and is printed as such. If the trees beat our search anywhere, the manuscript says so. Nothing else in the text depends on this job; if it is not back at the last build, the text says for which queries the trees ran.
