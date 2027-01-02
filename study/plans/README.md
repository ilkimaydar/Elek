# Plans, each fixed before the run that it governs
| file | governs |
|---|---|
| `PLAN_pilot.md`, `PLAN_HASH.txt` | the pilot (run MAT-33 on Colab): first times, bounds on random boxes, the target that was missed |
| `PLAN_MAT_R4.md` | all later runs: hypotheses, limits, rules for the drawn queries; Addendum 1 on limits with a logarithm |
| `PLAN_MAT_S.md` | Addendum 2: the runs behind the tables of our experiments (MAT-S0 to MAT-S3), what each may carry, and what is printed if a limit is missed |
| `PLAN_MAT_S4.md` | Addendum 3: two further checks at full size (MAT-S4 a separate count of the designer's query on the whole main library, MAT-S5 one complete scan) |
| `PLAN_F2.md`, `PLAN_HASH_F2.txt` | the runs F2 and F3: every query with a limit on the entropy once more, with the prefix search that tests the entropy too, and the paired trees on the drawn queries |
| `PLAN_P.md`, `HASHES_P.txt` | the run P: margins against rounding that a proof covers, and counts of the main library by other methods |
| `PLAN_MAT-47.md`, `PLAN_MAT-48.md` | the change of the table of radii; the baselines of the separate baseline session |
| `PLAN_U.md` | the later runs U1 to U4 on a second machine (a cleaned copy; U4 was not run) |
| `JOB_HASH_MAT_S.txt`, `JOB_HASH_MAT_S4.txt` | SHA-256 of every program and plan at the moment of filing |

The files name the steps of the work: design, writing, design review, checks of the proofs, citation check, data, prior art, and a second set of baselines. They were separate passes of the AI system that did the work. Where a plan calls a program or a set of baselines "independent", it means a separate program or pass of that system, not one of another party. MAT-xx are run numbers.
