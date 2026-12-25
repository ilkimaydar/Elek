# Data sources, checksums and licences

`data/data_files.csv` lists every file with its size in bytes and its SHA-256 as our runs read it. The programs test the checksum of the element tables at every run.

| set in our experiments | source | what is used | licence | cite |
|---|---|---|---|---|
| Tables of the elements: radii, melting temperatures, molar masses, molar volumes, electronegativities, supply index, group | Python package matminer 0.10.1 on PyPI, folder `magpie_elementdata` | seven tables, all digits as published; the values of the 40 metals stand in `data/elements_40.csv` | BSD-style licence of matminer (Lawrence Berkeley National Laboratory) | L. Ward et al., Computational Materials Science 152, 60-69, 2018, doi 10.1016/j.commatsci.2018.05.018; radii: D. B. Miracle et al., International Materials Reviews 55(4), 218-256, 2010, doi 10.1179/095066010X12646898728200 |
| Enthalpies of mixing of pairs of metals | the same package, `MiedemaLiquidDeltaHf.tsv` | 780 pairs of the 40 metals, `data/pair_enthalpies_40.csv` | as above | A. Takeuchi and A. Inoue, Materials Transactions 46(12), 2817-2829, 2005, doi 10.2320/matertrans.46.2817 |
| Second table of atomic radii | S. Guo and C. T. Liu, Progress in Natural Science: Materials International 21(6), 433-446, 2011, Table 1 | 15 values, typed from the article and read twice, `data/guo_liu_2011_radii.csv` | facts from a table | doi 10.1016/S1002-0071(12)60080-X |
| Known alloys | data set of multi-principal element alloys, github.com/CitrineInformatics/MPEA_dataset | 1,545 records | article CC BY 4.0, repository Apache 2.0 | C. K. H. Borg et al., Scientific Data 7, 430, 2020, doi 10.1038/s41597-020-00768-9 |
| Grids with calculated phases | T. P. C. Klaver, D. Simonovic, M. H. F. Sluiter, Entropy 20(12), 911, 2018, supplement | 2,672,264 alloys with their phases at 800 K | CC BY 4.0 | doi 10.3390/e20120911 |
| Published library of six-metal alloys | Huang et al., Nature Communications, 2026, doi 10.1038/s41467-026-78223-3 | only its rule (six of 15 metals, 5 to 35 percent each, steps of one percent); no file of the library is used | - | the article |

The libraries of the manuscript are not data files: `code/questions.py` holds the rule of each one (pool, metals per alloy, steps, smallest and largest amount). The pools of 10 to 33 metals are the first metals of one random order of the 40 (seed 2026).
