A19, 1 December 2026: the 16 early types by radius, and an equal mix of the formula's halo with the standard halo
(Section 6.3 of the paper). A look after the results were known, under no protocol. Nothing here is adopted.

pred88.py          Each model's predicted acceleration at the 32 points of the 16 early types: the final formula on all
                   data with the frozen coefficients, and standard halos and MOND's relation as in Table 8 (compare46.py).
                   Run from one_formula/ in a run tree (see ../README.md, "Run it"), once per model, each in its own process:
                   PYTHONPATH=. python3 t88_early_types/pred88.py A19
                   PYTHONPATH=. python3 t88_early_types/pred88.py MOSTER
blend88.py         Reads those files: python3 t88_early_types/blend88.py
res88_blend.json   Its output.
                   All points: formula 0.1851 dex (0.1852 held out, Table 8), standard halos 0.1818, MOND 0.1823.
                   Inner points (median 0.28 effective radii): 0.2205, 0.2211, 0.2220; the formula's and the standard
                   halo's errors there correlate at 0.99999.
                   Outer H I points (median 8.2 effective radii): 0.1410, 0.1312, 0.1311; mean of log(observed/predicted)
                   -0.066, -0.005, -0.028, so the formula predicts 0.07 dex too much there on average.
                   Equal mix of the two halos: 0.1810, below both accounts; interval of the difference from standard
                   halos -0.0076 to +0.0047 dex (paired bootstrap of galaxies). With the weight chosen on the other 15
                   galaxies for each galaxy in turn: 0.1825, above both. The mix is lower than both on 1 of 16 galaxies.
