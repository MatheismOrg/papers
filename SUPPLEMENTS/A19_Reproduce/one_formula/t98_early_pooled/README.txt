A19, 1 December 2026: all 33 early types scored in the paper taken together (Section 6.3 and Note S8).
A summary computed after the results were known, under no protocol.

pooled33.py          The 16 early types of the benchmark (two points each) and the 17 outside it at five half-light radii,
                     each galaxy weighing equally. Run from one_formula/ in a run tree, after the scripts it reads from:
                     PYTHONPATH=. python3 t88_early_types/pred88.py A19
                     PYTHONPATH=. python3 t88_early_types/pred88.py MOSTER
                     python3 -I t97_sluggs/sluggs97.py t97_sluggs/sluggs_inputs.csv t97_sluggs/res97_sluggs.json
                     python3 t98_early_pooled/pooled33.py
res98_pooled33.json  Its output: formula 0.1851 dex, standard halos 0.1958, MOND's relation 0.2017. Formula minus standard
                     halos -0.0108 (interval -0.0270 to +0.0054), minus MOND -0.0167 (-0.0501 to +0.0141); the formula has the
                     lower error on 16 and 15 of the 33 galaxies. On the benchmark's 16 alone the order is the reverse by
                     0.003 dex (0.1851 against 0.1818 and 0.1823), and on the 17 outside it 0.1850 against 0.2081 and 0.2185.
