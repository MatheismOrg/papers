A19, 1 December 2026: 17 early types outside the benchmark, at five half-light radii (Section 6.3 and Note S8 of the paper).
A check made after the results were known, under no protocol of the paper.

sluggs_inputs.csv   32 galaxies of the SLUGGS survey: half-light radius (kpc), log stellar mass (Kroupa IMF), Sersic index,
                    morphology and central dispersion from Table 1 of Alabi et al. (2017, MNRAS 468, 3949), the total mass
                    inside 5 R_e for isotropic orbits with its error and the radius reached by the tracers (in R_e) from
                    their Table 2, and sigma_e from Table 1 of Cappellari et al. (2013, MNRAS 432, 1709) where given.
                    The table was extracted by a second analysis working apart from the one that built the formula, which
                    also wrote the rules below before scoring; the rows of NGC 821, 3377, 4494 and 7457 were checked here
                    against the source.
sluggs97.py         The rules and the scores, recomputed here from that table (the two computations agree to four decimals).
                    Run from one_formula/ in a run tree (see ../README.md, "Run it"):
                    python3 -I t97_sluggs/sluggs97.py t97_sluggs/sluggs_inputs.csv t97_sluggs/res97_sluggs.json
res97_sluggs.json   Its output. 17 galaxies pass the rules (E, S0 or E/S0; a mass at 5 R_e within the tracers; a sigma_e;
                    in no A19 sample; NGC 720 and NGC 4474 left out because their rows were seen while the table was read).
                    Error in log acceleration at 5 R_e: formula 0.185 dex (mean -0.003), standard halos 0.208 (+0.015),
                    MOND's relation 0.218 (-0.091), stars alone 0.509 (-0.434). Formula minus standard halos -0.023
                    (interval -0.046 to +0.005), minus MOND -0.033 (-0.095 to +0.022); closer on 10 of 17 against each.
                    An equal mix of the formula's halo and the standard halo (Section 6.3) scores 0.195 dex here, above
                    the formula's 0.185 (formula minus mix -0.010, interval -0.021 to +0.006).
