T172: the standard halos' own stellar-mass scale, built galaxy by galaxy, and the KiDS standard-halo score on it
Follow-up after publication (SA73, 4 December 2026; plan 15:19 PST, results 15:20 PST; written 15:20 PST). Not in the paper.
Plan: PROTOCOL_T172.txt, SHA-256 eaec618b70c15dac4d5aa6451afc0742ba54bd380a852b6f841f7a7fa335dceb, hashed before any
magnitude was fetched.

Data: SDSS DR17 SpecObj joined to PhotoObj (petroMag_r, modelMag_r) with MPA-JHU masses in the three GAMA fields
(fetch172.py; 1.2 MB, cloud only); KiDS-bright, GaaP and GAMA files as T170. match172.py: 8,716 galaxies (red 3,463,
blue 5,253). Moster-scale mass = log M_VAGC + 0.4 (petroMag_r - modelMag_r).

Model minus Petrosian, 0.4 (petroMag_r - modelMag_r), median by mass: red +0.029, +0.032, +0.030, +0.026, +0.048 dex
(10.4 to 11.7); blue +0.009 to +0.055. Red galaxies above 10^11: median +0.0296 (1,872 galaxies). So model magnitudes add
only about 7 percent to big red galaxies here, not the 0.1 dex assumed in T171.
KiDS minus Moster scale: red +0.14, +0.06, -0.03, -0.10, -0.10; blue +0.01, -0.01, -0.01, -0.08, -0.11 (dex).

Standard halos, halo inputs on the Moster scale, baryons as published (score172.py, res172.json; weighted mean shifts
-0.028, -0.049, -0.040, -0.004 dex):  f = 0: 104.2;  best with contamination 99.3;  marginal 102.5.
Published: 103.6 / 104.9. On the VAGC scale (T170): 87.5 / 77.9. T171's stand-ins (128, 161) are superseded.
Marks: (1) red model-minus-Petrosian above 10^11 between 0.03 and 0.15: NOT met (0.0296). (2) standard halos at least 20
above STASH's 67.3: met (104.2). (3) within 20 of T171's middle stand-in 128.1: NOT met.

Reading: with each recipe on the scale it was built on, the KiDS scores are STASH 67 (its switch-over scale, T170),
MOND 89 (published baryons) and standard halos 104 (the Moster scale): the paper's order and its standard-halo number
stand, and STASH's own number rises by about 4. With the shared contamination allowance: STASH-2 47, STASH 50, MOND 55,
standard halos 103. The T169 to T171 readings about the standard halos are all superseded by this one.
