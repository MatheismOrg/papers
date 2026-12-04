T180: the satellite-contamination allowance calibrated on Brouwer et al.'s own mock test, and the lensing comparisons redone
Follow-up after publication (SA73, 4 December 2026; plan 15:42 PST, results 15:42 PST; written 15:43 PST). Not in the paper.
Plan: PROTOCOL_T180.txt, SHA-256 11db5f0bad5d53bd0050defde1ca3e3124c03e886ca811986200fbe9917d51b7. Script mice180.py,
res180.json. Published masses.

External facts (Brouwer et al. 2021, read in their text): false positives are under 20 percent of the isolated sample
(magnitude-limit test); in the MICE mock the isolated sample selected with KiDS-like errors carries about 30 percent more
signal than truly isolated galaxies beyond 0.3 Mpc and agrees inside. Kept: grid points whose NFW-host signal, relative to
standard halos on the four stellar-mass stacks (all 15 bins), adds at most 10 percent inside 0.3 Mpc and 15 to 45
percent between 0.3 and 1.0 Mpc. 27 of the 168 points with f above 0 pass (listed in res180.json): low host masses with
wide offsets or small shares, e.g. f 0.075 to 0.175 with log M 12.5 and offsets to r200, or f 0.025 with log M 13 to 14.

Marginal -2 ln L over the kept points (the 21 f = 0 points kept, as in T164's grid; f above 0 only in brackets):
                       stellar-mass stacks       type stacks: late (blue+disc), early (red+bulge), sum
  STASH                56.7 (55.6)               49.4, 13.6, 63.1   (51.7, 12.1, 63.7)
  STASH-2              59.8 (58.7)               34.2, 13.6, 47.8   (33.2, 12.1, 45.3)
  MOND                 60.6 (59.5)               25.8, 53.9, 79.6   (29.1, 51.6, 80.7)
  standard halos       103.3 (103.2)             129.0, 15.9, 144.9 (137.2, 16.4, 153.6)
Marks: (1) at least 10 points with f above 0 pass: met (27). (2) stellar-mass stacks, STASH below MOND by at least 2: met
(3.9). (3) type stacks, STASH-2 within 4 of MOND: NOT met (STASH-2 lower by 31.8).

Reading: the allowance that rescued MOND's early types in T179 (large shares around massive hosts) adds too much signal
inside 0.3 Mpc to match the mock, so it is excluded here. With the mock-calibrated allowance STASH leads MOND by about 4
on the stellar-mass stacks and STASH-2 is clearly best by type; standard halos stay last. The lensing ranking therefore
depends on the allowance: none (paper): STASH ahead; flat up to 20 percent (T164, T179): no clear winner among STASH,
STASH-2 and MOND; mock-calibrated (here): STASH and STASH-2 ahead. Caveat: the calibration uses a standard
cold-dark-matter mock; the same points' hosts are given MOND's phantom mass for MOND.
