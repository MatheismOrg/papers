T198 (session SA73, 4 December 2026, written at 16:55 PST): forecast 3 on the 12 X-COP clusters.

Plan: PROTOCOL_T198.txt (sha256 7b5f9fb9d6239329326266d147fe398fad6ac17bb518a1895d9f038bd345bdc0, 16:50 PST) and
PROTOCOL_T198_ADDENDUM.txt (f9b850f65349dc4f1c2244a2d268a9610afd9d4d2858e454e5fac1ac7bdbbb1c, 16:52 PST, written after
the SDSS candidates showed broken photometry of the central cD galaxies and before any acceleration was computed:
brightest galaxies from 2MASS K instead, M/L_K 0.8, checks 0.6 and 1.0).

Data: Ettori et al. (2019) Table 1 (NFW fits to the total field: c200, M200, R200; M500; M inside 0.5 Mpc); Eckert et al.
(2019) Table 2 (f_gas,500); Ghirardini et al. (2019) Table 1 (centres) and Table 5 (stacked density profile); 2MASS XSC
(brightest K-band galaxy within 100 kpc: K.ext, Kr.eff). Files: tables198.py -> *_tables.json; fetch198.py ->
sdss198.json (not used for masses, see addendum); fetch198b.py -> xsc198.json; score198.py -> res198.json.

Results (48 points, 4 per cluster at 100, 200, 400, 600 kpc; offset = mean of log g_obs/g_pred; error = rms):
  reading                               formula offset, error    standard halos     MOND's relation    mark
  primary (M/L_K 0.8, gas counted)      -0.039, 0.133            -0.037, 0.133      +0.446, 0.467      NOT DECIDED
  check M/L_K 0.6                       -0.023, 0.130            -0.021, 0.130      +0.457, 0.478      (holds)
  check M/L_K 1.0                       -0.054, 0.138            -0.052, 0.137      +0.437, 0.457      (not decided)
  check gas left out                    +0.000, 0.134            +0.002, 0.134      +1.055, 1.083      (not decided)
The NFW fits reproduce the tabulated mass inside 0.5 Mpc to 0.002 dex in every cluster.

Reading. On a sample chosen by a stated SZ threshold, the formula's average offset meets forecast 3 (-0.04 dex, the mark
asks for at most 0.05) and its error, 0.133 dex, misses the "holds" mark of 0.13 by 0.003 while staying far inside the
failing mark of 0.16: not decided, on the edge, and the checks straddle the line (0.130 with M/L_K 0.6). The two merging,
low-concentration clusters carry most of the error (A1644, c200 1.5: -0.41 to -0.23; A2255, c200 1.4, no dominant
galaxy near the centre: -0.29 to -0.07). At these masses the formula's switch has turned to the Moster halo, so it and
standard halos agree to 0.002 dex; MOND's relation leaves a factor of about 2.8 missing. Compared with the paper's blind
cluster tests (typical mass recovered, each cluster's to about 0.2 dex), a mass-chosen sample with smooth total-field
fits gives a small offset and a per-point error of 0.13 dex.

Revision candidate (only when the referee reports arrive), 8/10: forecast 3 tested on X-COP: offset -0.04, error 0.133,
not decided on the edge (holds with M/L_K 0.6); the two low-concentration mergers carry most of the error.
