T224 (session SA73, 4 December 2026, written at 21:43 PST): the paper's ninth forecast extended with the dwarf early types of
Penny et al. (2015) in the NGC 1023 and NGC 1407 groups and the Virgo cluster, pooled with T183's 103 compact dwarfs.

Plan: PROTOCOL_T224.txt, sha256 94ab4cac4e86b52bca5058fae4d97e7a46c273c982f0afefb44d157e9b5c85b5, before any table row was
read (two dispersions in the abstract text, of the compact ellipticals VCC 1199 and VCC 1627, had been seen).

Data: Penny et al. (2015, arXiv:1508.04379), Tables 1, 3 and 5 from the ar5iv HTML (tables224.py -> penny_tables.json):
21 listed; left out by the plan: the three Perseus dwarfs (no R_e in this paper), six without a measured dispersion
(three blank: NGC 1023_14, an Im, NGC 1407_43, VCC 1151; three upper limits: NGC 1407_47, VCC 50, VCC 158); none in
SMAKCED, none above log M* 9.7. Sample D: 12 (log M* 7.85 to 9.35 at 5 Gyr), every self-interaction solution converged,
and the radius r lies inside the self-interaction core in all 12.
Construction, models and score exactly as T183 (score224.py reuses score183.py and score182.py; T183's 103 rebuilt).

Results (rms of log g_obs/g_pred, dex; formula minus self-interaction with 95 percent paired bootstrap range):
  set and variant                         n     formula  SIDM 1  standard  MOND    formula - SIDM             mark
  D alone, primary (sigma_0, M* 5 Gyr)    12    0.361    0.424   0.373     0.358   -0.064 (-0.080, -0.046)    holds
  SUMMARY 1+ (103 + D), primary           115   0.317    0.337   0.322     0.311   -0.020 (-0.035, -0.006)    HOLDS
  Summary 1+, check M* 10 Gyr             115   0.307    0.323                     -0.016 (-0.031, -0.003)    holds
  Summary 1+, check M* 3 Gyr              115   0.329    0.351                     -0.023 (-0.038, -0.008)    holds
  Summary 1+, check sigma_ap              115   0.315    0.334                     -0.019 (-0.034, -0.005)    holds
  Summary 1+, without the two compact
    ellipticals                           113   0.306    0.323                     -0.017 (-0.032, -0.003)    holds
  Look (after the result, not planned): the three upper limits counted at their limits: D 15, -0.053 (-0.073,
    -0.025); Summary 118, -0.019 (-0.033, -0.006): holds (look224_limits.py -> look224_limits.json).
  For reference, T183's Summary 1 (103): -0.013 (-0.029, +0.001), undecided.
Formula minus MOND on Summary 1+: +0.007 (-0.003, +0.016), a tie; minus standard halos -0.005 (-0.010, -0.000).

Reading: with the group and Virgo dwarfs of Penny et al., where dark matter dominates inside the half-light radius more
than in the cluster samples (the authors' M_dyn/M* about 5 in the groups), the cusps beat the self-interaction cores
clearly (by 0.064 dex on the 12 alone), and the pooled 115 compact dwarfs now exclude zero: forecast 9 HOLDS as worded,
on the primary and on every check. T181's formal failure on Virgo alone stays on record. Caveat: both models predict too
little acceleration for the new dwarfs (formula mean +0.27 dex on D), the cored ones more so; the formula ties MOND's
relation on the pooled set.

Revision candidate (only when the referee reports arrive), 9/10: forecast 9 tested after publication on 115 compact
gas-poor dwarfs in groups and clusters (SMAKCED, SAMI-Fornax, Coma, Penny et al. 2015): the formula's cusped halos beat
self-interaction cores of 1 cm^2/g by 0.020 dex (range -0.035 to -0.006): the forecast holds, on every check.
