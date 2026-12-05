T242 (session SA73, 5 December 2026, written at 03:39 PST), queue item 58: T173's KiDS-1000 rescore on the direct ladder.

Plan: PROTOCOL_T242.txt, sha256 919d0ea7d56269fcde7fdef64abb9e4791018548a361e90b0269d764005bd717, before the run.
kids242.py executes score173.py up to its first kids_eval call (nothing of T173 rewritten; md5 checked) -> res242.json.

Results (chi^2 of the KiDS-1000 stacks; f = 0 is no stray-lens allowance; marginal over the allowance grid):
  late-type step                       STASH f=0 / best / marginal    STASH-2 f=0 / best / marginal   STASH-2 minus STASH (marg.)
  0 (T170 primary, reproduced)         67.34 / 45.69 / 50.19          84.98 / 41.34 / 47.23           -2.96
  +0.177 (T173, reproduced)            62.74 / 55.65 / 59.77          72.73 / 49.68 / 54.24           -5.53
  +0.062 (direct, elpetro route)       64.51 / 48.43 / 52.96          79.95 / 43.63 / 49.16           -3.80
  +0.068 (direct, Sersic route)        64.30 / 48.66 / 53.25          79.50 / 43.91 / 49.37           -3.88

Reading: on the direct ladder the KiDS scores sit between T170's primary and T173's, nearer T170's: T173's pattern
(heavier disk halos help at f = 0 and hurt under the shared allowance) holds, in a weaker form (f = 0 better by 2.8 and
marginal worse by 2.8 than T170's primary, against 4.6 and 9.6 in T173). STASH-2 stays ahead of STASH under the
allowance (marginal lower by 3.8). Nothing here changes a forecast; it completes T241's correction of T173.
