T241 (session SA73, 5 December 2026, written at 03:18 PST), queue item 57: T173's Mandelbaum et al. (2016) blue-central
comparison (forecast 4) redone on the direct stellar-mass ladder of T240.

Plan: PROTOCOL_T241.txt, sha256 ddb3032973250b47f88fe57943d13f2cf59cd09c2fbc9068ce2a631b6af84f00, before the run.
mb241.py (T173's mb_dev re-entered without the KiDS host profiles) -> res241.json; T173's results unchanged (md5).

Results (log predicted minus log measured halo mass, M200m; seven blue-central bins from 10^10.24 to 10^11.68 suns;
"two-bin mean" = the bins at 3 to 10 x 10^10 suns, forecast 4's range):
  step                                 STASH two-bin mean   STASH-2 two-bin mean   forecast 4 reading (STASH)
  0 (VAGC as published; T173)          +0.237               +0.081                 as forecast
  +0.177 (T173's SPARC scale)          +0.366               +0.209                 larger than forecast
  +0.062 (direct, elpetro route)       +0.282               +0.126                 AS FORECAST
  +0.068 (direct, Sersic route)        +0.286               +0.130                 AS FORECAST
  Per bin at +0.062, STASH: +0.09 +0.39 +0.18 -0.10 -0.04 +0.07 +0.40; STASH-2: -0.06 +0.23 +0.02 -0.26 -0.20 -0.08 +0.26.

Reading: on the direct ladder (method step +0.06 to +0.07 from the VAGC/NSA kcorrect masses to SPARC's, not T173's
+0.177, which carried the NSA's missing light in large nearby disks), the published formula's halos for star-forming
centrals of 3 to 10 x 10^10 suns are 0.28 to 0.29 dex heavier than lensing measures: inside forecast 4's predicted
0.1 to 0.3, near its top, not beyond it. STASH-2 leaves 0.13. The forecast-4 row of the status ("the miss is 0.37 dex,
larger than the forecast's 0.1 to 0.3") is corrected to 0.28 to 0.29, as forecast.

Revision candidate, 7/10 (replaces T173's number in the forecast-4 wording): forecast 4's predicted failure is
confirmed at 0.28 to 0.29 dex on the measured stellar-mass ladder (0.24 on the published inputs), inside the forecast's
0.1 to 0.3 band; the revised formula leaves 0.13.
