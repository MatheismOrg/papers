T202 (session SA73, 4 December 2026, written at 17:11 PST): forecast 3's X-COP accelerations with the gas step's halo.

Plan: PROTOCOL_T202.txt, sha256 ac0952c2f387f75c86991dacf1bdc0862b7f8e64daf5e4c024c9fa0ba428eae2, before any score.

Results (48 points at 100-600 kpc; log g_obs/g_pred):
  halo                                       offset    error    forecast 3's marks
  gas step (M200 = 10^1.606 M_b500, c(M))    -0.052    0.128    not decided (offset 0.002 beyond 0.05)
  formula (T198)                             -0.039    0.133    not decided (error 0.003 above 0.13)
  standard halos (T198)                      -0.037    0.133
Reading. The gas step gets each cluster's mass right (T201, scatter 0.10 dex in M200) but not each cluster's profile: the
two low-concentration mergers (A1644, A2255; c200 about 1.4 against 4 to 5 from the concentration law) stay 0.15 to 0.36
dex below every halo model at 100 to 400 kpc. Forecast 3's error is set by concentration scatter, not by mass; both
routes sit on the edge of its marks. accel202.py -> res202.json.
