Follow-up after publication (SA73, 3 December 2026, 21:00 to 21:05 PST). Not in the paper.
PROTOCOL_T133.txt (SHA-256 7bb0aa5c1b74f155..., before any fit by radius). A first draft (hash 27a6bd0f690d77de...) had
the clock time wrong (21:10 for 21:00), corrected before any run. fade133.py -> res133.json, run133.log. The first start
stopped at the import line (module path) before any result; rerun with PYTHONPATH set to the dmfit folder.

Question: T132's forecast is that the size exponent fades outward on rotation curves (-0.92 inside 3 R_d, -0.65 at 3 to
6, -0.36 beyond 6; outer minus inner +0.56). A size term that belongs to the whole halo would not fade. Do the SPARC
curves, the data the formula was fitted to, show the fade?

Primary: the 84 disks with points in all three zones; A, B, C of the stellar rule refitted in each zone; 400 bootstraps.
  zone (median r/R_d):   inner (1.79)        middle (4.49)       outer (8.27)
  C:                    -0.81 +/- 0.82      -0.80 +/- 0.46      -0.48 +/- 0.24      forecast -0.92, -0.65, -0.36
  A:                    11.94 +/- 0.21      11.85 +/- 0.09      11.72 +/- 0.04
  B:                     1.16 +/- 0.22       0.85 +/- 0.12       0.68 +/- 0.07
  outer minus inner: +0.32 +/- 0.74 (95 percent range -1.34 to +1.72); forecast +0.56.  middle minus inner: +0.01 +/- 0.54.
  Marks: (1) fade positive: MET.  (2) 95 percent range excludes zero: NOT MET.  (3) within two standard deviations of
  the forecast: MET (the range is wide).  (4) order inner, middle, outer: MET (inner and middle differ by 0.008).
  Loss with C held at the all-points value against C free: 0.1567/0.1566, 0.1212/0.1209, 0.1151/0.1151 dex: the curves
  do not care.
Variants (outer minus inner): every galaxy in each zone +0.35; edges 2.5 and 5: +0.32 +/- 0.77; edges 4 and 8:
+0.60 +/- 0.78; no bulge (58 disks): +0.73 +/- 0.85.  Second method, galaxy by galaxy and paired (73 of 84; 11 at a
bound): size slope of log(M_outer/M_inner) = +0.56 +/- 0.47; outer zone alone -0.41 +/- 0.22; inner alone -0.97 +/- 0.55.
All 149 disks, all points: A, B, C = 11.7481, 0.8178, -0.7119 (the paper's). The 84, all points: 11.734, 0.758, -0.557.

Reading: the direction is the forecast one in the primary, in all four variants and in the paired method, and the
size of the fade is compatible with the forecast, but the rotation curves cannot establish it: the inner exponent is
known only to +/- 0.8. Three of four marks; the one that asked for significance is not met. What the curves do show:
the size term is still there at 6 R_d and beyond (-0.48 +/- 0.24; paired -0.41 +/- 0.22), so the change of sign seen by
lensing has to happen between about 10 R_d and 100 kpc, where the model puts it. A and B also fall outward, as in the
model (at the zone medians the model has A = 12.40, 12.14, 11.98 and B = 1.06, 0.98, 0.89); the data's level is 0.26 to
0.46 dex lower (the level problem of T131) and its B falls faster.
Earlier results in the same direction (t54_noise, t56_search): moving the size term from the halo's mass to its
concentration fits disks and dwarfs as well as the formula (0.148 and 0.36 dex at k = 0.3, where the mass exponent on
size falls to 0.02) and worsens MaNGA and CLASH if applied to every system.
What would decide: lensing of central disks split by size with an error of 0.15 or less on the slope (forecast +0.03
to +0.33, rising with mass; whole-halo reading -0.6), or rotation curves beyond 10 R_d for a few hundred disks.
Added 3 December 2026, 21:40 PST (after SO78 T1946, checked in t135_referee): the 0.15 error named above settles the
whole-halo reading (-0.6) against the model, not the model against zero. Seeing the model's positive trend needs an
error near 0.12 at log M* 10.6 to 10.75 and 0.01 to 0.05 below 10^10.25 (t135_forecast_grid).
