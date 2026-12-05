T227 (session SA73, 4 December 2026, written at 22:44 PST): a LOOK after forecast 9 was decided: which fuzzy dark matter
particle masses do the 128 compact gas-poor dwarfs of T225 disfavor?

Plan: PROTOCOL_T227.txt, sha256 5e36fa7bfb62fafb4355b335792e5b30c9dcfc708c588bd45a6c10c73a709cf7, before the scan (its
header says 22:45 PST; the clock read 22:44).
Method: scan227.py (T225's 128 rows; harness_T64 MOGF0IESBF: Schive et al. 2014 soliton, core radius from the formula's
halo mass, inside 3 core radii, the formula's NFW halo outside) -> res227.json.

Results (formula, cusped: error 0.3071, mean +0.025):
  m22     fuzzy error   mean     formula - fuzzy (95 percent)    soliton core / r (median)   reading
  0.5     0.346         -0.138   -0.039 (-0.067, -0.013)         0.45                        disfavored
  1       0.328         -0.133   -0.021 (-0.048, +0.007)         0.23                        not disfavored
  2       0.309         -0.095   -0.002 (-0.026, +0.025)         0.11                        tie
  5       0.299         -0.039   +0.008 (-0.006, +0.026)         0.045                       fuzzy slightly ahead, undecided
  10      0.299         -0.011   +0.008 (-0.001, +0.019)         0.023                       fuzzy slightly ahead, undecided
  20      0.302         +0.006   +0.005 (-0.000, +0.012)         0.011                       fuzzy slightly ahead, undecided
Reading (the plan's rule): only m22 = 0.5 is disfavored, so the stated limit is m22 above 0.5 on this grid. Unlike the
self-interaction cores of T226, these solitons are denser than the cusp they replace: at small m22 they predict too much
pull (mean -0.14 dex), and from m22 = 5 to 20 their small dense centres fit these dwarfs as well as the cusp or slightly
better (by 0.005 to 0.008 dex, ranges touching zero). The compact dwarfs therefore do not reproduce the paper's case
against fuzzy dark matter, which came from gas-rich disks; they only rule out the lightest masses.

Revision candidate (beside T226), 5/10: on the compact dwarfs, fuzzy dark matter is disfavored only at m22 = 0.5; from 5
to 20 it fits as well as the cusps.
