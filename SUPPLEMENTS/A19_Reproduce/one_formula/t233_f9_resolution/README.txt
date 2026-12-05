T233 (session SA73, 5 December 2026, written at 00:53 PST): a LOOK at forecast 9's robustness (queue item 48), after
T232: does the cusps' lead over self-interaction cores survive when the dispersions come only from spectra sharp enough
for dwarfs? (A dispersion biased high favors the cusps, so this is the check that could have undone forecast 9's pass.)

Plan: PROTOCOL_T233.txt, sha256 53fa6f86484ef73f8d70341d168a6e91a0a492b0c36d433ff2086e8872158d3f, written after the
instrumental dispersions were read from the source papers and before any score; not blind (forecast 9's per-sample
results were known, as the plan states).
Instrumental dispersions (source papers): SMAKCED (Toloba et al. 2014, Tables 2 and 3, parsed by tables233.py ->
smakced_t23.json): INT/IDS 45 km/s, WHT/ISIS 44 (blue) and 67 (red), VLT/FORS2 69; SAMI-Fornax (Eftekhari et al. 2022):
26.7; Coma (Kourkchi et al. 2012a, Keck/DEIMOS): about 25; Penny et al. 2015 (Keck/ESI, Table 2 slit widths ->
penny15_t2.json): 15.8 (Virgo, 0.5 arcsec) and 23.7 (groups, 0.75 arcsec); Geha et al. 2003 (Keck/ESI): 23; Penny et
al. 2014 (Keck/ESI, 0.5 arcsec): 15.8. res233.py -> res233.json.

Results (formula rms minus self-interaction rms, dex, paired bootstrap 20,000 draws, seed 20261204; marks as forecast 9):
  set                                                      n     difference   95 percent range       marks
  all 128 (reproduces T225)                                128   -0.0204      -0.0346 to -0.0073     holds
  PRIMARY: without SMAKCED (all sources at 27 km/s or less) 93   -0.0255      -0.0420 to -0.0101     HOLDS
  check 1: dispersion at least the instrument's            77    -0.0451      -0.0580 to -0.0342     holds
  check 2: SMAKCED alone (reproduces T181)                 35    +0.0018      -0.0151 to +0.0172     fails as worded
  check 3: primary plus Geha's values for the seven
           SMAKCED galaxies Geha also measured             100   -0.0263      -0.0427 to -0.0115     holds
  per sample: Fornax -0.026 (undecided), Coma -0.014 (undecided), Penny 2015 -0.064 (holds), Geha -0.051 (holds),
    Perseus (3) +0.019.
  Median measured dispersion over the instrument's: SMAKCED 0.73, Fornax 0.99, Coma 1.50, Penny 2015 1.57, Geha 1.34,
    Perseus 2.15. Check 1 drops 31 of SMAKCED's 35, 15 of Fornax's 30 and 5 of Coma's 38.
  Caveat on check 1: keeping dwarfs by their measured dispersion favors those that scattered high, which favors the
  cusps; the primary (a cut by source, not by the measured value) carries no such selection.
Number added after the run: for the seven galaxies both teams measured, Geha's sharper dispersions squared are 0.071
dex lower than SMAKCED's on average (median -0.071), so SMAKCED's run somewhat high there, as VIRUS-dE's App. B leads
one to expect.

Reading by the plan: the lead SURVIVES. Without the one low-resolution source the cusps lead by 0.026 dex with the whole
range below zero (93 dwarfs), and the low-resolution SMAKCED sample is the only one where cusps and cores tie. So the
blur that T232 flagged does not manufacture forecast 9's pass; if anything it dilutes it.

Revision candidate, 6/10 (one sentence beside forecast 9, Section 6.5): the cusps' lead holds on the 93 dwarfs whose
dispersions come from spectra with instrumental dispersions of 27 km/s or less (-0.026, range -0.042 to -0.010); the
lower-resolution SMAKCED sample alone ties.
