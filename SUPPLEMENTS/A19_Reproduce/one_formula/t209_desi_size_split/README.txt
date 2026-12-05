T209 (session SA73, 4 December 2026, written at 18:23 PST): the formula's size term against the DESI split of dwarfs by
physical size at matched stellar mass and color (Treiber et al. 2025, arXiv:2509.20434v2, Figure 9).

Plan: PROTOCOL_T209.txt, sha256 a1503579205bc01ba312c2889514f336f650fa1cd3f0635732ca54f460444461 (written after the text and
after viewing the figure by eye; before digitizing or predicting).

Data: the arXiv HTML figure (fiber_color_sb_size_splits.png) read by pixels only. axis209.py: panel frame and major
ticks (1e10 at x 1362.5 px, 234 px per decade, same in all three right panels). digitize209.py: the six DESI bins'
"large" and "small" halo masses and error bars (search windows set by eye, positions refined on the pixels; two caps
hidden behind the other color's marker are given that marker's extent and flagged; overlay209.png, kept with the session and not published because it is a crop of the paper's figure, shows every reading).
hist209.py: medians of the two r-band surface-brightness histograms: small 21.41, large 23.08 mag/arcsec^2, Delta mu
1.665, so at matched stellar mass and color the halves differ in size by Delta log R_e = 0.333 (a factor 2.15).

Prediction (score209.py, frozen MOGF0IESBC with its gas term as T208, SPARC relations for size and gas, z 0.1):
d_pred = log M(small) - log M(large) = +0.14 to +0.18 dex per bin (the size term gives about +0.24, the gas term, larger
for the diffuse half, takes back up to 0.1). Standard halos: 0.

Results (res209.json; d_obs = log M_small - log M_large; weighted means):
  bins                         mean d_obs        formula D_pred   chi2 formula / zero    mark
  all 6 DESI bins (primary)    -0.04 +- 0.15     +0.165           7.6 / 5.5              NOT DECIDED (1.4 E below)
  3 dwarf bins below 9.25      +0.25 +- 0.24     +0.155           1.6 / 2.5              NOT DECIDED (extra breakdown)
  same with hidden-cap error   unchanged (E 0.155 and 0.24)
  no stellar-mass shift        D_pred +0.162; marks unchanged
By bin: small minus large is -0.57 +- 0.34 and -0.12 +- 0.28 at log M* 10.1 and 9.8, then +0.12, +0.09, +0.70, +0.89
(errors 0.27 to 0.85) toward 8.3.

Looks (looks209.py, not scored):
  DES surface-brightness split (high minus low, matched stellar mass within 0.01 dex): +0.045 +- 0.068. With the DESI
  halves' size difference assumed, the formula gives +0.167: 1.8 E below. Combined with the DESI split (naively, as
  independent): +0.03 +- 0.06 against +0.17, about 2 E below. The DES halves' sizes are not published, so this lean
  rests on an assumption.
  DES color split (blue minus red): -0.064 +- 0.066, with the blue points 0.14 dex lower in stellar mass; at the measured
  slope of halo on stellar mass (0.5 to 0.6) that offset accounts for about -0.08, so at matched stellar mass blue and
  red dwarfs agree within about 0.07 dex, as the authors state. The formula's gas terms make gas-rich dwarfs heavier at
  fixed size, but red dwarfs are usually smaller, which pushes the other way; without the halves' sizes this is not a
  test.

Reading. The DESI size split cannot decide the size term: the measured difference sits 1.4 errors below the formula's
+0.17 and 0.3 errors from zero. With the DES surface-brightness split the lean against the size term reaches about 2
errors, conditional on the DES halves' size difference. Treiber et al.'s "insufficient evidence" that size correlates
with the halo is therefore not yet evidence against the formula; a split with twice the lenses (or LSST) would decide.
Digitizing error is about 0.01 to 0.02 dex per point, small beside the error bars.

Revision candidate (only when the referee reports arrive), 5/10: one sentence beside the size pattern: the DESI size
split of dwarf lensing (Treiber et al. 2025) is consistent with the size term within 1.4 errors and leans against it
(about 2 errors) with the DES surface-brightness split; a forecast for LSST.

CONTEXT ADDED (18:59 PST, same day): T132 and T135 (3 December) already found, from Charlton et al. (2017) lensing of
blue galaxies at log M* 9.3 to 10.6 split by size, that whole halos do not grow heavier for compact galaxies (measured
size slope +0.28 +- 0.18 against the size term's -0.71, read as a whole-halo trend: chi^2 31 for four bins). T209's
dwarfs lean the same way at lower weight. The size term works near the disk (rotation curves) and not, so far, on whole
lensing halos.
