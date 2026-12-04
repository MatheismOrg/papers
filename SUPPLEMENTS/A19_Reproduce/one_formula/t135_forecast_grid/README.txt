Follow-up after publication (SA73, 3 December 2026, 21:36 to 21:41 PST). Not in the paper.
PROTOCOL_T135.txt (SHA-256 3d320f687c0a8b6b..., before the grid and before any search). Its header says "about 21:45
PST"; it was in fact written at 21:38 PST (clock read in the same command), a slip noticed after the run and left as
hashed. forecast135.py (reuses t132_two_signs/two_signs132.py and t130_derive/mmw130.py) -> FORECAST_T135.json, hashed
(FORECAST_T135.sha256, eb02095f763b590e...) at 21:38:25 PST, before the first search. run135.log is the run.

Part 1. Frozen forecast of the whole-halo size trend eta (M_h ~ R_e^eta at fixed stellar mass) for central disks,
T132 model unchanged, T132's lensing statistic, bins of +/- 0.2 dex:
  log M*            9.00   9.25   9.50   9.75  10.00  10.25  10.50  10.75  11.00
  eta (forecast)   0.022  0.023  0.028  0.036  0.064  0.136  0.257  0.387  0.486
  SE for 80% power
    against zero   0.008  0.008  0.010  0.013  0.023  0.049  0.092  0.138  0.174
    against -0.6   0.222  0.222  0.224  0.227  0.237  0.263  0.306  0.352  0.388
  Alternatives: -0.6 (the formula's size term read as a whole-halo trend) and 0.
  Variant (reported, not the forecast): spin scatter 0.3 in ln(lambda) brings the model's size scatter at log M* 10 to
  0.198 dex (SPARC 0.21); eta then 0.058, 0.062, 0.075, 0.099, 0.165, 0.319, 0.545, 0.762, 0.914. With 0.5 (the
  forecast) the size scatter is 0.325 dex. A narrower size spread roughly doubles the positive trend.
Reading: the model's whole-halo trend is weak below 10^10 suns (needs errors of 0.01 to 0.02 to see) and rises to
0.3 to 0.5 near 10^10.75 to 10^11 (errors near 0.14 would see it). Telling the formula's whole-halo reading (-0.6)
from the model needs only 0.22 to 0.39 at any mass.

Part 2. Literature (queries (a) to (d) of the plan; full list in LITERATURE_T135.md):
  Included (size split at fixed stellar mass, blue/late-type/disk, with an error): NONE found beyond Charlton et al.
  2017, already scored in T132. Taylor et al. (2020) state that late types at log M* 10.3 to 10.7 have "approximately
  constant" halo masses (3 to 5 x 10^11) above R_e of 4 kpc, without a slope or error: sign only, flat.
  Mixed sample, reported separately: Taylor et al. (2020), GAMA centrals with KiDS-450 lensing, log M* 10.3 to 10.7,
  all types: linear fit converted to eta = -1.06 +/- 0.41 (error from the slope alone; 0.48 with the normalization).
  Against -0.6: z = -1.1; against 0: z = -2.6; against the disk forecast 0.26: z = -3.2 (not the sample the model is
  for). In mixed centrals, compact galaxies sit in heavier halos, as the formula's size term says; in blue galaxies
  (Charlton) the trend is weakly positive. The split by type carries the negative trend.
  Reference only (red or spheroids): Sonnenfeld et al. (2019), HSC on CMASS spheroids above 10^11: -0.14 +/- 0.17;
  Sonnenfeld et al. (2022), KiDS on SDSS LRG ellipticals: no correlation with half-light radius; Zhang and Yang (2017),
  SDSS groups, the reverse regression: at fixed stellar mass, galaxies in halos above 10^13 are slightly smaller
  (satellites included). Excluded (no size split at fixed stellar mass): HSC-GAMA size to halo radius (2023), CMASS
  morphology (2024/25), SDSS group size-halo relations (2020).
  SO78's pointer checked at the source: Phillipps et al., GAMA most isolated galaxies: ISO4 597, ISO5 185, 68 percent
  blue by (u-r)* below 1.5; no lensing or halo masses. Counts as SO78 stated.
Conclusion: no new data can score the forecast today. The forecast is frozen for when a size-split lensing measurement
of central disks appears.
