T168: Velander's CFHTLenS stellar masses put on the calibration scale by matching the same galaxies in SDSS
Follow-up after publication (SA73, 4 December 2026; plan 14:52 PST, results 14:55 PST, looks to 14:57 PST). Not in the paper.
Plan: PROTOCOL_T168.txt, SHA-256 c3fd78538f350440a4a28204ad2b85c50280c94ba338647386a311fdb4625dcb, hashed before any match
or score.

Data. CFHTLenS public catalog at CADC (YouCat table cfht.clens). The CADC catalog README says its stellar masses come
from LePhare with Bruzual and Charlot (2003) templates at the fixed BPZ redshift, by the Ilbert et al. (2010) technique,
"see Velander et al. 2012" (the preprint of Velander et al. 2014), as Velander et al. describe in their Section 2.1.
SDSS DR17 galSpecExtra (MPA-JHU). Downloads 7.8 MB (cloud only, not copied here). fetch168.py, match168.py.
Matched within 1 arcsec: 4,141 galaxies (red 2,577, blue 1,564; W1 900, W3 2,063, W4 1,178, W2 none). Median
|Z_B - z_spec| 0.038 (red), 0.037 (blue); median z_spec 0.13 (red), 0.09 (blue).

Offsets, CFHTLenS minus VAGC scale (dex), median in bins of the mean of the two masses (number); z_spec 0.2 to 0.4 after /:
  red   9.86 +0.20 (65) / n 2;   10.35 +0.13 (472) / +0.59 (23);   10.76 -0.03 (1250) / +0.22 (41);
        11.11 +0.03 (410) / -0.08 (87);   11.44 +0.12 (335) / +0.09 (242);   11.65 +0.20 (37) / +0.19 (33)
  blue  9.78 -0.23 (592) / -0.63 (24);   10.24 -0.15 (449) / -0.49 (81);   10.63 -0.11 (191) / -0.31 (54);   11.16 (3)

Rescore (score168.py, res168.json; planned conversion with the all-redshift offsets):
  Velander red, chi2 (5 bins)    native: STASH 76.5, standard 102.9    matched scale: STASH 20.3, standard 45.0
    mass shifts S3 to S7: -0.15, +0.03, -0.03, -0.08, -0.14; STASH deviations +0.27, +0.06, -0.09, +0.11, +0.24 dex;
    standard -0.01, +0.12, +0.21, +0.30, +0.28 dex.
  Velander blue, chi2 (4 bins)   native: STASH 9.9, STASH-2 8.9, standard 6.9    matched: STASH 21.6, STASH-2 11.1,
    standard 12.3 (mass shifts +0.23, +0.22, +0.14, +0.11).
Marks: (1) red offsets in [11.0, 11.3) and [11.3, 11.6) between +0.05 and +0.20: NOT met (+0.028 and +0.117).
(2) STASH below standard halos on red after conversion: met (20.3 against 45.0). (3) STASH-2 below STASH on blue after
conversion: met (11.1 against 21.6). The forecast (standard halos better on red) was wrong: the offset is not constant,
so T165's look with one uniform shift was the wrong model, and its reading is withdrawn.

Looks after the result (not in the plan):
 look168_z.py: conversion with the z_spec 0.2 to 0.4 offsets (fewer galaxies; large, noisy shifts at low mass): red
   STASH 41.9, standard 142.7; blue STASH 60.2, STASH-2 33.4, standard 56.0. Same order as the planned conversion.
 look168_mt.py: STASH chi2 on Velander red against log M_t, native / matched scale: 10.8: 168.1 / 106.3; 11.0: 139.9 /
   70.9; 11.2: 102.9 / 35.4; 11.339: 76.5 / 20.3; 11.5: 50.0 / 24.5; 11.7: 36.3 / 62.1; 11.9: 53.9 / 99.0.
   On the matched scale the red galaxies prefer the published switch-over mass (minimum at 11.339 of this grid);
   on the native scale they pulled it to about 11.7 (T112).

Caveat: T112's code, kept here, multiplies Velander's h = 0.7 masses by (0.7/0.671)^2 (+0.037 dex), while M_t was set
on Mandelbaum's masses as given; on a strictly common footing every converted Velander mass would be 0.037 dex lower.

Reading:
1. The CFHTLenS scale differs from SDSS in a mass- and color-dependent way: red galaxies read about right near 10^10.8
   to 10^11.1 suns and 0.12 to 0.20 dex heavy above 10^11.4; blue galaxies read 0.11 to 0.23 dex light.
2. On the calibration scale Velander's red galaxies agree with the switch-over mass set on SDSS red centrals, and STASH
   fits them better than standard halos (20.3 against 45.0). Of the two opposite pulls on M_t, the red-galaxy one was a
   weighing-scale artifact and the strong-lens one is selection (T165).
3. On the calibration scale the frozen STASH-2 fits Velander's blue galaxies best of the three (11.1, against 12.3 and
   21.6): its unused-data test, 2 of 3 marks on the native scale (T163), now favors it more clearly.
