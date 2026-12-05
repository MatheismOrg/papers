T238 (session SA73, 5 December 2026, written at 02:15 PST), queue item 53: a calibration like T237, for T212. Treiber
et al. (2025) give their DESI stellar masses by the SAGA recipe (Mao et al. 2021: log M* = 1.254 + 1.098 (g - r)_0 -
0.4 M_r,0, Kroupa IMF, h 0.7; Treiber et al.'s text prints the color coefficient as 1.98, taken as a misprint of the
recipe they say they follow). T212 used +0.14 dex from these masses to SPARC's scale.

Plan: PROTOCOL_T238.txt, sha256 93f9e747e3a696692deaa6893574935cf012025dead036cdaed12007780e29b9, before the query.
Data: fetch238.py: one SkyServer DR17 query of the NSA (111,391 galaxies at 0.005 < z < 0.05; nsa_absmag.csv, 9.3 MB,
kept in the cloud scratch area, not published). SAGA-recipe masses from the NSA's k-corrected g and r absolute
magnitudes (M_r moved to h 0.7 by -0.775), NSA masses moved to h 0.7 (+0.310); selection on the mean of the two log
masses (8.2 to 9.8). off238.py -> res238.json (T207's and T212's definitions loaded without rewriting their results,
checked by md5).

Results (y = SAGA recipe minus NSA, log mass, median with bootstrap 95 percent range):
  elliptical Petrosian route   y = -0.081 (-0.082, -0.080), n 60,678; by mean mass 8.2-8.6 -0.041, 8.6-9.0 -0.052,
                               9.0-9.4 -0.071, 9.4-9.8 -0.095
  Sersic route                 y = -0.075 (-0.076, -0.074), n 56,285; by bin +0.006, -0.036, -0.070, -0.092
So the step from Treiber et al.'s masses to SPARC's scale is 0.177 + 0.081 = 0.258 (T173's primary route) or
0.100 + 0.075 = 0.175 (Sersic route), against T212's +0.14.

T212 rerun (13 bins, marks as T207 and T212):
  step                     STASH (gas term)          STASH-2 (frozen)          standard halos (Moster)
  +0.14 (T212, reproduced) -0.290, chi2 4.69 MIXED   -0.141, 1.38 AGREES       -0.102, 1.42 AGREES
  +0.258 (elpetro route)   -0.363, 7.84 DISAGREES    -0.214, 2.63 MIXED        -0.102, 1.42 AGREES
  +0.175 (Sersic route)    -0.312, 5.52 DISAGREES    -0.162, 1.65 AGREES       -0.102, 1.42 AGREES

Reading: on the measured ladder T212's agreement for STASH-2 becomes borderline: it holds on the Sersic route (0.16
heavy) and slips just outside on T173's primary route (0.21 heavy, chi^2 per bin 2.6: MIXED). With T237 (Shao et al.,
0.30 to 0.33 heavy on the measured ladder), the revised formula's dwarf halos run 0.16 to 0.33 dex heavier than dwarf
lensing measures, against 0.31 to 0.48 for the published formula; standard halos stay within 0.10 to 0.16. So STASH-2
roughly halves the dwarf excess but does not remove it.

Revision candidate, 7/10 (replaces the T212 and T235 wording on STASH-2's dwarf agreement): with the stellar-mass
ladder measured (SAGA-recipe and MPA/JHU masses sit 0.08 and 0.13 to 0.16 dex below the NSA's, which sit 0.10 to 0.18
below SPARC's), the revised formula's halos for star-forming dwarfs are 0.16 to 0.33 dex heavier than lensing measures,
the published formula's 0.31 to 0.48; standard halos agree within 0.10 to 0.16.
