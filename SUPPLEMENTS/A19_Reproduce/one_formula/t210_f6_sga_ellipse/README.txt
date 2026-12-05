T210 (session SA73, 4 December 2026, written at 18:38 PST): the paper's sixth forecast (the 50 MaNGA central galaxies
rebuilt from single-Sersic fits of images at least one magnitude deeper than SDSS) tested with the Siena Galaxy Atlas
2020 ellipse photometry, after T176's Tractor fits proved truncated.

Plan: PROTOCOL_T210.txt, sha256 65e4191a99001650b81cd685d7c983943139ce4638a8b62c1b7ca81012097711, before any ellipse value
of these galaxies was read. Forecast 6 was hashed at T53 (FORECASTS_T53.txt, 96c0e2e4...).

Census: only 1 of the 50 is in the deep BCG photometry of Kluge et al. (2020, J/ApJS/247/43); SGA-2020 (Moustakas et al.
2023) has ellipse photometry on DESI Legacy Imaging Surveys DR9 images for 44 (the T176 matches; 6 not in the atlas).

Data and fits: SGA-2020.fits, ELLIPSE table (ext210.py -> ellipse_manga.csv): r-band isophotal semi-major axes at 22 to
26 mag/arcsec^2, the magnitudes inside them, R_SMA50, the curve-of-growth total and BA. fit210.py fits one single-Sersic
profile per galaxy to both (errors with floors of 2 percent and 0.02 mag): all 44 fitted (43 with 9 isophotes, 1 with
7), none at the n limits, median chi^2 per degree of freedom 0.25 (90th percentile 1.1), n from 2.5 to 4.1 (10th to 90th
percentile, median 3.4), all ELLIPSEBIT 0. The fit's total is 0.03 mag fainter than the curve-of-growth total and its
R_e 0.02 dex below R_SMA50 (medians).

Rebuild: T176's f6_full.py (T53's full rebuild) as run/f6_sga.py with n, R_e and M* from these fits (M* = NSA Sersic
mass times the fit's flux, corrected with MW_TRANSMISSION_R, over NSA's sersic_nmgy_r). Check: T176's script rerun
reproduces res176.json exactly. run/jeans53.py is T53's, with its one non-ASCII character written as an
escape (res210.json identical before and after).

Results (res210.json; error in dex with bootstrap 95 percent range, correlation of residuals with log R_e):
  set                                        formula                          standard halos     MOND
  primary: 44 SGA ellipse fits               0.0887 (0.069-0.107), r 0.128    0.0892, r 0.130    0.178, r 0.397
                                             (r range -0.21 to 0.46)
  secondary: all 50, NSA for 6               0.0889, r -0.016                 0.0894, r -0.015   0.175, r 0.322
  for reference, T53 (NSA, SDSS images)      0.0872, r 0.284
  look (not scored): curve-of-growth total,  0.108, r 0.144                   0.109              0.202
    R_SMA50 and NSA's n
Forecast marks (holds: error below 0.10 and correlation below 0.3; fails: error above 0.116 or correlation above
0.45): primary HOLDS (0.0887 and 0.128). The bootstrap ranges reach the marks (error to 0.107, correlation to 0.46).

What the deeper photometry shows: against NSA, the SGA single-Sersic fits carry 0.84 of the light (median), R_e 0.175 dex
smaller and n 2.4 lower; the curve-of-growth totals carry 0.88. So the deep images find less extended light than NSA's
Sersic extrapolations (n near 6), not more; part of that may be the DR9 sky subtraction around large galaxies.

Reading: forecast 6 holds on its own marks with the deeper photometry: the MaNGA residuals' trend with size drops from
0.51 (as published) and 0.28 (T53's rebuild on SDSS) to 0.13, with the error at 0.089 dex. The trend lay in the published
inputs, as the forecast said. The formula and standard halos stay tied here (they share the Moster branch for these
galaxies), so this decides the forecast, not STASH against standard halos; MOND stays twice as far off (0.18).

Revision candidate (only when the referee reports arrive), 8/10: forecast 6 tested after publication: with single-Sersic
fits to the Siena Galaxy Atlas photometry of DESI Legacy Surveys images (44 of 50), the error is 0.089 dex and the
correlation with size 0.13: the forecast holds (bootstrap ranges reach the marks); the deep photometry carries 0.84 of
NSA's light.
