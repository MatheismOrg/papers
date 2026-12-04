T176: the paper's sixth forecast (MaNGA central galaxies rebuilt from deeper single-Sersic fits), tested
Follow-up after publication (SA73, 4 December 2026; plan 15:32 PST, results 15:34 PST; written 15:35 PST). Not in the paper.
Plan: PROTOCOL_T176.txt, SHA-256 ba8e1a648b6096810bb05907bf939938ea5a22fbedab1fa3c2bb4097e1395d64, hashed before any
Legacy Survey fit was read. Forecast 6 was hashed at T53 (FORECASTS_T53.txt, 96c0e2e4...).

Data: Siena Galaxy Atlas 2020 (Moustakas et al. 2023), SGA-2020.fits (716 MB, Legacy Surveys project area at NERSC;
cloud only, not copied here), its Tractor table (fits on DESI Legacy Imaging Surveys DR9 images). MaNGA positions from
SDSS DR17 mangaDrpAll; NSA values from SDSS DR17 nsatlas joined on nsa_nsaid (ext176.py -> sga_manga.csv). fitsext.py
reads the named FITS table (astropy is not installed). The Tractor table has no FITBITS column, so a fit counts as free
when its SERSIC_IVAR and SHAPE_R_IVAR are both positive (a frozen parameter has zero inverse variance).
Found within 5 arcsec: 44 of 50 (27 SER with free n and size, 17 DEV with n = 4 chosen by the fit, 6 not in the atlas).

Rebuild (run/f6_full.py, T53's full rebuild with n, R_e and M* replaced; M* = NSA Sersic mass times the Tractor r flux,
corrected for Galactic extinction, over NSA's sersic_nmgy_r):
  primary, 27 free single-Sersic fits:  formula error 0.106 dex (95 percent 0.076 to 0.136), correlation with log R_e
    0.424 (0.065 to 0.690); standard halos 0.107 and 0.426; MOND 0.185 and 0.589.
  secondary, all 50 with NSA values for the other 23:  formula 0.099 and 0.094; standard halos 0.100 and 0.095; MOND
    0.183 and 0.377.
  Forecast marks (holds: error below 0.10 and correlation below 0.3; fails: error above 0.116 or correlation above
  0.45): primary UNDECIDED (0.106 and 0.424 both fall between the marks).
Look after the result (not in the plan; run/f6_look_dev.py, look176_dev.json): the 17 DEV fits counted too (44 galaxies):
  formula 0.124 and 0.257 (fails on the error mark), standard halos 0.125, MOND 0.216; all 50 with NSA for 6: 0.120, 0.010.

Caveat that limits the test: against NSA, these Tractor fits recover only 0.77 (SER) or 0.66 (SER and DEV) of the
Sersic flux, with half-light radii 0.21 to 0.24 dex smaller and Sersic indices 1.7 to 1.9 lower. Deeper images should
find more of a central galaxy's extended light, not less, so these fits look truncated rather than deeper; the forecast
asked for single-Sersic fits that use the extra depth.

Reading: not settled. On the free fits the forecast is undecided; counting the n = 4 fits its error mark fails. The
formula and standard halos stay tied on these galaxies throughout (they share the Moster branch here); MOND stays 0.08 to
0.09 dex worse.
