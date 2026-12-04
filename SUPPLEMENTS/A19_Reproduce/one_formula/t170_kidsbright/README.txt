T170: the KiDS lens masses themselves (built as Brouwer et al. 2021 built them) against the calibration scale, by color
Follow-up after publication (SA73, 4 December 2026; plan 15:07 PST, results 15:10 PST; written 15:10 PST). Not in the paper.
Plan: PROTOCOL_T170.txt, SHA-256 5bd3dbe066d7d92a749bc77946178b5cac5d58f99ac555fae569eac12760fa83, hashed before any match.

Data: KiDS DR4 bright galaxy catalog and its LePhare catalog (Bilicki et al. 2021; KiDS DR4 site; 85 and 246 MB, cloud
only, not copied here); MAG_GAAP_r of the matched galaxies from the KiDS DR4.0 catalog at the ESO catalog service (by ID);
SDSS DR17 MPA-JHU masses and GAMA colors as in T169. KiDS total mass: MASS_BEST + (MAG_GAAP_r - MAG_AUTO_calib)/2.5 + 0.056.
Scripts: match170a.py (KiDS in the GAMA fields with MASK = 0 and a valid mass: 188,242; matched to SDSS: 10,061),
fetch170.py (all 10,061 GAaP magnitudes), match170c.py (with GAMA colors: 8,733; red 3,473, blue 5,260; median
|z_ANNz2 - z_spec| 0.009 red, 0.013 blue), score170.py.

Offsets (dex), KiDS minus VAGC scale, median (number) by mean mass; then KiDS minus GAMA:
  red   10.39 +0.17 (243); 10.80 +0.09 (1381); 11.14 -0.00 (1008); 11.41 -0.08 (744); 11.68 -0.06 (96)
        vs GAMA: +0.08, -0.02, -0.07, -0.11, -0.09
  blue  9.80 +0.01 (716); 10.30 +0.00 (1498); 10.72 +0.02 (2080); 11.09 -0.02 (467); 11.38 -0.06 (87)
        vs GAMA: +0.01, -0.00, +0.01, +0.01, +0.03
So the KiDS masses agree with the calibration scale for blue galaxies; red ones read heavy below 10^11 and slightly light
above, and GAMA was a poor stand-in for KiDS's red galaxies above 10^11 (T169).

Rescore of the four KiDS stacks (res170.json; weighted mean shifts -0.037, -0.071, -0.071, -0.042 dex):
                         published          primary: halos converted,        secondary: all converted
                         f = 0 / marginal   baryons and MOND published
  STASH                  63.0 / 54.6        67.3 / 50.2                      66.8 / 48.6
  STASH-2                75.1 / 50.3        85.0 / 47.2  (-3.0)              85.3 / 46.0  (-2.6)
  MOND                   89.0 / 54.6        89.0 / 54.6  (+4.5)              105.8 / 55.3 (+6.7)
  standard halos         103.6 / 104.9      87.5 / 77.9  (+27.7)             86.1 / 75.7  (+27.1)
  (in brackets: marginal minus STASH)
Marks: (1) KiDS red offsets within 0.05 of T169's GAMA red offsets: NOT met (they differ by up to 0.13 above 10^11).
(2) STASH's marginal below MOND's and standard halos' in the primary rescore: met. (3) standard halos at f = 0 within 10
of T169's look (79.3): met (87.5).

Reading: on one stellar-mass scale STASH still has the lowest lensing chi2 without contamination (67 against 87 to 89),
and with the shared contamination allowance STASH-2 and STASH lead MOND by 4 to 7 and standard halos by 27 to 28. The
paper's lead over standard halos at f = 0 (39) shrinks to about 20; T169's estimate (about 9) leaned on GAMA as a stand-in
and is superseded.

Addendum (15:14 PST), looks after the result (not in the plan): which scale the standard halos expect. Moster et al. (2013)
used the Li and White (2009) stellar mass function with "the conversion to stellar mass based on the SDSS r-band model
luminosities" of Guo et al. (2010), not Li and White's Petrosian-based NYU-VAGC masses; model magnitudes weigh massive
red galaxies about 0.1 dex heavier. So converting the standard halos' inputs to the VAGC scale (primary above) was the
wrong scale for them. Standard halos with KiDS masses put on:
  the VAGC scale (above):                         f = 0 87.5, marginal 77.9
  red on the MPA-JHU (model-magnitude) scale and blue on the VAGC scale (look170_hybrid.py; the closest stand-in for
  Moster's scale here):                           f = 0 128.1, marginal 130.3
  the MPA-JHU scale for all (look170_moster.py):  f = 0 161.3, marginal 165.1
  published:                                      f = 0 103.6, marginal 104.9
STASH on its calibration scale stays at 67.3 / 50.2, MOND 89.0 / 54.6. Corrected reading: the standard-halo lensing
number swings by about 40 either way with the scale; with each recipe on its own scale STASH leads standard halos by
about 60 (range 20 to 94), so the paper's order stands and its standard-halo number is if anything generous. The
statements above that the lead shrinks (to about 20) are withdrawn.

Addendum 2 (15:20 PST): T172 built the Moster scale galaxy by galaxy (VAGC plus the model-minus-Petrosian light, only
+0.03 dex for big red galaxies). On it standard halos score 104.2 at f = 0 and 102.5 in the marginal, the paper's own
values within 1 to 2. The stand-ins above (128, 161) overstated the model-magnitude correction and are superseded.
