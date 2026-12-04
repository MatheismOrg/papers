T165: the switch-over mass on one stellar-mass scale (SLACS lenses put on the calibration scale)
Follow-up after publication (SA73, 4 December 2026, plan 14:39 PST, results 14:42 PST). Not part of the paper.
Plan: PROTOCOL_T165.txt, SHA-256 76cc3defb0a9ab953290e79319a7f9ea9a8548ec67b1731bc9a9120af3b437d5, hashed at 14:39 PST
before any SDSS stellar mass of the lenses was seen and before any score. (A first hash, aedd4dc3..., carried a wrong
clock time in its first line; it was corrected and hashed again before anything was run.)

Why: M_t was set on the red centrals of Mandelbaum et al. (2016), stellar masses on the NYU-VAGC (kcorrect) scale. The
SLACS lenses (T107, Auger et al. 2009 masses from HST photometry) pulled M_t lower; Velander's red CFHTLenS galaxies
(T112) pulled it higher. The queue line said "with the gas step", but the cluster gas step acts only where q = 1 and
cannot move M_t, so the scale question was tested instead.

Step 1, fetch165.py: SDSS DR17 galSpecExtra (MPA-JHU) lgm_tot_p50 of the primary spectrum within 2 arcsec and
|z - zlens| below 0.01 of each lens in Auger's lens table (the first call read VizieR's other table, the 12 new targets;
fixed before any mass was looked at). 75 of 85 lenses matched (mpa_masses.json). Of T107's 70 scored lenses, 62 have an
SDSS mass; dropped: J0008-0004, J0157-0056, J0216-0813, J0330-0020, J0903+4116, J0935-0003, J1525+3327, J2347-0005.
MPA to VAGC: minus the MPA minus VAGC offset of Mandelbaum's red bins (0.11 to 0.07), as planned.

Step 2, score165.py (T107's code; compare46 definitions executed, not imported): T107 reproduced exactly on its 70 lenses
(rms formula 0.1164, standard 0.1043, MOND 0.1706, stars 0.268). On the 62 lenses, rms in dex (mean error):
                         Auger masses            VAGC-scale masses
  formula                0.1197 (+0.068)         0.1302 (+0.089)
  standard halos         0.1066 (+0.051)         0.1151 (+0.070)
  MOND                   0.1672 (+0.138)         unchanged
  stars alone            0.2623 (+0.233)         unchanged
  formula minus standard +0.013 [0.008, 0.019]   +0.015 [0.010, 0.020]   (95% paired bootstrap)
Auger minus VAGC-scale mass: median +0.098 dex (mean 0.109, std 0.114, 16 to 84 percent -0.011 to +0.176); median
log M*: 11.345 (Auger), 11.239 (VAGC scale).
Look over M_t, formula rms: Auger 10.6: 0.1021, 11.0: 0.1052, 11.2: 0.1111, 11.339: 0.1197, 11.5: 0.1334, 11.7: 0.1503;
VAGC scale 0.1093, 0.1147, 0.1220, 0.1302, 0.1421, 0.1571. Gap at 11.339 to the best: 0.0176 (Auger), 0.0209 (VAGC).
Marks: (1) formula within 0.004 of standard halos: NOT met; (2) gap smaller on the VAGC scale: NOT met; (3) mean within
0.10: met. The forecast (masses about 0.1 dex lower, switch further off, gap wider) came true.

Reading: the lenses' pull toward a lower switch-over is not a units artifact; on the scale M_t was set on it grows a
little. Even standard halos, which have no switch, fall short by 0.07 dex on average on this scale, the sign expected
when lenses are found by their large Einstein radii (more mass at fixed light). The lenses cannot set M_t.

Look after the result (not in the plan; look165_vel.py, look165_vel.json): T112's Velander red-galaxy score with the
CFHTLenS stellar masses shifted by delta dex before they enter the halo.
  delta            0       -0.05   -0.10   -0.15   -0.20   -0.25
  formula chi2     76.5    50.3    40.0    44.3    61.2    88.4
  standard chi2    102.9   59.7    33.6    24.2    32.2    56.8
At delta = -0.10 the formula's deviations are +0.31, -0.03, -0.21, +0.05, +0.34 dex (S3 to S7).
Reading: if CFHTLenS masses sit 0.10 to 0.15 dex above the calibration scale, as the HST-based SLACS masses do, most of
Velander's pull on M_t goes away, but standard halos then fit these galaxies better than STASH (24 to 34 against 40 to
44). T112's statement that STASH beats standard halos on these red galaxies therefore depends on the stellar-mass scale
and should not be claimed without a direct cross-calibration of CFHTLenS and SDSS masses. Velander et al. (2014) state
systematic stellar-mass uncertainties of 0.15 dex (population models) and 0.14 dex (extinction law).

Bottom line: M_t stays as calibrated; neither outside sample can move it; T112's lead over standard halos is
scale-dependent.

Addendum (14:57 PST): the Velander look above is withdrawn. T168 matched 4,141 galaxies in CFHTLenS and SDSS: the offset is
not uniform (red: about zero near 10^10.8 to 10^11.1, +0.12 to +0.20 above 10^11.4), and on the matched scale STASH fits
Velander's red galaxies better than standard halos (20.3 against 45.0), with their best switch-over mass at the published
11.339. T112's lead over standard halos stands. The SLACS result above is unchanged.
