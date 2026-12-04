T181: the paper's ninth forecast on 35 Virgo dwarf early-type galaxies (SMAKCED): cusp versus self-interacting core
Follow-up after publication (SA73, 4 December 2026; plan 15:47 PST, addendum 15:49 PST, results 15:49 PST; written
15:50 PST). Not in the paper. Plan: PROTOCOL_T181.txt (SHA-256 ff9f91feb3e75513716d590d58fcb354a855d952def2d9c44b84811301c58f9a)
and PROTOCOL_T181_ADDENDUM.txt (1d2d7788118d49556931218438536e485d3c9c10e569d3007ec31fc0ce936a96), both before any score.

Data: Toloba et al. (2014, ApJS 215, 17; arXiv:1410.1550), Tables 4 and 8 read from the ar5iv HTML (tables181.py ->
smakced_tables.json). 39 dEs; the four with emission lines (VCC 170, 781, 1304, 1684) left out: 35. Distance 16.5 Mpc.
The addendum explains the stellar mass: Table 8's own stellar-mass column is out of order in the HTML, so M* = 2 M_e
(1 - f_DM) from its other columns (M*/L_r 0.98 to 2.08), with M* = 1.53 L_r as a check. log M* 8.57 to 9.48.
Construction as the paper's dwarfs: r = 4/3 R_e, g_obs = 3 sigma_e^2 / r, g_bar = G (M*/2) / r^2. Formula: the final
formula, frozen, M_p = M*, no subhalo factor (other group). Self-interaction: sidm64.py's method, sigma/m = 1 / (1 +
(v/344 km/s)^2) cm^2/g, t_age 10 Gyr; all 35 solved (flag ok). score181.py -> res181.json.

Results, error in dex (mean error):
                          formula          SIDM 1 cm^2/g    standard halos   MOND, no external field
  primary (M_e, f_DM)     0.190 (-0.054)   0.189 (-0.000)   0.186 (-0.024)   0.186 (-0.057)
  check (1.53 L_r)        0.204 (-0.054)   0.205 (+0.002)   0.200 (-0.022)   0.198 (-0.060)
Formula minus SIDM: primary +0.0018 (95 percent -0.015 to +0.017); check -0.0007 (-0.018 to +0.016).
Verdict as worded (holds: formula lower with the range below zero; fails: SIDM lower): primary FAILS, by 0.002 dex;
check UNDECIDED.

Reading: as worded, the forecast fails on the primary masses, but only by 0.002 dex with a range that spans zero both
ways. The self-interaction cores are large (core radius about three times r) and lower the predicted acceleration
by about 0.05 dex on average, which centers the cored halos on the data (mean -0.000 against the formula's -0.054);
but the galaxy-to-galaxy scatter of 0.18 to 0.20 dex swamps that shift, so the rms barely differ. Inside r the stars
supply about 40 percent of the acceleration. Cluster dwarfs may also have had their inner halos heated or stripped.
A sharper test needs dwarfs where dark matter dominates inside R_e and the scatter is smaller.
