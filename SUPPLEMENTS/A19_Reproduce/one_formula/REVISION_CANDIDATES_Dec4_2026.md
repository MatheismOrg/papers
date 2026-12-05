# A19 (STASH): revision candidates from the post-submission follow-ups

Session SA73, 1 to 4 December 2026 (written 15:26 PST). The paper is at Physical Review D (DZ13775, "With editors");
nothing changes at the journal until the editor's decision. Every follow-up below had its plan hashed before scoring;
each folder here (named by its T number) holds the code, README and results. Scores (0 to 10) rate how much each item
belongs in a revision.

## 1. Stellar-mass scales (4 December)

Each relation in the comparison was set on its own stellar-mass scale:
- STASH's stellar rule: SPARC disks, M* = 0.5 L[3.6].
- STASH's switch-over mass M_t: NYU-VAGC masses of the SDSS red centrals (Mandelbaum et al. 2016).
- The Moster relation (standard halos, and STASH's high-mass branch): the Li and White (2009) stellar mass function with
  masses from SDSS r-band model luminosities (Guo et al. 2010), which is the VAGC scale plus about 0.03 dex for big red
  galaxies (T172).

Measured offsets, same galaxies matched across catalogs:
- KiDS-bright lens masses, built as Brouwer et al. (2021) built them, minus VAGC: red +0.09 to +0.17 dex below 10^11
  suns, -0.00 to -0.08 above; blue about 0 (T170, 8,733 galaxies).
- CFHTLenS (Velander et al. 2014) minus VAGC: red about 0 near 10^10.8 to 10^11.1 and +0.12 to +0.20 above 10^11.4;
  blue -0.11 to -0.23 (T168, 4,141 galaxies).
- SLACS (Auger et al. 2009) minus VAGC: +0.10 (T165, 62 lenses).
- GAMA (Taylor et al. 2011) minus VAGC: blue about 0, red +0.04 to +0.11 (T169, 13,886 galaxies).
- SPARC 0.5 L[3.6] minus the NASA-Sloan Atlas (optical kcorrect): +0.18 dex (elliptical Petrosian) or +0.10 (Sersic) for
  the same 94 benchmark disks (T173).

What this does to the headline comparisons:
- KiDS lensing with each recipe on its own scale: STASH 67, MOND 89, standard halos 104 (paper: 64.5, 89.0, 103.6). The
  paper's order and numbers stand (T170, T172). Revision: one sentence and a note. 8/10.
- With the lensing disks also moved to the rule's SPARC scale, STASH's halos for SDSS blue centrals at 3 to 10 x 10^10
  suns sit 0.37 dex above the lensing masses (0.24 on the published inputs): forecast 4 (a predicted miss of 0.1 to 0.3
  dex) is larger on one scale (T173). Revision: state the offset where the rule is carried to lensing and widen
  forecast 4. 8/10.
- Withdrawn along the way: T169 to T171 (stand-in scales) and T165's uniform-shift look at Velander's red galaxies.

## 2. The switch-over mass (T165, T168)

- The SLACS strong lenses pull M_t lower on any scale, and even standard halos fall short of them by 0.07 dex: lens
  selection, not a scale artifact.
- Velander's red CFHTLenS galaxies, put on SDSS's scale by the direct match, recover the published M_t (11.339 is the
  minimum of the grid) and favor STASH over standard halos (chi2 20.3 against 45.0; 76.5 against 102.9 on their native
  masses). Revision sentence: 8/10.

## 3. Lensing contamination by satellites (T159 to T164, T166)

- One shared, marginalized allowance for lenses that are really satellites (share up to 20 percent, hosts 10^12.5 to
  10^14 suns, three offset spreads): marginal -2 ln L on published masses STASH 54.6, STASH-2 50.3, MOND 54.6, standard
  halos 104.9. The STASH versus MOND order depends on the host prior (-1.9 to +4.2). With each recipe on its own scale
  STASH leads MOND by 4 to 7. Revision: KiDS alone does not separate STASH from MOND once contamination is allowed;
  STASH's edge over MOND rests on the dwarfs and clusters. 8/10.
- The lightest KiDS stack fails for every model because of one negative point, which the paper already sets aside
  (Table 9). No change.

## 4. STASH-2 (post hoc candidate, frozen in T162)

Gas-rich disks only: halo mass times 10^(-0.1495 g) and concentration times 1.15^g, with g = (1 - (M*/M_p)^50)(1 - q).
The direction came from Reyes et al. (2012), the size from KiDS late-type profiles.
- Unused Velander blue galaxies: native chi2 8.85 against STASH 9.91 and standard halos 6.94 (T163, 2 of 3 marks); on
  SDSS's scale 11.1 against 21.6 and 12.3 (T168).
- KiDS with the shared allowance: best of the four (46 to 50).
- On the rule's SPARC scale it covers only part of the disk-halo gap (+0.21 dex left, T173).
Revision: include as a labeled post hoc candidate, not a replacement.

## 5. Clusters (T156, T158)

A gas step, M200 = 40 x the baryons inside 500 kpc, calibrated on 11 CLASH clusters, predicts 31 XXL clusters with rms
0.249 dex against STASH's 0.325 and ranks them better (Spearman 0.57 against 0.29). The level is uncertain by 0.06 dex;
the ranking is robust. Revision: candidate for the cluster branch, reported separately.

## 6. Other items

- Size trend at fixed stellar mass (T132 to T136): one disk-formation model gives both signs; the forecast direction
  holds on SPARC but is not established. Revision sentences: 8/10.
- Asadi et al. (2026, arXiv:2611.15852, nuclear atomic dark matter) as a particle model whose halos STASH's could test:
  5/10.
- Dwarfs' size trend (Table 11, forecast 2): still untestable; only five dwarfs qualify.

## 7. Added later on 4 December (15:44 PST): lensing by galaxy type and the stray-lens allowance (T177 to T180)

- KiDS lensing by type (Brouwer et al. 2021, Fig. 8; published masses, no allowance): disk-type lenses MOND 23.6, STASH-2
  35.8, STASH 47.7, standard halos 126.0; early types standard halos 15.3, STASH 17.5, MOND 92.1. STASH leads only on the
  pooled stacks. Revision: give every model's per-type scores next to the pooled ones. 8/10 (T177).
- No NFW halo along the rotation-curve trade between mass and concentration fits disk lensing as well as MOND (best 35.8,
  STASH-2's point; 41.8 on the rule's SPARC scale): the open point is the halo's outer profile (T178). 8/10.
- The lensing ranking depends on the stray-lens allowance: none (paper): STASH ahead; flat up to 20 percent: STASH, STASH-2
  and MOND level (T164, T179); calibrated on Brouwer et al.'s MICE test (27 of 168 settings): stellar-mass stacks STASH
  56.7, STASH-2 59.8, MOND 60.6, standard 103.3; by type STASH-2 47.8, STASH 63.1, MOND 79.6, standard 144.9 (T180).
  Revision: show all three and say the ranking depends on the allowance. 8/10.
- Forecast 6 (MaNGA centrals from deeper single-Sersic fits) with the Siena Galaxy Atlas 2020 Tractor fits: undecided
  (error 0.106, correlation 0.42 on 27 free fits); these fits keep only 66 to 77 percent of the light, so not a clean
  test (T176). 6/10.
- Forecast 9 (cusp against self-interaction cores on new gas-poor dwarfs), first test on 35 Virgo dwarf ellipticals
  (SMAKCED): formula 0.190 dex against 0.189; fails as worded by 0.002 (95 percent -0.015 to +0.017); the cores center
  the mean (formula overshoots by 0.05 dex) but the scatter swamps it. Report the formal failure and its lack of power
  (T181). 8/10.
- Forecast 9, further tests (T182): 30 Fornax early-type dwarfs (SAMI-Fornax II): cusps better by 0.026 dex, range
  -0.062 to +0.009, undecided; 15 UDGs (Gannon et al. 2024): an exact tie, because their measured radius lies near or
  outside the self-interaction core, where the enclosed mass is the cold halo's; pooled with T181 (80): -0.009, range
  -0.025 to +0.005, undecided. Restate forecast 9 to require compact dwarfs (radius well inside the core) and about 60
  galaxies. 8/10. Look: MOND's relation (no external field) has the lowest error on the 80 (formula minus MOND +0.025,
  +0.003 to +0.045), driven by the UDGs, which every model overshoots (formula by 0.28 dex); state as a limit. 7/10.
- Forecast 9 on 103 compact dwarf early types (T183: Virgo 35, Fornax 30, Coma 38): cusps ahead of the self-interaction
  cores by 0.013 dex, range -0.029 to +0.001, undecided on the edge; about 130 such dwarfs would settle it if the gap
  holds. Formula, MOND's relation and standard halos tie within 0.01 dex there; the cores are worst. 8/10.
- Forecast 10 and the Andromeda dwarfs (T185): not testable yet (the 11 Andromeda dwarf spheroidals with 2021-2026
  GravSphere densities formed stars for 6.5 to 8.3 Gyr, not 9). But on all 11 the formula's cusps are about three times
  too dense at 150 pc (mean -0.47 dex, rms 0.56; 8 of 11 lower by 0.2 dex or more), while the published history recipe
  fits with nothing fitted (rms 0.22; difference +0.35, range +0.20 to +0.45). The gas gate misses something in gas-free
  dwarfs (history or tides); say so in Section 6.5 and at forecast 10. 9/10.
- History cores in gas-free dwarfs keep the dwarf scores (T186): on 27 dwarfs with a star-formation time, the published
  history recipe (nothing fitted) gives 0.290 dex on the dispersion points against the formula's 0.311 (-0.021, range
  -0.058 to +0.022: keeps), and cuts the central-density error on 19 dwarf spheroidals from 0.45 to 0.19 dex.
  Self-interaction costs (+0.042, +0.006 to +0.085). Revision: use the history recipe where a time exists. 9/10.
- Control (T187): the history recipe with each dwarf's own star-formation time (0.188 dex on 19 central densities) beats
  the same recipe with one time for all (0.221 to 0.233) and shuffled times (p = 0.011): the cores of gas-free dwarfs
  follow their star-formation history, not merely the presence of a core. "Cores follow the gas" becomes "cores follow
  the baryons: cold gas in disks, star-formation history in gas-free dwarfs". 9/10 (with T185, T186).
- CORRECTION (T189) to the T186-T187 lines above: with Hayashi et al.'s densities for the same Milky Way eight, own
  history = one shared time (0.184 vs 0.182); adding ultra-faint dwarfs (Antlia 2 and Crater 2, tidal giants, more than
  1 dex below any cusp) makes a core everywhere beat history (0.269 vs 0.409 on 25; p 0.77). "Cores follow the history"
  is not established. Robust: the formula's cusps overpredict many gas-free satellites' central densities; a history core
  repairs Andromeda's without hurting the dispersion scores; history versus tides is open. Use this wording. 9/10.
- MOND on the new dwarfs, refined (T193): MOND's relation (the paper's RAR form) ties the formula on 103 compact dwarfs
  (+0.007, -0.002 to +0.018) and beats it on all 118 only through the 15 UDGs; the paper's isolated deep-MOND estimate
  is worse than the formula on the compact dwarfs (-0.030, -0.058 to -0.003) and tied overall. State both. 7/10.
- Size pattern on new dwarfs (T195): at fixed stellar mass the formula's residuals fall with R_e by -0.44 dex per dex
  (-0.75 to -0.16) on 118 gas-poor dwarfs outside the paper's samples, as in its Milky Way satellites; standard and
  self-interacting halos show it as strongly (-0.56, -0.55), MOND's relation half as much (-0.22, range includes zero).
  The pattern belongs to halo models generally. 8/10.
- Size pattern and cores (T196): a core that grows with the galaxy (history recipe at its largest) moves the size slope
  only from -0.44 to -0.36 on the 118 new dwarfs (range still excludes zero); on the paper's 27 dwarfs with times, -0.75
  to -0.68 with own histories. The size pattern is not a cusp-core matter. 7/10 (one sentence beside T195's).
- Forecast 3 on X-COP (T198): 12 clusters chosen by Planck SZ signal, 48 points at 100-600 kpc, gas and brightest galaxy
  (2MASS K) counted: offset -0.039 dex (meets the 0.05 mark), error 0.133 (misses 0.13 by 0.003; failing mark 0.16):
  not decided, on the edge; holds with M/L_K 0.6. Two low-concentration mergers (A1644, A2255) carry most of the error.
  Formula = standard halos here (switch on); MOND's relation leaves a factor 2.8. 8/10.
- Milky Way (T200): with the final formula and McMillan's baryons the paper's statement stands on Eilers et al. (2019)
  (6.5 percent low inside 15 kpc, 1 percent beyond) and nearly on the Gaia DR3 curve of Ou et al. (2023) (8 percent low
  inside 15 kpc, 2 percent beyond); the model is flatter than the measured decline at 23-27 kpc (12-15 percent high at
  the last two points). The outer average would take a 2.0-2.2e12 NFW halo; the tension is profile, not mass. 5/10.
- Gas step on X-COP (T201): M200 = 10^1.606 x baryons inside 500 kpc (T156, set on CLASH lensing) on 12 X-COP clusters:
  mean +0.005, rms 0.103, Spearman +0.62, 3 of 3 marks (formula's halo masses: +0.04, 0.166, -0.11). Second sample after
  XXL. Caveat: X-COP masses are hydrostatic and share the gas data. 8/10.
- X-COP accelerations with the gas step's halo (T202): offset -0.052, error 0.128, as near the edge as the formula
  (-0.039, 0.133). The gas step fixes masses, not profiles: the two low-concentration mergers set forecast 3's error.
  One sentence beside T198. 6/10.
- Gas step against independent weak-lensing masses (T203, LoCuSS, 41 clusters): mean +0.017, rms 0.173, Spearman 0.35:
  2 of 3 marks (formula's route: +0.047, 0.183, 0.06). Level transfers; ranking weak over a narrow mass range. 8/10 with
  T156 and T201.
- Size term refit for dwarfs (T205): the paper's 75 dwarfs prefer C_d = -0.43 (disks -0.71); held out on 118 new dwarfs
  it changes nothing (0.3397 to 0.3392) and the size slope stays (-0.47). With T196, the size pattern is beyond the
  formula's present ingredients; keep it as a stated open point. 6/10 (one sentence).
- Dwarf lensing halos (T207, Treiber et al. 2025, DESI and DES, log M* 8.0-10.1): the formula's halos are heavier than
  measured by 0.24 dex on SPARC's scale (chi2 4.0 per bin; MIXED) or 0.15 on the DESI masses as they are (1.8); the
  excess grows with mass toward forecast 4's range. Standard halos -0.10 (1.4; AGREES). Beside forecast 4. 8/10.
- CORRECTION to the T207 line (T208): T207 left out the frozen formula's gas term 10^(t w) for gas-rich dwarfs. With it
  the formula's halos are heavier than measured by 0.29 dex on SPARC's scale (chi2 4.7 per bin; MIXED) or 0.20 on the
  DESI masses (2.25; MIXED), already 0.1 to 0.2 dex at log M* 8.0-8.3 (inside those bins' errors). Standard halos -0.10
  (AGREES). These numbers replace T207's. 8/10.
- Size split of dwarf lensing (T209, Treiber et al. 2025 Figure 9, digitized): DESI dwarfs split by size (a factor 2.15)
  at matched stellar mass and color: small minus large -0.04 +- 0.15 dex against the formula's +0.17 (1.4 errors; not
  decided); with the DES surface-brightness split (+0.05 +- 0.07, halves' sizes assumed like DESI's) about 2 errors
  below. Color split: no difference at matched stellar mass (not a test without sizes). One sentence beside the size
  pattern, and an LSST forecast. 5/10.
- Forecast 6 tested (T210): single-Sersic fits to the Siena Galaxy Atlas 2020 ellipse photometry (DESI Legacy Surveys DR9
  images, 44 of the 50 MaNGA central galaxies) give an error of 0.089 dex and a correlation with size of 0.13: the
  forecast HOLDS on its marks (bootstrap ranges reach them). The deep photometry carries 0.84 of NSA's light with R_e
  0.175 dex smaller. Formula = standard halos here; MOND 0.18. 8/10.
- QUALIFICATION of the T210 line (T211, preset rule): the pass is FRAGILE: it holds in r and g with the cumulative
  profiles (0.085 to 0.089 dex), fails in z on the error mark (0.1162; the z fits carry 0.65 of NSA's z light) and with
  the outer isophotes alone (0.174). In every band the size trend is gone (correlation 0.13 to 0.15). Wording: the size
  trend disappears; the error meets the forecast in r and g, not in z. 8/10.
- STASH-2 on new data (T212): the frozen STASH-2 candidate (gas-holding galaxies' halos 0.1495 dex lighter, set at
  higher masses) on the DESI and DES dwarf lensing masses, not used for it: -0.14 (chi2 1.4 per bin) on SPARC's scale and
  -0.06 (1.1) on DESI masses: AGREES on both, like standard halos (-0.10, 1.4); STASH MIXED (-0.29, -0.20). First
  independent support for STASH-2. 8/10 (if STASH-2 is offered in the revision).
- CORRECTION to the T212 line: it is STASH-2's second test on unused data, not the first (T163, Velander blue bins:
  chi2 8.85 vs STASH 9.91, standard 6.94; 2 of 3 marks). T212 is the clearer support.
- STASH-2 on the Milky Way (T215, unused for it): halo 1.3e12 (30 percent lighter, 15 percent more concentrated) fits the
  Eilers and Ou curves as well as STASH (rms 0.053 vs 0.055; 0.061 vs 0.063): tied. 4/10 (if STASH-2 is offered).
- STASH-2 on Iorio et al.'s eight gas-rich dwarfs outside SPARC (T216, unused for it): 0.322 against STASH 0.308 dex
  (+0.014, range +0.001 to +0.023; 6 of 8 worse): STASH-2 WORSE on inner rotation curves (its 1.15 concentration factor),
  while better on dwarf lensing (T212). 6/10 (if STASH-2 is offered).
- STASH-2 on CFHTLenS blue lenses, Hudson et al. 2015 Table 2 (T217; named in the freeze): 13 bins at z 0.2 to 0.8:
  chi2 12.4 (STASH 28.4, standard halos 32.6; 95th percentile 22.4); mean deviation -0.04 (STASH +0.11); 3 of 3 marks on
  every variant (xGASS gas, SPARC-scale masses). Lowest slice overlaps Velander's survey. 8/10 (if STASH-2 is offered).
- STASH-2 taken apart (T218, a look): on Iorio's dwarfs the mass factor alone ties or helps (0.296 vs 0.308) and the
  concentration factor alone hurts (0.339); on the Milky Way the reverse (mass only 0.073 vs 0.055; concentration only
  0.046). Keep STASH-2 as frozen if offered, and report the dwarf rotation-curve cost. 5/10.
- Forecast 6, why z fails (T219): not NSA's z fluxes (NSA r - z agrees with SDSS cModel within 0.03 mag); the atlas's own
  z band is the outlier (r - z 0.19 mag bluer than SDSS's inside the same isophote; g - r agrees). Wording: the error
  meets the forecast in g and r; the z-band miss points to the deep images' z photometry. 6/10.
- Forecast 3 mass scale (T220): on NSA Sersic masses (7 X-COP brightest galaxies in SDSS) the 2MASS masses come down 0.10
  dex (M/L_K 0.635): error 0.1303 against the 0.13 mark (not decided by 0.0003); on NSA Petrosian masses 0.1293 (holds).
  The forecast sits on its line on every scale; offsets -0.01 to -0.04. 5/10.
- FORECAST 9 HOLDS (T224): adding Penny et al. (2015) group and Virgo dwarfs (12, none in SMAKCED) to T183's 103: formula
  minus self-interaction -0.020 (95 percent -0.035 to -0.006) on 115: holds as worded; every check holds (M* at 10 and 3
  Gyr, sigma_ap, without the two cEs; a look with the three upper limits: -0.019). The 12 alone: -0.064. T181's formal
  failure on Virgo alone stays on record; the formula ties MOND on the pooled set. 9/10.
- Forecast 9 CONFIRMED (T225): 13 more dwarfs (Geha et al. 2003 Virgo dEs not in SMAKCED; Penny et al. 2014 Perseus):
  pooled 128: -0.020 (-0.035 to -0.007), holds on every check (M/L_V 1.5, 3; without rotating). The 13 alone lean to
  cusps (-0.033, undecided; -0.052 holds at M/L 1.5; +0.001 at M/L 3). 9/10.
- Self-interaction limit from the 128 dwarfs (T226, a look): cored halos disfavored from s0 = 0.3 cm^2/g up (formula minus
  SIDM -0.004 at 0.3, -0.020 at 1, -0.045 at 3, each range below zero); 0.1 indistinguishable. One sentence with
  forecast 9: self-interaction below about 0.3 cm^2/g at dwarf speeds. 6/10.
- Fuzzy dark matter on the 128 dwarfs (T227, a look): only m22 = 0.5 disfavored (-0.039, range below zero); m22 1 and 2
  tie; 5 to 20 fit as well as the cusps or slightly better (+0.005 to +0.008, ranges touching zero). The solitons are
  denser than the cusps; the compact dwarfs do not repeat the paper's case against fuzzy dark matter (from disks). 5/10.
- Warm dark matter on the 128 dwarfs (T228, a look): 1 keV disfavored (-0.033); 2 keV and heavier indistinguishable from
  cold. With T226 and T227: the compact dwarfs limit self-interaction (below about 0.3 cm^2/g) much more than warm or
  fuzzy dark matter. 4/10.
- VIRUS-dE dark-matter densities (T229, a look): nine gas-free Virgo dEs (orbit-superposition models): the formula's cusps
  give twice the measured dark matter inside 1 r_e (mean -0.29 dex; -0.47 at 0.8 kpc); self-interaction 1 cm^2/g -0.10;
  Moster -0.23. Forecast 10's failure mode in Virgo dEs, beside Andromeda's dSphs (T185); contrasts with forecast 9's
  total accelerations (stars/DM split differs). 8/10.
- Forecast 9 by environment (T230, a look): the cusps' lead is broad: clusters alone (122) -0.019 (-0.033, -0.006);
  Virgo (51) -0.024 (range below zero); Fornax -0.026, Coma -0.014 lean the same way; groups (6) -0.054; Perseus (3)
  +0.019. The formula's total pull is right within 0.04 dex on average; cores fall short by 0.08-0.10. 6/10.
- VIRUS-dE star/dark-matter split (T231, a look): the nine dEs hold the formula's total mass inside 1 r_e (mean -0.055
  dex, median +0.009, rms 0.15; -0.09 with their own stars in place of the Plummer stand-in); stars +0.08, dark matter
  -0.29; dark-matter fraction 0.34 against the formula's 0.51; the dark-matter gap follows the models' IMF factor
  (alpha_IMF 0.5 to 2.8, correlation -0.54). Reading by the plan's rule: split. Forecast 10 as worded depends on the
  split where stars dominate: state it on the total mass inside r_e, or with stars at one fixed IMF, and keep the
  density version for dark-matter-dominated dwarfs (where T185's Andromeda gap remains). 7/10.
  Note: VW-I's stellar masses are the dynamical ones (alpha_IMF times Kroupa), which the formula was fed in T229 and
  here; with Kroupa masses the result stands (total -0.07, dark matter -0.30). T229's "contrast with forecast 9" is a
  split, not a different total.
- Rys et al. (2014) dEs (T232, a look): JAM masses from low-resolution SAURON data put the formula 0.11 dex low (rule:
  formula low, at the line; 0.098 with m_r luminosities); cores fare worse (rms 0.202 against 0.167); dark-matter share
  0.64 (population stars) against the formula's 0.54. Their dispersions squared run 0.15 dex above forecast 9's for the
  seven shared galaxies, as VIRUS-dE (App. B) warns for low-resolution data. Methods sentence: forecast-9 dispersions
  should come from spectra whose instrumental dispersion lies well below the galaxies'. 4/10.
- Forecast 9 by spectral resolution (T233, a look; not blind): without SMAKCED (instrumental dispersions 44 to 69 km/s;
  median measured dispersion 0.73 of the instrument's), the 93 dwarfs measured at 27 km/s or sharper give -0.0255
  (-0.042, -0.010): holds; SMAKCED alone +0.0018 (tie); Geha's sharper values for seven SMAKCED galaxies (dispersions
  squared 0.07 dex lower) keep it at -0.026. The blur does not manufacture the cusps' lead. One sentence beside
  forecast 9. 6/10.
- Forecast 9 across teams (T234, a look; not blind): a two-level bootstrap (six teams, then galaxies) gives -0.0204
  (-0.0458, -0.0029), 1.1 percent of draws above zero: holds; five teams (Geha with Perseus) the same; leave-one-team-
  out: all six hold (-0.015 to -0.026); teams weighted equally -0.022, four of six favor the cusps. Join with T233 in
  one sentence. 6/10.
- STASH-2 on DESI DR1 dwarf lensing with SDSS shear (T235, Shao, Zu et al. 2026, arXiv:2609.04351; third unused-data
  test): four dwarf bins (log M* 8.1 to 9.9), centrals, M200m: STASH -0.378 (chi2 2.04, DISAGREES), STASH-2 -0.222
  (0.84, MIXED, 0.02 outside AGREES), Moster -0.162 (AGREES) on SPARC's scale; survey masses: STASH -0.29 (MIXED),
  STASH-2 -0.14 (AGREES), Moster -0.16. STASH-2 removes 0.15 to 0.16 dex in every bin; these data sit lower than all
  three recipes. With T212 beside forecast 4. 6/10.
- Stellar-mass ladder for dwarf lensing (T237, a calibration): MPA/JHU minus NSA = -0.130 (elliptical Petrosian) and
  -0.163 (Sersic) at log M* 8 to 10 (60,844 SDSS galaxies, z below 0.05); with T173's SPARC minus NSA, the step from
  MPA/JHU-scale masses to SPARC's is +0.307 or +0.263, not +0.14. T235 at those steps: STASH-2 -0.326 (DISAGREES) and
  -0.298 (MIXED at the line); STASH -0.48 and -0.45. CORRECTION to the T235 line's weight: STASH-2's third unused-data
  test is MIXED to DISAGREES on the measured ladder, AGREES only on the survey masses. T212 needs the same ladder check
  for SAGA-like masses. 7/10.
- Stellar-mass ladder for Treiber et al. (T238, a calibration): SAGA recipe minus NSA = -0.081 (elpetro) and -0.075
  (Sersic) at log M* 8.2 to 9.8 (mean of the two masses; 60,678 and 56,285 SDSS galaxies); T212's step becomes +0.258
  or +0.175 (not +0.14). T212 there: STASH-2 -0.214 (chi2 2.63, MIXED) or -0.162 (1.65, AGREES); STASH -0.36 or -0.31
  (DISAGREES); Moster -0.10 (AGREES). CORRECTION to the T212 lines' weight ("AGREES", "clearer support"): on the
  measured ladder STASH-2's dwarf agreement is borderline; with T237, STASH-2 leaves 0.16 to 0.33 dex of the dwarf
  excess (published STASH 0.31 to 0.48). Wording for the revision: STASH-2 roughly halves the dwarf excess. 7/10.
- CFHTLenS ladder (T239): no cross-calibration of the CFHTLenS LePhare masses to SDSS/MPA-JHU/NSA exists in Hudson et
  al. (2015), and these lenses lie beyond the NSA, so not measured. Sensitivity look: T217's STASH-2 3 of 3 holds for
  steps up to +0.18 and drops to 2 of 3 at +0.26 to +0.31 (chi2 38 to 56 against 22.4; mean +0.13 to +0.16); STASH
  chi2 150 to 188. So STASH-2's lensing record for star-forming galaxies (T163, T212, T217, T235) rests on the
  stellar-mass ladder: always about 0.15 dex better than STASH, and agreeing only if the optical-to-SPARC step is
  small (below about 0.18). 7/10, with T237 and T238.
- Direct stellar-mass ladder (T240, a calibration; CORRECTS T237 and T238): SPARC (0.5 L[3.6]) minus SAGA-recipe masses
  from the deep SGA-2020 photometry of 123 SPARC galaxies = +0.143 (+0.108, +0.164); +0.114 below 10^9.5 suns, +0.145
  above. The routes through the NSA (+0.26 to +0.31) overstated the step by about 0.11 dex (T173's SPARC-minus-NSA was
  taken on large nearby disks whose NSA photometry misses light). T212 at +0.143: STASH-2 -0.142 AGREES (T212 stands;
  T238's "borderline" withdrawn). Shao et al. at +0.192 (direct step plus the same-sample SAGA-minus-MPA/JHU offset,
  +0.049): STASH-2 -0.254 MIXED, STASH -0.410 DISAGREES, Moster -0.162 AGREES (T237's -0.30 to -0.33 withdrawn).
  Wording for the revision: STASH-2 agrees with Treiber et al.'s dwarf lensing and is 0.25 dex heavy on Shao et al.'s;
  it removes 0.15 to 0.16 dex of the published formula's excess in every bin. 7/10.
- Forecast 4 on the direct ladder (T241; CORRECTS T173's 0.37): Mandelbaum et al. (2016) blue centrals at 3 to 10 x
  10^10 suns with the VAGC masses moved by the direct method step (+0.062 elpetro route, +0.068 Sersic route; T240 with
  T238's same-photometry offset) instead of T173's +0.177: STASH +0.282 / +0.286 (inside the forecast's 0.1 to 0.3),
  STASH-2 +0.126 / +0.130. Wording: forecast 4's predicted failure is confirmed at 0.28 to 0.29 dex on the measured
  ladder (0.24 on the published inputs), as forecast. 7/10.
- KiDS-1000 on the direct ladder (T242, completes T241's correction of T173): late-type step +0.062/+0.068 instead of
  +0.177: STASH chi2 at f = 0 64.5 (T170 67.3, T173 62.7), marginal 53.0 (50.2, 59.8); STASH-2 f = 0 79.9, marginal
  49.2 (3.8 below STASH). T173's KiDS pattern holds in a weaker form. 3/10.
- CORRECTION to the T235 line ("third unused-data test"): STASH-2's unused-data record before T235 was T163 (Velander
  2 of 3), T212 (Treiber, agrees), T215 (Milky Way, tie), T216 (Iorio outside dwarfs, slightly worse) and T217 (Hudson
  CFHTLenS, 3 of 3); T235 is the sixth. (T243: Loubser et al. 2020 cover 5 of the 12 X-COP BCGs but give stellar
  masses only inside 15 kpc; forecast 3 not rerun.)
- T178 on the direct ladder (T245): KiDS disk-type lensing along the rotation-curve line, late-type step +0.062/+0.068
  instead of +0.177: best chi2 37.6/37.9 at F 1.2-1.25 (inside the line, next to STASH-2's 1.15), against 41.8 at the
  edge in T178 and 35.8 on published masses; MOND 23.6. T178's statement (no rotation-curve-keeping NFW halo fits disk
  lensing as well as MOND) stands. 4/10.
