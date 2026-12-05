T240 (session SA73, 5 December 2026, written at 02:58 PST), queue item 55: a calibration, the base of the stellar-mass
ladder measured directly, without the NSA: SPARC's masses (0.5 L[3.6]) against SAGA-recipe masses (Mao et al. 2021,
the recipe of Treiber et al.'s DESI masses) from the deep Siena Galaxy Atlas 2020 photometry of the same galaxies.

Plan: PROTOCOL_T240.txt, sha256 6e9669fa937e9eca00537d8f6520335a2f2527eab6f4028df47ae47e14a434c1, before the match.
Data: SPARC table 1 (175 galaxies, SIMBAD positions) and SGA-2020 ELLIPSE g and r curve-of-growth totals with TRACTOR
Galactic transmissions; 123 SPARC galaxies matched within 30 arcsec (median separation 1.9 arcsec) with ELLIPSEBIT 0.
ladder240.py -> res240.json (T207's and T212's definitions loaded without rewriting their results, checked by md5).

Results (Delta = log SPARC minus log SAGA recipe, dex; median, bootstrap 95 percent range):
  all 123                 +0.143 (+0.108, +0.164); 16th-84th percentile -0.03 to +0.28
  quality 1 and 2 (115)   +0.139 (+0.107, +0.164)
  below 10^9.5 (68)       +0.114 (+0.078, +0.178)
  above 10^9.5 (55)       +0.145 (+0.115, +0.164)
  T212 rerun at +0.143: STASH -0.292 (MIXED), STASH-2 -0.142 (chi2 1.40, AGREES), Moster -0.102 (AGREES).
Look added after the run (look240_t235.py -> look240_t235.json): the step for MPA/JHU-scale masses from this direct
value plus the same-sample SAGA-minus-MPA/JHU offset of T237 and T238 (-0.081 - (-0.130) = +0.049) is +0.192; T235
there: STASH -0.410 (DISAGREES), STASH-2 -0.254 (chi2 1.05, MIXED), Moster -0.162 (AGREES).

Reading: the direct step for SAGA-recipe masses is +0.14, the value T207 and T212 assumed, so T212's verdict (STASH-2
AGREES with Treiber et al.'s dwarfs) stands. The routes through the NSA in T237 and T238 (+0.26 to +0.31) overstated
the step by about 0.11 dex: T173's SPARC-minus-NSA (+0.177) was measured on large nearby disks, where the NSA
photometry misses light (T173's own caveat), while T238's SAGA-minus-NSA used the NSA's photometry on both sides. So:
  - T238's "borderline" for STASH-2 on Treiber et al. is withdrawn (direct step: AGREES, -0.14).
  - T237's step for Shao et al.'s MPA/JHU-scale masses becomes about +0.19, not +0.26 to +0.31: STASH-2 -0.25 there
    (MIXED), not -0.30 to -0.33; STASH -0.41.
  - T239's sensitivity stands as a sensitivity: T217 holds 3 of 3 up to steps of about +0.18.
Overall for STASH-2 on dwarf lensing: AGREES with Treiber et al. (-0.14), MIXED on Shao et al. (-0.25); it removes
0.15 to 0.16 dex of the published formula's excess in every bin; standard halos stay within 0.10 to 0.16.

Revision candidate, 7/10 (replaces T237's and T238's ladder numbers): the step from optical dwarf masses to SPARC's
3.6 micron scale, measured directly on SPARC galaxies with the deep Siena Galaxy Atlas photometry, is +0.14 dex
(+0.11 below 10^9.5 suns) for the SAGA recipe and about +0.19 for MPA/JHU-calibrated masses.
