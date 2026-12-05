T237 (session SA73, 5 December 2026, written at 01:56 PST): a calibration, not a test of the formula. Where do MPA/JHU
stellar masses sit against the NASA-Sloan Atlas (NSA) masses at dwarf masses? It decides the step from Shao, Zu et al.'s
masses (calibrated to MPA/JHU; T235) to SPARC's scale, which T235 took as +0.14 (primary) and 0 (check).

Plan: PROTOCOL_T237.txt, sha256 15916c2705200eda56caf29a6768af81ea775ca99f643d23c7ffae304feffbe5 (its clock header was
corrected from 01:57 to 01:54 PST before the query was run, and the hash recomputed).
Data: fetch237.py: one SkyServer DR17 query, the NSA joined to SpecObjAll (plate, MJD, fiber) and galSpecExtra
(MPA/JHU lgm_tot_p50): 60,844 galaxies at 0.005 < z < 0.05 with MPA/JHU log mass 8 to 10 (nsa_mpa.csv, 4.3 MB, kept in
the cloud scratch area, not published). NSA masses (h^-2 M_sun, as T173 treated them) moved to h 0.7 by +0.310.
off237.py -> res237.json; rerun237.py -> rerun237.json.

Results (x = MPA/JHU minus NSA, log mass, median with bootstrap 95 percent range):
  NSA elliptical Petrosian   x = -0.130 (-0.132, -0.129); by MPA/JHU mass 8.0-8.5 -0.277, 8.5-9.0 -0.205, 9.0-9.5
                             -0.148, 9.5-10.0 -0.063
  NSA Sersic                 x = -0.163 (-0.164, -0.161); by bin -0.223, -0.208, -0.182, -0.112
  Look added after the run (both masses inside 8.2 to 9.8, to blunt the selection on MPA/JHU mass): -0.142 and -0.165.
  (The trend across bins is partly the selection on one of the two masses; the overall offset holds in the look.)
So the step from MPA/JHU-scale masses to SPARC's scale, with T173's SPARC minus NSA, is 0.177 + 0.130 = 0.307 (elliptical
Petrosian route) or 0.100 + 0.163 = 0.263 (Sersic route), not the +0.14 T235 used.

T235 rerun at these steps (added checks; T235's primary stays as recorded):
  step 0.307: STASH -0.481 (chi2 3.18) DISAGREES; STASH-2 -0.326 (1.60) DISAGREES; Moster -0.162 AGREES
  step 0.263: STASH -0.454 (2.85) DISAGREES;      STASH-2 -0.298 (1.37) MIXED (at the line); Moster -0.162 AGREES
  (Moster takes the survey masses as they are, as in T207.)

Reading: on the measured mass ladder, the frozen STASH-2 is 0.30 to 0.33 dex too heavy for these DESI dwarfs (MIXED at
the line to DISAGREES), not 0.22; published STASH 0.45 to 0.48. The +0.14 step that T207, T212 and T235 used for optical
dwarf masses is too small for MPA/JHU-scale masses by 0.12 to 0.17 dex. T212's agreement on Treiber et al.'s masses used
the same +0.14 for SAGA-like masses, so it needs the same check (queued next). This weakens the case that STASH-2 fixes
the dwarf excess; it still removes 0.15 to 0.16 dex of it.

Revision note, 7/10: the stellar-mass ladder (optical to SPARC's 3.6 micron scale) must be stated with each dwarf
lensing comparison; on MPA/JHU-scale masses the step is +0.26 to +0.31 dex, and STASH-2's dwarf halos are then 0.30 to
0.33 dex too heavy on Shao et al.'s data.
