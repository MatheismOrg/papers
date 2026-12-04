T169: the KiDS lens masses (GAMA scale) against the scale the halo relations were set on, and the KiDS comparison redone
Follow-up after publication (SA73, 4 December 2026; plan 15:02 PST, results 15:03 PST, look 15:04 PST; written 15:05 PST).
Not part of the paper. Plan: PROTOCOL_T169.txt, SHA-256 0ae0563fe78930c95d558a14d88247ac164c66e087deec31b18b186000d11b24,
hashed before any match or score.

Why: Brouwer et al. (2021) normalized the KiDS-bright lens masses to the GAMA stellar masses of Taylor et al. (2011).
The switch-over mass was set on NYU-VAGC masses (Mandelbaum et al. 2016), and the Moster relation inside STASH and the
standard halos rests on an SDSS stellar mass function of the same kind (Li and White 2009, as far as known here).

Data: GAMA DR4 StellarMassesv19 and TilingCatv46 (GAMA DR4 file server; 87 and 36 MB, cloud only, not copied here); SDSS
DR17 galSpecExtra in G09, G12, G15. fitsread.py (a small FITS table reader, since astropy is not installed), fetch169.py,
match169.py. 188,454 usable GAMA galaxies; 13,886 matched (red 5,518, blue 8,368; red = rest-frame u - r of 2.2 or more).

Offsets, GAMA minus VAGC scale (dex), median (number) in bins of the mean mass, all z:
  red   9.89 +0.13 (21); 10.37 +0.11 (449); 10.80 +0.11 (2066); 11.14 +0.09 (1530); 11.43 +0.05 (1231); 11.67 +0.04 (218)
  blue  9.80 +0.04 (1121); 10.29 +0.01 (2439); 10.72 +0.01 (3134); 11.09 -0.00 (724); 11.39 -0.07 (157); 11.65 -0.04 (12)
  z 0.1 to 0.4 gives the same within 0.02 (match169_summary.json; the full match list stays in the cloud workspace). So GAMA agrees with the VAGC scale for blue galaxies, and reads
  red galaxies 0.04 to 0.11 dex heavier (about where the MPA-JHU masses sit).

Rescore of the four KiDS stacks (score169.py, res169.json), every lens row converted (weighted mean shifts -0.045,
-0.055, -0.069, -0.070 dex for stacks 1 to 4; early-type shares 0.18, 0.42, 0.56, 0.62), baryons recomputed:
                             published masses              converted (plan)
                             f = 0     marginal            f = 0     marginal    marginal minus STASH
  STASH                      63.0      54.6                69.0      49.1        0
  STASH-2                    75.1      50.3                88.1      46.6        -2.5
  MOND                       89.0      54.6                109.5     56.8        +7.8
  standard halos             103.6     104.9               77.6      63.2        +14.1
Marks: (1) all bins with 50 or more matches within 0.10: NOT met (red +0.11 at 10.4 to 11.1). (2) MOND minus STASH within
+-2 after the conversion: NOT met (+7.8, STASH ahead). (3) standard halos at least 20 above STASH: NOT met (+14.1).

Look after the result (not in the plan; look169_halo.py, look169_halo.json). The plan converted MOND's baryons too, but
MOND and the stars' own signal need the true total mass, which the GAMA (flux-scale corrected) masses estimate better than
VAGC; only the halo relations were set on the VAGC scale. With halo inputs converted and baryons as published:
  STASH 69.3 / 50.7; STASH-2 87.4 / 47.8 (-2.9); MOND 89.0 / 54.6 (+4.0); standard 79.3 / 66.1 (+15.4)   (f = 0 / marginal)

Reading:
1. Most of standard halos' lensing deficit in the paper (Table 8: 103.6 against STASH's 64.5) comes from feeding early-type
   lenses weighed on one scale into a halo relation set on another: on one scale standard halos score 78 to 79 at f = 0,
   STASH 69. STASH still leads standard halos (by 8 to 10 at f = 0, 14 to 15 with the contamination allowance), but by far
   less than the paper's 39.
2. On one scale STASH moves ahead of MOND (by 4 to 8 in the marginal), where T164 found a tie on published masses.
3. Caveat: Brouwer et al. normalized the KiDS masses to GAMA's overall mean, not by color; a direct KiDS-bright to SDSS
   match by color would settle the early-type offset (queued). The h convention is unchanged from the paper's harness.

Addendum (15:10 PST): T170 matched the KiDS lens masses themselves (built as Brouwer et al. built them) to SDSS. GAMA was a
poor stand-in for KiDS's red galaxies above 10^11 suns (KiDS lighter than GAMA there by 0.07 to 0.11 dex). With the
direct KiDS offsets, standard halos score 86 to 88 at f = 0 (not 78 to 79) and 76 to 78 in the marginal (not 63 to 66);
STASH 67 / 49 to 50. The numbers above are superseded by T170.

Addendum 2 (15:14 PST): the standard-halo reading above assumed the Moster relation expects VAGC-scale masses; Moster et al.
(2013) used model-luminosity masses (Guo et al. 2010), which read massive red galaxies about 0.1 dex heavier. See T170's
addendum: on scales closer to Moster's, standard halos score 128 to 161 at f = 0, not 78 to 88. Withdrawn.
