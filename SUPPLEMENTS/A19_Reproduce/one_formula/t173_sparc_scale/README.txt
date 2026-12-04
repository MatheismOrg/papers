T173: the scale the stellar rule was set on (SPARC, 0.5 L[3.6]) against the optical scale of the lensing disks
Follow-up after publication (SA73, 4 December 2026; plan 15:22 PST, results 15:23 PST; written 15:24 PST). Not in the paper.
Plan: PROTOCOL_T173.txt, SHA-256 ad2cea7805329d939f29a701d12479dd81cdd4f7ad1c91bfc85c373e553bbad2, hashed before any match.

Data: SPARC table 1 (VizieR J/AJ/152/157, with positions) and the NASA-Sloan Atlas (SDSS DR17 table nsatlas) within 30
arcsec (fetch173.py; 70 kB, cloud only). NSA masses rescaled to the SPARC distance. match173.py: 111 SPARC galaxies
matched, 94 of them benchmark disks.

SPARC minus NSA (dex), benchmark disks: elliptical Petrosian +0.177 (68 percent +0.152 to +0.190; spread 0.18), Sersic
+0.100 (+0.070 to +0.122). By mass (elliptical Petrosian): 10^7-9 +0.15 (34), 10^9-10 +0.15 (26), 10^10-10.5 +0.16 (9),
above 10^10.5 +0.23 (25). All 111: +0.176 and +0.099. So for the same disks 0.5 L[3.6] reads 0.10 to 0.18 dex (25 to 50
percent) above the optical kcorrect masses, taken here as the VAGC scale (same method; KiDS blue agrees with VAGC, T170).

Rescore (score173.py, res173.json), late-type lens masses moved to the SPARC scale (+0.177 after T170's KiDS-to-VAGC
step), early types as T170, baryons as published:
  KiDS stacks, STASH:   f = 0 62.7 (T170 primary 67.3), marginal 59.8 (50.2)
  KiDS stacks, STASH-2: f = 0 72.7 (85.0), marginal 54.2 (47.2)
  Mandelbaum et al. (2016) blue centrals, predicted minus measured halo mass (dex), 7 bins from 10^10.24 to 10^11.68:
    STASH   VAGC inputs  +0.05 +0.34 +0.13 -0.15 -0.09 -0.01 +0.29;  SPARC scale  +0.18 +0.47 +0.26 -0.01 +0.08 +0.24 +0.62
    STASH-2 VAGC inputs  -0.11 +0.19 -0.03 -0.31 -0.25 -0.17 +0.15;  SPARC scale  +0.02 +0.32 +0.10 -0.17 -0.08 +0.09 +0.48
    mean over the two bins at 3 to 10 x 10^10 suns: STASH +0.24 -> +0.37; STASH-2 +0.08 -> +0.21.
Marks: (1) |median| at most 0.10: NOT met (+0.177). (2) STASH's KiDS chi2 at f = 0 below 67.3: met (62.7). (3) STASH's
Mandelbaum blue mean moves toward zero by 0.05: NOT met (it moves away by 0.13).

Reading: carried to lensing on one scale, the stellar rule gives ordinary star-forming galaxies of 3 to 10 x 10^10 suns
halos about 0.37 dex heavier than lensing measures (0.24 on the published inputs). The paper's forecast 4 already predicts
this failure (0.1 to 0.3 dex); on one scale it is larger, and STASH-2's gas-rich correction covers only part of it.
In KiDS the heavier disk halos fill the outer deficit (better at f = 0) but overshoot the inner points (worse with the
shared contamination allowance). Caveat: NSA photometry of large nearby disks may miss light; the Sersic masses give the
smaller offset (+0.10), which would cut these shifts by about 40 percent.
