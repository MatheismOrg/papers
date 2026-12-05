T208 (session SA73, 4 December 2026, written at 18:15 PST): correction of T207 (dwarf lensing halo masses from DESI and
DES, Treiber et al. 2025) with the frozen formula's gas term, which T207 left out.

Plan: PROTOCOL_T208.txt, sha256 5fd59d5ef7c6c2b07637ccf1b0832a8aa05004e0ec57771e45d29acb999e23aa, before any corrected
number.

What was wrong. T207 took the formula's halo from harness_T64.halo, which omits the gas term of the paper's frozen formula
(MOGF0IESBC, harness_T61): for diffuse gas-rich galaxies the halo mass is multiplied by 10^(t w), t = 0.1501, w = g L
(gas share of the baryons times -log10 of the stellar surface density below 1e10/(2 pi 9) Msun/kpc^2). The paper's own
lensing prediction includes it (harness_T61.esd). T207's protocol named the frozen formula's halo, so T207 as run did not
follow its protocol for these star-forming dwarfs (w from 0.01 at log M* 10.1 to 0.90 at 8.0).

Other tests that used harness_T64.halo are unaffected (w = 0): T181 and T182 (dwarfs with M_p = M*), T201 and T203
(halo-selected clusters, threshold above 0, M_p = M*), T200 (Milky Way: stellar surface density above the pivot, L = 0;
its curve used the full formula anyway).

Results (fix208.py -> res208.json; d = log M_halo measured minus predicted; chi^2 per bin):
  recipe and stellar-mass scale                  all 13 bins       DESI (6)        DES (7)        mark
  formula with gas term, SPARC scale (primary)   -0.29, chi2 4.7   -0.33, 3.7      -0.26, 5.6     MIXED
  formula with gas term, DESI masses (check)     -0.20, chi2 2.25  -0.24, 2.1      -0.17, 2.4     MIXED
  T207 as run (no gas term), SPARC scale         -0.24, chi2 4.0                                  MIXED
  T207 as run (no gas term), DESI masses         -0.15, chi2 1.8                                  AGREES
  standard halos (Moster), DESI masses           -0.10, chi2 1.4                                  AGREES
By bin (primary): with the gas term the formula's halos are heavier than measured in every bin, by 0.1 to 0.2 dex at
log M* 8.0-8.3 (inside those bins' errors of 0.44-0.45) and 0.2 to 0.66 dex above.

Reading. With the formula as published, the DESI and DES dwarf halos are lighter than the formula's by 0.20 to 0.29 dex
(the stellar-mass scale sets which); both scales now mark MIXED. Standard halos stay within 0.10 dex. T207's statement
that the smallest dwarfs (log M* 8.0-8.3) match is withdrawn: with the gas term the formula is 0.1 to 0.2 dex heavy
there too, though inside those bins' large errors.

Revision candidate (replaces T207's numbers; only when the referee reports arrive), 8/10: beside forecast 4, the DESI and
DES dwarf lensing masses: the formula's halos are 0.20 to 0.29 dex heavier than measured at 10^8 to 10^10 suns; standard
halos fit within 0.10.
