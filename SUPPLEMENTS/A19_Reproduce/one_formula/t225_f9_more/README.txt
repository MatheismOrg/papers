T225 (session SA73, 4 December 2026, written at 22:03 PST): confirmation of T224 (forecast 9) on 13 more dwarfs not used
before: ten Virgo dwarf ellipticals of Geha, Guhathakurta and van der Marel (2003) not in SMAKCED, and three Perseus
dwarfs of Penny et al. (2014).

Plan: PROTOCOL_T225.txt, sha256 f99f9a5f595f45d25b2859e8e46643468dd22e50b3f83e13e4432e70a0fe2b25, before any number of the
two papers was read (names checked against SMAKCED first: 7 of Geha's 17 are in it).

Data: geha_tables.json (Tables 1 and 3: M_V,0, sigma, r_eff in kpc), penny14_tables.json (Table 2: R_e, sigma_0, M*),
from the ar5iv HTML (tables225.py). Sample E: VCC 452, 745, 1036, 1073, 1254, 1308, 1386, 1488, 1577, 1876 (M* = 2 L_V)
and SA 0426-002, CGW 38, CGW 39 (three of six Perseus dwarfs have a dispersion). score225.py reuses score224.py and
reproduces T224's 115 exactly (-0.0196, range -0.0346 to -0.0059).

Results (formula minus self-interaction, 95 percent paired bootstrap range):
  variant                       E alone (13)                         SUMMARY 1++ (128)
  primary (M/L_V 2)             -0.033 (-0.065, +0.010) undecided    -0.020 (-0.035, -0.007) HOLDS
  check M/L_V 1.5               -0.052 (-0.080, -0.016) holds        -0.022 (-0.036, -0.009) holds
  check M/L_V 3                 +0.001 (-0.034, +0.041) fails        -0.018 (-0.032, -0.005) holds
  check without rotating (12)   -0.030 (-0.065, +0.015) undecided    -0.020 (-0.034, -0.007) holds
On SUMMARY 1++ the errors are formula 0.307, self-interaction 0.328, standard halos 0.312, MOND's relation 0.301.

Reading by the plan's rule: T224's pass is CONFIRMED: with 128 compact gas-poor dwarfs the cusps lead the cores by 0.020
dex and the range stays clear of zero on every check. The 13 new dwarfs alone lean the same way on three of four choices
(they fit both halo models better than the group dwarfs did, mean offset near zero, so they discriminate less); with
the heaviest stellar masses (M/L_V 3) they tie. MOND's relation stays level with the formula on these dwarfs.

Revision candidate (with T224), 9/10: forecast 9 holds on 128 compact gas-poor dwarfs (SMAKCED, SAMI-Fornax, Coma, Penny
et al. 2015, Geha et al. 2003, Penny et al. 2014): cusps ahead of 1 cm^2/g cores by 0.020 dex (-0.035 to -0.007).
