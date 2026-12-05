T183 (session SA73, 4 December 2026, written at 16:09 PST): forecast 9 on Coma cluster dwarf early types, and the compact
dwarf early types of Virgo, Fornax and Coma pooled.

Plan: PROTOCOL_T183.txt, sha256 7bc04864ad5184970a0b5f3375c366529e28ad3ac13de69cc49d132e43b34b54, written at 16:05 PST
before reading any Coma numbers or SDSS photometry.

Data: Kourkchi et al. (2012b, MNRAS 420, 2835; arXiv:1110.2648) Table 1 (71 early types: HST/ACS F814W magnitude, R_e
in kpc at 100 Mpc, Sersic n, dispersion from DEIMOS, Matkovic and Guzman 2005 or Cody et al. 2009); Kourkchi et al.
(2012a, MNRAS 420, 2819; arXiv:1110.2649) Table 9 (eight blue galaxies, left out). Stellar masses: Taylor et al. (2011)
from SDSS DR17 model g and i of the nearest galaxy within 3 arcsec (fetch183.py -> sdss183.json; 69 of 71 matched).
Selection: 71 listed, 8 blue, 1 without SDSS photometry, 24 above log M* 9.7: 38 Coma dwarfs (log M* 8.2 to 9.6).

Results (rms of log g_obs/g_pred, dex; differences with 95 percent paired bootstrap ranges):
  set                                   n    formula  SIDM 1  standard  MOND    formula - SIDM           mark
  C  Coma                               38   0.402    0.415   0.409     0.396   -0.014 (-0.036, +0.007)  undecided
  Summary 1 (primary): Virgo + Fornax
     + Coma, compact dwarf early types  103  0.312    0.325   0.316     0.305   -0.013 (-0.029, +0.001)  undecided
  Summary 2: all four samples (with
     the 15 UDGs of T182)               118  0.340    0.350   0.353     0.322   -0.011 (-0.023, +0.001)  undecided
  Summary 1, formula minus MOND +0.007 (-0.002, +0.018), minus standard -0.004 (-0.009, +0.001): ties.
  Summary 2, formula minus MOND +0.017 (+0.003, +0.032) (the UDGs), minus standard -0.013 (-0.021, -0.005).
  The measured radius lies inside the self-interaction core in 102 of the 103 compact dwarfs (all 38 in Coma); every
  self-interaction solution converged.

Reading. On 103 compact gas-poor dwarfs the cusped halos lead the cored ones by 0.013 dex (4 percent of the error), and
the range ends at +0.001: forecast 9 is undecided, on the edge. Two of the three compact samples lean to the cusps
(Fornax -0.026, Coma -0.014) and Virgo to the cores (+0.002). If the gap holds, about 130 such dwarfs would exclude
zero. T181's formal failure stands. On these dwarfs the formula, MOND's relation and standard halos tie within 0.01 dex;
the cores are the worst of the four.

Look (decided after seeing the data; look183_quality.py, look183_quality.json): some SDSS colors of these faint Coma-
core dwarfs are unphysical (g - i 0.5 to 2.2, from blending), two dispersions are barely measured (7 +- 4 and 9 +- 8
km/s) and one is implausible for a dwarf (170 +- 84 km/s, kept by the 50 percent rule). With masses from the HST F814W magnitude and one mass-to-light ratio calibrated on the 56 galaxies with
0.8 to 1.3 in g - i (offset 2.017), and dispersions measured to better than 50 percent: Coma 37, -0.014 (-0.030,
+0.004); Summary 1, 102, -0.014 (-0.029, +0.000): the same answer.

Revision candidate (only when the referee reports arrive): report forecast 9 on 103 compact dwarf early types (cusps
ahead by 0.013, range -0.029 to +0.001, undecided), with T181's formal failure, the UDGs' inability to test it, and
the number needed (about 130). 8/10.

Files: PROTOCOL_T183.txt/.sha256; tables183.py (copy of tables182.py) -> coma1_tables.json, coma2_tables.json;
fetch183.py -> sdss183.json; score183.py -> res183.json (reuses t182_f9_more/score182.py); look183_quality.py ->
look183_quality.json. Run from dmfit/: PYTHONPATH=. python3 t183_f9_coma/score183.py t183_f9_coma/sdss183.json
