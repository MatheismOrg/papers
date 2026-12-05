T182 (session SA73, 4 December 2026, written at 16:01 PST): forecast 9 tested again, on two samples independent of T181's.

Plan: PROTOCOL_T182.txt, sha256 a1f46bdbaa37fe9828c2a181446fe2ea1a7b645e2ab01b6088eab59ece3991b3, written at 15:58 PST
after reading only the table captions, column headers and method text of the two data papers.

Forecast 9 (Table 11): on at least ten gas-poor dwarfs in none of the paper's samples, the frozen formula has a lower
error than the same halos with self-interaction of 1 cm^2/g, with a range that excludes zero; it fails if the
self-interacting halos have the lower error. Its first test (T181, 35 Virgo dwarf early types) failed as worded by
0.002 dex; that verdict stands.

Data (read from the arXiv HTML; tables182.py replaces each math element by its TeX):
  A. Gannon et al. (2024, MNRAS 531, 1856; arXiv:2405.09104), Tables 1 and 2: 15 ultra-diffuse galaxies with a stellar
     dispersion with both errors, stellar mass, semi-major R_e and b/a. Left out: Andromeda XIX and Antlia II (in the
     paper's dwarfs), WLM (the catalogue's note: gas-rich, star-forming), J130026.26+272735.2 (no b/a). Sagittarius dSph
     is kept (not in the paper's 85; tidally disrupted, a caveat).
  B. SAMI-Fornax Dwarfs Survey II (Eftekhari et al. 2022, MNRAS 517, 4714; arXiv:2209.05525), Tables 1 and 5: 30 early-
     type dwarfs (classes e, e*, e(s), e(s)*), FCC 181 left out (emission lines, named in the text); the 8 late types
     (l, l*) left out as gas-rich. Distance 19.7 Mpc; M* = 2 x the stellar mass within R_e.
Construction and models exactly as T181 (score182.py reproduces T181's SMAKCED numbers: 0.1903 against 0.1885).

Results (rms of log g_obs/g_pred, dex; formula minus SIDM with its 95 percent paired bootstrap range):
  sample            n   formula   SIDM 1   standard   MOND (no ext. field)   formula - SIDM            mark
  T181 SMAKCED      35  0.190     0.189    0.186      0.186                  +0.002 (-0.015, +0.017)   fails (T181)
  A  UDGs           15  0.491     0.491    0.541      0.425                  +0.00002 (0.0000, 0.0001) fails by the letter; a tie
  B  Fornax dEs     30  0.295     0.321    0.300      0.282                  -0.026 (-0.062, +0.009)   undecided
  Summary, pooled   80  0.306     0.315    0.322      0.281                  -0.009 (-0.025, +0.005)   undecided
  Check, semi-major radii: A tie again (0.494 both); B -0.021 (-0.053, +0.008), undecided.
  Every self-interaction solution converged (flag ok, 80 of 80).

Reading.
  1. The UDGs cannot test forecast 9 at their half-light radius. In the isothermal model the core lies inside the radius
     r1 where each particle has scattered about once, and the enclosed mass at r1 and beyond is the cold halo's. For
     these UDGs r = 4/3 R_e is 2 to 6 kpc and r1 is 1.8 to 3.8 kpc, so the measured radius sits near or outside the
     core's edge and the two predictions agree to 0.0005 dex in every galaxy. By the letter of the marks this is a fail (the cores'
     rms is lower by 0.00002 dex); in substance there is no information.
  2. The Fornax early-type dwarfs are compact (r 0.5 to 2.3 kpc, r1 2.1 to 10.5 kpc), so the cores bite: they lower the
     predicted accelerations and leave the observed ones too high (mean error +0.10 against +0.015 for the cusps). The
     cusps are better by 8 percent of the error, but the range includes zero. With about twice as many such dwarfs
     (about 60), a gap this size would exclude zero.
  3. Virgo (T181) and Fornax point opposite ways on average (the formula overshoots Virgo by 0.05 dex and undershoots
     Fornax by 0.015), so the pooled summary is undecided, leaning slightly to the cusps (-0.009).
  4. Look (made after the results, not in the plan; look182_others.py, look182_others.json): on all 80, MOND's relation
     with no external field has the lowest error: formula minus MOND +0.025 (range +0.003 to +0.045). The UDGs drive
     it: every model overshoots their accelerations (formula -0.28 dex on average, MOND -0.12, standard -0.38; NGC
     1052-DF2, PUDG-R15 and R16 by 0.85 to 0.95). Without the UDGs, formula minus MOND is +0.009 (-0.004 to +0.020), a
     tie. The formula beats standard halos on all 80 by 0.017 (-0.028 to -0.004). Not like the paper's comparisons:
     these are populations the paper did not fit (dwarf ellipticals and UDGs, 10^7.5 to 10^9.6 solar masses), and no
     external field is applied to cluster dwarfs.

Revision candidates (only when the referee reports arrive): forecast 9 should require the measured radius to lie well
inside the self-interaction core (compact dwarfs, not UDGs), and say how many galaxies its marks need (about 60 at
the Fornax gap). 8/10. State, as a limit, that on 15 UDGs every model, the formula included, overshoots the
accelerations at R_e (formula by 0.28 dex), and that MOND's relation matches or beats the formula on new dwarf
ellipticals and UDGs. 7/10.

Files: PROTOCOL_T182.txt/.sha256; captions182.py and text182.py (read captions and method text); tables182.py ->
gannon_tables.json, sami_tables.json; score182.py -> res182.json (per galaxy: errors, halo mass, concentration, core
radius r1); look182_others.py -> look182_others.json. Run from dmfit/: PYTHONPATH=. python3 t182_f9_more/score182.py
(needs harness_T64.py, sidm46.py and the A19 package, as T181).
