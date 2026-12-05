T196 (session SA73, 4 December 2026, written at 16:48 PST): does a core that grows with the galaxy's size remove the size
pattern of T195? No.

Plan: PROTOCOL_T196.txt, sha256 488b287ce9af8eaa5490d98d1594c014108016caf721ad3f3844281f83ca9aa0, before any score.

Readings (t65_history/lib65.py): G the formula; C_full the history recipe's core at its largest (t_SF = 13.8 Gyr, core
radius 1.75 times the 3D half-light radius) for every dwarf; H1 each dwarf's own time (27 paper dwarfs only). Check of
the code: G on the 118 reproduces T195 exactly (slope -0.442, rms 0.3397). core196.py -> res196.json.

Results (slope b of the error with log R_e at fixed stellar mass, 95 percent bootstrap range; rms):
  set                         G                               C_full                          H1
  118 new dwarfs (primary)    -0.44 (-0.75, -0.16) rms 0.340  -0.36 (-0.66, -0.07) rms 0.332  -
  103 compact                 -0.45 (-0.84, -0.10) rms 0.312  -0.35 (-0.74,  0.00) rms 0.315  -
  27 paper dwarfs with times  -0.75 (-1.25, -0.36) rms 0.311  -0.70 (-1.21, -0.30) rms 0.304  -0.68 (-1.19, -0.27) rms 0.290
Mark: NO (the slope moves by 0.09 dex per dex, less than the 0.15 asked, and its range still excludes zero).

Reading. At 4/3 R_e every one of these dwarfs is measured inside a core of 1.75 half-light radii, so the core lowers the
predicted acceleration by a similar fraction whatever the size, and the size pattern stays. Cusps against cores is not
what makes extended dwarfs fall below the halos; the pattern asks for halos whose mass or concentration falls faster with
the galaxy's size, or for the scaling of MOND's relation (T195: half the slope).

Files: PROTOCOL_T196.txt/.sha256; core196.py -> res196.json.
