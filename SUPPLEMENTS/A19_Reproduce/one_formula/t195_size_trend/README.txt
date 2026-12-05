T195 (session SA73, 4 December 2026, written at 16:46 PST): does the paper's open size pattern in the dwarfs' residuals
("extended dwarfs fall below the formula and compact ones above it") extend to new dwarfs? It does.

Plan: PROTOCOL_T195.txt, sha256 8f863b980d4713bdecb109f371c079ba25eaab07c9e3d413c50cee83f781f264, before any score.

Data: the 118 gas-poor dwarfs of T181-T183 (Virgo 35, Fornax 30, Coma 38 dwarf early types; 15 UDGs), none in the
paper's samples; per-galaxy errors at 4/3 R_e from res182.json and res183.json (size195.py -> res195.json).
Fit: e = a + b log R_e + c log M*, least squares; 95 percent ranges from 10,000 bootstrap resamples.

Results (slope b with log R_e at fixed stellar mass, dex per dex):
  model                  all 118 (primary)          103 compact dwarf early types
  formula                -0.44 (-0.75 to -0.16)     -0.45 (-0.84 to -0.10)
  MOND's relation        -0.22 (-0.51 to +0.06)     -0.29 (-0.65 to +0.06)
  standard halos         -0.56 (-0.87 to -0.28)     -0.48 (-0.88 to -0.13)
  self-interaction       -0.55 (-0.88 to -0.26)     -0.50 (-0.92 to -0.14)
Mark: PATTERN EXTENDS.

Reading. On galaxies no rule has seen, at fixed stellar mass, extended dwarfs again fall below the formula and compact
ones above it, with the same strength as in the paper's Milky Way satellites (-0.43 and -0.56). The pattern is not
STASH's alone: standard halos and self-interacting halos show it as strongly, and MOND's relation, whose prediction
falls with radius as the observed accelerations do, shows half of it, within noise of none. A halo whose central
acceleration barely changes with the size of its galaxy cannot follow dwarfs whose measured acceleration does; the
formula's size term (halo mass falling with R_e) removes part of the trend but not all.

Revision candidate (only when the referee reports arrive), 8/10: Section 6.6 can add that the size pattern recurs on
118 new gas-poor dwarfs (-0.44, range -0.75 to -0.16), equally for standard and self-interacting halos, and at half the
strength for MOND's relation; it belongs to halo models generally, not to the formula's coefficients.

Files: PROTOCOL_T195.txt/.sha256; size195.py -> res195.json.
