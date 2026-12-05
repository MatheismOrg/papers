T190 (session SA73, 4 December 2026, written at 16:34 PST): the tides suspect, tested with Gaia orbits.

Plan: PROTOCOL_T190.txt, sha256 6c05922f0c0ddac3b268ac5f0d0585e3604cfa48cb1190e3782df0e9ca3cfb67, written at 16:32 PST
before reading any pericenter.

Pericenters: Pace, Erkal and Li (2022, arXiv:2205.05699) Table 3 (tables190.py -> pace_tables.json), Milky Way plus
LMC potential (primary) and Milky Way alone. Residuals at 150 pc from T189 (Read's densities for the classical eight,
Hayashi et al. 2023 for six ultra-faint dwarfs). peri190.py -> res190.json.

Results (Spearman correlation of the residual with log pericenter; positive = nearer passes, emptier centers):
  residual                         all 14 (MW+LMC; MW only)                 without Antlia 2, Crater 2 (MW+LMC; MW only)
  G, cusps (primary)               +0.34 p 0.12;  -0.06 p 0.58               +0.01 p 0.48;  -0.30
  H1, history recipe               +0.52 p 0.033; +0.20 p 0.25               +0.28 p 0.19;  +0.06
  G, Hayashi densities for the 8   +0.19 p 0.26;  -0.12                      -0.23;         -0.39
Mark: NONE (primary). A hint in the tidal direction for the history recipe's residuals (p = 0.033 with the LMC's pull
included) comes from Antlia 2 and Crater 2, the two dwarfs with the closest passes (24 and 38 kpc) and the emptiest
centers; without them nothing remains, and with Milky-Way-only orbits nothing is seen.

Reading. Tides are not ruled in or out. The two tidal giants fit the tidal story (closest passes, centers 10 to 40 times
emptier than any cusp, star formation too short for a history core); for the other twelve Milky Way dwarfs the
pericenter tells nothing about the central density. With T188 (Andromeda, present-day distance: none seen), the open
question stands as in T189: history and tides are not told apart, and the formula's cusps are too dense in many gas-free
satellites.

Files: PROTOCOL_T190.txt/.sha256; tables190.py (copy of tables182.py) -> pace_tables.json; peri190.py -> res190.json.
