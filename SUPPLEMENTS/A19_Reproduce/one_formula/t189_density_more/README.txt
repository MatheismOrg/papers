T189 (session SA73, 4 December 2026, written at 16:31 PST): does T187's history result hold with other teams' densities
and more dwarfs? It does not.

Plan: PROTOCOL_T189.txt, sha256 5292944d859354a687b7643ffd9ae611d59a2b6985c905526b52393e23301d9f, written at 16:30 PST
after reading only captions, headers and galaxy names.

Data: Hayashi, Chiba and Ishiyama (2020, arXiv:2007.13780) Table 2, rho_DM(150 pc) of the eight classical Milky Way
dwarfs (axisymmetric Jeans); Hayashi et al. (2023, arXiv:2206.02821) Table A1, log rho_DM(150 pc) of 27 ultra-faint
dwarfs, of which six pass the plan's cuts (bold, among the paper's 75, gas-free, R_e at least 100 pc): Antlia 2, Bootes I,
Canes Venatici I, Crater 2, Eridanus II, Ursa Major I (extract189.py -> dens189_inputs.json; dens189.py -> res189.json).

Results (rms of log observed/predicted at 150 pc, dex; H1 each dwarf's own star-formation time, C_full 13.8 Gyr for
all, C_med the set's median for all, G the formula's cusps; p = share of shuffled histories at or below H1):
  set                                      n   H1     C_full  C_med  G      p
  A  Hayashi 2020, classical eight          8   0.184  0.270   0.182  0.217  0.16
  B  ultra-faint dwarfs                     6   0.765  0.359   0.766  0.839  0.50
  EXTENDED (primary): Read's eight +
     T185's eleven + B                     25   0.409  0.269   0.290  0.568  0.77
Mark: NOT SHOWN ON THE EXTENDED SET.

Reading.
  1. With Hayashi's densities for the same eight Milky Way dwarfs, each dwarf's own history does no better than one
     shared time (0.184 against 0.182), and the cusps are nearly as good (0.217, mean -0.05). T187's "history matters"
     rested on Read, Walker and Steger's densities and the Andromeda eleven; it depends on the method.
  2. Antlia 2 and Crater 2, the two huge, faint, tidally stretched satellites, are 10 to 40 times less dense at 150 pc
     than any cusp (G -1.63 and -1.16) although they formed their stars early; only a core everywhere comes close
     (-0.47, -0.31). Without them (a description, not the plan): H1 0.197, C_med 0.240, C_full 0.255, G 0.421.
  3. What is robust: the formula's cusps are the worst reading on every set but Hayashi's eight. Many gas-free
     satellites are less dense in the center than the cusps; whether star-formation history, tides, or both make the
     difference is not settled by these data.

Correction to T187's message: "the dark-matter cores follow the stars' history" is not established; T187's control
holds on its 19 dwarfs only. T185 (Andromeda cusps three times too dense) stands.

Revision candidate (only when the referee reports arrive), replacing the T186-T187 wording, 9/10: report that the
formula's cusps overpredict the central densities of many gas-free satellites (Andromeda's by 0.47 dex on average; the
tidal giants Antlia 2 and Crater 2 by more than 1 dex), that a history core repairs Andromeda's without hurting the
dwarf dispersion scores, and that history and tides are not yet told apart.

Files: PROTOCOL_T189.txt/.sha256; tables189.py (copy of tables182.py) -> h20_tables.json; extract189.py ->
dens189_inputs.json; dens189.py -> res189.json. Run from dmfit/t65_history: PYTHONPATH=..:. python3 ../t189_density_more/dens189.py
