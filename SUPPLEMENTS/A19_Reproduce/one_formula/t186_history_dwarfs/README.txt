T186 (session SA73, 4 December 2026, written at 16:25 PST): does a core set by the history of star formation keep STASH's
dwarf scores?

Plan: PROTOCOL_T186.txt, sha256 47ac17a359e8884aaf609a14c76004aa9e8ca2cad2a4433c8fe8044b2ce76ee3, written at 16:24 PST
before any score.

Dwarfs: 27 of the paper's 75 with a star-formation time: T65's 20 (Weisz et al. 2015) and seven Andromeda dwarfs from
T185 (And VII, IX, XXI, XXIII, XXV, XXXI, XXXII); T185's times replace Weisz's for And I, III, V and VI. One acceleration
per galaxy at 4/3 R_e from its velocity dispersion (the benchmark's point), inputs unchanged.

Results (rms of log g_obs/g_pred, dex; differences from the formula with 95 percent paired bootstrap ranges):
  set          n   G formula  H1 history recipe  H2 formula core, history gate  P self-interaction
  all (primary) 27  0.311      0.290              0.302                          0.352
     H1 - G -0.021 (-0.058, +0.022): KEEPS (upper end below +0.03); H2 - G -0.008 (-0.019, +0.004): KEEPS;
     P - G +0.042 (+0.006, +0.085): self-interaction costs.
  Andromeda    14  0.359      0.314              0.345                          0.383   (H1 - G -0.045, -0.090 to +0.017)
  others       13  0.248      0.260              0.248                          0.316   (H1 - G +0.013, -0.034 to +0.059)
  Mean error: G -0.095, H1 +0.008, H2 -0.062, P -0.003.

Combined reading (reported, not marked): densities at 150 pc on 19 dwarf spheroidals (Read, Walker and Steger's eight
and T185's eleven) and the 27 dispersion points.
  reading   density rms (mean)   points rms   all 46
  G         0.450 (-0.311)       0.311        0.375
  H1        0.188 (-0.001)       0.290        0.253
  H2        0.269 (-0.140)       0.302        0.289
  P         0.322 (-0.030)       0.352        0.340

Reading. The published history recipe (Read, Agertz and Collins 2016), with nothing fitted, takes the central-density
error from 0.45 to 0.19 dex and keeps the dwarf dispersion scores (slightly better: 0.311 to 0.290, range including
zero). The formula's own core with a history gate (H2) also keeps them but repairs the densities only halfway.
Self-interaction costs on the dispersions. So the change that T185 asks for, cores in gas-free dwarfs that follow how
long they formed stars, does not hurt STASH's dwarf scores where it can be tested. The limit is practical: only 27 of
the paper's 75 dwarfs have a star-formation time.

Revision candidate (only when the referee reports arrive), 9/10: in gas-free dwarfs, replace the gas gate's "no core"
with the published history recipe where a star-formation time exists (27 of 75), report both, and state the density
repair (0.45 to 0.19 dex on 19 dwarf spheroidals) with the dispersion scores kept (0.311 to 0.290 on 27).

Files: PROTOCOL_T186.txt/.sha256; points186.py (uses t65_history/lib65.py, T64's self-interaction table, T65's and
T185's results) -> res186.json. Run from dmfit/t65_history: PYTHONPATH=..:. python3 ../t186_history_dwarfs/points186.py
