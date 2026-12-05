T185 (session SA73, 4 December 2026, written at 16:15 PST): forecast 10 and the central dark-matter densities of eleven
Andromeda dwarf spheroidals published after the paper's data.

Plan: PROTOCOL_T185.txt, sha256 7043017fdd3a8e21e8c520fec0a7ddf4c16c3996ee9c2f455a0c4c9d9fea5371, written at 16:13 PST
before reading any density value or newer star-formation time (it records what was seen before: the abstracts' word
that most are low, and Weisz et al. 2015 times for And I, II, III, V, VI).

Data (GravSphere densities at 150 pc, 1e8 Msun/kpc^3): Pickett et al. (2026, arXiv:2606.00221) Table 2: And I 0.3, III
1.4, V 1.7, VII 0.5, IX 0.8, XXXI 0.5, XXXII 0.3; Pickett et al. (2025, arXiv:2505.04475): And VI 1.4, XXIII 0.5;
Collins et al. (2021, arXiv:2102.11890): And XXI 0.26; Charles et al. (2023, arXiv:2209.15022): And XXV 0.27 (updated to
0.2 in Pickett et al. 2026; with it And XXV's error is -0.86 instead of -0.73). Star formation ended (90 percent of the
stars formed) 5.8 to 7.3 Gyr ago: And VI 6.8, XXIII 7.3 (Pickett et al. 2025), XXV 5.8 (Charles et al. 2023), the seven
of Pickett et al. (2026) "around 5-6 Gyr ago" (5.5 used), And XXI not stated (5.5 used, the same paper's statement for
Andromeda's satellites). All eleven are gas-free and among the paper's 75 dwarfs; their inputs are used unchanged.

Forecast 10: NOT TESTABLE YET. It needs dwarfs that formed stars for at least 9 Gyr; these formed stars for 6.5 to 8.3
Gyr (0 of 11 qualify; 7 of 11 have 150 pc inside 0.3 R_e).

Look on all eleven (reported, not marked; error e = log10(rho_obs / rho_pred), dex):
  reading                                   rms     mean
  N / G, the formula (no core when gas-free)  0.564  -0.471   (8 of 11 lower by 0.2 dex or more)
  H1, history recipe (Read, Agertz and
      Collins 2016), nothing fitted           0.219  -0.058
  P, self-interaction 1 cm^2/g                0.368  -0.205
  Formula minus history recipe: +0.345, 95 percent range +0.20 to +0.45 (10,000 paired draws).
  Per galaxy (G): And I -0.93, III -0.11, V +0.03, VII -0.61, IX -0.25, XXXI -0.52, XXXII -0.86, VI -0.10, XXIII -0.44,
  XXI -0.67, XXV -0.73.

Reading. Andromeda's gas-free dwarf spheroidals hold, at 150 pc, about a third of the dark matter that the formula's
cusps predict (mean -0.47 dex), the failure mode that forecast 10 names, though in dwarfs that formed stars for 6.5 to
8.3 Gyr rather than 9 or more. The published history recipe, with nothing fitted, matches them (0.22 dex, mean -0.06),
and the difference from the formula excludes zero. On Read's eight Milky Way dwarfs the paper found the same lean
without a decision (cusps 0.21 dex, history 0.13, range -0.23 to +0.06); on these eleven it is decided. The density
papers' own authors argue that star formation alone cannot explain the low densities and point to tides (a stronger
host); the formula has neither history nor tides in gas-free dwarfs, so either way the gas gate misses something there.
Self-interaction does better than the cusps (0.37) but worse than the history recipe.

Revision candidate (only when the referee reports arrive), 9/10: Section 6.5 and forecast 10 should report that on 11
Andromeda dwarf spheroidals (2021-2026 GravSphere densities) the formula's cusps are about three times too dense at
150 pc, while the history recipe fits with nothing fitted; the gate for gas-free dwarfs should use the history of star
formation (or a tidal term), as the forecast's failure clause anticipates.

Files: PROTOCOL_T185.txt/.sha256; dens185.py (uses t65_history/lib65.py) -> res185.json. Run from dmfit/t65_history:
PYTHONPATH=..:. python3 ../t185_f10_m31/dens185.py
