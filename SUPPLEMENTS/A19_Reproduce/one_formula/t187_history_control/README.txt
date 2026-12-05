T187 (session SA73, 4 December 2026, written at 16:26 PST): control for T185 and T186. Does the history of star formation
matter, or would a core in every gas-free dwarf do as well?

Plan: PROTOCOL_T187.txt, sha256 ec08139c6584ad036d670e68044056cefe9ab2ccad2909fc3d1be79248288537, written at 16:26 PST
before any score.

Readings, all the published history recipe's form (Read, Agertz and Collins 2016, coreNFW in the formula's halo), only
t_SF changed: H1 each dwarf's own time; C_full 13.8 Gyr for all; C_med the set's median for all; PERM the times
shuffled among the dwarfs (2,000 permutations). The limit t_SF -> 0 reproduces the formula's cusps (0.4505 and 0.3106,
as T186's G), a check of the code.

Results (rms of log observed/predicted, dex):
  set                         H1      C_full  C_med   cusps   PERM median (95%)        p (PERM at or below H1)
  19 densities at 150 pc      0.188   0.233   0.221   0.450   0.254 (0.195 to 0.311)   0.011
  27 dispersion points        0.290   0.304   0.299   0.311   0.300 (0.284 to 0.316)   0.11
Mark (densities): HISTORY MATTERS (H1 below both constant readings by 0.045 and 0.033 dex, and only 1.1 percent of
shuffled histories do as well).

Reading. A core in every gas-free dwarf repairs most of the cusps' excess density (0.45 to 0.22-0.23), but the dwarfs'
own star-formation times do measurably better (0.19), and shuffling the times among the dwarfs loses that gain in 99
of 100 tries. So the cores of gas-free dwarfs follow how long they formed stars, not just the presence of a core. On the
dispersion points (measured at 4/3 R_e, outside most of the core) the same order holds but the gain is within noise.
Caveat: much of the spread in times comes from Read, Walker and Steger's eight Milky Way dwarfs (1.4 to 12 Gyr); the
Andromeda eleven have times of 6.5 to 8.3 Gyr.

Revision candidate (only when the referee reports arrive), with T185 and T186, 9/10: the paper's "cores follow the gas"
becomes "cores follow the baryons: cold gas in disks, star-formation history in gas-free dwarfs", with the history
recipe's density repair and this control (p = 0.011).

Files: PROTOCOL_T187.txt/.sha256; control187.py (uses t65_history/lib65.py and T65, T185, T186 results) -> res187.json.
Run from dmfit/t65_history: PYTHONPATH=..:. python3 ../t187_history_control/control187.py
