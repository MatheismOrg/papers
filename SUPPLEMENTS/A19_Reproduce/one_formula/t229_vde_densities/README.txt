T229 (session SA73, 4 December 2026, written at 23:28 PST): a LOOK (not forecast 10, whose density radius and star-formation
durations these data do not give): the dark-matter densities of nine gas-free Virgo dwarf ellipticals from full orbit-
superposition models (VIRUS-dE, Lipka et al., arXiv:2409.10518 and 2409.11458) against the formula's cusped halos.

Plan: PROTOCOL_T229.txt, sha256 678194e680a2db84003442b33fad8acff09dda8cbb5f7d2d86c9685d3515be44 (the first table row,
VCC 200, had been seen when the headers were printed; nothing else).
Data (tables229.py -> vde1_tables.json, vde2_tables.json): VW-II Table 1 log average DM density (caption: within 1 r_e),
eta_DM; VW-I Table 1 distance, log M*, r_e. dens229.py -> res229.json.

Results (e = log10(rho_obs / rho_pred), dex; nine galaxies; every self-interaction solution converged):
  recipe                              mean     rms      median
  formula, cusped (within r_e)        -0.294   0.430    -0.306   -> formula high (measured lower), by the plan's rule
  self-interaction 1 cm^2/g           -0.100   0.329    -0.063
  standard halos (Moster)             -0.230   0.383    -0.246
  per galaxy (formula): VCC 200 -0.45, 308 -0.62, 543 -0.64, 856 +0.04, 1261 +0.10, 1528 +0.03, 1861 -0.05,
    1910 -0.31, 2048 -0.75 (the lowest are those with the smallest measured dark-matter fractions, 0.07 to 0.25)
  Slopes within 0.8 kpc: measured eta_DM mean -0.91; the formula's NFW (volume-averaged log slope) -1.09.
  Look added after the result (look229_08kpc.py): the paper's text also uses a 0.8 kpc sphere; if Table 1 is that value,
    the formula is high by 0.47 dex (rms 0.56).

Reading: by these models the formula's cusped halos hold about twice as much dark matter inside one effective radius
(three times at 0.8 kpc) as the nine dEs have, and cored self-interacting halos come closer (-0.10). This is forecast 10's
failure mode again (Andromeda's dwarf spheroidals: -0.47 at 150 pc, T185), now in Virgo dwarf ellipticals. It sits beside
forecast 9 (T224, T225), where the formula's cusps beat cores on total accelerations at 4/3 R_e with photometric stellar
masses: the two differ in how they split stars from dark matter (these models fit the stellar mass-to-light ratio, with
a varying initial mass function), and the split decides the inner dark matter. Caveat: VCC 856 may be a face-on spiral
(the authors' note); seven of the nine (all but VCC 200 and 2048) are in SMAKCED, the forecast-9 Virgo sample.

Revision candidate, 8/10 (with T185 and forecast 9): dynamical models of nine Virgo dEs put their dark matter inside one
effective radius 0.3 dex below the formula's cusps, as Andromeda's dSphs at 150 pc; total accelerations at 4/3 R_e favor
the cusps; the gas gate for cores may need the star-formation history after all.
