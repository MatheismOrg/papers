T265 (session SA73, 13 December 2026): the rest of the independent rebuild of the taper formula reported by session
SO73 (T88): the rows T264 did not rebuild. SO73's package was read and none of its code was run; verify265.py uses this
repository's own harness and each benchmark's original conventions (T126 Reyes, T217 Hudson, T235 Shao, T61 lensing).
A check, not a test of the formula: no plan was hashed, and the numbers to be matched were known.

Models: STASH; the lighter variant of Section 6.8 (archive name STASH-2: halo -0.1495 g dex, concentration x 1.15^g);
the uniformly lighter halo (-0.25757 g dex, concentration from the relation); the taper
M_new(r) = Y + (X - Y)(1 - t)^4 (1 + 4t), t = min(r / R200_new, 1), X = STASH, Y = the uniformly lighter halo.
g is the gas gate.

Results (verify265.py -> res265.json; rms of log predicted minus log measured in dex; SO73's values in brackets):
  Reyes et al. (2012), 3 bins: STASH 0.227 [0.227], variant 0.101 [0.101], taper 0.090 [0.090], standard 0.221
  Hudson et al. (2015), 13 blue bins, published masses: STASH 0.146 [0.147], variant 0.110 [0.110],
    taper 0.182 [0.182], standard 0.160; chi-square 28.4, 12.4, 42.8, 32.6 (95th percentile 22.4);
    taper mean -0.152 dex (halos too light)
  Hudson, masses +0.14 dex: STASH 0.222 [0.222], variant 0.111 [0.111], taper 0.116 [0.116];
    chi-square 79.7, 13.4, 14.5
  Shao et al. (2026), 4 dwarf bins, +0.192 dex step (T240): STASH 0.420 [0.420], variant 0.271 [0.271],
    taper 0.176 [0.176], Moster 0.175; with the +0.14 step: 0.389, 0.240, 0.149, Moster 0.175
  KiDS-1000 (Brouwer et al. 2021, Fig. 9), 4 stacks, 29 points, chi-square: STASH 63.04 [62.80],
    variant 75.10 [74.58], uniformly lighter 84.73 [83.93], taper 90.77 [90.02]. The compact covariance has no
    cross-stack terms, so block and full chi-square are equal here; SO73 used a survey covariance file.
  Checks: my own line-of-sight projection reproduces the archive's NFW projection to 1e-14 (X alone); the taper
    with 48 and 200 nodes agrees to 1e-14 (the integral is split at the taper edge).

Look after the run (look265_profile.py -> look265_profile.json): against STASH, the KiDS data are 1.2 to 1.8 times
higher at the outermost points (0.2 to 0.26 Mpc) and lower at the innermost. The taper keeps the inner profile (0.99
of STASH at 0.025 Mpc) and lowers the outer one (0.71 to 0.88 of STASH at 0.2 to 0.26 Mpc), the opposite of what the
data ask. The chi-square rises with any drop: 0.05 dex 67.7, 0.10 72.7, 0.15 78.2, 0.20 83.9, 0.258 90.8 (uniformly
lighter: 65.2, 68.5, 72.9, 78.1, 84.7). Caveat (paper, Section 6): the outermost KiDS points sit next to the 0.3 Mpc
beyond which satellites missed by the isolation criterion raise the signal.

Reading: every row SO73 reported reproduces. The halo-mass gains are the fitted 0.26 dex drop. On Hudson's published
masses that drop is too large (the 0.15 dex variant fits best), and the one profile test, KiDS, is worse for every
size of drop and worst for the taper, because the taper removes mass where the KiDS signal is already above STASH.
A drop that shrinks with stellar mass might reconcile the dwarfs with Hudson, but it adds a knob fitted after looking,
and KiDS would still ask for a flatter profile, not a steeper one.
