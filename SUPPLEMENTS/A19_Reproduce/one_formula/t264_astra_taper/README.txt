T264 (session SA73, 13 December 2026): an independent rebuild of the "taper" formula reported by session SO73 (T88):
M_new(r) = Y + (X - Y)(1 - t)^4 (1 + 4t), t = min(r / R200_new, 1), with the halo of gas-holding galaxies made lighter by
0.25757 dex times the gas gate. SO73's package was read (README, results) and none of its code was run; verify264.py
uses this repository's own harness. A check, not a test of the formula: no plan was hashed, and the numbers to be matched
were known.

Results (verify264.py -> res264.json), SO73's values in brackets:
  Dwarf lensing halo masses (Treiber et al. 2025; rms of log predicted minus log measured, +0.14 dex mass step):
    DES, 7 bins (the calibration): mean STASH excess 0.2576 [0.25757]; STASH 0.310 [0.310], STASH-2 0.204 [0.204],
      taper 0.173 [0.173], Moster 0.239
    DESI, 6 bins: STASH 0.347 [0.347], STASH-2 0.211 [0.211], taper 0.133 [0.133], Moster 0.160
  SPARC, 149 disks, 2,700 points, frozen coefficients, in sample (SO73 scores held out, hence the different level):
    STASH 0.14952 [0.15306], taper 0.14950 [0.15315], uniformly lighter halo 0.16619 [0.16927]
    change from STASH: taper -0.00002 [+0.00009], uniform +0.0167 [+0.0162]
    the rotation-curve points sit at a median 5 percent of the new halo radius (largest 44 percent), where the taper
    changes the enclosed dark mass by a median 0.5 percent (at most 25 percent)
Not rebuilt here: the KiDS profile chi-square (62.80 -> 90.02), Shao, Reyes and Hudson rows, the surrounding-matter term.

Reading: SO73's lensing and rotation-curve numbers reproduce. As SO73's own README says, the lensing gain is the fitted
0.26 dex drop in M200 (DES and DESI bins come from one study), and the rotation curves are untouched because they do not
reach the radii where the taper acts; the halo-mass summaries cannot test the taper's radial profile, and the one profile
test reported (KiDS) is worse than STASH.
