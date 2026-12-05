T226 (session SA73, 4 December 2026, written at 22:23 PST): a LOOK after forecast 9 was decided: which self-interaction
cross-sections do the 128 compact gas-poor dwarfs of T225 disfavor?

Plan: PROTOCOL_T226.txt, sha256 38203fbf902af58f08d7d3abd655b02b5661febfa0e56aa9d93798eb2e5c1b9a, before the scan.
Method: scan226.py (T225's 128 rows and models; score182.sidm_g at s0 / (1 + (v/344 km/s)^2) cm^2/g) -> res226.json.
The s0 = 1 row reproduces T225 (-0.0204, range -0.0346 to -0.0073).

Results (formula error 0.3071, mean +0.025; every self-interaction solution converged):
  s0 (cm^2/g)   SIDM error   mean     formula - SIDM (95 percent)     core radius / r (median)   reading
  0.1           0.3074       +0.026   -0.0003 (-0.0009, +0.0000)      0.47                       not disfavored
  0.3           0.3113       +0.038   -0.0042 (-0.0080, -0.0008)      1.56                       disfavored
  1             0.3275       +0.094   -0.0204 (-0.0346, -0.0073)      3.72                       disfavored
  3             0.3523       +0.157   -0.0452 (-0.0702, -0.0220)      6.94                       disfavored
Reading (the plan's rule): the dwarfs disfavor every cross-section on the grid from 0.3 cm^2/g up (at these dwarfs'
speeds the velocity factor is near 1): self-interaction must stay below about 0.3 cm^2/g here, small enough that the
cores stay inside the measured radius. At 0.1 the cored and cusped halos are indistinguishable (difference 0.0003 dex).
Caveats: the cores are built on the formula's own halos (same mass and concentration) with ten billion years of
scattering and Plummer baryons; cluster and group dwarfs may also have been heated or stripped by tides; the preference at
0.3 is small (0.004 dex), and grows with the cross-section.

Revision candidate (with forecast 9), 6/10: on the 128 compact dwarfs, cored halos from self-interaction of 0.3 cm^2/g or
more are disfavored against the formula's cusps (0.004 dex at 0.3, 0.020 at 1, 0.045 at 3); 0.1 cannot be told apart.
