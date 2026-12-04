Diagnostic (SA73, 4 December 2026, 10:59 PST). Not in the paper. PROTOCOL_T151.txt (SHA-256 3e750893f883c89d..., before any
number). mstar151.py -> res151.json. Lens stellar masses scaled by 10^d in the four KiDS-1000 stacks:
  d       STASH chi2  inner model/data (4 stacks)      outer (stacks 1-3)
  -0.2    114.3       0.58 0.70 0.68 0.65              0.96 0.87 0.83
  -0.1     79.2       0.67 0.81 0.79 0.75              1.08 0.99 0.94
   0       63.0       0.77 0.93 0.91 0.87              1.22 1.12 1.07
  +0.1     78.3       0.89 1.07 1.06 1.03              1.38 1.27 1.24
  +0.2    154.9       1.02 1.23 1.23 1.27              1.56 1.44 1.47
  (T149 variant: 145.1, 102.4, 75.1, 73.9, 125.5 for the same d)
Reading: a stellar-mass scale error moves the inner and outer signal together; the data need the inner up and the
outer down at once, so the shape problem is not the stellar masses. The measured profiles are more centrally
concentrated than the models, which points to more tightly packed halos (or mass near the lenses) in the stacks.
(STASH total 63.0 here against 64.5 in the paper's held-out score: these use all 149 disks' coefficients.)

CORRECTION (4 December 2026, 11:45 PST, found in T153): the KiDS bins run from large to small radius (bin 1 is about
0.2 Mpc, the last about 0.04 Mpc in stack 1), so the columns labelled "inner" above are the FAR-OUT half and "outer"
the CLOSE-IN half. Corrected reading: STASH is too LOW far out (model/data 0.77 to 0.93) and too HIGH close in (1.07
to 1.22). The data want less mass close in and more far out, i.e. less centrally concentrated profiles or extra mass
at large radii, not more packing.
