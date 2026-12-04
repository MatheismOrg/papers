Diagnostic (SA73, 4 December 2026, 10:17 PST). Not in the paper. PROTOCOL_T150.txt (SHA-256 767fc10acaa23cb6..., before
any number). diag150.py -> res150.json. KiDS-1000 stellar-mass stacks (primary mask), model / data:
  stack   STASH chi2  inner  outer     T149 variant chi2  inner  outer     bins
  0       28.6        0.77   -0.25*    33.7               0.64   -0.29*    9
  1       16.8        0.93   1.22      18.7               0.83   1.15      7
  2        7.4        0.91   1.12       8.8               0.84   1.07      7
  3       10.2        0.87   1.07      13.9               0.81   1.03      6
  (* the lowest-mass stack has a negative outer data point, so its outer ratio is not meaningful)
Reading: STASH already falls BELOW the mass stacks at small radii (by 7 to 23 percent) and lies ABOVE them at large
radii (7 to 22 percent). The variant lowers both: it helps outside and hurts inside, and the inner bins weigh more.
So the miss is a profile shape problem in the mass stacks, present in STASH too (the paper's open lensing-profile
point), not a sign that disk halos are heavy. Inner excess candidates: stellar masses or stellar profiles of the
lenses, satellites near the lenses, or more central dark matter. The gas-rich share computation failed (array shape)
and is not reported.

CORRECTION (4 December 2026, 11:45 PST, found in T153): the KiDS bins run from large to small radius (bin 1 is about
0.2 Mpc, the last about 0.04 Mpc in stack 1), so the columns labelled "inner" above are the FAR-OUT half and "outer"
the CLOSE-IN half. Corrected reading: STASH is too LOW far out (model/data 0.77 to 0.93) and too HIGH close in (1.07
to 1.22). The data want less mass close in and more far out, i.e. less centrally concentrated profiles or extra mass
at large radii, not more packing.
