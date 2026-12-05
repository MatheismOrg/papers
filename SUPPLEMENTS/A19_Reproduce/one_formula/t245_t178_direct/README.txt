T245 (session SA73, 5 December 2026, written at 04:21 PST), queue item 60: T178 (KiDS disk-type lensing along the
rotation-curve line) on the direct stellar-mass ladder.

Plan: PROTOCOL_T245.txt, sha256 9c5a4bab9664db62df984c9f165cacb0c4359cdf366b75211e291cd238eb9bd1, before the run.
line245.py executes line178.py up to "res = {}" (nothing of T178 rewritten; md5 checked) -> res245.json.

Results (late-type chi^2, blue + disc, 7 inner bins each, along F, dM = 1.0, 0; 1.1, -0.103; 1.15, -0.150; 1.2,
-0.194; 1.25, -0.236; 1.3, -0.277; 1.4, -0.352):
  late-type step                 chi^2 along the line                              best
  +0.177 (T178, reproduced)      96.4 64.5 54.9 48.4 44.3 42.0 41.8               41.8 at F 1.4 (edge)
  +0.062 (direct, elpetro)       59.3 42.7 39.1 37.6 37.8 39.3 44.9               37.6 at F 1.2, dM -0.194
  +0.068 (direct, Sersic)        60.7 43.5 39.6 37.9 37.9 39.2 44.6               37.9 at F 1.25, dM -0.236
  (published masses, T178: best 35.8 at STASH-2's point F 1.15; MOND 23.6, T177)
T178's marks re-read at the direct step: (1) published best at most 30: not met (unchanged); (2) own-scale best at most
40: now MET (37.6); (3) own-scale best inside the range: now MET (F 1.2 to 1.25, next to STASH-2's 1.15).

Reading: on the direct ladder the disk-type lensing's best NFW point along the rotation-curve line lies inside the
line, next to STASH-2's frozen point, with chi^2 37.6 to 37.9 (between the published-mass 35.8 and T178's 41.8). The
main statement of T178 stands: no NFW halo that keeps the disk rotation curves fits this lensing as well as MOND
(23.6); the miss lies in how the halo signal falls with radius. What changes is that STASH-2's point is close to the
best NFW point on the measured mass scale too, not only on the published masses.
