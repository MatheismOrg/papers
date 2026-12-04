T166: why every candidate misses the lightest KiDS-1000 stellar-mass stack
Diagnostic follow-up (SA73, 4 December 2026; plan 14:44 PST, results 14:45 PST). Not part of the paper.
Plan: PROTOCOL_T166.txt, SHA-256 4b90a7983d356e44973a2999ba540e377a397d9f724ef6cf1967e4caf0c103d6 (a first hash,
11692a69..., carried a wrong clock time in its first line and was replaced before anything was run). Seen before the
plan: the stack-1 residuals of published STASH. Script stack166.py (T164's models and contamination grid), res166.json.

The point: stack 1's innermost g_bar bin (the last in the file, g_bar about 3.9e-12 m/s^2) measures -7.15 +- 12.28
Msun/pc^2. Its typical projected radius is about 24 kpc (lensing-weighted over the stack's galaxies), the smallest of all
29 points (the other stacks' innermost points sit at 37 to 58 kpc) and inside the 0.03 Mpc inner edge of the distance
range that the g_bar binning approximates (Brouwer et al. 2021). Stars and gas alone predict +7.41 there (the measurement
is 1.19 sigma below even that); the candidates predict STASH 43.2, STASH-2 41.5, MOND 39.0, standard halos 37.8.

                                   STASH     STASH-2   MOND      standard
stack 1 chi2, 9 points             28.61     33.69     29.41     34.29
stack 1 chi2 without the point     11.79     18.04     15.28     20.89      (8 points)
  p                                0.161     0.021     0.054     0.0074
all stacks at f = 0, 29 points     63.04     75.10     88.99     103.55
  without the point, 28 points     46.21     59.44     74.85     90.15
  p                                0.017     4.8e-4    3.8e-6    1.9e-8
best with contamination, 28 pts    32.75     29.31     29.24     88.28
  p (25 dof)                       0.138     0.251     0.254     5.5e-9
marginal -2 ln L, 28 points        37.40     34.11     35.38     91.31
  minus STASH                      0         -3.29     -2.02     +53.91
every stack's innermost point out (25 points):
  marginal minus STASH             0         -2.30     +0.76     +45.55

Marks: (1) STASH's stack 1 without the point at most 15.51: met (11.79). (2) All four: NOT met (STASH-2 18.04, standard
20.89; MOND 15.28). (3) T164 order unchanged: NOT met (MOND moves 2.02 ahead of STASH, just outside the planned band of 2).

Reading:
1. Stack 1's misfit is one point: the closest radius in the data, measured below its own stars and gas. No model with
   dark matter reaches it, so it costs every candidate 14 to 17 and separates none of them.
2. Without it, STASH fits stack 1 well (p 0.16) and leads at f = 0 (46.2 against 59.4, 74.9, 90.2). With the shared
   contamination allowance STASH, STASH-2 and MOND all fit KiDS acceptably (p 0.14 to 0.25); standard halos do not.
3. The STASH versus MOND order on KiDS flips with such data choices (-2.0 to +0.8), as with the host prior in T164: these
   stacks separate both from standard halos (by 45 to 54) but not from each other.

Addendum (14:47 PST): already in the paper. Table 9's last row (the stricter mask without this negative point, 24 points:
chi2 21.3; MOND 4 percent, standard halos under 0.01 percent) and Sections 6.3 and 6.6 set this point aside and name it.
What T166 adds is only the four-way comparison under T164's shared contamination allowance, and the point's radius.
No new revision sentence is needed for the point itself.
