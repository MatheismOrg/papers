T164: KiDS-1000 stellar-mass stacks with one shared, marginalized satellite-contamination model
Request: Astra (SO78 T1948). Plan: PROTOCOL_T164.txt, SHA-256 839024be06cca6737c4425dfdb386cfab6d057fa53df71ac1db6e2df3f9c8f02,
written and hashed before any score (4 Dec 2026, 14:28 PST). Script marg164.py, output res164.json.

Data: the 4 KiDS-1000 stellar-mass stacks used in the paper (29 points, primary mask, all lenses as disks, as in T150 to T163).
Candidates: STASH (published), STASH-2 (frozen in T162), MOND (simple nu, a0 = 1.2e-10; the Table 8 row), standard halos (the Table 8 row).
Contamination model, the same for all four: a share f of lenses carries the signal of an offset host.
  f = 0, 0.025, ..., 0.2 (Brouwer et al. 2021: isolated sample about 80 percent pure); host log M = 12.5 to 14.0 in steps of 0.25;
  offsets uniform in projected radius up to x_off r200, x_off = 0.25, 0.5, 1.0.
  NFW host (Dutton and Maccio concentration, z = 0.25) for STASH, STASH-2 and standard halos.
  MOND host: baryons of 0.1 times the host mass as a point plus its MOND phantom mass, projected numerically, same offsets, no external field.
  Uniform prior over the grid (9 x 7 x 3 = 189 points). Marginal = -2 ln of the grid mean of exp(-chi2/2).

                                  STASH      STASH-2    MOND       standard   
chi2 at f = 0 (29 points)         63.04      75.1       88.99      103.55     
  p (29 dof)                      2.5e-04    5.9e-06    5.2e-08    2.6e-10    
best chi2 on the grid             49.83      45.49      48.15      101.8      
  p (26 dof)                      0.0033     0.0104     0.0052     6.4e-11    
  best f                          0.025      0.05       0.175      0.025      
  best host log M                 14.0       13.75      12.5       14.0       
  best x_off                      0.25       0.25       0.5        0.5        
marginal -2 ln L                  54.59      50.3       54.64      104.85     
marginal minus STASH              0.0        -4.29      0.05       50.26      

Reading:
1. With the same contamination allowance for all, STASH and MOND tie on these stacks (difference 0.05). STASH-2 is lower by 4.3
   (odds about 8.5 to 1 on these data alone; STASH-2 is post hoc, see caveat). Standard halos are higher by 50.
2. Without the allowance the order is STASH 63.0, STASH-2 75.1, MOND 89.0, standard 103.6. Contamination helps MOND most
   (its best uses f = 0.175 with the lightest hosts), STASH-2 next, STASH less, standard halos hardly at all.
3. Best points sit at grid edges (STASH log M 14 and x_off 0.25; STASH-2 x_off 0.25; MOND log M 12.5), so best-fit chi2
   values would drop a little on a wider grid. The marginal over the planned prior is the fair number.

Added after seeing the result (not in the plan): sens164.py, sens164.json. Marginal minus STASH on parts of the prior:
prior part                        STASH      STASH-2    MOND       standard   
all                               0.0        -4.29      0.05       50.26      
x_off 0.25                        0.0        -4.73      2.83       50.63      
x_off 0.5                         0.0        -5.02      -1.58      50.66      
x_off 1.0                         0.0        -3.25      2.9        49.93      
logM 12.5-13.25                   0.0        -3.85      -1.93      49.3       
logM 13.25-14                     0.0        -4.42      4.2        50.94      
f 0-0.1                           0.0        -3.65      2.32       49.44      
   STASH-2 stays ahead of STASH in every part (3.3 to 5.0). The STASH versus MOND order depends on the host prior:
   light hosts or offsets of 0.5 r200 favor MOND (by 1.6 to 1.9); heavy hosts, tight or wide offsets, or f up to 0.1 favor STASH (by 2.3 to 4.2).

Per-stack chi2 (stack 1 = lowest stellar mass, log M* about 9.8, 9 points; stacks 2 to 4 have 20 points):
  STASH     f = 0: [28.61, 16.82, 7.39, 10.21]   best: [25.27, 13.46, 6.04, 5.06]
  STASH-2   f = 0: [33.69, 18.66, 8.84, 13.9]   best: [25.29, 10.83, 5.94, 3.44]
  MOND      f = 0: [29.41, 18.82, 12.88, 27.88]   best: [28.75, 9.77, 3.62, 6.01]
  standard  f = 0: [34.29, 18.63, 9.75, 40.88]   best: [29.27, 15.49, 10.54, 46.49]
   Stack 1 is missed by every candidate (best chi2 25.3 to 29.3 on 9 points, p 0.0006 to 0.003), so it sets the low absolute
   p-values but does not separate the candidates. On stacks 2 to 4 (20 points, 17 dof at the best point) STASH has p 0.105,
   STASH-2 0.264, MOND 0.306, standard halos 8e-09.

Caveats: STASH-2 took its size from KiDS late-type profiles (the type-split stacks of the same survey, not these stellar-mass
stacks), so these stacks are not a fully independent test; the unused Velander blue test (T163) did not confirm it. The MOND host
ignores the external field effect, which would weaken the phantom mass of hosts far out. No marks were set in the plan.
