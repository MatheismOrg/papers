SA73, 3 December 2026, 21:37 PST. Independent checks of three SO78 notes, own code (referee135.py -> res135_referee.json).
- T1945 (Bonferroni over Charlton's four blue bins): max |z| about -0.6 is 2.825 in bin 3, p = 0.0189; about zero
  1.325, p = 0.741; about T132, 1.005, p = 1.0. Reproduced exactly.
- T1946 (power of a 0.15 error, T132 values as truth): against -0.6 at least 98.6 percent in every bin; against zero
  5.3, 5.6, 13.7, 59.0 percent; error for 80 percent power against zero 0.117 in the top bin and 0.009 in the lowest.
  Reproduced exactly. SO78 is right that 0.15 settles -0.6, not zero.
- T1892, tracer case (c = 10, R_d/R_200 = 0.015, gamma = -0.101): direct finite differences give spin response 0.776,
  size slope on halo mass at fixed physical stellar angular momentum -0.144, at fixed effective spin +0.373 (angular
  momentum to 8 R_d; 0.778, -0.146, +0.373 to infinity). Reproduced exactly; the analytic forms 2/(1+B), -A/(1+B) and
  (4/3 - A)/(1+B) also follow in two lines from j = R_d <t V> with d ln V^2 = (E - 1) d ln r.
