T228 (session SA73, 4 December 2026, written at 23:05 PST): a LOOK after forecast 9 was decided: which warm dark matter
particle masses do the 128 compact gas-poor dwarfs of T225 disfavor?

Plan: PROTOCOL_T228.txt, sha256 c5c8c1a8efe01b0e501d0651bf879beb79f86e9ca45b2881642352746c96acc5, before the scan.
Method: scan228.py (T225's 128 rows; harness_T64 MOGF0IESBW: concentration times (1 + 15 M_hm/M)^-0.3, M_hm = 1.3e10/h
(m/keV)^-3.33, h 0.671) -> res228.json.

Results (formula, cusped: error 0.3071, mean +0.025):
  thermal relic   log M_hm   warm error   mean     formula - warm (95 percent)     concentration factor (median)   reading
  1 keV           10.29      0.340        +0.141   -0.033 (-0.060, -0.006)         0.73                            disfavored
  2 keV           9.29       0.310        +0.051   -0.003 (-0.011, +0.003)         0.95                            not disfavored
  3 keV           8.70       0.308        +0.033   -0.001 (-0.003, +0.001)         0.99                            not disfavored
  6 keV           7.70       0.307        +0.026   -0.000 (-0.000, +0.000)         1.00                            indistinguishable
Reading (the plan's rule): the dwarfs disfavor a 1 keV thermal relic (its halos too loose by 27 percent in concentration,
predicting too little pull) and cannot tell 2 keV or heavier from cold dark matter: a lower limit of about 1 keV, much
weaker than the Lyman-alpha forest limits (several keV). With T226 and T227: these dwarfs limit self-interaction (below
about 0.3 cm^2/g) far more than they limit warm or fuzzy dark matter.

Revision candidate (beside T226 and T227), 4/10: warm dark matter is disfavored by the compact dwarfs only at 1 keV.
