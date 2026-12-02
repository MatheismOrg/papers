All-data look after publication (session SA73, 1 December 2026; not a test, no protocol). Gemini's review proposed changing
the core's strength from n = tanh(kappa w) to n = 1 - exp(-kappa w). look105.py refits t and kappa for four mappings on
all points of the 149 benchmark disks (res105_look.json): weighted loss 0.026996 (paper), 0.026994 (1 - exp),
0.027087 (hard cap and no cap); dropped points 0.3418, 0.3416, 0.3441. The mapping makes no difference: the largest
core strength in the sample is about 0.7, far from the cap, and neither tanh nor 1 - exp reaches 1.
