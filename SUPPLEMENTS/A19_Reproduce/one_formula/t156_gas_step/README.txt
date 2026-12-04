Follow-up (SA73, 4 December 2026, 12:21 to 12:23 PST). Not in the paper. PROTOCOL_T156.txt (SHA-256 b5414075c45bdfc8...,
before any score). gas156.py -> res156.json (reads ../pkg CLASH tables and dmfit/xxl_T96_rows_used.csv, unchanged).
Gas step calibrated only on CLASH: baryons inside a fixed 500 kpc (Tian et al. 2020 profiles; 11 clusters reach 500 kpc)
against Umetsu et al. 2016 lensing M200: M200 = 10^1.606 x M_b500 (about 40 times), scatter 0.19 dex on CLASH; free slope
0.999 (so slope 1 is what CLASH itself says).
Applied unchanged to 31 XXL clusters (an order of magnitude lighter: log M_b500 11.9 to 13.2 against CLASH 13.4 to 13.8):
  gas step G1: mean +0.090, rms 0.249, Spearman with M200MT 0.566
  for comparison (T96): STASH with gas 0.325 (mean +0.21, Spearman 0.29); constant 0.263; gas power law fitted inside
  XXL by five folds 0.217.
Marks: (1) |mean| at most 0.10 MET (0.090); (2) rms at most 0.25 MET (0.249); (3) Spearman at least 0.4 MET. Three of three,
the first two narrowly.
Reading: the baryons inside a fixed 500 kpc carry single-cluster masses, with one number set on CLASH that holds for
groups ten times lighter; STASH's starlight-plus-selection route does not (its brightest-galaxy masses even anti-correlate
with lensing mass in XXL). This supports building a gas step into STASH's cluster branch at the revision.
Caveat: the XXL gas-mass ranking was seen in T96, so only the CLASH calibration and its transfer are new here.
