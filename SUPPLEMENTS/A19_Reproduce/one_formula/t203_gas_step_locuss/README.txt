T203 (session SA73, 4 December 2026, written at 17:13 PST): T156's gas step against weak-lensing masses that share no data
with the gas (LoCuSS), to remove T201's caveat.

Plan: PROTOCOL_T203.txt, sha256 9f97a983120c3386fe482d07229be59e34cf04b7849fbdc35f3db4338b7122dd, before any score.
(While running, the critical density in the script was first written with a factor 100 too many in H; corrected before
any result was read: rho_c = 3 H(z)^2 / (8 pi G) with H in km/s/kpc, the harness's units.)

Data: Mulroy et al. (2019, arXiv:1901.11276) Table 1 (Okabe and Smith 2016 weak-lensing M500, redshift) and Table 2
(gas mass inside r500,WL from Martino et al. 2014; L_K of the brightest galaxy); 41 clusters with both masses (40 with
L_K). tables203.py -> mulroy_tables.json; step203.py -> res203.json.

Results (log M500_WL / predicted M500):
  recipe                         n    mean     rms     Spearman    marks (|mean| 0.10, rms 0.25, Spearman 0.4)
  gas step                       41   +0.017   0.173   0.35        2 of 3 (ranking just short)
  formula's halo (from the BCG)  40   +0.047   0.183   0.06        (reported)

Reading. Against lensing masses independent of the gas, the gas step set on CLASH keeps its level (+0.017) and its
scatter of 0.17 dex includes the lensing errors of 0.1 to 0.15 dex per cluster; it ranks these clusters only weakly
(0.35), over a narrow mass range (M500 2 to 15 x 10^14), but better than the formula's route through the brightest
galaxy (0.06). With XXL (3 of 3, lensing) and X-COP (3 of 3, hydrostatic), the gas step now has three samples: its level
transfers everywhere; its ranking is strong where the mass range is wide.

Revision candidate (only when the referee reports arrive), 8/10 with T156 and T201: the gas step for the cluster
branch, with LoCuSS's 2 of 3 marks (level and scatter met, ranking 0.35).
