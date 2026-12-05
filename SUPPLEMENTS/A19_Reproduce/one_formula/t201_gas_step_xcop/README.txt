T201 (session SA73, 4 December 2026, written at 17:10 PST): T156's gas step for the cluster branch, tested on X-COP.

Plan: PROTOCOL_T201.txt, sha256 261cd53a97c815acd8627a95dd3346d56bcf7da7db478137c87722787beb1b4d, before any score.

Recipe (T156, unchanged, set on 11 CLASH clusters with lensing masses): M200 = 10^1.606 x the baryons inside 500 kpc.
X-COP baryons inside 500 kpc as T198 (gas: f_gas,500 M500 times the stacked profile's fraction; brightest galaxy from
2MASS K). Observed: Ettori et al. (2019) hydrostatic M200. step201.py -> res201.json.

Results (12 clusters; log observed/predicted M200):
  recipe                     mean     rms     Spearman    marks (|mean| 0.10, rms 0.25, Spearman 0.4)
  gas step (M/L_K 0.8)       +0.005   0.103   +0.62       3 of 3
  formula's halo mass        +0.040   0.166   -0.11       (reported)
  The checks at M/L_K 0.6 and 1.0 give the same gas-step result (the gas dominates the baryons inside 500 kpc).

Reading. Calibrated on lensing masses of CLASH clusters, the gas step carries unchanged to the twelve SZ-chosen X-COP
clusters with almost no offset and a scatter of 0.10 dex, and it ranks them; the formula's halos, which come from the
brightest galaxies through the Moster relation, get the average roughly right but do not rank the clusters at all.
With XXL (T156) this is the second sample on which the gas step passes all three marks. Caveat: X-COP's masses are
hydrostatic, built from the same X-ray gas density that gives the gas mass, so part of the agreement in scatter and
ranking is shared input, not independent confirmation; the offset (+0.005) transfers from lensing to hydrostatic masses
as well, which a typical hydrostatic bias of about 10 percent would not much change.

Revision candidate (only when the referee reports arrive), 8/10: the cluster branch's gas step (T156), now passing on XXL
and X-COP, with the caveat that X-COP's masses share the gas data.
