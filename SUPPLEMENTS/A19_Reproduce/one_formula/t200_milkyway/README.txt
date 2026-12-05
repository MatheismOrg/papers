T200 (session SA73, 4 December 2026, written at 17:09 PST): the paper's Milky Way statement, checked with the final formula
and the newer Gaia DR3 curve.

Plan: PROTOCOL_T200.txt, sha256 4891bb5997313ce18c8b759223b203d5633a685346272203a02572b295fd647c, before any prediction.

Inputs: McMillan (2017) baryons as the paper's diag_milkyway.py; final formula (MOGF0IESBC) with M* 5.43e10, M_p = M*
plus McMillan's gas, R_e 5.75 kpc. Curves: Eilers et al. (2019, Table 1; the paper's) and Ou, Eilers and Frebel (2023,
arXiv:2303.12838, Table 1, Gaia DR3, 6.3 to 27.3 kpc). tables200.py -> ou23_tables.json; mw200.py -> res200.json.

Results (v_model / v_obs averaged; rms of log g_obs/g_model, dex):
  curve          formula halo        inside 15 kpc        beyond 15 kpc        all
  Eilers 2019    1.84e12, c 7.9      0.935 (0.059 dex)    0.989 (0.051)        0.960 (0.055)
  Ou 2023        same                0.921 (0.071)        0.977 (0.054)        0.950 (0.063)
  NFW halo (same concentration law) that matches the curve on average beyond 15 kpc: 2.0e12 (Eilers), 2.2e12 (Ou).
  Point by point: model 211-214 km/s inside 10 kpc against 227-234 observed; 199 km/s at 23.7 and 27.3 kpc against 177
  and 173 observed.

Reading. The paper's statement stands on its own curve (the formula within 7 percent on average, 6.5 percent low inside
15 kpc) and nearly on the newer one (8 percent low inside 15 kpc). The model curve is flatter than the measured ones:
low by 7 to 8 percent inside 10 kpc and high by 12 to 15 percent at the last two points (23 to 27 kpc), where the
measurements' systematic errors are largest. On average beyond 15 kpc the curves would take an even heavier NFW halo
(2.0 to 2.2 x 10^12) with this baryonic model, so they do not by themselves call for a light Milky Way halo; the tension
is in the profile, not the mass.

Revision candidate (only when the referee reports arrive), 5/10: one sentence beside the Eilers comparison: the Gaia DR3
curve of Ou et al. (2023) gives the same average (8 percent low inside 15 kpc, 2 percent beyond), with the model flatter
than the measured decline at 23 to 27 kpc.
