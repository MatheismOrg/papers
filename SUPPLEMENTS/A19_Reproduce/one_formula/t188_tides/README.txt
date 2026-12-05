T188 (session SA73, 4 December 2026, written at 16:28 PST): tides as the other explanation of T185's low Andromeda densities.

Plan: PROTOCOL_T188.txt, sha256 df60686028a394a4076a9979372daf846315da34bb55c4a19fb9dd8e65eb84a3, written at 16:28 PST
before any score.

Proxy: present-day 3D distance to the host (distance_host in the paper's LVDB file). Residuals at 150 pc from T187
(history recipe, own times) and T185/T65 (the formula's cusps).

Results (Spearman correlation of the residual with log distance; one-sided permutation p, nearer dwarfs lower):
  set                       history recipe H1         formula's cusps G
  Andromeda 11 (primary)    +0.145, p = 0.33          +0.227, p = 0.25
  all 19                    +0.030, p = 0.46          -0.030, p = 0.56
  Milky Way 8               +0.095, p = 0.42          -0.214, p = 0.71
Mark: NONE SEEN. The present-day distance is a weak stand-in for the closest approach and 11 dwarfs give little power,
so this does not rule tides out; it only finds no sign that the nearer dwarfs are the low ones.
Description (not tested): after the history recipe, the Milky Way eight average +0.08 dex and the Andromeda eleven -0.06,
so about 0.14 dex of host difference remains, the size of effect the density papers' authors attribute to Andromeda's
stronger tides.

Files: PROTOCOL_T188.txt/.sha256; tides188.py -> res188.json. Run from dmfit/t65_history:
PYTHONPATH=..:. python3 ../t188_tides/tides188.py
