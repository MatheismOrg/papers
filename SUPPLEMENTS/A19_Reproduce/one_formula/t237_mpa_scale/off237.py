"""SA73 T237 (PROTOCOL_T237.txt): MPA/JHU minus NSA stellar masses at log M* 8 to 10. Usage (from dmfit/):
python3 -I t237_mpa_scale/off237.py ../dl237/nsa_mpa.csv"""
import sys, csv, json
import numpy as np
R = list(csv.DictReader(open(sys.argv[1])))
mpa = np.array([float(r['lgm_tot_p50']) for r in R]); ep = np.log10([float(r['elpetro_mass']) for r in R]) + 0.310; se = np.log10([float(r['sersic_mass']) for r in R]) + 0.310
ok = np.isfinite(mpa) & np.isfinite(ep) & np.isfinite(se) & (mpa > 0)
rng = np.random.default_rng(20261205)
def med(d):
    b = [np.median(d[rng.integers(0, len(d), len(d))]) for _ in range(2000)]; lo, hi = np.percentile(b, [2.5, 97.5])
    return dict(n=int(len(d)), median=round(float(np.median(d)), 3), ci95=[round(float(lo), 3), round(float(hi), 3)], spread_16_84=[round(float(np.percentile(d, 16)), 3), round(float(np.percentile(d, 84)), 3)])
out = dict(n_rows=len(R), n_ok=int(ok.sum()))
for lab, nsa in (('elpetro', ep), ('sersic', se)):
    d = (mpa - nsa)[ok]; m = mpa[ok]
    out['x_' + lab] = med(d)
    out['x_' + lab + '_by_bin'] = {f'{a:.1f}-{a + 0.5:.1f}': med(d[(m >= a) & (m < a + 0.5)]) for a in (8.0, 8.5, 9.0, 9.5)}
out['step_for_shao_elpetro_route'] = round(0.177 - out['x_elpetro']['median'], 3)
out['step_for_shao_sersic_route'] = round(0.100 - out['x_sersic']['median'], 3)
print(json.dumps(out, indent=1)); json.dump(out, open('t237_mpa_scale/res237.json', 'w'), indent=1)
