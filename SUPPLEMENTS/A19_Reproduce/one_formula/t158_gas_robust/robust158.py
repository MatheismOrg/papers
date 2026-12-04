"""SA73 T158. Usage (from dmfit/): python3 t158_gas_robust/robust158.py"""
import csv, json, numpy as np
from scipy.stats import spearmanr
P = '../pkg/A19_Data_Package/data/Clusters/'; G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
prof = {}
for r in csv.DictReader(open(P + 'clash_standardized.csv')):
    if r['population'] == 'CLASH_cluster': prof.setdefault(r['canonical_cluster_name'], []).append((float(r['radius_kpc']), float(r['gbar_m_s2'])))
lens = {r['host']: float(r['M200c_1e14_Msun_h70inv']) * 1e14 for r in csv.DictReader(open(P + 'umetsu2016_table2.csv'))}
cal = []
for n, pts in prof.items():
    pts.sort(); rr = np.array([p[0] for p in pts]); mb = np.array([p[1] * (p[0] * KPC) ** 2 / G / MSUN for p in pts])
    if rr.max() >= 500 and n in lens: cal.append((np.log10(10 ** np.interp(np.log10(500.), np.log10(rr), np.log10(mb))), np.log10(lens[n])))
cal = np.array(cal); off = cal[:, 1] - cal[:, 0]
xx = list(csv.DictReader(open('xxl_T96_rows_used.csv')))
def num(s):
    try: return float(s)
    except ValueError: return float('nan')
mb = np.log10([num(r['Mgas500kpc_1e11']) * 1e11 + 10 ** num(r['logMstar_D3']) for r in xx])
mt = np.log10([num(r['M200MT_1e14']) * 1e14 for r in xx]); wl = np.array([num(r['M200_lensing_1e14']) * 1e14 for r in xx]); sn = np.array([num(r['SN']) for r in xx])
T = np.isfinite(mt); Lk = np.isfinite(wl) & (wl > 0)
def score(a):
    d = (mb + a - mt)[T]; return float(d.mean()), float(np.sqrt(np.mean(d ** 2)))
res = {'N_clash': int(len(off)), 'offset_all': round(float(off.mean()), 4)}
loo = []
for i in range(len(off)):
    a = float(np.delete(off, i).mean()); m, r = score(a); loo.append(dict(left_out=i, offset=round(a, 4), xxl_mean=round(m, 4), xxl_rms=round(r, 4)))
res['leave_one_out'] = loo; res['loo_range'] = dict(mean=[min(l['xxl_mean'] for l in loo), max(l['xxl_mean'] for l in loo)], rms=[min(l['xxl_rms'] for l in loo), max(l['xxl_rms'] for l in loo)])
rng = np.random.default_rng(20261204); bm = []; br = []
for _ in range(4000):
    a = float(off[rng.integers(0, len(off), len(off))].mean()); m, r = score(a); bm.append(m); br.append(r)
bm, br = np.array(bm), np.array(br)
res['bootstrap'] = dict(mean_ci95=[round(float(v), 4) for v in np.percentile(bm, [2.5, 50, 97.5])], rms_ci95=[round(float(v), 4) for v in np.percentile(br, [2.5, 50, 97.5])],
                        share_mark1=round(float(np.mean(np.abs(bm) <= .1)), 3), share_mark2=round(float(np.mean(br <= .25)), 3), share_both=round(float(np.mean((np.abs(bm) <= .1) & (br <= .25))), 3))
a = float(off.mean()); pred = 10 ** (mb + a)
res['vs_lensing'] = dict(spearman_all=round(float(spearmanr(pred[Lk], wl[Lk])[0]), 3), N=int(Lk.sum()))
for s in (2, 3):
    k = Lk & (sn >= s); res['vs_lensing']['median_log_ratio_SN_ge_%d' % s] = [int(k.sum()), round(float(np.median(np.log10(pred[k] / wl[k]))), 3)]
print(json.dumps({k: v for k, v in res.items() if k != 'leave_one_out'}, indent=1)); json.dump(res, open('t158_gas_robust/res158.json', 'w'), indent=1)
