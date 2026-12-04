"""SA73 T156. Usage (from dmfit/): python3 t156_gas_step/gas156.py"""
import csv, json, numpy as np
from scipy.stats import spearmanr
P = '../pkg/A19_Data_Package/data/Clusters/'
G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19
prof = {}
for r in csv.DictReader(open(P + 'clash_standardized.csv')):
    if r['population'] != 'CLASH_cluster': continue
    prof.setdefault(r['canonical_cluster_name'], []).append((float(r['radius_kpc']), float(r['gbar_m_s2'])))
lens = {r['host']: float(r['M200c_1e14_Msun_h70inv']) * 1e14 for r in csv.DictReader(open(P + 'umetsu2016_table2.csv'))}
cal = []
for name, pts in prof.items():
    pts.sort(); rr = np.array([p[0] for p in pts]); mb = np.array([p[1] * (p[0] * KPC) ** 2 / G / MSUN for p in pts])
    if rr.max() < 500 or name not in lens: continue
    m500 = 10 ** np.interp(np.log10(500.), np.log10(rr), np.log10(mb)); cal.append((name, m500, lens[name]))
x = np.log10([c[1] for c in cal]); y = np.log10([c[2] for c in cal])
a1 = float(np.mean(y - x)); b2, a2 = np.polyfit(x, y, 1)
xx = list(csv.DictReader(open('xxl_T96_rows_used.csv')))
ok = [r for r in xx if r['M200MT_1e14'] not in ('', 'nan') and float(r['M200MT_1e14']) > 0]
mb = np.array([float(r['Mgas500kpc_1e11']) * 1e11 + 10 ** float(r['logMstar_D3']) for r in ok]); mt = np.log10([float(r['M200MT_1e14']) * 1e14 for r in ok])
def sc(p):
    d = p - mt; return dict(N=int(len(d)), mean=round(float(d.mean()), 4), rms=round(float(np.sqrt(np.mean(d ** 2))), 4), rms_about_median=round(float(np.sqrt(np.mean((d - np.median(d)) ** 2))), 4), spearman=round(float(spearmanr(p, mt)[0]), 3))
g1 = np.log10(mb) + a1; g2 = a2 + b2 * np.log10(mb)
res = dict(calibration=dict(N=len(cal), clusters=[c[0] for c in cal], logMb500_range=[round(float(x.min()), 2), round(float(x.max()), 2)], logM200_range=[round(float(y.min()), 2), round(float(y.max()), 2)],
           G1_offset=round(a1, 4), G1_scatter=round(float(np.std(y - x - a1)), 4), G2=[round(float(a2), 3), round(float(b2), 3)]),
           xxl_logMb500_range=[round(float(np.log10(mb).min()), 2), round(float(np.log10(mb).max()), 2)], G1=sc(g1), G2=sc(g2))
res['marks_G1'] = {'1_abs_mean_le_0.10': bool(abs(res['G1']['mean']) <= .1), '2_rms_le_0.25': bool(res['G1']['rms'] <= .25), '3_spearman_ge_0.4': bool(res['G1']['spearman'] >= .4)}
print(json.dumps(res, indent=1)); json.dump(res, open('t156_gas_step/res156.json', 'w'), indent=1)
