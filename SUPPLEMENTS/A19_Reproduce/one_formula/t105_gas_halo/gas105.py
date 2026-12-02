"""SA73 T105: PROTOCOL_T105.txt. Usage: python3 -I gas105.py <table2.tsv> <table1.tsv> <out.json>"""
import sys, json, numpy as np
from scipy.stats import spearmanr
FB = 0.0490 / 0.3175
def rows(p):
    L = [l.rstrip('\n').split('\t') for l in open(p, encoding='utf-8') if l.strip() and not l.startswith('#')]
    h = L[0]; return [dict(zip(h, [x.strip() for x in r])) for r in L[3:] if len(r) == len(h)]
t2 = [r for r in rows(sys.argv[1]) if float(r['fgas']) > 0]; t1 = {r['Name'].replace('ABELL-', 'A').replace(' ', '').upper() for r in rows(sys.argv[2])}
f = np.array([float(r['fgas']) for r in t2]); z = np.array([float(r['z']) for r in t2]); e = np.log10(FB / f); n = len(e)
rng = np.random.default_rng(20261201); idx = rng.integers(0, n, (4000, n))
rs = np.array([spearmanr(e[i], z[i]).correlation for i in idx])
perm = rng.permutation(n); cv = np.zeros(n)
for k in range(5):
    te = perm[k::5]; tr = np.setdiff1d(perm, te); cv[te] = e[te] - np.median(e[tr])
inl = np.array([r['Name'].replace(' ', '').upper() in t1 for r in t2])
out = dict(n=n, f_b=round(FB, 4), median_fgas=round(float(np.median(f)), 4), median_e=round(float(np.median(e)), 4), mean_e=round(float(e.mean()), 4),
           rms_about_zero=round(float(np.sqrt(np.mean(e ** 2))), 4), rms_about_median=round(float(np.sqrt(np.mean((e - np.median(e)) ** 2))), 4),
           spearman_e_z=round(float(spearmanr(e, z).correlation), 3), spearman_ci95=np.percentile(rs, [2.5, 97.5]).round(3).tolist(),
           one_number_cv_rms=round(float(np.sqrt(np.mean(cv ** 2))), 4), z_range=[float(z.min()), float(z.max())],
           with_lensing_mass_in_table1=dict(n=int(inl.sum()), median_e=round(float(np.median(e[inl])), 4) if inl.any() else None, rms_about_zero=round(float(np.sqrt(np.mean(e[inl] ** 2))), 4) if inl.any() else None))
out['marks'] = {'1_median_within_0.10': bool(abs(out['median_e']) <= 0.10), '2_rms_zero_le_0.20': bool(out['rms_about_zero'] <= 0.20), '3_rms_median_le_0.15': bool(out['rms_about_median'] <= 0.15),
                '4_no_z_trend': bool(out['spearman_ci95'][0] <= 0 <= out['spearman_ci95'][1])}
json.dump(out, open(sys.argv[3], 'w'), indent=1); print(json.dumps(out, indent=1))
