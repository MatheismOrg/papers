"""SA73 T113: PROTOCOL_T113.txt. Usage: python3 -I locuss113.py <1901.11276 ar5iv html> <out.json>"""
import sys, re, html, json, numpy as np
from scipy.stats import spearmanr
t = re.sub(r'<annotation.*?</annotation>', '', open(sys.argv[1], encoding='utf-8', errors='replace').read(), flags=re.S)
tabs = re.findall(r'<figure[^>]*ltx_table.*?</figure>', t, re.S)
def rows(tb):
    out = []
    for tr in re.findall(r'<tr.*?</tr>', tb, re.S):
        out.append([re.sub(r'\s+', ' ', html.unescape(re.sub(r'<[^>]+>', '', c))).strip() for c in re.findall(r'<t[dh][^>]*>(.*?)</t[dh]>', tr, re.S)])
    return out
def val(s):
    m = re.match(r'([0-9.]+)\s*[−-]\s*([0-9.]+)\s*\+\s*([0-9.]+)', s.replace('−', '-'))
    return (float(m.group(1)), float(m.group(2)), float(m.group(3))) if m else None
T1 = {r[0]: r for r in rows(tabs[0])[2:] if len(r) >= 7}; T2 = {r[0]: r for r in rows(tabs[1])[2:] if len(r) >= 4}
FB = 0.0490 / 0.3175; cl = []
for n, r in T1.items():
    if n not in T2: continue
    mwl = val(r[5]); mg = val(T2[n][3])
    if mwl and mg: cl.append(dict(name=n, z=float(r[3]), MWL=mwl[0], MWL_lo=mwl[1], MWL_hi=mwl[2], Mgas=mg[0]))
z = np.array([c['z'] for c in cl]); mwl = np.array([c['MWL'] for c in cl]); mg = np.array([c['Mgas'] for c in cl])
e = np.log10(mwl / (mg / FB)); n = len(e)
lerr = np.array([np.log10(1 + (c['MWL_lo'] + c['MWL_hi']) / 2 / c['MWL']) for c in cl])
const = np.array([np.log10(mwl[i]) - np.median(np.log10(np.delete(mwl, i))) for i in range(n)])
conv = np.log10(mwl * 0.7 / 0.671 / (mg * (0.7 / 0.671) ** 2.5 / FB))
rms = lambda x: float(np.sqrt(np.mean(x ** 2)))
out = dict(n=n, median_e=round(float(np.median(e)), 4), mean_e=round(float(e.mean()), 4), rms_about_zero=round(rms(e), 4), rms_about_median=round(rms(e - np.median(e)), 4),
           constant_loo_rms=round(rms(const), 4), lensing_error_rms=round(rms(lerr), 4), spearman_e_z=round(float(spearmanr(e, z).correlation), 3),
           h0671=dict(median=round(float(np.median(conv)), 4), rms=round(rms(conv), 4)), median_gas_fraction=round(float(np.median(mg / mwl)), 4))
out['marks'] = {'1_median_within_0.10': bool(abs(out['median_e']) <= .10), '2_rms_zero_le_0.20': bool(out['rms_about_zero'] <= .20),
                '3_rms_median_le_0.15': bool(out['rms_about_median'] <= .15), '4_beats_constant': bool(out['rms_about_zero'] < out['constant_loo_rms'])}
json.dump(dict(summary=out, clusters=cl), open(sys.argv[2], 'w'), indent=1); print(json.dumps(out, indent=1))
