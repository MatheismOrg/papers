"""SA73 T112: PROTOCOL_T112.txt. Usage: PYTHONPATH=<dmfit> python3 vel112.py"""
import json, numpy as np
import harness_T45 as M5
S = M5.S; B = S.B; H = M5.H
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); hf = 0.7 / 0.671
# name, <M* red> [1e10 h70^-2], Mh [1e11 h70^-1], err-, err+, <z>   (Velander et al. 2014, Tables 3 and 4)
D = [('S3', 1.97, 5.81, 1.20, 1.67, 0.32), ('S4', 5.64, 26.3, 2.88, 3.23, 0.32), ('S5', 13.0, 81.2, 8.91, 12.1, 0.32), ('S6', 22.6, 160., 24.2, 28.3, 0.31), ('S7', 38.6, 388., 67.1, 90.7, 0.30)]
def pred(lmt, ms, z, std=False):
    re = 10 ** (M5.P0 + M5.P1 * np.log10(ms)) * .5
    if std: return float(S.m_exp(np.array([ms]), np.array([z]), 0.)[0])
    return float(M5.P.G.mass(np.array([lmt]), np.array([ms]), np.array([ms]), np.array([re]), np.array([z]), 0.)[0])
def run(lmt, std=False):
    rows = []; c2 = 0.
    for n, ms, mh, em, ep, z in D:
        obs = np.log10(mh * 1e11 * hf); sp = np.log10((mh + ep) / mh); sm = np.log10(mh / (mh - em)); p = np.log10(pred(lmt, ms * 1e10 * hf ** 2, z, std)); d = p - obs
        c2 += (d / (sp if d > 0 else sm)) ** 2; rows.append(dict(bin=n, logMs=round(float(np.log10(ms * 1e10 * hf ** 2)), 3), obs=round(float(obs), 3), pred=round(float(p), 3), dev=round(float(d), 3)))
    return round(float(c2), 2), rows
cf, rf = run(11.339); cs, rs = run(11.339, True)
out = dict(formula=dict(chi2=cf, bins=rf), standard=dict(chi2=cs, bins=rs), chi2_by_logMt={str(l): run(l)[0] for l in (10.6, 10.8, 11.0, 11.2, 11.31, 11.339, 11.41, 11.5, 11.7)})
dv = {r['bin']: r['dev'] for r in rf}
out['marks'] = {'1_chi2_le_11.07': bool(cf <= 11.07), '2_within_1_of_standard': bool(cf <= cs + 1.0), '3_S5_S6_within_0.15': bool(abs(dv['S5']) <= .15 and abs(dv['S6']) <= .15)}
json.dump(out, open('t112_velander/res112.json', 'w'), indent=1); print(json.dumps(out, indent=1))
