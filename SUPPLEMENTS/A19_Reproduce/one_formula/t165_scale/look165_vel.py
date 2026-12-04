"""SA73 T165, a look after the result (not in the plan): the T112 Velander red-galaxy score with the CFHTLenS stellar
masses shifted by delta dex before they enter the halo (formula and standard halos), everything else as vel112.py."""
import json, numpy as np
import harness_T45 as M5
S = M5.S; B = S.B
B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119]); hf = 0.7 / 0.671
D = [('S3', 1.97, 5.81, 1.20, 1.67, 0.32), ('S4', 5.64, 26.3, 2.88, 3.23, 0.32), ('S5', 13.0, 81.2, 8.91, 12.1, 0.32), ('S6', 22.6, 160., 24.2, 28.3, 0.31), ('S7', 38.6, 388., 67.1, 90.7, 0.30)]
def pred(lmt, ms, z, std=False):
    re = 10 ** (M5.P0 + M5.P1 * np.log10(ms)) * .5
    if std: return float(S.m_exp(np.array([ms]), np.array([z]), 0.)[0])
    return float(M5.P.G.mass(np.array([lmt]), np.array([ms]), np.array([ms]), np.array([re]), np.array([z]), 0.)[0])
def run(lmt, dl, std=False):
    c2 = 0.; dev = []
    for n, ms, mh, em, ep, z in D:
        obs = np.log10(mh * 1e11 * hf); sp = np.log10((mh + ep) / mh); sm = np.log10(mh / (mh - em))
        d = np.log10(pred(lmt, ms * 1e10 * hf ** 2 * 10 ** dl, z, std)) - obs; c2 += (d / (sp if d > 0 else sm)) ** 2; dev.append(round(float(d), 3))
    return round(float(c2), 2), dev
out = {}
for dl in (0., -.05, -.10, -.15, -.20, -.25):
    f, fd = run(11.339, dl); s, sd = run(11.339, dl, True); out[str(dl)] = dict(formula_chi2=f, formula_dev=fd, standard_chi2=s, standard_dev=sd)
    print(dl, out[str(dl)])
json.dump(out, open('t165_scale/look165_vel.json', 'w'), indent=1)
