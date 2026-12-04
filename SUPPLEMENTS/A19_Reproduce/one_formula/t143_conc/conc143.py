"""SA73 T143. Usage (from dmfit/): PYTHONPATH=. python3 t143_conc/conc143.py"""
import json, io, contextlib, numpy as np
from scipy.optimize import least_squares
with contextlib.redirect_stdout(io.StringIO()):
    import harness as H0
d = H0.arr(H0.disk_rows(H0.disks()))
def g(p, a, fc):
    m = a['mp'] / H0.FB + 10 ** p[0] * (a['ms'] / 1e10) ** p[1] * (a['re'] / 3) ** p[2]
    c = fc * 10 ** (.905 - .101 * np.log10(m * H0.h / 1e12)); rv = (H0.G * m / (100 * H0.hz(a['z']) ** 2)) ** (1 / 3); x = a['r'] * c / rv
    return a['gb'] + H0.G * (1 - H0.FB) * m * H0.ff(x) / H0.ff(c) / a['r'] ** 2 * H0.ACC
ms0 = np.array(d['ms']); re0 = np.array(d['re']); pre = np.polyfit(np.log10(ms0), np.log10(re0), 1); hf = 0.7 / 0.671
XL = [9.14, 9.44, 9.74, 10.07, 10.34, 10.65, 10.95, 11.20]; XG = [-0.242, -0.459, -0.748, -0.869, -1.175, -1.231, -1.475, -1.589]
BINS = [(9.792, 1.61, 0.13), (10.428, 1.36, 0.09), (10.814, 1.42, 0.13)]
out = []
for fc in (1, 1.25, 1.5, 2, 2.5, 3, 4):
    o = least_squares(lambda p: d['hw'] * np.log10(d['go'] / g(p, d, fc)) / .15, [11.75, .82, -.71], bounds=([9, -.5, -2.5], [14.5, 2, 1.5]), ftol=1e-10, xtol=1e-10)
    rms = float(np.sqrt(o.fun @ o.fun) * .15); dev = []
    for lm, lr, er in BINS:
        ms = 10 ** lm * hf ** 2; re_ = 10 ** np.polyval(pre, np.log10(ms)); mp = ms * (1 + 1.33 * 10 ** np.interp(np.log10(ms), XL, XG))
        m = mp / H0.FB + 10 ** o.x[0] * (ms / 1e10) ** o.x[1] * (re_ / 3) ** o.x[2]; dev.append(round(float(np.log10(m) - np.log10(10 ** (lm + lr) * hf)), 3))
    chi = round(float(sum((dv / b[2]) ** 2 for dv, b in zip(dev, BINS))), 2)
    out.append(dict(fc=fc, abc=np.round(o.x, 3).tolist(), disk_rms=round(rms, 4), reyes_dev=dev, reyes_chi2=chi)); print(out[-1], flush=True)
base = out[0]['disk_rms']
mark = [r['fc'] for r in out if r['disk_rms'] <= 1.01 * base and r['reyes_chi2'] <= 7.81]
json.dump(dict(grid=out, f_c_meeting_both=mark), open('t143_conc/res143.json', 'w'), indent=1); print('meets both:', mark)
