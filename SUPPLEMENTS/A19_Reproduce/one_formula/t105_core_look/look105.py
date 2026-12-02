"""SA73 T105 all-data look (1 Dec 2026; NOT a test, no protocol): does the mapping from w = g L to the core's strength n
matter? Gemini's review proposed n = 1 - exp(-kappa w) in place of n = tanh(kappa w), "so that n can reach 1". Neither
reaches 1; a hard cap n = min(kappa w, 1) does. Each mapping: t and kappa refitted as PROTOCOL_T61 fits them, on all points
of the 149 benchmark disks. Usage: PYTHONPATH=<dmfit> python3 look105.py"""
import json, numpy as np
import harness_T61 as M
H = M.H; B = M.B; S = M.S; K = M.K; G43 = M.G43
ABC = np.array([11.7481, .8178, -.7119]); th = np.array([11.339]); B.FROZEN['abc'] = ABC
MAPS = {'tanh (paper)': np.tanh, '1 - exp (Gemini)': lambda x: 1 - np.exp(-x), 'min(kappa w, 1)': lambda x: np.minimum(x, 1.), 'kappa w, no cap': lambda x: x}
CUR = {'f': np.tanh}
def gpred(model, th, a):
    thr = S.thresholds(a); w = M.gl(a['ms'], a['mp'], a['re'], thr)
    m = G43.mass(th, a['ms'], a['mp'], a['re'], a['z'], thr) * 10 ** (M.U['t'] * w); c = K.c_dm14(m, a['z']) * a.get('fac', 1.)
    rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3); mt = m * H.ff(a['r'] * c / rv) / H.ff(c)
    with np.errstate(all='ignore'): core = np.where(w > 0, np.tanh(a['r'] / (M.ETA * a['re'])) ** CUR['f'](M.U['k'] * w), 1.)
    return a['gb'] + H.G * (1 - H.FB) * mt * core / a['r'] ** 2 * H.ACC
M.gpred = gpred
d = H.arr(H.disk_rows(H.disks())); names = np.unique(d['name']).tolist()
A = M.pick(M.ALL, np.isin(M.ALL['name'], names)); kept = A['fe'] <= 0.1; nw = M.weights(A)
w = M.gl(A['ms'], A['mp'], A['re'], S.thresholds(A))
def hb(e, k):
    un, gi = np.unique(A['name'][k], return_inverse=True); return round(float(np.sqrt(np.mean(np.bincount(gi, e[k] ** 2) / np.bincount(gi)))), 4)
out = {'w_max': float(w.max()), 'w_percentiles_50_90_99': np.percentile(w[w > 0], [50, 90, 99]).round(3).tolist()}
for name, f in MAPS.items():
    CUR['f'] = f; M._CACHE.clear(); (t, kap), loss, att, bh, npts = M.fit_disks('MOGF0IESBC', names, ABC)
    M.U['t'], M.U['k'] = t, kap; e = np.log10(A['go'] / gpred('MOGF0IESBC', th, A)); n = f(kap * w)
    out[name] = dict(t=round(t, 4), kappa=round(kap, 4), bound_hits=bh, weighted_loss=round(loss, 6), kept=hb(e, kept), dropped=hb(e, ~kept), all=hb(e, np.ones(len(e), bool)),
                     slow_dropped=hb(e, ~kept & (A['go'] * A['r'] / H.ACC < 900)), n_max=round(float(n.max()), 3), n_median_where_gas=round(float(np.median(n[w > 0])), 3))
    print(name, out[name], flush=True)
json.dump(out, open('t105_core_look/res105_look.json', 'w'), indent=1)
