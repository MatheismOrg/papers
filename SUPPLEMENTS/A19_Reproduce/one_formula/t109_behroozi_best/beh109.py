"""SA73 T109: PLAN_T109.txt. Usage: PYTHONPATH=<dmfit> python3 beh109.py"""
import json, numpy as np
import harness_T48 as M8
import compare46 as C
import behroozi as BZ
import dc14 as DC
H = C.H; S = C.S; K = H.K
P = C.pops(H.etg_rows, H.cluster_rows); MG = S.MG; _C = {}
def lms_grid(z):
    k = round(float(z), 6)
    if k not in _C: _C[k] = BZ.logms(np.log10(np.array([DC.m200_to_mvir(m, float(K.c_dm14(m, k)), k) for m in MG])), k)
    return _C[k]
def m_exp_b(ms, z, thr, sig):
    out = np.empty(len(ms))
    for i, (m, zz, t) in enumerate(zip(ms, z, np.broadcast_to(thr, ms.shape))):
        if m < 10 ** S.LMSMIN: out[i] = BZ.halo(np.array([m]), np.array([zz]))[0]; continue
        ll = -.5 * ((np.log10(m) - lms_grid(zz)) / sig) ** 2; sel = MG > t
        w = np.where(sel, S.hmf(zz) * np.exp(ll - ll[sel].max()), 0.); out[i] = np.sum(w * MG) / np.sum(w)
    return out
def halo_g(a, m, add_bary):
    m = m + (a['mp'] / H.FB if add_bary else 0.); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8)
    c = K.c_dm14(m, a['z']) * a.get('fac', 1.); rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3)
    return a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC
def sc(a, g):
    er = np.log10(a['go'] / g); hosts = np.unique(a['name'])
    return round(float(np.sqrt(np.mean([np.mean(er[a['name'] == n] ** 2) for n in hosts]))), 4), round(float(np.mean([np.mean(er[a['name'] == n]) for n in hosts])), 4)
out = {}
for p, a in P.items():
    thr = S.thresholds(a); cl = p.startswith('CLASH'); r = {}
    for tag, sig in (('sigma_0.240', np.hypot(.218, .10)), ('sigma_0.18', S.SIG)):
        m = m_exp_b(a['ms'], a['z'], thr, sig); r[tag] = dict(score=sc(a, halo_g(a, m, cl)), median_log_halo=round(float(np.median(np.log10(m))), 3))
    out[p] = r; print(p, r, flush=True)
json.dump(out, open('t109_behroozi_best/res109.json', 'w'), indent=1)
