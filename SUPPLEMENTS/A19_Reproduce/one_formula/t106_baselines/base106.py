"""SA73 T106: PLAN_T106.txt. Usage: PYTHONPATH=<dmfit> python3 base106.py"""
import json, numpy as np
import harness_T48 as M8
import compare46 as C
import behroozi as BZ
H = C.H; S = C.S; K = H.K
P = C.pops(H.etg_rows, H.cluster_rows)          # rows after the IMF trend and, for CLASH, M_p with hot gas (T48)
def halo_g(a, m, add_bary):
    m = m + (a['mp'] / H.FB if add_bary else 0.); m = (m ** 8 + (10. ** S.LFLOOR) ** 8) ** (1 / 8)
    c = K.c_dm14(m, a['z']) * a.get('fac', 1.); rv = (H.G * m / (100 * H.hz(a['z']) ** 2)) ** (1 / 3)
    return a['gb'] + H.G * (1 - H.FB) * m * H.ff(a['r'] * c / rv) / H.ff(c) / a['r'] ** 2 * H.ACC
def sc(a, g):
    er = np.log10(a['go'] / g); hosts = np.unique(a['name'])
    return round(float(np.sqrt(np.mean([np.mean(er[a['name'] == n] ** 2) for n in hosts]))), 4), round(float(np.mean([np.mean(er[a['name'] == n]) for n in hosts])), 4)
out = {}
for p, a in P.items():
    mM = S.m_exp(a['ms'], a['z'], S.thresholds(a)); mB = BZ.halo(a['ms'], a['z'])
    out[p] = dict(n_hosts=int(len(np.unique(a['name']))), Moster_ME=sc(a, halo_g(a, mM, False)), Moster_ME_plus_baryons=sc(a, halo_g(a, mM, True)),
                  Behroozi=sc(a, halo_g(a, mB, False)), Behroozi_plus_baryons=sc(a, halo_g(a, mB, True)), median_log_halo=dict(Moster_ME=round(float(np.median(np.log10(mM))), 3), Behroozi=round(float(np.median(np.log10(mB))), 3)))
    print(p, out[p], flush=True)
json.dump(out, open('t106_baselines/res106_baselines.json', 'w'), indent=1)
