"""SA73 T152. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t152_conc_all/call152.py"""
import json, numpy as np
import szc136 as Q
H, G43 = Q.H, Q.G43
S = {'F': 1., 'DM': 0.}
Q.cfac = lambda th, ms, mp, re, thr: S['F'] * np.ones(np.shape(ms))
_mass = G43.mass
def mass(th, ms, mp, re, z, thr):
    m = _mass(th, ms, mp, re, z, thr); g = (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(th, ms, mp, re, thr)); return m * 10 ** (S['DM'] * g)
G43.mass = mass
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
L = H.Lens(H.disks(), False); out = {}
for dm in (0., -0.1495):
    for F in [1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.5, 3.0]:
        S['F'], S['DM'] = F, dm; Q.set_state(f0, Q.MODEL); tot = 0.; ins = []; outs = []
        for j, st in enumerate(L.stacks):
            e = H.esd(Q.MODEL, th, st)[L.masks[j]]; y = L.y[j]; z = np.linalg.solve(L.L[j], y - e); tot += float(z @ z); h = len(y) // 2
            ins.append(round(float(np.mean(e[:h] / y[:h])), 3)); outs.append(round(float(np.mean(e[h:] / y[h:])), 3) if j else None)
        k = 'DM%+.3f_F%.1f' % (dm, F); out[k] = dict(chi2=round(tot, 2), inner=ins, outer=outs); print(k, out[k], flush=True)
json.dump(out, open('t152_conc_all/res152.json', 'w'), indent=1)
