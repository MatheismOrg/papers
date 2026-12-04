"""SA73 T157. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t157_scatter/scat157.py"""
import json, copy, numpy as np
import szc136 as Q
H = Q.H
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
Q.set_state(f0, Q.BASE); L = H.Lens(H.disks(), False)
xg, wg = np.polynomial.hermite_e.hermegauss(7); wg = wg / wg.sum()
def esd_mix(st, mu, sig):
    out = 0.
    for x, w in zip(xg, wg):
        s = copy.copy(st); f = 10 ** (mu + sig * x); s.ms = st.ms * f; s.mp = st.mp * f; s.bary = st.bary * f
        out = out + w * H.esd(Q.BASE, th, s)
    return out
res = {}
for mu, sig in ((0, 0), (0, .1), (0, .2), (0, .3), (-.1, .2), (.1, .2)):
    tot = 0.; far = []; close = []
    for j, st in enumerate(L.stacks):
        e = esd_mix(st, mu, sig)[L.masks[j]]; y = L.y[j]; z = np.linalg.solve(L.L[j], y - e); tot += float(z @ z); h = len(y) // 2
        far.append(round(float(np.mean(e[:h] / y[:h])), 3)); close.append(round(float(np.mean(e[h:] / y[h:])), 3) if j else None)
    k = 'mu%+.1f_sigma%.1f' % (mu, sig); res[k] = dict(chi2=round(tot, 2), far=far, close=close); print(k, res[k], flush=True)
json.dump(res, open('t157_scatter/res157.json', 'w'), indent=1)
