"""SA73 T159. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t159_satellites/sat159.py"""
import json, numpy as np
import szc136 as Q
H, K = Q.H, Q.K
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
Q.set_state(f0, Q.BASE); L = H.Lens(H.disks(), False); Z = K.Z0; RHOC = K.rho_crit(Z)        # Msun / Mpc^3
def sig_nfw(R, M):
    c = float(K.c_dm14(M, Z)); r200 = (3 * M / (4 * np.pi * 200 * RHOC)) ** (1 / 3); rs = r200 / c
    rhos = (200 / 3) * c ** 3 / (np.log1p(c) - c / (1 + c)) * RHOC; x = np.maximum(R / rs, 1e-6)
    f = np.where(x < 1, (1 - 2 / np.sqrt(np.abs(1 - x ** 2)) * np.arctanh(np.sqrt(np.abs((1 - x) / (1 + x))))) / (x ** 2 - 1),
        np.where(x > 1, (1 - 2 / np.sqrt(np.abs(x ** 2 - 1)) * np.arctan(np.sqrt(np.abs((x - 1) / (1 + x))))) / (x ** 2 - 1), 1 / 3))
    return 2 * rhos * rs * f / 1e12, r200                                                   # Msun / pc^2
Rg = np.logspace(np.log10(0.003), np.log10(2.0), 160); TH = np.linspace(0, 2 * np.pi, 96, endpoint=False)
def dsig_off(M):
    _, r200 = sig_nfw(np.array([1.]), M); offs = np.linspace(0.0125, 0.5, 20) * r200; S = np.zeros_like(Rg)
    for ro in offs:
        d = np.sqrt(Rg[:, None] ** 2 + ro ** 2 + 2 * Rg[:, None] * ro * np.cos(TH)[None, :]); S += sig_nfw(d, M)[0].mean(1)
    S /= len(offs)
    cum = np.concatenate([[S[0] * Rg[0] ** 2 / 2], S[0] * Rg[0] ** 2 / 2 + np.cumsum(0.5 * (S[1:] * Rg[1:] + S[:-1] * Rg[:-1]) * np.diff(Rg))])
    return 2 * cum / Rg ** 2 - S
def stack_host(st, ds):
    e = np.interp(np.log(st.R), np.log(Rg), ds); return st.w @ np.sum(st.aw * e, axis=2)
res = {}
base = [H.esd(Q.BASE, th, st) for st in L.stacks]
for lMh in (None, 13.0, 13.5):
    ds = None if lMh is None else dsig_off(10 ** lMh)
    for f in ((0.,) if lMh is None else (0.05, 0.1, 0.2)):
        tot = 0.; far = []; close = []
        for j, st in enumerate(L.stacks):
            e = (base[j] + (0. if ds is None else f * stack_host(st, ds)))[L.masks[j]]; y = L.y[j]; z = np.linalg.solve(L.L[j], y - e)
            tot += float(z @ z); h = len(y) // 2; far.append(round(float(np.mean(e[:h] / y[:h])), 3)); close.append(round(float(np.mean(e[h:] / y[h:])), 3) if j else None)
        k = 'STASH' if lMh is None else 'host%.1f_f%.2f' % (lMh, f); res[k] = dict(chi2=round(tot, 2), far=far, close=close); print(k, res[k], flush=True)
json.dump(res, open('t159_satellites/res159.json', 'w'), indent=1)
