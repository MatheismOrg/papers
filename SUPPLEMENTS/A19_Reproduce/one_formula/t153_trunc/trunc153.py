"""SA73 T153. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t153_trunc/trunc153.py"""
import json, numpy as np
from scipy.interpolate import RegularGridInterpolator
import szc136 as Q
H, T, K, G43, T61 = Q.H, Q.T, Q.K, Q.G43, Q.T61
LX = np.linspace(-3, 1.2, 85); LC = np.log10([3, 5, 7, 10, 14, 20, 30])
def ratio_table(xt):
    out = np.zeros((len(LX), len(LC)))
    s = np.logspace(-5, 2.5, 3000)                        # 3D radius / r200 grid for projection
    for j, lc in enumerate(LC):
        c = 10 ** lc
        def sig(R, trunc):
            z = np.logspace(-5, 2.5, 1500)[None, :]; r = np.sqrt(R[:, None] ** 2 + z ** 2); x = c * r
            rho = 1 / (x * (1 + x) ** 2) * (xt ** 2 / (r ** 2 + xt ** 2) if trunc else 1.)
            return 2 * np.trapezoid(rho, z, axis=1)
        Rg = np.logspace(-4, 1.3, 400)
        for tr in (0, 1):
            S = sig(Rg, tr); cum = np.concatenate([[0], np.cumsum(0.5 * (S[1:] * Rg[1:] + S[:-1] * Rg[:-1]) * np.diff(Rg))]) + S[0] * Rg[0] ** 2 / 2
            ds = 2 * cum / Rg ** 2 - S
            if tr == 0: d0 = ds
            else: d1 = ds
        out[:, j] = np.interp(LX, np.log10(Rg), d1 / d0)
    return RegularGridInterpolator((LX, LC), out, bounds_error=False, fill_value=None)
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
Q.set_state(f0, Q.BASE); L = H.Lens(H.disks(), False); Z = Q.Z
def esd_t(st, RT):
    w = T61.gl(st.ms, st.mp, st.re, 0.); m = G43.mass(th, st.ms, st.mp, st.re, st.z, 0.) * 10 ** (T61.U['t'] * w)
    c = K.c_dm14(m, K.Z0) * Q.P44.ratio_all_relaxed(m); rv = (3 * m / (4 * np.pi * 200 * K.rho_crit(K.Z0))) ** (1 / 3)
    T.F, T.dF = Z.Fc, Z.dFc
    try: e = T.esd_dm(m, c, rv, st.mp, st.R, 0.)
    finally: T.F, T.dF = Z.F_ORIG, Z.DF_ORIG
    if RT is not None:
        x = np.log10(st.R / rv[:, None, None]); lc = np.broadcast_to(np.log10(c)[:, None, None], x.shape)
        e = e * RT(np.stack([np.clip(x, LX[0], LX[-1]), np.clip(lc, LC[0], LC[-1])], -1))
    return st.w @ (np.sum(st.aw * e, axis=2) + st.bary)
out = {}
for xt in (None, 0.75, 1, 1.5, 2, 3, 5):
    RT = None if xt is None else ratio_table(xt); tot = 0.; ins = []; outs = []
    for j, st in enumerate(L.stacks):
        e = esd_t(st, RT)[L.masks[j]]; y = L.y[j]; z = np.linalg.solve(L.L[j], y - e); tot += float(z @ z); h = len(y) // 2
        ins.append(round(float(np.mean(e[:h] / y[:h])), 3)); outs.append(round(float(np.mean(e[h:] / y[h:])), 3) if j else None)
    k = 'NFW' if xt is None else 'x%.2f' % xt; out[k] = dict(chi2=round(tot, 2), inner=ins, outer=outs); print(k, out[k], flush=True)
json.dump(out, open('t153_trunc/res153.json', 'w'), indent=1)
