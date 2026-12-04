"""SA73 T155. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t155_looser/looser155.py"""
import json, numpy as np
import szc136 as Q
from colossus.cosmology import cosmology
from colossus.lss import bias
H, G43, K, T61 = Q.H, Q.G43, Q.K, Q.T61
cosmo = cosmology.getCurrent(); h = cosmo.H0 / 100; Z = K.Z0
S = {'F': 1., 'DM': 0.}
Q.cfac = lambda th, ms, mp, re, thr: S['F'] * np.ones(np.shape(ms))
_mass = G43.mass
G43.mass = lambda th, ms, mp, re, z, thr: _mass(th, ms, mp, re, z, thr) * 10 ** S['DM']
# linear two-halo excess surface density per unit bias, physical Msun/pc^2 versus physical Mpc
Rp = np.logspace(-2.5, 0.7, 120); Rc = Rp * (1 + Z) * h; chi = np.linspace(0, 120, 6001)
xi = lambda r: cosmo.correlationFunction(np.clip(r, 1e-3, 500), Z)
sig = np.array([2 * np.trapezoid(xi(np.sqrt(R ** 2 + chi ** 2)), chi) for R in Rc]) * cosmo.Om0 * 2.775e11   # (Msun/h)/(Mpc/h)^2
cum = np.concatenate([[sig[0] * Rc[0] ** 2 / 2], sig[0] * Rc[0] ** 2 / 2 + np.cumsum(0.5 * (sig[1:] * Rc[1:] + sig[:-1] * Rc[:-1]) * np.diff(Rc))])
d2h = (2 * cum / Rc ** 2 - sig) * h * (1 + Z) ** 2 / 1e12
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
Q.set_state(f0, Q.MODEL); L = H.Lens(H.disks(), False)
def e2h(st):
    w = T61.gl(st.ms, st.mp, st.re, 0.); m = G43.mass(th, st.ms, st.mp, st.re, st.z, 0.) * 10 ** (T61.U['t'] * w)
    b = bias.haloBias(m * h, Z, mdef='200c', model='tinker10')
    e = b[:, None, None] * np.interp(np.log(st.R), np.log(Rp), d2h)
    return st.w @ np.sum(st.aw * e, axis=2)
def run(two):
    tot = 0.; far = []; close = []; share = []
    for j, st in enumerate(L.stacks):
        e = H.esd(Q.MODEL, th, st); x = e2h(st) if two else 0. * e
        m = (e + x)[L.masks[j]]; y = L.y[j]; z = np.linalg.solve(L.L[j], y - m); tot += float(z @ z); n = len(y); hh = n // 2
        far.append(round(float(np.mean(m[:hh] / y[:hh])), 3)); close.append(round(float(np.mean(m[hh:] / y[hh:])), 3) if j else None)
        share.append(round(float(x[L.masks[j]][0] / m[0]), 4) if two else 0.)
    return round(tot, 2), far, close, share
out = {'grid': {}}
for two in (False, True):
    for dm in (-0.1, 0., 0.1, 0.2, 0.3):
        for F in (0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
            S['F'], S['DM'] = F, dm; c2, far, close, share = run(two)
            out['grid']['%s_dM%+.1f_F%.1f' % ('2h' if two else '1h', dm, F)] = dict(chi2=c2, far=far, close=close, two_halo_share_farthest_bin=share)
    best = min((k for k in out['grid'] if k.startswith('2h' if two else '1h')), key=lambda k: out['grid'][k]['chi2'])
    out['best_' + ('2h' if two else '1h')] = dict(key=best, **out['grid'][best]); print('BEST', two, best, out['grid'][best], flush=True)
print('STASH (1h, dM 0, F 1):', out['grid']['1h_dM+0.0_F1.0']); print('STASH + 2h:', out['grid']['2h_dM+0.0_F1.0'])
json.dump(out, open('t155_looser/res155.json', 'w'), indent=1)
