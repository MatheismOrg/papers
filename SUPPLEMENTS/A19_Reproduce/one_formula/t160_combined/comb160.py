"""SA73 T148: PROTOCOL_T148.txt. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t148_gasrich/rich148.py <out.json>"""
import sys, csv, json, numpy as np
import szc136 as Q
H, B, K, G43, T61 = Q.H, Q.B, Q.K, Q.G43, Q.T61
P = {'FC': 1.15, 'DM': -0.1495}; ON = {'on': False}
def gate(th, ms, mp, re, thr): return (1 - np.clip(ms / mp, 0, 1) ** 50) * (1 - Q.qsw(th, ms, mp, re, thr))
Q.cfac = lambda th, ms, mp, re, thr: P['FC'] ** gate(th, ms, mp, re, thr)
_mass = G43.mass
def mass(th, ms, mp, re, z, thr):
    m = _mass(th, ms, mp, re, z, thr)
    return m * 10 ** (P['DM'] * gate(th, ms, mp, re, thr)) if ON['on'] else m
G43.mass = mass
_g, _e = Q.H.gpred, Q.H.esd
def gp(model, th, a):
    ON['on'] = model == Q.MODEL
    try: return _g(model, th, a)
    finally: ON['on'] = False
def es(model, th, st):
    ON['on'] = model == Q.MODEL
    try: return _e(model, th, st)
    finally: ON['on'] = False
H.gpred, H.esd = gp, es
sys.path.insert(0, str(H.PKG / 'code')); import A19_Lensing_v8 as L8
MB = [r for r in csv.DictReader(open(H.PKG / 'data/Lensing/mandelbaum2016_central_halos.csv')) if r['color'] == 'blue']
(p1, p0), (q1, q0) = H.pop_coeff(H.disks())
def pred(model, f, lm, z, mp_of):
    Q.set_state(f, model); th = np.array([f['lmt']]); ms = np.array([10 ** lm]); re = 10 ** (p0 + p1 * lm); mp = mp_of(ms, lm)
    ON['on'] = model == Q.MODEL; w = T61.gl(ms, mp, re, 0.); m = float((G43.mass(th, ms, mp, re, np.array([z]), 0.) * 10 ** (T61.U['t'] * w))[0]); ON['on'] = False
    c = float(K.c_dm14(m, z) * (Q.cfac(th, ms, mp, re, 0.)[0] if model == Q.MODEL else 1.)); return m, c
def blue(model, f):
    c2 = 0.; dev = []
    for r in MB:
        m, c = pred(model, f, float(r['logMs_eff_VAGC']), float(r['z_eff']), lambda ms, lm: ms + 1.33 * 10 ** (q0 + q1 * lm))
        d = L8.to_m200m(m, c, float(r['z_eff'])) - float(r['logM200m_hinv']); dev.append(round(d, 3)); c2 += (d / float(r['err_plus'] if d > 0 else r['err_minus'])) ** 2
    return round(c2, 2), dev
XL = [9.14, 9.44, 9.74, 10.07, 10.34, 10.65, 10.95, 11.20]; XG = [-0.242, -0.459, -0.748, -0.869, -1.175, -1.231, -1.475, -1.589]
def reyes(model, f):
    hf = .7 / .671; c2 = 0.; dev = []
    for lm, z, lr, er in [(9.792, 0.0555, 1.61, 0.13), (10.428, 0.0744, 1.36, 0.09), (10.814, 0.0762, 1.42, 0.13)]:
        L = np.log10(10 ** lm * hf ** 2); m, _ = pred(model, f, L, z, lambda ms, l: ms * (1 + 1.33 * 10 ** np.interp(l, XL, XG)))
        d = np.log10(m) - np.log10(10 ** (lm + lr) * hf); dev.append(round(float(d), 3)); c2 += (d / er) ** 2
    return round(float(c2), 2), dev


K = Q.K
f0 = dict(abc=[11.7481, .8178, -.7119], t=.1501, kappa=.6229, lmt=11.339, ks=0., p=[0., 0.]); th = np.array([11.339])
L = H.Lens(H.disks(), False); Z = K.Z0; RHOC = K.rho_crit(Z)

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
for v, model in (('STASH', Q.BASE), ('T149', Q.MODEL)):
    Q.set_state(f0, model); base = [H.esd(model, th, st) for st in L.stacks]
    for lMh in (None, 13.0, 13.5):
        ds = None if lMh is None else dsig_off(10 ** lMh)
        for f in ((0.,) if lMh is None else (0.05, 0.1)):
            tot = 0.; far = []; close = []
            for j, st in enumerate(L.stacks):
                e = (base[j] + (0. if ds is None else f * stack_host(st, ds)))[L.masks[j]]; y = L.y[j]; z = np.linalg.solve(L.L[j], y - e)
                tot += float(z @ z); h = len(y) // 2; far.append(round(float(np.mean(e[:h] / y[:h])), 3)); close.append(round(float(np.mean(e[h:] / y[h:])), 3) if j else None)
            k = v + ('' if lMh is None else '_host%.1f_f%.2f' % (lMh, f)); res[k] = dict(chi2=round(tot, 2), far=far, close=close); print(k, res[k], flush=True)
res['mark'] = {k: bool(res['T149' + k[5:]]['chi2'] < res[k]['chi2']) for k in res if k.startswith('STASH_host')}
print(res['mark']); json.dump(res, open('t160_combined/res160.json', 'w'), indent=1)
