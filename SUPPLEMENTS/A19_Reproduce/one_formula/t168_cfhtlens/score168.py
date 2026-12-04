"""SA73 T168 step 3 (PROTOCOL_T168.txt): Velander red (T112 code) and blue (T163 code) rescored with CFHTLenS masses
converted to the VAGC scale by the T168 match. Usage (from dmfit/): PYTHONPATH=.:t136_size_packing python3 t168_cfhtlens/score168.py"""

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


from scipy.stats import chi2 as C2
S = Q.S
import harness_T45 as M5
hf = 0.7 / 0.671; th = np.array([11.339]); T61.U['t'], T61.U['k'] = .1501, .6229; B.FROZEN['abc'] = np.array([11.7481, .8178, -.7119])
SUM = json.load(open('t168_cfhtlens/match168.json'))['summary']
def conv_fun(col):
    pts = [(b['median_mean_mass'], b['median_delta']) for b in SUM[col]['all_z'] if b['n'] >= 10]
    X = np.array([p[0] for p in pts]); Y = np.array([p[1] for p in pts]); o = np.argsort(X); X, Y = X[o], Y[o]
    def f(lc):
        d0 = float(np.interp(lc, X, Y)); d1 = float(np.interp(lc - d0 / 2, X, Y)); return lc - d1, d1
    return f, [[round(float(x), 3), round(float(y), 3)] for x, y in zip(X, Y)]
# Velander et al. 2014, Tables 3 and 4: <M*> [1e10 h70^-2], Mh [1e11 h70^-1], errors, <z>
RED = [('S3', 1.97, 5.81, 1.20, 1.67, 0.32), ('S4', 5.64, 26.3, 2.88, 3.23, 0.32), ('S5', 13.0, 81.2, 8.91, 12.1, 0.32), ('S6', 22.6, 160., 24.2, 28.3, 0.31), ('S7', 38.6, 388., 67.1, 90.7, 0.30)]
BLUE = [('S1', 0.18, 1.28, 0.41, 0.33, 0.33), ('S2', 0.54, 2.00, 0.64, 0.62, 0.32), ('S3', 1.59, 9.14, 2.37, 1.88, 0.32), ('S4', 4.27, 26.8, 11.0, 10.3, 0.32)]
def red_pred(kind, ms, z):
    re = 10 ** (M5.P0 + M5.P1 * np.log10(ms)) * .5
    if kind == 'standard': return float(S.m_exp(np.array([ms]), np.array([z]), 0.)[0])
    return float(M5.P.G.mass(th, np.array([ms]), np.array([ms]), np.array([re]), np.array([z]), 0.)[0])
def blue_pred(kind, ms, z):
    lm = np.log10(ms); re = np.array([10 ** (p0 + p1 * lm)]); mp = np.array([ms + 1.33 * 10 ** (q0 + q1 * lm)]); a = np.array([ms]); zz = np.array([z])
    if kind == 'standard': return float(S.m_exp(a, zz, 0.)[0])
    ON['on'] = kind == 'STASH-2'; w = T61.gl(a, mp, re, 0.); m = float((G43.mass(th, a, mp, re, zz, 0.) * 10 ** (T61.U['t'] * w))[0]); ON['on'] = False
    return m
def run(D, kinds, predf, conv):
    out = {}
    for kind in kinds:
        c2 = 0.; rows = []
        for n, ms, mh, e1, e2, z in D:
            lc = np.log10(ms * 1e10); lv, dl = conv(lc) if conv else (lc, 0.)
            obs = np.log10(mh * 1e11 * hf); p = np.log10(predf(kind, 10 ** lv * hf ** 2, z)); d = p - obs
            if D is RED: sp, sm = np.log10((mh + e2) / mh), np.log10(mh / (mh - e1))      # T112 order: err-, err+
            else: sp, sm = np.log10((mh + e1) / mh), np.log10(mh / (mh - e2))            # T163 order: err+, err-
            c2 += (d / (sp if d > 0 else sm)) ** 2; rows.append(dict(bin=n, logMs_cfht=round(float(lc), 3), logMs_vagc=round(float(lv), 3), shift=round(float(-dl), 3), obs=round(float(obs), 3), pred=round(float(p), 3), dev=round(float(d), 3)))
        out[kind] = dict(chi2=round(float(c2), 2), bins=rows)
    return out
fr, pr = conv_fun('red'); fb, pb = conv_fun('blue')
res = dict(conversion_points=dict(red=pr, blue=pb))
res['red_native'] = run(RED, ('STASH', 'standard'), red_pred, None); res['red_vagc'] = run(RED, ('STASH', 'standard'), red_pred, fr)
res['blue_native'] = run(BLUE, ('STASH', 'STASH-2', 'standard'), blue_pred, None); res['blue_vagc'] = run(BLUE, ('STASH', 'STASH-2', 'standard'), blue_pred, fb)
for k in ('red_native', 'red_vagc', 'blue_native', 'blue_vagc'):
    print(k, {m: (v['chi2'], [b['dev'] for b in v['bins']], [b['shift'] for b in v['bins']]) for m, v in res[k].items()})
red = SUM['red']['all_z']; b1 = [b for b in red if b['bin'] == [11.0, 11.3]][0]; b2 = [b for b in red if b['bin'] == [11.3, 11.6]][0]
res['marks'] = {'1_red_offset_11.0_11.6_in_0.05_0.20': bool(all(.05 <= b['median_delta'] <= .20 for b in (b1, b2))),
                '2_STASH_below_standard_red_vagc': bool(res['red_vagc']['STASH']['chi2'] < res['red_vagc']['standard']['chi2']),
                '3_STASH2_below_STASH_blue_vagc': bool(res['blue_vagc']['STASH-2']['chi2'] < res['blue_vagc']['STASH']['chi2'])}
print(res['marks']); json.dump(res, open('t168_cfhtlens/res168.json', 'w'), indent=1)
